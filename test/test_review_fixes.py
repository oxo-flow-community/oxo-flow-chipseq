#!/usr/bin/env python3
"""Regression tests for the PR #20 review findings (B1/B2 and nits N1-N7)
and PR #23 usability/documentation contract guards.

Executes rendered rule shells with deterministic stubs and exact-argv checks.
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _helpers as H

TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


def _write(path, text="data\n"):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return p


def _read(path):
    p = Path(path)
    return p.read_text(encoding="utf-8") if p.exists() else ""


def _setup(tmp, sub="ws"):
    ws = H.make_workspace(Path(tmp) / sub)
    bin_dir = H.install_stubs(tmp)
    return ws, bin_dir, H.shell_env(bin_dir)


def _me(env, extra):
    out = dict(env)
    out.update(extra)
    return out


def _args_records(path):
    return [json.loads(ln) for ln in _read(path).splitlines() if ln.strip()]


def _read_names(bam_text):
    out = []
    for ln in bam_text.splitlines():
        if ln.startswith("READ\t"):
            out.append(ln.split("\t")[1])
    return out


@test
def star_rg_argv_exact_seq_center_and_mutation():
    for seq_center, expected in (
        (None, ["ID:S1_REP1.Lb", "SM:S1_REP1"]),
        ("My Center", ["ID:S1_REP1.Lb", "CN:My Center", "SM:S1_REP1"]),
    ):
        with tempfile.TemporaryDirectory(prefix="chip-star-rg-") as tmp:
            idx = Path(tmp) / "staridx"
            idx.mkdir()
            args = ["--arg", "aligner=star", "--arg", f"star_index={idx}", "--arg", "skip_trimming=true"]
            if seq_center is not None:
                args += ["--arg", f"seq_center={seq_center}"]
            plan, _ = H.plan_dry_run(args)
            rule = H.run_rule(plan, "align::star_align_library_Lb_S1_REP1")
            # N2: star_align carries fasta so optional=any never skips the fail-closed shell
            assert "test/fixtures/references/genome.fa" in rule["inputs_expanded"], rule["inputs_expanded"]
            ws, bin_dir, env = _setup(tmp)
            log = Path(tmp) / "args.log"
            env = _me(env, {"STUB_ARGS_LOG": str(log)})
            raw = ws / "test/fixtures/raw"
            H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", ["a0", "a1"])
            H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", ["a0", "a1"])
            cmd = rule["command"]
            H.run_shell(cmd, ws, env, expect_rc=0)
            star_argv = [r["argv"] for r in _args_records(log) if r["tool"] == "STAR"][-1]
            assert "--outSAMattrRGline" in star_argv, star_argv
            pos = star_argv.index("--outSAMattrRGline")
            assert star_argv[pos + 1:] == expected, star_argv
            # Upstream conf/modules.config STAR ext.args for chipseq: end-to-end
            # DNA alignment, gzip input, deterministic seed and SAM tags.
            required = {
                "--runMode": ["alignReads"],
                "--alignIntronMax": ["1"],
                "--alignEndsType": ["EndToEnd"],
                "--outSAMtype": ["BAM", "Unsorted"],
                "--readFilesCommand": ["zcat"],
                "--runRNGseed": ["0"],
                "--outSAMattributes": ["NH", "HI", "AS", "NM", "MD"],
            }
            for flag, values in required.items():
                assert flag in star_argv, (flag, star_argv)
                idx = star_argv.index(flag) + 1
                assert star_argv[idx:idx + len(values)] == values, (flag, star_argv)
            for tok in star_argv:
                assert "'" not in tok and '"' not in tok, star_argv
            header = "RGHEADER|@RG\\t" + "\\t".join(expected)
            bam_lines = _read(ws / "results/bwa/library/S1_REP1.Lb.bam").splitlines()
            assert header in bam_lines, bam_lines[:3]
            assert "'" not in "\n".join(bam_lines[:3])
            # Mutation: the pre-fix command omitted the upstream ext.args. It
            # still runs against the stub, but fails every required-flag check.
            pref_lines = []
            for ln in cmd.splitlines():
                if ln.startswith("STAR "):
                    for part in ("--runMode alignReads ", "--alignIntronMax 1 ",
                                 "--alignEndsType EndToEnd ", "--readFilesCommand zcat ",
                                 "--runRNGseed 0 ", "--outSAMattributes NH HI AS NM MD "):
                        assert part in ln, (part, ln)
                        ln = ln.replace(part, "", 1)
                pref_lines.append(ln)
            pref = "\n".join(pref_lines)
            assert pref != cmd
            pre_log = Path(tmp) / "pre-fix.log"
            H.run_shell(pref, ws, _me(env, {"STUB_ARGS_LOG": str(pre_log)}), expect_rc=0)
            pre_argv = [r["argv"] for r in _args_records(pre_log) if r["tool"] == "STAR"][-1]
            assert "--alignIntronMax" not in pre_argv and "--readFilesCommand" not in pre_argv, pre_argv
            if seq_center is not None:
                # Mutation: the pre-fix unquoted $RG variable passed literal single quotes
                # to STAR; the stub preserves them (no normalization), so this test fails.
                mutated = re.sub(
                    r'RG_ARGS=\(--outSAMattrRGline "ID:S1_REP1\.Lb"\).*?RG_ARGS\+=\("SM:S1_REP1"\)\n',
                    'RG="--outSAMattrRGline ID:S1_REP1.Lb \'CN:My Center\' \'SM:S1_REP1\'"\n',
                    cmd, flags=re.S,
                )
                assert mutated != cmd
                mutated = mutated.replace('"${RG_ARGS[@]}"', '$RG')
                assert mutated != cmd
                (ws / "results/bwa/library/S1_REP1.Lb.bam").unlink()
                log2 = Path(tmp) / "mut.log"
                H.run_shell(mutated, ws, _me(env, {"STUB_ARGS_LOG": str(log2)}), expect_rc=0)
                mut_argv = [r["argv"] for r in _args_records(log2) if r["tool"] == "STAR"][-1]
                assert any("'" in tok for tok in mut_argv), mut_argv
                mut_header = _read(ws / "results/bwa/library/S1_REP1.Lb.bam").splitlines()[0]
                assert "'" in mut_header, mut_header


@test
def star_fail_closed_missing_reads_or_index():
    plan, _ = H.plan_dry_run(["--arg", "aligner=star"])
    rule = H.run_rule(plan, "align::star_align_library_Lb_S1_REP1")
    assert rule["status"] == "run"
    assert "test/fixtures/references/genome.fa" in rule["inputs_expanded"]
    with tempfile.TemporaryDirectory(prefix="chip-star-fail-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        out = ws / "results/bwa/library/S1_REP1.Lb.bam"
        _write(out, "STALE\n")
        proc = H.run_shell(rule["command"], ws, env)
        assert proc.returncode != 0 and "trimmed reads missing" in proc.stderr, proc.stderr
        assert not out.exists(), "stale STAR BAM survived missing-read failure"
        # reads present, empty star_index: shell must fail closed, not silently skip
        trim = ws / "results/trimgalore"
        H.write_fastq_gz(trim / "S1_REP1.Lb_1_val_1.fq.gz", ["a"])
        H.write_fastq_gz(trim / "S1_REP1.Lb_2_val_2.fq.gz", ["a"])
        _write(out, "STALE\n")
        proc = H.run_shell(rule["command"], ws, env)
        assert proc.returncode != 0 and "star_index is empty or not a directory" in proc.stderr, proc.stderr
        assert not out.exists()


@test
def metadata_antibodies_supported_formats_and_failclosed():
    pairs = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2", "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2"]
    ips = ["S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"]
    with tempfile.TemporaryDirectory(prefix="chip-metaigv-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        for p in pairs:
            _write(ws / f"results/bwa/merged_library/bigwig/{p}.mLb.clN.bigWig", "bw\n")
        for p in ips:
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{p}_peaks.broadPeak", "pk\n")
        for ab in ("H3K4me3", "H3K27ac"):
            d = ws / f"results/bwa/merged_library/macs3/broad_peak/consensus/{ab}"
            _write(d / f"{ab}.consensus_peaks.bed", "bed\n")
            _write(d / f"{ab}.consensus_peaks.antibody.txt",
                   f"{ab}.consensus_peaks.bed\tresults/bwa/merged_library/macs3/broad_peak/consensus/{ab}/{ab}.consensus_peaks.bed\n")
        md = Path(tmp) / "meta"
        md.mkdir()

        def run_with(meta_path):
            plan, _ = H.plan_dry_run(["--profile", "multi_antibody", "--arg", f"metadata_file={meta_path}"])
            cmd = H.run_rule(plan, "report::igv_multi")["command"]
            return H.run_shell(cmd, ws, env)

        # TSV with antibody in column 3 (header-driven, not hardcoded column 2)
        tsv3 = md / "col3.tsv"
        tsv3.write_text(
            "sample\tcontrol\tantibody\n"
            "S1_REP1\tC1_REP1\tH3K4me3\nS1_REP2\tC1_REP2\tH3K4me3\n"
            "S2_REP1\tC2_REP1\tH3K27ac\nS2_REP2\tC2_REP2\tH3K27ac\n"
            "C1_REP1\t\t\nC1_REP2\t\t\nC2_REP1\t\t\nC2_REP2\t\t\n",
            encoding="utf-8",
        )
        proc = run_with(tsv3)
        assert proc.returncode == 0, proc.stderr
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 14, listed
        joined = "\n".join(listed)
        assert "H3K4me3.consensus_peaks.bed" in joined and "H3K27ac.consensus_peaks.bed" in joined
        assert "C1_REP1_peaks" not in joined and "C2_REP1_peaks" not in joined

        # CSV metadata_file
        csv = md / "meta.csv"
        csv.write_text(
            "sample,control,antibody\n"
            "S1_REP1,C1_REP1,H3K4me3\nS1_REP2,C1_REP2,H3K4me3\n"
            "S2_REP1,C2_REP1,H3K27ac\nS2_REP2,C2_REP2,H3K27ac\n"
            "C1_REP1,,\nC1_REP2,,\nC2_REP1,,\nC2_REP2,,\n",
            encoding="utf-8",
        )
        proc = run_with(csv)
        assert proc.returncode == 0, proc.stderr
        assert len(_read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()) == 14

        # JSON metadata_file
        js = md / "meta.json"
        js.write_text(json.dumps([
            {"sample": "S1_REP1", "antibody": "H3K4me3"},
            {"sample": "S1_REP2", "antibody": "H3K4me3"},
            {"sample": "S2_REP1", "antibody": "H3K27ac"},
            {"sample": "S2_REP2", "antibody": "H3K27ac"},
            {"sample": "C1_REP1", "antibody": ""},
        ]), encoding="utf-8")
        proc = run_with(js)
        assert proc.returncode == 0, proc.stderr
        assert len(_read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()) == 14

        # CSV without an antibody column must fail closed, not silently omit consensus
        bad_csv = md / "bad.csv"
        bad_csv.write_text("sample,control\nS1_REP1,C1_REP1\n", encoding="utf-8")
        _write(ws / "results/igv/broad_peak/igv_session.xml", "STALE\n")
        proc = run_with(bad_csv)
        assert proc.returncode != 0
        assert "no 'antibody' header column" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()

        # TSV with no antibody column / no antibody rows also fail closed
        bad_tsv = md / "bad.tsv"
        bad_tsv.write_text("sample\tcontrol\nS1_REP1\tC1_REP1\n", encoding="utf-8")
        proc = run_with(bad_tsv)
        assert proc.returncode != 0 and "no 'antibody' header column" in proc.stderr
        empty_ab = md / "empty.tsv"
        empty_ab.write_text("sample\tantibody\nS1_REP1\t\nC1_REP1\t\n", encoding="utf-8")
        proc = run_with(empty_ab)
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr
        bad_json = md / "bad.json"
        bad_json.write_text(json.dumps([{"sample": "S1_REP1", "control": "C1_REP1"}]), encoding="utf-8")
        proc = run_with(bad_json)
        assert proc.returncode != 0 and "no 'antibody' key" in proc.stderr

        # Drift between [config] metadata_file and [workflow] metadata_file is
        # fail-closed in both directions: a config entry the engine did not
        # produce (extra antibody), and a current consensus output absent from
        # the config table (subset/stale consensus directory).
        extra = md / "extra.tsv"
        extra.write_text(
            tsv3.read_text(encoding="utf-8").replace("C2_REP2\t\t\n", "S9_REP1\tC2_REP2\tH3K9me3\n"),
            encoding="utf-8",
        )
        proc = run_with(extra)
        assert proc.returncode != 0
        assert "missing consensus bed for current antibody H3K9me3" in proc.stderr, proc.stderr
        subset = md / "subset.tsv"
        subset.write_text(
            "sample\tcontrol\tantibody\n"
            "S1_REP1\tC1_REP1\tH3K4me3\nS1_REP2\tC1_REP2\tH3K4me3\n"
            "C1_REP1\t\t\nC1_REP2\t\t\n",
            encoding="utf-8",
        )
        _write(ws / "results/igv/broad_peak/igv_session.xml", "STALE\n")
        proc = run_with(subset)
        assert proc.returncode != 0
        assert "absent from metadata_file" in proc.stderr and "H3K27ac" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()


@test
def metadata_antibodies_hardening_and_format_guard():
    script = H.ROOT / "scripts" / "metadata_antibodies.py"

    def run(args):
        return subprocess.run(
            [sys.executable, str(script)] + list(args),
            capture_output=True, text=True, timeout=60,
        )

    with tempfile.TemporaryDirectory(prefix="chip-ab-parity-") as tmp:
        root = Path(tmp)
        valid = "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n"
        for name, content in (
            ("comments.tsv",
             "\n# cohort\nsample\tantibody\n# note\nIP1\tH3K4me3\n\nCTRL1\t\"\"\n"),
            ("comments.csv",
             "# cohort\nsample,antibody\n# note\nIP1,H3K4me3\nCTRL1,\"\"\n"),
            ("plain", valid),
            ("plain.txt", valid),
        ):
            path = root / name
            path.write_text(content, encoding="utf-8")
            proc = run([str(path)])
            assert proc.returncode == 0 and "H3K4me3" in proc.stdout, (
                name, proc.stdout, proc.stderr
            )
        for name, content in (
            ("meta.dat", valid),
            ("meta.TSV", valid),
            ("plain_comma", "sample,antibody\nIP1,H3K4me3\n"),
            ("meta.txt", "sample,antibody\nIP1,H3K4me3\n"),
            ("meta.csv", valid),
        ):
            path = root / name
            path.write_text(content, encoding="utf-8")
            proc = run([str(path)])
            assert proc.returncode != 0, (name, proc.stdout, proc.stderr)
        for name, content, needle in (
            ("nosample.json", json.dumps([{"antibody": "H3K4me3"}]),
             "missing or empty 'sample' key"),
            ("nonobject.json", json.dumps(["antibody"]), "is not an object"),
            ("dup.tsv", "sample\tantibody\nIP1\tH3K4me3\nIP1\tH3K4me3\n",
             "duplicate sample id"),
            ("emptysample.tsv", "sample\tantibody\n\tH3K4me3\n",
             "empty sample id"),
            ("badfields.tsv", "sample\tantibody\nIP1\tH3K4me3\textra\n",
             "expected 2"),
            ("indented.tsv", "  # note\n" + valid, "no 'antibody' header column"),
            ("spaceblank.tsv", "   \n" + valid, "no 'antibody' header column"),
            ("noab.json", json.dumps([{"sample": "IP1"}]),
             "no 'antibody' key"),
        ):
            path = root / name
            path.write_text(content, encoding="utf-8")
            proc = run([str(path)])
            assert proc.returncode != 0 and needle in proc.stderr, (
                name, proc.stdout, proc.stderr
            )
        bad = root / "badutf8.tsv"
        bad.write_bytes(b"sample\tanti\xffbody\nIP1\tH3K4me3\n")
        proc = run([str(bad)])
        assert proc.returncode != 0 and "cannot read metadata_file" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr

        # Optional expected-sample check fails closed on missing rows.
        path = root / "valid.tsv"
        path.write_text(valid, encoding="utf-8")
        proc = run([str(path), "--expected-samples", "IP1,CTRL1"])
        assert proc.returncode == 0 and "H3K4me3" in proc.stdout, (proc.stdout, proc.stderr)
        proc = run([str(path), "--expected-samples", "IP1,CTRL1,S1_REP2"])
        assert proc.returncode != 0, proc.stdout
        assert "missing metadata rows for required sample(s): S1_REP2" in proc.stderr, proc.stderr


@test
def bamtools_filter_excludes_flags_blacklist_and_mutation():
    with tempfile.TemporaryDirectory(prefix="chip-bamtools-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        bed = Path(tmp) / "blacklist.bed"
        bed.write_text("chr1\t450\t700\n", encoding="utf-8")
        plan, _ = H.plan_dry_run(["--arg", f"blacklist={bed}"])
        cmd = H.run_rule(plan, "filter::bamtools_filter_S1_REP1")["command"]
        inp = "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam"
        out = "results/bwa/merged_library/S1_REP1.mLb.flT.sorted.bam"
        records = """RGHEADER|@RG\\tID:S1_REP1
READ\tkeep\tflag=1\tmapq=60\tchr=chr1\tstart=100\tend=200
READ\tdup\tflag=1025\tmapq=60\tchr=chr1\tstart=110\tend=210
READ\tlowmapq\tflag=1\tmapq=0\tchr=chr1\tstart=120\tend=220
READ\tunpaired\tflag=0\tmapq=60\tchr=chr1\tstart=130\tend=230
READ\tunmapped\tflag=5\tmapq=0\tchr=chr1\tstart=140\tend=240
READ\tblacklisted\tflag=1\tmapq=60\tchr=chr1\tstart=500\tend=600
"""
        _write(ws / inp, records)
        H.run_shell(cmd, ws, env, expect_rc=0)
        got = _read_names(_read(ws / out))
        assert got == ["keep"], got
        # Mutation: the pre-fix one-step command leaked every flag-failed read via -U
        i = cmd.index("samtools view $FILTER_ARGS -b")
        j = cmd.index("bamtools filter")
        old_step = (f"samtools view $FILTER_ARGS -L {bed} -U \"$SCRATCH/filtered.bam\" "
                    f"-b {inp} > /dev/null\n")
        mutated = cmd[:i] + old_step + cmd[j:]
        assert mutated != cmd
        (ws / out).unlink()
        H.run_shell(mutated, ws, env, expect_rc=0)
        leaked = _read_names(_read(ws / out))
        assert "keep" in leaked and "dup" in leaked and "unmapped" in leaked, leaked
        assert "blacklisted" not in leaked
        # keep_dups/keep_multi_map branches keep duplicate and low-mapq reads
        p2, _ = H.plan_dry_run(["--arg", f"blacklist={bed}",
                                "--arg", "keep_dups=true", "--arg", "keep_multi_map=true"])
        cmd2 = H.run_rule(p2, "filter::bamtools_filter_S1_REP1")["command"]
        H.run_shell(cmd2, ws, env, expect_rc=0)
        assert set(_read_names(_read(ws / out))) == {"keep", "dup", "lowmapq"}
        # empty blacklist branch keeps blacklisted reads (no -L step)
        p3, _ = H.plan_dry_run(["--arg", "blacklist="])
        cmd3 = H.run_rule(p3, "filter::bamtools_filter_S1_REP1")["command"]
        H.run_shell(cmd3, ws, env, expect_rc=0)
        assert set(_read_names(_read(ws / out))) == {"keep", "blacklisted"}
        # include-regions mode: the BED names regions to KEEP (e.g. the output
        # of make_blacklist_regions); reads outside the BED are removed.
        inc = Path(tmp) / "include_regions.bed"
        inc.write_text("chr1\t50\t250\n", encoding="utf-8")
        p4, _ = H.plan_dry_run(["--arg", f"blacklist={inc}",
                                "--arg", "blacklist_mode=include"])
        cmd4 = H.run_rule(p4, "filter::bamtools_filter_S1_REP1")["command"]
        H.run_shell(cmd4, ws, env, expect_rc=0)
        assert _read_names(_read(ws / out)) == ["keep"], _read_names(_read(ws / out))
        # Mutation: using the exclude (-U) branch for an include-regions BED
        # inverts the filter and retains the blacklisted read instead.
        wrong_branch = cmd4.replace('if [ "include" = "include" ]',
                                    'if [ "include" = "exclude" ]', 1)
        assert wrong_branch != cmd4
        (ws / out).unlink()
        H.run_shell(wrong_branch, ws, env, expect_rc=0)
        assert _read_names(_read(ws / out)) == ["blacklisted"]
        # Invalid mode fails closed and clears any stale output.
        _write(ws / out, "STALE\n")
        pbad, _ = H.plan_dry_run(["--arg", f"blacklist={bed}",
                                  "--arg", "blacklist_mode=bogus"])
        cmdbad = H.run_rule(pbad, "filter::bamtools_filter_S1_REP1")["command"]
        proc = H.run_shell(cmdbad, ws, env)
        assert proc.returncode != 0 and "invalid blacklist_mode" in proc.stderr, proc.stderr
        assert not (ws / out).exists()
        # stale output cleared before the first samtools call on failure
        _write(ws / out, "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_SAMTOOLS_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (ws / out).exists()


@test
def frip_zero_peak_contract_and_failures():
    plan, _ = H.plan_dry_run()
    cmd = H.run_rule(plan, "peaks::frip_score_S1_REP1")["command"]
    out = "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt"
    bam = "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam"
    peak = "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak"
    with tempfile.TemporaryDirectory(prefix="chip-frip0-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        _write(ws / bam, "RGHEADER|@RG\\tID:S1_REP1\n" + "".join(
            f"READ\tr{i}\tinpeak=0\tflag=0\n" for i in range(4)
        ))
        _write(ws / peak, "chr1\t100\t200\tpeak1\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert _read(ws / out) == "S1_REP1\t0\n"
        # empty peak BED (valid zero-peak MACS3 output): 0.0 without calling intersectBed
        _write(ws / peak, "")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_INTERSECTBED_FAIL": "1"}))
        assert proc.returncode == 0, proc.stderr
        assert _read(ws / out) == "S1_REP1\t0\n"
        # non-empty peaks + intersectBed failure is reported with a clear message
        _write(ws / peak, "chr1\t100\t200\tpeak1\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_INTERSECTBED_FAIL": "1"}))
        assert proc.returncode != 0 and "frip_score: intersectBed failed" in proc.stderr, proc.stderr
        # zero mapped reads still fails closed
        _write(ws / bam, "RGHEADER|@RG\\tID:S1_REP1\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "found no mapped reads" in proc.stderr, proc.stderr
        # narrow sibling same zero-peak contract
        pn, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        ncmd = H.run_rule(pn, "peaks::frip_score_narrow_S1_REP1")["command"]
        npeak = "results/bwa/merged_library/macs3/narrow_peak/S1_REP1_peaks.narrowPeak"
        nout = "results/bwa/merged_library/macs3/narrow_peak/qc/S1_REP1.FRiP.txt"
        _write(ws / bam, "RGHEADER|@RG\\tID:S1_REP1\nREAD\tr0\tinpeak=0\tflag=0\n")
        _write(ws / npeak, "")
        H.run_shell(ncmd, ws, env, expect_rc=0)
        assert _read(ws / nout) == "S1_REP1\t0\n"


@test
def sort_rules_scratch_stale_and_mutation():
    plan, _ = H.plan_dry_run()
    cases = [
        ("align::sort_align_library_Lb_S1_REP1", "results/bwa/library/S1_REP1.Lb.bam",
         "results/bwa/library/S1_REP1.Lb.sorted.bam"),
        ("filter::sort_name_S1_REP1", "results/bwa/merged_library/S1_REP1.mLb.flT.sorted.bam",
         "results/bwa/merged_library/S1_REP1.mLb.flT.name_sorted.bam"),
        ("filter::sort_filter_S1_REP1", "results/bwa/merged_library/S1_REP1.mLb.clN.bam",
         "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam"),
    ]
    with tempfile.TemporaryDirectory(prefix="chip-sort-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        for rname, inp, out in cases:
            cmd = H.run_rule(plan, rname)["command"]
            _write(ws / inp, "RGHEADER|@RG\\tID:S1_REP1\nREAD\tr0\tflag=0\n")
            _write(ws / out, "STALE\n")
            proc = H.run_shell(cmd, ws, _me(env, {"STUB_SAMTOOLS_NOOUT": "1"}))
            assert proc.returncode != 0, rname
            assert not (ws / out).exists(), f"{rname} left stale output after failure"
            # mutation: removing the pre-tool rm keeps the stale file
            mutated = "\n".join(
                ln for ln in cmd.splitlines() if not ln.startswith(f"rm -f {out}")
            )
            assert mutated != cmd
            _write(ws / out, "STALE\n")
            proc = H.run_shell(mutated, ws, _me(env, {"STUB_SAMTOOLS_NOOUT": "1"}))
            assert proc.returncode != 0
            assert (ws / out).exists() and "STALE" in _read(ws / out)
            _write(ws / out, "STALE\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            assert _read(ws / out) == _read(ws / inp)


@test
def reference_index_rules_scratch_stale_and_mutations():
    with tempfile.TemporaryDirectory(prefix="chip-ref2-") as tmp:
        # STAR index: scratch genomeDir, all index files published, stale cleared
        plan, _ = H.plan_dry_run(["--arg", "aligner=star", "--arg", "make_star_index=true"])
        cmd = H.run_rule(plan, "reference::star_genomegenerate")["command"]
        assert '--genomeDir "$SCRATCH/index/"' in cmd
        ws, bin_dir, env = _setup(tmp, "star-ws")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for f in ("SA", "SAindex", "genomeParameters.txt", "chrNameLength.txt"):
            assert (ws / "results/star/index" / f).stat().st_size > 0, f
        for f in ("SA", "SAindex", "genomeParameters.txt"):
            _write(ws / "results/star/index" / f, "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_STAR_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not (ws / "results/star/index/SA").exists()
        # mutation: removing pre-tool index cleanup leaves stale files behind
        mutated = "\n".join(ln for ln in cmd.splitlines() if ln.strip() != "rm -rf results/star/index")
        assert mutated != cmd
        _write(ws / "results/star/index/SA", "STALE\n")
        proc = H.run_shell(mutated, ws, _me(env, {"STUB_STAR_NOOUT": "1"}))
        assert proc.returncode != 0
        assert "STALE" in _read(ws / "results/star/index/SA")
    with tempfile.TemporaryDirectory(prefix="chip-indices-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        plan, _ = H.plan_dry_run(["--arg", "make_bwa_index=true"])
        bcmd = H.run_rule(plan, "reference::bwa_index_build")["command"]
        H.run_shell(bcmd, ws, env, expect_rc=0)
        outs = ["results/bwa/index/genome." + e for e in ("amb", "ann", "bwt", "pac", "sa")]
        for o in outs:
            assert (ws / o).stat().st_size > 0, o
            _write(ws / o, "STALE\n")
        proc = H.run_shell(bcmd, ws, _me(env, {"STUB_BWA_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not any((ws / o).exists() for o in outs), "stale BWA index survived failed rerun"
        mutated = "\n".join(ln for ln in bcmd.splitlines()
                            if not ln.strip().startswith("rm -f results/bwa/index/"))
        assert mutated != bcmd
        _write(ws / outs[0], "STALE\n")
        proc = H.run_shell(mutated, ws, _me(env, {"STUB_BWA_NOOUT": "1"}))
        assert proc.returncode != 0 and "STALE" in _read(ws / outs[0])
        pb, _ = H.plan_dry_run(["--arg", "aligner=bowtie2", "--arg", "make_bowtie2_index=true"])
        b2cmd = H.run_rule(pb, "reference::bowtie2_index_build")["command"]
        H.run_shell(b2cmd, ws, env, expect_rc=0)
        b2outs = ["results/bowtie2/index/genome." + e for e in
                  ("1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2")]
        assert all((ws / o).stat().st_size > 0 for o in b2outs)
        _write(ws / b2outs[0], "STALE\n")
        proc = H.run_shell(b2cmd, ws, _me(env, {"STUB_BOWTIE2_BUILD_NOOUT": "1"}))
        assert proc.returncode != 0 and not (ws / b2outs[0]).exists()
        pc, _ = H.plan_dry_run(["--arg", "aligner=chromap", "--arg", "make_chromap_index=true"])
        ccmd = H.run_rule(pc, "reference::chromap_index_build")["command"]
        H.run_shell(ccmd, ws, env, expect_rc=0)
        cout = "results/chromap/index/genome.index"
        assert (ws / cout).stat().st_size > 0
        _write(ws / cout, "STALE\n")
        proc = H.run_shell(ccmd, ws, _me(env, {"STUB_CHROMAP_NOOUT": "1"}))
        assert proc.returncode != 0 and not (ws / cout).exists()
        # getchromsizes: pre-tool stale clear, failure injection and mutation
        pg, _ = H.plan_dry_run(["--arg", "make_chrom_sizes=true"])
        gcmd = H.run_rule(pg, "reference::getchromsizes")["command"]
        _write(ws / "results/genome/chrom.sizes", "STALE\n")
        _write(ws / "results/genome/genome.fa.fai", "STALE\n")
        H.run_shell(gcmd, ws, env, expect_rc=0)
        assert "STALE" not in _read(ws / "results/genome/chrom.sizes")
        _write(ws / "results/genome/chrom.sizes", "STALE\n")
        _write(ws / "results/genome/genome.fa.fai", "STALE\n")
        proc = H.run_shell(gcmd, ws, _me(env, {"STUB_SAMTOOLS_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not (ws / "results/genome/chrom.sizes").exists()
        assert not (ws / "results/genome/genome.fa.fai").exists()
        mutated = "\n".join(ln for ln in gcmd.splitlines()
                            if not ln.strip().startswith("rm -f results/genome/"))
        assert mutated != gcmd
        _write(ws / "results/genome/chrom.sizes", "STALE\n")
        _write(ws / "results/genome/genome.fa.fai", "STALE\n")
        proc = H.run_shell(mutated, ws, _me(env, {"STUB_SAMTOOLS_NOOUT": "1"}))
        assert proc.returncode != 0
        assert "STALE" in _read(ws / "results/genome/chrom.sizes")


@test
def getchromsizes_absolute_fasta_branch_and_mutation():
    """Gated make_chrom_sizes must accept an absolute config.fasta path."""
    abs_fasta = str((H.ROOT / "test/fixtures/references/genome.fa").resolve())
    plan, _ = H.plan_dry_run(["--arg", "make_chrom_sizes=true",
                              "--arg", f"fasta={abs_fasta}"])
    rule = H.run_rule(plan, "reference::getchromsizes")
    assert rule["status"] == "run"
    cmd = rule["command"]
    assert f'/*) FASTA="{abs_fasta}" ;;' in cmd, cmd
    assert f'ln -s "$FASTA" "$SCRATCH/genome.fa"' in cmd
    with tempfile.TemporaryDirectory(prefix="chip-chromsizes-abs-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        H.run_shell(cmd, ws, env, expect_rc=0)
        sizes = _read(ws / "results/genome/chrom.sizes")
        assert "chr1\t20000" in sizes and "chr2\t10000" in sizes, sizes
        fai = _read(ws / "results/genome/genome.fa.fai")
        assert "chr1\t20000" in fai, fai
        # relative fasta path still works through the *) branch
        prel, _ = H.plan_dry_run(["--arg", "make_chrom_sizes=true"])
        rel_cmd = H.run_rule(prel, "reference::getchromsizes")["command"]
        assert 'FASTA="$PWD/test/fixtures/references/genome.fa"' in rel_cmd, rel_cmd
        H.run_shell(rel_cmd, ws, env, expect_rc=0)
        # mutation: the pre-fix unconditional $PWD/ prefix yields a dangling
        # symlink, which samtools faidx (modelled to open the path) rejects.
        prefix = cmd.split('case "', 1)[0]
        suffix = cmd.rsplit("samtools faidx", 1)[1]
        old_cmd = prefix + f'ln -s "$PWD/{abs_fasta}" "$SCRATCH/genome.fa"\nsamtools faidx' + suffix
        proc = H.run_shell(old_cmd, ws, env)
        assert proc.returncode != 0 and "could not open" in proc.stderr, proc.stderr
        assert not (ws / "results/genome/chrom.sizes").exists()
        # a genuinely missing absolute fasta fails closed at plan time on 0.38
        miss_plan = H.run_oxo(["dry-run", "main.oxoflow", "--rerun", "--json",
                               "--arg", "make_chrom_sizes=true",
                               "--arg", "fasta=/nonexistent/ref.fa"], check=False)
        assert miss_plan.returncode != 0
        assert "/nonexistent/ref.fa" in (miss_plan.stderr + miss_plan.stdout)
        # and the rendered shell guard rejects a dangling absolute symlink
        guard_cmd = cmd.replace(f'FASTA="{abs_fasta}"', 'FASTA="/nonexistent/ref.fa"')
        proc = H.run_shell(guard_cmd, ws, env)
        assert proc.returncode != 0 and "reference FASTA not found" in proc.stderr, proc.stderr


@test
def report_narrow_multi_branches():
    pairs = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2", "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2"]
    ips = ["S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"]
    with tempfile.TemporaryDirectory(prefix="chip-report-nm-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        for p in pairs:
            _write(ws / f"results/bwa/merged_library/bigwig/{p}.mLb.clN.bigWig", "bw\n")
        for p in ips:
            _write(ws / f"results/bwa/merged_library/macs3/narrow_peak/{p}_peaks.narrowPeak", "np\n")
        for ab in ("H3K4me3", "H3K27ac"):
            d = ws / f"results/bwa/merged_library/macs3/narrow_peak/consensus/{ab}"
            _write(d / f"{ab}.consensus_peaks.bed", "bed\n")
            _write(d / f"{ab}.consensus_peaks.antibody.txt",
                   f"{ab}.consensus_peaks.bed\tresults/bwa/merged_library/macs3/narrow_peak/consensus/{ab}/{ab}.consensus_peaks.bed\n")
        pnm, _ = H.plan_dry_run(["--profile", "multi_antibody", "--arg", "narrow_peak=true"])
        H.run_shell(H.run_rule(pnm, "report::igv_narrow_multi")["command"], ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/narrow_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 14, listed
        joined = "\n".join(listed)
        assert "narrow_peak/S1_REP1_peaks.narrowPeak" in joined
        assert "narrow_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed" in joined
        assert "H3K27ac.consensus_peaks.bed" in joined
        H.assert_igv_resources_exist(ws / "results/igv/narrow_peak/igv_session.xml", 14)
        nm_xml = _read(ws / "results/igv/narrow_peak/igv_session.xml")
        for ab in ("H3K4me3", "H3K27ac"):
            rel = (f"results/bwa/merged_library/macs3/narrow_peak/consensus/{ab}/"
                   f"{ab}.consensus_peaks.bed")
            assert f'<Resource path="../../../{rel}"/>' in nm_xml, nm_xml
        # unexpected consensus output in narrow multi is fail-closed too
        _write(ws / "results/bwa/merged_library/macs3/narrow_peak/consensus/H3K9me3/H3K9me3.consensus_peaks.bed", "bed\n")
        proc = H.run_shell(H.run_rule(pnm, "report::igv_narrow_multi")["command"], ws, env)
        assert proc.returncode != 0 and "absent from metadata_file" in proc.stderr, proc.stderr
        # narrow MultiQC rules execute in both single- and multi-antibody modes
        pn, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        H.run_shell(H.run_rule(pn, "report::multiqc_narrow")["command"], ws, env, expect_rc=0)
        assert (ws / "results/multiqc/narrow_peak/multiqc_report.html").exists()
        H.run_shell(H.run_rule(pnm, "report::multiqc_narrow_multi")["command"], ws, env, expect_rc=0)
        assert (ws / "results/multiqc/narrow_peak/multiqc_report.html").exists()


@test
def consensus_rules_scratch_success_stale_and_mutation():
    broad_line = "chr1\t100\t200\tpeak1\t10\t.\t2.0\t3.0\t4.0\n"
    narrow_line = "chr1\t100\t200\tpeak1\t10\t.\t2.0\t3.0\t4.0\t25\n"

    def run_plan_case(args, rule_name, peak_line):
        plan, _ = H.plan_dry_run(args)
        rule = H.run_rule(plan, rule_name)
        with tempfile.TemporaryDirectory(prefix="chip-cons-") as tmp:
            ws, bin_dir, env = _setup(tmp)
            for rel in rule.get("inputs_expanded", []):
                if rel.endswith(("_peaks.broadPeak", "_peaks.narrowPeak")):
                    _write(ws / rel, peak_line)
            cmd = rule["command"]
            H.run_shell(cmd, ws, env, expect_rc=0)
            outs = rule["outputs_expanded"]
            assert len(outs) == 7, outs
            for o in outs:
                assert (ws / o).stat().st_size > 0, (rule_name, o)
            # clean outputs before testing failure/stale
            for o in outs:
                (ws / o).unlink()
            for o in outs:
                _write(ws / o, "STALE\n")
            proc = H.run_shell(cmd, ws, _me(env, {"STUB_MERGEBED_FAIL": "1"}))
            assert proc.returncode != 0, rule_name
            for o in outs:
                assert not (ws / o).exists(), f"{rule_name} left stale {o}"
            # mutation: removing pre-tool rm leaves stale outputs behind on failure
            rm_prefix = "rm -f $CONS/"
            mutated = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith(rm_prefix))
            assert mutated != cmd
            for o in outs:
                _write(ws / o, "STALE\n")
            proc = H.run_shell(mutated, ws, _me(env, {"STUB_MERGEBED_FAIL": "1"}))
            assert proc.returncode != 0
            assert all((ws / o).exists() and "STALE" in _read(ws / o) for o in outs)

    run_plan_case([], "consensus::macs3_consensus", broad_line)
    run_plan_case(["--arg", "narrow_peak=true"], "consensus::macs3_consensus_narrow", narrow_line)
    run_plan_case(["--profile", "multi_antibody"], "consensus::macs3_consensus_multi_H3K4me3", broad_line)
    run_plan_case(["--profile", "multi_antibody", "--arg", "narrow_peak=true"],
                  "consensus::macs3_consensus_narrow_multi_H3K4me3", narrow_line)


@test
def macs3_format_follows_aligner_and_mutation():
    def _opt(argv, flag):
        assert flag in argv, argv
        return argv[argv.index(flag) + 1]

    cases = [
        ([], "peaks::macs3_callpeak_S1_REP1", "BAMPE", "broad"),
        (["--arg", "aligner=chromap"], "peaks::macs3_callpeak_S1_REP1", "BAM", "chromap"),
        (["--arg", "narrow_peak=true"], "peaks::macs3_callpeak_narrow_S1_REP1", "BAMPE", "narrow"),
        (["--arg", "aligner=chromap", "--arg", "narrow_peak=true"],
         "peaks::macs3_callpeak_narrow_S1_REP1", "BAM", "chromap-narrow"),
    ]
    for extra, rule_name, expected, label in cases:
        with tempfile.TemporaryDirectory(prefix=f"chip-macs3-{label}-") as tmp:
            plan, _ = H.plan_dry_run(extra)
            cmd = H.run_rule(plan, rule_name)["command"]
            ws, bin_dir, env = _setup(tmp)
            _write(ws / "results/khmer/kmers.txt", "20000\n")
            _write(ws / "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam", "READ\ta\tflag=0\n")
            _write(ws / "results/bwa/merged_library/C1_REP1.mLb.clN.sorted.bam", "READ\tc\tflag=0\n")
            log = Path(tmp) / "args.log"
            env = _me(env, {"STUB_ARGS_LOG": str(log)})
            H.run_shell(cmd, ws, env, expect_rc=0)
            argv = [r["argv"] for r in _args_records(log) if r["tool"] == "macs3"][-1]
            assert _opt(argv, "--format") == expected, (label, argv)
            if label == "chromap":
                # Mutation: pre-fix hardcoded BAMPE fails the chromap assertion.
                mutated = cmd.replace("--format $FORMAT", "--format BAMPE", 1)
                assert mutated != cmd
                mlog = Path(tmp) / "mut.log"
                H.run_shell(mutated, ws, _me(env, {"STUB_ARGS_LOG": str(mlog)}), expect_rc=0)
                margv = [r["argv"] for r in _args_records(mlog) if r["tool"] == "macs3"][-1]
                assert _opt(margv, "--format") == "BAMPE" != expected


@test
def igv_path_replacements_exact_and_mutation():
    script = H.ROOT / "scripts" / "igv_files_to_session.py"
    full = ("results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/"
            "H3K4me3.consensus_peaks.bed")
    with tempfile.TemporaryDirectory(prefix="chip-igv-script-") as tmp:
        ws = Path(tmp)
        _write(ws / full, "bed\n")
        _write(ws / "results/genome/genome.fa", ">chr1\nACGT\n")
        lst = ws / "list.txt"
        rep = ws / "replace.txt"
        lst.write_text(f"{full}\t0,0,178\n", encoding="utf-8")
        rep.write_text(f"H3K4me3.consensus_peaks.bed\t{full}\n", encoding="utf-8")
        out1 = ws / "results/igv/broad_peak/igv_session.xml"
        subprocess.run(
            [sys.executable, str(script), str(out1), str(lst), str(rep),
             "../../genome/genome.fa", "--path_prefix", "../../../"],
            cwd=ws, check=True, capture_output=True, text=True,
        )
        xml = _read(out1)
        assert xml.count(f'<Resource path="../../../{full}"/>') == 1, xml
        assert "H3K4me3/results/" not in xml, xml
        listed = _read(out1.parent / "igv_files.txt").splitlines()
        assert listed == [f"../../../{full}"], listed
        H.assert_igv_resources_exist(out1, 1)
        # Upstream flat-basename mapping must still be honoured.
        _write(ws / "H3K4me3/H3K4me3.consensus_peaks.bed", "bed\n")
        lst2 = ws / "list2.txt"
        rep2 = ws / "replace2.txt"
        lst2.write_text("H3K4me3.consensus_peaks.bed\t0,0,178\n", encoding="utf-8")
        rep2.write_text("H3K4me3.consensus_peaks.bed\tH3K4me3/H3K4me3.consensus_peaks.bed\n",
                        encoding="utf-8")
        out2 = ws / "results/igv/broad_peak/igv_session_flat.xml"
        subprocess.run(
            [sys.executable, str(script), str(out2), str(lst2), str(rep2),
             "../../genome/genome.fa", "--path_prefix", "../../../"],
            cwd=ws, check=True, capture_output=True, text=True,
        )
        assert '<Resource path="../../../H3K4me3/H3K4me3.consensus_peaks.bed"/>' in _read(out2)
        H.assert_igv_resources_exist(out2, 1)
        # Mutation: the old unconditional substring replace doubles the path.
        src = script.read_text(encoding="utf-8")
        marker = "            ifile = replace_path(ifile, replaceFileDict)"
        assert marker in src
        mutated_src = src.replace(
            marker,
            "            for ofile, rfile in replaceFileDict.items():\n"
            "                if ofile in ifile:\n"
            "                    ifile = ifile.replace(ofile, rfile)",
            1,
        )
        assert mutated_src != src
        mut = ws / "mut_igv.py"
        mut.write_text(mutated_src, encoding="utf-8")
        out3 = ws / "results/igv/broad_peak/igv_session_mut.xml"
        subprocess.run(
            [sys.executable, str(mut), str(out3), str(lst), str(rep),
             "../../genome/genome.fa", "--path_prefix", "../../../"],
            cwd=ws, check=True, capture_output=True, text=True,
        )
        assert "consensus/H3K4me3/results/" in _read(out3)


@test
def blacklist_regions_include_mode_end_to_end():
    with tempfile.TemporaryDirectory(prefix="chip-blacklist-e2e-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        plan, _ = H.plan_dry_run(["--arg", "make_blacklist_regions=true"])
        H.run_shell(H.run_rule(plan, "reference::blacklist_regions")["command"],
                    ws, env, expect_rc=0)
        inc = "results/genome/chrom.sizes.include_regions.bed"
        assert (ws / inc).stat().st_size > 0
        p, _ = H.plan_dry_run(["--arg", f"blacklist={inc}",
                               "--arg", "blacklist_mode=include"])
        cmd = H.run_rule(p, "filter::bamtools_filter_S1_REP1")["command"]
        _write(ws / "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam",
               "RGHEADER|@RG\\tID:S1_REP1\n"
               "READ\tincluded\tflag=1\tmapq=60\tchr=chr1\tstart=50\tend=60\n"
               "READ\toutside\tflag=1\tmapq=60\tchr=chr1\tstart=500\tend=600\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        out = _read(ws / "results/bwa/merged_library/S1_REP1.mLb.flT.sorted.bam")
        assert _read_names(out) == ["included"], out


@test
def deseq2_fallback_heatmap_contract_documented():
    script = _read(H.ROOT / "scripts" / "deseq2_qc.r")
    readme = _read(H.ROOT / "README.md")
    assert 'S4Vectors::metadata(dds)$qc_transform' in script
    assert '"log2(normalized+1)_fallback"' in script
    assert "heatmap_breaks" in script and "breaks=heatmap_breaks" in script
    assert "skipping heatmap page" not in script
    assert "low-variance fallback" in readme
    # Mutation: removing the transform provenance marker breaks the guard.
    mutated = script.replace("S4Vectors::metadata(dds)$qc_transform",
                             "S4Vectors::metadata(dds)$unrelated_transform", 1)
    assert mutated != script
    assert "S4Vectors::metadata(dds)$qc_transform" not in mutated
    # Mutation: removing explicit heatmap breaks would drop the degenerate-
    # distance fix and fail the heatmap guard.
    mutated_heatmap = script.replace("breaks=heatmap_breaks,", "", 1)
    assert mutated_heatmap != script and "breaks=heatmap_breaks" not in mutated_heatmap


@test
def multiqc_library_clean_config_helper():
    sys.path.insert(0, str(H.ROOT / "scripts"))
    script = H.ROOT / "scripts" / "multiqc_config_with_library.py"
    base = H.ROOT / "assets" / "multiqc_config.yml"
    with tempfile.TemporaryDirectory(prefix="chip-mqc-cfg-") as tmp:
        out1 = Path(tmp) / "single.yml"
        subprocess.run([sys.executable, str(script), "--base", str(base), "--out", str(out1),
                        "--libraries", "Lb"], check=True, capture_output=True, text=True)
        text1 = out1.read_text(encoding="utf-8")
        m = re.search(r"pattern: '(.+)'", text1)
        assert m, text1[-500:]
        pat = m.group(1).replace("''", "'")
        assert re.sub(pat, "", "S1_REP1.Lb_1_fastqc") == "S1_REP1_1_fastqc"
        assert re.sub(pat, "", "S1_REP1.Lb2_1_fastqc") == "S1_REP1.Lb2_1_fastqc"
        out2 = Path(tmp) / "multi.yml"
        subprocess.run([sys.executable, str(script), "--base", str(base), "--out", str(out2),
                        "--libraries", "Lb,Lb2"], check=True, capture_output=True, text=True)
        text2 = out2.read_text(encoding="utf-8")
        assert "type: regex" not in text2
        assert ".Lb" not in text2
        out3 = Path(tmp) / "custom.yml"
        subprocess.run([sys.executable, str(script), "--base", str(base), "--out", str(out3),
                        "--libraries", "u.1"], check=True, capture_output=True, text=True)
        assert r"\.u\.1(?=[._]|$)" in out3.read_text(encoding="utf-8")


def _norm_ws(text):
    return re.sub(r"\s+", " ", text)


def _assert_rejected(check, *args):
    try:
        check(*args)
    except AssertionError:
        return
    raise AssertionError("guard accepted state that should have been rejected")


@test
def fai_required_on_default_path_docs_and_plan_guard():
    readme = _read(H.ROOT / "README.md")
    main_text = _read(H.ROOT / "main.oxoflow")
    metadata = json.loads(_read(H.ROOT / "metadata.json"))

    def check(readme_text, metadata_obj, main_src):
        rn = _norm_ws(readme_text)
        for pat in (
            r"`?fai`?[^.]{0,100}only (?:needed|required)[^.]{0,100}make_star_index",
            r"`?fai`?[^.]{0,100}required only[^.]{0,100}make_star_index",
            r"FASTA index[^.]{0,80}only (?:needed|required)[^.]{0,80}make_star_index",
        ):
            assert not re.search(pat, rn, re.I), ("STAR-only fai claim", pat)
        # The stale claim that the Picard rules provide the default-path hard
        # input must stay rejected: fai is a hard input of non-optional
        # tracks::khmer/report::multiqc_workflow_summary, while the Picard
        # consumers are optional rules that also declare it.
        stale_picard = (
            r"(?:Picard|align::markduplicates)[^.;]{0,140}"
            r"(?:declare|declares|declared|is a|as a)[^.;]{0,60}hard input"
        )
        assert not re.search(stale_picard, rn, re.I), "stale Picard hard-input fai claim"
        assert not re.search(r"Picard reference rules", rn, re.I), (
            "stale quickstart Picard-only fai comment"
        )
        row = next((ln for ln in readme_text.splitlines() if ln.startswith("| `fai` |")), "")
        assert row, "README config table missing fai row"
        assert "required on the default path" in row.lower(), row
        assert "non-optional" in row.lower(), row
        assert "tracks::khmer" in row and "report::multiqc_workflow_summary" in row, row
        assert "optional" in row.lower(), row
        assert "align::markduplicates" in row and "filter::picard_collectmultiplemetrics" in row, row
        assert "make_star_index" in row, row
        assert not re.search(r"only\s+(?:needed|required)|required\s+only", row, re.I), row
        req_bullet = re.search(
            r"genome FASTA \(`fasta`\)[^.]*required on the default path[^.]*make_star_index",
            rn, re.I,
        )
        assert req_bullet, "requirements bullet must state fai is required on the default path"
        rb = req_bullet.group(0)
        assert "tracks::khmer" in rb and "report::multiqc_workflow_summary" in rb, rb
        assert "non-optional" in rb.lower() and "optional" in rb.lower(), rb
        assert "align::markduplicates" in rb and "filter::picard_collectmultiplemetrics" in rb, rb
        assert re.search(r"default `aligner = \"bwa\"`[^.]*`fai`", rn), (
            "default-path reference keys must include fai"
        )
        quick = re.search(
            r"Minimal one-IP-plus-control example:.*?```toml\n(.*?)```",
            readme_text, re.S,
        )
        assert quick, "quickstart TOML example missing"
        assert 'fai = "/data/ref/genome.fa.fai"' in quick.group(1), quick.group(1)
        assert "fai is required on the default path" in quick.group(1).lower(), quick.group(1)
        assert "tracks::khmer" in quick.group(1) and "report::multiqc_workflow_summary" in quick.group(1), quick.group(1)
        mn = _norm_ws(main_src)
        assert re.search(r"required on the default path.{0,300}fai\s*=", mn, re.I), (
            "main.oxoflow fai comment must state the default-path requirement"
        )
        assert "tracks::khmer" in mn and "report::multiqc_workflow_summary" in mn, (
            "main.oxoflow fai comment must name the non-optional hard-input consumers"
        )
        reqs = metadata_obj["installation"]["requirements"]
        fai_reqs = [r for r in reqs if re.search(r"\bfai\b", r)]
        assert len(fai_reqs) == 1, fai_reqs
        req = _norm_ws(fai_reqs[0])
        assert "required on the default path" in req.lower(), req
        assert "tracks::khmer" in req and "report::multiqc_workflow_summary" in req, req
        assert "non-optional" in req.lower() and "optional" in req.lower(), req
        assert "align::markduplicates" in req and "filter::picard_collectmultiplemetrics" in req, req
        assert "make_star_index" in req, req
        assert not re.search(r"only\s+(?:needed|required)|required\s+only", req, re.I), req
        assert not re.search(stale_picard, req, re.I), "metadata stale Picard hard-input claim"

    check(readme, metadata, main_text)

    # Mutations: each historical STAR-only claim must be rejected by the guard.
    cur_row = next(ln for ln in readme.splitlines() if ln.startswith("| `fai` |"))
    old_row = ('| `fai` | "test/fixtures/references/genome.fa.fai" | path; FASTA index '
               '(required only with `make_star_index=true`, or derive with `make_chrom_sizes=true`) |')
    assert old_row != cur_row
    _assert_rejected(check, readme.replace(cur_row, old_row, 1), metadata, main_text)
    old_bullet = "- genome FASTA (`fasta`; the FASTA index `fai` is only needed for\n  `make_star_index`)"
    bad_readme = re.sub(
        r"- genome FASTA \(`fasta`\) and its FASTA index.*?make_chrom_sizes = true`",
        old_bullet, readme, count=1, flags=re.S,
    )
    assert bad_readme != readme
    _assert_rejected(check, bad_readme, metadata, main_text)
    bad_meta = json.loads(json.dumps(metadata))
    for idx, req in enumerate(bad_meta["installation"]["requirements"]):
        if re.search(r"\bfai\b", req):
            bad_meta["installation"]["requirements"][idx] = (
                "genome FASTA (fasta; a FASTA index fai is only required with make_star_index)"
            )
    _assert_rejected(check, readme, bad_meta, main_text)
    # Mutation: the stale Picard-hard-input prose (README and metadata) must
    # be rejected as well.
    stale_picard_row = (
        '| `fai` | "test/fixtures/references/genome.fa.fai" | path; FASTA index; '
        '**required on the default path** (align::markduplicates and '
        'filter::picard_collectmultiplemetrics declare it as a hard input because '
        'both pass the reference FASTA to Picard, and make_star_index also uses it); '
        'derive with `make_chrom_sizes=true` |'
    )
    _assert_rejected(check, readme.replace(cur_row, stale_picard_row, 1), metadata, main_text)
    stale_quick = readme.replace(
        "optional Picard rules also declare it", "Picard reference rules", 1)
    assert stale_quick != readme
    _assert_rejected(check, stale_quick, metadata, main_text)
    bad_meta_picard = json.loads(json.dumps(metadata))
    for idx, req in enumerate(bad_meta_picard["installation"]["requirements"]):
        if re.search(r"\bfai\b", req):
            bad_meta_picard["installation"]["requirements"][idx] = (
                "genome FASTA (fasta) and its FASTA index (fai; required on the default "
                "path: align::markduplicates and filter::picard_collectmultiplemetrics "
                "declare it as a hard input, and make_star_index uses it; derive with "
                "make_chrom_sizes=true)"
            )
    _assert_rejected(check, readme, bad_meta_picard, main_text)

    # Execution and module contract: fai is a hard input of the non-optional
    # default-path rules, while the Picard rules are optional and also declare
    # it. A missing fai must fail the default dry-run.
    plan, _ = H.plan_dry_run()
    for name in ("tracks::khmer",
                 "report::multiqc_workflow_summary",
                 "align::markduplicates_S1_REP1",
                 "filter::picard_collectmultiplemetrics_S1_REP1"):
        rule = H.run_rule(plan, name)
        assert rule["status"] == "run", (name, rule["status"])
        assert any(p.endswith("genome.fa.fai") for p in rule["inputs_expanded"]), (
            name, rule["inputs_expanded"]
        )
    for mod_name, rule_name, is_optional in (
        ("tracks.oxoflow", "khmer", False),
        ("report.oxoflow", "multiqc_workflow_summary", False),
        ("alignment.oxoflow", "markduplicates", True),
        ("filter.oxoflow", "picard_collectmultiplemetrics", True),
    ):
        mod = _read(H.ROOT / "modules" / mod_name)
        block = mod.split('name = "%s"' % rule_name, 1)[1].split("[[rules]]", 1)[0]
        assert "config.fai" in block, (mod_name, rule_name)
        assert bool(re.search(r"(?m)^optional\s*=\s*true\s*$", block)) == is_optional, (
            mod_name, rule_name, is_optional)
    missing = "/nonexistent/chipseq-fai-guard/genome.fa.fai"
    data, proc = H.plan_dry_run(["--arg", "fai=" + missing], allow_rc=(1,))
    assert proc.returncode != 0, proc.stdout[:1000]
    assert missing in data.get("missing_inputs", []), data.get("missing_inputs")
    assert "does not exist" in proc.stderr, proc.stderr[-1000:]


@test
def fragment_size_noop_docs_and_command_usage_guard():
    readme = _read(H.ROOT / "README.md")
    main_text = _read(H.ROOT / "main.oxoflow")
    summary_py = _read(H.ROOT / "scripts" / "multiqc_workflow_summary.py")

    def check(readme_text, main_src, summary_src):
        m = re.search(r"(?m)^fragment_size\s*=\s*(\d+)\s*$", main_src)
        assert m and m.group(1) == "200", "main.oxoflow fragment_size default must be 200"
        row = next(
            (ln for ln in readme_text.splitlines() if ln.startswith("| `fragment_size` |")),
            "",
        )
        assert row, "README config table missing fragment_size row"
        cells = [c.strip() for c in row.strip("|").split("|")]
        assert cells[1] == "200", cells
        assert re.search(r"\bno-op\b|\bunused\b", row, re.I), row
        assert "paired-end" in row.lower(), row
        assert "0 = auto" not in row and "fragment size (bp)" not in row, row
        assert re.search(
            r'\(\s*"fragment_size"\s*,\s*"integer"\s*,\s*200\s*\)', summary_src
        ), "Workflow Summary schema default must match the port default 200"
        assert re.search(r"`fragment_size` is accepted but unused", readme_text), (
            "README known divergences must document fragment_size as unused"
        )

    check(readme, main_text, summary_py)

    cur_row = next(ln for ln in readme.splitlines() if ln.startswith("| `fragment_size` |"))
    old_row = "| `fragment_size` | 0 | int; fragment size (bp); 0 = auto |"
    assert old_row != cur_row
    _assert_rejected(
        check, readme.replace(cur_row, old_row, 1), main_text, summary_py
    )
    _assert_rejected(
        check, readme, main_text.replace("fragment_size = 200", "fragment_size = 0", 1),
        summary_py,
    )
    bad_summary = summary_py.replace(
        '("fragment_size", "integer", 200)', '("fragment_size", "integer", 0)', 1
    )
    assert bad_summary != summary_py
    _assert_rejected(check, readme, main_text, bad_summary)

    base, _ = H.plan_dry_run()
    base_rules = H.rule_map(base)
    frag_rules = sorted(
        n for n, r in base_rules.items() if "fragment_size" in (r.get("command") or "")
    )
    assert frag_rules == ["report::multiqc_workflow_summary"], frag_rules
    assert "--config fragment_size=200" in base_rules["report::multiqc_workflow_summary"]["command"]

    p300, _ = H.plan_dry_run(["--arg", "fragment_size=300"])
    r300 = H.rule_map(p300)
    changed = []
    for n in sorted(set(base_rules) | set(r300)):
        a, b = base_rules.get(n), r300.get(n)
        if a is None or b is None:
            changed.append((n, ["presence"]))
            continue
        fields = [
            f for f in ("status", "command", "inputs_expanded", "outputs_expanded")
            if a.get(f) != b.get(f)
        ]
        if fields:
            changed.append((n, fields))
    assert changed == [("report::multiqc_workflow_summary", ["command"])], changed
    assert "--config fragment_size=300" in r300["report::multiqc_workflow_summary"]["command"]

    # The Workflow Summary omits the upstream-default 200 and renders an override.
    script = H.ROOT / "scripts" / "multiqc_workflow_summary.py"
    with tempfile.TemporaryDirectory(prefix="chip-frag-") as tmp:
        out200 = Path(tmp) / "out200"
        subprocess.run(
            [sys.executable, str(script), "--out-dir", str(out200),
             "--engine-version", "0.38.0", "--config", "fragment_size=200"],
            check=True, capture_output=True, text=True,
        )
        text200 = (out200 / "workflow_summary_mqc.yaml").read_text(encoding="utf-8")
        assert "fragment_size" not in text200, text200
        out300 = Path(tmp) / "out300"
        subprocess.run(
            [sys.executable, str(script), "--out-dir", str(out300),
             "--engine-version", "0.38.0", "--config", "fragment_size=300"],
            check=True, capture_output=True, text=True,
        )
        text300 = (out300 / "workflow_summary_mqc.yaml").read_text(encoding="utf-8")
        assert "fragment_size" in text300 and "300" in text300, text300


@test
def skip_qc_documented_fastqc_alias_and_plan_contract():
    readme = _read(H.ROOT / "README.md")

    def check_row(text):
        row = next((ln for ln in text.splitlines() if ln.startswith("| `skip_qc` |")), "")
        assert row, "README config table missing skip_qc row"
        assert "fastqc" in row.lower(), row
        assert "skip_fastqc" in row, row
        assert re.search(r"fastqc-only|only gates (?:fastqc|the same)", row, re.I), row

    check_row(readme)
    cur_row = next(ln for ln in readme.splitlines() if ln.startswith("| `skip_qc` |"))
    old_row = ("| `skip_qc` | false | bool; skip this step (only its own producers are gated; "
               "downstream report consumers stay schedulable with surviving inputs) |")
    assert old_row != cur_row
    _assert_rejected(check_row, readme.replace(cur_row, old_row, 1))

    base, _ = H.plan_dry_run()
    sq, _ = H.plan_dry_run(["--arg", "skip_qc=true"])
    sf, _ = H.plan_dry_run(["--arg", "skip_fastqc=true"])

    def fields_map(plan):
        return {
            n: {f: r.get(f) for f in ("status", "command", "inputs_expanded", "outputs_expanded")}
            for n, r in H.rule_map(plan).items()
        }

    bm, qm, fm = fields_map(base), fields_map(sq), fields_map(sf)
    base_fastqc = [n for n in bm if n.startswith("qc::fastqc_library_")]
    assert len(base_fastqc) == 4, base_fastqc
    # skip_qc and skip_fastqc are identical for compute; only the summary
    # config string differs.
    for n in sorted(set(qm) | set(fm)):
        if n == "report::multiqc_workflow_summary":
            q, f = qm[n], fm[n]
            assert q["status"] == f["status"] == "run"
            assert q["inputs_expanded"] == f["inputs_expanded"]
            assert q["outputs_expanded"] == f["outputs_expanded"]
            assert "skip_qc=true" in q["command"] and "skip_fastqc=true" in f["command"]
        else:
            assert qm[n] == fm[n], (n, qm[n], fm[n])
    changed = [n for n in sorted(set(bm) | set(qm)) if bm.get(n) != qm.get(n)]
    assert set(changed) == set(base_fastqc) | {"report::multiqc_workflow_summary"}, changed
    for n in base_fastqc:
        assert qm[n]["status"] == "skip", (n, qm[n]["status"])
    for n in ("qc::trimgalore_library_Lb_S1_REP1", "filter::preseq_S1_REP1",
              "filter::phantompeakqualtools_S1_REP1",
              "tracks::deeptools_plotfingerprint_S1_REP1",
              "align::bwa_mem_library_Lb_S1_REP1", "report::multiqc"):
        assert qm[n]["status"] == "run" and qm[n] == bm[n], n


@test
def module_comments_have_no_internal_runtime_markers():
    marker_re = re.compile(
        r"(?i)\blive\b|\blive-caught\b|\bhost\b|\bcontainer\b|\bdocker\b|\bubuntu\b|"
        r"\bregistry\b|\bbiocontainers?\b|\bcgroup\b|\bstaged\b|\bHPC label\b|"
        r"\b3\.7G\b|mapped user"
    )

    def check(module_texts):
        bad = []
        for name, text in sorted(module_texts.items()):
            for lineno, line in enumerate(text.splitlines(), 1):
                if line.lstrip().startswith("#") and marker_re.search(line):
                    bad.append("%s:%d: %s" % (name, lineno, line.strip()))
        assert not bad, "internal runtime comments remain:\n" + "\n".join(bad)

    modules = {
        p.name: p.read_text(encoding="utf-8")
        for p in sorted((H.ROOT / "modules").glob("*.oxoflow"))
    }
    assert len(modules) >= 10, len(modules)
    check(modules)
    bad = dict(modules)
    bad["alignment.oxoflow"] += "\n# (live: exit 137 on a 3.7G box).\n"
    _assert_rejected(check, bad)
    bad2 = dict(modules)
    bad2["peaks.oxoflow"] += (
        "\n# nf-core/ubuntu was retired from Docker Hub (live: registry 'denied' on pull).\n"
    )
    _assert_rejected(check, bad2)


@test
def metadata_sync_helper_path_and_json_edges():
    script = H.ROOT / "scripts" / "check_metadata_sync.py"

    def run_sync(args=(), cwd=None):
        return subprocess.run(
            [sys.executable, str(script)] + list(args),
            cwd=str(cwd) if cwd is not None else str(H.ROOT),
            capture_output=True, text=True, timeout=60,
        )

    def write_workflow(path, meta_value, pair_ids=("S1",),
                       pairs=(("S1", "S1", ""),), quote='"', comment=""):
        q = quote
        pair_text = ""
        for pid, exp, ctl in pairs:
            pair_text += (
                "[[pairs]]\npair_id = %s%s%s\nexperiment = %s%s%s\n"
                % (q, pid, q, q, exp, q)
            )
            if ctl:
                pair_text += "control = %s%s%s\n" % (q, ctl, q)
            pair_text += "\n"
        path.write_text(
            "[workflow]\nmetadata_file = %s%s%s%s\n"
            "[config]\nmetadata_file = %s%s%s\n"
            "pair_ids = [%s]\n%s"
            % (q, meta_value, q, comment, q, meta_value, q,
               ", ".join("%s%s%s" % (q, p, q) for p in pair_ids),
               pair_text),
            encoding="utf-8",
        )

    with tempfile.TemporaryDirectory(prefix="chip-sync-") as tmp:
        # Default workflow still passes when invoked from an unrelated cwd.
        proc = run_sync(cwd=tmp)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)

        # Explicit relative argv resolves against CWD (not repo ROOT).
        case = Path(tmp) / "case"
        case.mkdir()
        (case / "meta.tsv").write_text("sample\tantibody\nS1\tH3K4me3\n", encoding="utf-8")
        write_workflow(case / "main.oxoflow", "meta.tsv")
        other = Path(tmp) / "other"
        other.mkdir()
        proc = run_sync(["../case/main.oxoflow"], cwd=other)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)

        # Single-quoted TOML literal values and inline comments are supported.
        single = Path(tmp) / "single"
        single.mkdir()
        (single / "meta.tsv").write_text("sample\tantibody\nS1\tH3K4me3\n", encoding="utf-8")
        wf_single = single / "main.oxoflow"
        write_workflow(wf_single, "meta.tsv", quote="'", comment="  # literal string")
        proc = run_sync([str(wf_single)], cwd=H.ROOT)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        wf_single.write_text(
            "[workflow]\nmetadata_file = 'meta.tsv'\n"
            "[config]\nmetadata_file = 'drift.tsv'\npair_ids = [\"S1\"]\n"
            "[[pairs]]\npair_id = \"S1\"\nexperiment = \"S1\"\n",
            encoding="utf-8",
        )
        proc = run_sync([str(wf_single)], cwd=H.ROOT)
        assert proc.returncode != 0 and "differ" in proc.stderr, proc.stderr

        # Missing workflow / malformed value / missing table fail cleanly.
        proc = run_sync(["does-not-exist.oxoflow"], cwd=tmp)
        assert proc.returncode != 0 and "workflow file does not exist" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr
        unquoted = Path(tmp) / "unquoted"
        unquoted.mkdir()
        wf_unquoted = unquoted / "main.oxoflow"
        wf_unquoted.write_text(
            "[workflow]\nmetadata_file = meta.tsv\n[config]\nmetadata_file = meta.tsv\n",
            encoding="utf-8",
        )
        proc = run_sync([str(wf_unquoted)], cwd=H.ROOT)
        assert proc.returncode != 0 and "failed to parse workflow file" in proc.stderr, proc.stderr
        assert "TOML parse error" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr
        missing_meta = Path(tmp) / "missingmeta"
        missing_meta.mkdir()
        wf_missing = missing_meta / "main.oxoflow"
        write_workflow(wf_missing, "absent.tsv")
        proc = run_sync([str(wf_missing)], cwd=H.ROOT)
        assert proc.returncode != 0 and "metadata_file does not exist" in proc.stderr, proc.stderr
        (missing_meta / "absent.tsv").write_text("sample\nS1\n", encoding="utf-8")
        proc = run_sync([str(wf_missing)], cwd=H.ROOT)
        assert proc.returncode != 0 and "no `antibody` column/key" in proc.stderr, proc.stderr

        # JSON must be a non-empty list of objects with sample + antibody keys,
        # matching metadata_antibodies.py and the engine loader.
        jcase = Path(tmp) / "json"
        jcase.mkdir()
        wf_json = jcase / "main.oxoflow"
        write_workflow(wf_json, "meta.json")

        def run_json(payload):
            (jcase / "meta.json").write_text(payload, encoding="utf-8")
            return run_sync([str(wf_json)], cwd=H.ROOT)

        proc = run_json('[{"sample": "S1", "antibody": "H3K4me3"}]')
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        for payload, needle in (
            ('{"sample": "S1", "antibody": "H3K4me3"}', "must be a list of objects"),
            ('["antibody"]', "is not an object"),
            ('["bad", {"sample": "S1", "antibody": "H3K4me3"}]', "is not an object"),
            ('[{"antibody": "H3K4me3"}]', "missing or empty `sample` key"),
            ('[{"sample": "S1"}]', "no `antibody` column/key"),
            ('[{"sample": "S1", "antibody": "H3K4me3"}, {"sample": "S1"}]',
             "duplicate sample id"),
            ('[{"sample": "S2", "antibody": "H3K4me3"}]',
             "extra [S2]"),
            ('[]', "is empty"),
            ('{bad json', "cannot read/parse JSON"),
        ):
            proc = run_json(payload)
            assert proc.returncode != 0, payload
            assert needle in proc.stderr, (payload, proc.stderr)
            assert "Traceback" not in proc.stderr, (payload, proc.stderr)
        for payload, needle in (
            ('[{"sample": "S1", "antibody": "\\ud800"}]', "surrogate"),
            ('[{"sample": "\\udfff", "antibody": "H3K4me3"}]', "surrogate"),
            ('[{"sample": "S1", "antibody": "H3K4me3", "\\ud800": "x"}]',
             "surrogate"),
            ('[{"sample": "S1", "antibody": "H3K4me3", '
             '"meta": ["\\ud800"]}]', "surrogate"),
            ('[{"sample": "S1", "antibody": "H3K4me3", "\\ud800": "a", '
             '"\\ud800": "b"}]', "duplicate key"),
        ):
            proc = run_json(payload)
            assert proc.returncode != 0, payload
            assert needle in proc.stderr, (payload, proc.stderr)
            assert "Traceback" not in proc.stderr, (payload, proc.stderr)


@test
def metadata_sync_roster_delimiter_and_utf8_guard():
    script = H.ROOT / "scripts" / "check_metadata_sync.py"
    antibodies_py = H.ROOT / "scripts" / "metadata_antibodies.py"

    def run_sync(args=(), cwd=None):
        return subprocess.run(
            [sys.executable, str(script)] + list(args),
            cwd=str(cwd) if cwd is not None else str(H.ROOT),
            capture_output=True, text=True, timeout=60,
        )

    def write_workflow(path, meta_name, pair_ids, pairs):
        pair_text = ""
        for pid, exp, ctl in pairs:
            pair_text += '[[pairs]]\npair_id = "%s"\nexperiment = "%s"\n' % (pid, exp)
            if ctl:
                pair_text += 'control = "%s"\n' % ctl
            pair_text += "\n"
        path.write_text(
            '[workflow]\nmetadata_file = "%s"\n'
            '[config]\nmetadata_file = "%s"\npair_ids = [%s]\n%s'
            % (meta_name, meta_name,
               ", ".join('"%s"' % p for p in pair_ids), pair_text),
            encoding="utf-8",
        )

    with tempfile.TemporaryDirectory(prefix="chip-sync-roster-") as tmp:
        root = Path(tmp)
        pairs = [("IP1", "IP1", "CTRL1"), ("CTRL1", "CTRL1", "")]
        wf = root / "main.oxoflow"
        write_workflow(wf, "samples.tsv", ["IP1", "CTRL1"], pairs)
        meta = root / "samples.tsv"

        meta.write_text("sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\n", encoding="utf-8")
        proc = run_sync([str(wf)], cwd=H.ROOT)
        assert proc.returncode == 0 and "cover 2 workflow pairs" in proc.stdout, (
            proc.stdout, proc.stderr
        )

        # Quickstart cohort + shipped fixture metadata: fail on missing/extra rows
        # (the engine emits META-009/META-011 warnings in this state).
        meta.write_text((H.ROOT / "test" / "fixtures" / "samples.tsv").read_text(encoding="utf-8"),
                        encoding="utf-8")
        proc = run_sync([str(wf)], cwd=H.ROOT)
        assert proc.returncode != 0, proc.stdout
        assert "uncovered [" in proc.stderr and "extra [" in proc.stderr, proc.stderr
        assert "IP1" in proc.stderr and "CTRL1" in proc.stderr and "S1_REP1" in proc.stderr, proc.stderr

        for content, needle in (
            ("sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\nEXTRA\t\n", "extra [EXTRA]"),
            ("sample\tantibody\nIP1\tH3K4me3\n", "uncovered ["),
            ("sample\tantibody\nIP1\tH3K4me3\nIP1\tH3K4me3\nCTRL1\t\n",
             "duplicate sample id"),
        ):
            meta.write_text(content, encoding="utf-8")
            proc = run_sync([str(wf)], cwd=H.ROOT)
            assert proc.returncode != 0 and needle in proc.stderr, (content, proc.stderr)
            if needle == "uncovered [":
                assert "CTRL1" in proc.stderr, proc.stderr

        # Delimiter selection matches metadata_antibodies.py: suffix first, so a
        # .tsv with a comma header and a .csv with a tab header both fail.
        for fname, bad_content, good_content in (
            ("samples.tsv", "sample,antibody\nIP1,H3K4me3\nCTRL1,\n",
             "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\n"),
            ("samples.csv", "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\n",
             "sample,antibody\nIP1,H3K4me3\nCTRL1,\n"),
        ):
            write_workflow(wf, fname, ["IP1", "CTRL1"], pairs)
            bad = root / ("bad_" + fname)
            bad.write_text(bad_content, encoding="utf-8")
            # Put the bad file under the expected name for the helper.
            (root / fname).write_text(bad_content, encoding="utf-8")
            proc = run_sync([str(wf)], cwd=H.ROOT)
            assert proc.returncode != 0 and "no `antibody` column/key" in proc.stderr, (
                fname, proc.stdout, proc.stderr
            )
            ab = subprocess.run(
                [sys.executable, str(antibodies_py), str(root / fname)],
                capture_output=True, text=True, timeout=60,
            )
            assert ab.returncode != 0 and "no 'antibody' header column" in ab.stderr, (
                fname, ab.stdout, ab.stderr
            )
            (root / fname).write_text(good_content, encoding="utf-8")
            proc = run_sync([str(wf)], cwd=H.ROOT)
            assert proc.returncode == 0 and "OK:" in proc.stdout, (
                fname, proc.stdout, proc.stderr
            )
            ab = subprocess.run(
                [sys.executable, str(antibodies_py), str(root / fname)],
                capture_output=True, text=True, timeout=60,
            )
            assert ab.returncode == 0 and "H3K4me3" in ab.stdout, (
                fname, ab.stdout, ab.stderr
            )

        # Engine-parity comment/blank handling: empty lines and lines starting
        # exactly with '#' are ignored by the engine and both helpers.
        write_workflow(wf, "samples.tsv", ["IP1", "CTRL1"], pairs)
        meta.write_bytes(
            b"\n# cohort\nsample\tantibody\n# note\nIP1\tH3K4me3\n\nCTRL1\t\"\"\n"
        )
        proc = run_sync([str(wf)], cwd=H.ROOT)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        # Indented comments / whitespace-only lines are records to the engine
        # and must not be silently accepted by either helper.
        for name, content in (
            ("indented.tsv", "  # note\nsample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n"),
            ("spaceblank.tsv", "   \nsample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n"),
        ):
            write_workflow(wf, "samples.tsv", ["IP1", "CTRL1"], pairs)
            (root / "samples.tsv").write_text(content, encoding="utf-8")
            proc = run_sync([str(wf)], cwd=H.ROOT)
            assert proc.returncode != 0, (name, content, proc.stdout, proc.stderr)
            ab = subprocess.run(
                [sys.executable, str(antibodies_py), str(root / "samples.tsv")],
                capture_output=True, text=True, timeout=60,
            )
            assert ab.returncode != 0, (name, ab.stdout, ab.stderr)

        # Extension dispatch is case-sensitive like the engine: .tsv/.txt/none
        # are tab, .csv is comma, unknown extensions are unsupported.
        tab_ok = "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n"
        comma_ok = "sample,antibody\nIP1,H3K4me3\nCTRL1,\"\"\n"
        for fname, content, should_pass in (
            ("samples", tab_ok, True),
            ("samples", comma_ok, False),
            ("samples.txt", tab_ok, True),
            ("samples.txt", comma_ok, False),
            ("samples.csv", comma_ok, True),
            ("samples.csv", tab_ok, False),
            ("samples.dat", tab_ok, False),
            ("samples.TSV", tab_ok, False),
        ):
            wf_ext = root / "ext.oxoflow"
            write_workflow(wf_ext, fname, ["IP1", "CTRL1"], pairs)
            (root / fname).write_text(content, encoding="utf-8")
            proc = run_sync([str(wf_ext)], cwd=H.ROOT)
            assert (proc.returncode == 0) == should_pass, (
                fname, should_pass, proc.stdout, proc.stderr
            )
            ab = subprocess.run(
                [sys.executable, str(antibodies_py), str(root / fname)],
                capture_output=True, text=True, timeout=60,
            )
            assert (ab.returncode == 0) == should_pass, (
                fname, should_pass, ab.stdout, ab.stderr
            )

        # Engine pair-coverage lookup: pair PAIR1 (experiment IP1, control
        # CTRL1) is covered by its pair_id row OR by IP1 + CTRL1 rows; both
        # are accepted, while missing control or extra ids fail closed.
        wf_cov = root / "cov.oxoflow"
        cov_pairs = [("PAIR1", "IP1", "CTRL1"), ("CTRL1", "CTRL1", "")]
        write_workflow(wf_cov, "samples.tsv", ["PAIR1", "CTRL1"], cov_pairs)
        for label, content, should_pass in (
            ("IP1+CTRL1", "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n", True),
            ("PAIR1+CTRL1", "sample\tantibody\nPAIR1\tH3K4me3\nCTRL1\t\"\"\n", True),
            ("PAIR1+IP1+CTRL1",
             "sample\tantibody\nPAIR1\tH3K4me3\nIP1\tH3K4me3\nCTRL1\t\"\"\n", True),
            ("IP1 only", "sample\tantibody\nIP1\tH3K4me3\n", False),
            ("PAIR1+IP1 no CTRL",
             "sample\tantibody\nPAIR1\tH3K4me3\nIP1\tH3K4me3\n", False),
            ("extra X",
             "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\nX\tH3K4me3\n", False),
        ):
            (root / "samples.tsv").write_text(content, encoding="utf-8")
            proc = run_sync([str(wf_cov)], cwd=H.ROOT)
            assert (proc.returncode == 0) == should_pass, (
                label, should_pass, proc.stdout, proc.stderr
            )

        # Invalid UTF-8 must fail with an actionable ERROR, not a traceback.
        write_workflow(wf, "samples.tsv", ["IP1", "CTRL1"], pairs)
        (root / "samples.tsv").write_bytes(b"sample\tanti\xffbody\nIP1\tH3K4me3\nCTRL1\t\n")
        proc = run_sync([str(wf)], cwd=H.ROOT)
        assert proc.returncode != 0, proc.stdout
        assert "ERROR: cannot read metadata_file" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr
        (root / "badworkflow.oxoflow").write_bytes(b"[workflow]\nmetadata_file = \"\xff\"\n")
        proc = run_sync([str(root / "badworkflow.oxoflow")], cwd=H.ROOT)
        assert proc.returncode != 0, proc.stdout
        assert "ERROR: cannot read workflow file" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr

        # multi_antibody = true with an antibody column but no non-empty values
        # fails closed (single-antibody tables may leave controls/values blank).
        meta.write_text("sample\tantibody\nIP1\t\nCTRL1\t\n", encoding="utf-8")
        proc = run_sync([str(wf)], cwd=H.ROOT)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        wf_multi = root / "multi.oxoflow"
        wf_multi.write_text(
            wf.read_text(encoding="utf-8").replace(
                "pair_ids = [", "multi_antibody = true\npair_ids = [", 1
            ),
            encoding="utf-8",
        )
        proc = run_sync([str(wf_multi)], cwd=H.ROOT)
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, proc.stderr


@test
def tool_version_claims_and_divergences_guard():
    readme = _read(H.ROOT / "README.md")
    metadata = json.loads(_read(H.ROOT / "metadata.json"))
    envs = {p.name: _read(p) for p in sorted((H.ROOT / "envs").glob("*.yaml"))}

    def check(readme_text, metadata_obj, env_texts):
        rn = _norm_ws(readme_text)
        assert not re.search(r"same tool versions", rn, re.I), "README still claims same tool versions"
        assert not re.search(r"same tool versions", metadata_obj["description"], re.I), (
            "metadata description still claims same tool versions"
        )
        assert re.search(r"Fidelity", readme_text) and re.search(r"Known divergences", readme_text)
        for needle in (
            "Pinned tool versions differ", "bwa 0.7.17", "0.7.18", "samtools 1.17",
            "1.20", "1.15.1", "preseq 3.2.0", "3.1.2", "r-base 4.3.3", "4.3.3",
            "cutadapt", "pigz", "samtools=1.10", "ubuntu:20.04", "sed=4.7",
        ):
            assert needle.lower() in rn.lower(), needle
        for name, needles in (
            ("bwa-mem.yaml", ("bwa=0.7.17", "samtools=1.17", "htslib=1.17")),
            ("bwa-index.yaml", ("bwa=0.7.18",)),
            ("samtools-1.20.yaml", ("samtools=1.20", "htslib=1.20")),
            ("chromap-samtools.yaml", ("samtools=1.20", "htslib=1.20")),
            ("samtools-1.17.yaml", ("samtools=1.17", "htslib=1.17")),
            ("picard-samtools.yaml", ("samtools=1.17", "htslib=1.17")),
            ("bamtools-samtools.yaml", ("samtools=1.17", "htslib=1.17")),
            ("pysam.yaml", ("samtools=1.17", "htslib=1.17")),
            ("bedtools-samtools.yaml", ("samtools=1.17", "htslib=1.17")),
            ("bowtie2-samtools.yaml", ("samtools=1.18", "htslib=1.18")),
            ("preseq.yaml", ("preseq=3.2.0",)),
            ("r-ppq.yaml", ("r-base=4.3.3", "gawk=5.1")),
            ("trim-galore.yaml", ("trim-galore=0.6.7", "cutadapt=3.4")),
        ):
            for needle in needles:
                assert needle in env_texts[name], (name, needle)
        for row_start, upstream_note in (
            ("| BWA_MEM |", "upstream 0.7.18 / 1.20"),
            ("| BAM_SORT_STATS_SAMTOOLS (library", "upstream 1.20"),
            ("| BAM_MARKDUPLICATES_PICARD", "upstream samtools 1.20"),
            ("| BAM_FILTER_BAMTOOLS → BAMTOOLS_FILTER", "upstream 1.15.1"),
            ("| BAM_REMOVE_ORPHANS", "upstream 1.15.1"),
            ("| PRESEQ_LCEXTRAP", "upstream 3.1.2"),
            ("| FRIP_SCORE", "upstream 1.15.1"),
            ("| MULTIQC_CUSTOM_PHANTOM_PEAK_QUALTOOLS", "4.3.3"),
            ("| PHANTOM_PEAK_QUALTOOLS", "r-base not separately pinned"),
        ):
            row = next((ln for ln in readme_text.splitlines() if ln.startswith(row_start)), "")
            assert row and upstream_note in row, (row_start, upstream_note, row[:160])
        # Wording nit: scripts import four R libraries (+ r-base); PHANTOM is
        # not a divergence (upstream pins the same phantompeakqualtools=1.2.2).
        imports = set()
        for rel in ("scripts/plot_macs3_qc.r", "scripts/plot_homer_annotatepeaks.r"):
            imports.update(re.findall(
                r"library\(([A-Za-z0-9_.]+)\)", _read(H.ROOT / rel)
            ))
        assert imports == {"optparse", "ggplot2", "reshape2", "scales"}, imports
        assert "four R packages their scripts import" in rn
        assert "five R packages" not in rn
        assert "`PHANTOM_PEAK_QUALTOOLS` installs" not in readme_text

    check(readme, metadata, envs)

    old_readme = readme.replace(
        "equivalent analysis steps with pinned conda environments",
        "same tool versions and equivalent analysis steps", 1,
    )
    assert old_readme != readme
    _assert_rejected(check, old_readme, metadata, envs)
    bad_meta = json.loads(json.dumps(metadata))
    bad_meta["description"] = bad_meta["description"].replace(
        "Equivalent analysis steps with pinned conda environments",
        "Same tool versions and equivalent analysis steps", 1,
    )
    assert "Same tool versions" in bad_meta["description"]
    _assert_rejected(check, readme, bad_meta, envs)
    bad_envs = dict(envs)
    bad_envs["preseq.yaml"] = bad_envs["preseq.yaml"].replace("preseq=3.2.0", "preseq=3.1.2")
    _assert_rejected(check, readme, metadata, bad_envs)
    bad_envs2 = dict(envs)
    bad_envs2["r-ppq.yaml"] = bad_envs2["r-ppq.yaml"].replace("r-base=4.3.3", "r-base=3.5.1")
    _assert_rejected(check, readme, metadata, bad_envs2)
    bad_envs3 = dict(envs)
    bad_envs3["trim-galore.yaml"] = bad_envs3["trim-galore.yaml"].replace("cutadapt=3.4", "cutadapt")
    _assert_rejected(check, readme, metadata, bad_envs3)


@test
def quickstart_metadata_recipe_and_roster_guard():
    readme = _read(H.ROOT / "README.md")
    main_src = _read(H.ROOT / "main.oxoflow")
    metadata = json.loads(_read(H.ROOT / "metadata.json"))

    def check(readme_text, main_text, metadata_obj):
        rn = _norm_ws(readme_text)
        quick = re.search(
            r"Minimal one-IP-plus-control example:.*?```toml\n(.*?)```",
            readme_text, re.S,
        )
        assert quick, "quickstart TOML example missing"
        block = quick.group(1)
        assert "metadata_file = \"/data/project/samples.tsv\"" in block
        assert block.count("metadata_file = \"/data/project/samples.tsv\"") == 2, block
        assert "[workflow]" in block and "[config]" in block
        assert 'pair_ids = ["IP1", "CTRL1"]' in block
        samples = re.search(
            r"for\s+this(?:\s+single-antibody)?\s+cohort\):.*?```text\n(.*?)```",
            readme_text, re.S,
        )
        assert samples, "quickstart samples.tsv example missing"
        slines = [ln for ln in samples.group(1).splitlines() if ln.strip()]
        assert slines[0].split("\t")[:2] == ["sample", "antibody"], slines
        assert slines[1].split("\t")[:2] == ["IP1", "H3K4me3"], slines
        assert slines[2].split("\t")[0] == "CTRL1", slines
        assert re.search(
            r"sample metadata table \(`metadata_file`\).*?required for every run",
            rn, re.I,
        ), "requirements must state metadata_file is required for every run"
        row = next((ln for ln in readme_text.splitlines()
                    if ln.startswith("| `metadata_file` |")), "")
        assert row and "required for every run" in row.lower(), row
        assert "multi_antibody=false" in row and "META-009" in row and "META-011" in row
        assert not re.search(r"inert when", rn, re.I), "README still calls metadata_file inert"
        assert "without a metadata table" not in rn, "README claims metadata-free single-antibody path"
        assert not re.search(r"inert when", main_text, re.I), "main.oxoflow still calls metadata_file inert"
        assert "required for every run" in main_text.lower()
        assert "without a metadata table" not in main_text
        assert "a TSV whose" not in main_text
        reqs = " ".join(metadata_obj["installation"]["requirements"])
        assert "metadata_file" in reqs and "required for every run" in reqs.lower(), reqs
        # Engine row misses/extras are warnings (and can drop samples from
        # multi-antibody grouping); only check_metadata_sync is fail-closed.
        assert "failing closed when the `antibody` column/key, JSON `sample` key, or required sample rows are missing" not in rn
        assert "missing/extra sample rows only warn" in rn.lower(), "docs must state engine only warns on row misses"
        assert "may silently drop" in rn and "check_metadata_sync.py" in rn
        assert "fail-closed preflight" in rn
        assert "missing replicate row" in rn and "by itself" in rn
        assert "missing/empty table" not in rn, "docs must distinguish missing/zero-column tables from row misses"
        assert "varies with profile resolution" not in rn
        assert "non-empty `pair_id` and `experiment`" not in rn
        assert 'experiment = ""' in rn
        assert "check_metadata_sync.py --profile multi_antibody" in readme_text
        assert "does not apply profile overrides" in rn
        assert "NAME.oxoflow" in rn and 'profile_mode = "fill"' in rn
        assert "duplicate keys" in rn
        assert "Rows match the `[[pairs]]`" in rn
        assert "Rows match `pair_ids`/" not in rn
        assert "strict UTF-8 without BOM" in rn
        assert "rejects null values" in rn
        assert "conservative fail-closed subset" in rn
        assert "TOML 1.0 subset" in rn
        assert "nesting deeper than 64 levels" in rn
        assert "floating-point" in rn
        assert "TOML 1.1/permissive forms" in rn
        assert "engine is canonical" in rn
        assert "strict TOML parser parity" not in rn
        assert "conservative fail-closed subset" in reqs
        assert "engine is the canonical validator" in reqs
        cm = _read(H.ROOT / "modules" / "consensus_multi.oxoflow")
        assert "TSV/CSV" in cm and "JSON" in cm, cm[:600]
        assert "no-sheet" not in cm and "a TSV whose" not in cm

    check(readme, main_src, metadata)

    old_quick = re.sub(
        r'\[workflow\]\nmetadata_file = "/data/project/samples\.tsv"\n\n'
        r'\[config\]', "[config]", readme, count=1,
    )
    old_quick = old_quick.replace(
        '# Mirror [workflow] metadata_file (required even when multi_antibody = false)\n'
        'metadata_file = "/data/project/samples.tsv"\n', "", 1,
    )
    assert old_quick != readme
    _assert_rejected(check, old_quick, main_src, metadata)
    bad_readme = readme.replace("required for every run", "inert when multi_antibody = false", 1)
    _assert_rejected(check, bad_readme, main_src, metadata)
    bad_main = main_src.replace("Required for EVERY run", "inert when multi_antibody = false", 1)
    assert bad_main != main_src
    _assert_rejected(check, readme, bad_main, metadata)

    # Executed quickstart cohort: matching metadata passes sync + dry-run with
    # zero META warnings; the shipped fixture table is rejected and warns.
    import shutil
    with tempfile.TemporaryDirectory(prefix="chip-quickstart-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        for name in ("envs", "profiles"):
            (ws / name).symlink_to(H.ROOT / name, target_is_directory=True)
        raw = ws / "test" / "fixtures" / "raw"
        for pair in ("IP1", "CTRL1"):
            for read in (1, 2):
                H.write_fastq_gz(raw / ("%s.Lb_R%d.fastq.gz" % (pair, read)), ["r1", "r2"])
        (ws / "samples.tsv").write_text(
            "# cohort\n\nsample\tantibody\n# IP\nIP1\tH3K4me3\n# control\nCTRL1\t\"\"\n",
            encoding="utf-8",
        )
        text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        text = text.replace(
            'pair_ids = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"]',
            'pair_ids = ["IP1", "CTRL1"]', 1,
        )
        text = text.replace('ip_ids = ["S1_REP1", "S1_REP2"]', 'ip_ids = ["IP1"]', 1)
        new_pairs = (
            "# ---------------------------------------------------------------------------\n"
            "# Sample pairs. pair_id names the sample (meta.id), experiment is the\n"
            "# ChIP/experiment sample and control the matching input sample.\n"
            "# ---------------------------------------------------------------------------\n"
            '[[pairs]]\npair_id = "IP1"\nexperiment = "IP1"\ncontrol = "CTRL1"\n\n'
            '[[pairs]]\npair_id = "CTRL1"\nexperiment = "CTRL1"\n\n'
        )
        text = re.sub(
            r"# -+\n# Sample pairs\..*?(?=# -+\n# Rule fragments)",
            new_pairs, text, flags=re.S,
        )
        text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.tsv"', text,
        )
        (ws / "main.oxoflow").write_text(text, encoding="utf-8")

        sync = [sys.executable, str(H.ROOT / "scripts" / "check_metadata_sync.py"),
                "main.oxoflow"]
        proc = subprocess.run(sync, cwd=str(ws), capture_output=True, text=True, timeout=60)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)

        proc = subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"],
            cwd=str(ws), capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-2000:]
        assert "META-009" not in proc.stderr and "META-011" not in proc.stderr, proc.stderr
        plan = json.loads(proc.stdout)
        assert plan.get("missing_inputs") == [], plan.get("missing_inputs")

        (ws / "samples.tsv").write_text(
            (H.ROOT / "test" / "fixtures" / "samples.tsv").read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        proc = subprocess.run(sync, cwd=str(ws), capture_output=True, text=True, timeout=60)
        assert proc.returncode != 0 and "does not cover workflow pairs" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        proc = subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"],
            cwd=str(ws), capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-2000:]
        assert "META-009" in proc.stderr and "META-011" in proc.stderr, proc.stderr


def _md_cells(line):
    s = line.strip()
    assert s.startswith("|") and s.endswith("|"), line
    inner = s[1:-1]
    cells = []
    cur = []
    i = 0
    while i < len(inner):
        ch = inner[i]
        if ch == "\\" and i + 1 < len(inner):
            cur.append(ch)
            cur.append(inner[i + 1])
            i += 2
            continue
        if ch == "|":
            cells.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
        i += 1
    cells.append("".join(cur).strip())
    return cells


def _check_markdown_tables(text):
    lines = text.splitlines()
    violations = []
    tables = 0
    in_fence = False
    i = 0
    while i < len(lines):
        stripped = lines[i].lstrip()
        if stripped.startswith("```"):
            in_fence = not in_fence
            i += 1
            continue
        if not in_fence and stripped.startswith("|"):
            start = i
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                i += 1
            block = lines[start:i]
            tables += 1
            try:
                rows = [_md_cells(ln) for ln in block]
            except AssertionError as exc:
                violations.append("line %d: %s" % (start + 1, exc))
                continue
            if len(rows) < 2:
                violations.append("line %d: table has no separator row" % (start + 1))
                continue
            cols = len(rows[0])
            for offset, row in enumerate(rows):
                if len(row) != cols:
                    violations.append(
                        "line %d: %d cells (expected %d)"
                        % (start + offset + 1, len(row), cols)
                    )
            if not all(
                re.match(r"^:?-{3,}:?$", cell.replace(" ", ""))
                for cell in rows[1]
            ):
                violations.append("line %d: bad separator row" % (start + 2))
        else:
            i += 1
    if violations:
        raise AssertionError("markdown table violations:\n" + "\n".join(violations))
    return tables


@test
def markdown_tables_well_formed_guard():
    readme = _read(H.ROOT / "README.md")
    tables = _check_markdown_tables(readme)
    assert tables >= 5, tables
    lines = readme.splitlines()
    bed = [ln for ln in lines if ln.startswith("| BEDTOOLS_GENOMECOV |")]
    ucsc = [ln for ln in lines if ln.startswith("| UCSC_BEDGRAPHTOBIGWIG |")]
    assert len(bed) == 1 and len(ucsc) == 1, (bed, ucsc)
    assert len(_md_cells(bed[0])) == 4, _md_cells(bed[0])
    assert len(_md_cells(ucsc[0])) == 4, _md_cells(ucsc[0])
    bad_table = (
        "| a | b | c | d |\n"
        "|---|---|---|---|\n"
        "| x | y | z | w || e | f | g | h |\n"
    )
    _assert_rejected(_check_markdown_tables, bad_table)
    merged = readme.replace(
        bed[0] + "\n" + ucsc[0] + "\n",
        bed[0] + "|" + ucsc[0] + "\n",
        1,
    )
    assert merged != readme
    _assert_rejected(_check_markdown_tables, merged)


@test
def metadata_json_engine_behavior_guard():
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-json-parity-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        for name in ("envs", "profiles"):
            (ws / name).symlink_to(H.ROOT / name, target_is_directory=True)
        raw = ws / "test" / "fixtures" / "raw"
        for pair in ("IP1", "CTRL1"):
            for read in (1, 2):
                H.write_fastq_gz(raw / ("%s.Lb_R%d.fastq.gz" % (pair, read)),
                                 ["r1", "r2"])
        orig_main = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")

        def write_main(meta_name, missing_experiment=False, empty_experiment_pair=None):
            text = orig_main
            text = text.replace(
                'pair_ids = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"]',
                'pair_ids = ["IP1", "CTRL1"]', 1,
            )
            text = text.replace('ip_ids = ["S1_REP1", "S1_REP2"]', 'ip_ids = ["IP1"]', 1)
            exp_ip1 = '""' if empty_experiment_pair == "IP1" else '"IP1"'
            exp_ctrl1 = '""' if empty_experiment_pair == "CTRL1" else '"CTRL1"'
            ctrl_exp_line = "" if missing_experiment else (
                "experiment = %s\n" % exp_ctrl1
            )
            new_pairs = (
                "# ---------------------------------------------------------------------------\n"
                "# Sample pairs.\n"
                "# ---------------------------------------------------------------------------\n"
                '[[pairs]]\npair_id = "IP1"\nexperiment = %s\n'
                'control = "CTRL1"\n\n'
                '[[pairs]]\npair_id = "CTRL1"\n%s\n'
                % (exp_ip1, ctrl_exp_line)
            )
            text = re.sub(
                r"# -+\n# Sample pairs\..*?(?=# -+\n# Rule fragments)",
                new_pairs, text, flags=re.S,
            )
            text = re.sub(
                r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
                'metadata_file = "%s"' % meta_name, text,
            )
            (ws / "main.oxoflow").write_text(text, encoding="utf-8")

        sync_cmd = [sys.executable, str(H.ROOT / "scripts" / "check_metadata_sync.py"),
                    "main.oxoflow"]
        ab_script = str(H.ROOT / "scripts" / "metadata_antibodies.py")

        def run_sync():
            return subprocess.run(sync_cmd, cwd=str(ws), capture_output=True,
                                  text=True, timeout=60)

        def run_ab(path):
            return subprocess.run(
                [sys.executable, ab_script, str(path)], cwd=str(ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_engine():
            return subprocess.run(
                [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"],
                cwd=str(ws), capture_output=True, text=True, timeout=180,
            )

        valid = [{"sample": "IP1", "antibody": "H3K4me3"},
                 {"sample": "CTRL1", "antibody": ""}]
        write_main("samples.json")
        json_bytes = json.dumps(valid).encode("utf-8")

        def nested_json(depth):
            meta = "[" * depth + "1" + "]" * depth
            return (
                '[{"sample": "IP1", "antibody": "H3K4me3", "meta": %s},'
                ' {"sample": "CTRL1", "antibody": ""}]' % meta
            ).encode("utf-8")

        cases = (
            ("valid", json_bytes, True, None),
            ("valid_surrogate_pair_extra",
             b'[{"sample": "IP1", "antibody": "H3K4me3",'
             b' "note": "\\ud83d\\ude00"},'
             b' {"sample": "CTRL1", "antibody": ""}]', True, None),
            ("nested_json_32", nested_json(32), True, None),
            ("bom", b"\xef\xbb\xbf" + json_bytes, False, "bom"),
            ("null_antibody", json.dumps(
                [{"sample": "IP1", "antibody": "H3K4me3"},
                 {"sample": "CTRL1", "antibody": None}]).encode(), False, "null"),
            ("null_extra_field", json.dumps(
                [{"sample": "IP1", "antibody": "H3K4me3", "note": None},
                 {"sample": "CTRL1", "antibody": ""}]).encode(), False, "null"),
            ("nested_null", json.dumps(
                [{"sample": "IP1", "antibody": "H3K4me3",
                  "meta": {"note": None}},
                 {"sample": "CTRL1", "antibody": ""}]).encode(), False, "null"),
            ("null_sample", json.dumps(
                [{"sample": None, "antibody": "H3K4me3"}]).encode(), False, "null"),
            ("duplicate_key",
             b'[{"sample": "IP1", "sample": "IP1", "antibody": "H3K4me3"},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "duplicate"),
            ("lone_surrogate_antibody",
             b'[{"sample": "IP1", "antibody": "\\ud800"},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "surrogate"),
            ("lone_surrogate_sample",
             b'[{"sample": "\\ud800", "antibody": "H3K4me3"},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "surrogate"),
            ("lone_surrogate_nested",
             b'[{"sample": "IP1", "antibody": "H3K4me3",'
             b' "meta": {"note": "\\udfff"}},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "surrogate"),
            ("lone_surrogate_key",
             b'[{"sample": "IP1", "antibody": "H3K4me3", "\\ud800": "x"},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "surrogate"),
            ("empty_list", b"[]", False, "empty"),
            ("deep_json_128", nested_json(128), False, "depth"),
            ("deep_json_600", nested_json(600), False, "depth"),
            ("deep_json_1200", nested_json(1200), False, "depth"),
            ("json_float_overflow",
             b'[{"sample": "IP1", "antibody": "H3K4me3", "note": 1e400},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "number"),
            ("json_int_out_of_range",
             b'[{"sample": "IP1", "antibody": "H3K4me3",'
             b' "note": 9223372036854775808},'
             b' {"sample": "CTRL1", "antibody": ""}]', False, "number"),
        )
        for label, payload, should_pass, kind in cases:
            path = ws / "samples.json"
            path.write_bytes(payload)
            engine = run_engine()
            sync = run_sync()
            ab = run_ab(path)
            if should_pass:
                assert engine.returncode == 0, (label, engine.stderr[-1500:])
                assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
                assert sync.returncode == 0 and "OK:" in sync.stdout, (label, sync.stdout, sync.stderr)
                assert ab.returncode == 0 and "H3K4me3" in ab.stdout, (label, ab.stdout, ab.stderr)
            else:
                assert engine.returncode != 0, (label, engine.stdout[:500])
                assert sync.returncode != 0, (label, sync.stdout, sync.stderr)
                assert ab.returncode != 0, (label, ab.stdout, ab.stderr)
                assert "Traceback" not in sync.stderr, (label, sync.stderr)
                assert "Traceback" not in ab.stderr, (label, ab.stderr)
                if kind == "bom":
                    assert "invalid JSON metadata file" in engine.stderr, engine.stderr[-1200:]
                    assert "BOM" in sync.stderr and "BOM" in ab.stderr, (sync.stderr, ab.stderr)
                elif kind == "duplicate":
                    assert "duplicate key" in engine.stderr and "sample" in engine.stderr, engine.stderr[-1200:]
                    assert "duplicate key" in sync.stderr and "sample" in sync.stderr, sync.stderr
                    assert "duplicate key" in ab.stderr and "sample" in ab.stderr, ab.stderr
                elif kind == "surrogate":
                    assert "invalid JSON metadata file" in engine.stderr, engine.stderr[-1200:]
                    assert "surrogate" in sync.stderr, (label, sync.stderr)
                    assert "surrogate" in ab.stderr, (label, ab.stderr)
                elif kind == "empty":
                    assert sync.returncode != 0 and "is empty" in sync.stderr, sync.stderr
                    assert ab.returncode != 0 and "is empty" in ab.stderr, ab.stderr
                    assert "validation error" in engine.stderr or "antibody" in engine.stderr, engine.stderr[-1200:]
                elif kind == "depth":
                    assert "nesting exceeds helper limit" in sync.stderr, (
                        label, sync.stderr
                    )
                    assert "nesting exceeds helper limit" in ab.stderr, (
                        label, ab.stderr
                    )
                    assert "invalid JSON metadata file" in engine.stderr, (
                        label, engine.stderr[-1200:]
                    )
                elif kind == "number":
                    assert (
                        "outside signed 64-bit range" in sync.stderr
                        or "non-finite JSON number" in sync.stderr
                    ), (label, sync.stderr)
                    assert (
                        "outside signed 64-bit range" in ab.stderr
                        or "non-finite JSON number" in ab.stderr
                    ), (label, ab.stderr)
                    assert "invalid JSON metadata file" in engine.stderr, (
                        label, engine.stderr[-1200:]
                    )
                else:
                    assert "null" in engine.stderr, engine.stderr[-1200:]
                    assert "null" in sync.stderr and "null" in ab.stderr, (sync.stderr, ab.stderr)

        # TSV UTF-8 BOM is accepted by engine and both helpers.
        write_main("samples.tsv")
        tsv = ws / "samples.tsv"
        tsv.write_bytes(
            b"\xef\xbb\xbfsample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n"
        )
        engine = run_engine()
        sync = run_sync()
        ab = run_ab(tsv)
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        assert sync.returncode == 0 and "OK:" in sync.stdout, (sync.stdout, sync.stderr)
        assert ab.returncode == 0 and "H3K4me3" in ab.stdout, (ab.stdout, ab.stderr)

        # Tabular comments/blank lines are accepted by engine and helpers.
        tsv.write_text(
            "\n# cohort\nsample\tantibody\n# note\nIP1\tH3K4me3\n\nCTRL1\t\"\"\n",
            encoding="utf-8",
        )
        engine = run_engine()
        sync = run_sync()
        ab = run_ab(tsv)
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        assert sync.returncode == 0 and "OK:" in sync.stdout, (sync.stdout, sync.stderr)
        assert ab.returncode == 0 and "H3K4me3" in ab.stdout, (ab.stdout, ab.stderr)

        # Unknown extension: engine reports unsupported format; helpers reject.
        write_main("samples.dat")
        dat = ws / "samples.dat"
        dat.write_text("sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n", encoding="utf-8")
        engine = run_engine()
        sync = run_sync()
        ab = run_ab(dat)
        assert engine.returncode != 0 and "unsupported metadata file format" in engine.stderr, (
            engine.stderr[-1200:]
        )
        assert sync.returncode != 0 and "unsupported extension" in sync.stderr, sync.stderr
        assert ab.returncode != 0 and "unsupported extension" in ab.stderr, ab.stderr

        # Header-only TSV: engine rejects at metadata-column validation; helpers
        # fail closed too.
        write_main("samples.tsv")
        tsv.write_text("sample\tantibody\n", encoding="utf-8")
        engine = run_engine()
        sync = run_sync()
        ab = run_ab(tsv)
        assert engine.returncode != 0 and (
            "antibody" in engine.stderr or "validation error" in engine.stderr
        ), engine.stderr[-1200:]
        assert sync.returncode != 0, (sync.stdout, sync.stderr)
        assert ab.returncode != 0, (ab.stdout, ab.stderr)

        # Engine requires an experiment field in every [[pairs]] block; helper
        # must reject the same malformed workflow.
        write_main("samples.tsv", missing_experiment=True)
        engine = run_engine()
        sync = run_sync()
        assert engine.returncode != 0 and "experiment" in engine.stderr, engine.stderr[-1200:]
        assert sync.returncode != 0 and "experiment" in sync.stderr, (sync.stdout, sync.stderr)

        # Engine accepts an empty experiment string (field presence required);
        # helper must accept both an IP pair and a control-only pair with "".
        tsv.write_text(
            "sample\tantibody\nIP1\tH3K4me3\nCTRL1\t\"\"\n", encoding="utf-8"
        )
        for pair in ("IP1", "CTRL1"):
            write_main("samples.tsv", empty_experiment_pair=pair)
            engine = run_engine()
            sync = run_sync()
            assert engine.returncode == 0, (pair, engine.stderr[-1500:])
            assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
            assert sync.returncode == 0 and "OK:" in sync.stdout, (
                pair, sync.stdout, sync.stderr
            )


@test
def metadata_json_antibody_types_guard():
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-ab-types-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        base_text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.json"', base_text,
        )
        (ws / "main.oxoflow").write_text(base_text, encoding="utf-8")
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        json_path = ws / "samples.json"
        sync_script = H.ROOT / "scripts" / "check_metadata_sync.py"
        ab_script = H.ROOT / "scripts" / "metadata_antibodies.py"

        def write_rows(value):
            rows = [
                {"sample": sample, "antibody": (value if idx < 2 else "")}
                for idx, sample in enumerate(samples)
            ]
            json_path.write_text(json.dumps(rows), encoding="utf-8")

        def write_raw_rows(raw_antibody):
            rows = [
                '{"sample": "%s", "antibody": %s}'
                % (sample, raw_antibody if idx < 2 else '""')
                for idx, sample in enumerate(samples)
            ]
            json_path.write_text("[" + ", ".join(rows) + "]", encoding="utf-8")

        def run_sync(args):
            return subprocess.run(
                [sys.executable, str(sync_script)] + list(args), cwd=str(ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_ab():
            return subprocess.run(
                [sys.executable, str(ab_script), str(json_path)], cwd=str(ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_engine(profile="multi_antibody"):
            cmd = [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"]
            if profile is not None:
                cmd += ["--profile", profile]
            return subprocess.run(
                cmd, cwd=str(ws), capture_output=True, text=True, timeout=180,
            )

        def consensus_paths(proc):
            plan = json.loads(proc.stdout)
            paths = set()
            for rule in plan["plan"]:
                match = re.search(
                    r"CONS=results/.*/consensus/([^\n]+)", rule.get("command", "")
                )
                if match:
                    paths.add(match.group(1))
            return paths

        # Engine-observed scalar formatting: booleans are lowercase
        # true/false and integers are decimal, matching both helpers.
        scalars = (
            (True, "true"),
            (False, "false"),
            (123, "123"),
            (0, "0"),
            (-5, "-5"),
        )
        for value, expected in scalars:
            write_rows(value)
            ab = run_ab()
            assert ab.returncode == 0 and ab.stdout.strip() == expected, (
                value, ab.stdout, ab.stderr
            )
            sync = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
            assert sync.returncode == 0 and "OK:" in sync.stdout, (
                value, sync.stdout, sync.stderr
            )
            engine = run_engine()
            assert engine.returncode == 0, (value, engine.stderr[-1500:])
            assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
            paths = consensus_paths(engine)
            assert expected in paths, (value, expected, sorted(paths)[:5])

        # JSON floats are accepted by the engine but rejected conservatively
        # by both helpers (engine float text formatting can differ from
        # Python, e.g. 9.999999999999999e20; canonical validation is engine).
        for value in (1.5, 0.0, -0.0, 1e-5, 1e20, 9.999999999999999e20,
                      1.2345678901234567):
            write_rows(value)
            ab = run_ab()
            assert ab.returncode != 0 and "antibody" in ab.stderr, (
                value, ab.stdout, ab.stderr
            )
            assert "floating-point" in ab.stderr, (value, ab.stderr)
            assert "Traceback" not in ab.stderr, (value, ab.stderr)
            sync = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
            assert sync.returncode != 0 and "antibody" in sync.stderr, (
                value, sync.stdout, sync.stderr
            )
            assert "floating-point" in sync.stderr, (value, sync.stderr)
            assert "Traceback" not in sync.stderr, (value, sync.stderr)
            engine = run_engine()
            assert engine.returncode == 0, (value, engine.stderr[-1500:])
            assert consensus_paths(engine), value

        # Raw JSON -0 is float-like in the engine (-0.0), not integer 0;
        # helpers reject it consistently with other JSON floats.
        write_raw_rows("-0")
        ab = run_ab()
        assert ab.returncode != 0 and "antibody" in ab.stderr, (
            ab.stdout, ab.stderr
        )
        assert "floating-point" in ab.stderr, ab.stderr
        assert "Traceback" not in ab.stderr, ab.stderr
        sync = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
        assert sync.returncode != 0 and "antibody" in sync.stderr, (
            sync.stdout, sync.stderr
        )
        assert "floating-point" in sync.stderr, sync.stderr
        assert "Traceback" not in sync.stderr, sync.stderr
        engine = run_engine()
        assert engine.returncode == 0, engine.stderr[-1500:]
        paths = consensus_paths(engine)
        assert "-0.0" in paths, sorted(paths)[:5]

        # Arrays/objects (including empty []) are rejected cleanly by both
        # helpers; the engine rejects them in multi-antibody planning too.
        for value, kind in (([], "array"), (["x"], "array"),
                            ({}, "object"), ({"k": "v"}, "object")):
            write_rows(value)
            ab = run_ab()
            assert ab.returncode != 0 and "antibody" in ab.stderr, (
                value, ab.stdout, ab.stderr
            )
            assert kind in ab.stderr, (value, ab.stderr)
            assert "Traceback" not in ab.stderr, (value, ab.stderr)
            sync = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
            assert sync.returncode != 0 and "antibody" in sync.stderr, (
                value, sync.stdout, sync.stderr
            )
            assert kind in sync.stderr, (value, sync.stderr)
            assert "Traceback" not in sync.stderr, (value, sync.stderr)
            engine = run_engine()
            assert engine.returncode != 0 and (
                "validation error" in engine.stderr
                or "safe default character set" in engine.stderr
                or "Wildcard 'antibody'" in engine.stderr
            ), (value, engine.stderr[-1500:])


@test
def metadata_profile_preflight_and_engine_guard():
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-profile-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        other = Path(tmp) / "other"
        (other / "profiles").mkdir(parents=True)
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.tsv"', text,
        )
        (ws / "main.oxoflow").write_text(text, encoding="utf-8")
        base_main_text = text
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        table = ws / "samples.tsv"
        table.write_text(
            "sample\tantibody\n"
            + "".join('%s\t""\n' % sample for sample in samples),
            encoding="utf-8",
        )
        script = H.ROOT / "scripts" / "check_metadata_sync.py"

        def run_sync(args, cwd=None):
            return subprocess.run(
                [sys.executable, str(script)] + list(args),
                cwd=str(cwd if cwd is not None else ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_engine(workflow_arg="main.oxoflow", profile=None, cwd=None):
            cmd = [H.OXO, "dry-run", workflow_arg, "--rerun", "--json"]
            if profile is not None:
                cmd += ["--profile", profile]
            return subprocess.run(
                cmd, cwd=str(cwd if cwd is not None else ws),
                capture_output=True, text=True, timeout=180,
            )

        def run_multi_profile_engine(cwd=None):
            return run_engine("main.oxoflow", "multi_antibody", cwd)

        def write_main(multi, mode):
            t = re.sub(
                r'(?m)^profile_mode = ".*"$',
                'profile_mode = "%s"' % mode, base_main_text, count=1,
            )
            t = re.sub(
                r'(?m)^multi_antibody = (true|false)$',
                'multi_antibody = %s' % ("true" if multi else "false"),
                t, count=1,
            )
            (ws / "main.oxoflow").write_text(t, encoding="utf-8")

        def fixture_table():
            table.write_text(
                (H.ROOT / "test" / "fixtures" / "samples.tsv").read_text(encoding="utf-8"),
                encoding="utf-8",
            )

        def blank_table():
            table.write_text(
                "sample\tantibody\n"
                + "".join('%s\t""\n' % sample for sample in samples),
                encoding="utf-8",
            )

        def multi_run_rules(proc):
            plan = json.loads(proc.stdout)
            return [
                r["name"] for r in plan["plan"]
                if "consensus_multi" in r["name"] and r.get("status") == "run"
            ]

        # Without --profile the helper only sees workflow multi_antibody=false
        # (single-antibody blank antibody values are allowed).
        proc = run_sync(["main.oxoflow"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        # With the profile the effective toggle is true -> fail closed.
        proc = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
        assert proc.returncode != 0, proc.stdout
        assert "no non-empty antibody values" in proc.stderr, proc.stderr
        assert "via --profile multi_antibody" in proc.stderr, proc.stderr
        proc = run_sync(["--profile=multi_antibody", "main.oxoflow"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        proc = run_sync(["main.oxoflow", "--profile", "no-such-profile"])
        assert proc.returncode != 0 and "not found in profiles/ directory" in proc.stderr, proc.stderr

        # Engine profile dry-run with all-blank antibody values is warning-free
        # but produces no consensus multi rules/groups (the helper fails closed).
        engine = run_multi_profile_engine()
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        plan = json.loads(engine.stdout)
        multi_rules = [
            r for r in plan["plan"] if "consensus_multi" in r["name"]
        ]
        assert multi_rules == [], [r["name"] for r in multi_rules][:5]

        # Non-empty fixture antibodies: helper --profile passes and engine
        # profile plan includes consensus multi instances.
        table.write_text(
            (H.ROOT / "test" / "fixtures" / "samples.tsv").read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        proc = run_sync(["main.oxoflow", "--profile", "multi_antibody"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_multi_profile_engine()
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        plan = json.loads(engine.stdout)
        assert any(
            r["name"].startswith("consensus::macs3_consensus_multi_")
            and r.get("status") == "run"
            for r in plan["plan"]
        ), [r["name"] for r in plan["plan"] if "consensus" in r["name"]][:10]

        # Engine resolves profiles from the workflow directory, never CWD: a
        # cwd-side multi_antibody=false profile must not hide the workflow-side
        # multi_antibody=true profile on an all-blank table.
        blank_table()
        write_main(False, "override")
        (ws / "profiles" / "multi_antibody.toml").write_text(
            "[config]\nmulti_antibody = true\n", encoding="utf-8"
        )
        (other / "profiles" / "multi_antibody.toml").write_text(
            "[config]\nmulti_antibody = false\n", encoding="utf-8"
        )
        wf_abs = str(ws / "main.oxoflow")
        proc = run_sync([wf_abs, "--profile", "multi_antibody"], cwd=other)
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "via --profile multi_antibody" in proc.stderr, proc.stderr
        engine = run_engine(wf_abs, "multi_antibody", cwd=other)
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        assert multi_run_rules(engine) == [], multi_run_rules(engine)[:3]
        fixture_table()
        proc = run_sync([wf_abs, "--profile", "multi_antibody"], cwd=other)
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine(wf_abs, "multi_antibody", cwd=other)
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert multi_run_rules(engine), "engine did not load workflow-side profile"

        # Profile path forms and CWD-only profiles are rejected by engine and
        # helper alike (engine accepts bare names in workflow profiles/ only).
        fixture_table()
        for form in ("profiles/multi_antibody.toml", str(ws / "profiles" / "multi_antibody.toml")):
            proc = run_sync(["main.oxoflow", "--profile", form])
            assert proc.returncode != 0 and "not found in profiles/ directory" in proc.stderr, (
                form, proc.stdout, proc.stderr
            )
            engine = run_engine("main.oxoflow", form)
            assert engine.returncode != 0 and "not found in profiles/ directory" in engine.stderr, (
                form, engine.stderr[-1000:]
            )
        (other / "profiles" / "cwdonly.toml").write_text(
            "[config]\nmulti_antibody = true\n", encoding="utf-8"
        )
        proc = run_sync([wf_abs, "--profile", "cwdonly"], cwd=other)
        assert proc.returncode != 0 and "not found in profiles/ directory" in proc.stderr, proc.stderr
        engine = run_engine(wf_abs, "cwdonly", cwd=other)
        assert engine.returncode != 0 and "not found in profiles/ directory" in engine.stderr, (
            engine.stderr[-1000:]
        )

        # Engine-supported .oxoflow profile is accepted; .toml wins if both.
        blank_table()
        write_main(False, "override")
        (ws / "profiles" / "onlyoxo.oxoflow").write_text(
            "[config]\nmulti_antibody = true\n", encoding="utf-8"
        )
        proc = run_sync(["main.oxoflow", "--profile", "onlyoxo"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, proc.stderr
        engine = run_engine("main.oxoflow", "onlyoxo")
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        assert multi_run_rules(engine) == [], multi_run_rules(engine)[:3]
        fixture_table()
        proc = run_sync(["main.oxoflow", "--profile", "onlyoxo"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine("main.oxoflow", "onlyoxo")
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]
        # .toml precedence over .oxoflow
        (ws / "profiles" / "prec.toml").write_text(
            "[config]\nmulti_antibody = false\n", encoding="utf-8"
        )
        (ws / "profiles" / "prec.oxoflow").write_text(
            "[config]\nmulti_antibody = true\n", encoding="utf-8"
        )
        fixture_table()
        proc = run_sync(["main.oxoflow", "--profile", "prec"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine("main.oxoflow", "prec")
        assert engine.returncode == 0 and multi_run_rules(engine) == [], multi_run_rules(engine)

        # profile_mode semantics: fill keeps workflow-declared values; override
        # applies profile values, falling back to workflow when key is absent.
        (ws / "profiles" / "on.toml").write_text(
            "[config]\nmulti_antibody = true\n", encoding="utf-8"
        )
        (ws / "profiles" / "off.toml").write_text(
            "[config]\nmulti_antibody = false\n", encoding="utf-8"
        )
        (ws / "profiles" / "empty.toml").write_text(
            "[config]\nmultiple_groups = true\n", encoding="utf-8"
        )
        blank_table()
        write_main(True, "fill")
        proc = run_sync(["main.oxoflow", "--profile", "off"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "profile_mode=fill keeps workflow-declared keys" in proc.stderr, proc.stderr
        assert "ignores workflow-declared keys" not in proc.stderr, proc.stderr
        assert "via --profile off" not in proc.stderr, proc.stderr
        fixture_table()
        engine = run_engine("main.oxoflow", "off")
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]
        proc = run_sync(["main.oxoflow", "--profile", "off"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        blank_table()
        write_main(False, "fill")
        proc = run_sync(["main.oxoflow", "--profile", "on"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        fixture_table()
        engine = run_engine("main.oxoflow", "on")
        assert engine.returncode == 0 and multi_run_rules(engine) == [], multi_run_rules(engine)
        blank_table()
        write_main(True, "override")
        proc = run_sync(["main.oxoflow", "--profile", "off"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        fixture_table()
        engine = run_engine("main.oxoflow", "off")
        assert engine.returncode == 0 and multi_run_rules(engine) == [], multi_run_rules(engine)
        blank_table()
        write_main(True, "override")
        proc = run_sync(["main.oxoflow", "--profile", "empty"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "has no multi_antibody override" in proc.stderr, proc.stderr
        fixture_table()
        engine = run_engine("main.oxoflow", "empty")
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]

        # Unparseable profile TOML fails closed in both helper and engine.
        (ws / "profiles" / "bad.toml").write_text(
            "[config]\nmulti_antibody = true\nbroken = [\n", encoding="utf-8"
        )
        fixture_table()
        write_main(False, "override")
        proc = run_sync(["main.oxoflow", "--profile", "bad"])
        assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, proc.stderr
        engine = run_engine("main.oxoflow", "bad")
        assert engine.returncode != 0 and "failed to parse profile" in engine.stderr, (
            engine.stderr[-1200:]
        )


@test
def metadata_toml_profile_and_workflow_engine_guard():
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-toml-parity-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        base_text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.tsv"', base_text,
        )
        (ws / "main.oxoflow").write_text(base_text, encoding="utf-8")
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        table = ws / "samples.tsv"
        script = H.ROOT / "scripts" / "check_metadata_sync.py"

        def run_sync(args):
            return subprocess.run(
                [sys.executable, str(script)] + list(args), cwd=str(ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_engine(workflow_arg="main.oxoflow", profile=None):
            cmd = [H.OXO, "dry-run", workflow_arg, "--rerun", "--json"]
            if profile is not None:
                cmd += ["--profile", profile]
            return subprocess.run(
                cmd, cwd=str(ws), capture_output=True, text=True, timeout=180,
            )

        def write_main(multi, mode, text=None):
            t = base_text if text is None else text
            t = re.sub(
                r'(?m)^profile_mode = ".*"$',
                'profile_mode = "%s"' % mode, t, count=1,
            )
            t = re.sub(
                r'(?m)^multi_antibody = (true|false)$',
                'multi_antibody = %s' % ("true" if multi else "false"),
                t, count=1,
            )
            (ws / "main.oxoflow").write_text(t, encoding="utf-8")

        def write_profile(name, content):
            path = ws / "profiles" / (name + ".toml")
            if isinstance(content, bytes):
                path.write_bytes(content)
            else:
                path.write_text(content, encoding="utf-8")

        def fixture_table():
            table.write_text(
                (H.ROOT / "test" / "fixtures" / "samples.tsv").read_text(encoding="utf-8"),
                encoding="utf-8",
            )

        def blank_table():
            table.write_text(
                "sample\tantibody\n"
                + "".join('%s\t""\n' % sample for sample in samples),
                encoding="utf-8",
            )

        def multi_run_rules(proc):
            plan = json.loads(proc.stdout)
            return [
                r["name"] for r in plan["plan"]
                if "consensus_multi" in r["name"] and r.get("status") == "run"
            ]

        # Root dotted keys are valid TOML and the engine applies them.
        blank_table()
        write_main(False, "override")
        write_profile("dotted", "config.multi_antibody = true\n")
        proc = run_sync(["main.oxoflow", "--profile", "dotted"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "via --profile dotted" in proc.stderr, proc.stderr
        engine = run_engine(profile="dotted")
        assert engine.returncode == 0, engine.stderr[-1500:]
        assert "META-009" not in engine.stderr and "META-011" not in engine.stderr
        assert multi_run_rules(engine) == [], multi_run_rules(engine)[:3]
        fixture_table()
        proc = run_sync(["main.oxoflow", "--profile", "dotted"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine(profile="dotted")
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]

        # Reverse direction: workflow true, dotted profile false, blank table.
        blank_table()
        write_main(True, "override")
        write_profile("dotted_off", "config.multi_antibody = false\n")
        proc = run_sync(["main.oxoflow", "--profile", "dotted_off"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        fixture_table()
        engine = run_engine(profile="dotted_off")
        assert engine.returncode == 0 and multi_run_rules(engine) == [], (
            engine.stderr[-1500:], multi_run_rules(engine)[:3]
        )

        # Engine-valid profile forms accepted: quoted table headers, BOM,
        # truthy string/integer values, and a non-table config (ignored).
        blank_table()
        write_main(False, "override")
        enabled_forms = (
            ("quoted_table", '["config"]\nmulti_antibody = true\n'),
            ("bom", b"\xef\xbb\xbf[config]\nmulti_antibody = true\n"),
            ("string_true", '[config]\nmulti_antibody = "true"\n'),
            ("integer_one", "[config]\nmulti_antibody = 1\n"),
            ("literal_true", "[config]\nmulti_antibody = 'true'\n"),
        )
        for name, content in enabled_forms:
            write_profile(name, content)
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
                name, proc.stdout, proc.stderr
            )
            assert "via --profile %s" % name in proc.stderr, (name, proc.stderr)
            assert "Traceback" not in proc.stderr, (name, proc.stderr)
            fixture_table()
            engine = run_engine(profile=name)
            assert engine.returncode == 0, (name, engine.stderr[-1500:])
            assert multi_run_rules(engine), (name, multi_run_rules(engine)[:3])
            blank_table()
        write_profile("config_array", "config = [1]\n")
        fixture_table()
        proc = run_sync(["main.oxoflow", "--profile", "config_array"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine(profile="config_array")
        assert engine.returncode == 0 and multi_run_rules(engine) == [], (
            engine.stderr[-1500:], multi_run_rules(engine)[:3]
        )

        # Invalid TOML profiles fail cleanly in helper and engine (no crash or
        # traceback, including out-of-range unicode escapes).
        fixture_table()
        write_main(False, "override")
        invalid_bodies = (
            ("leading_zero", "x = 01\n"),
            ("trailing_underscore", "x = 1_\n"),
            ("signed_radix", "x = +0x1\n"),
            ("unicode_bare_key", "é = 1\n"),
            ("invalid_date", "x = 2026-99-99\n"),
            ("surrogate_escape", 'x = "\\uD800"\n'),
            ("out_of_range_escape", 'x = "\\U00110000"\n'),
            ("multiline_bad_escape", 'x = """a\\ b"""\n'),
        )
        for label, body in invalid_bodies:
            name = "bad_" + label
            write_profile(name, "[config]\nmulti_antibody = true\n" + body)
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, (
                label, proc.stdout, proc.stderr
            )
            assert "Traceback" not in proc.stderr, (label, proc.stderr)
            engine = run_engine(profile=name)
            assert engine.returncode != 0 and "failed to parse profile" in engine.stderr, (
                label, engine.stderr[-1500:]
            )

        # Invalid workflow TOML similarly fails cleanly in both.
        bad_wf = ws / "bad.oxoflow"
        bad_wf.write_text(
            '[workflow]\nmetadata_file = "samples.tsv"\n'
            '[config]\nmetadata_file = "samples.tsv"\nx = "\\U00110000"\n',
            encoding="utf-8",
        )
        proc = run_sync(["bad.oxoflow"])
        assert proc.returncode != 0 and "failed to parse workflow file" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "Traceback" not in proc.stderr, proc.stderr
        engine = run_engine("bad.oxoflow")
        assert engine.returncode != 0 and "parse error" in engine.stderr, engine.stderr[-1500:]

        # Quoted workflow keys: [config] "multi_antibody", [workflow]
        # "profile_mode", and quoted [[pairs]] keys are all honored.
        quoted = base_text
        quoted = quoted.replace('profile_mode = "override"', '"profile_mode" = "override"', 1)
        quoted = re.sub(
            r'(?m)^multi_antibody = false$', '"multi_antibody" = true', quoted, count=1
        )
        quoted = re.sub(r'(?m)^(pair_id|experiment|control) = ', r'"\1" = ', quoted)
        assert '"multi_antibody" = true' in quoted and '"pair_id" =' in quoted
        (ws / "main.oxoflow").write_text(quoted, encoding="utf-8")
        blank_table()
        proc = run_sync(["main.oxoflow"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "in workflow [config]" in proc.stderr, proc.stderr
        fixture_table()
        proc = run_sync(["main.oxoflow"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (proc.stdout, proc.stderr)
        engine = run_engine()
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]

        # Quoted profile_mode = "override" selects the profile over workflow
        # multi_antibody = false.
        quoted_mode = base_text.replace(
            'profile_mode = "override"', '"profile_mode" = "override"', 1
        )
        (ws / "main.oxoflow").write_text(quoted_mode, encoding="utf-8")
        write_profile("qmode", "[config]\nmulti_antibody = true\n")
        blank_table()
        proc = run_sync(["main.oxoflow", "--profile", "qmode"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "via --profile qmode (override)" in proc.stderr, proc.stderr
        fixture_table()
        engine = run_engine(profile="qmode")
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]

        # UTF-8 BOM in the workflow is accepted like the engine.
        bom_main = re.sub(
            r'(?m)^multi_antibody = false$', "multi_antibody = true", base_text, count=1
        )
        (ws / "main.oxoflow").write_bytes(
            b"\xef\xbb\xbf" + bom_main.encode("utf-8")
        )
        blank_table()
        proc = run_sync(["main.oxoflow"])
        assert proc.returncode != 0 and "no non-empty antibody values" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        fixture_table()
        engine = run_engine()
        assert engine.returncode == 0 and multi_run_rules(engine), engine.stderr[-1500:]


@test
def metadata_toml_conservative_limits_guard():
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-toml-limits-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        base_text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.tsv"', base_text,
        )
        (ws / "main.oxoflow").write_text(base_text, encoding="utf-8")
        shutil.copyfile(
            H.ROOT / "test" / "fixtures" / "samples.tsv", ws / "samples.tsv"
        )
        script = H.ROOT / "scripts" / "check_metadata_sync.py"

        def run_sync(args):
            return subprocess.run(
                [sys.executable, str(script)] + list(args), cwd=str(ws),
                capture_output=True, text=True, timeout=60,
            )

        def run_engine(profile=None, workflow="main.oxoflow"):
            cmd = [H.OXO, "dry-run", workflow, "--rerun", "--json"]
            if profile is not None:
                cmd += ["--profile", profile]
            return subprocess.run(
                cmd, cwd=str(ws), capture_output=True, text=True, timeout=180,
            )

        def write_profile(name, content):
            (ws / "profiles" / (name + ".toml")).write_text(
                content, encoding="utf-8"
            )

        def multi_run_rules(proc):
            plan = json.loads(proc.stdout)
            return [
                r["name"] for r in plan["plan"]
                if "consensus_multi" in r["name"] and r.get("status") == "run"
            ]

        # Out-of-range TOML integers and non-finite floats fail closed;
        # boundary int64 values and finite 1e308 are accepted by both.
        write_profile(
            "bounds",
            "[config]\nmulti_antibody = true\n"
            "x = 9223372036854775807\ny = -9223372036854775808\n"
            "z = 1e308\n",
        )
        proc = run_sync(["main.oxoflow", "--profile", "bounds"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (
            proc.stdout, proc.stderr
        )
        engine = run_engine(profile="bounds")
        assert engine.returncode == 0 and multi_run_rules(engine), (
            engine.stderr[-1500:]
        )
        out_of_range = (
            ("int_over", "9223372036854775808"),
            ("hex_over", "0xFFFFFFFFFFFFFFFF"),
            ("int_under", "-9223372036854775809"),
            ("int_huge", "9" * 100),
            ("int_5000_digits", "9" * 5000),
            ("neg_int_5000_digits", "-" + "9" * 5000),
            ("float_over", "1e400"),
        )
        for label, expr in out_of_range:
            name = "bad_" + label
            write_profile(
                name, "[config]\nmulti_antibody = true\nx = %s\n" % expr
            )
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, (
                label, proc.stdout, proc.stderr
            )
            assert (
                "outside signed 64-bit range" in proc.stderr
                or "non-finite TOML float" in proc.stderr
            ), (label, proc.stderr)
            assert "Traceback" not in proc.stderr, (label, proc.stderr)
            engine = run_engine(profile=name)
            assert engine.returncode != 0 and "failed to parse profile" in engine.stderr, (
                label, engine.stderr[-1500:]
            )

        # The same >4300-digit integer in a workflow file fails cleanly too
        # (Python >= 3.11 raises ValueError from int conversion inside tomllib).
        huge_wf = ws / "huge_int.oxoflow"
        huge_wf.write_text(
            base_text + "\n[extra]\nhuge = %s\n" % ("9" * 5000),
            encoding="utf-8",
        )
        proc = run_sync(["huge_int.oxoflow"])
        assert proc.returncode != 0 and "failed to parse workflow file" in proc.stderr, (
            proc.stdout, proc.stderr
        )
        assert "outside signed 64-bit range" in proc.stderr, proc.stderr
        assert "Traceback" not in proc.stderr, proc.stderr
        engine = run_engine(workflow="huge_int.oxoflow")
        assert engine.returncode != 0 and "parse error" in engine.stderr, (
            engine.stderr[-1500:]
        )

        # Deep TOML nesting: depth 32 accepted by helper and engine; depth
        # 100 and 1200 rejected cleanly (the latter catches RecursionError).
        write_profile(
            "depth32",
            "[config]\nmulti_antibody = true\nx = %s\n"
            % ("[" * 32 + "1" + "]" * 32),
        )
        proc = run_sync(["main.oxoflow", "--profile", "depth32"])
        assert proc.returncode == 0 and "OK:" in proc.stdout, (
            proc.stdout, proc.stderr
        )
        engine = run_engine(profile="depth32")
        assert engine.returncode == 0 and multi_run_rules(engine), (
            engine.stderr[-1500:]
        )
        for depth in (100, 1200):
            name = "depth%d" % depth
            write_profile(
                name,
                "[config]\nmulti_antibody = true\nx = %s\n"
                % ("[" * depth + "1" + "]" * depth),
            )
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, (
                depth, proc.stdout, proc.stderr
            )
            assert "nesting exceeds helper limit" in proc.stderr, (
                depth, proc.stderr
            )
            assert "Traceback" not in proc.stderr, (depth, proc.stderr)
            engine = run_engine(profile=name)
            assert engine.returncode != 0, (depth, engine.stdout[:500])

        # Engine-accepted TOML 1.1/permissive forms are intentionally
        # rejected by the conservative TOML 1.0 helper (documented narrower
        # subset; engine remains canonical).
        permissive = (
            ("inline_trailing_comma", "x = { a = 1, }"),
            ("inline_newline", "x = {\n a = 1 }"),
            ("esc_e", 'x = "\\e"'),
            ("esc_x", 'x = "\\x20"'),
            ("optional_seconds", "x = 07:32"),
            ("leap_second", "x = 1979-05-27T07:32:60Z"),
            ("year_zero", "x = 0000-01-01"),
        )
        for label, body in permissive:
            name = "toml11_" + label
            write_profile(
                name, "[config]\nmulti_antibody = true\n%s\n" % body
            )
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, (
                label, proc.stdout, proc.stderr
            )
            assert "TOML 1.0" in proc.stderr and "engine is canonical" in proc.stderr, (
                label, proc.stderr
            )
            assert "Traceback" not in proc.stderr, (label, proc.stderr)
            engine = run_engine(profile=name)
            assert engine.returncode == 0 and multi_run_rules(engine), (
                label, engine.stderr[-1500:]
            )
        for label, body in (("literal_inf", "x = inf"),
                            ("literal_nan", "x = nan")):
            name = "toml_nonfinite_" + label
            write_profile(
                name, "[config]\nmulti_antibody = true\n%s\n" % body
            )
            proc = run_sync(["main.oxoflow", "--profile", name])
            assert proc.returncode != 0 and "failed to parse profile" in proc.stderr, (
                label, proc.stdout, proc.stderr
            )
            assert "non-finite TOML float" in proc.stderr, (label, proc.stderr)
            assert "engine is canonical" in proc.stderr, (label, proc.stderr)
            assert "Traceback" not in proc.stderr, (label, proc.stderr)
            engine = run_engine(profile=name)
            assert engine.returncode == 0 and multi_run_rules(engine), (
                label, engine.stderr[-1500:]
            )


@test
def metadata_toml_vendored_fallback_guard():
    code = r'''
import sys
sys.path.insert(0, sys.argv[1])
import _tomllib as vendored
root = sys.argv[2]
main_text = open(root + "/main.oxoflow", encoding="utf-8").read()
profile_text = open(root + "/profiles/multi_antibody.toml", encoding="utf-8").read()
main_data = vendored.loads(main_text)
assert main_data["workflow"]["metadata_file"] == "test/fixtures/samples.tsv"
assert main_data["workflow"]["profile_mode"] == "override"
assert main_data["config"]["multi_antibody"] is False
profile_data = vendored.loads(profile_text)
assert profile_data["config"]["multi_antibody"] is True
valid_docs = [
    main_text,
    profile_text,
    '["config"]\nmulti_antibody = true\n',
    'config.multi_antibody = "true"\n',
    '[config]\nmulti_antibody = 1\n',
    "[config]\nmulti_antibody = 'true'\n",
    'config = [1]\n',
]
invalid_docs = [
    "[config]\nmulti_antibody = true\nx = 01\n",
    "[config]\nmulti_antibody = true\nx = 1_\n",
    "[config]\nmulti_antibody = true\nx = +0x1\n",
    "[config]\nmulti_antibody = true\né = 1\n",
    "[config]\nmulti_antibody = true\nx = 2026-99-99\n",
    '[config]\nmulti_antibody = true\nx = "\\uD800"\n',
    '[config]\nmulti_antibody = true\nx = "\\U00110000"\n',
    '[config]\nmulti_antibody = true\nx = """a\\ b"""\n',
]
try:
    import tomllib as stdlib_parser
except ImportError:
    stdlib_parser = None
for doc in valid_docs:
    parsed = vendored.loads(doc)
    if stdlib_parser is not None:
        assert parsed == stdlib_parser.loads(doc), doc
for doc in invalid_docs:
    try:
        vendored.loads(doc)
    except vendored.TOMLDecodeError:
        pass
    else:
        raise AssertionError("vendored parser accepted invalid TOML: %r" % (doc,))
    if stdlib_parser is not None:
        try:
            stdlib_parser.loads(doc)
        except stdlib_parser.TOMLDecodeError:
            pass
        else:
            raise AssertionError("stdlib parser accepted invalid TOML: %r" % (doc,))
print("fallback tomllib parity OK")
'''
    proc = subprocess.run(
        [sys.executable, "-c", code, str(H.ROOT / "scripts"), str(H.ROOT)],
        capture_output=True, text=True, timeout=60,
    )
    assert proc.returncode == 0 and "fallback tomllib parity OK" in proc.stdout, (
        proc.stdout, proc.stderr
    )


@test
def metadata_antibody_charset_engine_parity():
    """Antibody values outside the engine's multi-antibody wildcard safe
    default character set (engine 0.38.0 planning error text:
    ^[A-Za-z0-9._/-]+$) must be rejected by both helpers fail-closed, and
    accepted when inside the set. On the cases tested here helpers never
    accept what the engine rejects: on TSV/CSV values the helpers are
    strictly stricter than the engine's trim. This asserts tested cases,
    not a universal parity guarantee for every table layout."""
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-charset-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw",
                       target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        base_text = re.sub(
            r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
            'metadata_file = "samples.json"', base_text,
        )
        (ws / "main.oxoflow").write_text(base_text, encoding="utf-8")
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        json_path = ws / "samples.json"
        tsv_path = ws / "samples.tsv"
        sync_script = H.ROOT / "scripts" / "check_metadata_sync.py"
        ab_script = H.ROOT / "scripts" / "metadata_antibodies.py"

        def write_json(value):
            rows = [{"sample": s, "antibody": (value if i < 2 else "")}
                    for i, s in enumerate(samples)]
            json_path.write_text(json.dumps(rows), encoding="utf-8")

        def write_tsv(value):
            tsv_path.write_text(
                "sample\tantibody\n"
                + "".join(
                    "%s\t%s\n" % (s, (value if i < 2 else ""))
                    for i, s in enumerate(samples)),
                encoding="utf-8",
            )

        def run_sync():
            return subprocess.run(
                [sys.executable, str(sync_script), "main.oxoflow",
                 "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=60,
            )

        def run_ab(path=None, script=None):
            return subprocess.run(
                [sys.executable, str(script or ab_script),
                 str(path or json_path)],
                cwd=str(ws), capture_output=True, text=True, timeout=60,
            )

        def run_engine():
            return subprocess.run(
                [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json",
                 "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=180,
            )

        # Values the engine's wildcard planner rejects (empirically probed
        # against engine 0.38.0; it prints the safe set in the error).
        # Trailing LF/CR/CRLF/NUL are included: a `$`-anchored regex match
        # admits one trailing newline, which the engine still rejects, so
        # the guard must use a fullmatch/\Z anchor.
        bad_values = ("a b", "H3K4:me3", " x", "x ", "a+b", "a,b", "a;b",
                      "a'b", 'a"b', "a|b", "a$b", "h\xe9llo", "a\x00b",
                      "H3K4me3\n", "a\n", "H3K4me3\r", "H3K4me3\r\n",
                      "H3K4me3\x00")
        for value in bad_values:
            write_json(value)
            ab = run_ab()
            assert ab.returncode != 0 and "antibody" in ab.stderr, (
                value, ab.stdout, ab.stderr)
            assert "safe default character set" in ab.stderr, (value, ab.stderr)
            assert "Traceback" not in ab.stderr, (value, ab.stderr)
            sync = run_sync()
            assert sync.returncode != 0, (value, sync.stdout, sync.stderr)
            assert "safe default character set" in sync.stderr, (
                value, sync.stderr)
            assert "Traceback" not in sync.stderr, (value, sync.stderr)
            engine = run_engine()
            # The per-antibody consensus/featureCounts marker gates
            # interpolate {antibody} inside their when condition; unsafe
            # quote/newline/NUL values can fail engine condition parsing
            # before the wildcard charset check, while still failing
            # closed. Safe values are asserted to run below, so nonzero is
            # the rejection contract here.
            assert engine.returncode != 0, (
                value, engine.returncode, engine.stderr[-1500:])

        # TSV/CSV path parity: unsafe or whitespace-padded cells are
        # rejected with no silent strip() normalization.
        for value in ("a b", " x", "x ", "H3K4:me3", "   "):
            write_tsv(value)
            ab = run_ab(tsv_path)
            assert ab.returncode != 0 and "safe default character set" in ab.stderr, (
                value, ab.stdout, ab.stderr)
            sync = run_sync()
            assert sync.returncode != 0 and "safe default character set" in sync.stderr, (
                value, sync.stdout, sync.stderr)

        # Quoted-TSV cells reach the guard verbatim (csv.reader reassembles
        # quoted fields), so both helpers fail closed on them. Engine probe
        # (F1 verification, pinned 0.38.0): the engine's TSV loader TRIMS
        # trailing whitespace of quoted cells (LF/CR/CRLF/multiple LF/tab/
        # space all plan clean, rc=0, zero safe-default hits) but PRESERVES
        # internal newlines (a\nb -> rc!=0). So on the TSV path the helpers
        # are strictly more conservative on trailing-whitespace values and
        # equal on internal-newline values; the engine binds the exact
        # string only on the JSON path, where parity is asserted above.
        tsv_text = (ws / "main.oxoflow").read_text(encoding="utf-8")
        tsv_main = re.sub(
            r'(?m)^metadata_file = "samples\.json"$',
            'metadata_file = "samples.tsv"', tsv_text)
        (ws / "main.oxoflow").write_text(tsv_main, encoding="utf-8")
        import csv as _csv

        def write_quoted_tsv(value):
            with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
                writer = _csv.writer(fh, delimiter="\t")
                writer.writerow(["sample", "antibody"])
                for i, s in enumerate(samples):
                    writer.writerow([s, value if i < 2 else ""])

        # Helpers reject every quoted-TSV newline form.
        for value in ("H3K4me3\n", "a\nb", "H3K4me3\r", "H3K4me3\r\n"):
            write_quoted_tsv(value)
            ab = run_ab(tsv_path)
            assert ab.returncode != 0 and "safe default character set" in ab.stderr, (
                value, ab.stdout, ab.stderr)
            sync = run_sync()
            assert sync.returncode != 0 and "safe default character set" in sync.stderr, (
                value, sync.stdout, sync.stderr)
        # Engine direction: internal newline rejected; trailing whitespace
        # trimmed to a clean label (helper is stricter — no unsafe run).
        for value, engine_rejects in (("a\nb", True), ("H3K4me3\n", False),
                                      ("H3K4me3\r\n", False)):
            write_quoted_tsv(value)
            engine = run_engine()
            if engine_rejects:
                # Internal-newline antibody fails closed (condition parse or
                # wildcard charset error depending on where it is hit).
                assert engine.returncode != 0, (
                    value, engine.returncode, engine.stderr[-800:])
            else:
                assert engine.returncode == 0 and not (
                    "safe default character set" in engine.stderr
                    or "Wildcard 'antibody'" in engine.stderr
                ), (value, engine.returncode, engine.stderr[-800:])
        (ws / "main.oxoflow").write_text(tsv_text, encoding="utf-8")

        # F2: TSV/CSV rows are split on CR/LF only, matching the engine's row
        # model. Python's str.splitlines() also splits on \x1c-\x1e, \x0b,
        # \x0c, \x85 and U+2028/U+2029, which used to truncate a trailing
        # \x1c (etc.) off an antibody cell before the charset guard ran
        # (helpers OK while the engine rejected the value). Engine facts
        # probed on 0.38.0:
        #   - \x1c-\x1f and NUL anywhere in a cell: engine rejects;
        #   - trailing Unicode whitespace (space/tab/LF/CR/CRLF/\x0b/\x0c/
        #     \x85/U+2028/U+2029): engine trims and accepts; the verbatim
        #     helpers reject (stricter = safe direction only);
        #   - \x0b/\x0c/\x85/U+2028/U+2029 mid-cell: engine rejects;
        #   - bare-CR and CRLF row terminators WITHOUT '#' comments: both accept.
        def set_metadata_file(name):
            text = (ws / "main.oxoflow").read_text(encoding="utf-8")
            text = re.sub(
                r'(?m)^metadata_file = "samples\.(json|tsv|csv|txt)"$',
                'metadata_file = "%s"' % name, text)
            (ws / "main.oxoflow").write_text(text, encoding="utf-8")

        def table_delim(name):
            return "," if name.endswith(".csv") else "\t"

        def write_table(name, value):
            with open(ws / name, "w", encoding="utf-8", newline="") as fh:
                writer = _csv.writer(fh, delimiter=table_delim(name))
                writer.writerow(["sample", "antibody"])
                for i, s in enumerate(samples):
                    writer.writerow([s, value if i < 2 else ""])

        def engine_msg(proc):
            return (proc.stderr or "")[-800:]

        for name in ("samples.tsv", "samples.csv"):
            set_metadata_file(name)
            table = ws / name
            # Unsafe separator/NUL bytes in cells: helpers AND engine reject.
            for value in ("H3K4me3\x1c", "H3K4me3\x1d", "H3K4me3\x1e",
                          "H3K4\x1cme3", "H3K4me3\x1f", "H3K4me3\x00"):
                write_table(name, value)
                ab = run_ab(table)
                assert ab.returncode != 0 and (
                    "safe default character set" in ab.stderr
                    or "NUL" in ab.stderr), (
                    name, value, ab.stdout, ab.stderr)
                assert "Traceback" not in ab.stderr, (name, value, ab.stderr)
                sync = run_sync()
                assert sync.returncode != 0 and (
                    "safe default character set" in sync.stderr
                    or "NUL" in sync.stderr), (
                    name, value, sync.stdout, sync.stderr)
                engine = run_engine()
                assert engine.returncode != 0, (
                    name, value, engine.returncode, engine_msg(engine))
            # Trailing Unicode whitespace: engine trims and accepts; the
            # verbatim-reading helpers reject (strictly stricter, safe side).
            for value in ("H3K4me3\x0b", "H3K4me3\x0c", "H3K4me3\x85",
                          "H3K4me3\u2028", "H3K4me3\u2029",
                          "H3K4me3\n", "H3K4me3\r\n", "H3K4me3 "):
                write_table(name, value)
                ab = run_ab(table)
                assert ab.returncode != 0 and "safe default character set" in ab.stderr, (
                    name, value, ab.stdout, ab.stderr)
                sync = run_sync()
                assert sync.returncode != 0 and "safe default character set" in sync.stderr, (
                    name, value, sync.stdout, sync.stderr)
                engine = run_engine()
                assert engine.returncode == 0 and not (
                    "safe default character set" in engine.stderr
                    or "Wildcard 'antibody'" in engine.stderr
                ), (name, value, engine.returncode, engine_msg(engine))
            # Mid-cell Unicode whitespace and \x1f: helpers and engine reject.
            for value in ("H3K4\x0bme3", "H3K4\x0cme3", "H3K4\x85me3",
                          "H3K4\u2028me3", "H3K4\u2029me3", "H3K4\x1fme3"):
                write_table(name, value)
                ab = run_ab(table)
                assert ab.returncode != 0 and "safe default character set" in ab.stderr, (
                    name, value, ab.stdout, ab.stderr)
                engine = run_engine()
                assert engine.returncode != 0, (
                    name, value, engine.returncode, engine_msg(engine))
            # Row terminators (no '#' comments): bare CR and CRLF accepted.
            for eol in ("\r", "\r\n"):
                delim = table_delim(name)
                raw = eol.join(
                    ["sample" + delim + "antibody"]
                    + ["%s%s%s" % (s, delim, "H3K4me3" if i < 2 else "")
                       for i, s in enumerate(samples)]) + eol
                with open(table, "w", encoding="utf-8", newline="") as fh:
                    fh.write(raw)
                ab = run_ab(table)
                assert ab.returncode == 0 and "H3K4me3" in ab.stdout, (
                    name, repr(eol), ab.stdout, ab.stderr)
                sync = run_sync()
                assert sync.returncode == 0 and "OK:" in sync.stdout, (
                    name, repr(eol), sync.stdout, sync.stderr)
                engine = run_engine()
                assert engine.returncode == 0, (
                    name, repr(eol), engine.returncode, engine_msg(engine))
        set_metadata_file("samples.json")

        # Values inside the engine's safe set pass helpers and engine alike.
        for value in ("H3K4me3", "a/b", "a.b", "a_b", "a-b", ".", "-", "_",
                      "NFkB_p65-1.0/rep2"):
            write_json(value)
            ab = run_ab()
            assert ab.returncode == 0 and ab.stdout.split() == [value], (
                value, ab.stdout, ab.stderr)
            sync = run_sync()
            assert sync.returncode == 0 and "OK:" in sync.stdout, (
                value, sync.stdout, sync.stderr)
            engine = run_engine()
            assert engine.returncode == 0, (value, engine.stderr[-1500:])

        # Mutation: disabling the safe-set guard flips metadata_antibodies
        # back to accepting 'a b', proving the guard (not strip()) is what
        # the rejection tests above exercise.
        mutated = ws / "mutated_ab.py"
        src = ab_script.read_text(encoding="utf-8")
        needle = "if value and not ANTIBODY_SAFE_RE.fullmatch(value):"
        assert needle in src, src[:2000]
        mutated.write_text(src.replace(needle, "if False:"), encoding="utf-8")
        write_json("a b")
        m = run_ab(script=mutated)
        assert m.returncode == 0 and m.stdout.splitlines() == ["a b"], (
            m.stdout, m.stderr)

        # F1 mutation: restoring the old `$` anchor + .match (which admits
        # one trailing newline) must flip the helper back to accepting
        # "H3K4me3\n" — proving the fullmatch anchor is load-bearing.
        f1 = ws / "mutated_ab_dollar.py"
        f1_src = src.replace(
            'ANTIBODY_SAFE_RE = re.compile(r"[A-Za-z0-9._/-]+")',
            'ANTIBODY_SAFE_RE = re.compile(r"^[A-Za-z0-9._/-]+$")').replace(
            "ANTIBODY_SAFE_RE.fullmatch(value)",
            "ANTIBODY_SAFE_RE.match(value)")
        assert f1_src != src
        f1.write_text(f1_src, encoding="utf-8")
        write_json("H3K4me3\n")
        mf = run_ab(script=f1)
        # The $-anchor mutant accepts the newline-bearing value and passes
        # the RAW string through (value + print newline), demonstrating the
        # exact bypass the fullmatch anchor closes.
        assert mf.returncode == 0 and mf.stdout == "H3K4me3\n\n", (
            mf.stdout, mf.stderr)

        # Same mutation applied to a copy of check_metadata_sync.py: the
        # helper must then accept what the real helper rejects. The copy
        # resolves the vendored _tomllib fallback from its own directory,
        # so that package is staged beside it for pre-3.11 interpreters.
        mutated_sync = ws / "mutated_sync.py"
        shutil.copytree(str(H.ROOT / "scripts" / "_tomllib"),
                        str(ws / "_tomllib"))
        sync_src = sync_script.read_text(encoding="utf-8")
        assert needle in sync_src, sync_src[:2000]
        mutated_sync.write_text(
            sync_src.replace(needle, "if False:"), encoding="utf-8")
        ms = subprocess.run(
            [sys.executable, str(mutated_sync), "main.oxoflow",
             "--profile", "multi_antibody"],
            cwd=str(ws), capture_output=True, text=True, timeout=60,
        )
        assert ms.returncode == 0 and "OK:" in ms.stdout, (
            ms.stdout, ms.stderr)

        # F2 mutation: restoring str.splitlines() in helper copies flips
        # them back to accepting a trailing \x1c cell — the separator is
        # treated as a line break, truncating the cell to "H3K4me3" before
        # the charset guard runs (the exact helper-OK/engine-fail bypass).
        f2 = ws / "mutated_ab_splitlines.py"
        f2_src = src.replace('text.split("\\n")', "text.splitlines()")
        assert f2_src != src, "F2 split anchor missing in metadata_antibodies"
        f2.write_text(f2_src, encoding="utf-8")
        write_table("samples.tsv", "H3K4me3\x1c")
        m2 = run_ab(tsv_path, script=f2)
        assert m2.returncode == 0 and m2.stdout == "H3K4me3\n", (
            m2.stdout, m2.stderr)
        set_metadata_file("samples.tsv")
        write_table("samples.tsv", "H3K4me3\x1c")
        sync_src = sync_script.read_text(encoding="utf-8")
        assert 'text.split("\\n")' in sync_src, "F2 split anchor missing in sync"
        f2_sync = ws / "mutated_sync_splitlines.py"
        f2_sync.write_text(
            sync_src.replace('text.split("\\n")', "text.splitlines()"),
            encoding="utf-8")
        ms2 = subprocess.run(
            [sys.executable, str(f2_sync), "main.oxoflow",
             "--profile", "multi_antibody"],
            cwd=str(ws), capture_output=True, text=True, timeout=60,
        )
        assert ms2.returncode == 0 and "OK:" in ms2.stdout, (
            ms2.stdout, ms2.stderr)
        set_metadata_file("samples.json")


@test
def metadata_header_and_comment_engine_parity():
    """F3/F4/F5 regression cases: duplicate antibody headers, header trims
    with Rust White_Space (excluding \\x1c-\\x1f), and bare-CR '#' comments —
    Engine 0.38.0 directions are asserted per tested case, and mutants
    disabling each guard reproduce the helper-OK/engine-fail. Comment/quote
    EOF cases (R4-1/R4-2) live in
    metadata_comment_eof_and_quoted_comment_engine_parity."""
    import csv as _csv
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-f345-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        ab_script = H.ROOT / "scripts" / "metadata_antibodies.py"
        sync_script = H.ROOT / "scripts" / "check_metadata_sync.py"

        def set_table(name):
            text = re.sub(r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
                          'metadata_file = "%s"' % name, base_text)
            (ws / "main.oxoflow").write_text(text, encoding="utf-8")

        def write_raw(name, raw_bytes):
            (ws / name).write_bytes(raw_bytes)
            set_table(name)

        def run_engine():
            return subprocess.run(
                [H.OXO, "dry-run", "main.oxoflow", "--rerun",
                 "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=180)

        def run_sync(script=None):
            return subprocess.run(
                [sys.executable, str(script or sync_script),
                 "main.oxoflow", "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=60)

        def run_ab(path, script=None):
            return subprocess.run(
                [sys.executable, str(script or ab_script), str(path)],
                cwd=str(ws), capture_output=True, text=True, timeout=60)

        def make_mutant(tag, orig, replacements):
            mdir = ws / ("mut_" + tag)
            mdir.mkdir(exist_ok=True)
            src = orig.read_text(encoding="utf-8")
            for old, new in replacements:
                assert src.count(old) == 1, (orig.name, old[:60], src.count(old))
                src = src.replace(old, new)
            out = mdir / orig.name
            out.write_text(src, encoding="utf-8")
            if orig.name == "check_metadata_sync.py":
                shutil.copytree(str(H.ROOT / "scripts" / "_tomllib"),
                                str(mdir / "_tomllib"))
            return out

        def assert_both_reject(p, why):
            ab = run_ab(p)
            sy = run_sync()
            assert ab.returncode != 0 and "Traceback" not in ab.stderr, (
                why, ab.stdout, ab.stderr)
            assert sy.returncode != 0 and "Traceback" not in sy.stderr, (
                why, sy.stdout, sy.stderr)

        # ---- F3: duplicate `antibody` headers (engine last column wins) ----
        for name, delim in (("dup.tsv", "\t"), ("dup.csv", ",")):
            hdrs = ("sample" + delim + "antibody" + delim + "antibody",
                    "sample" + delim + "antibody" + delim + "antibody ",
                    "sample" + delim + "antibody" + delim + " antibody")
            for h in hdrs:
                rows = [h]
                for i, s in enumerate(samples):
                    c1 = "H3K4me3" if i < 2 else ""
                    c2 = "a b" if i < 2 else ""
                    rows.append(delim.join([s, c1, c2]))
                write_raw(name, ("\n".join(rows) + "\n").encode())
                assert_both_reject(ws / name, (name, h))
                for r in (run_ab(ws / name), run_sync()):
                    assert "duplicate" in r.stderr, (h, r.stderr)
                e = run_engine()
                assert e.returncode != 0 and "safe default character set" in e.stderr, (
                    name, h, e.returncode, e.stderr[-800:])
            # Both columns safe: engine accepts (last wins = H3K4me3); the
            # helpers refuse duplicate headers conservatively (safe side).
            rows = ["sample" + delim + "antibody" + delim + "antibody"]
            for i, s in enumerate(samples):
                v = "H3K4me3" if i < 2 else ""
                rows.append(delim.join([s, v, v]))
            write_raw(name, ("\n".join(rows) + "\n").encode())
            e = run_engine()
            assert e.returncode == 0, (name, e.stderr[-800:])
            assert_both_reject(ws / name, (name, "both-safe duplicate"))

        # Mutation F3: remove duplicate-header check -> old header.index behavior
        rows = ["sample\tantibody\tantibody"]
        for i, s in enumerate(samples):
            c1 = "H3K4me3" if i < 2 else ""
            c2 = "a b" if i < 2 else ""
            rows.append("\t".join([s, c1, c2]))
        write_raw("dup.tsv", ("\n".join(rows) + "\n").encode())
        m3_ab = make_mutant("f3ab", ab_script,
                            [("if header.count(\"antibody\") > 1:",
                              "if False and header.count(\"antibody\") > 1:")])
        m3_sy = make_mutant("f3sy", sync_script,
                            [("if header.count(\"antibody\") > 1:",
                              "if False and header.count(\"antibody\") > 1:")])
        m = run_ab(ws / "dup.tsv", script=m3_ab)
        assert m.returncode == 0 and m.stdout == "H3K4me3\n", (m.stdout, m.stderr)
        msy = run_sync(script=m3_sy)
        assert msy.returncode == 0 and "OK:" in msy.stdout, (msy.stdout, msy.stderr)
        e = run_engine()
        assert e.returncode != 0 and "safe default character set" in e.stderr, (
            "engine should reject the dup-header table the mutants accept",
            e.returncode, e.stderr[-800:])

        # ---- F4: header whitespace trim (Rust White_Space, no \x1c-\x1f) ----
        for name, delim in (("hdr.tsv", "\t"), ("hdr.csv", ",")):
            for ch in ("\x1c", "\x1d", "\x1e", "\x1f"):
                raw = ("sample" + delim + "antibody" + ch + "\n" + "".join(
                    "%s%s%s\n" % (s, delim, "H3K4me3" if i < 2 else "")
                    for i, s in enumerate(samples))).encode("utf-8")
                write_raw(name, raw)
                assert_both_reject(ws / name, (name, repr(ch)))
                for r in (run_ab(ws / name), run_sync()):
                    assert "antibody" in r.stderr, (name, repr(ch), r.stderr)
                e = run_engine()
                assert e.returncode != 0 and (
                    "metadata column 'antibody'" in e.stderr
                    or "no metadata row defines" in e.stderr), (
                    name, repr(ch), e.returncode, e.stderr[-800:])
            # Positive controls: Rust White_Space trims on BOTH ends, so
            # space/VT-padded headers resolve to `antibody` on both sides.
            for padded in (" antibody", "antibody ", "antibody\x0b"):
                raw = ("sample" + delim + padded + "\n" + "".join(
                    "%s%s%s\n" % (s, delim, "H3K4me3" if i < 2 else "")
                    for i, s in enumerate(samples))).encode("utf-8")
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                e = run_engine()
                assert ab.returncode == 0 and ab.stdout.strip() == "H3K4me3", (
                    padded, ab.stdout, ab.stderr)
                assert sy.returncode == 0 and "OK:" in sy.stdout, (padded, sy.stderr)
                assert e.returncode == 0, (padded, e.returncode, e.stderr[-800:])

        # Mutation F4: revert header trim to Python str.strip()
        write_raw("hdr.tsv", (
            "sample\tantibody\x1c\n" + "".join(
                "%s\t%s\n" % (s, "H3K4me3" if i < 2 else "")
                for i, s in enumerate(samples))).encode("utf-8"))
        m4_ab = make_mutant("f4ab", ab_script, [(
            "header = [trim_header_name(h) for h in rows[0]]",
            "header = [h.strip() for h in rows[0]]")])
        m4_sy = make_mutant("f4sy", sync_script, [(
            "header = [trim_header_name(h) for h in rows[0]]",
            "header = [h.strip() for h in rows[0]]")])
        m = run_ab(ws / "hdr.tsv", script=m4_ab)
        assert m.returncode == 0 and m.stdout == "H3K4me3\n", (m.stdout, m.stderr)
        msy = run_sync(script=m4_sy)
        assert msy.returncode == 0 and "OK:" in msy.stdout, (msy.stdout, msy.stderr)
        assert run_engine().returncode != 0

        # ---- F5: '#' comments + bare-CR row endings ----
        for name, delim in (("c.tsv", "\t"), ("c.csv", ",")):
            def body(eol):
                return eol.join(
                    "%s%s%s" % (s, delim, "H3K4me3" if i < 2 else "")
                    for i, s in enumerate(samples)) + eol
            hdr = "sample" + delim + "antibody"
            bad_tables = (
                ("pre-header", ("# c\r" + hdr + "\r" + body("\r")).encode()),
                ("post-header", (hdr + "\r# c\r" + body("\r")).encode()),
                ("cr-comment-before-lf-rows",
                 ("# c\r" + hdr + "\n" + body("\n")).encode()),
            )
            for label, raw in bad_tables:
                write_raw(name, raw)
                assert_both_reject(ws / name, (name, label))
                for r in (run_ab(ws / name), run_sync()):
                    assert "bare-CR" in r.stderr, (name, label, r.stderr)
                e = run_engine()
                assert e.returncode != 0, (name, label, e.returncode)
            # Accepted on both sides: LF/CRLF comments (comments end at '\n')
            # and plain bare-CR rows with NO comments.
            ok_tables = (
                ("lf-comment-lf-rows", ("# c\n" + hdr + "\n" + body("\n")).encode()),
                ("crlf-comment-lf-rows", ("# c\r\n" + hdr + "\n" + body("\n")).encode()),
                ("crlf-comment-crlf-rows", ("# c\r\n" + hdr + "\r\n" + body("\r\n")).encode()),
                ("plain-bare-cr-no-comments", (hdr + "\r" + body("\r")).encode()),
            )
            for label, raw in ok_tables:
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                e = run_engine()
                assert ab.returncode == 0 and ab.stdout.strip() == "H3K4me3", (
                    name, label, ab.stdout, ab.stderr)
                assert sy.returncode == 0 and "OK:" in sy.stdout, (label, sy.stderr)
                assert e.returncode == 0, (name, label, e.returncode, e.stderr[-600:])

        # Mutation F5: disable the bare-CR + comment refusal.
        write_raw("c.tsv", ("# c\rsample\tantibody\r" + "\r".join(
            "%s\t%s" % (s, "H3K4me3" if i < 2 else "")
            for i, s in enumerate(samples)) + "\r").encode())
        guard_old = 'if re.search(r"\\r(?!\\n)", text) and any('
        guard_new = 'if False and re.search(r"\\r(?!\\n)", text) and any('
        m5_ab = make_mutant("f5ab", ab_script, [(guard_old, guard_new)])
        m5_sy = make_mutant("f5sy", sync_script, [(guard_old, guard_new)])
        m = run_ab(ws / "c.tsv", script=m5_ab)
        assert m.returncode == 0 and m.stdout.strip() == "H3K4me3", (
            m.returncode, m.stdout, m.stderr)
        msy = run_sync(script=m5_sy)
        assert msy.returncode == 0 and "OK:" in msy.stdout, (msy.stdout, msy.stderr)
        assert run_engine().returncode != 0


@test
def metadata_comment_eof_and_quoted_comment_engine_parity():
    """R4-1/R4-2: a trailing '#' comment without a final newline and a '#'
    line inside a multi-line quoted header must never give helper-OK/
    engine-fail. Engine 0.38.0 directions are asserted per case, and mutants
    disabling each guard must reproduce the helper-OK/engine-fail."""
    import shutil

    with tempfile.TemporaryDirectory(prefix="chip-r4-") as tmp:
        ws = H.make_workspace(Path(tmp) / "ws")
        shutil.copytree(str(H.ROOT / "modules"), str(ws / "modules"))
        (ws / "envs").symlink_to(H.ROOT / "envs", target_is_directory=True)
        shutil.copytree(str(H.ROOT / "profiles"), str(ws / "profiles"))
        raw = ws / "test" / "fixtures" / "raw"
        raw.rmdir()
        raw.symlink_to(H.ROOT / "test" / "fixtures" / "raw", target_is_directory=True)
        base_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
        samples = ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                   "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        ab_script = H.ROOT / "scripts" / "metadata_antibodies.py"
        sync_script = H.ROOT / "scripts" / "check_metadata_sync.py"

        def set_table(name):
            text = re.sub(r'(?m)^metadata_file = "test/fixtures/samples\.tsv"$',
                          'metadata_file = "%s"' % name, base_text)
            (ws / "main.oxoflow").write_text(text, encoding="utf-8")

        def write_raw(name, raw_bytes):
            (ws / name).write_bytes(raw_bytes)
            set_table(name)

        def run_engine():
            return subprocess.run(
                [H.OXO, "dry-run", "main.oxoflow", "--rerun",
                 "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=180)

        def run_sync(script=None):
            return subprocess.run(
                [sys.executable, str(script or sync_script),
                 "main.oxoflow", "--profile", "multi_antibody"],
                cwd=str(ws), capture_output=True, text=True, timeout=60)

        def run_ab(path, script=None):
            return subprocess.run(
                [sys.executable, str(script or ab_script), str(path)],
                cwd=str(ws), capture_output=True, text=True, timeout=60)

        def make_mutant(tag, orig, replacements):
            mdir = ws / ("mut_" + tag)
            mdir.mkdir(exist_ok=True)
            src = orig.read_text(encoding="utf-8")
            for old, new in replacements:
                assert src.count(old) == 1, (orig.name, old[:60], src.count(old))
                src = src.replace(old, new)
            out = mdir / orig.name
            out.write_text(src, encoding="utf-8")
            if orig.name == "check_metadata_sync.py":
                shutil.copytree(str(H.ROOT / "scripts" / "_tomllib"),
                                str(mdir / "_tomllib"))
            return out

        for name, delim in (("r4.tsv", "\t"), ("r4.csv", ",")):
            def table(eol="\n", end_eol=True, mid_comment=False):
                lines = ["sample" + delim + "antibody"]
                if mid_comment:
                    lines.append("# mid")
                for i, s in enumerate(samples):
                    lines.append("%s%s%s" % (s, delim,
                                             "H3K4me3" if i < 2 else ""))
                txt = eol.join(lines)
                return (txt + (eol if end_eol else "")).encode()

            # ---- R4-1: trailing '#' comment without a final newline ----
            bad_eof = (
                ("lf-eof", table() + b"# end comment"),
                ("crlf-eof", table(eol="\r\n") + b"# end comment"),
                ("hash-only", table() + b"#"),
                ("two-comments", table() + b"# c1\n# c2"),
                ("trailing-spaces", table() + b"# end   "),
            )
            for label, raw in bad_eof:
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                assert ab.returncode != 0 and "final newline" in ab.stderr, (
                    name, label, ab.stdout, ab.stderr)
                assert sy.returncode != 0 and "final newline" in sy.stderr, (
                    name, label, sy.stdout, sy.stderr)
                e = run_engine()
                assert e.returncode != 0, (name, label, e.returncode, e.stderr[-600:])

            # Positive controls: LF- or CRLF-terminated comments, mid-table
            # comments, comment after blank line -> helpers AND engine accept.
            ok_eof = (
                ("lf-comment-newline", table() + b"# end comment\n"),
                ("crlf-comment-crlf", table(eol="\r\n") + b"# end comment\r\n"),
                ("mid-comment", table(mid_comment=True)),
                ("blank-then-comment", (b"sample" + delim.encode() + b"antibody\n\n# c\n"
                                        + table().split(b"\n", 1)[1])),
            )
            for label, raw in ok_eof:
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                e = run_engine()
                assert ab.returncode == 0 and ab.stdout.strip() == "H3K4me3", (
                    name, label, ab.stdout, ab.stderr)
                assert sy.returncode == 0 and "OK:" in sy.stdout, (label, sy.stderr)
                assert e.returncode == 0, (name, label, e.returncode, e.stderr[-600:])

            # ---- R4-2: '#' line inside a multi-line quoted header ----
            rows = ("\n".join(
                "%s%s%s" % (s, delim, "H3K4me3" if i < 2 else "")
                for i, s in enumerate(samples)) + "\n").encode()
            bad_quoted = (
                ("quoted-hash-multiline",
                 ("sample" + delim + '"antibody\n#x\n"\n').encode() + rows),
                ("quoted-hash-close-line2",
                 ("sample" + delim + '"antibody\n#x"\n').encode() + rows),
            )
            for label, raw in bad_quoted:
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                assert ab.returncode != 0 and "antibody" in ab.stderr, (
                    name, label, ab.stdout, ab.stderr)
                assert sy.returncode != 0 and "antibody" in sy.stderr, (
                    name, label, sy.stdout, sy.stderr)
                e = run_engine()
                assert e.returncode != 0 and (
                    "metadata column 'antibody'" in e.stderr
                    or "no metadata row defines" in e.stderr), (
                    name, label, e.returncode, e.stderr[-800:])
            # Positive controls: quoted multi-line headers whose cell trims
            # to 'antibody' (newline/blank-line padding only, no '#' data).
            ok_quoted = (
                ("quoted-newline-pad",
                 ("sample" + delim + '"antibody\n"\n').encode() + rows),
                ("quoted-blank-pad",
                 ("sample" + delim + '"antibody\n\n"\n').encode() + rows),
            )
            for label, raw in ok_quoted:
                write_raw(name, raw)
                ab = run_ab(ws / name)
                sy = run_sync()
                e = run_engine()
                assert ab.returncode == 0 and ab.stdout.strip() == "H3K4me3", (
                    name, label, ab.stdout, ab.stderr)
                assert sy.returncode == 0 and "OK:" in sy.stdout, (label, sy.stderr)
                assert e.returncode == 0, (name, label, e.returncode, e.stderr[-600:])

        # ---- mutations: each new guard is load-bearing in both helpers ----
        write_raw("r4.tsv", ("\n".join(
            ["sample\tantibody"]
            + ["%s\t%s" % (s, "H3K4me3" if i < 2 else "")
               for i, s in enumerate(samples)]) + "\n# end comment").encode())
        r41_old = "if unterminated_comment:"
        r41_new = "if False and unterminated_comment:"
        for tag, orig in (("r41ab", ab_script), ("r41sy", sync_script)):
            mut = make_mutant(tag, orig, [(r41_old, r41_new)])
            if orig is ab_script:
                m = run_ab(ws / "r4.tsv", script=mut)
                assert m.returncode == 0 and m.stdout.strip() == "H3K4me3", (
                    m.returncode, m.stdout, m.stderr)
            else:
                m = run_sync(script=mut)
                assert m.returncode == 0 and "OK:" in m.stdout, (m.stdout, m.stderr)
            e = run_engine()
            assert e.returncode != 0, (tag, e.returncode)

        quoted_bad = ("sample\t\"antibody\n#x\n\"\n" + "\n".join(
            "%s\t%s" % (s, "H3K4me3" if i < 2 else "")
            for i, s in enumerate(samples)) + "\n").encode()
        write_raw("r4.tsv", quoted_bad)
        r42_old = "lines, unterminated_comment = table_lines_without_comments(text, delimiter)"
        r42_new = ("lines = [ln for ln in text.split(\"\\n\") "
                   "if ln != \"\" and not ln.startswith(\"#\")]\n"
                   "    unterminated_comment = False")
        for tag, orig in (("r42ab", ab_script), ("r42sy", sync_script)):
            mut = make_mutant(tag, orig, [(r42_old, r42_new)])
            if orig is ab_script:
                m = run_ab(ws / "r4.tsv", script=mut)
                assert m.returncode == 0 and m.stdout.strip() == "H3K4me3", (
                    m.returncode, m.stdout, m.stderr)
            else:
                m = run_sync(script=mut)
                assert m.returncode == 0 and "OK:" in m.stdout, (m.stdout, m.stderr)
            e = run_engine()
            assert e.returncode != 0, (tag, e.returncode)


def main():
    failed = 0
    for fn in TESTS:
        try:
            fn()
            print(f"ok   {fn.__name__}")
        except Exception:  # noqa: BLE001
            failed += 1
            print(f"FAIL {fn.__name__}:")
            traceback.print_exc()
    print(f"\nreview-fix tests: {len(TESTS) - failed}/{len(TESTS)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
