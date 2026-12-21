#!/usr/bin/env python3
"""Regression tests for the PR #20 review findings (B1/B2 and nits N1-N7).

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
        assert _read(ws / out) == "S1_REP1\t0.0000000000\n"
        # empty peak BED (valid zero-peak MACS3 output): 0.0 without calling intersectBed
        _write(ws / peak, "")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_INTERSECTBED_FAIL": "1"}))
        assert proc.returncode == 0, proc.stderr
        assert _read(ws / out) == "S1_REP1\t0.0000000000\n"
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
        assert _read(ws / nout) == "S1_REP1\t0.0000000000\n"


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
