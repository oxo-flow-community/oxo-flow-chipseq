#!/usr/bin/env python3
"""Executed rule-shell tests with deterministic boundary stubs.

These execute the real rendered bash commands (from dry-run --json) against
the real repository scripts/assets and minimal synthetic FASTQ/BAM-text
inputs. They assert numeric read provenance, exact tool arguments, fail-closed
behavior, stale-output cleanup, rerun behavior, and mutation sensitivity.
"""
import gzip
import os
import re
import shutil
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


def _count_fastq(path):
    with gzip.open(path, "rt") as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip()]
    assert len(lines) % 4 == 0, (path, len(lines))
    return len(lines) // 4


def _write(path, text="data\n"):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return p


def _setup(tmp):
    ws = H.make_workspace(tmp)
    bin_dir = H.install_stubs(tmp)
    return ws, bin_dir, H.shell_env(bin_dir)


def _me(env, extra):
    out = dict(env)
    out.update(extra)
    return out


def _read(path):
    p = Path(path)
    return p.read_text(encoding="utf-8") if p.exists() else ""


def _reads(bam_text, prefix="READ\t"):
    return [ln for ln in bam_text.splitlines() if ln.startswith(prefix)]


@test
def multilibrary_read_provenance_and_numeric_merge():
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    with tempfile.TemporaryDirectory(prefix="chip-multilib-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        raw = ws / "test/fixtures/raw"
        H.write_fastq_gz(raw / "S1_REP1.Lb_R1.fastq.gz", ["Lb_r0", "Lb_r1", "Lb_r2"])
        H.write_fastq_gz(raw / "S1_REP1.Lb_R2.fastq.gz", ["Lb_r0", "Lb_r1", "Lb_r2"])
        H.write_fastq_gz(raw / "S1_REP1.Lb2_R1.fastq.gz", ["Lb2_r0", "Lb2_r1", "Lb2_r2", "Lb2_r3", "Lb2_r4"])
        H.write_fastq_gz(raw / "S1_REP1.Lb2_R2.fastq.gz", ["Lb2_r0", "Lb2_r1", "Lb2_r2", "Lb2_r3", "Lb2_r4"])
        for lib, n in (("Lb", 3), ("Lb2", 5)):
            tcmd = H.run_rule(plan, f"qc::trimgalore_library_{lib}_S1_REP1")["command"]
            H.run_shell(tcmd, ws, env, expect_rc=0)
            assert _count_fastq(ws / f"results/trimgalore/S1_REP1.{lib}_1_val_1.fq.gz") == n
            assert _count_fastq(ws / f"results/trimgalore/S1_REP1.{lib}_2_val_2.fq.gz") == n
        # trim stub copied each library's own input, so the two trimmed files differ
        assert (ws / "results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz").read_bytes() != (
            ws / "results/trimgalore/S1_REP1.Lb2_1_val_1.fq.gz"
        ).read_bytes()
        for lib, n in (("Lb", 3), ("Lb2", 5)):
            acmd = H.run_rule(plan, f"align::bwa_mem_library_{lib}_S1_REP1")["command"]
            H.run_shell(acmd, ws, env, expect_rc=0)
            bam = _read(ws / f"results/bwa/library/S1_REP1.{lib}.bam")
            assert len(_reads(bam)) == n, (lib, len(_reads(bam)))
            assert "SECONDARY" not in bam, "secondary (0x100) alignment was not filtered"
            assert "SUPPLEMENTARY\tflag=2048" in bam, "supplementary (0x800) must be retained (upstream parity)"
            assert f"ID:S1_REP1.{lib}" in bam and f"LB:S1_REP1.{lib}" in bam, bam.splitlines()[0]
            assert "SM:S1_REP1" in bam
            scmd = H.run_rule(plan, f"align::sort_align_library_{lib}_S1_REP1")["command"]
            H.run_shell(scmd, ws, env, expect_rc=0)
            assert (ws / f"results/bwa/library/S1_REP1.{lib}.sorted.bam").stat().st_size > 0
        mcmd = H.run_rule(plan, "align::mergesamfiles_S1_REP1")["command"]
        H.run_shell(mcmd, ws, env, expect_rc=0)
        merged = _read(ws / "results/bwa/merged_library/S1_REP1.mLb.sorted.bam")
        merged_reads = _reads(merged)
        lb_reads = _reads(_read(ws / "results/bwa/library/S1_REP1.Lb.bam"))
        lb2_reads = _reads(_read(ws / "results/bwa/library/S1_REP1.Lb2.bam"))
        assert len(merged_reads) == 8 == len(lb_reads) + len(lb2_reads), len(merged_reads)
        assert len(merged_reads) != 2 * len(lb_reads) and len(merged_reads) != 2 * len(lb2_reads)
        names = {ln.split("\t")[1] for ln in merged_reads}
        assert {"Lb_r0", "Lb2_r0", "Lb2_r4"} <= names
        headers = [ln for ln in merged.splitlines() if ln.startswith("RGHEADER|")]
        assert len(headers) == 2 and len(set(headers)) == 2, headers
        assert "ID:S1_REP1.Lb" in "".join(headers) and "ID:S1_REP1.Lb2" in "".join(headers)
        # 0x800 kept, 0x100 filtered (one supplementary line per library BAM)
        assert merged.count("SUPPLEMENTARY\tflag=2048") == 2
        assert "SECONDARY" not in merged


@test
def multilibrary_rejects_legacy_fallback_failure_and_mutation():
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    tcmd = H.run_rule(plan, "qc::trimgalore_library_Lb2_S1_REP1")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-multilib-guard-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        raw = ws / "test/fixtures/raw"
        H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", ["legacy_r0", "legacy_r1", "legacy_r2", "legacy_r3"])
        H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", ["legacy_r0", "legacy_r1", "legacy_r2", "legacy_r3"])
        # Multi-library run with only the legacy pair must fail closed (no silent doubling).
        proc = H.run_shell(tcmd, ws, env)
        assert proc.returncode != 0, "multi-library fallback to legacy FASTQ pair silently succeeded"
        assert "only accepted when library_ids has one entry" in proc.stderr, proc.stderr
        assert not (ws / "results/trimgalore/S1_REP1.Lb2_1_val_1.fq.gz").exists()
        # Mutation: removing the NLIBS==1 guard makes the same run succeed and duplicate reads.
        mutated = tcmd.replace(
            'elif [ -s "$RAW1" ] && [ -s "$RAW2" ] && [ "$NLIBS" -eq 1 ]; then',
            'elif [ -s "$RAW1" ] && [ -s "$RAW2" ]; then', 1)
        assert mutated != tcmd
        H.run_shell(mutated, ws, env, expect_rc=0)
        assert _count_fastq(ws / "results/trimgalore/S1_REP1.Lb2_1_val_1.fq.gz") == 4


@test
def read_qc_stale_cleanup_failure_injection_and_rerun():
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    tcmd = H.run_rule(plan, "qc::trimgalore_library_Lb_S1_REP1")["command"]
    out1 = "results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz"
    with tempfile.TemporaryDirectory(prefix="chip-stale-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        raw = ws / "test/fixtures/raw"
        H.write_fastq_gz(raw / "S1_REP1.Lb_R1.fastq.gz", ["r0", "r1", "r2"])
        H.write_fastq_gz(raw / "S1_REP1.Lb_R2.fastq.gz", ["r0", "r1", "r2"])
        _write(ws / out1, "STALE\n")
        proc = H.run_shell(tcmd, ws, _me(env, {"STUB_TRIM_GALORE_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (ws / out1).exists(), "stale trimmed output survived a failed rerun"
        _write(ws / out1, "STALE\n")
        proc = H.run_shell(tcmd, ws, _me(env, {"STUB_TRIM_GALORE_NOOUT": "1"}))
        assert proc.returncode != 0, "missing outputs were not rejected"
        assert not (ws / out1).exists()
        _write(ws / out1, "STALE\n")
        H.run_shell(tcmd, ws, env, expect_rc=0)
        assert b"STALE" not in (ws / out1).read_bytes()
        assert _count_fastq(ws / out1) == 3
        # Mutation: removing the pre-run rm lets the stale output survive a failed rerun.
        _write(ws / out1, "STALE\n")
        mutated = "\n".join(ln for ln in tcmd.splitlines() if not ln.startswith("rm -f results/trimgalore/S1_REP1.Lb_1_val_1"))
        assert mutated != tcmd
        proc = H.run_shell(mutated, ws, _me(env, {"STUB_TRIM_GALORE_FAIL": "1"}))
        assert proc.returncode != 0
        assert (ws / out1).exists() and b"STALE" in (ws / out1).read_bytes()


@test
def aligner_branches_select_raw_or_trimmed_reads():
    with tempfile.TemporaryDirectory(prefix="chip-aligners-") as tmp:
        idx = Path(tmp) / "indexes"
        (idx / "bowtie2").mkdir(parents=True)
        _write(idx / "bowtie2/genome.rev.1.bt2")
        (idx / "star").mkdir(parents=True)
        _write(idx / "chromap.index")
        extra = {
            "bwa": [],
            "bowtie2": ["--arg", f"bowtie2_index={idx / 'bowtie2'}"],
            "chromap": ["--arg", f"chromap_index={idx / 'chromap.index'}"],
            "star": ["--arg", f"star_index={idx / 'star'}"],
        }
        expected_rule = {
            "bwa": "align::bwa_mem_library_Lb_S1_REP1",
            "bowtie2": "align::bowtie2_align_library_Lb_S1_REP1",
            "chromap": "align::chromap_align_library_Lb_S1_REP1",
            "star": "align::star_align_library_Lb_S1_REP1",
        }
        for aligner in ("bwa", "bowtie2", "chromap", "star"):
            for skip_trim in (False, True):
                args = ["--arg", f"aligner={aligner}"] + extra[aligner]
                if skip_trim:
                    args += ["--arg", "skip_trimming=true"]
                plan, _ = H.plan_dry_run(args)
                ws = H.make_workspace(Path(tmp) / f"{aligner}-{skip_trim}")
                bin_dir = H.install_stubs(tmp)
                log = Path(tmp) / f"args-{aligner}-{skip_trim}.log"
                env = H.shell_env(bin_dir, {"STUB_ARGS_LOG": str(log)})
                raw = ws / "test/fixtures/raw"
                H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", ["a0", "a1"])
                H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", ["a0", "a1"])
                if not skip_trim:
                    tcmd = H.run_rule(plan, "qc::trimgalore_library_Lb_S1_REP1")["command"]
                    H.run_shell(tcmd, ws, _me(env, {"STUB_ARGS_LOG": str(Path(tmp) / f"trim-{aligner}.log")}), expect_rc=0)
                    expect_fq = "results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz"
                else:
                    expect_fq = "S1_REP1_R1.fastq.gz"
                cmd = H.run_rule(plan, expected_rule[aligner])["command"]
                H.run_shell(cmd, ws, env, expect_rc=0)
                alog = _read(log)
                assert expect_fq in alog, (aligner, skip_trim, alog)
                out = _read(ws / "results/bwa/library/S1_REP1.Lb.bam")
                assert len(_reads(out)) == 2, (aligner, skip_trim, out[:200])
                assert "ID:S1_REP1.Lb" in out, (aligner, skip_trim, out.splitlines()[:2])
        # Missing trimmed reads with skip_trimming=false fail closed and remove a stale BAM.
        plan, _ = H.plan_dry_run(["--arg", "aligner=bwa"])
        with tempfile.TemporaryDirectory(prefix="chip-aligner-fail-") as tmp2:
            ws, bin_dir, env = _setup(tmp2)
            H.write_fastq_gz(ws / "test/fixtures/raw/S1_REP1_R1.fastq.gz", ["a0", "a1"])
            H.write_fastq_gz(ws / "test/fixtures/raw/S1_REP1_R2.fastq.gz", ["a0", "a1"])
            _write(ws / "results/bwa/library/S1_REP1.Lb.bam", "STALE\n")
            cmd = H.run_rule(plan, "align::bwa_mem_library_Lb_S1_REP1")["command"]
            proc = H.run_shell(cmd, ws, env)
            assert proc.returncode != 0 and "trimmed reads missing" in proc.stderr
            assert not (ws / "results/bwa/library/S1_REP1.Lb.bam").exists()


@test
def frip_numeric_and_peak_shells():
    plan, _ = H.plan_dry_run()
    with tempfile.TemporaryDirectory(prefix="chip-frip-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        bam = ws / "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam"
        lines = ["RGHEADER|@RG\\tID:S1_REP1"] + ["READ\tr0\tinpeak=1", "READ\tr1\tinpeak=1"] + [
            f"READ\tr{i}\tinpeak=0" for i in range(2, 8)
        ]
        _write(bam, "\n".join(lines) + "\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak", "chr1\t1\t2\tp\n")
        cmd = H.run_rule(plan, "peaks::frip_score_S1_REP1")["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        val = _read(ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt").strip()
        assert val == "S1_REP1\t0.2500000000", val
        # zero mapped reads must fail closed, not emit NaN/empty
        _write(bam, "RGHEADER|@RG\\tID:S1_REP1\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "no mapped reads" in proc.stderr
        # macs3_callpeak: gsize validation, success, stale pileup cleanup, no-output failure
        H.write_fastq_gz(ws / "test/fixtures/raw/S1_REP1_R1.fastq.gz", ["a"])
        H.write_fastq_gz(ws / "test/fixtures/raw/S1_REP1_R2.fastq.gz", ["a"])
        _write(ws / "results/khmer/kmers.txt", "20000\n")
        _write(ws / "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam", "READ\ta\tflag=0\n")
        _write(ws / "results/bwa/merged_library/C1_REP1.mLb.clN.sorted.bam", "READ\tc\tflag=0\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_treat_pileup.bdg", "STALE\n")
        mcmd = H.run_rule(plan, "peaks::macs3_callpeak_S1_REP1")["command"]
        H.run_shell(mcmd, ws, env, expect_rc=0)
        assert not (ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_treat_pileup.bdg").exists()
        assert (ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak").stat().st_size > 0
        _write(ws / "results/khmer/kmers.txt", "not-a-number\n")
        proc = H.run_shell(mcmd, ws, env)
        assert proc.returncode != 0 and "invalid genome size" in proc.stderr
        _write(ws / "results/khmer/kmers.txt", "20000\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak", "STALE\n")
        proc = H.run_shell(mcmd, ws, _me(env, {"STUB_MACS3_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not (ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak").exists()
        # multiqc_custom_peaks numeric peak count
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak", "a\nb\nc\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt", "S1_REP1\t0.25\n")
        ccmd = H.run_rule(plan, "peaks::multiqc_custom_peaks_S1_REP1")["command"]
        H.run_shell(ccmd, ws, env, expect_rc=0)
        pc = _read(ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv")
        assert "S1_REP1\t3" in pc, pc
        # R plot rules: success + fail-closed on missing outputs
        for rname, rcmd in (
            ("peaks::plot_macs3_qc", H.run_rule(plan, "peaks::plot_macs3_qc")["command"]),
            ("peaks::plot_homer_annotatepeaks", H.run_rule(plan, "peaks::plot_homer_annotatepeaks")["command"]),
        ):
            proc = H.run_shell(rcmd, ws, env)
            assert proc.returncode == 0, (rname, proc.stderr[-800:])
            outs = H.run_rule(plan, rname)["outputs_expanded"]
            for o in outs:
                assert Path(ws / o).exists() and Path(ws / o).stat().st_size > 0, (rname, o)
            proc = H.run_shell(rcmd, ws, _me(env, {"STUB_RSCRIPT_NOOUT": "1"}))
            assert proc.returncode != 0, f"{rname} accepted missing tool outputs"


@test
def multiqc_skip_shell_stale_and_failure():
    plan, _ = H.plan_dry_run(["--arg", "multiqc_title=My ChIP Report"])
    cmd = H.run_rule(plan, "report::multiqc")["command"]
    assert 'MQC_CMD=(multiqc -f --title "My ChIP Report"' in cmd
    with tempfile.TemporaryDirectory(prefix="chip-mqc-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        base = ws / "results/multiqc/broad_peak"
        _write(base / "multiqc_report.html", "STALE REPORT\n")
        _write(base / "multiqc_data/stale.txt", "STALE\n")
        _write(base / "multiqc_plots/stale.txt", "STALE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        report = _read(base / "multiqc_report.html")
        assert "title=My ChIP Report" in report, report
        assert "STALE" not in report
        assert not (base / "multiqc_data/stale.txt").exists()
        assert not (base / "multiqc_plots/stale.txt").exists()
        assert (base / "multiqc_data/multiqc_general_stats.txt").exists()
        # failed rerun clears the stale report before invoking the tool
        _write(base / "multiqc_report.html", "STALE REPORT\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_MULTIQC_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (base / "multiqc_report.html").exists(), "stale MultiQC report survived a failed rerun"
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_MULTIQC_NOOUT": "1"}))
        assert proc.returncode != 0
        # skip_consensus_peaks plan still runs the shell with the surviving summary
        pskip, _ = H.plan_dry_run(["--arg", "skip_consensus_peaks=true"])
        skip_cmd = H.run_rule(pskip, "report::multiqc")["command"]
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        assert (base / "multiqc_report.html").exists()
    # multi-antibody MultiQC shell
    pm, _ = H.plan_dry_run(["--profile", "multi_antibody"])
    with tempfile.TemporaryDirectory(prefix="chip-mqc-multi-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        H.run_shell(H.run_rule(pm, "report::multiqc_multi")["command"], ws, env, expect_rc=0)
        assert (ws / "results/multiqc/broad_peak/multiqc_report.html").exists()


@test
def igv_shells_pinned_inputs_skip_and_multi_antibody():
    pair_ids = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"]
    ip_ids = ["S1_REP1", "S1_REP2"]
    with tempfile.TemporaryDirectory(prefix="chip-igv-") as tmp:
        plan, _ = H.plan_dry_run()
        ws, bin_dir, env = _setup(tmp)
        for p in pair_ids:
            _write(ws / f"results/bwa/merged_library/bigwig/{p}.mLb.clN.bigWig", "bw\n")
        for p in ip_ids:
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{p}_peaks.broadPeak", "pk\n")
        cons = ws / "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3"
        _write(cons / "H3K4me3.consensus_peaks.bed", "bed\n")
        _write(cons / "H3K4me3.consensus_peaks.antibody.txt",
               "H3K4me3.consensus_peaks.bed\tresults/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed\n")
        # stale files from removed samples must never enter the session
        _write(ws / "results/bwa/merged_library/bigwig/STALE.mLb.clN.bigWig", "stale\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/STALE_peaks.broadPeak", "stale\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/consensus/STALE/STALE.consensus_peaks.bed", "stale\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/consensus/STALE/STALE.consensus_peaks.antibody.txt",
               "STALE.consensus_peaks.bed\tresults/bwa/merged_library/macs3/broad_peak/consensus/STALE/STALE.consensus_peaks.bed\n")
        cmd = H.run_rule(plan, "report::igv")["command"]
        assert "find results" not in cmd and "find . " not in cmd
        H.run_shell(cmd, ws, env, expect_rc=0)
        xml = _read(ws / "results/igv/broad_peak/igv_session.xml")
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 7, listed
        assert not any("STALE" in x for x in listed)
        for p in pair_ids:
            assert f"bigwig/{p}.mLb.clN.bigWig" in xml
        for p in ip_ids:
            assert f"{p}_peaks.broadPeak" in xml
        cons_rel = ("results/bwa/merged_library/macs3/broad_peak/consensus/"
                    "H3K4me3/H3K4me3.consensus_peaks.bed")
        assert f"{cons_rel}\t0,0,178" in listed, listed
        assert f'<Resource path="../../../{cons_rel}"/>' in xml, xml
        assert "H3K4me3/results/" not in xml and "consensus/H3K4me3/consensus/H3K4me3" not in xml
        H.assert_igv_resources_exist(ws / "results/igv/broad_peak/igv_session.xml", 7)
        # Mutation: the old '../../' prefix (with results/... entries) puts
        # every resource under results/results/... and resolves to nothing.
        old_prefix_cmd = cmd.replace("--path_prefix '../../../'", "--path_prefix '../../'", 1)
        assert old_prefix_cmd != cmd
        H.run_shell(old_prefix_cmd, ws, env, expect_rc=0)
        bad_xml = ws / "results/igv/broad_peak/igv_session.xml"
        missing = H.igv_missing_resource_paths(bad_xml)
        assert len(missing) == 7, missing
        assert all("/results/results/" in str((bad_xml.parent / p).resolve()) for p in missing), missing
        # restore the good-session state used by the fail-closed cases below
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert (ws / "results/genome/genome.fa").stat().st_size > 0
        # missing current bigWig fails closed (stale file does not satisfy it)
        (ws / "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig").unlink()
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing bigWig for current pair S1_REP1" in proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()
        _write(ws / "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig", "bw\n")
        # missing consensus fails when consensus is expected
        shutil.rmtree(cons)
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "consensus bed missing" in proc.stderr
        # skip_consensus_peaks=true accepts the absent consensus (upstream empty channel)
        pskip, _ = H.plan_dry_run(["--arg", "skip_consensus_peaks=true"])
        skip_cmd = H.run_rule(pskip, "report::igv")["command"]
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 6 and not any("consensus" in x for x in listed), listed
        # narrow_peak IGV pins narrow paths
        _write(ws / "results/bwa/merged_library/macs3/narrow_peak/S1_REP1_peaks.narrowPeak", "np\n")
        _write(ws / "results/bwa/merged_library/macs3/narrow_peak/S1_REP2_peaks.narrowPeak", "np\n")
        ncons = ws / "results/bwa/merged_library/macs3/narrow_peak/consensus/H3K4me3"
        _write(ncons / "H3K4me3.consensus_peaks.bed", "bed\n")
        _write(ncons / "H3K4me3.consensus_peaks.antibody.txt",
               "H3K4me3.consensus_peaks.bed\tresults/bwa/merged_library/macs3/narrow_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed\n")
        pn, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        H.run_shell(H.run_rule(pn, "report::igv_narrow")["command"], ws, env, expect_rc=0)
        nxml = _read(ws / "results/igv/narrow_peak/igv_session.xml")
        assert "narrow_peak/S1_REP1_peaks.narrowPeak" in nxml
        assert "broad_peak/S1_REP1_peaks.broadPeak" not in nxml
        ncons_rel = ("results/bwa/merged_library/macs3/narrow_peak/consensus/"
                     "H3K4me3/H3K4me3.consensus_peaks.bed")
        assert f'<Resource path="../../../{ncons_rel}"/>' in nxml, nxml
        assert "H3K4me3/results/" not in nxml and "consensus/H3K4me3/consensus/H3K4me3" not in nxml
        H.assert_igv_resources_exist(ws / "results/igv/narrow_peak/igv_session.xml", 7)
    # multi-antibody IGV enumerates only the current metadata antibodies
    pm, _ = H.plan_dry_run(["--profile", "multi_antibody"])
    with tempfile.TemporaryDirectory(prefix="chip-igv-multi-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        pairs = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2", "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2"]
        ips = ["S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"]
        for p in pairs:
            _write(ws / f"results/bwa/merged_library/bigwig/{p}.mLb.clN.bigWig", "bw\n")
        for p in ips:
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{p}_peaks.broadPeak", "pk\n")
        for ab in ("H3K4me3", "H3K27ac", "H3K9me3"):
            d = ws / f"results/bwa/merged_library/macs3/broad_peak/consensus/{ab}"
            _write(d / f"{ab}.consensus_peaks.bed", "bed\n")
            _write(d / f"{ab}.consensus_peaks.antibody.txt",
                   f"{ab}.consensus_peaks.bed\tresults/bwa/merged_library/macs3/broad_peak/consensus/{ab}/{ab}.consensus_peaks.bed\n")
        cmd = H.run_rule(pm, "report::igv_multi")["command"]
        # A stale consensus directory from a sample removed from metadata is
        # reported fail-closed (never silently enters or silently ignores drift).
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0
        assert "absent from metadata_file" in proc.stderr and "H3K9me3" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()
        shutil.rmtree(ws / "results/bwa/merged_library/macs3/broad_peak/consensus/H3K9me3")
        H.run_shell(cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 14, listed
        assert not any("H3K9me3" in x for x in listed), listed
        joined = "\n".join(listed)
        assert "H3K4me3.consensus_peaks.bed" in joined and "H3K27ac.consensus_peaks.bed" in joined
        mxml = _read(ws / "results/igv/broad_peak/igv_session.xml")
        for ab in ("H3K4me3", "H3K27ac"):
            rel = (f"results/bwa/merged_library/macs3/broad_peak/consensus/{ab}/"
                   f"{ab}.consensus_peaks.bed")
            assert f'<Resource path="../../../{rel}"/>' in mxml, mxml
            assert f"consensus/{ab}/results/" not in mxml and f"consensus/{ab}/consensus/{ab}" not in mxml
        H.assert_igv_resources_exist(ws / "results/igv/broad_peak/igv_session.xml", 14)
        # a current antibody missing its consensus fails closed
        (ws / "results/bwa/merged_library/macs3/broad_peak/consensus/H3K27ac/H3K27ac.consensus_peaks.bed").unlink()
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing consensus bed for current antibody H3K27ac" in proc.stderr
        # skip_consensus_peaks=true lets multi-antibody IGV run without consensus
        pskip, _ = H.plan_dry_run(["--profile", "multi_antibody", "--arg", "skip_consensus_peaks=true"])
        H.run_shell(H.run_rule(pskip, "report::igv_multi")["command"], ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 12 and not any("consensus" in x for x in listed), listed


@test
def reference_gated_and_stale_failclosed():
    with tempfile.TemporaryDirectory(prefix="chip-ref-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        plan, _ = H.plan_dry_run(["--arg", "make_chrom_sizes=true"])
        cmd = H.run_rule(plan, "reference::getchromsizes")["command"]
        # symlink fixture exists via references symlink; run command
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert (ws / "results/genome/chrom.sizes").stat().st_size > 0
        assert (ws / "results/genome/genome.fa.fai").stat().st_size > 0
        assert not (ws / "results/genome/genome.fa").exists(), "getchromsizes must not publish a symlink"
        # rerun overwrites stale declared outputs cleanly
        _write(ws / "results/genome/chrom.sizes", "STALE\n")
        _write(ws / "results/genome/genome.fa.fai", "STALE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert "STALE" not in _read(ws / "results/genome/chrom.sizes")
        # failure injection clears both declared outputs before any tool call
        _write(ws / "results/genome/chrom.sizes", "STALE\n")
        _write(ws / "results/genome/genome.fa.fai", "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_SAMTOOLS_NOOUT": "1"}))
        assert proc.returncode != 0 and "did not produce genome.fa.fai" in proc.stderr
        assert not (ws / "results/genome/chrom.sizes").exists()
        assert not (ws / "results/genome/genome.fa.fai").exists()
        assert not (ws / "results/genome/genome.fa").exists()
    with tempfile.TemporaryDirectory(prefix="chip-ref-idx-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        plan, _ = H.plan_dry_run(["--arg", "make_bwa_index=true",
                                  "--arg", "make_bowtie2_index=true", "--arg", "aligner=bwa"])
        # bowtie2 index builder is gated on aligner=bowtie2; verify separately
        bcmd = H.run_rule(plan, "reference::bwa_index_build")["command"]
        H.run_shell(bcmd, ws, env, expect_rc=0)
        assert (ws / "results/bwa/index/genome.amb").stat().st_size > 0
        for o in ("results/bwa/index/genome.amb", "results/bwa/index/genome.bwt"):
            _write(ws / o, "STALE\n")
        proc = H.run_shell(bcmd, ws, _me(env, {"STUB_BWA_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not (ws / "results/bwa/index/genome.amb").exists()
        pb, _ = H.plan_dry_run(["--arg", "aligner=bowtie2", "--arg", "make_bowtie2_index=true"])
        H.run_shell(H.run_rule(pb, "reference::bowtie2_index_build")["command"], ws, env, expect_rc=0)
        assert (ws / "results/bowtie2/index/genome.rev.1.bt2").stat().st_size > 0
        pc, _ = H.plan_dry_run(["--arg", "aligner=chromap", "--arg", "make_chromap_index=true"])
        H.run_shell(H.run_rule(pc, "reference::chromap_index_build")["command"], ws, env, expect_rc=0)
        assert (ws / "results/chromap/index/genome.index").stat().st_size > 0


@test
def strict_stale_failclosed_sweep_and_mutation():
    plan, _ = H.plan_dry_run()
    rules = H.rule_map(plan)
    # rendered commands never contain fixed shared scratch names
    bad_re = re.compile(
        r"--TMP_DIR tmp|TMPDIR=.*PWD.*tmp|> tmp\.txt|tmp\.[A-Za-z0-9_]+\.filtered\.bam|"
        r"samtools sort .* -T (S1|C1)_REP|CollectMultipleMetrics.*--OUTPUT (S1|C1)_REP|"
        r"--savp=\"(S1|C1)_REP|-o \"(S1|C1)_REP[^/]*\.Lb\.sam|sort -T '\.'|"
        r"multiqc_config\.yml multiqc_config\.yml|> (bigwig|peaks|consensus|replace_paths\S*)\.|"
        r"find results -type f -name \"\*\.bigWig\"|find \. -name \"\*\.antibody\.txt\""
    )
    for name, r in rules.items():
        cmd = r.get("command") or ""
        assert not bad_re.search(cmd), f"{name}: fixed scratch/stale scan idiom in rendered shell"
    # unit-style fail-closed checks on representative rules
    cases = [
        ("align::stats_align_library_Lb_S1_REP1", "STUB_SAMTOOLS_NOOUT",
         "results/bwa/library/samtools_stats/S1_REP1.Lb.sorted.bam.stats"),
        ("tracks::ucsc_bedgraphtobigwig_S1_REP1", "STUB_BEDGRAPHTOBIGWIG_NOOUT",
         "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig"),
        ("filter::preseq_S1_REP1", "STUB_PRESEQ_NOOUT",
         "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.lc_extrap.txt"),
        ("peaks::homer_annotatepeaks_S1_REP1", "STUB_ANNOTATEPEAKS_PL_NOOUT",
         "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt"),
        ("consensus::subread_featurecounts", "STUB_FEATURECOUNTS_NOOUT",
         "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.featureCounts.txt"),
    ]
    with tempfile.TemporaryDirectory(prefix="chip-failclosed-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        for rname, env_var, out_rel in cases:
            cmd = rules[rname]["command"]
            _write(ws / out_rel, "STALE\n")
            proc = H.run_shell(cmd, ws, _me(env, {env_var: "1"}))
            assert proc.returncode != 0, f"{rname} accepted missing tool output"
            assert not (ws / out_rel).exists(), f"{rname} left stale output after failure"
        # mutation: deleting the stats_align rm line makes the same stale check fail
        rname, env_var, out_rel = cases[0]
        cmd = rules[rname]["command"]
        mutated = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith("rm -f results/bwa/library/samtools_stats/S1_REP1.Lb.sorted.bam.stats"))
        assert mutated != cmd
        _write(ws / out_rel, "STALE\n")
        proc = H.run_shell(mutated, ws, _me(env, {env_var: "1"}))
        assert proc.returncode != 0
        assert (ws / out_rel).exists() and "STALE" in _read(ws / out_rel)
        # preseq command-log and metrics validation on success (stub writes both)
        _write(ws / "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam", "READ\ta\tflag=0\n")
        H.run_shell(rules["filter::preseq_S1_REP1"]["command"], ws, env, expect_rc=0)
        assert (ws / "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.lc_extrap.txt").stat().st_size > 0



@test
def fastqc_shell_multilibrary_and_failclosed():
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    with tempfile.TemporaryDirectory(prefix="chip-fastqc-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        raw = ws / "test/fixtures/raw"
        H.write_fastq_gz(raw / "S1_REP1.Lb_R1.fastq.gz", ["a"])
        H.write_fastq_gz(raw / "S1_REP1.Lb_R2.fastq.gz", ["a"])
        H.write_fastq_gz(raw / "S1_REP1.Lb2_R1.fastq.gz", ["b0", "b1"])
        H.write_fastq_gz(raw / "S1_REP1.Lb2_R2.fastq.gz", ["b0", "b1"])
        out_html = "results/fastqc/S1_REP1.Lb2_1_fastqc.html"
        _write(ws / out_html, "STALE\n")
        cmd = H.run_rule(plan, "qc::fastqc_library_Lb2_S1_REP1")["command"]
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_FASTQC_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (ws / out_html).exists(), "stale FastQC output survived a failed rerun"
        H.run_shell(cmd, ws, env, expect_rc=0)
        for suf in ("1_fastqc.html", "2_fastqc.html"):
            assert (ws / f"results/fastqc/S1_REP1.Lb2_{suf}").stat().st_size > 0
        for suf in ("1_fastqc.zip", "2_fastqc.zip"):
            assert (ws / f"results/fastqc/zips/S1_REP1.Lb2_{suf}").stat().st_size > 0
        # multi-library FastQC rejects legacy fallback
        (ws / "test/fixtures/raw/S1_REP1.Lb2_R1.fastq.gz").unlink()
        H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", ["c"])
        H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", ["c"])
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "only accepted when library_ids has one entry" in proc.stderr


@test
def workflow_summary_shell_runs():
    plan, _ = H.plan_dry_run()
    cmd = H.run_rule(plan, "report::multiqc_workflow_summary")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-summary-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        H.run_shell(cmd, ws, env, expect_rc=0)
        out = ws / "results/multiqc/workflow_summary_mqc.yaml"
        assert out.stat().st_size > 0
        text = out.read_text(encoding="utf-8")
        assert "chipseq" in text.lower() or "workflow" in text.lower()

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
    print(f"\nshell tests: {len(TESTS) - failed}/{len(TESTS)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
