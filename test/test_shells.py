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
import xml.etree.ElementTree as ET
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
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2", "--arg", "min_trimmed_reads=1"])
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
        # Post-trim filter passes both libraries at threshold 1 and writes the
        # sorted passing list the merge shell consumes.
        tfcmd = H.run_rule(plan, "qc::trim_filter_S1_REP1")["command"]
        H.run_shell(tfcmd, ws, env, expect_rc=0)
        assert _read(ws / "results/trimgalore/qc/S1_REP1.passing_libraries.txt") == "Lb\nLb2\n"
        assert _read(ws / "results/trimgalore/qc/S1_REP1.status.txt").strip() == "1"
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
        assert val == "S1_REP1\t0.25", val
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
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak", "d\ne\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt", "S1_REP1\t0.25\n")
        ccmd = H.run_rule(plan, "peaks::multiqc_custom_peaks_S1_REP1")["command"]
        H.run_shell(ccmd, ws, env, expect_rc=0)
        pc = _read(ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv")
        assert "S1_REP1\t3" in pc, pc
        # R plot rules: both eligible IP samples need non-empty peaks and
        # HOMER annotations (gated inputs); success + fail-closed on missing outputs
        for sample in ("S1_REP1", "S1_REP2"):
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{sample}_peaks.broadPeak", "peak\n")
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{sample}_peaks.annotatePeaks.txt",
                   "PeakID\tChr\tStart\tEnd\tAnnotation\nP1\tchr1\t1\t10\tpromoter\n")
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
def igv_all_zero_marker_shells_and_mutations():
    """Executed IGV shells for the upstream all-zero peak/consensus case:
    aggregate marker 0 (broad/narrow) and per-antibody markers 0 (multi and
    narrow+multi) let IGV succeed with only bigWigs + genome; invalid markers
    fail closed, and mutations that force consensus to be required or ignore
    marker 0 fail."""
    pair_ids = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"]
    ip_ids = ["S1_REP1", "S1_REP2"]

    def seed_bigwigs(ws, pairs):
        for p in pairs:
            _write(ws / f"results/bwa/merged_library/bigwig/{p}.mLb.clN.bigWig", "bw\n")

    with tempfile.TemporaryDirectory(prefix="chip-igv-zero-") as tmp:
        plan, _ = H.plan_dry_run()
        ws, bin_dir, env = _setup(Path(tmp) / "broad")
        seed_bigwigs(ws, pair_ids)
        for p in ip_ids:
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{p}_peaks.broadPeak", "")
        marker = ws / "results/trimgalore/qc/peak_aggregate_broad_status.txt"
        _write(marker, "0\n")
        cmd = H.run_rule(plan, "report::igv")["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 4 and all("bigwig/" in x for x in listed), listed
        assert not any("_peaks." in x or "consensus" in x for x in listed), listed
        H.assert_igv_resources_exist(ws / "results/igv/broad_peak/igv_session.xml", 4)
        assert (ws / "results/genome/genome.fa").stat().st_size > 0
        # mutation: treating marker 0 as 1 requires consensus and fails closed
        mut = cmd.replace('0) skip_consensus="true" ;;',
                          '0) skip_consensus="false" ;;', 1)
        assert mut != cmd
        proc = H.run_shell(mut, ws, env)
        assert proc.returncode != 0 and "consensus bed missing" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()
        # invalid aggregate marker fails closed
        _write(marker, "2\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid aggregate gate status" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()

    with tempfile.TemporaryDirectory(prefix="chip-igv-zero-narrow-") as tmp:
        plan_n, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        ws, bin_dir, env = _setup(Path(tmp) / "narrow")
        seed_bigwigs(ws, pair_ids)
        for p in ip_ids:
            _write(ws / f"results/bwa/merged_library/macs3/narrow_peak/{p}_peaks.narrowPeak", "")
        marker = ws / "results/trimgalore/qc/peak_aggregate_narrow_status.txt"
        _write(marker, "0\n")
        cmd = H.run_rule(plan_n, "report::igv_narrow")["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/narrow_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 4 and all("bigwig/" in x for x in listed), listed
        assert not any("_peaks." in x or "consensus" in x for x in listed), listed
        H.assert_igv_resources_exist(ws / "results/igv/narrow_peak/igv_session.xml", 4)
        assert (ws / "results/genome/genome.fa").stat().st_size > 0
        mut = cmd.replace('0) skip_consensus="true" ;;',
                          '0) skip_consensus="false" ;;', 1)
        assert mut != cmd
        proc = H.run_shell(mut, ws, env)
        assert proc.returncode != 0 and "consensus bed missing" in proc.stderr, proc.stderr
        _write(marker, "bad\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid aggregate gate status" in proc.stderr, proc.stderr

    with tempfile.TemporaryDirectory(prefix="chip-igv-zero-multi-") as tmp:
        pm, _ = H.plan_dry_run(["--profile", "multi_antibody"])
        ws, bin_dir, env = _setup(Path(tmp) / "multi")
        pairs = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                 "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2"]
        ips = ["S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"]
        seed_bigwigs(ws, pairs)
        for p in ips:
            _write(ws / f"results/bwa/merged_library/macs3/broad_peak/{p}_peaks.broadPeak", "")
        for ab in ("H3K4me3", "H3K27ac"):
            _write(ws / f"results/trimgalore/qc/peak_consensus_broad_{ab}.txt", "0\n")
        cmd = H.run_rule(pm, "report::igv_multi")["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/broad_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 8 and all("bigwig/" in x for x in listed), listed
        assert not any("_peaks." in x or "consensus" in x for x in listed), listed
        H.assert_igv_resources_exist(ws / "results/igv/broad_peak/igv_session.xml", 8)
        assert (ws / "results/genome/genome.fa").stat().st_size > 0
        # mutation: ignoring marker 0 requires the cleaned consensus bed
        old_zero = "0)\n                    # This antibody had no non-empty eligible peaks (upstream empty channel).\n                    continue\n                    ;;"
        assert old_zero in cmd, cmd
        mut = cmd.replace(old_zero, "0) ;;", 1)
        proc = H.run_shell(mut, ws, env)
        assert proc.returncode != 0 and "missing consensus bed for current antibody" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/broad_peak/igv_session.xml").exists()
        _write(ws / "results/trimgalore/qc/peak_consensus_broad_H3K27ac.txt", "2\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid consensus gate status" in proc.stderr, proc.stderr

    with tempfile.TemporaryDirectory(prefix="chip-igv-zero-narrow-multi-") as tmp:
        pmn, _ = H.plan_dry_run([
            "--profile", "multi_antibody", "--arg", "narrow_peak=true"])
        ws, bin_dir, env = _setup(Path(tmp) / "narrow-multi")
        pairs = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                 "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2"]
        ips = ["S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"]
        seed_bigwigs(ws, pairs)
        for p in ips:
            _write(ws / f"results/bwa/merged_library/macs3/narrow_peak/{p}_peaks.narrowPeak", "")
        for ab in ("H3K4me3", "H3K27ac"):
            _write(ws / f"results/trimgalore/qc/peak_consensus_narrow_{ab}.txt", "0\n")
        cmd = H.run_rule(pmn, "report::igv_narrow_multi")["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        listed = _read(ws / "results/igv/narrow_peak/igv_files_orig.txt").splitlines()
        assert len(listed) == 8 and all("bigwig/" in x for x in listed), listed
        assert not any("_peaks." in x or "consensus" in x for x in listed), listed
        H.assert_igv_resources_exist(ws / "results/igv/narrow_peak/igv_session.xml", 8)
        assert (ws / "results/genome/genome.fa").stat().st_size > 0
        # mutation: ignoring marker 0 requires the cleaned narrow consensus bed
        old_zero = "0)\n                    # This antibody had no non-empty eligible peaks (upstream empty channel).\n                    continue\n                    ;;"
        assert old_zero in cmd, cmd
        mut = cmd.replace(old_zero, "0) ;;", 1)
        assert mut != cmd
        proc = H.run_shell(mut, ws, env)
        assert proc.returncode != 0 and "missing consensus bed for current antibody" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/narrow_peak/igv_session.xml").exists()
        # invalid per-antibody marker fails closed and clears the session XML
        _write(ws / "results/trimgalore/qc/peak_consensus_narrow_H3K27ac.txt", "2\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid consensus gate status" in proc.stderr, proc.stderr
        assert not (ws / "results/igv/narrow_peak/igv_session.xml").exists()


@test
def igv_all_dropped_genome_only_shells_and_mutations():
    """All pairs dropped by min_trimmed_reads leave every IGV input list empty.
    Upstream passes empty lists to igv_files_to_session.py and publishes a valid
    genome-only session plus genome.fa. Execute all four IGV shells (broad,
    narrow, multi-antibody, narrow+multi-antibody), assert rc 0, empty
    igv_files_orig.txt, valid genome-only XML with no resources/tracks and
    genome bytes preserved; restoring the removed non-empty list guard must
    fail closed."""
    all_pairs = list(H.DEFAULT_PAIRS)
    all_ips = list(H.DEFAULT_IPS)
    fixture_genome = (H.ROOT / "test/fixtures/references/genome.fa").read_bytes()

    def seed_all_dropped(ws, pairs, ips):
        qc = ws / "results/trimgalore/qc"
        for p in pairs:
            _write(qc / f"{p}.status.txt", "0\n")
        for p in ips:
            _write(qc / f"{p}.peak_status.txt", "0\n")

    def check_case(tmp, name, plan_args, rule_name, subdir, markers, guard_echo):
        plan, _ = H.plan_dry_run(plan_args)
        ws, bin_dir, env = _setup(Path(tmp) / name)
        seed_all_dropped(ws, all_pairs, all_ips)
        for rel, val in markers.items():
            _write(ws / rel, val)
        cmd = H.run_rule(plan, rule_name)["command"]
        H.run_shell(cmd, ws, env, expect_rc=0)
        xml = ws / "results/igv" / subdir / "igv_session.xml"
        orig = ws / "results/igv" / subdir / "igv_files_orig.txt"
        assert orig.exists() and _read(orig) == "", (name, _read(orig))
        resources, genome = H.assert_igv_resources_exist(xml, 0)
        assert resources == [], (name, resources)
        assert genome == "../../genome/genome.fa", (name, genome)
        root = ET.parse(str(xml)).getroot()
        assert root.findall("./Resources/Resource") == [], name
        assert root.findall("./Panel/Track") == [], name
        assert (ws / "results/genome/genome.fa").read_bytes() == fixture_genome, name
        bigwig_dir = ws / "results/bwa/merged_library/bigwig"
        assert not bigwig_dir.exists() or not list(bigwig_dir.glob("*.bigWig")), name
        # mutation: restoring the removed non-empty file-list guard fails closed
        marker = f'mv "$SCRATCH/igv_session.xml" "$SCRATCH/igv_files_orig.txt" results/igv/{subdir}/'
        assert marker in cmd, (name, marker)
        guard = '[ -s "$SCRATCH/igv_files_orig.txt" ] || { echo "%s" >&2; exit 1; }\n' % guard_echo
        mut = cmd.replace(marker, guard + marker, 1)
        assert mut != cmd
        proc = H.run_shell(mut, ws, env)
        assert proc.returncode != 0 and "produced an empty file list" in proc.stderr, (
            name, proc.returncode, proc.stderr)
        assert not xml.exists(), (name, "failed guard left session XML behind")

    with tempfile.TemporaryDirectory(prefix="chip-igv-alldropped-") as tmp:
        check_case(
            tmp, "broad", [], "report::igv", "broad_peak",
            {"results/trimgalore/qc/peak_aggregate_broad_status.txt": "0\n"},
            "[chipseq] igv produced an empty file list")
        check_case(
            tmp, "narrow", ["--arg", "narrow_peak=true"], "report::igv_narrow", "narrow_peak",
            {"results/trimgalore/qc/peak_aggregate_narrow_status.txt": "0\n"},
            "[chipseq] igv produced an empty file list")
        check_case(
            tmp, "multi", ["--profile", "multi_antibody"], "report::igv_multi", "broad_peak",
            {"results/trimgalore/qc/peak_aggregate_broad_status.txt": "0\n",
             "results/trimgalore/qc/peak_consensus_broad_H3K4me3.txt": "0\n",
             "results/trimgalore/qc/peak_consensus_broad_H3K27ac.txt": "0\n"},
            "[chipseq] igv_multi produced an empty file list")
        check_case(
            tmp, "narrow_multi",
            ["--profile", "multi_antibody", "--arg", "narrow_peak=true"],
            "report::igv_narrow_multi", "narrow_peak",
            {"results/trimgalore/qc/peak_aggregate_narrow_status.txt": "0\n",
             "results/trimgalore/qc/peak_consensus_narrow_H3K4me3.txt": "0\n",
             "results/trimgalore/qc/peak_consensus_narrow_H3K27ac.txt": "0\n"},
            "[chipseq] igv_multi produced an empty file list")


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


@test
def gtf2bed_executed_exact_bed_failure_stale_and_mutation():
    gtf_text = (
        'chr1\ttest\ttranscript\t201\t900\t.\t+\t.\tgene_id "g1"; transcript_id "txA";\n'
        'chr1\ttest\texon\t201\t400\t.\t+\t.\tgene_id "g1"; transcript_id "txA";\n'
        'chr1\ttest\texon\t601\t900\t.\t+\t.\tgene_id "g1"; transcript_id "txA";\n'
        'chr1\ttest\tstart_codon\t201\t203\t.\t+\t.\tgene_id "g1"; transcript_id "txA";\n'
        'chr1\ttest\tstop_codon\t898\t900\t.\t+\t.\tgene_id "g1"; transcript_id "txA";\n'
        'chr2\ttest\ttranscript\t101\t700\t.\t-\t.\tgene_id "g2"; transcript_id "txB";\n'
        'chr2\ttest\texon\t101\t700\t.\t-\t.\tgene_id "g2"; transcript_id "txB";\n'
        'chr2\ttest\tstart_codon\t698\t700\t.\t-\t.\tgene_id "g2"; transcript_id "txB";\n'
        'chr2\ttest\tstop_codon\t101\t103\t.\t-\t.\tgene_id "g2"; transcript_id "txB";\n'
    )
    expected = (
        "chr1\t200\t900\ttxA\t0\t+\t200\t900\t0\t2\t200,300,\t0,400,\n"
        "chr2\t100\t700\ttxB\t0\t-\t100\t700\t0\t1\t600,\t0,\n"
    )
    with tempfile.TemporaryDirectory(prefix="chip-gtf2bed-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        gtf = Path(tmp) / "tiny.gtf"
        gtf.write_text(gtf_text)
        out_rel = "results/genome/gene.bed"
        out = ws / out_rel
        plan, _ = H.plan_dry_run(["--arg", "make_gene_bed=true", "--arg", f"gtf={gtf}"])
        rule = H.run_rule(plan, "reference::gtf2bed")
        assert rule["status"] == "run", rule
        cmd = rule["command"]
        assert "perl scripts/gtf2bed" in cmd and str(gtf) in cmd
        assert rule["outputs_expanded"] == [out_rel]
        # fresh run: real Perl produces exact BED coordinates/strand/thick/exons
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert out.read_text() == expected, repr(out.read_text())
        # rerun over an existing stale output replaces it cleanly
        _write(out, "STALE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert out.read_text() == expected
        # empty GTF: Perl exits 0 with an empty file; the shell guard must fail
        # closed and the pre-run rm must remove any stale declared output
        empty_gtf = Path(tmp) / "empty.gtf"
        empty_gtf.write_text("# comment only\n")
        empty_cmd = cmd.replace(str(gtf), str(empty_gtf))
        assert empty_cmd != cmd
        _write(out, "STALE\n")
        proc = H.run_shell(empty_cmd, ws, env)
        assert proc.returncode != 0, "empty GTF produced a green (empty) BED"
        assert "produced an empty gene BED" in proc.stderr, proc.stderr
        assert not out.exists(), "stale gene.bed survived failed empty-GTF run"
        # malformed GTF: Perl itself must exit nonzero and leave no output
        bad_gtf = Path(tmp) / "bad.gtf"
        bad_gtf.write_text('chr1\ttest\texon\t\t100\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
        bad_cmd = cmd.replace(str(gtf), str(bad_gtf))
        _write(out, "STALE\n")
        proc = H.run_shell(bad_cmd, ws, env)
        assert proc.returncode != 0, "malformed GTF was accepted"
        assert not out.exists(), "stale gene.bed survived failed malformed-GTF run"
        # mutation: removing the empty-output guard turns empty GTF into fake green
        guard = ('[ -s "$SCRATCH/gene.bed" ] || { echo "[chipseq] gtf2bed produced an empty gene BED" '
                 '>&2; exit 1; }')
        assert guard in cmd
        mutated_guard = cmd.replace(guard + "\n", "").replace(str(gtf), str(empty_gtf))
        assert mutated_guard != cmd
        H.run_shell(mutated_guard, ws, env, expect_rc=0)
        assert out.exists() and out.read_text() == "", "guard removal did not expose fake-green"
        out.unlink()
        # mutation: removing the pre-run rm lets a stale output survive failure
        mutated_rm = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith("rm -f results/genome/gene.bed"))
        assert mutated_rm != cmd
        _write(out, "STALE\n")
        proc = H.run_shell(mutated_rm.replace(str(gtf), str(empty_gtf)), ws, env)
        assert proc.returncode != 0
        assert out.exists() and out.read_text() == "STALE\n"


@test
def plot_homer_annotatepeaks_narrow_shell_and_failure():
    with tempfile.TemporaryDirectory(prefix="chip-homer-plot-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        plan, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        rule = H.run_rule(plan, "peaks::plot_homer_annotatepeaks_narrow")
        assert rule["status"] == "run", rule
        cmd = rule["command"]
        outs = [
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary.txt",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.plots.pdf",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary_mqc.tsv",
        ]
        assert rule["outputs_expanded"] == outs
        annos = [
            "results/bwa/merged_library/macs3/narrow_peak/S1_REP1_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/narrow_peak/S1_REP2_peaks.annotatePeaks.txt",
        ]
        assert any(a in i for a in annos for i in rule["inputs_expanded"])
        for anno in rule["inputs_expanded"]:
            if anno.endswith("annotatePeaks.txt"):
                _write(ws / anno, "PeakID\tChr\tStart\tEnd\tAnnotation\nP1\tchr1\t1\t10\tpromoter\n")
        _write(ws / annos[0], "PeakID\tChr\tStart\tEnd\tAnnotation\n"
                              "P1\tchr1\t1\t10\tpromoter\nP2\tchr1\t20\t30\tintron\nP3\tchr2\t5\t9\tintergenic\n")
        _write(ws / annos[1], "PeakID\tChr\tStart\tEnd\tAnnotation\n"
                              "P4\tchr1\t100\t110\tpromoter\nP5\tchr2\t200\t210\tintron\n")
        for sample in ("S1_REP1", "S1_REP2"):
            _write(ws / f"results/bwa/merged_library/macs3/narrow_peak/{sample}_peaks.narrowPeak",
                   "chr1\t10\t90\tpeak\t10\t.\t2.0\t3.0\t4.0\t5\n")
        # stale declared outputs must be overwritten on rerun
        for rel in outs:
            _write(ws / rel, "STALE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for rel in outs:
            assert (ws / rel).stat().st_size > 0
        summary = _read(ws / outs[0])
        lines = summary.splitlines()
        assert lines[0] == "sample\tannotated", summary
        assert len(lines) == 3, summary
        assert lines[1].endswith("S1_REP1\t3"), summary
        assert lines[2].endswith("S1_REP2\t2"), summary
        assert _read(ws / outs[1]) == "%PDF-stub\n"
        mqc = _read(ws / outs[2])
        header = _read(H.ROOT / "assets/multiqc/peak_annotation_header.txt")
        assert mqc == header + summary, repr(mqc[:200])
        assert "STALE" not in mqc
        # tool failure and silent missing output are both rejected, stale cleared
        for env_var in ("STUB_RSCRIPT_FAIL", "STUB_RSCRIPT_NOOUT"):
            for rel in outs:
                _write(ws / rel, "STALE\n")
            proc = H.run_shell(cmd, ws, _me(env, {env_var: "1"}))
            assert proc.returncode != 0, f"{env_var} was accepted"
            for rel in outs:
                assert not (ws / rel).exists(), f"{env_var} left stale {rel}"
        # mutation: removing the pre-run rm lets stale outputs survive a failure
        mutated = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith("rm -f results/bwa/merged_library/macs3/narrow_peak/qc/"))
        assert mutated != cmd
        for rel in outs:
            _write(ws / rel, "STALE\n")
        proc = H.run_shell(mutated, ws, _me(env, {"STUB_RSCRIPT_FAIL": "1"}))
        assert proc.returncode != 0
        assert all((ws / rel).exists() and _read(ws / rel) == "STALE\n" for rel in outs)


@test
def consensus_homer_annotate_shells_all_branches():
    plan_cache = {}

    def get_plan(args_key):
        if args_key not in plan_cache:
            plan_cache[args_key] = H.plan_dry_run(list(args_key))[0]
        return plan_cache[args_key]

    cases = [
        ((), "consensus::homer_annotate_consensus", "broad_peak", "H3K4me3"),
        (("--arg", "narrow_peak=true"), "consensus::homer_annotate_consensus_narrow", "narrow_peak", "H3K4me3"),
        (("--profile", "multi_antibody"), "consensus::homer_annotate_consensus_multi_H3K4me3", "broad_peak", "H3K4me3"),
        (("--profile", "multi_antibody"), "consensus::homer_annotate_consensus_multi_H3K27ac", "broad_peak", "H3K27ac"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::homer_annotate_consensus_narrow_multi_H3K4me3", "narrow_peak", "H3K4me3"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::homer_annotate_consensus_narrow_multi_H3K27ac", "narrow_peak", "H3K27ac"),
    ]
    first_cmd = None
    first_out = None
    for args_key, rname, mode_dir, ab in cases:
        plan = get_plan(args_key)
        rule = H.run_rule(plan, rname)
        assert rule["status"] == "run", (rname, rule["status"], rule.get("reason"))
        cmd = rule["command"]
        in_rel = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/{ab}.consensus_peaks.bed"
        out_rel = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/{ab}.consensus_peaks.annotatePeaks.txt"
        assert in_rel in rule["inputs_expanded"], rule["inputs_expanded"]
        assert rule["outputs_expanded"] == [out_rel]
        assert f"annotatePeaks.pl {in_rel} " in cmd, cmd
        # unique bed per case proves the rendered input path is actually read
        bed = f"chr1\t{100 if ab == 'H3K4me3' else 500}\t{200 if ab == 'H3K4me3' else 600}\tpeak_{ab}\n"
        expected = "PeakID\tChr\tStart\tEnd\tStrand\tAnnotation\n" + \
            "\t".join(bed.rstrip("\n").split("\t")[:4] + [".", "stub"]) + "\n"
        with tempfile.TemporaryDirectory(prefix="chip-homer-cons-") as tmp:
            ws, bin_dir, env = _setup(tmp)
            _write(ws / in_rel, bed)
            _write(ws / out_rel, "STALE\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            assert _read(ws / out_rel) == expected, (rname, repr(_read(ws / out_rel)), repr(expected))
            assert "STALE" not in _read(ws / out_rel)
            for env_var in ("STUB_ANNOTATEPEAKS_PL_FAIL", "STUB_ANNOTATEPEAKS_PL_NOOUT"):
                _write(ws / out_rel, "STALE\n")
                proc = H.run_shell(cmd, ws, _me(env, {env_var: "1"}))
                assert proc.returncode != 0, f"{rname} accepted {env_var}"
                assert not (ws / out_rel).exists(), f"{rname} left stale output after {env_var}"
            if first_cmd is None:
                first_cmd, first_out = cmd, out_rel
                # mutation: removing rm lets stale output survive failure
                mutated = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith("rm -f " + out_rel))
                assert mutated != cmd
                _write(ws / out_rel, "STALE\n")
                proc = H.run_shell(mutated, ws, _me(env, {"STUB_ANNOTATEPEAKS_PL_FAIL": "1"}))
                assert proc.returncode != 0
                assert _read(ws / out_rel) == "STALE\n"
    assert first_cmd is not None


@test
def annotate_boolean_peaks_shells_exact_rows_sort_failure_and_mutation():
    plan_cache = {}

    def get_plan(args_key):
        if args_key not in plan_cache:
            plan_cache[args_key] = H.plan_dry_run(list(args_key))[0]
        return plan_cache[args_key]

    bool_header = "chr\tstart\tend\tinterval_id\tnum_peaks\tnum_samples\tSAA.bool\tSBB.bool\n"
    bool_rows = [
        "chr1\t100\t150\tInterval_1\t1\t1\tTRUE\tFALSE\n",
        "chr1\t200\t300\tInterval_2\t2\t2\tTRUE\tTRUE\n",
        "chr2\t500\t600\tInterval_3\t1\t1\tFALSE\tTRUE\n",
    ]
    annotate_header = ("PeakID\tChr\tStart\tEnd\tStrand\tPeak Score\tFocus Ratio\tAnnotation\t"
                       "Detailed Annotation\tDistance to TSS\tNearest PromoterID\n")
    annotate_rows = [
        "Peak3\tchr2\t500\t600\t.\t10\t0.50\tIntron (a/b)\tintron\t120\tgeneB\n",
        "Peak1\tchr1\t200\t300\t.\t20\t0.60\tPromoter (<=1kb)\tpromoter\t-50\tgeneA\n",
        "Peak2\tchr1\t100\t150\t.\t30\t0.70\tIntergenic\tintergenic\t1000\tgeneC\n",
    ]
    annot_sorted_tail = [
        "0.70\tIntergenic\tintergenic\t1000\tgeneC\n",
        "0.60\tPromoter (<=1kb)\tpromoter\t-50\tgeneA\n",
        "0.50\tIntron (a/b)\tintron\t120\tgeneB\n",
    ]
    expected = (
        "chr\tstart\tend\tinterval_id\tnum_peaks\tnum_samples\tSAA.bool\tSBB.bool\t"
        "Focus Ratio\tAnnotation\tDetailed Annotation\tDistance to TSS\tNearest PromoterID\n"
        + bool_rows[0].rstrip("\n") + "\t" + annot_sorted_tail[0]
        + bool_rows[1].rstrip("\n") + "\t" + annot_sorted_tail[1]
        + bool_rows[2].rstrip("\n") + "\t" + annot_sorted_tail[2]
    )
    bool_text = bool_header + "".join(bool_rows)
    annot_text = annotate_header + "".join(annotate_rows)
    cases = [
        ((), "consensus::annotate_boolean_peaks", "broad_peak", "H3K4me3"),
        (("--arg", "narrow_peak=true"), "consensus::annotate_boolean_peaks_narrow", "narrow_peak", "H3K4me3"),
        (("--profile", "multi_antibody"), "consensus::annotate_boolean_peaks_multi_H3K4me3", "broad_peak", "H3K4me3"),
        (("--profile", "multi_antibody"), "consensus::annotate_boolean_peaks_multi_H3K27ac", "broad_peak", "H3K27ac"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::annotate_boolean_peaks_narrow_multi_H3K4me3", "narrow_peak", "H3K4me3"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::annotate_boolean_peaks_narrow_multi_H3K27ac", "narrow_peak", "H3K27ac"),
    ]
    for args_key, rname, mode_dir, ab in cases:
        plan = get_plan(args_key)
        rule = H.run_rule(plan, rname)
        assert rule["status"] == "run", (rname, rule["status"], rule.get("reason"))
        cmd = rule["command"]
        base = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/{ab}.consensus_peaks"
        bool_rel, ann_rel, out_rel = base + ".boolean.txt", base + ".annotatePeaks.txt", base + ".boolean.annotatePeaks.txt"
        assert rule["inputs_expanded"] == [bool_rel, ann_rel], rule["inputs_expanded"]
        assert rule["outputs_expanded"] == [out_rel]
        assert 'print $0 | "sort' not in cmd, "awk-internal sort pipe masks sort failures"
        assert 'sort -k1,1 -k2,2n' in cmd and 'wc -l < "$SCRATCH/sorted.txt"' in cmd
        with tempfile.TemporaryDirectory(prefix="chip-bool-") as tmp:
            ws, bin_dir, env = _setup(tmp)
            _write(ws / bool_rel, bool_text)
            _write(ws / ann_rel, annot_text)
            _write(ws / out_rel, "STALE\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            assert _read(ws / out_rel) == expected, (rname, repr(_read(ws / out_rel)), repr(expected))
            assert "STALE" not in _read(ws / out_rel)
            # missing annotation file fails closed and clears stale output
            (ws / ann_rel).unlink()
            _write(ws / out_rel, "STALE\n")
            proc = H.run_shell(cmd, ws, env)
            assert proc.returncode != 0, f"{rname} accepted missing annotatePeaks input"
            assert not (ws / out_rel).exists()
            _write(ws / ann_rel, annot_text)
            # row mismatch: boolean has 3 data rows, annotate only 2 -> fail closed
            _write(ws / ann_rel, annotate_header + annotate_rows[0] + annotate_rows[1])
            _write(ws / out_rel, "STALE\n")
            proc = H.run_shell(cmd, ws, env)
            assert proc.returncode != 0, f"{rname} accepted row count mismatch"
            assert "row count mismatch" in proc.stderr, proc.stderr
            assert not (ws / out_rel).exists()
            _write(ws / ann_rel, annot_text)
            # failing sort must propagate nonzero under pipefail and leave no output
            failbin = Path(tmp) / "failsort"
            failbin.mkdir()
            sort_shim = failbin / "sort"
            sort_shim.write_text("#!/bin/sh\nexit 1\n")
            sort_shim.chmod(0o755)
            env_fail = _me(env, {"PATH": f"{failbin}:{env['PATH']}"})
            _write(ws / out_rel, "STALE\n")
            proc = H.run_shell(cmd, ws, env_fail)
            assert proc.returncode != 0, f"{rname} masked a failing sort (fake green)"
            assert not (ws / out_rel).exists(), f"{rname} left output after failing sort"
            if rname == "consensus::annotate_boolean_peaks":
                # mutation: restore the historic awk-internal sort; with a failing
                # sort shim the shell returns 0 and writes a truncated table.
                lines = cmd.splitlines()
                start = next(i for i, ln in enumerate(lines) if ln.startswith("cut -f2- " + ann_rel + " >"))
                paste_i = next(i for i, ln in enumerate(lines) if ln.startswith("paste " + bool_rel + " "))
                assert start < paste_i
                old = (f"cut -f2- {ann_rel} | awk 'NR==1; NR > 1 {{print $0 | \"sort -k1,1 -k2,2n\"}}' "
                       f"| cut -f6- > \"$SCRATCH/sorted.txt\"")
                mutated = "\n".join(lines[:start] + [old] + lines[paste_i:]) + "\n"
                assert mutated != cmd
                _write(ws / out_rel, "STALE\n")
                proc = H.run_shell(mutated, ws, env_fail)
                assert proc.returncode == 0, "old awk sort did not reproduce the masked failure"
                assert (ws / out_rel).exists()
                got = _read(ws / out_rel)
                assert got != expected, "old awk path unexpectedly produced correct sorted output"
                got_lines = got.splitlines()
                assert len(got_lines) == 4, got_lines
                assert got_lines[1] == bool_rows[0].rstrip("\n") + "\t", repr(got_lines[1])
                # mutation: removing row-count guard accepts mismatch (but still emits file)
                guard_lines = [ln for ln in cmd.splitlines()
                               if ln.startswith('[ "$(wc -l < "$SCRATCH/sorted.txt")" -eq ')]
                assert len(guard_lines) == 1 and f"{rname.split('::')[-1]} row count mismatch" in guard_lines[0], guard_lines
                mutated_guard = cmd.replace(guard_lines[0] + "\n", "")
                assert mutated_guard != cmd
                _write(ws / ann_rel, annotate_header + annotate_rows[0] + annotate_rows[1])
                _write(ws / out_rel, "STALE\n")
                H.run_shell(mutated_guard, ws, env, expect_rc=0)
                assert (ws / out_rel).exists() and len(_read(ws / out_rel).splitlines()) == 4
                _write(ws / ann_rel, annot_text)
                # mutation: removing rm lets stale output survive a failing sort
                mutated_rm = "\n".join(ln for ln in cmd.splitlines() if not ln.startswith("rm -f " + out_rel))
                assert mutated_rm != cmd
                _write(ws / out_rel, "STALE\n")
                proc = H.run_shell(mutated_rm, ws, env_fail)
                assert proc.returncode != 0
                assert _read(ws / out_rel) == "STALE\n"


@test
def subread_featurecounts_shells_success_stale_failure_and_mutation():
    plan_cache = {}

    def get_plan(args_key):
        if args_key not in plan_cache:
            plan_cache[args_key] = H.plan_dry_run(list(args_key))[0]
        return plan_cache[args_key]

    saf_text = (
        "GeneID\tChr\tStart\tEnd\tStrand\n"
        "Interval_1\tchr1\t100\t200\t+\n"
        "Interval_2\tchr2\t500\t700\t+\n"
    )
    bam_records = {
        "S1_REP1": [("r1", "chr1", 120, 150), ("r2", "chr1", 160, 170),
                    ("r3", "chr2", 550, 650), ("r4", "chr1", 1000, 1100)],
        "S1_REP2": [("r5", "chr1", 150, 250), ("r6", "chr2", 510, 520),
                    ("r7", "chr2", 600, 610), ("r8", "chr2", 900, 950)],
        "S2_REP1": [("r9", "chr1", 110, 130), ("r10", "chr2", 900, 950)],
        "S2_REP2": [("r11", "chr2", 520, 540), ("r12", "chr1", 900, 950)],
    }
    expected_counts = {
        "S1": [("2", "1"), ("1", "2")],
        "S2": [("1", "0"), ("0", "1")],
    }
    expected_assigned = {"S1": ("3", "3"), "S2": ("1", "1")}
    cases = [
        ((), "consensus::subread_featurecounts", "broad_peak", "H3K4me3", "S1"),
        (("--arg", "narrow_peak=true"), "consensus::subread_featurecounts_narrow", "narrow_peak", "H3K4me3", "S1"),
        (("--profile", "multi_antibody"), "consensus::subread_featurecounts_multi_H3K4me3",
         "broad_peak", "H3K4me3", "S1"),
        (("--profile", "multi_antibody"), "consensus::subread_featurecounts_multi_H3K27ac",
         "broad_peak", "H3K27ac", "S2"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::subread_featurecounts_narrow_multi_H3K4me3", "narrow_peak", "H3K4me3", "S1"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::subread_featurecounts_narrow_multi_H3K27ac", "narrow_peak", "H3K27ac", "S2"),
    ]
    for args_key, rname, mode_dir, ab, set_key in cases:
        plan = get_plan(args_key)
        rule = H.run_rule(plan, rname)
        assert rule["status"] == "run", (rname, rule["status"], rule.get("reason"))
        cmd = rule["command"]
        saf_rel = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/{ab}.consensus_peaks.saf"
        out_counts = saf_rel.replace(".saf", ".featureCounts.txt")
        out_summary = out_counts + ".summary"
        assert rule["outputs_expanded"] == [out_counts, out_summary]
        assert any(saf_rel in i for i in rule["inputs_expanded"])
        assert f"-a {saf_rel}" in cmd, cmd
        samples = [set_key + "_REP1", set_key + "_REP2"]
        bam_names = [s + ".mLb.clN.sorted.bam" for s in samples]
        with tempfile.TemporaryDirectory(prefix="chip-fc-") as tmp:
            ws, bin_dir, env = _setup(tmp)
            _write(ws / saf_rel, saf_text)
            for sample, bam in zip(samples, bam_names):
                lines = [f"READ\t{n}\tflag=0\tchr={c}\tstart={s}\tend={e}\n"
                         for n, c, s, e in bam_records[sample]]
                _write(ws / f"results/bwa/merged_library/{bam}", "".join(lines))
            _write(ws / out_counts, "STALE\n")
            _write(ws / out_summary, "STALE\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            lines = _read(ws / out_counts).splitlines()
            assert len(lines) == 4, lines
            assert lines[0].startswith("# Program:featureCounts"), lines[0]
            assert lines[1].split("\t") == ["Geneid", "Chr", "Start", "End", "Strand", "Length"] + bam_names, lines[1]
            f1 = lines[2].split("\t")
            f2 = lines[3].split("\t")
            assert f1[:6] == ["Interval_1", "chr1", "100", "200", "+", "101"], f1
            assert f2[:6] == ["Interval_2", "chr2", "500", "700", "+", "201"], f2
            assert f1[6:] == list(expected_counts[set_key][0]), f1
            assert f2[6:] == list(expected_counts[set_key][1]), f2
            sum_lines = _read(ws / out_summary).splitlines()
            assert sum_lines[0] == "Status\t" + "\t".join(bam_names), sum_lines
            assert sum_lines[1] == "Assigned\t" + "\t".join(expected_assigned[set_key]), sum_lines
            assert "STALE" not in _read(ws / out_counts) + _read(ws / out_summary)
            for env_var in ("STUB_FEATURECOUNTS_FAIL", "STUB_FEATURECOUNTS_NOOUT"):
                _write(ws / out_counts, "STALE\n")
                _write(ws / out_summary, "STALE\n")
                proc = H.run_shell(cmd, ws, _me(env, {env_var: "1"}))
                assert proc.returncode != 0, f"{rname} accepted {env_var}"
                assert not (ws / out_counts).exists() and not (ws / out_summary).exists(), \
                    f"{rname} left stale outputs after {env_var}"
            if rname == "consensus::subread_featurecounts":
                # mutation: removing rm lets stale outputs survive a failed rerun
                mutated = "\n".join(
                    ln for ln in cmd.splitlines()
                    if not ln.startswith("rm -f " + out_counts)
                )
                assert mutated != cmd
                _write(ws / out_counts, "STALE\n")
                _write(ws / out_summary, "STALE\n")
                proc = H.run_shell(mutated, ws, _me(env, {"STUB_FEATURECOUNTS_FAIL": "1"}))
                assert proc.returncode != 0
                assert _read(ws / out_counts) == "STALE\n" and _read(ws / out_summary) == "STALE\n"
                # mutation: removing the BAM filter leaves no BAM operand; featureCounts
                # receives no BAMs, stub writes no table, shell fails closed.
                bad_cmd = cmd
                for bam in bam_names:
                    bad_cmd = bad_cmd.replace(f"results/bwa/merged_library/{bam}", "results/bwa/merged_library/NOT_A_BAM.txt")
                assert bad_cmd != cmd
                _write(ws / out_counts, "STALE\n")
                _write(ws / out_summary, "STALE\n")
                proc = H.run_shell(bad_cmd, ws, env)
                assert proc.returncode != 0, "no-BAM invocation was accepted"
                assert not (ws / out_counts).exists() and not (ws / out_summary).exists()


@test
def deseq2_qc_shells_broad_narrow_multi():
    plan_cache = {}

    def get_plan(args_key):
        if args_key not in plan_cache:
            plan_cache[args_key] = H.plan_dry_run(list(args_key))[0]
        return plan_cache[args_key]

    count_text = (
        "# Program:featureCounts v2.0.1; Command:stub\n"
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\tS1_REP1.mLb.clN.sorted.bam\tS1_REP2.mLb.clN.sorted.bam\n"
        "peak1\tchr1\t1\t10\t+\t10\t10\t14\n"
        "peak2\tchr1\t20\t30\t+\t11\t20\t26\n"
    )
    expected_pca = (
        '"sample"\t"PC1: 60% variance"\t"PC2: 30% variance"\n'
        '"S1_REP1"\t3.00\t1.50\n'
        '"S1_REP2"\t4.00\t3.00\n'
    )
    expected_dist = (
        "sample\tS1_REP1\tS1_REP2\n"
        "S1_REP1\t0.00\t10.00\n"
        "S1_REP2\t10.00\t0.00\n"
    )
    pca_header = _read(H.ROOT / "assets/multiqc/deseq2_pca_header.txt")
    clus_header = _read(H.ROOT / "assets/multiqc/deseq2_clustering_header.txt")
    cases = [
        (("--arg", "multiple_groups=true"), "consensus::deseq2_qc", "broad_peak", "H3K4me3", "1"),
        (("--arg", "multiple_groups=true", "--arg", "narrow_peak=true"),
         "consensus::deseq2_qc_narrow", "narrow_peak", "H3K4me3", "1"),
        (("--profile", "multi_antibody"), "consensus::deseq2_qc_multi_H3K4me3", "broad_peak", "H3K4me3", "H3K4me3"),
        (("--profile", "multi_antibody"), "consensus::deseq2_qc_multi_H3K27ac", "broad_peak", "H3K27ac", "H3K27ac"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::deseq2_qc_narrow_multi_H3K4me3", "narrow_peak", "H3K4me3", "H3K4me3"),
        (("--profile", "multi_antibody", "--arg", "narrow_peak=true"),
         "consensus::deseq2_qc_narrow_multi_H3K27ac", "narrow_peak", "H3K27ac", "H3K27ac"),
    ]
    seen_ids = set()
    for args_key, rname, mode_dir, ab, id_suffix in cases:
        plan = get_plan(args_key)
        rule = H.run_rule(plan, rname)
        assert rule["status"] == "run", (rname, rule["status"], rule.get("reason"))
        cmd = rule["command"]
        assert "sed -i" not in cmd, f"{rname} uses non-portable sed -i"
        in_rel = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/{ab}.consensus_peaks.featureCounts.txt"
        out_dir = f"results/bwa/merged_library/macs3/{mode_dir}/consensus/{ab}/deseq2"
        prefix = f"{ab}.consensus_peaks"
        outs = [
            f"{out_dir}/{prefix}.pca.vals.txt",
            f"{out_dir}/{prefix}.sample.dists.txt",
            f"{out_dir}/{prefix}.pca.vals_mqc.tsv",
            f"{out_dir}/{prefix}.sample.dists_mqc.tsv",
            f"{out_dir}/{prefix}.plots.pdf",
            f"{out_dir}/{prefix}.dds.RData",
        ]
        assert rule["outputs_expanded"] == outs, (rname, rule["outputs_expanded"])
        assert in_rel in rule["inputs_expanded"], (rname, rule["inputs_expanded"])
        pca_id = f"deseq2_pca_{id_suffix}"
        clus_id = f"deseq2_clustering_{id_suffix}"
        assert f"'s/deseq2_pca/deseq2_pca_{id_suffix}/g'" in cmd, cmd
        assert f"'s/deseq2_clustering/deseq2_clustering_{id_suffix}/g'" in cmd, cmd
        assert f"'s/DESeq2 /{ab} DESeq2 /g'" in cmd, cmd
        seen_ids.add((pca_id, clus_id))
        with tempfile.TemporaryDirectory(prefix="chip-deseq-") as tmp:
            ws, bin_dir, env = _setup(tmp)
            _write(ws / in_rel, count_text)
            for rel in outs:
                _write(ws / rel, "STALE\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            assert _read(ws / outs[0]) == expected_pca, (rname, repr(_read(ws / outs[0])))
            assert _read(ws / outs[1]) == expected_dist, (rname, repr(_read(ws / outs[1])))
            assert _read(ws / outs[4]) == "%PDF-stub\n" and _read(ws / outs[5]) == "stub\n"
            pca_mqc = _read(ws / outs[2])
            dist_mqc = _read(ws / outs[3])
            assert pca_mqc.endswith(expected_pca), repr(pca_mqc[-300:])
            assert dist_mqc.endswith(expected_dist), repr(dist_mqc[-300:])
            assert f"id: '{pca_id}'" in pca_mqc or f'id: "{pca_id}"' in pca_mqc, pca_mqc[:600]
            assert f"anchor: '{pca_id}'" in pca_mqc or f'anchor: "{pca_id}"' in pca_mqc, pca_mqc[:600]
            assert f"id: '{clus_id}'" in dist_mqc or f'id: "{clus_id}"' in dist_mqc, dist_mqc[:600]
            assert f"anchor: '{clus_id}'" in dist_mqc or f'anchor: "{clus_id}"' in dist_mqc, dist_mqc[:600]
            assert f"{ab} DESeq2 " in pca_mqc and f"{ab} DESeq2 " in dist_mqc
            assert "id: 'deseq2_pca'" not in pca_mqc and 'id: "deseq2_pca"' not in pca_mqc
            assert "STALE" not in pca_mqc + dist_mqc
            # header transformation actually derived from the real asset headers
            expected_pca_header = pca_header.replace("deseq2_pca", pca_id).replace("DESeq2 ", f"{ab} DESeq2 ")
            expected_clus_header = clus_header.replace("deseq2_clustering", clus_id).replace("DESeq2 ", f"{ab} DESeq2 ")
            assert pca_mqc.startswith(expected_pca_header), (rname, pca_mqc[:400])
            assert dist_mqc.startswith(expected_clus_header), (rname, dist_mqc[:400])
            for env_var in ("STUB_RSCRIPT_FAIL", "STUB_RSCRIPT_NOOUT"):
                for rel in outs:
                    _write(ws / rel, "STALE\n")
                proc = H.run_shell(cmd, ws, _me(env, {env_var: "1"}))
                assert proc.returncode != 0, f"{rname} accepted {env_var}"
                for rel in outs:
                    assert not (ws / rel).exists(), f"{rname} left stale {rel} after {env_var}"
            if rname == "consensus::deseq2_qc":
                # mutation: skipping the sed id/anchor suffix breaks MultiQC uniqueness
                lines = cmd.splitlines()
                sed_i = next(i for i, ln in enumerate(lines) if ln.startswith("sed -e 's/deseq2_pca/"))
                assert f"deseq2_pca_{id_suffix}" in lines[sed_i]
                mutated = "\n".join(
                    lines[:sed_i] + ['cat assets/multiqc/deseq2_pca_header.txt > "$SCRATCH/pca_header.txt"'] + lines[sed_i + 1:]
                )
                assert mutated != cmd
                H.run_shell(mutated, ws, env, expect_rc=0)
                bad_mqc = _read(ws / outs[2])
                assert "id: 'deseq2_pca'" in bad_mqc or 'id: "deseq2_pca"' in bad_mqc
                # mutation: removing rm lets stale outputs survive failure
                mutated_rm = "\n".join(
                    ln for ln in cmd.splitlines()
                    if not ln.startswith("rm -f " + outs[0])
                )
                assert mutated_rm != cmd
                for rel in outs:
                    _write(ws / rel, "STALE\n")
                proc = H.run_shell(mutated_rm, ws, _me(env, {"STUB_RSCRIPT_FAIL": "1"}))
                assert proc.returncode != 0
                assert all(_read(ws / rel) == "STALE\n" for rel in outs)
    # multi-antibody ids must be distinct per antibody (no MultiQC id collision);
    # single-antibody broad and narrow both legitimately use the upstream "_1" suffix.
    assert ("deseq2_pca_H3K4me3", "deseq2_clustering_H3K4me3") in seen_ids, seen_ids
    assert ("deseq2_pca_H3K27ac", "deseq2_clustering_H3K27ac") in seen_ids, seen_ids
    assert ("deseq2_pca_1", "deseq2_clustering_1") in seen_ids, seen_ids
    assert len(seen_ids) == 3, seen_ids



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
