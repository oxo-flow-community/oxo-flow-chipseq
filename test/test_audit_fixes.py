#!/usr/bin/env python3
"""Executed branch tests and real-engine DAG tests for the 2027-01-01 audit fixes.

Covers audit findings P1-1 (post-trim min_trimmed_reads), P1-2 (zero-peak IP /
control-drop handling, executed through the real engine DAG with stale-output
reruns), P2-2 (output layout), P2-3 (read_length/khmer validation), P3-1
(preseq -defects retry), P3-2 (deseq2_vst), P3-3 (FRiP formatting + MACS3
truthiness), P3-4 (alphabetical peak/BAM ordering), P3-6 (version/docs guards
in test_review_fixes.py) and P3-7 (BWA no double sort + samtools --reference).
Every fix has executed boundary/failure tests and mutation self-tests.
"""
import json
import os
import shutil
import stat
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


def _write(path, text="data\n"):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def _read(path):
    p = Path(path)
    return p.read_text(encoding="utf-8") if p.exists() else ""


def _setup(tmp):
    ws = H.make_workspace(tmp)
    bin_dir = H.install_stubs(tmp)
    return ws, bin_dir, H.shell_env(bin_dir)


def _me(env, extra):
    out = dict(env)
    out.update(extra)
    return out


def _args_records(path):
    p = Path(path)
    if not p.exists():
        return []
    out = []
    for line in p.read_text(encoding="utf-8").splitlines():
        if line.strip():
            out.append(json.loads(line))
    return out


def _arg_after(argv, flag):
    assert flag in argv, (flag, argv)
    i = argv.index(flag)
    assert i + 1 < len(argv), (flag, argv)
    return argv[i + 1]


def _executable(path, text):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return p


# ---------------------------------------------------------------------------
# P1-1 post-trim minimum-read filter
# ---------------------------------------------------------------------------

@test
def trimgalore_retained_parser_boundary_failclosed_and_mutation():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "qc::trimgalore_library_Lb_S1_REP1")["command"]
    assert "_2.fastq.gz_trimming_report.txt" in cmd, "parser must read the R2 report"
    assert "int(total - filtered)" in cmd
    retained_rel = "results/trimgalore/qc/S1_REP1.Lb.retained.txt"
    with tempfile.TemporaryDirectory(prefix="chip-trim-ret-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        raw = ws / "test/fixtures/raw"
        names = ["r%d" % i for i in range(8)]
        H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", names)
        H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", names)
        cases = [
            ("10000", "0", 10000),
            ("10050", "50", 10000),
            ("10049", "50", 9999),
            ("12000", "0", 12000),
            # upstream regex admits decimal tokens; parser floors total-filtered
            ("10001.9", "1.2", 10000),
            ("9999.9", "0", 9999),
        ]
        for total, filtered, expected in cases:
            proc = H.run_shell(cmd, ws, _me(env, {
                "STUB_TRIM_TOTAL": total, "STUB_TRIM_FILTERED": filtered,
            }), expect_rc=0)
            assert _read(ws / retained_rel).strip() == str(expected), (
                total, filtered, _read(ws / retained_rel), proc.stderr)
            assert (ws / "results/trimgalore/S1_REP1.Lb_2_val_2.fq.gz").exists()
        # Real TrimGalore 0.6.7 paired-end R2 report wording (R1 has RUN
        # STATISTICS + total but not the pair-length validation line); the
        # parser must consume the real R2 line format, not a synthetic
        # "Reads shorter than the length cutoff (but >20 bp)" line.
        H.run_shell(cmd, ws, _me(env, {
            "STUB_TRIM_TOTAL": "10050", "STUB_TRIM_FILTERED": "50",
        }), expect_rc=0)
        assert _read(ws / retained_rel).strip() == "10000"
        r1 = ws / "results/trimgalore/logs/S1_REP1.Lb_1.fastq.gz_trimming_report.txt"
        r2 = ws / "results/trimgalore/logs/S1_REP1.Lb_2.fastq.gz_trimming_report.txt"
        r1_text = _read(r1)
        r2_text = _read(r2)
        assert "10050 sequences processed in total" in r1_text, r1_text
        assert "10050 sequences processed in total" in r2_text, r2_text
        assert "Total number of sequences analysed for the sequence pair length validation: 10050" in r2_text, r2_text
        real_r2_line = ("Number of sequence pairs removed because at least one read was shorter "
                        "than the length cutoff (20 bp): 50 (0.00%)")
        assert real_r2_line in r2_text, r2_text
        assert "shorter than the length cutoff" not in r1_text, r1_text
        # mutation: reading the R1 report instead loses the pair-length line
        # and mis-reports retained (10050 instead of 10000).
        r1_parser = cmd.replace(
            '"$SCRATCH/S1_REP1.Lb_2.fastq.gz_trimming_report.txt" > "$SCRATCH/retained.txt"',
            '"$SCRATCH/S1_REP1.Lb_1.fastq.gz_trimming_report.txt" > "$SCRATCH/retained.txt"',
            1,
        )
        assert r1_parser != cmd
        H.run_shell(r1_parser, ws, _me(env, {
            "STUB_TRIM_TOTAL": "10050", "STUB_TRIM_FILTERED": "50",
        }), expect_rc=0)
        assert _read(ws / retained_rel).strip() == "10050" != "10000"
        # unparseable total must fail closed and clear a stale marker
        _write(ws / retained_rel, "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_TRIM_TOTAL": "abc"}))
        assert proc.returncode != 0
        assert "could not parse trimmed read count" in proc.stderr, proc.stderr
        assert not (ws / retained_rel).exists(), "stale retained marker survived failure"
        # missing report (tool exits 0 without writing) fails closed too
        _write(ws / retained_rel, "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_TRIM_GALORE_NOOUT": "1"}))
        assert proc.returncode != 0
        assert not (ws / retained_rel).exists()
        # filtered > total clamps to 0 rather than emitting a negative count
        H.run_shell(cmd, ws, _me(env, {
            "STUB_TRIM_TOTAL": "100", "STUB_TRIM_FILTERED": "150",
        }), expect_rc=0)
        assert _read(ws / retained_rel).strip() == "0"
        # mutation: using total instead of total - filtered mis-reports retained
        mutated = cmd.replace("retained = int(total - filtered)", "retained = int(total)", 1)
        assert mutated != cmd
        H.run_shell(mutated, ws, _me(env, {
            "STUB_TRIM_TOTAL": "10050", "STUB_TRIM_FILTERED": "50",
        }), expect_rc=0)
        assert _read(ws / retained_rel).strip() == "10050" != "10000"
        # mutation: dropping the seen_total guard makes an unparseable report
        # silently write 0 and succeed (guards catch the missing fail-closed)
        mutated2 = "\n".join(
            ln for ln in cmd.splitlines() if not ln.strip().startswith("if (!seen_total)")
        )
        assert mutated2 != cmd
        proc = H.run_shell(mutated2, ws, _me(env, {"STUB_TRIM_TOTAL": "abc"}))
        assert proc.returncode == 0
        assert _read(ws / retained_rel).strip() == "0"


@test
def trim_filter_threshold_boundary_multilib_drop_and_mutations():
    plan, _ = H.plan_dry_run([])
    default_cmd = H.run_rule(plan, "qc::trim_filter_S1_REP1")["command"]
    assert 'THRESH="10000"' in default_cmd, "default threshold must match upstream 10000"
    main_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
    assert "min_trimmed_reads = 10000" in main_text
    with tempfile.TemporaryDirectory(prefix="chip-trim-filter-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        qc = ws / "results/trimgalore/qc"
        marker = qc / "S1_REP1.Lb.retained.txt"
        passing = qc / "S1_REP1.passing_libraries.txt"
        status = qc / "S1_REP1.status.txt"
        for value, expected in (("10000", "1"), ("10001", "1"), ("9999", "0"), ("0", "0")):
            _write(marker, value + "\n")
            H.run_shell(default_cmd, ws, env, expect_rc=0)
            assert status.read_text().strip() == expected, (value, status.read_text())
            if expected == "1":
                assert passing.read_text() == "Lb\n"
            else:
                assert passing.read_text() == "NONE\n"
        # mutation: >= -> > fails the exact-threshold boundary
        mut = default_cmd.replace("exit !(r + 0 >= t + 0)", "exit !(r + 0 > t + 0)", 1)
        assert mut != default_cmd
        _write(marker, "10000\n")
        H.run_shell(mut, ws, env, expect_rc=0)
        assert status.read_text().strip() == "0"
        # non-integer/negative thresholds fail closed: the engine's when
        # comparison uses integer retained reads, so accepting 10000.5 here
        # would diverge (engine skips 10001 while trim_filter passes it).
        for bad_thresh in ("10000.5", "10000.0", "-1", "1e3", "abc"):
            mut_bad = default_cmd.replace('THRESH="10000"', 'THRESH="%s"' % bad_thresh, 1)
            assert mut_bad != default_cmd
            _write(marker, "10001\n")
            _write(passing, "STALE\n")
            _write(status, "STALE\n")
            proc = H.run_shell(mut_bad, ws, env)
            assert proc.returncode != 0 and "invalid min_trimmed_reads" in proc.stderr, (
                bad_thresh, proc.returncode, proc.stderr)
            assert not passing.exists() and not status.exists(), bad_thresh
        # mutation: restoring the old decimal-accepting regex admits 10000.5
        # and marks a 10001-read library as passing (the inconsistent state).
        old_decimal_guard = "grep -Eq '^[0-9]+$'"
        assert old_decimal_guard in default_cmd
        mut_dec_accept = default_cmd.replace(
            old_decimal_guard, "grep -Eq '^[0-9]+([.][0-9]+)?$'", 1)
        mut_dec = mut_dec_accept.replace('THRESH="10000"', 'THRESH="10000.5"', 1)
        assert mut_dec != default_cmd
        _write(marker, "10001\n")
        H.run_shell(mut_dec, ws, env, expect_rc=0)
        assert status.read_text().strip() == "1"
        # failure paths clear stale markers and fail closed
        _write(passing, "STALE\n")
        _write(status, "STALE\n")
        _write(marker, "abc\n")
        proc = H.run_shell(default_cmd, ws, env)
        assert proc.returncode != 0 and "invalid retained-read count" in proc.stderr, (proc.returncode, proc.stderr)
        assert not passing.exists() and not status.exists()
        _write(marker, "10000\n")
        marker.unlink()
        _write(passing, "STALE\n")
        _write(status, "STALE\n")
        proc = H.run_shell(default_cmd, ws, env)
        assert proc.returncode != 0 and "missing retained-read count" in proc.stderr
        assert not passing.exists() and not status.exists()
        # invalid config threshold fails closed before reading markers
        _write(marker, "10000\n")
        mut_thr = default_cmd.replace('THRESH="10000"', 'THRESH="abc"', 1)
        proc = H.run_shell(mut_thr, ws, env)
        assert proc.returncode != 0 and "invalid min_trimmed_reads" in proc.stderr
        assert not status.exists()

    # Multi-library: sorted passing list, mixed drop, all-drop NONE/0.
    mplan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    mcmd = H.run_rule(mplan, "qc::trim_filter_S1_REP1")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-trim-multi-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        qc = ws / "results/trimgalore/qc"
        passing = qc / "S1_REP1.passing_libraries.txt"
        status = qc / "S1_REP1.status.txt"

        def run_pair(lb, lb2):
            _write(qc / "S1_REP1.Lb.retained.txt", lb + "\n")
            _write(qc / "S1_REP1.Lb2.retained.txt", lb2 + "\n")
            H.run_shell(mcmd, ws, env, expect_rc=0)
            return passing.read_text(), status.read_text().strip()

        assert run_pair("10000", "10000") == ("Lb\nLb2\n", "1")
        assert run_pair("10001", "9999") == ("Lb\n", "1")
        assert run_pair("9999", "10001") == ("Lb2\n", "1")
        assert run_pair("9999", "9999") == ("NONE\n", "0")
        # mutation: removing the sort makes the sorted passing-list guarantee
        # depend on LIBS order (reversed list => unsorted output)
        revcmd = mcmd.replace('LIBS=$(printf \'%s\' "Lb,Lb2"', 'LIBS=$(printf \'%s\' "Lb2,Lb"', 1)
        assert revcmd != mcmd
        _write(qc / "S1_REP1.Lb.retained.txt", "10000\n")
        _write(qc / "S1_REP1.Lb2.retained.txt", "10000\n")
        H.run_shell(revcmd, ws, env, expect_rc=0)
        assert passing.read_text() == "Lb\nLb2\n"
        mut_rev = revcmd.replace("| sort); do", "); do", 1)
        assert mut_rev != revcmd
        H.run_shell(mut_rev, ws, env, expect_rc=0)
        assert passing.read_text() == "Lb2\nLb\n"


@test
def pair_cleanup_library_drop_control_drop_and_mutation():
    plan, _ = H.plan_dry_run(["--arg", "library_ids=Lb,Lb2"])
    cmd = H.run_rule(plan, "qc::pair_cleanup_S1_REP1")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-pair-clean-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        qc = ws / "results/trimgalore/qc"
        status = qc / "S1_REP1.status.txt"
        passing = qc / "S1_REP1.passing_libraries.txt"
        marker = qc / "S1_REP1.pair_cleanup.txt"
        lib_files = [
            "results/bwa/library/S1_REP1.%s.bam",
            "results/bwa/library/S1_REP1.%s.sorted.bam",
            "results/bwa/library/S1_REP1.%s.sorted.bam.bai",
            "results/bwa/library/samtools_stats/S1_REP1.%s.sorted.bam.stats",
            "results/bwa/library/samtools_stats/S1_REP1.%s.sorted.bam.flagstat",
            "results/bwa/library/samtools_stats/S1_REP1.%s.sorted.bam.idxstats",
            "results/bwa/library/log/S1_REP1.%s.Log.final.out",
        ]
        merged_files = [
            "results/bwa/merged_library/S1_REP1.mLb.sorted.bam",
            "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam",
            "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam.bai",
            "results/bwa/merged_library/S1_REP1.mLb.flT.sorted.bam",
            "results/bwa/merged_library/S1_REP1.mLb.flT.name_sorted.bam",
            "results/bwa/merged_library/S1_REP1.mLb.clN.bam",
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam.bai",
            "results/bwa/merged_library/picard_metrics/S1_REP1.mLb.mkD.sorted.MarkDuplicates.metrics.txt",
            "results/bwa/merged_library/picard_metrics/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.alignment_summary_metrics",
            "results/bwa/merged_library/picard_metrics/pdf/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.quality_distribution.pdf",
            "results/bwa/merged_library/samtools_stats/S1_REP1.mLb.mkD.sorted.bam.stats",
            "results/bwa/merged_library/samtools_stats/S1_REP1.mLb.clN.sorted.bam.flagstat",
            "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.lc_extrap.txt",
            "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.command.log",
            "results/bwa/merged_library/phantompeakqualtools/S1_REP1.spp.out",
            "results/bwa/merged_library/phantompeakqualtools/S1_REP1.spp_correlation_mqc.tsv",
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.computeMatrix.mat.gz",
            "results/bwa/merged_library/deepTools/plotFingerprint/S1_REP1.mLb.clN.plotFingerprint.pdf",
        ]
        keep = [
            "results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz",
            "results/trimgalore/fastqc/S1_REP1.Lb_1_val_1_fastqc.html",
            "results/trimgalore/logs/S1_REP1.Lb_1.fastq.gz_trimming_report.txt",
            "results/bwa/merged_library/deepTools/plotProfile/S1_REP2.mLb.clN.computeMatrix.mat.gz",
            "results/bwa/library/S1_REP2.Lb.bam",
        ]

        def seed():
            for lib in ("Lb", "Lb2"):
                for pat in lib_files:
                    _write(ws / (pat % lib), "data\n")
            for rel in merged_files + keep:
                _write(ws / rel, "data\n")
            _write(marker, "STALE\n")

        # status 1, only Lb passes -> Lb2 per-library outputs removed; merged kept
        seed()
        _write(status, "1\n")
        _write(passing, "Lb\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for pat in lib_files:
            assert (ws / (pat % "Lb")).exists(), pat
            assert not (ws / (pat % "Lb2")).exists(), pat
        for rel in merged_files + keep:
            assert (ws / rel).exists(), rel
        assert marker.read_text().strip() == "ok"
        # status 0 (control/IP dropped after trim) -> all per-library + merged
        # outputs removed, QC outputs and other pairs kept
        seed()
        _write(status, "0\n")
        _write(passing, "NONE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for lib in ("Lb", "Lb2"):
            for pat in lib_files:
                assert not (ws / (pat % lib)).exists(), pat
        for rel in merged_files:
            assert not (ws / rel).exists(), rel
        for rel in keep:
            assert (ws / rel).exists(), rel
        assert marker.read_text().strip() == "ok"
        # mutation: checking status=1 instead of 0 leaves stale merged outputs
        seed()
        _write(status, "0\n")
        _write(passing, "NONE\n")
        mut = cmd.replace('if [ "$status" = "0" ]; then', 'if [ "$status" = "1" ]; then', 1)
        assert mut != cmd
        H.run_shell(mut, ws, env, expect_rc=0)
        assert (ws / merged_files[0]).exists(), "mutation should leave stale merged BAM"
        # invalid status fails closed and removes the stale marker
        seed()
        _write(status, "2\n")
        _write(passing, "NONE\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid pair status" in proc.stderr
        assert not marker.exists()


@test
def peak_input_gate_truth_table_failclosed_and_mutation():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "peaks::peak_input_gate_S1_REP1")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-gate-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        qc = ws / "results/trimgalore/qc"
        ip = qc / "S1_REP1.status.txt"
        ctrl = qc / "C1_REP1.status.txt"
        out = qc / "S1_REP1.peak_status.txt"
        for a, b, expected in (
            ("1", "1", "1"), ("1", "0", "0"), ("0", "1", "0"), ("0", "0", "0"),
        ):
            _write(ip, a + "\n")
            _write(ctrl, b + "\n")
            H.run_shell(cmd, ws, env, expect_rc=0)
            assert out.read_text().strip() == expected, (a, b, out.read_text())
        # mutation: && -> || turns (1,0) into a false green
        mut = cmd.replace(' = "1" ] && [ ', ' = "1" ] || [ ', 1)
        assert mut != cmd
        _write(ip, "1\n")
        _write(ctrl, "0\n")
        H.run_shell(mut, ws, env, expect_rc=0)
        assert out.read_text().strip() == "1"
        # missing status fails closed and clears a stale peak_status marker
        _write(ip, "1\n")
        ctrl.unlink()
        _write(out, "STALE\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing trim-filter status" in proc.stderr
        assert not out.exists()
        # invalid marker fails closed
        _write(ctrl, "x\n")
        _write(out, "STALE\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid trim-filter status" in proc.stderr
        assert not out.exists()


@test
def frip_format_zero_peak_missing_and_mutations():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "peaks::frip_score_S1_REP1")["command"]
    out_rel = "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt"
    bam_rel = "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam"
    peak_rel = "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak"
    assert "BEGIN { print ip, a/m }" in cmd, "upstream awk default formatting"
    assert "printf" not in cmd.split("awk -v ip=", 1)[1].splitlines()[0]
    with tempfile.TemporaryDirectory(prefix="chip-frip-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        _write(ws / bam_rel,
               "RGHEADER|@RG\\tID:stub\n"
               "READ\tr0\tflag=1\tinpeak=1\n"
               "READ\tr1\tflag=1\tinpeak=0\n"
               "READ\tr2\tflag=1\tinpeak=0\n")
        _write(ws / peak_rel, "chr1\t10\t90\tpeak\t10\t.\t2.0\t3.0\t4.0\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        text = (ws / out_rel).read_text()
        assert text == "S1_REP1\t0.333333\n", repr(text)
        # mutation: fixed %.10f formatting fails the upstream-format assertion
        mut_fmt = cmd.replace(
            "BEGIN { print ip, a/m }",
            "BEGIN { printf \"%s\\t%.10f\\n\", ip, a/m }", 1)
        assert mut_fmt != cmd
        H.run_shell(mut_fmt, ws, env, expect_rc=0)
        assert (ws / out_rel).read_text() == "S1_REP1\t0.3333333333\n"
        # zero-peak IP: empty BED is valid, FRiP writes 0
        _write(ws / peak_rel, "")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert (ws / out_rel).read_text() == "S1_REP1\t0\n"
        # missing peak file fails closed and clears stale FRiP
        _write(ws / out_rel, "STALE\n")
        (ws / peak_rel).unlink()
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing peak file" in proc.stderr
        assert not (ws / out_rel).exists()
        # mutation: dropping the [ -e ] guard turns a missing peak into a
        # fake-green 0 (empty BED path) instead of failing closed
        mut_missing = cmd.replace('[ -e "' + peak_rel + '" ]', "true", 1)
        assert mut_missing != cmd
        H.run_shell(mut_missing, ws, env, expect_rc=0)
        assert (ws / out_rel).read_text() == "S1_REP1\t0\n"
        # both broad and narrow shells keep default awk formatting
        src = (H.ROOT / "modules" / "peaks.oxoflow").read_text(encoding="utf-8")
        assert src.count("BEGIN { print ip, a/m }") == 2
        assert "%.10f" not in src


@test
def macs3_fdr_pvalue_truthiness_false_invalid_and_mutations():
    plan, _ = H.plan_dry_run([])
    default_cmd = H.run_rule(plan, "peaks::macs3_callpeak_S1_REP1")["command"]
    assert 'FDR="0"' in default_cmd and 'PVAL="0"' in default_cmd
    truthy_plan, _ = H.plan_dry_run([
        "--arg", "macs_fdr=0.05", "--arg", "macs_pvalue=-1e-3",
    ])
    truthy_cmd = H.run_rule(truthy_plan, "peaks::macs3_callpeak_S1_REP1")["command"]
    assert 'FDR="0.05"' in truthy_cmd and 'PVAL="-1e-3"' in truthy_cmd
    bogus_plan, _ = H.plan_dry_run(["--arg", "macs_fdr=bogus"])
    bogus_cmd = H.run_rule(bogus_plan, "peaks::macs3_callpeak_S1_REP1")["command"]
    assert 'FDR="bogus"' in bogus_cmd

    with tempfile.TemporaryDirectory(prefix="chip-macs3-truth-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        _write(ws / "results/khmer/kmers.txt", "20000\n")
        _write(ws / "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam", "READ\tt\tflag=0\n")
        _write(ws / "results/bwa/merged_library/C1_REP1.mLb.clN.sorted.bam", "READ\tc\tflag=0\n")
        peak_rel = "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak"

        def run(cmd, label):
            log = Path(tmp) / ("%s.log" % label)
            H.run_shell(cmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
            recs = [r for r in _args_records(log) if r["tool"] == "macs3"]
            assert recs, label
            return recs[-1]["argv"]

        argv = run(default_cmd, "default")
        assert "--qvalue" not in argv and "--pvalue" not in argv, argv
        argv = run(truthy_cmd, "truthy")
        assert _arg_after(argv, "--qvalue") == "0.05", argv
        assert _arg_after(argv, "--pvalue") == "-1e-3", argv
        # "false" is treated as unset, matching Groovy truthiness
        false_cmd = truthy_cmd.replace('FDR="0.05"', 'FDR="false"', 1).replace(
            'PVAL="-1e-3"', 'PVAL="false"', 1)
        assert false_cmd != truthy_cmd
        argv = run(false_cmd, "false")
        assert "--qvalue" not in argv and "--pvalue" not in argv, argv
        # mutation: > 0 drops negative values that Groovy truthiness keeps
        mut_gt = truthy_cmd.replace("x + 0 != 0", "x + 0 > 0")
        assert mut_gt != truthy_cmd
        argv = run(mut_gt, "mut_gt")
        assert _arg_after(argv, "--qvalue") == "0.05"
        assert "--pvalue" not in argv, argv
        # malformed config value fails closed before invoking macs3
        _write(ws / peak_rel, "STALE\n")
        blog = Path(tmp) / "bogus.log"
        proc = H.run_shell(bogus_cmd, ws, _me(env, {"STUB_ARGS_LOG": str(blog)}))
        assert proc.returncode != 0 and "invalid macs_fdr" in proc.stderr, proc.stderr
        assert not _args_records(blog)
        assert not (ws / peak_rel).exists()
        # malformed pvalue fails closed too (negative/truthy branch tested)
        mut_bad_p = truthy_cmd.replace('PVAL="-1e-3"', 'PVAL="bogus"', 1)
        proc = H.run_shell(mut_bad_p, ws, env)
        assert proc.returncode != 0 and "invalid macs_pvalue" in proc.stderr
        # mutation: removing numeric validation lets bogus through to macs3
        mut_noval = bogus_cmd.replace(
            "printf '%s' \"$FDR\" | grep -Eq '^-?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$' || { echo \"[chipseq] macs3_callpeak: invalid macs_fdr '$FDR'\" >&2; exit 1; }",
            "true", 1)
        assert mut_noval != bogus_cmd
        run(mut_noval, "noval")


@test
def ip_cleanup_zero_peak_control_drop_and_mutations():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "peaks::ip_cleanup_S1_REP1")["command"]
    with tempfile.TemporaryDirectory(prefix="chip-ipclean-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        qc = ws / "results/trimgalore/qc"
        status = qc / "S1_REP1.peak_status.txt"
        marker = qc / "S1_REP1.peak_cleanup_broad.txt"
        peak = ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak"
        ann = ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt"
        pc = ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv"
        fp = ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP_mqc.tsv"
        frip = ws / "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt"
        fingerprint = ws / "results/bwa/merged_library/deepTools/plotFingerprint/S1_REP1.mLb.clN.plotFingerprint.pdf"

        def seed():
            _write(peak, "chr1\t10\t90\tpeak\t10\t.\t2.0\t3.0\t4.0\n")
            for p in (ann, pc, fp, frip, fingerprint, marker):
                _write(p, "STALE\n")

        # control-drop (peak_status=0): all peak-side + fingerprint stale files removed
        seed()
        _write(status, "0\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for p in (peak, ann, pc, fp, frip, fingerprint):
            assert not p.exists(), p
        assert marker.read_text().strip() == "ok"
        # mutation: status=0 branch disabled leaves stale peak-side outputs
        seed()
        _write(status, "0\n")
        mut = cmd.replace('if [ "$status" = "0" ]; then', 'if false; then', 1)
        assert mut != cmd
        H.run_shell(mut, ws, env, expect_rc=0)
        assert peak.exists() and ann.exists()
        # zero-peak IP (peak_status=1, empty BED): FRiP=0 and fingerprint are kept,
        # annotation + peak-count MultiQC outputs are cleaned
        seed()
        _write(peak, "")
        _write(status, "1\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert peak.exists() and frip.exists() and fingerprint.exists()
        assert not ann.exists() and not pc.exists() and not fp.exists()
        # mutation: empty-peak cleanup disabled leaves stale annotation/MQC
        seed()
        _write(peak, "")
        _write(status, "1\n")
        mut2 = cmd.replace('if [ ! -s "$peak" ]; then', "if false; then", 1)
        assert mut2 != cmd
        H.run_shell(mut2, ws, env, expect_rc=0)
        assert ann.exists() and pc.exists()
        # non-empty peak keeps everything
        seed()
        _write(status, "1\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        for p in (peak, ann, pc, fp, frip, fingerprint):
            assert p.exists(), p
        # status=1 with missing peak fails closed and clears its marker
        seed()
        peak.unlink()
        _write(status, "1\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing peak file" in proc.stderr
        assert not marker.exists()
        # invalid status fails closed
        _write(status, "2\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid peak status" in proc.stderr
        assert not marker.exists()

        # skip_trimming=true branch: no peak_status marker exists (peak_input_gate
        # is skipped), ip_cleanup still runs via the header asset, defaults to an
        # eligible sample, and clears stale zero-peak annotation/MQC outputs.
        skip_plan, _ = H.plan_dry_run(["--arg", "skip_trimming=true"])
        skip_cmd = H.run_rule(skip_plan, "peaks::ip_cleanup_S1_REP1")["command"]
        assert 'if [ "true" = "true" ]; then' in skip_cmd
        status.unlink()
        seed()
        _write(peak, "")
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        assert marker.read_text().strip() == "ok"
        assert peak.exists() and frip.exists() and fingerprint.exists()
        assert not ann.exists() and not pc.exists() and not fp.exists()
        # skip_trimming non-empty peak: keeps annotation/MQC outputs.
        seed()
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        for p in (peak, ann, pc, fp, frip, fingerprint):
            assert p.exists(), p
        # mutation: disabling the skip_trimming branch falls into the status
        # reader, which fails closed because peak_status.txt is absent.
        seed()
        _write(peak, "")
        mut_skip = skip_cmd.replace(
            'if [ "true" = "true" ]; then', "if false; then", 1)
        assert mut_skip != skip_cmd
        proc = H.run_shell(mut_skip, ws, env)
        assert proc.returncode != 0 and "missing peak status" in proc.stderr, proc.stderr
        assert not marker.exists()
        # mutation: disabled empty-peak cleanup leaves stale annotation/MQC.
        seed()
        _write(peak, "")
        mut_skip_clean = skip_cmd.replace(
            'if [ ! -s "$peak" ]; then', "if false; then", 1)
        assert mut_skip_clean != skip_cmd
        H.run_shell(mut_skip_clean, ws, env, expect_rc=0)
        assert ann.exists() and pc.exists() and fp.exists()

        # Narrow sibling under skip_trimming=true: same branch, narrow paths.
        narrow_skip_plan, _ = H.plan_dry_run([
            "--arg", "narrow_peak=true", "--arg", "skip_trimming=true"])
        ncmd = H.run_rule(narrow_skip_plan, "peaks::ip_cleanup_narrow_S1_REP1")["command"]
        npeak = ws / "results/bwa/merged_library/macs3/narrow_peak/S1_REP1_peaks.narrowPeak"
        nann = ws / "results/bwa/merged_library/macs3/narrow_peak/S1_REP1_peaks.annotatePeaks.txt"
        npc = ws / "results/bwa/merged_library/macs3/narrow_peak/qc/S1_REP1.peak_count_mqc.tsv"
        nfp = ws / "results/bwa/merged_library/macs3/narrow_peak/qc/S1_REP1.FRiP_mqc.tsv"
        nfrip = ws / "results/bwa/merged_library/macs3/narrow_peak/qc/S1_REP1.FRiP.txt"
        nmarker = qc / "S1_REP1.peak_cleanup_narrow.txt"
        _write(npeak, "")
        for p in (nann, npc, nfp, nfrip, nmarker):
            _write(p, "STALE\n")
        H.run_shell(ncmd, ws, env, expect_rc=0)
        assert nmarker.read_text().strip() == "ok"
        assert npeak.exists() and nfrip.exists()
        assert not nann.exists() and not npc.exists() and not nfp.exists()
        # mutation: disabled empty-peak cleanup leaves narrow stale outputs.
        _write(nann, "STALE\n")
        _write(npc, "STALE\n")
        _write(nfp, "STALE\n")
        nmut = ncmd.replace('if [ ! -s "$peak" ]; then', "if false; then", 1)
        assert nmut != ncmd
        H.run_shell(nmut, ws, env, expect_rc=0)
        assert nann.exists() and npc.exists() and nfp.exists()


# ---------------------------------------------------------------------------
# P3-2 deseq2_vst true/false/invalid across all four shells
# ---------------------------------------------------------------------------

@test
def deseq2_vst_true_false_invalid_all_shells_and_mutations():
    names = [
        "consensus::deseq2_qc",
        "consensus::deseq2_qc_narrow",
        "consensus::deseq2_qc_multi_H3K4me3",
        "consensus::deseq2_qc_narrow_multi_H3K4me3",
    ]
    true_plan, _ = H.plan_dry_run([])
    false_plan, _ = H.plan_dry_run([
        "--arg", "deseq2_vst=false", "--arg", "multiple_groups=true",
    ])
    bogus_plan, _ = H.plan_dry_run([
        "--arg", "deseq2_vst=bogus", "--arg", "multiple_groups=true",
    ])
    for label, plan, expected_case in (
        ("true", true_plan, 'case "true" in'),
        ("false", false_plan, 'case "false" in'),
        ("bogus", bogus_plan, 'case "bogus" in'),
    ):
        for name in names:
            rule = H.run_rule(plan, name)
            assert expected_case in rule["command"], (label, name, rule["command"][:500])
    with tempfile.TemporaryDirectory(prefix="chip-vst-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        count_line = ("Geneid\tChr\tStart\tEnd\tStrand\tLength\t"
                      "S1_REP1.mLb.clN.sorted.bam\tS1_REP2.mLb.clN.sorted.bam\n"
                      "G1\tchr1\t10\t90\t+\t81\t10\t20\n")
        for plan, label, want_vst in (
            (true_plan, "true", True),
            (false_plan, "false", False),
        ):
            for name in names:
                rule = H.run_rule(plan, name)
                _write(ws / rule["inputs_expanded"][0], count_line)
                log = Path(tmp) / ("%s-%s.log" % (label, name.replace("::", "_")))
                env_run = _me(env, {"STUB_ARGS_LOG": str(log)})
                H.run_shell(rule["command"], ws, env_run, expect_rc=0)
                recs = [r for r in _args_records(log) if r["tool"] == "Rscript"]
                assert len(recs) == 1, (label, name, recs)
                argv = recs[0]["argv"]
                if want_vst:
                    assert "--vst" in argv and _arg_after(argv, "--vst") == "TRUE", (label, name, argv)
                else:
                    assert "--vst" not in argv, (label, name, argv)
                for out in rule["outputs_expanded"]:
                    assert (ws / out).stat().st_size > 0, (label, name, out)
        # bogus value fails closed in all four shells and clears stale outputs
        for name in names:
            rule = H.run_rule(bogus_plan, name)
            _write(ws / rule["inputs_expanded"][0], count_line)
            stale = rule["outputs_expanded"][0]
            _write(ws / stale, "STALE\n")
            proc = H.run_shell(rule["command"], ws, env)
            assert proc.returncode != 0, (name, proc.returncode)
            assert "invalid deseq2_vst" in proc.stderr, proc.stderr
            assert not (ws / stale).exists(), (name, stale)
        # mutation: false branch passing --vst FALSE must be caught
        frule = H.run_rule(false_plan, "consensus::deseq2_qc")
        _write(ws / frule["inputs_expanded"][0], count_line)
        mut_false = frule["command"].replace('false) VST_ARGS="" ;;', 'false) VST_ARGS="--vst FALSE" ;;', 1)
        assert mut_false != frule["command"]
        log = Path(tmp) / "mut-false.log"
        H.run_shell(mut_false, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "Rscript"][-1]["argv"]
        assert "--vst" in argv and _arg_after(argv, "--vst") == "FALSE"
        # mutation: true branch dropping --vst TRUE must be caught
        trule = H.run_rule(true_plan, "consensus::deseq2_qc")
        _write(ws / trule["inputs_expanded"][0], count_line)
        mut_true = trule["command"].replace('true) VST_ARGS="--vst TRUE" ;;', 'true) VST_ARGS="" ;;', 1)
        assert mut_true != trule["command"]
        log = Path(tmp) / "mut-true.log"
        H.run_shell(mut_true, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "Rscript"][-1]["argv"]
        assert "--vst" not in argv
        # mutation: removing the fail-closed *) case turns bogus into success
        brule = H.run_rule(bogus_plan, "consensus::deseq2_qc")
        _write(ws / brule["inputs_expanded"][0], count_line)
        lines = []
        for ln in brule["command"].splitlines():
            if ln.strip().startswith("*) echo \"[chipseq] deseq2_qc: invalid deseq2_vst"):
                lines.append('    *) VST_ARGS="" ;;')
            else:
                lines.append(ln)
        mut_bogus = "\n".join(lines)
        assert mut_bogus != brule["command"]
        H.run_shell(mut_bogus, ws, env, expect_rc=0)
    # report summary wires deseq2_vst/min_trimmed_reads into port options
    summary_src = (H.ROOT / "scripts" / "multiqc_workflow_summary.py").read_text(encoding="utf-8")
    assert "deseq2_vst" in summary_src and "min_trimmed_reads" in summary_src
    summary_cmd = H.run_rule(true_plan, "report::multiqc_workflow_summary")["command"]
    assert "--config min_trimmed_reads=10000" in summary_cmd, summary_cmd
    assert "--config deseq2_vst=true" in summary_cmd, summary_cmd
    assert "--config deseq2_vst=false" in H.run_rule(false_plan, "report::multiqc_workflow_summary")["command"]


# ---------------------------------------------------------------------------
# P2-2 output layout (Picard PDFs, computeMatrix/plotProfile/plotHeatmap)
# ---------------------------------------------------------------------------

@test
def picard_and_deeptools_layout_stale_failure_and_mutations():
    plan, _ = H.plan_dry_run([])
    with tempfile.TemporaryDirectory(prefix="chip-layout-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        # Picard CollectMultipleMetrics: metrics in picard_metrics/, PDFs in pdf/
        pic = H.run_rule(plan, "filter::picard_collectmultiplemetrics_S1_REP1")
        pcmd = pic["command"]
        bam = "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam"
        _write(ws / bam, "RGHEADER|@RG\\tID:stub\nREAD\tr0\tflag=1\n")
        _write(ws / (bam + ".bai"), "BAI\n")
        log = Path(tmp) / "picard.log"
        H.run_shell(pcmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        for out in pic["outputs_expanded"]:
            assert (ws / out).stat().st_size > 0, out
            if out.endswith(".pdf"):
                assert "/picard_metrics/pdf/" in out, out
            else:
                assert "/picard_metrics/" in out and "/pdf/" not in out, out
        old_pdf = "results/bwa/merged_library/picard_metrics/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.quality_distribution.pdf"
        assert not (ws / old_pdf).exists(), "PDF leaked into picard_metrics root"
        # rerun overwrites stale and failed rerun clears all declared outputs
        _write(ws / pic["outputs_expanded"][5], "STALE PDF\n")
        H.run_shell(pcmd, ws, env, expect_rc=0)
        assert "STALE" not in _read(ws / pic["outputs_expanded"][5])
        for out in pic["outputs_expanded"]:
            _write(ws / out, "STALE\n")
        proc = H.run_shell(pcmd, ws, _me(env, {"STUB_PICARD_FAIL": "1"}))
        assert proc.returncode != 0
        for out in pic["outputs_expanded"]:
            assert not (ws / out).exists(), out
        # mutation: old flat PDF destination recreates the layout regression
        mut_p = pcmd.replace(
            '*.pdf) mv "$SCRATCH/$f" results/bwa/merged_library/picard_metrics/pdf/ ;;',
            '*.pdf) mv "$SCRATCH/$f" results/bwa/merged_library/picard_metrics/ ;;', 1)
        assert mut_p != pcmd
        H.run_shell(mut_p, ws, env, expect_rc=0)
        assert (ws / old_pdf).exists()
        assert not (ws / pic["outputs_expanded"][5]).exists()

        # computeMatrix under deepTools/plotProfile/; no deepTools/computeMatrix dir
        cm = H.run_rule(plan, "tracks::deeptools_computematrix_S1_REP1")
        ccmd = cm["command"]
        bw = "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig"
        _write(ws / bw, "bigWig stub\n")
        H.run_shell(ccmd, ws, env, expect_rc=0)
        for out in cm["outputs_expanded"]:
            assert out.startswith("results/bwa/merged_library/deepTools/plotProfile/"), out
            assert (ws / out).stat().st_size > 0, out
        assert not (ws / "results/bwa/merged_library/deepTools/computeMatrix").exists()
        # failed rerun clears the new declared outputs
        for out in cm["outputs_expanded"]:
            _write(ws / out, "STALE\n")
        proc = H.run_shell(ccmd, ws, _me(env, {"STUB_COMPUTEMATRIX_FAIL": "1"}))
        assert proc.returncode != 0
        for out in cm["outputs_expanded"]:
            assert not (ws / out).exists(), out
        # mutation: old deepTools/computeMatrix layout
        mut_c = ccmd.replace("deepTools/plotProfile", "deepTools/computeMatrix")
        assert mut_c != ccmd
        (ws / "results/bwa/merged_library/deepTools/computeMatrix").mkdir(parents=True, exist_ok=True)
        H.run_shell(mut_c, ws, env, expect_rc=0)
        old_cm = "results/bwa/merged_library/deepTools/computeMatrix/S1_REP1.mLb.clN.computeMatrix.mat.gz"
        assert (ws / old_cm).exists()
        assert not (ws / cm["outputs_expanded"][0]).exists()
        (ws / cm["outputs_expanded"][0]).parent.mkdir(parents=True, exist_ok=True)

        # plotProfile under deepTools/plotProfile/
        pp = H.run_rule(plan, "tracks::deeptools_plotprofile_S1_REP1")
        ppcmd = pp["command"]
        _write(ws / pp["inputs_expanded"][0], "matrix\n")
        H.run_shell(ppcmd, ws, env, expect_rc=0)
        for out in pp["outputs_expanded"]:
            assert out.startswith("results/bwa/merged_library/deepTools/plotProfile/"), out
            assert (ws / out).stat().st_size > 0, out
        _write(ws / pp["outputs_expanded"][0], "STALE\n")
        proc = H.run_shell(ppcmd, ws, _me(env, {"STUB_PLOTPROFILE_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (ws / pp["outputs_expanded"][0]).exists()

        # plotHeatmap output matrix is *.plotHeatmap.mat.tab (not .matrix.tab)
        hm = H.run_rule(plan, "tracks::deeptools_plotheatmap_S1_REP1")
        hmcmd = hm["command"]
        _write(ws / hm["inputs_expanded"][0], "matrix\n")
        H.run_shell(hmcmd, ws, env, expect_rc=0)
        table = [o for o in hm["outputs_expanded"] if o.endswith(".tab")]
        assert len(table) == 1 and table[0].endswith(".plotHeatmap.mat.tab"), table
        for out in hm["outputs_expanded"]:
            assert (ws / out).stat().st_size > 0, out
        old_matrix = table[0].replace(".plotHeatmap.mat.tab", ".plotHeatmap.matrix.tab")
        assert not (ws / old_matrix).exists()
        # stale cleanup on failure
        _write(ws / table[0], "STALE\n")
        proc = H.run_shell(hmcmd, ws, _me(env, {"STUB_PLOTHEATMAP_FAIL": "1"}))
        assert proc.returncode != 0
        assert not (ws / table[0]).exists()
        # mutation: old *.plotHeatmap.matrix.tab name
        mut_h = hmcmd.replace(".plotHeatmap.mat.tab", ".plotHeatmap.matrix.tab")
        assert mut_h != hmcmd
        H.run_shell(mut_h, ws, env, expect_rc=0)
        assert (ws / old_matrix).exists()
        assert not (ws / table[0]).exists()


# ---------------------------------------------------------------------------
# P2-3 read_length default and khmer fail-closed validation
# ---------------------------------------------------------------------------

@test
def khmer_read_length_validation_branches_and_mutations():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "tracks::khmer")["command"]
    assert 'RL="100"' in cmd and 'KMER_K="$RL"' in cmd
    main_text = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
    assert "read_length = 100" in main_text
    kmers_rel = "results/khmer/kmers.txt"
    report_rel = "results/khmer/report.txt"
    with tempfile.TemporaryDirectory(prefix="chip-khmer-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        log = Path(tmp) / "khmer.log"
        H.run_shell(cmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "unique-kmers.py"][-1]["argv"]
        assert _arg_after(argv, "-k") == "100", argv
        assert (ws / kmers_rel).read_text().strip() == "20000"
        report = (ws / report_rel).read_text()
        assert report.startswith("number of unique k-mers: \t20000\n"), repr(report)
        # stale outputs overwritten on a successful rerun
        _write(ws / kmers_rel, "STALE\n")
        _write(ws / report_rel, "STALE\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert "STALE" not in _read(ws / kmers_rel)
        # invalid read_length values fail closed and clear stale outputs
        for value, msg in (
            ("", "read_length is empty"),
            ("abc", "invalid read_length"),
            ("0", "must be positive"),
            ("-1", "invalid read_length"),
            ("10.5", "invalid read_length"),
        ):
            _write(ws / kmers_rel, "STALE\n")
            _write(ws / report_rel, "STALE\n")
            mut = cmd.replace('RL="100"', 'RL="%s"' % value, 1)
            assert mut != cmd
            proc = H.run_shell(mut, ws, env)
            assert proc.returncode != 0, (value, proc.returncode)
            assert msg in proc.stderr, (value, proc.stderr)
            assert not (ws / kmers_rel).exists() and not (ws / report_rel).exists(), value
        # mutation: removing the three validations lets empty -k run and succeed
        lines = []
        for ln in cmd.replace('RL="100"', 'RL=""', 1).splitlines():
            s = ln.strip()
            if (s.startswith('[ -n "$RL" ] ||')
                    or s.startswith("printf '%s' \"$RL\" | grep -Eq")
                    or s.startswith('[ "$RL" -gt 0 ] ||')):
                continue
            lines.append(ln)
        mut_no_guard = "\n".join(lines)
        assert mut_no_guard != cmd
        H.run_shell(mut_no_guard, ws, env, expect_rc=0)
        assert (ws / kmers_rel).exists()

    # else branch (macs_gsize set): khmer when is false, but the rendered
    # shell's else-branch validation must still accept 100 and reject 0.
    else_plan, _ = H.plan_dry_run(["--arg", "macs_gsize=2700000000"])
    erule = H.run_rule(else_plan, "tracks::khmer")
    assert erule["status"] == "skip", erule["status"]
    ecmd = erule["command"]
    assert 'if [ -z "2700000000" ]; then' in ecmd
    with tempfile.TemporaryDirectory(prefix="chip-khmer-else-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        log = Path(tmp) / "khmer-else.log"
        H.run_shell(ecmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "unique-kmers.py"][-1]["argv"]
        assert _arg_after(argv, "-k") == "100"
        assert (ws / kmers_rel).read_text().strip() == "20000"
        _write(ws / kmers_rel, "STALE\n")
        mut0 = ecmd.replace('KMER_K="100"', 'KMER_K="0"', 1)
        assert mut0 != ecmd
        proc = H.run_shell(mut0, ws, env)
        assert proc.returncode != 0 and "invalid read_length" in proc.stderr
        assert not (ws / kmers_rel).exists()
        # mutation: dropping else validation accepts a non-positive value
        lines = [ln for ln in mut0.splitlines()
                 if not ln.strip().startswith('printf \'%s\' "$KMER_K" | grep -Eq')]
        mut_else = "\n".join(lines)
        H.run_shell(mut_else, ws, env, expect_rc=0)
        assert (ws / kmers_rel).exists()


# ---------------------------------------------------------------------------
# P3-1 preseq -defects retry
# ---------------------------------------------------------------------------

@test
def preseq_defects_retry_both_fail_and_mutations():
    plan, _ = H.plan_dry_run([])
    cmd = H.run_rule(plan, "filter::preseq_S1_REP1")["command"]
    bam = "results/bwa/merged_library/S1_REP1.mLb.mkD.sorted.bam"
    lc = "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.lc_extrap.txt"
    clog = "results/bwa/merged_library/preseq/S1_REP1.mLb.mkD.command.log"
    with tempfile.TemporaryDirectory(prefix="chip-preseq-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        _write(ws / bam, "READ\tr0\tflag=1\n")
        # normal success: single attempt without -defects
        log = Path(tmp) / "preseq-ok.log"
        H.run_shell(cmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        recs = [r for r in _args_records(log) if r["tool"] == "preseq"]
        assert len(recs) == 1 and "-defects" not in recs[0]["argv"], recs
        assert "TOTAL_READS" in (ws / lc).read_text()
        assert "stub preseq log" in (ws / clog).read_text()
        # first attempt fails -> in-shell retry with -defects succeeds
        for rel in (lc, clog):
            _write(ws / rel, "STALE\n")
        log = Path(tmp) / "preseq-retry.log"
        proc = H.run_shell(cmd, ws, _me(env, {
            "STUB_ARGS_LOG": str(log), "STUB_PRESEQ_FAIL_FIRST": "1",
        }), expect_rc=0)
        recs = [r for r in _args_records(log) if r["tool"] == "preseq"]
        assert len(recs) == 2, recs
        assert "-defects" not in recs[0]["argv"], recs[0]["argv"]
        assert "-defects" in recs[1]["argv"], recs[1]["argv"]
        assert "STALE" not in _read(ws / lc)
        assert "STALE" not in _read(ws / clog)
        assert "retrying with -defects" in proc.stderr, proc.stderr
        assert "first attempt failed" in _read(ws / clog)
        assert _read(ws / clog).count("stub preseq log") == 1
        # mutation: removing -defects from the retry fails the same injection
        mut = cmd.replace("-pe -defects", "-pe", 1)
        assert mut != cmd
        for rel in (lc, clog):
            _write(ws / rel, "STALE\n")
        log = Path(tmp) / "preseq-mut.log"
        proc = H.run_shell(mut, ws, _me(env, {
            "STUB_ARGS_LOG": str(log), "STUB_PRESEQ_FAIL_FIRST": "1",
        }))
        assert proc.returncode != 0
        assert "failed on both attempts" in proc.stderr, proc.stderr
        assert not (ws / lc).exists() and not (ws / clog).exists()
        # both attempts fail -> fail closed and clear stale outputs
        for rel in (lc, clog):
            _write(ws / rel, "STALE\n")
        proc = H.run_shell(cmd, ws, _me(env, {"STUB_PRESEQ_FAIL": "1"}))
        assert proc.returncode != 0
        assert "failed on both attempts (including -defects retry)" in proc.stderr
        assert not (ws / lc).exists() and not (ws / clog).exists()


# ---------------------------------------------------------------------------
# P3-4 alphabetical peak/BAM ordering
# ---------------------------------------------------------------------------

@test
def consensus_and_featurecounts_alphabetical_ordering_and_mutations():
    rev_plan, _ = H.plan_dry_run(["--arg", "ip_ids=S1_REP2,S1_REP1"])
    consensus = H.run_rule(rev_plan, "consensus::macs3_consensus")
    outputs = consensus["inputs_expanded"]
    peaks_in = [p for p in outputs if p.endswith("_peaks.broadPeak")]
    assert len(peaks_in) == 2, peaks_in
    assert "S1_REP2" in peaks_in[0] and "S1_REP1" in peaks_in[1], (
        "reversed ip_ids should reach the consensus inputs reversed", peaks_in)
    ccmd = consensus["command"]
    assert 'PEAKS=$(printf \'%s\\n\' "$PEAKS" | sort)' in ccmd
    with tempfile.TemporaryDirectory(prefix="chip-sort-cons-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak",
               "chr1\t10\t100\tp1\t10\t.\t2.0\t3.0\t4.0\n")
        _write(ws / "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak",
               "chr1\t200\t300\tp2\t10\t.\t2.0\t3.0\t4.0\n")
        sortshim = Path(tmp) / "sortshim"
        sortshim.mkdir()
        real_sort = shutil.which("sort", path=env["PATH"]) or "/usr/bin/sort"
        capture = Path(tmp) / "sort_args.json"
        _executable(sortshim / "sort",
                    "#!%s\n"
                    "import json, os, sys\n"
                    "if sys.argv[1:2] == ['-T']:\n"
                    "    with open(os.environ['SORT_ARGS_CAPTURE'], 'w') as fh:\n"
                    "        json.dump(sys.argv[1:], fh)\n"
                    "os.execv(%r, [%r] + sys.argv[1:])\n" % (sys.executable, real_sort, real_sort))
        senv = _me(env, {
            "PATH": "%s:%s" % (sortshim, env["PATH"]),
            "SORT_ARGS_CAPTURE": str(capture),
        })
        H.run_shell(ccmd, ws, senv, expect_rc=0)
        argv = json.loads(capture.read_text())
        captured = [a for a in argv if a.endswith("_peaks.broadPeak")]
        assert [Path(a).name for a in captured] == [
            "S1_REP1_peaks.broadPeak", "S1_REP2_peaks.broadPeak"], captured
        # mutation: removing the PEAKS sort keeps reversed config order
        mut_cmd = "\n".join(
            ln for ln in ccmd.splitlines()
            if not ln.strip().startswith('PEAKS=$(printf \'%s\\n\' "$PEAKS" | sort)'))
        assert mut_cmd != ccmd
        capture.unlink()
        H.run_shell(mut_cmd, ws, senv, expect_rc=0)
        argv = json.loads(capture.read_text())
        captured = [a for a in argv if a.endswith("_peaks.broadPeak")]
        assert [Path(a).name for a in captured] == [
            "S1_REP2_peaks.broadPeak", "S1_REP1_peaks.broadPeak"], captured

    fc = H.run_rule(rev_plan, "consensus::subread_featurecounts")
    bams_in = [p for p in fc["inputs_expanded"] if p.endswith(".bam")]
    assert len(bams_in) == 2 and "S1_REP2" in bams_in[0], (
        "reversed ip_ids should reach featureCounts inputs reversed", bams_in)
    fcmd = fc["command"]
    assert 'BAMS=$(printf \'%s\\n\' "$BAMS" | sort | tr \'\\n\' \' \')' in fcmd
    with tempfile.TemporaryDirectory(prefix="chip-sort-fc-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        saf = "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.saf"
        _write(ws / saf, "GeneID\tChr\tStart\tEnd\tStrand\nInterval_1\tchr1\t10\t90\t+\n")
        for ip in ("S1_REP1", "S1_REP2"):
            _write(ws / ("results/bwa/merged_library/%s.mLb.clN.sorted.bam" % ip),
                   "READ\tr_%s\tflag=1\tchr=chr1\tstart=20\tend=30\n" % ip)
        log = Path(tmp) / "fc.log"
        H.run_shell(fcmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "featureCounts"][-1]["argv"]
        bams = [Path(a).name for a in argv if a.endswith(".bam")]
        assert bams == [
            "S1_REP1.mLb.clN.sorted.bam", "S1_REP2.mLb.clN.sorted.bam"], bams
        # mutation: removing BAMS sort keeps reversed input order
        mut_f = "\n".join(
            ln for ln in fcmd.splitlines()
            if not ln.strip().startswith("BAMS=$(printf '%s\\n' \"$BAMS\" | sort | tr"))
        assert mut_f != fcmd
        log = Path(tmp) / "fc-mut.log"
        H.run_shell(mut_f, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        argv = [r for r in _args_records(log) if r["tool"] == "featureCounts"][-1]["argv"]
        bams = [Path(a).name for a in argv if a.endswith(".bam")]
        assert bams == [
            "S1_REP2.mLb.clN.sorted.bam", "S1_REP1.mLb.clN.sorted.bam"], bams

    # static twin coverage: all four consensus and all four featureCounts
    # shells carry the alphabetical sort in rendered commands
    default_plan, _ = H.plan_dry_run([])
    multi_plan, _ = H.plan_dry_run(["--profile", "multi_antibody"])
    multi_narrow_plan, _ = H.plan_dry_run([
        "--profile", "multi_antibody", "--arg", "narrow_peak=true"])
    cons_plan = {
        "consensus::macs3_consensus": default_plan,
        "consensus::macs3_consensus_narrow": default_plan,
        "consensus::macs3_consensus_multi_H3K4me3": multi_plan,
        "consensus::macs3_consensus_narrow_multi_H3K4me3": multi_narrow_plan,
    }
    fc_plan = {
        "consensus::subread_featurecounts": default_plan,
        "consensus::subread_featurecounts_narrow": default_plan,
        "consensus::subread_featurecounts_multi_H3K4me3": multi_plan,
        "consensus::subread_featurecounts_narrow_multi_H3K4me3": multi_narrow_plan,
    }
    for name, plan in cons_plan.items():
        assert 'PEAKS=$(printf \'%s\\n\' "$PEAKS" | sort)' in H.run_rule(plan, name)["command"], name
    for name, plan in fc_plan.items():
        assert 'BAMS=$(printf \'%s\\n\' "$BAMS" | sort | tr \'\\n\' \' \')' in H.run_rule(plan, name)["command"], name


# ---------------------------------------------------------------------------
# P3-7 BWA unsorted output + samtools --reference on every sort rule
# ---------------------------------------------------------------------------

@test
def bwa_no_double_sort_and_samtools_reference_and_mutations():
    plan, _ = H.plan_dry_run([])
    bwa_cmd = H.run_rule(plan, "align::bwa_mem_library_Lb_S1_REP1")["command"]
    bwa_code = "\n".join(ln for ln in bwa_cmd.splitlines() if not ln.lstrip().startswith("#"))
    assert "samtools sort" not in bwa_code, "BWA_MEM must not sort (double sort regression)"
    assert "samtools view -F 0x0100 -b -o" in bwa_cmd
    with tempfile.TemporaryDirectory(prefix="chip-bwa-sort-") as tmp:
        ws, bin_dir, env = _setup(tmp)
        names = ["r0", "r1", "r2", "r3"]
        for rel in ("results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz",
                    "results/trimgalore/S1_REP1.Lb_2_val_2.fq.gz"):
            H.write_fastq_gz(ws / rel, names)
        log = Path(tmp) / "bwa.log"
        H.run_shell(bwa_cmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        sam = [r["argv"] for r in _args_records(log) if r["tool"] == "samtools"]
        assert sam and sam[0][0] == "view", sam
        assert all(a[0] != "sort" for a in sam), ("bwa_mem ran samtools sort", sam)
        assert "-F" in sam[0] and _arg_after(sam[0], "-F") == "0x0100"
        bam_text = _read(ws / "results/bwa/library/S1_REP1.Lb.bam")
        assert len([ln for ln in bam_text.splitlines() if ln.startswith("READ\t")]) == 4
        assert "SECONDARY" not in bam_text and "SUPPLEMENTARY\tflag=2048" in bam_text
        # mutation: reintroducing the old double sort adds a sort invocation
        old_pipeline = ('| samtools view -F 0x0100 -b -o "$SCRATCH/S1_REP1.Lb.bam" -')
        new_pipeline = ('| samtools view -F 0x0100 -b - | '
                        'samtools sort -o "$SCRATCH/S1_REP1.Lb.bam" -')
        mut_bwa = bwa_cmd.replace(old_pipeline, new_pipeline, 1)
        assert mut_bwa != bwa_cmd
        log = Path(tmp) / "bwa-mut.log"
        H.run_shell(mut_bwa, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
        sam = [r["argv"] for r in _args_records(log) if r["tool"] == "samtools"]
        assert any(a[0] == "sort" for a in sam), ("mutation did not reintroduce sort", sam)

        cases = [
            ("align::sort_align_library_Lb_S1_REP1",
             "results/bwa/library/S1_REP1.Lb.bam",
             "results/bwa/library/S1_REP1.Lb.sorted.bam", False),
            ("filter::sort_name_S1_REP1",
             "results/bwa/merged_library/S1_REP1.mLb.flT.sorted.bam",
             "results/bwa/merged_library/S1_REP1.mLb.flT.name_sorted.bam", True),
            ("filter::sort_filter_S1_REP1",
             "results/bwa/merged_library/S1_REP1.mLb.clN.bam",
             "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam", False),
        ]
        for rule_name, inp, out, name_sort in cases:
            rcmd = H.run_rule(plan, rule_name)["command"]
            ref = "--reference test/fixtures/references/genome.fa"
            assert "samtools sort %s" % ref in rcmd, (rule_name, rcmd)
            _write(ws / inp, "RGHEADER|@RG\\tID:stub\nREAD\tr0\tflag=1\n")
            log = Path(tmp) / (rule_name.replace("::", "_") + ".log")
            H.run_shell(rcmd, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
            sorts = [r["argv"] for r in _args_records(log)
                     if r["tool"] == "samtools" and r["argv"][0] == "sort"]
            assert len(sorts) == 1, (rule_name, sorts)
            argv = sorts[0]
            assert _arg_after(argv, "--reference") == "test/fixtures/references/genome.fa", argv
            assert ("-n" in argv) == name_sort, (rule_name, argv)
            assert (ws / out).stat().st_size > 0
            # mutation: removing --reference from samtools sort is caught
            mut = rcmd.replace(" " + ref, "", 1)
            assert mut != rcmd
            log = Path(tmp) / (rule_name.replace("::", "_") + "-mut.log")
            H.run_shell(mut, ws, _me(env, {"STUB_ARGS_LOG": str(log)}), expect_rc=0)
            sorts = [r["argv"] for r in _args_records(log)
                     if r["tool"] == "samtools" and r["argv"][0] == "sort"]
            assert sorts and "--reference" not in sorts[0], (rule_name, sorts)


# ---------------------------------------------------------------------------
# P1-2 real engine DAG: default -> zero-peak -> control-drop stale reruns
# ---------------------------------------------------------------------------

@test
def real_engine_default_zero_peak_control_drop_and_stale_rerun():
    targets = (
        "report::multiqc",
        "report::igv",
        "tracks::deeptools_plotheatmap_S1_REP1",
    )
    with tempfile.TemporaryDirectory(prefix="chip-real-dag-") as tmp:
        ws, env, proc = H.run_real_engine(tmp, targets=targets)
        assert proc.returncode == 0
        rel = lambda p: ws / p
        # default full graph: fixtures >= 10000 retained reads; both IPs pass
        assert _read(rel("results/trimgalore/qc/S1_REP1.Lb.retained.txt")).strip() == "10560"
        assert _read(rel("results/trimgalore/qc/C1_REP1.Lb.retained.txt")).strip() == "10418"
        for pair in ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"):
            assert _read(rel("results/trimgalore/qc/%s.status.txt" % pair)).strip() == "1", pair
        for ip in ("S1_REP1", "S1_REP2"):
            assert _read(rel("results/trimgalore/qc/%s.peak_status.txt" % ip)).strip() == "1"
            assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP.txt" % ip)) == "%s\t1\n" % ip
            assert rel("results/bwa/merged_library/macs3/broad_peak/%s_peaks.annotatePeaks.txt" % ip).stat().st_size > 0
            assert rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.peak_count_mqc.tsv" % ip).stat().st_size > 0
            assert rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP_mqc.tsv" % ip).stat().st_size > 0
            assert rel("results/bwa/merged_library/deepTools/plotFingerprint/%s.mLb.clN.plotFingerprint.pdf" % ip).stat().st_size > 0
        # numeric consensus quantification, khmer parse, layout paths
        fc_rel = "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.featureCounts.txt"
        fc_text = _read(rel(fc_rel))
        assert "S1_REP1.mLb.clN.sorted.bam\tS1_REP2.mLb.clN.sorted.bam" in fc_text, fc_text
        assert "\t14\t14\n" in fc_text, fc_text
        assert rel("results/khmer/kmers.txt").read_text().strip() == "20000"
        assert "number of unique k-mers: \t20000" in _read(rel("results/khmer/report.txt"))
        assert rel("results/bwa/merged_library/picard_metrics/pdf/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.quality_distribution.pdf").stat().st_size > 0
        assert not rel("results/bwa/merged_library/picard_metrics/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.quality_distribution.pdf").exists()
        assert rel("results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.computeMatrix.mat.gz").stat().st_size > 0
        assert not rel("results/bwa/merged_library/deepTools/computeMatrix").exists()
        assert rel("results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.plotProfile.pdf").stat().st_size > 0
        assert rel("results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.plotHeatmap.pdf").stat().st_size > 0
        assert rel("results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.plotHeatmap.mat.tab").stat().st_size > 0
        assert not rel("results/bwa/merged_library/deepTools/plotProfile/S1_REP1.mLb.clN.plotHeatmap.matrix.tab").exists()
        igv = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak",
            "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed",
        ]
        assert [ln.split("\t")[0] for ln in igv.splitlines()] == expected_igv, igv
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 7)

        # Rerun 1 on the SAME workspace: S1_REP1 has a zero-peak MACS3 call.
        # Stale annotation/MultiQC peak files from the default run must vanish,
        # FRiP becomes 0, BAM channels stay, IGV/consensus drop the peak.
        ws2, env2, proc2 = H.run_real_engine(
            tmp, targets=targets, ws=ws,
            env_extra={"STUB_MACS3_EMPTY_S1_REP1": "1"})
        assert ws2 == ws and proc2.returncode == 0
        assert _read(rel("results/trimgalore/qc/S1_REP1.status.txt")).strip() == "1"
        assert _read(rel("results/trimgalore/qc/S1_REP1.peak_status.txt")).strip() == "1"
        assert rel("results/trimgalore/qc/S1_REP1.peak_cleanup_broad.txt").stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak").stat().st_size == 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak").stat().st_size > 0
        assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt")) == "S1_REP1\t0\n"
        assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.FRiP.txt")) == "S1_REP2\t1\n"
        for stale in (
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP_mqc.tsv",
        ):
            assert not rel(stale).exists(), ("stale zero-peak output survived", stale)
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.annotatePeaks.txt").stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.peak_count_mqc.tsv").stat().st_size > 0
        # upstream BAM-based QC stays for a zero-peak IP
        assert rel("results/bwa/merged_library/deepTools/plotFingerprint/S1_REP1.mLb.clN.plotFingerprint.pdf").stat().st_size > 0
        assert rel("results/bwa/merged_library/deepTools/plotFingerprint/S1_REP2.mLb.clN.plotFingerprint.pdf").stat().st_size > 0
        # featureCounts keeps both IP BAMs even though S1_REP1 had no peaks
        fc_text = _read(rel(fc_rel))
        assert "S1_REP1.mLb.clN.sorted.bam\tS1_REP2.mLb.clN.sorted.bam" in fc_text, fc_text
        assert "\t14\t14\n" in fc_text, fc_text
        assert rel("results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed").stat().st_size > 0
        igv = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak",
            "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed",
        ]
        assert [ln.split("\t")[0] for ln in igv.splitlines()] == expected_igv_zero, igv
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 6)

        # Rerun 2 on the SAME workspace: C1_REP1 (the control for S1_REP1) is
        # dropped by the min_trimmed_reads filter. S1_REP1 becomes a
        # control-drop sample: peak-side outputs are cleaned, the IP BAM channel
        # remains, featureCounts drops S1_REP1, and IGV drops C1_REP1 bigWig.
        ws3, env3, proc3 = H.run_real_engine(
            tmp, targets=targets, ws=ws,
            env_extra={"STUB_TRIM_FILTERED_C1_REP1_LB": "10000"})
        assert ws3 == ws and proc3.returncode == 0
        assert _read(rel("results/trimgalore/qc/S1_REP1.status.txt")).strip() == "1"
        assert _read(rel("results/trimgalore/qc/C1_REP1.status.txt")).strip() == "0"
        assert _read(rel("results/trimgalore/qc/S1_REP1.peak_status.txt")).strip() == "0"
        assert _read(rel("results/trimgalore/qc/S1_REP2.peak_status.txt")).strip() == "1"
        assert rel("results/trimgalore/qc/S1_REP1.peak_cleanup_broad.txt").stat().st_size > 0
        assert rel("results/trimgalore/qc/C1_REP1.pair_cleanup.txt").stat().st_size > 0
        # control-drop peak-side cleanup removes stale zero-peak files too
        for gone in (
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.broadPeak",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.xls",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP.txt",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP_mqc.tsv",
            "results/bwa/merged_library/deepTools/plotFingerprint/S1_REP1.mLb.clN.plotFingerprint.pdf",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
        ):
            assert not rel(gone).exists(), ("control-drop stale output survived", gone)
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak").stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.FRiP.txt").read_text() == "S1_REP2\t1\n"
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.annotatePeaks.txt").stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.peak_count_mqc.tsv").stat().st_size > 0
        assert rel("results/bwa/merged_library/deepTools/plotFingerprint/S1_REP2.mLb.clN.plotFingerprint.pdf").stat().st_size > 0
        # surviving IP BAM channel for S1_REP1 remains; control C1_REP1 pair outputs removed
        assert rel("results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam").stat().st_size > 0
        assert not rel("results/bwa/merged_library/C1_REP1.mLb.clN.sorted.bam").exists()
        fc_text = _read(rel(fc_rel))
        header = fc_text.splitlines()[1]
        assert "S1_REP1.mLb.clN.sorted.bam" not in header, header
        assert "S1_REP2.mLb.clN.sorted.bam" in header, header
        assert "\t14\n" in fc_text, fc_text
        assert rel("results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed").stat().st_size > 0
        igv = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv_ctrl = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.broadPeak",
            "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed",
        ]
        assert [ln.split("\t")[0] for ln in igv.splitlines()] == expected_igv_ctrl, igv
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 5)


@test
def real_engine_multilibrary_trim_drop_gate():
    """Engine-level library drop: Lb2 fails min_trimmed_reads=1 while Lb
    passes. The explicit BWA aligner targets run Lb and skip Lb2 (no BWA
    invocation / output for Lb2, proven through the stub args log before any
    merge/pair_cleanup cleanup could mask it), and mergesamfiles only merges
    the passing library."""
    with tempfile.TemporaryDirectory(prefix="chip-real-multilib-") as tmp:
        ws = H.prepare_real_engine_workspace(tmp)
        raw = ws / "test/fixtures/raw"
        # library_ids=Lb,Lb2 expands trimgalore/trim_filter for every default
        # pair, so provide complete per-library raw pairs for all of them.
        for pair in H.DEFAULT_PAIRS:
            for lib in ("Lb", "Lb2"):
                if pair == "S1_REP1":
                    names = ["%s_r%d" % (lib, i) for i in range(4)]
                else:
                    names = ["%s_%s_r%d" % (pair, lib, i) for i in range(4)]
                H.write_fastq_gz(raw / ("%s.%s_R1.fastq.gz" % (pair, lib)), names)
                H.write_fastq_gz(raw / ("%s.%s_R2.fastq.gz" % (pair, lib)), names)
        args = ["--arg", "library_ids=Lb,Lb2", "--arg", "min_trimmed_reads=1"]
        log1 = Path(tmp) / "aligner-args.log"
        drop_env = {
            "STUB_TRIM_FILTERED_S1_REP1_LB2": "10000",
            "STUB_ARGS_LOG": str(log1),
        }
        # Explicit aligner targets + trim_filter: run BEFORE pair_cleanup, so
        # no cleanup can hide a mistaken Lb2 alignment.
        ws2, env, proc = H.run_real_engine(
            tmp, ws=ws, extra_args=args, env_extra=drop_env,
            targets=("align::bwa_mem_library_Lb_S1_REP1",
                     "align::bwa_mem_library_Lb2_S1_REP1",
                     "qc::trim_filter_S1_REP1"))
        assert ws2 == ws and proc.returncode == 0
        assert _read(ws / "results/trimgalore/qc/S1_REP1.Lb.retained.txt").strip() == "4"
        assert _read(ws / "results/trimgalore/qc/S1_REP1.Lb2.retained.txt").strip() == "0"
        assert _read(ws / "results/trimgalore/qc/S1_REP1.status.txt").strip() == "1"
        assert _read(ws / "results/trimgalore/qc/S1_REP1.passing_libraries.txt") == "Lb\n"
        assert (ws / "results/bwa/library/S1_REP1.Lb.bam").stat().st_size > 0
        assert not (ws / "results/bwa/library/S1_REP1.Lb2.bam").exists()
        recs = _args_records(log1)
        bwa = [" ".join(r["argv"]) for r in recs if r["tool"] == "bwa"]
        assert bwa, ("no BWA invocation logged", [r["tool"] for r in recs])
        assert any("S1_REP1.Lb" in s and "S1_REP1.Lb2" not in s for s in bwa), bwa
        assert not any("S1_REP1.Lb2" in s for s in bwa), ("BWA ran for dropped Lb2", bwa)
        assert any(r["tool"] == "trim_galore" and "S1_REP1.Lb2" in " ".join(r["argv"])
                   for r in recs), "trim_galore did not run for Lb2"

        # Second run on the SAME workspace: merge + pair_cleanup. Merge must
        # only see the passing library, and BWA must still not run for Lb2.
        log2 = Path(tmp) / "merge-args.log"
        ws3, env3, proc3 = H.run_real_engine(
            tmp, ws=ws, extra_args=args,
            env_extra={
                "STUB_TRIM_FILTERED_S1_REP1_LB2": "10000",
                "STUB_ARGS_LOG": str(log2),
            },
            targets=("align::mergesamfiles_S1_REP1", "qc::pair_cleanup_S1_REP1"))
        assert ws3 == ws and proc3.returncode == 0
        assert (ws / "results/bwa/library/S1_REP1.Lb.bam").stat().st_size > 0
        assert not (ws / "results/bwa/library/S1_REP1.Lb2.bam").exists()
        recs2 = _args_records(log2)
        bwa2 = [" ".join(r["argv"]) for r in recs2 if r["tool"] == "bwa"]
        assert any("S1_REP1.Lb" in s and "S1_REP1.Lb2" not in s for s in bwa2), bwa2
        assert not any("S1_REP1.Lb2" in s for s in bwa2), ("BWA ran for dropped Lb2", bwa2)
        merged = _read(ws / "results/bwa/merged_library/S1_REP1.mLb.sorted.bam")
        reads = [ln for ln in merged.splitlines() if ln.startswith("READ\t")]
        assert len(reads) == 4, len(reads)
        assert all("Lb_r" in ln for ln in reads), reads
        assert "Lb2_r" not in merged


@test
def real_engine_aligner_retained_gates_and_mutations():
    """Explicit real-engine gate tests for all four aligner rules
    (bwa_mem, star_align, bowtie2_align, chromap_align): retained >=
    min_trimmed_reads runs the aligner and emits its BAM/logs; retained below
    the threshold skips the aligner entirely (no BAM, no STAR/Bowtie2 logs, no
    aligner tool invocation in STUB_ARGS_LOG); mutating the retained gate in
    the shadow workflow makes the dropped aligner run and emit outputs/logs."""
    bam_rel = "results/bwa/library/S1_REP1.Lb.bam"
    star_logs = (
        "results/bwa/library/log/S1_REP1.Lb.Log.final.out",
        "results/bwa/library/log/S1_REP1.Lb.Log.out",
        "results/bwa/library/log/S1_REP1.Lb.Log.progress.out",
        "results/bwa/library/log/S1_REP1.Lb.SJ.out.tab",
    )
    bowtie_log = "results/bwa/library/log/S1_REP1.Lb.bowtie2.log"
    all_logs = star_logs + (bowtie_log,)

    def prep(root, aligner):
        ws = H.prepare_real_engine_workspace(root)
        raw = ws / "test/fixtures/raw"
        H.write_fastq_gz(raw / "S1_REP1_R1.fastq.gz", ["r%d" % i for i in range(4)])
        H.write_fastq_gz(raw / "S1_REP1_R2.fastq.gz", ["r%d" % i for i in range(4)])
        extra = ["--arg", "aligner=" + aligner, "--arg", "min_trimmed_reads=1"]
        refs = ws / "test/fixtures/references"
        if aligner == "star":
            idx = refs / "star_index"
            idx.mkdir(parents=True, exist_ok=True)
            extra += ["--arg", "star_index=" + str(idx)]
        elif aligner == "bowtie2":
            idx = refs / "bowtie2_index"
            idx.mkdir(parents=True, exist_ok=True)
            (idx / "genome.rev.1.bt2").write_text("idx\n", encoding="utf-8")
            extra += ["--arg", "bowtie2_index=" + str(idx)]
        elif aligner == "chromap":
            idx = refs / "chromap.index"
            idx.write_text("idx\n", encoding="utf-8")
            extra += ["--arg", "chromap_index=" + str(idx)]
        return ws, extra

    aligners = (
        ("bwa", "align::bwa_mem_library_Lb_S1_REP1", "bwa", ()),
        ("star", "align::star_align_library_Lb_S1_REP1", "STAR", star_logs),
        ("bowtie2", "align::bowtie2_align_library_Lb_S1_REP1", "bowtie2", (bowtie_log,)),
        ("chromap", "align::chromap_align_library_Lb_S1_REP1", "chromap", ()),
    )
    with tempfile.TemporaryDirectory(prefix="chip-align-gates-") as tmp:
        for aligner, rule, tool, logs in aligners:
            # Passing threshold: explicit aligner target runs and produces the
            # aligner-specific outputs/logs and tool invocation.
            root_pass = Path(tmp) / ("pass-" + aligner)
            ws, extra = prep(root_pass, aligner)
            log_pass = root_pass / "pass-args.log"
            H.run_real_engine(
                root_pass, ws=ws, targets=(rule,), extra_args=extra,
                env_extra={"STUB_ARGS_LOG": str(log_pass)})
            assert (ws / bam_rel).stat().st_size > 0, aligner
            for rel in logs:
                assert (ws / rel).stat().st_size > 0, (aligner, rel)
            recs = _args_records(log_pass)
            assert any(r["tool"] == tool for r in recs), (
                aligner, [r["tool"] for r in recs])

            # Dropping threshold: fresh workspace, retained 0 < 1. The aligner
            # must skip: no BAM, no STAR/Bowtie2 logs, no tool invocation
            # (trim_galore still runs).
            root_drop = Path(tmp) / ("drop-" + aligner)
            ws_drop, extra_drop = prep(root_drop, aligner)
            log_drop = root_drop / "drop-args.log"
            drop_env = {
                "STUB_TRIM_FILTERED_S1_REP1_LB": "4",
                "STUB_ARGS_LOG": str(log_drop),
            }
            H.run_real_engine(
                root_drop, ws=ws_drop, targets=(rule,), extra_args=extra_drop,
                env_extra=drop_env)
            assert _read(ws_drop / "results/trimgalore/qc/S1_REP1.Lb.retained.txt").strip() == "0"
            assert not (ws_drop / bam_rel).exists(), (aligner, "BAM exists despite failed gate")
            for rel in all_logs:
                assert not (ws_drop / rel).exists(), (aligner, "log exists despite failed gate", rel)
            recs_drop = _args_records(log_drop)
            assert recs_drop and all(r["tool"] == "trim_galore" for r in recs_drop), (
                aligner, [r["tool"] for r in recs_drop])
            assert not any(r["tool"] == tool for r in recs_drop), (
                aligner, "aligner tool invoked despite failed retained gate", recs_drop)

            # Mutation: remove the retained-read threshold from this aligner's
            # when gate (>= config.min_trimmed_reads -> >= 0). The same dropped
            # workspace must now run the aligner and emit BAM/log/tool args.
            mod = ws_drop / "modules" / "alignment.oxoflow"
            text = mod.read_text(encoding="utf-8")
            old_when = (
                "config.aligner == '%s' && (config.skip_trimming || "
                "regex_extract('results/trimgalore/qc/{pair_id}.{library}.retained.txt', "
                "'^([0-9]+)$') >= config.min_trimmed_reads)" % aligner)
            assert old_when in text, aligner
            mod.write_text(text.replace(
                old_when, old_when.replace(" >= config.min_trimmed_reads", " >= 0"), 1
            ), encoding="utf-8")
            log_mut = root_drop / "mut-args.log"
            H.run_real_engine(
                root_drop, ws=ws_drop, targets=(rule,), extra_args=extra_drop,
                env_extra={
                    "STUB_TRIM_FILTERED_S1_REP1_LB": "4",
                    "STUB_ARGS_LOG": str(log_mut),
                })
            assert (ws_drop / bam_rel).stat().st_size > 0, (
                aligner, "gate mutation did not run the aligner")
            for rel in logs:
                assert (ws_drop / rel).stat().st_size > 0, (
                    aligner, "gate mutation did not emit log", rel)
            recs_mut = _args_records(log_mut)
            assert any(r["tool"] == tool for r in recs_mut), (
                aligner, "gate mutation did not invoke aligner", [r["tool"] for r in recs_mut])


@test
def all_zero_aggregate_gate_shells_truth_tables_failclosed_and_mutations():
    """Direct executed shell tests for peak_aggregate_gate (broad) and
    peak_aggregate_gate_narrow: marker 0 + stale consensus/plot/annotation
    cleanup when no eligible non-empty peaks remain (IGV session/files and
    genome.fa are preserved because IGV still runs upstream-parity with empty
    peak/consensus lists), marker 1 when one remains, peak_status filtering
    (status 0 ignored; invalid status and missing eligible peak fail closed),
    skip_trimming branch, and mutations for eligibility and cleanup."""

    def check_mode(plan, gate_name, mode, tmpdir):
        ws, bin_dir, env = _setup(tmpdir)
        rule = H.run_rule(plan, gate_name)
        cmd = rule["command"]
        suffix = "_peaks.broadPeak" if mode == "broad" else "_peaks.narrowPeak"
        peaks = [p for p in rule["inputs_expanded"] if p.endswith(suffix)]
        assert len(peaks) == 2, (mode, peaks)
        base = "results/bwa/merged_library/macs3/%s_peak" % mode
        qc = ws / "results/trimgalore/qc"
        marker = qc / ("peak_aggregate_%s_status.txt" % mode)
        stale = [
            ws / base / "consensus/H3K4me3/H3K4me3.consensus_peaks.bed",
            ws / base / "qc/macs3_peak.summary.txt",
            ws / base / "qc/macs3_peak.plots.pdf",
            ws / base / "qc/macs3_annotatePeaks.summary.txt",
            ws / base / "qc/macs3_annotatePeaks.plots.pdf",
            ws / base / "qc/macs3_annotatePeaks.summary_mqc.tsv",
        ]
        preserved = [
            ws / "results/igv" / ("%s_peak" % mode) / "igv_session.xml",
            ws / "results/igv" / ("%s_peak" % mode) / "igv_files_orig.txt",
            ws / "results/genome/genome.fa",
        ]
        s0 = Path(peaks[0]).name[:-len(suffix)]
        s1 = Path(peaks[1]).name[:-len(suffix)]
        for p in stale + preserved:
            _write(p, "STALE\n")
        for p in peaks:
            _write(ws / p, "")
        _write(qc / (s0 + ".peak_status.txt"), "1\n")
        _write(qc / (s1 + ".peak_status.txt"), "1\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "0", (mode, marker.read_text())
        for p in stale:
            assert not p.exists(), (mode, "stale aggregate output survived", str(p))
        for p in preserved:
            assert p.exists() and p.read_text(encoding="utf-8") == "STALE\n", (
                mode, "aggregate gate must preserve IGV/genome for upstream-parity all-zero IGV", str(p))

        # One eligible non-empty peak keeps status 1 and does not clean outputs.
        _write(ws / peaks[0], "chr1\t1\t10\t0\t.\n")
        _write(ws / peaks[1], "chr1\t1\t10\t0\t.\n")
        _write(qc / (s0 + ".peak_status.txt"), "1\n")
        _write(qc / (s1 + ".peak_status.txt"), "0\n")
        sentinel = ws / base / "consensus/H3K4me3/sentinel.txt"
        _write(sentinel, "KEEP\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "1"
        assert sentinel.exists(), (mode, "gate cleaned outputs while eligible peaks remain")

        # peak_status=0 is ignored even with a non-empty peak; the remaining
        # eligible sample is empty, so status is 0 and cleanup runs.
        _write(ws / peaks[0], "chr1\t1\t10\t0\t.\n")
        _write(ws / peaks[1], "")
        _write(qc / (s0 + ".peak_status.txt"), "0\n")
        _write(qc / (s1 + ".peak_status.txt"), "1\n")
        H.run_shell(cmd, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "0"
        assert not sentinel.exists(), (mode, "status-0 peak counted as eligible")

        # Invalid peak status fails closed and clears a stale marker.
        _write(ws / peaks[0], "chr1\t1\t10\t0\t.\n")
        _write(qc / (s0 + ".peak_status.txt"), "2\n")
        _write(marker, "STALE\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "invalid peak status" in proc.stderr, (
            mode, proc.returncode, proc.stderr)
        assert not marker.exists(), (mode, "stale marker survived invalid peak status")

        # Missing eligible peak file fails closed and clears a stale marker.
        _write(qc / (s0 + ".peak_status.txt"), "1\n")
        (ws / peaks[0]).unlink()
        _write(marker, "STALE\n")
        proc = H.run_shell(cmd, ws, env)
        assert proc.returncode != 0 and "missing eligible peak file" in proc.stderr, (
            mode, proc.returncode, proc.stderr)
        assert not marker.exists(), (mode, "stale marker survived missing eligible peak")

        # skip_trimming branch: peak_status markers are not consulted.
        _write(ws / peaks[0], "")
        skip_cmd = cmd.replace(
            'if [ "false" != "true" ]; then', 'if [ "true" != "true" ]; then', 1)
        assert skip_cmd != cmd
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "0"
        _write(ws / peaks[1], "chr1\t1\t10\t0\t.\n")
        H.run_shell(skip_cmd, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "1"

        # Mutation: making every peak eligible turns all-empty peaks into 1.
        for p in peaks:
            _write(ws / p, "")
        mut_elig = cmd.replace('[ -s "$p" ] && ELIGIBLE=1', 'ELIGIBLE=1', 1)
        assert mut_elig != cmd
        H.run_shell(mut_elig, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "1", (
            mode, "eligibility mutation was not detected")

        # Mutation: removing the consensus cleanup line leaves stale outputs
        # when status is 0.
        _write(ws / base / "consensus/H3K4me3/sentinel.txt", "STALE\n")
        cleanup_line = "rm -rf %s/consensus" % base
        assert cleanup_line in cmd, (mode, cleanup_line)
        mut_clean = cmd.replace(
            cleanup_line, "true # mutation: skipped consensus cleanup", 1)
        assert mut_clean != cmd
        H.run_shell(mut_clean, ws, env, expect_rc=0)
        assert marker.read_text(encoding="utf-8").strip() == "0"
        assert (ws / base / "consensus/H3K4me3/sentinel.txt").exists(), (
            mode, "cleanup mutation was not detected")

    with tempfile.TemporaryDirectory(prefix="chip-gate-shell-") as tmp:
        plan, _ = H.plan_dry_run([])
        check_mode(plan, "peaks::peak_aggregate_gate", "broad", Path(tmp) / "broad")
        plan_n, _ = H.plan_dry_run(["--arg", "narrow_peak=true"])
        check_mode(plan_n, "peaks::peak_aggregate_gate_narrow", "narrow", Path(tmp) / "narrow")


@test
def multi_antibody_gate_shells_per_antibody_cleanup_and_mutations():
    """Direct shell tests for peak_consensus_gate_multi*: per-antibody marker
    and stale consensus cleanup (only the zero-peak antibody directory), broad
    and narrow modes, status filtering, skip_trimming, and eligibility/cleanup
    mutations."""
    with tempfile.TemporaryDirectory(prefix="chip-multi-gate-shell-") as tmp:
        plan, _ = H.plan_dry_run(["--profile", "multi_antibody"])
        broad_rules = {k: 1 for k in H.rule_map(plan) if "peak_consensus_gate_multi_" in k}
        r4 = next(k for k in broad_rules if k.endswith("H3K4me3"))
        r27 = next(k for k in broad_rules if k.endswith("H3K27ac"))
        cmd4 = H.run_rule(plan, r4)["command"]
        cmd27 = H.run_rule(plan, r27)["command"]
        ws, bin_dir, env = _setup(Path(tmp) / "broad")
        base = ws / "results/bwa/merged_library/macs3/broad_peak"
        qc = ws / "results/trimgalore/qc"
        for s in ("S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"):
            _write(qc / (s + ".peak_status.txt"), "1\n")
        for s in ("S1_REP1", "S1_REP2"):
            _write(base / (s + "_peaks.broadPeak"), "")
        for s in ("S2_REP1", "S2_REP2"):
            _write(base / (s + "_peaks.broadPeak"), "chr1\t1\t10\t0\t.\n")
        sent4 = base / "consensus/H3K4me3/H3K4me3.consensus_peaks.bed"
        sent27 = base / "consensus/H3K27ac/H3K27ac.consensus_peaks.bed"
        _write(sent4, "STALE\n")
        _write(sent27, "KEEP\n")
        m4 = qc / "peak_consensus_broad_H3K4me3.txt"
        m27 = qc / "peak_consensus_broad_H3K27ac.txt"
        H.run_shell(cmd4, ws, env, expect_rc=0)
        assert m4.read_text(encoding="utf-8").strip() == "0"
        assert not sent4.exists(), "zero-peak antibody consensus was not cleaned"
        assert sent27.exists(), "non-zero antibody consensus was removed"
        H.run_shell(cmd27, ws, env, expect_rc=0)
        assert m27.read_text(encoding="utf-8").strip() == "1"
        assert sent27.exists(), "non-zero antibody consensus was cleaned"

        # peak_status=0 ignores non-empty peaks; all-zero antibody cleans.
        _write(qc / "S1_REP1.peak_status.txt", "0\n")
        _write(qc / "S1_REP2.peak_status.txt", "0\n")
        _write(base / "S1_REP1_peaks.broadPeak", "chr1\t1\t10\t0\t.\n")
        _write(sent4, "STALE\n")
        H.run_shell(cmd4, ws, env, expect_rc=0)
        assert m4.read_text(encoding="utf-8").strip() == "0"
        assert not sent4.exists()

        # Invalid peak status fails closed and clears stale marker.
        _write(qc / "S1_REP1.peak_status.txt", "bad\n")
        _write(m4, "STALE\n")
        proc = H.run_shell(cmd4, ws, env)
        assert proc.returncode != 0 and "invalid peak status" in proc.stderr, proc.stderr
        assert not m4.exists()

        # skip_trimming branch: ignore invalid peak_status markers.
        _write(base / "S1_REP1_peaks.broadPeak", "")
        _write(base / "S1_REP2_peaks.broadPeak", "")
        skip_cmd4 = cmd4.replace(
            'if [ "false" != "true" ]; then', 'if [ "true" != "true" ]; then', 1)
        assert skip_cmd4 != cmd4
        H.run_shell(skip_cmd4, ws, env, expect_rc=0)
        assert m4.read_text(encoding="utf-8").strip() == "0"

        # Mutation eligibility: all-empty peaks become status 1.
        _write(qc / "S1_REP1.peak_status.txt", "1\n")
        _write(qc / "S1_REP2.peak_status.txt", "1\n")
        _write(base / "S1_REP1_peaks.broadPeak", "")
        _write(base / "S1_REP2_peaks.broadPeak", "")
        mut_elig = cmd4.replace('[ -s "$p" ] && ELIGIBLE=1', 'ELIGIBLE=1', 1)
        assert mut_elig != cmd4
        H.run_shell(mut_elig, ws, env, expect_rc=0)
        assert m4.read_text(encoding="utf-8").strip() == "1"

        # Mutation cleanup: skip removing the antibody consensus dir.
        _write(sent4, "STALE\n")
        cleanup_line = 'rm -rf "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3"'
        assert cleanup_line in cmd4, cleanup_line
        mut_clean = cmd4.replace(
            cleanup_line, "true # mutation: skipped antibody cleanup", 1)
        assert mut_clean != cmd4
        H.run_shell(mut_clean, ws, env, expect_rc=0)
        assert m4.read_text(encoding="utf-8").strip() == "0"
        assert sent4.exists(), "multi antibody cleanup mutation was not detected"

        # Narrow multi-antibody gates.
        plan_n, _ = H.plan_dry_run([
            "--profile", "multi_antibody", "--arg", "narrow_peak=true"])
        narrow_rules = [k for k in H.rule_map(plan_n)
                        if "peak_consensus_gate_multi_narrow_" in k]
        r4n = next(k for k in narrow_rules if k.endswith("H3K4me3"))
        r27n = next(k for k in narrow_rules if k.endswith("H3K27ac"))
        cmd4n = H.run_rule(plan_n, r4n)["command"]
        cmd27n = H.run_rule(plan_n, r27n)["command"]
        ws_n, bin_dir_n, env_n = _setup(Path(tmp) / "narrow")
        base_n = ws_n / "results/bwa/merged_library/macs3/narrow_peak"
        qc_n = ws_n / "results/trimgalore/qc"
        for s in ("S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"):
            _write(qc_n / (s + ".peak_status.txt"), "1\n")
        for s in ("S1_REP1", "S1_REP2"):
            _write(base_n / (s + "_peaks.narrowPeak"), "")
        for s in ("S2_REP1", "S2_REP2"):
            _write(base_n / (s + "_peaks.narrowPeak"), "chr1\t1\t10\t0\t.\n")
        sent4n = base_n / "consensus/H3K4me3/H3K4me3.consensus_peaks.bed"
        sent27n = base_n / "consensus/H3K27ac/H3K27ac.consensus_peaks.bed"
        _write(sent4n, "STALE\n")
        _write(sent27n, "KEEP\n")
        m4n = qc_n / "peak_consensus_narrow_H3K4me3.txt"
        m27n = qc_n / "peak_consensus_narrow_H3K27ac.txt"
        H.run_shell(cmd4n, ws_n, env_n, expect_rc=0)
        assert m4n.read_text(encoding="utf-8").strip() == "0"
        assert not sent4n.exists(), "narrow zero-peak antibody consensus survived"
        assert sent27n.exists()
        H.run_shell(cmd27n, ws_n, env_n, expect_rc=0)
        assert m27n.read_text(encoding="utf-8").strip() == "1"
        assert sent27n.exists()
        _write(sent4n, "STALE\n")
        cleanup_line_n = 'rm -rf "results/bwa/merged_library/macs3/narrow_peak/consensus/H3K4me3"'
        assert cleanup_line_n in cmd4n, cleanup_line_n
        mut_clean_n = cmd4n.replace(
            cleanup_line_n, "true # mutation: skipped narrow antibody cleanup", 1)
        H.run_shell(mut_clean_n, ws_n, env_n, expect_rc=0)
        assert m4n.read_text(encoding="utf-8").strip() == "0"
        assert sent4n.exists(), "narrow multi antibody cleanup mutation was not detected"


@test
def real_engine_all_zero_broad_stale_cleanup_and_gate_mutation():
    """Real-engine default broad path: a normal run followed by an all-zero
    MACS3 rerun on the same workspace completes (rc 0) like upstream: the
    aggregate marker is 0, stale consensus/plot/annotation outputs are cleaned,
    IGV still runs with bigWigs and empty peak/consensus lists (publishing a
    valid bigWig-only session + genome.fa), MultiQC/workflow summary/BAMs/FRiP
    succeed. Mutating the consensus marker when gate from > 0 to >= 0 makes
    consensus run on all-zero peaks and fail closed, proving the gate is what
    prevents a divergent abort."""
    targets = (
        "report::multiqc",
        "report::igv",
        "tracks::deeptools_plotheatmap_S1_REP1",
        "report::multiqc_workflow_summary",
        "consensus::macs3_consensus",
        "peaks::plot_macs3_qc",
        "peaks::plot_homer_annotatepeaks",
    )
    with tempfile.TemporaryDirectory(prefix="chip-real-zero-broad-") as tmp:
        ws, env, proc = H.run_real_engine(tmp, targets=targets)
        assert proc.returncode == 0
        rel = lambda p: ws / p
        consensus_bed = rel(
            "results/bwa/merged_library/macs3/broad_peak/consensus/"
            "H3K4me3/H3K4me3.consensus_peaks.bed")
        assert consensus_bed.stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.summary.txt").exists()
        assert rel("results/igv/broad_peak/igv_session.xml").exists()
        assert rel("results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt").exists()

        ws2, env2, proc2 = H.run_real_engine(
            tmp, ws=ws, targets=targets, env_extra={"STUB_MACS3_EMPTY": "1"})
        assert ws2 == ws and proc2.returncode == 0
        marker = rel("results/trimgalore/qc/peak_aggregate_broad_status.txt")
        assert marker.read_text(encoding="utf-8") == "0\n", marker.read_text()
        assert not rel("results/bwa/merged_library/macs3/broad_peak/consensus").exists()
        assert not consensus_bed.exists()
        for gone in (
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.summary.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.plots.pdf",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.summary.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.plots.pdf",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.summary_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/broad_peak/S1_REP2_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.peak_count_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP2.FRiP_mqc.tsv",
        ):
            assert not rel(gone).exists(), ("stale all-zero output survived", gone)
        for keep in (
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
            "results/bwa/merged_library/S1_REP2.mLb.clN.sorted.bam",
            "results/bwa/merged_library/C1_REP1.mLb.clN.sorted.bam",
            "results/multiqc/broad_peak/multiqc_report.html",
            "results/multiqc/workflow_summary_mqc.yaml",
            "results/bwa/merged_library/deepTools/plotProfile/"
            "S1_REP1.mLb.clN.plotHeatmap.pdf",
            "results/igv/broad_peak/igv_session.xml",
            "results/igv/broad_peak/igv_files_orig.txt",
            "results/genome/genome.fa",
        ):
            assert rel(keep).stat().st_size > 0, ("remaining consumer failed", keep)
        # Upstream parity: IGV runs even when all peaks/consensus are empty,
        # listing only the surviving bigWigs plus the genome FASTA.
        igv_zero = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
        ]
        assert [ln.split("\t")[0] for ln in igv_zero.splitlines()] == expected_igv_zero, igv_zero
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 4)
        assert rel("results/genome/genome.fa").read_bytes() == rel(
            "test/fixtures/references/genome.fa").read_bytes()
        for ip in ("S1_REP1", "S1_REP2"):
            assert _read(rel("results/trimgalore/qc/%s.peak_status.txt" % ip)).strip() == "1"
            assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP.txt" % ip)) == "%s\t0\n" % ip

        # Mutation: remove the marker > 0 skip gate from the consensus frontend.
        cons = ws / "modules" / "consensus.oxoflow"
        text = cons.read_text(encoding="utf-8")
        old_when = (
            'when = "!config.multi_antibody && !config.narrow_peak && '
            '!config.skip_consensus_peaks && (config.multiple_groups || '
            "config.replicates_exist) && regex_extract('results/trimgalore/qc/"
            "peak_aggregate_broad_status.txt', '^([0-9]+)$') > 0\""
        )
        assert old_when in text
        cons.write_text(text.replace(
            old_when, old_when.replace(" > 0\"", " >= 0\""), 1), encoding="utf-8")
        try:
            H.run_real_engine(
                tmp, ws=ws, targets=targets,
                env_extra={"STUB_MACS3_EMPTY": "1"})
        except AssertionError as exc:
            msg = str(exc)
            assert "macs3_consensus" in msg or "consensus::" in msg, msg[-2500:]
        else:
            raise AssertionError(
                "all-zero consensus gate mutation did not fail the run")


@test
def real_engine_all_zero_narrow():
    """Real-engine narrow_peak all-zero run completes like upstream: narrow
    aggregate marker 0, narrow consensus/plot outputs absent, IGV still runs
    with bigWigs + genome and empty peak/consensus lists (valid bigWig-only
    session), MultiQC/BAMs/FRiP still succeed, and the broad chain stays
    inactive. Mutating the narrow consensus frontend marker gate makes the
    all-zero run fail closed."""
    targets = (
        "report::multiqc_narrow",
        "report::igv_narrow",
        "peaks::plot_macs3_qc_narrow",
        "peaks::plot_homer_annotatepeaks_narrow",
        "consensus::macs3_consensus_narrow",
    )
    with tempfile.TemporaryDirectory(prefix="chip-real-zero-narrow-") as tmp:
        ws, env, proc = H.run_real_engine(
            tmp, targets=targets,
            extra_args=["--arg", "narrow_peak=true"],
            env_extra={"STUB_MACS3_EMPTY": "1"})
        assert proc.returncode == 0
        rel = lambda p: ws / p
        marker = rel("results/trimgalore/qc/peak_aggregate_narrow_status.txt")
        assert marker.read_text(encoding="utf-8") == "0\n", marker.read_text()
        assert not rel("results/bwa/merged_library/macs3/narrow_peak/consensus").exists()
        for gone in (
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_peak.summary.txt",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_peak.plots.pdf",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary.txt",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.plots.pdf",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary_mqc.tsv",
        ):
            assert not rel(gone).exists(), ("narrow all-zero output survived", gone)
        for keep in (
            "results/multiqc/narrow_peak/multiqc_report.html",
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
            "results/igv/narrow_peak/igv_session.xml",
            "results/igv/narrow_peak/igv_files_orig.txt",
            "results/genome/genome.fa",
        ):
            assert rel(keep).stat().st_size > 0, ("narrow remaining consumer failed", keep)
        igv_zero = _read(rel("results/igv/narrow_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
        ]
        assert [ln.split("\t")[0] for ln in igv_zero.splitlines()] == expected_igv_zero, igv_zero
        H.assert_igv_resources_exist(rel("results/igv/narrow_peak/igv_session.xml"), 4)
        assert rel("results/genome/genome.fa").read_bytes() == rel(
            "test/fixtures/references/genome.fa").read_bytes()
        assert _read(rel("results/bwa/merged_library/macs3/narrow_peak/qc/S1_REP1.FRiP.txt")) == "S1_REP1\t0\n"
        assert not rel("results/bwa/merged_library/macs3/broad_peak/consensus").exists()

        # Mutation: remove the narrow marker > 0 skip gate; consensus runs on
        # all-zero peaks and fails closed.
        cons = ws / "modules" / "consensus.oxoflow"
        text = cons.read_text(encoding="utf-8")
        old_when = (
            'when = "!config.multi_antibody && config.narrow_peak && '
            '!config.skip_consensus_peaks && (config.multiple_groups || '
            "config.replicates_exist) && regex_extract('results/trimgalore/qc/"
            "peak_aggregate_narrow_status.txt', '^([0-9]+)$') > 0\""
        )
        assert old_when in text
        cons.write_text(text.replace(
            old_when, old_when.replace(" > 0\"", " >= 0\""), 1), encoding="utf-8")
        try:
            H.run_real_engine(
                tmp, ws=ws, targets=targets,
                extra_args=["--arg", "narrow_peak=true"],
                env_extra={"STUB_MACS3_EMPTY": "1"})
        except AssertionError as exc:
            msg = str(exc)
            assert "macs3_consensus_narrow" in msg or "consensus::" in msg, msg[-2500:]
        else:
            raise AssertionError(
                "narrow all-zero consensus gate mutation did not fail the run")


@test
def real_engine_all_zero_multi_partial_and_stale_rerun():
    """Real-engine multi-antibody mode: partial all-zero (one antibody has no
    non-empty peaks) keeps the surviving antibody's consensus/featureCounts/IGV
    while cleaning only the zero-peak antibody; a following all-zero rerun on
    the same workspace completes, cleans the remaining stale consensus/plot
    outputs, and IGV runs upstream-parity with bigWigs and empty peak/consensus
    lists (valid bigWig-only session + genome). Mutating the per-antibody
    consensus marker gate makes the all-zero frontend run and fail closed."""
    targets = (
        "report::multiqc_multi",
        "report::igv_multi",
        "peaks::plot_macs3_qc",
        "peaks::plot_homer_annotatepeaks",
        "consensus::macs3_consensus_multi_H3K4me3",
        "consensus::macs3_consensus_multi_H3K27ac",
    )
    extra_args = ["--profile", "multi_antibody"]
    with tempfile.TemporaryDirectory(prefix="chip-real-zero-multi-") as tmp:
        ws, env, proc = H.run_real_engine(
            tmp, targets=targets, extra_args=extra_args,
            env_extra={
                "STUB_MACS3_EMPTY_S1_REP1": "1",
                "STUB_MACS3_EMPTY_S1_REP2": "1",
            })
        assert proc.returncode == 0
        rel = lambda p: ws / p
        qc = rel("results/trimgalore/qc")
        assert _read(qc / "peak_aggregate_broad_status.txt").strip() == "1"
        assert _read(qc / "peak_consensus_broad_H3K4me3.txt").strip() == "0"
        assert _read(qc / "peak_consensus_broad_H3K27ac.txt").strip() == "1"
        assert not rel("results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3").exists()
        h27 = "results/bwa/merged_library/macs3/broad_peak/consensus/H3K27ac/"
        assert rel(h27 + "H3K27ac.consensus_peaks.bed").stat().st_size > 0
        assert rel(h27 + "H3K27ac.consensus_peaks.featureCounts.txt").stat().st_size > 0
        assert not rel(h27.replace("H3K27ac/", "H3K4me3/") + "H3K4me3.consensus_peaks.featureCounts.txt").exists()
        igv_files = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        assert "consensus/H3K27ac/H3K27ac.consensus_peaks.bed" in igv_files, igv_files
        assert "consensus/H3K4me3/H3K4me3.consensus_peaks.bed" not in igv_files, igv_files
        # 8 bigWigs + 2 surviving S2 peaks + H3K27ac consensus
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 11)
        assert rel("results/multiqc/broad_peak/multiqc_report.html").stat().st_size > 0
        # Plots use the surviving H3K27ac peaks during the partial run and are
        # stale-cleaned once all antibodies drop to zero.
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.summary.txt").stat().st_size > 0
        assert rel("results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.summary.txt").stat().st_size > 0

        # All-zero rerun on the same workspace: global + per-antibody markers
        # are 0; the surviving H3K27ac consensus is cleaned too, and MultiQC/
        # BAMs still succeed.
        ws2, env2, proc2 = H.run_real_engine(
            tmp, ws=ws, targets=targets, extra_args=extra_args,
            env_extra={"STUB_MACS3_EMPTY": "1"})
        assert ws2 == ws and proc2.returncode == 0
        for name in ("peak_aggregate_broad_status.txt",
                     "peak_consensus_broad_H3K4me3.txt",
                     "peak_consensus_broad_H3K27ac.txt"):
            assert _read(qc / name).strip() == "0", (name, _read(qc / name))
        assert not rel("results/bwa/merged_library/macs3/broad_peak/consensus").exists()
        for gone in (
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.summary.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.plots.pdf",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.summary.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/macs3_annotatePeaks.plots.pdf",
        ):
            assert not rel(gone).exists(), ("multi all-zero stale output survived", gone)
        for keep in (
            "results/multiqc/broad_peak/multiqc_report.html",
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
            "results/bwa/merged_library/S2_REP1.mLb.clN.sorted.bam",
            "results/igv/broad_peak/igv_session.xml",
            "results/igv/broad_peak/igv_files_orig.txt",
            "results/genome/genome.fa",
        ):
            assert rel(keep).stat().st_size > 0, ("multi remaining consumer failed", keep)
        igv_zero = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S2_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S2_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C2_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C2_REP2.mLb.clN.bigWig",
        ]
        assert [ln.split("\t")[0] for ln in igv_zero.splitlines()] == expected_igv_zero, igv_zero
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 8)
        assert rel("results/genome/genome.fa").read_bytes() == rel(
            "test/fixtures/references/genome.fa").read_bytes()

        # Mutation: remove per-antibody marker > 0 gate; consensus runs on
        # all-zero peaks and fails closed.
        cons = ws / "modules" / "consensus_multi.oxoflow"
        text = cons.read_text(encoding="utf-8")
        old_when = (
            'when = "config.multi_antibody && !config.narrow_peak && '
            '!config.skip_consensus_peaks && (config.multiple_groups || '
            "config.replicates_exist) && regex_extract('results/trimgalore/qc/"
            "peak_consensus_broad_{antibody}.txt', '^([0-9]+)$') > 0\""
        )
        assert old_when in text
        cons.write_text(text.replace(
            old_when, old_when.replace(" > 0\"", " >= 0\""), 1), encoding="utf-8")
        try:
            H.run_real_engine(
                tmp, ws=ws, targets=targets, extra_args=extra_args,
                env_extra={"STUB_MACS3_EMPTY": "1"})
        except AssertionError as exc:
            msg = str(exc)
            assert "macs3_consensus" in msg or "consensus::" in msg, msg[-2500:]
        else:
            raise AssertionError(
                "multi all-zero consensus gate mutation did not fail the run")


@test
def real_engine_skip_trimming_zero_peak_stale_rerun_and_mutations():
    """Real-engine skip_trimming=true path: a normal run followed by an
    all-zero MACS3 rerun on the same workspace completes (rc 0) without any
    peak_status markers (peak_input_gate is skipped). ip_cleanup still runs
    via the header asset, clears stale per-sample annotatePeaks/peak_count_mqc/
    FRiP_mqc outputs, FRiP becomes 0, consensus/plots are cleaned, and IGV
    publishes a valid bigWig-only session + genome. Mutating ip_cleanup's
    empty-peak cleanup branch off leaves stale outputs on the rerun."""
    targets = (
        "report::multiqc",
        "report::igv",
        "report::multiqc_workflow_summary",
        "peaks::plot_macs3_qc",
        "peaks::plot_homer_annotatepeaks",
        "consensus::macs3_consensus",
    )
    extra_args = ["--arg", "skip_trimming=true"]
    with tempfile.TemporaryDirectory(prefix="chip-real-skipzero-") as tmp:
        ws, env, proc = H.run_real_engine(
            tmp, targets=targets, extra_args=extra_args)
        assert proc.returncode == 0
        rel = lambda p: ws / p
        qc = rel("results/trimgalore/qc")
        assert not (qc / "S1_REP1.peak_status.txt").exists()
        assert not (qc / "S1_REP2.peak_status.txt").exists()
        assert _read(qc / "peak_aggregate_broad_status.txt").strip() == "1"
        for ip in ("S1_REP1", "S1_REP2"):
            assert rel("results/trimgalore/qc/%s.peak_cleanup_broad.txt" % ip).stat().st_size > 0
            ann = "results/bwa/merged_library/macs3/broad_peak/%s_peaks.annotatePeaks.txt" % ip
            pc = "results/bwa/merged_library/macs3/broad_peak/qc/%s.peak_count_mqc.tsv" % ip
            fp = "results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP_mqc.tsv" % ip
            for p in (ann, pc, fp):
                assert rel(p).stat().st_size > 0, ("skip_trimming initial output missing", p)
            assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP.txt" % ip)) == "%s\t1\n" % ip
        assert rel("results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks.bed").stat().st_size > 0
        assert rel("results/igv/broad_peak/igv_session.xml").stat().st_size > 0

        # All-zero rerun on the same workspace under skip_trimming=true.
        ws2, env2, proc2 = H.run_real_engine(
            tmp, ws=ws, targets=targets, extra_args=extra_args,
            env_extra={"STUB_MACS3_EMPTY": "1"})
        assert ws2 == ws and proc2.returncode == 0
        assert not (qc / "S1_REP1.peak_status.txt").exists()
        assert _read(qc / "peak_aggregate_broad_status.txt").strip() == "0"
        for ip in ("S1_REP1", "S1_REP2"):
            assert rel("results/trimgalore/qc/%s.peak_cleanup_broad.txt" % ip).stat().st_size > 0
            assert rel("results/bwa/merged_library/macs3/broad_peak/%s_peaks.broadPeak" % ip).stat().st_size == 0
            assert _read(rel("results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP.txt" % ip)) == "%s\t0\n" % ip
            for stale in (
                "results/bwa/merged_library/macs3/broad_peak/%s_peaks.annotatePeaks.txt" % ip,
                "results/bwa/merged_library/macs3/broad_peak/qc/%s.peak_count_mqc.tsv" % ip,
                "results/bwa/merged_library/macs3/broad_peak/qc/%s.FRiP_mqc.tsv" % ip,
            ):
                assert not rel(stale).exists(), (
                    "skip_trimming zero-peak rerun left stale output", stale)
        assert not rel("results/bwa/merged_library/macs3/broad_peak/consensus").exists()
        assert not rel("results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.summary.txt").exists()
        assert not rel("results/bwa/merged_library/macs3/broad_peak/qc/macs3_peak.plots.pdf").exists()
        for keep in (
            "results/igv/broad_peak/igv_session.xml",
            "results/igv/broad_peak/igv_files_orig.txt",
            "results/genome/genome.fa",
            "results/multiqc/broad_peak/multiqc_report.html",
        ):
            assert rel(keep).stat().st_size > 0, ("skip_trimming remaining consumer failed", keep)
        igv_zero = _read(rel("results/igv/broad_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/S1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/S1_REP2.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP1.mLb.clN.bigWig",
            "results/bwa/merged_library/bigwig/C1_REP2.mLb.clN.bigWig",
        ]
        assert [ln.split("\t")[0] for ln in igv_zero.splitlines()] == expected_igv_zero, igv_zero
        H.assert_igv_resources_exist(rel("results/igv/broad_peak/igv_session.xml"), 4)
        assert rel("results/genome/genome.fa").read_bytes() == rel(
            "test/fixtures/references/genome.fa").read_bytes()

        # Mutation: disable the empty-peak cleanup branch in ip_cleanup, reseed
        # stale zero-peak outputs, and rerun. The run stays rc 0 but the stale
        # annotation/MQC files survive, proving the cleanup branch is load-bearing.
        mod = ws / "modules" / "peaks.oxoflow"
        text = mod.read_text(encoding="utf-8")
        old_branch = (
            'if [ ! -s "$peak" ]; then\n'
            '        rm -f "results/bwa/merged_library/macs3/broad_peak/{pair_id}_peaks.annotatePeaks.txt"')
        assert text.count(old_branch) == 1
        mod.write_text(text.replace(
            old_branch, old_branch.replace('if [ ! -s "$peak" ]; then', "if false; then", 1), 1),
            encoding="utf-8")
        reseeded = (
            "results/bwa/merged_library/macs3/broad_peak/S1_REP1_peaks.annotatePeaks.txt",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.peak_count_mqc.tsv",
            "results/bwa/merged_library/macs3/broad_peak/qc/S1_REP1.FRiP_mqc.tsv",
        )
        for stale in reseeded:
            _write(rel(stale), "STALE\n")
        ws3, env3, proc3 = H.run_real_engine(
            tmp, ws=ws, targets=targets, extra_args=extra_args,
            env_extra={"STUB_MACS3_EMPTY": "1"})
        assert ws3 == ws and proc3.returncode == 0
        for stale in reseeded:
            assert rel(stale).exists() and _read(rel(stale)) == "STALE\n", (
                "skip_trimming cleanup mutation was not detected", stale)


@test
def real_engine_all_dropped_genome_only_broad_narrow_multi_and_mutations():
    """Real-engine all-libraries-dropped runs (every pair fails
    min_trimmed_reads): trim_filter writes status 0, peak_input_gate writes
    peak_status 0, aggregate/consensus gates write 0, and no bigWigs are
    produced. Upstream parity: IGV still runs with empty bigWig/peak/consensus
    lists and publishes a valid genome-only igv_session.xml (empty Resources
    and Panel tracks) plus genome.fa; the run completes rc 0. Covers broad,
    narrow, multi-antibody and narrow+multi-antibody modes; restoring the old
    non-empty igv_files_orig.txt guard makes each run fail closed."""
    fixture_genome = (H.ROOT / "test/fixtures/references/genome.fa").read_bytes()
    drop_env = {"STUB_TRIM_FILTERED_%s_LB" % pair: "10000" for pair in H.DEFAULT_PAIRS}
    cases = (
        {
            "name": "broad",
            "extra_args": [],
            "targets": ("report::multiqc", "report::igv"),
            "igv_rule": "report::igv",
            "subdir": "broad_peak",
            "module": "modules/report.oxoflow",
            "multiqc": "results/multiqc/broad_peak/multiqc_report.html",
            "pairs": tuple(H.DEFAULT_PAIRS[:4]),
            "ips": tuple(H.DEFAULT_IPS[:2]),
            "markers": ("results/trimgalore/qc/peak_aggregate_broad_status.txt",),
            "guard_echo": "[chipseq] igv produced an empty file list",
        },
        {
            "name": "narrow",
            "extra_args": ["--arg", "narrow_peak=true"],
            "targets": ("report::multiqc_narrow", "report::igv_narrow"),
            "igv_rule": "report::igv_narrow",
            "subdir": "narrow_peak",
            "module": "modules/report.oxoflow",
            "multiqc": "results/multiqc/narrow_peak/multiqc_report.html",
            "pairs": tuple(H.DEFAULT_PAIRS[:4]),
            "ips": tuple(H.DEFAULT_IPS[:2]),
            "markers": ("results/trimgalore/qc/peak_aggregate_narrow_status.txt",),
            "guard_echo": "[chipseq] igv produced an empty file list",
        },
        {
            "name": "multi",
            "extra_args": ["--profile", "multi_antibody"],
            "targets": ("report::multiqc_multi", "report::igv_multi"),
            "igv_rule": "report::igv_multi",
            "subdir": "broad_peak",
            "module": "modules/report_multi.oxoflow",
            "multiqc": "results/multiqc/broad_peak/multiqc_report.html",
            "pairs": tuple(H.DEFAULT_PAIRS),
            "ips": tuple(H.DEFAULT_IPS),
            "markers": (
                "results/trimgalore/qc/peak_aggregate_broad_status.txt",
                "results/trimgalore/qc/peak_consensus_broad_H3K4me3.txt",
                "results/trimgalore/qc/peak_consensus_broad_H3K27ac.txt",
            ),
            "guard_echo": "[chipseq] igv_multi produced an empty file list",
        },
        {
            "name": "narrow_multi",
            "extra_args": ["--profile", "multi_antibody", "--arg", "narrow_peak=true"],
            "targets": ("report::multiqc_narrow_multi", "report::igv_narrow_multi"),
            "igv_rule": "report::igv_narrow_multi",
            "subdir": "narrow_peak",
            "module": "modules/report_multi.oxoflow",
            "multiqc": "results/multiqc/narrow_peak/multiqc_report.html",
            "pairs": tuple(H.DEFAULT_PAIRS),
            "ips": tuple(H.DEFAULT_IPS),
            "markers": (
                "results/trimgalore/qc/peak_aggregate_narrow_status.txt",
                "results/trimgalore/qc/peak_consensus_narrow_H3K4me3.txt",
                "results/trimgalore/qc/peak_consensus_narrow_H3K27ac.txt",
            ),
            "guard_echo": "[chipseq] igv_multi produced an empty file list",
        },
    )
    with tempfile.TemporaryDirectory(prefix="chip-real-alldrop-") as tmp:
        for case in cases:
            name = case["name"]
            root = Path(tmp) / name
            ws, env, proc = H.run_real_engine(
                root, targets=case["targets"], extra_args=case["extra_args"],
                env_extra=drop_env)
            assert proc.returncode == 0
            rel = lambda p, ws=ws: ws / p
            for pair in case["pairs"]:
                assert _read(rel("results/trimgalore/qc/%s.status.txt" % pair)).strip() == "0", (name, pair)
            for ip in case["ips"]:
                assert _read(rel("results/trimgalore/qc/%s.peak_status.txt" % ip)).strip() == "0", (name, ip)
            for marker in case["markers"]:
                assert _read(rel(marker)).strip() == "0", (name, marker, _read(rel(marker)))
            bw_dir = rel("results/bwa/merged_library/bigwig")
            assert not bw_dir.exists() or not list(bw_dir.glob("*.bigWig")), (
                name, "all-dropped run produced a bigWig")
            xml = rel("results/igv/%s/igv_session.xml" % case["subdir"])
            orig = rel("results/igv/%s/igv_files_orig.txt" % case["subdir"])
            assert orig.exists() and _read(orig) == "", (
                name, "all-dropped igv_files_orig.txt must be empty")
            resources, genome = H.assert_igv_resources_exist(xml, 0)
            assert resources == [], (name, resources)
            assert genome == "../../genome/genome.fa", (name, genome)
            root_xml = ET.parse(str(xml)).getroot()
            assert root_xml.findall("./Resources/Resource") == [], name
            assert root_xml.findall("./Panel/Track") == [], name
            assert rel("results/genome/genome.fa").read_bytes() == fixture_genome, name
            assert rel(case["multiqc"]).stat().st_size > 0, (
                name, "MultiQC report missing after all-dropped run")

            # Mutation: restoring the removed non-empty file-list guard must
            # make the all-dropped IGV rule fail closed.
            mod_path = rel(case["module"])
            text = mod_path.read_text(encoding="utf-8")
            marker = (
                'mv "$SCRATCH/igv_session.xml" "$SCRATCH/igv_files_orig.txt" '
                "results/igv/%s/" % case["subdir"])
            assert marker in text, (name, marker)
            guard = (
                '[ -s "$SCRATCH/igv_files_orig.txt" ] || '
                '{ echo "%s" >&2; exit 1; }\n' % case["guard_echo"])
            mod_path.write_text(text.replace(marker, guard + marker, 1), encoding="utf-8")
            try:
                H.run_real_engine(
                    root, ws=ws, targets=(case["igv_rule"],),
                    extra_args=case["extra_args"], env_extra=drop_env)
            except AssertionError as exc:
                msg = str(exc)
                assert ("produced an empty file list" in msg or
                        case["igv_rule"] in msg or "report::igv" in msg), (
                    name, msg[-3000:])
            else:
                raise AssertionError(
                    "%s: restored empty IGV file-list guard did not fail the run" % name)


@test
def real_engine_all_zero_narrow_multi_and_mutations():
    """Real-engine narrow_peak + multi_antibody all-zero peaks: per-antibody
    peak_consensus_narrow_* markers write 0, consensus outputs are cleaned,
    igv_narrow_multi runs with the 8 surviving bigWigs and empty peak/
    consensus lists (valid bigWig-only session + genome), MultiQC narrow multi
    succeeds; mutating the narrow multi consensus marker > 0 gate fails closed."""
    targets = (
        "report::multiqc_narrow_multi",
        "report::igv_narrow_multi",
        "peaks::plot_macs3_qc_narrow",
        "peaks::plot_homer_annotatepeaks_narrow",
        "consensus::macs3_consensus_narrow_multi_H3K4me3",
        "consensus::macs3_consensus_narrow_multi_H3K27ac",
    )
    extra_args = ["--profile", "multi_antibody", "--arg", "narrow_peak=true"]
    with tempfile.TemporaryDirectory(prefix="chip-real-zero-narrow-multi-") as tmp:
        ws, env, proc = H.run_real_engine(
            tmp, targets=targets, extra_args=extra_args,
            env_extra={"STUB_MACS3_EMPTY": "1"})
        assert proc.returncode == 0
        rel = lambda p: ws / p
        qc = rel("results/trimgalore/qc")
        assert _read(qc / "peak_aggregate_narrow_status.txt").strip() == "0"
        for ab in ("H3K4me3", "H3K27ac"):
            assert _read(qc / ("peak_consensus_narrow_%s.txt" % ab)).strip() == "0", ab
        assert not rel("results/bwa/merged_library/macs3/narrow_peak/consensus").exists()
        for gone in (
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_peak.summary.txt",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_peak.plots.pdf",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary.txt",
            "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.plots.pdf",
        ):
            assert not rel(gone).exists(), ("narrow multi all-zero output survived", gone)
        for keep in (
            "results/multiqc/narrow_peak/multiqc_report.html",
            "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
            "results/igv/narrow_peak/igv_session.xml",
            "results/igv/narrow_peak/igv_files_orig.txt",
            "results/genome/genome.fa",
        ):
            assert rel(keep).stat().st_size > 0, ("narrow multi remaining consumer failed", keep)
        igv_zero = _read(rel("results/igv/narrow_peak/igv_files_orig.txt"))
        expected_igv_zero = [
            "results/bwa/merged_library/bigwig/%s.mLb.clN.bigWig" % p
            for p in ("S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2",
                      "S2_REP1", "S2_REP2", "C2_REP1", "C2_REP2")
        ]
        assert [ln.split("\t")[0] for ln in igv_zero.splitlines()] == expected_igv_zero, igv_zero
        H.assert_igv_resources_exist(rel("results/igv/narrow_peak/igv_session.xml"), 8)
        assert rel("results/genome/genome.fa").read_bytes() == rel(
            "test/fixtures/references/genome.fa").read_bytes()

        # Mutation: remove the narrow multi per-antibody marker > 0 gate from
        # the consensus frontend; consensus runs on all-zero peaks and fails.
        cons = ws / "modules" / "consensus_multi.oxoflow"
        text = cons.read_text(encoding="utf-8")
        old_when = (
            'when = "config.multi_antibody && config.narrow_peak && '
            '!config.skip_consensus_peaks && (config.multiple_groups || '
            "config.replicates_exist) && regex_extract('results/trimgalore/qc/"
            "peak_consensus_narrow_{antibody}.txt', '^([0-9]+)$') > 0\""
        )
        assert old_when in text
        cons.write_text(text.replace(
            old_when, old_when.replace(" > 0\"", " >= 0\""), 1), encoding="utf-8")
        try:
            H.run_real_engine(
                tmp, ws=ws, targets=targets, extra_args=extra_args,
                env_extra={"STUB_MACS3_EMPTY": "1"})
        except AssertionError as exc:
            msg = str(exc)
            assert "macs3_consensus" in msg or "consensus::" in msg, msg[-2500:]
        else:
            raise AssertionError(
                "narrow multi all-zero consensus gate mutation did not fail the run")


@test
def docs_and_metadata_audit_claims_guard():
    readme = (H.ROOT / "README.md").read_text(encoding="utf-8")
    for needle in (
        "deliberate divergence",
        "The following upstream parameters are not ported:",
        "multiqc_config",
        "bamtools_filter_se_config",
        "FRiP values use upstream awk",
        "consensus rules sort peak paths alphabetically",
        "Resource mapping",
        "Notable deviations from upstream labels",
        "Second sort removed / samtools `--reference`",
        "Pinned tool versions differ from upstream 2.1.0",
        "cutadapt 3.4",
        "read_length` default",
        "deseq2_vst` and unported upstream parameters",
        "test_audit_fixes.py",
        "narrow+multi-antibody run completes like upstream",
        "peak_aggregate_gate",
        "peak_consensus_gate_multi",
        "IGV runs with whatever bigWig list survived",
        "bigWig-only or genome-only",
        "bigWig-only `igv_session.xml`",
        "valid genome-only `igv_session.xml`",
        "empty `<Resources>` and `<Panel>` tracks",
        "bigWigs iterate `config.pair_ids` and skip pairs with `status.txt=0`",
        "deseq2_qc*` (`optional = true`) skip via",
        "annotation/DESeq2 rules are `optional = true`",
        "skip_trimming=true",
        "non-negative integer",
        "tracks::khmer",
        "report::multiqc_workflow_summary",
    ):
        assert needle in readme, ("README missing audit statement: %r" % needle)
    assert "if every IP sample has zero peaks, the aggregate plot rules fail closed" not in readme
    assert "Picard reference rules" not in readme
    # Reject the old inaccurate IGV-skip and marker/status claims corrected by
    # the second and third re-reviews.
    for stale_claim in (
        "aggregate gates skip IGV",
        "upstream emits no consensus/plot/IGV work",
        "plot and IGV rules skip via their marker",
        "aggregate gates skip IGV when no eligible non-empty peaks remain",
        "bigWigs iterate `config.pair_ids` but skip pairs with `status.txt=0`",
        "`subread_featurecounts*` and DESeq2 rules skip via their marker",
        "annotation/DESeq2 rules stay non-optional",
    ):
        assert stale_claim not in readme, ("stale README claim survived: %r" % stale_claim)
    meta = json.loads((H.ROOT / "metadata.json").read_text(encoding="utf-8"))
    assert meta.get("rule_count") == 93, meta.get("rule_count")
    assert meta.get("installation", {}).get("engine") == "oxo-flow >= 0.38.1"
    scope = meta.get("scope", [])
    assert len(scope) == len(set(scope)) == meta["rule_count"], (
        len(scope), len(set(scope)), meta["rule_count"])
    for gate_name in ("peak_aggregate_gate", "peak_aggregate_gate_narrow",
                      "peak_consensus_gate_multi", "peak_consensus_gate_multi_narrow"):
        assert gate_name in scope, ("metadata scope missing gate rule", gate_name)
    ci = (H.ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
    assert "0.38.1" in ci and "381e45a3522f63b3a999715e6068f667c67d0e2dbe248d50b6c10425a9958e04" in ci
    assert "0.38.0" not in ci and "a8896481" not in ci
    assert "base workflow timeout was 10 minutes" in ci
    assert "25 minutes is too tight" not in ci
    assert "timeout-minutes: 90" in ci


def main():
    failed = 0
    for fn in TESTS:
        try:
            fn()
            print("ok   %s" % fn.__name__)
        except Exception:
            failed += 1
            print("FAIL %s" % fn.__name__)
            traceback.print_exc()
    if failed:
        print("\n%d test(s) failed" % failed)
        return 1
    print("\nall %d audit-fix tests passed" % len(TESTS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
