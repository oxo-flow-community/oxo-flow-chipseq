#!/usr/bin/env python3
"""Engine plan-matrix tests (dry-run --json): default, library fan-out, every
skip toggle, aligner branches, narrow and multi-antibody/narrow-multi."""
import ast
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _helpers as H

TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


def _plan(args=()):
    data, _ = H.plan_dry_run(list(args))
    return data


def assert_not_run(plan, name):
    r = H.rule_map(plan).get(name)
    if r is not None:
        st = r["status"]
        assert st == "skip", f"{name}: expected skip/absent, got {st}"


@test
def default_plan_contract():
    p = _plan()
    s = p["summary"]
    assert s["total_rules"] >= 180, s
    for r in ("qc::fastqc_library_Lb_S1_REP1", "qc::trimgalore_library_Lb_S1_REP1",
              "qc::trim_filter_S1_REP1", "qc::pair_cleanup_S1_REP1",
              "align::bwa_mem_library_Lb_S1_REP1", "align::mergesamfiles_S1_REP1",
              "align::flagstat_align_library_Lb_S1_REP1", "align::idxstats_align_library_Lb_S1_REP1",
              "peaks::peak_input_gate_S1_REP1", "peaks::macs3_callpeak_S1_REP1",
              "peaks::frip_score_S1_REP1", "peaks::ip_cleanup_S1_REP1",
              "consensus::annotate_boolean_peaks", "report::igv", "report::multiqc",
              "report::multiqc_workflow_summary"):
        H.assert_runs(p, r)
    # control-only pairs never enter the peak-input gate / peak cleanup DAG
    for r in ("peaks::peak_input_gate_C1_REP1", "peaks::ip_cleanup_C1_REP1"):
        assert r not in H.rule_map(p), r
    for r in ("report::igv_multi", "report::multiqc_multi", "report::igv_narrow",
              "report::multiqc_narrow", "consensus::annotate_boolean_peaks_narrow",
              "consensus::deseq2_qc"):
        H.assert_skips(p, r)
    # oxo-flow >= 0.38.1 credits planned producers for optional inputs (and the
    # port uses hard inputs anyway); none of the required rule-gated producers
    # may be reported as optional-skipped.
    assert p.get("optional_skipped") == [], p.get("optional_skipped")
    assert p.get("missing_inputs") == [], p.get("missing_inputs")
    for r in ("tracks::deeptools_plotfingerprint_S1_REP1",
              "peaks::macs3_callpeak_S1_REP1", "peaks::frip_score_S1_REP1",
              "peaks::multiqc_custom_peaks_S1_REP1",
              "peaks::homer_annotatepeaks_S1_REP1"):
        H.assert_runs(p, r)
    # single-library legacy FASTQ fallback is named and guarded by NLIBS == 1
    trim = H.run_rule(p, "qc::trimgalore_library_Lb_S1_REP1")["command"]
    assert "test/fixtures/raw/S1_REP1_R1.fastq.gz" in trim
    assert 'NLIBS=' in trim and 'NLIBS" -eq 1' in trim
    assert 'results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz' in trim
    # aligner reads the library-keyed trimmed output and carries library RG
    bwa = H.run_rule(p, "align::bwa_mem_library_Lb_S1_REP1")["command"]
    assert "results/trimgalore/S1_REP1.Lb_1_val_1.fq.gz" in bwa
    assert "ID:S1_REP1.Lb" in bwa and "LB:S1_REP1.Lb" in bwa
    # strict shells everywhere that will execute
    bad = [r["name"] for r in p["plan"] if r["status"] == "run" and "set -euo pipefail" not in r.get("command", "")]
    assert not bad, f"rules missing strict shell: {bad[:10]}"


@test
def multilibrary_provenance_plan():
    p = _plan(["--arg", "library_ids=Lb,Lb2"])
    # every read-QC / alignment stage fans out per library and uses its own FASTQ
    for lib in ("Lb", "Lb2"):
        for pair in ("S1_REP1",):
            tid = f"qc::trimgalore_library_{lib}_{pair}"
            aid = f"align::bwa_mem_library_{lib}_{pair}"
            mid = f"align::mergesamfiles_{pair}"
            H.assert_runs(p, tid, aid, mid, f"align::sort_align_library_{lib}_{pair}",
                          f"align::flagstat_align_library_{lib}_{pair}")
            tcmd = H.run_rule(p, tid)["command"]
            assert f"{pair}.{lib}_R1.fastq.gz" in tcmd
            assert f"{pair}.{lib}_1_val_1.fq.gz" in tcmd
            acmd = H.run_rule(p, aid)["command"]
            assert f"results/trimgalore/{pair}.{lib}_1_val_1.fq.gz" in acmd
            assert f"results/trimgalore/{pair}.{lib}_2_val_2.fq.gz" in acmd
            assert f"ID:{pair}.{lib}" in acmd and f"LB:{pair}.{lib}" in acmd
            # trimmed input paths differ per library (the original bug used one pair)
            other = "Lb2" if lib == "Lb" else "Lb"
            assert f"results/trimgalore/{pair}.{other}_1_val_1.fq.gz" not in acmd
            # flagstat/idxstats consume the same library BAM (not hardcoded .Lb)
            fs = H.run_rule(p, f"align::flagstat_align_library_{lib}_{pair}")
            assert any(f"{pair}.{lib}.sorted.bam" in i for i in fs["inputs_expanded"]), fs["inputs_expanded"]
            assert not any(f"{pair}.{other}.sorted.bam" in i for i in fs["inputs_expanded"])
    merge = H.run_rule(p, "align::mergesamfiles_S1_REP1")
    assert merge["status"] == "run"
    assert any("S1_REP1.Lb.sorted.bam" in i for i in merge["inputs_expanded"])
    assert any("S1_REP1.Lb2.sorted.bam" in i for i in merge["inputs_expanded"])
    assert "results/bwa/library/S1_REP1.Lb.sorted.bam results/bwa/library/S1_REP1.Lb2.sorted.bam" in merge["command"]
    assert "for f in results/bwa/library/S1_REP1.Lb.sorted.bam results/bwa/library/S1_REP1.Lb2.sorted.bam" in merge["command"]
    assert not [n for n in H.rule_map(p) if n.startswith("align::mergesamfiles_library_")]
    # MultiQC expands both libraries' QC and alignment stats
    mqc = H.run_rule(p, "report::multiqc")
    assert any("results/fastqc/zips/S1_REP1.Lb2_1_fastqc.zip" in i for i in mqc["inputs_expanded"])
    assert any("results/bwa/library/samtools_stats/S1_REP1.Lb2.sorted.bam.stats" in i for i in mqc["inputs_expanded"])
    assert any("results/trimgalore/qc/S1_REP1.peak_cleanup_broad.txt" in i for i in mqc["inputs_expanded"])
    assert not [n for n in H.rule_map(p) if n.startswith("report::igv_library_")]


@test
def skip_matrix_keeps_dependents_runnable():
    cases = {
        "skip_fastqc": ("skip", ["qc::fastqc_library_Lb_S1_REP1"]),
        "skip_qc": ("skip", ["qc::fastqc_library_Lb_S1_REP1"]),
        "skip_trimming": ("skip", ["qc::trimgalore_library_Lb_S1_REP1",
                                   "qc::trim_filter_S1_REP1",
                                   "qc::pair_cleanup_S1_REP1",
                                   "peaks::peak_input_gate_S1_REP1"]),
        "skip_picard_metrics": ("skip", ["filter::picard_collectmultiplemetrics_S1_REP1"]),
        "skip_preseq": ("skip", ["filter::preseq_S1_REP1"]),
        "skip_spp": ("skip", ["filter::phantompeakqualtools_S1_REP1",
                              "filter::multiqc_custom_phantompeakqualtools_S1_REP1"]),
        "skip_plot_profile": ("skip", ["tracks::deeptools_computematrix_S1_REP1",
                                       "tracks::deeptools_plotprofile_S1_REP1",
                                       "tracks::deeptools_plotheatmap_S1_REP1"]),
        "skip_plot_fingerprint": ("skip", ["tracks::deeptools_plotfingerprint_S1_REP1"]),
        "skip_peak_annotation": ("skip", ["peaks::homer_annotatepeaks_S1_REP1",
                                          "peaks::plot_macs3_qc",
                                          "peaks::plot_homer_annotatepeaks"]),
        "skip_peak_qc": ("skip", ["peaks::plot_macs3_qc", "peaks::plot_homer_annotatepeaks"]),
        "skip_consensus_peaks": ("skip", ["consensus::macs3_consensus",
                                          "consensus::subread_featurecounts",
                                          "consensus::annotate_boolean_peaks"]),
        "skip_deseq2_qc": ("skip", []),
        "skip_igv": ("skip", ["report::igv"]),
        "skip_multiqc": ("skip", ["report::multiqc", "report::multiqc_workflow_summary"]),
    }
    for flag, (_, skipped) in cases.items():
        p = _plan(["--arg", f"{flag}=true"])
        assert p["summary"]["total_rules"] >= 150
        for r in skipped:
            assert_not_run(p, r)
        # aligner remains runnable under every skip toggle
        H.assert_runs(p, "align::bwa_mem_library_Lb_S1_REP1")
        # IGV/MultiQC remain runnable unless their own skip flag is set
        if flag != "skip_igv":
            H.assert_runs(p, "report::igv")
        if flag != "skip_multiqc":
            H.assert_runs(p, "report::multiqc")
        if flag == "skip_trimming":
            cmd = H.run_rule(p, "align::bwa_mem_library_Lb_S1_REP1")["command"]
            assert 'if [ "true" = "true" ]' in cmd
            assert 'RAW1="test/fixtures/raw/S1_REP1_R1.fastq.gz"' in cmd
            # ip_cleanup now runs under skip_trimming without requiring the
            # skipped peak_input_gate marker, so zero-peak reruns clear stale
            # per-sample annotation/MultiQC outputs.
            H.assert_runs(p, "peaks::ip_cleanup_S1_REP1")
            cleanup = H.run_rule(p, "peaks::ip_cleanup_S1_REP1")
            assert 'if [ "true" = "true" ]' in cleanup["command"]
            assert any("assets/multiqc/peak_count_header.txt" in i
                       for i in cleanup["inputs_expanded"])
        if flag == "skip_consensus_peaks":
            igv_cmd = H.run_rule(p, "report::igv")["command"]
            assert '[ "true" != "true" ]' in igv_cmd
            mqc = H.run_rule(p, "report::multiqc")
            assert mqc["status"] == "run"
            assert any("workflow_summary_mqc.yaml" in i for i in mqc["inputs_expanded"])


@test
def combined_skip_flags_plan():
    flags = ["skip_qc", "skip_fastqc", "skip_trimming", "skip_picard_metrics",
             "skip_preseq", "skip_spp", "skip_plot_profile", "skip_plot_fingerprint",
             "skip_peak_annotation", "skip_peak_qc", "skip_consensus_peaks",
             "skip_deseq2_qc"]
    args = []
    for f in flags:
        args += ["--arg", f"{f}=true"]
    p = _plan(args)
    H.assert_runs(p, "align::bwa_mem_library_Lb_S1_REP1", "align::mergesamfiles_S1_REP1",
                  "peaks::macs3_callpeak_S1_REP1", "report::igv", "report::multiqc")
    for r in ("qc::trimgalore_library_Lb_S1_REP1", "qc::fastqc_library_Lb_S1_REP1",
              "report::igv_narrow", "consensus::macs3_consensus"):
        assert_not_run(p, r)


@test
def narrow_and_multiantibody_plan():
    # narrow_peak switches the chain; skip flags keep report/aligner runnable
    p = _plan(["--arg", "narrow_peak=true"])
    H.assert_runs(p, "peaks::macs3_callpeak_narrow_S1_REP1",
                  "peaks::frip_score_narrow_S1_REP1",
                  "peaks::homer_annotatepeaks_narrow_S1_REP1",
                  "peaks::multiqc_custom_peaks_narrow_S1_REP1",
                  "peaks::ip_cleanup_narrow_S1_REP1",
                  "report::igv_narrow", "report::multiqc_narrow",
                  "align::bwa_mem_library_Lb_S1_REP1")
    assert "peaks::ip_cleanup_S1_REP1" not in H.rule_map(p)
    assert p.get("optional_skipped") == [], p.get("optional_skipped")
    for r in ("peaks::macs3_callpeak_S1_REP1", "report::igv", "report::multiqc"):
        assert_not_run(p, r)

    p = _plan(["--profile", "multi_antibody"])
    H.assert_runs(p, "consensus::macs3_consensus_multi_H3K4me3",
                  "consensus::macs3_consensus_multi_H3K27ac", "report::igv_multi",
                  "report::multiqc_multi", "peaks::macs3_callpeak_S1_REP1",
                  "peaks::frip_score_S1_REP1",
                  "peaks::homer_annotatepeaks_S1_REP1",
                  "peaks::multiqc_custom_peaks_S1_REP1")
    assert p.get("optional_skipped") == [], p.get("optional_skipped")
    for r in ("consensus::macs3_consensus", "report::igv", "report::multiqc"):
        assert_not_run(p, r)
    igv = H.run_rule(p, "report::igv_multi")["command"]
    assert "{config.metadata_file}" not in igv  # path was substituted
    assert "test/fixtures/samples.tsv" in igv
    assert "scripts/metadata_antibodies.py" in igv
    assert "antibodies.txt" in igv and "while IFS= read -r abname" in igv
    # no whole-tree find / stale file scan remains
    assert "find results" not in igv and "find . " not in igv
    for pair in ("S1_REP1", "S2_REP1"):
        assert any(f"bigwig/{pair}.mLb.clN.bigWig" in i for i in H.run_rule(p, "report::igv_multi")["inputs_expanded"])

    p = _plan(["--profile", "multi_antibody", "--arg", "narrow_peak=true",
               "--arg", "skip_peak_qc=true"])
    H.assert_runs(p, "consensus::macs3_consensus_narrow_multi_H3K4me3",
                  "report::igv_narrow_multi", "report::multiqc_narrow_multi",
                  "align::bwa_mem_library_Lb_S1_REP1")
    assert_not_run(p, "consensus::macs3_consensus_narrow")
    assert_not_run(p, "peaks::plot_macs3_qc_narrow")
    p = _plan(["--profile", "multi_antibody", "--arg", "narrow_peak=true",
               "--arg", "skip_consensus_peaks=true"])
    H.assert_runs(p, "report::igv_narrow_multi", "report::multiqc_narrow_multi")
    assert_not_run(p, "consensus::macs3_consensus_narrow_multi_H3K4me3")


@test
def aligner_branches_plan():
    expected = {
        "bwa": ("align::bwa_mem_library_Lb_S1_REP1", "results/bwa/library/S1_REP1.Lb.bam"),
        "bowtie2": ("align::bowtie2_align_library_Lb_S1_REP1", "results/bwa/library/log/S1_REP1.Lb.bowtie2.log"),
        "chromap": ("align::chromap_align_library_Lb_S1_REP1", "results/bwa/library/S1_REP1.Lb.bam"),
        "star": ("align::star_align_library_Lb_S1_REP1", "results/bwa/library/log/S1_REP1.Lb.Log.final.out"),
    }
    for aligner, (rule_name, extra) in expected.items():
        p = _plan(["--arg", f"aligner={aligner}"])
        H.assert_runs(p, rule_name, "align::sort_align_library_Lb_S1_REP1",
                      "align::mergesamfiles_S1_REP1")
        assert extra in H.run_rule(p, rule_name)["outputs_expanded"], (aligner, H.run_rule(p, rule_name)["outputs_expanded"])
        cmd = H.run_rule(p, rule_name)["command"]
        assert '"$FQ1"' in cmd and '"$FQ2"' in cmd, aligner
        assert f"{aligner}" in cmd or aligner == "star"
        # other aligners gated off
        for other, (orule, _) in expected.items():
            if other != aligner:
                assert H.run_rule(p, orule)["status"] == "skip", (aligner, other)


@test
def reference_prep_gated_plan():
    p = _plan(["--arg", "make_gene_bed=true", "--arg", "make_blacklist_regions=true",
               "--arg", "make_chrom_sizes=true", "--arg", "make_bwa_index=true"])
    H.assert_runs(p, "reference::gtf2bed", "reference::blacklist_regions",
                  "reference::getchromsizes", "reference::bwa_index_build")
    for r in ("reference::gtf2bed", "reference::blacklist_regions",
              "reference::getchromsizes", "reference::bwa_index_build"):
        cmd = H.run_rule(p, r)["command"]
        assert "set -euo pipefail" in cmd and 'mktemp -d' in cmd, r
    p = _plan(["--arg", "make_star_index=true", "--arg", "aligner=star"])
    H.assert_runs(p, "reference::star_genomegenerate", "align::star_align_library_Lb_S1_REP1")
    p = _plan(["--arg", "make_bowtie2_index=true", "--arg", "aligner=bowtie2"])
    H.assert_runs(p, "reference::bowtie2_index_build")
    p = _plan(["--arg", "make_chromap_index=true", "--arg", "aligner=chromap"])
    H.assert_runs(p, "reference::chromap_index_build")




@test
def consensus_branch_matrix_plan():
    """Every narrow/multi consensus branch and its exact rendered inputs,
    outputs, argv and portable-header contract are planned (not only the
    default-path consensus rules)."""
    # --- single antibody, narrow_peak + multiple_groups -> deseq2_qc_narrow
    pn = _plan(["--arg", "narrow_peak=true", "--arg", "multiple_groups=true"])
    H.assert_runs(pn, "consensus::homer_annotate_consensus_narrow",
                  "consensus::annotate_boolean_peaks_narrow",
                  "consensus::subread_featurecounts_narrow",
                  "consensus::deseq2_qc_narrow",
                  "peaks::plot_homer_annotatepeaks_narrow")
    H.assert_skips(pn, "consensus::homer_annotate_consensus",
                   "consensus::annotate_boolean_peaks",
                   "consensus::subread_featurecounts",
                   "consensus::deseq2_qc",
                   "consensus::homer_annotate_consensus_narrow_multi_H3K4me3",
                   "consensus::annotate_boolean_peaks_narrow_multi_H3K4me3",
                   "consensus::subread_featurecounts_narrow_multi_H3K4me3",
                   "consensus::deseq2_qc_narrow_multi_H3K4me3")
    nbase = "results/bwa/merged_library/macs3/narrow_peak/consensus/H3K4me3/H3K4me3.consensus_peaks"
    nout = "results/bwa/merged_library/macs3/narrow_peak/consensus/H3K4me3/deseq2/H3K4me3.consensus_peaks"
    h = H.run_rule(pn, "consensus::homer_annotate_consensus_narrow")
    assert h["inputs_expanded"] == [nbase + ".bed", "test/fixtures/references/genome.fa",
                                    "test/fixtures/references/genome.gtf"]
    assert h["outputs_expanded"] == [nbase + ".annotatePeaks.txt"]
    assert (f"annotatePeaks.pl {nbase}.bed test/fixtures/references/genome.fa -gid "
            f"-gtf test/fixtures/references/genome.gtf -cpu 6") in h["command"]
    b = H.run_rule(pn, "consensus::annotate_boolean_peaks_narrow")
    assert b["inputs_expanded"] == [nbase + ".boolean.txt", nbase + ".annotatePeaks.txt"]
    assert b["outputs_expanded"] == [nbase + ".boolean.annotatePeaks.txt"]
    assert f"cut -f2- {nbase}.annotatePeaks.txt" in b["command"]
    assert f"wc -l < {nbase}.boolean.txt" in b["command"]
    assert 'sort -k1,1 -k2,2n' in b["command"] and 'print $0 | "sort' not in b["command"]
    fc = H.run_rule(pn, "consensus::subread_featurecounts_narrow")
    assert fc["inputs_expanded"] == [
        nbase + ".saf",
        "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
        "results/bwa/merged_library/S1_REP2.mLb.clN.sorted.bam",
    ]
    assert fc["outputs_expanded"] == [nbase + ".featureCounts.txt", nbase + ".featureCounts.txt.summary"]
    assert (f"featureCounts -F SAF -O --fracOverlap 0.2 -p -T 6 -a {nbase}.saf -s 0 "
            f"-o \"$SCRATCH/featureCounts.txt\" $BAMS") in fc["command"]
    d = H.run_rule(pn, "consensus::deseq2_qc_narrow")
    assert d["inputs_expanded"] == [
        nbase + ".featureCounts.txt",
        "assets/multiqc/deseq2_pca_header.txt",
        "assets/multiqc/deseq2_clustering_header.txt",
    ]
    assert d["outputs_expanded"] == [
        nout + ".pca.vals.txt", nout + ".sample.dists.txt",
        nout + ".pca.vals_mqc.tsv", nout + ".sample.dists_mqc.tsv",
        nout + ".plots.pdf", nout + ".dds.RData",
    ]
    assert f"Rscript scripts/deseq2_qc.r --count_file {nbase}.featureCounts.txt" in d["command"]
    assert "--outprefix H3K4me3.consensus_peaks" in d["command"]
    assert "--count_col 7" in d["command"] and "--sample_suffix '.mLb.clN.sorted.bam'" in d["command"]
    assert "'s/deseq2_pca/deseq2_pca_1/g'" in d["command"] and "sed -i" not in d["command"]
    plot = H.run_rule(pn, "peaks::plot_homer_annotatepeaks_narrow")
    assert plot["outputs_expanded"] == [
        "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary.txt",
        "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.plots.pdf",
        "results/bwa/merged_library/macs3/narrow_peak/qc/macs3_annotatePeaks.summary_mqc.tsv",
    ]
    assert "assets/multiqc/peak_annotation_header.txt" in plot["inputs_expanded"]
    for pair in ("S1_REP1", "S1_REP2"):
        assert any(f"narrow_peak/{pair}_peaks.annotatePeaks.txt" in i for i in plot["inputs_expanded"])
    assert "Rscript scripts/plot_homer_annotatepeaks.r -i " in plot["command"]
    assert "-p macs3_annotatePeaks -o \"$SCRATCH\"" in plot["command"]

    # --- single antibody, broad + multiple_groups -> deseq2_qc
    pb = _plan(["--arg", "multiple_groups=true"])
    H.assert_runs(pb, "consensus::homer_annotate_consensus",
                  "consensus::annotate_boolean_peaks",
                  "consensus::subread_featurecounts",
                  "consensus::deseq2_qc")
    H.assert_skips(pb, "consensus::homer_annotate_consensus_narrow",
                   "consensus::annotate_boolean_peaks_narrow",
                   "consensus::subread_featurecounts_narrow",
                   "consensus::deseq2_qc_narrow",
                   "consensus::homer_annotate_consensus_multi_H3K4me3",
                   "consensus::annotate_boolean_peaks_multi_H3K4me3",
                   "consensus::subread_featurecounts_multi_H3K4me3",
                   "consensus::deseq2_qc_multi_H3K4me3")
    bbase = "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/H3K4me3.consensus_peaks"
    bout = "results/bwa/merged_library/macs3/broad_peak/consensus/H3K4me3/deseq2/H3K4me3.consensus_peaks"
    hb = H.run_rule(pb, "consensus::homer_annotate_consensus")
    assert hb["inputs_expanded"] == [bbase + ".bed", "test/fixtures/references/genome.fa",
                                     "test/fixtures/references/genome.gtf"]
    assert hb["outputs_expanded"] == [bbase + ".annotatePeaks.txt"]
    bb = H.run_rule(pb, "consensus::annotate_boolean_peaks")
    assert bb["inputs_expanded"] == [bbase + ".boolean.txt", bbase + ".annotatePeaks.txt"]
    assert bb["outputs_expanded"] == [bbase + ".boolean.annotatePeaks.txt"]
    assert 'sort -k1,1 -k2,2n' in bb["command"] and 'print $0 | "sort' not in bb["command"]
    fcb = H.run_rule(pb, "consensus::subread_featurecounts")
    assert fcb["inputs_expanded"] == [
        bbase + ".saf",
        "results/bwa/merged_library/S1_REP1.mLb.clN.sorted.bam",
        "results/bwa/merged_library/S1_REP2.mLb.clN.sorted.bam",
    ]
    assert fcb["outputs_expanded"] == [bbase + ".featureCounts.txt", bbase + ".featureCounts.txt.summary"]
    db = H.run_rule(pb, "consensus::deseq2_qc")
    assert db["inputs_expanded"] == [
        bbase + ".featureCounts.txt",
        "assets/multiqc/deseq2_pca_header.txt",
        "assets/multiqc/deseq2_clustering_header.txt",
    ]
    assert db["outputs_expanded"] == [
        bout + ".pca.vals.txt", bout + ".sample.dists.txt",
        bout + ".pca.vals_mqc.tsv", bout + ".sample.dists_mqc.tsv",
        bout + ".plots.pdf", bout + ".dds.RData",
    ]
    assert f"Rscript scripts/deseq2_qc.r --count_file {bbase}.featureCounts.txt" in db["command"]
    assert "'s/deseq2_pca/deseq2_pca_1/g'" in db["command"] and "sed -i" not in db["command"]

    # --- multi antibody broad: all four per-antibody rules for both antibodies
    pm = _plan(["--profile", "multi_antibody"])
    H.assert_skips(pm, "consensus::homer_annotate_consensus",
                   "consensus::annotate_boolean_peaks",
                   "consensus::subread_featurecounts",
                   "consensus::deseq2_qc",
                   "consensus::homer_annotate_consensus_narrow_multi_H3K4me3",
                   "consensus::annotate_boolean_peaks_narrow_multi_H3K4me3",
                   "consensus::subread_featurecounts_narrow_multi_H3K4me3",
                   "consensus::deseq2_qc_narrow_multi_H3K4me3")
    multi_runs = [
        "homer_annotate_consensus_multi", "annotate_boolean_peaks_multi",
        "subread_featurecounts_multi", "deseq2_qc_multi",
    ]
    multi_ids = set()
    for ab, sample_prefix in (("H3K4me3", "S1"), ("H3K27ac", "S2")):
        for stem in multi_runs:
            rname = f"consensus::{stem}_{ab}"
            H.assert_runs(pm, rname)
        mbase = f"results/bwa/merged_library/macs3/broad_peak/consensus/{ab}/{ab}.consensus_peaks"
        mout = f"results/bwa/merged_library/macs3/broad_peak/consensus/{ab}/deseq2/{ab}.consensus_peaks"
        h = H.run_rule(pm, f"consensus::homer_annotate_consensus_multi_{ab}")
        assert h["inputs_expanded"][0] == mbase + ".bed", h["inputs_expanded"]
        assert h["inputs_expanded"].count(mbase + ".bed") == 2, h["inputs_expanded"]
        assert h["inputs_expanded"][-2:] == ["test/fixtures/references/genome.fa",
                                             "test/fixtures/references/genome.gtf"]
        assert h["outputs_expanded"] == [mbase + ".annotatePeaks.txt"]
        assert f"annotatePeaks.pl {mbase}.bed " in h["command"]
        b = H.run_rule(pm, f"consensus::annotate_boolean_peaks_multi_{ab}")
        assert b["inputs_expanded"] == [mbase + ".boolean.txt", mbase + ".annotatePeaks.txt"]
        assert b["outputs_expanded"] == [mbase + ".boolean.annotatePeaks.txt"]
        assert f"wc -l < {mbase}.boolean.txt" in b["command"]
        assert 'sort -k1,1 -k2,2n' in b["command"] and 'print $0 | "sort' not in b["command"]
        fc = H.run_rule(pm, f"consensus::subread_featurecounts_multi_{ab}")
        expected_bams = [
            f"results/bwa/merged_library/{sample_prefix}_REP1.mLb.clN.sorted.bam",
            f"results/bwa/merged_library/{sample_prefix}_REP2.mLb.clN.sorted.bam",
        ]
        assert fc["inputs_expanded"] == expected_bams + [mbase + ".saf"], fc["inputs_expanded"]
        assert fc["outputs_expanded"] == [mbase + ".featureCounts.txt", mbase + ".featureCounts.txt.summary"]
        assert f"-a {mbase}.saf" in fc["command"]
        # group BAMs of the other antibody must never leak into this group
        other = "S2" if sample_prefix == "S1" else "S1"
        assert f"{other}_REP" not in fc["command"]
        d = H.run_rule(pm, f"consensus::deseq2_qc_multi_{ab}")
        assert d["inputs_expanded"][0] == mbase + ".featureCounts.txt"
        assert d["inputs_expanded"].count(mbase + ".featureCounts.txt") == 2, d["inputs_expanded"]
        assert d["outputs_expanded"] == [
            mout + ".pca.vals.txt", mout + ".sample.dists.txt",
            mout + ".pca.vals_mqc.tsv", mout + ".sample.dists_mqc.tsv",
            mout + ".plots.pdf", mout + ".dds.RData",
        ]
        assert f"Rscript scripts/deseq2_qc.r --count_file {mbase}.featureCounts.txt" in d["command"]
        assert f"--outprefix {ab}.consensus_peaks" in d["command"]
        assert f"'s/deseq2_pca/deseq2_pca_{ab}/g'" in d["command"]
        assert f"'s/deseq2_clustering/deseq2_clustering_{ab}/g'" in d["command"]
        assert f"'s/DESeq2 /{ab} DESeq2 /g'" in d["command"]
        assert "sed -i" not in d["command"]
        multi_ids.add(f"deseq2_pca_{ab}")
    assert len(multi_ids) == 2

    # --- multi antibody narrow: all four per-antibody rules + 4-annotation plot
    pnm = _plan(["--profile", "multi_antibody", "--arg", "narrow_peak=true"])
    H.assert_skips(pnm, "consensus::homer_annotate_consensus_multi_H3K4me3",
                   "consensus::annotate_boolean_peaks_multi_H3K4me3",
                   "consensus::subread_featurecounts_multi_H3K4me3",
                   "consensus::deseq2_qc_multi_H3K4me3",
                   "consensus::homer_annotate_consensus_narrow",
                   "consensus::annotate_boolean_peaks_narrow",
                   "consensus::subread_featurecounts_narrow",
                   "consensus::deseq2_qc_narrow")
    plot4 = H.run_rule(pnm, "peaks::plot_homer_annotatepeaks_narrow")
    assert plot4["status"] == "run"
    for pair in ("S1_REP1", "S1_REP2", "S2_REP1", "S2_REP2"):
        assert any(f"narrow_peak/{pair}_peaks.annotatePeaks.txt" in i for i in plot4["inputs_expanded"]), pair
    for ab, sample_prefix in (("H3K4me3", "S1"), ("H3K27ac", "S2")):
        nbase = f"results/bwa/merged_library/macs3/narrow_peak/consensus/{ab}/{ab}.consensus_peaks"
        nout = f"results/bwa/merged_library/macs3/narrow_peak/consensus/{ab}/deseq2/{ab}.consensus_peaks"
        for stem in multi_runs:
            assert_not_run(pnm, f"consensus::{stem}_{ab}")
        # narrow variants are distinct rule names (homer/boolean/fc/deseq2 _narrow_multi)
        for stem in ("homer_annotate_consensus_narrow_multi",
                     "annotate_boolean_peaks_narrow_multi",
                     "subread_featurecounts_narrow_multi",
                     "deseq2_qc_narrow_multi"):
            rname = f"consensus::{stem}_{ab}"
            H.assert_runs(pnm, rname)
            r = H.run_rule(pnm, rname)
            assert any(nbase in i for i in r["inputs_expanded"]), (rname, r["inputs_expanded"])
            assert all(f"{ab}.consensus_peaks" in o for o in r["outputs_expanded"]), (rname, r["outputs_expanded"])
        h = H.run_rule(pnm, f"consensus::homer_annotate_consensus_narrow_multi_{ab}")
        assert h["outputs_expanded"] == [nbase + ".annotatePeaks.txt"]
        b = H.run_rule(pnm, f"consensus::annotate_boolean_peaks_narrow_multi_{ab}")
        assert b["inputs_expanded"] == [nbase + ".boolean.txt", nbase + ".annotatePeaks.txt"]
        assert 'sort -k1,1 -k2,2n' in b["command"] and 'print $0 | "sort' not in b["command"]
        fc = H.run_rule(pnm, f"consensus::subread_featurecounts_narrow_multi_{ab}")
        expected_bams = [
            f"results/bwa/merged_library/{sample_prefix}_REP1.mLb.clN.sorted.bam",
            f"results/bwa/merged_library/{sample_prefix}_REP2.mLb.clN.sorted.bam",
        ]
        assert fc["inputs_expanded"] == expected_bams + [nbase + ".saf"], fc["inputs_expanded"]
        assert fc["outputs_expanded"] == [nbase + ".featureCounts.txt", nbase + ".featureCounts.txt.summary"]
        d = H.run_rule(pnm, f"consensus::deseq2_qc_narrow_multi_{ab}")
        assert d["outputs_expanded"] == [
            nout + ".pca.vals.txt", nout + ".sample.dists.txt",
            nout + ".pca.vals_mqc.tsv", nout + ".sample.dists_mqc.tsv",
            nout + ".plots.pdf", nout + ".dds.RData",
        ]
        assert f"--outprefix {ab}.consensus_peaks" in d["command"]
        assert f"'s/deseq2_pca/deseq2_pca_{ab}/g'" in d["command"]
        assert "sed -i" not in d["command"]

    # --- gated reference gtf2bed renders the configured GTF input and guards
    pg = _plan(["--arg", "make_gene_bed=true",
                "--arg", "gtf=test/fixtures/references/genome.gtf"])
    g = H.run_rule(pg, "reference::gtf2bed")
    assert g["inputs_expanded"] == ["test/fixtures/references/genome.gtf"]
    assert g["outputs_expanded"] == ["results/genome/gene.bed"]
    assert "perl scripts/gtf2bed test/fixtures/references/genome.gtf" in g["command"]
    assert '[ -s "$SCRATCH/gene.bed" ]' in g["command"] and "rm -f results/genome/gene.bed" in g["command"]

@test
def deseq2_gate_plan():
    p = _plan(["--arg", "multiple_groups=true"])
    H.assert_runs(p, "consensus::deseq2_qc")
    H.assert_skips(p, "consensus::deseq2_qc_narrow")
    p = _plan(["--arg", "multiple_groups=true", "--arg", "skip_deseq2_qc=true"])
    H.assert_skips(p, "consensus::deseq2_qc")
    H.assert_runs(p, "report::multiqc")


@test
def save_macs_pileup_plan():
    p = _plan(["--arg", "save_macs_pileup=true"])
    broad = H.run_rule(p, "peaks::macs3_callpeak_S1_REP1")
    assert broad["status"] == "run"
    assert "--bdg" in broad["command"] and "--SPMR" in broad["command"]
    pn = _plan(["--arg", "narrow_peak=true", "--arg", "save_macs_pileup=true"])
    narr = H.run_rule(pn, "peaks::macs3_callpeak_narrow_S1_REP1")
    assert narr["status"] == "run"
    assert "--bdg" in narr["command"] and "--SPMR" in narr["command"]



@test
def clean_tree_optional_semantics_mutation():
    """oxo-flow >= 0.38.1 credits planned producers for optional inputs: the
    optional-gated MACS3 consumer (downstream of the optional alignment/filter
    skip chain) still runs on a clean tree.  A real gate mutation (flipping the
    broad `when` condition) must still make the plan skip the rule, and the
    fixed tree runs it."""
    import shutil, tempfile
    with tempfile.TemporaryDirectory(prefix="chip-optional-mut-") as tmp:
        shadow = Path(tmp) / "wf"
        shadow.mkdir()
        for name in ("main.oxoflow",):
            shutil.copy2(H.ROOT / name, shadow / name)
        for name in ("assets", "envs", "profiles", "scripts", "test"):
            (shadow / name).symlink_to(H.ROOT / name)
        mods = shadow / "modules"
        shutil.copytree(H.ROOT / "modules", mods)
        peaks = mods / "peaks.oxoflow"
        text = peaks.read_text(encoding="utf-8")
        # The broad MACS3 consumer itself now carries optional = true so the
        # optional alignment/filter skip chain propagates through it.
        macs3_block = text.split('name = "macs3_callpeak"', 1)[1].split("[[rules]]", 1)[0]
        assert "optional = true" in macs3_block
        opt_text = text
        proc = H.subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"],
            cwd=shadow, capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-3000:]
        mut_plan = json.loads(proc.stdout)
        mut_rules = H.rule_map(mut_plan)
        # 0.38.1 semantics: the planned producer is credited, so optional=true
        # does NOT optional-skip the rule on a clean tree.
        assert mut_rules["peaks::macs3_callpeak_S1_REP1"]["status"] == "run", mut_rules["peaks::macs3_callpeak_S1_REP1"]
        assert not any(x["rule"] == "peaks::macs3_callpeak_S1_REP1"
                       for x in mut_plan.get("optional_skipped", [])), mut_plan.get("optional_skipped")
        # Gate mutation (negative control): flipping !config.narrow_peak to
        # config.narrow_peak makes the broad branch skip. Broad-peak consumers
        # are switched off in this probe so the mutated producer has no active
        # expand_inputs consumer that would fail plan validation.
        extra = [
            "--arg", "skip_peak_qc=true", "--arg", "skip_peak_annotation=true",
            "--arg", "skip_consensus_peaks=true", "--arg", "skip_igv=true",
            "--arg", "skip_multiqc=true",
        ]
        proc = H.subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"] + extra,
            cwd=shadow, capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-3000:]
        baseline_extra = H.rule_map(json.loads(proc.stdout))
        assert baseline_extra["peaks::macs3_callpeak_S1_REP1"]["status"] == "run", \
            baseline_extra["peaks::macs3_callpeak_S1_REP1"]
        old_gate = "when = \"!config.narrow_peak && wildcard.control != ''\""
        # The broad MACS3 and FRiP rules share this exact gate text; mutate
        # the first occurrence (macs3_callpeak, which precedes frip_score).
        assert opt_text.count(old_gate) >= 1
        bad_gate = old_gate.replace('"!config.narrow_peak', '"config.narrow_peak', 1)
        peaks.write_text(opt_text.replace(old_gate, bad_gate, 1), encoding="utf-8")
        proc = H.subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"] + extra,
            cwd=shadow, capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-3000:]
        gate_plan = json.loads(proc.stdout)
        gate_rules = H.rule_map(gate_plan)
        # The engine prunes a when-false rule with all consumers disabled; it
        # must not be scheduled for execution (and if listed, must be skip).
        assert ("peaks::macs3_callpeak_S1_REP1" not in gate_rules
                or gate_rules["peaks::macs3_callpeak_S1_REP1"]["status"] == "skip"), \
            gate_rules.get("peaks::macs3_callpeak_S1_REP1")
        assert all("macs3_callpeak_S1_REP1" not in str(x)
                   for x in gate_plan.get("execution_order", [])), gate_plan.get("execution_order", [])[:5]
        # fixed tree runs the same rule on the clean tree
        fixed = _plan()
        assert H.rule_map(fixed)["peaks::macs3_callpeak_S1_REP1"]["status"] == "run"


@test
def static_contracts():
    # No tomllib dependency: parse the small static contract surface textually so
    # the suite runs on older Python 3 too (all test files are 3.8-grammar clean).
    main = (H.ROOT / "main.oxoflow").read_text(encoding="utf-8")
    meta_paths = re.findall(r'^metadata_file\s*=\s*"([^"]+)"', main, re.M)
    assert len(meta_paths) == 2 and meta_paths[0] == meta_paths[1], meta_paths
    assert (H.ROOT / meta_paths[0]).exists()
    assert 'fasta = "test/fixtures/references/genome.fa"' in main
    rule_count = len(re.findall(r"^\[\[rules\]\]$", main, re.M))
    for mod in sorted((H.ROOT / "modules").glob("*.oxoflow")):
        if mod.name.startswith("._"):
            continue
        text = mod.read_text(encoding="utf-8")
        assert "sed -i" not in text, f"{mod.name} uses non-portable sed -i"
        assert 'print $0 | "sort' not in text, f"{mod.name} hides sort failures inside awk"
        rule_count += len(re.findall(r"^\[\[rules\]\]$", text, re.M))
        for env_rel in re.findall(r'^conda\s*=\s*"([^"]+)"', text, re.M):
            assert (H.ROOT / env_rel).exists(), (mod.name, env_rel)
    meta = json.loads((H.ROOT / "metadata.json").read_text(encoding="utf-8"))
    assert meta["rule_count"] == rule_count == 93, (meta["rule_count"], rule_count)
    assert meta["installation"]["engine"] == "oxo-flow >= 0.38.1"
    # metadata.json scope must enumerate every rule defined in main/modules
    # (including the aggregate/per-antibody peak gates); registry tooling
    # consumes scope, so a count-only check would let it drift silently.
    rule_names = []
    src_paths = [H.ROOT / "main.oxoflow"] + sorted((H.ROOT / "modules").glob("*.oxoflow"))
    for path in src_paths:
        if path.name.startswith("._"):
            continue
        text = path.read_text(encoding="utf-8")
        for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
            m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            assert m, f"rule block without name in {path.name}"
            rule_names.append(m.group(1))
    scope = meta["scope"]
    assert len(scope) == len(set(scope)) == len(rule_names) == meta["rule_count"], (
        len(scope), len(set(scope)), len(rule_names), meta["rule_count"])
    assert scope == sorted(scope), "metadata.json scope must stay sorted"
    assert set(scope) == set(rule_names), (
        "metadata.json scope mismatch; missing=%s extra=%s" % (
            sorted(set(rule_names) - set(scope)), sorted(set(scope) - set(rule_names))))
    for gate_name in ("peak_aggregate_gate", "peak_aggregate_gate_narrow",
                      "peak_consensus_gate_multi", "peak_consensus_gate_multi_narrow"):
        assert gate_name in scope
    # every declared env spec exists and pins every non-pip dependency
    for spec in sorted((H.ROOT / "envs").glob("*.yaml")):
        if spec.name.startswith("._"):
            continue
        in_pip = False
        for line in spec.read_text(encoding="utf-8").splitlines():
            stripped = line.strip()
            if stripped == "- pip:":
                in_pip = True
                continue
            if in_pip and stripped.startswith("- "):
                pkg = stripped[2:].strip()
                assert "==" in pkg, f"unpinned pip package in {spec.name}: {pkg}"
                continue
            if stripped.startswith("- "):
                pkg = stripped[2:].strip()
                if pkg in ("conda-forge", "bioconda") or pkg == "pip":
                    continue
                assert "=" in pkg and "<" not in pkg and ">" not in pkg and "!=" not in pkg, (
                    f"unpinned package in {spec.name}: {pkg}"
                )
    star_env = (H.ROOT / "envs" / "star.yaml").read_text(encoding="utf-8")
    assert "gawk=5.1.0" in star_env
    # new helper scripts and the test suite must stay importable on Python 3.8 grammar
    for p in list((H.ROOT / "test").glob("*.py")) + list((H.ROOT / "test" / "stubs").glob("*.py")) + [
        H.ROOT / "scripts" / "metadata_antibodies.py",
        H.ROOT / "scripts" / "multiqc_config_with_library.py",
        H.ROOT / "scripts" / "multiqc_workflow_summary.py",
        H.ROOT / "scripts" / "check_metadata_sync.py",
    ] + list((H.ROOT / "scripts" / "_tomllib").glob("*.py")):
        ast.parse(p.read_text(encoding="utf-8"), feature_version=(3, 8))
    # MultiQC static config no longer hardcodes the default library suffix;
    # the per-run helper injects the configured single-library cleanup regex.
    mqc_assets = (H.ROOT / "assets" / "multiqc_config.yml").read_text(encoding="utf-8")
    assert '.Lb' not in mqc_assets
    for rel in ("modules/report.oxoflow", "modules/report_multi.oxoflow"):
        text = (H.ROOT / rel).read_text(encoding="utf-8")
        assert "scripts/multiqc_config_with_library.py" in text
        assert "scripts/metadata_antibodies.py" in text or rel.endswith("report.oxoflow")

def main():
    failed = 0
    for fn in TESTS:
        try:
            fn()
            print(f"ok   {fn.__name__}")
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print(f"FAIL {fn.__name__}: {exc}")
    print(f"\nplan tests: {len(TESTS) - failed}/{len(TESTS)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
