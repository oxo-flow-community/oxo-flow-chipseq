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
              "align::bwa_mem_library_Lb_S1_REP1", "align::mergesamfiles_S1_REP1",
              "align::flagstat_align_library_Lb_S1_REP1", "align::idxstats_align_library_Lb_S1_REP1",
              "peaks::macs3_callpeak_S1_REP1", "peaks::frip_score_S1_REP1",
              "consensus::annotate_boolean_peaks", "report::igv", "report::multiqc",
              "report::multiqc_workflow_summary"):
        H.assert_runs(p, r)
    for r in ("report::igv_multi", "report::multiqc_multi", "report::igv_narrow",
              "report::multiqc_narrow", "consensus::annotate_boolean_peaks_narrow",
              "consensus::deseq2_qc"):
        H.assert_skips(p, r)
    # oxo-flow 0.38 resolves `optional` against files on disk at plan time;
    # none of the required rule-gated producers may be reported as optional-skipped.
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
    assert not [n for n in H.rule_map(p) if n.startswith("report::igv_library_")]


@test
def skip_matrix_keeps_dependents_runnable():
    cases = {
        "skip_fastqc": ("skip", ["qc::fastqc_library_Lb_S1_REP1"]),
        "skip_qc": ("skip", ["qc::fastqc_library_Lb_S1_REP1"]),
        "skip_trimming": ("skip", ["qc::trimgalore_library_Lb_S1_REP1"]),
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
                  "report::igv_narrow", "report::multiqc_narrow",
                  "align::bwa_mem_library_Lb_S1_REP1")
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
    """Re-introducing `optional = true` on a planned-producer consumer must
    make the clean-tree 0.38 plan skip it again; the fixed tree keeps it run."""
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
        old_block = (
            'output = [\n'
            '    "results/bwa/merged_library/macs3/broad_peak/{pair_id}_peaks.broadPeak",\n'
            '    "results/bwa/merged_library/macs3/broad_peak/{pair_id}_peaks.xls",\n'
            ']\n'
        )
        assert text.count(old_block) == 1
        peaks.write_text(text.replace(old_block, old_block + "optional = true\n", 1), encoding="utf-8")
        proc = H.subprocess.run(
            [H.OXO, "dry-run", "main.oxoflow", "--rerun", "--json"],
            cwd=shadow, capture_output=True, text=True, timeout=180,
        )
        assert proc.returncode == 0, proc.stderr[-3000:]
        mut_plan = json.loads(proc.stdout)
        mut_rules = H.rule_map(mut_plan)
        assert mut_rules["peaks::macs3_callpeak_S1_REP1"]["status"] == "skip", mut_rules["peaks::macs3_callpeak_S1_REP1"]
        assert any(x["rule"] == "peaks::macs3_callpeak_S1_REP1"
                   for x in mut_plan.get("optional_skipped", [])), mut_plan.get("optional_skipped")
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
        rule_count += len(re.findall(r"^\[\[rules\]\]$", text, re.M))
        for env_rel in re.findall(r'^conda\s*=\s*"([^"]+)"', text, re.M):
            assert (H.ROOT / env_rel).exists(), (mod.name, env_rel)
    meta = json.loads((H.ROOT / "metadata.json").read_text(encoding="utf-8"))
    assert meta["rule_count"] == rule_count == 84, (meta["rule_count"], rule_count)
    assert meta["installation"]["engine"] == "oxo-flow >= 0.38.0"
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
