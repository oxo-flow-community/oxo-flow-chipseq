#!/usr/bin/env bash
# Acceptance test for the oxo-flow-chipseq port.
# Usage: OXO=/path/to/oxo-flow ./test/run.sh   (defaults to oxo-flow on PATH)
set -euo pipefail
cd "$(dirname "$0")/.."
REPO=$PWD
OXO=${OXO:-oxo-flow}
TMPBASE=$(mktemp -d "${TMPDIR:-/tmp}/chipseq-test.XXXXXX")
trap 'rm -rf "$TMPBASE"' EXIT

plan_has() { # state rule file  (state is "run" or "skip")
    grep -Eq "^  [0-9]+\. $2  \[$1" "$3"
}

echo "==> validate"
"$OXO" validate main.oxoflow > "$TMPBASE/validate.txt" 2>&1
tail -3 "$TMPBASE/validate.txt"
if grep -Eq 'SCI-AGG-RACE.*align::mergesamfiles' "$TMPBASE/validate.txt"; then
    echo "validate: mergesamfiles still fans out per library (SCI-AGG-RACE)"
    exit 1
fi

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow > "$TMPBASE/lint.txt" 2>&1
tail -1 "$TMPBASE/lint.txt"
if grep -Eq 'SCI-AGG-RACE.*align::mergesamfiles' "$TMPBASE/lint.txt"; then
    echo "lint: mergesamfiles still fans out per library (SCI-AGG-RACE)"
    exit 1
fi

echo "==> metadata_file sync guard ([workflow] vs [config])"
python3 scripts/check_metadata_sync.py
python3 scripts/check_metadata_sync.py --profile multi_antibody
awk 'BEGIN{n=0} /^metadata_file = /{n++; if(n==2){sub(/samples\.tsv/,"drift.tsv")}} {print}' \
    main.oxoflow > "$TMPBASE/drift.oxoflow"
if python3 scripts/check_metadata_sync.py "$TMPBASE/drift.oxoflow" \
        >"$TMPBASE/drift.out" 2>"$TMPBASE/drift.err"; then
    echo "metadata sync guard did not reject a drifted [config] metadata_file" >&2
    exit 1
fi
if ! grep -q 'differ' "$TMPBASE/drift.err"; then
    echo "metadata sync guard rejected the drifted workflow for the wrong reason:" >&2
    cat "$TMPBASE/drift.err" >&2
    exit 1
fi
echo "  matched paths/coverage pass; drifted path fails closed with 'differ'"

echo "==> dry-run: default broad/single-antibody path"
"$OXO" dry-run main.oxoflow --rerun > "$TMPBASE/plan-default.txt" 2>&1
grep -Eq "would (run|execute)|To execute:|would execute" "$TMPBASE/plan-default.txt"
for r in qc::fastqc_library_Lb_S1_REP1 qc::trimgalore_library_Lb_S1_REP1 \
         align::bwa_mem_library_Lb_S1_REP1 align::mergesamfiles_S1_REP1 \
         align::flagstat_align_library_Lb_S1_REP1 \
         filter::bamtools_filter_S1_REP1 filter::sort_name_S1_REP1 \
         filter::bam_remove_orphans_S1_REP1 filter::sort_filter_S1_REP1 \
         filter::picard_collectmultiplemetrics_S1_REP1 filter::phantompeakqualtools_S1_REP1 \
         filter::multiqc_custom_phantompeakqualtools_S1_REP1 \
         tracks::deeptools_plotfingerprint_S1_REP1 \
         peaks::macs3_callpeak_S1_REP1 peaks::frip_score_S1_REP1 \
         peaks::multiqc_custom_peaks_S1_REP1 peaks::homer_annotatepeaks_S1_REP1 \
         consensus::annotate_boolean_peaks report::igv report::multiqc; do
    plan_has run "$r" "$TMPBASE/plan-default.txt" \
        || { echo "default plan: $r not scheduled"; exit 1; }
done
for r in peaks::macs3_callpeak_narrow_S1_REP1 consensus::annotate_boolean_peaks_narrow \
         consensus::deseq2_qc consensus::annotate_boolean_peaks_multi_H3K4me3 \
         report::igv_narrow report::multiqc_narrow report::igv_multi report::multiqc_multi; do
    if plan_has run "$r" "$TMPBASE/plan-default.txt"; then
        echo "default plan: $r must not run"; exit 1
    fi
done
if grep -q 'optional inputs missing' "$TMPBASE/plan-default.txt"; then
    echo "default plan: required rules were optional-skipped"; exit 1
fi
echo "  broad/single-antibody rules on; narrow/multi twins off"

echo "==> dry-run: multi-library fans read QC/alignment per library and merges once"
"$OXO" dry-run main.oxoflow --rerun --arg library_ids=Lb,Lb2 > "$TMPBASE/plan-lib2.txt" 2>&1
for r in qc::fastqc_library_Lb_S1_REP1 qc::fastqc_library_Lb2_S1_REP1 \
         qc::trimgalore_library_Lb2_S1_REP1 align::bwa_mem_library_Lb2_S1_REP1 \
         align::sort_align_library_Lb2_S1_REP1 align::mergesamfiles_S1_REP1; do
    plan_has run "$r" "$TMPBASE/plan-lib2.txt" \
        || { echo "lib2 plan: $r not scheduled"; exit 1; }
done
if grep -q 'align::mergesamfiles_library_' "$TMPBASE/plan-lib2.txt"; then
    echo "lib2 plan: mergesamfiles still fans out per library"; exit 1
fi
grep -Fq 'test/fixtures/raw/S1_REP1.Lb2_R1.fastq.gz' "$TMPBASE/plan-lib2.txt" \
    || { echo "lib2 plan: Lb2 FASTQ input not bound"; exit 1; }
grep -Fq 'results/trimgalore/S1_REP1.Lb2_1_val_1.fq.gz' "$TMPBASE/plan-lib2.txt" \
    || { echo "lib2 plan: Lb2 trimmed input not bound"; exit 1; }
[ "$(grep -cE '^  [0-9]+\. report::igv  \[run' "$TMPBASE/plan-lib2.txt")" -eq 1 ] \
    || { echo "lib2 plan: report::igv fanned out unexpectedly"; exit 1; }
echo "  distinct per-library FASTQ inputs; mergesamfiles one instance per pair"

echo "==> dry-run: narrow_peak flips the peak chain"
"$OXO" dry-run main.oxoflow --rerun narrow_peak=true > "$TMPBASE/plan-narrow.txt" 2>&1
for r in peaks::macs3_callpeak_narrow_S1_REP1 peaks::frip_score_narrow_S1_REP1 \
         consensus::annotate_boolean_peaks_narrow consensus::macs3_consensus_narrow \
         report::igv_narrow report::multiqc_narrow; do
    plan_has run "$r" "$TMPBASE/plan-narrow.txt" \
        || { echo "narrow plan: $r not scheduled"; exit 1; }
done
for r in peaks::macs3_callpeak_S1_REP1 peaks::frip_score_S1_REP1 \
         consensus::annotate_boolean_peaks report::igv report::multiqc \
         consensus::annotate_boolean_peaks_narrow_multi_H3K4me3; do
    if plan_has run "$r" "$TMPBASE/plan-narrow.txt"; then
        echo "narrow plan: $r must not run"; exit 1
    fi
done
echo "  narrow rules on; broad/multi twins off"

echo "==> dry-run: multiple_groups enables DESeq2 QC"
"$OXO" dry-run main.oxoflow --rerun multiple_groups=true > "$TMPBASE/plan-groups.txt" 2>&1
plan_has run consensus::deseq2_qc "$TMPBASE/plan-groups.txt" \
    || { echo "groups plan: deseq2_qc not scheduled"; exit 1; }
for r in consensus::deseq2_qc_narrow consensus::deseq2_qc_multi_H3K4me3; do
    if plan_has run "$r" "$TMPBASE/plan-groups.txt"; then
        echo "groups plan: $r must not run"; exit 1
    fi
done
echo "  deseq2_qc on; narrow/multi DESeq2 twins off"

echo "==> dry-run: multi_antibody profile activates grouped consensus"
"$OXO" dry-run main.oxoflow --profile multi_antibody --rerun > "$TMPBASE/plan-multi.txt" 2>&1
for r in consensus::annotate_boolean_peaks_multi_H3K4me3 \
         consensus::annotate_boolean_peaks_multi_H3K27ac \
         consensus::deseq2_qc_multi_H3K4me3 consensus::deseq2_qc_multi_H3K27ac \
         consensus::macs3_consensus_multi_H3K4me3 report::igv_multi report::multiqc_multi; do
    plan_has run "$r" "$TMPBASE/plan-multi.txt" \
        || { echo "multi plan: $r not scheduled"; exit 1; }
done
for r in consensus::annotate_boolean_peaks consensus::deseq2_qc consensus::macs3_consensus \
         report::igv report::multiqc; do
    if plan_has run "$r" "$TMPBASE/plan-multi.txt"; then
        echo "multi plan: $r must not run"; exit 1
    fi
done
echo "  per-antibody consensus on; single-antibody consensus off"

echo "==> plan matrix + executed stub shell tests"
OXO="$OXO" python3 test/test_plans.py
OXO="$OXO" python3 test/test_shells.py
OXO="$OXO" python3 test/test_review_fixes.py
OXO="$OXO" python3 test/test_audit_fixes.py
python3 test/test_deseq2_r.py

echo "==> igv script writes its sidecar beside the session, not in cwd"
mkdir -p "$TMPBASE/igv/work"
printf 'results/foo.bed\t0,0,178\n' > "$TMPBASE/igv/list.txt"
: > "$TMPBASE/igv/replace.txt"
( cd "$TMPBASE/igv/work" && python3 "$REPO/scripts/igv_files_to_session.py" \
    "$TMPBASE/igv/out/igv_session.xml" "$TMPBASE/igv/list.txt" \
    "$TMPBASE/igv/replace.txt" genome.fa --path_prefix '../../../' )
[ -s "$TMPBASE/igv/out/igv_session.xml" ] || { echo "igv session XML not written"; exit 1; }
[ -s "$TMPBASE/igv/out/igv_files.txt" ] || { echo "igv sidecar not written beside XML"; exit 1; }
[ ! -e "$TMPBASE/igv/work/igv_files.txt" ] || { echo "igv sidecar leaked into cwd"; exit 1; }
echo "  sidecar stays with the session XML"

echo "PASS"
