#!/usr/bin/env bash
# Acceptance test for the oxo-flow-chipseq port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
REPO=$PWD
OXO=${OXO:-oxo-flow}
TMPBASE=$(mktemp -d "${TMPDIR:-/tmp}/chipseq-test.XXXXXX")
trap 'rm -rf "$TMPBASE"' EXIT

# Plan states are asserted against `dry-run --rerun` so leftover results/
# never flip scheduled rules to "up-to-date".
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

echo "==> dry-run: default broad/single-antibody path"
"$OXO" dry-run main.oxoflow --rerun > "$TMPBASE/plan-default.txt" 2>&1
grep -Eq "would (run|execute)|To execute:|would execute" "$TMPBASE/plan-default.txt"
for r in qc::fastqc_S1_REP1 qc::trimgalore_S1_REP1 \
         align::mergesamfiles_S1_REP1 align::markduplicates_S1_REP1 \
         filter::bamtools_filter_S1_REP1 filter::sort_name_S1_REP1 \
         filter::bam_remove_orphans_S1_REP1 filter::sort_filter_S1_REP1 \
         filter::picard_collectmultiplemetrics_S1_REP1 filter::phantompeakqualtools_S1_REP1 \
         filter::multiqc_custom_phantompeakqualtools_S1_REP1 \
         peaks::macs3_callpeak_S1_REP1 peaks::frip_score_S1_REP1 \
         consensus::annotate_boolean_peaks report::igv report::multiqc; do
    plan_has run "$r" "$TMPBASE/plan-default.txt" \
        || { echo "default plan: $r not scheduled"; exit 1; }
done
for r in peaks::macs3_callpeak_narrow_S1_REP1 peaks::frip_score_narrow_S1_REP1 \
         consensus::annotate_boolean_peaks_narrow consensus::deseq2_qc \
         consensus::deseq2_qc_narrow consensus::annotate_boolean_peaks_multi_H3K4me3 \
         consensus::deseq2_qc_multi_H3K4me3 report::igv_narrow report::multiqc_narrow; do
    if plan_has run "$r" "$TMPBASE/plan-default.txt"; then
        echo "default plan: $r must not run"; exit 1
    fi
done
echo "  broad/single-antibody rules on; narrow/multi twins off"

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
         consensus::macs3_consensus_multi_H3K4me3; do
    plan_has run "$r" "$TMPBASE/plan-multi.txt" \
        || { echo "multi plan: $r not scheduled"; exit 1; }
done
for r in consensus::annotate_boolean_peaks consensus::deseq2_qc consensus::macs3_consensus; do
    if plan_has run "$r" "$TMPBASE/plan-multi.txt"; then
        echo "multi plan: $r must not run"; exit 1
    fi
done
echo "  per-antibody consensus on; single-antibody consensus off"

echo "==> dry-run: multi-library keeps STAR logs keyed and merge single-instance"
"$OXO" dry-run main.oxoflow --rerun --arg aligner=star --arg library_ids=Lb,Lb2 > "$TMPBASE/plan-lib2.txt" 2>&1
plan_has run align::mergesamfiles_S1_REP1 "$TMPBASE/plan-lib2.txt" \
    || { echo "lib2 plan: mergesamfiles aggregation not scheduled"; exit 1; }
if grep -q 'align::mergesamfiles_library_' "$TMPBASE/plan-lib2.txt"; then
    echo "lib2 plan: mergesamfiles still fans out per library"; exit 1
fi
for p in results/bwa/library/log/S1_REP1.Lb.Log.final.out \
         results/bwa/library/log/S1_REP1.Lb2.Log.final.out; do
    grep -Fq -- "$p" "$TMPBASE/plan-lib2.txt" \
        || { echo "lib2 plan: STAR log not library-keyed: $p"; exit 1; }
done
[ "$(grep -cE '^  [0-9]+\. report::igv  \[run' "$TMPBASE/plan-lib2.txt")" -eq 1 ] \
    || { echo "lib2 plan: report::igv fanned out unexpectedly"; exit 1; }
echo "  STAR logs keyed by library; mergesamfiles one instance per pair; reports not fanned out"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > "$TMPBASE/debug.txt" 2>&1
if grep -Eq '\{(pair_id|control|experiment|antibody|config\.|output\[|threads\}|memory\})' "$TMPBASE/debug.txt"; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi

echo "==> debug: changed rules use per-rule scratch dirs and strict guards"
for pat in \
    'mktemp -d "${TMPDIR:-/tmp}/mergesamfiles.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/markduplicates.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/picard_collectmultiplemetrics.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/phantompeakqualtools.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/multiqc_custom_phantompeakqualtools.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/annotate_boolean_peaks.H3K4me3.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/deseq2_qc.H3K4me3.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/macs3_callpeak.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/fastqc.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/trimgalore.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/igv.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/multiqc.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/bwa_mem.' \
    'mktemp -d "${TMPDIR:-/tmp}/star_align.' \
    'mktemp -d "${TMPDIR:-/tmp}/chromap_align.' \
    'mktemp -d "${TMPDIR:-/tmp}/sort_align.' \
    'mktemp -d "${TMPDIR:-/tmp}/sort_name.' \
    'mktemp -d "${TMPDIR:-/tmp}/bamtools_filter.' \
    'mktemp -d "${TMPDIR:-/tmp}/bam_remove_orphans.' \
    'mktemp -d "${TMPDIR:-/tmp}/sort_filter.' \
    '--TMP_DIR "$SCRATCH"' \
    'export TMPDIR="$SCRATCH"' \
    'samtools sort -T "$SCRATCH/sort"' \
    'macs3 callpeak $PEAK_ARGS --outdir "$SCRATCH"' \
    'sort -T "${TMPDIR:-/tmp}"' \
    'mktemp -d "${TMPDIR:-/tmp}/bedtools_genomecov.S1_REP1.XXXXXX"' \
    'bedtools_genomecov: no mapped-read count' \
    'bedtools_genomecov produced an empty bedGraph' \
    'sort -T "$SCRATCH" -k1,1 -k2,2n' \
    'python3 scripts/bampe_rm_orphan.py "$SCRATCH/S1_REP1.mLb.clN.name.sorted.bam" "$SCRATCH/S1_REP1.mLb.clN.bam" --only_fr_pairs' \
    'results/bwa/library/log/S1_REP1.Lb.Log.final.out' \
    'trap '\''rm -rf "$SCRATCH"'\'' EXIT' \
    'rm -f results/bwa/merged_library/picard_metrics/S1_REP1.mLb.clN.sorted.CollectMultipleMetrics.alignment_summary_metrics' \
    'produced empty metrics' \
    'did not produce' \
    'produced an empty'; do
    grep -Fq -- "$pat" "$TMPBASE/debug.txt" \
        || { echo "debug output missing expected expansion: $pat"; exit 1; }
done
for pat in \
    'mktemp -d "${TMPDIR:-/tmp}/macs3_callpeak_narrow.S1_REP1.XXXXXX"' \
    'mktemp -d "${TMPDIR:-/tmp}/frip_score_narrow.S1_REP1.XXXXXX"'; do
    grep -Fq -- "$pat" "$TMPBASE/plan-narrow.txt" \
        || { echo "narrow plan missing expected expansion: $pat"; exit 1; }
done
if grep -Eq -- '--TMP_DIR tmp|TMPDIR=.*PWD.*tmp|> tmp\.txt|tmp\.[A-Za-z0-9_]+\.filtered\.bam|samtools sort .* -T (S1|C1)_REP|CollectMultipleMetrics.*--OUTPUT (S1|C1)_REP|--savp="(S1|C1)_REP|-o "(S1|C1)_REP[^/]*\.Lb\.sam|sort -T '\''\.\''|multiqc_config\.yml multiqc_config\.yml|> (bigwig|peaks|consensus|replace_paths|igv_files_orig|igv_session)\.' "$TMPBASE/debug.txt"; then
    echo "fixed shared scratch name in rendered shells"
    exit 1
fi
echo "  no fixed shared scratch names in rendered shells"

echo "==> igv script writes its sidecar beside the session, not in cwd"
mkdir -p "$TMPBASE/igv/work"
printf 'results/foo.bed\t0,0,178\n' > "$TMPBASE/igv/list.txt"
: > "$TMPBASE/igv/replace.txt"
( cd "$TMPBASE/igv/work" && python3 "$REPO/scripts/igv_files_to_session.py" \
    "$TMPBASE/igv/out/igv_session.xml" "$TMPBASE/igv/list.txt" \
    "$TMPBASE/igv/replace.txt" genome.fa --path_prefix '../../' )
[ -s "$TMPBASE/igv/out/igv_session.xml" ] || { echo "igv session XML not written"; exit 1; }
[ -s "$TMPBASE/igv/out/igv_files.txt" ] || { echo "igv sidecar not written beside XML"; exit 1; }
[ ! -e "$TMPBASE/igv/work/igv_files.txt" ] || { echo "igv sidecar leaked into cwd"; exit 1; }
echo "  sidecar stays with the session XML"

echo "PASS"
