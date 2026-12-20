#!/usr/bin/env python3
"""Executed tests for scripts/deseq2_qc.r using real Rscript.

The repository's R script is executed end-to-end with minimal in-repo R package
stubs (test/r_stubs: optparse, DESeq2, ggplot2, RColorBrewer, pheatmap,
S4Vectors) installed into a temporary R library. The stubs implement just the
API used by deseq2_qc.r and emulate the two behaviours that matter here:
- varianceStabilizingTransformation errors on low-variance normalized counts;
- pheatmap errors when derived breaks are duplicated (all-equal distances).

No external CRAN/Bioconductor packages are needed; CI installs R (r-base-core).
Executed cases:
  1. VST success -> metadata(dds)$qc_transform == "vst", heatmap with normal breaks
  2. low-variance VST error -> warning, log2 fallback, fallback metadata
  3. degenerate all-equal distances -> explicit unique pheatmap breaks, heatmap rendered
Mutation checks run the pre-PR main (d7aef2a) VST/heatmap logic and verify that
the new assertions fail on it.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "scripts" / "deseq2_qc.r"
STUB_SRC = ROOT / "test" / "r_stubs"
PREFIX = "H3K4me3.consensus_peaks"
SAMPLES = ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"]

NAMESPACES = {
    "optparse": 'exportPattern(".")\n',
    "S4Vectors": 'export(metadata)\nexport("metadata<-")\n',
    "DESeq2": 'exportPattern(".")\nexport("assay<-")\n',
    "ggplot2": ('exportPattern(".")\n'
                'S3method(print,stub_ggplot)\n'
                'S3method("+",stub_ggplot)\n'),
    "RColorBrewer": 'exportPattern(".")\n',
    "pheatmap": 'exportPattern(".")\n',
}

# Count matrices use featureCounts layout: line 1 is skipped, line 2 is the
# header, columns 1-6 are annotation (id_col=1, count_col=7).
CASES = {
    "vst_success": {
        "rows": [
            [10, 20, 30, 40],
            [25, 35, 15, 20],
            [100, 90, 80, 70],
            [5, 8, 12, 16],
            [50, 40, 30, 20],
            [7, 9, 11, 13],
        ],
        "transform": "vst",
        "explicit": "FALSE",
        "warning": False,
    },
    "vst_fallback": {
        "rows": [
            [100, 100, 100, 100],
            [100, 99, 100, 100],
            [100, 100, 99, 100],
            [100, 100, 100, 99],
            [50, 50, 50, 50],
            [60, 59, 60, 60],
        ],
        "transform": "log2(normalized+1)_fallback",
        "explicit": "FALSE",
        "warning": True,
    },
    "degenerate_heatmap": {
        "rows": [
            [10, 10, 10, 10],
            [20, 20, 20, 20],
            [30, 30, 30, 30],
            [40, 40, 40, 40],
            [5, 5, 5, 5],
            [25, 25, 25, 25],
        ],
        "transform": "log2(normalized+1)_fallback",
        "explicit": "TRUE",
        "warning": True,
    },
}

# Exact pre-PR (main d7aef2a) blocks restored by the mutation helper.
OLD_VST_BLOCK = '''if (!opt$vst) {
    vst_name <- "rlog"
    rld      <- rlog(dds)
} else {
    vst_name <- "vst"
    # VST fits a dispersion curve, which collapses on low-variance data
    # (DESeq2: "all gene-wise dispersion estimates are within 2 orders of
    # magnitude from the minimum value" — common on synthetic fixtures and
    # heavily filtered count tables). Fall back to log2-normalized counts
    # so the PCA/clustering QC still renders: every output the rule
    # declares (tables, plots pdf, dds.RData) must be produced.
    rld <- tryCatch(
        varianceStabilizingTransformation(dds),
        error = function(e) {
            warning("VST failed on low-variance data (", conditionMessage(e),
                    "); using log2(normalized counts + 1) for PCA/clustering",
                    call. = FALSE)
            log2(counts(dds, normalized = TRUE) + 1)
        }
    )
}'''

OLD_HEATMAP_BLOCK = '''# pheatmap dies with "'breaks' are not unique" (via scale_vec_colours -> cut)
# when every distance is identical — the degenerate low-variance case that
# the VST fallback above already handles. The PCA pages are already drawn;
# skip the heatmap page rather than abort the whole PDF.
tryCatch(
    pheatmap(
        sampleDistMatrix,
        clustering_distance_rows=sampleDists,
        clustering_distance_cols=sampleDists,
        col=colors,
        main=paste("Euclidean distance between", vst_name, "of samples")
    ),
    error = function(e) {
        warning("Sample-distance heatmap failed on degenerate (low-variance) data (",
                conditionMessage(e), "); skipping heatmap page", call. = FALSE)
    }
)'''


def build_stub_library(tmpdir):
    r_bin = shutil.which("R")
    rscript = shutil.which("Rscript")
    if not r_bin or not rscript:
        raise AssertionError(
            "Rscript and R CMD INSTALL are required for executed DESeq2 QC tests; "
            "install R (CI installs r-base-core)"
        )
    lib = Path(tmpdir) / "rlib"
    lib.mkdir(parents=True)
    source_root = Path(tmpdir) / "rstubsrc"
    for package, namespace in NAMESPACES.items():
        pkg_dir = source_root / package
        (pkg_dir / "R").mkdir(parents=True)
        (pkg_dir / "DESCRIPTION").write_text(
            "Package: {0}\n"
            "Version: 0.0.1\n"
            "Title: Minimal DESeq2 QC test stub {0}\n"
            "Description: Minimal in-repo test stub for scripts/deseq2_qc.r.\n"
            "License: MIT\n"
            "Encoding: UTF-8\n".format(package),
            encoding="utf-8",
        )
        (pkg_dir / "NAMESPACE").write_text(namespace, encoding="utf-8")
        shutil.copyfile(STUB_SRC / "{0}.R".format(package), pkg_dir / "R" / "stub.R")
        proc = subprocess.run(
            [r_bin, "CMD", "INSTALL", "--no-multiarch", "--no-byte-compile",
             "--no-test-load", "-l", str(lib), str(pkg_dir)],
            capture_output=True, text=True,
        )
        if proc.returncode != 0:
            raise AssertionError(
                "installing R stub package {0} failed:\n{1}\n{2}".format(
                    package, proc.stdout[-2000:], proc.stderr[-2000:]
                )
            )
    return rscript, lib


def write_counts(path, rows):
    lines = ["# Program:featureCounts v2.0.1; Command:stub"]
    header = ["Geneid", "Chr", "Start", "End", "Strand", "Length"] + [
        "{0}.mLb.clN.sorted.bam".format(sample) for sample in SAMPLES
    ]
    lines.append("\t".join(header))
    for idx, values in enumerate(rows, 1):
        lines.append("\t".join(
            ["gene{0}".format(idx), "chr1", str(idx * 100), str(idx * 100 + 50),
             "+", "50"] + [str(v) for v in values]
        ))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_transform(rscript, lib, rds_path):
    env = os.environ.copy()
    env["R_LIBS"] = str(lib)
    env["R_LIBS_USER"] = str(lib)
    env["STUB_RDS_PATH"] = str(rds_path)
    code = (
        'x <- readRDS(Sys.getenv("STUB_RDS_PATH")); '
        'm <- S4Vectors::metadata(x)$qc_transform; '
        'if (is.null(m)) m <- ""; cat(m, "\\n", sep = "")'
    )
    proc = subprocess.run(
        [rscript, "-e", code], env=env, capture_output=True, text=True,
    )
    if proc.returncode != 0:
        raise AssertionError("reading dds metadata failed:\n{0}".format(proc.stderr[-2000:]))
    return proc.stdout.strip()


def parse_pheat_log(path):
    if not path.exists():
        raise AssertionError("pheatmap stub log was not written: {0}".format(path))
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise AssertionError("pheatmap stub log is empty")
    fields = {}
    for token in lines[-1].split():
        if "=" in token:
            key, value = token.split("=", 1)
            fields[key] = value
    return fields, lines


def run_case(script_path, rows, rscript, lib, workdir, label, expect_rc=0):
    counts = workdir / "{0}.counts.tsv".format(label)
    write_counts(counts, rows)
    outdir = workdir / "{0}_out".format(label)
    outdir.mkdir(parents=True, exist_ok=True)
    log = workdir / "{0}.pheatmap.log".format(label)
    env = os.environ.copy()
    env["R_LIBS"] = str(lib)
    env["R_LIBS_USER"] = str(lib)
    env["DESEQ2_STUB_PHEATMAP_LOG"] = str(log)
    cmd = [
        rscript, str(script_path),
        "--count_file", str(counts),
        "--outdir", str(outdir),
        "--outprefix", PREFIX,
        "--cores", "1",
        "--id_col", "1",
        "--sample_suffix", ".mLb.clN.sorted.bam",
        "--count_col", "7",
        "--vst", "TRUE",
    ]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if proc.returncode != expect_rc:
        raise AssertionError(
            "{0}: rc={1} expected {2}\nstdout:\n{3}\nstderr:\n{4}".format(
                label, proc.returncode, expect_rc,
                proc.stdout[-3000:], proc.stderr[-3000:]
            )
        )
    result = {"proc": proc, "outdir": outdir, "log": log}
    if expect_rc == 0:
        result["transform"] = read_transform(rscript, lib, outdir / (PREFIX + ".rds"))
        result["pheat"], result["pheat_lines"] = parse_pheat_log(log)
        for suffix in (".pca.vals.txt", ".sample.dists.txt", ".plots.pdf",
                       ".dds.RData", ".rds"):
            out_file = outdir / (PREFIX + suffix)
            assert out_file.exists() and out_file.stat().st_size > 0, out_file
    return result


def check_new_contract(result, case):
    stderr = result["proc"].stderr
    if result["transform"] != case["transform"]:
        raise AssertionError(
            "qc_transform={0!r}, expected {1!r}".format(result["transform"], case["transform"])
        )
    fields = result["pheat"]
    if fields.get("explicit") != case["explicit"]:
        raise AssertionError("pheatmap explicit={0!r}, expected {1!r}".format(
            fields.get("explicit"), case["explicit"]))
    if fields.get("unique") != "TRUE":
        raise AssertionError("pheatmap breaks were not unique: {0}".format(fields))
    if fields.get("covers") != "TRUE":
        raise AssertionError("pheatmap breaks did not cover the matrix: {0}".format(fields))
    if case["warning"]:
        if "VST failed on low-variance data" not in stderr:
            raise AssertionError("expected low-variance fallback warning:\n{0}".format(stderr))
        if "using log2(normalized counts + 1)" not in stderr:
            raise AssertionError("expected log2 fallback warning:\n{0}".format(stderr))
    elif "VST failed" in stderr:
        raise AssertionError("unexpected VST fallback warning:\n{0}".format(stderr))
    if "skipping heatmap page" in stderr:
        raise AssertionError("heatmap was silently skipped:\n{0}".format(stderr))


def make_old_main_script(source):
    """Restore the pre-PR main (d7aef2a) VST and heatmap blocks."""
    out = source
    vst_start = out.index("vst_fallback <- FALSE\n")
    matrix_marker = "if (is.matrix(rld)) {"
    vst_end = out.index(matrix_marker, vst_start)
    out = out[:vst_start] + OLD_VST_BLOCK + "\n\n" + out[vst_end:]
    meta_start = out.index("S4Vectors::metadata(dds)$qc_transform <- if (vst_fallback) {")
    meta_end = out.index("save(dds,file=DDSFile)", meta_start)
    out = out[:meta_start] + out[meta_end:]
    heat_start = out.index("# pheatmap derives breaks from range(mat);")
    heat_end = out.index("## WRITE SAMPLE DISTANCES TO FILE", heat_start)
    out = out[:heat_start] + OLD_HEATMAP_BLOCK + "\n\n" + out[heat_end:]
    assert "S4Vectors::metadata(dds)$qc_transform" not in out
    assert "heatmap_breaks" not in out
    assert "vst_result" not in out
    return out


def main():
    failures = 0
    try:
        with tempfile.TemporaryDirectory(prefix="chip-deseq2-r-") as tmp:
            tmpdir = Path(tmp)
            rscript, lib = build_stub_library(tmpdir)
            script = SCRIPT.read_text(encoding="utf-8")

            # Positive: executed VST success, low-variance fallback, degenerate heatmap.
            for name, case in CASES.items():
                result = run_case(SCRIPT, case["rows"], rscript, lib, tmpdir, name)
                check_new_contract(result, case)
                print("ok   executed {0}: transform={1} pheat_explicit={2}".format(
                    name, result["transform"], result["pheat"].get("explicit")))

            # Mutation: run the pre-PR main script logic; every new contract
            # check that it violates must fail (transform for success/fallback;
            # explicit unique breaks for degenerate; warning on skip).
            old_script = tmpdir / "deseq2_qc_old_main.r"
            old_script.write_text(make_old_main_script(script), encoding="utf-8")
            parse_old = subprocess.run(
                [rscript, "-e", 'parse(file = commandArgs(TRUE)[1])', str(old_script)],
                capture_output=True, text=True,
            )
            assert parse_old.returncode == 0, parse_old.stderr
            old_success = run_case(old_script, CASES["vst_success"]["rows"],
                                   rscript, lib, tmpdir, "old_success")
            assert old_success["transform"] == "", "old main unexpectedly recorded qc_transform"
            try:
                check_new_contract(old_success, CASES["vst_success"])
                raise AssertionError("new VST-success contract accepted old main script")
            except AssertionError as exc:
                assert "qc_transform" in str(exc), exc
            old_fallback = run_case(old_script, CASES["vst_fallback"]["rows"],
                                    rscript, lib, tmpdir, "old_fallback")
            assert old_fallback["transform"] == ""
            try:
                check_new_contract(old_fallback, CASES["vst_fallback"])
                raise AssertionError("new fallback contract accepted old main script")
            except AssertionError as exc:
                assert "qc_transform" in str(exc), exc
            old_degenerate = run_case(old_script, CASES["degenerate_heatmap"]["rows"],
                                      rscript, lib, tmpdir, "old_degenerate")
            assert old_degenerate["transform"] == ""
            assert "skipping heatmap page" in old_degenerate["proc"].stderr
            assert old_degenerate["pheat"].get("unique") == "FALSE"
            try:
                check_new_contract(old_degenerate, CASES["degenerate_heatmap"])
                raise AssertionError("new degenerate-heatmap contract accepted old main script")
            except AssertionError:
                pass
            print("ok   mutation: pre-PR main script fails the new VST/metadata/heatmap assertions")
    except Exception as exc:  # noqa: BLE001
        failures += 1
        print("FAIL test_deseq2_r:")
        traceback.print_exc()
        print("error: {0}".format(exc))
    print("\ndeseq2 R tests: {0}".format("PASS" if failures == 0 else "FAIL"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
