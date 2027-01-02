#!/usr/bin/env python3
"""Deterministic boundary stubs for executing oxo-flow-chipseq rule shells.

Installed under tool names (symlinks) by test/test_shells.py. Each stub behaves
like a minimal version of the real tool: it reads real (tiny) FASTQ/BAM-text
inputs, preserves numeric read counts, writes the declared outputs, and
supports STUB_<TOOL>_FAIL=1 / STUB_<TOOL>_NOOUT=1 failure injection.
"""
import gzip
import json
import os
import re
import shutil
import sys
from pathlib import Path

TOOL = Path(sys.argv[0]).name
ARGS = sys.argv[1:]


def log_args():
    dst = os.environ.get("STUB_ARGS_LOG")
    if dst:
        with open(dst, "a", encoding="utf-8") as fh:
            fh.write(json.dumps({"tool": TOOL, "argv": ARGS}) + "\n")


def env_flag(tool, kind):
    import re as _re
    name = _re.sub(r"[^A-Za-z0-9]", "_", tool).upper()
    return os.environ.get(f"STUB_{name}_{kind}") == "1"


def fail_or_noout(tool):
    if env_flag(tool, "FAIL"):
        print(f"stub {tool}: injected failure", file=sys.stderr)
        sys.exit(1)
    return env_flag(tool, "NOOUT")


def write(path, text="#stub\n"):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)
    return p


def open_text(path):
    p = Path(path)
    if str(p).endswith(".gz"):
        return gzip.open(p, "rt")
    return open(p, "r", encoding="utf-8")


def read_text(path):
    if str(path) == "-":
        return sys.stdin.read()
    p = Path(path)
    if not p.exists():
        return ""
    with open_text(p) as fh:
        return fh.read()


def read_names(path):
    names = []
    if str(path) == "-":
        data = sys.stdin.read()
        lines = data.splitlines()
    else:
        if not Path(path).exists():
            return names
        with open_text(path) as fh:
            lines = fh.read().splitlines()
    for line in lines:
        if line.startswith("@"):
            names.append(line[1:].split()[0])
    return names


def opt_values(flag):
    return [ARGS[i + 1] for i, a in enumerate(ARGS) if a == flag and i + 1 < len(ARGS)]


def opt_value(flag, default=None, last=False):
    vals = opt_values(flag)
    if not vals:
        return default
    return vals[-1] if last else vals[0]


def positionals(skip_values=(), argv=None):
    out, skip = [], False
    for a in (ARGS if argv is None else argv):
        if skip:
            skip = False
            continue
        if a in skip_values:
            skip = True
            continue
        if a.startswith("-"):
            continue
        out.append(a)
    return out


def emit_sam(reads):
    out = ["RGHEADER|@RG\\tID:stub"]
    out += [f"READ\t{r}\tflag=0" for r in reads]
    out += ["SECONDARY\tflag=256", "SUPPLEMENTARY\tflag=2048"]
    sys.stdout.write("\n".join(out) + "\n")


if TOOL == "fastqc":
    log_args()
    if fail_or_noout("fastqc"):
        sys.exit(0)
    outdir = opt_value("-o", ".")
    fqs = [a for a in ARGS if a.endswith(".fastq.gz")]
    for fq in fqs:
        stem = Path(fq).name[:-9]
        write(Path(outdir) / f"{stem}_fastqc.html", f"<html>{stem}</html>\n")
        write(Path(outdir) / f"{stem}_fastqc.zip", "PK\x03\x04stub\n")
    sys.exit(0)

if TOOL == "trim_galore":
    log_args()
    if fail_or_noout("trim_galore"):
        sys.exit(0)
    fqs = [a for a in ARGS if a.endswith("_1.fastq.gz") or a.endswith("_2.fastq.gz")]
    if len(fqs) < 2:
        print("trim_galore stub: missing FASTQ pair", file=sys.stderr)
        sys.exit(1)
    fq1, fq2 = fqs[-2], fqs[-1]
    prefix = fq1[:-len("_1.fastq.gz")]
    shutil.copyfile(fq1, f"{prefix}_1_val_1.fq.gz")
    shutil.copyfile(fq2, f"{prefix}_2_val_2.fq.gz")
    # Emit TrimGalore-shaped reports so the post-trim read-count filter shell
    # (upstream getTrimGaloreReadsAfterFiltering regexes) can parse them. The
    # default total is the real gzipped read count; tests inject boundary
    # counts with STUB_TRIM_TOTAL[_<prefix>] / STUB_TRIM_FILTERED[_<prefix>].
    key = re.sub(r"[^A-Za-z0-9]", "_", prefix).upper()
    total = os.environ.get(f"STUB_TRIM_TOTAL_{key}", os.environ.get("STUB_TRIM_TOTAL"))
    if total is None:
        total = str(len(read_names(fq2)))
    filtered = os.environ.get(f"STUB_TRIM_FILTERED_{key}", os.environ.get("STUB_TRIM_FILTERED", "0"))
    # TrimGalore 0.6.7 paired-end report wording (source lines 1392-1393 and
    # 2001-2002): each mate report has RUN STATISTICS and the
    # "sequences processed in total" line, but only the R2 report contains the
    # pair-length validation line that upstream reads. Emit the real wording so
    # the parser tests exercise the actual R2 report format.
    r1_report = (
        f"\nRUN STATISTICS FOR INPUT FILE: {prefix}_1.fastq.gz\n"
        "=============================================\n"
        f"{total} sequences processed in total\n"
    )
    r2_report = (
        f"\nRUN STATISTICS FOR INPUT FILE: {prefix}_2.fastq.gz\n"
        "=============================================\n"
        f"{total} sequences processed in total\n"
        f"Total number of sequences analysed for the sequence pair length validation: {total}\n"
        "\n"
        "Number of sequence pairs removed because at least one read was shorter "
        f"than the length cutoff (20 bp): {filtered} (0.00%)\n"
    )
    write(f"{prefix}_1.fastq.gz_trimming_report.txt", r1_report)
    write(f"{prefix}_2.fastq.gz_trimming_report.txt", r2_report)
    write(f"{prefix}_1_val_1_fastqc.html", "<html>stub</html>\n")
    write(f"{prefix}_2_val_2_fastqc.html", "<html>stub</html>\n")
    write(f"{prefix}_1_val_1_fastqc.zip", "PK\x03\x04stub\n")
    write(f"{prefix}_2_val_2_fastqc.zip", "PK\x03\x04stub\n")
    sys.exit(0)

if TOOL == "bwa":
    log_args()
    if fail_or_noout("bwa"):
        sys.exit(0)
    if ARGS and ARGS[0] == "index":
        prefix = opt_value("-p", "genome")
        for ext in ("amb", "ann", "bwt", "pac", "sa"):
            write(f"{prefix}.{ext}", f"stub {ext}\n")
        sys.exit(0)
    if ARGS and ARGS[0] == "mem":
        rg = opt_value("-R", "@RG\\tID:stub", last=True)
        pos = positionals(skip_values={"-R", "-t", "-T"})
        # bwa mem [opts] INDEX FQ1 FQ2
        pos = [p for p in pos if p != "mem"]
        fq1 = pos[-2] if len(pos) >= 2 else ""
        names = read_names(fq1)
        out = [f"RGHEADER|{rg}"]
        # Emit paired mapped records with coordinates so downstream samtools
        # view flag/quality/blacklist filtering (-f 0x1, -L/-U) has realistic
        # records to select; coordinates stay outside test fixture blacklists.
        out += [
            f"READ\t{n}\tflag=1\tmapq=60\tchr=chr1\tstart={60 + (i * 37) % 19000}\tend={110 + (i * 37) % 19000}"
            for i, n in enumerate(names)
        ]
        out += ["SECONDARY\tflag=256", "SUPPLEMENTARY\tflag=2048"]
        sys.stdout.write("\n".join(out) + "\n")
        sys.exit(0)
    print("bwa stub: unsupported", ARGS, file=sys.stderr)
    sys.exit(1)

if TOOL == "samtools":
    log_args()
    if fail_or_noout("samtools"):
        sys.exit(0)
    sub = ARGS[0] if ARGS else ""
    rest = ARGS[1:]
    if sub == "view":
        out = opt_value("-o", None)
        un_out = opt_value("-U", None)
        pos = positionals(skip_values={"-o", "-@", "-F", "-f", "-q", "-L", "-U", "--threads"}, argv=rest)
        inp = pos[-1] if pos else "-"
        # Faithful-enough samtools view filter model (sam_view.c 1.17):
        # -F/-f/-q/-L rejections ALL go to -U; headers are emitted to both.
        flag_off = 0
        for s in opt_values("-F"):
            flag_off |= int(s, 0)
        flag_on = 0
        for s in opt_values("-f"):
            flag_on |= int(s, 0)
        min_q = int(opt_value("-q", "0"), 0)
        bed = opt_value("-L", None)
        intervals = {}
        if bed:
            for line in read_text(bed).splitlines():
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split("\t")
                if len(f) >= 3:
                    intervals.setdefault(f[0], []).append((int(f[1]), int(f[2])))
        lines = read_text(inp).splitlines()
        headers = [ln for ln in lines if ln.startswith("@") or ln.startswith("RGHEADER|")]
        selected, rejected = [], []
        for ln in lines:
            if not ln.strip() or ln.startswith("@") or ln.startswith("RGHEADER|"):
                continue
            m = re.search(r"\bflag=(0x[0-9a-fA-F]+|\d+)", ln)
            flag = int(m.group(1), 0) if m else 0
            m = re.search(r"\bmapq=(\d+)", ln)
            mapq = int(m.group(1)) if m else 60
            m = re.search(r"\bchr=(\S+)", ln)
            chrom = m.group(1) if m else "chr1"
            m = re.search(r"\bstart=(\d+)", ln)
            start = int(m.group(1)) if m else 1
            m = re.search(r"\bend=(\d+)", ln)
            end = int(m.group(1)) if m else start + 1
            ok = (flag & flag_off) == 0 and (flag & flag_on) == flag_on and mapq >= min_q
            if ok and intervals:
                ok = any(start < be and end > bs for bs, be in intervals.get(chrom, []))
            (selected if ok else rejected).append(ln)
        sel_text = "\n".join(headers + selected) + ("\n" if headers or selected else "")
        rej_text = "\n".join(headers + rejected) + ("\n" if headers or rejected else "")
        if out:
            write(out, sel_text)
        else:
            sys.stdout.write(sel_text)
        if un_out:
            write(un_out, rej_text)
        sys.exit(0)
    if sub == "sort":
        out = opt_value("-o", None)
        pos = positionals(skip_values={"-o", "-T", "-@", "-O", "-m", "-l", "--threads", "--reference"}, argv=rest)
        inp = pos[-1] if pos else "-"
        text = read_text(inp)
        if out and out != "-":
            write(out, text)
        else:
            sys.stdout.write(text)
        sys.exit(0)
    if sub == "cat":
        pos = positionals(skip_values={"--threads", "-@"}, argv=rest)
        sys.stdout.write("".join(read_text(p) for p in pos))
        sys.exit(0)
    if sub == "index":
        pos = positionals(skip_values={"-@", "-m", "-b", "-c", "-o"}, argv=rest)
        inp = pos[0] if pos else ""
        out = pos[1] if len(pos) > 1 else inp + ".bai"
        write(out, "BAI\x01stub\n")
        sys.exit(0)
    if sub in ("stats", "flagstat", "idxstats"):
        pos = positionals(skip_values={"-@", "--threads", "--reference", "-r"}, argv=rest)
        inp = pos[-1] if pos else "-"
        names = [ln for ln in read_text(inp).splitlines() if ln.startswith("READ\t")]
        n = len(names)
        if sub == "stats":
            sys.stdout.write(f"SN\traw total sequences:\t{n}\n")
        elif sub == "flagstat":
            sys.stdout.write(f"{n} + 0 mapped (100.00% : N/A)\n{n} + 0 primary mapped (100.00% : N/A)\n")
        else:
            sys.stdout.write(f"chr1\t20000\t{n}\t0\n")
        sys.exit(0)
    if sub == "addreplacerg":
        rg = opt_value("-r", "@RG\\tID:stub", last=True)
        out = opt_value("-o", None)
        pos = positionals(skip_values={"-r", "-o", "-@", "-m"}, argv=rest)
        inp = pos[-1] if pos else "-"
        text = read_text(inp)
        lines = [ln for ln in text.splitlines() if not ln.startswith("RGHEADER|")]
        lines.insert(0, f"RGHEADER|{rg}")
        if out:
            write(out, "\n".join(lines) + "\n")
        else:
            sys.stdout.write("\n".join(lines) + "\n")
        sys.exit(0)
    if sub == "faidx":
        pos = positionals(skip_values={"-o"}, argv=rest)
        path = pos[0] if pos else ""
        # Model samtools faidx's real open: a dangling symlink (e.g. the old
        # $PWD/<absolute-path> bug) must fail instead of silently writing a .fai.
        if not path or not Path(path).exists():
            print(f"samtools stub: faidx: could not open '{path}'", file=sys.stderr)
            sys.exit(1)
        out = opt_value("-o", path + ".fai")
        write(out, "chr1\t20000\t1\t80\t81\nchr2\t10000\t20100\t80\t81\n")
        sys.exit(0)
    print("samtools stub: unsupported", ARGS, file=sys.stderr)
    sys.exit(1)

if TOOL == "picard":
    log_args()
    if fail_or_noout("picard"):
        sys.exit(0)
    if "MergeSamFiles" in ARGS:
        inputs = opt_values("--INPUT")
        out = opt_value("--OUTPUT", last=True)
        for p in inputs:
            if not Path(p).exists() or Path(p).stat().st_size == 0:
                print(f"picard stub: missing/empty input {p}", file=sys.stderr)
                sys.exit(1)
        text = "".join(read_text(p) for p in inputs)
        write(out, text)
        sys.exit(0)
    if "MarkDuplicates" in ARGS:
        inp = opt_value("--INPUT", last=True)
        out = opt_value("--OUTPUT", last=True)
        met = opt_value("--METRICS_FILE", last=True)
        write(out, read_text(inp))
        write(met, "## METRICS CLASS\tpicard.sam.DuplicationMetrics\n")
        sys.exit(0)
    if "CollectMultipleMetrics" in ARGS:
        out = opt_value("--OUTPUT", last=True)
        for ext in ("alignment_summary_metrics", "insert_size_metrics", "quality_distribution_metrics",
                    "quality_by_cycle_metrics", "base_distribution_by_cycle_metrics",
                    "quality_distribution.pdf", "base_distribution_by_cycle.pdf",
                    "quality_by_cycle.pdf", "insert_size_histogram.pdf", "read_length_histogram.pdf"):
            write(f"{out}.{ext}", "stub metrics\n")
        sys.exit(0)
    sys.exit(0)

if TOOL == "multiqc":
    log_args()
    if fail_or_noout("multiqc"):
        sys.exit(0)
    outdir = opt_value("-o", ".")
    title = opt_value("--title", "")
    write(Path(outdir) / "multiqc_report.html", f"<html>stub title={title} args={' '.join(ARGS)}</html>\n")
    write(Path(outdir) / "multiqc_data" / "multiqc_general_stats.txt", "stub\n")
    write(Path(outdir) / "multiqc_plots" / "plot.txt", "stub\n")
    sys.exit(0)

if TOOL == "preseq":
    log_args()
    if fail_or_noout("preseq"):
        sys.exit(0)
    # Deterministic first-attempt failure: fail unless the retry's -defects
    # flag is present (models the upstream task.attempt > 1 -defects branch).
    if env_flag("preseq", "FAIL_FIRST") and "-defects" not in ARGS:
        print("stub preseq: first attempt failed (use -defects)", file=sys.stderr)
        sys.exit(2)
    out = opt_value("-output", "lc_extrap.txt")
    write(out, "TOTAL_READS\tEXPECTED_DISTINCT\n1\t1\n")
    sys.stderr.write("stub preseq log\n")
    sys.exit(0)

if TOOL == "macs3":
    log_args()
    if fail_or_noout("macs3"):
        sys.exit(0)
    outdir = Path(opt_value("--outdir", "."))
    name = opt_value("--name", "sample")
    broad = "--broad" in ARGS
    outdir.mkdir(parents=True, exist_ok=True)
    write(outdir / f"{name}_peaks.xls", "chr\tstart\tend\n")
    # Zero-peak sample mode: empty peak/summit BED(s), non-empty xls summary
    # (models upstream `peaks.size() > 0` filter path without aborting).
    key = re.sub(r"[^A-Za-z0-9]", "_", name).upper()
    empty = env_flag("macs3", "EMPTY") or os.environ.get(f"STUB_MACS3_EMPTY_{key}") == "1"
    if broad:
        write(outdir / f"{name}_peaks.broadPeak", "" if empty else "chr1\t10\t90\tpeak\t10\t.\t2.0\t3.0\t4.0\n")
    else:
        write(outdir / f"{name}_peaks.narrowPeak", "" if empty else "chr1\t10\t90\tpeak\t10\t.\t2.0\t3.0\t4.0\t5\n")
        write(outdir / f"{name}_summits.bed", "" if empty else "chr1\t50\t51\tpeak\t5\n")
    if "--bdg" in ARGS:
        write(outdir / f"{name}_treat_pileup.bdg", "chr1\t10\t90\t1.0\n")
        write(outdir / f"{name}_control_lambda.bdg", "chr1\t10\t90\t0.5\n")
    sys.exit(0)

if TOOL == "intersectBed":
    log_args()
    if fail_or_noout("intersectBed"):
        sys.exit(0)
    inp = opt_value("-a", "")
    text = read_text(inp)
    lines = text.splitlines()
    inpeak = sum(1 for ln in lines if "inpeak=1" in ln)
    if not any("inpeak=" in ln for ln in lines):
        inpeak = len([ln for ln in lines if ln.startswith("READ")])
    sys.stdout.write(f"chr1\t1\t2\t{inpeak}\n")
    sys.exit(0)

if TOOL == "mergeBed":
    log_args()
    if fail_or_noout("mergeBed"):
        sys.exit(0)
    lines = [ln for ln in sys.stdin.read().splitlines() if ln.strip()]
    if lines:
        fields = lines[0].split("\t")
        while len(fields) < 10:
            fields.append("0")
        narrow = False
        cval = opt_value("-c", "")
        if cval.strip().endswith(",10"):
            narrow = True
        out = [fields[0], fields[1], fields[2], fields[1], fields[2], fields[3],
               fields[4], fields[5], fields[6], fields[7], fields[8]]
        if narrow:
            out.append(fields[9])
        sys.stdout.write("\t".join(out) + "\n")
    sys.exit(0)

if TOOL == "sortBed":
    log_args()
    inp = opt_value("-i", "")
    sys.stdout.write(read_text(inp))
    sys.exit(0)

if TOOL == "complementBed":
    log_args()
    data = sys.stdin.read()
    if data.strip():
        sys.stdout.write("chr1\t0\t100\n")
    sys.exit(0)

if TOOL == "bedtools":
    log_args()
    if fail_or_noout("bedtools"):
        sys.exit(0)
    inp = opt_value("-ibam", "")
    scale = opt_value("-scale", "1")
    names = [ln for ln in read_text(inp).splitlines() if ln.startswith("READ\t")]
    sys.stdout.write(f"chr1\t1\t2\t{scale}\nchr1\t2\t3\t{len(names)}\n")
    sys.exit(0)

if TOOL == "bedGraphToBigWig":
    log_args()
    if fail_or_noout("bedGraphToBigWig"):
        sys.exit(0)
    write(ARGS[-1], "bigWig stub\n")
    sys.exit(0)

if TOOL in ("computeMatrix", "plotProfile", "plotHeatmap", "plotFingerprint"):
    log_args()
    if fail_or_noout(TOOL):
        sys.exit(0)
    targets = []
    for flag in ("--outFileName", "--outFileNameMatrix", "--outFileNameData", "--plotFile",
                 "--outRawCounts", "--outQualityMetrics"):
        targets += opt_values(flag)
    if not targets and TOOL == "plotFingerprint":
        targets = [a for a in ARGS if a.endswith((".pdf", ".txt"))]
    for t in targets:
        write(t, f"stub {TOOL} output\n")
    sys.exit(0)

if TOOL == "unique-kmers.py":
    log_args()
    if fail_or_noout("unique_kmers"):
        sys.exit(0)
    rep = opt_value("-R", "report.txt")
    # khmer unique-kmers.py writes graphsize_args_report(), whose unique-kmer
    # line is "number of unique k-mers: \t<count>" (colon, space, tab). The
    # upstream/port shell parses it with `grep ^number | sed
    # 's/^.*:.[[:blank:]]//g'`; keep the stub byte-compatible with that.
    write(rep, "number of unique k-mers: \t20000\n")
    sys.exit(0)

if TOOL == "Rscript":
    log_args()
    if fail_or_noout("Rscript"):
        sys.exit(0)
    joined = " ".join(ARGS)
    if "plot_macs3_qc.r" in joined:
        outdir = Path(opt_value("-o", "."))
        write(outdir / "macs3_peak.summary.txt", "sample\tpeaks\n")
        write(outdir / "macs3_peak.plots.pdf", "%PDF-stub\n")
    elif "plot_homer_annotatepeaks.r" in joined:
        outdir = Path(opt_value("-o", "."))
        pref = opt_value("-p", "macs3_annotatePeaks")
        samples = [s for s in opt_value("-s", "").split(",") if s]
        files = [f for f in opt_value("-i", "").split(",") if f]
        summary = ["sample\tannotated"]
        for idx, sample in enumerate(samples):
            inp = files[idx] if idx < len(files) else ""
            n = 0
            if inp and Path(inp).exists():
                data = [ln for ln in read_text(inp).splitlines() if ln.strip()]
                # Drop the annotation header row; count annotated peaks.
                n = max(0, len(data) - 1)
            summary.append(f"{sample}\t{n}")
        write(outdir / f"{pref}.summary.txt", "\n".join(summary) + "\n")
        write(outdir / f"{pref}.plots.pdf", "%PDF-stub\n")
    elif "plot_peak_intersect.r" in joined:
        out = opt_value("-o", "plot.pdf")
        write(out, "%PDF-stub\n")
    elif "-savp=" in joined:
        for flag in ("-savp=", "-savd=", "-out="):
            for a in ARGS:
                if a.startswith(flag):
                    write(a[len(flag):], "stub\n")
    else:
        outdir = opt_value("--outdir", None)
        if outdir:
            pref = opt_value("--outprefix", "out")
            outdir_p = Path(outdir)
            outdir_p.mkdir(parents=True, exist_ok=True)
            count_file = opt_value("--count_file", "")
            count_col = int(opt_value("--count_col", "2"))
            sample_suffix = opt_value("--sample_suffix", "")
            samples, rows = [], []
            if count_file and Path(count_file).exists():
                lines = [ln for ln in read_text(count_file).splitlines() if ln.strip()]
                if lines and lines[0].startswith("#"):
                    lines = lines[1:]
                if lines:
                    header = lines[0].split("\t")
                    samples = [
                        s[:-len(sample_suffix)]
                        if sample_suffix and s.endswith(sample_suffix) else s
                        for s in header[count_col - 1:]
                    ]
                    for ln in lines[1:]:
                        fields = ln.split("\t")
                        try:
                            rows.append([float(x) for x in fields[count_col - 1:]])
                        except ValueError:
                            continue
            if not samples:
                samples = ["S1"]
            col_sums = [
                sum(r[j] for r in rows if j < len(r)) for j in range(len(samples))
            ]
            pca = ['"sample"\t"PC1: 60% variance"\t"PC2: 30% variance"']
            for j, sample in enumerate(samples):
                pca.append('"%s"\t%.2f\t%.2f' % (sample, col_sums[j] / 10.0, (j + 1) * 1.5))
            write(outdir_p / f"{pref}.pca.vals.txt", "\n".join(pca) + "\n")
            dist = ["sample\t" + "\t".join(samples)]
            for i, sample in enumerate(samples):
                vals = [abs(col_sums[i] - col_sums[j]) for j in range(len(samples))]
                dist.append(sample + "\t" + "\t".join("%.2f" % v for v in vals))
            write(outdir_p / f"{pref}.sample.dists.txt", "\n".join(dist) + "\n")
            write(outdir_p / f"{pref}.plots.pdf", "%PDF-stub\n")
            write(outdir_p / f"{pref}.dds.RData", "stub\n")
    sys.exit(0)

if TOOL == "annotatePeaks.pl":
    log_args()
    if fail_or_noout("annotatePeaks.pl"):
        sys.exit(0)
    pos = positionals(skip_values={"-gtf", "-cpu", "-gid"})
    inp = pos[0] if pos else ""
    lines = ["PeakID\tChr\tStart\tEnd\tStrand\tAnnotation"]
    for ln in read_text(inp).splitlines():
        if ln.strip():
            f = ln.split("\t")
            lines.append("\t".join(f[:4] + [".", "stub"])
            )
    sys.stdout.write("\n".join(lines) + "\n")
    sys.exit(0)

if TOOL == "featureCounts":
    log_args()
    if fail_or_noout("featureCounts"):
        sys.exit(0)
    out = opt_value("-o", "counts.txt")
    saf = opt_value("-a", "")
    bams = positionals(
        skip_values={"-F", "-T", "-a", "-o", "-s", "-t", "-g", "-G", "-J", "--fracOverlap"},
        argv=ARGS,
    )
    bams = [b for b in bams if b.endswith(".bam")]
    features = []
    if saf and Path(saf).exists():
        lines = [ln for ln in read_text(saf).splitlines() if ln.strip()]
        if lines and lines[0].split("\t")[0].lower() == "geneid":
            lines = lines[1:]
        for ln in lines:
            f = ln.split("\t")
            if len(f) >= 5:
                features.append((f[0], f[1], int(f[2]), int(f[3]), f[4]))
    reads_per_bam, sample_names = [], []
    for bam in bams:
        sample_names.append(Path(bam).name)
        reads = []
        if Path(bam).exists():
            for ln in read_text(bam).splitlines():
                if not ln.startswith("READ\t"):
                    continue
                m = re.search(r"\bchr=(\S+)", ln)
                chrom = m.group(1) if m else "chr1"
                m = re.search(r"\bstart=(\d+)", ln)
                start = int(m.group(1)) if m else 1
                m = re.search(r"\bend=(\d+)", ln)
                end = int(m.group(1)) if m else start + 1
                reads.append((chrom, start, end))
        reads_per_bam.append(reads)
    header = ["Geneid", "Chr", "Start", "End", "Strand", "Length"] + sample_names
    lines = ["# Program:featureCounts v2.0.1; Command:stub", "\t".join(header)]
    for gene, chrom, start, end, strand in features:
        counts = []
        for reads in reads_per_bam:
            n = 0
            for rchr, rs, re_ in reads:
                if rchr == chrom and rs < end and re_ > start:
                    n += 1
            counts.append(n)
        lines.append(
            "\t".join([gene, chrom, str(start), str(end), strand, str(end - start + 1)]
                      + [str(c) for c in counts])
        )
    assigned = []
    for reads in reads_per_bam:
        n = 0
        for rchr, rs, re_ in reads:
            if any(rchr == chrom and rs < end and re_ > start
                   for _, chrom, start, end, _ in features):
                n += 1
        assigned.append(n)
    write(out, "\n".join(lines) + "\n")
    write(out + ".summary",
          "Status\t" + "\t".join(sample_names) + "\n"
          "Assigned\t" + "\t".join(str(a) for a in assigned) + "\n")
    sys.exit(0)

if TOOL == "bowtie2":
    log_args()
    if fail_or_noout("bowtie2"):
        sys.exit(0)
    fq1 = opt_value("-1", "")
    names = read_names(fq1)
    rg = opt_value("--rg-id", "stub")
    sys.stderr.write("bowtie2 stub log\n")
    out = [f"RGHEADER|@RG\\tID:{rg}"]
    out += [f"READ\t{n}\tflag=0" for n in names]
    sys.stdout.write("\n".join(out) + "\n")
    sys.exit(0)

if TOOL == "bowtie2-build":
    log_args()
    if fail_or_noout("bowtie2_build"):
        sys.exit(0)
    prefix = ARGS[-1]
    for ext in ("1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"):
        write(f"{prefix}.{ext}", "stub\n")
    sys.exit(0)

if TOOL == "chromap":
    log_args()
    if fail_or_noout("chromap"):
        sys.exit(0)
    if "-i" in ARGS:
        out = opt_value("-o", "genome.index")
        write(out, "stub index\n")
        sys.exit(0)
    out = opt_value("-o", "out.sam")
    fq1 = opt_value("-1", "")
    names = read_names(fq1)
    lines = ["@HD\tVN:1.0"] + [f"READ\t{n}\tflag=0" for n in names]
    write(out, "\n".join(lines) + "\n")
    sys.exit(0)

if TOOL == "STAR":
    log_args()
    if fail_or_noout("STAR"):
        sys.exit(0)
    prefix = opt_value("--outFileNamePrefix", "star.")
    if opt_value("--runMode") == "genomeGenerate":
        gdir = Path(opt_value("--genomeDir", "."))
        gdir.mkdir(parents=True, exist_ok=True)
        write(gdir / "SA", "SA\n")
        write(gdir / "SAindex", "SAindex\n")
        write(gdir / "genomeParameters.txt", "stub\n")
        write(gdir / "chrNameLength.txt", "chr1\t20000\nchr2\t10000\n")
        sys.exit(0)
    assert opt_value("--runMode") in (None, "alignReads"), ARGS
    names = read_names(opt_value("--readFilesIn", ""))
    rg_tokens = []
    if "--outSAMattrRGline" in ARGS:
        idx = ARGS.index("--outSAMattrRGline") + 1
        while idx < len(ARGS) and not ARGS[idx].startswith("--"):
            rg_tokens.append(ARGS[idx])
            idx += 1
    # STAR 2.6.1d ParameterInfo strips double quotes, never single quotes:
    # keep the exact argv tokens so a literal quote reaches the @RG line unfixed.
    rg_header = ("RGHEADER|@RG\\t" + "\\t".join(tok.strip(chr(34)) for tok in rg_tokens)) if rg_tokens else "RGHEADER|@RG\\tID:star"
    lines = [rg_header] + [f"READ\t{n}\tflag=0" for n in names]
    write(f"{prefix}Aligned.out.bam", "\n".join(lines) + "\n")
    for suf in ("Log.final.out", "Log.out", "Log.progress.out", "SJ.out.tab"):
        write(f"{prefix}{suf}", "stub star log\n")
    sys.exit(0)


if TOOL == "bamtools":
    log_args()
    if fail_or_noout("bamtools"):
        sys.exit(0)
    inp = opt_value("-in", None)
    out = opt_value("-out", None)
    if inp and out:
        write(out, read_text(inp))
    sys.exit(0)

if TOOL == "gawk":
    awk = "/usr/bin/awk" if Path("/usr/bin/awk").exists() else "awk"
    os.execvp(awk, [awk] + ARGS)

print(f"stub dispatcher: unhandled tool {TOOL} args={ARGS}", file=sys.stderr)
sys.exit(1)
