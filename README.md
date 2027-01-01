# oxo-flow-chipseq — ChIP-seq peak calling, QC and differential analysis

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-chipseq-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-chipseq-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-chipseq-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Official port of [`nf-core/chipseq`](https://github.com/nf-core/chipseq) @ `2.1.0` — equivalent analysis steps with pinned conda environments, invoked through oxo-flow. Exact port pin versions are in the [Fidelity](#fidelity) table; see [Known divergences](#known-divergences) for pinned version differences from upstream. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-chipseq/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-chipseq/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

ChIP-seq analysis pipeline: raw-read QC (FastQC), adapter trimming (Trim
Galore), BWA-MEM (default), Bowtie2, Chromap or STAR alignment, library
merging, Picard mark-duplicates, BAMTools filtering with blacklist and
orphan-read removal,
library complexity (preseq, phantompeakqualtools SPP), bigWig tracks, deepTools
QC plots, MACS3 peak calling with input controls in broad (default) or narrow
mode, HOMER peak annotation, FRiP scoring, consensus peaks across replicates
(MACS3 merge + featureCounts quantification + DESeq2 QC), an IGV session and a
MultiQC report. Runs paired-end samples; `aligner` and `narrow_peak` select the
alignment/peak branches, and an optional multi-antibody mode runs the
consensus chain once per antibody (see
[Multi-antibody runs](#multi-antibody-runs)).

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.38.1** (the tested/pinned release). The recommended route is the release binary:

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.1/oxo-flow-v0.38.1-x86_64-unknown-linux-gnu.tar.gz
echo "381e45a3522f63b3a999715e6068f667c67d0e2dbe248d50b6c10425a9958e04  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note the
bioconda package may lag behind releases; binaries for other platforms are on
the [releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-chipseq.git
```

### 3. Requirements

**Reference data you must provide** — set under `[config]` in `main.oxoflow`
(paths are relative to the run directory):

- genome FASTA (`fasta`) and its FASTA index (`fai`) — **`fai` is required
  on the default path**: the non-optional `tracks::khmer` and
  `report::multiqc_workflow_summary` rules declare it as a hard input;
  optional Picard consumers (`align::markduplicates`,
  `filter::picard_collectmultiplemetrics`) also declare it, and
  `make_star_index` uses it. Provide it alongside the FASTA or derive it with
  `make_chrom_sizes = true`
- annotation GTF (`gtf`)
- gene-body regions in BED format (`gene_bed` — upstream derives this from
  the GTF; this port takes it pre-built, or generates it with
  `make_gene_bed = true`)
- chromosome sizes file (`chrom_sizes`, or derive it from the FASTA with
  `make_chrom_sizes = true`)
- blacklist regions in BED format (`blacklist`; `blacklist_mode` selects
  `"exclude"` for a true blacklist to remove — the default — or `"include"`
  for regions-to-keep, such as the output of `make_blacklist_regions`)
- aligner index — for the default `aligner = "bwa"` a BWA index directory
  (`bwa_index`) containing the BWA index files (`*.amb`, `*.ann`, `*.bwt`,
  `*.pac`, `*.sa`) for the reference FASTA; for `aligner = "bowtie2"` a
  Bowtie2 index directory (`bowtie2_index`), for `aligner = "chromap"` a
  Chromap index file (`chromap_index`, upstream default `genome.index`), and
  for `aligner = "star"` a STAR index directory (`star_index`). Each index
  can be built from the FASTA with the matching gated rule
  (`make_bwa_index` / `make_bowtie2_index` / `make_chromap_index` /
  `make_star_index`), then point the config key at the generated
  `results/...` path
- raw paired-end FASTQ reads per library (`raw_dir`, named
  `raw/{pair_id}.{library}_R{1,2}.fastq.gz`, e.g.
  `raw/S1_REP1.Lb_R1.fastq.gz`; the legacy single-library pair
  `raw/{pair_id}_R{1,2}.fastq.gz` is accepted only when `library_ids` has
  one entry, the default `Lb`) with sample metadata declared in `[[pairs]]`
  and `ip_ids`
- sample metadata table (`metadata_file`) — **required for every run, even
  with `multi_antibody = false`**: a TSV/CSV with a header row whose first
  column is the sample id and which contains an `antibody` column, or a JSON
  list of objects with `sample` and `antibody` keys (JSON must be strict
  UTF-8 without BOM; helper validation is a conservative fail-closed subset
  of the engine loader, rejecting nulls, duplicate keys, non-standard
  constants, lone UTF-16 surrogates, non-finite numbers, integers outside
  signed 64-bit range, nesting deeper than 64 levels, and non-scalar or
  floating-point `antibody` values (arrays/objects/JSON floats, including
  raw `-0`, which the engine treats as float `-0.0`; engine multi-antibody
  planning also rejects arrays/objects); booleans format
  lowercase `true`/`false` and integers as decimal text, while the engine
  is canonical for float antibodies; TSV BOM is accepted; antibody string
  values must also match the engine's multi-antibody wildcard-planning safe
  default character set `^[A-Za-z0-9._/-]+$` (values with spaces, colons,
  quotes, trailing newlines, ASCII control separators `\x1c`-`\x1f`, non-ASCII
  letters, etc. pass metadata loading but fail multi-antibody planning, so
  both helpers reject them instead of reporting OK). Tabular headers are
  trimmed like the engine (`Trim::All`, Rust `White_Space` — which excludes
  `\x1c`-`\x1f`, so a header `antibody\x1c` is not accepted as `antibody`),
  must contain exactly one `antibody` column (duplicates are refused; the
  engine would bind the last one). `#` comments are stripped quote-aware (a
  `#` line inside a multi-line quoted field is data, not a comment) and must
  be LF/CRLF-terminated: a table with bare-CR rows plus `#` comments fails
  closed (the engine's comments end only at LF), and a trailing `#` comment
  without a final newline fails closed (the engine's CSV parser treats EOF
  inside a comment as a record and fails parsing). Rows split on CR/LF
  only — never on `\x1c`-`\x1e`/`\x0b`/`\x0c`/`\x85`/U+2028/U+2029. On TSV/CSV
  cells the engine trims **leading and trailing** Unicode whitespace before
  applying its checks, whereas the helpers read cells verbatim, so the
  helpers are strictly more conservative there (the engine remains
  canonical; the helpers are a conservative preflight subset, not a complete
  parity proof). Known helper-looser metadata-semantics limit: a
  control/non-IP sample carrying a non-empty `antibody` label that no IP
  sample shares passes both helpers while the engine fails multi-antibody
  planning (missing consensus input). Rows are
  matched to each `[[pairs]]` entry: a pair is covered by its `pair_id` row,
  or by rows for its experiment and control samples when the `pair_id` row
  is absent (a pair without a control needs its experiment row); rows outside
  the `pair_id`/`experiment`/`control` ids emit META-011. A missing table, a
  table with no `antibody` column/key (any zero-row/empty table defines no
  antibody row), or JSON rows without a `sample` key fails planning; the
  helper rejects zero-row/empty tables fail-closed too. Missing/extra sample
  rows are only engine warnings (META-009/META-011) and a missing row can
  silently drop that sample from multi-antibody grouping. `scripts/check_metadata_sync.py`
  is the fail-closed preflight for path sync and coverage; declare the same
  path in both `[workflow]` and `[config]` and run it before a run (see
  [Run on your own data](#run-on-your-own-data))

**Compute** — the largest rules (`bwa_mem`, `bowtie2_align`, `star_align`,
`trimgalore`, `star_genomegenerate`) request 12 threads and 72 GB of memory,
`bowtie2_index_build` 12 threads and 36 GB; most other rules request 6
threads and 36 GB (`chromap_align`, `chromap_index_build` included — see
`modules/*.oxoflow` `[rules.resources]`). A default single-rule run peaks
around 72 GB — scale the numbers down for small machines.

**Tool delivery** — pinned conda envs. Every rule points at an `envs/*.yaml`
spec; container images are not used at runtime. **Conda or mamba is
required.** `oxo-flow run` creates each content-addressed environment
(`<name>-<hash8>`, hash of the YAML content) on first use and reuses it;
inspect/check with `oxo-flow env list main.oxoflow` and `oxo-flow env check
main.oxoflow` (`env check` verifies backend/spec readiness; it does not build
envs). For pre-staged/offline hosts create the exact runtime env ahead of
time with `conda env create -n <yaml-name>-<sha256(envs/<spec>)[:8]> -f
envs/<spec>`.

**Helper scripts** — `scripts/check_metadata_sync.py` and the IGV/MultiQC
helpers need Python >= 3.8; workflow/profile preflight parses a conservative
TOML 1.0 subset using stdlib `tomllib` on Python >= 3.11 or the vendored
CPython 3.12 `tomllib` package in `scripts/_tomllib` on older Python (no
third-party install). The helper intentionally enforces fail-closed limits
below the engine's (signed 64-bit integers, finite floats, nesting depth 64,
caught `RecursionError`) and rejects TOML 1.1/permissive forms the engine may
accept; the engine is the canonical validator.

## Usage

```bash
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow       # prints the expanded plan (run + gated-off instances)
oxo-flow run main.oxoflow           # executes locally (conda backend)
oxo-flow debug main.oxoflow         # show expanded commands
```

Branch selection (each key toggles only its branch; the default plan is
unchanged when all are off):

| Key | Effect |
|---|---|
| `aligner = "bowtie2"` | Bowtie2 alignment instead of BWA; requires `bowtie2_index` (pre-built Bowtie2 index directory) |
| `aligner = "chromap"` | Chromap alignment instead of BWA; requires `chromap_index` (pre-built Chromap index file) |
| `aligner = "star"` | STAR alignment instead of BWA; requires `star_index` (or `make_star_index = true` + `star_index = "results/star/index"`) |
| `narrow_peak = true` | whole peak chain in narrowPeak mode (MACS3 args, `narrow_peak/` dirs, consensus merge columns, IGV/MultiQC outputs) |
| `make_gene_bed = true` | derive `results/genome/gene.bed` from the GTF (then point `gene_bed` at it) |
| `make_blacklist_regions = true` | derive `results/genome/chrom.sizes.include_regions.bed` from blacklist + chrom sizes (then point `blacklist` at it **and set `blacklist_mode = "include"`**) |
| `make_chrom_sizes = true` | derive `results/genome/chrom.sizes` + `results/genome/genome.fa.fai` from the FASTA (then point `chrom_sizes`/`fai` at them) |
| `make_bwa_index = true` | build the BWA index into `results/bwa/index` (requires `aligner = "bwa"`; then point `bwa_index` at it) |
| `make_bowtie2_index = true` | build the Bowtie2 index into `results/bowtie2/index` (requires `aligner = "bowtie2"`; then point `bowtie2_index` at it) |
| `make_chromap_index = true` | build the Chromap index into `results/chromap/index/genome.index` (requires `aligner = "chromap"`; then point `chromap_index` at it) |

### Run on your own data

**Reads.** Put each library's paired reads at
`<raw_dir>/{pair_id}.{library}_R1.fastq.gz` / `_R2.fastq.gz`. With the
default single library (`library_ids = "Lb"`) that is e.g.
`raw/IP1.Lb_R1.fastq.gz` and `raw/IP1.Lb_R2.fastq.gz`; the legacy names
`raw/{pair_id}_R{1,2}.fastq.gz` are accepted only while `library_ids` has
one entry. Multiple libraries per sample are described under
[Multi-library runs](#multi-library-runs).

**Sample pairs and controls.** `pair_ids`, `ip_ids` and the `[[pairs]]`
blocks live in `main.oxoflow` (there is no CLI flag for `[[pairs]]`); edit
them to match your cohort. Minimal one-IP-plus-control example:

```toml
[workflow]
metadata_file = "/data/project/samples.tsv"

[config]
raw_dir = "/data/project/reads"
fasta = "/data/ref/genome.fa"
# fai is required on the default path (hard input of tracks::khmer and
# report::multiqc_workflow_summary; optional Picard rules also declare it)
fai = "/data/ref/genome.fa.fai"
gtf = "/data/ref/genes.gtf"
gene_bed = "/data/ref/genes.bed"
chrom_sizes = "/data/ref/chrom.sizes"
blacklist = "/data/ref/blacklist.bed"
bwa_index = "/data/ref/bwa_index"
# Mirror [workflow] metadata_file (required even when multi_antibody = false)
metadata_file = "/data/project/samples.tsv"
pair_ids = ["IP1", "CTRL1"]
ip_ids = ["IP1"]
antibody = "H3K4me3"

[[pairs]]
pair_id = "IP1"
experiment = "IP1"
control = "CTRL1"

[[pairs]]
pair_id = "CTRL1"
experiment = "CTRL1"
```

The matching `/data/project/samples.tsv` must cover every `[[pairs]]` entry
(its `pair_id` row, or its experiment and control rows when `pair_id` is
absent; controls have an empty antibody, shown as `""`; for this cohort):

```text
sample	antibody
IP1	H3K4me3
CTRL1	""
```

`pair_ids` must match the `[[pairs]]` entries (each block needs a `pair_id`
and an `experiment` field; the engine rejects a missing `experiment` field
but accepts `experiment = ""`, while the helper requires non-empty `pair_id`;
`control` is optional); `ip_ids` lists experiment samples that have a
control (control-only rows stay
in `pair_ids`/`[[pairs]]` but are pruned from the peak-calling DAG).
`metadata_file` is required even for this single-antibody cohort and for
every run: rows cover each `[[pairs]]` entry by its `pair_id` row, or by its
experiment and control rows when the `pair_id` row is absent, and expose an
`antibody` column/key (blank for controls). A missing table or missing
`antibody` column/key fails planning; missing/extra sample rows only warn
(META-009/META-011) and can drop a sample from multi-antibody grouping
(zero-row/empty tables define no antibody row, so the engine rejects them at
metadata-column validation and the helper rejects them fail-closed). Keep
both `metadata_file` paths
identical and run `python3 scripts/check_metadata_sync.py` before the plan
for fail-closed coverage. Annotation and reference keys for
the default `aligner = "bwa"` are `fasta`, `fai`, `gtf`, `gene_bed`,
`chrom_sizes`, `blacklist` and `bwa_index` (`fai` is a hard input of the
non-optional default-path `tracks::khmer` and
`report::multiqc_workflow_summary` rules; the optional Picard rules
`align::markduplicates` and `filter::picard_collectmultiplemetrics` also
declare it, and `make_star_index` uses it; derive it with
`make_chrom_sizes=true` if needed). They can be overridden per run with `--arg`:

```bash
oxo-flow dry-run main.oxoflow \
    --arg raw_dir=/data/project/reads \
    --arg fasta=/data/ref/genome.fa --arg fai=/data/ref/genome.fa.fai \
    --arg gtf=/data/ref/genes.gtf --arg gene_bed=/data/ref/genes.bed \
    --arg chrom_sizes=/data/ref/chrom.sizes \
    --arg blacklist=/data/ref/blacklist.bed \
    --arg bwa_index=/data/ref/bwa_index
oxo-flow run main.oxoflow -j 8 \
    --arg raw_dir=/data/project/reads \
    --arg fasta=/data/ref/genome.fa --arg fai=/data/ref/genome.fa.fai \
    --arg gtf=/data/ref/genes.gtf --arg gene_bed=/data/ref/genes.bed \
    --arg chrom_sizes=/data/ref/chrom.sizes \
    --arg blacklist=/data/ref/blacklist.bed \
    --arg bwa_index=/data/ref/bwa_index
```

To build an index from your FASTA instead of pre-building it, enable the
matching builder and point the key at its fixed output:
`make_bwa_index = true` + `bwa_index = "results/bwa/index"` (likewise
`make_bowtie2_index` + `bowtie2_index = "results/bowtie2/index"`,
`make_chromap_index` + `chromap_index = "results/chromap/index/genome.index"`,
`make_star_index = true` + `star_index = "results/star/index"`). These are
config edits (or `--arg` overrides alongside the enabled flag). Do **not**
override `metadata_file` with `--arg`: that changes only `[config]` and
drifts from `[workflow]`; edit both tables (or point both at the same table
file) and rerun `python3 scripts/check_metadata_sync.py`. To use the
fixture cohort with the shipped values, run `oxo-flow dry-run main.oxoflow`.

### Outputs and QC

Representative deliverables under `results/`:

- `fastqc/{pair_id}.{library}_*`, `trimgalore/{pair_id}.{library}_*` — read QC
  and trimmed FASTQs.
- `bwa/library/{pair_id}.{library}.*` (+ `log/`, `samtools_stats/`) —
  per-library alignment and QC; `bwa/merged_library/{pair_id}.mLb*.bam`
  merged/deduplicated/filtered BAMs (+ `bigwig/*.bigWig`).
- `bwa/merged_library/deepTools/{plotProfile,plotFingerprint}/` — deepTools
  QC matrices/plots (upstream layout: `computeMatrix` outputs, profile and
  heatmap files share `plotProfile/`; heatmap matrix is `*.plotHeatmap.mat.tab`).
  Picard PDFs live under `bwa/merged_library/picard_metrics/pdf/` (metrics
  tables stay in `picard_metrics/`).
- `bwa/merged_library/macs3/{broad_peak,narrow_peak}/` —
  `{pair_id}_peaks.{broadPeak,narrowPeak}`, annotated peaks, FRiP/peak-count
  QC tables, and `consensus/{antibody}/` consensus peaks/annotation/
  featureCounts/DESeq2 outputs.
- `igv/{broad_peak,narrow_peak}/igv_session.xml` (and sidecars) — IGV
  session; `multiqc/{broad_peak,narrow_peak}/multiqc_report.html` (+
  `multiqc_data/`, `multiqc_plots/`) — aggregated report.
- Derived-reference outputs when builders are enabled:
  `genome/gene.bed`, `genome/chrom.sizes`, `genome/genome.fa.fai`,
  `bwa/index/genome.*`, `bowtie2/index/genome.*`, `chromap/index/genome.index`,
  `star/index/`.

**QC checklist before interpreting peaks:**

- **Enrichment/quality:** FRiP scores and peak counts
  (`macs3/{broad_peak,narrow_peak}/qc/`), phantompeakqualtools NSC/RSC and
  `plotFingerprint` plots.
- **Library complexity/duplicates:** preseq `lc_extrap` output, Picard
  duplicate metrics, and deepTools profile plots.
- **Controls/filtering:** confirm blacklist mode matches the BED semantics
  (`exclude` for a true blacklist, `include` for include-regions), inspect
  bamtools-filtered BAM stats and insert-size/fragment metrics.
- **Replicates/consensus:** replicate correlation/DESeq2 QC and consensus
  peak counts; for multi-antibody runs check each antibody's
  `consensus/{antibody}/` and that `metadata_file` matches current samples.

### Configuration

All 64 `[config]` keys are listed below with defaults and units/allowed
values. The sample cohort (`pair_ids`, `ip_ids`, `[[pairs]]`) and
`metadata_file` are declared in `main.oxoflow`; see "Run on your own data" and
the multi-antibody section for cohort edits.

#### Inputs, references and indexes

| key | default | allowed / units / notes |
|---|---|---|
| `library_ids` | "Lb" | comma-separated list (default `Lb`); one entry per sequencing library per pair; read QC/trimming/alignment/QC fan out per library |
| `fasta` | "test/fixtures/references/genome.fa" | path; genome FASTA |
| `fai` | "test/fixtures/references/genome.fa.fai" | path; FASTA index; **required on the default path** (validated as a hard input on the non-optional `tracks::khmer`/`report::multiqc_workflow_summary` rules; also declared on the optional Picard rules `align::markduplicates` and `filter::picard_collectmultiplemetrics` and by `make_star_index`); derive with `make_chrom_sizes=true` |
| `gtf` | "test/fixtures/references/genome.gtf" | path; gene annotation GTF |
| `gene_bed` | "test/fixtures/references/gene.bed" | path; gene-body regions BED (or derive with `make_gene_bed=true` to `results/genome/gene.bed`) |
| `chrom_sizes` | "test/fixtures/references/chrom.sizes" | path; chromosome sizes file (or derive with `make_chrom_sizes=true` to `results/genome/chrom.sizes`) |
| `blacklist` | "test/fixtures/references/blacklist.bed" | path; BED; interpreted per `blacklist_mode` (true blacklist for `exclude`, include-regions for `include`) |
| `bwa_index` | "test/fixtures/references/bwa_index" | directory; BWA index files (*.amb, *.ann, *.bwt, *.pac, *.sa); `bwa_mem` locates the index via `find` |
| `raw_dir` | "test/fixtures/raw" | directory; reads at `<raw_dir>/{pair_id}.{library}_R{1,2}.fastq.gz` (legacy `{pair_id}_R{1,2}.fastq.gz` only with one library) |
| `metadata_file` | "test/fixtures/samples.tsv" | path; **declared in BOTH `[workflow]` and `[config]`** — required for every run, including `multi_antibody=false`: `[workflow]` drives the engine's `{meta.antibody}` binding and `[config]` is passed to IGV shell rules; keep values identical (checked by `scripts/check_metadata_sync.py`; do not override only via `--arg`). The table (TSV/CSV with first-column sample ids + `antibody` column, or JSON list of objects with `sample`/`antibody` keys; extension dispatch is case-sensitive, TSV/CSV ignore empty lines and lines starting with `#`, JSON is strict UTF-8 without BOM and rejects null values/duplicate keys) must cover each `[[pairs]]` entry (its `pair_id` row, or its experiment + control rows when `pair_id` is absent; a row for an id present only in `pair_ids` is extra/META-011) with no ids outside the `pair_id`/`experiment`/`control` domain. The engine warns META-009/META-011 on missing/extra rows (missing rows can drop samples from multi-antibody grouping) and rejects a missing table, missing antibody/sample keys, or zero-row/empty tables (no antibody metadata row defines the column); `scripts/check_metadata_sync.py` rejects zero-row/empty tables fail-closed, along with coverage errors |
| `bowtie2_index` | (empty) | directory; Bowtie2 index (required for `aligner="bowtie2"`) |
| `chromap_index` | (empty) | path; Chromap index file (required for `aligner="chromap"`, upstream default `genome.index`) |
| `star_index` | (empty) | directory; STAR index (or `make_star_index=true` + `star_index="results/star/index"`) |
| `blacklist_mode` | "exclude" | `exclude` (default; BED is a blacklist to remove) or `include` (BED lists regions to keep, e.g. `make_blacklist_regions` output) |

#### Cohort, pairs and antibodies

| key | default | allowed / units / notes |
|---|---|---|
| `pair_ids` | ["S1_REP1", "S1_REP2", "C1_REP1", "C1_REP2"] | list; pair/sample ids; must match `[[pairs]]` entries in `main.oxoflow` |
| `ip_ids` | ["S1_REP1", "S1_REP2"] | list; samples that receive peak calling (experiment samples with a control); must match `[[pairs]]` where `control` is non-empty |
| `antibody` | "H3K4me3" | string; antibody label for the single-antibody consensus chain (used when `multi_antibody=false`) |
| `multiple_groups` | false | bool; enables DESeq2 QC / consensus comparison across groups |
| `replicates_exist` | true | bool; whether IP replicates exist for consensus calling |
| `min_reps_consensus` | 1 | int; minimum replicates required for consensus peaks |
| `multi_antibody` | false | bool; run consensus chain once per distinct `antibody` from `metadata_file` (requires `[workflow] metadata_file` and pair_ids/ip_ids covering every sample) |

#### Read QC and trimming

| key | default | allowed / units / notes |
|---|---|---|
| `seq_center` | (empty) | string; sequencing center (read-group CN when set) |
| `trim_nextseq` | 0 | bool/int; TrimGalore `--nextseq` for NextSeq/NovaSeq 2-colour data |
| `clip_r1` | 0 | int; bases clipped from R1 5' end (bp) |
| `clip_r2` | 0 | int; bases clipped from R2 5' end (bp) |
| `three_prime_clip_r1` | 0 | int; bases clipped from R1 3' end (bp) |
| `three_prime_clip_r2` | 0 | int; bases clipped from R2 3' end (bp) |
| `min_trimmed_reads` | 10000 | non-negative int only; post-TrimGalore retained-read filter (upstream hardcodes 10000 in `workflows/chipseq.nf:130`). Retained reads are parsed from the R2 trimming report (`sequences processed in total` minus `shorter than the length cutoff (20 bp): ...`, floored) and compared against this threshold; libraries below it are dropped from alignment and every downstream step (`trim_filter` writes the passing-library list and pair status, `pair_cleanup` removes stale outputs). `0` keeps all libraries; missing/unparseable reports or non-integer/negative values fail closed in `trim_filter` (the engine's `when` comparison compares integer retained reads against the config value), so decimals such as `10000.5` are rejected rather than silently applied inconsistently. Bypassed when `skip_trimming=true` |

#### Alignment and filtering

| key | default | allowed / units / notes |
|---|---|---|
| `aligner` | "bwa" | `bwa` (default), `bowtie2`, `chromap`, `star` |
| `make_star_index` | false | bool; build STAR index into `results/star/index/` from `fasta`+`fai` (requires `aligner=star`) |
| `bwa_min_score` | 0 | int; BWA `-T` minimum alignment score |
| `keep_dups` | false | bool; keep duplicate reads in bamtools filtering |
| `keep_multi_map` | false | bool; keep multi-mapping reads in bamtools filtering |
| `make_bwa_index` | false | bool; build BWA index into `results/bwa/index/genome` (requires `aligner=bwa`) |
| `make_bowtie2_index` | false | bool; build Bowtie2 index into `results/bowtie2/index/genome` (requires `aligner=bowtie2`) |
| `make_chromap_index` | false | bool; build Chromap index into `results/chromap/index/genome.index` (requires `aligner=chromap`) |

#### Peak calling, consensus and QC

| key | default | allowed / units / notes |
|---|---|---|
| `macs_gsize` | (empty) | string; effective genome size for MACS3; empty = estimate with khmer `unique-kmers` from `read_length` |
| `read_length` | 100 | int; read length (bp) used for the khmer genome-size estimate when `macs_gsize` is empty. Upstream defaults to `null` and fails fast when both `read_length` and `macs_gsize` are unset; the port ships `100` (matching the shipped 100 bp fixtures) and validates the value fail-closed in `khmer` (empty/non-integer/non-positive fails with an actionable message) |
| `narrow_peak` | false | bool; false = broad peaks (default), true = narrowPeak chain (`narrow_peak/` dirs and columns) |
| `broad_cutoff` | 0.1 | float; MACS3 `--broad-cutoff` (fraction) |
| `macs_fdr` | 0 | float; MACS3 FDR cutoff (0 = off) |
| `macs_pvalue` | 0 | float; MACS3 p-value cutoff (0 = off) |
| `save_macs_pileup` | false | bool; publish `.bdg` pileup files from MACS3 |
| `deseq2_vst` | true | bool; upstream default. `true` emits `--vst TRUE` for DESeq2 QC; `false` runs the DESeq2 rlog transform (no `--vst` flag, matching upstream `conf/modules.config:692`); any other value fails closed in the DESeq2 shells |
| `fragment_size` | 200 | int; **unused no-op in this paired-end-only port** (kept for upstream-schema compatibility; upstream applies it only to single-end read extension, which is not ported). It is echoed in the MultiQC Workflow Summary only and changes no compute command; default 200 matches the upstream schema |
| `fingerprint_bins` | 500000 | int; deepTools `plotFingerprint --numberOfSamples`/bins |
| `multiqc_title` | (empty) | string; MultiQC report title |
| `make_gene_bed` | false | bool; derive `results/genome/gene.bed` from `gtf` |
| `make_blacklist_regions` | false | bool; derive `results/genome/chrom.sizes.include_regions.bed` (set `blacklist` to it and `blacklist_mode="include"`) |
| `make_chrom_sizes` | false | bool; derive `results/genome/chrom.sizes` + `results/genome/genome.fa.fai` |

#### Step skip flags

| key | default | allowed / units / notes |
|---|---|---|
| `skip_fastqc` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_qc` | false | bool; FastQC-only alias — gates the same `qc::fastqc_*` producers as `skip_fastqc=true` (upstream 2.1.0 also gates only FastQC despite its schema text); no other QC steps are skipped; downstream report consumers stay schedulable with surviving inputs |
| `skip_trimming` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_picard_metrics` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_preseq` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_spp` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_plot_profile` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_plot_fingerprint` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_peak_annotation` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_peak_qc` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_consensus_peaks` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_deseq2_qc` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_igv` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |
| `skip_multiqc` | false | bool; skip this step (only its own producers are gated; downstream report consumers stay schedulable with surviving inputs) |

## Fidelity

Ported with upstream defaults: `aligner=bwa`, paired-end, `narrow_peak=false`
(broad peaks), `with_umi=false`. One row per upstream process; steps not
ported are listed with reasons.

| Upstream process | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| FASTQ_FASTQC_UMITOOLS_TRIMGALORE → FASTQC | `fastqc` | fastqc 0.12.1 | identical command (`--quiet --threads --memory`, 10GB cap) per library: reads `raw/{pair_id}.{library}_R{1,2}.fastq.gz` (or the legacy pair when `library_ids` has one entry) and writes `results/fastqc/{pair_id}.{library}_*`; UMITOOLS_EXTRACT branch not ported (`with_umi=false` by default) |
| FASTQ_FASTQC_UMITOOLS_TRIMGALORE → TRIMGALORE | `trimgalore` + `trim_filter` + `pair_cleanup` | trim-galore 0.6.7, cutadapt 3.4 | identical (`--fastqc --cores n-4 --paired --gzip`, conditional `--nextseq/--clip_r1/--clip_r2/--three_prime_clip_*`) per library, writing `results/trimgalore/{pair_id}.{library}_1_val_1.fq.gz` / `_2_val_2.fq.gz`; the shell also parses the R2 trimming report with the upstream `getTrimGaloreReadsAfterFiltering` regexes and writes `results/trimgalore/qc/{pair_id}.{library}.retained.txt`; `trim_filter` compares it to `min_trimmed_reads` (default 10000) and writes `passing_libraries.txt` plus `status.txt`; aligners and the per-pair chain are runtime-gated on the same count/status, and `pair_cleanup` removes stale outputs of dropped libraries/pairs before MultiQC; with `skip_trimming=true` aligners/peaks read raw FASTQs/run unfiltered (upstream skips TRIMGALORE and passes the raw read channel through) |
| BWA_MEM | `bwa_mem` | bwa 0.7.17, samtools 1.17, htslib 1.17 (upstream 0.7.18 / 1.20 / htslib 1.20.0) | identical (`-M -R '@RG...'`, secondary filter `-F 0x0100` — supplementary `0x800` records are retained, matching upstream; covered by the stub tests — `-t` cores, `samtools view -b`); emits an unsorted BAM like upstream (`SAMTOOLS_SORT` is the separate `sort_align` step, which gets `--reference {config.fasta}`); RG `ID`/`LB` include `{library}` so merged read groups stay distinct; reads per-library trimmed FASTQs (or raw FASTQs under `skip_trimming=true`); index lookup via `find` over `config.bwa_index`, same as upstream; gated on `aligner='bwa'` and the `min_trimmed_reads` per-library gate |
| STAR_GENOMEGENERATE (local) | `star_genomegenerate` | star 2.6.1d, gawk 5.1.0 (upstream env also pins samtools 1.10; not needed here) | gated (`aligner='star' && make_star_index`); identical command (`--genomeSAindexNbases` gawk over the `.fai`, gawk pinned to upstream `STAR_GENOMEGENERATE`'s `conda-forge::gawk=5.1.0`); the index is built in a per-rule scratch `--genomeDir`, validated (SA, SAindex, genomeParameters.txt), and published to `results/star/index/` after clearing stale index files; extra index files (e.g. `chrNameLength.txt`) are preserved |
| STAR_ALIGN (local) | `star_align` | star 2.6.1d | gated (`aligner='star'`); identical command including the upstream chipseq `conf/modules.config` STAR ext.args (`--runMode alignReads --alignIntronMax 1 --alignEndsType EndToEnd --outSAMtype BAM Unsorted --readFilesCommand zcat --runRNGseed 0 --outSAMattributes NH HI AS NM MD`, RG line with ID/SM + conditional CN, ID/LB include `{library}`), with RG options passed as exact argv array elements (no literal shell quotes, and CN spaces preserved) so STAR 2.6.1d parses `@RG` correctly; `{config.fasta}` is a declared input so `optional = "any"` can never skip the rule when reads/index are missing, and the shell guards an empty/non-directory `star_index`; `Aligned.out.bam` renamed to `{pair_id}.{library}.bam` so the shared downstream chain is reused; logs published library-keyed as `results/bwa/library/log/{pair_id}.{library}.Log.*` for MultiQC auto-discovery (each library instance writes its own log set) |
| BOWTIE2_ALIGN | `bowtie2_align` | bowtie2 2.5.2, samtools 1.18 | gated (`aligner='bowtie2'`); identical command (`find`-located index with `.bt2l` fallback, paired-end `-1/-2`, `--threads`, RG flags `--rg-id/--rg` with `ID`/`LB` library-keyed, `SM` minus `_T\d+` + conditional `CN`, `sort_bam=false`/`save_unaligned=false` so `samtools view` emits the BAM directly); stderr captured to `{pair_id}.{library}.bowtie2.log` in scratch and published under `results/bwa/library/log/` for MultiQC auto-discovery (upstream drops the log — no MultiQC bowtie2 section there) |
| CHROMAP_CHROMAP | `chromap_align` | chromap 0.2.6, samtools 1.20 | gated (`aligner='chromap'`); identical command (`-l 2000 --low-mem --SAM -t -x -r -1/-2`, then `samtools addreplacerg -r '@RG...'` + `samtools view -bh`; RG `ID`/`LB` include `{library}`); barcodes/whitelist/chr-order inputs are empty upstream (`[]`), so no such flags |
| BAM_SORT_STATS_SAMTOOLS (library, SAMTOOLS_SORT + SAMTOOLS_INDEX + BAM_STATS_SAMTOOLS) | `sort_align` + `index_align` + `stats_align`/`flagstat_align`/`idxstats_align` | samtools 1.17, htslib 1.17 (upstream 1.20) | identical commands (`samtools cat \| samtools sort --reference {config.fasta}` pipeline, `samtools index -@`, stats/flagstat/idxstats) with library-keyed inputs/outputs (`{pair_id}.{library}`), strict shells, scratch-isolated outputs and non-empty validation; the sorted BAM is written/validated in scratch and moved after clearing stale output; `flagstat_align`/`idxstats_align` consume `{pair_id}.{library}.sorted.bam` (previously hardcoded `.Lb` and broke multi-library runs) |
| PICARD_MERGESAMFILES_LIBRARY | `mergesamfiles` | picard 3.2.0 | per-library chain via the `library` [[values]] table (`values_from = "config.library_ids"`, default `Lb` = single-library names): read QC, trimming, the aligner and sort/index/QC chain fan per library and consume that library's own FASTQs (`raw/{pair_id}.{library}_R{1,2}.fastq.gz`; legacy `raw/{pair_id}_R{1,2}.fastq.gz` only for a single library) so libraries never align the same reads twice; MergeSamFiles gathers every library's sorted BAM into the per-pair mLb BAM via an `expand_inputs` `{lib}` wildcard (one aggregation instance per pair_id), validates every input BAM non-empty before invoking Picard, and uses `--TMP_DIR "$SCRATCH"`; the single-library symlink fast-path is subsumed — MergeSamFiles over one input produces the same mLb output |
| BAM_MARKDUPLICATES_PICARD (PICARD_MARKDUPLICATES + SAMTOOLS_INDEX + BAM_STATS_SAMTOOLS) | `markduplicates` + `index_markdup` + `stats_markdup`/`flagstat_markdup`/`idxstats_markdup` | picard 3.2.0, samtools 1.17 (upstream samtools 1.20) | identical (`--ASSUME_SORTED true --REMOVE_DUPLICATES false --VALIDATION_STRINGENCY LENIENT --TMP_DIR "$SCRATCH"` using a per-rule scratch dir under `${TMPDIR:-/tmp}`, `XMX = memory*1024*8/10` heap) |
| BAM_FILTER_BAMTOOLS → BAMTOOLS_FILTER | `bamtools_filter` | samtools 1.17, htslib 1.17 (upstream 1.15.1), bamtools 2.5.2 | identical flags (`-F 0x004 -F 0x0008 -f 0x001`, conditional `-F 0x0400`/`-q 1` on `keep_dups`/`keep_multi_map`, `-L blacklist`, `assets/bamtools_filter_pe.json`) executed as two fail-closed stages: `samtools view` applies flag/quality filters first, then the configured BED removes excluded reads from that already-filtered BAM — `blacklist_mode="exclude"` (default) uses `-L BED -U` to keep reads outside a true blacklist, while `blacklist_mode="include"` uses `-L BED` to select reads inside an include-regions BED such as `make_blacklist_regions` output (so flag-filtered reads cannot leak through `-U`, which samtools 1.17 uses for every rejection reason); invalid modes fail closed; output cleared before the first samtools call, all intermediates in per-rule scratch, output validated non-empty and moved |
| BAM_FILTER_BAMTOOLS → SAMTOOLS_SORT (name sort) | `sort_name` | samtools 1.17, htslib 1.17 (upstream 1.20) | identical (`samtools cat \| samtools sort --reference {config.fasta} -n`, sort prefix `"$SCRATCH/sort"` in a per-rule scratch dir); sorted BAM written/validated in scratch and moved to the declared output, with pre-tool stale clearing |
| BAM_REMOVE_ORPHANS | `bam_remove_orphans` | python 3.8, pysam 0.19.0, samtools 1.17, htslib 1.17 (upstream 1.15.1) | identical (`bampe_rm_orphan.py ... --only_fr_pairs`); sorted input, script output and its per-run log stay inside the rule's scratch dir, and only the declared BAM is moved to `results/` after non-empty validation |
| BAM_FILTER_BAMTOOLS → BAM_SORT_STATS_SAMTOOLS | `sort_filter` + `index_filter` + `stats_filter`/`flagstat_filter`/`idxstats_filter` | samtools 1.17, htslib 1.17 (upstream 1.20) | identical commands (`samtools sort --reference {config.fasta}`), sort prefix `"$SCRATCH/sort"` in a per-rule scratch dir; the sorted BAM is written/validated in scratch and moved after clearing stale output |
| PRESEQ_LCEXTRAP | `preseq` | preseq 3.2.0 (upstream 3.1.2) | command matches upstream (`lc_extrap -verbose -bam -seed 1 -pe`, command log to stderr) and upstream's retry fallback (`task.attempt > 1` adds `-defects`) is reproduced inside the shell: if attempt 1 fails it retries once with `-defects`, appending both stderr streams to the command log; fails closed if both attempts fail |
| PICARD_COLLECTMULTIPLEMETRICS | `picard_collectmultiplemetrics` | picard 3.2.0 | identical flags (`-Xmx` heap, `--VALIDATION_STRINGENCY LENIENT`, reference); `--TMP_DIR "$SCRATCH"` and `--OUTPUT "$SCRATCH/..."` keep all intermediates in per-rule scratch; validates all 10 expected files then moves explicit names (no cwd `mv *.CollectMultipleMetrics.*`); matches upstream layout: the 5 metric tables go to `picard_metrics/` and the 5 PDFs to `picard_metrics/pdf/` |
| PHANTOM_PEAK_QUALTOOLS | `phantompeakqualtools` | phantompeakqualtools 1.2.2 (bioconda dependency closure; r-base not separately pinned) | identical R invocation (`Rscript --max-ppsize=500000 -e "library(caTools); source(..)" -c= -savp= -savd= -out= -p=threads`); `RUN_SPP=$(command -v run_spp.R)` (explicit missing-tool check), `export TMPDIR="$SCRATCH"`, outputs written/validated in scratch then moved |
| MULTIQC_CUSTOM_PHANTOM_PEAK_QUALTOOLS | `multiqc_custom_phantompeakqualtools` | r-base 4.3.3, gawk 5.1 | identical (cross.correlation RData table, `$9`/`$10` NSC/RSC awk, header concat); r-base/gawk match the upstream local conda pin (4.3.3/5.1) and the shell only needs base R `load`/`write.table`; intermediate TSVs/header copy live in per-rule scratch and are validated before moving |
| BEDTOOLS_GENOMECOV | `bedtools_genomecov` | bedtools 2.30.0 | identical (`-bg -scale 1e6/mapped -pc`, sort, scale-factor file) with `set -euo pipefail`; empty/missing `SCALE_FACTOR` and empty bedGraph/scale-factor outputs are rejected; sort scratch is per-rule |
| UCSC_BEDGRAPHTOBIGWIG | `ucsc_bedgraphtobigwig` | ucsc-bedgraphtobigwig 445 | identical; strict shell, scratch-isolated and non-empty validated |
| DEEPTOOLS_COMPUTEMATRIX (scale-regions) | `deeptools_computematrix` | deeptools 3.5.5, numpy 1.26.4 | identical command (regionBodyLength 1000, ±3000, `--missingDataAsZero --skipZeros --smartLabels`); strict shell, per-rule scratch, non-empty validated; outputs published to upstream's `deepTools/plotProfile/` directory (`*.computeMatrix.mat.gz`, `*.computeMatrix.vals.mat.tab`) |
| DEEPTOOLS_PLOTPROFILE / DEEPTOOLS_PLOTHEATMAP | `deeptools_plotprofile` / `deeptools_plotheatmap` | deeptools 3.5.5, numpy 1.26.4 | identical commands with upstream output names under `deepTools/plotProfile/`: `*.plotProfile.pdf/.tab`, `*.plotHeatmap.pdf`, and `*.plotHeatmap.mat.tab`; strict shells, per-rule scratch, non-empty validated |
| DEEPTOOLS_PLOTFINGERPRINT | `deeptools_plotfingerprint` | deeptools 3.5.5, numpy 1.26.4 | identical (`--skipZeros --numberOfSamples 500000 --labels ip control`, paired bamfiles); control-only samples skipped like upstream; strict shell, per-rule scratch, all three outputs validated |
| KHMER_UNIQUEKMERS | `khmer` | khmer 3.0.0a3 | identical (`unique-kmers.py -k read_length -R report`, `grep ^number`); gated on `macs_gsize` being empty, same as upstream |
| MACS2_CALLPEAK (nf-core) | `macs3_callpeak` | macs3 3.0.1 | identical flags (`--keep-dup all --broad --broad-cutoff 0.1`, conditional `--bdg --SPMR` on `save_macs_pileup`, gsize from khmer or config); `--format BAMPE` for paired-end data, overridden to `--format BAM` when `aligner == 'chromap'` exactly as upstream `conf/modules.config` ext.args; treatment/control pairs map the upstream `ch_ip`/`ch_ip_control_bam` join — control-only samples are pruned from the DAG via `when = "wildcard.control != ''"`, and `peak_input_gate` requires a passing `status.txt` for both the IP and its control (control-drop pairs are pruned from the peak side); a zero-peak MACS3 result (empty `*_peaks.broadPeak` but non-empty `*_peaks.xls`) is accepted and published like upstream's `peaks.size() > 0` filter; `macs_fdr`/`macs_pvalue` use Groovy truthiness (any non-zero numeric value is passed, `0` omitted, invalid strings fail closed); gated on `narrow_peak=false`; pileup `.bdg` files moved to the macs3 dir when `save_macs_pileup=true` |
| FRIP_SCORE | `frip_score` | bedtools 2.30.0, samtools 1.17, htslib 1.17 (upstream 1.15.1) | identical computation (intersectBed `-c -f 0.20`, flagstat `mapped (` non-primary fraction) and upstream awk default `print ip, a/m` formatting (e.g. `0.25`, no `%.10f`); an empty MACS3 peak BED yields FRiP `0` without calling intersectBed, a missing peak file or non-empty peak BED with intersectBed failure/zero mapped reads fails closed; FRiP.txt is published as an extra convenience output (upstream disables its publishDir and keeps it internal); gated on `narrow_peak=false` (narrow twin shares the contract) |
| MULTIQC_CUSTOM_PEAKS | `multiqc_custom_peaks` | bash, awk | identical (`wc -l` peak count, FRiP header concat); peak-count for control-only samples skipped like upstream; zero-peak/control-drop IP samples are skipped via `file_size(peak) > 0` + `peak_status`, and `ip_cleanup` removes stale MQC tables (including under `skip_trimming=true` zero-peak `--rerun`s); gated on `narrow_peak=false` |
| HOMER_ANNOTATEPEAKS | `homer_annotatepeaks` | homer 4.11 | identical (`-gid -gtf -cpu`); gated on `narrow_peak=false`, `peak_status=1` and non-empty peak file (zero-peak IP samples dropped like upstream); `ip_cleanup` removes stale annotations (including under `skip_trimming=true` zero-peak `--rerun`s) |
| PLOT_MACS3_QC | `plot_macs3_qc` | r-base 4.0.3, r-optparse 1.6.6, r-ggplot2 3.3.3, r-reshape2 1.4.4, r-scales 1.1.1 | identical (`-i` comma paths, `-s` paths minus `_peaks.broadPeak`, `-o "$SCRATCH" -p macs3_peak`, validated then moved); shell filters peaks by `peak_status` and non-empty file, matching upstream's filtered peak channel (zero-peak/control-drop samples excluded; missing eligible peaks fail closed, while empty eligible peaks are skipped and the shell fails closed if none remain); the runtime aggregate gate `peak_aggregate_gate*` skips plots when no eligible non-empty peaks remain (upstream empty channel) and cleans stale aggregate plot/annotation outputs; gated on `narrow_peak=false` (narrow twin shares the contract); pins mirror upstream PLOT_MACS3_QC |
| PLOT_HOMER_ANNOTATEPEAKS | `plot_homer_annotatepeaks` | r-base 4.0.3, r-optparse 1.6.6, r-ggplot2 3.3.3, r-reshape2 1.4.4, r-scales 1.1.1 | identical (comma paths, summary + MQC header concat); shell keeps only eligible (`peak_status=1`, non-empty peak) HOMER annotations, matching upstream's filtered peak channel and failing closed on eligible missing/empty annotations while peaks remain; the aggregate gate skips the plot when no eligible non-empty peaks remain and cleans stale outputs; strict shell, per-rule scratch, non-empty validated; gated on `narrow_peak=false`; pins mirror upstream PLOT_HOMER_ANNOTATEPEAKS |
| BED_CONSENSUS_QUANTIFY_QC_BEDTOOLS_FEATURECOUNTS_DESEQ2 → MACS3_CONSENSUS (local) | `macs3_consensus` | bedtools 2.30.0, macs3 3.0.1, r-base 4.0.3, r-optparse 1.7.1, r-upsetr 1.4.0 | identical (mergeBed collapse, `macs3_merged_expand.py --min_replicates`, awk BED/SAF conversion, `plot_peak_intersect.r`, antibody.txt); shell filters out `peak_status=0` and zero-peak IP samples (upstream filtered peak channel), fails closed on any eligible missing peak or if no non-empty eligible peaks remain after filtering, and sorts peak paths alphabetically for mergeBed/names as upstream does; all seven outputs are written and validated in per-rule scratch, stale final outputs are cleared before any tool, then the seven files are moved into `consensus/{antibody}/`; the frontend is runtime-gated on aggregate/per-antibody gate status `> 0` so an all-zero/empty peak channel skips consensus and its optional downstream chain like upstream's empty channel (the gate cleans stale consensus outputs); gated on `narrow_peak=false` (the `_narrow`, `_multi` and `_narrow_multi` twins share this contract) |
| BED_CONSENSUS_QUANTIFY_QC_BEDTOOLS_FEATURECOUNTS_DESEQ2 → HOMER_ANNOTATEPEAKS (consensus) | `homer_annotate_consensus` | homer 4.11 | identical; gated on `narrow_peak=false` |
| ANNOTATE_BOOLEAN_PEAKS (local) | `annotate_boolean_peaks` | envs/core.yaml (coreutils/awk) | identical (`cut -f2-`, sorted paste); gated on `narrow_peak=false` |
| SUBREAD_FEATURECOUNTS | `subread_featurecounts` | subread 2.0.1 | identical (`-F SAF -O --fracOverlap 0.2 -p -s 0`, counts IP-sample BAMs only); keeps BAMs for zero-peak IP samples like upstream (BAM channels are unfiltered) while dropping control-drop (`peak_status=0`) samples, and sorts the BAM path list alphabetically; runtime-gated on the consensus aggregate/per-antibody gate marker (`> 0`) so an all-zero/empty consensus channel skips quantification like upstream while a partial zero-peak IP still quantifies surviving IP BAMs; strict shell, validates non-empty BAM list and counts/summary in scratch before moving; gated on `narrow_peak=false` |
| DESEQ2_QC (local) | `deseq2_qc` | R 4.2, DESeq2 1.38.0, optparse 1.7.3, ggplot2 3.4.2, pheatmap 1.0.12, RColorBrewer 1.1_3 (port-pinned closure; upstream conda spec unpinned) | identical invocation (`--id_col 1 --sample_suffix .mLb.clN.sorted.bam --count_col 7`, header sed `_1` suffixes, mv to deseq2/); `--vst TRUE` is emitted only when `config.deseq2_vst=true` (upstream default); `false` runs the script's rlog branch with no `--vst` flag (upstream `conf/modules.config:692`) and invalid values fail closed; documented low-variance fallback: when `varianceStabilizingTransformation` errors, it emits a warning, uses `log2(normalized counts + 1)` for PCA/clustering, and records `metadata(dds)$qc_transform = "log2(normalized+1)_fallback"`; degenerate all-equal sample distances get explicit non-degenerate `pheatmap` breaks so the heatmap page is still produced instead of being skipped; strict shell, scratch-isolated and all outputs validated; gated on `narrow_peak=false` |
| IGV (local) | `igv` | python 3.8.3 | identical session XML via `igv_files_to_session.py ... --path_prefix '../../../'`, so `results/...` resource entries resolve from the published XML directory `results/igv/{broad_peak,narrow_peak}/` to the actual `results/...` files (and `../../genome/genome.fa` resolves to `results/genome/genome.fa`); layout tests assert every resource path exists for single-antibody, multi-antibody, broad and narrow sessions; genome.fa publish, consensus guard; `antibody.txt` path mappings are exact/final-component replacements, so a root-relative consensus path already equal to its mapping is not expanded twice; the input lists are **pinned to the current run**: bigWigs iterate `config.pair_ids` and skip pairs with `status.txt=0` (when trimming is active; `peak_status.txt` is not consulted in this loop); peaks iterate `config.ip_ids`, skipping `peak_status=0` and zero-byte/empty peak files (upstream filtered peak channel; missing eligible peak files fail closed), consensus/antibody.txt use `config.antibody` (or the `metadata_file` antibody set in multi-antibody mode, parsed header-aware by `scripts/metadata_antibodies.py`), so stale files from removed samples cannot enter sessions; unexpected consensus outputs not present in `[config].metadata_file` also fail closed (catching drift/stale consensus directories), and the helper fails on malformed metadata tables, though a missing replicate row within an existing antibody is not detected by this scan (run `scripts/check_metadata_sync.py`); the IGV rule runs with empty lists exactly like upstream `chipseq.nf:505-513`: the genome FASTA is always supplied and the bigWig/peak/consensus lists use `.collect{it[1]}.ifEmpty([])`, so all-zero-peak runs publish a valid bigWig-only `igv_session.xml`, all-libraries-dropped runs publish a valid genome-only `igv_session.xml` (empty `<Resources>` and `<Panel>` tracks), and `results/genome/genome.fa` is always published; in multi-antibody mode per-antibody consensus-gate markers `0` omit only zero-peak antibodies' consensus entries while surviving antibodies stay; an absent aggregate-gate marker with missing consensus, a marker `1` without its consensus files, or an invalid marker fails closed; strict shell, scratch-isolated, missing current inputs fail closed while `skip_consensus_peaks` leaves consensus optional; gated on `narrow_peak=false` |
| MULTIQC (local) | `multiqc` | multiqc 1.23, plotly 5.24.1, kaleido 0.2.1 | upstream mechanism replicated with per-rule scratch: `scripts/multiqc_config_with_library.py` derives `$SCRATCH/multiqc_config.yml` from `assets/multiqc_config.yml` (injecting a single-library suffix-cleanup regex only when `library_ids` has one entry; multi-library runs keep `.{library}` names distinct, and the static `.Lb` cleanup entry is gone) and it is passed as `multiqc -f -o "$SCRATCH" -c "$SCRATCH/multiqc_config.yml" .` (no cwd config staging); required (`multiqc_workflow_summary`) plus conditional QC patterns in `expand_inputs` whose absent entries are tolerated when skip flags/optional drop propagation remove producers, matching upstream's `.ifEmpty([])` channels; the rule is `optional = "any"` so dropped per-sample instances do not block the report while the always-planned workflow summary keeps clean-tree plans runnable); MultiQC still runs when aggregate gates skip peak-dependent rules, so all-zero-peak runs complete and the report is produced from remaining BAM/QC outputs; `depends_on` and `expand_inputs` include the `qc::pair_cleanup` / `peaks::ip_cleanup` markers so stale files from dropped libraries/control-drop/zero-peak IPs are removed before MultiQC scans `.`; config `path_filters`/`report_section_order` adapted to this port's `results/` layout; report, `multiqc_data/` and `multiqc_plots/` validated then moved into `results/multiqc/broad_peak/`; gated on `narrow_peak=false`. Known limitation: MultiQC scans `.` like upstream, so stale result files from samples removed from the workflow are not generically pruned; such files should be cleaned or the run started in a fresh workdir |
| MACS2_CALLPEAK / FRIP_SCORE / MULTIQC_CUSTOM_PEAKS / HOMER_ANNOTATEPEAKS / PLOT_MACS3_QC / PLOT_HOMER_ANNOTATEPEAKS / MACS3_CONSENSUS / HOMER_ANNOTATEPEAKS (consensus) / ANNOTATE_BOOLEAN_PEAKS / SUBREAD_FEATURECOUNTS / DESEQ2_QC / IGV / MULTIQC — narrow_peak mode | `*_narrow` rules (14, plus `*_narrow_multi` twins) | same tools | identical commands with the upstream narrow_peak layout: MACS3 without `--broad/--broad-cutoff` (plus `*_summits.bed`), `narrowPeak` suffixes everywhere, `narrow_peak/` dirs (macs3, consensus, igv, multiqc), consensus merge of columns 2-10 (`collapse` x9) and `--is_narrow_peak`; shares the zero-peak/control-drop filtering, aggregate all-zero gates (cleaning stale consensus/plot outputs; IGV keeps upstream empty-list session behavior: bigWig-only for zero-peak runs and genome-only for all-libraries-dropped runs), sorted inputs, conditional VST, and adds `ip_cleanup_narrow` (also active under `skip_trimming=true`); all gated on `narrow_peak=true` |
| GTF2BED | `gtf2bed` | perl 5.26.2 | gated (`make_gene_bed`); runs the upstream `bin/gtf2bed` script verbatim; output fixed at `results/genome/gene.bed` (upstream names it after the GTF basename) |
| GENOME_BLACKLIST_REGIONS | `blacklist_regions` | bedtools 2.30.0 | gated (`make_blacklist_regions`); identical `sortBed \| complementBed` pipeline producing `chrom.sizes.include_regions.bed` (a regions-to-keep file: point `blacklist` at it with `blacklist_mode = "include"`; the default `blacklist_mode = "exclude"` expects a true blacklist BED) |
| CUSTOM_GETCHROMSIZES | `getchromsizes` | samtools 1.20 | gated (`make_chrom_sizes`); identical script (`samtools faidx` + `cut -f 1,2`); runs in per-rule scratch on a symlink to the FASTA with absolute-safe path resolution (relative paths are prefixed with `$PWD`, absolute paths are used as-is and validated non-dangling; the user's reference files are never touched), validates scratch `genome.fa.fai`/`chrom.sizes`, clears stale declared outputs before the tool call, and publishes only `results/genome/chrom.sizes` + `results/genome/genome.fa.fai` (upstream names them `{fasta}.sizes` / `{fasta}.fai`; no `results/genome/genome.fa` symlink is published) |
| BWA_INDEX | `bwa_index_build` | bwa 0.7.18 | gated (`aligner='bwa' && make_bwa_index`); identical command (`bwa index -p {prefix} {fasta}`); all five index files are built/validated in scratch after clearing stale outputs, then moved to the fixed `results/bwa/index/genome` prefix (upstream names the files after the fasta basename — `bwa_mem` locates the index by `find`, so the prefix is transparent) |
| BOWTIE2_BUILD | `bowtie2_index_build` | bowtie2 2.5.2 | gated (`aligner='bowtie2' && make_bowtie2_index`); identical command (`bowtie2-build --threads`); the six index files are built/validated in scratch after clearing stale outputs, then moved to the fixed `results/bowtie2/index/genome` base (upstream names the files after the fasta basename — `bowtie2_align` locates the index by `find`, so the base is transparent) |
| CHROMAP_INDEX | `chromap_index_build` | chromap 0.2.6 | gated (`aligner='chromap' && make_chromap_index`); identical command (`chromap -i -t -r -o`); index built/validated in scratch after clearing stale output, then moved to `results/chromap/index/genome.index` (upstream names it `{fasta.baseName}.index`) |
| prepare_genome (gunzip/untar, GFFREAD) / samplesheet_check | — | — | **not ported** — compressed-reference gunzip/untar convenience, GFFREAD (GFF3 -> GTF) and samplesheet validation/staging (the port consumes pre-built plain reference files; the samplesheet analogue is `[[pairs]]`). The reference-derivation steps that make sense on plain files ARE ported as gated rules — getchromsizes and the BWA/Bowtie2/Chromap/STAR index builders (rows above) |
| UMI handling (UMITOOLS_EXTRACT, umi_extract) | — | — | **not ported** — `with_umi=false` is hardcoded in chipseq.nf at 2.1.0 (dead branch; the parameter does not exist) |
| save_reference / save_trimmed / save_unaligned outputs | — | — | publish branches that are `false` by default upstream; the port always behaves as `save_align_intermeds=true` (intermediates are kept). Upstream 2.1.0 has no `save_mapped` / `save_tracks` params. `save_macs_pileup` IS ported (conditional pileup publication in both macs3 rules) |
| DUMP_SOFTWARE_VERSIONS | engine-native export: `oxo-flow report --versions-yml <file> main.oxoflow` | — | oxo-flow ≥ 0.17.0 exports an nf-core-style `versions.yml` derived statically from the workflow declarations: one entry per rule (93 rules) with its pinned conda environment spec (`envs/*.yaml`) and content hash. Deviation: it is a standalone CI-diff artifact, not a per-process runtime capture — upstream records each tool's runtime version at execution time; the export reflects the pinned versions in the definition (resolved runtime package versions depend on the execution environment). Per-rule `versions.yml` emission inside every command is deliberately not replicated (it would change every rule's command while the default plan stays byte-identical). |
| pipeline summary + software versions sections of MultiQC | `multiqc_workflow_summary` (scripts/multiqc_workflow_summary.py) | Python 3 | port of the nf-core template paramsSummaryMap + paramsSummaryMultiqc pair: renders the Workflow Summary custom-content YAML (per-schema-group params that differ from defaults + port-only options including `min_trimmed_reads`/`deseq2_vst` + Core options adapted to the engine: version / commandLine / launchDir / projectDir) into `results/multiqc/workflow_summary_mqc.yaml`, which all four MultiQC rules consume (MultiQC auto-discovers it from the run root). (The software-versions half — DUMP_SOFTWARE_VERSIONS — is covered by the engine-native export above.) |
| Multi-antibody consensus (`consensus_cluster` grouping) | `macs3_consensus_multi` / `homer_annotate_consensus_multi` / `annotate_boolean_peaks_multi` / `subread_featurecounts_multi` / `deseq2_qc_multi` / `igv_multi` / `multiqc_multi` (+ `*_narrow_multi` variants) | same tools | upstream groups the consensus chain by `meta.antibody` (groupTuple `by: antibody`); the port does the same with the engine's metadata binding — `[workflow] metadata_file` (TSV/CSV sample + antibody columns, or JSON `sample`/`antibody` keys) + `input_groups` `group_by = "meta.antibody"` runs the consensus chain once per distinct antibody with per-antibody inputs, and the IGV/MultiQC rules collect every antibody (IGV enumerates antibodies header-aware via `scripts/metadata_antibodies.py`, failing closed on malformed metadata tables, missing/unexpected consensus outputs, and unexpected antibodies; engine missing/extra metadata rows only warn META-009/META-011—missing rows can drop a sample from grouping—and `scripts/check_metadata_sync.py` enforces pair coverage fail-closed). Per-antibody `peak_consensus_gate_multi*` markers skip/clean only zero-peak antibodies (partial all-zero multi runs keep surviving antibody consensus and IGV entries; all-zero multi cleans global consensus/plot outputs while IGV still runs with bigWigs and empty peak/consensus lists, and an all-libraries-dropped multi run publishes a genome-only session), and `peak_aggregate_gate*` gates global plots when no peaks survive (IGV remains runnable, upstream parity). Gated on `config.multi_antibody` (default `false` — the single-antibody `config.antibody` path runs; `metadata_file` is still required and coverage-checked by `scripts/check_metadata_sync.py`); see [Multi-antibody runs](#multi-antibody-runs) |

### Known divergences

- **Sample metadata**: nf-core reads a samplesheet (`--input`); oxo-flow uses
  `[[pairs]]` in `main.oxoflow` (pair_id, experiment, control). `ip_ids`
  (samples that receive peak calling) must be kept in sync with `[[pairs]]`.
  Upstream runs MACS3/FRiP/plotFingerprint only for samples that have a
  control; the port mirrors this exactly with the wildcard-scoped gate
  `when = "wildcard.control != ''"` on every per-pair peak/QC rule, so
  control-only samples never enter the peak DAG (an empty `{control}` binding
  must never render an empty-sample path such as `.mLb.clN.sorted.bam`).
  The `metadata_file` table (first-column sample ids + `antibody`
  column/key; JSON list with `sample`/`antibody` keys) is required for every
  run, including `multi_antibody = false`; it is declared identically in
  `[workflow]` and `[config]`, covers each `[[pairs]]` entry by its `pair_id`
  row or by its experiment and control rows when `pair_id` is absent, and
  contains no ids outside the `pair_id`/`experiment`/`control` domain.
  Engine row checks warn META-009/META-011 (a missing row may drop that
  sample from multi-antibody grouping); `scripts/check_metadata_sync.py`
  enforces coverage fail-closed.
- **Post-trim minimum-read filter (`min_trimmed_reads`)**: upstream
  `workflows/chipseq.nf:130` hardcodes 10000 and filters the TrimGalore read
  channel (`getTrimGaloreReadsAfterFiltering` subtracts the R2
  shorter-than-cutoff count from total; a missing log is treated upstream as
  passing). The port exposes `min_trimmed_reads` in `[config]` (default
  10000, matching upstream) so fixtures and real runs share the gate,
  records the same retained count in
  `results/trimgalore/qc/{pair_id}.{library}.retained.txt`, and drops
  below-threshold libraries/fully dropped pairs from alignment and all
  downstream steps. `min_trimmed_reads` must be a non-negative integer:
  `trim_filter` rejects decimals, negatives and non-numeric values fail-closed,
  matching the engine's integer `when` comparison semantics (`10000.5` would
  otherwise skip a 10001-read library in the engine while `trim_filter`
  accepted it numerically). The R2 report parser uses the real TrimGalore
  0.6.7 wording (`<N> sequences processed in total` and `Number of sequence
  pairs removed because at least one read was shorter than the length cutoff
  (20 bp): <M> (...)`), which appears only in the R2 report for paired-end
  runs. The aligners keep the retained-count reader `when` gate;
  the downstream per-sample chains use `optional = true` input propagation
  after `pair_cleanup` removes dropped outputs (aggregate/cleanup/report rules
  use `optional = "any"` so absent dropped instances do not block surviving
  samples), with shells still filtering against the `trim_filter`/
  `peak_input_gate` status markers. Two deliberate differences from upstream: a missing or
  unparseable trimming report fails closed (upstream keeps the library), and
  a configurable threshold can be lowered (e.g. `--arg min_trimmed_reads=1`
  for tiny test data). FASTQC/TRIMGALORE outputs are retained for dropped
  libraries like upstream, and `pair_cleanup` removes stale downstream files
  left by an earlier run where the library had passed (upstream starts from
  a clean workdir). `skip_trimming=true` bypasses the filter like upstream; `ip_cleanup*` still runs without requiring a `peak_status` marker (defaulting to eligible) so a `--rerun` with all-zero peaks clears stale per-sample annotation/MultiQC FRiP tables.
- **Zero-peak IP and control-drop samples**: upstream filters
  `MACS3_CALLPEAK.out.peak` by `peaks.size() > 0` before FRiP, custom
  MultiQC peaks, HOMER annotation, plot QC, consensus peaks, IGV peaks and
  `peaks` publication, while keeping the IP/control BAM channels for
  consensus quantification; control-drop pairs are excluded from the peak
  side by the IP+control join. When the filtered peak channel is empty,
  upstream emits no consensus/plot/featureCounts/DESeq2 work, while its IGV
  call still runs with the surviving bigWigs (possibly none), genome and
  `.collect{it[1]}.ifEmpty([])` peak/consensus lists, and the run completes.
  The port reproduces this:
  MACS3 may publish an empty
  `*_peaks.broadPeak`/`narrowPeak` (the `.xls` summary must still be
  non-empty), `multiqc_custom_peaks*`/`homer_annotatepeaks*` are skipped when
  the peak file is empty (explicit `file_size(peak) > 0` gate; dropped pairs
  skip via optional-input propagation), and the runtime aggregate gates
  (`peak_aggregate_gate*` for single-antibody runs, per-antibody
  `peak_consensus_gate_multi*` in multi-antibody mode) compute whether any
  eligible non-empty peaks survive. When none remain, the gates write status
  `0`, clean stale consensus/plot and aggregate annotation outputs (not IGV
  session/files or `results/genome/genome.fa`), the consensus frontends
  (`macs3_consensus*`), plots and `subread_featurecounts*` skip via their
  marker `when` gates, while `homer_annotate_consensus*`,
  `annotate_boolean_peaks*` and `deseq2_qc*` (`optional = true`) skip via
  optional-input propagation because the cleaned consensus/featureCounts
  outputs are absent. IGV runs with whatever bigWig list survived and empty
  peak/consensus lists (or an empty bigWig list when all pairs were dropped
  by `min_trimmed_reads`), publishing a valid bigWig-only or genome-only
  `igv_session.xml` plus `results/genome/genome.fa`, and MultiQC, BAM
  channels, FRiP and the remaining `status.txt` outputs still succeed — an
  all-zero-peak or all-libraries-dropped broad, narrow, multi-antibody or
  narrow+multi-antibody run completes like upstream. In a partial
  multi-antibody run only the zero-peak antibody's marker is `0`, so its
  consensus directory is cleaned and multi-antibody IGV omits that
  antibody's consensus entry while keeping the surviving antibody and its
  consensus. When peaks do remain, consensus/plot/IGV shells still drop
  zero-peak and `peak_status=0` samples from peak-driven lists and fail
  closed if an eligible sample's peak/annotation is missing (or a non-empty
  eligible sample's annotation is empty); IGV keeps surviving bigWigs (or
  none, when all pairs were dropped) and the genome even when all
  bigWig/peak-driven lists are empty, publishing a valid genome-only
  session in the all-dropped case; `subread_featurecounts*` is gated on the
  consensus marker so an all-zero consensus channel skips while partial
  zero-peak IP BAMs are kept like upstream; `ip_cleanup*` removes stale
  peak-side outputs before MultiQC scans `.` and also runs under
  `skip_trimming=true` without a `peak_status` marker, clearing stale
  per-sample annotation/`peak_count_mqc`/`FRiP_mqc` outputs on zero-peak
  `--rerun`s. This leaves one deliberate divergence: `frip_score*`
  writes `0` for an empty peak BED (upstream awk default formatting) and
  publishes `FRiP.txt` under `.../macs3/{broad,narrow}_peak/qc/` as a
  convenience output, whereas upstream filters zero-peak samples out of the
  FRiP channel entirely and `FRIP_SCORE` has `publishDir.enabled: false`
  (only the MultiQC tables from `MULTIQC_CUSTOM_PEAKS` are published). A
  zero-peak IP therefore has a numeric `0` FRiP in the port instead of no
  FRiP row.
- **`read_length` default**: upstream defaults `read_length` to `null` and
  aborts at startup when both `read_length` and `macs_gsize` are unset
  (`nextflow.config:16`, `subworkflows/local/utils_nfcore_chipseq_pipeline/main.nf:147-148`).
  The port defaults `read_length` to 100 (matching the shipped 100 bp
  fixtures) and validates it fail-closed in the `khmer` shell (empty,
  non-integer or non-positive values abort with an actionable message when
  `macs_gsize` is empty); set `macs_gsize` or the matching `read_length` for
  other read lengths. Defaulting to 100 rather than failing on an unset
  value keeps the documented default launch working out of the box.
- **`deseq2_vst` and unported upstream parameters**: `deseq2_vst` is
  supported (default `true`; `false` runs the DESeq2 rlog branch without
  `--vst`, matching `conf/modules.config:692`; other values fail closed).
  The following upstream parameters are not ported: `multiqc_config`,
  `multiqc_logo`, `multiqc_methods_description` (MultiQC config is generated
  from `assets/multiqc_config.yml` by the port helper),
  `email`/`email_on_fail` (no mailer in the engine),
  `max_cpus`/`max_memory`/`max_time` (resource limits live in the rule
  `[rules.resources]` blocks), `bamtools_filter_se_config` (paired-end-only
  port), and the `save_reference`/`save_trimmed`/`save_unaligned` publish
  branches (`metadata.json` `not_applicable` notes; the port keeps
  intermediates).
- **FRiP / MACS3 formatting and gating**: FRiP values use upstream awk
  default formatting (`0.25`, `0`) rather than `%.10f`; `FRiP.txt` is an
  extra published file as noted above; MACS3 `macs_fdr`/`macs_pvalue` use
  Groovy truthiness (any non-zero numeric value including negatives is
  passed, `0` is omitted, malformed values fail closed) instead of a `> 0`
  test.
- **Input ordering**: consensus rules sort peak paths alphabetically before
  `mergeBed`/`macs3_merged_expand.py` (so boolean/SAF column names follow
  sorted paths, not `ip_ids` order), and featureCounts rules sort their BAM
  path list alphabetically, matching upstream `.sort()`.
- **Resource mapping**: rule resource requests follow the port's policy
  (largest aligners/TrimGalore/STAR index 12 threads/72 GB;
  `bowtie2_index_build` 12 threads/36 GB; most others 6 threads/36 GB; small
  tools 1-2 threads/6-12 GB) rather than mirroring every upstream
  `process_single`/`process_low`/`process_medium`/`process_high` label.
  Notable deviations from upstream labels: `gtf2bed` 1c/6G vs `process_low`
  2c/12G; `bedtools_genomecov` 1c/12G, `frip_score*` 1c/6G, `plot_macs3_qc*`
  1c/6G and `plot_homer_annotatepeaks*` 1c/6G vs `process_medium` 6c/36G
  (under-requests); `khmer` 6c/36G vs `process_low` 2c/12G; `preseq` 6c/36G
  and `picard_collectmultiplemetrics` 6c/36G vs `process_single` 1c/6G;
  `stats_*` 6c/36G and `flagstat_*` 2c/12G vs `process_single` 1c/6G;
  `deeptools_computematrix` and `deeptools_plotfingerprint` 6c/36G vs
  `process_high` 12c/72G; `markduplicates`/`mergesamfiles` 1 thread vs
  `process_medium` 6 threads; `ucsc_bedgraphtobigwig` 1c/12G vs
  `process_single` 1c/6G; `bowtie2_index_build` 12c/36G vs `process_high`
  12c/72G (documented in the Compute paragraph). These affect scheduling
  performance only, not results.
- **Second sort removed / samtools `--reference`**: `bwa_mem` now emits an
  unsorted BAM via `samtools view -F 0x0100 -b` (upstream `BWA_MEM` leaves
  sorting to `SAMTOOLS_SORT`) and `sort_align` performs the only
  coordinate sort; `sort_align`, `sort_filter` and `sort_name` pass
  `--reference {config.fasta}` as upstream `samtools/sort` does.
- **Pinned tool versions differ from upstream 2.1.0 in several chains**: the
  Fidelity table lists the exact port pins; verified against upstream
  `modules/nf-core/*/environment.yml` and local module `conda` specs at tag
  2.1.0, the pinned differences are:
  - **BWA_MEM**: bwa 0.7.17 + samtools 1.17 + htslib 1.17 (`envs/bwa-mem.yaml`)
    vs upstream bwa 0.7.18 + samtools 1.20 (+ htslib 1.20.0). bwa 0.7.17 is
    pinned deliberately because 0.7.18 aborts on the shipped fixture index;
    `bwa_index_build` remains bwa 0.7.18 like upstream.
  - **samtools chains**: samtools 1.17 in BWA sorting/indexing/QC
    (`sort_align` ... `idxstats_align`), mark-duplicate metrics/indexing
    (`envs/picard-samtools.yaml` + `index_markdup` ...), name sort,
    post-filter sort/index/QC, `bamtools_filter`, `bam_remove_orphans`, and
    `frip_score`; upstream nf-core `samtools/*` modules pin samtools 1.20
    (+ htslib 1.20), while upstream local `bamtools_filter`,
    `bam_remove_orphans`, and `frip_score` conda specs pin samtools 1.15.1.
    `chromap_align` and `getchromsizes` keep samtools 1.20 like upstream.
  - **PRESEQ_LCEXTRAP**: preseq 3.2.0 (`envs/preseq.yaml`) vs upstream
    3.1.2.
  - **htslib closure**: upstream module envs pin `htslib=1.20`/`1.20.0`
    (`bwa_mem`, `samtools/*`, `getchromsizes`); this port pins `htslib`
    explicitly in every env that ships samtools/pysam, matched to the env's
    samtools pin — `htslib=1.17` with samtools 1.17 (`bwa-mem`,
    `bamtools-samtools`, `bedtools-samtools`, `picard-samtools`, `pysam`,
    `samtools-1.17`), `htslib=1.18` with samtools 1.18 (`bowtie2-samtools`),
    and `htslib=1.20` with samtools 1.20 (`chromap-samtools`,
    `samtools-1.20`); the `htslib=1.17`/`1.18` pins are the compatible
    matches for the deliberately older samtools pins documented above.
  - **Other environment differences**: `envs/core.yaml` (coreutils 9.5,
    gawk 5.1, grep 3.11, gzip 1.13, sed 4.8, tar 1.34) replaces upstream
    local modules' `ubuntu:20.04` container / `sed=4.7` conda specs
    (`annotate_boolean_peaks`, `multiqc_custom_peaks`); `trimgalore` pins
    trim-galore 0.6.7 and cutadapt 3.4 (`envs/trim-galore.yaml`), matching
    upstream's `environment.yml`;
    `star_genomegenerate` omits upstream's samtools=1.10 because it consumes
    the supplied `.fai` instead of re-running samtools faidx;
    `bowtie2_align` omits upstream's helper `pigz=2.6` because the port emits
    BAM directly; `multiqc_custom_phantompeakqualtools` pins r-base 4.3.3 +
    gawk 5.1 (`envs/r-ppq.yaml`) matching the upstream local pin and script
    needs; `plot_macs3_qc`/`plot_homer_annotatepeaks`
    pin r-base 4.0.3 and the four R packages their scripts import (`optparse`,
    `ggplot2`, `reshape2`, `scales`) while upstream conda specs also list
    `r-viridis=0.5.1`, `r-tidyverse=1.3.0`,
    `bioconductor-biostrings=2.58.0`, and
    `bioconductor-complexheatmap=2.6.2`; the R/Python helper closure (numpy
    1.26.4 + python 3.12 for deepTools; plotly 5.24.1 + kaleido 0.2.1 for
    MultiQC; R 4.2 + DESeq2 1.38.0 et al for DESeq2 QC; r-base 4.0.3 +
    r-optparse 1.7.1 + r-upsetr 1.4.0 + macs3 3.0.1 for consensus) is
    explicitly pinned where upstream's local conda specs are unpinned.
- **Reference inputs**: upstream derives references from `--genome`/iGenomes
  (GTF2BED for gene body regions, blacklist check); this port consumes
  pre-built files (`fasta`, `fai`, `gtf`, `gene_bed`, `chrom_sizes`,
  `blacklist`, index prefixes). `blacklist` defaults to a true blacklist BED
  interpreted with `blacklist_mode = "exclude"`; if you derive upstream's
  complement with
  `make_blacklist_regions`, set `blacklist_mode = "include"` as well so the
  documented path cannot invert filtering. The derivation steps that make
  sense on plain reference files are ported as gated rules — `make_gene_bed`,
  `make_blacklist_regions`, `make_chrom_sizes`, `make_bwa_index`,
  `make_bowtie2_index`, `make_chromap_index`, `make_star_index` (see the
  Fidelity table).
- **DESeq2 QC low-variance fallback**: upstream calls
  `varianceStabilizingTransformation` directly; on very low-variance count
  tables where DESeq2 errors, the port warns, falls back to
  `log2(normalized counts + 1)`, records the transform in
  `metadata(dds)$qc_transform`, and still renders the distance heatmap with
  explicit non-degenerate breaks. All declared QC tables/plots/RDS outputs
  are produced in both cases.
- **Fixed output names for derived references**: the gated reference rules
  write fixed names — `results/genome/gene.bed`,
  `results/genome/chrom.sizes`, `results/genome/genome.fa.fai`,
  `results/bwa/index/genome.*`, `results/bowtie2/index/genome.*.bt2`,
  `results/chromap/index/genome.index`, `results/star/index/` — where
  upstream names outputs after the FASTA/GTF basename. The consuming rules
  locate indexes by `find`, so the prefix is transparent; point the config
  keys at the generated paths when the rules are enabled.
- **Multi-library reads and merge**: upstream groups libraries by `meta.id`
  minus `_T\d+` and merges variable-size library sets before markduplicates.
  The port exposes that dimension through `config.library_ids` (default `Lb`
  = single-library names). Read QC, trimming, alignment, sort/index/QC and
  their read groups fan out per `library`; each library consumes its own
  FASTQs (`{raw_dir}/{pair_id}.{library}_R{1,2}.fastq.gz`). The legacy
  `{raw_dir}/{pair_id}_R{1,2}.fastq.gz` names remain accepted only when
  `library_ids` has one entry, and the shell fails closed if a multi-library
  run lacks the per-library pair. `mergesamfiles` gathers every library's
  sorted BAM into the per-pair mLb BAM via an `expand_inputs` `{lib}` wildcard
  (one aggregation instance per `pair_id`), validating inputs non-empty.
  STAR/bowtie2 logs stay library-keyed; after the merge, downstream rules
  key on `pair_id` as upstream does.
- **Per-rule scratch, strict shells and fail-closed outputs**: every rule
  runs under `set -euo pipefail`; rules use
  `SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/<rule>.<sample>.XXXXXX")` with an
  `EXIT` trap and never create fixed scratch names in the shared run
  directory. Declared outputs are cleared **before any tool invocation**
  (including the sort/filter/reference-index/consensus rules and
  `bamtools_filter`'s output), tool outputs are staged and validated
  non-empty in per-rule scratch, and only validated files/directories are
  moved into `results/` (the STAR index directory, all five/six index
  files, `getchromsizes`'s `chrom.sizes`+`genome.fa.fai`, all seven
  consensus files, and the BAMs from `sort_align`/`sort_name`/`sort_filter`
  follow this contract); `bamtools_filter` applies flag/quality filtering
  before blacklist filtering so `samtools -U` cannot leak excluded reads.
  `library_ids` fans the read-QC/alignment/sort/index/QC chain per library;
  STAR logs are library-keyed and `mergesamfiles` stays one aggregation
  instance per `pair_id`.
- **Skip flags keep the DAG consistent**: every `skip_*` toggle gates only
  its own producers (matching upstream), while aligners accept raw reads when
  `skip_trimming=true`. Conditional QC/peak producers of IGV and MultiQC are
  wired through `expand_inputs` (absent entries are tolerated, matching
  upstream's `.ifEmpty([])` channels), so the reports remain schedulable and
  run with the surviving QC outputs when `skip_fastqc`, `skip_qc`,
  `skip_picard_metrics`, `skip_preseq`, `skip_spp`, `skip_plot_profile`,
  `skip_plot_fingerprint`, `skip_peak_annotation`, `skip_peak_qc`,
  `skip_consensus_peaks` or `skip_deseq2_qc` are set.
  `skip_consensus_peaks` no longer requires `skip_igv`/`skip_multiqc`: IGV
  omits the consensus lists, MultiQC reports the remaining QC sections.
- **Optional-input skip propagation (oxo-flow >= 0.38.1)**: on oxo-flow
  >= 0.38.1, `optional` inputs are credited to planned producers (the
  0.38.0 bug that resolved them only against files already on disk at plan
  time, skipping rules on a clean tree, was fixed in 0.38.1). The port uses
  that contract for the post-trim drop chain: aligners keep the retained-count
  reader `when` gate, downstream per-sample alignment/filter/track/peak rules
  are `optional = true`, and cleanup (`pair_cleanup`, `ip_cleanup`) removes
  dropped outputs so an optional consumer skips cleanly instead of reading a
  stale file; `mergesamfiles`, the skip-tolerant consensus front-end
  (`macs3_consensus*`, `subread_featurecounts*`) and aggregate/cleanup/report
  rules that must run for surviving samples are `optional = "any"` so a
  missing dropped instance does not block them; downstream consensus
  annotation/DESeq2 rules are `optional = true` so they skip via
  optional-input propagation when the consensus front-end produced no output
  instead of running against only external reference assets. HOMER/custom
  peak MultiQC keep the
  explicit `file_size(peak) > 0` reader gate for zero-peak IPs. This keeps
  branch gating exact while avoiding a per-rule runtime-reader `when` on every
  downstream instance (oxo-flow 0.38.1's planner is roughly 12x slower when
  many reader `when` conditions are present). Alternative-candidate rules
  (read QC/trimming and aligners, whose inputs are trimmed vs raw/legacy
  FASTQs) keep `optional = "any"` and still declare `{config.fasta}`, so an
  empty `star_index` or missing reads runs the fail-closed shell instead of
  silently skipping the rule. A mutation test asserts the 0.38.1 contract (the
  optional-gated MACS3 consumer still runs on a clean tree) and a separate
  `when`-gate mutation proves gate changes still skip rules.
- **MultiQC config**: `path_filters` and `report_section_order` were adapted
  to the port's `results/` layout and the `antibody.txt` convention; the
  `multiqc_multi` variant scans the per-antibody `consensus/{antibody}/`
  trees instead of relying on antibody-specific inputs. The config is
  generated per run by `scripts/multiqc_config_with_library.py` so the sample
  name cleanup is library-aware (static `.Lb` stripping is removed); module
  order and custom-content sections are otherwise identical. MultiQC still
  scans the workdir (`.`), as upstream does, so stale result files left by
  samples removed from the workflow are not generically pruned.
- **Aligner output tree**: every aligner's results stay under `results/bwa/`
  (bwa_mem/star_align/bowtie2_align/chromap_align all produce
  `results/bwa/library/{pair_id}.Lb.bam`, so the whole downstream chain is
  shared — upstream writes `results/{aligner}/library/` instead). Upstream
  also routes STAR BAMs through the same `results/bwa/` subworkflows — the
  difference is only that upstream STAR alignment writes
  `{id}.Aligned.out.bam`; the port renames it to `{pair_id}.{library}.bam`.
  STAR logs are published library-keyed as
  `results/bwa/library/log/{pair_id}.{library}.Log.*` (upstream feeds them
  to MultiQC only, from the workdir); the bowtie2 log
  (`{pair_id}.{library}.bowtie2.log`) is published to the same directory for
  MultiQC auto-discovery (upstream does not feed it to MultiQC at all).
- **STAR index generation**: `star_genomegenerate` computes
  `--genomeSAindexNbases` from the provided `.fai` (upstream re-derives the
  index with `samtools faidx` inside its workdir); this port consumes the
  supplied index so the reference files are never touched. The index is
  built under a per-rule scratch `--genomeDir`, validated, and published to
  the fixed `results/star/index/` directory after clearing stale index
  files — set `star_index = "results/star/index"` with
  `make_star_index = true`.
- **GTF2BED output name**: `gtf2bed` writes `results/genome/gene.bed`
  (upstream names it `{gtf.baseName}.bed`); point `gene_bed` at the generated
  file when using `make_gene_bed = true`.
- **No `--narrow-cutoff` at 2.1.0**: the upstream `narrow_peak` parameter has
  no cutoff argument in this release (it only switches file names, MACS3
  broad args and the consensus merge columns) — the port matches that
  behaviour exactly.
- **`fragment_size` is accepted but unused**: the port is paired-end only,
  and upstream 2.1.0 applies `fragment_size` only when extending single-end
  reads (BEDTOOLS_GENOMECOV `-fs` and deepTools plotFingerprint
  `--extendReads`). No compute rule consumes it here; it defaults to 200
  (the upstream schema default) and is forwarded only to the MultiQC
  Workflow Summary.
- **BWA supplementary alignments**: `samtools view -F 0x0100` removes
  secondary alignments and keeps supplementary (`0x800`) records, matching
  the upstream nf-core/chipseq 2.1.0 BWA_MEM module; this is intentional
  upstream fidelity, covered by the stub execution tests rather than changed
  silently.

## Multi-library runs

Each sample can carry multiple sequencing libraries (the upstream
`_T<digits>` library rows). The port models them with `config.library_ids`
(default `Lb`) and per-library FASTQ inputs:

```text
raw/S1_REP1.Lb_R1.fastq.gz    raw/S1_REP1.Lb_R2.fastq.gz
raw/S1_REP1.Lb2_R1.fastq.gz   raw/S1_REP1.Lb2_R2.fastq.gz
```

```bash
oxo-flow run main.oxoflow --arg library_ids=Lb,Lb2
```

FastQC, TrimGalore, the aligner and the sort/index/QC chain run once per
`{pair_id}.{library}` from that library's own FASTQ, read groups carry
`ID`/`LB` = `{pair_id}.{library}` (distinct per library), and
`mergesamfiles` merges the library BAMs once per `pair_id`. The legacy
single-library names `raw/{pair_id}_R{1,2}.fastq.gz` remain accepted only
when `library_ids` has one entry; a multi-library run that lacks the
per-library pair fails closed instead of silently aligning one FASTQ pair
twice.

## Multi-antibody runs

Upstream groups the consensus chain (consensus peaks, annotation,
featureCounts quantification, DESeq2 QC) by the samplesheet's `antibody`
column. The port replicates that with the engine's metadata binding:

- `[workflow] metadata_file` — metadata table (TSV/CSV with a header row
  whose first column is the sample id and which contains an `antibody`
  column, or a JSON list of objects with `sample` and `antibody` keys;
  column position is not fixed). Rows match the `[[pairs]]`
  `pair_id`/`experiment`/`control` values (a row for an id present only in
  `pair_ids` is extra/META-011; keep `pair_ids` in sync with `[[pairs]]`
  separately), and samples without an antibody (controls) are excluded from
  the multi-antibody groups. The same table is required for every run,
  including `multi_antibody = false`. The shipped
  `test/fixtures/samples.tsv` carries two antibody replicate sets
  (S1* = H3K4me3, S2* = H3K27ac) with their controls (C1*/C2*). TSV is used
  by the fixtures and recommended; the engine binding and helpers also accept
  CSV and JSON metadata files (extension dispatch is case-sensitive; TSV/CSV
  ignore empty lines and lines starting with `#` and accept a UTF-8 BOM; JSON
  is a list of objects with `sample`/`antibody` keys, strict UTF-8 without
  BOM; helper JSON parsing is a conservative fail-closed subset of the
  engine loader, not a complete replacement: it rejects null values,
  duplicate keys, non-standard constants, lone UTF-16 surrogates, non-finite
  numbers, integers outside signed 64-bit range, nesting deeper than 64
  levels, and non-scalar or floating-point `antibody` values (arrays/objects
  including `[]`, and JSON floats including raw `-0`, which the engine
  treats as float `-0.0`; engine multi-antibody planning also rejects
  arrays/objects, while the engine accepts float antibodies and is
  canonical for their formatting). `antibody` scalars accept strings,
  booleans formatted lowercase `true`/`false`, and signed 64-bit integers
  formatted as decimal text. The engine is canonical and may accept some
  edge forms the helper conservatively rejects. A missing table or missing
  `antibody` column/key or JSON `sample` key fails planning; zero-row/empty
  tables define no antibody metadata row, so the engine rejects them at
  metadata-column validation and the helper rejects them fail-closed. **Missing/extra sample rows only warn**
  (META-009/META-011) and the engine may silently drop a missing replicate
  from multi-antibody grouping. Run `scripts/check_metadata_sync.py` as the
  fail-closed preflight for path sync and exact pair coverage; the IGV helper
  fails closed on malformed/unreadable tables (bad format,
  missing/duplicate/empty sample ids, missing antibody data), and the IGV
  scan fails on missing/unexpected consensus antibodies, but neither detects
  a missing replicate row within an existing antibody by itself.
  `check_metadata_sync.py` requires at least one non-empty antibody value
  when the effective `multi_antibody` toggle is true (workflow value, or a
  profile override under `profile_mode = "override"`; engine accepts an
  all-empty table with a warning-free plan but produces no consensus groups).
  `--profile NAME` mirrors the engine: only bare names from
  `<workflow_dir>/profiles/NAME.toml` (preferred) or `NAME.oxoflow` are
  accepted (path/cwd forms rejected). Profiles and workflow TOML are parsed
  with a conservative TOML 1.0 subset using Python's stdlib `tomllib` on
  Python >= 3.11, or the vendored CPython 3.12 `tomllib` package in
  `scripts/_tomllib` on older Python (no extra dependency; vendored files
  keep their MIT/PSF headers). It accepts a UTF-8 BOM and quoted/dotted keys
  and mirrors the engine's bool coercion for `multi_antibody`, but it is
  intentionally narrower than the engine's TOML grammar: it rejects invalid
  TOML, integers outside signed 64-bit range, non-finite floats (including
  `1e400`
  overflow and literal `inf`/`nan`), nesting deeper than 64 levels
  (catching `RecursionError`), and TOML 1.1/permissive forms the engine
  accepts (inline-table trailing commas/newlines, `\e`/`\x` escapes, optional
  seconds, leap seconds, year `0000`). The engine is the canonical TOML
  validator. `profile_mode = "fill"` keeps workflow-declared values and
  `override` applies profile values, falling back to workflow when the
  profile omits the key. Without `--profile`, the helper reads only the
  workflow file and does not apply profile overrides (use `--profile
  multi_antibody` before the profile plan; `metadata_antibodies.py` is the
  runtime empty-antibody check).
- `config.multi_antibody = true` — runs `macs3_consensus_multi`,
  `homer_annotate_consensus_multi`, `annotate_boolean_peaks_multi`,
  `subread_featurecounts_multi` and `deseq2_qc_multi` once per distinct
  antibody (each with its own BAMs and peaks), plus `igv_multi` /
  `multiqc_multi` collecting every antibody. With the default `false` the
  single-antibody `config.antibody` path runs and antibody values are not
  used for grouping, but the `metadata_file` table is still required and
  coverage-checked by `scripts/check_metadata_sync.py` for every run (see
  [Run on your own data](#run-on-your-own-data)).

The easiest way to use it is the shipped profile, which flips the toggle
and replaces the four-sample fixture lists with the full eight-sample set
(`profiles/multi_antibody.toml`; the merge mode comes from
`profile_mode = "override"` in `main.oxoflow` — see
[the oxo-flow profile docs](https://oxo-flow.readthedocs.io/en/latest/commands/run/#profiles)):

```bash
oxo-flow run main.oxoflow --profile multi_antibody
```

For your own data, keep `metadata_file`'s sample ids aligned with the
`[[pairs]]` `pair_id`/`experiment`/`control` values (and keep `pair_ids` in
sync with `[[pairs]]` separately), set `multi_antibody = true` (plus your
full `pair_ids` / `ip_ids` lists), and declare additional antibody pairs with
`when = "config.multi_antibody"` so they only fan out in multi mode. With
`multi_antibody = true` the multi rules still run once per antibody group
even if the table defines only one group; the single-antibody
`config.antibody` path is selected by `multi_antibody = false` (the metadata
table remains required).

Multi-antibody mode uses the oxo-flow `input_groups` grouping, the
`metadata_file` binding and pair-level `when` (introduced in oxo-flow 0.17;
this port is validated and CI-pinned on oxo-flow 0.38.1, the declared minimum
in `metadata.json`). Because `[workflow] metadata_file` drives the engine
binding while rule shells can only read `[config] metadata_file`, the path is
declared in both tables and the two values must match:

```toml
[workflow]
metadata_file = "test/fixtures/samples.tsv"

[config]
metadata_file = "test/fixtures/samples.tsv"
```

`profiles/multi_antibody.toml` sets `multi_antibody = true`, replaces
`pair_ids`/`ip_ids` with the full eight-sample fixture set and sets
`multiple_groups = true`; `profile_mode = "override"` in `[workflow]` is
required because the engine's default `fill` mode cannot replace keys the
workflow already declares. For your own cohort, edit both `metadata_file`
lines together (and keep the sample ids aligned with the `[[pairs]]`
`pair_id`/`experiment`/`control` values), update `pair_ids`/`ip_ids`, declare
additional antibody pairs with `when = "config.multi_antibody"`, and run the
sync check with the same profile before the plan:

```bash
python3 scripts/check_metadata_sync.py --profile multi_antibody
oxo-flow dry-run main.oxoflow --profile multi_antibody
oxo-flow run main.oxoflow --profile multi_antibody
```

Do **not** pass `metadata_file=...` as a `--arg` override: it changes only
`[config]` and causes drift with `[workflow]`; edit both tables (or the table
file). Drift fails closed: IGV rejects any current consensus output absent
from the configured metadata table or any expected antibody missing a
consensus bed, so stale/drifted antibodies cannot silently enter or disappear
from sessions. Update both paths together and remove stale
`consensus/{antibody}/` directories when changing metadata.

## Test

```bash
bash test/run.sh
# Local: OXO=/path/to/oxo-flow ./test/run.sh
```

Runs `validate`, `lint`, the dry-run plan matrix (default broad/single-antibody,
multi-library, narrow, multiple groups, multi-antibody profile, skip flags and
aligners) and deterministic stub-shell tests covering per-library read
provenance, strict/fail-closed validation, stale-output cleanup, failure
injection and rerun behavior. Branch-complete stub-shell tests execute the
narrow and multi-antibody consensus chains (`homer_annotate_consensus*`,
`annotate_boolean_peaks*`, `subread_featurecounts*`, `deseq2_qc*`),
`peaks::plot_homer_annotatepeaks_narrow`, and `reference::gtf2bed` (real Perl
on a deterministic GTF); they assert exact BED/table rows, featureCounts
counts and DESeq2 PCA/sample-distance tables, MultiQC header ids/anchors,
failing-`sort` and non-portable-`sed -i` guards, failure injection,
stale-output cleanup and mutation sensitivity. These are deterministic
stub-executed branch checks (tools replaced at the boundary), not live
cluster tool runs. The IGV layout tests resolve every XML resource
path relative to its published session file and require each referenced file
to exist for broad, narrow, report and multi-antibody sessions. Other checks
cover STAR `ext.args` and `--outSAMattrRGline` argv, the two-stage
`samtools view` filter with exclude/include blacklist modes, MACS3 `--format`
selection for Chromap, scratch publishing for sort/reference/consensus rules,
zero-peak/all-zero-peak handling, metadata TSV/CSV/JSON parsing and
config/workflow drift fail-closed behavior, and library-aware MultiQC config
generation.
Documentation/command-usage guards verify that `fai` is documented as required
on the default path as a hard input of the non-optional `tracks::khmer` and
`report::multiqc_workflow_summary` rules (also declared by the optional Picard
rules and `make_star_index`; stale STAR-only/Picard-hard-input prose is
rejected and covered by mutation checks), that a missing `fai` fails the
default dry-run, and that `min_trimmed_reads` is documented as a non-negative
integer,
`fragment_size` is documented as an unused no-op that only reaches the MultiQC
Workflow Summary, `skip_qc` is documented as the FastQC-only alias of
`skip_fastqc`, pinned tool-version divergences are documented against upstream
2.1.0, the quickstart metadata recipe runs with a clean minimal cohort, and
module comments contain no internal runtime history. The metadata sync tests
also cover sample-row coverage, TSV/CSV delimiter agreement with
`metadata_antibodies.py`, invalid-UTF-8 errors, single-quoted, quoted,
dotted, and BOM TOML handling, conservative TOML 1.0 preflight limits
(signed 64-bit integer/float range, nesting/recursion limits, and documented
rejection of engine-accepted TOML 1.1/permissive forms), the vendored
fallback, JSON list/sample-key shapes, strict JSON
BOM/null/duplicate-key/lone-surrogate/nesting/number limits, JSON `antibody`
scalar formatting (lowercase booleans, decimal integers) with conservative
rejection of floats/arrays/objects, profile resolution/fill/override engine
probes,
empty/missing `[[pairs]]` experiment behavior, drift fail-closed behavior,
and Markdown table structure in this README.
`test/test_deseq2_r.py` executes `scripts/deseq2_qc.r` with real `Rscript`
against in-repo R package stubs to exercise VST success, the low-variance
fallback and degenerate-distance heatmap breaks. The Python tests use only
the standard library and the vendored `scripts/_tomllib` package (no
third-party dependencies) and are AST-checked for Python 3.8 grammar.

`test/test_audit_fixes.py` adds the 2027-01-01 audit branch suite: the
10000/9999 `min_trimmed_reads` boundary (using real TrimGalore 0.6.7 R1/R2
report wording, with an R1-only mutation check) and fail-closed rejection of
decimal/negative/non-numeric thresholds, multi-library drop/cleanup,
`peak_input_gate` truth table, FRiP formatting/zero-peak/missing-peak paths,
MACS3 `macs_fdr`/`macs_pvalue` truthiness and invalid values, `deseq2_vst`
true/false/invalid across all four DESeq2 shells, Picard/deepTools output
layout, `khmer` `read_length` validation in both branches, preseq `-defects`
retry, alphabetical consensus/featureCounts ordering, and BWA unsorted output
plus `samtools sort --reference`; each has a mutation self-test. It also runs
the real `oxo-flow` DAG (`--skip-env-setup` with deterministic tool stubs)
through the default tree, a single zero-peak IP rerun and a control-drop rerun
on the same workspace (asserting stale-output cleanup, FRiP=0,
featureCounts/IGV membership and output layout), plus a multi-library
trim-drop merge. Branch-complete aligner-gate tests run explicit
`align::bwa_mem_*`, `align::star_*`, `align::bowtie2_*` and
`align::chromap_*` targets on the real engine: retained libraries emit their
BAM/log and record the aligner invocation in the stub argv log, dropped
libraries produce no BAM/log/tool invocation, and mutating the active
retained-read `when` gate makes the dropped workspace fail. Aggregate-gate
shell truth-table tests cover broad, narrow and per-antibody multi gates
(eligibility/status checks, stale consensus/plot cleanup with IGV/genome
preservation, fail-closed invalid or missing peak input, `skip_trimming`, and
eligibility/cleanup mutations). Real-engine all-zero tests cover default/
broad, narrow, multi-antibody and narrow+multi-antibody runs (including
partial all-zero per antibody): markers write 0, stale consensus/plot
outputs are cleaned (same-workspace reruns for broad/multi, shell truth
tables for narrow), consensus plots are skipped, IGV still runs and
publishes a valid bigWig-only (or genome-only when all pairs are dropped)
`igv_session.xml` plus `results/genome/genome.fa` (upstream empty
peak/consensus channel), and MultiQC/BAM/FRiP consumers succeed; mutating a
frontend marker gate makes the all-zero run fail. Real-engine
all-libraries-dropped (`min_trimmed_reads`) runs cover broad, narrow,
multi-antibody and narrow+multi-antibody modes: every pair is dropped,
no bigWigs are produced, the genome-only session XML is valid and
`results/genome/genome.fa` bytes are preserved; restoring the old
non-empty IGV file-list guard makes the all-dropped run fail. A real-engine
`skip_trimming=true` normal-run followed by an all-zero `--rerun` asserts
stale per-sample `annotatePeaks`/`peak_count_mqc`/`FRiP_mqc` outputs are
cleaned by `ip_cleanup`, with shell mutation checks for the skip branch and
empty-peak cleanup. It also guards the corrected audit documentation/CI
claims and verifies `metadata.json` `scope` covers all 93 rule names.

The suite needs `oxo-flow`, `bash`, `python3` (>= 3.8; the checker uses
stdlib `tomllib` on >= 3.11 and the vendored `scripts/_tomllib` fallback on
older versions), `perl`, and `Rscript`/`R CMD INSTALL`
(CI installs `r-base-core`); it runs in temporary directories and does not
delete pre-existing `results/`. CI pins oxo-flow v0.38.1 with SHA-256
verification.

## Source

Ported from **[nf-core/chipseq](https://github.com/nf-core/chipseq)** at tag
`2.1.0` (commit `76e2382b6d443db4dc2396e6831d1243256d80b0`), licensed MIT.
Created 2026-08-15; this workflow may lag behind upstream releases. See
[NOTICE.md](NOTICE.md) for attribution details and the upstream license note.

## License

This workflow is licensed under the Apache License, Version 2.0 — see
[LICENSE](LICENSE). The port is derived from nf-core/chipseq (MIT); the
upstream license text is preserved verbatim in
[LICENSE.upstream](LICENSE.upstream).
