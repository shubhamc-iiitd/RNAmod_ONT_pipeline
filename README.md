# RNAmod-ONT

Nextflow pipeline for calling RNA modifications from Oxford Nanopore direct-RNA
sequencing, with per-gene annotation, differential modification between
conditions and a Markdown report.

```
POD5 ──> BASECALL (Dorado) ──> ALIGN (Dorado aligner) ──> MODKIT_PILEUP ──┬──> ANNOTATE (GTF)
modBAM ──────────────────────┘                                          ├──> DIFF_MODS (case vs control)
                                                                       └──> REPORT (+ BAM_STATS QC)
```

The pipeline is written in Nextflow DSL2 and is deliberately small: every
process lives in `modules/local/`, the analysis helpers are plain Python in
`bin/`, and the whole workflow is in one readable `main.nf`.

---

## Contents

- [Quick start](#quick-start)
- [What goes in and what comes out](docs/inputs-outputs.md) - examples for every stage, written for non-computational readers
- [Inputs](#inputs)
- [Parameters](#parameters)
- [Outputs](#outputs)
- [Testing with toy data](#testing-with-toy-data)
- [How it works](#how-it-works)
- [Adapting to other modification types](#adapting-to-other-modification-types)
- [Troubleshooting](#troubleshooting)
- [License](#license)

---

## Quick start

### 1. Environment

All pipeline tools live in a dedicated conda environment:

```bash
conda create -n rnamod-ont -c conda-forge -c bioconda \
    python=3.12 nextflow samtools minimap2 ont-modkit matplotlib
conda activate rnamod-ont
```

or, equivalently, from the spec in this repo:

```bash
conda env create -f envs/pipeline.yaml
conda activate rnamod-ont
```

**Dorado** (basecalling and alignment) is distributed by ONT rather than
bioconda; download a release from
<https://github.com/nanoporetech/dorado/releases> and put `dorado` on your
`PATH`. A GPU makes basecalling much faster, but it is not required.

### 2. Reference and reads

```bash
# a reference FASTA/GTF pair (transcriptome recommended for direct RNA)
mkdir -p resources/ref && cp your_ref.fa your_ref.gtf resources/ref/

# basecalled modBAMs or POD5 directories
mkdir -p resources/reads
```

### 3. Configure and run

```bash
# edit paths and options
$EDITOR nextflow.config     # params block, or override on the command line

./run.sh -resume             # == nextflow run main.nf -resume
```

Command-line overrides work for any parameter, for example:

```bash
nextflow run main.nf -profile conda \
    --samplesheet assets/samplesheet.csv \
    --fasta resources/ref/transcriptome.fa \
    --gtf resources/ref/transcriptome.gtf \
    --outdir results/run1
```

Use `-resume` after fixing something: Nextflow reuses all tasks whose inputs
and script did not change.

---

## Inputs

### Samplesheet (`assets/samplesheet.csv`)

```csv
sample,data,aligned
control,resources/reads/control.bam,false
treated,resources/reads/treated.bam,false
```

| Column    | Meaning                                                                 |
|-----------|-------------------------------------------------------------------------|
| `sample`  | Unique sample name, used for output file names.                          |
| `data`    | Path to a BAM file or a POD5 directory - detected automatically.          |
| `aligned` | `true` when the BAM is already sorted against the reference: only re-sorts.|

If a sample has both sources, name them explicitly instead of `data`:

```csv
sample,bam,pod5,aligned
control,resources/reads/control.bam,,false
raw,,resources/pod5/raw_run,false
```

Rows with `pod5` go through `BASECALL`; rows with `bam` skip it. Both routes
merge back into one channel of BAMs for alignment. Missing or invalid rows stop
the run with a message naming the sample.

For a visual walkthrough of every file at every stage, see
[docs/inputs-outputs.md](docs/inputs-outputs.md).

### Reference

`fasta` and `gtf` must use the same coordinate system. For direct-RNA data a
transcriptome is the least surprising choice: one coordinate space, no
introns, and a one-to-one mapping between reads and transcripts. Genome
references work too; the annotation step simply uses exon intervals.

### Comparisons (`assets/comparisons.csv`)

```csv
name,case,control
treated_vs_control,treated,control
```

One row per differential comparison. `case` and `control` must be sample names
from the samplesheet. Remove the file (or set `--comparisons ''`) to skip the
differential step; the report still runs.

---

## Parameters

All defaults live in the `params` block of `nextflow.config`.

| Parameter            | Default                         | Description                                                     |
|----------------------|---------------------------------|-----------------------------------------------------------------|
| `outdir`             | `results`                       | Directory for published outputs.                                |
| `samplesheet`        | `assets/samplesheet.csv`        | Sample table (see above).                                       |
| `fasta`              | `assets/ref/transcriptome.fa`    | Reference FASTA.                                               |
| `gtf`                | `assets/ref/transcriptome.gtf`   | Matching annotation.                                           |
| `comparisons`        | `assets/comparisons.csv`        | Differential comparisons; empty string skips them.             |
| `dorado_model`       | `rna004_130bps_sup@v6.0.0`       | Basecalling model. `dorado basecaller --list-models` lists yours.|
| `modified_bases`     | `m6A_DRACH`                     | Modified-base model(s), space separated. Empty = none.          |
| `basecall_extra`     | `''`                            | Extra `dorado basecaller` arguments.                            |
| `align_extra`        | `''`                            | Extra `dorado aligner` arguments.                               |
| `modkit_opts`        | `''`                            | Extra `modkit pileup` arguments (e.g. `--modified-bases m6A`).   |
| `min_coverage`       | `5`                             | Coverage needed for a site to count in gene summaries.          |
| `diff_min_coverage`  | `10`                            | Per-sample coverage needed for a position to be tested.         |
| `diff_min_mod`       | `5`                             | Combined modification calls needed before testing a position.   |
| `diff_min_delta`     | `0.1`                           | Minimum absolute fraction difference for a significant call.    |
| `fdr`                | `0.05`                          | Benjamini-Hochberg q-value cut-off.                              |
| `top_n`              | `20`                            | Rows per table in the report.                                   |

Resources are controlled with labels (`process_low`, `process_medium`,
`process_high`) in `nextflow.config`, or with a custom config file:

```bash
nextflow run main.nf -c custom.config
```

---

## Outputs

```
results/
├── basecall/          # only when POD5 input is used
├── aligned/           # coordinate-sorted modBAMs
├── modkit/            # <sample>.bedmethyl (per-position modification calls)
├── annotation/        # <sample>.sites.tsv and <sample>.genes.tsv
├── differential/      # <comparison>.tsv (all tested positions + q-values)
├── qc/                # samtools flagstat/stats
├── report/
│   ├── summary_report.md
│   └── figures/       # coverage, fraction and volcano plots
└── pipeline_info/     # Nextflow execution report, timeline, trace
```

The bedMethyl columns follow the modkit format; the analysis scripts use
`chrom`, `start`, `mod`, `strand`, `N_valid_cov`, `percent_modified` and
`N_mod` (the percent column is divided by 100 internally).

---

## Testing with toy data

`test/make_toy_data.py` builds a small synthetic direct-RNA dataset with
**known ground truth** (three planted m6A sites per transcript: differential,
shared and weak). It is a few hundred kilobytes and needs no download.

```bash
conda activate rnamod-ont
./test/make_toy_data.sh                  # writes assets/test/ and toy BAMs
nextflow run main.nf -profile test       # full downstream run
```

After the run, `results/differential/treated_vs_control.tsv` should flag
exactly the three differential sites (`tx1:151`, `tx2:151`, `tx3:151`, with
deltas around 0.8-0.9), while the shared and weak sites are not significant.
Compare with `assets/test/expected_sites.tsv`.

To check only the workflow wiring, without any external tools:

```bash
nextflow run main.nf -profile test -stub-run
```

Every process has a `stub` block, so this exercises channels, joins and file
plumbing in seconds. CI runs exactly this.

> Real ONT modBAMs can be used instead: point `--samplesheet` at them and set
> `aligned: true` if the BAM is already aligned. Large public direct-RNA
> datasets are available from e.g. the SG-NEx project and ONT open data.

---

## How it works

1. **BASECALL** (optional) - Dorado turns POD5 signal into a BAM. With
   `--modified-bases` it also writes `MM`/`ML` tags (modified base positions and
   per-call probabilities).
2. **ALIGN** - Dorado aligner maps reads and preserves those tags (a plain
   `minimap2` + `samtools` round trip can lose them). Already aligned BAMs are
   only sorted and indexed.
3. **MODKIT_PILEUP** - modkit reads the `MM`/`ML` tags and writes one row per
   position with coverage, number of modified reads and percent modified.
4. **ANNOTATE** - Python maps each position to gene(s) via exon overlap in the
   GTF and aggregates coverage/calls per gene.
5. **DIFF_MODS** - per position, a two-proportion z-test compares the case and
   control modification fractions; Benjamini-Hochberg controls the FDR.
6. **REPORT** - collects all bedMethyl, gene and differential tables into one
   Markdown report with figures.

---

## Adapting to other modification types

Dorado's RNA004 models can call several RNA modifications. The names below
come from the official [Dorado models list](https://software-docs.nanoporetech.com/dorado/latest/models/list)
and [modifications page](https://software-docs.nanoporetech.com/dorado/latest/basecaller/mods) -
ONT adds models often, so check those pages (or `dorado download --list`).

| Modification | SAM code | Dorado model name | In RNA004 v6 |
|---|---|---|---|
| m6A | `A+a` | `m6A_DRACH` (or `m6A` all-context) | sup + hac |
| m5C | `C+m` | `m5C` | sup + hac |
| pseudouridine (Psi) | `T+17802` | `pseU` | sup + hac |
| inosine | `A+17596` | `inosine_m6A` | sup + hac |
| 2'-O-methyl-C | `C+19228` | `m5C_2OmeC` | sup |
| 2'-O-methyl-A | `A+69426` | `inosine_m6A_2OmeA` | sup |
| 2'-O-methyl-U | `T+19227` | `pseU_2OmeU` | sup |
| 2'-O-methyl-G | `G+19229` | `2OmeG` | sup |

Set `modified_bases` in the config to one or more model names, space
separated, for example `'m5C pseU'`. Only one modification model per canonical
base can be active at once.

Downstream, `modkit_opts` is optional: leave it empty to report every
modification present in the BAM, or restrict it with `--modified-bases`, e.g.
`--modified-bases m6A` (modkit uses long names such as `m6A` and `5mC`; for
codes it does not know, use `<base>:<code>` or drop the filter).

Notes:

* `modkit pileup` 0.6 rejects single-base motifs such as `--motif A 0`; use
  `--modified-bases` for those. Multi-base motifs still work
  (`--motif DRACH 2`, if your modkit build understands IUPAC codes).
* For real data keep modkit's automatic filtering (the default). The toy
  profile disables it because the synthetic ML scores are bimodal.
* The differential filter (`diff_min_mod`) exists because otherwise every
  canonical A position is tested, which dilutes the FDR correction.

---

## Troubleshooting

| Symptom | Likely cause / fix |
|---|---|
| `Samplesheet not found` | Paths are relative to where you launch Nextflow; run from the repo root or pass absolute paths. |
| `unable to open SAM/BAM/CRAM index` | The BAM was not indexed; the modkit process indexes its staged copy, but make sure `samplesheet` BAMs are readable and sorted. |
| No modification calls | BAM has no `MM`/`ML` tags (basecalled without a modified-base model), or `--modified-bases` names a code that is not in the BAM. Check with `samtools view -h file.bam \| grep -m1 'MM:Z:'`. |
| All fractions 0 | The ML scores are below modkit's estimated threshold; inspect with `--no-filtering` or set `--filter-threshold`. |
| Dorado cannot find a GPU | Add `--device cpu` via `basecall_extra`, or let it fall back automatically. |
| `nextflow: command not found` | `conda activate rnamod-ont` (see Quick start). |
| Java version error | Nextflow needs a recent JDK; the conda package brings a compatible one. |

---

## License

This project is distributed under the GNU General Public License v3.0.
See [LICENSE](LICENSE) for the full text.
