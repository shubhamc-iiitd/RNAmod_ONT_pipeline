# What goes in and what comes out

This page walks through every stage of the pipeline with real examples from the
toy dataset (`./test/make_toy_data.sh`). No programming needed: each section
says what the step does, shows an input, and shows what the output looks like.

If you only read one thing: **the samplesheet is the only file you normally
have to edit.**

---

## The file types, in plain words

| File | What it is |
|---|---|
| **FASTA** (`.fa`) | The reference sequences (transcripts or genome), one letter per base. |
| **GTF** (`.gtf`) | Where genes and exons sit on those sequences. |
| **POD5** (`.pod5`) | The raw signal that comes off the sequencer. A folder full of them. |
| **BAM** (`.bam`) | Reads, either as raw basecalls or mapped to the reference. A "modBAM" is a BAM that also carries modification information. |
| **bedMethyl** | A table of modification calls, one row per position. Produced by modkit. |
| **TSV / CSV** | Plain tables: CSV separates columns with commas, TSV with tabs. Both open in Excel. |

---

## The samplesheet (the main input)

`assets/samplesheet.csv` has one row per sample. The simplest layout:

```csv
sample,data,aligned
control,resources/reads/control.bam,false
treated,resources/reads/treated.bam,false
```

| Column | What to put there |
|---|---|
| `sample` | A short, unique name. It becomes the file names in `results/`. |
| `data` | The path to a **BAM file** or a **POD5 folder**. The pipeline recognises which one it is. |
| `aligned` | `true` only if the BAM is already mapped to the same reference. Otherwise `false` or empty. |

If a sample has both kinds of input you can name them explicitly instead:

```csv
sample,bam,pod5,aligned
control,resources/reads/control.bam,,false
raw,,resources/pod5/raw_run,false
```

Tips that save time:

* Open the CSV in Excel, but save it as **CSV (comma delimited)** - some
  regions use semicolons by default, which will not work.
* Paths are relative to the folder you run the pipeline from.
* Keep sample names unique - two rows with the same name overwrite each other.
* Empty cells are fine; leave a column out entirely if you do not need it.

### Why a CSV, and is there a better way?

For this audience, CSV is actually the best fit: it opens in Excel, one row is
one sample, and it is the convention used by most Nextflow pipelines (nf-core).
The alternatives have trade-offs:

| Option | Pro | Con |
|---|---|---|
| **CSV samplesheet** (used here) | Editable in Excel, explicit, standard | Easy to break with a stray comma or empty cell |
| YAML / JSON config | Precise, nests extra options | Not friendly to non-programmers |
| Automatic folder scan | Zero editing: copy BAMs into a folder | Sample names become file names, no place for per-sample flags such as `aligned`, easy to include the wrong file |

The pipeline now meets the CSV halfway: a single `data` column (no more empty
cells to reason about), automatic BAM-vs-POD5 detection, and friendly error
messages if a row is incomplete. If you outgrow it, folder auto-discovery is the
natural next step.

---

## 1. BASECALL - POD5 to BAM

**Only runs for samples with POD5 input.** Dorado turns the raw signal into
reads, and with `--modified-bases` it also records where modifications were
seen.

Input - a folder of POD5 files:

```
resources/pod5/control/
├── PAW12345_pass_barcode01_abc123.pod5
├── PAW12345_pass_barcode01_def456.pod5
└── ...
```

Output - `results/basecall/control.bam`, one record per read:

```
control_tx1_0_0   0   tx1   1   60   400M   MM:Z:A+a,40;   ML:B:C,226
```

The last two fields are the modification tags:

* `MM:Z:A+a,40;` - "in this read, the 41st A (counted from 0) is modified"
* `ML:B:C,226` - "with probability 226/255 ≈ 0.89"

You can skip this stage entirely by starting from a BAM.

---

## 2. ALIGN - BAM to sorted BAM

Maps each read to the reference. Dorado's aligner is used because it keeps the
`MM`/`ML` tags intact - a normal aligner would throw the modification
information away.

Input: the BAM from stage 1 (or your own BAM).

Output - `results/aligned/control.sorted.bam`. Viewed as text:

```
treated_tx1_0_0   0   tx1   1   60   400M   MM:Z:A+a,40;   ML:B:C,226
```

The fields are read name, flag, reference name, start position, mapping
quality, alignment shape (`400M` = 400 matching bases), then the tags.

A quick quality check is written to `results/qc/control.flagstat`:

```
198 + 0 in total (QC-passed reads + QC-failed reads)
198 + 0 primary
198 + 0 mapped (100.00% : N/A)
```

If `aligned: true` in the samplesheet, this stage only sorts and indexes the
BAM you gave it.

---

## 3. MODKIT_PILEUP - BAM to bedMethyl

modkit reads the modification tags and writes one row per position, e.g.
`results/modkit/treated.bedmethyl`:

```
tx1   151   152   a   14   +   151   152   255,0,0   14   85.71   12   2   0   0   0   0   0
tx1   600   601   a   32   +   600   601   255,0,0   32   68.75   22   10  0   0   0   0   0
```

The first rows mean: on `tx1` at position 151, 14 reads covered this A, and
12 of them (85.71%) carried the modification `a` (m6A).

The important columns (modkit writes 18; the rest are display fields):

| # | Column | Meaning |
|---|---|---|
| 1 | `chrom` | Sequence the position is on (`tx1` here) |
| 2 | `start` | Position, counted from 0 |
| 4 | `mod` | Modification code (`a` = m6A) |
| 6 | `strand` | `+` or `-` |
| 10 | `N_valid_cov` | Reads covering this position |
| 11 | `percent_modified` | Share of them that were modified (0-100) |
| 12 | `N_mod` | Modified reads |

Note that every A is listed, not only modified ones - a row with `0.00` is a
position that was seen but never modified. That is what makes the differential
step statistically honest.

---

## 4. ANNOTATE - bedMethyl + GTF to gene tables

Links each position to a gene using the GTF, e.g.:

```
tx1   test   exon   1   1200   .   +   .   gene_id "gene1"; transcript_id "tx1";
```

Two outputs per sample:

`results/annotation/treated.sites.tsv` - one row per position:

```
chrom  start  end  mod  strand  coverage  fraction  n_mod  gene_ids  gene_names
tx1    0      1    a    +       2         0.0000    0      gene1     Gene1
```

Here `fraction` is 0-1 (unlike modkit's 0-100), so `0.8571` = 85.71%.

`results/annotation/treated.genes.tsv` - one row per gene:

```
gene_id  gene_name  chrom  start  end   strand  n_sites  n_called_sites  n_sites_covered  n_mod_sites  total_coverage  total_mod  weighted_fraction  mean_fraction
gene2    Gene2      tx2    0      1200  +       276      3               255              2            5956            41         0.0069             0.0072
```

| Column | Meaning |
|---|---|
| `n_sites` | A positions seen in this gene |
| `n_called_sites` | Positions with at least one modification call |
| `n_sites_covered` | Positions with enough coverage (`min_coverage`) |
| `n_mod_sites` | Positions called modified in at least half of reads |
| `weighted_fraction` | Total modified reads / total reads across the gene |
| `mean_fraction` | Average per-position fraction |

---

## 5. DIFF_MODS - two samples, one comparison

Compares the same positions in a case and a control sample. Output:
`results/differential/treated_vs_control.tsv`:

```
# case=treated control=control min_coverage=5 min_mod_count=3 min_delta=0.1 fdr=0.05
chrom  pos  mod  strand  case_cov  case_mod  case_frac  control_cov  control_mod  control_frac  delta   z      p_value  q_value  significant
tx3    151  a    +       14        13        0.9286     14           0            0.0000        0.9286  4.926  8.39e-07 5.87e-06 1
tx1    151  a    +       14        12        0.8571     14           0            0.0000        0.8571  4.583  4.59e-06 1.61e-05 1
```

| Column | Meaning |
|---|---|
| `case_frac`, `control_frac` | Share of reads modified in each sample (0-1) |
| `delta` | `case_frac - control_frac` |
| `p_value` | Chance of seeing a difference this large if there were none |
| `q_value` | `p_value` corrected for testing many positions (FDR) |
| `significant` | `1` when `q_value <= fdr` **and** `abs(delta) >= min_delta` |

A row is only tested if both samples have at least `min_coverage` reads and
together at least `min_mod_count` modification calls - this avoids testing
thousands of unmodified positions.

---

## 6. BAM_STATS - quality control

Writes `results/qc/<sample>.flagstat` and `.stats` with read counts, mapping
rate, and the usual samtools metrics. Both files are plain text and can be
opened in any editor.

---

## 7. REPORT - everything into one document

Collects all tables and draws figures into `results/report/`:

```
results/report/
├── summary_report.md
└── figures/
    ├── coverage_distribution.png
    ├── fraction_modified.png
    └── volcano_treated_vs_control.png
```

`summary_report.md` starts like this:

```markdown
## 1. Samples

| Sample | Sites | Median coverage | Modification calls | Mean fraction | Modifications |
|---|---|---|---|---|---|
| control | 889 | 24 | 80 | 0.0029 | a: 80 |
| treated | 889 | 24 | 115 | 0.0059 | a: 115 |
```

Open the Markdown in any editor (or on GitHub) and the PNG figures render next
to it.

---

## The whole results folder

```
results/
├── basecall/       BAMs straight from the sequencer signal (POD5 input only)
├── aligned/        sorted BAMs used for calling
├── modkit/         bedMethyl calls, one per sample
├── annotation/     gene-level tables, one pair per sample
├── differential/   one table per comparison
├── qc/             samtools flagstat/stats
├── report/         summary_report.md + figures
└── pipeline_info/  Nextflow's own execution report
```

---

## Common mistakes (and what the pipeline says)

| Mistake | What happens / how to fix |
|---|---|
| Path typo in the samplesheet | Nextflow stops when the file is missing: fix the path (relative to where you run). |
| Empty `data` cell | `Sample 'x': no reads given. Put a BAM file or POD5 directory in the 'data' column...` |
| `data` points to a FASTQ | `the 'data' column must point to a BAM file or a POD5 directory` |
| BAM has no modification tags | The run finishes but bedMethyl has no modified positions. Basecall with a modified-base model. |
| Forgot `aligned: true` for an aligned BAM | Dorado tries to align an already aligned BAM; set it to `true` to just sort. |
| Same sample name twice | The second sample overwrites the first in `results/` - rename one. |
| Reference FASTA and GTF from different sources | Positions will map to the wrong gene names; use a matching pair. |
