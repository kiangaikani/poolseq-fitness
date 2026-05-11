# Bar-seq Pipeline

A Python pipeline for processing and analyzing **Barcode Sequencing (Bar-seq)** data from the budding yeast (*Saccharomyces cerevisiae*) deletion collection [(Giaever et al. 2002)](https://doi.org/10.1038/nature00935). Starting from raw Illumina FASTQ files, this pipeline produces a clean, gene-level **relative fitness score** matrix and a full set of QC plots ready for downstream analysis.

---

## Table of Contents

1. [What is Bar-seq?](#what-is-bar-seq)
2. [How this pipeline works](#how-this-pipeline-works)
3. [Project structure](#project-structure)
4. [Dependencies](#dependencies)
5. [Installation](#installation)
6. [Step 1 — Alignment and counting (`barseq.py`)](#step-1--alignment-and-counting-barseqpy)
7. [Step 2 — Downstream analysis (`analyze_counts.py`)](#step-2--downstream-analysis-analyze_countspy)
8. [Output files](#output-files)
9. [QC plots explained](#qc-plots-explained)
10. [The best tag strategy](#the-best-tag-strategy)
11. [The presence filter](#the-presence-filter)
12. [The low_quality flag](#the-low_quality-flag)
13. [References](#references)

---

## What is Bar-seq?

Bar-seq (Barcode Sequencing) is a high-throughput method for measuring the **fitness of thousands of yeast strains simultaneously** using next-generation sequencing.

Each strain in the yeast deletion collection carries a unique pair of 20-nucleotide DNA barcodes inserted at the site of gene deletion:

- **Uptag** — a barcode in the upstream (5′) region of the deletion cassette
- **Downtag** — a barcode in the downstream (3′) region

When a pool of deletion strains is grown under a given condition (e.g. in the presence of a drug), strains that are sensitive to that condition will decrease in abundance, while resistant strains will increase. By sequencing the barcode pool before and after the treatment and counting how many reads map to each barcode, we can infer the **relative fitness effect** of every gene deletion under that condition — all in a single experiment.

### Key design features

- Each gene has **two independent barcodes** (uptag and downtag), providing built-in redundancy
- Reads are aligned to a **synthetic reference genome** where each "chromosome" is one barcode sequence — this makes alignment fast and unambiguous
- Only **Read 1 (R1)** of paired-end sequencing is used, because the barcode is always captured in the first read

---

## How this pipeline works

The pipeline is split into two scripts that run sequentially:

```
Raw FASTQ.gz files
       │
       ▼
  [ barseq.py ]
       │  ├─ Find R1 FASTQ.gz files (recursive search)
       │  ├─ Decompress in parallel
       │  ├─ Align to barcode reference genome (BWA)
       │  ├─ Filter by mapping quality (samtools, Q≥30)
       │  ├─ Count reads per barcode region (bedtools coverage)
       │  └─ Merge all samples into one count matrix + QC plots
       │
       ▼
  counts.csv  (all barcodes × all samples, raw counts)
       │
       ▼
  [ analyze_counts.py ]
       │  ├─ Remove negative-control loci (ctrl_ barcodes)
       │  ├─ Aggregate multiple loci per gene
       │  ├─ Plot uptag vs downtag correlation (per sample + combined)
       │  ├─ Select best tag per gene (lowest rCV across controls)
       │  ├─ Filter absent strains (presence threshold)
       │  ├─ Quantile normalize counts (Smith et al. 2009)
       │  ├─ Compute relative fitness score per gene
       │  │    log2( (mean_treatment_norm + 10) / (mean_control_norm + 10) )
       │  └─ Save final fitness table + QC plots
       │
       ▼
  fitness_scores.csv      (one gene per row: ORF, Gene, Description, relative_fitness, ...)
  fitness_scores.xlsx     (same table, Gene column text-locked — use this in Excel)
  normalized_counts.csv   (quantile-normalized counts per sample)
```

---

## Project structure

```
barseq-py/
├── barseq.py                  # Step 1: FASTQ → raw count matrix
├── analyze_counts.py          # Step 2: raw counts → relative fitness scores
├── run_barseq_sockeye.sh      # SLURM job script for UBC Sockeye HPC
├── requirements.txt           # Python dependencies
├── genome_files/              # BWA-indexed barcode reference genome
│   ├── tag4_brief9_uix_dix_genome_r1.fa       # Reference FASTA
│   ├── tag4_brief9_uix_dix_genome_r1.fa.bwt   # BWA index files
│   ├── tag4_brief9_uix_dix_genome_r1.fa.pac
│   ├── tag4_brief9_uix_dix_genome_r1.fa.sa
│   ├── tag4_brief9_uix_dix_genome_r1.fa.amb
│   ├── tag4_brief9_uix_dix_genome_r1.fa.ann
│   ├── tag4_brief9_uix_dix_genome_r1.fa.fai
│   └── tag4_brief9_uix_dix_genome_r1.bed      # BED file of barcode positions
├── basic_files/
│   ├── gene_annotation.csv                     # ORF → gene name + description (from SGD/gProfiler)
│   ├── tags_conversion_vec.rds                 # R object: maps tag IDs to gene names
│   └── tag4_probe_info2_brief9.rds
└── test_data/
    └── test_counts.csv                         # Example count matrix for testing analyze_counts.py
```

### Input data format

The pipeline expects paired-end Illumina FASTQ files organized per sample, typically output from `bcl2fastq`. Only Read 1 files are used (the barcode is always in R1).

Supported filename patterns (searched recursively):
- `*_1.fq.gz` — e.g. `a1_CKDL..._L1_1.fq.gz`
- `*_R1*.fastq.gz`
- `*_R1*.fq.gz`

The sample name is extracted from the first `_`-delimited field of the filename (e.g. `a1`).

---

## Dependencies

### External tools (bioinformatics)

| Tool | Version tested | Purpose |
|------|---------------|---------|
| [BWA](https://github.com/lh3/bwa) | ≥ 0.7.17 | Align reads to barcode reference |
| [samtools](http://www.htslib.org/) | ≥ 1.9 | SAM/BAM processing and quality filtering |
| [bedtools](https://bedtools.readthedocs.io/) | ≥ 2.29 | Count reads per barcode region |
| R | ≥ 4.0 | Read `.rds` tag conversion file (optional) |

### Python packages

```
pandas >= 1.5
matplotlib >= 3.6
seaborn >= 0.12
openpyxl >= 3.0
numpy >= 1.23
```

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/<your-username>/barseq-py.git
cd barseq-py
```

### 2. Install Python dependencies

```bash
pip install -r requirements.txt
```

### 3. Install external tools

On macOS (using [Homebrew](https://brew.sh/)):

```bash
brew install bwa samtools bedtools
```

On Linux (using conda):

```bash
conda install -c bioconda bwa samtools bedtools
```

On a computing cluster, load the appropriate modules before running:

```bash
module load bwa samtools bedtools
```

---

## Step 1 — Alignment and counting (`barseq.py`)

### Usage

```bash
python3 barseq.py --input /path/to/fastq_dir --output /path/to/output
```

### All options

```
-i, --input       Directory containing FASTQ.gz files (required)
-o, --output      Output directory (default: ./output)
-g, --genome      Path to BWA-indexed reference FASTA
                  (default: ./genome_files/tag4_brief9_uix_dix_genome_r1.fa)
-b, --bed         Path to BED file (default: ./genome_files/...bed)
-t, --tags        Path to tags_conversion_vec.rds (optional)
-q, --quality     BWA mapping quality cutoff (default: 30)
-n, --threads     Number of parallel threads (default: 4)
```

### Example

```bash
python3 barseq.py \
  --input  /data/my_barseq_run/01.RawData \
  --output /data/my_barseq_run/results \
  --quality 30 \
  --threads 8
```

### What it does, step by step

**1. Find R1 FASTQ files**
Recursively scans the input directory for R1 files. R2 files are intentionally ignored — in Bar-seq the barcode is always in Read 1.

**2. Decompress in parallel**
Each `.fq.gz` file is decompressed using Python's built-in `gzip` module, with all samples processed in parallel. Incomplete or corrupt files (e.g. a download still in progress) are automatically skipped with a warning.

**3. Align with BWA + filter by quality + count reads**
For each sample, in parallel:
- `bwa mem` aligns reads to the synthetic barcode reference genome
- `samtools sort` sorts the alignments
- `samtools view -q 30` removes low-confidence alignments (mapping quality < 30)
- `bedtools coverage` counts how many reads map to each barcode region

The mapping quality cutoff of Q30 means only reads that map unambiguously (probability of wrong mapping < 0.1%) are retained. This is the standard threshold used in Bar-seq literature.

**4. Build count matrix**
All per-sample count files are merged into a single table:
- Rows = individual barcodes (13,487 in the YKO collection)
- Columns = samples
- Values = integer read counts

Two metadata columns are added:
- `gene` — clean gene name extracted from the barcode ID (e.g. `YDL227C`)
- `tag_type` — whether the barcode is an `uptag` or `downtag`

**5. Save outputs and generate QC plots**
Saves `counts.csv` and three QC plots (see [QC plots explained](#qc-plots-explained)).

---

## Step 2 — Downstream analysis (`analyze_counts.py`)

### Usage

```bash
python3 analyze_counts.py \
  --counts     output/counts.csv \
  --controls   a1 a2 \
  --treatments b1 b2 \
  --output     output/
```

### All options

```
--counts        Path to counts.csv from barseq.py (required)
--controls      Control sample column names, space-separated (required)
--treatments    Treatment sample column names, space-separated (required)
--output        Output directory (default: ./output)
--min-counts    Minimum read count for presence filtering (default: 5)
                A gene is kept if it has >= this many reads in at least
                half of the control samples.
--rcv-max       rCV threshold above which a gene is flagged as low quality
                (default: 1.0). Applied to both tags; if both exceed this
                value the gene receives low_quality = True.
--annotation    Optional path to a gene annotation CSV file (e.g. exported
                from gProfiler) with columns: 'ORF name', 'Gene name',
                'Description'. When provided, adds gene_name and description
                columns to fitness_scores.csv. Genes not in the Bar-seq pool
                are automatically ignored.
```

### What it does, step by step

**1. Clean the count table**
- Removes `ctrl_` loci — these are negative-control barcode positions intentionally designed to produce zero counts, built into the YKO array as internal quality controls
- The `gene` column already contains clean gene names (e.g. `YDL227C`); any redundant intermediate columns are dropped

**2. Aggregate multiple loci per gene**
Some genes have more than one chromosomal locus, each with its own uptag and downtag. All uptag counts for a gene are summed across loci, and all downtag counts are summed separately. This gives one uptag value and one downtag value per gene per sample.

**3. Plot uptag vs downtag correlation**
Generates scatter plots (log₁₊ scale) of uptag vs downtag counts, one panel per sample plus a combined panel. This is a critical QC step — see [QC plots explained](#qc-plots-explained).

**4. Select the best tag per gene**
See [The best tag strategy](#the-best-tag-strategy).

**5. Filter absent strains**
See [The presence filter](#the-presence-filter).

**6. Quantile normalize counts**
Counts are quantile normalized across all samples following Smith et al. (2009). This forces all samples to have the same count distribution, correcting for both sequencing depth and distributional differences:

1. Rank each gene's count within each sample
2. Sort each sample and compute the mean count at each rank position across all samples
3. Replace each gene's count with the mean value at its rank

**7. Background floor clamping**
Following Costanzo et al. (2010): any normalized value below the 5th percentile of mean control counts is clamped to that floor. This prevents extreme log2 ratios from near-zero counts in individual samples without discarding genes entirely.

**8. Per-gene MAD scaling**
Following Costanzo et al. (2010): each gene's normalized counts are scaled so that all genes have the same variability (MAD) across control replicates. The target MAD is the median of all per-gene MADs. This removes tag-specific technical noise (e.g. PCR amplification bias) while preserving biological signal.

**9. Compute raw log2 relative fitness**
For each gene:

```
log2ratio = log2( (mean_treatment_norm + 1) / (mean_control_norm + 1) )
```

A pseudocount of 1 is added as a safety net. Background clamping (Step 7) already prevents near-zero values.

**10. Z-score standardization**
Following Costanzo et al. (2010): raw log2 ratios are standardized to robust Z-scores using the median and MAD of all genes in the screen:

```
relative_fitness = (log2ratio − median) / MAD
```

This centers the distribution exactly at zero and puts scores in consistent units across experiments. A score of ±2 means the gene is 2 MADs above/below the median — a meaningful threshold regardless of experiment scale. The sign convention is preserved: positive = resistant, negative = sensitive.

**Interpretation:**
- **Positive score** → gene enriched in treatment → strain is resistant (fitness benefit)
- **Negative score** → gene depleted in treatment → strain is sensitive (fitness cost)
- **Score ≈ 0** → no fitness effect under this condition

**11. Plot relative fitness distribution**
A histogram of relative fitness scores, with high-quality and low-quality genes shown separately.

**12. Save final outputs**
Saves `fitness_scores.csv`, `fitness_scores.xlsx` (Excel-safe, Gene column text-locked to prevent auto-conversion of names like `SEP1` or `MAR1` into dates), and `normalized_counts.csv` (see [Output files](#output-files)).

---

## Output files

```
output/
├── counts.csv                          # Raw count matrix (all barcodes × all samples)
├── run_log.csv                         # Run metadata: date, genome, quality cutoff, samples
├── 1_total_reads_per_sample.png        # Bar chart of total mapped reads per sample
├── 2_count_distribution.png            # Boxplot of count distribution per sample
├── 3_sample_correlation_heatmap.png    # Pearson correlation heatmap between samples
│
└── analysis_<name>/                    # One folder per analyze_counts.py run
    ├── fitness_scores.csv              # PRIMARY OUTPUT: one gene per row
    │                                   #   columns: ORF, Gene, Description (if --annotation
    │                                   #   provided), relative_fitness, mean_control_norm,
    │                                   #   mean_treatment_norm, best_tag, uptag_rcv,
    │                                   #   downtag_rcv, low_quality
    ├── fitness_scores.xlsx             # Same table, Gene column text-locked (Excel-safe)
    ├── normalized_counts.csv           # Quantile-normalized counts per sample
    ├── 4_uptag_vs_downtag_correlation.png  # Uptag vs downtag scatter (per sample + combined)
    ├── 5_presence_filter.png               # Diagnostic plot for the presence filter
    ├── 5_rcv_and_best_tag.png              # rCV distribution and best tag selection summary
    ├── 6_relative_fitness_distribution.png # Fitness score distribution (HQ vs LQ genes)
    └── 7_fitness_hits.png                  # Fitness scatter: red=resistant, blue=sensitive, dark=neutral
                                            #   genes in alphabetical order; top 30 hits labeled
```

---

## QC plots explained

### Plot 1 — Total mapped reads per sample
A bar chart showing the total number of reads that aligned to at least one barcode in each sample. Use this to detect samples with unusually low sequencing depth, which can indicate a failed library or sequencing lane.

### Plot 2 — Barcode count distribution per sample
A boxplot (log scale) of per-barcode read counts for each sample. All samples should show a similar distribution shape. Large differences in spread or median suggest unequal library complexity or normalization issues.

### Plot 3 — Sample-to-sample Pearson correlation heatmap
A heatmap of Pearson correlations between all pairs of samples, computed on the raw count matrix. Biological or technical replicates should show high correlation (r > 0.95 ideally). Treatment vs control samples are expected to show somewhat lower correlation when the treatment has a genuine fitness effect.

### Plot 4 — Uptag vs downtag correlation (per sample + combined)
Scatter plots comparing uptag and downtag read counts per gene on a log₁₊ scale, one panel per sample plus a combined panel. Genes on the diagonal have well-agreeing tags. Genes on the axes (one tag is zero, the other is not) are candidates for tag dropout and are handled by the best tag strategy. Correlation should be consistent across all samples — if it drops in treatment samples, that may indicate a condition-specific barcode issue.

### Plot 5a — Presence filter diagnostic
A histogram of mean control-sample read counts in the low-count region (0 to 5× the threshold), with a red dashed line at the chosen `--min-counts` threshold. Use this to assess whether the threshold is appropriate for your data — ideally there should be a clear gap between the artifact peak (near 0) and the true present-strain counts.

### Plot 5b — rCV distribution and best tag selection
Left panel: distribution of rCV values for uptag and downtag across all genes after presence filtering. A peak near 0 indicates many genes with highly consistent tags across control replicates — a sign of good data quality. Right panel: how many genes selected uptag vs downtag as their best tag.

### Plot 7 — Fitness hits scatter plot
All genes are plotted as small dark dots in **alphabetical order** along the x-axis (fixed positions). Genes exceeding a |Z| ≥ 2 threshold are highlighted: red for resistant (enriched in treatment), blue for sensitive (depleted in treatment). The top 15 resistant and top 15 sensitive hits are labeled with their 3-letter gene name (or ORF name if no annotation is provided). Scores are in Z-score units following Costanzo et al. (2010).

### Plot 6 — Relative fitness score distribution
A histogram of relative fitness scores across all genes, with high-quality genes (blue) and low-quality/noisy genes (red) shown separately. A vertical dashed line marks the neutral fitness reference (score = 0). In a well-controlled experiment, the bulk of the distribution should be centered near 0, with tails corresponding to genuinely sensitive or resistant strains.

---

## The best tag strategy

A central challenge in Bar-seq analysis is that each gene has two barcodes (uptag and downtag) that should theoretically give the same fitness readout, but in practice one may perform better than the other due to tag dropout, PCR amplification bias, or sequencing artifacts near a specific barcode sequence.

Rather than always averaging or summing the two tags — which introduces noise when one tag is unreliable — this pipeline implements the **best tag strategy** described in Lee et al. (2014) and Barazandeh et al. (2022):

**1. Compute the robust coefficient of variation (rCV)** for each tag across the control samples:

```
rCV = MAD / median
```

where MAD is the median absolute deviation. The rCV is a noise-resistant version of the standard coefficient of variation. A low rCV means the tag is consistent (reliable) across replicates; a high rCV means it is noisy.

> The rCV is computed on control samples only, because in untreated controls all strains should grow at similar rates. Any variability between control replicates is therefore technical noise, not biology — making controls the ideal reference for measuring tag reliability.

**2. Select the tag with the lower rCV** as the best tag for that gene.

**3. Flag low-quality genes** where both tags have rCV above `--rcv-max` (default 1.0) with `low_quality = True`.

With more replicates (3–4), the rCV becomes substantially more reliable and the number of flagged genes typically decreases.

---

## The presence filter

Not all ~6,000 strains in the YKO collection are present in every Bar-seq experiment. Strains can be lost during library preparation, storage, or growth. Additionally, sequencing artifacts (index hopping, barcode mismatches, PCR errors) can produce a small number of spurious reads for barcodes that should have zero counts — so a threshold of 1 read is not sufficient to declare a strain present.

This pipeline filters out absent strains before normalization and fitness calculation using a configurable minimum read count:

> A gene is considered **present** if its best-tag count is ≥ `--min-counts` in at least half of the control samples.

The default threshold is **5 reads**. This is intentionally conservative and may need to be adjusted depending on sequencing depth:
- With deep sequencing (>10M reads per sample), a threshold of 20–30 may be more appropriate
- The presence filter diagnostic plot (Plot 5a) shows the count distribution in the low-count region and should be inspected to confirm the threshold makes sense for your data

Filtered-out genes do not appear in `fitness_scores.csv` or `cpm_matrix.csv`.

---

## The low_quality flag

The `low_quality` column in `fitness_scores.csv` flags genes where **both** the uptag and downtag were noisy across control replicates (rCV above `--rcv-max`). This means neither tag could be reliably selected as the best tag.

**Important:** `low_quality = True` does not automatically mean the gene should be excluded. It means the fitness score for that gene is less reliable and should be interpreted with caution:

- **For genome-wide analyses** (e.g., GSEA, network analysis): it is recommended to **exclude** low-quality genes, as they can introduce noise into ranked gene lists
- **For individual hit calling**: a gene with `low_quality = True` but a very large fitness score (e.g., |score| > 1.5) may still be a genuine hit — but should be prioritized for experimental validation
- **Never silently drop them**: always report how many genes were flagged and at what threshold

With 3–4 control replicates the number of low-quality genes typically drops significantly compared to 2 replicates, because the rCV estimate becomes more stable.

---

## References

- **Yeast deletion collection:** Giaever G. et al. (2002) Functional profiling of the *Saccharomyces cerevisiae* genome. *Nature*, 418, 387–391.
- **BWA:** Li H. and Durbin R. (2009) Fast and accurate short read alignment with Burrows-Wheeler Aligner. *Bioinformatics*, 25, 1754–1760.
- **samtools:** Danecek P. et al. (2021) Twelve years of SAMtools and BCFtools. *GigaScience*, 10, giab008.
- **bedtools:** Quinlan A.R. and Hall I.M. (2010) BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics*, 26, 841–842.
- **Best tag strategy:** Lee A.Y. et al. (2014) Mapping the cellular response to small molecules using chemogenomic fitness signatures in yeast. *Science*, 344, 208–211.
- **Best tag strategy:** Barazandeh M. et al. (2022) Genome-wide gene-environment interaction screens in yeast. *G3: Genes, Genomes, Genetics*, 12, jkab322.
- **Bar-seq method:** Robinson D.G. et al. (2014) Design and analysis of Bar-seq experiments. *G3: Genes, Genomes, Genetics*, 4, 11–18.
- **Quantile normalization:** Smith A.M. et al. (2009) Highly-multiplexed barcode sequencing: an efficient method for parallel analysis of pooled samples. *Nucleic Acids Research*, 37, e142.
- **Quantile normalization theory:** Bolstad B.M. et al. (2003) A comparison of normalization methods for high density oligonucleotide array data based on variance and bias. *Bioinformatics*, 19, 185–193.
- **Background clamping, MAD scaling, Z-score standardization:** Costanzo M. et al. (2010) The genetic landscape of a cell. *Science*, 327, 425–431.
