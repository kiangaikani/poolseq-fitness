# Example Output

This folder contains real output from the Bar-seq pipeline run on a *Saccharomyces cerevisiae* homozygous deletion collection screen. It is provided so you can explore what the pipeline produces before running it on your own data.

## Contents

```
example/
├── counts.csv                  # Raw barcode count matrix (all samples)
├── plots/                      # QC plots from barseq.py (Step 1)
│   ├── 1_total_reads_per_sample.png
│   ├── 2_count_distribution.png
│   └── 3_sample_correlation_heatmap.png
├── analysis_3_Vs_4/            # Results for experiment 1 (control vs treatment)
│   ├── fitness_scores.csv
│   ├── fitness_scores.xlsx
│   ├── normalized_counts.csv
│   ├── 4_uptag_vs_downtag_correlation.png
│   ├── 5_presence_filter.png
│   ├── 5_rcv_and_best_tag.png
│   ├── 6_relative_fitness_distribution.png
│   └── 7_fitness_hits.png
└── analysis_7_Vs_10/           # Results for experiment 2 (control vs treatment)
    ├── fitness_scores.csv
    ├── fitness_scores.xlsx
    ├── normalized_counts.csv
    ├── 4_uptag_vs_downtag_correlation.png
    ├── 5_presence_filter.png
    ├── 5_rcv_and_best_tag.png
    ├── 6_relative_fitness_distribution.png
    └── 7_fitness_hits.png
```

## How this output was generated

**Step 1** — `barseq.py` was run on 16 FASTQ samples (4 replicates × 4 timepoints), producing `counts.csv` and the plots in `plots/`.

**Step 2** — `analyze_counts.py` was run twice, once per experiment:

```bash
# Experiment 1
python3 analyze_counts.py \
    --counts    example/counts.csv \
    --controls  a3 b3 c3 d3 \
    --treatments a4 b4 c4 d4 \
    --output    example/analysis_3_Vs_4

# Experiment 2
python3 analyze_counts.py \
    --counts    example/counts.csv \
    --controls  a7 b7 c7 d7 \
    --treatments a10 b10 c10 d10 \
    --output    example/analysis_7_Vs_10
```

## Primary output — `fitness_scores.csv`

The main result of the pipeline. One row per gene, with the following columns:

| Column | Description |
|--------|-------------|
| `ORF` | Systematic yeast ORF name (e.g. `YAL002W`) |
| `Gene` | Standard 3-letter gene name (e.g. `VPS8`); ORF name used if unannotated |
| `Description` | Functional description from SGD |
| `relative_fitness` | Robust Z-score: positive = resistant, negative = sensitive |
| `mean_control_norm` | Mean normalized read count across control samples |
| `mean_treatment_norm` | Mean normalized read count across treatment samples |
| `best_tag` | Which barcode was selected (`uptag` or `downtag`) |
| `uptag_rcv` | Robust CV of the uptag across control replicates |
| `downtag_rcv` | Robust CV of the downtag across control replicates |
| `low_quality` | `True` if both tags were noisy (interpret with caution) |

> **Tip:** Use `fitness_scores.xlsx` if opening in Excel — the `Gene` column is text-locked to prevent some gene names from being auto-converted to dates.
