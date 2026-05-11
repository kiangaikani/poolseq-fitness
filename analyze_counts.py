#!/usr/bin/env python3
"""
analyze_counts.py — Bar-seq downstream analysis

Starting from the counts.csv produced by barseq.py, this script:
  1.  Cleans and filters the count table
  2.  Aggregates multiple loci per gene into one uptag and one downtag value
  3.  Plots uptag vs downtag correlation across all genes (per sample + combined)
  4.  Selects the "best tag" per gene using the robust coefficient of variation
      (rCV = MAD / median) computed across control samples — following the
      original chemogenomics pipeline (Costanzo et al. 2010, Lee et al. 2014)
  5.  Filters absent strains using a minimum read count threshold
  6.  Quantile normalizes counts across all samples (Smith et al. 2009)
  7.  Clamps values below a background floor to prevent extreme log2 ratios
      (inspired by Costanzo et al. 2010)
  8.  Scales each gene's counts so all tags have equal variability across
      controls — removing tag-specific technical noise (Costanzo et al. 2010)
  9.  Computes log2 relative fitness per gene:
        log2( mean_treatment_norm / mean_control_norm )
      Positive = enriched in treatment (resistant / fitness benefit)
      Negative = depleted in treatment (sensitive / fitness cost)
  10. Standardizes log2 ratios to robust Z-scores using median and MAD
      across all genes in the screen (Costanzo et al. 2010):
        relative_fitness = (log2ratio − median) / MAD
  11. Plots QC figures and saves the final gene-level fitness table

References:
  Best tag / rCV:       Lee et al. (2014), Barazandeh et al. (2022)
  Quantile norm:        Smith et al. (2009)
  Background clamp,
  MAD scaling,
  Z-score (FD score):   Costanzo et al. (2010) Science 327:425-431

Usage:
    python3 analyze_counts.py --counts output/counts.csv \\
                              --controls a1 a2 \\
                              --treatments b1 b2 \\
                              --output output/
"""

import argparse
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
from pathlib import Path


# ─────────────────────────────────────────────────────────────────────────────
# STEP 0 — Argument parsing
# ─────────────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="Bar-seq downstream analysis: best-tag selection and count matrix"
    )
    parser.add_argument(
        "--counts", required=True,
        help="Path to counts.csv produced by barseq.py"
    )
    parser.add_argument(
        "--controls", nargs="+", required=True,
        help="Control sample column names (e.g. --controls a1 a2)"
    )
    parser.add_argument(
        "--treatments", nargs="+", required=True,
        help="Treatment sample column names (e.g. --treatments b1 b2)"
    )
    parser.add_argument(
        "--output", default="output",
        help="Output directory (default: ./output)"
    )
    parser.add_argument(
        "--annotation", default=str(Path(__file__).parent / "basic_files" / "gene_annotation.csv"),
        help=(
            "Optional path to a gene annotation CSV file (e.g. from gProfiler) with columns: "
            "'ORF name', 'Gene name', 'Description'. When provided, adds gene_name and "
            "description columns to fitness_scores.csv. Genes not in the Bar-seq pool are "
            "automatically ignored."
        )
    )
    parser.add_argument(
        "--rcv-max", type=float, default=1.0,
        help="Maximum rCV to keep a gene (genes above this in both tags are flagged, default: 1.0)"
    )
    parser.add_argument(
        "--min-counts", type=int, default=5,
        help=(
            "Minimum raw read count threshold for presence filtering (default: 5). "
            "A gene is kept only if its best tag has >= this many reads in at least "
            "half of the control samples. Genes below this threshold are removed "
            "before CPM normalization and fitness score calculation."
        )
    )
    return parser.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# STEP 1 — Load and clean the count table
# ─────────────────────────────────────────────────────────────────────────────

def load_and_clean(counts_path: str, sample_cols: list) -> pd.DataFrame:
    """
    Load counts.csv, drop the messy gene_name column, and filter out
    control loci (ctrl_X) which are negative-control positions in the
    barcode array and should always be zero.
    """
    df = pd.read_csv(counts_path)

    # the 'gene' column already contains the clean gene name (e.g. YDL227C)
    # drop the redundant messy gene_name column if it exists
    if "gene_name" in df.columns:
        df = df.drop(columns=["gene_name"])

    # filter out ctrl_ loci — these are negative-control barcode positions
    # real loci follow the pattern chrX_N (e.g. chr4_3)
    n_before = len(df)
    df = df[~df["tag_id"].str.contains(r"::ctrl_", regex=True)]
    n_removed = n_before - len(df)
    print(f"      Removed {n_removed} control loci rows (all-zero by design)")
    print(f"      Remaining: {len(df)} rows across {df['gene'].nunique()} genes")

    return df


# ─────────────────────────────────────────────────────────────────────────────
# STEP 2 — Aggregate multiple loci per gene into one value per tag type
# ─────────────────────────────────────────────────────────────────────────────

def aggregate_by_tag(df: pd.DataFrame, sample_cols: list) -> pd.DataFrame:
    """
    Some genes have multiple chromosomal loci (each with an uptag and downtag).
    Sum all uptag counts and all downtag counts separately per gene.

    Returns a DataFrame with one row per (gene, tag_type) combination.
    Columns: gene, tag_type, [sample columns]
    """
    agg = (
        df.groupby(["gene", "tag_type"])[sample_cols]
        .sum()
        .reset_index()
    )
    return agg


# ─────────────────────────────────────────────────────────────────────────────
# STEP 3 — Plot uptag vs downtag correlation across all genes
# ─────────────────────────────────────────────────────────────────────────────

def plot_uptag_downtag_correlation(agg: pd.DataFrame, sample_cols: list,
                                   plots_dir: Path):
    """
    Plot uptag vs downtag correlation in two ways:
      - One panel per sample (so you can see if agreement holds per condition)
      - One combined panel using totals across all samples
    Both use log1p-transformed counts since barcode data spans several
    orders of magnitude.
    """
    uptag_df   = agg[agg["tag_type"] == "uptag"].set_index("gene")[sample_cols]
    downtag_df = agg[agg["tag_type"] == "downtag"].set_index("gene")[sample_cols]

    # keep only genes that have both an uptag and a downtag
    common_genes = uptag_df.index.intersection(downtag_df.index)
    uptag_df   = uptag_df.loc[common_genes]
    downtag_df = downtag_df.loc[common_genes]

    n_samples = len(sample_cols)

    # ── Per-sample panels + one combined panel ───────────────────────────────
    n_panels  = n_samples + 1
    max_cols  = 4
    n_cols    = min(n_panels, max_cols)
    n_rows    = (n_panels + max_cols - 1) // max_cols   # ceil division

    fig, axes = plt.subplots(n_rows, n_cols,
                             figsize=(5 * n_cols, 5 * n_rows),
                             sharey=True, sharex=True)

    # flatten to 1-D list regardless of shape
    if n_rows == 1 and n_cols == 1:
        axes_flat = [axes]
    elif n_rows == 1:
        axes_flat = list(axes)
    else:
        axes_flat = list(axes.flatten())

    # hide any unused subplot slots
    for i in range(n_panels, len(axes_flat)):
        axes_flat[i].set_visible(False)

    correlations = {}

    for i, sample in enumerate(sample_cols):
        ax = axes_flat[i]
        log_up   = np.log1p(uptag_df[sample])
        log_down = np.log1p(downtag_df[sample])
        r = log_up.corr(log_down)
        correlations[sample] = r

        ax.scatter(log_up, log_down, alpha=0.25, s=6, color="steelblue", linewidths=0)
        lim = max(log_up.max(), log_down.max()) * 1.05
        ax.plot([0, lim], [0, lim], "r--", linewidth=1, alpha=0.6)
        ax.set_title(f"{sample}\nr = {r:.3f}", fontsize=11)
        ax.set_xlabel("Uptag (log₁₊ counts)")
        if i % max_cols == 0:
            ax.set_ylabel("Downtag (log₁₊ counts)")

    # combined panel: sum across all samples
    ax = axes_flat[n_samples]
    log_up_all   = np.log1p(uptag_df.sum(axis=1))
    log_down_all = np.log1p(downtag_df.sum(axis=1))
    r_all = log_up_all.corr(log_down_all)
    correlations["all_combined"] = r_all

    ax.scatter(log_up_all, log_down_all, alpha=0.25, s=6, color="darkorange", linewidths=0)
    lim = max(log_up_all.max(), log_down_all.max()) * 1.05
    ax.plot([0, lim], [0, lim], "r--", linewidth=1, alpha=0.6)
    ax.set_title(f"All combined\nr = {r_all:.3f}", fontsize=11)
    ax.set_xlabel("Uptag (log₁₊ total counts)")

    fig.suptitle(f"Uptag vs Downtag correlation  (n={len(common_genes):,} genes)",
                 fontsize=13, y=1.02)
    plt.tight_layout()
    out = plots_dir / "4_uptag_vs_downtag_correlation.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)

    r_summary = "  |  ".join([f"{s}: r={v:.3f}" for s, v in correlations.items()])
    print(f"      Saved: {out.name}")
    print(f"      {r_summary}")

    return correlations


# ─────────────────────────────────────────────────────────────────────────────
# STEP 4 — Compute robust coefficient of variation (rCV) and select best tag
# ─────────────────────────────────────────────────────────────────────────────

def compute_rcv(counts_row: pd.Series) -> float:
    """
    Robust coefficient of variation: rCV = MAD / median
    Uses the control-sample counts for a single tag of a single gene.

    A low rCV means the tag is consistent (reliable) across replicates.
    A high rCV means the tag is noisy.

    If median is 0 (no reads at all), rCV is set to infinity so this
    tag is never selected as the best tag.
    """
    median = np.median(counts_row)
    if median == 0:
        return np.inf
    mad = np.median(np.abs(counts_row - median))
    return mad / median


def select_best_tag(agg: pd.DataFrame, control_cols: list,
                    all_sample_cols: list, rcv_max: float) -> pd.DataFrame:
    """
    For each gene, compute rCV across control samples for both uptag and downtag.
    Select the tag with the lower rCV as the "best tag".

    Returns a DataFrame with one row per gene, with columns:
      gene, best_tag, uptag_rcv, downtag_rcv, [all sample columns]
    """
    records = []

    # group by gene, then compare uptag and downtag rCV
    for gene, group in agg.groupby("gene"):
        row = {"gene": gene}

        uptag_row   = group[group["tag_type"] == "uptag"]
        downtag_row = group[group["tag_type"] == "downtag"]

        # compute rCV for each tag using control samples only
        if not uptag_row.empty:
            rcv_up = compute_rcv(uptag_row[control_cols].values[0])
            counts_up = uptag_row[all_sample_cols].values[0]
        else:
            rcv_up = np.inf
            counts_up = np.zeros(len(all_sample_cols))

        if not downtag_row.empty:
            rcv_down = compute_rcv(downtag_row[control_cols].values[0])
            counts_down = downtag_row[all_sample_cols].values[0]
        else:
            rcv_down = np.inf
            counts_down = np.zeros(len(all_sample_cols))

        row["uptag_rcv"]   = round(rcv_up, 4)
        row["downtag_rcv"] = round(rcv_down, 4)

        # pick the best tag (lower rCV = more consistent)
        if rcv_up <= rcv_down:
            row["best_tag"] = "uptag"
            for col, val in zip(all_sample_cols, counts_up):
                row[col] = val
        else:
            row["best_tag"] = "downtag"
            for col, val in zip(all_sample_cols, counts_down):
                row[col] = val

        # flag genes where both tags are too noisy
        row["low_quality"] = (rcv_up > rcv_max) and (rcv_down > rcv_max)

        records.append(row)

    result = pd.DataFrame(records).set_index("gene")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 5 — Filter absent/low-count strains
# ─────────────────────────────────────────────────────────────────────────────

def filter_absent_strains(best: pd.DataFrame, control_cols: list,
                          min_counts: int, plots_dir: Path) -> pd.DataFrame:
    """
    Remove strains (genes) that are absent or too sparse in the library.

    A gene is considered PRESENT if its best-tag count is >= min_counts
    in at least half of the control samples. Genes below this threshold
    are likely not genuinely part of the pool — their reads are probably
    sequencing artifacts (index hopping, barcode mismatches, etc.).

    A diagnostic plot is saved showing the count distribution in the low-count
    region so the user can visually assess whether the chosen threshold is
    appropriate for their data.

    The threshold is applied to control samples only — controls represent the
    starting pool composition and are the right reference for presence/absence.
    """
    min_controls_required = max(1, len(control_cols) // 2)

    # count how many control samples meet the threshold per gene
    meets_threshold = (best[control_cols] >= min_counts).sum(axis=1)
    is_present = meets_threshold >= min_controls_required

    n_total   = len(best)
    n_kept    = is_present.sum()
    n_removed = n_total - n_kept

    # ── Diagnostic plot: count distribution in the low-count region ──────────
    mean_ctrl = best[control_cols].mean(axis=1)

    fig, ax = plt.subplots(figsize=(8, 5))

    # show full low-count range (0 to 5x the threshold) for context
    plot_max = min_counts * 5
    low_range = mean_ctrl[mean_ctrl <= plot_max]

    ax.hist(low_range, bins=min(80, plot_max), color="steelblue",
            alpha=0.8, edgecolor="white")
    ax.axvline(min_counts, color="red", linewidth=1.5, linestyle="--",
               label=f"Threshold = {min_counts} reads")

    # annotate how many genes are removed
    ax.text(min_counts + plot_max * 0.02,
            ax.get_ylim()[1] * 0.85,
            f"{n_removed:,} genes removed\n{n_kept:,} genes kept",
            color="red", fontsize=9)

    ax.set_xlabel(f"Mean read count across control samples (shown up to {plot_max})")
    ax.set_ylabel("Number of genes")
    ax.set_title("Presence filter: low-count region\n"
                 "Genes left of the threshold are excluded as absent/artifact")
    ax.legend()
    plt.tight_layout()
    out = plots_dir / "5_presence_filter.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)

    print(f"      Threshold: >= {min_counts} reads in >= {min_controls_required} control(s)")
    print(f"      Removed: {n_removed:,} absent/low-count genes")
    print(f"      Kept:    {n_kept:,} genes")
    print(f"      Saved: {out.name}")

    return best[is_present].copy()


# ─────────────────────────────────────────────────────────────────────────────
# STEP 6 — Plot rCV distribution and best tag summary
# ─────────────────────────────────────────────────────────────────────────────

def plot_rcv_and_best_tag(best: pd.DataFrame, plots_dir: Path):
    """
    Two-panel plot:
      Left:  rCV distribution for uptag and downtag (to see overall tag quality)
      Right: bar chart showing how many genes used uptag vs downtag as best tag
    """
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # ── Left: rCV distribution ───────────────────────────────────────────────
    ax = axes[0]
    # cap rCV at 2 for readability (inf values not shown)
    up_rcv   = best["uptag_rcv"].replace(np.inf, np.nan).dropna().clip(upper=2)
    down_rcv = best["downtag_rcv"].replace(np.inf, np.nan).dropna().clip(upper=2)

    ax.hist(up_rcv,   bins=50, alpha=0.6, color="steelblue", label="Uptag")
    ax.hist(down_rcv, bins=50, alpha=0.6, color="coral",     label="Downtag")
    ax.set_xlabel("rCV (capped at 2)")
    ax.set_ylabel("Number of genes")
    ax.set_title("Tag reliability: rCV distribution\n(lower = more consistent)")
    ax.legend()

    # ── Right: best tag selection summary ────────────────────────────────────
    ax = axes[1]
    counts = best["best_tag"].value_counts()
    bars = ax.bar(counts.index, counts.values,
                  color=["steelblue", "coral"], edgecolor="white")
    ax.set_xlabel("Selected best tag")
    ax.set_ylabel("Number of genes")
    ax.set_title("Best tag selection per gene")

    # add count labels on bars
    for bar, val in zip(bars, counts.values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 10,
                f"{val:,}", ha="center", va="bottom", fontsize=11)

    plt.tight_layout()
    out = plots_dir / "5_rcv_and_best_tag.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"      Saved: {out.name}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 6 — Quantile normalization
# ─────────────────────────────────────────────────────────────────────────────

def quantile_normalize(best: pd.DataFrame, all_sample_cols: list) -> pd.DataFrame:
    """
    Quantile normalize counts across all samples (Smith et al. 2009).

    Forces all samples to have the same count distribution, correcting for
    both sequencing depth and distributional differences between samples.

    Method (Bolstad et al. 2003):
      1. Rank each sample's counts (lowest count = rank 1)
      2. Sort each sample and compute the mean count at each rank position
         across all samples
      3. Replace each gene's count with the mean value at its rank —
         so every sample ends up with the same distribution

    This was the original normalization used in Bar-seq (Smith et al. 2009)
    and is carried over from barcode microarray practice.
    """
    data = best[all_sample_cols].copy().astype(float)

    # rank each column independently (ties get their minimum rank)
    ranks = data.rank(method="min").astype(int)

    # sort each column and compute the row-wise mean across sorted columns
    sorted_means = np.sort(data.values, axis=0).mean(axis=1)

    # map each gene's rank back to the mean value at that rank position
    rank_to_mean = pd.Series(sorted_means, index=range(1, len(sorted_means) + 1))
    normalized = ranks.apply(lambda col: col.map(rank_to_mean))

    # attach normalized columns alongside metadata
    result = best[["best_tag", "uptag_rcv", "downtag_rcv", "low_quality"]].copy()
    for col in all_sample_cols:
        result[f"norm_{col}"] = normalized[col].values

    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 7 — Background clamping
# ─────────────────────────────────────────────────────────────────────────────

def apply_background_clamp(norm_df: pd.DataFrame, all_sample_cols: list,
                           control_cols: list) -> pd.DataFrame:
    """
    Clamp all normalized values below a background floor to that floor.
    Inspired by Costanzo et al. (2010): intensity values below the background
    threshold are re-assigned to the threshold to avoid inaccurate fitness
    estimates from near-zero counts.

    The floor is set to the 5th percentile of mean normalized control counts
    across all present genes — a conservative lower bound on reliable signal.
    """
    ctrl_norm_cols = [f"norm_{c}" for c in control_cols]
    mean_ctrl = norm_df[ctrl_norm_cols].mean(axis=1)
    floor = np.percentile(mean_ctrl, 5)

    result = norm_df.copy()
    all_norm_cols = [f"norm_{c}" for c in all_sample_cols]
    result[all_norm_cols] = result[all_norm_cols].clip(lower=floor)

    print(f"      Background floor: {floor:.2f}  (5th percentile of mean control counts)")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 8 — Per-gene MAD scaling
# ─────────────────────────────────────────────────────────────────────────────

def scale_by_mad(norm_df: pd.DataFrame, control_cols: list,
                 all_sample_cols: list) -> pd.DataFrame:
    """
    Scale each gene's normalized counts so that all genes have the same
    variability (MAD) across control samples.

    Following Costanzo et al. (2010): after best tag selection, intensities
    are scaled so that the MAD across control arrays matches the median of
    all such MADs. This removes tag-specific technical noise (e.g. PCR
    amplification bias) without altering the biological signal.

    Genes with MAD = 0 across controls (perfectly flat) are not scaled,
    as they are likely absent or constant artifacts.
    """
    ctrl_norm_cols = [f"norm_{c}" for c in control_cols]
    all_norm_cols  = [f"norm_{c}" for c in all_sample_cols]

    ctrl_data = norm_df[ctrl_norm_cols].values
    medians   = np.median(ctrl_data, axis=1, keepdims=True)
    gene_mads = np.median(np.abs(ctrl_data - medians), axis=1)

    # target: median of all non-zero MADs
    nonzero_mads = gene_mads[gene_mads > 0]
    if len(nonzero_mads) == 0:
        print("      MAD scaling skipped — all MADs are zero (only 1 control sample?)")
        return norm_df

    target_mad = np.median(nonzero_mads)
    with np.errstate(divide="ignore", invalid="ignore"):
        scale_factors = np.where(gene_mads > 0, target_mad / gene_mads, 1.0)

    result = norm_df.copy()
    for i, col in enumerate(all_norm_cols):
        result[col] = result[col].values * scale_factors

    print(f"      Target MAD: {target_mad:.3f}  |  "
          f"Genes scaled: {(gene_mads > 0).sum():,} / {len(gene_mads):,}")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 10 — Z-score standardization of log2 ratios
# ─────────────────────────────────────────────────────────────────────────────

def standardize_fitness(result: pd.DataFrame) -> pd.DataFrame:
    """
    Standardize raw log2 ratios to robust Z-scores using the median and MAD
    of all genes in the screen. Follows Costanzo et al. (2010):

        relative_fitness = (log2ratio − median) / MAD

    This step:
      - Centers the distribution exactly at zero
      - Puts scores in units of MADs (robust standard deviations),
        making them comparable across different screens and experiments
      - A score of ±2 indicates a strain 2 MADs above/below the median —
        a meaningful and consistent threshold regardless of experiment scale

    The sign convention is preserved: positive = resistant, negative = sensitive.
    """
    scores = result["relative_fitness"].copy()
    median = scores.median()
    mad    = np.median(np.abs(scores - median))

    if mad == 0:
        print("      Z-score standardization skipped — MAD of fitness scores is 0")
        return result

    result = result.copy()
    result["relative_fitness"] = (scores - median) / mad

    print(f"      Pre-standardization: median = {median:.4f}, MAD = {mad:.4f}")
    print(f"      Post-standardization: median ≈ 0, scores in Z-score units")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 9 — Compute relative fitness score per gene
# ─────────────────────────────────────────────────────────────────────────────

def compute_relative_fitness(norm_df: pd.DataFrame,
                             control_cols: list,
                             treatment_cols: list,
                             pseudocount: float = 1.0) -> pd.DataFrame:
    """
    Compute raw log2 relative fitness for each gene:

        log2ratio = log2( (mean_treatment_norm + 1) / (mean_control_norm + 1) )

    A small pseudocount of 1 is added as a safety net. Background clamping
    (Step 7) has already raised near-zero values to a reliable floor, so the
    pseudocount has minimal effect. These raw log2 ratios are subsequently
    standardized to robust Z-scores in standardize_fitness().

    Interpretation:
        positive → gene enriched in treatment (resistant / fitness benefit)
        negative → gene depleted in treatment (sensitive / fitness cost)
        ~0       → no fitness effect
    """
    norm_ctrl  = [f"norm_{c}" for c in control_cols]
    norm_treat = [f"norm_{t}" for t in treatment_cols]

    mean_ctrl  = norm_df[norm_ctrl].mean(axis=1)
    mean_treat = norm_df[norm_treat].mean(axis=1)

    rel_fitness = np.log2((mean_treat + pseudocount) / (mean_ctrl + pseudocount))

    result = norm_df.copy()
    result["mean_control_norm"]   = mean_ctrl.round(3)
    result["mean_treatment_norm"] = mean_treat.round(3)
    result["relative_fitness"]    = rel_fitness.round(4)

    return result


# ─────────────────────────────────────────────────────────────────────────────
# STEP 8 — Plot relative fitness score distribution
# ─────────────────────────────────────────────────────────────────────────────

def plot_fitness_distribution(result: pd.DataFrame, plots_dir: Path):
    """
    Histogram of relative fitness scores across all genes.

    High-quality genes (low_quality=False) are shown in blue.
    Low-quality genes (low_quality=True, both tags noisy) are shown in red
    so the user can see how they distribute and decide whether to exclude them.

    A vertical dashed line at 0 marks the neutral fitness reference.
    """
    hq = result[~result["low_quality"]]["relative_fitness"]
    lq = result[ result["low_quality"]]["relative_fitness"]

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.hist(hq, bins=80, color="steelblue", alpha=0.8, label=f"High quality (n={len(hq):,})")
    ax.hist(lq, bins=80, color="tomato",    alpha=0.6, label=f"Low quality / noisy (n={len(lq):,})")

    # neutral fitness reference line
    ax.axvline(0, color="black", linewidth=1.2, linestyle="--", label="Neutral (score = 0)")

    ax.set_xlabel("Relative fitness  (Z-score)")
    ax.set_ylabel("Number of genes")
    ax.set_title("Relative fitness score distribution\n"
                 "Positive = resistant  |  Negative = sensitive")
    ax.legend(fontsize=9)

    plt.tight_layout()
    out = plots_dir / "6_relative_fitness_distribution.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"      Saved: {out.name}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 9 — Load gene annotation (optional)
# ─────────────────────────────────────────────────────────────────────────────

def load_annotation(annotation_path: str) -> pd.DataFrame:
    """
    Load a gene annotation CSV file (e.g. exported from gProfiler) and return
    a clean DataFrame indexed by ORF name with two columns:
      - gene_name   : short 3-letter gene name (e.g. CDC28)
      - description : functional description, with the [Source:SGD;...] suffix stripped

    Genes not present in the Bar-seq pool are automatically ignored during
    the merge step in save_final_matrix().
    """
    ann = pd.read_csv(annotation_path, dtype=str)

    # normalize column names — gProfiler uses 'ORF name', 'Gene name', 'Description'
    ann.columns = [c.strip() for c in ann.columns]
    ann = ann.rename(columns={
        "ORF name":    "orf",
        "Gene name":   "gene_name",
        "Description": "description"
    })

    # strip the [Source:SGD;Acc:SXXXXXX] suffix from descriptions
    ann["description"] = ann["description"].str.replace(
        r"\s*\[Source:.*?\]$", "", regex=True
    ).str.strip()

    ann = ann.set_index("orf")[["gene_name", "description"]]
    print(f"      Loaded {len(ann):,} gene annotations from {Path(annotation_path).name}")
    return ann


# ─────────────────────────────────────────────────────────────────────────────
# STEP 10 — Save final fitness table
# ─────────────────────────────────────────────────────────────────────────────

def save_final_matrix(result: pd.DataFrame, all_sample_cols: list,
                      control_cols: list, treatment_cols: list,
                      output_dir: Path, annotation: pd.DataFrame = None):
    """
    Save two output files:

    1. fitness_scores.csv — the primary output, one row per gene:
         gene, gene_name (if annotation provided), description (if annotation provided),
         relative_fitness, mean_control_norm, mean_treatment_norm,
         best_tag, uptag_rcv, downtag_rcv, low_quality

    2. normalized_counts.csv — quantile-normalized counts for all individual samples,
         useful for custom downstream analysis or plotting
    """
    # ── fitness_scores.csv ───────────────────────────────────────────────────
    fitness_cols = ["relative_fitness", "mean_control_norm", "mean_treatment_norm",
                    "best_tag", "uptag_rcv", "downtag_rcv", "low_quality"]
    fitness_df = result[fitness_cols].copy()

    # merge gene annotation if provided
    if annotation is not None:
        fitness_df = fitness_df.join(annotation, how="left")
        col_order = ["gene_name", "description"] + fitness_cols
        fitness_df = fitness_df[col_order]
        n_annotated = fitness_df["gene_name"].notna().sum()
        print(f"      Annotated {n_annotated:,} of {len(fitness_df):,} genes")

    # rename index and columns for clean output
    fitness_df.index.name = "ORF"
    fitness_df = fitness_df.rename(columns={"gene_name": "Gene",
                                            "description": "Description"})

    # fill missing Gene names with the ORF ID (no "nan" in output)
    if "Gene" in fitness_df.columns:
        fitness_df["Gene"] = fitness_df["Gene"].fillna(fitness_df.index.to_series())

    # ── fitness_scores.csv ───────────────────────────────────────────────────
    fitness_out = output_dir / "fitness_scores.csv"
    fitness_df.to_csv(fitness_out)

    # ── fitness_scores.xlsx — Gene column forced to text to prevent Excel
    #    auto-converting names like SEP1, MAR1, DEC1 into dates ──────────────
    xlsx_out = output_dir / "fitness_scores.xlsx"
    try:
        from openpyxl import Workbook
        from openpyxl.styles import numbers as xl_numbers
        wb = Workbook()
        ws = wb.active
        ws.title = "fitness_scores"

        # write header row
        headers = ["ORF"] + list(fitness_df.columns)
        ws.append(headers)

        # find which column positions should be text-formatted (ORF + Gene)
        text_cols = {1}   # ORF is always column 1
        if "Gene" in fitness_df.columns:
            text_cols.add(fitness_df.columns.get_loc("Gene") + 2)  # +2: 1-based + ORF offset

        # write data rows, applying text format (@) to ORF and Gene columns
        TEXT_FMT = "@"
        for orf, row in fitness_df.iterrows():
            row_data = [orf] + list(row)
            ws.append(row_data)
            xl_row = ws.max_row
            for col_idx in text_cols:
                cell = ws.cell(row=xl_row, column=col_idx)
                cell.number_format = TEXT_FMT
                cell.value = str(cell.value) if cell.value is not None else ""

        wb.save(xlsx_out)
    except Exception as e:
        print(f"      [WARNING] Could not write .xlsx: {e}")

    # ── normalized_counts.csv ────────────────────────────────────────────────
    norm_cols = [f"norm_{s}" for s in all_sample_cols]
    norm_out  = output_dir / "normalized_counts.csv"
    result[norm_cols].rename(columns=lambda c: c.replace("norm_", "")).to_csv(norm_out)

    n_low = result["low_quality"].sum()
    n_hq  = len(result) - n_low
    print(f"\n[10/10] Results saved:")
    print(f"      {fitness_out.name}       — primary fitness table ({len(result)} genes)")
    print(f"      {xlsx_out.name}  — same table, Gene column text-locked (Excel-safe)")
    print(f"      {norm_out.name}  — quantile-normalized counts matrix")
    print(f"      High-quality genes: {n_hq:,}  |  Low-quality (flagged): {n_low:,}")
    print(f"      Best tag — uptag: {(result['best_tag']=='uptag').sum():,}  |"
          f"  downtag: {(result['best_tag']=='downtag').sum():,}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 11 — Fitness scatter plot (significant hits highlighted)
# ─────────────────────────────────────────────────────────────────────────────

def plot_fitness_hits(result: pd.DataFrame, plots_dir: Path, top_n: int = 30,
                      annotation: pd.DataFrame = None):
    """
    Fitness scatter plot following Bar-seq literature style (e.g. Smith et al.):
      - Genes are shown in alphabetical order on the x-axis (fixed positions)
      - All neutral genes plotted as small dark dots clustered near zero
      - Resistant genes (Z > +2) shown as red dots floating above
      - Sensitive genes (Z < -2) shown as blue dots floating below
      - Top top_n/2 hits on each side labeled with gene name or ORF name
      - Horizontal line at y = 0
    """
    from matplotlib.lines import Line2D

    threshold = 2.0   # ±2 Z-score

    # build working DataFrame — genes in alphabetical order (fixed x positions)
    df = result[["relative_fitness", "low_quality"]].copy()
    df = df.sort_index()   # alphabetical by ORF name

    # use 3-letter Gene name if available; fall back to ORF
    if annotation is not None:
        gene_names = annotation["gene_name"].reindex(df.index)
        df["label"] = np.where(gene_names.notna(), gene_names, df.index.to_series())
    elif "gene_name" in result.columns:
        gene_names = result["gene_name"].reindex(df.index)
        df["label"] = np.where(gene_names.notna(), gene_names, df.index.to_series())
    else:
        df["label"] = df.index.to_series()

    df = df.reset_index()
    df.rename(columns={"gene": "orf"}, inplace=True)
    df["x"] = range(len(df))

    # classify
    df["category"] = "neutral"
    df.loc[df["relative_fitness"] >  threshold, "category"] = "resistant"
    df.loc[df["relative_fitness"] < -threshold, "category"] = "sensitive"

    n_resistant = (df["category"] == "resistant").sum()
    n_sensitive  = (df["category"] == "sensitive").sum()
    n_neutral    = (df["category"] == "neutral").sum()

    fig, ax = plt.subplots(figsize=(14, 7))

    # neutral genes — small dark dots (background)
    neutral   = df[df["category"] == "neutral"]
    resistant = df[df["category"] == "resistant"]
    sensitive = df[df["category"] == "sensitive"]

    ax.scatter(neutral["x"],   neutral["relative_fitness"],
               c="#333333", s=5, alpha=0.35, linewidths=0, zorder=1,
               label=f"Neutral  (n = {n_neutral:,})")
    ax.scatter(resistant["x"], resistant["relative_fitness"],
               c="tomato", s=20, alpha=0.85, linewidths=0, zorder=2,
               label=f"Resistant  (n = {n_resistant:,})")
    ax.scatter(sensitive["x"], sensitive["relative_fitness"],
               c="steelblue", s=20, alpha=0.85, linewidths=0, zorder=2,
               label=f"Sensitive  (n = {n_sensitive:,})")

    # zero line only (no threshold lines — keeps plot clean like reference)
    ax.axhline(0, color="black", linewidth=1.5, linestyle="-", zorder=0)

    # label top hits
    half_n = max(1, top_n // 2)
    to_label = pd.concat([
        resistant.nlargest(half_n,  "relative_fitness"),
        sensitive.nsmallest(half_n, "relative_fitness")
    ])

    for _, row in to_label.iterrows():
        ax.annotate(
            row["label"],
            xy=(row["x"], row["relative_fitness"]),
            xytext=(0, 5), textcoords="offset points",
            fontsize=7, ha="center", va="bottom", color="black",
            arrowprops=dict(arrowstyle="-", color="gray", lw=0.4)
        )

    ax.set_xlabel("Genes", fontsize=11)
    ax.set_xticks([])   # too many genes to label x-axis ticks
    ax.set_ylabel("Fitness score  (Z-score)", fontsize=11)
    ax.set_title(
        f"Relative fitness  (|Z| ≥ {threshold} threshold)\n"
        f"Resistant: {n_resistant:,}   |   Neutral: {n_neutral:,}   |   Sensitive: {n_sensitive:,}",
        fontsize=12
    )
    ax.legend(fontsize=9, loc="upper left", framealpha=0.7)

    plt.tight_layout()
    out = plots_dir / "7_fitness_hits.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"      Saved: {out.name}")


# ─────────────────────────────────────────────────────────────────────────────
# MAIN — wire everything together
# ─────────────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    output_dir = Path(args.output)
    plots_dir  = output_dir          # plots saved alongside CSV files, no subfolder
    plots_dir.mkdir(parents=True, exist_ok=True)

    all_sample_cols = args.controls + args.treatments

    print("=" * 60)
    print("  Bar-seq downstream analysis")
    print(f"  Counts:     {args.counts}")
    print(f"  Controls:   {args.controls}")
    print(f"  Treatments: {args.treatments}")
    print(f"  Output:     {output_dir}")
    print("=" * 60)

    # 1 — load and clean
    print("\n[1/12] Loading and cleaning count table ...")
    df = load_and_clean(args.counts, all_sample_cols)

    # 2 — aggregate multiple loci per gene into one value per tag type
    print("\n[2/12] Aggregating loci per gene ...")
    agg = aggregate_by_tag(df, all_sample_cols)
    print(f"       {len(agg)} (gene, tag_type) pairs across "
          f"{agg['gene'].nunique()} genes")

    # 3 — plot uptag vs downtag correlation
    print("\n[3/12] Plotting uptag vs downtag correlation ...")
    plot_uptag_downtag_correlation(agg, all_sample_cols, plots_dir)

    # 4 — compute rCV and select best tag
    print("\n[4/12] Computing rCV and selecting best tag per gene ...")
    best = select_best_tag(agg, args.controls, all_sample_cols, args.rcv_max)

    # 5 — filter absent / low-count strains
    print(f"\n[5/12] Filtering absent strains (min counts = {args.min_counts}) ...")
    best = filter_absent_strains(best, args.controls, args.min_counts, plots_dir)

    # 6 — plot rCV distribution and best tag summary
    print("\n[6/12] Plotting rCV distribution and best tag summary ...")
    plot_rcv_and_best_tag(best, plots_dir)

    # 7 — quantile normalize counts
    print("\n[7/12] Quantile normalizing counts (Smith et al. 2009) ...")
    norm_df = quantile_normalize(best, all_sample_cols)
    print(f"       Done — {len(all_sample_cols)} samples normalized")

    # 8 — background clamping
    print("\n[8/12] Applying background floor clamp (Costanzo et al. 2010) ...")
    norm_df = apply_background_clamp(norm_df, all_sample_cols, args.controls)

    # 9 — per-gene MAD scaling
    print("\n[9/12] Scaling tags to uniform variability across controls (Costanzo et al. 2010) ...")
    norm_df = scale_by_mad(norm_df, args.controls, all_sample_cols)

    # 10 — compute raw log2 relative fitness
    print("\n[10/12] Computing log2 relative fitness scores ...")
    result = compute_relative_fitness(norm_df, args.controls, args.treatments)

    # 11 — Z-score standardization
    print("\n[11/12] Standardizing to robust Z-scores (Costanzo et al. 2010) ...")
    result = standardize_fitness(result)
    print(f"        Median after standardization: {result['relative_fitness'].median():.4f}  (expect ~0)")

    # 12 — plots and save
    print("\n[12/12] Generating plots and saving results ...")

    annotation = None
    if args.annotation:
        print(f"\n        Loading gene annotation ...")
        annotation = load_annotation(args.annotation)

    plot_fitness_distribution(result, plots_dir)
    plot_fitness_hits(result, plots_dir, top_n=30, annotation=annotation)

    save_final_matrix(result, all_sample_cols, args.controls, args.treatments,
                      output_dir, annotation)

    print("\n" + "=" * 60)
    print("  Done.")
    print(f"  Results in: {output_dir}")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()
