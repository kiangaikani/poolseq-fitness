#!/usr/bin/env python3
"""
barseq.py — Bar-seq analysis pipeline

Processes Illumina FASTQ files from a Bar-seq experiment:
  1. Finds R1 FASTQ.gz files in the input directory
  2. Decompresses them in parallel
  3. Aligns each sample to the barcode reference genome with BWA
  4. Filters by mapping quality and counts reads per barcode (bedtools)
  5. Merges all samples into a single count table
  6. Converts internal tag IDs to gene names
  7. Saves count matrix as CSV
  8. Generates QC plots

Usage:
    python3 barseq.py --input /path/to/fastq_dir --output /path/to/output
    python3 barseq.py --help
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns


# ─────────────────────────────────────────────────────────────────────────────
# CONFIGURATION — defaults, can be overridden via CLI arguments
# ─────────────────────────────────────────────────────────────────────────────

SCRIPT_DIR   = Path(__file__).parent
GENOME_DIR   = SCRIPT_DIR / "genome_files"
BASIC_DIR    = SCRIPT_DIR / "basic_files"
GENOME_NAME  = "tag4_brief9_uix_dix_genome_r1"
TAGS_RDS     = BASIC_DIR / "tags_conversion_vec.rds"
DEFAULT_QUAL = 30
DEFAULT_THREADS = 4


# ─────────────────────────────────────────────────────────────────────────────
# STEP 0 — Argument parsing
# ─────────────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="Bar-seq pipeline: FASTQ → barcode count matrix + QC plots"
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="Directory containing FASTQ.gz files (searched recursively for *_1.fq.gz or *_R1*.fastq.gz)"
    )
    parser.add_argument(
        "-o", "--output", default="output",
        help="Output directory (default: ./output)"
    )
    parser.add_argument(
        "-g", "--genome", default=str(GENOME_DIR / (GENOME_NAME + ".fa")),
        help="Path to BWA-indexed reference genome FASTA"
    )
    parser.add_argument(
        "-b", "--bed", default=str(GENOME_DIR / (GENOME_NAME + ".bed")),
        help="Path to BED file matching the reference genome"
    )
    parser.add_argument(
        "-t", "--tags", default=str(TAGS_RDS),
        help="Path to tags_conversion_vec.rds (R file mapping tag IDs to gene names)"
    )
    parser.add_argument(
        "-q", "--quality", type=int, default=DEFAULT_QUAL,
        help=f"BWA mapping quality cutoff (default: {DEFAULT_QUAL})"
    )
    parser.add_argument(
        "-n", "--threads", type=int, default=DEFAULT_THREADS,
        help=f"Number of parallel threads for alignment (default: {DEFAULT_THREADS})"
    )
    return parser.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# STEP 1 — Locate R1 FASTQ.gz files in the input directory
# ─────────────────────────────────────────────────────────────────────────────

def find_r1_files(input_dir: Path) -> list:
    """
    Recursively find R1 FASTQ.gz files.
    Matches both *_1.fq.gz and *_R1*.fastq.gz naming conventions.
    """
    patterns = ["**/*_1.fq.gz", "**/*_R1*.fastq.gz", "**/*_R1*.fq.gz"]
    found = []
    for pattern in patterns:
        found.extend(input_dir.glob(pattern))

    if not found:
        sys.exit(f"[ERROR] No R1 FASTQ.gz files found in {input_dir}")

    # deduplicate and sort
    found = sorted(set(found))

    print(f"\n[1/6] Found {len(found)} sample(s):")
    for f in found:
        print(f"      {f.name}")
    return found


# ─────────────────────────────────────────────────────────────────────────────
# STEP 2 — Decompress FASTQ.gz files into a working directory
# ─────────────────────────────────────────────────────────────────────────────

def decompress_file(gz_path: Path, out_dir: Path):
    """
    Decompress a single .fq.gz file to out_dir.
    Returns the output path, or None if the file is incomplete/corrupt.
    """
    out_name = gz_path.stem  # strips .gz, keeps .fq
    out_path = out_dir / out_name

    try:
        with gzip.open(gz_path, "rb") as f_in, open(out_path, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
        return out_path
    except EOFError:
        print(f"[WARNING] Skipping {gz_path.name} — file appears incomplete (still downloading?)")
        out_path.unlink(missing_ok=True)
        return None


def decompress_all(r1_files: list, fastq_dir: Path, threads: int) -> list:
    """Decompress all R1 files in parallel using ThreadPoolExecutor."""
    fastq_dir.mkdir(parents=True, exist_ok=True)
    decompressed = []

    print(f"\n[2/6] Decompressing {len(r1_files)} file(s) into {fastq_dir} ...")

    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {executor.submit(decompress_file, f, fastq_dir): f for f in r1_files}
        for future in as_completed(futures):
            result = future.result()
            if result is not None:
                decompressed.append(result)
                print(f"      Decompressed: {result.name}")

    if not decompressed:
        sys.exit("[ERROR] No files could be decompressed.")

    return decompressed


# ─────────────────────────────────────────────────────────────────────────────
# STEP 3 — Align with BWA, filter by quality, count reads per barcode
# ─────────────────────────────────────────────────────────────────────────────

def check_tool(name: str) -> str:
    """Verify that an external tool is available and return its full path."""
    path = shutil.which(name)
    if path is None:
        sys.exit(f"[ERROR] '{name}' not found. Please install it (e.g. brew install {name}).")
    return path


def align_and_count(fastq: Path, genome_fa: str, bed: str, quality: int,
                    counts_dir: Path, bwa: str, samtools: str, bedtools: str) -> Path:
    """
    For a single FASTQ file:
      bwa mem → samtools sort + quality filter → bedtools coverage → counts .txt
    Returns the path to the counts file.
    """
    stem = fastq.stem.replace(".fq", "").replace(".fastq", "")
    sam       = counts_dir / f"{stem}.sam"
    bam       = counts_dir / f"{stem}.bam"
    sorted_bam= counts_dir / f"{stem}.sorted.bam"
    filt_bam  = counts_dir / f"{stem}.q{quality}.bam"
    counts_txt= counts_dir / f"{stem}.q{quality}_counts.txt"

    # Align reads to the barcode reference genome
    with open(sam, "w") as sam_out:
        subprocess.run(
            [bwa, "mem", "-t", "4", genome_fa, str(fastq)],
            stdout=sam_out, stderr=subprocess.DEVNULL, check=True
        )

    # Convert SAM → BAM
    subprocess.run(
        [samtools, "view", "-b", "-o", str(bam), str(sam)],
        check=True, stderr=subprocess.DEVNULL
    )

    # Sort BAM
    subprocess.run(
        [samtools, "sort", "-O", "bam", "-o", str(sorted_bam), str(bam)],
        check=True, stderr=subprocess.DEVNULL
    )

    # Filter by mapping quality
    subprocess.run(
        [samtools, "view", f"-q{quality}", "-h", "-b", "-o", str(filt_bam), str(sorted_bam)],
        check=True, stderr=subprocess.DEVNULL
    )

    # Index the filtered BAM
    subprocess.run(
        [samtools, "index", str(filt_bam)],
        check=True, stderr=subprocess.DEVNULL
    )

    # Count reads per barcode region using bedtools coverage
    with open(counts_txt, "w") as counts_out:
        subprocess.run(
            [bedtools, "coverage", "-a", bed, "-b", str(filt_bam), "-s"],
            stdout=counts_out, stderr=subprocess.DEVNULL, check=True
        )

    # Clean up large intermediate files to save disk space
    for f in [sam, bam, sorted_bam, filt_bam, Path(str(filt_bam) + ".bai")]:
        f.unlink(missing_ok=True)

    return counts_txt


def align_all(fastq_files: list, genome_fa: str, bed: str, quality: int,
              counts_dir: Path, threads: int) -> list:
    """Align all samples in parallel."""
    counts_dir.mkdir(parents=True, exist_ok=True)

    bwa      = check_tool("bwa")
    samtools = check_tool("samtools")
    bedtools = check_tool("bedtools")

    print(f"\n[3/6] Aligning {len(fastq_files)} sample(s) (quality cutoff: Q{quality}) ...")

    count_files = []
    with ThreadPoolExecutor(max_workers=threads) as executor:
        futures = {
            executor.submit(align_and_count, fq, genome_fa, bed, quality,
                            counts_dir, bwa, samtools, bedtools): fq
            for fq in fastq_files
        }
        for future in as_completed(futures):
            result = future.result()
            count_files.append(result)
            print(f"      Aligned: {futures[future].name}")

    return count_files


# ─────────────────────────────────────────────────────────────────────────────
# STEP 4 — Parse bedtools coverage output → per-sample count Series
# ─────────────────────────────────────────────────────────────────────────────

def parse_counts(counts_txt: Path, quality: int) -> pd.Series:
    """
    Read a bedtools coverage file and return a Series of read counts
    indexed by tag ID (e.g. 'YDL227C::chr4_3:uptag_1').

    bedtools coverage -a bed -b bam columns:
      0: chrom (tag ID), 1: start, 2: end, 3: name, 4: score, 5: strand,
      6: count (reads overlapping), 7: bases covered, 8: length, 9: fraction
    """
    df = pd.read_csv(
        counts_txt, sep="\t", header=None,
        names=["tag_id", "start", "end", "name", "score", "strand",
               "count", "bases_covered", "length", "fraction"]
    )

    # extract sample name from filename  e.g. "a1_CKDL..._1.q30" → "a1"
    sample_name = counts_txt.name.split("_")[0]

    series = df.set_index("tag_id")["count"]
    series.name = sample_name
    return series


# ─────────────────────────────────────────────────────────────────────────────
# STEP 5 — Load tag ID → gene name conversion from the RDS file
# ─────────────────────────────────────────────────────────────────────────────

def load_tags_conversion(rds_path: str) -> dict:
    """
    Read tags_conversion_vec.rds using R (subprocess) and return a
    Python dict mapping internal tag IDs to gene/strain names.
    Falls back to an empty dict if R or the file is unavailable.
    """
    if not Path(rds_path).exists():
        print(f"[WARNING] Tags file not found: {rds_path} — using raw tag IDs")
        return {}

    r_cmd = (
        f"v <- readRDS('{rds_path}'); "
        "cat(paste(names(v), v, sep='\\t', collapse='\\n'), '\\n')"
    )

    result = subprocess.run(
        ["R", "--vanilla", "--quiet", "-e", r_cmd],
        capture_output=True, text=True
    )

    if result.returncode != 0:
        print("[WARNING] R call failed — using raw tag IDs")
        return {}

    tags = {}
    for line in result.stdout.strip().splitlines():
        parts = line.strip().split("\t")
        if len(parts) == 2:
            tags[parts[0]] = parts[1]

    return tags


# ─────────────────────────────────────────────────────────────────────────────
# STEP 6 — Merge all samples into one count matrix
# ─────────────────────────────────────────────────────────────────────────────

def build_count_matrix(count_files: list, quality: int, tags: dict) -> pd.DataFrame:
    """
    Merge per-sample count Series into one DataFrame.
    Rows = barcodes, columns = samples.
    Adds a 'gene' column extracted from the tag ID (everything before '::').
    Optionally adds a 'gene_name' column from the tags conversion dict.
    """
    print(f"\n[4/6] Building count matrix ...")

    series_list = [parse_counts(f, quality) for f in count_files]
    counts = pd.concat(series_list, axis=1).fillna(0).astype(int)

    # sort sample columns so replicates of the same timepoint are adjacent
    # e.g. a3,b3,c3,d3 | a4,b4,c4,d4 | a7,b7,c7,d7 | a10,b10,c10,d10
    meta_cols = [c for c in ["gene", "tag_type", "gene_name"] if c in counts.columns]
    sample_cols = [c for c in counts.columns if c not in meta_cols]

    def _sample_sort_key(name):
        m = re.match(r"([a-zA-Z]+)(\d+)", name)
        return (int(m.group(2)), m.group(1)) if m else (0, name)

    sample_cols_sorted = sorted(sample_cols, key=_sample_sort_key)
    counts = counts[meta_cols + sample_cols_sorted]

    # extract gene name from tag ID (e.g. 'YDL227C::chr4_3:uptag_1' → 'YDL227C')
    counts.index.name = "tag_id"
    counts.insert(0, "gene", counts.index.str.split("::").str[0])

    # extract tag type: uptag or downtag
    counts.insert(1, "tag_type",
                  counts.index.str.extract(r":(uptag|downtag)", expand=False))

    # optionally map to human-readable names from the RDS
    if tags:
        # strip trailing _\d+ from tag_id to match tags_vec keys
        base_ids = counts.index.str.replace(r"_\d+$", "", regex=True)
        counts.insert(2, "gene_name", base_ids.map(tags).fillna("unknown"))

    print(f"      {len(counts)} barcodes × {len(series_list)} samples")
    return counts


# ─────────────────────────────────────────────────────────────────────────────
# STEP 7 — Generate QC plots
# ─────────────────────────────────────────────────────────────────────────────

def make_plots(counts: pd.DataFrame, plots_dir: Path):
    """
    Generate three QC plots:
      1. Total mapped reads per sample (bar chart)
      2. Barcode count distribution per sample (boxplot)
      3. Sample-to-sample Pearson correlation heatmap
    """
    plots_dir.mkdir(parents=True, exist_ok=True)

    # identify numeric sample columns (exclude metadata columns)
    meta_cols = {"gene", "tag_type", "gene_name"}
    sample_cols = [c for c in counts.columns if c not in meta_cols]
    data = counts[sample_cols]

    # ── Plot 1: Total mapped reads per sample ────────────────────────────────
    totals = data.sum()
    fig, ax = plt.subplots(figsize=(max(6, len(sample_cols) * 0.8), 5))
    ax.bar(totals.index, totals.values, color="steelblue", edgecolor="white")
    ax.set_xlabel("Sample")
    ax.set_ylabel("Total mapped reads")
    ax.set_title("Total mapped reads per sample")
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    out1 = plots_dir / "1_total_reads_per_sample.png"
    fig.savefig(out1, dpi=150)
    plt.close(fig)
    print(f"      Saved: {out1.name}")

    # ── Plot 2: Barcode count distribution per sample (boxplot) ──────────────
    # log1p transform so low counts don't collapse the scale
    log_data = data.apply(lambda col: col[col > 0]).apply(
        lambda col: col.dropna()
    )
    fig, ax = plt.subplots(figsize=(max(6, len(sample_cols) * 0.8), 5))
    log_data_vals = [data[col][data[col] > 0].values for col in sample_cols]
    ax.boxplot(log_data_vals, tick_labels=sample_cols, patch_artist=True,
               boxprops=dict(facecolor="steelblue", alpha=0.6))
    ax.set_yscale("log")
    ax.set_xlabel("Sample")
    ax.set_ylabel("Read count (log scale, zeros excluded)")
    ax.set_title("Barcode count distribution per sample")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    out2 = plots_dir / "2_count_distribution.png"
    fig.savefig(out2, dpi=150)
    plt.close(fig)
    print(f"      Saved: {out2.name}")

    # ── Plot 3: Sample-to-sample Pearson correlation heatmap ─────────────────
    corr = data.corr(method="pearson")
    fig, ax = plt.subplots(figsize=(max(5, len(sample_cols)), max(4, len(sample_cols))))
    sns.heatmap(
        corr, annot=True, fmt=".2f", cmap="coolwarm",
        vmin=-1, vmax=1, square=True, ax=ax,
        linewidths=0.5, annot_kws={"size": 10}
    )
    ax.set_title("Sample-to-sample Pearson correlation")
    plt.tight_layout()
    out3 = plots_dir / "3_sample_correlation_heatmap.png"
    fig.savefig(out3, dpi=150)
    plt.close(fig)
    print(f"      Saved: {out3.name}")


# ─────────────────────────────────────────────────────────────────────────────
# STEP 8 — Save outputs
# ─────────────────────────────────────────────────────────────────────────────

def save_outputs(counts: pd.DataFrame, output_dir: Path, args):
    """Save the count matrix and a run log to the output directory."""
    output_dir.mkdir(parents=True, exist_ok=True)

    # main count matrix
    counts_csv = output_dir / "counts.csv"
    counts.to_csv(counts_csv)
    print(f"\n[5/6] Count matrix saved: {counts_csv}")

    # run log with metadata
    meta_cols = {"gene", "tag_type", "gene_name"}
    sample_cols = [c for c in counts.columns if c not in meta_cols]
    log = pd.DataFrame({
        "run_date":   [datetime.now().strftime("%Y-%m-%d %H:%M")],
        "input_dir":  [str(args.input)],
        "genome":     [args.genome],
        "quality":    [args.quality],
        "n_barcodes": [len(counts)],
        "n_samples":  [len(sample_cols)],
        "samples":    [", ".join(sample_cols)],
    })
    log_csv = output_dir / "run_log.csv"
    log.to_csv(log_csv, index=False)
    print(f"      Run log saved:    {log_csv}")


# ─────────────────────────────────────────────────────────────────────────────
# MAIN — wire everything together
# ─────────────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    input_dir  = Path(args.input).resolve()
    output_dir = Path(args.output).resolve()
    plots_dir  = output_dir / "plots"

    # working directories (cleaned up after run)
    work_dir   = output_dir / "_tmp"
    fastq_dir  = work_dir / "fastq"
    counts_dir = work_dir / "counts"

    print("=" * 60)
    print("  Bar-seq pipeline")
    print(f"  Input:   {input_dir}")
    print(f"  Output:  {output_dir}")
    print(f"  Genome:  {args.genome}")
    print(f"  Quality: Q{args.quality}")
    print(f"  Threads: {args.threads}")
    print("=" * 60)

    # 1 — find R1 files
    r1_files = find_r1_files(input_dir)

    # 2 — decompress
    fastq_files = decompress_all(r1_files, fastq_dir, args.threads)

    # 3 — align and count
    count_files = align_all(fastq_files, args.genome, args.bed,
                            args.quality, counts_dir, args.threads)

    # 4 — load tag name conversion (optional, won't fail if missing)
    tags = load_tags_conversion(args.tags)

    # 5 — build count matrix
    counts = build_count_matrix(count_files, args.quality, tags)

    # 6 — save count matrix + run log
    save_outputs(counts, output_dir, args)

    # 7 — generate QC plots
    print(f"\n[6/6] Generating QC plots ...")
    make_plots(counts, plots_dir)

    # clean up temporary working files
    shutil.rmtree(work_dir, ignore_errors=True)

    print("\n" + "=" * 60)
    print("  Done.")
    print(f"  Results in: {output_dir}")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()
