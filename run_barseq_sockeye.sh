#!/bin/bash
#SBATCH --job-name=barseq
#SBATCH --account=YOUR_ACCOUNT              # <-- replace with your HPC allocation account
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/path/to/scratch/barseq_%j.out   # <-- replace with your scratch path
#SBATCH --error=/path/to/scratch/barseq_%j.err    # <-- replace with your scratch path
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=your@email.com          # <-- replace with your email

# ─────────────────────────────────────────────────────────────────────────────
# Bar-seq pipeline — SLURM job script
#
# What this script does:
#   1. Activates the barseq conda environment (bwa, samtools, bedtools, python)
#   2. Runs barseq.py on all samples → counts.csv + QC plots
#   3. Runs analyze_counts.py for each experiment (edit blocks below as needed)
#
# Before running:
#   1. Copy the barseq-py/ folder to your scratch directory
#   2. Copy your gene annotation CSV to your scratch directory (optional)
#   3. Edit the paths and sample names below to match your setup
#   4. Submit with: sbatch run_barseq_sockeye.sh
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail   # exit on any error, treat unset variables as errors

echo "============================================================"
echo "  Bar-seq pipeline — $(date)"
echo "  Job ID: ${SLURM_JOB_ID}"
echo "  Node:   $(hostname)"
echo "============================================================"

# ── Paths — edit these to match your setup ───────────────────────────────────
SCRATCH="/path/to/scratch"                    # <-- your scratch directory
PIPELINE_DIR="${SCRATCH}/barseq-py"           # location of barseq.py and analyze_counts.py
DATA_DIR="/path/to/raw/fastq"                 # <-- directory containing your FASTQ.gz files
OUTPUT_DIR="${SCRATCH}/barseq_output"         # all results will be written here
ANNOTATION="${SCRATCH}/gene_annotation.csv"   # <-- path to annotation CSV (or "" to skip)

# ── Activate conda environment ───────────────────────────────────────────────
source "${HOME}/miniconda3/etc/profile.d/conda.sh"
conda activate barseq

echo ""
echo "Python: $(which python3)"
echo "BWA:    $(bwa 2>&1 | head -1)"
echo "SAM:    $(samtools --version | head -1)"
echo "BED:    $(bedtools --version)"
echo ""

# ─────────────────────────────────────────────────────────────────────────────
# STEP 1 — Align all samples and build count matrix
# ─────────────────────────────────────────────────────────────────────────────
echo "------------------------------------------------------------"
echo "STEP 1: Running barseq.py ..."
echo "------------------------------------------------------------"

python3 "${PIPELINE_DIR}/barseq.py" \
    --input   "${DATA_DIR}" \
    --output  "${OUTPUT_DIR}" \
    --threads 16

echo ""
echo "STEP 1 complete. counts.csv is in: ${OUTPUT_DIR}"

# ─────────────────────────────────────────────────────────────────────────────
# STEP 2 — Downstream analysis: experiment 1
#
# Edit --controls and --treatments to match your sample names.
# Sample names must match the column headers in counts.csv.
# Add more blocks below for additional experiments.
# ─────────────────────────────────────────────────────────────────────────────
echo "------------------------------------------------------------"
echo "STEP 2: Analyzing experiment 1 ..."
echo "------------------------------------------------------------"

python3 "${PIPELINE_DIR}/analyze_counts.py" \
    --counts      "${OUTPUT_DIR}/counts.csv" \
    --controls    ctrl1 ctrl2 ctrl3 ctrl4 \
    --treatments  trt1  trt2  trt3  trt4  \
    --output      "${OUTPUT_DIR}/analysis_exp1" \
    --annotation  "${ANNOTATION}" \
    --min-counts  5 \
    --rcv-max     1.0

echo ""
echo "STEP 2 complete. Results in: ${OUTPUT_DIR}/analysis_exp1"

# ── Add more experiments below if needed ─────────────────────────────────────
# echo "------------------------------------------------------------"
# echo "STEP 3: Analyzing experiment 2 ..."
# echo "------------------------------------------------------------"
#
# python3 "${PIPELINE_DIR}/analyze_counts.py" \
#     --counts      "${OUTPUT_DIR}/counts.csv" \
#     --controls    ctrl1 ctrl2 ctrl3 ctrl4 \
#     --treatments  trt5  trt6  trt7  trt8  \
#     --output      "${OUTPUT_DIR}/analysis_exp2" \
#     --annotation  "${ANNOTATION}" \
#     --min-counts  5 \
#     --rcv-max     1.0

echo ""
echo "============================================================"
echo "  All steps complete — $(date)"
echo "  Output: ${OUTPUT_DIR}"
echo "============================================================"
