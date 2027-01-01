#!/bin/bash
#$ -N network_sim                   # Job name
#$ -cwd                             # Execute from current working directory
#$ -pe openmp 4                     # Request CPU cores
#$ -l h_vmem=16G                    # Memory per core
#$ -o logs/simulation_$JOB_ID.log   # Stdout
#$ -e logs/simulation_$JOB_ID.err   # Stderr
#$ -V                               # Export env vars

##############################################################
# SGE Job Script for Network Interference Simulations
# (Aligned with latest test_server.R + probC config format)
#
# Key points:
#   - Use distC + probC (NOT paramsC)
#   - probC is ALWAYS a probability in [0,1]
#     * binom     -> paramsC = list(prob = probC)
#     * hypergeom -> paramsC = list(m = round(cluster_num * probC))
#   - Batch mode expects config columns: distC, probC (recommended)
#   - Single mode uses --distC and --probC
##############################################################

set -euo pipefail

mkdir -p logs

echo "=========================================="
echo "Job ID: ${JOB_ID:-NA}"
echo "Job Name: ${JOB_NAME:-NA}"
echo "Queue: ${QUEUE:-NA}"
echo "Node: $(hostname)"
echo "CPUs (NSLOTS): ${NSLOTS:-1}"
echo "Start Time: $(date)"
echo "Working directory: $(pwd)"
echo "=========================================="

# R user library
mkdir -p "$HOME/R/library"
export R_LIBS_USER="$HOME/R/library"

echo "Checking R packages..."
Rscript - <<'RSCRIPT'
required_packages <- c("optparse", "MASS", "Matrix", "cluster", "parallel", "RSpectra")
repos <- "https://cloud.r-project.org/"

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat(sprintf("Installing missing package: %s\n", pkg))
    install.packages(pkg, repos = repos, lib = Sys.getenv("R_LIBS_USER"))
  } else {
    cat(sprintf("Package %s is already installed\n", pkg))
  }
}
cat("All required packages are installed!\n")
RSCRIPT

export OMP_NUM_THREADS="${NSLOTS:-1}"

echo "Starting simulation..."

# -------- Defaults (can override via qsub -v ...) ----------
N="${N:-500}"
NSIMS="${NSIMS:-1000}"
PROB1="${PROB1:-0.5}"
PROB0="${PROB0:-0.2}"

# Cluster assignment model:
# distC: "binom" or "hypergeom"
# probC: ALWAYS probability in [0,1]
DISTC="${DISTC:-binom}"
PROBC="${PROBC:-0.7}"

SEED="${SEED:-123}"

ERDOS_PROP="${ERDOS_PROP:-0.2}"
CLUSTER_REGIME="${CLUSTER_REGIME:-0.666667}"

CHECKPOINT_FREQ="${CHECKPOINT_FREQ:-100}"
OUTPUT_PREFIX="${OUTPUT_PREFIX:-results_${JOB_ID:-local}}"

# optional resume from checkpoint
RESUME_FILE="${RESUME_FILE:-}"             # e.g. "results_123_checkpoint.rds"

# batch mode
BATCH_MODE="${BATCH_MODE:-0}"
CONFIG_FILE="${CONFIG_FILE:-config.csv}"   # CSV with header, includes distC + probC recommended

# variance estimator: 0 -> HAC (default), 1 -> Neyman jackknife (only takes effect
# when distC=hypergeom AND weight_method_main != Radon_Nykodim; otherwise falls back to HAC)
USE_JACKKNIFE="${USE_JACKKNIFE:-0}"

# variance estimator: bias correction under complete randomization.
# 0 -> plain HAC (default), 1 -> bias-corrected HAC (Sigma_1^bc = Sigma_1 - M_hat).
USE_BIAS_CORRECTION="${USE_BIAS_CORRECTION:-0}"

# -----------------------------------------------------------

EXIT_CODE=0

if [ "$BATCH_MODE" -eq 1 ]; then
  echo "Running in BATCH MODE with config file: $CONFIG_FILE"

  CMD=(Rscript test_server.R
      --config="$CONFIG_FILE"
      --batch_mode
      --ncores="${NSLOTS:-1}"
      --output="$OUTPUT_PREFIX"
      --checkpoint_freq="$CHECKPOINT_FREQ"
      --use_jackknife="$USE_JACKKNIFE"
      --use_bias_correction="$USE_BIAS_CORRECTION"
      --verbose)

  if [ -n "$RESUME_FILE" ]; then
    CMD+=(--resume="$RESUME_FILE")
  fi

  echo "Command: ${CMD[*]}"
  "${CMD[@]}"
  EXIT_CODE=$?

else
  echo "Running in SINGLE MODE"

  CMD=(Rscript test_server.R
      --n="$N"
      --n_sims="$NSIMS"
      --prob1="$PROB1"
      --prob0="$PROB0"
      --distC="$DISTC"
      --probC="$PROBC"
      --seed="$SEED"
      --erdos_prop="$ERDOS_PROP"
      --cluster_regime="$CLUSTER_REGIME"
      --ncores="${NSLOTS:-1}"
      --output="$OUTPUT_PREFIX"
      --checkpoint_freq="$CHECKPOINT_FREQ"
      --use_jackknife="$USE_JACKKNIFE"
      --use_bias_correction="$USE_BIAS_CORRECTION"
      --verbose)

  if [ -n "$RESUME_FILE" ]; then
    CMD+=(--resume="$RESUME_FILE")
  fi

  echo "Command: ${CMD[*]}"
  "${CMD[@]}"
  EXIT_CODE=$?
fi

##############################################
# Collect summaries
##############################################
if [ "$EXIT_CODE" -eq 0 ]; then
  echo "Collecting summaries for this job..."

  if [ "$BATCH_MODE" -eq 1 ]; then
    Rscript collect_summaries_sge.R \
      --config_file "$CONFIG_FILE" \
      --output_prefix "$OUTPUT_PREFIX" \
      --out "${OUTPUT_PREFIX}_accuracy_summaries.txt" \
      --out_profile "${OUTPUT_PREFIX}_computation_summaries.txt" \
      --strict
  else
    echo "SINGLE MODE: skipping collect_summaries_sge.R because config_file may be absent/mismatched."
    echo "If you want collection in SINGLE MODE, generate a one-row config and pass it to the collector."
  fi

  COLLECT_EXIT_CODE=$?
  if [ "${COLLECT_EXIT_CODE:-0}" -ne 0 ]; then
    echo "Summary collection failed with error code ${COLLECT_EXIT_CODE:-NA}"
    EXIT_CODE=${COLLECT_EXIT_CODE:-1}
  else
    echo "Summary collection finished."
  fi
else
  echo "Skip summary collection due to simulation failure (EXIT_CODE=$EXIT_CODE)."
fi

if [ "$EXIT_CODE" -eq 0 ]; then
  echo "Simulation completed successfully!"
else
  echo "Simulation failed with error code $EXIT_CODE"
fi

echo "=========================================="
echo "End Time: $(date)"
echo "=========================================="

exit "$EXIT_CODE"
