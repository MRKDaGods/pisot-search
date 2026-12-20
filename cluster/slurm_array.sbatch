#!/bin/bash
#SBATCH --job-name=pisot-tr2
#SBATCH --array=0-7
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=slurm-pisot-%A_%a.out
#SBATCH --error=slurm-pisot-%A_%a.err

# Lock-free Slurm job-array runner for the Pisot trace -2 Stage-2 CPU pipeline.
# Each array task runs a disjoint deterministic shard (A1/B0 twins stay paired)
# and writes to its own JSONL file so there is zero lock contention on NFS/Lustre.
#
# Before submitting:
#   1. bash cluster/build_linux.sh
#   2. Adjust --array=0-(NUM_SHARDS-1) and NUM_SHARDS below to match.
#   3. sbatch cluster/slurm_array.sbatch
#
# After completion, merge all shards atomically:
#   cd muse-resume/pipeline
#   python3 merge_results.py -o q_search_results.jsonl q_search_results.jsonl results_shard_*.jsonl

set -euo pipefail

NUM_SHARDS="${NUM_SHARDS:-8}"
SHARD_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID not set}"
WORKERS="${SLURM_CPUS_PER_TASK:-16}"
WINDOW="$((WORKERS + 2))"
CAPS_MODE="${CAPS_MODE:-certified}"
SUB_TIMEOUT="${SUB_TIMEOUT:-120}"
T_MIN="${T_MIN:-1}"
T_MAX="${T_MAX:-17}"

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
PIPE_DIR="$REPO_ROOT/muse-resume/pipeline"
RESULTS_OUT="$PIPE_DIR/results_shard_${SHARD_ID}of${NUM_SHARDS}.jsonl"

# Pre-seed shard results file with existing consolidated completions so already-done tasks are skipped
if [ ! -f "$RESULTS_OUT" ] && [ -f "$PIPE_DIR/q_search_results.jsonl" ]; then
  cp "$PIPE_DIR/q_search_results.jsonl" "$RESULTS_OUT"
fi

echo "[$(date -Is)] Host=$(hostname) Shard=${SHARD_ID}/${NUM_SHARDS} Workers=${WORKERS} Caps=${CAPS_MODE}"
cd "$PIPE_DIR"

python3 worker.py \
  --t-min "$T_MIN" \
  --t-max "$T_MAX" \
  --caps-mode "$CAPS_MODE" \
  --workers "$WORKERS" \
  --window "$WINDOW" \
  --sub-timeout "$SUB_TIMEOUT" \
  --shard "${SHARD_ID}/${NUM_SHARDS}" \
  --results-file "$RESULTS_OUT"

echo "[$(date -Is)] Shard ${SHARD_ID}/${NUM_SHARDS} finished cleanly."
