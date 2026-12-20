#!/usr/bin/env bash
# Deploy & run a 10-15 minute CPU scalability pilot on a GCP c4-highcpu Spot VM
# (Intel Emerald Rapids, hard 30-min auto-delete safety cap).
#
# Usage:
#   bash cluster/gcp_c4_pilot.sh
#   MACHINE_TYPE=c4-highcpu-96 CORES_SWEEP=1,4,16,48,96 bash cluster/gcp_c4_pilot.sh
set -euo pipefail

export PATH="$HOME/google-cloud-sdk/bin:$PATH"

VM_NAME="${VM_NAME:-pisot-c4-pilot}"
ZONE="${ZONE:-us-central1-a}"
MACHINE_TYPE="${MACHINE_TYPE:-c4-highcpu-96}"
CORES_SWEEP="${CORES_SWEEP:-1,4,16,48,96}"
CLUSTER_CORES="${CLUSTER_CORES:-96}"
REPO_URL="${REPO_URL:-https://github.com/d-day/pisot-search.git}"
COST_PER_VCPU_HR="${COST_PER_VCPU_HR:-0.010}"
MAX_BUDGET_USD="${MAX_BUDGET_USD:-2}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MAX_DURATION="$(python3 "$SCRIPT_DIR/gcp_budget_guard.py" --calc --machine-type "$MACHINE_TYPE" --budget-usd "$MAX_BUDGET_USD")"

# Ensure non-interactive gcloud SSH key exists (prevents interactive keygen prompt)
mkdir -p "$HOME/.ssh" && chmod 700 "$HOME/.ssh"
if [ ! -f "$HOME/.ssh/google_compute_engine" ]; then
  ssh-keygen -t rsa -b 2048 -f "$HOME/.ssh/google_compute_engine" -N "" -q
fi

if gcloud compute instances describe "$VM_NAME" --zone="$ZONE" --quiet >/dev/null 2>&1; then
  echo "=== Reusing existing running VM: $VM_NAME in $ZONE ==="
else
  echo "=== Launching GCP Spot VM: $VM_NAME ($MACHINE_TYPE in $ZONE, budget=\$$MAX_BUDGET_USD -> auto-delete <= $MAX_DURATION) ==="
  gcloud compute instances create "$VM_NAME" \
    --zone="$ZONE" \
    --machine-type="$MACHINE_TYPE" \
    --provisioning-model=SPOT \
    --instance-termination-action=DELETE \
    --max-run-duration="$MAX_DURATION" \
    --image-family=ubuntu-2404-lts-amd64 \
    --image-project=ubuntu-os-cloud \
    --boot-disk-size=30GB \
    --boot-disk-type=hyperdisk-balanced \
    --quiet
  echo "=== Waiting 30s for VM SSH ==="
  sleep 30
fi

echo "=== Cloning repo, building enum_q (-O3 -march=native), and running pilot ==="
gcloud compute ssh "$VM_NAME" --zone="$ZONE" --quiet --command="
set -euo pipefail
which gcc >/dev/null 2>&1 || (sudo apt-get update -qq && sudo apt-get install -y -qq gcc git python3 python3-pip >/dev/null)
python3 -c 'import sympy, mpmath' 2>/dev/null || pip3 install --break-system-packages -q sympy mpmath
rm -rf ~/pisot-search
git clone --depth 1 '$REPO_URL' ~/pisot-search
cd ~/pisot-search
bash cluster/build_linux.sh
lscpu | grep -E 'Model name|CPU\(s\)|Thread|Core'
python3 cluster/pilot_bench.py \
  --cores '$CORES_SWEEP' \
  --high-t-sample 15,16,17 \
  --sample-sec 60 \
  --cluster-cores '$CLUSTER_CORES' \
  --cost-per-core-hour '$COST_PER_VCPU_HR'
"

echo "=== Copying pilot JSON report back locally ==="
mkdir -p "$SCRIPT_DIR/pilot_results"
gcloud compute scp "$VM_NAME:~/pisot-search/cluster/pilot_results/pilot_*.json" "$SCRIPT_DIR/pilot_results/" --zone="$ZONE" --quiet

echo "=== Deleting Spot VM immediately to minimize spend ==="
gcloud compute instances delete "$VM_NAME" --zone="$ZONE" --quiet
echo "=== Pilot complete! Report saved in $SCRIPT_DIR/pilot_results/ ==="
