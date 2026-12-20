#!/usr/bin/env bash
# Fast 4-minute GCP v0.4.1 calibration pilot (tries c4-highcpu-96, falls back to c4-highcpu-32 if global quota < 96).
set -euo pipefail
export PATH="$HOME/google-cloud-sdk/bin:$PATH"

VM_NAME="${VM_NAME:-pisot-v041-pilot}"
ZONE="${ZONE:-us-central1-a}"
REPO_URL="${REPO_URL:-https://github.com/d-day/pisot-search.git}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

mkdir -p "$HOME/.ssh" && chmod 700 "$HOME/.ssh"
if [ ! -f "$HOME/.ssh/google_compute_engine" ]; then
  ssh-keygen -t rsa -b 2048 -f "$HOME/.ssh/google_compute_engine" -N "" -q
fi

MACHINE_TYPE="c4-highcpu-96"
CORES_SWEEP="1,16,48,96"
echo "=== Attempting $MACHINE_TYPE Spot (auto-delete <= 25m) ==="
if ! gcloud compute instances create "$VM_NAME" \
  --zone="$ZONE" --machine-type="$MACHINE_TYPE" \
  --provisioning-model=SPOT --instance-termination-action=DELETE \
  --max-run-duration=25m \
  --image-family=ubuntu-2404-lts-amd64 --image-project=ubuntu-os-cloud \
  --boot-disk-size=30GB --boot-disk-type=hyperdisk-balanced --quiet 2>/tmp/gcp_create.err; then
  cat /tmp/gcp_create.err
  MACHINE_TYPE="c4-highcpu-32"
  CORES_SWEEP="1,8,16,32"
  echo "=== Falling back to $MACHINE_TYPE Spot (same Emerald Rapids silicon, auto-delete <= 25m) ==="
  gcloud compute instances create "$VM_NAME" \
    --zone="$ZONE" --machine-type="$MACHINE_TYPE" \
    --provisioning-model=SPOT --instance-termination-action=DELETE \
    --max-run-duration=25m \
    --image-family=ubuntu-2404-lts-amd64 --image-project=ubuntu-os-cloud \
    --boot-disk-size=30GB --boot-disk-type=hyperdisk-balanced --quiet
fi

echo "=== Waiting 30s for SSH on $VM_NAME ($MACHINE_TYPE) ==="
sleep 30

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
  --skip-worker \
  --cores '$CORES_SWEEP' \
  --high-t-sample 12,13,15,16,17 \
  --sample-sec 20 \
  --cluster-cores 96 \
  --cost-per-core-hour 0.010
"

mkdir -p "$SCRIPT_DIR/pilot_results"
gcloud compute scp "$VM_NAME:~/pisot-search/cluster/pilot_results/pilot_*.json" "$SCRIPT_DIR/pilot_results/" --zone="$ZONE" --quiet
echo "=== Deleting Spot VM $VM_NAME ==="
gcloud compute instances delete "$VM_NAME" --zone="$ZONE" --quiet
gcloud compute instances list
