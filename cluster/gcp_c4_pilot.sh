#!/usr/bin/env bash
# Deploy & run a 10-15 minute CPU scalability pilot on a GCP c4-highcpu-96 Spot VM
# (96 vCPUs / 48 physical Emerald Rapids cores, 192 GB RAM, hard 30-min auto-delete).
#
# Prerequisites:
#   gcloud auth login
#   gcloud config set project <YOUR_GCP_PROJECT_ID>
#
# Usage:
#   bash cluster/gcp_c4_pilot.sh
#   ZONE=us-east1-b bash cluster/gcp_c4_pilot.sh
set -euo pipefail

VM_NAME="${VM_NAME:-pisot-c4-pilot}"
ZONE="${ZONE:-us-central1-a}"
MACHINE_TYPE="${MACHINE_TYPE:-c4-highcpu-96}"
REPO_URL="${REPO_URL:-https://github.com/d-day/pisot-search.git}"
COST_PER_VCPU_HR="${COST_PER_VCPU_HR:-0.010}"   # ~c4-highcpu-96 Spot rate (~$0.96/hr total)

echo "=== Launching GCP Spot VM: $VM_NAME ($MACHINE_TYPE in $ZONE, auto-delete <= 30m) ==="
gcloud compute instances create "$VM_NAME" \
  --zone="$ZONE" \
  --machine-type="$MACHINE_TYPE" \
  --provisioning-model=SPOT \
  --instance-termination-action=DELETE \
  --max-run-duration=30m \
  --image-family=ubuntu-2404-lts-amd64 \
  --image-project=ubuntu-os-cloud \
  --boot-disk-size=30GB \
  --boot-disk-type=hyperdisk-balanced \
  --metadata=startup-script='#!/bin/bash
set -euo pipefail
apt-get update -qq && apt-get install -y -qq gcc git python3 python3-pip >/dev/null
pip3 install --break-system-packages -q sympy mpmath
'

echo "=== Waiting 35s for VM SSH & packages ==="
sleep 35

echo "=== Cloning repo, building enum_q (-O3 -march=native), and running 10-15m pilot ==="
gcloud compute ssh "$VM_NAME" --zone="$ZONE" --command="
set -euo pipefail
rm -rf ~/pisot-search
git clone --depth 1 '$REPO_URL' ~/pisot-search
cd ~/pisot-search
bash cluster/build_linux.sh
lscpu | grep -E 'Model name|CPU\(s\)|Thread|Core'
python3 cluster/pilot_bench.py \
  --cores 1,4,16,48,96 \
  --high-t-sample 17 \
  --sample-sec 120 \
  --cluster-cores 96 \
  --cost-per-core-hour '$COST_PER_VCPU_HR'
"

echo "=== Copying pilot JSON report back locally ==="
mkdir -p cluster/pilot_results
gcloud compute scp "$VM_NAME:~/pisot-search/cluster/pilot_results/pilot_*.json" cluster/pilot_results/ --zone="$ZONE"

echo "=== Deleting Spot VM immediately to minimize spend ==="
gcloud compute instances delete "$VM_NAME" --zone="$ZONE" --quiet
echo "=== Pilot complete! Report saved in cluster/pilot_results/ ==="
