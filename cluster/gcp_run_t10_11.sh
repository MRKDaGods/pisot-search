#!/usr/bin/env bash
# Launch a GCP c4-highcpu-16 Spot VM to complete trace -2 for t=10 and t=11
# with live ntfy.sh notifications and automatic poweroff on completion.
#
# Cost guardrails:
#   - c4-highcpu-16 Spot (~$0.16/hr in us-central1)
#   - Expected runtime: ~20 hours (~$3.20 total, well inside $10 credit)
#   - Hard cap: --max-run-duration=36h (~$5.75 max)
#   - --instance-termination-action=STOP (preserves disk & checkpoints on stop/preemption)
#   - Auto-runs `sudo poweroff` immediately when t=10 & t=11 finish!
#
# Pull results afterward (start VM briefly if stopped, or scp while running):
#   gcloud compute scp pisot-t10-11:~/pisot-search/muse-resume/pipeline/stage2_results.jsonl muse-resume/pipeline/stage2_results_gcp.jsonl --zone=us-central1-a
#   gcloud compute instances delete pisot-t10-11 --zone=us-central1-a --quiet
set -euo pipefail

export PATH="$HOME/google-cloud-sdk/bin:$PATH"

VM_NAME="${VM_NAME:-pisot-t10-11}"
ZONE="${ZONE:-us-central1-a}"
MACHINE_TYPE="${MACHINE_TYPE:-c4-highcpu-96}"
WORKERS="${WORKERS:-96}"
WINDOW="${WINDOW:-98}"
T_MIN="${T_MIN:-10}"
T_MAX="${T_MAX:-11}"
REPO_URL="${REPO_URL:-https://github.com/d-day/pisot-search.git}"
NTFY_TOPIC="${NTFY_TOPIC:-pisot-search}"
NTFY_INTERVAL="${NTFY_INTERVAL:-10}"
STATUS_GCS_URI="${STATUS_GCS_URI:-gs://pisot-search-status-982643161449/status.json}"
MAX_BUDGET_USD="${MAX_BUDGET_USD:-8}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MAX_DURATION="$(python3 "$SCRIPT_DIR/gcp_budget_guard.py" --calc --machine-type "$MACHINE_TYPE" --budget-usd "$MAX_BUDGET_USD")"

mkdir -p "$HOME/.ssh" && chmod 700 "$HOME/.ssh"
if [ ! -f "$HOME/.ssh/google_compute_engine" ]; then
  ssh-keygen -t rsa -b 2048 -f "$HOME/.ssh/google_compute_engine" -N "" -q
fi

if gcloud compute instances describe "$VM_NAME" --zone="$ZONE" --quiet >/dev/null 2>&1; then
  echo "=== VM $VM_NAME already exists; starting if stopped ==="
  gcloud compute instances start "$VM_NAME" --zone="$ZONE" --quiet || true
else
  echo "=== Creating GCP Spot VM: $VM_NAME ($MACHINE_TYPE in $ZONE, STOP on terminate, budget=\$$MAX_BUDGET_USD -> max $MAX_DURATION) ==="
  gcloud compute instances create "$VM_NAME" \
    --zone="$ZONE" \
    --machine-type="$MACHINE_TYPE" \
    --provisioning-model=SPOT \
    --instance-termination-action=STOP \
    --max-run-duration="$MAX_DURATION" \
    --image-family=ubuntu-2404-lts-amd64 \
    --image-project=ubuntu-os-cloud \
    --boot-disk-size=30GB \
    --boot-disk-type=hyperdisk-balanced \
    --scopes=storage-rw \
    --quiet
  echo "=== Waiting 30s for SSH ==="
  sleep 30
fi

echo "=== Installing deps, building enum_q (-O3 -march=native), and starting detached t=10..11 run ==="
gcloud compute ssh "$VM_NAME" --zone="$ZONE" --quiet --command="
set -euo pipefail
which gcc >/dev/null 2>&1 || (sudo apt-get update -qq && sudo apt-get install -y -qq gcc git python3 python3-pip >/dev/null)
python3 -c 'import sympy, mpmath' 2>/dev/null || pip3 install --break-system-packages -q sympy mpmath

if [ ! -d ~/pisot-search/.git ]; then
  git clone --depth 1 '$REPO_URL' ~/pisot-search
else
  cd ~/pisot-search && git pull --ff-only || true
fi

cd ~/pisot-search
bash cluster/build_linux.sh

cat > ~/run_t10_11.sh <<'INNER'
#!/usr/bin/env bash
set -u
PIPE_DIR=\"\$HOME/pisot-search/muse-resume/pipeline\"
cd \"\$PIPE_DIR\" || exit 1
NTFY_TOPIC=\"$NTFY_TOPIC\"
NTFY_INTERVAL=\"$NTFY_INTERVAL\"

notify() {
  python3 -c \"import sys, urllib.request; req=urllib.request.Request('https://ntfy.sh/'+sys.argv[1], data=sys.argv[3].encode(), headers={'Title': sys.argv[2]}, method='POST'); urllib.request.urlopen(req, timeout=15).read()\" \
    \"\$NTFY_TOPIC\" \"\$1\" \"\$2\" >/dev/null 2>&1 || true
}

notify 'GCP Pisot Started' '$MACHINE_TYPE ($WORKERS vCPUs, budget=\$$MAX_BUDGET_USD) started t=$T_MIN..$T_MAX exhaustive unit search (caps_mode=certified). Updates every 5m.'

# Start 10-second live dashboard publisher + alerts-only ntfy + in-VM budget/idle guard
setsid python3 -u watch_status.py -i \"\$NTFY_INTERVAL\" \
  --gcs-uri \"$STATUS_GCS_URI\" \
  --ntfy-topic \"\$NTFY_TOPIC\" --ntfy-alerts-only \
  --hourly-usd 0.96 \
  </dev/null >> gcp_ntfy.log 2>&1 &
WATCH_PID=\$!
setsid python3 -u \"\$HOME/pisot-search/cluster/gcp_budget_guard.py\" --watch \
  --machine-type \"$MACHINE_TYPE\" --budget-usd \"$MAX_BUDGET_USD\" --ntfy-topic \"\$NTFY_TOPIC\" \
  </dev/null >> gcp_budget.log 2>&1 &
GUARD_PID=\$!

# Run worker.py to completion for t=$T_MIN..$T_MAX across all vCPUs
python3 -u worker.py --t-min $T_MIN --t-max $T_MAX --caps-mode certified --workers $WORKERS --window $WINDOW --sub-timeout 120 \
  >> gcp_worker.log 2>&1
RC=\$?

# Stop watcher & budget guard
kill \"\$WATCH_PID\" \"\$GUARD_PID\" 2>/dev/null || true

# Run Stage-1 LLL certifier on all survivors
LLL_OUT=\"\$(python3 stage1_lll.py --check-results 2>&1 | tail -n 15)\"
SNAP=\"\$(python3 watch_status.py --once 2>&1)\"

notify \"GCP Pisot t=$T_MIN..$T_MAX DONE (rc=\$RC)\" \"\$SNAP

Stage-1 LLL:
\$LLL_OUT

Powering off VM now to stop billing.\"

sleep 5
sudo poweroff
INNER
chmod +x ~/run_t10_11.sh

# Launch completely detached from SSH
setsid ~/run_t10_11.sh </dev/null >/tmp/run_t10_11.out 2>&1 &
sleep 5
ps aux | grep -E 'run_t10_11|worker\.py|watch_status\.py|enum_q' | grep -v grep | head -n 12
"

echo "=== GCP c4-highcpu-16 Spot VM ($VM_NAME) is live and running t=10..11 with ntfy=$NTFY_TOPIC ==="
