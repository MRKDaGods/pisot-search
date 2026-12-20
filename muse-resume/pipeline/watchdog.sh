#!/usr/bin/env bash
# Zero-token self-healing watchdog running inside WSL2 Ubuntu.
# Monitors & auto-restarts BOTH:
#   1. worker.py (Stage-2 trace -2 pipeline)
#   2. watch_status.py (5-minute ntfy.sh phone updates)
# Survives MT Code / Antigravity server restarts cleanly.
# Stop anytime with: bash stop_watchdog.sh  (or powershell -File stop_watchdog.ps1)

set -u
PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$PIPE_DIR" || exit 1

WORKERS="${WORKERS:-4}"
WINDOW="${WINDOW:-6}"
SHARD="${SHARD-}"
CAPS_MODE="${CAPS_MODE:-certified}"
SUB_TIMEOUT="${SUB_TIMEOUT:-120}"
T_MIN="${T_MIN:-1}"
T_MAX="${T_MAX:-17}"
INTERLEAVE_T="${INTERLEAVE_T:-0}"
NTFY_TOPIC="${NTFY_TOPIC:-pisot-search}"
NTFY_INTERVAL="${NTFY_INTERVAL:-300}"
CHECK_INTERVAL="${CHECK_INTERVAL:-30}"

LOG_FILE="$PIPE_DIR/watchdog.log"
PID_FILE="$PIPE_DIR/watchdog.pid"
STOP_FILE="$PIPE_DIR/STOP_WATCHDOG"
PROG_FILE="$PIPE_DIR/progress_pipeline.txt"

log() {
  printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >> "$LOG_FILE"
}

ntfy_alert() {
  local title="$1" body="$2"
  [ -z "$NTFY_TOPIC" ] && return 0
  python3 -c "import sys, urllib.request; req=urllib.request.Request('https://ntfy.sh/'+sys.argv[1], data=sys.argv[3].encode(), headers={'Title': sys.argv[2]}, method='POST'); urllib.request.urlopen(req, timeout=10).read()" \
    "$NTFY_TOPIC" "$title" "$body" >/dev/null 2>&1 || true
}

# Prevent duplicate watchdogs
if [ -f "$PID_FILE" ]; then
  OLD_PID="$(cat "$PID_FILE" 2>/dev/null || true)"
  if [ -n "$OLD_PID" ] && kill -0 "$OLD_PID" 2>/dev/null; then
    echo "Watchdog already running (PID $OLD_PID)."
    exit 0
  fi
fi

rm -f "$STOP_FILE"
echo "$$" > "$PID_FILE"
log "=== WSL Watchdog started (PID=$$, workers=$WORKERS, window=$WINDOW, shard=$SHARD, check=${CHECK_INTERVAL}s) ==="

RESTARTS=0
while true; do
  if [ -f "$STOP_FILE" ]; then
    log "STOP_WATCHDOG detected; exiting watchdog cleanly."
    break
  fi

  if [ -f "$PROG_FILE" ] && grep -q "pipeline_done" "$PROG_FILE" 2>/dev/null; then
    log "Pipeline reported pipeline_done! Sending completion alert and exiting."
    ntfy_alert "Pisot DONE!" "Laptop shard $SHARD finished! Check q_search_results.jsonl."
    break
  fi

  if ! pgrep -f "python3 -u .*worker\.py" >/dev/null 2>&1; then
    RESTARTS=$((RESTARTS + 1))
    pkill -f "enum_q" >/dev/null 2>&1 || true
    log "worker.py not running (start #$RESTARTS) -> launching..."
    EXTRA_ARGS=""
    [ "$INTERLEAVE_T" = "1" ] && EXTRA_ARGS="--interleave-t"
    setsid nice -n 10 python3 -u "$PIPE_DIR/worker.py" \
      --t-min "$T_MIN" --t-max "$T_MAX" $EXTRA_ARGS --caps-mode "$CAPS_MODE" --workers "$WORKERS" --window "$WINDOW" \
      --shard "$SHARD" --sub-timeout "$SUB_TIMEOUT" \
      </dev/null >> "$PIPE_DIR/laptop_worker.log" 2>&1 &
    if [ "$RESTARTS" -gt 1 ]; then
      ntfy_alert "Pisot Watchdog" "Auto-restarted worker.py (#$RESTARTS) on shard $SHARD."
    fi
    sleep 3
  fi

  if [ -n "$NTFY_TOPIC" ] && ! pgrep -f "watch_status\.py" >/dev/null 2>&1; then
    log "watch_status.py not running -> launching..."
    setsid python3 -u "$PIPE_DIR/watch_status.py" \
      -i "$NTFY_INTERVAL" --ntfy-topic "$NTFY_TOPIC" \
      </dev/null >> "$PIPE_DIR/watchdog.log" 2>&1 &
  fi

  sleep "$CHECK_INTERVAL"
done

rm -f "$PID_FILE"
