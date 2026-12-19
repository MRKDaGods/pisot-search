#!/usr/bin/env bash
# Cleanly stops the WSL watchdog, worker.py, enum_q, and watch_status.py.
PIPE_DIR="$(cd "$(dirname "$0")" && pwd)"
touch "$PIPE_DIR/STOP_WATCHDOG"
if [ -f "$PIPE_DIR/watchdog.pid" ]; then
  WPID="$(cat "$PIPE_DIR/watchdog.pid" 2>/dev/null || true)"
  [ -n "$WPID" ] && kill "$WPID" 2>/dev/null || true
  rm -f "$PIPE_DIR/watchdog.pid"
fi
pkill -f "watchdog\.sh" 2>/dev/null || true
pkill -f "watch_status\.py" 2>/dev/null || true
pkill -f "worker\.py" 2>/dev/null || true
pkill -f "enum_q" 2>/dev/null || true
echo "Stopped watchdog, worker.py, enum_q, and watch_status.py cleanly. All progress is checkpointed."
