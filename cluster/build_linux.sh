#!/usr/bin/env bash
# Portable Linux / HPC build & smoke-test script for the Pisot trace -2 pipeline.
# Usage:
#   bash cluster/build_linux.sh                  # native CPU optimization (-march=native)
#   ARCH_FLAGS="-march=x86-64-v3" bash cluster/build_linux.sh  # heterogeneous cluster nodes
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
PIPE_DIR="$ROOT_DIR/muse-resume/pipeline"
ARCH_FLAGS="${ARCH_FLAGS:--march=native}"
CC="${CC:-gcc}"

echo "=== Building enum_q ($CC -O3 $ARCH_FLAGS) ==="
"$CC" -O3 $ARCH_FLAGS -o "$PIPE_DIR/enum_q" "$PIPE_DIR/enum_q.c" -lm

if [ -f "$ROOT_DIR/muse-resume/old_racer/enum_u2.c" ]; then
  echo "=== Building optional legacy enumerators (enum_r2, enum_u2) ==="
  "$CC" -O3 $ARCH_FLAGS -o "$ROOT_DIR/muse-resume/old_racer/enum_r2" "$ROOT_DIR/muse-resume/old_racer/enum_r2.c" -lm
  "$CC" -O3 $ARCH_FLAGS -o "$ROOT_DIR/muse-resume/old_racer/enum_u2" "$ROOT_DIR/muse-resume/old_racer/enum_u2.c" -lm
fi

echo "=== Checking Python dependencies ==="
python3 -c "import sympy, mpmath; print('sympy:', sympy.__version__, '| mpmath:', mpmath.__version__)"

echo "=== Running Stage-1 LLL self-test ==="
python3 "$PIPE_DIR/pisot_solver.py" --self-test

echo "=== Build & smoke-test complete ==="
