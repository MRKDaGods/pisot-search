#!/bin/bash
cd "$HOME/workspace/goals/pisot-trace-2-enumeration-degrees-18-and-19/hidden_files" || exit 1
{
  echo "started $(date -Is)"
  echo "validation: m=8 counts matched draft: S13=10 S14=227 S15req=2792 S16req=25338"
} >> results.log
for spec in "18 33 0" "19 35 0" "18 35 1" "19 37 1"; do
  set -- $spec
  echo "case m=$1 S=$2 req=$3 started $(date -Is)" >> results.log
  ./enum_tp "$1" "$2" "$3" progress.txt >> results.log 2>&1
  echo "case m=$1 S=$2 req=$3 finished $(date -Is) exit=$?" >> results.log
done
echo "ALL_DONE $(date -Is)" >> results.log
