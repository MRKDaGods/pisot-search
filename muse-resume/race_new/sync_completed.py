#!/usr/bin/env python3
"""Merge completed tasks from one ledger into another (coverage union).

Usage:
  python3 sync_completed.py --from OLD_DIR --to NEW_DIR
Copies candidate files for completed tasks. Safe direction before race:
old -> race_new (race ledger may be absent; created). Merging INTO the old
ledger while old driver runs is unsafe: refused unless --force-offline
(only use when old driver is stopped).
"""
import argparse, json, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from race_driver import Ledger, task_key

OLD = os.path.expanduser("~/workspace/goals/pisot-trace-2-enumeration-degrees-18-and-19/hidden_files")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from", dest="src", required=True)
    ap.add_argument("--to", dest="dst", required=True)
    ap.add_argument("--force-offline", action="store_true")
    a = ap.parse_args()
    src, dst = os.path.abspath(os.path.expanduser(a.src)), os.path.abspath(os.path.expanduser(a.dst))
    if dst == OLD and not a.force_offline:
        sys.exit("refusing to merge into old ledger without --force-offline (stop old driver first)")
    os.makedirs(os.path.join(dst, "task_candidates"), exist_ok=True)
    sledger = Ledger(os.path.join(src, "ledger.jsonl"))
    dledger = Ledger(os.path.join(dst, "ledger.jsonl"))
    merged = skipped = 0
    dledger.begin_batch()
    try:
        for k, v in sledger.tasks.items():
            if v["status"] != "completed":
                continue
            dk = task_key(v["case"], v["coord"], v["prefix"])
            assert dk == k
            if dk in dledger.tasks and dledger.tasks[dk]["status"] == "completed":
                skipped += 1
                continue
            dledger.create(v["case"], v["coord"], v["prefix"], parent=v.get("parent"))
            comp = dict(v["completion"] or {})
            cf = comp.get("candidates_file")
            if cf and os.path.exists(os.path.join(src, cf)):
                shutil.copy(os.path.join(src, cf), os.path.join(dst, cf))
            comp["note"] = (comp.get("note") or "") + f" [merged from {src}]"
            dledger.claim(dk, "sync_completed")
            dledger.complete(dk, **comp)
            merged += 1
    finally:
        dledger.end_batch()
    print(f"merged {merged} completed tasks, skipped {skipped} already-completed")

if __name__ == "__main__":
    main()
