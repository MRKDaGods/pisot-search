#!/usr/bin/env python3
"""Race status: old vs new progress, union coverage by task key."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from race_driver import Ledger
OLD = os.path.expanduser("~/workspace/goals/pisot-trace-2-enumeration-degrees-18-and-19/hidden_files")
NEW = os.path.dirname(os.path.abspath(__file__))

def summarize(name, base, prog):
    p = os.path.join(base, prog)
    print(f"== {name} ({prog}) ==")
    print(open(p).read() if os.path.exists(p) else "(no progress file yet)")
    led = Ledger(os.path.join(base, "ledger.jsonl"))
    done = {k for k, v in led.tasks.items() if v["status"] == "completed"}
    cand = sum((v["completion"] or {}).get("candidate_count", 0)
               for v in led.tasks.values() if v["status"] == "completed")
    nodes = sum(sum((v["completion"] or {}).get("nodes_by_level") or [])
                for v in led.tasks.values() if v["status"] == "completed")
    print(f"ledger completed tasks={len(done)} candidates={cand} nodes_completed={nodes}")
    return done

if __name__ == "__main__":
    old = summarize("OLD", OLD, "progress.txt")
    new = summarize("NEW", NEW, "progress_new.txt")
    print(f"union completed={len(old | new)} overlap={len(old & new)} "
          f"old_only={len(old - new)} new_only={len(new - old)}")
    print("metric: compare nodes/tasks per elapsed hour from progress files; "
          "ordering differs, so also compare union coverage and time-to-first-candidate")
