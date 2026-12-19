#!/usr/bin/env python3
"""Checkpoint/resume task ledger prototype for Pisot enumeration.

Design principles
-----------------
* A *task* is a mathematical subset of the search space, identified only by
  (case, coordinate system, coefficient prefix).  It is NOT identified by the
  enumerator that happened to run it.
* Enumerator/prune/margin metadata is recorded on the *completion event* and
  decides whether a completed task may be reused under new requirements.
* The ledger is an append-only JSONL event log.  Each event is one line,
  written with O_APPEND + fsync, so a crash can lose at most the last event.
  State is rebuilt by replaying events; there is no mutable database to corrupt.
* Candidate lists live in per-task files; the completion event records the
  file name, candidate count and sha256, so aggregation can verify integrity.
* Splitting: a task with prefix P is replaced by children P+(c,) for each
  feasible next coefficient c (or by coefficient ranges).  The children
  partition the parent, so completed siblings are never redone and an
  in-progress heavy branch loses at most one child task of work.
* Frontier checkpointing: a worker that supports it periodically emits a
  'frontier' event listing unexplored sibling prefixes of its DFS stack.
  Roots/coefficients need not be serialized: they are deterministic functions
  of the prefix and are recomputed on resume.
"""
import hashlib, json, os, time

def canonical_key(case, coord, prefix):
    payload = {"case": case, "coord": coord, "prefix": list(prefix)}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]

class Ledger:
    def __init__(self, path):
        self.path = path
        self.tasks = {}   # key -> dict(case, coord, prefix, status, completion, parent)
        if os.path.exists(path):
            with open(path) as f:
                for line in f:
                    line = line.strip()
                    if line:
                        self._apply(json.loads(line))

    # ---- event log -------------------------------------------------------
    def _emit(self, event):
        event = dict(event, ts=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
        line = json.dumps(event, sort_keys=True) + "\n"
        fd = os.open(self.path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        try:
            os.write(fd, line.encode())
            os.fsync(fd)
        finally:
            os.close(fd)
        self._apply(event)

    def _apply(self, ev):
        t = ev["type"]
        if t == "task_created":
            self.tasks[ev["key"]] = {
                "case": ev["case"], "coord": ev["coord"], "prefix": ev["prefix"],
                "status": "pending", "parent": ev.get("parent"), "completion": None,
            }
        elif t == "claimed":
            if ev["key"] in self.tasks:
                self.tasks[ev["key"]]["status"] = "running"
                self.tasks[ev["key"]]["worker"] = ev.get("worker")
        elif t == "completed":
            task = self.tasks[ev["key"]]
            task["status"] = "completed"
            task["completion"] = {k: ev[k] for k in ev if k not in ("type", "key", "ts")}
        elif t == "split":
            self.tasks[ev["key"]]["status"] = "split"
        elif t == "invalidated":
            task = self.tasks[ev["key"]]
            task["status"] = "pending"
            task["completion"] = None
            task.setdefault("invalidations", []).append(ev.get("reason"))
        elif t == "frontier":
            # Replace a running task by its unexplored frontier prefixes.
            self.tasks[ev["key"]]["status"] = "split"
            for prefix in ev["frontier_prefixes"]:
                key = canonical_key(ev["case"], ev["coord"], prefix)
                self.tasks[key] = {
                    "case": ev["case"], "coord": ev["coord"], "prefix": prefix,
                    "status": "pending", "parent": ev["key"], "completion": None,
                }

    # ---- operations ------------------------------------------------------
    def create_task(self, case, coord, prefix, parent=None):
        key = canonical_key(case, coord, prefix)
        if key not in self.tasks:
            self._emit({"type": "task_created", "key": key, "case": case,
                        "coord": coord, "prefix": list(prefix), "parent": parent})
        return key

    def claim(self, key, worker):
        self._emit({"type": "claimed", "key": key, "worker": worker})

    def complete(self, key, *, candidates_file, candidate_count, nodes_by_level,
                 cpu_seconds, enumerator, prune_set, margins, candidate_definition):
        sha = None
        if candidates_file and os.path.exists(candidates_file):
            sha = hashlib.sha256(open(candidates_file, "rb").read()).hexdigest()
        self._emit({
            "type": "completed", "key": key,
            "candidates_file": candidates_file, "candidate_count": candidate_count,
            "candidates_sha256": sha, "nodes_by_level": nodes_by_level,
            "cpu_seconds": cpu_seconds, "enumerator": enumerator,
            "prune_set": prune_set, "margins": margins,
            "candidate_definition": candidate_definition,
        })

    def split(self, key, child_prefixes):
        task = self.tasks[key]
        self._emit({"type": "split", "key": key})
        return [self.create_task(task["case"], task["coord"], p, parent=key)
                for p in child_prefixes]

    def invalidate(self, key, reason):
        self._emit({"type": "invalidated", "key": key, "reason": reason})

    def frontier(self, key, frontier_prefixes):
        task = self.tasks[key]
        self._emit({"type": "frontier", "key": key, "case": task["case"],
                    "coord": task["coord"], "frontier_prefixes": frontier_prefixes})

    # ---- queries ---------------------------------------------------------
    def leaves(self, case=None, coord=None):
        return {k: v for k, v in self.tasks.items()
                if v["status"] != "split"
                and (case is None or v["case"] == case)
                and (coord is None or v["coord"] == coord)}

    def aggregate(self, case, coord):
        leaves = self.leaves(case, coord)
        done = [v for v in leaves.values() if v["status"] == "completed"]
        return {
            "leaf_tasks": len(leaves),
            "completed": len(done),
            "pending_or_running": len(leaves) - len(done),
            "candidates": sum(v["completion"]["candidate_count"] for v in done),
            "nodes_total": sum(sum(v["completion"]["nodes_by_level"] or []) for v in done),
        }

    def check_partition(self, case, coord, root_prefixes):
        """Leaves under each root must form a prefix-free set whose prefixes
        all extend a root; overlap = one leaf prefix is a prefix of another."""
        leaves = [tuple(v["prefix"]) for v in self.leaves(case, coord).values()]
        roots = [tuple(p) for p in root_prefixes]
        for p in leaves:
            if not any(p[:len(r)] == r for r in roots):
                return False, f"leaf {p} not under any root"
        for i, p in enumerate(leaves):
            for q in leaves[i+1:]:
                n = min(len(p), len(q))
                if p[:n] == q[:n]:
                    return False, f"overlap {p} {q}"
        return True, "prefix-free; completeness vs child ranges must be checked at split time"

def reuse_decision(completion, required):
    """Can a completed task be reused under new requirements?

    required: dict with candidate_definition (the set we need), and
    certified_complete (bool: proof-grade completeness demanded).
    Returns (reuse: bool, reason: str).
    """
    if completion is None:
        return False, "not completed"
    # Candidate definition: reuse iff old definition is a superset of needed,
    # so exact filtering can recover the needed set.
    supersets = {
        # old definition -> set of definitions it can serve
        "distinct_positive_atleast_m-1_below4": {
            "distinct_positive_atleast_m-1_below4",
            "distinct_positive_exactly_m-1_below4_f4neg",
        },
        "distinct_positive_exactly_m-1_below4_f4neg": {
            "distinct_positive_exactly_m-1_below4_f4neg",
        },
    }
    old_def = completion["candidate_definition"]
    if required["candidate_definition"] not in supersets.get(old_def, {old_def}):
        return False, f"candidate definition changed {old_def} -> {required['candidate_definition']}"
    # Completeness: numeric-margin enumerators may MISS candidates whose
    # coefficients lie within the margin of a sign-interval endpoint or whose
    # roots are closer than the separation margin.  Their output is a subset,
    # not a superset, unless margins are widened + exact-filtered.
    if required.get("certified_complete") and not completion["margins"].get("certified_complete"):
        return False, "old run used uncertified numeric margins; may have missed near-boundary candidates"
    # A stronger prune in the NEW enumerator never invalidates an old complete
    # exploration (old explored a superset of nodes).  An invalid/over-pruning
    # prune in the OLD enumerator does.
    if completion["prune_set"].get("known_invalid"):
        return False, "old prune set contained an invalid prune"
    return True, "old exploration was complete for this subset; stronger new prunes do not invalidate it"

if __name__ == "__main__":
    import tempfile
    path = os.path.join(tempfile.mkdtemp(), "ledger.jsonl")
    led = Ledger(path)
    case = {"m": 18, "S": 33, "require_f4_neg": 0}
    # Import legacy completed r-branches e2=514..507 (0 candidates, 9.06M nodes total;
    # per-branch node split unknown, recorded on first task as aggregate note).
    keys = []
    for e2 in range(514, 506, -1):
        k = led.create_task(case, "r:e2..", [e2])
        led.claim(k, "legacy-run_opt")
        led.complete(k, candidates_file=None, candidate_count=0,
                     nodes_by_level=[9061341] if e2 == 514 else [],
                     cpu_seconds=None, enumerator="enum_opt (future-product)",
                     prune_set={"future_product": True, "newton": True, "known_invalid": False},
                     margins={"c_margin": 1e-7, "root_sep": 1e-8, "root_tol": 1e-12,
                              "certified_complete": False},
                     candidate_definition="distinct_positive_atleast_m-1_below4")
        keys.append(k)
    # Remaining branch e2=506 split into (e2,e3) children as a demo of finer tasks.
    k506 = led.create_task(case, "r:e2..", [506])
    led.split(k506, [[506, e3] for e3 in range(4000, 4005)])
    print("aggregate:", led.aggregate(case, "r:e2.."))
    print("partition:", led.check_partition(case, "r:e2..", [[e2] for e2 in range(506, 515)]))
    comp = led.tasks[keys[0]]["completion"]
    print("reuse for same definition, uncertified ok:",
          reuse_decision(comp, {"candidate_definition": "distinct_positive_atleast_m-1_below4",
                                "certified_complete": False}))
    print("reuse for proof-grade:",
          reuse_decision(comp, {"candidate_definition": "distinct_positive_atleast_m-1_below4",
                                "certified_complete": True}))
    # Replay from disk reconstructs identical state.
    led2 = Ledger(path)
    assert led2.aggregate(case, "r:e2..") == led.aggregate(case, "r:e2..")
    print("replay ok; ledger at", path)
