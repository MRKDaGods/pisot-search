#!/usr/bin/env python3
"""Ledger + hybrid r/u driver for Pisot trace -2 enumeration.

Cases (m,S,require_f4_neg): (18,33,0),(19,35,0),(18,35,1),(19,37,1).
Hybrid split at a2 >= -40 (u-coordinates, u_i=2-r_i) vs below (r-coordinates);
e2(r) = C + a2 with C = 4*binom(m,2) - 2*(m-1)*T, T = 2m-S, so the split is
an exact integer boundary with disjoint, complete coverage of the
future-product e2 range. Tasks are depth-3 coefficient prefixes
(e2,e3)/(a2,a3); a task exceeding TASK_BUDGET_SEC is killed and split into
depth+1 children in the ledger (bounded lost work, finer checkpoints).

Resumable: state is replayed from ledger.jsonl (append-only, fsync per event).
Completed tasks are skipped (candidate file sha256 verified; mismatch ->
invalidated and re-run). Claimed-but-unfinished tasks are re-issued.
progress.txt is rewritten after every task completion in the previous format
(stage,m,S,require_f4_neg,elapsed_sec,top_branches_done,top_branches_total,
solutions_superset,nodes) plus extra lines; top_branches_* now count leaf
tasks of the current case. results.log is appended to, never overwritten.

Usage:
  python3 ledger_driver.py                 # run all four cases (resumable)
  python3 ledger_driver.py --init-legacy   # only import legacy branches
  python3 ledger_driver.py --smoke         # tiny m=8 end-to-end test in /tmp
"""
import concurrent.futures, hashlib, json, math, os, re, subprocess, sys, time

BASE = os.path.dirname(os.path.abspath(__file__))
CASES = [(18, 33, 0, 271, 514), (19, 35, 0, 305, 580),
         (18, 35, 1, 287, 578), (19, 37, 1, 321, 648)]  # m,S,req,e2_lo,e2_hi
A2_U_MIN = -40          # u-coordinates for a2 >= A2_U_MIN, r below
WORKERS = int(os.environ.get("LEDGER_WORKERS", "2"))  # machine has ~1.5 CPUs
TASK_BUDGET_SEC = 90    # split task into children if it exceeds this
ENUM_VERSION = "enum_r2/enum_u2 v1 (prefix+list-depth, candidate-saving)"
MARGINS = {"c_margin": 1e-7, "root_sep": 1e-8, "root_tol_r": 1e-12,
           "root_tol_u": 1e-10, "certified_complete": False}
PRUNES = {
    "r": {"future_product": True, "newton": True, "maclaurin": True,
          "sign_interval": True, "known_invalid": False},
    "u": {"future_product_r": True, "newton_u": True, "magnitude_Q": True,
          "e_k_r_positive": True, "h2_feasibility": True,
          "sign_interval": True, "known_invalid": False},
}
LEGACY = {"m": 18, "S": 33, "req": 0, "e2_done": list(range(514, 506, -1)),
          "nodes_total": 9061341,
          "nodes_by_level": [8, 8, 115, 1773, 22780, 203418, 1075448,
                             2867566, 3297544, 1397716, 186901, 7771, 269, 23, 1, 0, 0, 0]}

def case_dict(m, S, req):
    return {"m": m, "S": S, "require_f4_neg": req}

def cand_def(req):
    return ("distinct_positive_exactly_m-1_below4_f4neg" if req
            else "distinct_positive_atleast_m-1_below4")

def task_key(case, coord, prefix):
    payload = {"case": case, "coord": coord, "prefix": list(prefix)}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]

class Ledger:
    def __init__(self, path):
        self.path = path
        self.tasks = {}
        self._batch = None  # list of pending lines during batched generation
        if os.path.exists(path):
            with open(path) as f:
                for line in f:
                    if line.strip():
                        try:
                            self._apply(json.loads(line))
                        except json.JSONDecodeError:
                            pass  # torn final write after crash; task re-issued

    def _emit(self, ev):
        ev = dict(ev, ts=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
        line = (json.dumps(ev, sort_keys=True) + "\n").encode()
        if self._batch is not None:
            self._batch.append(line)
            if len(self._batch) >= 2000:
                self._flush_batch()
        else:
            fd = os.open(self.path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
            try:
                os.write(fd, line)
                os.fsync(fd)
            finally:
                os.close(fd)
        self._apply(ev)

    def begin_batch(self):
        """Batch ledger writes (task generation only; generation is idempotent
        and healed on resume, so per-event fsync is unnecessary there).
        Completion/claim events outside generation still fsync individually."""
        self._batch = []

    def _flush_batch(self):
        if not self._batch:
            return
        fd = os.open(self.path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        try:
            os.write(fd, b"".join(self._batch))
            os.fsync(fd)
        finally:
            os.close(fd)
        self._batch = []

    def end_batch(self):
        self._flush_batch()
        self._batch = None

    def _apply(self, ev):
        t, k = ev["type"], ev.get("key")
        if t == "task_created":
            self.tasks.setdefault(k, {"case": ev["case"], "coord": ev["coord"],
                                      "prefix": ev["prefix"], "status": "pending",
                                      "parent": ev.get("parent"), "completion": None})
        elif t == "claimed" and k in self.tasks:
            self.tasks[k]["status"] = "running"
        elif t == "completed" and k in self.tasks:
            self.tasks[k]["status"] = "completed"
            self.tasks[k]["completion"] = {x: ev[x] for x in ev
                                           if x not in ("type", "key", "ts")}
        elif t == "split" and k in self.tasks:
            self.tasks[k]["status"] = "split"
        elif t == "invalidated" and k in self.tasks:
            self.tasks[k]["status"] = "pending"
            self.tasks[k]["completion"] = None

    def create(self, case, coord, prefix, parent=None):
        k = task_key(case, coord, prefix)
        if k not in self.tasks:
            self._emit({"type": "task_created", "key": k, "case": case,
                        "coord": coord, "prefix": list(prefix), "parent": parent})
        return k

    def claim(self, k, worker):
        self._emit({"type": "claimed", "key": k, "worker": worker})

    def complete(self, k, **kw):
        self._emit(dict(type="completed", key=k, **kw))

    def split(self, k):
        self._emit({"type": "split", "key": k})

    def invalidate(self, k, reason):
        self._emit({"type": "invalidated", "key": k, "reason": reason})

    def leaves(self, case):
        return {k: v for k, v in self.tasks.items()
                if v["case"] == case and v["status"] != "split"}

def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest() if os.path.exists(path) else None

class Driver:
    def __init__(self, base=BASE, cases=CASES, workers=WORKERS, budget=TASK_BUDGET_SEC):
        self.base, self.cases, self.workers, self.budget = base, cases, workers, budget
        self.ledger = Ledger(os.path.join(base, "ledger.jsonl"))
        self.tasks_dir = os.path.join(base, "task_candidates")
        os.makedirs(self.tasks_dir, exist_ok=True)

    def log(self, msg):
        with open(os.path.join(self.base, "results.log"), "a") as f:
            f.write(msg + "\n")

    # ---- legacy import ---------------------------------------------------
    def import_legacy(self):
        case = case_dict(LEGACY["m"], LEGACY["S"], LEGACY["req"])
        imported = 0
        for e2 in LEGACY["e2_done"]:
            k = self.ledger.create(case, "r", [e2])
            if self.ledger.tasks[k]["status"] != "completed":
                self.ledger.claim(k, "legacy-run_opt")
                self.ledger.complete(
                    k, candidates_file=None, candidate_count=0,
                    candidates_sha256=None, nodes_by_level=None,
                    nodes_total_unknown_split=True, cpu_seconds=None,
                    enumerator="enum_opt (legacy optimized run)",
                    prune_set=PRUNES["r"], margins=MARGINS,
                    candidate_definition=cand_def(0),
                    note="legacy completed branch; aggregate nodes over e2=514..507 "
                         f"= {LEGACY['nodes_total']} (per-branch split unknown)")
                imported += 1
        return imported

    # ---- task generation -------------------------------------------------
    def list_children(self, m, S, req, coord, prefix, depth):
        T = 2 * m - S
        env = dict(os.environ, PREFIX=",".join(str(x) for x in prefix),
                   LIST_DEPTH=str(depth))
        if coord == "r":
            env.update(LAGUERRE_POINTS="0", USE_TAYLOR="0", FUTURE_PRODUCT="1")
            cmd = [os.path.join(self.base, "enum_r2"), str(m), str(S), str(req)]
        else:
            cmd = [os.path.join(self.base, "enum_u2"), str(m), str(T), str(req)]
        out = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=600)
        if out.returncode != 0:
            raise RuntimeError(f"list_children failed {cmd} {prefix}: {out.stderr}")
        return [[int(x) for x in line.split()] for line in out.stdout.splitlines()
                if re.fullmatch(r"-?\d+( -?\d+)*", line.strip())]

    def generate_case_tasks(self, m, S, req, e2_lo, e2_hi):
        """Create branch tasks + depth-3 children for branches not already in ledger.
        Returns number of new leaf tasks created."""
        case = case_dict(m, S, req)
        T = 2 * m - S
        C = 4 * math.comb(m, 2) - 2 * (m - 1) * T   # e2 = C + a2
        # legacy r-branches already completed: skip those e2 values entirely
        legacy_e2 = {v["prefix"][0] for v in self.ledger.tasks.values()
                     if v["case"] == case and v["coord"] == "r"
                     and len(v["prefix"]) == 1 and v["status"] == "completed"}
        new_leaves = 0
        self.ledger.begin_batch()
        try:
            return self._generate_case_tasks_inner(m, S, req, e2_lo, e2_hi, case, C, legacy_e2)
        finally:
            self.ledger.end_batch()

    def _generate_case_tasks_inner(self, m, S, req, e2_lo, e2_hi, case, C, legacy_e2):
        new_leaves = 0
        for e2 in range(e2_hi, e2_lo - 1, -1):       # heavy branches first
            if e2 in legacy_e2:
                continue
            a2 = e2 - C
            coord, branch = ("u", a2) if a2 >= A2_U_MIN else ("r", e2)
            bk = self.ledger.create(case, coord, [branch])
            if self.ledger.tasks[bk]["status"] == "completed":
                continue
            # (Re-)list children every generation pass: create() is idempotent,
            # so an interrupted generation is healed on resume.
            children = self.list_children(m, S, req, coord, [branch], 3)
            if not children:
                self.ledger.complete(
                    bk, candidates_file=None, candidate_count=0,
                    candidates_sha256=None, nodes_by_level=[0] * m,
                    cpu_seconds=0.0, enumerator=ENUM_VERSION,
                    prune_set=PRUNES[coord], margins=MARGINS,
                    candidate_definition=cand_def(req),
                    note="no feasible depth-3 prefix; branch empty")
                new_leaves += 1
            else:
                if self.ledger.tasks[bk]["status"] != "split":
                    self.ledger.split(bk)
                for child in children:
                    ck = task_key(case, coord, child)
                    if ck not in self.ledger.tasks:
                        self.ledger.create(case, coord, child, parent=bk)
                        new_leaves += 1
        return new_leaves

    # ---- task execution --------------------------------------------------
    def run_task(self, key, budget=None):
        task = self.ledger.tasks[key]
        case, coord, prefix = task["case"], task["coord"], task["prefix"]
        m, S, req = case["m"], case["S"], case["require_f4_neg"]
        T = 2 * m - S
        cand = os.path.join(self.tasks_dir, f"cand_{key}.txt")
        if os.path.exists(cand):
            os.remove(cand)
        env = dict(os.environ, PREFIX=",".join(str(x) for x in prefix),
                   CANDIDATES_PATH=cand)
        if coord == "r":
            env.update(LAGUERRE_POINTS="0", USE_TAYLOR="0", FUTURE_PRODUCT="1")
            cmd = [os.path.join(self.base, "enum_r2"), str(m), str(S), str(req)]
        else:
            cmd = [os.path.join(self.base, "enum_u2"), str(m), str(T), str(req)]
        t0 = time.time()
        try:
            out = subprocess.run(cmd, env=env, capture_output=True, text=True,
                                 timeout=self.budget if budget is None else budget)
        except subprocess.TimeoutExpired:
            return key, "timeout", None, time.time() - t0, cand
        wall = time.time() - t0
        mm = re.search(r"solutions(?:_superset)?=(\d+).*nodes:((?: \d+)+)", out.stdout)
        if out.returncode != 0 or not mm:
            return key, "error", out.stdout + out.stderr, wall, cand
        sols = int(mm.group(1))
        nodes = [int(x) for x in mm.group(2).split()]
        lines = 0
        if os.path.exists(cand):
            with open(cand) as f:
                lines = sum(1 for line in f if line.strip())
        if lines != sols:
            return key, "error", f"candidate lines {lines} != solutions {sols}", wall, cand
        return key, "ok", (sols, nodes), wall, cand

    def write_progress(self, m, S, req, elapsed, case, stats=None):
        if stats is not None:
            done_count, total_count, sols, nodes = stats
            leaves = None
        else:
            leaves = self.ledger.leaves(case)
            done = [v for v in leaves.values() if v["status"] == "completed"]
            done_count, total_count = len(done), len(leaves)
            sols = sum(v["completion"]["candidate_count"] for v in done)
            nodes = [0] * m
            for v in done:
                for i, x in enumerate(v["completion"].get("nodes_by_level") or []):
                    nodes[i] += x
        with open(os.path.join(self.base, "progress.txt"), "w") as f:
            f.write(f"stage=running_ledger_hybrid\nm={m}\nS={S}\nrequire_f4_neg={req}\n")
            f.write(f"elapsed_sec={int(elapsed)}\n")
            f.write(f"top_branches_done={done_count}\ntop_branches_total={total_count}\n")
            f.write(f"solutions_superset={sols}\n")
            f.write("nodes=" + ",".join(str(x) for x in nodes) + "\n")
            f.write("note=top_branches_* count completed/total leaf prefix tasks; "
                    f"nodes/solutions sum completed tasks only; workers={self.workers}; "
                    "hybrid r/u split a2>=-40\n")
            if (m, S, req) == (18, 33, 0):
                f.write(f"legacy_nodes_total={LEGACY['nodes_total']} "
                        "(e2=514..507, not in nodes list above)\n")

    def verify_completed(self, case):
        """Invalidate completed tasks whose candidate file is missing/corrupt."""
        for k, v in list(self.ledger.leaves(case).items()):
            if v["status"] != "completed":
                continue
            comp = v["completion"]
            cf = comp.get("candidates_file")
            if comp["candidate_count"] > 0:
                path = os.path.join(self.base, cf) if cf else None
                if not path or sha256_file(path) != comp.get("candidates_sha256"):
                    self.ledger.invalidate(k, "candidate file missing or sha256 mismatch")

    def run_case(self, m, S, req, e2_lo, e2_hi):
        case = case_dict(m, S, req)
        start = time.time()
        self.verify_completed(case)
        leaves = self.ledger.leaves(case)
        if leaves and all(v["status"] == "completed" for v in leaves.values()):
            # already done in a previous run; still ensure aggregation exists
            self.aggregate_case(m, S, req)
            return True
        self.log(f"case m={m} S={S} req={req} ledger-hybrid started/resumed "
                 f"{time.strftime('%Y-%m-%dT%H:%M:%S%z')} e2={e2_lo}..{e2_hi} "
                 f"hybrid a2>={A2_U_MIN} u else r, workers={self.workers}")
        new = self.generate_case_tasks(m, S, req, e2_lo, e2_hi)
        self.log(f"case m={m} S={S} req={req}: {new} new leaf tasks generated; "
                 f"total leaves={len(self.ledger.leaves(case))}")
        self.write_progress(m, S, req, 0, case)
        leaves = self.ledger.leaves(case)
        stats_done = sum(1 for v in leaves.values() if v["status"] == "completed")
        stats_total = len(leaves)
        stats_sols = sum(v["completion"]["candidate_count"] for v in leaves.values()
                         if v["status"] == "completed")
        stats_nodes = [0] * m
        for v in leaves.values():
            if v["status"] == "completed":
                for i, x in enumerate(v["completion"].get("nodes_by_level") or []):
                    stats_nodes[i] += x
        pending = [k for k, v in leaves.items() if v["status"] != "completed"]
        # heavy-first: u tasks (a2>=-40) before r, descending branch value
        pending.sort(key=lambda k: (1 if self.ledger.tasks[k]["coord"] == "u" else 0,
                                    self.ledger.tasks[k]["prefix"][0],
                                    self.ledger.tasks[k]["prefix"]), reverse=True)
        while pending:
            batch, pending = pending[:max(self.workers * 4, 8)], pending[max(self.workers * 4, 8):]
            # Batched ledger writes for this execution batch: crash loses at
            # most this batch's claim/completion events; those tasks are
            # simply re-issued on resume (candidate files overwritten).
            self.ledger.begin_batch()
            try:
                with concurrent.futures.ThreadPoolExecutor(max_workers=self.workers) as ex:
                    futs = {}
                    for k in batch:
                        self.ledger.claim(k, "ledger_driver")
                        futs[ex.submit(self.run_task, k)] = k
                    for fut in concurrent.futures.as_completed(futs):
                        key, status, data, wall, cand = fut.result()
                        task = self.ledger.tasks[key]
                        if status == "ok":
                            sols, nodes = data
                            stats_done += 1; stats_sols += sols
                            for i, x in enumerate(nodes): stats_nodes[i] += x
                            rel = os.path.relpath(cand, self.base) if sols else None
                            self.ledger.complete(
                                key, candidates_file=rel, candidate_count=sols,
                                candidates_sha256=sha256_file(cand) if sols else None,
                                nodes_by_level=nodes, cpu_seconds=round(wall, 3),
                                enumerator=ENUM_VERSION, prune_set=PRUNES[task["coord"]],
                                margins=MARGINS, candidate_definition=cand_def(req))
                        elif status == "timeout":
                            depth = len(task["prefix"]) + 2
                            if depth > m:
                                key2, status2, data2, wall2, cand2 = self.run_task(key, budget=10**9)
                                assert status2 == "ok", data2
                                sols, nodes = data2
                                stats_done += 1; stats_sols += sols
                                for i, x in enumerate(nodes): stats_nodes[i] += x
                                rel = os.path.relpath(cand2, self.base) if sols else None
                                self.ledger.complete(
                                    key, candidates_file=rel, candidate_count=sols,
                                    candidates_sha256=sha256_file(cand2) if sols else None,
                                    nodes_by_level=nodes, cpu_seconds=round(wall2, 3),
                                    enumerator=ENUM_VERSION, prune_set=PRUNES[task["coord"]],
                                    margins=MARGINS, candidate_definition=cand_def(req))
                                continue
                            children = self.list_children(m, S, req, task["coord"],
                                                          task["prefix"], depth)
                            self.ledger.split(key)
                            child_keys = [self.ledger.create(case, task["coord"], child,
                                                             parent=key)
                                          for child in children]
                            stats_total += len(child_keys) - 1
                            pending = child_keys + pending
                            self.log(f"task {key} {task['coord']}{task['prefix']} exceeded "
                                     f"{self.budget}s; split into {len(children)} children")
                        else:
                            self.log(f"task {key} {task['coord']}{task['prefix']} ERROR: {data}")
                            raise RuntimeError(f"task {key} failed: {data}")
            finally:
                self.ledger.end_batch()
            self.write_progress(m, S, req, time.time() - start, case,
                                stats=(stats_done, stats_total, stats_sols, stats_nodes))
        elapsed = time.time() - start
        sols, nodes = self.aggregate_case(m, S, req)
        self.log(f"case m={m} S={S} req={req} DONE solutions_superset={sols} "
                 f"elapsed_sec={elapsed:.0f} nodes={','.join(str(x) for x in nodes)} "
                 f"candidates=candidates_m{m}_S{S}_req{req}.txt")
        self.write_progress(m, S, req, elapsed, case)
        return True

    def aggregate_case(self, m, S, req):
        case = case_dict(m, S, req)
        leaves = self.ledger.leaves(case)
        done = [v for v in leaves.values() if v["status"] == "completed"]
        sols = sum(v["completion"]["candidate_count"] for v in done)
        nodes = [0] * m
        out_path = os.path.join(self.base, f"candidates_m{m}_S{S}_req{req}.txt")
        with open(out_path, "w") as out:
            for v in sorted(done, key=lambda v: (v["coord"], v["prefix"])):
                for i, x in enumerate(v["completion"].get("nodes_by_level") or []):
                    nodes[i] += x
                cf = v["completion"].get("candidates_file")
                if cf:
                    with open(os.path.join(self.base, cf)) as f:
                        out.write(f.read())
        return sols, nodes

    def run_all(self):
        imported = self.import_legacy()
        if imported:
            self.log(f"ledger: imported {imported} legacy completed branches "
                     f"e2=514..507 m=18 S=33 (0 candidates, "
                     f"{LEGACY['nodes_total']} nodes aggregate, certified_complete=false)")
        self.log(f"ledger-hybrid run started/resumed {time.strftime('%Y-%m-%dT%H:%M:%S%z')}: "
                 f"hybrid r/u a2>={A2_U_MIN}, depth-3 prefix tasks, "
                 f"split-on-timeout {self.budget}s, workers={self.workers}")
        for m, S, req, lo, hi in self.cases:
            self.run_case(m, S, req, lo, hi)
            if (m, S, req) == (19, 35, 0):
                leaves = self.ledger.leaves(case_dict(19, 35, 0))
                if leaves and all(v["status"] == "completed" for v in leaves.values()):
                    sols19 = sum(v["completion"]["candidate_count"] for v in leaves.values())
                    if sols19 == 0:
                        self.log(f"EARLY_PROOF_COMPLETE {time.strftime('%Y-%m-%dT%H:%M:%S%z')}: "
                                 f"case (19,35,0) finished with 0 candidates -> no trace -2 Pisot "
                                 f"polynomial of degree <= 37 exists (covers all units & non-units; "
                                 f"modulo enum_r2/enum_u2 numeric margins, certified_complete=false)")
                        break
        done_already = os.path.exists(os.path.join(self.base, "results.log")) and \
            "ALL_DONE" in open(os.path.join(self.base, "results.log")).read()
        if not done_already:
            self.log(f"ALL_DONE {time.strftime('%Y-%m-%dT%H:%M:%S%z')}")
        with open(os.path.join(self.base, "progress.txt"), "w") as f:
            f.write("stage=all_done\n")

def smoke():
    """End-to-end tiny test: m=8,S=13,req=0 with hybrid split, in /tmp.
    e2 range for m=8: future-product threshold..73; use 40..73 to keep it brief
    but still exercise r and u tasks, ledger, aggregation, resume."""
    import shutil, tempfile
    base = tempfile.mkdtemp(prefix="ledger_smoke_")
    for name in ("enum_r2", "enum_u2"):
        shutil.copy(os.path.join(BASE, name), os.path.join(base, name))
    # m=8,S=13: C=4*28-2*7*3=70, a2=e2-70 in [-30,3]; A2_U_MIN=-40 => all u.
    # Force hybrid by temporarily lowering threshold via monkeypatch:
    global A2_U_MIN
    old = A2_U_MIN
    A2_U_MIN = -5   # u for e2>=65, r below
    try:
        d = Driver(base=base, cases=[(8, 13, 0, 40, 73)], workers=2, budget=30)
        d.run_all()
        sols, nodes = d.aggregate_case(8, 13, 0)
        # resume: second driver must skip everything and keep count
        d2 = Driver(base=base, cases=[(8, 13, 0, 40, 73)], workers=2, budget=30)
        d2.run_all()
        sols2, _ = d2.aggregate_case(8, 13, 0)
        leaves = d2.ledger.leaves(case_dict(8, 13, 0))
        print(f"smoke base={base}")
        print(f"smoke solutions={sols} resume_solutions={sols2} leaves={len(leaves)} "
              f"completed={sum(1 for v in leaves.values() if v['status']=='completed')}")
        print("smoke progress/results tail:")
        print(open(os.path.join(base, "results.log")).read())
    finally:
        A2_U_MIN = old

if __name__ == "__main__":
    if "--init-legacy" in sys.argv:
        d = Driver()
        n = d.import_legacy()
        print(f"imported {n} legacy branches; ledger tasks={len(d.ledger.tasks)}")
    elif "--smoke" in sys.argv:
        smoke()
    elif "--only-m19-a" in sys.argv:
        Driver(cases=[(19, 35, 0, 305, 580)]).run_all()
    elif "--m19-first" in sys.argv:
        m19_cases = [(19, 35, 0, 305, 580), (19, 37, 1, 321, 648),
                     (18, 33, 0, 271, 514), (18, 35, 1, 287, 578)]
        Driver(cases=m19_cases).run_all()
    else:
        Driver().run_all()
