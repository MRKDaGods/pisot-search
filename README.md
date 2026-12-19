# Pisot Trace −2 Minimality & Negative-Trace Prime Recurrence

Research repository for the negative-trace Pisot polynomial minimality project ($D(k)$, focused on $D(2) \stackrel{?}{=} 38$).

## Directory Layout

- `docs/`
  - `Pisot-family-conjecture.md` — original research handoff and prime-recurrence conjecture.
  - `muse-handoff.md` — mathematical breakthroughs, certified bounds, and upgraded half-dimension pipeline handoff for MUSE.
- `analysis/` — Python analysis, certification, and benchmarking scripts:
  - `subagent1_cap_lp.py` (+ `subagent1_diag.py`, `subagent1_pool_search.py`, `subagent1_test_caps.py`) — 39-polynomial Smyth LP with strict-convexity certification and mod-2 resultant theorem ($L \le 14$ for $c_0=+1$, $L \le 15$ for $c_0=-1$ at $d \le 37$).
  - `subagent2_lowL_hunt.py` — ground-up $L = 2, 3, 4$ enumeration, exact $\max \gamma(Q)$ tables, and Dirichlet + Babai LLL simplex sweeps.
  - `subagent3_nonunit.py` (+ `test_construct.py`) — non-unit ($|c_0| \ge 2$) Herglotz/anti-Salem structure and bounds.
  - `hunt_nonmonic.py` — fast Sturm-sequence scan of non-monic unit-circle polynomials.
  - `audit_muse.py` — audit of MUSE's ledgers (`old_racer`, `race_new`, `pipeline`) and `stage2.py` `whole_lb()` verification.
  - `bench_intree_lb.py` & `bench_fulltree.py` — benchmarks for the ledger-compatible in-tree Schur–Hermite `whole_lb` + $w = 4-y$ pruning in `enum_q.c` (8x–77x speedup).
- `muse-resume/` — full extracted MUSE resume bundle (`old_racer/`, `race_new/`, `pipeline/`, `derivative_sieve/`, `optimization/`, `optimization2/`, `handoff_verify/`, `handoff_verify2/`, `inputs/`, `AI_HANDOFF.md`, `README_RESUME.md`).

> **Note on large ledgers:** `muse-resume/old_racer/ledger.jsonl` (~35 MB) and `muse-resume/race_new/ledger.jsonl` (~75 MB) are stored in this folder on disk and excluded from Git history via `.gitignore` (so the repo stays lightweight and pushable). The smaller `muse-resume/pipeline/stage2_results.jsonl` (~95 KB) and split checkpoints are tracked directly in Git.

## Rebuilding C Enumerators on Linux (after v0.1 optimizations)

Before resuming on Linux / EPYC, recompile the three updated C enumerators:

```bash
cd muse-resume/pipeline && gcc -O3 -march=native -o enum_q enum_q.c -lm
cd ../old_racer && gcc -O3 -march=native -o enum_r2 enum_r2.c -lm && gcc -O3 -march=native -o enum_u2 enum_u2.c -lm
```

All existing ledger completions (`stage2_results.jsonl`, `stage2_checkpoint/split_*.json`, and the merged `old_racer/ledger.jsonl` containing 14,706 `(18,33,0)` + 60,218 `(19,35,0)` completed tasks) remain 100% valid and resume automatically.
