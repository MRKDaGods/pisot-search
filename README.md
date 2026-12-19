# Pisot Trace −2 Minimality & Negative-Trace Prime Recurrence

Research repository for the negative-trace Pisot polynomial minimality project ($D(k)$, focused on $D(2) \stackrel{?}{=} 38$).

## Directory Layout

- `docs/`
  - `Pisot-family-conjecture.md` — original research handoff and prime-recurrence conjecture.
  - `muse-handoff.md` — mathematical breakthroughs, certified bounds, and upgraded half-dimension pipeline handoff for MUSE.
- `analysis/` — Python analysis, certification, benchmarking, and verification scripts:
  - `subagent1_cap_lp.py` (+ `subagent1_diag.py`, `subagent1_pool_search.py`, `subagent1_test_caps.py`) — 39-polynomial Smyth LP with strict-convexity certification and mod-2 resultant theorem ($L \le 14$ for $c_0=+1$, $L \le 15$ for $c_0=-1$ at $d \le 37$).
  - `subagent2_lowL_hunt.py` — ground-up $L = 2, 3, 4$ enumeration, exact $\max \gamma(Q)$ tables, and Dirichlet + Babai LLL simplex sweeps.
  - `subagent3_nonunit.py` (+ `test_construct.py`) — non-unit ($|c_0| \ge 2$) Herglotz/anti-Salem structure and bounds.
  - `hunt_nonmonic.py` — fast Sturm-sequence scan of non-monic unit-circle polynomials.
  - `audit_muse.py` — audit of MUSE's ledgers (`old_racer`, `race_new`, `pipeline`) and `stage2.py` `whole_lb()` verification.
  - `bench_intree_lb.py` & `bench_fulltree.py` — benchmarks for the ledger-compatible in-tree Schur–Hermite `whole_lb` + $w = 4-y$ pruning in `enum_q.c` (8x–77x speedup).
  - `test_patches.py` — offline verification suite covering `enum_u2.c`, `enum_q.c` (Schur $[0,4]$, AM-GM $E_1$, $w=4-y$, $u=2-y$ tail bounds, `whole_lb`, `ENUM_Q_TRACE`), `factor_branch.py` (50k-point grid & disjoint partition completeness), driver syntax/hooks, and merged `old_racer/ledger.jsonl` integrity.
- `muse-resume/` — full extracted MUSE resume bundle (`old_racer/`, `race_new/`, `pipeline/`, `derivative_sieve/`, `optimization/`, `optimization2/`, `handoff_verify/`, `handoff_verify2/`, `inputs/`, `AI_HANDOFF.md`, `README_RESUME.md`).
  - `pipeline/factor_branch.py` — disjoint factor-branching driver over $\{h_3, h_5, h_7, h_{21}, h_{22}\}$ with a 3-member Pareto strictly-convex certified unconditional Smyth lower bound ($\lambda \approx 1.706$) for high-$t$ ($t \ge 10$) tasks.
  - `pipeline/stage1_lll.py` — fast exact Stage-1 residue-simplex certifier using LLL basis reduction + interval branch-and-bound (`--self-test`, `--check-results`); certifies all `t=9` and `t=10` AM-GM survivors empty in ~0.2s each and recovers `d16A` (`trace -1`).
  - `pipeline/watchdog.sh` (+ `stop_watchdog.sh`, `stop_watchdog.ps1`, `watch_status.py`) — detached WSL2 self-healing watchdog & zero-token `ntfy.sh` / Telegram phone notifier.

> **Note on large ledgers:** `muse-resume/old_racer/ledger.jsonl` (~35 MB) and `muse-resume/race_new/ledger.jsonl` (~75 MB) are stored in this folder on disk and excluded from Git history via `.gitignore` (so the repo stays lightweight and pushable). The smaller `muse-resume/pipeline/stage2_results.jsonl` (~95 KB) and split checkpoints are tracked directly in Git.

## Rebuilding & Running on Linux / EPYC (v0.2)

Before resuming on Linux / EPYC, recompile the three updated C enumerators:

```bash
cd muse-resume/pipeline && gcc -O3 -march=native -o enum_q enum_q.c -lm
cd ../old_racer && gcc -O3 -march=native -o enum_r2 enum_r2.c -lm && gcc -O3 -march=native -o enum_u2 enum_u2.c -lm
```

All existing ledger completions (`stage2_results.jsonl`, `stage2_checkpoint/split_*.json`, and the merged `old_racer/ledger.jsonl` containing 14,706 `(18,33,0)` + 60,218 `(19,35,0)` completed tasks) remain 100% valid and resume automatically.

### Recommended Launch Commands

- **Half-dimension unit pipeline (multi-core, single machine or sharded across laptop + MUSE):**
  ```bash
  # Single machine:
  cd muse-resume/pipeline
  python3 worker.py --t-max 17 --caps-mode certified --workers 4 --window 4 --sub-timeout 120

  # Weighted 2/3 + 1/3 sharded split across laptop (4-6 workers) + MUSE (2 workers):
  # On laptop (takes ~67% of tasks, A1/B0 twins kept paired):
  python3 worker.py --t-max 17 --caps-mode certified --workers 4 --window 4 --shard 0,1/3 --sub-timeout 120
  # On MUSE (takes remaining ~33% of tasks, zero overlap):
  python3 worker.py --t-max 17 --caps-mode certified --workers 2 --window 4 --shard 2/3 --sub-timeout 120

  # Merge results afterward (atomic, deduplicated, verifies survivor agreement):
  python3 merge_results.py -o stage2_results.jsonl laptop_results.jsonl muse_results.jsonl
  ```
  (Use `--caps-mode weaker` for the conservative cap table; `--shard` also accepts `0/2` & `1/2` for a 50/50 split.)

- **Factor-branching for high-$t$ ($t \ge 10$) tasks:**
  ```bash
  cd muse-resume/pipeline
  python3 factor_branch.py --verify-aux
  python3 factor_branch.py --plan A 12 1 12
  python3 factor_branch.py --run B 9 1 4 --timeout 300
  ```

- **Full padded brute-force racer (`m=19` only, skipping redundant `m=18`):**
  ```bash
  cd muse-resume/old_racer
  LEDGER_WORKERS=8 python3 ledger_driver.py --only-m19-a
  ```
  (Use `--m19-first` to run `(19,35,0)` first and stop early with `EARLY_PROOF_COMPLETE` if it finishes with 0 candidates.)

### Trace −1 Benchmark Controls ($D(1) = 16$)

Run the full isolated trace $-1$ benchmark (zero writes to trace $-2$ ledgers/checkpoints):
```bash
cd muse-resume/pipeline
python3 bench_trace1.py                # full Stage-2 (L>=2, d<=15, RAW vs OPT), factor_branch cross-check, & old_racer m=8
python3 bench_trace1.py --d-max 16     # also include degree 16 L >= 2
```
Or run the multi-core worker directly in isolated trace $-1$ mode (writes to `stage2_results_tr1.jsonl` / `stage2_checkpoint_tr1/`):
```bash
cd muse-resume/pipeline
python3 worker.py --trace-k 1 --caps-mode none --workers 8 --window 8
```
