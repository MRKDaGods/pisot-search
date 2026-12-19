# Pisot Trace −2 Minimality & Negative-Trace Prime Recurrence

Computational and analytic research repository for the negative-trace Pisot polynomial minimality problem: determining the minimal degree $D(k)$ of an irreducible Pisot polynomial of trace $-k$, with primary focus on $D(2) \stackrel{?}{=} 38$ (and $D(1) = 16$ as an exact end-to-end control).

## Key Guides

- **[Frontier AI Optimization Handoff (`docs/FABLE_OPTIMIZATION_HANDOFF.md`)](docs/FABLE_OPTIMIZATION_HANDOFF.md)** — Self-contained mathematical & algorithmic brief for frontier AI collaborators (e.g., Fable): exact inventory of `v0.3` prunes, the $t \ge 10$ combinatorial bottleneck, and concrete research angles including **Euclidean tensor geometry**, moment/SOS relaxations, Hermite/Bezoutian positive-definiteness, and sharper Smyth duals.
- **[CPU Cluster Pilot & Scalability Guide (`docs/CLUSTER_PILOT.md`)](docs/CLUSTER_PILOT.md)** — Architecture rationale (why CPU cluster over GPU), build instructions, automated strong/weak scaling pilot benchmark (`cluster/pilot_bench.py`), and Slurm array-job deployment (`cluster/slurm_array.sbatch`).
- **[Original Conjecture & Prime Recurrence (`docs/Pisot-family-conjecture.md`)](docs/Pisot-family-conjecture.md)** — Problem background and prime-recurrence family conjecture.
- **[Mathematical Handoff (`docs/muse-handoff.md`)](docs/muse-handoff.md)** — Certified $L$-cap bounds, $\mathbb{Z}[\omega]$ integrality kills, and half-dimension pipeline derivation.

---

## Current Consolidated Verification Status (`v0.3`)

Under `caps_mode=certified` ($d \le 37$, backed by `analysis/subagent1_cap_lp.py`), consolidated across laptop + MUSE shards into `muse-resume/pipeline/stage2_results.jsonl`:

| Half-degree $t$ | Degree $d$ | Tasks Completed | In Progress | AM-GM Survivors | Valid Trace −2 Pisot |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $L = 1$ (exact) | $d = 37$ | Done (`Z[omega]` kill + LP) | — | 0 | **0** |
| $2 \le t \le 8$ | $6\text{–}20$ | **161 / 161** (100%) | 0 | 0 | **0** |
| $t = 9$ | $20\text{–}22$ | **25 / 26** (96.2%) | 1 (`B9 d1 L6`, 67.3%) | 29 done | **0** (all 29 certified empty) |
| $t = 10$ | $22\text{–}24$ | **4 / 33** | 8 (4.78B nodes) | 2 active (`B10 d1 L2`) | **0** (both certified empty) |

- **All 31 AM-GM survivors** found to date (29 at $t=9$, 2 at $t=10$) are **100% certified empty** by exact LLL + interval branch-and-bound (`stage1_lll.py`, ~0.2 s each, 50-digit `mpmath` leaf verification).
- **Exact controls pass:** `stage1_lll.py --self-test` recovers the unique `d16A` trace −1 Pisot polynomial in ~1.6 s; `bench_trace1.py` verifies `420/420` exact survivor parity with **0 false prunes**.

---

## Repository Layout

```text
pisot-trace-minus2/
├── README.md                          # Project overview, status, and quick start
├── docs/
│   ├── FABLE_OPTIMIZATION_HANDOFF.md  # Frontier-AI optimization brief (Euclidean tensor geometry, etc.)
│   ├── CLUSTER_PILOT.md               # CPU cluster pilot & Slurm scaling guide
│   ├── Pisot-family-conjecture.md     # Conjecture & prime-recurrence background
│   └── muse-handoff.md                # Mathematical breakthroughs & half-dimension pipeline derivation
├── cluster/
│   ├── build_linux.sh                 # Portable Linux/HPC build & self-test script
│   ├── pilot_bench.py                 # Automated multi-core CPU scalability pilot benchmark
│   ├── slurm_array.sbatch             # Lock-free Slurm job-array template (sharded execution)
│   └── requirements.txt               # Minimal Python dependencies (sympy, mpmath)
├── analysis/                          # Certification, LP caps, benchmarks, and offline test suite
│   ├── subagent1_cap_lp.py            # 39-poly Smyth LP strict-convexity caps + mod-2 resultant theorem
│   ├── subagent2_lowL_hunt.py         # Low-L enumeration & LLL simplex sweeps
│   ├── subagent3_nonunit.py           # Non-unit (|c0| >= 2) Herglotz/anti-Salem bounds
│   ├── bench_intree_lb.py             # In-tree pruning speedup benchmarks
│   └── test_patches.py                # Offline correctness & zero-false-prune test suite
└── muse-resume/
    └── pipeline/                      # Primary v0.3 half-dimension unit pipeline
        ├── enum_q.c                   # C branch-and-bound enumerator for totally positive Q(y) on (0,4)
        ├── stage2.py                  # Exact AM-GM + Phi_3 integrality filter & prefix-split manager
        ├── stage1_lll.py              # Exact LLL + interval B&B Stage-1 residue-simplex certifier
        ├── worker.py                  # Multi-core continuous work-stealing & sharded worker
        ├── factor_branch.py           # Disjoint factor-branching driver for high-t tasks
        ├── merge_results.py           # Atomic, deduplicated shard-merger with survivor verification
        ├── bench_trace1.py            # Isolated trace -1 (D(1)=16) end-to-end benchmark & control
        ├── stage2_results.jsonl       # Consolidated completed Stage-2 results (375 tasks)
        └── stage2_checkpoint/         # Consolidated resumable split checkpoints (9 active tasks)
```

> **Large legacy ledgers:** `muse-resume/old_racer/ledger.jsonl` and `muse-resume/race_new/ledger.jsonl` are excluded via `.gitignore` to keep the repository lightweight.

---

## Quick Start (Linux / WSL2 / HPC)

### 1. Build & Verify

```bash
bash cluster/build_linux.sh
```

Or manually:
```bash
cd muse-resume/pipeline
gcc -O3 -march=native -o enum_q enum_q.c -lm
python3 stage1_lll.py --self-test
python3 bench_trace1.py
```

### 2. Run Locally or Sharded

```bash
cd muse-resume/pipeline

# Single machine (4 CPU workers):
python3 worker.py --t-max 17 --caps-mode certified --workers 4 --window 6 --sub-timeout 120

# Sharded across N nodes (zero overlap, A1/B0 twins kept paired):
python3 worker.py --t-max 17 --caps-mode certified --workers 16 --window 18 --shard 0/8 --results-file results_0.jsonl

# Atomically merge shard outputs:
python3 merge_results.py -o stage2_results.jsonl stage2_results.jsonl results_*.jsonl
```

### 3. Run CPU Scalability Pilot

```bash
python3 cluster/pilot_bench.py --cores 1,2,4,8
```
See [`docs/CLUSTER_PILOT.md`](docs/CLUSTER_PILOT.md) for Slurm array submission and full cluster sizing.
