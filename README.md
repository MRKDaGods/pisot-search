# Pisot Trace −2 Minimality & Negative-Trace Prime Recurrence

Computational and analytic research repository for the **negative-trace Pisot polynomial minimality problem**: determining the minimal degree $D(k)$ of an irreducible Pisot polynomial of trace $-k$ for $k = 1, 2, 3, \dots$, and discovering the structural pattern that governs it.

## Epistemic Status: What Is Proved vs. Draft vs. Conjectured

To keep claims strictly separated:

| Claim | Status | Scope & Caveats |
| :--- | :--- | :--- |
| **$D(1) = 16$** (no Pisot number of *any* negative trace has degree $\le 15$; achieved by McKee–Smyth's $P_1$) | **Computer-assisted proof (draft, unrefereed)** | [`docs/trace-minus-1-proof/pisot-minimum.pdf`](docs/trace-minus-1-proof/pisot-minimum.pdf). Covers all degrees $d \le 15$, all traces $-k \le -1$, units and non-units. Independently replicated by two codebases and three exclusion tests (exact Sturm + Schur–Cohn + `python-flint` Arb/Acb). |
| **Uniqueness of $P_1(z)$ at degree 16 (trace −1)** | **Unit-case certificate attached (`certificates/trace1_d16_certificate.json`); non-unit $d=16$ separate** | Our current `v0.3` pipeline unconditionally sweeps all 290 trace −1 unit tasks ($L \ge 1, d \le 16$), certifying 804/805 AM-GM simplices empty and uniquely recovering $P_1(z)$ ([`trace1_d16_certificate.json`](certificates/trace1_d16_certificate.json)). Earlier exhaustive project enumeration also reported uniqueness at $d=16$ (`docs/Pisot-family-conjecture.md` §2); non-units ($|c_0|\ge 2$) at $d=16$ are outside the unit-pipeline certificate. |
| **Existence of trace $-k$ Pisot unit of degree $d_k^{\text{prime}} = 3 + \sum_{j=1}^{r_*}(p_j - 1)$** | **Proof drafts (awaiting independent review)** | [`docs/Pisot-prime-family-proof.md`](docs/Pisot-prime-family-proof.md) ($m=1$ recurrence, $d_k = 3+\sum_{j=1}^{2k+2}(p_j-1)$), [`docs/muse-handoff.md`](docs/muse-handoff.md) + [`muse-resume/handoff_verify/herglotz/verdict.md`](muse-resume/handoff_verify/herglotz/verdict.md) (general $m$ Herglotz family), and [`docs/ASTRA_RESULTS.md`](docs/ASTRA_RESULTS.md) §1. **Important:** the naive formula $D(k) = 3+\sum_{j=1}^{2k+2}(p_j-1)$ is **disproved for every $k \ge 29$** ($m=2, r=59$ gives degree **7,362** vs 7,642 at $k=29$, since $\sum_{j\le 59}1/p_j > 2$). Within the prime-product class $P^*-P = z(z-1)\prod_{p\in S}[p]$, Astra's §1 draft proves the exact criterion $r + \sum_{p\in S}1/p > 2k+3$ and classifies minimizers at traces $-1,-2,-3$ as exactly **1, 1, 3** (finding two new irreducible degree-72 trace $-3$ Pisot units). |
| **Global minimality $D(k) = d_k^{\text{prime}}$ for $k \ge 2$** ($D(2) \stackrel{?}{=} 38$, $D(3) \stackrel{?}{=} 72$, $\dots$) | **Open conjecture** | [`docs/Pisot-family-conjecture.md`](docs/Pisot-family-conjecture.md), [`docs/ASTRA_RESULTS.md`](docs/ASTRA_RESULTS.md). Global minimality over *all* Pisot polynomials (beyond prime-product $P^*-P$) is open for every $k \ge 2$. |
| **Direct all-Pisot degree lower bound** $d > \frac{(k+\beta-\beta^{-1})^2}{2\log\beta} > \frac{k^2}{2\log(k+1)}$ | **Analytic proof draft (`docs/ASTRA_RESULTS.md` §3)** | Holds for **all** negative-trace Pisot polynomials (units and non-units) via $|\operatorname{Res}(P,P^*)| \ge 1$. For $k=2, d \le 37$, immediately yields $\beta < 12$ and $|P(0)| \le 11$ without $Q$ or LP machinery. |
| **Trace −2 Stage-2 scan (`t <= 10` 100% complete; 250/250 saved candidates excluded)** | **Partial computational search (exploration-grade, conditional)** | Compact partial certificate attached: [`certificates/trace2_partial_certificate.json`](certificates/trace2_partial_certificate.json). Covers **units ($|c_0|=1$) only**, under `caps_mode=certified` (conditional on `analysis/subagent1_cap_lp.py` LP bounds); note $t \le 10$ covers all unit degrees $d \le 23$ plus part of $d = 24$ (Case B $d=24,\delta=0$ sits at $t=11$). Independently replicated on `t <= 10` with 0 survivor differences against Fable's `v0.4` run (PR #2). All 250 saved candidates (249 at $t \le 10$ + the degree-26 `A11 d1 L2` survivor that exceeded 2M LLL nodes) are **independently excluded in exact arithmetic** in ~4.5 s by [`analysis/astra/verify.py`](analysis/astra/verify.py). `enum_q.c` uses `double` arithmetic with conservative margins; non-units ($|c_0| \ge 2$) are a separate branch (`branch_b.py`). |

## Research Goal & Long-Term Vision ($k = 1, 2, 3, \dots$)

Within the prime-product reciprocal-difference class $P^*(z) - P(z) = z(z-1)\prod_{p \in S}[p](z)$, MUSE's Herglotz construction (`muse-resume/handoff_verify/herglotz/verdict.md`) and Astra's residue analysis (`docs/ASTRA_RESULTS.md` §1) show that a trace $-k$ Pisot unit exists if and only if $r + \sum_{p \in S} 1/p > 2k + 3$, giving the optimal prime-product degree:

$$d_k^{\text{prime}} = 3 + \sum_{j=1}^{r_*(k)} (p_j - 1) \qquad (16,\; 38,\; 72,\; 122,\; 188,\; \dots \text{ for } k = 1, 2, 3, 4, 5, \dots),$$

where $r_*(k) = 2k+2$ for $1 \le k \le 28$ (matching the $m=1$ recurrence $P_{k+1} = [p_{2k+3}][p_{2k+4}]P_k - z A_k [p_{2k+3}+p_{2k+4}]$), while for $k \ge 29$ the harmonic prime sum crosses $2$ ($\sum_{j \le 59} 1/p_j > 2$) so $r_*(29) = 59$ gives degree **7,362** instead of 7,642, disproving the naive $r = 2k+2$ equality for all $k \ge 29$. Whether $D(k) = d_k^{\text{prime}}$ globally across *all* Pisot polynomials remains open for every $k \ge 2$.

- **Base Case — Trace −1 ($D(1) = 16$):**
  Our independently replicated computer-assisted proof draft ([`docs/trace-minus-1-proof/`](docs/trace-minus-1-proof/README.md) — [`pisot-minimum.pdf`](docs/trace-minus-1-proof/pisot-minimum.pdf), [`pisot-minimum-easier-to-read.pdf`](docs/trace-minus-1-proof/pisot-minimum-easier-to-read.pdf), [`pisot-minimum-charts.pdf`](docs/trace-minus-1-proof/pisot-minimum-charts.pdf), and replication scripts `enum.txt`/`filt.txt`/`pairs.txt`) proves that **no negative-trace Pisot number exists below degree 16**, matching the degree-16 McKee–Smyth witness ($\beta_1 \approx 2.015560585586$):
  $$P_1(z) = z^{16} + z^{15} - z^{14} - 4z^{13} - 6z^{12} - 7z^{11} - 7z^{10} - 7z^9 - 6z^8 - 4z^7 - 2z^6 - z^5 + z^3 + 2z^2 + 2z + 1,$$
  which satisfies $P_1^*(z) - P_1(z) = z(z-1)[2][3][5][7]$. Earlier project enumeration also reports $P_1$ as unique at degree 16 for trace $-1$ (re-verified for the `d16A` $L=1$ simplex by `stage1_lll.py --self-test`).
- **Beyond Trace −2 ($k = 2, 3, \dots$):**
  Trace $-2$ ($D(2) \stackrel{?}{=} 38$) is our first decisive test beyond $k = 1$, **not** the final target. Because naive enumeration explodes exponentially with degree ($d_3 = 72$, $d_4 = 122$, $\dots$), the deeper objective of exploring the first few cases ($k = 1, 2, 3, \dots$) is to identify **which exact algebraic/geometric inequalities become tight** and uncover a **structural pattern or general obstruction** capable of eliminating almost the entire search space across all $k$.

## Key Guides

- **[GPT-6.3-Astra Results & Exact Residue-Moment Verifier (`docs/ASTRA_RESULTS.md`, `analysis/astra/verify.py`)](docs/ASTRA_RESULTS.md)** — Exact prime-product criterion $r + \sum 1/p > 2k+3$ (explaining MUSE's $k \ge 29$ disproof), proof that prime-product minimizer counts at traces $-1,-2,-3$ are **1, 1, 3** (with two new explicit irreducible degree-72 trace $-3$ Pisot units), direct all-Pisot degree bound $d > k^2/(2\log(k+1))$, and exact pure-Python exclusion of all 250 saved trace $-2$ candidates (solving `A11 d1 L2` in 25 moment prefixes vs >2M LLL nodes).
- **[GPT-6.3-Astra Breakthrough Handoff (`docs/ASTRA_HANDOFF.md`)](docs/ASTRA_HANDOFF.md)** — Handoff brief that framed the analytic & counterexample targets for Astra.
- **[Fable Optimization Results (`docs/FABLE_OPTIMIZATION_RESULTS.md`)](docs/FABLE_OPTIMIZATION_RESULTS.md)** — `enum_q` **v0.4** breakthrough (merged from PR #1): unit-circle Toeplitz/Verblunsky moment bounds, Cohn–Kumar energy-LP majorants, and leaf factored AM-GM — **100×–1,000× faster at $t = 10$**, cutting per-$t$ growth from ~39× to ~6×–14× with verified `420/420` trace −1 parity.
- **[Frontier AI Optimization Handoff (`docs/FABLE_OPTIMIZATION_HANDOFF.md`)](docs/FABLE_OPTIMIZATION_HANDOFF.md)** — Self-contained mathematical & algorithmic brief for frontier AI collaborators (e.g., Fable).
- **[CPU Cluster Pilot & Scalability Guide (`docs/CLUSTER_PILOT.md`)](docs/CLUSTER_PILOT.md)** — Architecture rationale (why CPU cluster over GPU), build instructions, automated strong/weak scaling pilot benchmark (`cluster/pilot_bench.py`), and Slurm array-job deployment (`cluster/slurm_array.sbatch`).
- **[Original Conjecture & Prime Recurrence (`docs/Pisot-family-conjecture.md`)](docs/Pisot-family-conjecture.md)** — Problem background, prime-recurrence family conjecture, and near-integer $\beta_k - (k+1) \sim (k+1)^{-6}$ phenomenon.
- **[Prime Recurrence Construction Proof (`docs/Pisot-prime-family-proof.md`)](docs/Pisot-prime-family-proof.md)** — Inductive proof that every $P_k$ ($k \ge 1$) is an irreducible Pisot polynomial of trace $-k$ and degree $d_k$.
- **[Mathematical Handoff (`docs/muse-handoff.md`)](docs/muse-handoff.md)** — Certified $L$-cap bounds, $\mathbb{Z}[\omega]$ integrality kills, and half-dimension pipeline derivation.

---

## Current Consolidated Search Status (`v0.4.1`, Exploration-Grade Unit Scan)

Under `caps_mode=certified` (units $|c_0|=1$, $d \le 37$, conditional on the LP bounds in `analysis/subagent1_cap_lp.py`), consolidated into `muse-resume/pipeline/stage2_results.jsonl`:

| Half-degree $t$ | Degree $d$ | Tasks Completed | In Progress | AM-GM Survivors | Valid Trace −2 Pisot |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $L = 1$ (exact) | $d = 37$ | Done (`Z[omega]` kill + LP) | — | 0 | **0** |
| $2 \le t \le 8$ | $6\text{–}20$ | **161 / 161** (100%) | 0 | 0 | **0** |
| $t = 9$ | $20\text{–}22$ | **26 / 26** (100%) | 0 | 29 done | **0** (all 29 certified empty) |
| $t = 10$ | $22\text{–}24$ | **33 / 33** (100%) | 0 | 220 done | **0** (all 220 certified empty) |
| $t = 11$ | $24\text{–}26$ | **3 / 34** | 3 | 1 done, 4 active | Pending completion |

- **All 250 saved AM-GM survivors** (29 at $t=9$, 220 at $t=10$, plus the degree-26 `A11 d1 L2` survivor that previously timed out at 2M LLL nodes) are **100% excluded in exact arithmetic** by Astra's residue-moment verifier ([`analysis/astra/verify.py`](analysis/astra/verify.py), 4.5 s total, 1,353 prefixes; `A11 d1 L2` solved in 25 prefixes), and all 249 $t \le 10$ survivors are independently certified empty by `stage1_lll.py`. Note: $t \le 10$ covers all unit degrees $d \le 23$ plus part of $d = 24$ (Case B $d=24,\delta=0$ lies at $t=11$).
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
│   ├── astra/                         # Astra exact residue-moment verifier (verify.py, q.json, results.txt)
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
        ├── stage2_results.jsonl       # Consolidated completed Stage-2 results (376 tasks)
        └── stage2_checkpoint/         # Consolidated resumable split checkpoints (8 active tasks)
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

# Single machine (4 CPU workers, stop after t=9):
python3 worker.py --t-max 9 --caps-mode certified --workers 4 --window 6 --sub-timeout 120

# Single machine (full search up to t=17):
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
