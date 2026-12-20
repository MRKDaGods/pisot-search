# Negative-Trace Pisot Minimality Search

Computational and analytic research into **minimal-degree irreducible Pisot polynomials of negative trace** ($-1, -2, -3, \dots$).

> **Live Cluster Dashboard:** https://d-day.github.io/pisot-search/dashboard.html

---

## Core Research Goals

1. **Explore the near-integer prime recurrence:** Starting from McKee–Smyth's degree-16 trace $-1$ polynomial $P_1$, the recurrence
   $$P_{k+1}(z) = [p_{2k+3}](z)[p_{2k+4}](z)P_k(z) - z A_k(z)[p_{2k+3} + p_{2k+4}](z)$$
   produces trace $-k$ Pisot units whose dominant root $\beta_k$ sits **just above the integer $k + 1$** ($\beta_k - (k+1) \sim (k+1)^{-6}$), with degrees $16, 38, 72, 122, 188, \dots$
2. **Find minimal polynomials & test uniqueness at trace −2:** Determine the minimal degree $D(k)$ for small negative traces — and specifically for **trace −2**, settle whether $D(2) = 38$ and **whether $P_2(z)$ is unique** at degree 38.
3. **Crush computational complexity until the structure is clear:** Drive down the exponential search cost of enumerating and verifying candidates until either a counterexample appears or the tight algebraic/analytic obstructions reveal a general proof.

---

## Epistemic Status

| Claim | Status | Key Reference & Caveats |
| :--- | :--- | :--- |
| **$D(1) = 16$** (no negative-trace Pisot number has degree $\le 15$) | **Computer-assisted proof (draft, unrefereed)** | [`docs/trace-minus-1-proof/pisot-minimum.pdf`](docs/trace-minus-1-proof/pisot-minimum.pdf). All degrees $d \le 15$, all traces $\le -1$, units & non-units; replicated by two codebases and three exact checks. |
| **Uniqueness of $P_1$ at $d = 16$ (trace −1)** | **Unit certificate attached** | [`certificates/trace1_d16_certificate.json`](certificates/trace1_d16_certificate.json) (290 unconditional unit tasks, 804/805 empty, uniquely recovers $P_1$). Non-units ($|c_0| \ge 2$) at $d=16$ are outside this unit certificate. |
| **Prime-product optimum $d_k^{\text{prime}} = 3 + \sum_{j=1}^{r_*}(p_j - 1)$** | **Proof drafts (unrefereed)** | [`docs/ASTRA_RESULTS.md`](docs/ASTRA_RESULTS.md) §1–2, [`docs/Pisot-prime-family-proof.md`](docs/Pisot-prime-family-proof.md), [`verdict.md`](muse-resume/handoff_verify/herglotz/verdict.md). Within $P^*-P = z(z-1)\prod_{p\in S}[p]$, existence holds iff $r + \sum 1/p > 2k+3$: matches $r_*=2k+2$ for $1 \le k \le 28$, **disproves** naive $r=2k+2$ for all $k \ge 29$ ($d_{29}^{\text{prime}} = 7{,}362$ vs $7{,}642$). Prime-product minimizer counts at traces $-1, -2, -3$ are **1, 1, 3** (two new irreducible $d=72$ trace $-3$ units found). |
| **Global minimality $D(k) = d_k^{\text{prime}}$ & trace −2 uniqueness** | **Open conjecture ($k \ge 2$)** | Global minimality over *all* Pisot polynomials (and uniqueness of $P_2$ at $d=38$) remains open for every $k \ge 2$. |
| **All-Pisot degree lower bound** $d > \frac{(k+\beta-\beta^{-1})^2}{2\log\beta} > \frac{k^2}{2\log(k+1)}$ | **Analytic proof draft** | [`docs/ASTRA_RESULTS.md`](docs/ASTRA_RESULTS.md) §3. Holds for units & non-units alike; immediately gives $\beta < 12$, $|P(0)| \le 11$ for $k=2, d \le 37$. |
| **Trace −2 unit scan (`t <= 10` complete; `t = 11` running on GCP)** | **Partial scan (exploration-grade, conditional)** | [`certificates/trace2_partial_certificate.json`](certificates/trace2_partial_certificate.json). Units ($|c_0|=1$) only, conditional on `analysis/subagent1_cap_lp.py` $L$-caps, `double`-precision `enum_q`. Independently replicated on `t <= 10` with 0 diffs (PR #2). All 250 saved candidates (`t <= 10` + `A11 d1 L2`) excluded in exact arithmetic by [`analysis/astra/verify.py`](analysis/astra/verify.py). |

---

## Current Trace −2 Search Status (`v0.5`, Units $|c_0|=1$)

| Half-degree $t$ | Degree $d$ | Tasks Done | AM-GM Survivors | Valid Trace −2 Pisot |
| :--- | :--- | :--- | :--- | :--- |
| $L = 1$ (exact) | $d = 37$ | Complete | 0 | **0** |
| $2 \le t \le 8$ | $6\text{–}20$ | **161 / 161** (100%) | 0 | **0** |
| $t = 9$ | $20\text{–}22$ | **26 / 26** (100%) | 29 | **0** (all excluded) |
| $t = 10$ | $22\text{–}24$ | **33 / 33** (100%) | 220 | **0** (all excluded) |
| $t = 11$ | $24\text{–}26$ | Running on GCP | In progress | **0** so far |

*Note:* $t \le 10$ covers all unit degrees $d \le 23$ plus part of $d = 24$ (Case B $d=24, \delta=0$ sits at $t=11$). Completing $t = 11$ closes all unit degrees through $d = 25$.

---

## Documentation Map

### Active Research & Engineering
- [`docs/Pisot-family-conjecture.md`](docs/Pisot-family-conjecture.md) — Conjecture background & near-integer $\beta_k - (k+1) \sim (k+1)^{-6}$ phenomenon.
- [`docs/Pisot-prime-family-proof.md`](docs/Pisot-prime-family-proof.md) — Inductive existence proof draft for $P_k$.
- [`docs/trace-minus-1-proof/README.md`](docs/trace-minus-1-proof/README.md) — Trace −1 ($D(1) = 16$) proof package & replication scripts.
- [`docs/FABLE_OPTIMIZATION_RESULTS.md`](docs/FABLE_OPTIMIZATION_RESULTS.md) — `enum_q` **v0.4** breakthrough (Toeplitz/Verblunsky + Cohn–Kumar Energy-LP + leaf factored AM-GM; ~45× fewer nodes at $t=10$).
- [`docs/ASTRA_RESULTS.md`](docs/ASTRA_RESULTS.md) — Prime-product classification (1/1/3 minimizers, two new $d=72$ trace −3 units), all-Pisot degree bound, and exact residue-moment verifier (`analysis/astra/verify.py`, wired into `stage1_lll.py`).
- [`docs/CLUSTER_PILOT.md`](docs/CLUSTER_PILOT.md) — CPU cluster scaling pilot, GCP Spot runbook, and budget guard.

### Archive (Dead Ends & Superseded Handoffs)
- [`docs/archive/README.md`](docs/archive/README.md) — Summary of what didn't work (`S`-mode fixed-factor branching, dual-basis Lagrange prefix clipping, bottom-up `Q(1+v)` Bernstein–Cauchy bounds) plus older handoff briefs.

---

## Quick Start

```bash
# Build enum_q (v0.5) and run self-tests
bash cluster/build_linux.sh

# Run Astra's exact residue-moment verifier on the partial certificate (~4.5s)
python3 analysis/astra/verify.py certificates/trace2_partial_certificate.json

# Run trace -1 parity benchmark (420/420 exact parity)
cd muse-resume/pipeline && python3 bench_trace1.py

# Run trace -2 search locally (example: t = 9..10 on 4 cores)
cd muse-resume/pipeline
python3 worker.py --t-min 9 --t-max 10 --caps-mode certified --workers 4 --window 6 --sub-timeout 120
```

See [`docs/CLUSTER_PILOT.md`](docs/CLUSTER_PILOT.md) for GCP Spot deployment (`cluster/gcp_run_t10_11.sh`), budget protection (`cluster/gcp_budget_guard.py`), and Slurm array jobs.
