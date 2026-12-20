# Research Handoff for GPT-6.3-Astra: Proof or Counterexample of the Negative-Trace Pisot Minimality Conjecture

> **READ THIS FIRST — THE REAL OBJECTIVE:**
> **Do NOT treat this as an exercise in incremental computational shaving.** Getting another 1.5× or 3× constant-factor speedup on a $10^{16}$-node search tree will not settle $D(2) \stackrel{?}{=} 38$, let alone $D(k)$ for $k = 2, 3, 4, \dots$.
>
> **Our goal is a PROOF or a COUNTEREXAMPLE** of the minimum-degree conjecture $D(k) = d_k = 3 + \sum_{j=1}^{2k+2}(p_j - 1)$ — starting with settling $k = 2$ ($D(2) \stackrel{?}{=} 38$) and uncovering a **structural/analytic breakthrough** that either proves a general lower bound for all $k$, collapses the remaining search space to something completely certifiable, or exhibits an explicit counterexample below $d_k$.
>
> Be bold. Think like a number theorist and discrete geometer first, and an algorithm designer second.

---

## 1. The Overall Plan & Epistemic Boundaries

Let $D(k)$ be the least degree of an irreducible Pisot polynomial of trace $-k$ ($k \ge 1$). In [`docs/Pisot-family-conjecture.md`](Pisot-family-conjecture.md) and [`docs/Pisot-prime-family-proof.md`](Pisot-prime-family-proof.md), we study the explicit prime-recurrence family:

$$P_{k+1}(z) = [p_{2k+3}](z)[p_{2k+4}](z)\,P_k(z) - z\,A_k(z)\,[p_{2k+3}+p_{2k+4}](z), \qquad A_k(z) = \prod_{j=1}^{2k+2}[p_j](z),$$

seeded by the McKee–Smyth degree-16 witness $P_1(z)$ ($\beta_1 \approx 2.015560585586$), giving trace $-k$ Pisot units of degree
$$d_k = 3 + \sum_{j=1}^{2k+2}(p_j - 1) \qquad (16,\; 38,\; 72,\; 122,\; 188,\; \dots \text{ for } k = 1, 2, 3, 4, 5, \dots).$$

**Strictly separated epistemic status (do not overstate):**
- **Base case $D(1) = 16$:** Computer-assisted proof draft (unrefereed, independently replicated across two codebases & three exact/certified tests) in [`docs/trace-minus-1-proof/pisot-minimum.pdf`](trace-minus-1-proof/pisot-minimum.pdf) proves no Pisot number of *any* negative trace exists for $d \le 15$ (units and non-units). Our unit pipeline additionally attaches a completion certificate [`certificates/trace1_d16_certificate.json`](../certificates/trace1_d16_certificate.json) showing $P_1(z)$ is the **unique** trace $-1$ Pisot unit of degree $\le 16$.
- **Upper bound $D(k) \le d_k$:** Inductive proof draft awaiting independent review in [`docs/Pisot-prime-family-proof.md`](Pisot-prime-family-proof.md).
- **Minimality $D(k) = d_k$ for $k \ge 2$:** **OPEN CONJECTURE.**
- **Current trace $-2$ unit-case search (`v0.4.1`, [`certificates/trace2_partial_certificate.json`](../certificates/trace2_partial_certificate.json)):**
  - **`t <= 10` ($d \le 24$, all 220 / 220 unit tasks) is 100% complete and all 249 / 249 AM-GM survivors are certified EMPTY by Stage-1 LLL** (`0` valid trace $-2$ Pisot units through $d = 24$).
  - **Caveats:** Units ($|c_0| = 1$) only (non-units $|c_0| \ge 2$ are a separate, incomplete branch in `muse-resume/pipeline/branch_b.py` and `analysis/subagent3_nonunit.py`); conditional on `caps_mode=certified` LP caps from `analysis/subagent1_cap_lp.py`; exploration-grade `double` arithmetic in `enum_q.c` (verified 0 false prunes on trace $-1$, not yet ball-arithmetic certified).
- **Ultimate vision:** We are not only chasing $k = 2$; we are exploring the first few cases ($k = 1, 2, 3, \dots$) to discover **why** (or whether!) the prime-product structure $A_k = \prod_{j=1}^{2k+2}[p_j]$ is forced, and to turn that rigidity into a general obstruction that eliminates almost the entire search space across all $k$.

---

## 2. What Fable Already Achieved (`v0.4`) + Hot-Loop Polish (`v0.4.1`)

Full mathematical write-up & proofs: [`docs/FABLE_OPTIMIZATION_RESULTS.md`](FABLE_OPTIMIZATION_RESULTS.md).

Fable shifted viewpoint from roots $y_j \in (0, 4)$ of $Q(y)$ to the **$N = 2t$ unit-circle roots** $z_j^{\pm 1}$ of $A_0(z) = z^t Q((z+1)^2/z)$ and their exact integer power sums $c_k = \sum_j (z_j^k + z_j^{-k}) = S_k / L^k$, adding three sound prunes in `muse-resume/pipeline/enum_q.c`:

1. **Toeplitz feasibility + Verblunsky product (§3.1):**
   $$\Delta_z = \det T_{N-1} = N^N \prod_{j=0}^{N-2}(1 - \alpha_j^2)^{N-1-j}, \qquad |f(4)| = \prod(1-\alpha_j), \qquad f(0) = \prod(1+(-1)^j\alpha_j),$$
   enforcing $\alpha_j^2 < 1$ (truncated Hausdorff moment feasibility on $[0, 4]$) and coupling $\operatorname{disc}(f), f(0), f(4)$ jointly.
2. **Cohn–Kumar Energy-LP Majorant with Endpoint Charges (§3.2):**
   Using Hermite majorants $K_M(\varphi) = \kappa_0 + \sum_{k=1}^{M-1}\kappa_k \cos(k\varphi) \ge \log|2\sin(\varphi/2)|$ ($\kappa_k \le 0$) and fractional charges $q_{-1} = \delta/2$, $q_{+1} = \mathbf{1}_A/2$:
   $$\log D \;\le\; \kappa_0\Bigl(N+\sum q\Bigr)^2 - \Bigl(N+\sum q^2\Bigr)K_M(0) - \sum_{w\neq w'}q_w q_{w'}K_M(\theta_w-\theta_{w'}) + \sum_{k=1}^{n}\kappa_k\Bigl(c_k + \sum_w q_w w^k\Bigr)^2.$$
   This yields both an $E_n$ interval tightener before the loop and a weighted-$\ell^2$ ellipsoid constraint on the power sums $c_1, \dots, c_n$.
3. **Leaf-level factored AM-GM (§3.4):** Splits off cyclotomic factors of $Q$ of degree $\le 3$ in C (`__int128` exact remainders), cutting emitted $Q$ by ~450×.
4. **Hot-loop `v0.4.1` polish (ours):** Transposed `ck_kap_T_[n][m]` for stride-1 SIMD, ran Energy-LP before Levinson (skipping Levinson + 3× `logl()` on pruned candidates), and sparsified redundant high-$M$ bank entries (`1.34×` extra wall speedup, `420/420` exact trace $-1$ parity verified).

### Measured Impact & Remaining Wall (Calibrated on GCP `c4-highcpu-32` Spot)
- **`t = 10` total nodes** collapsed **45×** (from ~80B in `v0.3` → **~1.3B** pure `v0.4` nodes; cleared 100% locally in 32 min on 8 cores!).
- **Growth per $t$** dropped from ~39× → **~6× ($L=2$), ~9× ($L=3$), ~14× ($L=4$)**.
- **Calibrated Emerald Rapids GCP Spot cost (`$0.010/vCPU-hr`):**
  - `t = 11`: ~15.6B nodes (~$0.15) · `t = 12`: ~187B (~$2.00) · `t = 13`: ~2.25T (~$23)
  - **`t = 14`: ~27T (~$267) · `t = 15`: ~323T (~$3.2k) · `t = 16`: ~3.9Q (~$37k) · `t = 17`: ~46.6Q (~$449k)**
- **The crucial takeaway from Fable §5:** At $L = 2$, `v0.4` ALREADY reaches $t = 17$ at ~$2 \times 10^{11}$ nodes (~$30 on GCP!). The **entire** remaining exponential wall at $t = 14 \dots 17$ comes from **$L \ge 3$** and **prefix-projection bloat**: in `B9 d1 L4`, **86% of all nodes (7.6M / 8.4M)** sit in the bottom 3 levels (`n = 6, 7, 8`) because the feasible body is razor-thin in directions involving the *last* coefficients.

---

## 3. Forensic Findings from ALL 249 AM-GM Survivors Through $t = 10$ ($d \le 24$)

After completing `t <= 10` (220/220 tasks), we ran a full forensic sweep over all **249 AM-GM survivors** (29 at $t=9$, 220 at $t=10$; all 249 certified **EMPTY** by `stage1_lll.py`). Four striking empirical laws emerged:

### Observation 1 — The Razor-Thin Slab Law: **`|Q(1)| = 1` for 249 / 249 (100.0%) of all survivors!**
| Evaluation point | Min | Max | `% with |Q| <= 2` | Top observed values |
| :--- | ---: | ---: | ---: | :--- |
| **`Q(1)`** ($\Phi_3$, $z = e^{\pm 2\pi i/3}$) | **`-1`** | **`+1`** | **100.0%** | `+1` (216), `-1` (33), **`0` (0!)** |
| **`Q(2)`** ($\Phi_4$, $z = \pm i$) | `-4` | `+4` | **97.2%** | `+1` (91), `0` (59), `-1` (49), `±2` (43) |
| **`Q(0)`** ($\Phi_2$, $z = -1$) | `-5` | `+9` | `6.4%` | `+5` (66), `+4` (65), `+3` (42), `±6..9` |
| **`Q(3)`** ($\Phi_6$, $z = e^{\pm \pi i/3}$) | `-21` | `+149` | `7.2%` | `3, 5, 7, 1, 13, 11` |
| **`Q(4)`** ($z = +1$) | `+13` | **`+7,201`** | `0.0%` | wide spread up to `7,201` |

- Not a single survivor had $Q(1) = 0$ (killed by $\mathbb{Z}[\omega]$ integrality / factored $\Phi_3$ bound), and **not a single survivor had $|Q(1)| \ge 2$**.
- Trace $-2$ crowds roots near $y \in (0, 2.5)$ (away from $y = 4$), blowing up $Q(4)$ while crushing $Q(1)$ and $Q(2)$ into tiny integer slabs.
- Yet `enum_q.c` currently puts Cohn–Kumar charges ONLY at $z = \pm 1$ ($y = 0, 4$) — it is completely blind to $Q(1)$ and $Q(2)$ until the leaf!

### Observation 2 — Extreme Concentration vs. Sterile Compute Peak
- **249 / 249 (100.0%)** of all $t \le 10$ survivors live in **`case = B, delta = 1`** and **$L \in \{2, 3, 4, 5\}$** (`L=2`: 2, `L=3`: 114, `L=4`: 131, `L=5`: 2).
- **`case = A` (`A0`, `A1`), `B0`, and all `L >= 6` produced ZERO survivors through $t = 10$!**
- Yet at $t = 10$ under pure `v0.4`, compute **peaked at $L = 6, 7$**:
  - `B10 d1 L2`: 1.15M · `L3`: 22.5M · `L4`: 112M · `L6`: **258.6M** · `L7`: **130.7M** · `L8`: 25.5M · `L9`: 2.49M · `L10`: 0.19M.
- Over **75% of all `t = 10` compute** went into **`L >= 6` and `case = A`**, which had **0 survivors**!

### Observation 3 — Survivors Are Predominantly Irreducible
- **162 / 249 (65.1%)** are **irreducible** over $\mathbb{Z}$ (degree 9 or 10).
- **79 / 249 (31.7%)** have 2 factors — led by $y - 2$ ($\Phi_4$, 59/249 = 23.7%) and $h_{18}(y) = y^3 - 6y^2 + 9y - 3$ (18/249 = 7.2%); **0 / 249** contain $y - 1$ ($\Phi_3$).
- This confirms Fable §5: fixed-factor branching over small cyclotomics does not cut the core irreducible $L = 3, 4$ tree.

### Observation 4 — Razor-Thin AM-GM Slack & Trivially Empty Stage-1 Simplices
- Slack $F_0 - \mathrm{LB}$: median **`0.0237`** (max `0.1465`, min `0.0001`), with $F_0 \in [0.375, 1.500]$ (median `0.556`) and $E_1$ strictly in `79.4%–91.0%` of its range (median `87.9%`).
- Stage-1 LLL: median **64 branch-and-bound nodes** (max 8,664) — every single $t \le 10$ simplex was trivially empty.

---

## 4. What We Demand from GPT-6.3-Astra (High-Ambition Targets)

We want you to think big and attack the **structural heart** of the problem. Please seriously investigate the following five breakthrough directions:

### Breakthrough 1 — General-$k$ Analytic Lower Bound (Turning Fable §6 into a Proof)
In [`docs/FABLE_OPTIMIZATION_RESULTS.md`](FABLE_OPTIMIZATION_RESULTS.md) §6, Fable proved that just the **$r = 1$ term** of the Cohn–Kumar Energy-LP gives, for $L = 1$ (Case A, $\delta = 1$):
$$\Bigl(1 - \frac{2}{N}\Bigr)\Bigl(k + \frac{F_0 + 1}{2}\Bigr)^2 \;\le\; N\log F_0 + O(\log N) \;\;\Longrightarrow\;\; N \gtrsim c\,\frac{k^2}{\log k},$$
already matching the quadratic order of $d_k \sim 2k^2 \log k$ up to logs!
- **Challenge:**
  1. Why is there still a $\log^2 k$ gap between $k^2 / \log k$ and $2k^2 \log k$? Because the $r = 1$ continuous energy bound ignores **integrality** ($Q \in \mathbb{Z}[y]$) and **higher-harmonic Ramanujan-sum interference** ($c_2^2, c_3^2, \dots$).
  2. For $L = 1$ (cyclotomic $A_0 = \prod \Phi_m$), each prime $\Phi_p$ has Ramanujan sum $c_r(p) = -1$ for $p \nmid r$ and $p - 1$ for $p \mid r$, minimizing higher-harmonic energy $\sum_{r \ge 1} |\kappa_r| c_r^2$. Can you **prove** (analytically or via an explicit optimization dual) that distinct small primes $\{2, 3, 5, 7, \dots, p_{2k+2}\}$ are forced at minimal degree for $L = 1$ — or establish an explicit lower bound on $D(k)$ valid for all $k \ge 1$?
  3. Can you couple the **Cohn–Kumar Fourier energy functional** with **Smyth's auxiliary-function integrality measures** into a single unified variational / LP / SDP problem over probability measures on $[0, 4]$ (or $\mathbb{T}$) that enforces *both* large discriminant and integer-polynomial structure simultaneously?

### Breakthrough 2 — Kill the Sterile $L \ge 5$ / $L \ge 6$ Peak Analytically!
At $t = 10$, `L >= 6` had **0 survivors** yet consumed the bulk of compute; meanwhile at $L = 2$, `v0.4` already reaches $t = 17$ in ~$2 \times 10^{11}$ nodes (~$30 on GCP).
- **Challenge:** Our current $L$-caps (`analysis/subagent1_cap_lp.py`: $L \le 14$ A, $L \le 15$ B at $d \le 37$) were derived *before* Fable's Cohn–Kumar Energy-LP existed — they only used the Smyth LP on $e_1$ and mod-2 resultants!
- **Key question:** If you couple Fable's exact Cohn–Kumar Energy-LP constraint $\sum |\kappa_r| c_r^2 \le (d+N)\log L + N\log F_0$ directly to the 39-polynomial Smyth auxiliary-function LP (or a sharper SDP/moment-SOS relaxation on $[0, 4]$), how far down do the certified $L$-caps drop for $d \le 37$?
  - Dropping the cap from $L \le 15$ down to **$L \le 4$ or $L \le 5$** (or proving **case A** empty for $L \ge 3$!) would instantaneously wipe out >90% of the entire $t = 11 \dots 17$ search space!

### Breakthrough 3 — Break the Prefix-Projection Barrier (`v0.5`: Dual-Basis / Slab Geometry)
Fable §5 proved that *no* prefix-only bound in $(E_1, \dots, E_n)$ can eliminate the bottom-3-level blowup, and our $t \le 10$ forensics just revealed the **exact thin directions**: **`|Q(1)| = 1` (100%), `|Q(2)| <= 2` (97.2%), `|Q(0)| <= 9` (100%)**.
- **Challenge:** Design a **non-prefix enumeration or hybrid pruning architecture** that exploits these thin cyclotomic evaluation slabs directly:
  - E.g., **shifted-basis enumeration around $y = 1$** ($R(u) = Q(1 + u)$, where the constant term is $Q(1) \in \{-1, 0, +1\}$!), OR **interpolation/dual-basis lattice enumeration** ordering $(Q(1), Q(2), Q(0), E_1, E_2, \dots)$ first and intersecting with the curved power-sum ellipsoid + real-rootedness cone, OR **bottom-up / meet-in-the-middle** combining a prefix $(E_1 \dots E_m)$ with a thin low-degree cyclotomic-evaluation suffix!
  - Even inside `enum_q.c`, test whether adding **Theorem §3.2 test charges at $\omega, \bar\omega$ ($y=1$) and $\pm i$ ($y=2$)** yields rigorous upper bounds $B_1, B_2$ on $|Q(1)|, |Q(2)|$ that prune the bottom 3 levels!

### Breakthrough 4 — Actively Hunt for a Counterexample (Including Non-Units $|c_0| \ge 2$!)
Do not assume the conjecture $D(2) = 38$ (or $D(3) = 72$) is true!
- **Challenge:**
  1. Audit the **non-unit branch ($|c_0| \ge 2$)** (`muse-resume/pipeline/branch_b.py`, `analysis/subagent3_nonunit.py`), which has NOT been exhaustively searched and still has unproved gaps (e.g. $c_0 \le -10$, $c_1$ bounds, even-$d$ root location). Could a **non-unit** Pisot polynomial of trace $-2$ exist with degree $d \in [18, 37]$?
  2. Check whether modifying the prime-recurrence construction (e.g. swapping a prime pair, using non-cyclotomic small-trace factors, or relaxing $P^* - P = z(z-1)A$ to $L \in \{2, 3, 4\}$ with $|Q(1)| = 1$ at $t = 11 \dots 16$) can **construct** an explicit counterexample of degree $< 38$ (or $< 72$ for trace $-3$)!
  3. **Targeted hot-zone counterexample hunting (`cluster/hunt_counterexample.py`):** Because 100% of our $t \le 10$ AM-GM survivors cluster in `B1` (`L = 2..4`, `F0 ∈ [0.35, 1.6]`, `|Q(1)| = 1`, `|Q(2)| <= 2`), we also run an isolated heuristic hunter focused strictly on that hot zone for higher $t$ ($t = 11 \dots 17$ at trace $-2$) and higher traces ($k = 3, 4, \dots$). Any single verified Pisot polynomial found below $d_k$ immediately refutes $D(k) = d_k$!
  4. Notice also that in our speculative run we already hit one `A11 d1 L2` ($d = 26$) AM-GM survivor (`Q = [2, -35, 261, -1086, 2774, -4511, 4691, -3058, 1195, -259, 27, -1]`, $F_0 = 1.5, \mathrm{LB} = 1.458$) whose Stage-1 LLL simplex exceeded 2M nodes (`BUDGET_EXCEEDED` in `certificates/trace2_partial_certificate.json`) — certifying or tightening Stage-1 for higher-$t$ simplices (e.g. adding the AM-GM/integrality inequalities directly as linear cuts in the LLL branch-and-bound) is also worth checking!

### Breakthrough 5 — Upgrading Exploration-Grade Bounds to Proof-Grade Certificates
If a combination of Breakthroughs 1–3 makes $d \le 37$ computationally reachable, remember that `enum_q.c` currently uses `double` arithmetic with heuristic margins (`1e-6`–`1e-13`). Sketching a clean **interval / ball-arithmetic certification layer** (like `docs/trace-minus-1-proof/`'s exact Sturm + `python-flint` Arb/Acb replication) will be essential to turn any eventual completion into a publishable, refereed proof.

---

## 5. Verification & Discipline Contract

- **Zero overstatement:** Keep proved theorems, proof drafts, conditional bounds, exploration-grade numerical scans, and open conjectures strictly separated.
- **Zero false prunes:** Any change to `enum_q.c` / `stage2.py` / `stage1_lll.py` MUST pass:
  ```bash
  gcc -O3 -march=native -Wall -o muse-resume/pipeline/enum_q muse-resume/pipeline/enum_q.c -lm
  python3 analysis/test_v04_bounds.py
  python3 muse-resume/pipeline/stage1_lll.py --self-test
  python3 muse-resume/pipeline/bench_trace1.py          # exact 420/420 parity, 0 false prunes
  python3 analysis/parity_slices.py
  ```
- **Positive controls:** Must never prune $P_1$ (`d16A`, trace $-1$), $P_2$ (`d38A`, trace $-2$), or $P_3$ (`d72A`, trace $-3$).
- **Key repo entry points:**
  - `docs/FABLE_OPTIMIZATION_RESULTS.md` — Fable's `v0.4` proofs & §5–§6 diagnosis
  - `docs/Pisot-family-conjecture.md` & `docs/Pisot-prime-family-proof.md` — conjecture & construction proof draft
  - `docs/trace-minus-1-proof/pisot-minimum.pdf` — $D(1) = 16$ proof draft
  - `certificates/trace1_d16_certificate.json` & `certificates/trace2_partial_certificate.json` — compact machine-readable completion certificates (including all 249 $t \le 10$ survivors)
  - `muse-resume/pipeline/enum_q.c`, `stage2.py`, `stage1_lll.py`, `branch_b.py`
  - `analysis/subagent1_cap_lp.py`, `analysis/subagent3_nonunit.py`
