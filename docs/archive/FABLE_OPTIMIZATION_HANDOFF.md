# Frontier AI Optimization Handoff (Fable Brief)

> **Immediate Objective:** Find mathematically sound (zero-false-prune) algorithmic, analytic, or geometric optimizations that dramatically reduce the Stage-2 search tree for $t = 10 \dots 17$ (degree $d = 22 \dots 37$) in the trace $-2$ Pisot polynomial minimality search ($D(2) \stackrel{?}{=} 38$).
>
> **Broader Objective ($k = 1, 2, 3, \dots$):** We are **not** just searching the trace $-2$ case — we ultimately want to understand $D(k)$ for trace $-2, -3, -4, \dots$ ($d_k = 3 + \sum_{j=1}^{2k+2}(p_j-1) = 16, 38, 72, 122, 188, \dots$). By studying the first few cases ($k = 1, 2, 3, \dots$), we are looking for a **structural pattern or general obstruction** that eliminates almost the entire search space across all $k$, rather than relying on brute-force enumeration.
>
> **Key theme requested:** Evaluate whether recent advances in **Euclidean tensor geometry** (and adjacent algebraic/convex geometry: symmetric tensors, moment/Hankel cones, Lorentzian/hyperbolic polynomials, SOS/SDP duals, and Bezoutian/Hermite positive-definiteness) yield sharper in-tree pruning bounds, a fundamentally faster representation, or a uniform-in-$k$ pruning/proof mechanism.

---

## 0. Base Case & Epistemic Boundaries: Trace −1 ($D(1) = 16$)

To keep proved results strictly separate from drafts and conjectures:

- **Proved (computer-assisted draft, unrefereed):** [`docs/trace-minus-1-proof/pisot-minimum.pdf`](trace-minus-1-proof/pisot-minimum.pdf) (independently replicated by two codebases and three exact/certified exclusion tests: Sturm, Schur–Cohn, and `python-flint` Arb/Acb) proves that **no Pisot number of any negative trace has degree $\le 15$**, establishing $D(1) = 16$ together with the degree-16 McKee–Smyth witness:
  $$P_1(z) = z^{16} + z^{15} - z^{14} - 4z^{13} - 6z^{12} - 7z^{11} - 7z^{10} - 7z^9 - 6z^8 - 4z^7 - 2z^6 - z^5 + z^3 + 2z^2 + 2z + 1$$
  ($\beta_1 \approx 2.015560585586$, largest interior conjugate modulus $\approx 0.990889$, $P_1^*(z) - P_1(z) = z(z-1)[2][3][5][7]$).
- **Unit-case degree $\le 16$ certificate attached (`certificates/trace1_d16_certificate.json`):** Regenerated with our current `v0.3` pipeline (`cluster/generate_certificates.py`), unconditionally sweeping all **290** trace −1 unit tasks ($L \ge 1, d \le 16$; 244/244 `RAW`-vs-`OPT` parity verified, 0 mismatches): 804/805 AM-GM simplices certify empty via `stage1_lll.py` and **exactly 1 unique trace −1 Pisot unit** is recovered — $P_1(z)$. (Earlier exhaustive enumeration also reported uniqueness at $d = 16$; non-units $|c_0| \ge 2$ at $d = 16$ are outside this unit-pipeline certificate.)
- **Partial trace −2 certificate attached (`certificates/trace2_partial_certificate.json`):** Compact 21 KB JSON summarizing all 376 completed trace −2 tasks (`t <= 9` 100% complete), 8 active `t = 10` checkpoints (4.78B nodes), SHA-256 hashes, and exact Stage-1 LLL empty-simplex certificates for all 31/31 AM-GM survivors (explicitly marked partial/unit-only/conditional).
- **Proof draft (awaiting independent review):** [`docs/Pisot-prime-family-proof.md`](Pisot-prime-family-proof.md) gives an induction claiming that $P_{k+1} = [p_{2k+3}][p_{2k+4}]P_k - z A_k [p_{2k+3}+p_{2k+4}]$ is an irreducible Pisot unit of trace $-k$ and degree $d_k = 3 + \sum_{j=1}^{2k+2}(p_j - 1)$ for every $k \ge 1$ ($d_2 = 38$, $d_3 = 72$, $d_4 = 122$, $\dots$). If verified, this proves only the *upper bound* $D(k) \le d_k$.
- **Open conjecture:** Minimality $D(k) = d_k$ is **open for every $k \ge 2$**. Moreover, the current `v0.3` trace −2 scan covers **units ($|c_0|=1$) only**, uses `double` arithmetic in `enum_q.c` (exploration-grade, not yet ball-arithmetic certified), and relies on `caps_mode=certified` LP caps from `analysis/subagent1_cap_lp.py` (awaiting independent verification).

**Why this matters for Fable:** Comparing what kills every non-family competitor at $k = 1$ ($d \le 16$) and $k = 2$ ($d \le 37$) is our primary window into **why** the prime-product $A_k = \prod_{j=1}^{2k+2}[p_j]$ appears to be forced at minimal degree — and how to turn that rigidity into a prune (or eventually a proof) that collapses the search space for $k = 2, 3, \dots$ simultaneously.

---

## 1. The Exact Mathematical Problem & Bottleneck

In the half-dimension unit pipeline (`muse-resume/pipeline/`), we search for monic irreducible Pisot polynomials $P(z) \in \mathbb{Z}[z]$ of degree $d \le 37$ and trace $-2$ ($c_0 = \pm 1$).

By the Herglotz / anti-Salem decomposition, each candidate $(P, \text{case} \in \{A, B\}, \delta \in \{0, 1\})$ maps to a **totally positive integer polynomial** of half-degree $t$ (where $d = 2t + \delta + 3$ for Case A and $d = 2t + \delta + 2$ for Case B):

$$Q(y) = L \prod_{j=1}^{t} (y - y_j) = \sum_{k=0}^{t} (-1)^k E_k y^{t-k} \in \mathbb{Z}[y], \qquad E_0 = L \ge 2, \quad E_k = L e_k(y_1, \dots, y_t) \in \mathbb{Z}_{>0}$$

subject to:
1. **Strict root containment:** $0 < y_1 < y_2 < \dots < y_t < 4$ (all $t$ roots real, simple, strictly inside $(0,4)$).
2. **Trace ceiling:** $e_1 = \sum_{j=1}^t y_j < C(\text{case}, t, \delta, L)$, where
   $$C = \begin{cases} \frac{4t + 2\delta - 6 - L}{2} & \text{Case A}, \\ \frac{4t + 2\delta - 4 - L}{2} & \text{Case B}. \end{cases}$$
3. **AM-GM / Residue-Sum Constraint (Stage-2 filter):**
   Reconstructing the reciprocal polynomial $A(z) = (z+1)^\delta z^t Q\!\left(\frac{(z+1)^2}{z}\right)$ of degree $2t + \delta$, the total positive residue budget is
   $$F_0 = \frac{2 a_1}{L^2} - \frac{2(k_{\text{tr}} + \mathbf{1}_A)}{L} - 1 > 0, \qquad a_1 = 2tL - E_1 + \delta L, \quad k_{\text{tr}} = 2.$$
   For $Q$ to survive, the whole-polynomial AM-GM lower bound on the sum of residues must satisfy $\mathrm{LB}(Q) \le F_0$, where:
   $$\mathrm{LB}(Q) = 2t \left( \frac{L^{-d}}{\operatorname{disc}(Q)^2 \, |Q(0)|^{a} \, |Q(4)|^{b} \, L^{-c}} \right)^{\!\frac{1}{2t}} + \text{extra}(|Q(0)|, |Q(4)|),$$
   with $(a, b, c) = (1+\delta,\; 1+\mathbf{1}_A,\; 2t-2+\delta+\mathbf{1}_A)$ and $\text{extra}$ adding $\frac{\delta}{(1+\mathbf{1}_A)|Q(0)|} + \frac{\mathbf{1}_A}{(1+\delta)|Q(4)|}$.
4. **Stage-1 Certification (already fast):** Any $Q$ surviving Stage-2 is passed to `stage1_lll.py` (exact LLL + interval branch-and-bound on the residue simplex). All 31 survivors found to date ($t=9,10$) certify empty in **~0.2 s each**. Stage-1 is **not** the bottleneck.

### Where All the Compute Goes
`muse-resume/pipeline/enum_q.c` enumerates $Q$ top-down via the derivative chain $f^{(t-n)}$ ($n = 1, 2, \dots, t$), choosing integer $E_n = L e_n$ inside the Rolle interleaving interval $(\text{low}, \text{high})$ and finding the $n$ interlaced roots of the level-$n$ derivative by safeguarded Newton-bisection.

- **Empirical growth:** Tree size grows **~25–30× per increment of $t$**.
- At $t \le 8$: completely solved (161/161 tasks, 0 survivors).
- At $t = 9$: **100% complete** (26/26 tasks, ~$10^8$–$10^9$ nodes per hard task); 29 AM-GM survivors, all certified empty.
- At $t = 10$: individual tasks (`A10 d0 L4`, `B10 d1 L2`, etc.) require **$10^9$–$10^{10}$ nodes** (~4.8B nodes already explored across 8 active tasks).
- At $t = 13 \dots 17$: naive extrapolation is $10^{13}$–$10^{21}$ nodes — **exponentially out of reach without stronger in-tree pruning or a structural reformulation**.

---

## 2. What Is Already Implemented in `v0.3` (Do Not Rediscover)

Before proposing optimizations, note everything already live and verified in `muse-resume/pipeline/enum_q.c` and `factor_branch.py`:

| Layer | Technique Already Implemented | File |
| :--- | :--- | :--- |
| Level $n=1$ | AM-GM floor on $E_1$ and $E_{W,1}$, tightened by exact $F_0$-coupled integer floors on $|Q(0)|$ and $|Q(4)|$ from $\text{extra} < F_0$ | `enum_q.c:307-352` |
| Level $n \ge 2$ | Newton + Maclaurin upper bounds on $e_n(y)$ | `enum_q.c:106-112` |
| Level $n \ge 2$ | Future-product bound on $|Q(0)|_{\max} = L \tilde{e}_n (\tilde{e}_n / \tilde{e}_{n-1})^{t-n}$ | `enum_q.c:137-140` |
| Level $n \ge 2$ | Exact `__int128` reflected polynomial $w = 4 - y$ (`EW_n`): positivity, Newton inequality, and $|Q(4)|_{\max}$ future-product bound | `enum_q.c:143-156` |
| Level $n \ge 2$ | Exact `__int128` centered polynomial $u = 2 - y$ (`AU_n`): root-mean-square $Q_{\text{sum}}$ magnitude caps + symmetric tail bounds on $h(\pm 2)$ | `enum_q.c:159-192` |
| Level $n \ge 2$ | **In-tree `whole_lb` AM-GM prune** using $\min(\text{Schur-Hermite}(V),\; \text{Schur}_{[0,4]})$ as $\log \operatorname{disc}_{\max}$ with $Q_{0,\max}, Q_{4,\max}$ | `enum_q.c:171-212` |
| Level $n = t$ | **Exact algebraic leaf discriminant** $\operatorname{disc}(f) = t^t \prod_{i=0}^{t-2} |f(r_i)|$ using cached $h(r_i)$ **before** root-finding, plus **zero root-finding at leaves** | `enum_q.c:197-230` |
| Mod-2 | Exact parity filters ($2 \mid Q(0)$, $2 \mid Q(4)$ for Case B even $d$) | `enum_q.c:129,149` |
| High-$t$ | Disjoint factor-branching over $\{h_3, h_5, h_7, h_{21}, h_{22}\}$ + 3-member Pareto strictly-convex Smyth LP ($\lambda \approx 1.706$) | `factor_branch.py` |
| $L$ caps | 39-polynomial strictly-convex Smyth LP + mod-2 resultant theorem ($L \le 14$ A, $L \le 15$ B at $d \le 37$) | `analysis/subagent1_cap_lp.py` |

---

## 3. High-Leverage Research Angles for Fable

### Angle A: Euclidean Tensor Geometry & Symmetric Tensor / Moment Cones (Primary Interest)
The search space of degree-$t$ totally positive polynomials on $(0,4)$ with fixed prefix $(e_1, \dots, e_n)$ is a slice of the **hyperbolic / real-rooted cone** (a spectrahedral shadow / hyperbolic cone closely linked to symmetric tensors and moment matrices):

1. **Symmetric Tensor / Vandermonde Geometry of Root Measures:**
   Let $\mu = \frac{1}{t}\sum_{j=1}^t \delta_{y_j}$ be the empirical root measure on $(0,4)$. Its power sums $p_k = \sum_{j=1}^t y_j^k$ (determined bijectively from $e_1, \dots, e_n$ via Newton identities!) define symmetric tensors $T_k = \sum_{j=1}^t (1, y_j)^{\otimes k}$ and Hankel moment matrices $H_m = (p_{i+j})_{0 \le i,j \le m}$ and shifted Hankel matrices $\tilde{H}_m = (4p_{i+j+1} - p_{i+j+2})$ (Stieltjes/Hausdorff moment conditions on $[0,4]$).
   - **Concrete question:** At depth $n \in \{3, \dots, t-1\}$ of `enum_q.c`, we know the exact power sums $p_0, \dots, p_n$ (equivalently the leading $n+1$ moments of $\mu$ on $[0,4]$). Currently, `enum_q.c` ONLY uses $p_1$ and $p_2$ (through variance $V$) to upper-bound $\log \operatorname{disc}(Q)$!
   - Can **Euclidean tensor geometry / moment-matrix geometry / Euclidean distance degree** on the truncated Hausdorff moment cone $\mathcal{M}_n([0,4])$ give a **much tighter upper bound on $\log \operatorname{disc}(Q)$** (or on $\log \operatorname{disc}(Q)^2 |Q(0)|^a |Q(4)|^b$) as a function of $(p_1, p_2, \dots, p_n)$ — especially for $n = 3, 4, 5, 6$ where the tree fans out?
   - Specifically: $\log \operatorname{disc}(Q) = \log \det H_{t-1}$ (up to a constant, since $H_{t-1} = V^\top V$ is the Gram matrix of the Vandermonde vectors!). By Fischer's / Hadamard's inequality on the PSD block Hankel matrix $H_{t-1}$:
     $$\det(H_{t-1}) \le \det(H_{\lfloor n/2 \rfloor}) \cdot \det(\text{Schur complement}),$$
     and **every** $k \times k$ principal minor of $H_{t-1}$ (and of the Stieltjes matrices $H^{(0)}, H^{(4)}$ for $y$ and $4-y$) must be strictly positive! Even a $3 \times 3$ or $4 \times 4$ Hankel determinant bound at $n = 4, 6$ directly caps $\operatorname{disc}(Q)$ using $p_3, p_4, p_5, p_6$, which `v0.3` completely ignores!

2. **Euclidean Geometry of Hyperbolic / Lorentzian Polynomials:**
   Totally real polynomials on $(0,4)$ are Lorentzian / real-stable. Can the **log-concavity / Hodge-Riemann / Alexandrov-Fenchel** inequalities on mixed discriminants or Euclidean norms of the derivative-chain tensor tighten the interval $[E_{\min}, E_{\max}]$ or couple $Q(0), Q(4), \operatorname{disc}(Q)$ tighter than independent future-product bounds?

3. **Euclidean Distance to the Discriminant Hypersurface ($\Delta = 0$):**
   In `enum_q.c`, the AM-GM prune kills any $Q$ whose discriminant is too small ($\operatorname{disc}(Q)$ must be *large* to keep $\mathrm{LB}(Q) \le F_0$, whereas integer polynomials with roots packed in $(0,4)$ naturally have tiny discriminants!). That means survivors must sit **far from the discriminant hypersurface** in Euclidean coefficient/moment space. Can a fast geometric bound on the distance from a partial prefix $(e_1, \dots, e_n)$ to the discriminant locus prune dead prefixes at $n = 3, 4, 5$?

### Angle B: Stronger In-Tree Discriminant & Coupled Bounds at $n = 3 \dots t-1$
Right now in `enum_q.c`:
- `cur_log_disc_max` is computed **once at $n = 2$** from $V$ (only $e_1, e_2$) and **never updated** until $n = t$!
- At $n = 3, 4, \dots, t-1$, we ALREADY have the exact roots $r_0 < \dots < r_{n-1}$ of $f^{(t-n)}$ AND the exact integers $E_1, \dots, E_n$!
- **Questions for Fable:**
  1. Given the exact roots $r_0, \dots, r_{n-1}$ of $f^{(t-n)}$, what is the sharpest exact upper bound on $\operatorname{disc}(f)$ in terms of $\operatorname{disc}(f^{(t-n)})$? (Note: by Rolle/Sz.-Nagy/Riesz-type or derivative-discriminant inequalities, $\operatorname{disc}(f)$ is tightly constrained by the spacing of critical points of $f^{(t-n)}$!)
  2. Can we jointly bound $\log(\operatorname{disc}(Q)^2 |Q(0)|^a |Q(4)|^b)$ directly (instead of bounding $\operatorname{disc}(Q)$, $|Q(0)|$, and $|Q(4)|$ separately, which is loose because maximizing $|Q(0)|$ pushes roots toward $4$, maximizing $|Q(4)|$ pushes roots toward $0$, and maximizing $\operatorname{disc}(Q)$ pushes roots to Chebyshev/Fekete nodes)? A **joint** upper bound on $\prod_{i<j}(y_i-y_j)^2 \prod_i y_i^{a/2} (4-y_i)^{b/2}$ via weighted Fekete / Jacobi-polynomial discriminant identities (exact Schur-Jacobi maximum!) should immediately improve `schur04_log` AND the $n \ge 2$ bound!
  3. Notice that at $n=2$, `Q0_max` and `Q4_max` are bounded independently — even a simple **weighted Schur-Jacobi maximum** for $\max_{y \in [0,4]^t} \prod_{i<j}(y_i-y_j)^2 \prod_i y_i^{\alpha}(4-y_i)^{\beta}$ is **closed-form** (known from Stieltjes 1885 / Schur 1918 via Jacobi polynomials $P_t^{(\alpha-1, \beta-1)}$) and strictly tighter than multiplying the three separate maxima!

### Angle C: Algorithmic & Representation Breakthroughs
- **Factor-first / Smyth-dual enumeration:** At $t \ge 10$, almost every surviving $Q$ has very small trace per degree ($e_1 / t < 2$), forcing $Q$ to share small-trace irreducible factors (Smyth/Robinson/McKee-Smyth). Can `factor_branch.py` be extended with a larger irreducible factor bank + tighter LP/SDP duals so $t = 10 \dots 17$ collapses into low-degree residual searches?
- **Exact integer / SIMD / interval arithmetic:** Can the inner Newton-bisection loop in `enum_q.c` (which consumes ~65% of CPU cycles at $n = 3 \dots t-1$) be replaced or accelerated by faster Sturm/Budan-Fourier/Bernstein-basis exclusion, or lazy root-finding (only refining roots to the precision needed to bracket $E_{n+1}$)?

---

## 4. Strict Verification & Acceptance Criteria

Any optimization proposed by Fable **must be 100% sound (zero false prunes)** and pass all three verification gates:

1. **Trace −1 Full Parity Gate (`bench_trace1.py`):**
   ```bash
   cd muse-resume/pipeline
   gcc -O3 -march=native -o enum_q enum_q.c -lm
   python3 bench_trace1.py
   ```
   Must match the exact `420/420` survivor set (0 false prunes) across all 222 trace −1 tasks ($d \le 15$) and recover the unique `d16A` Pisot polynomial.
2. **Stage-1 LLL Control Gate (`stage1_lll.py`):**
   ```bash
   python3 stage1_lll.py --self-test
   ```
   Must recover `d16A` and certify the `B9`/`B10` survivors empty.
3. **Offline Patch & Invariant Test Suite (`analysis/test_patches.py`):**
   ```bash
   python3 analysis/test_patches.py
   ```
4. **Benchmark Speedup Measurement:**
   Compare node counts and wall time against `v0.3` on `B8 d1 L4`, `B9 d1 L4`, and bounded `B10 d1 L2` / `A10 d0 L4` subtasks (via `cluster/pilot_bench.py`).
