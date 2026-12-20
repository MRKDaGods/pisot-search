# Dual-Basis Enumeration Experiments & Negative Results

*Date: 2026-12-19 | Reference baseline: `enum_q` v0.4.1 / v0.5 (`55702cd`)*

Following Fable's §5.2 observation ([`docs/FABLE_OPTIMIZATION_RESULTS.md`](FABLE_OPTIMIZATION_RESULTS.md)) that the feasible region of $Q(y)$ is razor-thin in the evaluation functionals $Q(0), Q(1), Q(2)$ (which depend on the *last* coefficients $E_{t-2}, E_{t-1}, E_t$), we tested two concrete dual-basis approaches to break the `(E_1, ..., E_n)` prefix projection barrier. Both are documented here as **negative / low-ROI routes** so future collaborators do not repeat them.

---

## 1. Exact Geometric Measurements (`B9 d1 L4` and `B10 d1 L4`)

### 1a. Coordinate bounding-box collapse in $Q(1+v)$
Across all 113 `B10 d1 L4` ($t=10, L=4$) AM-GM survivors:

| Basis | Coordinate spans | Axis-aligned box volume |
| :--- | :--- | ---: |
| Standard $Q(y) = \sum (-1)^j E_j y^{t-j}$ | `3, 36, 242, 859, 1731, 2025, 1355, 496, 90, 7` | `3.33 × 10²²` |
| Shifted $Q(2+u)$ | `5, 21, 68, 107, 145, 82, 64, 36, 14, 3` | `8.79 × 10¹⁴` |
| **Shifted $Q(1+v) = \sum b_k v^k$** | **`3, 11, 11, 47, 19, 71, 24, 34, 18, 3`** | **`1.01 × 10¹²`** (`3 × 10¹⁰×` smaller) |

*Note:* Because $(E_1, \dots, E_n) \mapsto (b_{t-1}, \dots, b_{t-n})$ is a unimodular triangular bijection on $\mathbb{Z}^n$, top-down enumeration in $Q(1+v)$ visits the exact same number of nodes as `enum_q.c`. Only a **non-triangular** coordinate change (or bottom-up order) can change the tree size.

### 1b. Exact Cohn–Kumar upper bounds on $|Q(y_p)|$ at interior points
Adding a conjugate pair of charges $q$ at $w = e^{\pm i\theta}$ ($\cos\theta = (y_p - 2)/2$) to Fable's Cohn–Kumar energy-LP bound yields rigorous upper bounds $\log(|Q(y_p)|/L) \le (\mathrm{CK}_q(c_1,\dots,c_n) - \log D_{\min}) / (4q)$. On `B9 d1 L4` ($F_0 = 0.50$) and `B10 d1 L4` ($F_0 = 0.375$), these bounds are remarkably tight by mid-tree:

| Depth $n$ | `B9 d1 L4`: $|Q(0)|$ / $|Q(1)|$ / $|Q(2)|$ | `B10 d1 L4`: $|Q(0)|$ / $|Q(1)|$ / $|Q(2)|$ |
| :--- | :--- | :--- |
| `n = 1` | `99.8` / `54.3` / `540.2` | `152.6` / `69.5` / `629.7` |
| `n = 3` | `40.9` / `5.6` / `52.0` | `62.8` / `7.7` / `61.5` |
| `n = 5` | `32.5` / `3.5` / `30.2` (and $|Q(0.5)| \le 1.3$) | `44.6` / `4.5` / `37.9` |
| `n = t-2` | `29.7` / `2.8` / `13.7` | `40.0` / `3.1` / `13.7` |

---

## 2. Approach A (Dead End): Lagrange Divided-Difference Clipping Inside `(E_1..E_t)`

Using the exact identity
$$(-1)^n E_n = \sum_{m=0}^{t-n} \frac{Q(y_m) - P_{\text{pref}}(y_m)}{\prod_{j \ne m}(y_m - y_j)}$$
with 8 Cohn–Kumar probe points $y_p \in \{0, 0.25, 0.5, 1, 1.5, 2, 2.5, 3\}$ (2 charges each, 16 variants) and multi-stencil intersections for $t - n \le 5$, we clipped `[Emin, Emax]` before the candidate loop in a prototype `enum_q_dual.c` (removed after testing).

**Measured results (exact `Q` parity verified on `P1` and all test tasks):**

| Task | `v0.4.1` nodes (wall) | Dual-clip nodes (wall) | Node cut | Wall speedup |
| :--- | ---: | ---: | ---: | ---: |
| `A6 d1 L1` (`P1`, tr −1) | `49` | `43` | `1.14×` | — |
| `B9 d1 L2` | `189,473` (`0.59s`) | `173,446` (`0.64s`) | `1.09×` | `0.92×` |
| `B9 d1 L3` | `2,417,104` (`8.20s`) | `2,301,199` (`9.14s`) | `1.05×` | `0.90×` |
| `B9 d1 L4` | `8,431,291` (`28s`) | `8,077,456` (`33s`) | `1.04×` | `0.85×` |

**Why it failed to give a 10× win:** Even though level-4 nodes dropped `17%` (`99,951 → 83,155`) and `325k` dead nodes were killed on `B9 d1 L4`, clipping inside the `(E_1..E_n)` prefix tree still pays for the fat projection of the thin $Q(1)$ slab onto early prefixes. **Not merged.**

---

## 3. Approach B (Dead End at `n = 1`): Bottom-Up `Q(1+v)` Enumeration via Bernstein–Cauchy Bounds

To enumerate $Q(1+v) = b_0 + b_1 v + \dots + L v^t$ bottom-up (`b_0 = Q(1)` first, then `b_1 = Q'(1)`, `b_2 = Q''(1)/2`, ...), we need rigorous upper bounds on $|b_k|$ knowing only `E_1` (`n = 1`).

**Exact derivation:** For any complex $y = 2 + \rho e^{i\alpha} + \rho^{-1} e^{-i\alpha}$ on the Bernstein ellipse $\mathcal{E}_\rho$ ($\rho > 1$),
$$\log\frac{|Q(y)|}{L} = t\log\rho - \sum_{m=1}^{\infty} \frac{\rho^{-m}}{m}\cos(m\alpha)\,c_m.$$
Bounding $\sum_{m \ge 2}$ by Cauchy–Schwarz against Fable's Cohn–Kumar ellipsoid $\sum_{m=2}^{M-1}|\kappa_m|(c_m + \text{off}_m)^2 \le B_M$ and applying Cauchy's integral formula around $\mathcal{E}_\rho$ gives rigorous upper bounds on every $|b_k|$ at `n = 1`:

| Coefficient of $Q(1+v)$ (`B10 d1 L4`, `E_1=64`) | Bernstein–Cauchy bound (`n=1`) | Actual survivor range |
| :--- | ---: | :--- |
| `|b_0| = |Q(1)|` | `1,615` (`69.5` via direct CK) | `[-1, 1]` |
| `|b_1| = |Q'(1)|` | `875.5` (`ρ = 1.35`) | `[-8, 1]` |
| `|b_2| = |Q''(1)/2|` | `646.8` (`ρ = 1.35`) | `[-17, -13]` |
| `|b_3|` | `585.8` (`ρ = 1.50`) | `[-10, 27]` |

**Why naive bottom-up fails:** Because $\mathcal{E}_\rho$ must wrap around $y = 4$ (where $|Q(4)| \sim 10^3\text{–}10^4$), the `n = 1` bounds on `|b_1|, |b_2|` are ~`100×` looser than actual survivor spans, giving `~1,750 × 1,290 ≈ 2.2M` pairs at depth 2 — far worse than `v0.4.1`'s `534` nodes at depth 2. Bottom-up enumeration mirrors top-down enumeration: it fixes $Q(1)$ early at the cost of losing $c_2, c_3, \dots$ until the end.

---

## 4. What Remains Promising for Future Breakthroughs
1. **Simultaneous curved-body lattice enumeration:** Finding a way to enumerate integer points inside the *intersection* of the Cohn–Kumar ellipsoid (in $c$-coordinates) and the $Q(0), Q(1), Q(2)$ slabs without projecting onto either coordinate prefix alone.
2. **Energy-LP-coupled $L$-caps:** Tightening `analysis/subagent1_cap_lp.py` with Fable's Cohn–Kumar energy bound to eliminate the sterile high-$L$ tasks (`L = 6..12`, ~80% of compute) analytically before enumeration.
3. **Analytic degree lower bounds:** Extending Astra's §3 `Res(P, P*)` identity ([`docs/ASTRA_RESULTS.md`](ASTRA_RESULTS.md)).
