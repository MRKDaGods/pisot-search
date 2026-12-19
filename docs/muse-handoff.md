# Handoff for MUSE: Stopping Brute Force & Upgrading the Trace −2 Search

*Updated with certified bounds from Smyth LP optimization (`subagent1_cap_lp.py`), low-$L$ search (`subagent2_lowL_hunt.py`), and non-unit analysis (`subagent3_nonunit.py`).*

---

## 1. Stop Searching to Support the General Conjecture

The general conjecture $D(k) = d_k = 3 + \sum_{j=1}^{2k+2}(p_j - 1)$ for all $k \ge 1$ is **refuted for every $k \ge 29$**.

The Herglotz quotient $F(z) = \frac{P^*(z)+P(z)}{P^*(z)-P(z)}$ has the closed form:
$$F(z) = -\frac{2}{z} + 2z + \sum_{j=1}^{r}\frac{1+z^{p_j}}{1-z^{p_j}} - m\frac{1+z}{1-z}.$$
Whenever $r + m$ is **odd** and $\sum_{j=1}^{r}\frac{1}{p_j} > m$, setting $T(z) = z(z-1)\prod_{j=1}^r [p_j](z)$ and $P = \frac{1}{2}(FT - T)$ yields a **provably irreducible Pisot unit** of degree $3 + \sum_{j=1}^r(p_j-1)$ and trace $-k = -\frac{r+m-3}{2}$.
- $\sum_{j=1}^{59} 1/p_j \approx 2.00235 > 2$ ($p_{59} = 277$). Taking $r = 59, m = 2$ gives an irreducible Pisot unit of **trace $-29$** and **degree $7{,}362$** ($\beta \approx 28.96424$), beating $d_{29} = 7{,}642$ by $280$ degrees.

**Only the specific case $D(2) \stackrel{?}{=} 38$ remains open.** Across all targeted attacks below degree 38 (134,838 low-$L$ unit candidates, 918 positive-slack simplices, and non-unit Herglotz/perturbation scans), **zero counterexamples were found**.

---

## 2. What Is Already 100% Proven Impossible for Trace −2 ($d \le 37$) — Prune Immediately

### Units ($c_0 = \pm 1$)
For every trace $-2$ Pisot unit $P(z) = z^d + 2z^{d-1} + \dots + c_1 z + c_0$:
- **$c_0 = +1$:** $T(z) = P^*(z) - P(z) = z(z-1)A(z)$, $\deg A = d - 3$, $L = c_1 - 2 \ge 1$, all roots of $A$ simple on $|z|=1$, $F_0 = \frac{2a_1}{L^2} - \frac{6}{L} - 1 > 0$.
- **$c_0 = -1$:** $S(z) = P^*(z) + P(z) = -z A(z)$, $\deg A = d - 2$, $L = -(c_1 + 2) \ge 1$, all roots of $A$ simple on $|z|=1$, $F_0 = \frac{2a_1}{L^2} - \frac{4}{L} - 1 > 0$.

**Certified eliminations:**
1. **ALL $L = 1$ units ($c_1 = 3$ for $c_0 = +1$, $c_1 = -3$ for $c_0 = -1$) are 100% impossible for every $d \le 37$.**
   - $c_0 = +1, L = 1$: exhaustive cyclotomic AM-GM check leaves **0** survivors for $d \le 37$; unique survivor at $d = 38$ is $A_2 = [2][3][5][7][11][13]$.
   - $c_0 = -1, L = 1$: the sole naive AM-GM survivor ($d = 37$, $[2][3][5][7][11][13]$, naive LB $6.835 < 7$) is killed by exact $\mathbb{Z}[\omega]$ integrality at $\omega = e^{2\pi i/3}$ ($\omega S'(\omega) = 1-\omega \implies r_\omega \in \mathbb{Z}_{>0} \implies 2r_\omega \ge 2$, pushing LB to **$7.680 > 7$**).
2. **Certified degree-dependent upper caps on $L$** (via strict-convexity certified 39-polynomial Smyth LP with non-monic auxiliary terms + exact mod-2 resultant theorem for $c_0=-1$, even $d$):

| $d_{\max}$ | Remaining $L$ ($c_0 = +1$) | Remaining $L$ ($c_0 = -1$) |
|---:|:---:|:---:|
| 22 | $2 \le L \le 6$ | $2 \le L \le 9$ |
| 25 | $2 \le L \le 9$ | $2 \le L \le 10$ |
| 28 | $2 \le L \le 9$ | $2 \le L \le 12$ |
| 30 | $2 \le L \le 11$ | $2 \le L \le 13$ |
| 32 | $2 \le L \le 11$ | $2 \le L \le 13$ |
| 34 | $2 \le L \le 12$ | $2 \le L \le 14$ |
| 35 | $2 \le L \le 13$ | $2 \le L \le 14$ |
| 36 | $2 \le L \le 13$ | $2 \le L \le 15$ |
| 37 | $2 \le L \le 14$ | $2 \le L \le 15$ |

*(At $d = 37, c_0 = +1, L = 14$ and $d = 36, c_0 = -1, L = 15$, only $S = \emptyset, \delta_{\text{odd}} = 0$ survives with tiny slack $< 0.028$ and $a_1$ pinned to 2–4 integers.)*

### Non-Units ($|c_0| \ge 2$)
1. **Schur–Smyth $\beta$ ceiling:** For $d \le 37$, $\beta < 11.0533 \implies |c_0| \le 11$ (tighter at lower $d$: $|c_0| \le 5$ for $d \le 20$, $\le 7$ for $d \le 24$, $\le 8$ for $d \le 28$, $\le 9$ for $d \le 32$, $\le 10$ for $d \le 36$).
2. **Exact $c_1$ bounds (Theorem 1):**
   - $c_0 \ge 2 \implies c_1 \ge (c_0 + 1)^2$, and $S(z) = P^*(z) + P(z)$ **always** has $d - 2$ simple unit-circle roots plus one real Salem pair $(\gamma_+, 1/\gamma_+)$ with $\gamma_+ > 1$.
   - $c_0 \le -2 \implies c_1 \le -|c_0|(|c_0| + 2)$.
3. **Totally-positive Smyth reduction kills all $c_0 \le -10$ for every $d \le 37$**, leaving only **$c_0 \in [-9, -2]$** and **$c_0 \in [2, 11]$**, with $c_1$ pinned at $d = 37$ to:
   - **$c_0 \in [2, 11]$:** $c_0=2: [9,27]$; $3: [16,40]$; $4: [25,52]$; $5: [36,66]$; $6: [49,80]$; $7: [64,95]$; $8: [81,109]$; $9: [100,124]$; $10: [121,139]$; $11: [144,154]$.
   - **$c_0 \in [-9, -2]$:** $c_0=-2: [-21,-8]$; $-3: [-32,-15]$; $-4: [-43,-24]$; $-5: [-55,-35]$; $-6: [-67,-48]$; $-7: [-78,-63]$; $-8: [-91,-80]$; $-9: [-103,-99]$.

---

## 3. Upgraded Half-Dimension Pipeline for MUSE ($18 \le d \le 37$)

Stop enumerating raw coefficients of $P(z)$ in $\mathbb{Z}^d$. Both remaining branches drop to **half-degree totally positive polynomials in $y = z + z^{-1} + 2$**:

### Branch A: Units ($2 \le L \le 14$ for $c_0 = +1$, $2 \le L \le 15$ for $c_0 = -1$)
1. Enumerate half-degree $Q(y) \in \mathbb{Z}[y]$ of degree $t = \lfloor \deg(A)/2 \rfloor$, leading coeff $L$, all roots in $(0, 4)$, satisfying $\sum y_j < 2t + \delta_{\text{odd}} - (3 + L/2)$ (for $c_0=+1$) or $-(2 + L/2)$ (for $c_0=-1$).
2. Filter by the **AM-GM resultant bound** (plus $\mathbb{Z}[\omega]$ integrality at $\Phi_3$ and mod-2 divisibility $2 \mid Q(0)$ for $c_0=-1$, even $d$).
3. For any surviving $A(z)$, certify its bounded open simplex $\{r_j > 0 : \sum w_j r_j = F_0\}$ empty via **exact MILP / branch-and-bound**.
   - *Priority note from `subagent2_lowL_hunt.py`:* For $L = 3, 4$, surviving simplices have volume $10^{1.5}$–$10^{4.4}$ times *smaller* than the lattice covolume; for $L = 2, c_0 = +1$, only 32 positive-slack $A(z)$ were found, and all LLL probes hit boundary points only.

### Branch B: Non-Units ($c_0 \in [-9, -2] \cup [2, 11]$)
1. For **$c_0 \in [2, 11]$**: search half-degree totally positive $Q_S(y)$ of degree $m = \lfloor d/2 \rfloor$, leading coeff $L_S = c_0 + 1$, with $m - 1$ roots in $(0, 4)$, $1$ root $> 4$, and exact root sum $\sum y_j = d - \frac{c_1 + 2}{c_0 + 1}$ over the narrow $c_1$ window above.
2. For **$c_0 \in [-9, -2]$**: search half-degree totally positive $Q_T(y)$ of degree $m = \lfloor (d-1)/2 \rfloor$, leading coeff $L_T = |c_0| + 1$, all roots $> 0$ (at most 1 root $> 4$), and exact root sum $\sum y_j = d - 2 + \frac{c_1 - 2}{|c_0| + 1}$ over the narrow $c_1$ window above.
3. Reconstruct candidate $P(z)$ via the exact residue/interlacing conditions + $P(1) \le -1$, $(-1)^d P(-1) \ge 1$, and fast $O(d^2)$ Schur–Cohn testing.

---

### Sanity Controls
- **$d = 16$, trace $-1$, $c_0 = +1$, $L = 1$:** $A_1 = [2][3][5][7]$ (recovered in $< 10$ LLL samples).
- **$d = 38$, trace $-2$, $c_0 = +1$, $L = 1$:** $A_2 = [2][3][5][7][11][13]$ ($\beta_2 \approx 3.001386942833$, recovered on **sample 1**).
