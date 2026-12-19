# Handoff for MUSE: Stopping Brute Force & Upgrading the Trace −2 Search

## 1. You Can Stop Searching to Support the General Conjecture

The general conjecture $D(k) = d_k = 3 + \sum_{j=1}^{2k+2}(p_j - 1)$ for all $k \ge 1$ is **refuted for every $k \ge 29$**.

Rewriting the family via the Herglotz quotient $F_k(z) = \frac{P_k^*(z)+P_k(z)}{P_k^*(z)-P_k(z)}$ gives:
$$F(z) = -\frac{2}{z} + 2z + \sum_{j=1}^{r}\frac{1+z^{p_j}}{1-z^{p_j}} - m\frac{1+z}{1-z}.$$
Whenever $r + m$ is **odd** and $\sum_{j=1}^{r}\frac{1}{p_j} > m$, clearing denominators by $T(z) = z(z-1)\prod_{j=1}^r [p_j](z)$ and setting $P = \frac{1}{2}(FT - T)$ yields a **provably irreducible Pisot unit** of degree $3 + \sum_{j=1}^r(p_j-1)$ and trace $-k = -\frac{r+m-3}{2}$.
- The prime-reciprocal sum first exceeds $2$ at $r = 59$ ($p_{59} = 277$, sum $\approx 2.00235$).
- Taking $r = 59, m = 2$ gives an irreducible Pisot unit of **trace $-29$** and **degree $7{,}362$** ($\beta \approx 28.96424$), beating $d_{29} = 7{,}642$ by $280$ degrees.

**Only the specific case $D(2) \stackrel{?}{=} 38$ remains open** (at 6 primes, $\sum 1/p_j \approx 1.344 < 2$, so the $m=2$ loophole does not apply).

---

## 2. Why You Can Abandon Raw Coefficient Brute Force for $18 \le d \le 37$

For **every** Pisot unit $P(z) = z^d + 2z^{d-1} + \dots + c_1 z + c_0$ ($c_0 = \pm 1$) of degree $d$ and trace $-2$, the Blaschke quotient $B(z) = P^*(z)/P(z)$ has winding number $2 - d$ on $|z| = 1$. That forces an **exact unit-circle factorization** without assuming cyclotomic factors:

- **Case A ($c_0 = +1$):** $T(z) := P^*(z) - P(z) = z(z - 1)A(z)$, where $A(z)$ is reciprocal of degree $d - 3$, leading coefficient $L = c_1 - 2 \ge 1$, and **all $d - 3$ roots of $A$ are simple and lie on $|z| = 1$**.
- **Case B ($c_0 = -1$):** $S(z) := P^*(z) + P(z) = -z A_{\text{pos}}(z)$, where $A_{\text{pos}}(z)$ is reciprocal of degree $d - 2$, leading coefficient $L = -(c_1 + 2) \ge 1$, and **all $d - 2$ roots of $A_{\text{pos}}$ are simple and lie on $|z| = 1$**.

In both cases, all residues $r_\zeta = \frac{|P(\zeta)|}{|T'(\zeta)|}$ (or $\frac{|P(\zeta)|}{|S'(\zeta)|}$) at the unit-circle roots $\zeta$ must be **strictly positive** and sum to a fixed budget $F_0$:
$$
F_0 = \begin{cases}
\dfrac{2 a_1}{L^2} - \dfrac{6}{L} - 1 & \text{if } c_0 = +1, \\[8pt]
\dfrac{2 a_1}{L^2} - \dfrac{4}{L} - 1 & \text{if } c_0 = -1,
\end{cases}
\qquad a_1 = A'(0).
$$
Furthermore, for every irreducible factor $g \mid A$ of degree $e$ and leading coefficient $L_g$, $|\operatorname{Res}(P, g)| \ge 1$ gives an exact **AM-GM lower bound** on its residue share:
$$
\sum_{g(\zeta)=0} r_\zeta \;\ge\; e \left( \frac{1}{L_g^d \prod_{g(\zeta)=0} |D'(\zeta)|} \right)^{1/e}
$$
where $D(z) = T(z)$ (for $c_0=+1$, plus $r_1 \ge 1/|A(1)|$) or $D(z) = S(z)$ (for $c_0=-1$). **If the sum of these lower bounds exceeds $F_0$, that $A(z)$ has zero Pisot solutions—no search needed.**

---

## 3. What Is Already Proven Impossible (Drop Immediately)

When $L = 1$, Kronecker's theorem forces $A(z) = \prod_{n \in D} \Phi_n(z)$ (distinct cyclotomics). Exhaustively checking **all** cyclotomic subsets $D$ up to degree 38 against the AM-GM bound yields:

1. **$c_0 = +1, L = 1$ ($c_1 = 3$):** **Zero survivors for $d \le 37$.** The *only* survivor up to degree 38 is $A_2 = [2][3][5][7][11][13]$ at $d = 38$ ($F_0 = 5$, $\text{LB} = 4.656$). **Prune this entire branch below 38.**
2. **$c_0 = -1, L = 1$ ($c_1 = -3$):** **Zero survivors for $d \le 37$ (COMPLETELY KILLED!).** The only AM-GM survivor was odd degree $d = 37$, $A_{\text{pos}} = [2][3][5][7][11][13]$ ($F_0 = 7$, naive AM-GM $\text{LB} = 6.835$). However, at $\omega = e^{2\pi i/3}$ we have $\omega S'(\omega) = 1 - \omega \in \mathbb{Z}[\omega]$ (a primitive element of norm $3$), so $r_\omega = \frac{P(\omega)}{1-\omega} \in \mathbb{R}_{>0}$ with $P(\omega) \in \mathbb{Z}[\omega]$ forces **$r_\omega \in \mathbb{Z}_{>0}$, hence $2r_\omega \ge 2$** (instead of $2/\sqrt{3} \approx 1.1547$). This pushes the exact lower bound from $6.835$ to **$7.680 > 7 = F_0$**. **Prune this entire branch below 38 as well.**
3. **Large $L$ ($L \ge 17$ for $c_0=+1$, $L \ge 20$ for $c_0=-1$):** Using a 10-term Smyth auxiliary function on $y \in (0, 4)$ ($\lambda = 1.7154, C = 2.3130$) coupled with the AM-GM resultant bounds at $\Phi_2, \Phi_3, \Phi_5, \Phi_7$, every $L \ge 17$ (for $c_0=+1$) and every $L \ge 20$ (for $c_0=-1$) is **provably impossible** for all $d \le 37$.

---

## 4. Upgraded Search Plan for the Remaining Branches ($18 \le d \le 37$)

With **all $L = 1$ units completely eliminated**, only two branches remain below degree 38. Replace raw coefficient enumeration with this two-stage pipeline:

### Stage 1: Units with $2 \le L \le 16$ ($c_0 = +1$) or $2 \le L \le 19$ ($c_0 = -1$)
Do **not** search coefficients of $P(z)$. Search only the half-degree polynomial $A(z)$:
1. Substitute $y = z + z^{-1} + 2 \in [0, 4)$ so $A(z)$ (after dividing out $z+1$ if $\deg A$ is odd) becomes a **totally positive polynomial $Q(y) \in \mathbb{Z}[y]$** of degree $t = \lfloor \deg(A)/2 \rfloor$, leading coefficient $L$, and **all roots strictly in $(0, 4)$**.
2. Filter $Q(y)$ immediately by the exact trace ceiling $F_0 > 0$:
   $$
   \sum_{j=1}^t y_j \;<\; 2t + \delta_{\text{odd}} - \begin{cases} 3 + L/2 & (c_0 = +1), \\ 2 + L/2 & (c_0 = -1). \end{cases}
   $$
   Note: all $L = 2$ degree-2 and degree-4 factors paired with $A_1, A_1[11], A_1[13]$ already fail the AM-GM bound, and a Sturm scan of cyclotomic interlacing $L M_a \pm c M_b$ found zero coprime high-$\gamma$ $L = 2, 3$ candidates.
3. Apply the **AM-GM resultant filter** (plus the $\mathbb{Z}[\omega]$ integrality tightening at $\Phi_3$ when $c_0=-1$!) to every surviving $A(z)$.
4. For any $A(z)$ with positive slack, certify its bounded simplex empty (or find a point) using LLL + exact MILP/branch-and-bound.

### Stage 2: Non-units ($|c_0| \ge 2$)
- Here $P^*(z) - P(z)$ is **anti-Salem** (one real reciprocal pair $\gamma > 1, 1/\gamma < 1$, plus $d - 2$ simple roots on $|z| = 1$).
- Keep this as a separate branch: enforce $|c_0| \ge 2$ and test the Schur–Cohn / interlacing conditions directly (since $|c_0| \ge 2$ increases Mahler measure / forces larger dominant root $\beta$, standard bounds on $|P(\pm 1)|$ and $|c_0| < \beta$ prune aggressively).

---

### Quick Sanity Controls for MUSE
Any upgraded solver should recover both known witnesses almost instantaneously:
- **$d = 16$, trace $-1$, $c_0 = +1$, $L = 1$:** $A_1 = [2][3][5][7]$ (simplex LLL recovers $P_1$ in $<10$ samples).
- **$d = 38$, trace $-2$, $c_0 = +1$, $L = 1$:** $A_2 = [2][3][5][7][11][13]$ (simplex LLL recovers $P_2$, $\beta_2 \approx 3.001386942833$, in $<40$ samples).
