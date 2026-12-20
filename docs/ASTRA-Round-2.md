# ASTRA Round 2 • Negative-trace Pisot search

Research response to [PR #4](https://github.com/d-day/pisot-search/pull/4) at [7c033bc](https://github.com/d-day/pisot-search/tree/7c033bcddc242c0bb16ceba87247f78fe414cfac). Proof drafts and reproducible experiments. No priority claim.

Drew (d-day) identified the prime recurrence, near-integer phenomenon, centered real conjugate, contrast with the degree-17 example and the concentration of search cost at high L. The results below build on those observations, the Round 1 note, MUSE’s Herglotz representation and Fable’s energy bounds.

## Findings

| Question | Answer and scope |
|---|---|
| Centered root | A single series yields the near-integer expansions for both exterior and interior roots. Schwarz–Pick bounds the full Blaschke product for both unit signs. |
| High L | The coupled numerical screen reduces the reported degree-37 ceilings from 14/15 to 13/14. It does not justify removing all L ≥ 7. |
| Uniqueness | Within **all L = 1 unit denominators**, including composites and both signs, the known degree-38 polynomial is unique through degree 38. This uses the exact enumeration below and the Round 1 prime-class proof. |
| Trace −3 | The same extension leaves just the known denominator through degree 72, hence exactly three polynomials in that restricted class. |
| Saved candidates | Exact integer replay excluded 5,086/5,086. The cheapest parity change alone excluded 1,877. |

**Open.** The global minimum and uniqueness at trace −2 still require L ≥ 2 and non-unit work. Rechecking saved rows cannot validate missing branches, upstream floating-point decisions or unproved caps.

## 1. Drew’s centered conjugate

Write $[p]=(z^p-1)/(z-1)$ and $S$ for the first $2k+2$ primes. Put $\omega_S(n)=\#\{p\in S:p\mid n\}$. For $|x|>1$ define

$$E_S(x)=\sum_{n\ge2}(\omega_S(n)-1)x^{-n}.$$

For the original recurrence let $T=P^*-P=z(z-1)\prod_{p\in S}[p]$. The Round 1 formula gives

$$F(x)=\frac{P^*+P}{T}=2x-2/x+\sum_{p\in S}\frac{1+x^p}{1-x^p}-\frac{1+x}{1-x}=2x-(2k+1)-2E_S(x).$$

The last equality follows by expanding the geometric series. At the exterior root $F(\beta)=1$. At a positive interior root $F(1/\alpha)=-1$ by inversion. Therefore

$$\beta=k+1+E_S(\beta),\qquad \alpha^{-1}=k+E_S(\alpha^{-1}).$$

The coefficients vanish for 2 through 5. At 6 the two primes 2 and 3 give the first excess count. They vanish again at 7, 8 and 9, and the next excess occurs at 10. The bound $|\omega_S(n)-1|\le n$ makes the tail uniform in k. Thus for $m=k+1$ and $m=k$, respectively,

$$x=m+m^{-6}+m^{-10}+O(m^{-11}).$$

To justify the expansion, on $[m-1/2,m+1/2]$ we have $E=O(m^{-6})$ and $E'=O(m^{-7})$, giving one solution there for large m. Replacing x by m in E costs $O(m^{-13})$. In particular $\alpha=k^{-1}-k^{-8}+O(k^{-12})$. This calculation applies to the original family, not automatically to the two modified degree-72 examples.

**One deep root.** On any fixed circle $|z|=r<1$, $|z E_S(1/z)|$ is bounded independently of k. For large k, Rouché applied to $1-kz-zE_S(1/z)$ gives exactly one root inside. These zeros are exactly the interior zeros of P there, since the reciprocal difference has no nonzero pole inside. Reality follows by conjugation, positivity by the expansion. Moreover every other interior modulus exceeds the product of the remaining moduli, $1/(\alpha\beta)=k/(k+1)+O(k^{-7})$. This proves concentration, without assuming it.

**Correction to the brief.** Every positive constant term forces a root in $(0,1)$ by $P(1)<0$, including positive non-units. This sign argument alone supplies neither uniqueness nor depth. A negative constant term gives no analogous sign change.

### A two-sided Blaschke estimate

Let $P=z^d+kz^{d-1}+\cdots+c_1z+c_0$, $s=\operatorname{sign}(c_0)$, $m=|c_0|$, $q=s(c_1-kc_0)$ and $b=1/\beta$. Since $mb<1$,

$$f(z)=s\frac{P(z)}{P^*(z)}\frac{1-\beta z}{\beta-z}$$

is analytic in the disk after cancellation, with unit boundary modulus. Its absolute value at b is the full product C of Round 1. Direct expansion gives $f(0)=mb$ and $f'(0)=bq-m(1-b^2)$. The Schur transform $h=(f-mb)/(z(1-mbf))$ maps the disk to itself. Set

$$a=h(0)=\frac{bq-m(1-b^2)}{1-m^2 b^2},\quad h_\pm=\frac{a\pm b}{1\pm ab},\quad J(v)=\frac{mb+bv}{1+mb^2v}.$$

By Schwarz–Pick, $|a|\le1$ and $h_-\le h(b)\le h_+$. J is increasing and nonnegative on this interval, so $J(h_-)\le C\le J(h_+)$. This uses both the constant term and the linear coefficient for every sign. It also gives $(m-1)(\beta+m/\beta)\le q\le(m+1)(\beta-m/\beta)$.

For units $q=L$ and the upper bound simplifies to

$$C\le U=\frac{L}{L+(\beta-1)^2(1-\beta^{-2})}.$$

This bound includes Case B even without a centered root. For the original family $L=1$, the single real root and the two-sided estimate both give $C\sim k^{-2}$, so $C^2\sim k^{-4}$. The resulting asymptotic degree improvement from this term alone tends to **two degrees**.

| Witness | Upper bound on full C² | Round 1 real degree threshold at its β | With U |
|---|---:|---:|---:|
| P1 | 0.31651 | 4.53 | 5.35 |
| P2 | 0.04808 | 9.91 | 11.29 |
| P3 | 0.01123 | 16.43 | 18.05 |

These are conditional evaluations at fixed β, not global degree bounds of 16, 38 or 72.

For any Pisot candidate take $U=J(h_+)$ and use $s_n=\operatorname{Tr}(\beta^n)$. For any finite M the Round 1 identity yields

$$2d\log\beta\ \ge\ \log |P(1)P(-1)|-2\log U+
\sum_{n=1}^M (s_n-\beta^n+b^n)^2/n.$$

Indeed the diagonal resultant factors give $P(1)P(-1)$ up to sign and the off-diagonal factors form the square of a nonzero symmetric algebraic integer in the roots, hence of an integer. Newton identities pin $s_n$ to a residue class modulo n given the earlier coefficients. With only k known, add at least $\operatorname{dist}(\beta^2-b^2,k^2+2\mathbb Z)^2/2$ for the second term. Its maximum is 1/2, too small to close the gap. Higher terms with known prefixes can be used directly.

## 2. Energy and the cap experiment

Use the entire pole set, including endpoints, $N=d-2$, $D=P^*-sP$, $D=zH$. For units H has leading coefficient of magnitude L. Write $F=2P^*/D-1$, $r_\zeta=-P^*(\zeta)/(\zeta D'(\zeta))>0$ and $W=\sum r_\zeta$. As in Round 1, the winding of $P^*/P$ forces all N crossings of s to be simple and decreasing. Comparing coefficients in the partial fractions gives

$$-\sum_{\zeta}\zeta=k+L(1+W)/2,\qquad L^2 W\in 2\mathbb Z-L^2.$$

With $\Delta$ the squared absolute Vandermonde on these N poles, $\prod r_\zeta\ge L^{-d-N}/\Delta$ by the integer resultant. Apply Fable’s uncharged kernel at order N to the **whole** pole set, keeping the first harmonic. For $N\ge2$,

$$W\ge L^{-2-2/N}\exp\!\left[\frac{1-2/N}{N}\big(k+L(1+W)/2\big)^2\right].$$

Iterate the increasing right side from the Hadamard floor and round up on the W grid after each iteration. A lower bound at any iteration is sufficient. In the exploratory code a floor above 3 is weakened to 3 and iterations stop after 25 rounds at most.

For each LP branch let $W\ge B$ be the resulting floor and $W\ge\sum_m\kappa_m R_m^{-1/d_m}$ the fixed-factor mass bound. Take weight w on B and $1-w$ on the sum before minimizing the repository’s logarithmic penalties in $R_m$. The two bounds concern the same mass, so adding them without weights would double count it.

| Maximum degree | Existing A/B | Coupled experiment A/B |
|---:|---:|---:|
| 25 | 9 / 10 | 7 / 9 |
| 28 | 9 / 12 | 9 / 11 |
| 30 | 11 / 13 | 9 / 12 |
| 32 | 11 / 13 | 10 / 12 |
| 34 | 12 / 14 | 11 / 13 |
| 35 | 13 / 14 | 12 / 13 |
| 36 | 13 / 15 | 12 / 14 |
| 37 | 14 / 15 | 13 / 14 |

**Experimental only.** The run used the existing LP's floating arithmetic, factor cases and outer caps. It checks all residual degrees in those cases. It does not independently prove coverage of those branches, endpoints or all larger L. A grid check and safety margins cannot replace directed rounding. Do not use this table as a proof-grade cutoff. It does not support eliminating the observed L = 7 peak or predicting a 40–70% saving.

## 3. Extending uniqueness to all monic unit denominators

For $L=1$, Kronecker gives a squarefree cyclotomic denominator $A=\prod_{m\in S}\Phi_m$, $m>1$. The pole polynomial H additionally has $\Phi_1$ in Case A. Let $r=-\sum_{m\in S}\mu(m)$, with μ the Möbius function. Then $W=2(r-k-\mathbf1_A)-1$ must be positive. The degree is $2+\mathbf1_A+\sum_{m\in S}\varphi(m)$.

**Component lemma.** Link two factors if their absolute resultant exceeds one. For every connected component the total mass is a positive integer. If the component polynomial J has $J(1)$ odd, the mass is even.

To see this, decompose $P^*/D$ into its polynomial part, the simple pole at zero and proper fractions for each component. The fraction $B/J$ has integral numerator because the complementary factors and z are invertible modulo J over the integers by unit resultants. Its value at zero is the component mass by partial fractions, since each pole contributes $r_\zeta\zeta/(\zeta-z)$. At 1, when $J(1)$ is odd, the component has no 1 pole and conjugation gives half the mass. Thus $2B(1)=J(1)$ times the mass, proving evenness. A cyclotomic value at 1 is even or zero only for index 1 or powers of 2.

For each orbit of size $f=\varphi(m)$ the norm inequality and AM–GM give a mass of at least

$$f\left(|\operatorname{disc}\Phi_m|\prod_{j\ne m}|\operatorname{Res}(\Phi_m,\Phi_j)|\right)^{-1/f},$$

where j runs over the other poles’ indices. The discriminant magnitude is $m^f/\prod_{p\mid m}p^{f/(p-1)}$. For $j>m$ the absolute resultant is $p^{\varphi(m)}$ if $j/m$ is a power of the prime p, otherwise one.

The script uses integer powers to round each lower bound **down** to multiples of $10^{-7}$, adds within a component and rounds **up** to the allowed integer or even integer. Summing across components gives an exact exclusion if the sum exceeds W.

**Completeness.** The inequality $\varphi(m)^2\ge m/2$ follows by prime powers, with a possible factor 1/2 only at 2. Hence the finite sieve through $2(d-2)^2$ is enough. Indices are ordered by totient and selected once. Each further selection can raise r by at most one and costs at least the current totient. The recursion skips a subtree only when even that optimistic r cannot exceed k.

| Trace | Through degree | Case A with W positive | Case B with W positive | Remaining index sets |
|---:|---:|---:|---:|---|
| −1 | 16 | 20 | 125 | A, first four primes |
| −2 | 38 | 2,746 | 13,339 | A, first six primes |
| −3 | 72 | 503,795 | 2,190,272 | A, first eight primes |

Thus the Round 1 prime-orbit classification gives 1, 1 and 3 polynomials respectively **over the full L = 1 class**. The −2 monic branch had already been studied by MUSE. This supplies an independent enumeration, including the boundary degree and extending to −3. The component lemma also works for any monic component with unit resultant against its entire complement, even if the latter is nonmonic.

## 4. Cheap parity rule and exact residue replay

**Odd Case B.** For $d=2t+3$, $D=P^*+P=-z(z+1)z^tQ(2+z+1/z)$. Hence $P(1)=-Q(4)$ and $|D'(-1)|=|Q(0)|$. Since $P(-1)\equiv P(1)\equiv Q(0)\pmod2$ and $P(-1)\ne0$,

$$r_{-1}\ge \frac{1+\mathbf1_{2\mid Q(0)}}{|Q(0)|}.$$

This is a one-bit improvement to the usual endpoint floor. It should apply only to this sign and parity, including when computing a factored bound for the original Q. In a shared search keep the other case alive if it passes.

**Moment test.** Remove the guaranteed endpoint masses and call the remaining mass M, including endpoint excess. Now $N=2t$ counts just the non-endpoint poles. A lower bound on the product of their masses is

$$U=\left[L^4\operatorname{disc}(Q)^2 |Q(0)|^{1+\delta}|Q(4)|^{1+\mathbf1_A}\right]^{-1}.$$

This is the whole-polynomial resultant formula in q_search, obtained by multiplying the derivatives over conjugate pairs. Let u be uniform on the N poles and p the remaining residue distribution divided by M, including any excess at the endpoints. If $M^N<N^N U$, reject. Otherwise

$$D_{\rm KL}(u\Vert p)\le\frac1N\log\frac{M^N}{N^N U}.$$

Pinsker's inequality for the cosine moment gives, with $c_j$ the unweighted power sum of the N poles and $v_j$ the remaining unnormalized moment,

$$|v_j-Mc_j/N|^2\le (2M^2/N)\log(M^N/(N^NU)).$$

One shared radius replaces eight resultant calculations per harmonic in the earlier verifier. For a rational argument $2^s x$ with $1\le x<2$, use the upper bound $0.693148s+(x-1/x)/2$, rounded upward. The latter inequality follows by differentiation. The script uses BigInt throughout candidate decisions.

As in Round 1, enumerate coefficients of $G=P^*/D$ starting with $-1/(Lz)+(1+W)/2$. The jth positive coefficient equals the full residue moment plus $1/L$ at j = 1 only. The next coefficient of DG must be integral and obey reversal after the midpoint. Scale by $2 L^{h+2}|Q(0)|A(1)$ at depth h so all included grid values and Newton sums are exact integers.

The residual Toeplitz matrix is strictly positive definite through order $j<N$ since at least N distinct poles carry positive mass. The script uses the integer Levinson recursion. With current and preceding determinants C and B, scaled predictor a with $a_0=B$, and $r=\sum_{i<j}a_i v_{j-i}$, require $|r|<C$. The next determinant is $(C^2-r^2)/B$ and the new predictor is $(C a-r\,\mathrm{reverse}(a))/B$ after appending a zero to a. These are the usual prediction-error identities with denominators cleared. At larger orders the script switches to the original full measure and checks exact positive definiteness directly through $d-3$. If a path limit is exceeded, it retains the input for further work.

| Independent replay mode | Excluded | Forwarded | Seconds |
|---|---:|---:|---:|
| Endpoint parity with whole AM–GM | 1,877 | 3,209 | 3.489 |
| Six moments, 24 paths per level | 3,518 | 1,568 | 4.257 |
| Full depth, 24 paths per level | 4,941 | 145 | 5.359 |
| Full depth, 20,000 paths per level | 5,086 | 0 | 9.817 |

One Windows run with Node 22.24.0, sequential timings after control checks and input parsing. These are alternative modes. They include recomputing the discriminant. A C leaf already has that quantity. No end-to-end production speedup is claimed.

Without the parity improvement, the endpoint-only test excluded zero and the full 24-path run excluded 4,892. Without Pinsker, keeping parity and positivity, the full 24-path run excluded 4,891. The strongest reason to add parity first is how early and cheaply it acts.

The controls follow the actual coefficient paths for the original degrees 16, 38 and 72 and Drew’s degree-17 B example through the lesser of 14 moments or $d-3$. They do not substitute for the full production parity suite. Changing the endpoint floor intentionally changes **denominator survivors**, so test the difference against exact empty-simplex certificates and preserve valid Pisot outputs. The code is a standalone research replay for this snapshot.

## Reproduction and references

Extract the archive and run these from its directory. The reduced rows file contains only case, delta, degree, L and Q. The original repository certificate can be supplied in its place. Run the cap experiment from a trusted checkout at the linked revision because it executes a modified in-memory copy of the repository's Python LP script.

~~~sh
python cyclo2.py
node moments.cjs rows2.json
# From the root of the PR #4 checkout
python /path/to/caps_full.py
~~~

The archive includes the replay and cap logs. No repository files were modified remotely.

- [Brief and project context](https://github.com/d-day/pisot-search/blob/7c033bcddc242c0bb16ceba87247f78fe414cfac/docs/ASTRA_ROUND2_BRIEF.md), [Round 1](https://github.com/d-day/pisot-search/blob/7c033bcddc242c0bb16ceba87247f78fe414cfac/docs/ASTRA_RESULTS.md), [Fable kernel](https://github.com/d-day/pisot-search/blob/7c033bcddc242c0bb16ceba87247f78fe414cfac/docs/FABLE_OPTIMIZATION_RESULTS.md).
- [McKee and Smyth, interlacing](https://arxiv.org/abs/1008.0731) and [cyclotomic resultants](https://mathworld.wolfram.com/CyclotomicPolynomial.html) give background on the construction and arithmetic.
- [Roy and Yatsyna, 2026](https://arxiv.org/abs/2608.00778) concerns Salem numbers. [Giraudin, 2026](https://arxiv.org/abs/2609.29298) concerns limiting normalized trace for totally positive algebraic integers. Neither theorem supplies a finite cutoff for the nonmonic denominators here.
