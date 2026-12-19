# Trace −2 search | Enforce interlacing before completing b

**Recommendation.** Test this as an extra exact pruning rule in the existing fixed-a search. The earlier family scores remain optional queue priorities. Keep the sign and slope sieve, coprimality check, certified root order and final Pisot verification. This note gives a necessary condition and a pilot experiment. It does not establish minimality or a production speedup.

## Setup and the key change

Use the existing odd padding $N=2m+1$, $N-d\ge2$. To cover $d\le37$ at once use $N=39$, $m=19$, $S_a=35$, $S_b=37$. Smaller stages work too. Assume the established reduction for $F=x^{N-d}P$, $t=2+x+x^{-1}$,

$$
F-F^*=(x-1)x^m a(t),\qquad F+F^*=(x+1)x^m b(t).
$$

Both auxiliaries are monic integral, $a\equiv b\bmod 2$, and the required order is

$$
0<a_1<b_1<\cdots<a_{m-1}<b_{m-1}<a_m,\qquad b_{m-1}<4<b_m.
$$

The final two roots $a_m,b_m$ need not be ordered. **Replace the last root of a by the smaller of that root and 4** when constructing the test polynomial

$$
h(t)=\prod_{i=1}^{m-1}(t-a_i)\,(t-\min(a_m,4)).
$$

Now $h_1<b_1<h_2<b_2<\cdots<h_m<b_m$ strictly. This works even when $a_m>b_m$. Never assume full interlacing with the original a in that case. Keep checking $b(4)<0$ independently.

## Why this reaches partial coefficients

For monic polynomials in this strict order, partial fractions give

$$
\frac{b(t)}{h(t)}=1-\sum_i\frac{w_i}{t-h_i},
\qquad w_i=-b(h_i)/h'(h_i)>0.
$$

At every root $s$ of $h'$, we have $b'(s)=h(s)\sum_i w_i/(s-h_i)^2$. These signs alternate, ending negative at the rightmost critical point. Hence $b'$ has one root between each pair of successive critical points and one to their right, exhausting its degree. The same order holds for the derivatives. Normalize both to monic and repeat.

Write $b(t)=\sum_{j=0}^m c_j t^{m-j}$. At depth $k$ define

$$
H_k=\frac{h^{(m-k)}}{(m-k)!},\qquad
B_k=\frac{b^{(m-k)}}{(m-k)!}
=\underbrace{\sum_{j<k}\binom{m-j}{k-j}c_jt^{k-j}}_{R_k(t)}+c_k.
$$

For the increasing roots $s_1,\ldots,s_k$ of $H_k$ we need

$$
(-1)^{k-i+1} B_k(s_i)>0,\qquad 1\le i\le k.
$$

**Only the next integer coefficient is unknown.** All later coefficients disappeared under differentiation. The nodes depend solely on a, so cache them once per a. At $k=2$, the left sign is positive and the right sign negative. This is a useful indexing check.

## Implementation for the journaled search

Start with $c_0=1,c_1=-S_b$. At each depth $k=2,\ldots,m$ use the existing coefficient box, alternating signs and parity. Write $a[j]$ for the coefficient of $t^{m-j}$ in a.

 ```text
lo, hi = current inclusive integer bounds
for i = 1 .. k:
    [L,U] = certified enclosure of R_k(s_i)
    if (k-i) is even:                 # B_k(s_i) < 0
        hi = min(hi, ceil(-L) - 1)
    else:                             # B_k(s_i) > 0
        lo = max(lo, floor(-U) + 1)
    if lo > hi: return
first = lo + ((a[k] - lo) mod 2)
for c_k in first, first+2, ..., hi:
    continue existing recursion
```

Use outward rounding throughout. If $a_m>4$, isolate $a_m$, divide a synthetically by $t-a_m$ using interval arithmetic and multiply by $t-4$. Otherwise use a directly. Certify each degree-k node list by k disjoint brackets exhibiting opposite endpoint signs. All nodes lie in $(0,5)$. Refine precision or fall back to the old search on uncertainty. Zero within a value interval never establishes equality. Keep exact gcd at leaves, especially when a and b share roots.

For speed, cache the binomial-weighted node powers or use interval Horner. Try the outer nodes first and stop on an empty interval. Test the new bounds before expensive candidate-specific Sturm work. Keep a cheap baseline path if computing the nodes costs more than it saves.

## Pilot results

I replayed the saved degree-eight auxiliary lists (N = 17, trace −2, sums 13 and 15). I required matching parity and b(4) < 0. The second row adds the earlier coefficient box by bounding elementary symmetric functions at the lower and upper root corners. The upper bound for the last b root uses the fixed root sum minus the first seven lower bounds.

| Input | Pairs | Rejected at k = 2–7 | Rejected at k = 8 | Undecided |
|---|---:|---:|---:|---:|
| All matched pairs | 722 | 628 | 7 | 87 |
| Within the coefficient box | 469 | 375 | 7 | 87 |

All 87 undecided pairs shared factors. The one coprime pair among 722 failed at depth 6. These are retrospective counts on already completed pairs. Do not multiply the rejection rates by the earlier slope sieve rate.

I also generated b recursively from the ten saved a rows using parity, coefficient signs, loose sum bounds and the new intervals alone. This produced 104 complete vectors, 88 with b(4) < 0 and zero after exact gcd. The extra vector relative to the replay is allowed because this generator omits the original real-rootedness checks. Positive controls from the known degree-16 and degree-38 family examples passed every depth when padded by three zeros to N = 19 and 41 respectively.

## Next experiment

Replay the saved m = 9 search with the new test enabled and disabled. Compare the exact final survivor sets, including the degree-16 and degree-17 trace −1 controls. Then sample m = 10 before scaling up. Log node preparation time, prefixes visited by depth, interval failures, precision fallbacks, gcd calls, final checks and total CPU time. Start with the existing box plus this test. If a enumeration dominates, this optimization addresses only the smaller part of the runtime.

Keep the family bump, proximity to 3, cyclotomic matches, unit status and special values at −1 as ranking hints only. The derivative test comes from the required root order and applies independently of those patterns. No search through degree 37 was performed here.

