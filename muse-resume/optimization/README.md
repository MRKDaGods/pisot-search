# Optimization notes for Pisot trace -2 enumeration

Prototype: `enum_opt.c` / `enum_opt` in this directory. The running enumeration in the goal
hidden_files was not modified.

## Implemented optimizations (env switches)

- `FUTURE_PRODUCT=1`: Newton log-concavity future-product prune.
  Let `E_i=e_i/binom(m,i)`. Newton inequalities imply ratios `E_i/E_{i-1}` are decreasing.
  Since `E_m=e_m>=1`, a partial state at level k can complete only if
  `E_k * (E_k/E_{k-1})^(m-k) >= 1`. Prune otherwise.
  This is the big win. For m=18,S=33 it kills all e2 branches below about 271 at level 2,
  i.e. precisely the branches the current run spent its first ~16 minutes on.
  Caveat: implemented in floating point with a 1e-9 margin. For a rigorous version, check
  `E_k^(m-k+1) < E_{k-1}^(m-k)` in exact rational/big-integer arithmetic, or prune only
  with a proven error margin, then exact-filter final candidates.
  (An earlier stronger variant using a final-ratio bound 4/(m-1) was WRONG: the final
  ratio is m/sum(1/r_i), not 1/sum(1/r_i). It dropped exactly one candidate in each of
  S=14,15,16 and was removed.)
- `USE_TAYLOR=0`: replace O(n^2) Taylor-shift derivative-sign test at t=4 by an O(1)
  condition: if g_k already has a root >4, require g_{k+1}(4)<0; otherwise the
  second-largest root of g_{k+1} is automatically <4 by interlacing.
- `LAGUERRE_POINTS=0`: Laguerre sample points are mathematically redundant given the
  exact sign interval at roots of g_k (necessary and sufficient for interlacing), except
  for root-location effects already checked directly. Disabling them did not change
  node counts in tests and saves O(points*n) work per node.
- Maclaurin bound `E_n^(1/n) <= E_{n-1}^(1/(n-1))` added alongside adjacent Newton bound.
- `BRANCH_LO/BRANCH_HI`: restrict top-level e2 branch range, for parallel splitting /
  work stealing across processes or machines. `DESCENDING=1`: reverse branch order
  (find high-e2 candidates early; not a proof speedup by itself).

## Validation (m=8, optimized: LAGUERRE_POINTS=0 USE_TAYLOR=0 FUTURE_PRODUCT=1)

Counts match the draft exactly. Node counts are reliable; timings were measured while the
main m=18 run was also using CPU, so treat times as inflated.

| case | count | nodes (optimized) | nodes (baseline, where known) |
|---|---:|---:|---:|
| S=13 | 10 | 72,598 | 421,509 |
| S=14 | 227 | 369,625 | 1,448,750 |
| S=15, f(4)<0 | 2792 | 1,753,552 | 4,951,463 |
| S=16, f(4)<0 | 25338 | 7,629,310 | 16,193,309 |

Node reduction: about 5.8x, 3.9x, 2.8x, 2.1x respectively. The gain is largest for the
a-type cases (S=2m-3), which are the m=18,S=33 and m=19,S=35 cases.

## Scaling benchmarks (brief, CPU-shared with main run)

- m=10,S=17 optimized: 114/130 top branches in 21s timeout, 9.39M nodes, 0 solutions yet.
  Baseline had reached 85/130 branches in ~18-20s.
- m=12,S=21 optimized: 160/202 top branches in 19s timeout, 9.11M nodes, 0 solutions yet.
  Baseline had reached 98/202 branches in ~18s.
- m=18,S=33 e2 slices optimized:
  - e2=271-280 and 300-309: finish in ~0.01s, all branches die by level 4.
  - e2=350-359: 7/10 branches in 9s timeout, 5.18M nodes, collapse by level 7.
  - e2=400-409, 450-459, 500-509: first branch exceeds 10s timeout each.
  So remaining work is concentrated in high-e2 branches; total m=18 time is still
  unknown, plausibly hours single-core, but the low-e2 half of the search space that
  the current run is grinding through is provably empty (modulo exact-arithmetic
  certification of the prune).

## Ranked further optimizations

1. **Future-product prune (implemented)** — biggest win, exact-arithmetic version needed
   for rigor. Generalize: use E_m>=1 plus ratio monotonicity at every level (done), and
   consider e_m>=2 subcases / reciprocal Newton constraints linking e_k to e_m.
2. **Parallel branch splitting** — split by e2 (implemented range switch), better by
   (e2,e3) or (e2,e3,e4) prefixes for load balance, since branch costs vary by orders
   of magnitude. Near-linear speedup on multiple cores/machines. Order tasks by
   estimated cost descending.
3. **Paired (a,b) enumeration** — enumerate a and b simultaneously with interlacing
   roots, a=b mod 2 coefficientwise, gcd=1, and reconstruction degree/root-count tests
   applied early. This avoids materializing huge b lists and is probably the biggest
   algorithmic win for the full proof, but is a substantial implementation.
4. **Remove redundant per-node work (implemented)** — Taylor shift and Laguerre points.
   Further: root-finding tolerance 1e-10 instead of 1e-12, warm-start Newton from
   bracket endpoints, avoid recomputing h evaluations at roots via derivative relations.
   Expected constant-factor gain maybe 1.5-3x; must keep numeric margins rigorous by
   widening c intervals and exact Sturm filtering of final candidates (as in the draft's
   Method II), otherwise near-repeated roots could be missed.
5. **Transformed-root Newton constraints** — apply Newton inequalities to
   s_i=r_i(4-r_i) (one negative root if largest root >4) or reciprocal roots, giving
   constraints on e_i beyond ordinary Newton. Promising for high-e2 branches where
   nodes peak at levels 5-8, but needs derivation and testing.
6. **Structural factor decomposition** — a,b factor into cyclotomic/Salem pieces;
   enumerate factor multisets by degree/root-sum. Potentially huge win but completeness
   and implementation effort are significant.
7. **Memoization** — unlikely to help: derivative-chain states are distinct coefficient
   prefixes; no repeated subproblems expected.

## Feasibility estimate

With future-product pruning plus removing redundant tests, m=18,S=33 changes from
"low-e2 branches alone taking hours" to "only high-e2 branches matter". Single-core
total is still uncertain (high-e2 branch slices exceed 10s each; there are ~240
surviving e2 branches), plausibly 1-5 hours for an a-case and more for b-cases.
With branch parallelization over ~8 cores and paired (a,b) pruning, the full
m=18/19 program looks feasible. Implement first: exact future-product prune,
branch splitting with progress by nodes (not just branches), and candidate saving
(coefficients) so pair exclusion can run without re-enumeration.
