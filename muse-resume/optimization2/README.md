# Optimization round 2 + checkpoint design (Pisot trace -2 enumeration)

Work done in this directory only; the running enumeration was not touched.
Files: `enum_u.c` (shifted-coordinate enumerator prototype), `ledger.py`
(checkpoint/resume prototype, runnable demo), `enum_r.c` (candidate-printing
copy of the r-enumerator used for debugging).

CPU caveat: all timings were measured while the main run (4 workers on
~1.5 CPUs) was competing. Node counts are reliable; wall times are not.

## Task A: further optimizations for high-e2 branches

### A1. Shifted coordinates u_i = 2 - r_i (implemented, validated on m=8 a-case)

Let h(u) = prod(u - u_i), u_i = 2 - r_i. Then h has integer coefficients
a_j, a_1 = -T with T = sum u_i = 2m - S (T=3 for the a-cases m=18,S=33 and
m=19,S=35; T=1 for the b-cases). Roots: all u_i < 2, at least m-1 roots
> -2, distinct. f(4) = (-1)^m h(-2), and h(2) = prod r_i is a positive
integer. The derivative-chain recursion works verbatim: g_k coefficients are
binom(m-j,k-j) a_j, choosing integer a_{k+1} by sign conditions at roots of
g_k, plus H(2)>0 and the at-most-one-root-<-2 condition.

Why it helps exactly where r-search hurts: e2(r) = 510 + a_2 for m=18,S=33,
so the heavy high-e2(r) branches are a_2 near its maximum (a_2=4 at
e2=514). There Q = sum u_i^2 = T^2 - 2a_2 is small (Q=17 at a_2=-4), and
|a_k| <= binom(m,k)(Q/m)^{k/2} forces tiny tail coefficients: at Q=17,
a_18 = 0 exactly (bound 0.60), |a_17| <= 11. Candidates are near-cyclotomic
in u (u = 2cos(theta) pieces), with small integer coefficients.

Essential extra prunes translated from r-coordinates (without them the
u-search drowns in very negative a_2 branches that future-product already
kills in r):
- e_k(r) = sum_{j<=k} binom(m-j,k-j) 2^{k-j} a_j >= 1 (integer, r_i > 0);
- future-product prune on E_k(r) exactly as in enum_opt;
- Newton E_{k}^2 >= E_{k-1}E_{k+1} in u (normalized E; the
  (1+1/k)(1+1/(m-k)) factor belongs to unnormalized e_k — getting this
  wrong over-prunes, caught by m=8 validation);
- |a_k| <= binom(m,k)(Q/m)^{k/2} once Q is known;
- partial h(2) feasibility: partial sum + tail bound >= 1.

Evidence (node counts):
- m=8,T=3 (S=13): u-search 10 solutions (correct), ~20.2k nodes vs
  72.6k for optimized r-search (3.6x fewer).
- m=8,T=2 (S=14), restricted a_2 >= -10: 221 of 227 solutions, ~79k nodes
  vs 369.6k r-nodes for the full case.
- m=8,T=1,req (S=15), a_2 >= -10: 1471 of 2792 solutions, ~172k nodes vs
  1.75M r-nodes full case.
- m=18,T=3, a_2=-4 (e2(r)=506, one of the branches the current run is
  stuck on): >2M nodes and unfinished in 60s wall under CPU contention;
  nodes peak at levels 8-9, collapse by level 11-12 (level-12 count 56 at
  2M nodes). So u-coordinates alone do NOT finish high branches quickly;
  they reduce constants/coefficient size but the middle-level tree is still
  large. Hybrid use is the recommendation: r-search for e2 below a
  crossover (branches there die by level ~7), u-search above it, with the
  ledger (Task B) recording the partition so coverage is exact and disjoint
  (split on e2(r) <=> a_2 value, a clean integer boundary).

Bugs caught by validation, worth remembering for any reimplementation:
inclusive integer bounds (e_k(r)>=1, Newton, magnitude) must not be treated
as strict sign-interval bounds, or equality cases (e_m(r)=1 candidates) are
lost.

### A2. Paired (a,b) enumeration (designed, not implemented) — likely biggest win

Enumerate A and B simultaneously in u-coordinates (T_A=3, T_B=1 for m=18):
- coefficient parity A = B (mod 2) at every level (shift by 2 preserves
  parity), halving choices per level;
- root interlacing of A,B should be inherited by derivative-chain
  polynomials g_k^A, g_k^B (interlacing is preserved under differentiation;
  this needs a careful sign/order check before relying on it), giving
  cross sign-interval constraints at each level;
- gcd(a,b)=1 and reconstruction tests at the end, or resultant mod small
  primes early.
This attacks the real proof obligation (exclude pairs) instead of
materializing huge b-lists, and parity+interlacing prune at the middle
levels where nodes peak. Effort: substantial; correctness risk: the
derivative-interlacing claim and parity in the chosen coordinates must be
proved/validated against m=8 pair counts from the draft (722 matched pairs
at S_a=13, 82315 at S_a=14, 0 survivors).

### A3. Transformed-root Newton constraints v_i=u_i^2, s_i=4-u_i^2 (implemented, weak)

e_k(v), e_k(s) are determined by a_1..a_{2k} via power sums, so Newton
inequalities and e_k(v)>0 can be tested at level 2k. Implemented behind
SV_NEWTON=1. Result: negligible node reduction (m=8,T=3: level-5 nodes
9970 -> 8736, total ~unchanged; m=18 a_2=-4 node distribution essentially
identical at 2M nodes). Not worth pursuing further in this form.

### A4. Both-ends / tail-coefficient constraints (partially in A1)

Tail bounds |a_{m-j}| <= binom(m,j)(Q/m)^{(m-j)/2} are already used via the
magnitude bound and h(2) feasibility. A true meet-in-the-middle (forward
a_2..a_9, backward from reciprocal polynomial) is awkward when a_m=0
(reciprocal degree drops; but that itself is a factor u, i.e. r=2 root,
and can be split off). Splitting by the multiplicity of rational roots
u in {0, +-1} and small cyclotomic factors (observed in all 10 m=8
candidates: factors u-1, u^2-u-1, u^3-u^2-2u+1, u, u^2-2, u^2-3) is the
structural version: enumerate factor multisets by (degree, T, Q)
contribution, then a residual polynomial with no small factors. Potentially
large win, but completeness bookkeeping is significant and it interacts
with the paired (a,b) conditions.

### A5. Constants and splitting (cheap, do regardless)

- Precompute pow2/binom tables; avoid pow() in per-node prunes (done in
  enum_u; the r-enumerator still calls pow in future-product/Maclaurin).
- Root tolerance 1e-7 vs 1e-10: no measurable change under contention;
  for rigor, widen c-intervals by a proven error bound and exact-Sturm
  filter candidates (draft Method II), rather than margin-pruning.
- Split tasks by (e2,e3) or (a2,a3) prefixes for load balance and
  checkpoint granularity (Task B). This does not reduce total work but
  bounds restart loss and exposes the heavy subtrees explicitly.
- Discriminant/root-separation and f(4)-value constraints: f(4) is already
  used as a sign in b-cases; its exact integer value is determined only at
  the last coefficient, and discriminant >= 1 gives no useful prefix prune
  at the node-peak levels. Not recommended.

### Ranking

1. Paired (a,b) enumeration with parity + interlacing (A2) — biggest
   expected win for the full proof; highest effort/risk.
2. Hybrid r/u search split on a_2 threshold (A1) — implemented prototype,
   validated m=8 a-case, 3.6x node reduction there; moderate win, low risk.
3. Prefix task splitting + ledger (A5/B) — no total-work reduction, but
   makes every other optimization restart-safe.
4. Constant-factor cleanup (A5) — 1.5-3x at best.
5. SV-Newton (A3), discriminant/f(4)-value (A5) — tested/argued weak.

## Task B: checkpoint/resume encoding

Prototype: `ledger.py` (runnable: `python3 ledger.py`).

### Format

Append-only JSONL event log, one event per line, O_APPEND + fsync per
event (crash loses at most the last event; state = replay). Event types:
`task_created`, `claimed`, `completed`, `split`, `invalidated`, `frontier`.

A task is a mathematical subset, keyed by
`sha256(case, coord, prefix)[:16]` where case={m,S,require_f4_neg},
coord is e.g. "r:e2.." or "u:a2..", prefix is the fixed coefficient tuple
[e2], [e2,e3], [a2,a3,a4], ...  The enumerator is deliberately NOT part of
the key. Completion events record: candidates_file, candidate_count,
candidates_sha256, nodes_by_level, cpu_seconds, enumerator version,
prune_set (with known_invalid flag), margins (c_margin, root_sep,
root_tol, certified_complete), candidate_definition.

Candidate lists are per-task files (one coefficient tuple per line);
aggregation sums counts/nodes over completed leaf tasks and verifies
sha256. Partition check: leaf prefixes must be prefix-free and extend the
root tasks; completeness of a split (children cover parent) is checked at
split time against the feasible child coefficient range.

### Reuse / invalidation rules (implemented in reuse_decision)

- Stronger new prune: old completed tasks remain valid. The old search
  explored a superset of nodes; its candidate list (after exact filtering)
  is still complete for that subset. This is the key property that makes
  optimization restarts cheap.
- Invalid old prune (bug/over-prune): invalidate those completions.
- Numeric margins: current enumerators margin-prune (c at least 1e-7 inside
  the sign interval, root separation >= 1e-8), so output is a *subset* of
  true candidates, not a superset. Such completions are reusable for
  exploration but NOT for a proof-grade claim unless margins are widened
  with proven error bounds + exact Sturm filtering, or a separate argument
  bounds candidate root separation / coefficient-to-boundary distance.
  The ledger records certified_complete=false for such runs and
  reuse_decision refuses proof-grade reuse.
- Candidate definition change: reuse iff old definition is a superset of
  the needed one (e.g. req=0 list can serve req=1 after filtering f(4)<0;
  not vice versa).
- Coordinate change (r -> u): tasks are different subsets unless the
  partition boundary is expressed in both coordinates. Split on e2(r)
  value <=> a_2 = e2(r) - (4*binom(m,2) - 2(m-1)T) is exact, so an
  r-task [e2=506] and u-task [a_2=-4] are the same subset and can share a
  canonical key if coord is normalized to the e2/a_2 boundary value.
  Deeper prefixes (e3 vs a3) are related by a triangular integer change of
  variables, so a prefix in one coordinate is a union of prefixes in the
  other only after fixing enough coefficients; safest is to keep coord in
  the key and only merge at the a_2/e2 level.

### Splitting heavy in-progress branches

- Static: pre-split each e2/a_2 branch into (e2,e3) or (a2,a3) child tasks
  before running; a restart loses at most one child task.
- Dynamic: worker with a node/time budget emits a `frontier` event listing
  unexplored DFS sibling prefixes; parent task becomes `split`, frontier
  prefixes become pending tasks. Roots/coefficients are recomputed from the
  prefix on resume (deterministic), so no floating-point state is stored.
- Adaptive: if a child task exceeds budget, split it again by next
  coefficient. Completed siblings are never redone.

### Migration from the current run

Salvageable now: completed r-branches e2=514..507 for m=18,S=33,req=0,
0 candidates, 9,061,341 nodes in completed branches (per-branch node split
was not recorded; ledger demo imports the total on the first task with the
others empty — for a real migration, record nodes_by_level as unknown/null
per branch and keep the aggregate in a note, rather than fabricating a
split). Candidate files per branch exist in the goal hidden_files and can
be hashed into completion events. In-progress branches e2=506..503 have no
frontier checkpoint, so their work is lost on restart; under the ledger
they would be re-issued as (e2,e3) child tasks. Margins/prune metadata for
the legacy run: future-product + Newton + Maclaurin, c_margin=1e-7,
root_sep=1e-8, root_tol=1e-12, certified_complete=false.

## Recommended next implementation step

1. Adopt the ledger + (e2,e3)/(a2,a3) prefix tasks before any further long
   run, importing the 8 completed branches.
2. Implement the hybrid r/u split at an a_2 threshold chosen by brief
   node-count benchmarks on m=10/12 cases, validating full m=8 counts in
   both coordinates (u-search still needs T=2,1,0 full validation; only
   T=3 is fully validated, T=2/T=1 hybrid slices checked).
3. In parallel, prototype paired (a,b) enumeration at m=8 and check it
   reproduces the draft's matched-pair counts before scaling to m=18/19.
