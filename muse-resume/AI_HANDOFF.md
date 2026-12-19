# Handoff for an AI: improve the trace -2 Pisot minimality search

You are being handed a paused computational search. Read README_RESUME.md
first for layout/resume commands. Your job: propose and, where possible,
implement improvements that make proving D(2)=38 feasible. Distinguish
rigorously between proven, numerically supported, and conjectured claims.
Do not accept the uploaded handoffs' claims on authority; several were
found unproven as stated (details below).

## Problem

D(k) = smallest degree of a Pisot polynomial (monic integer polynomial, one
root beta>1, all others |z|<1) of trace -k. Known: D(1)=16 (McKee-Smyth
example; Drew has a draft proof of minimality, inputs/pisot-minimum.txt,
computer-assisted, code counter-verified per Drew). Drew's candidate table
(all proven Pisot, minimality conjectured except k=1): degrees
16,38,72,122,188,270,368,486 for k=1..8, beta slightly above k+1,
degree formula D(k)=3+sum_{j=1}^{2k+2}(p_j-1). That general formula is
REFUTED for k>=29 (Herglotz construction below). D(2)=38 and
3<=k<=28 minimality remain open. Focus: D(2).

Degree-38 trace -2 witness: P0(z) = -z*Phi2*Phi3*Phi5*Phi7*Phi11*Phi13
in the P0=(A-A*)/(z-1) sense; beta=3.001386942833, next modulus 0.998633.
Coefficients (descending): [1,2,-1,-13,-37,-74,-123,-182,-247,-313,-376,
-435,-489,-537,-577,-607,-625,-630,-621,-599,-566,-525,-479,-431,-382,
-333,-285,-239,-195,-153,-113,-77,-47,-24,-8,1,4,3,1].

## What is proven (verified in handoff_verify*/)

1. **Herglotz refutation k>=29**: F(z)=-2/z+2z+sum_{j<=r}(1+z^{p_j})/(1-z^{p_j})
   - m(1+z)/(1-z); r+m odd, sum 1/p_j>m gives irreducible Pisot unit,
   degree 3+sum(p_j-1), trace -(r+m-3)/2. r=59,m=2: trace -29, degree
   7362 < D(29) formula 7642.
2. **Blaschke factorization (units)**: P trace -2, c0=+1: P*-P=z(z-1)A,
   A reciprocal deg d-3, leading L=c1-2>=1, all roots simple on |z|=1.
   c0=-1: P*+P=-zA, deg d-2, L=-(c1+2)>=1, roots simple on |z|=1.
   Residues r_zeta=|P(zeta)|/|D'(zeta)|>0 sum to budget
   F0=2a1/L^2-6/L-1 (c0=+1) or 2a1/L^2-4/L-1 (c0=-1), a1=A'(0).
   AM-GM: per irreducible factor g|A, sum of residues >=
   e*(1/(|L_g|^d prod|D'|))^{1/e} from |Res(P,g)|>=1. Sum LB>F0 kills A.
3. **L=1 units completely eliminated d<=37**: exhaustive cyclotomic scan
   (126,464 subsets). c0=+1: only survivor d=38, A=[2][3][5][7][11][13],
   F0=5, LB=4.656. c0=-1: sole naive survivor d=37 same A (F0=7,
   LB=6.835) killed exactly by Z[omega] integrality: omega S'(omega)=
   1-omega forces r_omega in Z_{>0}, LB becomes 7.680>7.
4. **Mod-2 filter**: case B (c0=-1), d even => 2|Q(0); delta=0 => 2|Q(4),
   where Q is half-degree totally positive form (y=z+z^-1+2).
5. **Non-unit Theorem 1 (mostly)**: c0>=2 => S=P*+P has d-2 simple unit
   roots + Salem pair; c0<=-2 => c1<=-|c0|(|c0|+2) exact. c0>=2 only
   c1>=c0(c0+2) proved (claimed (c0+1)^2 is off by one).
6. **Branch B Q_S reduction** (c0>=2): half-degree Q_S, leading c0+1,
   m-1 roots in (0,4), one >4, exact root sum d-(c1+2)/(c0+1). Q_T
   (c0<=-2) formulas proved but even-d root location is a gap.
7. **Derivative sieve** (derivative_sieve/): paired (a,b) generation with
   interlacing sign conditions; mathematics verified, m=8 pilot exact
   (722 pairs, 628 rejected k=2..7, recursive generation 104 vectors,
   0 coprime). Needs interval certification + an a-list to integrate.

## What is unproven / conditional (do not assume)

- Degree-dependent L caps (claimed d37: L<=14/15) and large-L caps
  (17/20): Smyth LP unspecified, not reproducible. Weaker caps obtained
  independently (d37: L<=20/23, LP-numeric modulo interval certificate).
  Pipeline runs --caps-mode weaker (conditional).
- Non-unit beta ceiling |c0|<=11, c1 windows, c0<=-10 kill: unverified
  (need Smyth LP certificates).
- Low-L hunt (134,838 candidates, 918 positive-slack simplices): cannot
  be exhaustive; factor-based/sampled heuristic only. 918 simplices each
  need exact certification; survivor list not in our possession.
- Enumerators' numeric margin pruning: exploration-grade, not proof-grade.

## Current searches and bottlenecks

**Old racer** (old_racer/): padding reduction to interlacing totally
positive a,b (m=18/19, root sums 33/35/35/37). Derivative-chain
enumeration, hybrid r/u coordinates, future-product prune, ledger
checkpointing, 90s task splitting. Case (18,33,0): 12.84% tasks,
~4.25B nodes, 0 candidates. At observed rates the first case alone is
weeks; four cases + pair exclusion is not feasible as-is. Enumeration
alone doesn't prove minimality unless a list is empty; pair exclusion
(interlacing/gcd/Schur-Cohn) still needed.

**Pipeline** (pipeline/): Stage-2 enumerates half-degree Q(y), roots
(0,4), leading L>=2, root-sum ceiling from F0>0, AM-GM+integrality
filter (fast whole-polynomial pre-filter, ~0.35ms/Q). t<=8 complete
(units deg<=20), 0 survivors. Node growth ~25-35x per t
(t7 51M, t8 1.8B, t9 partial >1.8B); t~17 infeasible by enumeration.
Split/interleave machinery now prevents timeout stalls but doesn't
change asymptotics. Non-units not yet searched (branch_b.py has task
table + checker only).

Machine: ~1.5 CPUs effective, 7.8GiB RAM. Assume similar unless told.

## Specific improvement asks

1. **In-tree pruning for Q enumeration**: use AM-GM/residue budget,
   discriminant, Q(0)/Q(4), Smyth auxiliary bounds, or factor structure
   during derivative-chain generation, not only at leaves. Quantify
   node reduction at t=8/9 against recorded counts.
2. **Factor-based A generation**: generate A from irreducible factors
   (cyclotomic + low-degree non-cyclotomic) with residue-budget pruning,
   as the low-L hunt apparently did; prove generation completeness or
   bound what's missed.
3. **Certify the Smyth LP caps** (interval arithmetic, explicit auxiliary
   polynomials, non-monic coupling) or find a cleaner L bound. Even
   weaker-but-rigorous caps help if they cut the Q mass peak (L~6-9).
4. **Non-unit branch**: implement Branch B search (Q_S proved; resolve
   Q_T even-d gap), with rigorous c0/c1 bounds or wider unconditional
   ranges. Estimate size (model: ~3e8 Q cumulative conditional).
5. **Paired enumeration**: integrate derivative sieve so b is generated
   from a with interlacing pruning; or paired (a,b) derivative chain.
   Break-even a-list ~1e3 at m=8; assess at m=18/19.
6. **Exact certification path**: replace numeric margins with interval/
   exact arithmetic at acceptable cost; exact Sturm filtering; simplex
   emptiness certification (LLL/Fincke-Pohst + resultant constraints)
   for positive-slack A.
7. **Better global argument**: any proof that L>=2 units / non-units
   cannot occur below 38 without enumerating t~17 (e.g. stronger
   residue integrality at other cyclotomic factors, Smyth-type bounds
   coupled to F0, Mahler measure / beta constraints).

## Validation controls (must keep passing)

- m=8 counts: 10, 227, 2792, 25338.
- d16 trace -1 and d38 trace -2 family polynomials recovered uniquely
  by simplex enumeration; d37B kill LB 7.680>7; d38A LB 4.656<5 survivor.
- Split-task union = unsplit Q set (hash check in pipeline README).

Report improvements with: exact claim, proof/certification status,
measured speedup on recorded tasks, and what remains open. Flag any
place a conditional bound is being assumed.
