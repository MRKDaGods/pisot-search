# Derivative sieve pilot

Files: `sieve.py` (float pilot, not certified), candidate lists `cand_m8_*.txt`
generated with existing `enum_r2` (counts 10/227/2792 match draft).

## Validation results (reproduced note exactly)
- Replay m=8, a S=13 (10) x b S=15 req (2792), parity-matched: **722 pairs**.
  First strict-sign rejection depths: k=2:48, 3:102, 4:118, 5:134, 6:148,
  7:78 (sum k=2..7 = **628**), k=8:94. Note reports 628 / 7 / 87 undecided:
  difference is certification — 87 of the 94 k=8 failures are equality/shared-root
  cases an interval enclosure cannot reject; all 94 share a factor (gcd deg>=1).
  Exactly **1 coprime pair** among 722, rejected at k=6. Matches note.
- Recursive b generation from 10 a rows (parity+signs+loose bounds+sieve,
  non-strict interval-slack bounds): **104 vectors, 88 with b(4)<0, 0 coprime**.
  Exact match with note. With strict float bounds: 0 vectors (equality cases
  excluded) — confirms interval slack is load-bearing, gcd leaf check essential.
  Nodes visited ~10,250 total (~1k/a), ~2-3s Python under CPU contention.
  Without sieve, same loose generation explodes (OOM) — sieve is the prune.
- Positive controls padded by 3 (N=19/41): degree-16 (m=9, Sa=16,Sb=18) and
  degree-38 (m=20, Sa=37,Sb=39) pass all depths, b(4)=-37 / -10331, gcd=1.
  Both have a_m>b_m (4.597>4.422; 5.367>5.302): h-replacement essential.
- Sample 10 a rows S=14 (Sb=16): 280 vectors, ~7.4k nodes/a.

## Math verdict: correct as necessary condition
- h interlacing holds incl. a_m>b_m, using b_{m-1}<4<b_m (needs b(4)<0 as
  hypothesis; check independently at leaves during generation).
- Partial fractions w_i>0 and derivative inheritance verified; sign
  (-1)^{k-i+1} B_k(s_i)>0 correct, k=2 indexing (+,-) correct.
- B_k=R_k+c_k, only c_k unknown; parity step correct.
- Pseudocode interval updates are conservative-sufficient given enclosures.
- Gaps for production: enclosures must include node s_i uncertainty and
  h-coefficient uncertainty (a_m near 4 branch), outward rounding, fallback
  widening; float pilot is exploration-grade only. Shared-root pairs are
  undecidable by sieve by design — exact gcd at leaves required.

## Integration assessment
Paired generation replaces separate b enumeration (m=8: b-case 1.75M nodes
vs ~10k paired nodes for 10 a's; break-even a-list ~10^3 at m=8 scale, likely
far larger at m=18/19 where b lists would be huge). But it needs the a-list
first, and a enumeration dominates current runtime (0 candidates so far).
Recommend: no third racer now (CPU saturated); keep old (m=18 a) + hint
(m=19 a) racers; when an a-case completes or candidates appear, journal
per-a paired tasks (key=sha256(case,a-coeffs), sieve version, margins,
certified_complete flag) in a new ledger, mergeable by coverage union.
Replace hint racer with paired racer only once a-list exists.
