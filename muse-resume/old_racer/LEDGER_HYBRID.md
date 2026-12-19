# Ledger + hybrid enumeration (trace -2)

Launch (from this directory):
  python3 ledger_driver.py
Resumable: rerunning the same command replays ledger.jsonl, skips completed
tasks (sha256-verified), re-issues claimed-but-unfinished tasks, and appends
to results.log. Do not run two drivers concurrently on the same ledger.

Design:
- Cases (m,S,req): (18,33,0) e2 271..514, (19,35,0) 305..580,
  (18,35,1) 287..578, (19,37,1) 321..648 (future-product thresholds).
- Hybrid split: u-coordinates (u_i=2-r_i, T=2m-S) for a2 >= -40,
  r-coordinates below; e2 = C + a2, C = 4*binom(m,2)-2*(m-1)*T, exact
  integer boundary, disjoint complete coverage.
- Tasks: depth-3 prefixes (e2,e3)/(a2,a3), key sha256(case,coord,prefix).
  Task exceeding 90s is killed and split into next-depth children
  (bounded lost work). 2 workers (~1.5 CPUs).
- Legacy salvage: e2=514..507 (m=18,S=33) imported as completed r-tasks,
  0 candidates, 9,061,341 nodes aggregate (per-branch split unknown),
  certified_complete=false. In-progress e2=506..503 work was lost and is
  re-issued as prefix tasks (u-coordinate, a2=-4..-7).
- Candidates: per-task files task_candidates/cand_<key>.txt, coefficients
  e_1..e_m in r-coordinates (u candidates converted exactly); aggregated to
  candidates_m{m}_S{S}_req{req}.txt at case completion.
- progress.txt: previous format; top_branches_done/total count completed /
  total leaf prefix tasks of current case; nodes/solutions sum completed
  tasks only (legacy nodes on separate legacy_nodes_total line for case 1).

Validation (2026-12-19):
- enum_r2 m=8 counts: 10, 227, 2792, 25338 (S=13,14,15req,16req).
- enum_u2 m=8 counts: 10, 227, 2792, 25338 (T=3,2,1req,0req) — u validated
  for both a-cases (T=3) and b-cases (T=1); T=0 also matches.
- u->r candidate conversion: candidate sets identical at m=8,S=13.
- Driver smoke (m=8,S=13 hybrid, /tmp): 587 leaf tasks, 10 solutions,
  resume skips completed and recounts 10. Split-on-timeout test
  (budget 0.02s): 165 leaves, 10 solutions.

Caveats:
- certified_complete=false: numeric margins (c-margin 1e-7, root separation
  1e-8) mean output may miss near-boundary candidates; exploration-grade,
  not proof-grade, until widened intervals + exact Sturm filtering.
- Ledger generation fsyncs per event; initial task generation for a case
  can take minutes. It is resumable/idempotent.
- cpu_seconds in completion events is subprocess wall time per task.
