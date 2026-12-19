# Pisot trace -2 minimality — resume bundle

Paused 2026-12-19 11:06 EST at Drew's request. Everything needed to resume
the two running searches is in this zip, including checkpoint/ledger state.

## Goal

Prove (or refute) that the smallest degree of a Pisot polynomial of trace -2
is 38. A degree-38 example exists (see AI_HANDOFF.md); minimality is open.
Two complementary searches were running, 1 worker each, sharing ~1.5 CPUs.

## State at pause

1. **Old-method racer** (`old_racer/`): ledger-hybrid totally-positive
   enumeration, case m=18, S=33, f(4)<0 not required.
   14,706 / 114,575 leaf prefix tasks done (12.84%, tasks unequal-sized),
   ~4.25B nodes in completed tasks, **0 candidates**.
   Remaining cases after this one: (19,35,0), (18,35,1), (19,37,1).
2. **Pipeline worker** (`pipeline/`): Blaschke/residue Stage-2 Q enumeration,
   `--caps-mode weaker --window 4 --sub-timeout 120`.
   **320/913 tasks done** (t<=8 complete = units up to degree 20),
   **0 survivors**. Active window at pause: B9 delta1 L2-L4 + A9 delta1 L5
   (split into checkpointed subtasks).

## Requirements

- Linux, gcc (built/tested gcc 13.3), Python 3.12
- Python packages: sympy 1.12, numpy 1.26, scipy 1.11 (versions used;
  nearby versions likely fine)
- Rebuild C enumerators if binaries don't run on your machine:
  see each directory's README / LEDGER_HYBRID.md. Typical:
  `gcc -O3 -march=native -o enum_r2 enum_r2.c -lm` (likewise enum_u2,
  enum_q, enum_opt). Check source headers for exact flags used.

## Resume commands

Old-method racer (resumes from ledger.jsonl, skips completed tasks):

```bash
cd old_racer && LEDGER_WORKERS=1 python3 ledger_driver.py
```

Pipeline worker (resumes from stage2_results.jsonl + split checkpoints):

```bash
cd pipeline && nice -n 5 python3 worker.py --t-max 17 --caps-mode weaker --window 4 --sub-timeout 120
```

Worker count: LEDGER_WORKERS / window can be raised on a bigger machine.
Both searches are checkpointed; killing and restarting loses at most the
in-flight task/subtask.

## Contents

- `AI_HANDOFF.md` — hand this to an AI to ask for improvements. Contains
  full mathematical state, what is proven vs conjectured vs unproven,
  bottlenecks, and specific questions.
- `old_racer/` — ledger-hybrid enumerator code + ledger.jsonl checkpoint
  + progress.txt/results.log.
- `pipeline/` — Blaschke/residue pipeline code + stage2_results.jsonl
  + split checkpoints + verification scripts.
- `derivative_sieve/` — verified paired (a,b) derivative sieve (not yet
  integrated; needs an a-list).
- `optimization/`, `optimization2/` — earlier optimization studies
  (future-product prune; u-coordinates; ledger design).
- `handoff_verify/`, `handoff_verify2/` — verification reports for the
  uploaded handoffs (Herglotz refutation, Blaschke factorization, L caps,
  non-unit bounds, low-L hunt).
- `race_new/` — hint-ordered racer code + ledger (stopped 2026-12-19,
  superseded by pipeline; scores file excluded for size, regenerable).
- `inputs/` — Drew's uploaded documents: proof draft for negative-trace
  minimum degree 16, family hints, derivative sieve note, three handoffs.
- `memory_topics_pisot.md` — running summary of hypothesis/verification state.

## Caveats (important)

- Enumerators use numeric margin pruning (root separation 1e-8, interval
  margin 1e-7): output is exploration-grade, **not proof-grade** without
  exact certification (e.g. Sturm over Q) of candidate lists and widened
  intervals. They reproduce Drew's m=8 counts exactly (10, 227, 2792, 25338).
- Pipeline `--caps-mode weaker` caps are LP-numeric, conditional; use
  `--caps-mode none` for unconditional ranges (much larger).
- See AI_HANDOFF.md for the full proven/unproven ledger. Do not treat
  handoff claims marked unproven as established.
