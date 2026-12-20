#!/usr/bin/env python3
"""Compare the Stage-2 survivor sets of two result ledgers, task by task.

A ledger is a JSONL file with one row per (case, t, delta, L) task and a 'survivors' list
(either full q_search_results.jsonl rows, whose survivors are dicts with a 'Q' key, or the
compact replication files under certificates/, whose survivors are bare Q coefficient lists).

  python3 analysis/compare_ledgers.py certificates/replication_desktop_t10_t11.jsonl
  python3 analysis/compare_ledgers.py A.jsonl B.jsonl

With one argument the file is compared against muse-resume/pipeline/q_search_results.jsonl.
Exit status 1 if any common task has different survivor sets.
"""
import json, os, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = os.path.join(REPO, 'muse-resume', 'pipeline', 'q_search_results.jsonl')


def load(path):
    out = {}
    with open(path, encoding='utf-8') as f:
        for ln in f:
            if not ln.strip():
                continue
            r = json.loads(ln)
            if 'case' not in r:
                continue  # header / metadata line
            surv = sorted(tuple(s['Q'] if isinstance(s, dict) else s) for s in r.get('survivors', []))
            out[(r['case'], r['t'], r['delta'], r['L'])] = surv
    return out


def main(argv):
    if len(argv) not in (2, 3):
        raise SystemExit(__doc__)
    a_path, b_path = argv[1], (argv[2] if len(argv) == 3 else MAIN)
    a, b = load(a_path), load(b_path)
    common = sorted(set(a) & set(b), key=lambda k: (k[1], k[3], k[0], k[2]))
    bad = 0
    by_t = {}
    for k in common:
        e = by_t.setdefault(k[1], [0, 0, 0])
        e[0] += 1; e[1] += len(a[k])
        if a[k] != b[k]:
            bad += 1; e[2] += 1
            sa, sb = set(a[k]), set(b[k])
            print(f'  DIFF {k}: {len(sa)} vs {len(sb)} survivors; only in A: {len(sa - sb)}, only in B: {len(sb - sa)}')
    print(f'A = {a_path}\nB = {b_path}')
    for t in sorted(by_t):
        n, s, d = by_t[t]
        print(f'  t={t:2d}: {n:3d} common tasks, {s:5d} survivors in A, {d} tasks differ')
    print(f'{len(common)} common tasks ({len(a) - len(common)} only in A, {len(b) - len(common)} only in B); '
          f'{"ALL SURVIVOR SETS IDENTICAL" if bad == 0 else f"{bad} TASKS DIFFER"}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
