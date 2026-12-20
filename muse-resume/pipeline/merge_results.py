#!/usr/bin/env python3
"""Safely merge two or more q_search_results.jsonl files from sharded machines.

Deduplicates by (case, t, delta, L), verifies any overlapping keys agree on
survivors, sorts cleanly by (t, L, case, delta), and writes atomically.

Usage:
  python3 merge_results.py -o q_search_results.jsonl laptop_results.jsonl muse_results.jsonl
"""
import argparse, json, os


def merge_jsonl(input_paths, output_path):
    rows = {}
    total_read = 0
    overlaps = 0
    for path in input_paths:
        with open(path) as f:
            for ln in f:
                if not ln.strip():
                    continue
                r = json.loads(ln)
                total_read += 1
                key = (r['case'], r['t'], r['delta'], r['L'])
                if key in rows:
                    overlaps += 1
                    s_old = sorted(s['Q'] for s in rows[key].get('survivors', []))
                    s_new = sorted(s['Q'] for s in r.get('survivors', []))
                    if s_old != s_new:
                        raise ValueError(
                            f'SURVIVOR CONFLICT on {key}: {s_old} vs {s_new} (from {path})'
                        )
                else:
                    rows[key] = r

    ordered = [rows[k] for k in sorted(rows, key=lambda k: (k[1], k[3], k[0], k[2]))]
    tmp = output_path + '.tmp'
    with open(tmp, 'w') as f:
        for r in ordered:
            f.write(json.dumps(r) + '\n')
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, output_path)
    total_surv = sum(len(r.get('survivors', [])) for r in ordered)
    return {'total_read': total_read, 'unique': len(ordered),
            'overlaps': overlaps, 'total_survivors': total_surv}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-o', '--output', required=True, help='output merged JSONL path')
    ap.add_argument('inputs', nargs='+', help='input q_search_results.jsonl files')
    args = ap.parse_args()
    stats = merge_jsonl(args.inputs, args.output)
    print(f"Merged {len(args.inputs)} files -> {args.output}: "
          f"{stats['unique']} unique tasks ({stats['overlaps']} identical overlaps skipped), "
          f"{stats['total_survivors']} total survivors.")


if __name__ == '__main__':
    main()
