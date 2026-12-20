#!/usr/bin/env python3
"""Targeted Counterexample Hunter for Negative-Trace Pisot Minimality (D(k) ?= d_k).

STRICTLY SEPARATE FROM EXHAUSTIVE PROOF LEDGERS:
  Does NOT write to q_search_results.jsonl or q_search_checkpoint/.
  Focuses exclusively on the empirical high-density survivor hot zone observed
  across all 249 t <= 10 survivors:
    - Cases: B1 (100% of t<=10 survivors) and optionally A1
    - Leading coeffs: low L (default L=2,3)
    - E1 sweet spot: F0 in [f0_min, f0_max] (default [0.35, 2.0], covering 100%
      of observed t<=10 survivors where F0 was in [0.375, 1.500])

A single verified Pisot polynomial of degree d < d_k refutes D(k) = d_k!
Every AM-GM survivor found is immediately certified by pisot_solver.py (50-digit
mpmath) and triggers an urgent ntfy alert if a valid Pisot polynomial is found.

Usage:
  python3 cluster/hunt_counterexample.py --trace-k 2 --t-min 11 --t-max 13 --L 2
  python3 cluster/hunt_counterexample.py --trace-k 3 --t-min 11 --t-max 16 --L 2
"""
import argparse
import concurrent.futures
import json
import math
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE_DIR = os.path.join(ROOT, 'muse-resume', 'pipeline')
ENUM_Q = os.path.join(PIPE_DIR, 'enum_q')
OUT_DIR = os.path.join(ROOT, 'cluster', 'hunt_results')
sys.path.insert(0, PIPE_DIR)

import q_search
import pisot_solver

# Conjectured minimal degrees d_k = 3 + sum_{j=1}^{2k+2} (p_j - 1)
CONJECTURED_DK = {1: 16, 2: 38, 3: 72, 4: 122, 5: 188, 6: 270}


def _ntfy(topic, title, body, priority='default'):
    if not topic:
        return
    try:
        req = urllib.request.Request(
            f'https://ntfy.sh/{urllib.parse.quote(topic)}',
            data=body.encode('utf-8'),
            headers={'Title': title, 'Priority': priority},
            method='POST',
        )
        urllib.request.urlopen(req, timeout=15).read()
    except Exception:
        pass


def _ceiling(case, t, delta, L, trace_k):
    if case == 'A':
        return Fraction(4 * t + 2 * delta - 2 * (trace_k + 1) - L, 2)
    return Fraction(4 * t + 2 * delta - 2 * trace_k - L, 2)


def _degree_d(case, t, delta):
    return 2 * t + delta + (3 if case == 'A' else 2)


def _e1_F0(case, t, delta, L, e1, trace_k):
    a1 = 2 * t * L - e1 + (L if delta else 0)
    return 2.0 * a1 / (L * L) - (2.0 * (trace_k + 1) if case == 'A' else 2.0 * trace_k) / L - 1.0


def _run_e1_slice(job):
    case, t, delta, L, e1, trace_k, timeout, max_lll_nodes = job
    ceil = _ceiling(case, t, delta, L, trace_k)
    env = os.environ.copy()
    env['ENUM_Q_MODE'] = f'{case}{delta}'
    env['ENUM_Q_TRACE'] = str(trace_k)
    cmd = [ENUM_Q, str(t), str(L), str(ceil.numerator), str(ceil.denominator),
           str(e1), str(e1), '1', '0', '1', '0']
    t0 = time.perf_counter()
    timed_out = False
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           text=True, env=env, timeout=timeout)
        lines = [ln for ln in p.stdout.splitlines() if ln.strip()]
        m = re.search(r'nodes_total=(\d+)', p.stderr)
        nodes = int(m.group(1)) if m else 0
    except subprocess.TimeoutExpired:
        timed_out = True
        lines = []
        nodes = 0

    surv, _ = q_search.filter_lines(case, t, delta, L, lines, trace_k=trace_k)
    pisot_hits = []
    lll_summary = {'empty': 0, 'found': 0, 'budget': 0}
    for s in surv:
        res = pisot_solver.certify_Q_simplex(
            case, delta, s['Q'], trace_k=trace_k, max_nodes=max_lll_nodes
        )
        if res['status'] == 'EMPTY':
            lll_summary['empty'] += 1
        elif res['status'] == 'FOUND':
            lll_summary['found'] += 1
            for sol in res['pisot_solutions']:
                pisot_hits.append({
                    'trace_k': trace_k, 'case': case, 't': t, 'delta': delta,
                    'L': L, 'd': _degree_d(case, t, delta), 'Q': s['Q'],
                    'P_desc': sol['P_desc'], 'beta': sol['beta'], 'next_mod': sol['next_mod'],
                })
        else:
            lll_summary['budget'] += 1

    return {
        'case': case, 't': t, 'delta': delta, 'L': L, 'd': _degree_d(case, t, delta),
        'e1': e1, 'F0': round(_e1_F0(case, t, delta, L, e1, trace_k), 4),
        'nodes': nodes, 'Q_emitted': len(lines), 'amgm_surv': len(surv),
        'lll': lll_summary, 'pisot_hits': pisot_hits,
        'timed_out': timed_out, 'elapsed_sec': round(time.perf_counter() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser(description='Hot-zone counterexample hunter (separate from exhaustive proof)')
    ap.add_argument('--trace-k', type=int, default=2, help='negative trace k (2 for trace -2, 3 for trace -3, ...)')
    ap.add_argument('--t-min', type=int, default=11)
    ap.add_argument('--t-max', type=int, default=13)
    ap.add_argument('--L', type=str, default='2', help='comma-separated L values (e.g. 2 or 2,3)')
    ap.add_argument('--cases', type=str, default='B1', help='comma-separated cases (e.g. B1 or B1,A1)')
    ap.add_argument('--f0-min', type=float, default=0.35)
    ap.add_argument('--f0-max', type=float, default=2.0)
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 4)
    ap.add_argument('--slice-timeout', type=int, default=180)
    ap.add_argument('--max-lll-nodes', type=int, default=500000)
    ap.add_argument('--ntfy-topic', type=str, default='pisot-search')
    args = ap.parse_args()

    L_list = [int(x.strip()) for x in args.L.split(',') if x.strip()]
    case_list = [(c[0], int(c[1])) for c in args.cases.split(',') if c.strip()]
    d_target = CONJECTURED_DK.get(args.trace_k, 999)

    jobs = []
    for t in range(args.t_min, args.t_max + 1):
        for L in L_list:
            for case, delta in case_list:
                d = _degree_d(case, t, delta)
                if d >= d_target:
                    continue
                ceil = _ceiling(case, t, delta, L, args.trace_k)
                if ceil <= 0:
                    continue
                e1_max = int(math.ceil(float(ceil) * L - 1e-12)) - 1
                e1_min = max(1, int(math.ceil(t * L * ((1.0 / L) ** (1.0 / t)) - 1e-9)))
                for e1 in range(e1_max, e1_min - 1, -1):
                    f0 = _e1_F0(case, t, delta, L, e1, args.trace_k)
                    if args.f0_min <= f0 <= args.f0_max:
                        jobs.append((case, t, delta, L, e1, args.trace_k, args.slice_timeout, args.max_lll_nodes))

    print(f'=== Hot-Zone Counterexample Hunt: trace -{args.trace_k} (d < {d_target}), '
          f't={args.t_min}..{args.t_max}, L={L_list}, cases={args.cases}, '
          f'F0 in [{args.f0_min},{args.f0_max}] ===')
    print(f'Total E1 slices: {len(jobs)} on {args.workers} workers', flush=True)

    t0 = time.time()
    all_res = []
    all_hits = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_run_e1_slice, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            all_res.append(r)
            status = 'TIMEOUT' if r['timed_out'] else f"nodes={r['nodes']:,} Q={r['Q_emitted']} surv={r['amgm_surv']} LLL={r['lll']}"
            print(f"  {r['case']}{r['t']} d{r['delta']} L{r['L']} (deg={r['d']}) E1={r['e1']:3d} F0={r['F0']:.3f} | {r['elapsed_sec']:5.1f}s | {status}", flush=True)
            if r['pisot_hits']:
                all_hits.extend(r['pisot_hits'])
                msg = f"COUNTEREXAMPLE FOUND! trace -{args.trace_k} deg={r['d']} {r['case']}{r['t']}d{r['delta']}L{r['L']} P={r['pisot_hits'][0]['P_desc']}"
                print('\n!!! ' + msg + ' !!!\n', flush=True)
                _ntfy(args.ntfy_topic, f'PISOT COUNTEREXAMPLE (trace -{args.trace_k}, d={r["d"]})!', msg, priority='urgent')

    os.makedirs(OUT_DIR, exist_ok=True)
    out_p = os.path.join(OUT_DIR, f'hunt_tr{args.trace_k}_t{args.t_min}-{args.t_max}_{time.strftime("%Y%m%d_%H%M%S")}.json')
    summary = {
        'trace_k': args.trace_k, 'd_target': d_target,
        't_range': [args.t_min, args.t_max], 'L_list': L_list, 'cases': args.cases,
        'f0_band': [args.f0_min, args.f0_max],
        'total_slices': len(jobs),
        'timed_out_slices': sum(1 for r in all_res if r['timed_out']),
        'total_nodes': sum(r['nodes'] for r in all_res),
        'total_amgm_surv': sum(r['amgm_surv'] for r in all_res),
        'lll_empty': sum(r['lll']['empty'] for r in all_res),
        'lll_budget_exceeded': sum(r['lll']['budget'] for r in all_res),
        'counterexamples_found': all_hits,
        'elapsed_sec': round(time.time() - t0, 2),
        'slices': sorted(all_res, key=lambda r: (r['t'], r['L'], r['case'], -r['e1'])),
    }
    with open(out_p, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== Hunt finished in {summary['elapsed_sec']}s | nodes={summary['total_nodes']:,} "
          f"| AM-GM surv={summary['total_amgm_surv']} (empty={summary['lll_empty']}, budget={summary['lll_budget_exceeded']}) "
          f"| COUNTEREXAMPLES={len(all_hits)} ===")
    print('Saved:', out_p)


if __name__ == '__main__':
    main()
