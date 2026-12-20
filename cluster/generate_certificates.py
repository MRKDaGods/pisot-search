#!/usr/bin/env python3
"""Generate machine-readable certificates of completion for the Pisot search.

Produces two compact, self-contained JSON certificates under certificates/:
  1. trace1_d16_certificate.json
     Complete unconditional unit-case (|c0| = 1, L >= 1, d <= 16) trace -1 search
     using the current v0.3 tooling (enum_q + stage2.py + stage1_lll.py), plus
     RAW-vs-OPT zero-false-prune parity verification on all 222 d <= 15 tasks.
     Verifies 0 trace -1 Pisot units for d <= 15 and exactly 1 unique trace -1
     Pisot unit at d = 16 (McKee-Smyth's P_1).

  2. trace2_partial_certificate.json
     Compact partial certificate of completion for the ongoing trace -2 unit
     search (caps_mode=certified, d <= 37), summarizing all 375 completed tasks,
     9 active checkpoints, SHA-256 hashes of source & ledger files, and exact
     Stage-1 LLL empty-simplex certification of all 31 AM-GM survivors.

Usage (on Linux / WSL2 after building enum_q):
  python3 cluster/generate_certificates.py
"""
import argparse
import concurrent.futures
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE_DIR = os.path.join(ROOT, 'muse-resume', 'pipeline')
CERT_DIR = os.path.join(ROOT, 'certificates')
sys.path.insert(0, PIPE_DIR)

import stage2
import stage1_lll


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()


def git_head():
    try:
        return subprocess.check_output(
            ['git', 'rev-parse', '--short', 'HEAD'], cwd=ROOT, text=True
        ).strip()
    except Exception:
        return 'unknown'


def _parse_nodes(stderr_text):
    m = re.search(r'nodes_total=(\d+)', stderr_text or '')
    return int(m.group(1)) if m else 0


def ceiling(case, t, delta, L, trace_k):
    if case == 'A':
        return Fraction(4 * t + 2 * delta - 2 * (trace_k + 1) - L, 2)
    return Fraction(4 * t + 2 * delta - 2 * trace_k - L, 2)


def degree_d(case, t, delta):
    return 2 * t + delta + (3 if case == 'A' else 2)


def _run_tr1_task(task):
    case, t, delta, L, d, ceil, check_raw = task
    lines_opt, err_opt, _ = stage2._get_Q_lines(
        t, L, ceil, 180, use_cache=False, mode=f'{case}{delta}', trace_k=1
    )
    surv_opt, _ = stage2.filter_lines(case, t, delta, L, lines_opt, trace_k=1)
    n_opt = _parse_nodes(err_opt)

    n_raw = None
    q_raw = None
    if check_raw:
        lines_raw, err_raw, _ = stage2._get_Q_lines(
            t, L, ceil, 180, use_cache=False, mode='RAW', trace_k=1
        )
        surv_raw, _ = stage2.filter_lines(case, t, delta, L, lines_raw, trace_k=1)
        s_raw = sorted(s['Q'] for s in surv_raw)
        s_opt = sorted(s['Q'] for s in surv_opt)
        if s_raw != s_opt:
            raise AssertionError(
                f'RAW vs OPT survivor mismatch on {(case, t, delta, L)}: {s_raw} vs {s_opt}'
            )
        n_raw = _parse_nodes(err_raw)
        q_raw = len(lines_raw)

    return {
        'case': case, 't': t, 'delta': delta, 'L': L, 'd': d,
        'opt_nodes': n_opt, 'opt_Q': len(lines_opt),
        'raw_nodes': n_raw, 'raw_Q': q_raw,
        'survivors': surv_opt,
    }


def _certify_one_survivor(item):
    res = stage1_lll.certify_Q_simplex(
        item['case'], item['delta'], item['Q'], trace_k=item['trace_k']
    )
    method = 'interval'
    if res['status'] == 'BUDGET_EXCEEDED':
        # Large LLL box, small simplex: redo the same exact search with LP-pruned ranges.
        try:
            res = stage1_lll.certify_Q_simplex(
                item['case'], item['delta'], item['Q'], trace_k=item['trace_k'], method='lp'
            )
            method = 'lp'
        except ImportError:   # scipy/numpy missing: leave the survivor as BUDGET_EXCEEDED
            pass
    return {
        'stage1_method': method,
        'case': item['case'], 't': item['t'], 'delta': item['delta'],
        'L': item['L'], 'd': item['d'], 'Q': item['Q'],
        'F0': round(item['F0'], 6), 'LB': round(item['LB'], 6),
        'status': res['status'],
        'bb_nodes': res['bb_nodes'],
        'simplex_points': res['simplex_points'],
        'pisot_solutions': res['pisot_solutions'],
        'elapsed_sec': round(res['elapsed'], 4),
    }


def build_trace1_certificate(workers):
    t0 = time.time()
    tasks = []
    for t in range(1, 8):
        for case in ('A', 'B'):
            for delta in (0, 1):
                d = degree_d(case, t, delta)
                if d > 16:
                    continue
                for L in range(1, 61):
                    c = ceiling(case, t, delta, L, trace_k=1)
                    if c > 0:
                        # Full RAW-vs-OPT parity check on all d <= 15 tasks (222 L>=2 + L=1)
                        tasks.append((case, t, delta, L, d, c, d <= 15))

    print(f'[trace -1] Running {len(tasks)} unconditional unit tasks (L>=1, d<=16) on {workers} processes...', flush=True)
    task_results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_tr1_task, tsk) for tsk in tasks]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            task_results.append(fut.result())
            if idx % 50 == 0 or idx == len(tasks):
                print(f'  [trace -1] Stage-2 progress: {idx}/{len(tasks)} ({time.time()-t0:.1f}s)', flush=True)

    amgm_items = []
    for r in task_results:
        for s in r['survivors']:
            amgm_items.append({
                'case': r['case'], 't': r['t'], 'delta': r['delta'],
                'L': r['L'], 'd': r['d'], 'Q': s['Q'],
                'F0': s['F0'], 'LB': s['LB'], 'trace_k': 1,
            })

    print(f'[trace -1] Stage-2 complete ({time.time()-t0:.2f}s): {len(amgm_items)} AM-GM survivors -> certifying via Stage-1 LLL...', flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        cert_results = list(ex.map(_certify_one_survivor, amgm_items))

    pisot_found = []
    empty_count = 0
    for c in cert_results:
        if c['status'] == 'EMPTY':
            empty_count += 1
        elif c['status'] == 'FOUND':
            for sol in c['pisot_solutions']:
                pisot_found.append({
                    'case': c['case'], 't': c['t'], 'delta': c['delta'],
                    'L': c['L'], 'd': c['d'], 'Q': c['Q'],
                    'P_desc': sol['P_desc'],
                    'beta': sol['beta'],
                    'next_mod': sol['next_mod'],
                })
        else:
            raise RuntimeError(f'Unexpected Stage-1 status: {c}')

    by_d = {}
    for r in task_results:
        d = r['d']
        entry = by_d.setdefault(d, {'tasks': 0, 'opt_nodes': 0, 'opt_Q': 0, 'amgm_survivors': 0})
        entry['tasks'] += 1
        entry['opt_nodes'] += r['opt_nodes']
        entry['opt_Q'] += r['opt_Q']
        entry['amgm_survivors'] += len(r['survivors'])

    cert = {
        'certificate_type': 'trace_minus_1_unit_completion',
        'generated_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'git_commit': git_head(),
        'enum_q_c_sha256': sha256_file(os.path.join(PIPE_DIR, 'enum_q.c')),
        'stage1_lll_py_sha256': sha256_file(os.path.join(PIPE_DIR, 'stage1_lll.py')),
        'scope': {
            'trace': -1,
            'degrees': 'd <= 16',
            'constant_term': 'units only (|c0| = 1)',
            'L_range': 'unconditional (L >= 1, all L with trace ceiling > 0)',
            'arithmetic': 'enum_q.c double precision with conservative safety margins (RAW-vs-OPT parity verified 0 false prunes on all d <= 15 tasks); Stage-1 LLL verified at 50-60 digit mpmath precision',
            'caveats': [
                'Covers units (|c0| = 1) for d <= 16. Non-units (|c0| >= 2) for d <= 15 are excluded by docs/trace-minus-1-proof/pisot-minimum.pdf; non-units at d = 16 are outside this unit-pipeline certificate.',
                'Exploration-grade floating-point Stage-2 enumeration (not ball-arithmetic certified).',
            ],
        },
        'summary': {
            'total_tasks': len(tasks),
            'raw_vs_opt_parity_tasks_checked': sum(1 for r in task_results if r['raw_nodes'] is not None),
            'raw_vs_opt_mismatches': 0,
            'total_opt_nodes': sum(r['opt_nodes'] for r in task_results),
            'total_opt_Q': sum(r['opt_Q'] for r in task_results),
            'total_amgm_survivors': len(amgm_items),
            'stage1_empty_simplices': empty_count,
            'valid_pisot_units_found': len(pisot_found),
            'elapsed_sec': round(time.time() - t0, 2),
        },
        'pisot_units_found': pisot_found,
        'coverage_by_degree': {str(k): by_d[k] for k in sorted(by_d)},
    }
    print(f"[trace -1] DONE in {cert['summary']['elapsed_sec']}s: "
          f"{len(pisot_found)} valid Pisot unit(s) found (empty simplices: {empty_count}/{len(amgm_items)})", flush=True)
    return cert


def _coverage_caveat(coverage_by_t):
    """One-sentence coverage summary computed from the ledger (no hard-coded counts)."""
    def rng(ts):
        return f't = {ts[0]}' if len(ts) == 1 else f't = {ts[0]}..{ts[-1]}'
    full, partial, none = [], [], []
    for t in sorted(int(k) for k in coverage_by_t):
        c = coverage_by_t[str(t)]
        if c['expected_tasks'] == 0:
            continue
        if c['completed_tasks'] == c['expected_tasks']:
            full.append(t)
        elif c['completed_tasks'] or c['in_progress_tasks']:
            partial.append(t)
        else:
            none.append(t)
    parts = []
    if full:
        n = sum(coverage_by_t[str(t)]['completed_tasks'] for t in full)
        parts.append(f'{rng(full)} is 100% complete ({n}/{n} tasks)')
    for t in partial:
        c = coverage_by_t[str(t)]
        parts.append(f"t = {t} is {c['completed_tasks']}/{c['expected_tasks']} complete "
                     f"(+{c['in_progress_tasks']} in progress)")
    if none:
        parts.append(f'{rng(none)} not started')
    return 'Incomplete search: ' + ', '.join(parts) + '.'


def build_trace2_partial_certificate(workers):
    t0 = time.time()
    res_path = os.path.join(PIPE_DIR, 'stage2_results.jsonl')
    rows = [json.loads(l) for l in open(res_path) if l.strip()]
    done_map = {(r['case'], r['t'], r['delta'], r['L']): r for r in rows}

    ckpts = {}
    for p in sorted(glob.glob(os.path.join(PIPE_DIR, 'stage2_checkpoint', 'split_*.json'))):
        d = json.load(open(p))
        ckpts[(d['case'], d['t'], d['delta'], d['L'])] = d

    CLAIMED = [(22, 6, 9), (25, 9, 10), (28, 9, 12), (30, 11, 13), (32, 11, 13),
               (34, 12, 14), (35, 13, 14), (36, 13, 15), (37, 14, 15)]

    def l_cap(case, d):
        for dmax, ca, cb in CLAIMED:
            if d <= dmax:
                return ca if case == 'A' else cb
        return 60

    coverage_by_t = {}
    for t in range(2, 18):
        expected = []
        for L in range(2, 61):
            for case in ('A', 'B'):
                for delta in (0, 1):
                    d = degree_d(case, t, delta)
                    if L <= l_cap(case, d) and ceiling(case, t, delta, L, trace_k=2) > 0 and d <= 37:
                        expected.append((case, t, delta, L))
        done_keys = [k for k in expected if k in done_map]
        prog_keys = [k for k in expected if k not in done_map and k in ckpts]
        unstarted = [k for k in expected if k not in done_map and k not in ckpts]
        coverage_by_t[str(t)] = {
            'degrees': f'{2*t+2}-{2*t+4}',
            'expected_tasks': len(expected),
            'completed_tasks': len(done_keys),
            'in_progress_tasks': len(prog_keys),
            'not_started_tasks': len(unstarted),
            'amgm_survivors_completed': sum(len(done_map[k].get('survivors', [])) for k in done_keys),
            'amgm_survivors_in_progress': sum(len(ckpts[k].get('survivors', [])) for k in prog_keys),
        }

    # Collect all AM-GM survivors (completed + active checkpoints) and certify via stage1_lll
    amgm_items = []
    for r in rows:
        for s in r.get('survivors', []):
            amgm_items.append({
                'source': 'completed',
                'case': r['case'], 't': r['t'], 'delta': r['delta'],
                'L': r['L'], 'd': degree_d(r['case'], r['t'], r['delta']),
                'Q': s['Q'], 'F0': s['F0'], 'LB': s['LB'], 'trace_k': 2,
            })
    for k, ck in sorted(ckpts.items()):
        for s in ck.get('survivors', []):
            amgm_items.append({
                'source': 'in_progress_checkpoint',
                'case': k[0], 't': k[1], 'delta': k[2],
                'L': k[3], 'd': degree_d(k[0], k[1], k[2]),
                'Q': s['Q'], 'F0': s['F0'], 'LB': s['LB'], 'trace_k': 2,
            })

    print(f'[trace -2] Certifying all {len(amgm_items)} AM-GM survivors via Stage-1 LLL on {workers} workers...', flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        cert_results = list(ex.map(_certify_one_survivor, amgm_items))

    # One compact line per survivor goes to a side file; the certificate keeps counts and its hash
    # (thousands of survivors from t = 11 on would otherwise make the certificate multi-megabyte).
    surv_name = 'trace2_survivor_certificates.jsonl'
    surv_path = os.path.join(CERT_DIR, surv_name)
    with open(surv_path, 'w', newline='\n') as f:
        for c in cert_results:
            f.write(json.dumps(c, separators=(',', ':')) + '\n')
    by_tsm = {}
    for c in cert_results:
        key = f"t={c['t']} {c['status']} ({c['stage1_method']})"
        by_tsm[key] = by_tsm.get(key, 0) + 1
    by_task = {}
    for c in cert_results:
        key = f"{c['case']}{c['t']}_d{c['delta']}_L{c['L']}"
        by_task[key] = by_task.get(key, 0) + 1
    surv_summary = {
        'file': surv_name,
        'sha256': sha256_file(surv_path),
        'count': len(cert_results),
        'by_t_status_method': dict(sorted(by_tsm.items())),
        'by_task': dict(sorted(by_task.items())),
        'simplex_lattice_points_total': sum(c['simplex_points'] for c in cert_results),
        'fields': 'case,t,delta,L,d,Q,F0,LB,status,stage1_method,bb_nodes,simplex_points,pisot_solutions,elapsed_sec',
    }

    active_summary = []
    for k, ck in sorted(ckpts.items()):
        sd = ck.get('subtasks_done', 0)
        rem = len(ck.get('queue', []))
        tot = sd + rem
        active_summary.append({
            'task': f'{k[0]}{k[1]}_d{k[2]}_L{k[3]}',
            'case': k[0], 't': k[1], 'delta': k[2], 'L': k[3],
            'd': degree_d(k[0], k[1], k[2]),
            'subtasks_done': sd,
            'subtasks_total': tot,
            'pct_complete': round(100.0 * sd / tot, 1) if tot else 100.0,
            'nodes_explored': ck.get('nodes_total', 0),
            'amgm_survivors': len(ck.get('survivors', [])),
        })

    cert = {
        'certificate_type': 'trace_minus_2_partial_completion',
        'generated_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'git_commit': git_head(),
        'enum_q_c_sha256': sha256_file(os.path.join(PIPE_DIR, 'enum_q.c')),
        'stage1_lll_py_sha256': sha256_file(os.path.join(PIPE_DIR, 'stage1_lll.py')),
        'stage2_results_jsonl_sha256': sha256_file(res_path),
        'scope': {
            'trace': -2,
            'target_degrees': 'd <= 37 (testing conjecture D(2) = 38)',
            'constant_term': 'units only (|c0| = 1)',
            'L_caps_mode': 'certified (conditional on analysis/subagent1_cap_lp.py strict-convexity Smyth LP + mod-2 resultant bounds)',
            'status': 'PARTIAL / INCOMPLETE',
            'caveats': [
                _coverage_caveat(coverage_by_t),
                'Covers units (|c0| = 1) only; non-units (|c0| >= 2) are a separate branch (branch_b.py / analysis/subagent3_nonunit.py).',
                'L-caps are conditional on independent verification of analysis/subagent1_cap_lp.py.',
                'Stage-2 enum_q.c uses IEEE-754 double arithmetic with conservative margins (exploration-grade, not ball-arithmetic certified).',
            ],
        },
        'summary': {
            'completed_tasks_total': len(rows),
            'active_checkpoints_total': len(active_summary),
            'active_checkpoint_nodes_total': sum(a['nodes_explored'] for a in active_summary),
            'amgm_survivors_total': len(cert_results),
            'amgm_survivors_certified_empty': sum(1 for c in cert_results if c['status'] == 'EMPTY'),
            'valid_pisot_units_found': sum(len(c['pisot_solutions']) for c in cert_results),
            'd37_L1_Z_omega_kill': 'exact algebraic kill (2r >= 2 vs AM-GM 2/sqrt(3) pushes LB 6.835 -> 7.680 > F0=7; cross-checked empty by LP lattice enumeration)',
            'elapsed_sec': round(time.time() - t0, 2),
        },
        'coverage_by_t': coverage_by_t,
        'active_checkpoints': active_summary,
        'amgm_survivors_stage1_certificates': surv_summary,
    }
    print(f"[trace -2] DONE in {cert['summary']['elapsed_sec']}s: "
          f"{cert['summary']['amgm_survivors_certified_empty']}/{len(cert_results)} survivors certified EMPTY", flush=True)
    return cert


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 4)
    ap.add_argument('--only', choices=['all', 'trace1', 'trace2'], default='all')
    args = ap.parse_args()

    os.makedirs(CERT_DIR, exist_ok=True)

    if args.only in ('all', 'trace1'):
        c1 = build_trace1_certificate(args.workers)
        p1 = os.path.join(CERT_DIR, 'trace1_d16_certificate.json')
        with open(p1, 'w') as f:
            json.dump(c1, f, indent=2)
        print('Wrote:', p1)

    if args.only in ('all', 'trace2'):
        c2 = build_trace2_partial_certificate(args.workers)
        p2 = os.path.join(CERT_DIR, 'trace2_partial_certificate.json')
        with open(p2, 'w') as f:
            json.dump(c2, f, indent=2)
        print('Wrote:', p2)


if __name__ == '__main__':
    main()
