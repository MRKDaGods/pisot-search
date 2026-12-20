#!/usr/bin/env python3
"""Factor-branching Stage-2 driver, v2 (in-tree factored AM-GM via enum_q S-mode).

Every squarefree Q(y) (roots in (0,4)) has a unique subset S of the cyclotomic
y-polynomials {h_m : m in F} dividing it:  Q = h_S * Q_rem,  Q_rem coprime to
every h_m, m in F.  The branches S partition the Q set exactly.

For each S, enum_q (ENUM_Q_F / ENUM_Q_S) enumerates Q_rem of degree
t - deg(h_S) with
  * the roots of h_S treated as FIXED points on the unit circle (their residues
    get their own factored AM-GM terms, like the roots -1 / +1 already do),
  * the whole-polynomial AM-GM applied to the roots of Q_rem only,
  * coprimality  |Res(Q_rem, h_m)| >= 1  for all m in F  as an in-tree prune
    (energy-LP bound on the potential of the root set at the roots of h_m).

Compared with factor_branch.py (v1) the remainder is no longer enumerated in
RAW mode, and compared with the unfactored tree the dominant population of
whole-AM-GM survivors (multiples of y-1, y-2, y^2-3y+1, ...) is enumerated one
or more degrees lower and tested with the correct factored bound.

Usage:
  python3 factor_branch2.py --run B 9 1 4
  python3 factor_branch2.py --check B 8 1 4          # parity vs unfactored tree
  python3 factor_branch2.py --check-suite            # parity on a task suite
"""
import argparse, itertools, json, math, os, re, subprocess, sys, time
from fractions import Fraction

BASE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_F = (3, 4, 5, 7)


def h_poly(m):
    """Integer y-polynomial (descending) of Phi_m, m >= 3: roots 2 + 2cos(2 pi j/m)."""
    rs = [2.0 + 2.0 * math.cos(2 * math.pi * j / m)
          for j in range(1, (m + 1) // 2) if math.gcd(j, m) == 1 and 2 * j < m]
    p = [1.0]
    for r in rs:
        q = [0.0] * (len(p) + 1)
        for i, c in enumerate(p):
            q[i] += c
            q[i + 1] -= c * r
        p = q
    out = [int(round(c)) for c in p]
    assert all(abs(a - b) < 1e-6 for a, b in zip(out, p)), (m, p)
    return out


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def divisible(Q, h):
    """Exact: h | Q in Q[y] (h monic)."""
    q = list(Q)
    dh = len(h) - 1
    if len(q) - 1 < dh:
        return False
    for i in range(len(q) - dh):
        f = q[i]
        if f:
            for j in range(dh + 1):
                q[i + j] -= f * h[j]
    return all(x == 0 for x in q[len(q) - dh:])


def ceiling_frac(case, t, delta, L, trace_k=2):
    if case == 'A':
        return Fraction(4 * t + 2 * delta - 2 * (trace_k + 1) - L, 2)
    return Fraction(4 * t + 2 * delta - 2 * trace_k - L, 2)


def enum_bin():
    if os.environ.get('ENUM_Q_BIN'):
        return os.environ['ENUM_Q_BIN']
    for nm in ('enum_q.exe', 'enum_q'):
        p = os.path.join(BASE, nm)
        if os.path.exists(p):
            return p
    return os.path.join(BASE, 'enum_q')


def run_enum(args, env_extra, timeout):
    env = dict(os.environ)
    env.update(env_extra)
    proc = subprocess.run([enum_bin()] + [str(a) for a in args], env=env,
                          capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f'enum_q failed ({proc.returncode}): {proc.stderr}')
    m = re.search(r'nodes_total=(\d+)', proc.stderr)
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    return lines, (int(m.group(1)) if m else 0), proc.stderr.strip()


def enumerate_factored(case, t, delta, L, F=DEFAULT_F, trace_k=2, timeout=3600, verbose=False):
    """Return (Q_lines, branch_rows).  Q_lines is a superset of the Stage-2 survivors of
    the task and a subset of the RAW Q set; every line is squarefree-compatible and unique."""
    ceil = ceiling_frac(case, t, delta, L, trace_k)
    hp = {m: h_poly(m) for m in F}
    lines_out, rows = [], []
    if ceil <= 0:
        return lines_out, rows
    for r in range(len(F) + 1):
        for S in itertools.combinations(F, r):
            hS = [1]
            for m in S:
                hS = poly_mul(hS, hp[m])
            degS = len(hS) - 1
            e1S = -hS[1] if degS >= 1 else 0
            t_rem = t - degS
            ceil_rem = ceil - e1S
            if t_rem < 0 or ceil_rem <= 0:
                continue
            if t_rem == 0:
                lines_out.append(' '.join(str(L * c) for c in hS))
                rows.append({'S': list(S), 't_rem': 0, 'nodes': 0, 'Q': 1})
                continue
            env = {'ENUM_Q_MODE': f'{case}{delta}', 'ENUM_Q_TRACE': str(trace_k),
                   'ENUM_Q_F': ','.join(map(str, F)), 'ENUM_Q_S': ','.join(map(str, S))}
            t0 = time.time()
            lines, nodes, err = run_enum([t_rem, L, ceil_rem.numerator, ceil_rem.denominator],
                                         env, timeout)
            kept = 0
            for ln in lines:
                Qr = [int(x) for x in ln.split()]
                if any(divisible(Qr, hp[m]) for m in F):
                    continue  # belongs to another branch (or not squarefree)
                lines_out.append(' '.join(map(str, poly_mul(hS, Qr))))
                kept += 1
            rows.append({'S': list(S), 't_rem': t_rem, 'nodes': nodes, 'Q': kept,
                         'sec': round(time.time() - t0, 2)})
            if verbose:
                print(f'    S={str(list(S)):14s} t_rem={t_rem:2d} nodes={nodes:11d} Q={kept:6d} '
                      f'({time.time() - t0:.1f}s)', flush=True)
    return lines_out, rows


def run_task_factored(case, t, delta, L, F=DEFAULT_F, trace_k=2, timeout=3600, verbose=False):
    import q_search
    t0 = time.time()
    lines, rows = enumerate_factored(case, t, delta, L, F, trace_k, timeout, verbose)
    surv, stats = q_search.filter_lines(case, t, delta, L, lines, trace_k=trace_k)
    return {'case': case, 't': t, 'delta': delta, 'L': L, 'trace_k': trace_k, 'F': list(F),
            'Q_count': len(lines), 'nodes_total': sum(r['nodes'] for r in rows),
            'branches': rows, 'survivors': surv, 'stats': stats,
            'elapsed': time.time() - t0}


def check_task(case, t, delta, L, F=DEFAULT_F, trace_k=2, timeout=3600, verbose=True):
    """Parity: Stage-2 survivors of the factored run == survivors of the unfactored tree."""
    import q_search
    ceil = ceiling_frac(case, t, delta, L, trace_k)
    if ceil <= 0:
        return None
    t0 = time.time()
    lines_u, nodes_u, _ = run_enum([t, L, ceil.numerator, ceil.denominator],
                                   {'ENUM_Q_MODE': f'{case}{delta}', 'ENUM_Q_TRACE': str(trace_k)},
                                   timeout)
    tu = time.time() - t0
    surv_u, _ = q_search.filter_lines(case, t, delta, L, lines_u, trace_k=trace_k)
    t1 = time.time()
    lines_f, rows = enumerate_factored(case, t, delta, L, F, trace_k, timeout)
    tf = time.time() - t1
    surv_f, _ = q_search.filter_lines(case, t, delta, L, lines_f, trace_k=trace_k)
    su = sorted(tuple(s['Q']) for s in surv_u)
    sf = sorted(tuple(s['Q']) for s in surv_f)
    nodes_f = sum(r['nodes'] for r in rows)
    assert len(set(lines_f)) == len(lines_f), 'duplicate Q across branches'
    assert su == sf, (f'SURVIVOR MISMATCH ({case},t={t},d={delta},L={L},tr=-{trace_k}): '
                      f'unfactored={su} factored={sf}')
    if verbose:
        print(f'  PASS ({case},t={t},d={delta},L={L:2d},tr=-{trace_k}) surv={len(su):3d} | '
              f'unfactored {nodes_u:10d} nodes {len(lines_u):6d} Q {tu:6.1f}s | '
              f'factored {nodes_f:10d} nodes {len(lines_f):6d} Q {tf:6.1f}s | '
              f'{nodes_u / max(nodes_f, 1):6.1f}x', flush=True)
    return nodes_u, nodes_f, len(lines_u), len(lines_f), len(su)


def check_suite(t_max=6, trace_ks=(1, 2), F=DEFAULT_F):
    tot_u = tot_f = n = nsurv = 0
    for trace_k in trace_ks:
        for t in range(1, t_max + 1):
            for case in 'AB':
                for delta in (0, 1):
                    for L in range(2, 40):
                        r = check_task(case, t, delta, L, F, trace_k, verbose=(t >= 5))
                        if r is None:
                            continue
                        tot_u += r[0]; tot_f += r[1]; n += 1; nsurv += r[4]
    print(f'check-suite: {n} tasks, {nsurv} Stage-2 survivors, all parity checks passed; '
          f'nodes unfactored={tot_u:,} factored={tot_f:,}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--trace-k', type=int, default=2)
    ap.add_argument('--F', default=','.join(map(str, DEFAULT_F)))
    ap.add_argument('--run', nargs=4, metavar=('CASE', 'T', 'DELTA', 'L'))
    ap.add_argument('--check', nargs=4, metavar=('CASE', 'T', 'DELTA', 'L'))
    ap.add_argument('--check-suite', action='store_true')
    ap.add_argument('--t-max', type=int, default=6)
    ap.add_argument('--timeout', type=int, default=36000)
    a = ap.parse_args()
    F = tuple(int(x) for x in a.F.split(',') if x)
    if a.check_suite:
        check_suite(a.t_max, F=F)
    if a.check:
        c, t, d, L = a.check[0], int(a.check[1]), int(a.check[2]), int(a.check[3])
        check_task(c, t, d, L, F, a.trace_k, a.timeout)
    if a.run:
        c, t, d, L = a.run[0], int(a.run[1]), int(a.run[2]), int(a.run[3])
        res = run_task_factored(c, t, d, L, F, a.trace_k, a.timeout, verbose=True)
        print(json.dumps({k: v for k, v in res.items() if k != 'branches'}, indent=1))
