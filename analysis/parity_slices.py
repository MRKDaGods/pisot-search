#!/usr/bin/env python3
"""RAW-vs-OPT Stage-2 survivor parity on trace -2 (and trace -1) tasks and prefix slices.

bench_trace1.py covers every trace -1 task with t <= 6.  This script extends the
zero-false-prune gate to larger t by comparing, on full tasks or on E1 slices
(enum_q prefix arguments), the Stage-2 survivor set obtained from

    ENUM_Q_MODE=RAW   (case-independent prunes only)      + q_search.filter_lines
    ENUM_Q_MODE=<A0|A1|B0|B1|A1B0>  (all in-tree prunes)  + q_search.filter_lines

The two survivor sets must be identical: every in-tree prune only removes Q that the
exact Stage-2 filter rejects anyway.

Usage:
  python3 analysis/parity_slices.py            # default suite (~10 min)
  python3 analysis/parity_slices.py --quick    # small suite
"""
import argparse, os, re, subprocess, sys, time
from fractions import Fraction

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.join(REPO, 'muse-resume', 'pipeline')
sys.path.insert(0, PIPE)


def enum_bin():
    if os.environ.get('ENUM_Q_BIN'):
        return os.environ['ENUM_Q_BIN']
    for nm in ('enum_q.exe', 'enum_q'):
        p = os.path.join(PIPE, nm)
        if os.path.exists(p):
            return p
    raise SystemExit('enum_q binary not found; build it first')


def run(t, L, ceil, mode, trace_k, e1=None, extra_env=None):
    args = [enum_bin(), str(t), str(L), str(ceil.numerator), str(ceil.denominator)]
    if e1 is not None:
        args += [str(e1[0]), str(e1[1]), '1', '0', '1', '0']
    env = dict(os.environ, ENUM_Q_MODE=mode, ENUM_Q_TRACE=str(trace_k))
    if extra_env:
        env.update(extra_env)
    t0 = time.time()
    p = subprocess.run(args, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    m = re.search(r'nodes_total=(\d+)', p.stderr)
    return [ln for ln in p.stdout.splitlines() if ln.strip()], int(m.group(1)), time.time() - t0


def check(case, t, delta, L, trace_k=2, e1=None, shared=False):
    import q_search
    ceil = q_search.ceiling(case, t, delta, L, trace_k=trace_k)
    if ceil <= 0:
        return None
    mode = 'A1B0' if shared else f'{case}{delta}'
    raw, n_raw, t_raw = run(t, L, ceil, 'RAW', trace_k, e1)
    opt, n_opt, t_opt = run(t, L, ceil, mode, trace_k, e1)
    v03, n_v03, t_v03 = run(t, L, ceil, mode, trace_k, e1,
                            {'ENUM_Q_VB': '0', 'ENUM_Q_LEAF_FACTORED': '0'})
    assert set(opt) <= set(v03) <= set(raw), 'OPT output must be a subset of v0.3 and RAW output'
    s_raw, _ = q_search.filter_lines(case, t, delta, L, raw, trace_k=trace_k)
    s_opt, _ = q_search.filter_lines(case, t, delta, L, opt, trace_k=trace_k)
    a = sorted(tuple(s['Q']) for s in s_raw)
    b = sorted(tuple(s['Q']) for s in s_opt)
    assert a == b, f'SURVIVOR MISMATCH {(case, t, delta, L, trace_k, e1, mode)}: RAW={a} OPT={b}'
    sl = '' if e1 is None else f' E1={e1[0]}..{e1[1]}'
    print(f'  PASS ({case},t={t},d={delta},L={L},tr=-{trace_k},{mode}{sl}) surv={len(a):3d} | '
          f'RAW {n_raw:10d} nodes {len(raw):7d} Q | v0.3 {n_v03:9d} nodes {len(v03):6d} Q {t_v03:6.1f}s | '
          f'v0.4 {n_opt:9d} nodes {len(opt):5d} Q {t_opt:6.1f}s | '
          f'{n_v03 / max(n_opt, 1):5.1f}x nodes', flush=True)
    return n_raw, n_v03, n_opt, len(a)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--quick', action='store_true')
    a = ap.parse_args()
    suite = []
    # full trace -2 tasks, t = 5..7, all four cases and the shared A1/B0 mode
    for t in ((5, 6) if a.quick else (5, 6, 7)):
        for case in 'AB':
            for delta in (0, 1):
                for L in ((2, 4) if a.quick else (2, 3, 4, 6)):
                    suite.append((case, t, delta, L, 2, None, False))
        for L in (2, 4):
            suite.append(('A', t, 1, L, 2, None, True))
            suite.append(('B', t, 0, L, 2, None, True))
    if not a.quick:
        # E1 slices near the trace ceiling (where the tree mass sits), t = 8
        suite += [('B', 8, 1, 4, 2, (48, 49), False), ('B', 8, 1, 4, 2, (51, 51), False),
                  ('A', 8, 1, 2, 2, (22, 23), False), ('A', 8, 0, 3, 2, (33, 34), False),
                  ('B', 8, 0, 2, 2, (24, 25), True), ('B', 8, 1, 6, 2, (70, 71), False),
                  # trace -1 at t = 7 (d = 16/17 range, beyond bench_trace1's default)
                  ('A', 7, 0, 2, 1, None, False), ('B', 7, 1, 3, 1, (30, 32), False)]
    tot = [0, 0, 0, 0]
    n = 0
    for s in suite:
        r = check(*s)
        if r:
            n += 1
            for i in range(4):
                tot[i] += r[i]
    print(f'parity_slices: {n} tasks/slices passed, {tot[3]} Stage-2 survivors matched; '
          f'nodes RAW={tot[0]:,} v0.3={tot[1]:,} v0.4={tot[2]:,} '
          f'({tot[1] / max(tot[2], 1):.1f}x fewer than v0.3)')
