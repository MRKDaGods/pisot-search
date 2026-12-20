#!/usr/bin/env python3
"""Fast exact Stage-1 residue-simplex certifier using LLL + interval branch-and-bound.

Handles all four unit cases (A0, A1, B0, B1) and any negative trace k (default 2).
For a given half-degree polynomial Q(y) (descending coeffs) and delta in {0, 1}:
  1. Builds the exact linear residue map r_j(u) = const_j + sum_k M_{jk} u_k at
     60-digit mpmath precision (matching stage1.py), verifying sum w_j r_j == F0.
  2. Applies LLL basis reduction to the normalized simplex lattice in R^{dim+1},
     collapsing skewed 10^18 coordinate boxes into compact reduced boxes.
  3. Runs exact interval-pruned branch-and-bound over the LLL-reduced box with
     50-digit mpmath verification on every surviving integer point and exact
     Pisot root verification.

Usage:
  python3 pisot_solver.py --self-test         # verify d16A (tr=-1) & d38A (tr=-2) controls
  python3 pisot_solver.py --check-results     # certify every survivor in q_search_results.jsonl + checkpoints
"""
import argparse, glob, json, os, sys, time
from fractions import Fraction
import mpmath as mp

BASE = os.path.dirname(os.path.abspath(__file__))
if BASE not in sys.path:
    sys.path.insert(0, BASE)
import q_search

_ASTRA_DIR = os.path.abspath(os.path.join(BASE, '..', '..', 'analysis', 'astra'))
_astra_verify = None
if os.path.isdir(_ASTRA_DIR):
    if _ASTRA_DIR not in sys.path:
        sys.path.insert(0, _ASTRA_DIR)
    try:
        import verify as _astra_verify
    except Exception:
        _astra_verify = None


def lll_reduce(B_cols, delta_lll=0.99):
    """Float-GSO LLL on columns B_cols (each column in R^m).
    Returns unimodular integer matrix U_cols (columns of U) with det(U) = +-1."""
    n = len(B_cols)
    if n == 0:
        return [], []
    m = len(B_cols[0])
    B = [list(c) for c in B_cols]
    U = [[1 if i == j else 0 for i in range(n)] for j in range(n)]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    def gram_schmidt():
        Bstar, mu, norm2 = [], [[0.0] * n for _ in range(n)], [0.0] * n
        for i in range(n):
            v = list(B[i])
            for j in range(i):
                mu[i][j] = dot(B[i], Bstar[j]) / norm2[j] if norm2[j] > 0 else 0.0
                for r in range(m):
                    v[r] -= mu[i][j] * Bstar[j][r]
            Bstar.append(v)
            norm2[i] = dot(v, v)
        return Bstar, mu, norm2

    Bstar, mu, norm2 = gram_schmidt()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q != 0:
                for r in range(m):
                    B[k][r] -= q * B[j][r]
                for r in range(n):
                    U[k][r] -= q * U[j][r]
                Bstar, mu, norm2 = gram_schmidt()
        if norm2[k] >= (delta_lll - mu[k][k - 1] ** 2) * norm2[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            U[k], U[k - 1] = U[k - 1], U[k]
            Bstar, mu, norm2 = gram_schmidt()
            k = max(k - 1, 1)
    return B, U


def certify_Q_simplex(case, delta, Qc, trace_k=2, dps=60, max_nodes=2000000, use_astra=None,
                      search='auto'):
    """Certify the Stage-1 residue simplex for a single Q(y) (descending integer coeffs).

    When Astra's exact residue-moment verifier (analysis/astra/verify.py) is available and
    enabled (default; disable via STAGE1_ASTRA=0 or use_astra=False), it runs first as an
    exact necessary-condition fast path (~15-30ms, solving high-degree cyclotomic cases like
    A11 d1 L2 in 25 prefixes vs >2M LLL nodes). Any unresolved candidate falls through to the
    exact LLL + 50-digit mpmath root verifier.

    search (LLL stage only):
      'interval' : branch-and-bound over the LLL-reduced box with interval pruning.
      'lp'       : same lattice and same exact leaf test, but the range of every coordinate is
                   the LP min/max over the simplex slice (scipy/HiGHS; constraints relaxed by
                   1e-7 and ranges widened by 1e-6, so no lattice point is lost).  Slower per
                   node, far fewer nodes when the LLL box is huge but the simplex volume is O(1)
                   (A11 d1 L2: box 4.3e9, 1,906 LP nodes).
      'auto'     : 'interval' first; if it exceeds max_nodes and scipy is importable, 'lp'.

    Returns dict:
      {
        'status': 'EMPTY' | 'FOUND' | 'BUDGET_EXCEEDED',
        'method': 'astra_exact' | 'lll' | 'lll_lp',
        'd': int, 'L': int, 'F0': float, 'lat_vol': float,
        'lll_box': int, 'bb_nodes': int, 'leaves_checked': int,
        'pisot_solutions': list of {'P_desc': [...], 'beta': float, 'next_mod': float},
        'simplex_points': int,
        'elapsed': float,
      }
    """
    t0 = time.time()
    t = len(Qc) - 1
    L = Qc[0]
    d = q_search.degree_d(case, t, delta)
    A_asc = q_search.reconstruct_A_coeffs(Qc, delta)  # len = 2t + 1 + delta = deg(A) + 1
    assert A_asc[0] == L and A_asc[-1] == L

    if use_astra is None:
        use_astra = (os.environ.get('STAGE1_ASTRA', '1') != '0')
    if use_astra and _astra_verify is not None:
        try:
            unres, a_nodes, _ = _astra_verify.check(case, delta, Qc, k=trace_k, max_prefixes=2000)
            if unres == 0:
                a1 = A_asc[1]
                F0_ex = (Fraction(2 * a1, L * L)
                         - Fraction(2 * (trace_k + (1 if case == 'A' else 0)), L) - 1)
                return {
                    'status': 'EMPTY', 'method': 'astra_exact',
                    'd': d, 'L': L, 'F0': float(F0_ex), 'lat_vol': 0.0,
                    'lll_box': 0, 'bb_nodes': a_nodes, 'astra_prefixes': a_nodes,
                    'leaves_checked': 0, 'pisot_solutions': [], 'simplex_points': 0,
                    'elapsed': time.time() - t0,
                }
        except Exception:
            pass  # fall through cleanly to exact LLL

    mp.mp.dps = dps

    # Build D(z) coefficients ascending (length d + 1):
    #   Case B: D(z) = -z * A(z)
    #   Case A: D(z) = z * (z - 1) * A(z) = (z^2 - z) * A(z)
    Dc = [0] * (d + 1)
    if case == 'B':
        for i, c in enumerate(A_asc):
            Dc[i + 1] -= c
        s_sym = -1
        known = {d: -2, d - 1: -(L + 2 * trace_k)}
    else:
        for i, c in enumerate(A_asc):
            Dc[i + 1] -= c
            Dc[i + 2] += c
        s_sym = 1
        known = {d: 2, d - 1: L + 2 * trace_k}
    for i, v in list(known.items()):
        known[d - i] = s_sym * v
    Dd = [i * Dc[i] for i in range(1, d + 1)]

    # Free indices i in 2..floor(d/2) (exclude anti-reciprocal middle where d even, s=-1)
    free = []
    for i in range(2, d // 2 + 1):
        if i in known:
            continue
        if s_sym == -1 and 2 * i == d:
            continue  # forced 0
        free.append(i)
    dim = len(free)
    parity = [Dc[i] & 1 for i in free]

    # Orbits of D(z)/z on |z|=1
    y_roots = sorted(mp.re(r) for r in mp.polyroots([mp.mpf(c) for c in Qc], maxsteps=250, extraprec=40))
    assert len(y_roots) == t
    orbits = []
    if delta == 1:
        orbits.append((-mp.mpf(1), 1))
    if case == 'A':
        orbits.append((mp.mpf(1), 1))
    for yr in y_roots:
        ct = (yr - 2) / 2
        st = mp.sqrt(max(mp.mpf(0), 1 - ct * ct))
        orbits.append((mp.mpc(ct, st), 2))
    assert len(orbits) == dim + 1, (len(orbits), dim)

    def eval_asc(c, x):
        v = mp.mpc(0)
        for a in reversed(c):
            v = v * x + a
        return v

    const_p = [0] * (d + 1)
    for i, v in known.items():
        const_p[i] = v
    basis = []
    for i in free:
        b = [0] * (d + 1)
        b[i] += 1
        if d - i != i:
            b[d - i] += s_sym
        basis.append(b)

    a1 = A_asc[1]
    if case == 'A':
        F0 = Fraction(2 * a1, L * L) - Fraction(2 * (trace_k + 1), L) - 1
    else:
        F0 = Fraction(2 * a1, L * L) - Fraction(2 * trace_k, L) - 1
    F0_mp = mp.mpf(F0.numerator) / F0.denominator
    if F0 <= 0:
        return {'status': 'EMPTY', 'd': d, 'L': L, 'F0': float(F0), 'lat_vol': 0.0,
                'lll_box': 0, 'bb_nodes': 0, 'leaves_checked': 0,
                'pisot_solutions': [], 'simplex_points': 0, 'elapsed': time.time() - t0}

    r_const, M = [], []
    weights = [w for _, w in orbits]
    for zeta, w in orbits:
        denom = 2 * zeta * eval_asc(Dd, zeta)
        r_const.append(mp.re(-eval_asc(const_p, zeta) / denom))
        M.append([mp.re(-eval_asc(b, zeta) / denom) for b in basis])

    # Sanity-check exact residue sum identity sum w_j r_j == F0
    err_c = abs(sum(weights[j] * r_const[j] for j in range(dim + 1)) - F0_mp)
    err_m = max((abs(sum(weights[j] * M[j][k] for j in range(dim + 1))) for k in range(dim)), default=mp.mpf(0))
    assert err_c < mp.mpf('1e-35') and err_m < mp.mpf('1e-35'), (err_c, err_m)

    # Parameterize u_k = parity[k] + 2 * n_k, n in Z^dim
    c_vec = [weights[j] * (r_const[j] + sum(M[j][k] * parity[k] for k in range(dim))) for j in range(dim + 1)]
    G = [[weights[j] * 2 * M[j][k] for k in range(dim)] for j in range(dim + 1)]

    # Exact parity-lattice volume
    G_sub = mp.matrix([[G[j][k] for k in range(dim)] for j in range(1, dim + 1)])
    detG = abs(mp.det(G_sub))
    lat_vol = float((F0_mp ** dim) / (mp.factorial(dim) * detG))

    # LLL reduce normalized columns G[:, k] / F0 in R^{dim+1}
    B_cols = [[float(G[j][k] / F0_mp) for j in range(dim + 1)] for k in range(dim)]
    _, U_cols = lll_reduce(B_cols)
    U_mp = mp.matrix([[U_cols[col][row] for col in range(dim)] for row in range(dim)])
    assert abs(int(round(float(mp.det(U_mp))))) == 1

    G_red_sub = G_sub * U_mp
    G_red_inv = G_red_sub ** -1
    c_sub = mp.matrix([c_vec[j] for j in range(1, dim + 1)])
    m0 = -(G_red_inv * c_sub)
    verts_m = [[m0[k] for k in range(dim)]]
    for col in range(dim):
        verts_m.append([m0[k] + F0_mp * G_red_inv[k, col] for k in range(dim)])

    ranges = []
    box_pts = 1
    for k in range(dim):
        lo = min(v[k] for v in verts_m)
        hi = max(v[k] for v in verts_m)
        # Widen slightly for float safety, then exact check at leaves
        ilo = int(mp.floor(lo - mp.mpf('1e-12'))) + 1
        ihi = int(mp.ceil(hi + mp.mpf('1e-12'))) - 1
        ranges.append((ilo, ihi))
        box_pts *= max(0, ihi - ilo + 1)

    if box_pts == 0:
        return {'status': 'EMPTY', 'd': d, 'L': L, 'F0': float(F0), 'lat_vol': lat_vol,
                'lll_box': 0, 'bb_nodes': 0, 'leaves_checked': 0,
                'pisot_solutions': [], 'simplex_points': 0, 'elapsed': time.time() - t0}

    # Order coordinates narrowest-first for fastest branch-and-bound pruning
    order = sorted(range(dim), key=lambda k: (ranges[k][1] - ranges[k][0], k))
    G_full_mp = [[sum(G[j][r] * U_cols[order[k]][r] for r in range(dim)) for k in range(dim)]
                 for j in range(dim + 1)]
    ord_ranges = [ranges[k] for k in order]
    G_flt = [[float(G_full_mp[j][k]) for k in range(dim)] for j in range(dim + 1)]
    c_flt = [float(c_vec[j]) for j in range(dim + 1)]

    rem_max = [[0.0] * (dim + 1) for _ in range(dim + 1)]
    for j in range(dim + 1):
        acc = 0.0
        for k in range(dim - 1, -1, -1):
            lo, hi = ord_ranges[k]
            g = G_flt[j][k]
            acc += g * hi if g >= 0 else g * lo
            rem_max[j][k] = acc

    bb_nodes = 0
    leaves_checked = 0
    simplex_points = 0
    pisot_solutions = []
    budget_hit = False
    cur = list(c_flt)
    mv_ord = [0] * dim

    def rec(k):
        nonlocal bb_nodes, leaves_checked, simplex_points, budget_hit
        if budget_hit:
            return
        bb_nodes += 1
        if bb_nodes > max_nodes:
            budget_hit = True
            return
        if k == dim:
            leaf()
            return
        lo, hi = ord_ranges[k]
        for val in range(lo, hi + 1):
            ok = True
            for j in range(dim + 1):
                if cur[j] + G_flt[j][k] * val + rem_max[j][k + 1] <= -1e-6:
                    ok = False
                    break
            if ok:
                mv_ord[k] = val
                for j in range(dim + 1):
                    cur[j] += G_flt[j][k] * val
                rec(k + 1)
                for j in range(dim + 1):
                    cur[j] -= G_flt[j][k] * val

    def rec_lp(k):
        """LP-pruned enumeration: range of coordinate k over the relaxed simplex slice."""
        nonlocal bb_nodes, budget_hit
        if budget_hit:
            return
        bb_nodes += 1
        if bb_nodes > max_nodes:
            budget_hit = True
            return
        if k == dim:
            leaf()
            return
        A_ub = -G_np[:, k:]
        b_ub = np.array(cur) + 1e-7
        obj = np.zeros(dim - k); obj[0] = 1.0
        bnd = [(None, None)] * (dim - k)
        r_lo = linprog(obj, A_ub=A_ub, b_ub=b_ub, bounds=bnd, method='highs')
        if r_lo.status == 2:          # infeasible slice
            return
        r_hi = linprog(-obj, A_ub=A_ub, b_ub=b_ub, bounds=bnd, method='highs')
        if not (r_lo.success and r_hi.success):
            lo, hi = ord_ranges[k]    # solver trouble: the box range is always valid
        else:
            lo = max(ord_ranges[k][0], int(math.ceil(r_lo.x[0] - 1e-6)))
            hi = min(ord_ranges[k][1], int(math.floor(r_hi.x[0] + 1e-6)))
        for val in range(lo, hi + 1):
            mv_ord[k] = val
            for j in range(dim + 1):
                cur[j] += G_flt[j][k] * val
            rec_lp(k + 1)
            for j in range(dim + 1):
                cur[j] -= G_flt[j][k] * val

    def leaf():
        nonlocal leaves_checked, simplex_points
        if True:
            leaves_checked += 1
            for j in range(dim + 1):
                xj = c_vec[j] + sum(G_full_mp[j][r] * mv_ord[r] for r in range(dim))
                if xj <= 0:
                    return
            simplex_points += 1
            # Reconstruct original m -> n = U * m -> u -> P
            mv = [0] * dim
            for pos, orig_k in enumerate(order):
                mv[orig_k] = mv_ord[pos]
            nv = [sum(U_cols[c][r] * mv[c] for c in range(dim)) for r in range(dim)]
            uv = [parity[r] + 2 * nv[r] for r in range(dim)]
            Uc = list(const_p)
            for r, idx_i in enumerate(free):
                Uc[idx_i] += uv[r]
                if d - idx_i != idx_i:
                    Uc[d - idx_i] += s_sym * uv[r]
            if case == 'B':
                Pc = [(Dc[i] - Uc[i]) // 2 for i in range(d + 1)]
                assert all((Dc[i] - Uc[i]) % 2 == 0 for i in range(d + 1))
            else:
                Pc = [(Uc[i] - Dc[i]) // 2 for i in range(d + 1)]
                assert all((Uc[i] - Dc[i]) % 2 == 0 for i in range(d + 1))
            P_desc = list(reversed(Pc))
            rts = mp.polyroots([mp.mpf(c) for c in P_desc], maxsteps=250, extraprec=30)
            mods = sorted((abs(r) for r in rts), reverse=True)
            is_pisot = (mods[0] > 1 + mp.mpf('1e-9') and mods[1] < 1 - mp.mpf('1e-9'))
            if is_pisot:
                pisot_solutions.append({
                    'P_desc': P_desc, 'beta': float(mods[0]), 'next_mod': float(mods[1])
                })
            return

    method_used = 'lll'
    if search != 'lp':
        rec(0)
    if search == 'lp' or (search == 'auto' and budget_hit):
        try:
            import math
            import numpy as np
            from scipy.optimize import linprog
        except ImportError:
            if search == 'lp':
                raise
        else:
            bb_nodes = leaves_checked = simplex_points = 0
            pisot_solutions = []
            budget_hit = False
            cur = list(c_flt)
            mv_ord = [0] * dim
            G_np = np.array(G_flt)
            rec_lp(0)
            method_used = 'lll_lp'
    status = 'BUDGET_EXCEEDED' if budget_hit else ('FOUND' if pisot_solutions else 'EMPTY')
    return {
        'status': status, 'method': method_used, 'd': d, 'L': L, 'F0': float(F0), 'lat_vol': lat_vol,
        'lll_box': box_pts, 'bb_nodes': bb_nodes, 'leaves_checked': leaves_checked,
        'pisot_solutions': pisot_solutions, 'simplex_points': simplex_points,
        'elapsed': time.time() - t0,
    }


def _y_poly_phi(n):
    import math
    def mul(a, b):
        res = [0.0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): res[i + j] += x * y
        return res
    rs = [2.0 + 2.0 * math.cos(2 * math.pi * k / n) for k in range(1, n // 2 + 1)
          if math.gcd(k, n) == 1 and 2 * k < n]
    p = [1.0]
    for r in rs: p = mul(p, [-r, 1.0])
    return [int(round(c)) for c in reversed(p)]


def _poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): res[i + j] += x * y
    return res


def self_test():
    Q3, Q5, Q7 = _y_poly_phi(3), _y_poly_phi(5), _y_poly_phi(7)
    Q_d16 = _poly_mul(_poly_mul(Q3, Q5), Q7)
    Q_b9 = [3, -43, 253, -792, 1432, -1523, 934, -313, 51, -3]
    Q_b10 = [2, -33, 228, -860, 1937, -2679, 2258, -1119, 306, -41, 2]
    Q_a11 = [2, -35, 261, -1086, 2774, -4511, 4691, -3058, 1195, -259, 27, -1]

    print('=== pisot_solver.py Self-Test ===')
    r16 = certify_Q_simplex('A', 1, Q_d16, trace_k=1)
    print(f"  d16A (trace -1, L=1): status={r16['status']} method={r16['method']} pisot={len(r16['pisot_solutions'])} "
          f"beta={r16['pisot_solutions'][0]['beta']:.6f} ({r16['elapsed']:.3f}s)")
    assert r16['status'] == 'FOUND' and len(r16['pisot_solutions']) == 1
    assert abs(r16['pisot_solutions'][0]['beta'] - 2.0155608) < 1e-5

    rb9 = certify_Q_simplex('B', 1, Q_b9, trace_k=2)
    print(f"  B9 d1 L3 (d=21):      status={rb9['status']} method={rb9['method']} "
          f"nodes={rb9['bb_nodes']:,} ({rb9['elapsed']:.3f}s)")
    assert rb9['status'] == 'EMPTY'

    rb10 = certify_Q_simplex('B', 1, Q_b10, trace_k=2)
    print(f"  B10 d1 L2 (d=23):     status={rb10['status']} method={rb10['method']} "
          f"nodes={rb10['bb_nodes']:,} ({rb10['elapsed']:.3f}s)")
    assert rb10['status'] == 'EMPTY'

    ra11 = certify_Q_simplex('A', 1, Q_a11, trace_k=2)
    print(f"  A11 d1 L2 (d=26):     status={ra11['status']} method={ra11['method']} "
          f"nodes={ra11['bb_nodes']:,} ({ra11['elapsed']:.3f}s)")
    assert ra11['status'] == 'EMPTY' and ra11['method'] == 'astra_exact'
    print('SELF-TEST PASSED!')


def check_results():
    survs = []
    res_path = os.path.join(BASE, 'q_search_results.jsonl')
    if os.path.exists(res_path):
        for ln in open(res_path):
            if not ln.strip(): continue
            r = json.loads(ln)
            for s in r.get('survivors', []):
                survs.append(('done', r['case'], r['t'], r['delta'], r['L'], s))
    for p in sorted(glob.glob(os.path.join(BASE, 'q_search_checkpoint', 'split_*.json'))):
        try: d = json.load(open(p))
        except Exception: continue
        for s in d.get('survivors', []):
            survs.append(('ckpt', d['case'], d['t'], d['delta'], d['L'], s))
    print(f'Certifying {len(survs)} Stage-2 AM-GM survivors via LLL Stage-1...')
    empty = found = budget = 0
    for i, (src, case, t, delta, L, s) in enumerate(survs, 1):
        res = certify_Q_simplex(case, delta, s['Q'], trace_k=2)
        if res['status'] == 'EMPTY': empty += 1
        elif res['status'] == 'FOUND': found += 1
        else: budget += 1
        print(f"  #{i:2d} [{src}] ({case}{t} d{delta} L{L} deg={res['d']}) "
              f"status={res['status']} box={res['lll_box']:,} leaves={res['leaves_checked']} "
              f"({res['elapsed']:.3f}s)")
        if res['pisot_solutions']:
            print('     PISOT FOUND:', res['pisot_solutions'])
    print(f'SUMMARY: EMPTY={empty}, PISOT_FOUND={found}, BUDGET_EXCEEDED={budget}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--check-results', action='store_true')
    args = ap.parse_args()
    if args.self_test:
        self_test()
    if args.check_results:
        check_results()
    if not (args.self_test or args.check_results):
        self_test()
