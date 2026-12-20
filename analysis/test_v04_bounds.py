#!/usr/bin/env python3
"""Offline invariant tests for the v0.4 in-tree bounds of enum_q.c.

  [1] Cohn-Kumar majorant K_M: closed form, K_M >= log|2 sin(phi/2)|, kappa_k <= 0,
      Hermite contact at the M-th roots of unity (40-digit mpmath).
  [2] Energy-LP bound with fixed charges: randomized soundness against exact
      log Delta_z + sum_w 2 q_w sum_j log|z_j - w|.
  [3] Toeplitz / Verblunsky identities for symmetric N-atom measures.
  [4] Controls: the witnesses P1 (d=16, trace -1), P2 (d=38, trace -2) and the L=2, d=36
      near-miss are never pruned by the Toeplitz or energy-LP bounds at any prefix level.
  [5] Leaf factored AM-GM: |D'(w)| formula and the coarse factored bound are consistent with
      q_search.amgm_filter (bound <= exact factored bound; equality when the remainder is
      irreducible).
  [6] v0.5 tail penalty: the power sums c_{p+1..2p+1} are affine in the unknown coefficients
      (checked against the true values at 40 digits), and the energy bound minus the
      least-squares tail minimum is still >= the true value.

Run:  python3 analysis/test_v04_bounds.py
"""
import math, os, random, sys
import mpmath as mp

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'muse-resume', 'pipeline'))
mp.mp.dps = 40
_ck_cache = {}


def ck(M):
    """(kappa[0..M-1], K_M(0)) for the Hermite interpolant of log|2 sin(phi/2)| at the
    nonzero M-th roots of unity:
        G_k   = sum_{m=1}^{M-1} cos(2 pi k m / M) log(2 sin(pi m / M))
        v     = K_M(0) = 1 - M/2 - G_1
        kappa_0 = (v + log M)/M,  kappa_k = (2/M^2) [ (M-k)(G_k + v) + k - M/2 ]."""
    if M in _ck_cache:
        return _ck_cache[M]
    lg = [None] + [mp.log(2 * mp.sin(mp.pi * m / M)) for m in range(1, M)]
    G = [None] + [mp.fsum(mp.cos(2 * mp.pi * ((k * m) % M) / M) * lg[m] for m in range(1, M))
                  for k in range(1, M)]
    v = 1 - mp.mpf(M) / 2 - G[1]
    kap = [(v + mp.log(M)) / M] + [mp.mpf(2) / M ** 2 * ((M - k) * (G[k] + v) + k - mp.mpf(M) / 2)
                                   for k in range(1, M)]
    _ck_cache[M] = (kap, v)
    return kap, v


def K_eval(M, phi):
    kap, _ = ck(M)
    return kap[0] + mp.fsum(kap[k] * mp.cos(k * phi) for k in range(1, M))


def test_majorant():
    print('[1] Cohn-Kumar majorant K_M (M = 3..72) ...')
    for M in list(range(3, 41)) + [48, 55, 64, 72]:
        kap, v = ck(M)
        assert all(kap[k] <= mp.mpf(10) ** -30 for k in range(1, M)), f'kappa sign fails M={M}'
        assert abs(kap[M - 1]) < mp.mpf(10) ** -30, 'degree must be M-2'
        assert abs(kap[1] + (1 - mp.mpf(2) / M)) < mp.mpf(10) ** -30, 'kappa_1 = -(1 - 2/M)'
        # Hermite contact at phi_m = 2 pi m / M, m = 1..M-1
        for m in range(1, M):
            phi = 2 * mp.pi * m / M
            assert abs(K_eval(M, phi) - mp.log(2 * mp.sin(phi / 2))) < mp.mpf(10) ** -28
            dK = -mp.fsum(k * kap[k] * mp.sin(k * phi) for k in range(1, M))
            assert abs(dK - mp.cot(phi / 2) / 2) < mp.mpf(10) ** -26
        # domination on a grid (K - L vanishes to second order at the nodes)
        worst = min(K_eval(M, phi) - mp.log(2 * mp.sin(phi / 2))
                    for phi in (mp.pi * (j + mp.mpf(1) / 3) / (6 * M) for j in range(6 * M)))
        assert worst > -mp.mpf(10) ** -28, f'domination fails M={M}: {worst}'
    print('    PASS: kappa_k <= 0, kappa_{M-1} = 0, double contact at roots of unity, K_M >= L on grid')


def energy_bound(N, c, sites, M, n):
    """sites: list of (theta, q) points (both conjugates listed explicitly)."""
    kap, v = ck(M)
    sq = sum(q for _, q in sites)
    sq2 = sum(q * q for _, q in sites)
    cross = mp.fsum(qa * qb * K_eval(M, ta - tb)
                    for i, (ta, qa) in enumerate(sites) for j, (tb, qb) in enumerate(sites) if i != j)
    b = kap[0] * (N + sq) ** 2 - (N + sq2) * v - cross
    for k in range(1, min(n, M - 1) + 1):
        off = mp.fsum(q * mp.cos(k * th) for th, q in sites)
        b += kap[k] * (c[k] + off) ** 2
    return b


def test_energy_random(trials=1500):
    print(f'[2] energy-LP bound with fixed charges: {trials} random configurations ...')
    rnd = random.Random(7)
    worst = mp.inf
    for _ in range(trials):
        t = rnd.randint(1, 9)
        N = 2 * t
        if rnd.random() < 0.5:
            th = sorted(rnd.uniform(0.02, math.pi - 0.02) for _ in range(t))
        else:  # near-equidistributed (tight regime)
            th = sorted(min(math.pi - 0.01, max(0.01, (j + 0.5) * math.pi / t + rnd.gauss(0, 0.3 / t)))
                        for j in range(t))
        if min(b - a for a, b in zip(th, th[1:])) < 1e-4 if t > 1 else False:
            continue
        sites = []
        if rnd.random() < 0.5:
            sites.append((math.pi, rnd.choice([0.5, 1.0])))
        if rnd.random() < 0.5:
            sites.append((0.0, rnd.choice([0.5, 1.0])))
        for m in rnd.sample([3, 4, 5, 7], rnd.randint(0, 2)):
            q = rnd.choice([0.5, 1.0, 1.5])
            for j in range(1, m):
                if math.gcd(j, m) == 1:
                    sites.append((2 * math.pi * j / m, q))
        if any(abs(a - (sth % (2 * math.pi))) < 1e-3 or abs(2 * math.pi - a - (sth % (2 * math.pi))) < 1e-3
               for a in th for sth, _ in sites):
            continue
        atoms = th + [-x for x in th]
        c = [mp.fsum(mp.cos(k * a) for a in atoms) for k in range(t + 1)]
        true = mp.fsum(mp.log(abs(2 * mp.sin((atoms[i] - atoms[j]) / 2)))
                       for i in range(N) for j in range(N) if i != j)
        true += mp.fsum(2 * q * mp.log(abs(2 * mp.sin((a - sth) / 2))) for a in atoms for sth, q in sites)
        M = rnd.randint(max(3, N), 3 * N + 6)
        n = rnd.randint(0, t)
        slack = energy_bound(N, c, sites, M, n) - true
        worst = min(worst, slack)
        assert slack > -mp.mpf(10) ** -20, f'ENERGY BOUND VIOLATED: slack={slack} N={N} M={M} n={n}'
    print(f'    PASS: min(bound - true) = {float(worst):.4f} >= 0')


def levinson(c, n):
    phi, beta, al = [mp.mpf(1)], c[0], []
    for k in range(n):
        a = mp.fsum(phi[i] * c[i + 1] for i in range(k + 1)) / beta
        new = [mp.mpf(0)] * (k + 2)
        for i in range(k + 1):
            new[i + 1] += phi[i]
            new[i] -= a * phi[k - i]
        phi, beta = new, beta * (1 - a * a)
        al.append(a)
    return al


def test_toeplitz(trials=200):
    print(f'[3] Toeplitz / Verblunsky identities: {trials} random symmetric configurations ...')
    rnd = random.Random(11)
    mp.mp.dps = 120   # Levinson on clustered configurations is ill-conditioned
    for _ in range(trials):
        t = rnd.randint(1, 8)
        N = 2 * t
        y = sorted(rnd.uniform(0.05, 3.95) for _ in range(t))
        if t > 1 and min(b - a for a, b in zip(y, y[1:])) < 1e-3:
            continue
        y = [mp.mpf(v) for v in y]
        th = [mp.acos((v - 2) / 2) for v in y]
        c = [2 * mp.fsum(mp.cos(k * a) for a in th) for k in range(N + 1)]
        al = levinson(c, N)
        f0 = mp.fprod(y); f4 = mp.fprod(4 - v for v in y)
        disc = mp.fprod((y[i] - y[j]) ** 2 for i in range(t) for j in range(i))
        Dz = disc ** 2 * f0 * f4
        toep = N ** N * mp.fprod((1 - al[j] ** 2) ** (N - 1 - j) for j in range(N - 1))
        assert abs(mp.log(Dz) - mp.log(toep)) < mp.mpf(10) ** -15
        assert abs(mp.fprod(1 - a for a in al) / f4 - 1) < mp.mpf(10) ** -15
        assert abs(mp.fprod(1 + (-1) ** j * a for j, a in enumerate(al)) / f0 - 1) < mp.mpf(10) ** -15
        assert all(abs(a) < 1 for a in al[:-1]) and abs(al[-1] + 1) < mp.mpf(10) ** -15
    mp.mp.dps = 40
    print('    PASS: Delta_z = N^N prod (1-a_j^2)^(N-1-j), |f(4)| = prod (1-a_j), f(0) = prod (1+(-1)^j a_j)')


def _mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, yv in enumerate(b):
            res[i + j] += x * yv
    return res


def _y_poly_phi(n):
    rs = [2.0 + 2.0 * math.cos(2 * math.pi * k / n) for k in range(1, n // 2 + 1)
          if math.gcd(k, n) == 1 and 2 * k < n]
    p = [1.0]
    for r in rs:
        p = _mul(p, [-r, 1.0])
    return [int(round(x)) for x in reversed(p)]


def test_controls():
    print('[4] controls: witnesses are never pruned by the v0.4 prefix bounds ...')
    import numpy as np
    Q3, Q5, Q7, Q11, Q13 = (_y_poly_phi(n) for n in (3, 5, 7, 11, 13))
    A1_y = _mul(_mul(Q3, Q5), Q7)
    A2_y = _mul(_mul(A1_y, Q11), Q13)
    Q_sub2 = [2, -35, 257, -1031, 2466, -3602, 3162, -1576, 395, -38, 1]
    controls = [('P1 (d=16, A1, tr=-1)', A1_y, 1, 1, 1), ('P2 (d=38, A1, tr=-2)', A2_y, 1, 1, 2),
                ('Sub2 L=2 d=36 (A1, tr=-2)', _mul(A1_y, Q_sub2), 1, 1, 2)]
    for name, Qc, isA, dl, trk in controls:
        t = len(Qc) - 1; L = Qc[0]; N = 2 * t
        y = np.sort(np.roots(Qc).real)
        assert len(y) == t and y[0] > 0 and y[-1] < 4
        th = [mp.acos((mp.mpf(float(v)) - 2) / 2) for v in y]
        c = [2 * mp.fsum(mp.cos(k * a) for a in th) for k in range(t + 1)]
        d = 2 * t + dl + (3 if isA else 2)
        E1 = -Qc[1]
        a1 = 2 * t * L - E1 + (L if dl else 0)
        F0 = mp.mpf(2 * a1) / (L * L) - mp.mpf(2 * (trk + 1) if isA else 2 * trk) / L - 1
        f0 = mp.fprod(mp.mpf(float(v)) for v in y); f4 = mp.fprod(4 - mp.mpf(float(v)) for v in y)
        disc = mp.fprod((mp.mpf(float(y[i])) - mp.mpf(float(y[j]))) ** 2 for i in range(t) for j in range(i))
        logD = 2 * mp.log(disc) + (1 + dl) * mp.log(f0) + (1 + isA) * mp.log(f4)
        Q0, Q4 = L * f0, L * f4
        extra = (mp.mpf(1) / ((2 if isA else 1) * Q0) if dl else 0) + (mp.mpf(1) / ((2 if dl else 1) * Q4) if isA else 0)
        lb_true = N * mp.exp((-(d + N) * mp.log(L) - logD) / N) + extra
        assert lb_true <= F0, f'{name}: witness must satisfy the whole AM-GM bound'
        sites = ([(math.pi, 0.5)] if dl else []) + ([(0.0, 0.5)] if isA else [])
        al = levinson([mp.mpf(N)] + c[1:], t)
        for n in range(1, t + 1):
            assert all(abs(a) < 1 for a in al[:n]), f'{name}: Toeplitz feasibility'
            best = min(energy_bound(N, c, sites, M, n) for M in range(N, 3 * N + 3, max(1, N // 6)))
            assert best >= logD - mp.mpf(10) ** -12, f'{name}: energy bound below true log D at n={n}'
            lb = N * mp.exp((-(d + N) * mp.log(L) - best) / N) + extra
            assert lb <= F0 * (1 + mp.mpf(10) ** -9), f'FALSE PRUNE on {name} at n={n}: lb={lb} > F0={F0}'
        print(f'    PASS {name:28s}: F0={float(F0):.4f}, whole LB={float(lb_true):.4f}; no prune at n=1..{t}')


def test_leaf_factored(trials=60):
    print(f'[5] leaf factored AM-GM vs q_search.amgm_filter: {trials} reducible Q ...')
    import q_search
    from sympy import Poly, symbols, factor_list, ZZ
    yy = symbols('y')
    rnd = random.Random(3)
    hs = {m: _y_poly_phi(m) for m in (3, 4, 5, 6, 7, 8, 9, 10, 12)}
    pool = [[2, -5, 1], [2, -4, 1], [2, -7, 4], [3, -7, 1], [2, -9, 9, -1], [2, -11, 17, -7],
            [2, -3], [3, -5], [1, -5, 5], [1, -4, 1]]
    done = eq = 0
    while done < trials:
        S = rnd.sample(sorted(hs), rnd.randint(1, 3))
        R = rnd.choice(pool)
        Q = R
        for m in S:
            Q = _mul(Q, hs[m])
        t = len(Q) - 1; L = Q[0]
        case = rnd.choice('AB'); dl = rnd.choice((0, 1)); isA = 1 if case == 'A' else 0
        if q_search.disc_Q(Q) == 0:
            continue
        d = q_search.degree_d(case, t, dl)
        A = q_search.reconstruct_A(Q, dl)
        F0, lb_exact, _ = q_search.amgm_filter(case, A, d, L, trace_k=2)
        if lb_exact is None or lb_exact == float('inf'):
            continue
        # coarse factored bound: cyclotomic h_m (deg <= 3) dividing Q split off, rest one block
        Qp = Poly(Q, yy, domain=ZZ)
        dQ = Qp.diff()
        w = q_search.whole_lb(Q, case, dl, L, d)
        P_rest = mp.mpf(w[3].numerator) / mp.mpf(w[3].denominator)
        lfix = mp.mpf(0); terms = mp.mpf(0); efix = 0
        for m, h in hs.items():
            hp = Poly(h, yy, domain=ZZ)
            if Qp.rem(hp).is_zero and len(h) - 1 <= 3:
                lPi = mp.mpf(0)
                for j in range(1, m):
                    if math.gcd(j, m) == 1 and 2 * j < m:
                        yw = 2 + 2 * mp.cos(2 * mp.pi * j / m)
                        dq = abs(mp.mpf(1) * sum(int(cc) * yw ** (dQ.degree() - i) for i, cc in enumerate(dQ.all_coeffs())))
                        lPi += (1 + isA) * mp.log(4 - yw) + (1 + dl) * mp.log(yw) + 2 * mp.log(dq)
                e = 2 * (len(h) - 1)
                terms += e * mp.exp(-lPi / e); lfix += lPi; efix += e
        Nr = 2 * t - efix
        lb = terms + mp.mpf(w[2].numerator) / w[2].denominator
        if Nr > 0:
            lb += Nr * mp.exp((-d * mp.log(L) - (mp.log(P_rest) - lfix)) / Nr)
        assert lb <= lb_exact * (1 + 1e-9), f'coarse factored bound exceeds exact: {lb} > {lb_exact} for Q={Q}'
        nfac = sum(mm for _, mm in factor_list(Qp.as_expr(), yy)[1])
        if nfac == len(S) + 1 and 3 not in S:  # remainder irreducible, no Phi_3 integrality term
            assert abs(lb - lb_exact) < 1e-7 * max(1.0, lb_exact), (float(lb), lb_exact, Q)
            eq += 1
        done += 1
    print(f'    PASS: coarse bound <= exact factored bound on {done} Q, equality on {eq} fully-split cases')


def tail_rows(a, p, t):
    """Affine tail rows for the known prefix a_0..a_p of the palindromic monic z-polynomial
    (degree 2t):  for k = p+1..2p+1,
        c_k = c0_k + sum_{j=p+1}^{t} g_k[j] a_j ,
    from  c_k = c^{(p)}_k - k sum_{j=p+1}^{k} a_j h_{k-j},  1/Ahat_p = sum_m h_m x^m,
    c^{(p)} = power sums of the truncated Ahat_p, and a_j = a_{2t-j} for j > t."""
    K = 2 * p + 1
    h = [mp.mpf(1)] + [mp.mpf(0)] * K
    for m in range(1, K + 1):
        h[m] = -mp.fsum(a[i] * h[m - i] for i in range(1, min(m, p) + 1))
    cp = [mp.mpf(0)] * (K + 1)
    for k in range(1, K + 1):
        cp[k] = -(mp.fsum(a[i] * cp[k - i] for i in range(1, min(k - 1, p) + 1)) + (k * a[k] if k <= p else 0))
    rows = {}
    for k in range(p + 1, K + 1):
        c0 = cp[k]; g = {j: mp.mpf(0) for j in range(p + 1, t + 1)}
        for j in range(p + 1, min(k, 2 * t) + 1):
            jj = j if j <= t else 2 * t - j
            coef = -k * h[k - j]
            if jj <= p:
                c0 += coef * a[jj]
            else:
                g[jj] += coef
        rows[k] = (c0, g)
    return rows


def test_tail(trials=120):
    print(f'[6] v0.5 tail penalty: affine tail rows and penalised energy bound, {trials} configurations ...')
    rnd = random.Random(19)
    worst = mp.inf; npen = 0
    for _ in range(trials):
        t = rnd.randint(4, 9); N = 2 * t
        th = sorted(min(math.pi - 0.02, max(0.02, (j + 0.5) * math.pi / t + rnd.gauss(0, 0.25 / t))) for j in range(t))
        if min(b - a for a, b in zip(th, th[1:])) < 1e-3:
            continue
        th = [mp.mpf(x) for x in th]
        atoms = th + [-x for x in th]
        # monic palindromic coefficients a_0..a_2t from the roots
        a = [mp.mpf(1)]
        for ang in th:   # multiply by z^2 - 2cos(ang) z + 1
            c2 = -2 * mp.cos(ang); new = [mp.mpf(0)] * (len(a) + 2)
            for i, v in enumerate(a):
                new[i] += v; new[i + 1] += c2 * v; new[i + 2] += v
            a = new
        c = [mp.fsum(mp.cos(k * x) for x in atoms) for k in range(2 * t)]
        n = rnd.randint(max(2, (t + 3) // 2), t - 1)      # level; known prefix p = n - 1
        p = n - 1
        rows = tail_rows(a, p, t)
        for k, (c0, g) in rows.items():                    # affine identity with the true coefficients
            val = c0 + mp.fsum(g[j] * a[j] for j in g)
            assert abs(val - c[k]) < mp.mpf(10) ** -22, f'tail row k={k} wrong: {val} vs {c[k]}'
        # penalised bound: rows k = n+1..2n-1, unknowns a_{n+1..t} (a_n = true value)
        sites = rnd.choice([[], [(math.pi, 0.5)], [(math.pi, 0.5), (0.0, 0.5)]])
        M = 2 * N
        kap, _ = ck(M)
        ks = [k for k in range(n + 1, 2 * n) if k < M]
        unk = list(range(n + 1, t + 1))
        if len(ks) <= len(unk):
            continue
        off = {k: mp.fsum(q * mp.cos(k * sth) for sth, q in sites) for k in ks}
        b = [rows[k][0] + rows[k][1][n] * a[n] + off[k] for k in ks]
        G = mp.matrix(len(ks), len(unk))
        for i, k in enumerate(ks):
            for jx, j in enumerate(unk):
                G[i, jx] = rows[k][1][j]
        W = mp.diag([-kap[k] for k in ks])
        x = mp.lu_solve(G.T * W * G, -(G.T * W * mp.matrix(b)))
        r = G * x + mp.matrix(b)
        pen = mp.fsum(-kap[k] * r[i] ** 2 for i, k in enumerate(ks))
        true_tail = mp.fsum(-kap[k] * (c[k] + off[k]) ** 2 for k in ks)
        assert pen <= true_tail + mp.mpf(10) ** -18
        true = mp.fsum(mp.log(abs(2 * mp.sin((atoms[i] - atoms[j]) / 2)))
                       for i in range(N) for j in range(N) if i != j)
        true += mp.fsum(2 * q * mp.log(abs(2 * mp.sin((x_ - sth) / 2))) for x_ in atoms for sth, q in sites)
        slack = energy_bound(N, c, sites, M, n) - pen - true
        worst = min(worst, slack); npen += 1
        assert slack > -mp.mpf(10) ** -18, f'PENALISED BOUND VIOLATED: slack={slack} t={t} n={n}'
    print(f'    PASS: affine rows exact; penalised bound >= true log D on {npen} cases (min slack {float(worst):.4f})')


if __name__ == '__main__':
    test_majorant()
    test_energy_random()
    test_toeplitz()
    test_controls()
    test_leaf_factored()
    test_tail()
    print('\nALL v0.4 BOUND TESTS PASSED!')
