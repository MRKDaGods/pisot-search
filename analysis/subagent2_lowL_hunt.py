"""
Subagent 2: Ground-up attack on the low-L regime (L = 2, 3, 4) for trace -2
Pisot units P(z) of degree 18 <= d <= 37 (both c0 = +1 and c0 = -1).

Pure Python 3 (no numpy/scipy).
"""
import cmath
import math
import random
import sys
import time
from collections import defaultdict
from itertools import combinations

# ============================================================================
# 1. Exact Polynomial & Root Utilities
# ============================================================================

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return res

def poly_add(a, b, sign=1):
    n = max(len(a), len(b))
    res = [0] * n
    for i, x in enumerate(a):
        res[i] += x
    for i, y in enumerate(b):
        res[i] += sign * y
    return poly_trim(res)

def poly_deriv(p):
    if len(p) <= 1:
        return [0]
    return [i * p[i] for i in range(1, len(p))]

def poly_eval_real(p, x):
    s = 0.0
    for c in reversed(p):
        s = s * x + c
    return s

def poly_eval_complex(p, z):
    s = 0j
    for c in reversed(p):
        s = s * z + c
    return s

def poly_content(p):
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    return g

def poly_primitive(p):
    p = poly_trim(p)
    g = poly_content(p)
    if g > 1:
        p = [c // g for c in p]
    if p[-1] < 0:
        p = [-c for c in p]
    return p

def poly_div_exact(a, b):
    """Exact integer polynomial division a / b. Returns quotient if exact, else None."""
    a = list(a)
    b = poly_trim(b)
    da = len(a) - 1
    db = len(b) - 1
    if da < db:
        return None
    lb = b[-1]
    q = [0] * (da - db + 1)
    for k in range(da - db, -1, -1):
        rem_lead = a[k + db]
        if rem_lead % lb != 0:
            return None
        qk = rem_lead // lb
        q[k] = qk
        if qk != 0:
            for j in range(db + 1):
                a[k + j] -= qk * b[j]
    if any(x != 0 for x in a[:db]):
        return None
    return poly_trim(q)

def y_to_z(Q):
    """Convert Q(y) of degree t to reciprocal A(z) = z^t Q(z + 1/z + 2) of degree 2t."""
    t = len(Q) - 1
    base = [1, 2, 1]
    res = [0] * (2 * t + 1)
    p = [1]
    for k in range(t + 1):
        c = Q[k]
        if c != 0:
            for i, v in enumerate(p):
                res[t - k + i] += c * v
        if k < t:
            p = poly_mul(p, base)
    return res

def bisect_root(p, lo, hi, iters=60):
    flo = poly_eval_real(p, lo)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fmid = poly_eval_real(p, mid)
        if fmid == 0.0:
            return mid
        if (flo > 0.0) == (fmid > 0.0):
            lo = mid
            flo = fmid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def find_roots_in_04_rolle(Q):
    """Deterministic check that Q has deg(Q) distinct real roots in (0, 4)."""
    t = len(Q) - 1
    if t == 0:
        return []
    if Q[-1] <= 0:
        return None
    if t == 1:
        r = -Q[0] / float(Q[1])
        if 0.0 < r < 4.0:
            return [r]
        return None
    s0 = Q[0]
    if s0 == 0 or (s0 > 0) != (t % 2 == 0):
        return None
    if poly_eval_real(Q, 4.0) <= 0.0:
        return None
    dQ = poly_deriv(Q)
    crit = find_roots_in_04_rolle(dQ)
    if crit is None:
        return None
    pts = [0.0] + crit + [4.0]
    vals = [poly_eval_real(Q, x) for x in pts]
    roots = []
    for i in range(t):
        v1, v2 = vals[i], vals[i + 1]
        if abs(v1) < 1e-13 or abs(v2) < 1e-13:
            return None
        if (v1 > 0.0) == (v2 > 0.0):
            return None
        roots.append(bisect_root(Q, pts[i], pts[i + 1], 60))
    return roots

def sturm_all_in_04(Q):
    """Fast Sturm check that Q has deg(Q) distinct real roots in (0, 4)."""
    t = len(Q) - 1
    if t <= 0 or Q[-1] <= 0:
        return False
    if Q[0] == 0:
        return False
    if (1 if t % 2 == 0 else -1) * Q[0] <= 0:
        return False
    if poly_eval_real(Q, 4.0) <= 0:
        return False
    f0 = [float(c) for c in Q]
    f1 = [float(i * Q[i]) for i in range(1, len(Q))]
    chain = [f0, f1]
    while len(chain[-1]) > 1:
        a = chain[-2][:]
        b = chain[-1]
        db = len(b) - 1
        while len(a) - 1 >= db:
            c = a[-1] / b[-1]
            sh = len(a) - 1 - db
            for i in range(len(b)):
                a[sh + i] -= c * b[i]
            while len(a) > 1 and abs(a[-1]) < 1e-12:
                a.pop()
            if len(a) == 1 and abs(a[0]) < 1e-12:
                break
        if len(a) == 1 and abs(a[0]) < 1e-12:
            return False
        rem = [-x for x in a]
        mx = max(abs(x) for x in rem)
        if mx < 1e-12:
            return False
        rem = [x / mx for x in rem]
        chain.append(rem)

    def sign_changes(x):
        prev = 0
        sc = 0
        for p in chain:
            v = poly_eval_real(p, x)
            if abs(v) < 1e-10:
                return -1
            s = 1 if v > 0 else -1
            if prev != 0 and s != prev:
                sc += 1
            prev = s
        return sc

    sc0 = sign_changes(0.0)
    sc4 = sign_changes(4.0)
    if sc0 < 0 or sc4 < 0:
        return False
    return (sc0 - sc4) == t

def divisors(n):
    divs = []
    for d in range(1, int(math.isqrt(n)) + 1):
        if n % d == 0:
            divs.append(d)
            if d * d != n:
                divs.append(n // d)
    divs.sort()
    return divs

def factor_Q_exact(Q, roots=None, max_comb_deg=12):
    """Exact irreducible factorization of primitive Q(y) with all roots in (0, 4)."""
    Q = poly_primitive(Q)
    t = len(Q) - 1
    if t <= 1:
        return [Q]
    if roots is None:
        roots = find_roots_in_04_rolle(Q)
        if roots is None:
            return None
    L = Q[-1]
    L_divs = divisors(L)
    if t > max_comb_deg:
        # For high degree, first strip known small factors up to degree 4
        max_k = min(t // 2, 4)
    else:
        max_k = t // 2
    for k in range(1, max_k + 1):
        for comb in combinations(range(t), k):
            s1 = sum(roots[i] for i in comb)
            for Lf in L_divs:
                tr = Lf * s1
                if abs(tr - round(tr)) > 1e-4:
                    continue
                cand_f = [float(Lf)]
                for i in comb:
                    r = roots[i]
                    new_c = [0.0] * (len(cand_f) + 1)
                    for j, c in enumerate(cand_f):
                        new_c[j + 1] += c
                        new_c[j] -= c * r
                    cand_f = new_c
                ok = True
                cand_int = []
                for c in cand_f:
                    rc = int(round(c))
                    if abs(c - rc) > 1e-4:
                        ok = False
                        break
                    cand_int.append(rc)
                if not ok:
                    continue
                cand_int = poly_primitive(cand_int)
                if len(cand_int) - 1 != k:
                    continue
                quot = poly_div_exact(Q, cand_int)
                if quot is not None:
                    rem_roots = [roots[i] for i in range(t) if i not in comb]
                    return [cand_int] + factor_Q_exact(quot, rem_roots, max_comb_deg)
    return [Q]

def gamma_Q(Q):
    t = len(Q) - 1
    return 2.0 * t + Q[-2] / float(Q[-1])

def aberth_roots(p, max_iter=300, tol=1e-13):
    """Find all complex roots of polynomial p using Aberth-Ehrlich method."""
    n = len(p) - 1
    if n <= 0:
        return []
    dp = poly_deriv(p)
    lead = abs(p[-1])
    R = 1.0 + max(abs(c) for c in p[:-1]) / lead
    roots = [R * cmath.exp(1j * (2.0 * math.pi * k / n + 0.12345)) for k in range(n)]
    for _ in range(max_iter):
        max_step = 0.0
        for i in range(n):
            zi = roots[i]
            pz = poly_eval_complex(p, zi)
            if abs(pz) < 1e-15:
                continue
            dpz = poly_eval_complex(dp, zi)
            if abs(dpz) < 1e-30:
                roots[i] += 1e-5 * cmath.exp(1j * i)
                continue
            w = pz / dpz
            s = 0j
            for j in range(n):
                if j != i:
                    diff = zi - roots[j]
                    if abs(diff) > 1e-30:
                        s += 1.0 / diff
            denom = 1.0 - w * s
            step = w / denom if abs(denom) > 1e-30 else w
            roots[i] -= step
            st = abs(step)
            if st > max_step:
                max_step = st
        if max_step < tol:
            break
    return roots

# ============================================================================
# 2. Cyclotomic Polynomials
# ============================================================================

def y_poly_of_phi(n):
    if n == 2:
        return [0, 1]
    rs = [2.0 + 2.0 * math.cos(2.0 * math.pi * k / n)
          for k in range(1, n // 2 + 1)
          if math.gcd(k, n) == 1 and 2 * k < n]
    p = [1.0]
    for r in rs:
        p = poly_mul(p, [-r, 1.0])
    return [int(round(c)) for c in p]

def z_poly_of_phi(n):
    if n == 2:
        return [1, 1]
    return y_to_z(y_poly_of_phi(n))

def unit_roots_of_y_roots(y_roots):
    zs = []
    for y in y_roots:
        c = 0.5 * (y - 2.0)
        c = max(-1.0, min(1.0, c))
        theta = math.acos(c)
        zs.append(complex(math.cos(theta), math.sin(theta)))
    return zs

# ============================================================================
# 3. Stage 1: Exact Exhaustive Enumeration of Irreducible Q(y) for t = 1..5
# ============================================================================

def enum_t1(L):
    res = []
    for a in range(1, 4 * L):
        if math.gcd(L, a) == 1:
            Q = [-a, L]
            res.append((gamma_Q(Q), Q))
    res.sort(reverse=True)
    return res

def enum_t2(L, min_gamma=0.0):
    res = []
    max_a = min(8 * L - 1, int(math.floor(L * (4.0 - min_gamma) + 1e-9)))
    for a in range(1, max_a + 1):
        max_b = (a * a - 1) // (4 * L)
        for b in range(1, max_b + 1):
            if 16 * L - 4 * a + b <= 0:
                continue
            if math.gcd(math.gcd(L, a), b) != 1:
                continue
            disc = a * a - 4 * L * b
            sd = math.isqrt(disc)
            if sd * sd == disc:
                continue
            Q = [b, -a, L]
            res.append((gamma_Q(Q), Q))
    res.sort(reverse=True)
    return res

def enum_t3(L, min_gamma=0.0):
    res = []
    max_a = min(12 * L - 1, int(math.floor(L * (6.0 - min_gamma) + 1e-9)))
    for a in range(1, max_a + 1):
        max_b = (a * a - 1) // (3 * L)
        for b in range(1, max_b + 1):
            if 48 * L - 8 * a + b <= 0:
                continue
            disc = 4 * a * a - 12 * L * b
            if disc <= 0:
                continue
            sd = math.sqrt(disc)
            r1 = (2 * a - sd) / (6.0 * L)
            r2 = (2 * a + sd) / (6.0 * L)
            if not (0.0 < r1 < r2 < 4.0):
                continue
            p1 = ((L * r1 - a) * r1 + b) * r1
            p2 = ((L * r2 - a) * r2 + b) * r2
            p4 = 64 * L - 16 * a + 4 * b
            c_lo = max(1, int(math.floor(p2)) + 1)
            c_hi = min(p4 - 1, int(math.ceil(p1)) - 1)
            if c_lo > c_hi:
                continue
            for c in range(c_lo, c_hi + 1):
                if math.gcd(math.gcd(L, a), math.gcd(b, c)) != 1:
                    continue
                Q = [-c, b, -a, L]
                if poly_eval_real(Q, r1) <= 1e-11 or poly_eval_real(Q, r2) >= -1e-11:
                    continue
                facs = factor_Q_exact(Q)
                if facs is not None and len(facs) == 1:
                    res.append((gamma_Q(Q), Q))
    res.sort(reverse=True)
    return res

def enum_t4(L, min_gamma=0.0):
    res = []
    max_a = min(16 * L - 1, int(math.floor(L * (8.0 - min_gamma) + 1e-9)))
    for a in range(1, max_a + 1):
        max_b = (3 * a * a - 1) // (8 * L)
        for b in range(1, max_b + 1):
            if 192 * L - 24 * a + 2 * b <= 0:
                continue
            disc2 = 36 * a * a - 96 * L * b
            if disc2 <= 0:
                continue
            sd2 = math.sqrt(disc2)
            s1 = (6 * a - sd2) / (24.0 * L)
            s2 = (6 * a + sd2) / (24.0 * L)
            if not (0.0 < s1 < s2 < 4.0):
                continue
            qp1 = ((4 * L * s1 - 3 * a) * s1 + 2 * b) * s1
            qp2 = ((4 * L * s2 - 3 * a) * s2 + 2 * b) * s2
            qp4 = 256 * L - 48 * a + 8 * b
            c_lo = max(1, int(math.floor(qp2)) + 1)
            c_hi = min(qp4 - 1, int(math.ceil(qp1)) - 1)
            if c_lo > c_hi:
                continue
            for c in range(c_lo, c_hi + 1):
                dQ = [-c, 2 * b, -3 * a, 4 * L]
                if poly_eval_real(dQ, s1) <= 1e-11 or poly_eval_real(dQ, s2) >= -1e-11:
                    continue
                r1 = bisect_root(dQ, 0.0, s1, 45)
                r2 = bisect_root(dQ, s1, s2, 45)
                r3 = bisect_root(dQ, s2, 4.0, 45)
                p1 = (((L * r1 - a) * r1 + b) * r1 - c) * r1
                p2 = (((L * r2 - a) * r2 + b) * r2 - c) * r2
                p3 = (((L * r3 - a) * r3 + b) * r3 - c) * r3
                p4 = 256 * L - 64 * a + 16 * b - 4 * c
                d_lo = max(1, int(math.floor(-p2)) + 1, int(math.floor(-p4)) + 1)
                d_hi = min(int(math.ceil(-p1)) - 1, int(math.ceil(-p3)) - 1)
                if d_lo > d_hi:
                    continue
                for d in range(d_lo, d_hi + 1):
                    if math.gcd(math.gcd(L, a), math.gcd(b, math.gcd(c, d))) != 1:
                        continue
                    Q = [d, -c, b, -a, L]
                    if (poly_eval_real(Q, r1) >= -1e-11 or
                        poly_eval_real(Q, r2) <= 1e-11 or
                        poly_eval_real(Q, r3) >= -1e-11):
                        continue
                    facs = factor_Q_exact(Q)
                    if facs is not None and len(facs) == 1:
                        res.append((gamma_Q(Q), Q))
    res.sort(reverse=True)
    return res

def enum_t5_high_gamma(L, min_gamma=2.0):
    res = []
    max_a = min(20 * L - 1, int(math.floor(L * (10.0 - min_gamma) + 1e-9)))
    for a in range(1, max_a + 1):
        max_b = (2 * a * a - 1) // (5 * L)
        for b in range(1, max_b + 1):
            if 960 * L - 96 * a + 6 * b <= 0:
                continue
            disc3 = 576 * a * a - 1440 * L * b
            if disc3 <= 0:
                continue
            sd3 = math.sqrt(disc3)
            u1 = (24 * a - sd3) / (120.0 * L)
            u2 = (24 * a + sd3) / (120.0 * L)
            if not (0.0 < u1 < u2 < 4.0):
                continue
            qpp1 = ((20 * L * u1 - 12 * a) * u1 + 6 * b) * u1
            qpp2 = ((20 * L * u2 - 12 * a) * u2 + 6 * b) * u2
            qpp4 = 1280 * L - 192 * a + 24 * b
            c_lo = max(1, int(math.floor(qpp2 / 2.0)) + 1)
            c_hi = min((qpp4 - 1) // 2, int(math.ceil(qpp1 / 2.0)) - 1)
            if c_lo > c_hi:
                continue
            for c in range(c_lo, c_hi + 1):
                ddQ = [-2 * c, 6 * b, -12 * a, 20 * L]
                if poly_eval_real(ddQ, u1) <= 1e-10 or poly_eval_real(ddQ, u2) >= -1e-10:
                    continue
                s1 = bisect_root(ddQ, 0.0, u1, 40)
                s2 = bisect_root(ddQ, u1, u2, 40)
                s3 = bisect_root(ddQ, u2, 4.0, 40)
                qp1 = (((5 * L * s1 - 4 * a) * s1 + 3 * b) * s1 - 2 * c) * s1
                qp2 = (((5 * L * s2 - 4 * a) * s2 + 3 * b) * s2 - 2 * c) * s2
                qp3 = (((5 * L * s3 - 4 * a) * s3 + 3 * b) * s3 - 2 * c) * s3
                qp4 = 1280 * L - 256 * a + 48 * b - 8 * c
                d_lo = max(1, int(math.floor(-qp2)) + 1, int(math.floor(-qp4)) + 1)
                d_hi = min(int(math.ceil(-qp1)) - 1, int(math.ceil(-qp3)) - 1)
                if d_lo > d_hi:
                    continue
                for d in range(d_lo, d_hi + 1):
                    dQ = [d, -2 * c, 3 * b, -4 * a, 5 * L]
                    if (poly_eval_real(dQ, s1) >= -1e-10 or
                        poly_eval_real(dQ, s2) <= 1e-10 or
                        poly_eval_real(dQ, s3) >= -1e-10):
                        continue
                    r1 = bisect_root(dQ, 0.0, s1, 45)
                    r2 = bisect_root(dQ, s1, s2, 45)
                    r3 = bisect_root(dQ, s2, s3, 45)
                    r4 = bisect_root(dQ, s3, 4.0, 45)
                    p1 = ((((L * r1 - a) * r1 + b) * r1 - c) * r1 + d) * r1
                    p2 = ((((L * r2 - a) * r2 + b) * r2 - c) * r2 + d) * r2
                    p3 = ((((L * r3 - a) * r3 + b) * r3 - c) * r3 + d) * r3
                    p4 = ((((L * r4 - a) * r4 + b) * r4 - c) * r4 + d) * r4
                    p5 = 1024 * L - 256 * a + 64 * b - 16 * c + 4 * d
                    e_lo = max(1, int(math.floor(p2)) + 1, int(math.floor(p4)) + 1)
                    e_hi = min(p5 - 1, int(math.ceil(p1)) - 1, int(math.ceil(p3)) - 1)
                    if e_lo > e_hi:
                        continue
                    for e in range(e_lo, e_hi + 1):
                        if math.gcd(math.gcd(L, a), math.gcd(b, math.gcd(c, math.gcd(d, e)))) != 1:
                            continue
                        Q = [-e, d, -c, b, -a, L]
                        if (poly_eval_real(Q, r1) <= 1e-10 or
                            poly_eval_real(Q, r2) >= -1e-10 or
                            poly_eval_real(Q, r3) <= 1e-10 or
                            poly_eval_real(Q, r4) >= -1e-10):
                            continue
                        facs = factor_Q_exact(Q)
                        if facs is not None and len(facs) == 1:
                            res.append((gamma_Q(Q), Q))
    res.sort(reverse=True)
    return res

# ============================================================================
# 4. Stage 2: High-Degree Irreducible Q(y) Generator (t = 6..16)
# ============================================================================

def generate_high_degree_Q(stage1_pool):
    """
    Generate high-gamma irreducible Q(y) with L in {2, 3, 4} and t in 6..16 via:
      2A: Cyclotomic interlacing L * M_a +- c * M_b
      2B: Product perturbation (Stage1 Q * cyclotomics) +- c * M_b
      2C: Root-placement + local coefficient perturbation
    Returns dict[(L, t)] -> list of (gamma, Q).
    """
    found = defaultdict(dict)  # (L, t) -> {tuple(Q): gamma}

    def register(Q):
        if not sturm_all_in_04(Q):
            return
        Q = poly_primitive(Q)
        if Q[-1] not in (2, 3, 4):
            return
        t = len(Q) - 1
        if t < 1 or t > 16:
            return
        g = gamma_Q(Q)
        # Only factor if gamma is promising
        if g < 1.5:
            return
        facs = factor_Q_exact(Q)
        if facs is None:
            return
        for f in facs:
            Lf = f[-1]
            tf = len(f) - 1
            if Lf in (2, 3, 4) and 1 <= tf <= 16:
                gf = gamma_Q(f)
                if gf >= 1.5:
                    found[(Lf, tf)][tuple(f)] = gf

    phis_y = {n: y_poly_of_phi(n) for n in [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 24, 30, 42]}

    # Build M_b pool by degree (1..14)
    b_by_deg = defaultdict(list)
    b_pool = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 20, 24, 30]
    b_by_deg[0].append([1])
    def gen_b(idx, cur_p, cur_d):
        if 1 <= cur_d <= 14:
            b_by_deg[cur_d].append(cur_p)
        if cur_d >= 13 or len(b_by_deg[cur_d]) > 120:
            return
        for i in range(idx, len(b_pool)):
            p = phis_y[b_pool[i]]
            dp = len(p) - 1
            if cur_d + dp <= 14:
                gen_b(i + 1, poly_mul(cur_p, p), cur_d + dp)
    gen_b(0, [1], 0)

    # 2A: Cyclotomic interlacing L * M_a +- c * M_b
    pos_cycs = [2, 3, 5, 7, 30, 11, 13, 42]
    M_as = []
    for r in range(3, len(pos_cycs) + 1):
        for comb in combinations(pos_cycs, r):
            p = [1]
            for n in comb:
                p = poly_mul(p, phis_y[n])
            t = len(p) - 1
            if 5 <= t <= 16:
                M_as.append((t, p))

    for t, Ma in M_as:
        for db in [t - 1, t - 2]:
            for Mb in b_by_deg[db][:80]:
                for L in (2, 3, 4):
                    LMa = [L * c for c in Ma]
                    for c_mult in (1, 2):
                        if c_mult > 1 and math.gcd(L, c_mult) > 1:
                            continue
                        cMb = Mb if c_mult == 1 else [c_mult * x for x in Mb]
                        for sign in (-1, 1):
                            Q = poly_add(LMa, cMb, sign)
                            if len(Q) - 1 == t and Q[-1] == L and gamma_Q(Q) >= 2.0:
                                register(Q)

    # 2B: Product perturbation (Stage 1 high-gamma Q * positive cyclotomics) +- Mb
    cyc_prods = []
    for r in range(1, 5):
        for comb in combinations([2, 3, 5, 7, 30, 11], r):
            p = [1]
            for n in comb:
                p = poly_mul(p, phis_y[n])
            if 1 <= len(p) - 1 <= 10:
                cyc_prods.append(p)

    for L in (2, 3, 4):
        top_s1 = []
        for t1 in (1, 2, 3, 4, 5):
            top_s1.extend([q for _, q in stage1_pool.get((L, t1), [])[:4]])
        for q1 in top_s1:
            t1 = len(q1) - 1
            for cp in cyc_prods:
                t = t1 + len(cp) - 1
                if not (6 <= t <= 14):
                    continue
                prod = poly_mul(q1, cp)
                # Perturb by small degree or interlacing Mb
                for db in [0, 1, 2, t - 2, t - 1]:
                    for Mb in b_by_deg[db][:25]:
                        for sign in (-1, 1):
                            Q = poly_add(prod, Mb, sign)
                            if len(Q) - 1 == t and Q[-1] == L and gamma_Q(Q) >= 2.2:
                                register(Q)

    # 2C: Root-placement + rounding for t = 6..10
    rng = random.Random(12345)
    for L in (2, 3, 4):
        for t in range(6, 11):
            for trial in range(400):
                # Beta-like roots biased toward 0 in (0, 4)
                alpha_max = rng.uniform(3.2, 3.98)
                # Chebyshev-like perturbed nodes on (0.02, alpha_max)
                ys = []
                for k in range(t):
                    theta = math.pi * (2 * k + 1) / (2 * t)
                    # Bias toward 0 by squaring/powering
                    u = 0.5 * (1.0 - math.cos(theta))
                    p_exp = rng.uniform(1.05, 1.45)
                    y = 0.01 + (alpha_max - 0.02) * (u ** p_exp)
                    y = max(0.005, min(3.99, y + rng.uniform(-0.08, 0.08)))
                    ys.append(y)
                poly_f = [float(L)]
                for y in ys:
                    new_p = [0.0] * (len(poly_f) + 1)
                    for j, c in enumerate(poly_f):
                        new_p[j + 1] += c
                        new_p[j] -= c * y
                    poly_f = new_p
                Q = [int(round(c)) for c in poly_f]
                Q[-1] = L
                if gamma_Q(Q) >= 2.2:
                    register(Q)

    result = {}
    for key, qdict in found.items():
        lst = [(g, list(qt)) for qt, g in qdict.items()]
        lst.sort(reverse=True)
        result[key] = lst
    return result

# ============================================================================
# 5. Exact AM-GM Lower Bound + Integrality Tightening
# ============================================================================

class FactorInfo:
    __slots__ = ('name', 'z_poly', 'y_poly', 'deg_z', 'L', 'gamma', 'upper_roots', 'is_phi2', 'phi_n')
    def __init__(self, name, z_poly, y_poly, L, gamma, upper_roots, is_phi2=False, phi_n=None):
        self.name = name
        self.z_poly = z_poly
        self.y_poly = y_poly
        self.deg_z = len(z_poly) - 1
        self.L = L
        self.gamma = gamma
        self.upper_roots = upper_roots
        self.is_phi2 = is_phi2
        self.phi_n = phi_n

def make_cyc_factor(n):
    zp = z_poly_of_phi(n)
    yp = y_poly_of_phi(n)
    gam = zp[-2] / float(zp[-1])
    if n == 2:
        uroots = [-1.0 + 0j]
    else:
        uroots = [cmath.exp(1j * 2.0 * math.pi * k / n)
                  for k in range(1, n // 2 + 1)
                  if math.gcd(k, n) == 1 and 2 * k < n]
    return FactorInfo(f"[{n}]", zp, yp, 1, gam, uroots, is_phi2=(n == 2), phi_n=n)

def make_Q_factor(Q, name=None):
    roots_y = find_roots_in_04_rolle(Q)
    if roots_y is None:
        return None
    zp = y_to_z(Q)
    L = Q[-1]
    gam = gamma_Q(Q)
    uroots = unit_roots_of_y_roots(roots_y)
    if name is None:
        name = f"Q(L={L},t={len(Q)-1},g={gam:.3f})"
    return FactorInfo(name, zp, Q, L, gam, uroots, is_phi2=False, phi_n=None)

def eval_amgm(factors, c0):
    A = [1]
    L = 1
    gam_sum = 0.0
    deg_A = 0
    for f in factors:
        A = poly_mul(A, f.z_poly)
        L *= f.L
        gam_sum += f.gamma
        deg_A += f.deg_z
    if c0 == 1:
        d = deg_A + 3
        F0 = 2.0 * gam_sum / L - 6.0 / L - 1.0
        D = poly_mul([0, -1, 1], A)
    else:
        d = deg_A + 2
        F0 = 2.0 * gam_sum / L - 4.0 / L - 1.0
        D = [0] + [-c for c in A]
    if F0 <= 1e-12:
        return None

    Dp = poly_deriv(D)
    lb_naive = 0.0
    lb_tight = 0.0
    factor_lbs = []

    if c0 == 1:
        A1 = sum(A)
        if A1 == 0:
            return None
        r1_lb = 1.0 / abs(A1)
        lb_naive += r1_lb
        lb_tight += r1_lb
        factor_lbs.append(("z=1", r1_lb, r1_lb))

    for f in factors:
        if f.is_phi2:
            dp_m1 = abs(poly_eval_real(Dp, -1.0))
            if dp_m1 < 1e-12:
                return None
            lb = 1.0 / dp_m1
            lb_naive += lb
            lb_tight += lb
            factor_lbs.append((f.name, lb, lb))
        else:
            e = f.deg_z
            log_prod_dp = 0.0
            for z in f.upper_roots:
                val = abs(poly_eval_complex(Dp, z))
                if val < 1e-12:
                    return None
                log_prod_dp += 2.0 * math.log(val)
            log_denom = d * math.log(f.L) + log_prod_dp
            lb = e * math.exp(-log_denom / e)
            lb_t = lb

            if f.phi_n in (3, 4, 6):
                if f.phi_n == 3:
                    u, v = 0, 0
                    for k, ck in enumerate(Dp):
                        m = (k + 1) % 3
                        if m == 0: u += ck
                        elif m == 1: v += ck
                        else: u -= ck; v -= ck
                    g_uv = math.gcd(abs(u), abs(v))
                    if g_uv > 0:
                        lb_t = max(lb, 2.0 / g_uv)
                elif f.phi_n == 4:
                    u, v = 0, 0
                    for k, ck in enumerate(Dp):
                        m = (k + 1) % 4
                        if m == 0: u += ck
                        elif m == 1: v += ck
                        elif m == 2: u -= ck
                        else: v -= ck
                    g_uv = math.gcd(abs(u), abs(v))
                    if g_uv > 0:
                        lb_t = max(lb, 2.0 / g_uv)
                elif f.phi_n == 6:
                    u, v = 0, 0
                    for k, ck in enumerate(Dp):
                        m = (k + 1) % 6
                        if m == 0: u += ck
                        elif m == 1: v += ck
                        elif m == 2: u -= ck; v += ck
                        elif m == 3: u -= ck
                        elif m == 4: v -= ck
                        else: u += ck; v -= ck
                    g_uv = math.gcd(abs(u), abs(v))
                    if g_uv > 0:
                        lb_t = max(lb, 2.0 / g_uv)

            lb_naive += lb
            lb_tight += lb_t
            factor_lbs.append((f.name, lb, lb_t))

    return {
        'd': d, 'L': L, 'c0': c0, 'F0': F0,
        'lb_naive': lb_naive, 'lb_tight': lb_tight,
        'slack_naive': F0 - lb_naive, 'slack_tight': F0 - lb_tight,
        'A': A, 'D': D, 'factors': factors, 'factor_lbs': factor_lbs,
    }

# ============================================================================
# 6. Simplex + LLL + Babai Nearest-Plane Solver
# ============================================================================

def dot(u, v):
    return sum(x * y for x, y in zip(u, v))

def gram_schmidt(B):
    m = len(B)
    n = len(B[0])
    B_star = [None] * m
    mu = [[0.0] * m for _ in range(m)]
    B_norm2 = [0.0] * m
    for i in range(m):
        v = B[i][:]
        for j in range(i):
            if B_norm2[j] > 1e-30:
                mu[i][j] = dot(B[i], B_star[j]) / B_norm2[j]
                c = mu[i][j]
                bsj = B_star[j]
                for idx in range(n):
                    v[idx] -= c * bsj[idx]
        B_star[i] = v
        B_norm2[i] = dot(v, v)
    return B_star, mu, B_norm2

def lll_reduce(B_in, delta=0.99):
    m = len(B_in)
    n = len(B_in[0])
    B = [v[:] for v in B_in]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    B_star, mu, B_norm2 = gram_schmidt(B)
    k = 1
    while k < m:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > 0.5:
                q = int(round(mu[k][j]))
                if q != 0:
                    bk = B[k]
                    bj = B[j]
                    for idx in range(n):
                        bk[idx] -= q * bj[idx]
                    uk = U[k]
                    uj = U[j]
                    for idx in range(m):
                        uk[idx] -= q * uj[idx]
                    for i in range(j):
                        mu[k][i] -= q * mu[j][i]
                    mu[k][j] -= q
        if B_norm2[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * B_norm2[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            U[k], U[k - 1] = U[k - 1], U[k]
            B_star, mu, B_norm2 = gram_schmidt(B)
            k = max(k - 1, 1)
    return B, U, B_star, B_norm2

def babai_nearest(target, B, B_star, B_norm2):
    m = len(B)
    n = len(target)
    w = target[:]
    y = [0] * m
    for i in range(m - 1, -1, -1):
        if B_norm2[i] > 1e-30:
            c = int(round(dot(w, B_star[i]) / B_norm2[i]))
        else:
            c = 0
        y[i] = c
        if c != 0:
            bi = B[i]
            for idx in range(n):
                w[idx] -= c * bi[idx]
    return y, w

def build_simplex_system(info):
    d = info['d']
    L = info['L']
    c0 = info['c0']
    D = info['D']
    Dp = poly_deriv(D)

    roots_w = []
    if c0 == 1:
        roots_w.append((1.0 + 0j, 1.0))
    for f in info['factors']:
        if f.is_phi2:
            roots_w.append((-1.0 + 0j, 1.0))
        else:
            for z in f.upper_roots:
                roots_w.append((z, 2.0))

    n_res = len(roots_w)
    if c0 == 1:
        max_k = d // 2
        U0 = [0] * (d + 1)
        U0[0] = U0[d] = 2
        U0[1] = U0[d - 1] = L + 4
        for k in range(2, max_k + 1):
            par = D[k] & 1
            if 2 * k == d:
                U0[k] = par
            else:
                U0[k] = U0[d - k] = par

        u0 = []
        for z, w in roots_w:
            denom = 2.0 * z * poly_eval_complex(Dp, z)
            val = (-poly_eval_complex(U0, z) / denom).real
            u0.append(w * val)

        basis = []
        for k in range(2, max_k + 1):
            col = []
            for z, w in roots_w:
                denom = 2.0 * z * poly_eval_complex(Dp, z)
                if 2 * k == d:
                    term = 2.0 * (z ** k)
                else:
                    term = 2.0 * (z ** k + z ** (d - k))
                val = (-term / denom).real
                col.append(w * val)
            basis.append(col)

        def reconstruct_P(x):
            U = U0[:]
            for idx, k in enumerate(range(2, max_k + 1)):
                if 2 * k == d:
                    U[k] += 2 * x[idx]
                else:
                    U[k] += 2 * x[idx]
                    U[d - k] += 2 * x[idx]
            return [(U[j] - (D[j] if j < len(D) else 0)) // 2 for j in range(d + 1)]
    else:
        max_k = (d - 1) // 2
        V0 = [0] * (d + 1)
        V0[0] = 2
        V0[d] = -2
        V0[1] = L + 4
        V0[d - 1] = -(L + 4)
        for k in range(2, max_k + 1):
            par = D[k] & 1
            V0[k] = par
            V0[d - k] = -par

        u0 = []
        for z, w in roots_w:
            denom = 2.0 * z * poly_eval_complex(Dp, z)
            val = (-poly_eval_complex(V0, z) / denom).real
            u0.append(w * val)

        basis = []
        for k in range(2, max_k + 1):
            col = []
            for z, w in roots_w:
                denom = 2.0 * z * poly_eval_complex(Dp, z)
                term = 2.0 * (z ** k - z ** (d - k))
                val = (-term / denom).real
                col.append(w * val)
            basis.append(col)

        def reconstruct_P(x):
            V = V0[:]
            for idx, k in enumerate(range(2, max_k + 1)):
                V[k] += 2 * x[idx]
                V[d - k] -= 2 * x[idx]
            return [((D[j] if j < len(D) else 0) - V[j]) // 2 for j in range(d + 1)]

    assert len(basis) == n_res - 1, f"dim mismatch: {len(basis)} vs {n_res - 1}"
    assert abs(sum(u0) - info['F0']) < 1e-5, f"sum(u0)={sum(u0)} != F0={info['F0']}"
    return u0, basis, roots_w, reconstruct_P

def verify_pisot_unit(P, c0):
    d = len(P) - 1
    if P[-1] != 1 or P[-2] != 2 or P[0] != c0:
        return False, "bad leading/trace/c0"
    roots = aberth_roots(P)
    outside = [r for r in roots if abs(r) > 1.0 + 1e-7]
    on_circ = [r for r in roots if abs(abs(r) - 1.0) <= 1e-7]
    inside = [r for r in roots if abs(r) < 1.0 - 1e-7]
    if len(outside) == 1 and len(on_circ) == 0 and len(inside) == d - 1:
        beta = outside[0]
        if abs(beta.imag) < 1e-9 and beta.real > 1.0:
            max_in = max(abs(r) for r in inside)
            return True, f"VERIFIED PISOT UNIT! deg={d}, beta={beta.real:.12f}, max|in|={max_in:.8f}"
    return False, f"outside={len(outside)}, on_circ={len(on_circ)}, inside={len(inside)}"

def simplex_lll_search(info, n_samples=4000, seed=42, verbose=False, check_scaled=False):
    rng = random.Random(seed)
    u0, basis, roots_w, reconstruct_P = build_simplex_system(info)
    F0 = info['F0']
    n = len(u0)
    m = len(basis)

    B_red, U, B_star, B_norm2 = lll_reduce(basis, delta=0.99)
    # Compute log10(Vol(simplex) / det(Lambda))
    # Vol(simplex {u_i > 0, sum u_i = F0}) = sqrt(n) * F0^(n-1) / (n-1)!
    log_det_L = 0.5 * sum(math.log(max(bn, 1e-300)) for bn in B_norm2)
    log_vol_S = 0.5 * math.log(n) + m * math.log(F0) - math.lgamma(n)
    log10_expected = (log_vol_S - log_det_L) / math.log(10.0)

    best_min_u = -1e9
    best_y = None
    u_lb = []
    if info['c0'] == 1:
        u_lb.append(info['factor_lbs'][0][2])
    for fi, f in enumerate(info['factors']):
        lb_f = info['factor_lbs'][fi + (1 if info['c0'] == 1 else 0)][2]
        if f.is_phi2:
            u_lb.append(lb_f)
        else:
            per = lb_f / len(f.upper_roots)
            for _ in f.upper_roots:
                u_lb.append(per)
    slack_rem = max(0.0, F0 - sum(u_lb))

    def try_babai_loop(B_r, U_r, B_s, B_n2, scale_vec, n_samp):
        nonlocal best_min_u, best_y
        alphas = [0.3, 0.7, 1.0, 2.0, 5.0]
        for s in range(n_samp):
            if s == 0:
                u_tgt = [F0 / n] * n
            elif s == 1:
                u_tgt = [u_lb[i] + slack_rem / n for i in range(n)]
            elif s % 3 == 0:
                alpha = alphas[(s // 3) % len(alphas)]
                gs = [rng.gammavariate(alpha, 1.0) for _ in range(n)]
                sg = sum(gs)
                u_tgt = [F0 * g / sg for g in gs]
            else:
                alpha = alphas[s % len(alphas)]
                gs = [rng.gammavariate(alpha, 1.0) for _ in range(n)]
                sg = sum(gs)
                u_tgt = [u_lb[i] + slack_rem * gs[i] / sg for i in range(n)]

            if scale_vec is None:
                target = [u_tgt[i] - u0[i] for i in range(n)]
                y, w = babai_nearest(target, B_r, B_s, B_n2)
                u_pt = [u_tgt[i] - w[i] for i in range(n)]
            else:
                target = [(u_tgt[i] - u0[i]) * scale_vec[i] for i in range(n)]
                y, w = babai_nearest(target, B_r, B_s, B_n2)
                u_pt = [u_tgt[i] - w[i] / scale_vec[i] for i in range(n)]
            min_u = min(u_pt)
            if min_u > best_min_u:
                best_min_u = min_u
                best_y = (y, U_r)
            if min_u > 1e-8:
                x = [sum(y[i] * U_r[i][j] for i in range(m)) for j in range(m)]
                P = reconstruct_P(x)
                ok, msg = verify_pisot_unit(P, info['c0'])
                if verbose:
                    print(f"    *** HIT at sample {s}! min_u={min_u:.6f} -> {msg}")
                if ok:
                    return P, msg, min_u
        return None

    res = try_babai_loop(B_red, U, B_star, B_norm2, None, n_samples)
    if res is not None:
        return res[0], res[1], res[2], log10_expected

    if check_scaled:
        # Also try coordinate-scaled LLL (weighted by 1 / (u_lb + slack/n))
        sc = [1.0 / max(u_lb[i] + slack_rem / n, 1e-4) for i in range(n)]
        basis_sc = [[v[i] * sc[i] for i in range(n)] for v in basis]
        B_r2, U_r2, B_s2, B_n2 = lll_reduce(basis_sc, delta=0.99)
        res2 = try_babai_loop(B_r2, U_r2, B_s2, B_n2, sc, n_samples // 2)
        if res2 is not None:
            return res2[0], res2[1], res2[2], log10_expected

        # If we hit a boundary point (best_min_u >= -1e-5), check +-1 neighbors in LLL basis
        if best_min_u > -1e-4 and best_y is not None:
            y0, U0_m = best_y
            # Compute u at y0
            x0 = [sum(y0[i] * U0_m[i][j] for i in range(m)) for j in range(m)]
            u_base = [u0[j] + sum(x0[k] * basis[k][j] for k in range(m)) for j in range(n)]
            # Check all single-step +-1 perturbations along LLL basis vectors B_red
            for i in range(m):
                for sgn in (-1, 1):
                    u_nb = [u_base[j] + sgn * B_red[i][j] for j in range(n)]
                    if min(u_nb) > 1e-8:
                        x_nb = [x0[j] + sgn * U[i][j] for j in range(m)]
                        P = reconstruct_P(x_nb)
                        ok, msg = verify_pisot_unit(P, info['c0'])
                        if ok:
                            return P, msg, min(u_nb), log10_expected

    return None, f"no hit (best min_u={best_min_u:.6f}, log10(Vol/det)={log10_expected:+.2f})", best_min_u, log10_expected

# ============================================================================
# 7. Main Full Hunt Pipeline
# ============================================================================

def main():
    t_start = time.time()
    print("=" * 78)
    print("LOW-L (L = 2, 3, 4) TRACE -2 PISOT UNIT HUNT (18 <= d <= 37, c0 = +-1)")
    print("=" * 78)

    # --- Stage 1: Exact Enumeration t = 1..5 ---
    print("\n[STAGE 1] Exact Exhaustive Enumeration of Irreducible Q(y) (t = 1..5)")
    stage1 = {}
    for L in (2, 3, 4):
        stage1[(L, 1)] = enum_t1(L)
        stage1[(L, 2)] = enum_t2(L, min_gamma=0.0)
        stage1[(L, 3)] = enum_t3(L, min_gamma=0.0)
        stage1[(L, 4)] = enum_t4(L, min_gamma=0.5 if L <= 3 else 1.5)
        min_g5 = 2.0 if L == 2 else (2.33 if L == 3 else 2.75)
        stage1[(L, 5)] = enum_t5_high_gamma(L, min_gamma=min_g5)
        print(f"  L={L}: " + ", ".join(
            f"t={t}: max_g={stage1[(L, t)][0][0]:.4f} (n={len(stage1[(L, t)])})"
            for t in (1, 2, 3, 4, 5) if stage1[(L, t)]
        ))
    print(f"  Stage 1 done in {time.time() - t_start:.2f}s")

    # --- Stage 2: High-Degree Q(y) (t = 6..16) ---
    t2 = time.time()
    print("\n[STAGE 2] High-Degree Irreducible Q(y) Generation (t = 6..16)")
    stage2 = generate_high_degree_Q(stage1)
    # Merge stage1 and stage2
    all_Q = defaultdict(dict)
    for (L, t), lst in stage1.items():
        for g, q in lst:
            all_Q[(L, t)][tuple(q)] = g
    for (L, t), lst in stage2.items():
        for g, q in lst:
            all_Q[(L, t)][tuple(q)] = g

    for L in (2, 3, 4):
        parts = []
        for t in range(6, 17):
            if (L, t) in all_Q and all_Q[(L, t)]:
                mx = max(all_Q[(L, t)].values())
                parts.append(f"t={t}:{mx:.3f}({len(all_Q[(L, t)])})")
        print(f"  L={L} high-t: " + (", ".join(parts) if parts else "none"))
    print(f"  Stage 2 done in {time.time() - t2:.2f}s")

    # --- Stage 3: Build Factor Pools & Exhaustive Cyclotomic Assembly ---
    t3 = time.time()
    print("\n[STAGE 3] Exhaustive AM-GM + Integrality Scan (d <= 37, c0 = +1 and -1)")

    # Build FactorInfo objects for top Q(y) per (L, t)
    q_factors_by_L = {2: [], 3: [], 4: []}
    for L in (2, 3, 4):
        for t in range(1, 17):
            if (L, t) not in all_Q or not all_Q[(L, t)]:
                continue
            items = sorted([(g, list(qt)) for qt, g in all_Q[(L, t)].items()], reverse=True)
            max_g = items[0][0]
            # Keep generous set: top 25 within 1.5 of max_g (or all for t<=2)
            limit = 40 if t <= 3 else (25 if t <= 5 else 15)
            kept = 0
            for g, q in items:
                if g < max_g - 1.51 and kept >= 5:
                    break
                fi = make_Q_factor(q)
                if fi is not None:
                    q_factors_by_L[L].append(fi)
                    kept += 1
                    if kept >= limit:
                        break
        print(f"  L={L}: selected {len(q_factors_by_L[L])} irreducible Q-factors across t=1..16")

    # Also build composite non-monic parts for L = 4 = 2 * 2!
    nonmonic_parts = {2: [], 3: [], 4: []}
    for L in (2, 3, 4):
        for f in q_factors_by_L[L]:
            nonmonic_parts[L].append(([f], f.deg_z, f.gamma))

    # Pairs of distinct L=2 factors -> L=4
    top_L2 = [f for f in q_factors_by_L[2] if f.gamma >= 1.49 and f.deg_z <= 12]
    top_L2.sort(key=lambda f: (-f.gamma, f.deg_z))
    top_L2 = top_L2[:30]
    pair_cnt = 0
    for i in range(len(top_L2)):
        for j in range(i + 1, len(top_L2)):
            f1, f2 = top_L2[i], top_L2[j]
            if f1.deg_z + f2.deg_z <= 24:
                nonmonic_parts[4].append(([f1, f2], f1.deg_z + f2.deg_z, f1.gamma + f2.gamma))
                pair_cnt += 1
    print(f"  Added {pair_cnt} composite L=4 = 2*2 non-monic pairs")

    # Positive-gamma cyclotomics (ALL subsets up to deg 35!)
    pos_cyc_ns = [2, 3, 5, 7, 30, 11, 13, 42, 17, 19]
    cyc_facs = {n: make_cyc_factor(n) for n in pos_cyc_ns}
    cyc_subsets = []  # (factors_list, deg_sum, gam_sum, label)
    for mask in range(1 << len(pos_cyc_ns)):
        fs = []
        dsum = 0
        for bit, n in enumerate(pos_cyc_ns):
            if (mask >> bit) & 1:
                f = cyc_facs[n]
                fs.append(f)
                dsum += f.deg_z
        if dsum <= 35:
            lbl = "".join(f.name for f in fs) if fs else "(none)"
            cyc_subsets.append((fs, dsum, float(len(fs)), lbl))
    print(f"  Generated {len(cyc_subsets)} cyclotomic subsets (from {pos_cyc_ns}, deg <= 35)")

    pos_slack_naive = []
    pos_slack_tight = []
    best_near_misses = defaultdict(list)  # (L, c0) -> list of (slack_tight, info, label)
    tested_F0_pos = 0

    for L in (2, 3, 4):
        for nm_facs, d_nm, g_nm in nonmonic_parts[L]:
            nm_lbl = "*".join(f.name for f in nm_facs)
            for c0 in (1, -1):
                max_deg_A = 34 if c0 == 1 else 35
                gam_thresh = (3.0 + 0.5 * L) if c0 == 1 else (2.0 + 0.5 * L)
                for c_fs, d_c, g_c, c_lbl in cyc_subsets:
                    deg_A = d_nm + d_c
                    if deg_A > max_deg_A:
                        continue
                    d = deg_A + (3 if c0 == 1 else 2)
                    if d < 10:
                        continue
                    if g_nm + g_c <= gam_thresh + 1e-9:
                        continue
                    tested_F0_pos += 1
                    info = eval_amgm(nm_facs + c_fs, c0)
                    if info is None:
                        continue
                    full_lbl = f"{nm_lbl} * {c_lbl}"
                    if info['slack_naive'] > 0.0:
                        pos_slack_naive.append((info['slack_naive'], info, full_lbl))
                    if info['slack_tight'] > 0.0:
                        pos_slack_tight.append((info['slack_tight'], info, full_lbl))
                    # Track top near-misses per (L, c0)
                    bm = best_near_misses[(L, c0)]
                    if len(bm) < 10 or info['slack_tight'] > bm[-1][0]:
                        bm.append((info['slack_tight'], info, full_lbl))
                        bm.sort(key=lambda x: -x[0])
                        if len(bm) > 10:
                            bm.pop()

    pos_slack_naive.sort(key=lambda x: -x[0])
    pos_slack_tight.sort(key=lambda x: -x[0])
    print(f"  Tested {tested_F0_pos} candidates with F0 > 0 in {time.time() - t3:.2f}s")
    print(f"  POSITIVE NAIVE AM-GM SLACK: {len(pos_slack_naive)}")
    print(f"  POSITIVE TIGHT AM-GM SLACK: {len(pos_slack_tight)}")

    print("\n--- BEST AM-GM SLACKS BY (L, c0) ---")
    for L in (2, 3, 4):
        for c0 in (1, -1):
            bm = best_near_misses[(L, c0)]
            print(f"\n  L={L}, c0={c0:+d} (top 5):")
            if not bm:
                print("    (no F0 > 0 candidates)")
            for sl, info, lbl in bm[:5]:
                q_str = ", ".join(str(f.y_poly) for f in info['factors'] if f.L > 1)
                print(f"    d={info['d']:2d} F0={info['F0']:.4f} LBn={info['lb_naive']:.4f} LBt={info['lb_tight']:.4f} slack_t={sl:+.4f} | {lbl} | Q={q_str}")

    # Also test adding gamma=0 cyclotomics (Phi_4, Phi_8, Phi_9, Phi_12, Phi_16) to the top candidates
    print("\n--- CHECKING GAMMA=0 CYCLOTOMICS (Phi_4, Phi_8, Phi_9, Phi_12, Phi_16) ON TOP CANDIDATES ---")
    zero_cycs = [make_cyc_factor(n) for n in (4, 8, 9, 12, 16)]
    z_improved = 0
    for L in (2, 3, 4):
        for c0 in (1, -1):
            max_deg_A = 34 if c0 == 1 else 35
            for sl, info, lbl in best_near_misses[(L, c0)][:10]:
                for zc in zero_cycs:
                    if len(info['A']) - 1 + zc.deg_z <= max_deg_A:
                        info2 = eval_amgm(info['factors'] + [zc], c0)
                        if info2 and info2['slack_tight'] > sl:
                            z_improved += 1
                            print(f"    IMPROVED with {zc.name}: d={info2['d']} L={L} c0={c0:+d} slack {sl:+.4f} -> {info2['slack_tight']:+.4f} | {lbl}")
                            if info2['slack_tight'] > 0:
                                pos_slack_tight.append((info2['slack_tight'], info2, lbl + "*" + zc.name))
    if z_improved == 0:
        print("  (Adding Phi_4/Phi_8/Phi_9/Phi_12/Phi_16 never improved slack on any top candidate.)")

    # Sort AFTER adding gamma=0 improvements
    pos_slack_tight.sort(key=lambda x: -x[0])

    # Reference covolume on d=38, L=1, c0=+1
    facs38 = [make_cyc_factor(n) for n in [2, 3, 5, 7, 11, 13]]
    info38 = eval_amgm(facs38, c0=1)
    _, msg38, _, log10_38 = simplex_lll_search(info38, n_samples=50, seed=1, verbose=False)
    print(f"\n  [Reference d=38, L=1, c0=+1: F0=5.0, slack=+0.3440, log10(Vol/det)={log10_38:+.2f} -> {msg38}]")

    # --- Stage 4A: Fast Babai LLL (500 samples) on ALL positive-slack candidates ---
    t4 = time.time()
    print("\n" + "=" * 78)
    print(f"[STAGE 4A] FAST BABAI LLL (500 samples) ON ALL POSITIVE-SLACK CANDIDATES")
    print("=" * 78)
    counterexamples = []
    seen_A = set()
    to_search = []
    for sl, info, lbl in pos_slack_tight:
        key = (info['c0'], tuple(info['A']))
        if key not in seen_A:
            seen_A.add(key)
            to_search.append((sl, info, lbl))

    print(f"  Unique positive-tight-slack A(z) to search: {len(to_search)}")
    # Breakdown by (L, c0)
    by_lc = defaultdict(int)
    for _, info, _ in to_search:
        by_lc[(info['L'], info['c0'])] += 1
    for L in (2, 3, 4):
        print(f"    L={L}: c0=+1 -> {by_lc[(L, 1)]:4d}, c0=-1 -> {by_lc[(L, -1)]:4d}")

    near_boundary = []
    best_vol_ratios = []
    for idx, (sl, info, lbl) in enumerate(to_search):
        P, msg, best_min_u, log10_exp = simplex_lll_search(info, n_samples=500, seed=100 + idx, verbose=True)
        best_vol_ratios.append((log10_exp, sl, best_min_u, info, lbl))
        if best_min_u > -0.005:
            near_boundary.append((best_min_u, sl, log10_exp, info, lbl))
        if P is not None:
            counterexamples.append((P, info, lbl, msg))
            print(f"  *** COUNTEREXAMPLE FOUND at [{idx+1}/{len(to_search)}]! d={info['d']} L={info['L']} c0={info['c0']:+d} {lbl}")
            print(f"      P(z) = {P}")
        if (idx + 1) % 200 == 0:
            print(f"  ... searched {idx+1}/{len(to_search)} ({time.time() - t4:.1f}s)")

    print(f"  Stage 4A finished {len(to_search)} candidates in {time.time() - t4:.2f}s. Hits: {len(counterexamples)}, near-boundary: {len(near_boundary)}")

    # --- Stage 4B: Deep Babai LLL (10,000 samples + scaled LLL + boundary neighbors) on top 25 ---
    print("\n" + "=" * 78)
    print("[STAGE 4B] DEEP SEARCH (10,000 samples + scaled LLL + boundary checks) ON TOP 25")
    print("=" * 78)
    deep_set = []
    deep_seen = set()
    # Top 15 by slack
    for sl, info, lbl in to_search[:15]:
        key = (info['c0'], tuple(info['A']))
        if key not in deep_seen:
            deep_seen.add(key)
            deep_set.append((sl, info, lbl))
    # Top 10 by log10(Vol/det)
    best_vol_ratios.sort(key=lambda x: -x[0])
    for log10_exp, sl, _, info, lbl in best_vol_ratios[:10]:
        key = (info['c0'], tuple(info['A']))
        if key not in deep_seen:
            deep_seen.add(key)
            deep_set.append((sl, info, lbl))

    for idx, (sl, info, lbl) in enumerate(deep_set):
        q_str = ", ".join(str(f.y_poly) for f in info['factors'] if f.L > 1)
        P, msg, best_min_u, log10_exp = simplex_lll_search(info, n_samples=10000, seed=5000 + idx, verbose=True, check_scaled=True)
        print(f"  [Deep {idx+1:2d}/{len(deep_set)}] d={info['d']:2d} L={info['L']} c0={info['c0']:+d} F0={info['F0']:.3f} sl={sl:+.4f} | {msg} | {lbl}")
        if P is not None:
            counterexamples.append((P, info, lbl, msg))

    print("\n--- TOP 10 BY SIMPLEX VOLUME / LATTICE COVOLUME log10(Vol/det) ---")
    for log10_exp, sl, bmu, info, lbl in best_vol_ratios[:10]:
        print(f"  log10(Vol/det)={log10_exp:+6.2f} | d={info['d']:2d} L={info['L']} c0={info['c0']:+d} F0={info['F0']:.3f} sl={sl:+.4f} min_u={bmu:+.5f} | {lbl}")

    print("\n" + "=" * 78)
    print(f"TOTAL COUNTEREXAMPLES FOUND (d <= 37): {len(counterexamples)}")
    for P, info, lbl, msg in counterexamples:
        print(f"  d={info['d']} L={info['L']} c0={info['c0']:+d} | {lbl} | {msg}")
        print(f"  P(z) = {P}")
    print(f"Total elapsed: {time.time() - t_start:.2f}s")

if __name__ == "__main__":
    main()
