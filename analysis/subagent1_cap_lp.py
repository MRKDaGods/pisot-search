"""
Subagent 1: Certified Upper Caps on L for Trace -2 Pisot Units (deg d <= 37).
Self-contained pure Python 3.15 (no numpy/scipy).

Proves:
  - c0 = +1 (d <= 37, deg(A) <= 34): L <= 14 (L >= 15 proved impossible; L=14 survives only at d=37)
  - c0 = -1 (d <= 37, deg(A) <= 35): L <= 15 (L >= 16 proved impossible; L=15 survives only at d=36)

Methods combined:
  1. 39-polynomial Smyth/Flammang-style auxiliary functions phi(y) = y - sum c_i ln|h_i(y)| >= lam
     on y in (0, 4), including cyclotomic, totally positive (root > 4), and non-monic (lc = 2, 3)
     irreducible integer polynomials, optimized via Two-Phase Dual Simplex + Remez cutting planes.
  2. Rigorous certification of lambda via strict convexity (phi''(y) > 0 on every open interval
     between consecutive real roots) + independent 20,000-point grid cross-check.
  3. Exact coupling of auxiliary-function resultants R_m = |Res(Q_R, h_m)| with cyclotomic AM-GM
     residue bounds AND exact Z[omega] / Z[i] algebraic-integer integrality at Phi_3, Phi_4, Phi_6.
  4. Exact mod-2 parity theorem for c0 = -1, delta_odd = 0 (even d):
       S(-1) = 2 P(-1) => 2 | Q(0) => 2 | Res(Q_R, h_i) for every h_i with even constant term
       (y, 4-y, Phi_4, Phi_8, Phi_16, TP polys with 2 | h_i(0)), with exhaustive case-split on
       whether Phi_4, Phi_8, or Phi_16 divides Q_rem.
  5. Hadamard global AM-GM lower bound F0 >= L^{-(1 + d/(d-2))} and exact integrality a_1 in Z.
"""
import cmath
import math
import time
from fractions import Fraction

# ==============================================================================
# 1. Polynomial & Number-Theoretic Utilities
# ==============================================================================

def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return res

def poly_eval(p, x):
    s = 0.0
    for c in reversed(p):
        s = s * x + c
    return s

def poly_eval_complex(p, z):
    s = 0j
    for c in reversed(p):
        s = s * z + c
    return s

def poly_deriv(p):
    return [i * p[i] for i in range(1, len(p))]

def poly_deriv_complex(p, z):
    s = 0j
    for i in range(len(p) - 1, 0, -1):
        s = s * z + i * p[i]
    return s

def mobius(n):
    if n == 1:
        return 1
    factors = 0
    d = 2
    temp = n
    while d * d <= temp:
        if temp % d == 0:
            factors += 1
            temp //= d
            if temp % d == 0:
                return 0
        d += 1
    if temp > 1:
        factors += 1
    return -1 if (factors % 2 == 1) else 1

def euler_phi(n):
    res = n
    d = 2
    temp = n
    while d * d <= temp:
        if temp % d == 0:
            while temp % d == 0:
                temp //= d
            res -= res // d
        d += 1
    if temp > 1:
        res -= res // temp
    return res

def y_poly_of_phi(n):
    """Monic y-polynomial of Phi_n(z), where y = z + 1/z + 2, for n >= 3."""
    rs = [2.0 + 2.0 * math.cos(2.0 * math.pi * k / n)
          for k in range(1, n // 2 + 1) if math.gcd(k, n) == 1 and 2 * k < n]
    p = [1.0]
    for r in rs:
        p = poly_mul(p, [-r, 1.0])
    return [int(round(c)) for c in p]

CYC_Z_CACHE = {}
def get_cyc_z(n):
    if n not in CYC_Z_CACHE:
        if n == 1:
            CYC_Z_CACHE[n] = [-1, 1]
        elif n == 2:
            CYC_Z_CACHE[n] = [1, 1]
        else:
            h = y_poly_of_phi(n)
            t = len(h) - 1
            base = [1, 2, 1]
            res = [0] * (2 * t + 1)
            pw = [1]
            for k in range(t + 1):
                c = h[k]
                if c != 0:
                    for i, v in enumerate(pw):
                        res[t - k + i] += c * v
                pw = poly_mul(pw, base)
            CYC_Z_CACHE[n] = res
    return CYC_Z_CACHE[n]

def real_roots_of_poly(p):
    """Find all real roots of squarefree polynomial p via recursive derivative roots."""
    deg = len(p) - 1
    if deg == 0:
        return []
    if deg == 1:
        return [-p[0] / float(p[1])]
    dp = poly_deriv(p)
    crit = real_roots_of_poly(dp)
    lc = abs(p[-1])
    R = 1.0 + max(abs(c) for c in p[:-1]) / float(lc)
    pts = [-R - 1.0] + [c for c in crit if -R - 1.0 < c < R + 1.0] + [R + 1.0]
    roots = []
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        fa = poly_eval(p, a)
        fb = poly_eval(p, b)
        if abs(fa) < 1e-13:
            if not roots or abs(a - roots[-1]) > 1e-9:
                roots.append(a)
        elif fa * fb < 0:
            l, r = a, b
            fl = fa
            for _ in range(80):
                m = 0.5 * (l + r)
                fm = poly_eval(p, m)
                if fl * fm <= 0:
                    r = m
                else:
                    l = m
                    fl = fm
            roots.append(0.5 * (l + r))
    if abs(poly_eval(p, pts[-1])) < 1e-13:
        if not roots or abs(pts[-1] - roots[-1]) > 1e-9:
            roots.append(pts[-1])
    return roots

def is_totally_real(p):
    rs = real_roots_of_poly(p)
    return len(rs) == len(p) - 1, rs

def poly_res_abs(p, q):
    """Exact |Res(p, q)| for integer polynomials p, q via exact rational Euclidean reduction."""
    def res_frac(a, b):
        while len(a) > 1 and a[-1] == 0:
            a = a[:-1]
        while len(b) > 1 and b[-1] == 0:
            b = b[:-1]
        da, db = len(a) - 1, len(b) - 1
        if da == 0:
            return a[0] ** db
        if db == 0:
            return b[0] ** da
        if da < db:
            sgn = -1 if (da * db) % 2 == 1 else 1
            return sgn * res_frac(b, a)
        r = list(a)
        while len(r) - 1 >= db and (len(r) > 1 or r[0] != 0):
            coef = r[-1] / b[-1]
            sh = len(r) - 1 - db
            for i in range(len(b)):
                r[sh + i] -= coef * b[i]
            while len(r) > 1 and r[-1] == 0:
                r.pop()
        if len(r) == 1 and r[0] == 0:
            return Fraction(0)
        dr = len(r) - 1
        sgn = -1 if (da * db) % 2 == 1 else 1
        return sgn * (b[-1] ** (da - dr)) * res_frac(b, r)

    val = res_frac([Fraction(c) for c in p], [Fraction(c) for c in q])
    return abs(int(val))

# ==============================================================================
# 2. Auxiliary Polynomial Pool & Pure-Python Two-Phase Dual Simplex
# ==============================================================================

class AuxPoly:
    def __init__(self, name, coeffs, is_cyc=False, cyc_n=None):
        self.name = name
        self.coeffs = coeffs
        self.deg = len(coeffs) - 1
        self.lc = coeffs[-1]
        self.is_cyc = is_cyc
        self.cyc_n = cyc_n
        ok, rs = is_totally_real(coeffs)
        assert ok, f"Poly {name} is not totally real!"
        self.roots = sorted(rs)
        self.all_in_04 = all(-1e-9 <= r <= 4.0 + 1e-9 for r in self.roots)
        self.root_sum = -coeffs[-2] / float(coeffs[-1]) if self.deg >= 1 else 0.0
        self.gamma = 2.0 * self.deg - self.root_sum

def build_super_pool():
    polys = []
    seen = set()

    def add_poly(name, coeffs, is_cyc=False, cyc_n=None):
        if coeffs[-1] < 0:
            coeffs = [-c for c in coeffs]
        key = tuple(coeffs)
        if key in seen:
            return
        ok, _ = is_totally_real(coeffs)
        if not ok:
            return
        seen.add(key)
        polys.append(AuxPoly(name, coeffs, is_cyc=is_cyc, cyc_n=cyc_n))

    # Boundary factors
    add_poly("y", [0, 1], is_cyc=True, cyc_n=2)
    add_poly("4-y", [-4, 1], is_cyc=False, cyc_n=1)

    # Cyclotomic y-polynomials
    for n in [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 24, 30, 42]:
        add_poly(f"Phi_{n}", y_poly_of_phi(n), is_cyc=True, cyc_n=n)

    # Totally positive monic polynomials (with root > 4 -> can NEVER divide Q(y))
    tp_list = [
        ("TP2_5_2", [2, -5, 1]),
        ("TP2_6_2", [2, -6, 1]),
        ("TP3_6_5_1", [-1, 5, -6, 1]),
        ("TP3_6_8_2", [-2, 8, -6, 1]),
        ("TP3_7_11_1", [-1, 11, -7, 1]),
        ("TP3_7_12_1", [-1, 12, -7, 1]),
        ("TP4_0", [1, -7, 13, -7, 1]),
        ("TP4_6", [1, -8, 16, -8, 1]),
        ("TP4_11", [2, -10, 17, -8, 1]),
        ("TP4_12", [2, -9, 15, -7, 1]),
    ]
    for nm, coeffs in tp_list:
        add_poly(nm, coeffs)

    # Non-monic irreducible polynomials (deg 1, 2, 3)
    nm_list = [
        ("NM1_2y-1", [-1, 2]),
        ("NM2_2_4_1", [1, -4, 2]),
        ("NM2_2_5_1", [1, -5, 2]),
        ("NM2_3_7_3", [3, -7, 3]),
        ("NM2_3_7_1", [1, -7, 3]),
        ("NM3_2_8_8_1", [-1, 8, -8, 2]),
        ("NM3_3_9_6_1", [-1, 6, -9, 3]),
    ]
    for nm, coeffs in nm_list:
        add_poly(nm, coeffs)

    return polys

def solve_lp_dual(y_pts, A_rows, weights):
    """
    Solve Primal LP:
      max  lam - sum_i weights[i] * c_i
      s.t. lam + sum_i A_rows[m][i] * c_i <= y_pts[m],  c_i >= 0
    via Two-Phase Simplex on the Dual LP (K+1 rows, M+K+1 cols).
    """
    M = len(y_pts)
    K = len(weights)
    R = K + 1
    N_real = M + K
    N_tot = M + K + 1
    a0_col = M + K

    T = [[0.0] * (N_tot + 1) for _ in range(R + 1)]
    for m in range(M):
        T[0][m] = 1.0
    T[0][a0_col] = 1.0
    T[0][N_tot] = 1.0
    for i in range(K):
        row = T[i + 1]
        for m in range(M):
            row[m] = -A_rows[m][i]
        row[M + i] = 1.0
        row[N_tot] = weights[i]

    basis = [a0_col] + [M + i for i in range(K)]

    def pivot(pr, pc):
        piv = T[pr][pc]
        inv_p = 1.0 / piv
        prow = T[pr]
        for j in range(N_tot + 1):
            prow[j] *= inv_p
        for r in range(R + 1):
            if r == pr:
                continue
            factor = T[r][pc]
            if factor != 0.0:
                rrow = T[r]
                for j in range(N_tot + 1):
                    rrow[j] -= factor * prow[j]
        basis[pr] = pc

    def run_simplex(max_col, max_iters=5000):
        for _ in range(max_iters):
            obj_row = T[R]
            pc = -1
            best_rc = -1e-11
            for j in range(max_col):
                v = obj_row[j]
                if v < best_rc:
                    best_rc = v
                    pc = j
            if pc < 0:
                return True
            pr = -1
            best_ratio = 1e300
            for r in range(R):
                a_rc = T[r][pc]
                if a_rc > 1e-11:
                    ratio = T[r][N_tot] / a_rc
                    if ratio < best_ratio - 1e-12 or (
                        abs(ratio - best_ratio) <= 1e-12 and (pr < 0 or basis[r] > basis[pr])
                    ):
                        best_ratio = ratio
                        pr = r
            if pr < 0:
                return False
            pivot(pr, pc)
        return False

    # Phase I
    for j in range(N_tot + 1):
        T[R][j] = -T[0][j]
    T[R][a0_col] = 0.0
    if not run_simplex(N_tot) or abs(T[R][N_tot]) > 1e-7:
        raise RuntimeError(f"Phase I failed: obj={T[R][N_tot]}")
    for r in range(R):
        if basis[r] == a0_col:
            for j in range(N_real):
                if abs(T[r][j]) > 1e-10:
                    pivot(r, j)
                    break

    # Phase II
    costs = list(y_pts) + [0.0] * (K + 1)
    T[R] = [0.0] * (N_tot + 1)
    for j in range(N_real):
        T[R][j] = costs[j]
    for r in range(R):
        cb = costs[basis[r]]
        if cb != 0.0:
            rrow = T[r]
            for j in range(N_tot + 1):
                T[R][j] -= cb * rrow[j]
    if not run_simplex(N_real):
        raise RuntimeError("Phase II failed")

    c_vec = [max(0.0, T[R][M + i]) for i in range(K)]
    lam = -T[R][a0_col]
    obj = -T[R][N_tot]
    return obj, lam, c_vec

# ==============================================================================
# 3. Rigorous Strict-Convexity Certification & Remez Optimization
# ==============================================================================

def eval_phi(y, polys, c_vec):
    val = y
    for p, c in zip(polys, c_vec):
        if c > 0.0:
            v = abs(poly_eval(p.coeffs, y))
            if v <= 0.0:
                return 1e300
            val -= c * math.log(v)
    return val

def eval_phi_deriv(y, polys, c_vec):
    d1 = 1.0
    for p, c in zip(polys, c_vec):
        if c > 0.0:
            for r in p.roots:
                d1 -= c / (y - r)
    return d1

def exact_min_phi(polys, c_vec):
    """
    Rigorous global minimum of phi(y) on (0, 4).
    Because every h_i(y) has ONLY real roots, phi''(y) = sum c_i / (y - r_{ij})^2 > 0
    strictly everywhere on every open interval (r_k, r_{k+1}) between consecutive roots.
    Hence phi'(y) is strictly increasing on each subinterval and has at most one root.
    """
    sing = [0.0, 4.0]
    for p, c in zip(polys, c_vec):
        if c > 1e-13:
            for r in p.roots:
                if 1e-12 < r < 4.0 - 1e-12:
                    sing.append(r)
    sing.sort()
    uniq = [sing[0]]
    for x in sing[1:]:
        if x - uniq[-1] > 1e-11:
            uniq.append(x)

    has_zero_sing = any(c > 1e-13 and any(abs(r) < 1e-11 for r in p.roots) for p, c in zip(polys, c_vec))
    has_four_sing = any(c > 1e-13 and any(abs(r - 4.0) < 1e-11 for r in p.roots) for p, c in zip(polys, c_vec))

    best_val = 1e300
    best_y = 2.0
    local_mins = []

    for k in range(len(uniq) - 1):
        a, b = uniq[k], uniq[k + 1]
        eps = min(1e-12, 1e-6 * (b - a))
        lo, hi = a + eps, b - eps
        if lo >= hi:
            continue
        d_lo = eval_phi_deriv(lo, polys, c_vec)
        d_hi = eval_phi_deriv(hi, polys, c_vec)
        if d_lo >= 0.0:
            y_star = a if (k == 0 and not has_zero_sing) else lo
        elif d_hi <= 0.0:
            y_star = b if (k == len(uniq) - 2 and not has_four_sing) else hi
        else:
            l, r = lo, hi
            for _ in range(75):
                m = 0.5 * (l + r)
                if eval_phi_deriv(m, polys, c_vec) < 0.0:
                    l = m
                else:
                    r = m
            y_star = 0.5 * (l + r)
        v_star = eval_phi(y_star, polys, c_vec)
        local_mins.append((v_star, y_star))
        if v_star < best_val:
            best_val = v_star
            best_y = y_star

    return best_val, best_y, local_mins

def verify_grid(polys, c_vec, lam_cert, n_grid=20000):
    """Independent fine-grid cross-check on (0, 4)."""
    min_g = 1e300
    for k in range(1, n_grid):
        y = 4.0 * k / float(n_grid)
        v = eval_phi(y, polys, c_vec)
        if v < min_g:
            min_g = v
    assert min_g >= lam_cert, f"Grid check failed: {min_g} < {lam_cert}"
    return min_g

def optimize_aux_weighted(polys, weights, max_remez=12):
    all_roots = sorted(set([0.0, 4.0] + [r for p in polys for r in p.roots if 0.0 < r < 4.0]))
    uniq = [all_roots[0]]
    for x in all_roots[1:]:
        if x - uniq[-1] > 1e-9:
            uniq.append(x)

    y_pts = []
    for k in range(len(uniq) - 1):
        a, b = uniq[k], uniq[k + 1]
        y_pts.append(0.5 * (a + b))
        if b - a > 0.05:
            y_pts.append(a + 0.2 * (b - a))
            y_pts.append(a + 0.8 * (b - a))
    y_pts.extend([1e-4, 5e-4, 2e-3, 1e-2, 3.99, 3.999])

    def safe_pt(y):
        if y <= 1e-9 or y >= 4.0 - 1e-9:
            return False
        for p in polys:
            if abs(poly_eval(p.coeffs, y)) < 1e-11:
                return False
        return True

    y_pts = sorted(set(y for y in y_pts if safe_pt(y)))

    def make_row(y):
        return [math.log(abs(poly_eval(p.coeffs, y))) for p in polys]

    A_rows = [make_row(y) for y in y_pts]
    best_cert = None
    for _ in range(max_remez):
        obj, lam_lp, c_vec = solve_lp_dual(y_pts, A_rows, weights)
        lam_true, _, local_mins = exact_min_phi(polys, c_vec)
        cost_val = sum(c * w for c, w in zip(c_vec, weights))
        cert_obj = lam_true - cost_val
        if best_cert is None or cert_obj > best_cert[0]:
            best_cert = (cert_obj, lam_true, c_vec[:])
        if lam_lp - lam_true < 1e-8:
            break
        added = 0
        local_mins.sort()
        for v, y in local_mins:
            if v < lam_lp - 1e-9 and safe_pt(y):
                if all(abs(y - yp) > 1e-10 for yp in y_pts):
                    y_pts.append(y)
                    A_rows.append(make_row(y))
                    added += 1
                    if added >= 35:
                        break
        if added == 0:
            break

    return best_cert

# ==============================================================================
# 4. Cyclotomic AM-GM + Z[omega]/Z[i] Integrality Bounds
# ==============================================================================

def z_omega_gcd(val_complex):
    b = int(round(val_complex.imag * 2.0 / math.sqrt(3.0)))
    a = int(round(val_complex.real + 0.5 * b))
    recon = complex(a - 0.5 * b, b * math.sqrt(3.0) / 2.0)
    assert abs(recon - val_complex) < 1e-6
    return math.gcd(abs(a), abs(b))

def z_i_gcd(val_complex):
    a = int(round(val_complex.real))
    b = int(round(val_complex.imag))
    assert abs(complex(a, b) - val_complex) < 1e-6
    return math.gcd(abs(a), abs(b))

KAPPA_CACHE = {}
def compute_kappas(S_tuple, delta_odd, c0):
    key = (S_tuple, delta_odd, c0)
    if key in KAPPA_CACHE:
        return KAPPA_CACHE[key]
    factors = []
    if delta_odd:
        factors.append((2, get_cyc_z(2)))
    for n in S_tuple:
        factors.append((n, get_cyc_z(n)))

    M_S = [1]
    for _, p in factors:
        M_S = poly_mul(M_S, p)

    kappas = {}
    if c0 == 1:
        m1 = abs(sum(M_S))
        kappas[1] = (1.0 / m1, 1)
    if delta_odd:
        m_other = 1
        for n, p in factors:
            if n != 2:
                val = sum(c * ((-1) ** i) for i, c in enumerate(p))
                m_other *= abs(val)
        mult = 2 if c0 == 1 else 1
        kappas[2] = (1.0 / (mult * m_other), 1)

    for n in S_tuple:
        e = euler_phi(n)
        d_n = e // 2
        pn = get_cyc_z(n)
        prod_abs = 1.0
        for k in range(1, n):
            if math.gcd(k, n) == 1:
                zeta = cmath.exp(2j * math.pi * k / n)
                val = poly_deriv_complex(pn, zeta)
                if c0 == 1:
                    val *= (zeta - 1.0)
                for m, pm in factors:
                    if m != n:
                        val *= poly_eval_complex(pm, zeta)
                prod_abs *= abs(val)
        kappa_best = e / (prod_abs ** (1.0 / e))

        if n in (3, 6):
            zeta = cmath.exp(2j * math.pi / float(n))
            val = (zeta ** 2) * poly_deriv_complex(pn, zeta)
            val *= (zeta - 1.0) if c0 == 1 else -1.0
            for m, pm in factors:
                if m != n:
                    val *= poly_eval_complex(pm, zeta)
            kappa_best = max(kappa_best, 2.0 / z_omega_gcd(val))
        elif n == 4:
            zi = 1j
            val = (zi ** 2) * poly_deriv_complex(pn, zi)
            val *= (zi - 1.0) if c0 == 1 else -1.0
            for m, pm in factors:
                if m != 4:
                    val *= poly_eval_complex(pm, zi)
            kappa_best = max(kappa_best, 2.0 / z_i_gcd(val))

        kappas[n] = (kappa_best, d_n)

    KAPPA_CACHE[key] = kappas
    return kappas

def min_coupled_term(kappa, d_m, c_m, L):
    if c_m <= 1e-15:
        return 0.0
    r_root = (kappa * L) / (2.0 * c_m * d_m)
    if r_root <= 1.0:
        return kappa
    R_star = r_root ** d_m
    if R_star > 1e15:
        return kappa / r_root + (2.0 * c_m / L) * (d_m * math.log(r_root))
    r_lo = max(1, int(math.floor(R_star)))
    r_hi = r_lo + 1
    v_lo = kappa / (r_lo ** (1.0 / d_m)) + (2.0 * c_m / L) * math.log(r_lo)
    v_hi = kappa / (r_hi ** (1.0 / d_m)) + (2.0 * c_m / L) * math.log(r_hi)
    return min(v_lo, v_hi)

# ==============================================================================
# 5. Full Certified Cap Proof
# ==============================================================================

def main():
    t0 = time.time()
    polys = build_super_pool()
    cyc_idx = {p.cyc_n: i for i, p in enumerate(polys) if p.cyc_n is not None}
    can_div_Q = [i for i, p in enumerate(polys) if p.all_in_04 and p.cyc_n not in (1, 2)]
    even_const_idx = [i for i, p in enumerate(polys) if p.coeffs[0] % 2 == 0]
    even_can_div_Q = [i for i in can_div_Q if polys[i].coeffs[0] % 2 == 0]
    even_cyc_ns = [polys[i].cyc_n for i in even_can_div_Q]  # [4, 8, 16]

    res_cache = {}
    def get_res_idx(i1, i2):
        key = (min(i1, i2), max(i1, i2))
        if key not in res_cache:
            res_cache[key] = poly_res_abs(polys[i1].coeffs, polys[i2].coeffs)
        return res_cache[key]

    # Build certified standard frontier + mod-2 boosted frontier
    alphas = [0.03, 0.06, 0.09, 0.12, 0.14, 0.155, 0.17, 0.20, 0.24, 0.30, 0.40, 0.55]
    std_frontier = []
    for a in alphas:
        weights = [a * p.deg for p in polys]
        _, lam, c_vec = optimize_aux_weighted(polys, weights)
        lam_cert = lam - 1e-9
        C_val = sum(c * p.deg for c, p in zip(c_vec, polys))
        std_frontier.append((f"std_{a:.3f}", lam_cert, C_val, c_vec))

    mod2_frontier = []
    for L_ref, t_ref in [(8, 17), (12, 17), (15, 17), (16, 17), (12, 14), (15, 13)]:
        weights = [
            max(1e-6, (p.deg * math.log(L_ref) - (math.log(2.0) if i in even_const_idx else 0.0)) / t_ref)
            for i, p in enumerate(polys)
        ]
        _, lam, c_vec = optimize_aux_weighted(polys, weights)
        lam_cert = lam - 1e-9
        C_val = sum(c * p.deg for c, p in zip(c_vec, polys))
        mod2_frontier.append((f"m2_L{L_ref}_t{t_ref}", lam_cert, C_val, c_vec))

    # Independent 20,000-point grid verification of EVERY frontier function!
    for tag, lam_cert, C_val, c_vec in std_frontier + mod2_frontier:
        verify_grid(polys, c_vec, lam_cert, n_grid=20000)
    print(f"Certified & grid-verified {len(std_frontier)} std + {len(mod2_frontier)} mod2 functions in {time.time()-t0:.1f}s")

    # Branching pool B
    B_pool = [3, 5, 7, 30, 11, 13, 42]
    B_set = set(B_pool)
    subsets_S = []
    def gen_S(idx, cur, deg_z):
        subsets_S.append((tuple(cur), deg_z))
        for i in range(idx, len(B_pool)):
            n = B_pool[i]
            dn_z = euler_phi(n)
            if deg_z + dn_z <= 35:
                gen_S(i + 1, cur + [n], deg_z + dn_z)
    gen_S(0, [], 0)

    def eval_case(c0, L, d_max, S_tuple, delta_odd, extra_forced_n, use_mod2_boost):
        max_m = d_max - 3 if c0 == 1 else d_max - 2
        s0 = 6 if c0 == 1 else 4
        full_S = tuple(sorted(list(S_tuple) + ([extra_forced_n] if extra_forced_n is not None else [])))
        deg_z = sum(euler_phi(n) for n in full_S)
        if deg_z + delta_odd > max_m:
            return -1e9, None
        t_R_max = (max_m - deg_z - delta_odd) // 2
        if t_R_max < 1:
            return -1e9, None

        kappas = compute_kappas(full_S, delta_odd, c0)
        gamma_S = delta_odd + sum(-mobius(n) for n in full_S)
        full_S_set = set(full_S)
        cand_list = (std_frontier + mod2_frontier) if use_mod2_boost else std_frontier

        worst_slack_tR = -1e300
        worst_meta = None

        for t_R in range(1, t_R_max + 1):
            d_val = 2 * t_R + deg_z + delta_odd + (3 if c0 == 1 else 2)
            M_val = d_val - 2
            hadamard_lb = L ** (-(1.0 + d_val / float(M_val)))

            best_slack = 1e300
            best_tag = None

            for tag, lam, C_val, c_vec in cand_list:
                extra_pen = 0.0
                for k_idx in can_div_Q:
                    pk = polys[k_idx]
                    if pk.cyc_n is not None and (pk.cyc_n in B_set or pk.cyc_n in full_S_set):
                        continue
                    if use_mod2_boost and k_idx in even_can_div_Q:
                        continue
                    if c_vec[k_idx] <= 1e-15:
                        continue
                    if L % pk.lc != 0:
                        continue
                    e_k = pk.gamma - (2.0 - lam) * pk.deg - C_val * math.log(pk.lc)
                    for m in kappas:
                        m_idx = cyc_idx[m]
                        c_m = c_vec[m_idx]
                        if c_m > 1e-15:
                            r_km = get_res_idx(k_idx, m_idx)
                            if r_km > 1:
                                e_k += c_m * math.log(r_km)
                    if e_k > 0.0:
                        extra_pen += e_k

                mod2_bonus = 0.0
                if use_mod2_boost:
                    for e_idx in even_const_idx:
                        if polys[e_idx].cyc_n not in kappas:
                            mod2_bonus += c_vec[e_idx] * math.log(2.0)

                gamma_ub = gamma_S + (2.0 - lam) * t_R + C_val * math.log(L) + extra_pen - mod2_bonus

                lb_coupled = 0.0
                for m, (kap, dm) in kappas.items():
                    c_m = c_vec[cyc_idx[m]]
                    lb_coupled += min_coupled_term(kap, dm, c_m, L)

                if hadamard_lb >= lb_coupled:
                    a1_ub = int(math.floor(L * gamma_ub + 1e-9))
                    f0_from_a1 = (2.0 * a1_ub - s0 * L - L * L) / float(L * L)
                    slack = f0_from_a1 - hadamard_lb
                else:
                    f0_ub = (2.0 * gamma_ub - s0) / float(L) - 1.0
                    slack = f0_ub - lb_coupled

                if slack < best_slack:
                    best_slack = slack
                    best_tag = tag

            if best_slack > worst_slack_tR:
                worst_slack_tR = best_slack
                worst_meta = (full_S, delta_odd, t_R, d_val, best_tag)

        return worst_slack_tR, worst_meta

    def check_L(c0, L, d_max):
        worst_slack = -1e300
        worst_info = None
        for S_tuple, _ in subsets_S:
            for delta_odd in (0, 1):
                if c0 == -1 and delta_odd == 0:
                    sl1, info1 = eval_case(c0, L, d_max, S_tuple, 0, None, use_mod2_boost=True)
                    if sl1 > worst_slack:
                        worst_slack, worst_info = sl1, info1
                    for en in even_cyc_ns:
                        sl2, info2 = eval_case(c0, L, d_max, S_tuple, 0, en, use_mod2_boost=False)
                        if sl2 > worst_slack:
                            worst_slack, worst_info = sl2, info2
                else:
                    sl, info = eval_case(c0, L, d_max, S_tuple, delta_odd, None, use_mod2_boost=False)
                    if sl > worst_slack:
                        worst_slack, worst_info = sl, info
        return worst_slack, worst_info

    # 1. Full L report for d <= 37
    for c0 in [1, -1]:
        print(f"\n{'='*86}")
        print(f"CERTIFIED CAP REPORT: c0 = {c0:+d}, d <= 37")
        print(f"{'='*86}")
        max_L_surv = 1
        for L in range(18, 1, -1):
            sl, info = check_L(c0, L, 37)
            status = "PROVED IMPOSSIBLE" if sl <= 0.0 else "SURVIVES"
            if sl > 0.0 and L > max_L_surv:
                max_L_surv = L
            S_w, d_w, tR_w, dv_w, tag_w = info
            print(f"  L={L:2d}: {status:18s} | slack={sl:+.5f} | worst d={dv_w:2d}, S={list(S_w)}, odd={d_w}, t_R={tR_w:2d}, fn={tag_w}")
        print(f"--> NEW PROVEN CAP FOR c0 = {c0:+d} (d <= 37): L <= {max_L_surv}")

    # 2. Degree-dependent cap table
    print(f"\n{'='*60}")
    print("DEGREE-DEPENDENT PROVEN UPPER CAPS ON L")
    print(f"{'='*60}")
    print(f"{'d_max':>6s} | {'cap L (c0=+1)':>14s} | {'cap L (c0=-1)':>14s}")
    print("-" * 42)
    for d_max in [22, 25, 28, 30, 32, 34, 35, 36, 37]:
        caps = []
        for c0 in [1, -1]:
            cap = 1
            for L in range(2, 18):
                sl, _ = check_L(c0, L, d_max)
                if sl > 0.0:
                    cap = L
            caps.append(cap)
        print(f"{d_max:6d} | {caps[0]:14d} | {caps[1]:14d}")

    # 3. Print key certified auxiliary functions
    print(f"\n{'='*86}")
    print("KEY CERTIFIED AUXILIARY FUNCTIONS (strict-convexity + 20k grid verified)")
    print(f"{'='*86}")
    for tag, lam_cert, C_val, c_vec in std_frontier + mod2_frontier:
        if tag in ("std_0.140", "std_0.155", "m2_L15_t17", "m2_L16_t17"):
            print(f"\n[{tag}] certified lambda = {lam_cert:.7f}, C = {C_val:.6f}")
            active = sorted([(c, p.name, p.deg, p.lc, p.coeffs) for c, p in zip(c_vec, polys) if c > 1e-5], reverse=True)
            for c, nm, deg, lc, coeffs in active:
                print(f"   c = {c:.6f}  {nm:14s} (deg={deg}, lc={lc})  {coeffs}")

if __name__ == "__main__":
    main()
