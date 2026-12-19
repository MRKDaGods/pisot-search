import math, time
from fractions import Fraction

# Pure Python replica of enum_q.c to measure EXACT node reduction from in-tree pruning!
# Compare baseline enum_q vs +in_tree_LB (Hermite V + Q0_max(k) + Q4_max(k) + w=4-y future product)
# on MUSE's actual recorded tasks (e.g. B t=6 d=1 L=5, A t=6 d=1 L=4, B t=7 d=1 L=5)!

BINOM = [[math.comb(i, j) for j in range(25)] for i in range(25)]
POW4 = [4.0**i for i in range(25)]

def eval_poly(g, deg, x):
    v = 0.0
    for i in range(deg + 1):
        v = v * x + g[i]
    return v

def run_enum_q_bench(case, t, delta, L, use_intree=False):
    d = 2*t + delta + (3 if case == 'A' else 2)
    ceil = Fraction(4*t + 2*delta - (6 if case == 'A' else 4) - L, 2)
    m = t * (t - 1) // 2
    herm_const = sum(j * math.log(j) for j in range(1, t + 1)) - m * math.log(t * (t - 1))
    E_tot = 2 * t
    a_exp = 2 if delta else 1
    b_exp = 1 + (1 if case == 'A' else 0)
    c_exp = (2*t - 2) + delta + (1 if case == 'A' else 0)
    logL = math.log(L)

    nodes = [0] * (t + 1)
    sols = 0
    E_ = [0] * (t + 1)
    E_[0] = L

    # Precompute current E1's F0 and level-2 V
    cur_F0 = [0.0]
    cur_log_disc_max = [0.0]

    def rec(k, g, roots):
        nonlocal sols
        nodes[k] += 1
        if k >= 2 and k < t:
            Ek = E_[k] / (L * BINOM[t][k])
            Ek1 = E_[k - 1] / (L * BINOM[t][k - 1])
            if Ek1 > 0:
                rho = Ek / Ek1
                Q0_max = L * Ek * (rho ** (t - k))
                if Q0_max < 1.0 - 1e-12:
                    return
                if use_intree:
                    # Compute e_k(w) and e_{k-1}(w) for w = 4 - y!
                    # e_j(w) = sum_{i=0}^j C(t-i, j-i) 4^{j-i} (-1)^i e_i(y)
                    ew_k = 0.0
                    ew_k1 = 0.0
                    for i in range(k + 1):
                        ei = E_[i] / L
                        sgn = -1.0 if (i % 2) else 1.0
                        ew_k += BINOM[t - i][k - i] * POW4[k - i] * sgn * ei
                        if i <= k - 1:
                            ew_k1 += BINOM[t - i][k - 1 - i] * POW4[k - 1 - i] * sgn * ei
                    if ew_k <= 1e-12 or ew_k1 <= 1e-12:
                        return
                    Ewk = ew_k / BINOM[t][k]
                    Ewk1 = ew_k1 / BINOM[t][k - 1]
                    if Ewk >= Ewk1 * (ew_k1 / (BINOM[t][k - 1] if k > 2 else t)) * 1e9:
                        pass
                    rhow = Ewk / Ewk1
                    Q4_max = L * Ewk * (rhow ** (t - k))
                    if Q4_max < 1.0 - 1e-12:
                        return
                    # In-tree whole_lb lower bound!
                    logP_max = 2.0 * cur_log_disc_max[0] + a_exp * math.log(Q0_max) + b_exp * math.log(Q4_max) - c_exp * logL
                    extra_min = 0.0
                    if delta:
                        extra_min += (1.0 / Q0_max) if case == 'B' else (1.0 / (2.0 * Q0_max))
                    if case == 'A':
                        extra_min += (1.0 / Q4_max) if not delta else (1.0 / (2.0 * Q4_max))
                    lb_min = E_tot * math.exp((-d * logL - logP_max) / E_tot) + extra_min
                    if lb_min > cur_F0[0] * (1.0 + 1e-9):
                        return
        if k == t:
            if roots[t - 1] >= 4.0 - 1e-10:
                return
            sols += 1
            return
        n = k + 1
        h = [0.0] * (n + 1)
        for i in range(k + 1):
            h[i] = (t - k) * g[i] / (k - i + 1)
        low = -1e100; high = 1e100
        if n % 2 == 0: low = max(low, 0.0)
        else: high = min(high, 0.0)
        for i in range(1, k + 1):
            v = eval_poly(h, n, roots[i - 1])
            if (n - i) % 2 == 0: low = max(low, -v)
            else: high = min(high, -v)
        if n >= 2 and E_[n - 1] > 0:
            En1 = E_[n - 1] / (L * BINOM[t][n - 1])
            En2 = 1.0 if n == 2 else E_[n - 2] / (L * BINOM[t][n - 2])
            emax = min(BINOM[t][n] * En1 * En1 / En2, BINOM[t][n] * (En1 ** (n / (n - 1))))
            if n % 2 == 0: high = min(high, emax)
            else: low = max(low, -emax)
        Emin = 1
        if n % 2 == 0:
            Emax = math.ceil(high * L - 1e-7) - 1
            Emin = max(Emin, math.floor(low * L + 1e-7) + 1)
        else:
            Emax = math.ceil(-low * L - 1e-7) - 1
            Emin = max(Emin, math.floor(-high * L + 1e-7) + 1)
        for E in range(Emin, Emax + 1):
            E_[n] = E
            if use_intree and n == 2:
                e1 = E_[1] / L; e2 = E / L
                V = ((t - 1) / t) * e1 * e1 - 2.0 * e2
                if V <= 0: continue
                cur_log_disc_max[0] = (2*t - 2) * logL + m * math.log(V) + herm_const
            c = (E / L) if (n % 2 == 0) else (-E / L)
            gnew = h[:]
            gnew[n] = c
            rr = [0.0] * n
            ok = True
            for i in range(n):
                lo = 0.0 if i == 0 else roots[i - 1]
                hi = roots[i] if i < k else 4.0
                flo = eval_poly(gnew, n, lo)
                fhi = eval_poly(gnew, n, hi)
                if flo == 0.0 or fhi == 0.0 or (flo > 0.0) == (fhi > 0.0):
                    ok = False; break
                x = 0.5 * (lo + hi)
                for _ in range(40):
                    if hi - lo <= 1e-12: break
                    fm = 0.0; fp = 0.0
                    for ii in range(n + 1):
                        fp = fp * x + fm; fm = fm * x + gnew[ii]
                    if (fm > 0.0) == (flo > 0.0): lo = x; flo = fm
                    else: hi = x
                    xn = (x - fm / fp) if fp != 0.0 else 0.5 * (lo + hi)
                    if xn <= lo or xn >= hi: xn = 0.5 * (lo + hi)
                    x = xn
                rr[i] = 0.5 * (lo + hi)
            if ok:
                if rr[n - 1] >= 4.0 - 1e-10: ok = False
                for i in range(1, n):
                    if rr[i] - rr[i - 1] < 1e-8: ok = False; break
            if ok:
                rec(n, gnew, rr)

    e1max = int(ceil * L) - 1 if (ceil * L).denominator == 1 else int(ceil * L)
    t0 = time.time()
    for E1 in range(1, e1max + 1):
        S = E1 / L
        if S >= 4.0 * t: break
        E_[1] = E1
        a1 = 2*t*L - E1 + (L if delta else 0)
        cur_F0[0] = 2*a1/(L*L) - (6 if case == 'A' else 4)/L - 1.0
        g = [float(t), -S]
        roots = [S / t]
        if roots[0] >= 4.0: continue
        rec(1, g, roots)
    dt = time.time() - t0
    return sum(nodes), sols, nodes[1:], dt

for case, t, delta, L in [
    ('B', 5, 1, 5),
    ('B', 6, 1, 5),
    ('A', 6, 1, 4),
    ('B', 6, 1, 6),
    ('B', 6, 1, 7),
]:
    n0, s0, lv0, t0 = run_enum_q_bench(case, t, delta, L, use_intree=False)
    n1, s1, lv1, t1 = run_enum_q_bench(case, t, delta, L, use_intree=True)
    print(f'({case}, t={t}, d={delta}, L={L}):')
    print(f'  BASE   : nodes={n0:8d}  Q={s0:5d}  time={t0:.2f}s  by_lvl={lv0}')
    print(f'  INTREE : nodes={n1:8d}  Q={s1:5d}  time={t1:.2f}s  by_lvl={lv1}  ==> SPEEDUP = {n0/max(1,n1):.2f}x (Q cut {s0}->{s1})!!')
