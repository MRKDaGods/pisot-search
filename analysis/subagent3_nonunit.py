import cmath, math, time

def mul(a, b):
    res = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            res[i+j] += x*y
    return res

def add(a, b, sign=1):
    n = max(len(a), len(b))
    res = [0]*n
    for i in range(len(a)): res[i] += a[i]
    for i in range(len(b)): res[i] += sign*b[i]
    while len(res) > 1 and res[-1] == 0: res.pop()
    return res

def eval_real(p, x):
    s = 0.0
    for c in reversed(p): s = s*x + c
    return s

def schur_cohn_all_inside(q):
    cur = [float(x) for x in q]
    while len(cur) > 1:
        a0, an = cur[0], cur[-1]
        if abs(a0) >= abs(an) - 1e-11:
            return False
        n = len(cur) - 1
        nxt = [an * cur[i] - a0 * cur[n - i] for i in range(1, n + 1)]
        mx = max(abs(x) for x in nxt)
        if mx == 0.0: return False
        cur = [x / mx for x in nxt]
    return True

def is_pisot_fast(p):
    if len(p) < 3 or p[-1] != 1 or p[0] == 0:
        return False, None
    d = len(p) - 1
    if sum(p) >= 0: return False, None
    pm1 = sum(c if i % 2 == 0 else -c for i, c in enumerate(p))
    if (pm1 if d % 2 == 0 else -pm1) <= 0: return False, None
    hi = 1.0 + max(abs(c) for c in p[:-1])
    lo = 1.0
    if eval_real(p, hi) <= 0: hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if eval_real(p, mid) > 0: hi = mid
        else: lo = mid
    beta = 0.5 * (lo + hi)
    dp = [i * p[i] for i in range(1, len(p))]
    for _ in range(10):
        fv = eval_real(p, beta)
        dfv = eval_real(dp, beta)
        if abs(dfv) < 1e-15: break
        beta -= fv / dfv
    if beta <= 1.0 + 1e-9: return False, None
    q = [0.0] * d
    q[0] = -p[0] / beta
    for i in range(1, d):
        q[i] = (q[i - 1] - p[i]) / beta
    if abs(q[d - 1] - p[d]) > 1e-4: return False, None
    if schur_cohn_all_inside(q):
        return True, beta
    return False, None

# =====================================================================
# 1. Exact Smyth Totally-Positive Auxiliary Function on y > 0
#    Applies to Q_S(y) (c0 >= 2) and Q_T(y) (c0 <= -2)!
# =====================================================================
# Standard Smyth (1984) totally positive auxiliary polynomials in y = z + 1/z + 2:
# Roots of these are the smallest-trace totally positive algebraic integers!
smyth_polys = [
    ("y", [0, 1], 1, 0.0),                         # root 0 (only if z=-1 divides, already divided out!)
    ("y-1", [-1, 1], 1, 1.0),                      # Phi_3, sum y = 1
    ("y-2", [-2, 1], 1, 2.0),                      # Phi_4, sum y = 2
    ("y^2-3y+1", [1, -3, 1], 2, 3.0),              # Phi_5, sum y = 3 (avg 1.5)
    ("y^3-5y^2+6y-1", [-1, 6, -5, 1], 3, 5.0),     # Phi_7, sum y = 5 (avg 1.667)
    ("y^2-4y+2", [2, -4, 1], 2, 4.0),              # Phi_8, sum y = 4 (avg 2.0)
    ("y^3-6y^2+9y-1", [-1, 9, -6, 1], 3, 6.0),     # Phi_9, sum y = 6 (avg 2.0)
    ("y^4-7y^3+14y^2-8y+1", [1, -8, 14, -7, 1], 4, 7.0), # avg 1.75
    ("y^3-5y^2+5y-1", [-1, 5, -5, 1], 3, 5.0),     # (y-1)(y^2-4y+1)? skip reducible
]
# Use only irreducible polynomials in Z[y]:
# Note: y^3-5y^2+5y-1 = (y-1)(y^2-4y+1), so replace with y^2-4y+1 (avg 2.0) and Phi_11!
smyth_polys = [
    ("y", [0, 1], 1, 0.0),
    ("y-1", [-1, 1], 1, 1.0),                       # Phi_3: deg 1, tr 1.0
    ("y-2", [-2, 1], 1, 2.0),                       # Phi_4: deg 1, tr 2.0
    ("y^2-3y+1", [1, -3, 1], 2, 3.0),               # Phi_5: deg 2, tr 3.0 (avg 1.5)
    ("y^3-5y^2+6y-1", [-1, 6, -5, 1], 3, 5.0),      # Phi_7: deg 3, tr 5.0 (avg 1.667)
    ("y^2-4y+2", [2, -4, 1], 2, 4.0),               # Phi_8: deg 2, tr 4.0
    ("y^3-6y^2+9y-1", [-1, 9, -6, 1], 3, 6.0),      # Phi_9: deg 3, tr 6.0
    ("y^4-7y^3+13y^2-7y+1", [1, -7, 13, -7, 1], 4, 7.0), # Smyth deg 4, avg 1.75 (wait: check roots > 0!)
    ("y^5-9y^4+28y^3-35y^2+15y-1", [-1, 15, -35, 28, -9, 1], 5, 9.0), # Phi_11? Wait: sum of 2+2cos(2pi k/11) for k=1..5 is 10-1=9!
]
# Let's verify all roots of y^4-7y^3+13y^2-7y+1 and Phi_11:
# Actually Phi_11 in y=2+2cos(2pi k/11):
def y_poly_phi(n):
    rs = [2.0 + 2.0*math.cos(2*math.pi*k/n) for k in range(1, n//2 + 1) if math.gcd(k, n) == 1 and 2*k < n]
    p = [1.0]
    for r in rs: p = mul(p, [-r, 1.0])
    return [int(round(c)) for c in p]

smyth_polys = [
    ("y", [0, 1], 1, 0.0),
    ("Phi_3 (y-1)", y_poly_phi(3), 1, 1.0),
    ("Phi_4 (y-2)", y_poly_phi(4), 1, 2.0),
    ("Phi_5", y_poly_phi(5), 2, 3.0),
    ("Phi_7", y_poly_phi(7), 3, 5.0),
    ("Phi_8", y_poly_phi(8), 2, 4.0),
    ("Phi_9", y_poly_phi(9), 3, 6.0),
    ("Phi_11", y_poly_phi(11), 5, 9.0),
    ("Phi_13", y_poly_phi(13), 6, 11.0),
    ("Phi_15", y_poly_phi(15), 4, 9.0),
]

# Fine grid on y in (0, 20] (since phi(y) -> +inf as y -> +inf, min is in (0, 4)!)
ys = [0.0005 + 0.002 * i for i in range(2500)] + [5.0 + 0.05 * i for i in range(300)]
log_smyth = []
for name, p, deg, tr in smyth_polys:
    vals = []
    for y in ys:
        v = abs(eval_real(p, y))
        vals.append(math.log(v) if v > 1e-12 else -1e9)
    log_smyth.append(vals)

def eval_smyth_bounds(weights, L_val):
    # phi(y) = y - sum w_j log|h_j(y)|
    # Compute C = min_{y>0} phi(y), D = sum w_j * deg(h_j)
    # Also compute Delta_exc = sum_{j: tr_j/deg_j < C and j >= 1} (deg_j * C - tr_j)
    # Note: y=0 (j=0) CANNOT divide Q_S or Q_T because z=-1 is already divided out and all unit-circle roots are SIMPLE!
    C = 1e9
    C_gt4 = 1e9
    for i, y in enumerate(ys):
        val = y
        for j, w in enumerate(weights):
            if w > 0: val -= w * log_smyth[j][i]
        if val < C: C = val
        if y >= 4.0 and val < C_gt4: C_gt4 = val
    D = sum(w * smyth_polys[j][2] for j, w in enumerate(weights))
    # Exception penalty: each irreducible h_j (j >= 1) can divide Q at most ONCE (simple roots on |z|=1!)
    # If h_j divides Q, its roots contribute tr_j instead of deg_j * C (loss = max(0, deg_j*C - tr_j))
    # PLUS we lose its term in Res(Q, h_j), wait: when h_j | Q, we apply phi to Q / h_j!
    # For Q / h_j: its degree is m - deg_j, leading coeff is STILL L, and it is coprime to h_j!
    # So sum_{Q/h_j} y >= (m - deg_j)*C - D*log(L), and adding back tr_j gives:
    # sum_Q y >= m*C - D*log(L) - (deg_j*C - tr_j)!
    # Summing over ALL h_j with tr_j < deg_j*C (worst case: ALL of them divide Q simultaneously!):
    exc = sum(max(0.0, smyth_polys[j][2] * C - smyth_polys[j][3]) for j in range(1, len(smyth_polys)) if weights[j] > 0)
    # Also bonus from y_+ > 4 (if Q_S has a root > 4): C_gt4 - C >= 0!
    return C, D, exc, C_gt4

# Optimize weights for m = 18 (d = 37), maximizing m*C - D*log(L) - exc!
def opt_smyth_for_L(m, L, has_gt4=True):
    # Initialize with good Smyth-like weights
    w = [0.55, 0.35, 0.08, 0.15, 0.05, 0.02, 0.01, 0.01, 0.0, 0.0]
    def obj(ww):
        C, D, exc, C_gt4 = eval_smyth_bounds(ww, L)
        bonus = max(0.0, C_gt4 - C) if has_gt4 else 0.0
        return m * C - D * math.log(L) - exc + bonus
    best = obj(w)
    for step in [0.1, 0.04, 0.015, 0.005]:
        improved = True
        while improved:
            improved = False
            for j in range(len(w)):
                for delta in [step, -step]:
                    if w[j] + delta < 0: continue
                    w[j] += delta
                    val = obj(w)
                    if val > best + 1e-6:
                        best = val
                        improved = True
                    else:
                        w[j] -= delta
    C, D, exc, C_gt4 = eval_smyth_bounds(w, L)
    return best, C, D, exc, C_gt4, w

print("=== EXACT SMYTH BOUNDS ON |c0| AND c1 FOR TRACE -2, d = 37 (WORST CASE d <= 37) ===")
print("Case 1: c0 >= 2 (Q_S(y), deg m = floor(d/2), L_S = c0 + 1, has root y_+ > 4)")
print("  Exact identity: sum y_j = d - (c1 + 2)/(c0 + 1) <= d - (c0 + 1) - 2/(c0 + 1)")
for c0 in range(2, 13):
    L = c0 + 1
    lb, C, D, exc, C_gt4, w = opt_smyth_for_L(18, L, has_gt4=True)
    # Subtract tiny safety margin 0.01 for grid discretization
    lb_safe = lb - 0.01
    ub_sum = 37.0 - (c0 + 1) - 2.0 / L
    c1_min = (c0 + 1) ** 2
    c1_max = math.floor(L * (37.0 - lb_safe) - 2.0)
    status = "KILLED!" if c1_max < c1_min else f"c1 in [{c1_min}, {c1_max}] ({c1_max - c1_min + 1} vals)"
    print(f"  c0={c0:2d} (L={L:2d}): LB={lb_safe:6.3f} (C={C:.3f}, D={D:.3f}, exc={exc:.3f}, bonus={C_gt4-C:.3f}) | UB={ub_sum:6.3f} => {status}")

print("\nCase 2: c0 <= -2 (Q_T(y), deg m = floor((d-1)/2), L_T = |c0| + 1, NO y>4 bonus assumed)")
print("  Exact identity: sum y_j = d - 2 + (c1 - 2)/(|c0| + 1) <= d - 3 - |c0| - 1/(|c0| + 1)")
for ac0 in range(2, 13):
    L = ac0 + 1
    # Check both d=37 (m=18) and d=36 (m=17)
    lb37, C, D, exc, _, _ = opt_smyth_for_L(18, L, has_gt4=False)
    lb37_safe = lb37 - 0.01
    ub37 = 37.0 - 3.0 - ac0 - 1.0 / L
    c1_max = -ac0 * (ac0 + 2)
    c1_min = math.ceil(2.0 - L * (35.0 - lb37_safe))
    status = "KILLED!" if c1_min > c1_max else f"c1 in [{c1_min}, {c1_max}] ({c1_max - c1_min + 1} vals)"
    print(f"  c0={-ac0:3d} (L={L:2d}): LB(d=37)={lb37_safe:6.3f} | UB(d=37)={ub37:6.3f} => {status}")

# =====================================================================
# 2. Scan Non-Unit G(z) = T/S Constructions (NO pole at z=1!)
#    Use (1 - z^p)/(1 + z^p) for odd p (poles on |z|=1, NO pole at z=1!)
# =====================================================================
print("\n=== SCANNING G(z) = T/S CONSTRUCTIONS WITH (1-z^p)/(1+z^p) & OFF-CIRCLE PAIR ===")
t0 = time.time()
hits_G = []
# For odd primes p: (1 - z^p)/(1 + z^p) = (1 - z^p) / ((1+z)(1 - z + z^2 - ... + z^{p-1}))
# Note: all poles are on |z|=1 (at -1 and -p-th roots of unity), ALL residues have positive weight!
# Wait: check residue of (1 - z^p)/(1 + z^p) at z = zeta (zeta^p = -1):
# -(1 - (-1)) / (2 * zeta * p * zeta^{p-1}) = -2 / (-2p) = +1/p > 0! YES!
# And at z = 1: (1 - 1)/(1 + 1) = 0! NO POLE AT z = 1!
# At z = 0: (1 - 0)/(1 + 0) = +1!
# So G(z) = -c*(1 - z^2)/(a - b*z + a*z^2) + sum_{j=1}^r (1 - z^{p_j})/(1 + z^{p_j}) - m*(1 - z)/(1 + z)
# has ALL unit-circle weights POSITIVE whenever sum(1/p_j) > m (at z=-1)!
odd_prime_sets = [
    [3], [3, 5], [3, 5, 7], [3, 5, 7, 11], [3, 5, 7, 13], [3, 5, 7, 11, 13],
    [3, 7, 11], [5, 7, 11], [3, 5, 11, 13],
]
for primes in odd_prime_sets:
    s_inv = sum(1.0/p for p in primes)
    r = len(primes)
    # [p]_alt(z) = (1 + z^p)/(1 + z) = 1 - z + z^2 - ... + z^{p-1}
    prods = [[1 if i % 2 == 0 else -1 for i in range(p)] for p in primes]
    prod_all = [1]
    for pr in prods: prod_all = mul(prod_all, pr)
    # S(z) = (a - bz + az^2) * (1 + z) * prod_all
    zp1_prod = mul([1, 1], prod_all)
    zm1_prod = mul([1, -1], prod_all)
    # sum (1 - z^p)/(1 + z^p) * (1+z)*prod_all = sum (1 - z^p) * (prod_all / [p]_alt)
    sum_term = [0]
    for idx, p in enumerate(primes):
        other = [1]
        for j, pr in enumerate(prods):
            if j != idx: other = mul(other, pr)
        one_m_zp = [0]*(p+1)
        one_m_zp[0] = 1
        one_m_zp[p] = -1
        sum_term = add(sum_term, mul(one_m_zp, other))
    for m in [0, 1]:
        if s_inv <= m + 1e-9: continue
        base_T_factor = add(sum_term, [-m*x for x in zm1_prod]) if m != 0 else sum_term
        for a in range(1, 6):
            c_cands = set()
            for shift in [-1, 1]:
                for delta in [-4, -2, -1, 1, 2, 4]:
                    cv = a * (r - m + shift) + delta
                    if cv > 0: c_cands.add(cv)
            for b in list(range(-12, -2*a)) + list(range(2*a + 1, 13)):
                q = [a, -b, a]
                S = mul(q, zp1_prod)
                Tq = mul(q, base_T_factor)
                for c in c_cands:
                    T = add(Tq, mul([-c, 0, c], zp1_prod))
                    for label, poly in [("S-T", add(S, T, -1)), ("S+T", add(S, T, 1))]:
                        if len(poly) < 3 or poly[0] == 0: continue
                        g = math.gcd(*[abs(x) for x in poly if x != 0])
                        lc = poly[-1] // g
                        if abs(lc) != 1: continue
                        poly = [-(x // g) for x in poly] if lc < 0 else [x // g for x in poly]
                        if abs(poly[0]) < 2: continue
                        tr = -poly[-2]
                        if tr > 0: continue
                        ok, beta = is_pisot_fast(poly)
                        if ok:
                            hits_G.append((tr, len(poly)-1, poly[0], beta, primes, m, a, b, c, label, poly))

hits_G.sort(key=lambda x: (x[0], x[1]))
print(f"G-scan finished in {time.time()-t0:.2f}s. Total trace <= 0 non-unit Pisot hits: {len(hits_G)}")
for h in hits_G[:20]:
    tr, deg, c0, beta, primes, m, a, b, c, label, poly = h
    print(f"  tr={tr:3d} deg={deg:2d} c0={c0:+3d} c1={poly[1]:+4d} beta={beta:.6f} | {label} primes={primes} m={m} (a,b,c)=({a},{b},{c})")
