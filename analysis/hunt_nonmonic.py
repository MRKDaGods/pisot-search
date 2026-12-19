import cmath, math, random

def mul(a, b):
    res = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): res[i+j] += x*y
    return res

def add(a, b, sign=1):
    n = max(len(a), len(b))
    res = [0]*n
    for i in range(len(a)): res[i] += a[i]
    for i in range(len(b)): res[i] += sign*b[i]
    while len(res) > 1 and res[-1] == 0: res.pop()
    return res

def eval_poly(p, z):
    s = 0j
    for c in reversed(p): s = s*z + c
    return s

def eval_real(p, x):
    s = 0.0
    for c in reversed(p): s = s*x + c
    return s

def sturm_all_in_04(Q):
    # Fast exact-sign Sturm check that Q has deg(Q) distinct real roots in (0, 4)
    if Q[-1] <= 0: return False
    t = len(Q) - 1
    if Q[0] == 0: return False
    if (1 if t % 2 == 0 else -1) * Q[0] <= 0: return False
    if eval_real(Q, 4.0) <= 0: return False
    # Build Sturm chain with float normalization to avoid overflow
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
            for i in range(len(b)): a[sh + i] -= c * b[i]
            while len(a) > 1 and abs(a[-1]) < 1e-12: a.pop()
            if len(a) == 1 and abs(a[0]) < 1e-12: break
        if len(a) == 1 and abs(a[0]) < 1e-12:
            return False # repeated root!
        rem = [-x for x in a]
        mx = max(abs(x) for x in rem)
        if mx < 1e-12: return False
        rem = [x / mx for x in rem]
        chain.append(rem)
    def sign_changes(x):
        prev = 0
        sc = 0
        for p in chain:
            v = eval_real(p, x)
            if abs(v) < 1e-10: return -1
            s = 1 if v > 0 else -1
            if prev != 0 and s != prev: sc += 1
            prev = s
        return sc
    sc0 = sign_changes(0.0)
    sc4 = sign_changes(4.0)
    if sc0 < 0 or sc4 < 0: return False
    return (sc0 - sc4) == t

def y_to_z(Q):
    t = len(Q) - 1
    base = [1, 2, 1]
    res = [0]*(2*t + 1)
    p = [1]
    for k in range(t + 1):
        c = Q[k]
        if c != 0:
            for i, v in enumerate(p): res[t - k + i] += c * v
        p = mul(p, base)
    return res

def y_poly_of_phi(n):
    rs = [2.0 + 2.0*math.cos(2*math.pi*k/n) for k in range(1, n//2 + 1) if math.gcd(k, n) == 1 and 2*k < n]
    p = [1.0]
    for r in rs: p = mul(p, [-r, 1.0])
    return [int(round(c)) for c in p]

phis = {n: y_poly_of_phi(n) for n in [3,4,5,6,7,8,9,10,11,12,13,14,15,16,18,20,24,30]}
phis[2] = [0, 1]

M_as = [
    ('2.3.5', mul(mul(phis[2], phis[3]), phis[5])),
    ('2.3.7', mul(mul(phis[2], phis[3]), phis[7])),
    ('2.3.5.7', mul(mul(phis[2], phis[3]), mul(phis[5], phis[7]))),
    ('2.3.5.7.11', mul(mul(mul(phis[2], phis[3]), mul(phis[5], phis[7])), phis[11])),
    ('2.3.5.7.30', mul(mul(mul(phis[2], phis[3]), mul(phis[5], phis[7])), phis[30])),
]

b_by_deg = {d: [] for d in range(1, 13)}
b_pool = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 24, 30]
def gen_b(idx, cur_p, cur_names):
    d = len(cur_p) - 1
    if 1 <= d <= 12:
        b_by_deg[d].append(('.'.join(map(str, cur_names)), cur_p))
    if d >= 11: return
    for i in range(idx, len(b_pool)):
        n = b_pool[i]
        p = phis[n]
        if d + len(p) - 1 <= 12:
            gen_b(i + 1, mul(cur_p, p), cur_names + [n])
gen_b(0, [1], [])

hits_Q = []
for aname, Ma in M_as:
    t = len(Ma) - 1
    for db in [t - 1, t - 2]:
        if db not in b_by_deg: continue
        for bname, Mb in b_by_deg[db]:
            for L in [2, 3]:
                for sign in [-1, 1]:
                    Q = add([L*c for c in Ma], Mb, sign)
                    if sturm_all_in_04(Q):
                        gam = 2*t + Q[-2]/float(L)
                        if gam > 2.0 + L/2.0:
                            hits_Q.append((gam - (3.0 + L/2.0), L, t, gam, aname, bname, sign, Q))

hits_Q.sort(reverse=True)
print(f'FOUND {len(hits_Q)} HIGH-GAMMA NON-MONIC L=2,3 UNIT-CIRCLE POLYNOMIALS!')
for margin, L, t, gam, aname, bname, sign, Q in hits_Q[:20]:
    sgn = '+' if sign > 0 else '-'
    f0p = 2*gam/L - 6/L - 1
    f0m = 2*gam/L - 4/L - 1
    print(f'  L={L} t={t:2d} (deg_z={2*t:2d}) gam={gam:5.2f} F0_+1={f0p:+.2f} F0_-1={f0m:+.2f}  {L}*({aname}) {sgn} ({bname})')
