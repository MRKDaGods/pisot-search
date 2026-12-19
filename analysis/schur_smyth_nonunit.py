import cmath, math, sys, time
from subagent3_nonunit import mul, add, is_pisot_fast, P1, P2

# =====================================================================
# PART 1: Rigorous Schur-Smyth bound on beta and |c0| for trace -2, d <= 37
# =====================================================================
# For any Pisot poly P(z) of deg d, trace -2, beta > |c0|:
# -2 = beta + sum Re(alpha_i)
# For any integer polynomials h_j(z) with h_j(beta) != 0 and weights c_j >= 0:
# sum c_j * log|Res(P, h_j)| >= 0  (and >= c_j * log|P(1)| etc.)
# => -2 >= (beta - sum c_j log|h_j(beta)|) + (d-1) * min_{|z|=1} (Re(z) - sum c_j log|h_j(z)|)
# Note: we want to MAXIMIZE the lower bound on d, OR for d <= 37, find the MAX possible beta!

# Candidate auxiliary polynomials h(z) in Z[z] (roots on |z|=1, especially near z=-1):
aux_polys = [
    ("z+1", [1, 1]),
    ("z^2+z+1", [1, 1, 1]),       # Phi_3
    ("z^2+1", [1, 0, 1]),         # Phi_4
    ("z^4+z^3+z^2+z+1", [1, 1, 1, 1, 1]), # Phi_5
    ("z^2-z+1", [1, -1, 1]),      # Phi_6
    ("z^6+...+1", [1]*7),         # Phi_7
    ("z^4+1", [1, 0, 0, 0, 1]),   # Phi_8
    ("z^6+z^3+1", [1, 0, 0, 1, 0, 0, 1]), # Phi_9
    ("z^4-z^3+z^2-z+1", [1, -1, 1, -1, 1]), # Phi_10
    ("z^4-z^2+1", [1, 0, -1, 0, 1]), # Phi_12
    ("z-1", [-1, 1]),
    ("z^2+z+2", [2, 1, 1]),       # non-cyclotomic? Careful: roots outside |z|<1? No, |roots|=sqrt(2)>1, so log|h| is harmonic in |z|<=1!
]

def eval_poly_c(p, z):
    s = 0j
    for c in reversed(p): s = s*z + c
    return s

def eval_real(p, x):
    s = 0.0
    for c in reversed(p): s = s*x + c
    return s

# Precompute log|h(e^{i*theta})| on a fine grid of theta in [0, pi]
N_GRID = 4000
thetas = [math.pi * i / N_GRID for i in range(N_GRID + 1)]
cos_t = [math.cos(t) for t in thetas]
# Only use polynomials whose roots are on |z|>=1 (so -log|h(z)| is superharmonic on |z|<1!)
# Actually ANY polynomial h(z) has -log|h(z)| superharmonic on |z|<1!
# Wait: check! log|h(z)| is SUBHARMONIC everywhere (it's -inf at zeros of h), so -log|h(z)| is SUPERHARMONIC everywhere!
# By the minimum principle for superharmonic functions, min_{|z|<=1} (Re(z) - sum c_j log|h_j(z)|) is ALWAYS attained on |z|=1!
log_h_grid = []
for name, p in aux_polys:
    vals = []
    for t in thetas:
        v = abs(eval_poly_c(p, cmath.exp(1j * t)))
        vals.append(math.log(v) if v > 1e-12 else -1e9)
    log_h_grid.append(vals)

def min_on_circle(weights):
    mn = 1e9
    for i in range(N_GRID + 1):
        val = cos_t[i]
        for j, w in enumerate(weights):
            if w > 0:
                val -= w * log_h_grid[j][i]
        if val < mn:
            mn = val
    return mn

def d_lower_bound(beta, weights):
    M = min_on_circle(weights)
    if M >= 0: return 1e9
    f_beta = beta - sum(w * math.log(abs(eval_real(aux_polys[j][1], beta))) for j, w in enumerate(weights) if w > 0)
    return 1.0 + (f_beta + 2.0) / (-M)

# Coordinate ascent to optimize weights for a given beta
def optimize_weights(beta):
    w = [0.0] * len(aux_polys)
    w[0] = 0.5  # z+1
    w[1] = 0.2  # Phi_3
    best = d_lower_bound(beta, w)
    for step in [0.2, 0.08, 0.03, 0.01, 0.003]:
        improved = True
        while improved:
            improved = False
            for j in range(len(aux_polys)):
                for delta in [step, -step]:
                    if w[j] + delta < 0: continue
                    w[j] += delta
                    val = d_lower_bound(beta, w)
                    if val > best + 1e-7:
                        best = val
                        improved = True
                    else:
                        w[j] -= delta
    return best, w

print("=== SCHUR-SMYTH LOWER BOUND ON DEGREE d FOR TRACE -2 PISOT NUMBERS ===")
for beta in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0]:
    d_lb, w = optimize_weights(beta)
    print(f"  beta = {beta:4.1f}  =>  d >= {d_lb:6.2f}  (ceil = {math.ceil(d_lb):2d})")

# Find exact threshold beta_max where d_lb <= 37!
lo, hi = 3.0, 12.0
for _ in range(30):
    mid = 0.5 * (lo + hi)
    d_lb, _ = optimize_weights(mid)
    if d_lb > 37.0:
        hi = mid
    else:
        lo = mid
d_lb_max, w_max = optimize_weights(hi)
print(f"\nCRITICAL THRESHOLD: For d <= 37, trace -2, beta < {hi:.4f} (at beta={hi:.4f}, d >= {d_lb_max:.3f})")
print("Optimal weights at threshold:")
for (name, _), wj in zip(aux_polys, w_max):
    if wj > 1e-4:
        print(f"  {name:18s}: {wj:.4f}")

# =====================================================================
# PART 2: Perturbations of P1 (deg 16, tr -1) and P2 (deg 38, tr -2)
# =====================================================================
print("\n=== TESTING PERTURBATIONS & PRODUCT/QUOTIENT CONSTRUCTIONS ===")
# 2a. Perturb P1 (deg 16, tr -1) to see if any non-unit tr -1 exists at deg 16
hits_p1 = []
for dc0 in range(-3, 4):
    if abs(P1[0] + dc0) < 2: continue
    for dc1 in range(-10, 15):
        for dc2 in range(-10, 15):
            Q = P1[:]
            Q[0] += dc0
            Q[1] += dc1
            Q[2] += dc2
            ok, b = is_pisot_fast(Q)
            if ok:
                hits_p1.append((Q[0], Q[1], Q[2], b, Q))
print(f"Perturbations of P1 (deg 16, tr -1) with |c0|>=2: {len(hits_p1)} hits")
for h in hits_p1[:5]:
    print("  ", h[:4])

# 2b. Check (z - k)*P1(z) + small? Wait: tr((z+1)*P1) = tr(P1) - 1 = -2! Degree 17!
# Wait: P1 has root beta1 ~ 2.01556. (z+1)*P1(z) has root -1 on |z|=1, trace -2, deg 17!
# Perturb (z+1)*P1(z) at low coeffs to push -1 inside |z|<1 and get |c0|>=2!
P1_z1 = mul([1, 1], P1) # deg 17, tr -2, c0 = 1
print(f"(z+1)*P1: deg={len(P1_z1)-1}, tr={-P1_z1[-2]}, c0={P1_z1[0]}, c1={P1_z1[1]}")
hits_17 = []
for dc0 in range(-4, 5):
    if abs(P1_z1[0] + dc0) < 2: continue
    for dc1 in range(-15, 20):
        for dc2 in range(-15, 20):
            Q = P1_z1[:]
            Q[0] += dc0
            Q[1] += dc1
            Q[2] += dc2
            ok, b = is_pisot_fast(Q)
            if ok:
                hits_17.append((Q[0], Q[1], Q[2], b))
print(f"Perturbations of (z+1)*P1 (deg 17, tr -2) with |c0|>=2: {len(hits_17)} hits")

# 2c. Also test (z^2 + z + 1)*P1 (deg 18, tr -2) and (z^2 + 1)*P1 (deg 18, tr -1)
P1_phi3 = mul([1, 1, 1], P1) # deg 18, tr -2
hits_18 = []
for dc0 in range(-4, 5):
    if abs(P1_phi3[0] + dc0) < 2: continue
    for dc1 in range(-15, 20):
        for dc2 in range(-15, 20):
            Q = P1_phi3[:]
            Q[0] += dc0
            Q[1] += dc1
            Q[2] += dc2
            ok, b = is_pisot_fast(Q)
            if ok:
                hits_18.append((Q[0], Q[1], Q[2], b))
print(f"Perturbations of Phi_3*P1 (deg 18, tr -2) with |c0|>=2: {len(hits_18)} hits")
