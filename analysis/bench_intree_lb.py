import math
from fractions import Fraction

# 1. Verify Schur's exact maximum of prod_{i<j} (x_i - x_j)^2 given sum (x_i - mean)^2 = V!
# By Schur (1918), for sum_{i=1}^t x_i^2 = V (with sum x_i = 0), the max of prod_{i<j}(x_i - x_j)^2
# is attained at the roots of the physicist/probabilist Hermite polynomial He_t(x) scaled so sum r_i^2 = V!
# For probabilist Hermite He_t(x): sum_{i=1}^t r_i^2 = t*(t-1)/2, and disc(He_t) = prod_{j=1}^t j^j / ... wait:
# Let's compute EXACT disc(He_t) and sum r_i^2 for t = 2..17!
# Recurrence: He_0 = 1, He_1 = x, He_{n} = x He_{n-1} - (n-1) He_{n-2}.
# Roots of He_t satisfy: sum r_i = 0, e_2 = -t(t-1)/2 => sum r_i^2 = -2 e_2 = t(t-1)!!
# Wait: check He_2 = x^2 - 1 -> roots +-1, sum r_i^2 = 2 = 2*1, prod_{i<j}(r_i-r_j)^2 = 4!
# Check He_3 = x^3 - 3x -> roots -sqrt(3), 0, sqrt(3), sum r_i^2 = 6 = 3*2, prod_{i<j}(r_i-r_j)^2 = (3)*(3)*(12) = 108 = 2^2 * 3^3!
# Formula: disc(He_t) = prod_{j=1}^t j^j? Check:
#   t=2: 1^1 * 2^2 = 4. EXACT!
#   t=3: 1^1 * 2^2 * 3^3 = 108. EXACT!
#   t=4: He_4 = x^4 - 6x^2 + 3 -> sum r^2 = 12 = 4*3. Disc = 1*4*27*256 = 27648!
# Check scaling: if sum (y_i - mean)^2 = V, then y_i - mean = sqrt(V / (t*(t-1))) * r_i,
# so prod_{i<j} (y_i - y_j)^2 <= (V / (t*(t-1)))^{t(t-1)/2} * prod_{j=1}^t j^j !!
# Let's verify t=4 numerically!
r4 = [math.sqrt(3 + math.sqrt(6)), math.sqrt(3 - math.sqrt(6)), -math.sqrt(3 - math.sqrt(6)), -math.sqrt(3 + math.sqrt(6))]
d4 = 1.0
for i in range(4):
    for j in range(i+1, 4): d4 *= (r4[i] - r4[j])**2
print(f'He_4 disc={d4:.2f}, prod j^j = {1*4*27*256}, sum r^2 = {sum(x*x for x in r4):.2f} vs t(t-1)=12')

# Compare Schur-Hermite vs naive AM-GM vs Schur-[0,4] bound!
# Also: on [0, 4], Schur (1918) proved max prod_{i<j}(y_i - y_j)^2 on [-1,1] is 2^{-t(t-1)} * ... (actually
# for [0, 4], scaling [-1, 1] by 2 multiplies prod_{i<j}(y_i-y_j)^2 by 2^{t(t-1)}!).
# On [-1, 1], Schur's exact max is prod_{j=2}^t (j^j * (j-2)^{j-2} / (2j-3)^{2j-3}) * 2^{...} -> let's just check Hermite ratio vs AM-GM!
for t in [5, 8, 9, 12, 17]:
    m = t * (t - 1) // 2
    # AM-GM: (2 V / (t-1))^m
    # Hermite: (V / (t*(t-1)))^m * prod_{j=1}^t j^j
    log_amgm = m * math.log(2.0 / (t - 1))
    log_herm = m * math.log(1.0 / (t * (t - 1))) + sum(j * math.log(j) for j in range(1, t + 1))
    print(f't={t:2d}: Hermite improves disc^(1/(2t)) by factor exp({(log_amgm - log_herm)/(2*t):.4f}) = {math.exp((log_amgm - log_herm)/(2*t)):.4f}x  (disc ratio = {math.exp(log_amgm - log_herm):.2e})')

# 2. NOW TEST HOW MUCH IN-TREE whole_lb + w=4-y PRUNES AT LEVEL k=2 ON MUSE'S ACTUAL SLOWEST TASKS!!
# For a given (case, t, delta, L), iterate over ALL valid (E1, E2) pairs (at k=2!) and check:
# (a) How many (E1, E2) survive current enum_q prunes (only y future-product + Newton/Maclaurin)?
# (b) How many survive w=4-y future-product + u-magnitude?
# (c) How many survive IN-TREE whole_lb using Q0_max(2), Q4_max(2), disc_max_Hermite(V)?
def test_level2_prune(case, t, delta, L):
    d = 2*t + delta + (3 if case == 'A' else 2)
    ceil = Fraction(4*t + 2*delta - (6 if case == 'A' else 4) - L, 2)
    e1max = int(ceil * L) - 1 if (ceil * L).denominator == 1 else int(ceil * L)
    # Exact Hermite log constant for prod_{i<j}(y_i-y_j)^2:
    # log_disc_Q_max = (2t-2)*log(L) + m*log(V/(t*(t-1))) + sum_{j=1}^t j*log(j)
    m = t * (t - 1) // 2
    herm_const = sum(j * math.log(j) for j in range(1, t + 1)) - m * math.log(t * (t - 1))
    # Also on [0,4], Schur's exact interval max (Fekete points of [0,4], radius 2):
    # Max of prod_{i<j}(x_i-x_j)^2 on [-1,1] is prod_{j=2}^t (j^j * (j-2)^{j-2} / (2j-3)^{2j-3}) * 4^{m}??
    # Wait: let's just use Hermite (which uses exact V!) — it's already 100% proved!
    surv_orig = 0
    surv_w = 0
    surv_lb = 0
    E_tot = 2 * t
    a_exp = 2 if delta else 1
    b_exp = 1 + (1 if case == 'A' else 0)
    c_exp = (2*t - 2) + delta + (1 if case == 'A' else 0)
    for E1 in range(1, e1max + 1):
        e1 = E1 / L
        a1 = 2*t*L - E1 + (L if delta else 0)
        F0 = 2*a1/(L*L) - (6 if case == 'A' else 4)/L - 1
        if F0 <= 0: continue
        # Maclaurin upper bound on E2: L * C(t,2) * (e1/t)^2
        E2_max = int(math.floor(L * math.comb(t, 2) * (e1 / t) ** 2))
        for E2 in range(1, E2_max + 1):
            e2 = E2 / L
            # Original enum_q level-2 future product on y:
            Ey1 = e1 / t
            Ey2 = e2 / math.comb(t, 2)
            if Ey2 >= Ey1 * Ey1: continue
            Q0_max = L * Ey2 * ((Ey2 / Ey1) ** (t - 2))
            if Q0_max < 1.0 - 1e-9: continue
            surv_orig += 1
            # w = 4 - y at level 2:
            # e1(w) = 4t - e1, e2(w) = C(t,2)*16 - 4*(t-1)*e1 + e2
            ew1 = 4*t - e1
            ew2 = math.comb(t, 2)*16 - 4*(t - 1)*e1 + e2
            if ew1 <= 0 or ew2 <= 0: continue
            Ew1 = ew1 / t
            Ew2 = ew2 / math.comb(t, 2)
            if Ew2 >= Ew1 * Ew1: continue
            Q4_max = L * Ew2 * ((Ew2 / Ew1) ** (t - 2))
            if Q4_max < 1.0 - 1e-9: continue
            surv_w += 1
            # In-tree whole_lb lower bound at level 2!
            V = ((t - 1) / t) * e1 * e1 - 2 * e2
            if V <= 0: continue
            log_disc_max = (2*t - 2) * math.log(L) + m * math.log(V) + herm_const
            logP_max = 2 * log_disc_max + a_exp * math.log(Q0_max) + b_exp * math.log(Q4_max) - c_exp * math.log(L)
            # Lower bound on extra (using Q0 <= Q0_max, Q4 <= Q4_max):
            extra_min = 0.0
            if delta:
                extra_min += (1.0 / Q0_max) if case == 'B' else (1.0 / (2.0 * Q0_max))
            if case == 'A':
                extra_min += (1.0 / Q4_max) if not delta else (1.0 / (2.0 * Q4_max))
            lb_min = E_tot * math.exp((-d * math.log(L) - logP_max) / E_tot) + extra_min
            if lb_min <= F0 + 1e-9:
                surv_lb += 1
    print(f'({case}, t={t:2d}, d={delta}, L={L:2d}) ceil={float(ceil):4.1f}: level-2 (E1,E2) pairs: orig={surv_orig:6d} -> +w_prune={surv_w:6d} -> +in_tree_LB={surv_lb:6d}  (killed {100*(1 - surv_lb/max(1,surv_orig)):5.1f}% at k=2!!)')

print('\n--- Testing Level-2 In-Tree Pruning on MUSE slowest tasks! ---')
for args in [
    ('B', 8, 1, 7), ('B', 8, 1, 6), ('B', 8, 1, 5), ('B', 8, 1, 8), ('B', 8, 1, 4),
    ('A', 9, 1, 4), ('A', 9, 1, 5), ('B', 9, 1, 2), ('B', 9, 1, 3), ('B', 9, 1, 4),
    ('A', 9, 0, 5), ('A', 9, 0, 6), ('A', 9, 0, 7),
    ('A', 10, 1, 5), ('B', 10, 1, 5), ('A', 12, 1, 5), ('B', 12, 1, 5),
]:
    test_level2_prune(*args)
