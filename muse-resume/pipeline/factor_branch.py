#!/usr/bin/env python3
"""Factor-branching Stage-2 driver for high-t (t >= 10) Q(y) enumeration.

Decomposes any (case, t, delta, L) task into a provably COMPLETE, DISJOINT
partition indexed by the exact squarefree subset S of the 5 low-mean splitting
factors dividing Q(y):
  h3  = y - 1             (Phi_3, deg 1, lc 1, root_sum 1.0)
  h5  = y^2 - 3y + 1      (Phi_5, deg 2, lc 1, root_sum 3.0)
  h7  = y^3 - 5y^2 + 6y-1 (Phi_7, deg 3, lc 1, root_sum 5.0)
  h21 = 2y - 1            (NM1,   deg 1, lc 2, root_sum 0.5)
  h22 = 2y^2 - 4y + 1     (NM2,   deg 2, lc 2, root_sum 2.0)

Why this dramatically accelerates t >= 10:
1. Every branch with S != empty drops the enumeration degree from t to
   t_rem = t - deg(Q_S) (each dropped degree cuts enum_q nodes ~25-35x!)
   and drops the leading coefficient from L to L_rem = L / lc(Q_S).
2. Whenever L_rem == 1, Kronecker's theorem forces Q_rem to be a product of
   distinct cyclotomic y-polynomials (instant lookup via enum_q L=1).
3. On EVERY branch S, the residual Q_rem is GUARANTEED coprime to all 5
   splitting factors (and to y, 4-y since roots lie in (0,4)). Furthermore,
   any irreducible polynomial p with (sum_{p(r)=0} r + C*log(lc(p)))/deg(p)
   >= lam (such as h4 = y - 2, mean 2.0) satisfies the Smyth bound on itself
   automatically without needing to be branched on! Taking the max over a
   3-member Pareto family of strictly-convex certified auxiliary functions
   gives an UNCONDITIONAL lower bound on E1_rem:
       E1_rem >= ceil(L_rem * max_k(lam_k * t_rem - C_k * log(L_rem)))
   which kills dead branches outright and shrinks E1_rem windows before
   enum_q is invoked.

Usage:
  python3 factor_branch.py --verify-aux
  python3 factor_branch.py --plan A 12 1 10
  python3 factor_branch.py --run B 9 1 4 --timeout 300
"""
import argparse, json, math, os, subprocess
from fractions import Fraction

# Splitting factor pool: (name, coeffs_desc, deg, lc, root_sum_frac)
FACTORS = [
    ('h3',  [1, -1],          1, 1, Fraction(1, 1)),
    ('h5',  [1, -3, 1],       2, 1, Fraction(3, 1)),
    ('h7',  [1, -5, 6, -1],   3, 1, Fraction(5, 1)),
    ('h21', [2, -1],          1, 2, Fraction(1, 2)),
    ('h22', [2, -4, 1],       2, 2, Fraction(2, 1)),
]
BRANCHED_NAMES = {nm for nm, _, _, _, _ in FACTORS}

# Irreducible auxiliary polynomial catalog on [0, 4]:
# name -> (coeffs_desc, exact_roots, deg, lc)
_s2 = math.sqrt(2.0)
_s5 = math.sqrt(5.0)
_r7 = sorted(2.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in (1, 2, 3))

AUX_CATALOG = {
    'y':   ([1, 0],          [0.0],                       1, 1),  # forbidden in (0,4)
    'h3':  ([1, -1],         [1.0],                       1, 1),  # branched
    'h5':  ([1, -3, 1],      [(3 - _s5) / 2, (3 + _s5) / 2], 2, 1),  # branched
    'h7':  ([1, -5, 6, -1],  _r7,                         3, 1),  # branched
    'h21': ([2, -1],         [0.5],                       1, 2),  # branched
    'h22': ([2, -4, 1],      [1 - _s2 / 2, 1 + _s2 / 2],  2, 2),  # branched
    'h4':  ([1, -2],         [2.0],                       1, 1),  # free: mean 2.0 > lam
}

# 3-member Pareto-optimal family of certified auxiliary weight vectors:
#   - low-C:    strongest at small t_rem, large L_rem
#   - mid-C:    balanced across t_rem = 5..12
#   - high-lam: strongest at large t_rem, small L_rem
AUX_SPECS = [
    ('low-C',    {'y': 0.689, 'h3': 0.561, 'h5': 0.100, 'h22': 0.016}),
    ('mid-C',    {'y': 0.685, 'h3': 0.690, 'h5': 0.207, 'h7': 0.053, 'h22': 0.012, 'h4': 0.084}),
    ('high-lam', {'y': 0.625, 'h3': 0.694, 'h5': 0.238, 'h7': 0.117, 'h4': 0.063}),
]


def eval_desc(p, x):
    v = 0.0
    for c in p:
        v = v * x + c
    return v


def poly_mul_desc(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_divisible_exact(Q_desc, h_desc):
    """Exact polynomial divisibility check in Q[y] (returns True iff h | Q)."""
    q = [Fraction(c) for c in Q_desc]
    h = [Fraction(c) for c in h_desc]
    dh = len(h) - 1
    if len(q) - 1 < dh:
        return False
    for i in range(len(q) - dh):
        if q[i] != 0:
            fac = q[i] / h[0]
            for j in range(dh + 1):
                q[i + j] -= fac * h[j]
    return all(x == 0 for x in q[-dh:])


def certify_aux_family(weight_map):
    """Rigorously certify (lam, C) for phi(y) = y - sum w_i log|p_i(y)| on (0, 4)
    using strict convexity (phi''(y) = sum w_i sum_r (y-r)^-2 > 0 on every open
    subinterval between consecutive roots) and verify every non-branched poly
    satisfies eff_mean >= lam."""
    items = []
    for nm, w in weight_map.items():
        if w <= 0.0:
            continue
        p, rs, deg, lc = AUX_CATALOG[nm]
        assert len(rs) == deg and len(p) - 1 == deg
        for r in rs:
            assert abs(eval_desc(p, r)) < 1e-11, f'Root check failed for {nm}: {r}'
        items.append((nm, w, p, rs, deg, lc))

    pts = sorted(set([0.0, 4.0] + [r for _, _, _, rs, _, _ in items for r in rs]))

    def phi(y):
        v = y
        for _, w, p, _, _, _ in items:
            v -= w * math.log(abs(eval_desc(p, y)))
        return v

    def dphi(y):
        v = 1.0
        for _, w, _, rs, _, _ in items:
            for r in rs:
                v -= w / (y - r)
        return v

    global_min = 1e9
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-12:
            continue
        eps = 1e-13 * (b - a)
        lo, hi = a + eps, b - eps
        if b == 4.0 and dphi(hi) <= 0.0:
            val = phi(4.0)
        else:
            for _ in range(90):
                mid = 0.5 * (lo + hi)
                if dphi(mid) < 0.0:
                    lo = mid
                else:
                    hi = mid
            val = phi(0.5 * (lo + hi))
        if val < global_min:
            global_min = val

    lam = global_min - 1e-9  # conservative safety margin
    C = sum(w * deg for _, w, _, _, deg, _ in items)

    # Verify unconditional validity: every non-branched poly (other than y) must
    # satisfy (sum_roots + C * log(lc)) / deg >= lam.
    for nm, w, _, rs, deg, lc in items:
        if nm == 'y' or nm in BRANCHED_NAMES:
            continue
        eff_mean = (sum(rs) + C * math.log(lc)) / deg
        assert eff_mean >= lam + 1e-6, (
            f'Non-branched aux poly {nm} fails eff_mean >= lam: {eff_mean} < {lam}'
        )
    return lam, C


AUX_CERTIFIED = [
    (label, wmap, *certify_aux_family(wmap))
    for label, wmap in AUX_SPECS
]


def smyth_y_lower_bound(t_rem, L_rem):
    """Unconditional lower bound on sum_{Q_rem(y)=0} y for any Q_rem of degree
    t_rem, leading coeff L_rem, roots in (0,4), coprime to FACTORS."""
    best = t_rem * ((1.0 / L_rem) ** (1.0 / t_rem))  # elementary AM-GM
    logL = math.log(L_rem)
    for _, _, lam, C in AUX_CERTIFIED:
        val = lam * t_rem - C * logL
        if val > best:
            best = val
    return best


def ceiling_frac(case, t, delta, L, trace_k=2):
    if case == 'A':
        return Fraction(4 * t + 2 * delta - 2 * (trace_k + 1) - L, 2)
    return Fraction(4 * t + 2 * delta - 2 * trace_k - L, 2)


def branch_plan(case, t, delta, L, trace_k=2):
    """Partition (case, t, delta, L) into disjoint factor-branches S."""
    ceil = ceiling_frac(case, t, delta, L, trace_k=trace_k)
    if ceil <= 0:
        return []
    branches = []
    n_fac = len(FACTORS)
    for mask in range(1 << n_fac):
        S_names = []
        Q_S = [1]
        deg_S = 0
        lc_S = 1
        sum_S = Fraction(0)
        for i in range(n_fac):
            if (mask >> i) & 1:
                name, p, deg, lc, rsum = FACTORS[i]
                S_names.append(name)
                Q_S = poly_mul_desc(Q_S, p)
                deg_S += deg
                lc_S *= lc
                sum_S += rsum
        if L % lc_S != 0 or deg_S > t:
            continue
        t_rem = t - deg_S
        L_rem = L // lc_S
        ceil_rem = ceil - sum_S
        if t_rem == 0:
            # Q_rem is the constant polynomial L_rem >= 1 (content L_rem),
            # so Q = L_rem * Q_S is valid whenever ceil_rem > 0!
            feasible = (ceil_rem > 0 and L_rem >= 1)
            branches.append({
                'S': S_names, 'Q_S': Q_S, 't_rem': 0, 'L_rem': L_rem,
                'ceil_rem': ceil_rem, 'e1_rem_min': 0, 'e1_rem_max': 0,
                'status': 'LEAF_EXACT' if feasible else 'PRUNED_CEIL',
            })
            continue
        if ceil_rem <= 0:
            branches.append({
                'S': S_names, 'Q_S': Q_S, 't_rem': t_rem, 'L_rem': L_rem,
                'ceil_rem': ceil_rem, 'e1_rem_min': 1, 'e1_rem_max': 0,
                'status': 'PRUNED_CEIL',
            })
            continue
        y_min = smyth_y_lower_bound(t_rem, L_rem)
        e1_rem_min = max(1, int(math.ceil(L_rem * y_min - 1e-9)))
        cL = ceil_rem * L_rem
        e1_rem_max = (int(cL) - 1) if cL.denominator == 1 else int(cL)
        if e1_rem_min > e1_rem_max:
            status = 'PRUNED_SMYTH'
        elif L_rem == 1:
            status = 'CYCLOTOMIC_LOOKUP'
        else:
            status = 'ENUM_Q_REM'
        branches.append({
            'S': S_names, 'Q_S': Q_S, 't_rem': t_rem, 'L_rem': L_rem,
            'ceil_rem': ceil_rem, 'e1_rem_min': e1_rem_min,
            'e1_rem_max': e1_rem_max, 'status': status,
        })
    return branches


def run_task_factored(case, t, delta, L, timeout=300, trace_k=2):
    """Execute a (case, t, delta, L) task via factor-branching using enum_q
    and q_search.filter_lines (requires Linux enum_q binary + stage2 deps)."""
    import q_search
    branches = branch_plan(case, t, delta, L, trace_k=trace_k)
    all_Q_lines = []
    enum_q_bin = q_search.ENUM_Q
    env = dict(os.environ)
    # Q_rem has reduced (t_rem, L_rem), so enum_q must run in RAW mode!
    env['ENUM_Q_MODE'] = 'RAW'
    env['ENUM_Q_TRACE'] = str(trace_k)
    for br in branches:
        st = br['status']
        if st in ('PRUNED_CEIL', 'PRUNED_SMYTH'):
            continue
        if st == 'LEAF_EXACT':
            Q_full = [br['L_rem'] * c for c in br['Q_S']]
            all_Q_lines.append(' '.join(map(str, Q_full)))
            continue
        t_r, L_r, c_r = br['t_rem'], br['L_rem'], br['ceil_rem']
        args = [enum_q_bin, str(t_r), str(L_r), str(c_r.numerator), str(c_r.denominator),
                str(br['e1_rem_min']), str(br['e1_rem_max']), '1', '0', '1', '0']
        proc = subprocess.run(args, env=env, capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError(f'enum_q failed ({proc.returncode}): {proc.stderr}')
        for ln in proc.stdout.splitlines():
            if not ln.strip():
                continue
            Qr = [int(x) for x in ln.split()]
            # Enforce exact coprimality to all 5 splitting factors (disjointness!)
            if any(poly_divisible_exact(Qr, p) for _, p, _, _, _ in FACTORS):
                continue
            Q_full = poly_mul_desc(br['Q_S'], Qr)
            all_Q_lines.append(' '.join(map(str, Q_full)))
    surv, stats = q_search.filter_lines(case, t, delta, L, all_Q_lines, trace_k=trace_k)
    return {'case': case, 't': t, 'delta': delta, 'L': L, 'trace_k': trace_k,
            'Q_count': len(all_Q_lines), 'survivors': surv, 'stats': stats}


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--trace-k', type=int, default=2,
                    help='negative trace k (default 2 for trace -2; use 1 for trace -1)')
    ap.add_argument('--verify-aux', action='store_true')
    ap.add_argument('--plan', nargs=4, metavar=('CASE', 'T', 'DELTA', 'L'))
    ap.add_argument('--run', nargs=4, metavar=('CASE', 'T', 'DELTA', 'L'))
    ap.add_argument('--timeout', type=int, default=300)
    args = ap.parse_args()
    if args.verify_aux:
        print('Certified 3-member Pareto unconditional auxiliary family on (0, 4):')
        for label, wmap, lam, C in AUX_CERTIFIED:
            print(f'  [{label:8s}] lam={lam:.9f} (2-lam={2 - lam:.9f}), C={C:.4f} | weights={wmap}')
    if args.plan:
        case, t, delta, L = args.plan[0], int(args.plan[1]), int(args.plan[2]), int(args.plan[3])
        brs = branch_plan(case, t, delta, L, trace_k=args.trace_k)
        cval = float(ceiling_frac(case, t, delta, L, trace_k=args.trace_k))
        print(f'Factor-branch plan for ({case}, t={t}, delta={delta}, L={L}, trace=-{args.trace_k}), ceil={cval:.2f}:')
        print(f'  Total valid subsets={len(brs)}')
        for b in brs:
            if b['status'] in ('PRUNED_CEIL', 'PRUNED_SMYTH'):
                continue
            print(f"  S={str(b['S']):26s} -> t_rem={b['t_rem']:2d} L_rem={b['L_rem']:2d} ceil_rem={float(b['ceil_rem']):5.2f} E1_rem=[{b['e1_rem_min']:3d},{b['e1_rem_max']:3d}] [{b['status']}]")
        pruned_s = sum(1 for b in brs if b['status'] == 'PRUNED_SMYTH')
        pruned_c = sum(1 for b in brs if b['status'] == 'PRUNED_CEIL')
        active = len(brs) - pruned_s - pruned_c
        print(f'  Active branches: {active} / {len(brs)} (pruned: {pruned_s} Smyth, {pruned_c} ceiling)')
    if args.run:
        case, t, delta, L = args.run[0], int(args.run[1]), int(args.run[2]), int(args.run[3])
        res = run_task_factored(case, t, delta, L, timeout=args.timeout, trace_k=args.trace_k)
        print(json.dumps(res, indent=2))
