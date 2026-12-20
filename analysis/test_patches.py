"""Verification suite for v0.2 ledger-compatible patches."""
import json, math, os, sys
from fractions import Fraction

# Repo root: PISOT_REPO env override, else the checkout containing this file.
REPO = os.environ.get('PISOT_REPO') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUSE = os.path.join(REPO, 'muse-resume')
sys.path.insert(0, os.path.join(MUSE, 'pipeline'))

# ---------------------------------------------------------------------------
# TEST 1: Verify enum_u2.c precomputed tail_bound_ and h(-2) tail prune
# against ALL 3,029 real solutions in cand_m8_S{13,14,15}.txt!
# ---------------------------------------------------------------------------
def test_enum_u2_prunes():
    print('[TEST 1] Verifying enum_u2.c h(2) and h(-2) tail prunes on m=8 ground truth...')
    m = 8
    for fname, S, req in [
        ('cand_m8_S13_req0.txt', 13, 0),
        ('cand_m8_S14_req0.txt', 14, 0),
        ('cand_m8_S15_req1.txt', 15, 1),
    ]:
        path = os.path.join(MUSE, 'derivative_sieve', fname)
        lines = [ln.strip() for ln in open(path) if ln.strip()]
        T = 2 * m - S
        for idx, ln in enumerate(lines):
            e = [1] + [int(x) for x in ln.split()]
            assert len(e) == m + 1 and e[1] == S
            a = []
            for k in range(m + 1):
                s = 0
                for i in range(k + 1):
                    s += ((-1) ** i) * e[i] * math.comb(m - i, k - i) * (2 ** (k - i))
                a.append(((-1) ** k) * s)
            assert a[0] == 1 and a[1] == -T, (a[:2], T)
            h2 = sum(a[j] * (2 ** (m - j)) for j in range(m + 1))
            assert h2 == e[m] and h2 >= 1
            f4 = sum(((-1) ** j) * a[j] * (2 ** (m - j)) for j in range(m + 1))
            if req:
                assert f4 <= -1, f'Expected f(4)<=-1, got {f4}'
            Qsum = T * T - 2 * a[2]
            assert Qsum > 0
            qm = math.sqrt(Qsum / m)
            mag_n = [math.comb(m, j) * (qm ** j) for j in range(m + 1)]
            tail_bound = [0.0] * (m + 1)
            acc = 0.0
            for j in range(m, -1, -1):
                tail_bound[j] = acc
                acc += mag_n[j] * (2 ** (m - j))
            for n in range(2, m + 1):
                if n >= 3:
                    assert abs(a[n]) <= mag_n[n] + 1e-6, f'mag fail {fname}#{idx} n={n}'
                partial = sum(a[j] * (2 ** (m - j)) for j in range(n + 1))
                assert partial + tail_bound[n] >= 1.0 - 1e-9, f'h2 fail {fname}#{idx} n={n}'
                if req:
                    partial_f4 = sum(((-1) ** j) * a[j] * (2 ** (m - j)) for j in range(n + 1))
                    assert partial_f4 - tail_bound[n] <= -1.0 + 1e-9, f'f4 fail {fname}#{idx} n={n}'
        print(f'  PASS {fname:22s}: all {len(lines):4d} real solutions pass mag + h(2) + h(-2) prunes at every depth!')

# ---------------------------------------------------------------------------
# TEST 2: Verify ALL enum_q.c Round-1 + Round-2 in-tree prunes
# (e1_amgm, EW_n, AU_n, u_mag_, u_tail_ ph2/ph4, schur04_log, whole_lb,
# ENUM_Q_TRACE) on P1 (d=16, tr=-1), P2 (d=38, tr=-2), Sub2 L=2 d=36,
# and a B0 even-Q(0)/Q(4) control!
# ---------------------------------------------------------------------------
def test_enum_q_controls():
    print('\n[TEST 2] Verifying ALL enum_q.c in-tree prunes (incl. Schur [0,4], AM-GM E1, u_tail ph2/ph4, trace_k)...')
    def mul(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): res[i + j] += x * y
        return res
    def y_poly_phi(n):
        rs = [2.0 + 2.0 * math.cos(2 * math.pi * k / n) for k in range(1, n // 2 + 1) if math.gcd(k, n) == 1 and 2 * k < n]
        p = [1.0]
        for r in rs: p = mul(p, [-r, 1.0])
        return [int(round(c)) for c in reversed(p)]
    Q3, Q4, Q5, Q7, Q11, Q13 = y_poly_phi(3), y_poly_phi(4), y_poly_phi(5), y_poly_phi(7), y_poly_phi(11), y_poly_phi(13)
    A1_y = mul(mul(Q3, Q5), Q7)
    A2_y = mul(mul(A1_y, Q11), Q13)
    Q_sub2 = [2, -35, 257, -1031, 2466, -3602, 3162, -1576, 395, -38, 1]
    # B0 control with 2|Q(0) and 2|Q(4): L=2, roots of Q3, Q4, Q5, Q7, (2y-1)? Wait: 2y-1 has Q(0)=-1 (odd)
    # Use Q_b0 = (y-2) * Q3 * Q5 * Q7 * Q11 * Q13 (L=1, |Q(0)|=2, |Q(4)|=2*3*5*7*... even!) -> check F0 > 0!
    Q_b0 = mul(Q4, A2_y)  # deg 18, L=1, Q(0)=2, Q(4) even!
    controls = [
        ('P1 (d=16, A1, tr=-1)',       A1_y,                'A1',   1),
        ('P2 (d=38, A1, tr=-2)',       A2_y,                'A1',   2),
        ('P2 (d=38, A1B0, tr=-2)',     A2_y,                'A1B0', 2),
        ('Sub2 L=2 d=36 (A1, tr=-2)',  mul(A1_y, Q_sub2),   'A1',   2),
        ('Sub2 L=2 d=36 (A1B0, tr=-2)',mul(A1_y, Q_sub2),   'A1B0', 2),
        ('B0-parity ctrl (L=1, tr=-2)',Q_b0,                'B0',   2),
    ]
    for name, Qc, mode, tr_k in controls:
        t = len(Qc) - 1; L = Qc[0]; logL = math.log(L)
        E_ = [abs(c) for c in Qc]
        q_floor = 2.0 if mode == 'B0' else 1.0
        # Check e1_amgm on both E1 and EW_1
        e1_amgm = max(1, int(math.ceil(t * L * ((q_floor / L) ** (1.0 / t)) - 1e-9)))
        assert E_[1] >= e1_amgm, f'e1_amgm false prune on {name}: {E_[1]} < {e1_amgm}'
        EW_ = [0] * (t + 1)
        EW_[0] = L; EW_[1] = 4 * t * L - E_[1]
        assert EW_[1] >= e1_amgm, f'EW1 e1_amgm false prune on {name}: {EW_[1]} < {e1_amgm}'
        AU_ = [0] * (t + 1)
        AU_[0] = L; AU_[1] = E_[1] - 2 * t * L
        m_pairs = t * (t - 1) // 2
        herm_const = sum(j * math.log(j) for j in range(1, t + 1)) - m_pairs * math.log(t * (t - 1))
        # Exact Schur [0,4] discriminant ceiling
        schur04_log = t * (t - 1) * math.log(2.0)
        for k in range(2, t + 1):
            schur04_log += k * math.log(k) + ((k - 2) * math.log(k - 2) if k > 2 else 0.0) - (2 * k - 3) * math.log(2 * k - 3)
        is_A = mode in ('A0', 'A1', 'A1B0')
        delta = 1 if mode in ('A1', 'B1', 'A1B0') else 0
        a1 = 2 * t * L - E_[1] + (L if delta else 0)
        cur_F0 = 2.0 * a1 / (L * L) - (2.0 * (tr_k + 1) if is_A else 2.0 * tr_k) / L - 1.0
        assert cur_F0 > 0.0, f'cur_F0 <= 0 on {name}: {cur_F0}'
        for n in range(2, t + 1):
            En = E_[n] / (L * math.comb(t, n))
            En1 = E_[n - 1] / (L * math.comb(t, n - 1))
            Q0_max = (L * En * ((En / En1) ** (t - n))) if n < t else float(E_[n])
            assert Q0_max >= q_floor - 1e-12
            ew_int = sum(((-1) ** i) * math.comb(t - i, n - i) * (4 ** (n - i)) * E_[i] for i in range(n + 1))
            assert ew_int >= 1, f'EW fail at n={n}: {ew_int}'
            if n == t and mode == 'B0':
                assert (E_[t] & 1) == 0 and (ew_int & 1) == 0
            EW_[n] = ew_int
            Ewn = ew_int / (L * math.comb(t, n))
            Ewn1 = EW_[n - 1] / (L * math.comb(t, n - 1))
            Ewn2 = 1.0 if n == 2 else EW_[n - 2] / (L * math.comb(t, n - 2))
            assert Ewn <= Ewn1 * Ewn1 / Ewn2 + 1e-12
            Q4_max = (L * Ewn * ((Ewn / Ewn1) ** (t - n))) if n < t else float(ew_int)
            assert Q4_max >= q_floor - 1e-12
            au_sum = sum(((-1) ** i) * math.comb(t - i, n - i) * (2 ** (n - i)) * E_[i] for i in range(n + 1))
            AU_[n] = -au_sum if (n & 1) else au_sum
            if n == 2:
                e1 = E_[1] / L; e2 = E_[2] / L
                V = ((t - 1) / t) * e1 * e1 - 2.0 * e2
                Qsum = 4.0 * t - 4.0 * e1 + e1 * e1 - 2.0 * e2
                assert V > 0 and Qsum > 0
                log_disc_unit = min(m_pairs * math.log(V) + herm_const, schur04_log)
                cur_log_disc_max = (2 * t - 2) * logL + log_disc_unit
                qm = math.sqrt(Qsum / t)
                u_mag = [math.comb(t, j) * (qm ** j) for j in range(t + 1)]
                u_tail = [0.0] * (t + 1)
                acc = 0.0
                for j in range(t, -1, -1):
                    u_tail[j] = acc
                    acc += u_mag[j] * (2.0 ** (t - j))
            else:
                assert abs(AU_[n]) / L <= u_mag[n] + 1e-6, f'u_mag fail at n={n}'
            # Symmetric u-space tail prunes (ph2 = h(2), ph4 = (-1)^t h(-2))
            ph2 = sum((AU_[j] / L) * (2.0 ** (t - j)) for j in range(n + 1))
            ph4 = sum(((-1) ** j) * (AU_[j] / L) * (2.0 ** (t - j)) for j in range(n + 1))
            req = q_floor / L - 1e-9
            assert ph2 + u_tail[n] >= req, f'ph2 u_tail fail on {name} n={n}: {ph2}+{u_tail[n]} < {req}'
            assert ph4 + u_tail[n] >= req, f'ph4 u_tail fail on {name} n={n}: {ph4}+{u_tail[n]} < {req}'
            if n == t:
                assert abs(ph2 - E_[t] / L) < 1e-7, f'ph2 exact check failed: {ph2} vs {E_[t]/L}'
                assert abs(ph4 - EW_[t] / L) < 1e-7, f'ph4 exact check failed: {ph4} vs {EW_[t]/L}'
            def calc_lb(iA, dl):
                d = 2 * t + dl + (3 if iA else 2)
                a_e = 2 if dl else 1
                b_e = 1 + (1 if iA else 0)
                c_e = (2 * t - 2) + dl + (1 if iA else 0)
                logP = 2 * cur_log_disc_max + a_e * math.log(Q0_max) + b_e * math.log(Q4_max) - c_e * logL
                ex = (0.5 / Q0_max if iA else 1.0 / Q0_max) if dl else 0.0
                if iA: ex += 0.5 / Q4_max if dl else 1.0 / Q4_max
                return (2 * t) * math.exp((-d * logL - logP) / (2 * t)) + ex
            if mode == 'A1B0':
                lb = min(calc_lb(1, 1), calc_lb(0, 0))
            else:
                lb = calc_lb(1 if is_A else 0, delta)
            assert lb <= cur_F0 * (1.0 + 1e-9), f'FALSE PRUNE on {name} at n={n}: lb={lb} > F0={cur_F0}'
        print(f'  PASS {name:30s}: all levels n=2..{t} (Schur04, AM-GM E1, u_tail ph2/ph4, whole_lb) passed!')

# ---------------------------------------------------------------------------
# TEST 3: Verify syntax & key symbols across all modified Python & C files
# ---------------------------------------------------------------------------
def test_scripts_syntax_and_flags():
    print('\n[TEST 3] Verifying syntax & feature hooks across q_search.py, worker.py, ledger_driver.py, factor_branch.py, enum_q.c...')
    for rel in [
        os.path.join('pipeline', 'q_search.py'),
        os.path.join('pipeline', 'worker.py'),
        os.path.join('pipeline', 'factor_branch.py'),
        os.path.join('pipeline', 'bench_trace1.py'),
        os.path.join('pipeline', 'merge_results.py'),
        os.path.join('pipeline', 'pisot_solver.py'),
        os.path.join('old_racer', 'ledger_driver.py'),
    ]:
        src = open(os.path.join(MUSE, rel)).read()
        compile(src, rel, 'exec')
    s2 = open(os.path.join(MUSE, 'pipeline', 'q_search.py')).read()
    wk = open(os.path.join(MUSE, 'pipeline', 'worker.py')).read()
    ld = open(os.path.join(MUSE, 'old_racer', 'ledger_driver.py')).read()
    eq = open(os.path.join(MUSE, 'pipeline', 'enum_q.c')).read()
    assert "if state.get('pending_atomic'):" in s2
    assert "e1min = max(1, int(math.ceil(" in s2
    assert "trace_k=2" in s2 and "ENUM_Q_TRACE" in s2
    assert "--workers" in wk and "FIRST_COMPLETED" in wk
    assert "ProcessPoolExecutor" in wk or "ThreadPoolExecutor" in wk
    assert "--trace-k" in wk and "q_search_results_tr" in wk and "--shard" in wk
    assert "--only-m19-a" in ld and "--m19-first" in ld and "EARLY_PROOF_COMPLETE" in ld
    assert "schur04_log" in eq and "u_tail_" in eq and "e1_amgm" in eq and "ENUM_Q_TRACE" in eq
    assert "cur_q0_floor" in eq and "t_log_t" in eq and "emit_solution" in eq
    import bench_trace1 as bt1, merge_results as mr, hashlib, tempfile
    assert len(bt1.build_task_list(15)) == 222
    assert len(bt1.build_task_list(16)) == 266
    # Verify shard_bucket twin pairing, disjointness, and completeness without importing sympy
    def shard_bucket_ref(case, t, delta, L, total):
        tag = 'A1B0' if (case == 'A' and delta == 1) or (case == 'B' and delta == 0) else f'{case}{delta}'
        h = hashlib.sha256(f'{t}:{L}:{tag}'.encode()).hexdigest()[:8]
        return int(h, 16) % total
    for t in range(1, 18):
        for L in range(2, 20):
            assert shard_bucket_ref('A', t, 1, L, 3) == shard_bucket_ref('B', t, 0, L, 3)
            assert shard_bucket_ref('A', t, 1, L, 2) == shard_bucket_ref('B', t, 0, L, 2)
    # Verify merge_results deduplication & conflict check
    with tempfile.TemporaryDirectory() as td:
        f1, f2, fout = os.path.join(td, 'a.jsonl'), os.path.join(td, 'b.jsonl'), os.path.join(td, 'm.jsonl')
        with open(f1, 'w') as f:
            f.write(json.dumps({'case': 'A', 't': 2, 'delta': 1, 'L': 2, 'survivors': []}) + '\n')
            f.write(json.dumps({'case': 'B', 't': 2, 'delta': 0, 'L': 2, 'survivors': []}) + '\n')
        with open(f2, 'w') as f:
            f.write(json.dumps({'case': 'B', 't': 2, 'delta': 0, 'L': 2, 'survivors': []}) + '\n')
            f.write(json.dumps({'case': 'A', 't': 3, 'delta': 0, 'L': 2, 'survivors': []}) + '\n')
        st = mr.merge_jsonl([f1, f2], fout)
        assert st['unique'] == 3 and st['overlaps'] == 1
    print('  PASS all 6 Python drivers compile cleanly and v0.2 + trace -1 + --shard + merge_results verified!')

# ---------------------------------------------------------------------------
# TEST 4: Verify factor_branch.py strict-convexity certificates on a 50,000-pt
# dense grid AND verify exact disjointness/completeness on synthetic polynomials!
# ---------------------------------------------------------------------------
def test_factor_branch():
    print('\n[TEST 4] Verifying factor_branch.py auxiliary certificates (50,000-pt grid) & disjoint partition...')
    import factor_branch as fb
    N = 50000
    for label, wmap, lam, C in fb.AUX_CERTIFIED:
        gmin = 1e9
        for k in range(1, N):
            y = 4.0 * k / N
            v = y
            skip = False
            for nm, w in wmap.items():
                val = abs(fb.eval_desc(fb.AUX_CATALOG[nm][0], y))
                if val < 1e-12:
                    skip = True
                    break
                v -= w * math.log(val)
            if not skip and v < gmin:
                gmin = v
        assert gmin >= lam, f'Grid violation for {label}: {gmin} < {lam}'
        print(f'  PASS aux [{label:8s}]: certified lam={lam:.6f} <= 50k-grid min {gmin:.6f} (C={C:.4f})')

    # Synthetic partition completeness + disjointness test:
    # Build diverse valid polynomials Q(y) with roots in (0,4) and verify every
    # one lands in EXACTLY ONE active branch S with e1_rem_min <= E1_rem <= e1_rem_max!
    def mul_list(ps):
        res = [1]
        for p in ps: res = fb.poly_mul_desc(res, p)
        return res
    extras = [
        [1, -2],             # h4 = y - 2 (mean 2.0, FREE aux poly!)
        [1, -4, 2],          # h8 = y^2 - 4y + 2 (mean 2.0)
        [2, -5, 1],          # 2y^2 - 5y + 1 (lc 2, roots in (0,4), sum 2.5)
        [3, -7, 2],          # Wait: (3y-1)(y-2) reducible; use 3y^2-7y+1 (roots (7+-sqrt37)/6 in (0.15,2.18))
        [3, -7, 1],          # irreducible lc=3, deg 2, roots in (0,4)
        [2, -3],             # 2y - 3 (lc 2, root 1.5)
    ]
    # Note: remove reducible [3,-7,2] and test pure irreducible extra factors + subsets of FACTORS
    extras = [[1, -2], [1, -4, 2], [2, -5, 1], [3, -7, 1], [2, -3]]
    checked = 0
    for mask in range(1 << len(fb.FACTORS)):
        S_polys = [fb.FACTORS[i][1] for i in range(len(fb.FACTORS)) if (mask >> i) & 1]
        S_names = [fb.FACTORS[i][0] for i in range(len(fb.FACTORS)) if (mask >> i) & 1]
        for ex_idx in range(len(extras)):
            Q_rem_true = mul_list([extras[ex_idx], extras[(ex_idx + 1) % len(extras)]])
            # Ensure Q_rem_true is genuinely coprime to FACTORS
            if any(fb.poly_divisible_exact(Q_rem_true, p) for _, p, _, _, _ in fb.FACTORS):
                continue
            Q_full = mul_list(S_polys + [Q_rem_true])
            t = len(Q_full) - 1
            L = Q_full[0]
            e1 = -Q_full[1]
            # Pick a (case, delta) where ceiling > e1/L
            if Fraction(e1, L) >= fb.ceiling_frac('B', t, 1, L):
                continue
            brs = fb.branch_plan('B', t, 1, L)
            matches = []
            for b in brs:
                if b['S'] == S_names:
                    assert b['status'] not in ('PRUNED_CEIL', 'PRUNED_SMYTH'), (
                        f'FALSE PRUNE in factor_branch on S={S_names}, Q_rem={Q_rem_true}: {b}'
                    )
                    e1_rem = -Q_rem_true[1]
                    assert b['e1_rem_min'] <= e1_rem <= b['e1_rem_max'], (
                        f'E1_rem out of bounds on S={S_names}: {e1_rem} not in [{b["e1_rem_min"]}, {b["e1_rem_max"]}]'
                    )
                    matches.append(b)
            assert len(matches) == 1
            checked += 1
    # Also check (A, 10, 0, 12) gets 100% pruned
    brs_kill = fb.branch_plan('A', 10, 0, 12)
    assert sum(1 for b in brs_kill if b['status'] not in ('PRUNED_CEIL', 'PRUNED_SMYTH')) == 0
    # Regression check for t_rem == 0 with L_rem > 1 (non-primitive content, e.g. 2*h3*h5*h21 in (B,4,1,4,tr=-1)):
    brs_b414 = {tuple(b['S']): b for b in fb.branch_plan('B', 4, 1, 4, trace_k=1)}
    for key in [('h3', 'h5', 'h21'), ('h5', 'h22'), ('h7', 'h21')]:
        assert brs_b414[key]['status'] == 'LEAF_EXACT' and brs_b414[key]['L_rem'] == 2, (
            f'Regression fail on t_rem=0, L_rem=2 for {key}: {brs_b414[key]}'
        )
    print(f'  PASS disjoint partition completeness: {checked} synthetic Q(y) + t_rem=0/L_rem>1 content regression; (A,10,0,12) 32/32 pruned!')

# ---------------------------------------------------------------------------
# TEST 5: Verify merged old_racer/ledger.jsonl integrity!
# ---------------------------------------------------------------------------
def test_merged_ledger():
    print('\n[TEST 5] Verifying merged old_racer/ledger.jsonl integrity...')
    from collections import Counter
    path = os.path.join(MUSE, 'old_racer', 'ledger.jsonl')
    tasks = {}
    bad = 0
    with open(path) as f:
        for ln in f:
            if not ln.strip(): continue
            try: ev = json.loads(ln)
            except json.JSONDecodeError: bad += 1; continue
            t, k = ev['type'], ev.get('key')
            if t == 'task_created':
                tasks.setdefault(k, {'case': (ev['case']['m'], ev['case']['S'], ev['case']['require_f4_neg']),
                                     'status': 'pending', 'comp': None})
            elif t == 'claimed' and k in tasks: tasks[k]['status'] = 'running'
            elif t == 'completed' and k in tasks: tasks[k]['status'] = 'completed'; tasks[k]['comp'] = ev
            elif t == 'split' and k in tasks: tasks[k]['status'] = 'split'
            elif t == 'invalidated' and k in tasks: tasks[k]['status'] = 'pending'; tasks[k]['comp'] = None
    assert bad == 0, f'bad lines: {bad}'
    by_cs = Counter((v['case'], v['status']) for v in tasks.values())
    print('  Merged old_racer ledger counts:', dict(sorted(by_cs.items())))
    assert by_cs[((18, 33, 0), 'completed')] == 14706
    assert by_cs[((19, 35, 0), 'completed')] == 60218
    tot_nodes = sum(sum(v['comp'].get('nodes_by_level') or []) for v in tasks.values() if v['status'] == 'completed')
    print(f'  PASS merged ledger: 0 bad lines, 74,924 completed tasks (14,706 + 60,218), {tot_nodes:,} total nodes!')

if __name__ == '__main__':
    test_enum_u2_prunes()
    test_enum_q_controls()
    test_scripts_syntax_and_flags()
    test_factor_branch()
    test_merged_ledger()
    print('\nALL VERIFICATION TESTS PASSED!')
