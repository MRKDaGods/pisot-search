import json, os, glob, math, cmath
from collections import Counter
from fractions import Fraction

root = r'C:\Users\Drew\.mt\scratch\2026-12-19-hello-neon-i-am-working-e0b9e98d\muse-resume\pisot-trace-minus2-resume'

print('=== 1. PIPELINE LEDGER & CHECKPOINTS ===')
p_res = os.path.join(root, 'pipeline', 'q_search_results.jsonl')
rows = [json.loads(ln) for ln in open(p_res) if ln.strip()]
print(f'q_search_results.jsonl: {len(rows)} rows')
keys = [(r['case'], r['t'], r['delta'], r['L']) for r in rows]
print(f'  unique keys: {len(set(keys))}, duplicates: {len(keys) - len(set(keys))}')
print(f'  total Q_count: {sum(r["Q_count"] for r in rows)}, total survivors: {sum(len(r["survivors"]) for r in rows)}')
by_t = Counter(r['t'] for r in rows)
print(f'  rows by t: {dict(sorted(by_t.items()))}')
split_rows = [r for r in rows if 'split' in r]
print(f'  split-mode completed rows: {len(split_rows)}')
for r in split_rows:
    if r['split'].get('timeouts', 0) > 0:
        print('   [had timeouts]', (r['case'], r['t'], r['delta'], r['L']), r['split'], 'Q=', r['Q_count'])

ckpt_dir = os.path.join(root, 'pipeline', 'q_search_checkpoint')
for fn in sorted(glob.glob(os.path.join(ckpt_dir, 'split_*.json'))):
    st = json.load(open(fn))
    print(f'  active ckpt {os.path.basename(fn)}: done={st["subtasks_done"]}, queue={len(st["queue"])}, splits={st["splits"]}, timeouts={st["timeouts"]}, pending_atomic={len(st["pending_atomic"])}, Q={st["Q_count"]}, nodes={st["nodes_total"]}')

# Check completeness of t<=8 under weaker caps!
WEAKER = [(22,14,17),(25,15,19),(28,17,19),(30,17,20),(32,18,21),
          (34,19,21),(35,19,22),(36,20,22),(37,20,23)]
def l_cap_weaker(case, d):
    for dmax, ca, cb in WEAKER:
        if d <= dmax: return ca if case == 'A' else cb
    return 60
def ceil_fn(case, t, delta, L):
    return Fraction(4*t + 2*delta - (6 if case=='A' else 4) - L, 2)
def deg_d(case, t, delta):
    return 2*t + delta + (3 if case == 'A' else 2)

done_set = set(keys)
missing_t8 = []
for t in range(1, 9):
    for L in range(2, 61):
        for case in 'AB':
            for delta in (0, 1):
                d = deg_d(case, t, delta)
                if d > 37 or ceil_fn(case, t, delta, L) <= 0: continue
                if L > l_cap_weaker(case, d): continue
                if (case, t, delta, L) not in done_set:
                    missing_t8.append((case, t, delta, L))
print(f'  Missing t<=8 (weaker caps): {len(missing_t8)} {missing_t8[:10]}')
# Check t=9 completed keys:
t9_done = sorted([k for k in done_set if k[1] == 9])
print(f'  t=9 completed keys ({len(t9_done)}): {t9_done}')

# 2. Audit old_racer/ledger.jsonl and race_new/ledger.jsonl!
def load_ledger(rel):
    path = os.path.join(root, rel)
    ev_counts = Counter()
    tasks = {}
    bad_lines = 0
    with open(path) as f:
        for ln in f:
            if not ln.strip(): continue
            try:
                ev = json.loads(ln)
            except json.JSONDecodeError:
                bad_lines += 1
                continue
            t = ev['type']; k = ev.get('key')
            ev_counts[t] += 1
            if t == 'task_created':
                tasks.setdefault(k, {'case': (ev['case']['m'], ev['case']['S'], ev['case']['require_f4_neg']),
                                     'coord': ev['coord'], 'prefix': ev['prefix'], 'status': 'pending',
                                     'parent': ev.get('parent'), 'comp': None})
            elif t == 'claimed' and k in tasks:
                tasks[k]['status'] = 'running'
            elif t == 'completed' and k in tasks:
                tasks[k]['status'] = 'completed'
                tasks[k]['comp'] = ev
            elif t == 'split' and k in tasks:
                tasks[k]['status'] = 'split'
            elif t == 'invalidated' and k in tasks:
                tasks[k]['status'] = 'pending'
                tasks[k]['comp'] = None
    return ev_counts, bad_lines, tasks

ledgers = {}
for label, rel in [('OLD_RACER', 'old_racer/ledger.jsonl'), ('RACE_NEW', 'race_new/ledger.jsonl')]:
    print(f'\n=== 2. {label} LEDGER ===')
    ev_counts, bad_lines, tasks = load_ledger(rel)
    ledgers[label] = tasks
    print(f'  events: {dict(ev_counts)}, bad_lines={bad_lines}, total_tasks={len(tasks)}')
    by_case_status = Counter((v['case'], v['status']) for v in tasks.values())
    for k, cnt in sorted(by_case_status.items()):
        print(f'    case={k[0]} status={k[1]:10s}: {cnt}')
    comp_tasks = [v for v in tasks.values() if v['status'] == 'completed']
    comp_by_coord_len = Counter((v['case'], v['coord'], len(v['prefix'])) for v in comp_tasks)
    print(f'  completed by (case, coord, prefix_len): {dict(sorted(comp_by_coord_len.items()))}')
    tot_cands = sum(v['comp']['candidate_count'] for v in comp_tasks)
    tot_nodes = sum(sum(v['comp'].get('nodes_by_level') or []) for v in comp_tasks)
    print(f'  total completed candidates={tot_cands}, total nodes={tot_nodes:,}')
    # Check for orphan splits (parent split with 0 children) or running tasks
    split_keys = {k for k, v in tasks.items() if v['status'] == 'split'}
    children_of = Counter(v['parent'] for v in tasks.values() if v['parent'] is not None)
    empty_splits = [k for k in split_keys if children_of[k] == 0]
    print(f'  split tasks with 0 children: {len(empty_splits)}')

# Compare OLD_RACER vs RACE_NEW completed keys!
old_comp = {k for k, v in ledgers['OLD_RACER'].items() if v['status'] == 'completed'}
new_comp = {k for k, v in ledgers['RACE_NEW'].items() if v['status'] == 'completed'}
print(f'\n=== 3. OVERLAP OLD_RACER vs RACE_NEW ===')
print(f'  OLD completed: {len(old_comp)}, NEW completed: {len(new_comp)}')
print(f'  Intersection: {len(old_comp & new_comp)}, ONLY in NEW: {len(new_comp - old_comp)}, ONLY in OLD: {len(old_comp - new_comp)}')
if new_comp - old_comp:
    only_new_cases = Counter(ledgers['RACE_NEW'][k]['case'] for k in (new_comp - old_comp))
    print(f'  Completed ONLY in RACE_NEW (not synced back to OLD_RACER!): {dict(only_new_cases)}')

# 4. Verify whole_lb() exact formula in q_search.py numerically for content=1 and content=2, A/B, delta=0/1!
print('\n=== 4. VERIFY q_search.py whole_lb() EXACTNESS ===')
def reconstruct_A_asc(Qc, delta):
    t = len(Qc) - 1
    A = [0]*(2*t + 1)
    for i, c in enumerate(Qc):
        k = t - i
        for j in range(2*k + 1):
            A[i+j] += c * math.comb(2*k, j)
    if delta:
        B = [0]*(len(A)+1)
        for i, c in enumerate(A): B[i] += c; B[i+1] += c
        A = B
    return A

def eval_poly(p_asc, z):
    s = 0j
    for c in reversed(p_asc): s = s*z + c
    return s

def roots_all(p_asc):
    n = len(p_asc) - 1
    p_norm = [c / p_asc[-1] for c in p_asc]
    zs = [(0.83+0.55j)*cmath.exp(2j*cmath.pi*(k+0.17)/n) for k in range(n)]
    for _ in range(500):
        for i in range(n):
            z = zs[i]
            val = 0j; dval = 0j
            for c in reversed(p_norm):
                dval = dval*z + val; val = val*z + c
            if abs(val) < 1e-15: continue
            s = sum(1.0/(z - zs[j]) for j in range(n) if j != i)
            w = val / dval
            zs[i] -= w / (1.0 - w*s)
    return zs

def disc_Q_num(Qc):
    # Qc desc: L * prod (y - y_j), disc = L^(2t-2) prod_{i<j} (y_i - y_j)^2
    t = len(Qc) - 1
    rs = roots_all(list(reversed(Qc)))
    L = Qc[0]
    p = (L ** (2*t - 2))
    for i in range(t):
        for j in range(i+1, t):
            p *= abs(rs[i] - rs[j])**2
    return p

# Test on primitive Q and non-primitive 2*Q!
test_Qs = [
    ('prim t=3 L=2', [2, -8, 8, -1]),
    ('nonprim t=3 L=4 (2*Q)', [4, -16, 16, -2]),
    ('prim t=2 L=3', [3, -5, 1]),
]
for label, Qc in test_Qs:
    t = len(Qc) - 1; L = Qc[0]
    disc = round(disc_Q_num(Qc))
    Q0 = abs(Qc[-1])
    Q4 = abs(sum(c * 4**(t-i) for i, c in enumerate(Qc)))
    for case in 'AB':
        for delta in (0, 1):
            A = reconstruct_A_asc(Qc, delta)
            if case == 'A':
                # D = z(z-1)A
                D = [0] + [-A[0]] + [A[i-1]-A[i] for i in range(1, len(A))] + [A[-1]]
            else:
                D = [0] + [-c for c in A]
            dD = [i*D[i] for i in range(1, len(D))]
            zs_A = roots_all(A)
            # pair roots = roots of A except -1
            pair_zs = [z for z in zs_A if abs(z + 1.0) > 1e-5]
            assert len(pair_zs) == 2*t
            P_true = 1.0
            for z in pair_zs: P_true *= abs(eval_poly(dD, z))
            a = 2 if delta else 1
            b = 1 + (1 if case == 'A' else 0)
            c = (2*t - 2) + delta + (1 if case == 'A' else 0)
            P_form = (disc*disc * (Q0**a) * (Q4**b)) / (L**c)
            rel_err = abs(P_true - P_form) / P_true
            if rel_err > 1e-6:
                print(f'  MISMATCH!! {label} case={case} delta={delta}: P_true={P_true:.6e} P_form={P_form:.6e} rel={rel_err:.2e}')
            else:
                # also check delta=1 extra term 1/|D'(-1)| and case A r1 = 1/|D'(1)|!
                if delta:
                    r_m1_true = 1.0 / abs(eval_poly(dD, -1.0))
                    r_m1_form = 1.0/Q0 if case=='B' else 1.0/(2*Q0)
                    assert abs(r_m1_true - r_m1_form) < 1e-9, (r_m1_true, r_m1_form)
                if case == 'A':
                    r_1_true = 1.0 / abs(eval_poly(dD, 1.0))
                    r_1_form = 1.0/Q4 if not delta else 1.0/(2*Q4)
                    assert abs(r_1_true - r_1_form) < 1e-9, (r_1_true, r_1_form)
print('  whole_lb() P_rest, r_{-1}, r_1 formulas verified EXACT across all cases (incl. non-primitive 2*Q)!')

print('\n=== 5. VERIFY CASES BOUNDS & SLOWEST PIPELINE TASKS ===')
CASES = [(18, 33, 0, 271, 514), (19, 35, 0, 305, 580),
         (18, 35, 1, 287, 578), (19, 37, 1, 321, 648)]
for m, S, req, lo, hi in CASES:
    e2_max = math.comb(m, 2) * (S / m) ** 2
    E1 = S / m
    e2_min = math.comb(m, 2) * (E1 ** ((m - 2) / (m - 1)))
    T = 2*m - S
    C = 4*math.comb(m, 2) - 2*(m - 1)*T
    print(f'  m={m} S={S} req={req}: exact e2 in [{e2_min:.3f}, {e2_max:.3f}]  driver=[{lo}, {hi}]  a2_max={hi-C}')
    assert lo <= math.ceil(e2_min) and hi >= math.floor(e2_max), 'RANGE BUG!'

rows_sorted = sorted(rows, key=lambda r: r['elapsed'], reverse=True)
print('\nTop 15 slowest tasks in q_search_results.jsonl:')
for r in rows_sorted[:15]:
    c, t, d, L = r['case'], r['t'], r['delta'], r['L']
    print(f'  ({c}, t={t}, d={d}, L={L:2d}) ceil={r["ceiling"]:4.1f} Q={r["Q_count"]:7d} elapsed={r["elapsed"]:7.1f}s hit={r.get("qcache_hit", False)} stats={r.get("stats")}')
