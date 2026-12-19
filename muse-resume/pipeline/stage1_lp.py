#!/usr/bin/env python3
"""LP-bounded lattice enumeration for Stage-1 residue simplex.

Branch on parity-lattice coordinates; at each node solve LP (HiGHS via scipy)
maximizing t s.t. r_j(u) >= t for all orbits, plus AM-GM per-prime linear
constraints sum_{p-orbits} w_j r_j >= LB_p.  Prune only if optimal t < -1e-6
(slack >> float/coefficient error ~1e-12), so no feasible point is lost.
Coordinate ranges from LP min/max, widened by 1.  Leaves checked exactly
(mpmath r>0, integer P, resultants, Pisot roots) in stage1.check_point.
Checkpoint: stack of partial assignments serialized to JSON; resumable.
"""
import json, os, time
import numpy as np
from scipy.optimize import linprog
from stage1 import Case, check_point, write_progress, BASE

SLACK = 1e-6

class SimplexEnum:
    def __init__(self, case, use_amgm=True):
        self.use_amgm=use_amgm
        self.stats={'pruned_t_max':-1e100,'lp_infeasible':0,'amgm_rows':0}
        self.case = case
        n = len(case.free)
        self.n = n
        self.M = np.array([[float(case.form_coef[j][k]) for k in range(n)]
                           for j in range(len(case.labels))])
        self.c = np.array([float(x) for x in case.form_const])
        self.w = np.array(case.weights, dtype=float)
        self.F0 = float(self.w @ self.c)
        bounds = case.amgm_bounds()
        self.prime_rows = []
        for p in case.primes:
            idx = [j for j in range(len(case.labels)) if case.orbit_prime[j] == p]
            row = sum(case.weights[j] * self.M[j] for j in idx)
            const = sum(case.weights[j] * self.c[j] for j in idx)
            self.prime_rows.append((row, float(bounds[p]) - const))
        # variables x = (u_0..u_{n-1}, t); constraints r_j >= t  ->  -M u + t <= c
        A = np.hstack([-self.M, np.ones((len(case.labels), 1))])
        b = self.c.copy()
        # AMGM: -(row.u) <= -(LB-const)
        for row, rhs in (self.prime_rows if use_amgm else []):
            A = np.vstack([A, np.append(-row, 0.0)])
            b = np.append(b, -rhs + SLACK)
        self.A, self.b = A, b

    def lp(self, fixed, objective=None):
        """fixed: dict k->value. Returns (status, x, t_opt)."""
        bounds = []
        for k in range(self.n):
            if k in fixed:
                bounds.append((fixed[k], fixed[k]))
            else:
                bounds.append((None, None))
        bounds.append((None, 0.0))  # t<=0 cap (r sum fixed, t bounded anyway)
        obj = np.zeros(self.n + 1); obj[-1] = -1.0  # maximize t
        if objective is not None:
            obj = objective
        res = linprog(obj, A_ub=self.A, b_ub=self.b, bounds=bounds, method='highs')
        if not res.success:
            return ('infeasible', None, None)
        return ('ok', res.x, res.x[-1])

    def coord_range(self, fixed, k):
        lo = hi = None
        for sign in (1, -1):
            obj = np.zeros(self.n + 1); obj[k] = sign
            # keep t >= -SLACK via extra constraint handled by bounds on t
            bounds = [(fixed[i], fixed[i]) if i in fixed else (None, None)
                      for i in range(self.n)] + [(-SLACK, 0.0)]
            res = linprog(obj, A_ub=self.A, b_ub=self.b, bounds=bounds, method='highs')
            if not res.success:
                return None
            v = res.x[k]
            if sign == 1:
                lo = v
            else:
                hi = v
        return lo, hi

    def enumerate(self, time_budget=120, resume=True, log=print):
        case, n = self.case, self.n
        ckpt = os.path.join(BASE, f'stage1_lp_checkpoint_{case.name}.json')
        stack = [{}]  # partial assignments {k: value}
        points, nodes = [], 0
        if resume and os.path.exists(ckpt):
            try:
                ck = json.load(open(ckpt))
                if ck.get('case') == case.name and not ck.get('complete'):
                    stack = [{int(k): v for k, v in s.items()} for s in ck['stack']]
                    points, nodes = ck['points'], ck['nodes']
                    log(f"resumed {case.name}: stack={len(stack)} nodes={nodes} points={len(points)}")
            except Exception as e:
                log(f"checkpoint unreadable ({e}); fresh start")
        t0 = time.time()
        complete = False
        while stack:
            if time.time() - t0 > time_budget:
                break
            fixed = stack.pop()
            nodes += 1
            status, x, t_opt = self.lp(fixed)
            if status != 'ok':
                self.stats['lp_infeasible'] += 1
                continue
            if t_opt < -SLACK:
                self.stats['pruned_t_max'] = max(self.stats['pruned_t_max'], float(t_opt))
                continue
            if len(fixed) == n:
                u = [fixed[k] for k in range(n)]
                r = case.r_values(u)
                if all(v > 0 for v in r):
                    points.append(u)
                continue
            # choose unfixed coordinate with smallest LP range (parity steps)
            best = None
            for k in range(n):
                if k in fixed:
                    continue
                rng = self.coord_range(fixed, k)
                if rng is None:
                    best = None
                    break
                lo = int(np.ceil(rng[0] - 1e-6)); hi = int(np.floor(rng[1] + 1e-6))
                lo += (case.parity[k] - lo) & 1
                hi -= (hi - case.parity[k]) & 1
                if lo > hi:
                    best = None
                    break
                width = (hi - lo) // 2
                if best is None or width < best[0]:
                    best = (width, k, lo, hi)
                    if width == 0:
                        break
            if best is None:
                continue
            width, k, lo, hi = best
            # branch: push values in reverse order
            for v in range(hi, lo - 1, -2):
                nf = dict(fixed); nf[k] = v
                stack.append(nf)
            if nodes % 500 == 0:
                write_progress(f'stage1lp_{case.name}', time.time() - t0, nodes,
                               len(points), 0, f'stack={len(stack)}\n')
        else:
            complete = True
        if not stack:
            complete = True
        json.dump({'case': case.name, 'complete': complete,
                   'stack': [{str(k): v for k, v in s.items()} for s in stack],
                   'points': points, 'nodes': nodes}, open(ckpt, 'w'))
        return {'case': case.name, 'complete': complete, 'nodes': nodes,
                'points': points, 'F0': self.F0,
                'stack_remaining': len(stack), 'elapsed': time.time() - t0, 'stats': self.stats}

if __name__ == '__main__':
    import sys
    name = sys.argv[1] if len(sys.argv) > 1 else 'd37B'
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 60
    spec = {'d37B': (37, 'B', [2, 3, 5, 7, 11, 13]),
            'd38A': (38, 'A', [2, 3, 5, 7, 11, 13]),
            'd16A': (16, 'A', [2, 3, 5, 7])}[name]
    case = Case(name, *spec)
    enum = SimplexEnum(case)
    print(name, 'F0', enum.F0, 'free', case.free, 'parity', case.parity)
    out = enum.enumerate(time_budget=budget, resume=False)
    print({k: v for k, v in out.items() if k != 'points'})
    for u in out['points']:
        print('point u=', u)
        print(check_point(case, u))
