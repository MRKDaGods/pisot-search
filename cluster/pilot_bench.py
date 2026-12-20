#!/usr/bin/env python3
"""CPU Cluster Pilot & Scalability Benchmark for the Pisot Trace -2 Pipeline.

Measures both:
  1. Pure C (`enum_q`) multi-core weak & strong scaling (nodes/sec/core, speedup,
     efficiency) on fixed, reproducible Stage-2 subtasks.
  2. End-to-end `worker.py` multi-core scaling on the isolated trace -1 (D(1)=16)
     full benchmark (writes only to a temporary directory; zero impact on trace -2).

Usage:
  python3 cluster/pilot_bench.py
  python3 cluster/pilot_bench.py --cores 1,2,4,8,16
  python3 cluster/pilot_bench.py --cores 1,4,16,32 --skip-worker
"""
import argparse
import concurrent.futures
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE_DIR = os.path.join(ROOT, 'muse-resume', 'pipeline')
ENUM_Q = os.path.join(PIPE_DIR, 'enum_q')
WORKER_PY = os.path.join(PIPE_DIR, 'worker.py')
OUT_DIR = os.path.join(ROOT, 'cluster', 'pilot_results')


def _parse_enum_stderr(stderr_text):
    m_nodes = re.search(r'nodes_total=(\d+)', stderr_text)
    m_sols = re.search(r'solutions=(\d+)', stderr_text)
    return (int(m_nodes.group(1)) if m_nodes else 0,
            int(m_sols.group(1)) if m_sols else 0)


def _run_enum_unit(args, mode):
    env = os.environ.copy()
    env['ENUM_Q_MODE'] = mode
    env['ENUM_Q_TRACE'] = '2'
    t0 = time.perf_counter()
    proc = subprocess.run(
        [ENUM_Q] + [str(a) for a in args],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        check=True,
    )
    dt = time.perf_counter() - t0
    nodes, sols = _parse_enum_stderr(proc.stderr)
    return {'elapsed': dt, 'nodes': nodes, 'solutions': sols}


def bench_c_weak_scaling(core_counts, t=8, L=4, ceil_num=13, ceil_den=1, mode='B1'):
    """Weak scaling: run `k` identical independent enum_q jobs on `k` cores concurrently."""
    results = []
    base_nps = None
    for k in core_counts:
        t0 = time.perf_counter()
        with concurrent.futures.ThreadPoolExecutor(max_workers=k) as ex:
            futs = [ex.submit(_run_enum_unit, [t, L, ceil_num, ceil_den], mode)
                    for _ in range(k)]
            runs = [f.result() for f in futs]
        wall = time.perf_counter() - t0
        tot_nodes = sum(r['nodes'] for r in runs)
        nps_total = tot_nodes / wall if wall > 0 else 0.0
        nps_per_core = nps_total / k
        if base_nps is None:
            base_nps = nps_per_core
        eff = (nps_per_core / base_nps) * 100.0 if base_nps > 0 else 0.0
        results.append({
            'cores': k,
            'wall_sec': round(wall, 3),
            'total_nodes': tot_nodes,
            'nodes_per_sec_total': round(nps_total, 1),
            'nodes_per_sec_per_core': round(nps_per_core, 1),
            'weak_efficiency_pct': round(eff, 1),
        })
        print(f"  [C weak  k={k:3d}] wall={wall:6.2f}s | {nps_total/1e6:7.2f}M nodes/s "
              f"({nps_per_core/1e6:5.2f}M/core) | eff={eff:5.1f}%", flush=True)
    return results


def bench_worker_strong_scaling(core_counts):
    """Strong scaling: full isolated trace -1 (D(1)=16, 222 tasks) via worker.py."""
    results = []
    base_wall = None
    for k in core_counts:
        tmp_dir = tempfile.mkdtemp(prefix=f'pisot_pilot_tr1_k{k}_')
        res_file = os.path.join(tmp_dir, 'tr1.jsonl')
        try:
            t0 = time.perf_counter()
            cmd = [
                sys.executable, WORKER_PY,
                '--trace-k', '1',
                '--caps-mode', 'none',
                '--workers', str(k),
                '--window', str(max(k + 2, 4)),
                '--sub-timeout', '120',
                '--results-file', res_file,
            ]
            subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                           text=True, check=True)
            wall = time.perf_counter() - t0
            rows = [json.loads(l) for l in open(res_file) if l.strip()]
            tot_surv = sum(len(r.get('survivors', [])) for r in rows)
            if base_wall is None:
                base_wall = wall
            speedup = base_wall / wall if wall > 0 else 0.0
            eff = (speedup / k) * 100.0
            results.append({
                'cores': k,
                'wall_sec': round(wall, 3),
                'tasks_done': len(rows),
                'survivors': tot_surv,
                'speedup': round(speedup, 2),
                'strong_efficiency_pct': round(eff, 1),
            })
            print(f"  [Worker  k={k:3d}] wall={wall:6.2f}s | tasks={len(rows)} surv={tot_surv} "
                  f"| speedup={speedup:5.2f}x | eff={eff:5.1f}%", flush=True)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)
            # Clean isolated tr1 checkpoint created by worker.py
            tr1_ckpt = os.path.join(PIPE_DIR, 'q_search_checkpoint_tr1')
            if os.path.isdir(tr1_ckpt):
                shutil.rmtree(tr1_ckpt, ignore_errors=True)
    return results


def default_core_schedule():
    n = os.cpu_count() or 4
    sched = []
    c = 1
    while c < n:
        sched.append(c)
        c *= 2
    if n not in sched:
        sched.append(n)
    return sched


def _fmt_duration(seconds):
    if seconds < 60:
        return f'{seconds:.1f}s'
    if seconds < 3600:
        return f'{seconds / 60:.1f}m'
    if seconds < 86400:
        return f'{seconds / 3600:.1f}h'
    days = seconds / 86400.0
    if days < 365.25:
        return f'{days:.1f}d'
    years = days / 365.25
    if years < 1e4:
        return f'{years:.1f}yr'
    return f'{years:.2e}yr'


def _fmt_sci(n):
    if n >= 1e12:
        return f'{n:.2e}'
    if n >= 1e9:
        return f'{n / 1e9:.1f}B'
    if n >= 1e6:
        return f'{n / 1e6:.1f}M'
    return f'{n:,.0f}'


def _fmt_usd(dollars):
    if dollars < 0.01:
        return '<$0.01'
    if dollars < 100:
        return f'${dollars:,.2f}'
    if dollars < 1e6:
        return f'${dollars:,.0f}'
    return f'${dollars:.2e}'


def build_trace2_clearance_table(nps_per_core_at_tref, t_ref, cluster_cores,
                                 parallel_eff=0.90, growth_mid=12.0,
                                 growth_lo=10.0, growth_hi=15.0,
                                 cost_per_core_hr=None, measured_high_t=None):
    """Estimate wall time, CPU core-hours, and USD cost to clear each t=10..17 for trace -2 (v0.4.1, caps_mode=certified).

    Anchors (pure v0.4 / v0.4.1 measured):
      - t=10 (measured complete, 33/33 tasks): ~1.8e9 nodes (25 pure-v0.4 tasks = 1.36B + 8 resumed ~0.45B)
      - t>=11: geometric extrapolation by growth_mid (default 12x/t, band [10x, 15x] matching Fable v0.4 measurements
        of 6x at L=2, 9x at L=3, 14x at L=4, weighted by the L=4..6 peak).
    If `measured_high_t` is provided, uses directly measured nodes/sec/core at high t instead of O(t^2) guesswork.
    """
    rows = []
    nodes_t10_lo = 1.0e9
    nodes_t10_mid = 1.3e9
    nodes_t10_hi = 1.6e9
    rate_spot = 0.010
    rate_ondemand = 0.035

    ht_map = {r['t']: r['nodes_per_sec_per_core'] for r in (measured_high_t or [])}
    ht_avg = (sum(ht_map.values()) / len(ht_map)) if ht_map else None

    for t in range(10, 18):
        if t == 10:
            n_lo, n_mid, n_hi = nodes_t10_lo, nodes_t10_mid, nodes_t10_hi
            basis = 'measured v0.4 (33/33 done)'
        else:
            p = t - 10
            n_lo = nodes_t10_lo * (growth_lo ** p)
            n_mid = nodes_t10_mid * (growth_mid ** p)
            n_hi = nodes_t10_hi * (growth_hi ** p)
            basis = f'extrap v0.4 ({growth_lo:.0f}-{growth_hi:.0f}x/t)'

        if t in ht_map:
            nps_core_t = ht_map[t]
        elif ht_avg is not None and t >= 11:
            # Interpolate smoothly from measured t_ref to measured high-t average
            frac = min(1.0, max(0.0, (t - t_ref) / max(15 - t_ref, 1)))
            nps_core_t = nps_per_core_at_tref * (1.0 - frac) + ht_avg * frac
        else:
            nps_core_t = max(nps_per_core_at_tref * (float(t_ref) / float(t)), 1.0)
        eff_cluster_nps = nps_core_t * cluster_cores * parallel_eff

        core_hrs_mid = (n_mid / nps_core_t) / 3600.0
        billable_core_hrs_mid = core_hrs_mid / parallel_eff
        wall_lo = n_lo / eff_cluster_nps
        wall_mid = n_mid / eff_cluster_nps
        wall_hi = n_hi / eff_cluster_nps

        if cost_per_core_hr is not None:
            usd_lo = (n_lo / eff_cluster_nps) * cluster_cores / 3600.0 * cost_per_core_hr
            usd_mid = billable_core_hrs_mid * cost_per_core_hr
            usd_hi = (n_hi / eff_cluster_nps) * cluster_cores / 3600.0 * cost_per_core_hr
            cost_str = f'{_fmt_usd(usd_mid)} ({_fmt_usd(usd_lo)}..{_fmt_usd(usd_hi)})'
            cost_dict = {
                'rate_per_core_hr': cost_per_core_hr,
                'est_usd_lo': round(usd_lo, 2),
                'est_usd_mid': round(usd_mid, 2),
                'est_usd_hi': round(usd_hi, 2),
            }
        else:
            usd_spot = billable_core_hrs_mid * rate_spot
            usd_od = billable_core_hrs_mid * rate_ondemand
            cost_str = f'{_fmt_usd(usd_spot)} .. {_fmt_usd(usd_od)}'
            cost_dict = {
                'spot_rate_per_core_hr': rate_spot,
                'ondemand_rate_per_core_hr': rate_ondemand,
                'est_usd_spot_mid': round(usd_spot, 2),
                'est_usd_ondemand_mid': round(usd_od, 2),
            }

        rows.append({
            't': t,
            'degrees': f'{2*t+2}-{2*t+4}',
            'basis': basis,
            'est_nodes_lo': n_lo,
            'est_nodes_mid': n_mid,
            'est_nodes_hi': n_hi,
            'est_nps_per_core': round(nps_core_t, 1),
            'core_hours_mid': core_hrs_mid,
            'billable_core_hours_mid': billable_core_hrs_mid,
            'wall_sec_lo': wall_lo,
            'wall_sec_mid': wall_mid,
            'wall_sec_hi': wall_hi,
            'wall_human_mid': _fmt_duration(wall_mid),
            'wall_human_range': f'{_fmt_duration(wall_lo)} .. {_fmt_duration(wall_hi)}',
            'cost_human': cost_str,
            'cost': cost_dict,
        })
    return rows


def _run_enum_timed(t, L, ceil_num, ceil_den, mode, sample_sec):
    """Run enum_q for up to sample_sec seconds (using a high max_nodes cap or timeout)
    to measure raw sustained nodes/sec at high t (e.g. t=15,16,17)."""
    env = os.environ.copy()
    env['ENUM_Q_MODE'] = mode
    env['ENUM_Q_TRACE'] = '2'
    # Start near the empirical sweet spot E1 (around F0 ~ 1.0) so enum_q immediately enters dense tree
    # For B1: a1 = 2*t*L - E1 + L, F0 = 2*a1/L^2 - 4/L - 1 = 1.0 => E1 = (2*t + 1)*L - L^2 - 2*L
    e1_target = max(1, (2 * t + 1) * L - L * L - 2 * L)
    args = [ENUM_Q, str(t), str(L), str(ceil_num), str(ceil_den),
            str(e1_target), str(e1_target), '1', '0', '1', '0']
    t0 = time.perf_counter()
    # Use `timeout -s INT`? enum_q only prints stderr on clean exit; so run with max_nodes calibrated
    # via a quick 2-second probe first, or pass max_nodes directly.
    proc = subprocess.Popen(args, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                            text=True, env=env)
    try:
        _, stderr = proc.communicate(timeout=sample_sec)
        dt = time.perf_counter() - t0
        nodes, sols = _parse_enum_stderr(stderr)
        return {'elapsed': dt, 'nodes': nodes, 'solutions': sols, 'timed_out': False}
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.communicate()
        return {'elapsed': sample_sec, 'nodes': 0, 'solutions': 0, 'timed_out': True}


def bench_high_t_sample(t_list, cores, sample_sec=45, L=2):
    """Directly measure nodes/sec/core at high t (e.g. t=15,16,17) using calibrated max_nodes caps."""
    results = []
    for t in t_list:
        # Case B, delta=1: d = 2t + 3, ceiling = (4t - 2 - L) / 2
        ceil_num = 4 * t - 2 - L
        ceil_den = 2
        # Quick 1-core calibration with max_nodes=200_000 (note: enum_q stops when ANY single
        # level hits max_nodes, so nodes_total can be ~3-5x larger than max_nodes).
        env = os.environ.copy()
        env['ENUM_Q_MODE'] = 'B1'
        env['ENUM_Q_TRACE'] = '2'
        cal_nodes = 200_000
        t0 = time.perf_counter()
        p = subprocess.run([ENUM_Q, str(t), str(L), str(ceil_num), str(ceil_den), str(cal_nodes)],
                           stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, env=env)
        dt_cal = max(time.perf_counter() - t0, 1e-3)
        # Scale cal_nodes directly by (sample_sec / dt_cal) — automatically accounts for nodes_total/max_nodes ratio!
        target_max_nodes = max(100_000, int(cal_nodes * (sample_sec / dt_cal) * 0.85))

        t1 = time.perf_counter()
        def _one(_):
            tt = time.perf_counter()
            pp = subprocess.run([ENUM_Q, str(t), str(L), str(ceil_num), str(ceil_den), str(target_max_nodes)],
                                stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, env=env)
            nn, ss = _parse_enum_stderr(pp.stderr)
            return {'elapsed': time.perf_counter() - tt, 'nodes': nn, 'solutions': ss}

        with concurrent.futures.ThreadPoolExecutor(max_workers=cores) as ex:
            runs = list(ex.map(_one, range(cores)))
        wall = max(time.perf_counter() - t1, 1e-3)
        tot_nodes = sum(r['nodes'] for r in runs)
        nps_tot = tot_nodes / wall
        nps_core = nps_tot / cores
        results.append({
            't': t,
            'degrees': f'{2*t+2}-{2*t+4}',
            'L': L,
            'cores': cores,
            'wall_sec': round(wall, 2),
            'total_nodes': tot_nodes,
            'nodes_per_sec_total': round(nps_tot, 1),
            'nodes_per_sec_per_core': round(nps_core, 1),
        })
        print(f"  [High-t  t={t:2d} (d={2*t+2}-{2*t+4}) k={cores:3d}] wall={wall:6.1f}s | "
              f"{nps_tot/1e6:7.2f}M nodes/s ({nps_core/1e6:5.2f}M/core) | nodes={tot_nodes:,}", flush=True)
    return results


def main():
    ap = argparse.ArgumentParser(description='CPU cluster scalability pilot benchmark')
    ap.add_argument('--cores', type=str, default='',
                    help='comma-separated core counts (e.g. 1,4,16,48,96); default powers of 2 up to nproc')
    ap.add_argument('--cluster-cores', type=int, default=0,
                    help='target total CPU cores in cluster for per-t clearance estimates (default: max tested cores)')
    ap.add_argument('--growth', type=float, default=12.0,
                    help='midpoint per-t node growth factor for t>=11 extrapolation (default 12.0 for v0.4)')
    ap.add_argument('--cost-per-core-hour', type=float, default=None,
                    help='exact USD per CPU core-hour on your cluster (default: shows Spot $0.012 .. On-Demand $0.035 range)')
    ap.add_argument('--high-t-sample', type=str, default='',
                    help='comma-separated high t values to sample directly (e.g. 15,16,17 for d=32..37)')
    ap.add_argument('--sample-sec', type=int, default=45,
                    help='target duration in seconds per high-t sample (default 45)')
    ap.add_argument('--skip-worker', action='store_true',
                    help='only run the pure C enum_q weak-scaling benchmark')
    ap.add_argument('--t', type=int, default=8, help='enum_q half-degree t for C weak scaling (default 8)')
    ap.add_argument('--L', type=int, default=4, help='enum_q leading coeff L for C weak scaling (default 4)')
    args = ap.parse_args()

    if not os.path.exists(ENUM_Q):
        raise SystemExit(
            f'ERROR: {ENUM_Q} not found. Build it first with:\n'
            f'  bash cluster/build_linux.sh'
        )

    core_counts = ([int(x.strip()) for x in args.cores.split(',') if x.strip()]
                   if args.cores else default_core_schedule())

    host_info = {
        'hostname': platform.node(),
        'platform': platform.platform(),
        'processor': platform.processor(),
        'cpu_count': os.cpu_count(),
        'python': platform.python_version(),
        'timestamp': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
    }
    print('=== Pisot CPU Cluster Pilot Benchmark ===')
    print(f"Host: {host_info['hostname']} | CPUs: {host_info['cpu_count']} | Cores sweep: {core_counts}")

    print(f'\n1) Pure C enum_q weak scaling (B{args.t} d1 L{args.L}, mode=B1):')
    c_weak = bench_c_weak_scaling(core_counts, t=args.t, L=args.L)

    w_strong = []
    if not args.skip_worker:
        print('\n2) End-to-end worker.py strong scaling (isolated trace -1, D(1)=16, 222 tasks):')
        w_strong = bench_worker_strong_scaling(core_counts)

    high_t_results = []
    if args.high_t_sample:
        ht_list = [int(x.strip()) for x in args.high_t_sample.split(',') if x.strip()]
        ht_cores = core_counts[-1] if core_counts else (os.cpu_count() or 4)
        print(f'\n3) Direct high-t throughput sample (t={ht_list}, k={ht_cores} cores, ~{args.sample_sec}s each):')
        high_t_results = bench_high_t_sample(ht_list, cores=ht_cores, sample_sec=args.sample_sec)

    os.makedirs(OUT_DIR, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    out_json = os.path.join(OUT_DIR, f'pilot_{stamp}.json')

    clearance_table = []
    target_cores = args.cluster_cores or (c_weak[-1]['cores'] if c_weak else (os.cpu_count() or 1))
    if c_weak:
        best = c_weak[-1]
        nps_core = best['nodes_per_sec_per_core']
        eff_frac = max(0.5, min(1.0, best['weak_efficiency_pct'] / 100.0))
        clearance_table = build_trace2_clearance_table(
            nps_core, t_ref=args.t, cluster_cores=target_cores,
            parallel_eff=eff_frac, growth_mid=args.growth,
            growth_lo=max(8.0, args.growth * 0.83),
            growth_hi=args.growth * 1.25,
            cost_per_core_hr=args.cost_per_core_hour,
            measured_high_t=high_t_results,
        )

        cost_hdr = (f'USD @ ${args.cost_per_core_hour:.3f}/c-h'
                    if args.cost_per_core_hour is not None else 'Est. USD (Spot..OD)')
        print(f'\n=== Trace -2 Per-t Clearance & Cost Estimate ({target_cores} CPU cores, v0.4.1, caps_mode=certified) ===')
        print(f"Measured @ t={args.t}: {best['nodes_per_sec_total']/1e6:.2f}M nodes/s "
              f"({nps_core/1e6:.2f}M/core, weak eff={best['weak_efficiency_pct']:.1f}%)")
        print(f"{'t':>3s} | {'deg d':>6s} | {'Est. Nodes':>10s} | {'Core-Hrs':>10s} | "
              f"{'Wall @ ' + str(target_cores) + 'c':>12s} | {cost_hdr:>22s} | Basis")
        print('-' * 108)
        for row in clearance_table:
            ch = row['billable_core_hours_mid']
            ch_s = f'{ch:,.1f}' if ch < 1e6 else f'{ch:.2e}'
            print(f"{row['t']:3d} | {row['degrees']:>6s} | {_fmt_sci(row['est_nodes_mid']):>10s} | "
                  f"{ch_s:>10s} | {row['wall_human_mid']:>12s} | {row['cost_human']:>22s} | {row['basis']}")

    payload = {
        'host': host_info,
        'c_weak_scaling': c_weak,
        'worker_strong_scaling': w_strong,
        'high_t_sample': high_t_results,
        'trace2_clearance_estimate': {
            'target_cluster_cores': target_cores,
            'growth_factor_mid': args.growth,
            't_ref': args.t,
            'rows': clearance_table,
        },
    }
    with open(out_json, 'w') as f:
        json.dump(payload, f, indent=2)
    print(f'\nSaved full JSON report to: {out_json}')


if __name__ == '__main__':
    main()
