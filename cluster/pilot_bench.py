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
            tr1_ckpt = os.path.join(PIPE_DIR, 'stage2_checkpoint_tr1')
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


def main():
    ap = argparse.ArgumentParser(description='CPU cluster scalability pilot benchmark')
    ap.add_argument('--cores', type=str, default='',
                    help='comma-separated core counts (e.g. 1,2,4,8,16); default powers of 2 up to nproc')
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

    os.makedirs(OUT_DIR, exist_ok=True)
    stamp = time.strftime('%Y%m%d_%H%M%S')
    out_json = os.path.join(OUT_DIR, f'pilot_{stamp}.json')
    payload = {'host': host_info, 'c_weak_scaling': c_weak, 'worker_strong_scaling': w_strong}
    with open(out_json, 'w') as f:
        json.dump(payload, f, indent=2)

    # Throughput extrapolation for t=10 (~50B nodes estimated across all 33 tasks)
    if c_weak:
        best = c_weak[-1]
        nps_core = best['nodes_per_sec_per_core']
        core_hrs_per_10B = (1e10 / nps_core) / 3600.0 if nps_core > 0 else 0.0
        print(f'\n=== Extrapolation ===')
        print(f"Sustained throughput @ {best['cores']} cores: "
              f"{best['nodes_per_sec_total']/1e6:.2f}M nodes/s "
              f"({nps_core/1e6:.2f}M nodes/s/core)")
        print(f"Estimated cost per 10B nodes: ~{core_hrs_per_10B:.1f} CPU core-hours "
              f"(e.g., ~{core_hrs_per_10B/64:.2f} wall-hours on 64 cores)")
    print(f'Saved full JSON report to: {out_json}')


if __name__ == '__main__':
    main()
