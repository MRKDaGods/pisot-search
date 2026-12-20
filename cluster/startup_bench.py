#!/usr/bin/env python3
"""Quick ~10s all-core startup calibration for enum_q (v0.5) before worker.py begins.

Saturates all `workers` cores simultaneously on B9 d1 L4 (4.26M v0.5 nodes per copy) to
measure true sustained multi-core throughput (M nodes/s) under full turbo/cache load,
then projects wall-clock ETA and Spot USD cost for t_min..t_max.
"""
import argparse, concurrent.futures, os, re, subprocess, time

BASE = os.path.dirname(os.path.abspath(__file__))
PIPE_DIR = os.path.abspath(os.path.join(BASE, '..', 'muse-resume', 'pipeline'))
ENUM_Q = os.path.join(PIPE_DIR, 'enum_q')

# Calibrated v0.5 node totals (from t=11 actual 31.47B v0.4.1 / 2.44x Fable tail penalty, ~12x/t growth)
V05_EST_NODES = {
    10: 1.1e9,
    11: 12.9e9,
    12: 155e9,
    13: 1.86e12,
    14: 22.3e12,
    15: 268e12,
}


def _run_one(_):
    env = os.environ.copy()
    env['ENUM_Q_MODE'] = 'B1'
    env['ENUM_Q_TRACE'] = '2'
    p = subprocess.run([ENUM_Q, '9', '4', '15', '1'], capture_output=True, text=True, env=env, check=True)
    m = re.search(r'nodes_total=(\d+)', p.stderr)
    return int(m.group(1)) if m else 0


def fmt_dur(sec):
    if sec < 60:
        return f'{sec:.0f}s'
    if sec < 3600:
        return f'{sec / 60:.1f}m'
    if sec < 86400:
        return f'{sec / 3600:.2f}h'
    return f'{sec / 86400:.2f}d'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 4)
    ap.add_argument('--t-min', type=int, default=12)
    ap.add_argument('--t-max', type=int, default=12)
    ap.add_argument('--hourly-usd', type=float, default=0.32)
    args = ap.parse_args()

    t0 = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        counts = list(ex.map(_run_one, range(args.workers)))
    dt = max(time.perf_counter() - t0, 1e-3)
    tot_nodes = sum(counts)
    nps = tot_nodes / dt

    # 1.25x cushion for split/checkpoint overhead
    est_nodes = sum(V05_EST_NODES.get(t, 155e9 * (12.0 ** (t - 12))) for t in range(args.t_min, args.t_max + 1))
    est_sec = (est_nodes / max(nps, 1.0)) * 1.25
    est_usd = (est_sec / 3600.0) * args.hourly_usd

    print(
        f"Bench ({args.workers} cores, {dt:.1f}s): {nps/1e6:.2f}M nodes/s "
        f"({nps/1e6/args.workers:.2f}M/vCPU)\n"
        f"Projected t={args.t_min}..{args.t_max}: ~{est_nodes/1e9:.0f}B v0.5 nodes | "
        f"ETA ~{fmt_dur(est_sec)} | est ~${est_usd:.2f} (@ ${args.hourly_usd:.2f}/hr)"
    )


if __name__ == '__main__':
    main()
