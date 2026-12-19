#!/usr/bin/env python3
"""Single-worker checkpointed pipeline worker.

Stage A: exact Z[omega] kill check for d=37 L=1 survivor + controls summary.
Stage B: Stage-2 Q(y) enumeration for L>=2, t increasing, both cases,
         AM-GM + Phi_3 integrality filter, results appended to
         stage2_results.jsonl (resume: completed keys skipped).
Progress: progress_pipeline.txt rewritten after each (case,t,delta,L) task.

L caps modes (--caps-mode):
  none    unconditional: L bounded only by trace ceiling >0 (default)
  claimed CONDITIONAL: degree-dependent caps table from
          ../../analysis/subagent1_cap_lp.py (39-poly strict-convexity
          Smyth LP + mod-2 resultant theorem; run that script to verify)
  certified alias for claimed (backed by ../../analysis/subagent1_cap_lp.py)
  weaker  CONDITIONAL: caps from our own Smyth LP + S-splitting
          (LP-numeric modulo interval certificate; same report)
  large   CONDITIONAL legacy: L<=16 A / L<=19 B (unverified)
--assume-large-L-caps kept as alias for --caps-mode large.
"""
import argparse, concurrent.futures, hashlib, json, os, time
import stage2
from stage1 import A_poly, write_progress
from stage2 import (run_case, amgm_filter, ceiling, degree_d,
                    cleanup_qcache, process_one_subtask, split_result,
                    cleanup_split, load_or_init_split, EnumTimeout)

BASE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(BASE, 'stage2_results.jsonl')


def parse_shard_spec(spec):
    """Parse shard spec '0/2', '1/2', or weighted '0,1/3' -> (set_of_indices, total)."""
    if not spec:
        return None, 1
    if '/' not in spec:
        raise ValueError(f'Invalid --shard {spec!r}: expected I/N or I,J/N (e.g. 0,1/3)')
    lhs, rhs = spec.split('/', 1)
    total = int(rhs)
    if total < 1:
        raise ValueError(f'Invalid --shard total {total}: must be >= 1')
    indices = set()
    for part in lhs.split(','):
        idx = int(part.strip())
        if not (0 <= idx < total):
            raise ValueError(f'Shard index {idx} out of range [0, {total - 1}]')
        indices.add(idx)
    if not indices:
        raise ValueError(f'Empty shard indices in {spec!r}')
    return indices, total


def shard_bucket(case, t, delta, L, total):
    """Deterministic, resume-invariant shard bucket in [0, total-1].
    Keeps A1 and B0 twins in the exact same bucket so B0 always hits A1's qcache."""
    tag = 'A1B0' if (case == 'A' and delta == 1) or (case == 'B' and delta == 0) else f'{case}{delta}'
    h = hashlib.sha256(f'{t}:{L}:{tag}'.encode()).hexdigest()[:8]
    return int(h, 16) % total

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--trace-k', type=int, default=2,
                    help='negative trace k (default 2 for trace -2; use 1 for trace -1 benchmark)')
    ap.add_argument('--d-max', type=int, default=0,
                    help='max polynomial degree d to search (0=auto: 37 for trace -2, 15 for trace -1)')
    ap.add_argument('--t-max', type=int, default=0,
                    help='max half-degree t (0=auto: 17 for trace -2, 7 for trace -1)')
    ap.add_argument('--assume-large-L-caps', action='store_true')
    ap.add_argument('--caps-mode', choices=['none','claimed','certified','weaker','large'],
                    default='none')
    ap.add_argument('--task-timeout', type=int, default=3600,
                    help='legacy whole-task timeout (unused in split mode)')
    ap.add_argument('--sub-timeout', type=int, default=120,
                    help='per-subtask enum_q timeout; on expiry the '
                         'subtask splits in half and re-queues')
    ap.add_argument('--window', type=int, default=4,
                    help='tasks interleaved round-robin, one subtask '
                         'each per cycle (no head-of-line blocking)')
    ap.add_argument('--workers', type=int,
                    default=int(os.environ.get('PIPELINE_WORKERS', '1')),
                    help='parallel worker threads running distinct active '
                         'subtasks concurrently (default 1 or PIPELINE_WORKERS)')
    ap.add_argument('--shard', type=str, default='',
                    help='disjoint shard spec I/N or I,J/N (e.g. 0,1/3 on laptop '
                         'and 2/3 on MUSE); deterministic & keeps A1/B0 twins paired')
    ap.add_argument('--results-file', type=str, default='',
                    help='override output JSONL results path (optional)')
    ap.add_argument('--max-subtasks', type=int, default=0,
                    help='stop after N subtasks (0=run to completion; '
                         'for bounded tests)')
    args = ap.parse_args()
    shard_indices, shard_total = parse_shard_spec(args.shard)
    trace_k = args.trace_k
    d_max = args.d_max or (37 if trace_k == 2 else (15 if trace_k == 1 else 37))
    t_max = args.t_max or (17 if trace_k == 2 else (7 if trace_k == 1 else 17))
    if trace_k != 2:
        # Isolate non-trace-2 runs (e.g., trace -1 benchmark) from trace -2 ledgers/checkpoints!
        import stage1
        results_path = args.results_file or os.path.join(BASE, f'stage2_results_tr{trace_k}.jsonl')
        stage2.CKPT_DIR = os.path.join(BASE, f'stage2_checkpoint_tr{trace_k}')
        stage1.PROGRESS = os.path.join(BASE, f'progress_pipeline_tr{trace_k}.txt')
    else:
        results_path = args.results_file or RESULTS
    t0 = time.time()
    # Stage A exact check
    if trace_k == 2:
        A = A_poly([2, 3, 5, 7, 11, 13])
        kill = amgm_filter('B', A, 37, 1, trace_k=2)
        ctrl = amgm_filter('A', A, 38, 1, trace_k=2)
        write_progress('stageA_zw_kill_check', time.time() - t0, 0, 0, 0,
                       f'd37B_F0_LB_surv={kill}\nd38A_F0_LB_surv={ctrl}\n')
        print('d37B kill check (F0,LB,survivor):', kill, flush=True)
        print('d38A control (F0,LB,survivor):', ctrl, flush=True)
    elif trace_k == 1:
        A1 = A_poly([2, 3, 5, 7])
        ctrl1 = amgm_filter('A', A1, 16, 1, trace_k=1)
        kill1 = amgm_filter('B', A1, 15, 1, trace_k=1)
        print('trace -1 d16A control (F0,LB,survivor):', ctrl1, flush=True)
        print('trace -1 d15B check   (F0,LB,survivor):', kill1, flush=True)
    done = set()
    if os.path.exists(results_path):
        for ln in open(results_path):
            if ln.strip():
                r = json.loads(ln)
                done.add((r['case'], r['t'], r['delta'], r['L']))
    caps_mode = 'large' if args.assume_large_L_caps else args.caps_mode
    if trace_k != 2 and caps_mode != 'none':
        raise SystemExit(
            f'ERROR: --caps-mode {caps_mode} is specific to trace -2; '
            f'use --caps-mode none for --trace-k {trace_k} (unconditional).'
        )
    # degree-dependent L caps by dmax row: (A,B); apply row with smallest dmax>=d
    CLAIMED = [(22,6,9),(25,9,10),(28,9,12),(30,11,13),(32,11,13),
               (34,12,14),(35,13,14),(36,13,15),(37,14,15)]
    WEAKER = [(22,14,17),(25,15,19),(28,17,19),(30,17,20),(32,18,21),
              (34,19,21),(35,19,22),(36,20,22),(37,20,23)]
    def l_cap(case, d):
        if caps_mode == 'none': return 60
        if caps_mode == 'large': return 16 if case=='A' else 19
        table = CLAIMED if caps_mode in ('claimed', 'certified') else WEAKER
        for dmax,ca,cb in table:
            if d <= dmax: return ca if case=='A' else cb
        return 60
    print(f'trace_k={trace_k} d_max={d_max} t_max={t_max} caps_mode={caps_mode} '
          f'shard={args.shard or "all"}', flush=True)
    tasks_done = len(done)
    total_candidates = 0
    # Task order (t, L, case, delta): A-delta1 immediately precedes its
    # B-delta0 qcache twin; different cases/L interleave in the window.
    pending = []
    for t in range(1, t_max + 1):
        for L in range(2, 61):
            for case in 'AB':
                for delta in (0, 1):
                    if L > l_cap(case, degree_d(case, t, delta)):
                        continue
                    if ceiling(case, t, delta, L, trace_k=trace_k) <= 0 or \
                            degree_d(case, t, delta) > d_max:
                        continue
                    if shard_indices is not None and \
                            shard_bucket(case, t, delta, L, shard_total) not in shard_indices:
                        continue
                    key = (case, t, delta, L)
                    if key not in done:
                        pending.append(key)
    workers = max(1, args.workers)
    window = max(args.window, workers if workers == 1 else workers + 2)
    print(f'pending_tasks={len(pending)} done={tasks_done} '
          f'window={window} workers={workers} sub_timeout={args.sub_timeout}',
          flush=True)
    subtasks_run = 0
    active = []        # keys currently admitted into the active window
    ready_queue = []   # active keys idle and ready to run their next subtask
    in_flight = {}     # Future -> key

    def _run_one(key):
        case, t, delta, L = key
        try:
            status, state = process_one_subtask(
                case, t, delta, L, sub_timeout=args.sub_timeout, trace_k=trace_k)
            return key, status, state, None
        except EnumTimeout as e:
            return key, 'enum_timeout', load_or_init_split(case, t, delta, L, trace_k=trace_k), e
        except Exception as e:
            return key, 'error', None, e

    def _refill_active():
        while pending and len(active) < window:
            # B-delta0 shares Q enumeration with A-delta1 (same t,L):
            # don't activate it until its twin completes (qcache hit),
            # else both enumerate the same Q set concurrently.
            nxt = None
            for i, k in enumerate(pending):
                twin = ('A', k[1], 1, k[3])
                if k[0] == 'B' and k[2] == 0 and \
                        (twin in active or twin in pending):
                    continue
                nxt = pending.pop(i); break
            if nxt is None:
                break
            active.append(nxt)
            ready_queue.append(nxt)

    stop_requested = False
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        while pending or active or in_flight:
            if not stop_requested:
                _refill_active()
                # Continuous work-stealing dispatch: keep all workers busy with
                # distinct active keys without waiting for slow stragglers!
                while len(in_flight) < workers and ready_queue:
                    k = ready_queue.pop(0)
                    in_flight[ex.submit(_run_one, k)] = k
            if not in_flight:
                break
            write_progress(f'stage2_parallel_{len(in_flight)}',
                           time.time() - t0, tasks_done, 0,
                           total_candidates,
                           f'workers={workers} in_flight={list(in_flight.values())}\n')
            done_futs, _ = concurrent.futures.wait(
                in_flight.keys(), return_when=concurrent.futures.FIRST_COMPLETED
            )
            for fut in done_futs:
                in_flight.pop(fut, None)
                key, status, state, err = fut.result()
                case, t, delta, L = key
                if status == 'error':
                    print(key, 'ERROR (task left pending, continuing):',
                          repr(err), flush=True)
                    active.remove(key)
                    pending.append(key)
                    continue
                if status == 'enum_timeout':
                    print(key, 'EnumTimeout (recorded pending):', err,
                          flush=True)
                    status = 'split'
                subtasks_run += 1
                print(key, status,
                      f"queue={len(state['queue'])} "
                      f"subtasks_done={state['subtasks_done']} "
                      f"splits={state['splits']} Q={state['Q_count']} "
                      f"surv={len(state['survivors'])}", flush=True)
                if status in ('complete', 'cache_complete'):
                    r = split_result(state, trace_k=trace_k)
                    total_candidates += len(r['survivors'])
                    with open(results_path, 'a') as f:
                        f.write(json.dumps(r) + '\n'); f.flush()
                        os.fsync(f.fileno())
                    tasks_done += 1
                    active.remove(key)
                    cleanup_split(case, t, delta, L)
                    if not (case == 'A' and delta == 1):
                        cleanup_qcache(t, L, ceiling(case, t, delta, L, trace_k=trace_k))
                    print(key, 'COMPLETE Q', r['Q_count'], 'surv',
                          len(r['survivors']), r['stderr'], flush=True)
                else:
                    # Round-robin: return unfinished key to back of ready queue
                    ready_queue.append(key)
                if args.max_subtasks and subtasks_run >= args.max_subtasks:
                    stop_requested = True
            if stop_requested and not in_flight:
                write_progress('pipeline_paused_max_subtasks',
                               time.time() - t0, tasks_done, 0,
                               total_candidates,
                               f'subtasks_run={subtasks_run} '
                               f'active={active}\n')
                print('paused after', subtasks_run, 'subtasks; '
                      'state checkpointed, rerun to resume', flush=True)
                return
    write_progress('pipeline_done', time.time() - t0, tasks_done, 0,
                   total_candidates, '')

if __name__ == '__main__':
    main()
