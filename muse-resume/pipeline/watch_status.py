#!/usr/bin/env python3
"""Zero-token live progress watcher for the Stage-2 pipeline (Windows or Linux).

Supports optional zero-token push notifications via Telegram Bot API or ntfy.sh.

Usage:
  python watch_status.py --once
  python watch_status.py -i 300
  python watch_status.py -i 300 --ntfy-topic <secret-topic>
  TELEGRAM_BOT_TOKEN=... TELEGRAM_CHAT_ID=... python watch_status.py -i 300 --telegram
"""
import argparse, glob, json, os, time, urllib.parse, urllib.request

BASE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(BASE, 'stage2_results.jsonl')
CKPT_DIR = os.path.join(BASE, 'stage2_checkpoint')


def format_snapshot():
    now = time.strftime('%H:%M:%S')
    rows = []
    if os.path.exists(RESULTS):
        with open(RESULTS) as f:
            rows = [json.loads(l) for l in f if l.strip()]
    new_rows = rows[357:]
    tot_surv_done = sum(len(r.get('survivors', [])) for r in rows)

    cks = []
    for p in sorted(glob.glob(os.path.join(CKPT_DIR, 'split_*.json'))):
        try:
            d = json.load(open(p))
            cks.append((os.path.basename(p), d))
        except (ValueError, OSError):
            pass

    tot_nodes = sum(d.get('nodes_total', 0) for _, d in cks)
    tot_surv_active = sum(len(d.get('survivors', [])) for _, d in cks)

    lines = [
        f'Pisot Pipeline [{now}]',
        f'Done: {len(rows)} (+{len(new_rows)} new) | Active: {len(cks)} | '
        f'Nodes: {tot_nodes:,} | AM-GM surv: {tot_surv_done}/{tot_surv_active}',
    ]
    for r in new_rows[-5:]:
        lines.append(
            f"NEW DONE: {r['case']}{r['t']} d{r['delta']} L{r['L']} "
            f"Q={r['Q_count']} surv={len(r['survivors'])}"
        )
    for _, d in cks:
        done = d.get('subtasks_done', 0)
        rem = len(d.get('queue', []))
        tot = done + rem
        pct = (100.0 * done / tot) if tot else 100.0
        lines.append(
            f"{d['case']}{d['t']:2d} d{d['delta']} L{d['L']:2d}: "
            f"{done}/{tot} ({pct:.1f}%) | {d.get('nodes_total', 0)/1e6:.1f}M nodes | "
            f"Q={d.get('Q_count', 0)} | surv={len(d.get('survivors', []))}"
        )
    return '\n'.join(lines)


def send_telegram(token, chat_id, text):
    url = f'https://api.telegram.org/bot{token}/sendMessage'
    data = urllib.parse.urlencode({'chat_id': chat_id, 'text': text}).encode('utf-8')
    req = urllib.request.Request(url, data=data, method='POST')
    with urllib.request.urlopen(req, timeout=15) as resp:
        return json.loads(resp.read().decode('utf-8'))


def send_ntfy(topic, text):
    url = f'https://ntfy.sh/{urllib.parse.quote(topic)}'
    req = urllib.request.Request(
        url,
        data=text.encode('utf-8'),
        headers={'Title': 'Pisot Pipeline Update'},
        method='POST',
    )
    with urllib.request.urlopen(req, timeout=15) as resp:
        return resp.status


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--once', action='store_true')
    ap.add_argument('-i', '--interval', type=int, default=300)
    ap.add_argument('--telegram', action='store_true',
                    help='send updates via Telegram (reads TELEGRAM_BOT_TOKEN and TELEGRAM_CHAT_ID)')
    ap.add_argument('--telegram-token-file', type=str, default='',
                    help='optional file containing TELEGRAM_BOT_TOKEN')
    ap.add_argument('--telegram-chat-id', type=str, default='',
                    help='override TELEGRAM_CHAT_ID')
    ap.add_argument('--ntfy-topic', type=str, default='',
                    help='send updates via ntfy.sh/<topic>')
    ap.add_argument('--delay-first', action='store_true',
                    help='wait one interval before sending the first periodic update')
    args = ap.parse_args()

    tg_token = os.environ.get('TELEGRAM_BOT_TOKEN', '').strip()
    if args.telegram_token_file and os.path.exists(args.telegram_token_file):
        tg_token = open(args.telegram_token_file).read().strip()
    tg_chat = (args.telegram_chat_id or os.environ.get('TELEGRAM_CHAT_ID', '')).strip()

    def tick():
        msg = format_snapshot()
        print('\n' + msg, flush=True)
        if args.telegram:
            if not (tg_token and tg_chat):
                print('  [warn] missing TELEGRAM_BOT_TOKEN or TELEGRAM_CHAT_ID', flush=True)
            else:
                try:
                    send_telegram(tg_token, tg_chat, msg)
                except Exception as e:
                    print(f'  [warn] telegram send failed: {e}', flush=True)
        if args.ntfy_topic:
            try:
                send_ntfy(args.ntfy_topic, msg)
            except Exception as e:
                print(f'  [warn] ntfy send failed: {e}', flush=True)

    if args.once:
        tick()
        return
    try:
        if args.delay_first:
            time.sleep(args.interval)
        while True:
            tick()
            time.sleep(args.interval)
    except KeyboardInterrupt:
        print('\nStopped watcher.')


if __name__ == '__main__':
    main()
