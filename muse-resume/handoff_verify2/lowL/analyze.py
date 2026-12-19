#!/usr/bin/env python3
import json, re, math
from collections import defaultdict
path="/home/hatch/workspace/pisot-trace-minus2/pipeline/stage2_results.jsonl"
rows=[json.loads(l) for l in open(path) if l.strip()]
print(f"rows={len(rows)} total_Q={sum(r['Q_count'] for r in rows)} survivors={sum(len(r['survivors']) for r in rows)} elapsed_sum={sum(r['elapsed'] for r in rows):.1f}s")
def nodes(r):
    m=re.search(r'nodes_total=(\d+)',r.get('stderr','')); return int(m.group(1)) if m else None
for r in rows: r['nodes']=nodes(r)
print("nodes_total_sum",sum(r['nodes'] or 0 for r in rows))
# by case,t,delta
agg=defaultdict(lambda:[0,0,0,0.0,[]]) # tasks,Q,nodes,elapsed,Ls
for r in rows:
    k=(r['case'],r['t'],r['delta']); a=agg[k]; a[0]+=1;a[1]+=r['Q_count'];a[2]+=r['nodes'] or 0;a[3]+=r['elapsed'];a[4].append(r['L'])
for k in sorted(agg):
    a=agg[k]; print(k,f"d={2*k[1]+k[2]+(3 if k[0]=='A' else 2)} tasks={a[0]} L={min(a[4])}..{max(a[4])} Q={a[1]} nodes={a[2]} elapsed={a[3]:.2f}")
print("\nby L (all):")
aggL=defaultdict(lambda:[0,0,0])
for r in rows:
    a=aggL[r['L']];a[0]+=1;a[1]+=r['Q_count'];a[2]+=r['nodes'] or 0
for L in sorted(aggL): print(L,aggL[L])
print("\ntop Q tasks:")
for r in sorted(rows,key=lambda r:-r['Q_count'])[:15]:
    print(r['case'],r['t'],r['delta'],'L',r['L'],'d',r['d'],'ceil',r['ceiling'],'Q',r['Q_count'],'nodes',r['nodes'],f"el={r['elapsed']:.2f}")
print("\nmax t per case/delta/L completed, and Q by (case,delta,L,t):")
for case in 'AB':
 for delta in (0,1):
  for L in range(2,16):
    seq=[(r['t'],r['Q_count'],r['nodes']) for r in rows if r['case']==case and r['delta']==delta and r['L']==L]
    if seq and max(q for _,q,_ in seq)>0:
        print(case,delta,'L',L,seq)
# growth ratios Q and nodes t->t+1 same case,delta,L where both >0
print("\ngrowth ratios (Q, nodes) t->t+1:")
rat=defaultdict(list)
idx={(r['case'],r['t'],r['delta'],r['L']):r for r in rows}
for (case,t,delta,L),r in idx.items():
    s=idx.get((case,t+1,delta,L))
    if s and r['Q_count']>20 and s['Q_count']>0:
        rat[t].append((case,delta,L,s['Q_count']/r['Q_count'],(s['nodes'] or 1)/(r['nodes'] or 1)))
for t in sorted(rat):
    print('t',t,'->',t+1,[(c,d,L,round(q,1),round(n,1)) for c,d,L,q,n in rat[t]])
# ceiling positivity max L per t: A L<4t+2d-6 ; B L<4t+2d-4
print("\nceil>0 Lmax: t: A0 A1 B0 B1 ; caps d37 A14 B15 (per-d table in report)")
for t in range(2,18):
    print(t,4*t-7,4*t-5,4*t-5,4*t-3, 'dA0',2*t+3,'dA1',2*t+4,'dB0',2*t+2,'dB1',2*t+3)
