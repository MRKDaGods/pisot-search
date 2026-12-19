#!/usr/bin/env python3
import json, math
from math import lgamma,log,exp,factorial
def logS01(t):
    return sum(2*lgamma(1+j/2)+lgamma(1+(j+1)/2)-lgamma(2+(t+j-1)/2)-lgamma(1.5) for j in range(t))
def selberg(t,L): return exp(t*log(L)-lgamma(t+1)+(t+t*(t-1)/2)*log(4)+logS01(t))
rows=[json.loads(l) for l in open("/home/hatch/workspace/pisot-trace-minus2/pipeline/stage2_results.jsonl")]
# c=2t-ceiling
print("actual/Selberg by c, for t>=5 Q>0:")
from collections import defaultdict
d=defaultdict(list)
for r in rows:
    if r['t']>=5 and r['Q_count']>0:
        c=2*r['t']-r['ceiling']; d[c].append((r['case'],r['t'],r['delta'],r['L'],r['Q_count'],r['Q_count']/selberg(r['t'],r['L'])))
for c in sorted(d):
    print('c',c,[(x[0],x[1],x[2],x[3],x[4],f"{x[5]:.2g}") for x in d[c]])
# calibrated prediction: use ratio at largest t available for each (case,delta,L) [c fixed], apply to selberg(t,L)
print("\nCalibrated Selberg predictions (ratio frozen at max observed t):")
idx={}
for r in rows: idx.setdefault((r['case'],r['delta'],r['L']),[]).append(r)
for case in 'AB':
 for delta in (0,1):
  print(case,delta,'d(t)=', '2t+'+str(delta+(3 if case=='A' else 2)))
  tot17=0; totcum=0
  for L in range(2,16):
    seq=sorted(idx.get((case,delta,L),[]),key=lambda r:r['t'])
    seq=[r for r in seq if r['Q_count']>0]
    if not seq:
        print(' L',L,'no Q observed yet; selberg17',f"{selberg(17,L):.2g}",'c', (2*17-((4*17+2*delta-(6 if case=='A' else 4)-L)/2)))
        continue
    r=seq[-1]; ratio=r['Q_count']/selberg(r['t'],L)
    # t range allowed d<=37
    tmax=17 if (case,delta) in [('A',0),('B',1)] else 16
    pred={t:ratio*selberg(t,L) for t in range(r['t']+1,tmax+1)}
    tot17+=pred.get(tmax,0); totcum+=sum(pred.values())
    print(' L',L,'base t',r['t'],'Q',r['Q_count'],'ratio',f"{ratio:.2g}",'pred t10',f"{ratio*selberg(10,L):.2g}" if tmax>=10 else '', 't13',f"{ratio*selberg(13,L):.2g}",'tmax',tmax,f"{pred.get(tmax,0):.2g}")
  print('  sum pred at tmax (observed-L only)',f"{tot17:.2g}",'cum future',f"{totcum:.2g}")
# ratio as function c fit: log ratio vs c
print("\nlog10 ratio vs c (largest t each):")
pts=[]
for (case,delta,L),seq in idx.items():
    seq=[r for r in seq if r['Q_count']>=20]
    if seq:
        r=max(seq,key=lambda r:r['t']); c=2*r['t']-r['ceiling']
        pts.append((c,math.log10(r['Q_count']/selberg(r['t'],L)),case,delta,L,r['t']))
for p in sorted(pts): print(p)
# volume E0 table
print("\nE0=F0^n/(n!2^n):")
for n in [10,13,15,16,17,18]:
    print('n',n,{F0:f"{F0**n/(factorial(n)*2**n):.2g}" for F0 in [1,2,3,4,5,7,8]})
print("\nnodes/Q, elapsed/Q examples")
for r in sorted(rows,key=lambda r:-r['Q_count'])[:8]:
    import re; nd=int(re.search(r'nodes_total=(\d+)',r['stderr']).group(1))
    print(r['case'],r['t'],r['delta'],r['L'],'Q',r['Q_count'],'nodes/Q',round(nd/r['Q_count']),'el/Q ms',round(1000*r['elapsed']/r['Q_count'],1))
