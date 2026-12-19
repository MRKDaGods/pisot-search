#!/usr/bin/env python3
import math
from math import lgamma,log,exp
def logS01(t): return sum(2*lgamma(1+j/2)+lgamma(1+(j+1)/2)-lgamma(2+(t+j-1)/2)-lgamma(1.5) for j in range(t))
def selberg(t,L): return exp(t*log(L)-lgamma(t+1)+(t+t*(t-1)/2)*log(4)+logS01(t))
# ratio(c) approx from calibrated table: log10 ratio approx fit pts c2:-1.38,3:-2.2,4:-3.3,5:-4.64,6:-6.45,7:-9.1(extrap)
# quadratic fit through (2,-1.38),(4,-3.3),(6,-6.45): solve roughly
import numpy as np
cs=np.array([2,2.5,3,3.5,4,4.5,5,5.5,6.]); lr=np.array([-1.38,-1.60,-2.2,-2.59,-3.28,-3.85,-4.64,-5.40,-6.45])
coef=np.polyfit(cs,lr,2); print('log10ratio fit coef',coef)
def ratio(c): return 10**np.polyval(coef,c)
for c in [2,3,4,5,6,7,8,9,10,11]: print('c',c,'ratio',f"{ratio(c):.2g}")
print("\nBranch B d=37,m=18 pos c0: L_S, c1 window, sum range, c=36-sum, naive Q est per exact-sum-mid (selberg*ratio*2) x n_c1")
tot=0
pos={2:(9,27),3:(16,40),4:(25,52),5:(36,66),6:(49,80),7:(64,95),8:(81,109),9:(100,124),10:(121,139),11:(144,154)}
for c0,(lo,hi) in pos.items():
    LS=c0+1; sums=[37-(c1+2)/LS for c1 in (lo,hi)]; cmid=36-sum(sums)/2
    est=selberg(18,LS)*ratio(cmid)*2*(hi-lo+1); tot+=est
    print(c0,LS,(lo,hi),'sum', [round(s,1) for s in sums],'cmid',round(cmid,1),'est',f"{est:.2g}")
print('total pos d37 naive',f"{tot:.2g}")
print("\nBranch B d=37,m=18 neg c0: L_T, sum=d-2+(c1-2)/LT")
tot=0
neg={-2:(-21,-8),-3:(-32,-15),-4:(-43,-24),-5:(-55,-35),-6:(-67,-48),-7:(-78,-63),-8:(-91,-80),-9:(-103,-99)}
for c0,(lo,hi) in neg.items():
    LT=abs(c0)+1; sums=[35+(c1-2)/LT for c1 in (lo,hi)]; cmid=36-sum(sums)/2
    est=selberg(18,LT)*ratio(cmid)*2*(hi-lo+1); tot+=est
    print(c0,LT,(lo,hi),'sum',[round(s,1) for s in sums],'cmid',round(cmid,1),'est',f"{est:.2g}")
print('total neg d37 naive',f"{tot:.2g}")
# Branch A totals calibrated with ratio(c) for all L2..15, t up to max, both cases (model, not frozen ratio)
print("\nBranch A model Q counts selberg*ratio(c), sum L2..15 per (case,delta,t):")
for case in 'AB':
 for delta in (0,1):
  tmax=17 if (case,delta) in [('A',0),('B',1)] else 16
  for t in [7,8,9,10,12,14,tmax]:
    s=0; byL={}
    for L in range(2,16):
        ceil=(4*t+2*delta-(6 if case=='A' else 4)-L)/2; c=2*t-ceil
        v=selberg(t,L)*ratio(c); byL[L]=v; s+=v
    print(case,delta,'t',t,'d',2*t+delta+(3 if case=='A' else 2),'total',f"{s:.2g}",'peakL',max(byL,key=byL.get),f"{max(byL.values()):.2g}")
# cumulative model all t<=tmax L2..15 both cases, and L2..4 only, and unique-Q dedupe approx (A1=B0 same, A0 t = B1 t-1 same ceiling? check)
for Lrange in [(2,15),(2,4),(2,7)]:
  grand=0
  for case in 'AB':
   for delta in (0,1):
    tmax=17 if (case,delta) in [('A',0),('B',1)] else 16
    for t in range(2,tmax+1):
      for L in range(Lrange[0],Lrange[1]+1):
        ceil=(4*t+2*delta-(6 if case=='A' else 4)-L)/2
        if ceil<=0: continue
        grand+=selberg(t,L)*ratio(2*t-ceil)
  print('model cumulative Q both cases L',Lrange,f"{grand:.3g}")
# actual dedupe
import json
rows=[json.loads(l) for l in open("/home/hatch/workspace/pisot-trace-minus2/pipeline/stage2_results.jsonl")]
uniq={}
for r in rows: uniq[(r['t'],r['L'],r['ceiling'])]=r['Q_count']
print('actual rows Q sum',sum(r['Q_count'] for r in rows),'unique (t,L,ceil) Q sum',sum(uniq.values()),'unique tasks',len(uniq),'rows',len(rows))
for L in range(2,8):
    print('actual Q L',L,sum(r['Q_count'] for r in rows if r['L']==L),'A only',sum(r['Q_count'] for r in rows if r['L']==L and r['case']=='A'))
