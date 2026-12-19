#!/usr/bin/env python3
"""Branch B non-unit pilot (CONDITIONAL bounds flagged).

Proved: c0<=-2 => c1<=-|c0|(|c0|+2); c0>=2 => c1>=c0(c0+2)
(handoff claimed (c0+1)^2, off by one unproven); Q_S/Q_T algebra
(Q_T = negated quotient, leading |c0|+1); Q_S root location.
Unverified: beta ceiling |c0|<=11, c0<=-10 kill, c1 far endpoints
(Smyth LP, no certificate), Q_T root location for even d.
Windows below widen c0>=2 lower endpoint by 1 vs handoff.
"""
import json, math

# d=37 c1 windows from handoff, lower endpoint widened for c0>=2
WINDOWS37 = {2:(8,27),3:(15,40),4:(24,52),5:(35,66),6:(48,80),
             7:(63,95),8:(80,109),9:(99,124),10:(120,139),11:(143,154),
             -2:(-21,-8),-3:(-32,-15),-4:(-43,-24),-5:(-55,-35),
             -6:(-67,-48),-7:(-78,-63),-8:(-91,-80),-9:(-103,-99)}

def tasks(dmax=37):
    out=[]
    for d in range(18,dmax+1):
        for c0,(lo,hi) in WINDOWS37.items():
            # windows only certified-claimed at d=37; for d<37 reuse as
            # conditional outer window (Smin(L,m) not supplied)
            for c1 in range(lo,hi+1):
                if c0>=2:
                    m=d//2; L=c0+1; s=d-(c1+2)/L; kind='Q_S'
                else:
                    m=(d-1)//2; L=abs(c0)+1; s=d-2+(c1-2)/L; kind='Q_T'
                out.append(dict(d=d,c0=c0,c1=c1,kind=kind,m=m,L=L,root_sum=s,
                                conditional=True))
    return out

def schur_cohn_pisot(coeffs_desc):
    """Exact-ish candidate check via numpy roots (pilot only):
    one root >1 real, rest |.|<1, P(1)<=-1, (-1)^d P(-1)>=1."""
    import numpy as np
    d=len(coeffs_desc)-1
    if sum(coeffs_desc)>-1: return False
    if ((-1)**d)*sum(c*(-1)**(d-i) for i,c in enumerate(coeffs_desc))<1:
        return False
    r=np.roots(coeffs_desc)
    outside=[x for x in r if abs(x)>1+1e-8]
    return len(outside)==1 and abs(outside[0].imag)<1e-6 and outside[0].real>1

if __name__=='__main__':
    ts=tasks()
    print('conditional Branch B tasks d=18..37:',len(ts))
    from collections import Counter
    print(Counter(t['kind'] for t in ts))
    print('d37 tasks:',sum(1 for t in ts if t['d']==37))
    # control: degree-38 family is unit, checker should accept it
    P=[1,2,-1,-13,-37,-74,-123,-182,-247,-313,-376,-435,-489,-537,-577,
       -607,-625,-630,-621,-599,-566,-525,-479,-431,-382,-333,-285,-239,
       -195,-153,-113,-77,-47,-24,-8,1,4,3,1]
    print('d38 control pisot:',schur_cohn_pisot(P))
