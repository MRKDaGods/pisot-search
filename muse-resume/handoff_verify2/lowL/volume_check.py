#!/usr/bin/env python3
import itertools, math, cmath
import numpy as np
from sympy import symbols, Poly, ZZ, cyclotomic_poly, expand, discriminant
z,y=symbols('z y')
def A_from_Q(Qcoeffs,delta):
    t=len(Qcoeffs)-1
    Q=sum(int(c)*y**(t-i) for i,c in enumerate(Qcoeffs))
    expr=expand(z**t*Q.subs(y,(z+1)**2/z))
    if delta: expr=expand(expr*(z+1))
    return Poly(expr,z,domain=ZZ),Q
def numeric_vol(case,Qcoeffs,delta):
    # roots y_j numeric, zeta_j with y=2+2cos theta
    t=len(Qcoeffs)-1
    A,Q=A_from_Q(Qcoeffs,delta); L=int(A.LC()); a1=int(A.nth(1))
    d=2*t+delta+(3 if case=='A' else 2)
    F0=(2*a1/L**2-6/L-1) if case=='A' else (2*a1/L**2-4/L-1)
    # orbits: pair reps zeta=exp(i theta), theta=acos(y/2-1); delta root -1; case A root 1
    yroots=np.roots(np.array(Qcoeffs,dtype=float))
    orbits=[] # (zeta,weight)
    for yr in yroots:
        th=math.acos(max(-1,min(1,yr.real/2-1))); orbits.append((cmath.exp(1j*th),2))
    if delta: orbits.append((-1+0j,1))
    if case=='A': orbits.append((1+0j,1))
    # free basis indices
    s=1 if case=='A' else -1
    free=[]
    for i in range(2,d//2+1):
        if s==-1 and 2*i==d: continue
        free.append(i)
    n=len(free)
    # D poly
    D=Poly(z*(z-1)*A.as_expr(),z,domain=ZZ) if case=='A' else Poly(-z*A.as_expr(),z,domain=ZZ)
    Dc=[float(D.nth(i)) for i in range(D.degree()+1)]
    Ddc=[i*Dc[i] for i in range(1,len(Dc))]
    def ev(c,x): return sum(a*x**i for i,a in enumerate(c))
    M=np.zeros((len(orbits),n))
    for j,(zeta,w) in enumerate(orbits):
        for k,i in enumerate(free):
            basis=zeta**i+(s*zeta**(d-i) if d-i!=i else 0)
            val=-basis/(2*zeta*ev(Ddc,zeta))
            assert abs(val.imag)<1e-6,(case,Qcoeffs,delta,j,k,val)
            M[j,k]=val.real
    # Jacobian det = sqrt(det(M^T M)); simplex vol in r hyperplane
    jac=math.sqrt(max(np.linalg.det(M.T@M),0))
    w=np.array([w for _,w in orbits],dtype=float)
    vol_r=abs(F0)**n/math.factorial(n)/np.prod(w)*math.sqrt(np.sum(w**2)) if F0!=0 else 0
    vol_u=vol_r/jac if jac else float('nan')
    # formula
    Q0=abs(int(Q.subs(y,0))); Q4=abs(int(Q.subs(y,4))); disc=abs(int(discriminant(Q,y)))
    if case=='A' and delta==0: formula=abs(F0)**t*Q4*math.sqrt(disc)/math.factorial(t)
    elif case=='A' and delta==1: formula=4*abs(F0)**(t+1)*Q0*Q4*math.sqrt(disc)/math.factorial(t+1)
    elif case=='B' and delta==1: formula=abs(F0)**t*Q0*math.sqrt(disc)/math.factorial(t)
    else: formula=abs(F0)**(t-1)*math.sqrt(disc)/math.factorial(t-1)
    print(case,'delta',delta,'Q',Qcoeffs,'t',t,'d',d,'n',n,'orbits',len(orbits),'L',L,'a1',a1,'F0',round(F0,4),
          'Q0',Q0,'Q4',Q4,'discQ',disc,'vol_numeric',f"{vol_u:.6g}",'vol_formula',f"{formula:.6g}",'ratio',round(vol_u/formula,6) if formula else None,
          'E=vol/2^n',f"{vol_u/2**n:.3g}")
    return vol_u,formula
# examples Q roots in (0,4): construct from integer coeff examples
examples=[('A',0,[2,-3,1]),('A',1,[2,-3,1]),('B',0,[2,-3,1]),('B',1,[2,-3,1]),
('A',0,[2,-7,7,-2]),('A',1,[2,-7,7,-2]),('B',0,[2,-7,7,-2]),('B',1,[2,-7,7,-2]),
('A',1,[2,-7,7,-2]),('B',1,[2,-7,7,-2])]
for case,delta,Qc in examples:
    try: numeric_vol(case,Qc,delta)
    except Exception as e: print(case,delta,Qc,'ERR',e)
