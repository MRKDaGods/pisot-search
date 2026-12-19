#!/usr/bin/env python3
"""Derivative-sieve pilot: paired a->b generation with interlacing sign bounds.
Numeric pilot (float roots, tol margins); NOT certified interval arithmetic.
"""
import itertools, math, time
import numpy as np
from math import comb

def coeffs_from_e(e):
    return np.array([1.0]+[((-1)**j)*e[j-1] for j in range(1,len(e)+1)])

def load(path):
    return [[int(x) for x in line.split()] for line in open(path) if line.strip()]

def h_roots(a_e):
    r=np.sort(np.roots(coeffs_from_e(a_e)).real)
    r[-1]=min(r[-1],4.0)
    return r

def Hk_roots(hr,m,k):
    # H_k = h^{(m-k)}/(m-k)! monic degree k; roots via derivative of h coeffs
    hc=np.poly(hr)  # monic coeffs descending
    d=np.polyder(hc,m-k)/math.factorial(m-k)
    # normalize monic (leading should be 1)
    d=d/d[0]
    return np.sort(np.roots(d).real), d

def Bk_coeffs(b_e,m,k):
    # B_k(t)=sum_{j<k} binom(m-j,k-j)c_j t^{k-j}+c_k ; coeffs descending degree k
    c=[1]+[((-1)**j)*b_e[j-1] for j in range(1,m+1)]
    out=[]
    for j in range(k):
        out.append(comb(m-j,k-j)*c[j])
    out.append(c[k])
    return np.array(out,dtype=float)

def pair_reject_depth(a_e,b_e,tol=1e-7):
    m=len(a_e); hr=h_roots(a_e)
    for k in range(2,m+1):
        s,_=Hk_roots(hr,m,k)
        Bk=Bk_coeffs(b_e,m,k)
        for i,si in enumerate(s, start=1):
            v=np.polyval(Bk,si)
            need_pos = ((k-i)%2==1)
            if need_pos and v<=tol: return k
            if not need_pos and v>=-tol: return k
    return None

def poly_gcd_deg(a_e,b_e):
    import sympy as sp
    t=sp.symbols('t')
    def P(e): return sum(((-1)**j)*(e[j-1] if j>0 else 1)*t**(len(e)-j) for j in range(len(e)+1))
    return sp.gcd(sp.Poly(P(a_e),t),sp.Poly(P(b_e),t)).degree()

def replay(a_list,b_list):
    pairs=[(a,b) for a in a_list for b in b_list
           if all((x-y)%2==0 for x,y in zip(a,b))]
    from collections import Counter
    depths=Counter(); undecided=[]
    t0=time.time()
    for a,b in pairs:
        d=pair_reject_depth(a,b)
        depths[d]+=1
        if d is None: undecided.append((a,b))
    gcds=[poly_gcd_deg(a,b) for a,b in undecided]
    return pairs,depths,undecided,gcds,time.time()-t0

def gen_b(a_e,Sb,use_sieve=True,loose=False,strict=True):
    """Recursive b generation: parity, sign, Maclaurin bound, future-product,
    derivative-sieve interval bounds. Returns list of e vectors (b(4) unchecked)."""
    m=len(a_e); hr=h_roots(a_e)
    nodes={k:Hk_roots(hr,m,k)[0] for k in range(2,m+1)} if use_sieve else {}
    out=[]; nodes_visited=[0]
    e=[0]*(m+1); e[0]=1; e[1]=Sb
    def rec(k):
        nodes_visited[0]+=1
        if k>m:
            out.append(e[1:].copy()); return
        # e_k bounds: >=1, Maclaurin, parity with a
        hi=10**7 if loose else int(comb(m,k)*(Sb/m)**k)
        lo=1
        if use_sieve:
            # R_k(s_i) from known c_j j<k; B_k=R_k+c_k, c_k=(-1)^k e_k
            c=[1]+[((-1)**j)*e[j] for j in range(1,k)]
            R=np.array([comb(m-j,k-j)*c[j] for j in range(k)]+[0.0])
            for i,si in enumerate(nodes[k],start=1):
                Rv=np.polyval(R,si)  # B_k(si)=Rv+(-1)^k e_k
                need_pos=((k-i)%2==1)
                # (-1)^k e_k > -Rv  or  < -Rv
                bound=-Rv*((-1)**k)  # e_k > bound if need_pos==((-1)^k>0) ...
                if need_pos == (k%2==0):
                    lo=max(lo,math.floor(bound+1e-7)+1 if strict else math.ceil(bound-1e-6))
                else:
                    hi=min(hi,math.ceil(bound-1e-7)-1 if strict else math.floor(bound+1e-6))
        first=lo+((a_e[k-1]-lo)%2)
        for ek in range(first,hi+1,2):
            # future product prune
            Ek=ek/comb(m,k); Ek1=e[k-1]/comb(m,k-1)
            if not loose and k<m and Ek*(Ek/Ek1)**(m-k)<1-1e-9: 
                # Ek increasing in ek; may become ok later? ratio grows, check continue
                continue
            e[k]=ek; rec(k+1)
    rec(2)
    return out,nodes_visited[0]

def ab_from_P(Pcoeffs,pad):
    """F=x^pad P, N=deg+pad=2m+1. Return a_e,b_e exact via sympy linear solve."""
    import sympy as sp
    x,t=sp.symbols('x t')
    d=len(Pcoeffs)-1; N=d+pad; assert N%2==1; m=(N-1)//2
    F=sum(c*x**(pad+d-i) for i,c in enumerate(Pcoeffs))
    Fs=sp.expand(x**N*F.subs(x,1/x))
    res={}
    for name,expr,fac in [('a',F-Fs,(x-1)*x**m),('b',F+Fs,(x+1)*x**m)]:
        q=sp.simplify(expr/fac)  # Laurent poly in x, symmetric: poly in t=2+x+1/x
        # solve coeffs: q = sum_j c_j t^{m-j}; multiply x^m, compare Laurent coeffs
        cs=sp.symbols('c0:%d'%(m+1))
        lhs=sp.expand(q*x**m)
        rhs=sp.expand(sum(cs[j]*(2+x+1/x)**(m-j)*x**m for j in range(m+1)))
        eqs=[]
        for p in range(0,2*m+1):
            eqs.append(sp.expand(lhs-rhs).coeff(x,p))
        sol=sp.solve(eqs,cs,dict=True)[0]
        c=[int(sol[cs[j]]) for j in range(m+1)]
        res[name]=[((-1)**j)*c[j] for j in range(1,m+1)]
    return res['a'],res['b'],m

if __name__=='__main__':
    a13=load('cand_m8_S13_req0.txt'); b15=load('cand_m8_S15_req1.txt')
    pairs,depths,und,gcds,dt=replay(a13,b15)
    print(f"replay S13/S15: pairs={len(pairs)} depths={dict(sorted(depths.items(),key=lambda kv:str(kv[0])))} undecided={len(und)} gcd_degrees={ {g:gcds.count(g) for g in set(gcds)} } time={dt:.1f}s")
    for use in (True,False):
        tot=0; totb4=0; totgcd=0; vis=0; t0=time.time()
        for a in a13:
            bs,v=gen_b(a,15,use_sieve=use); vis+=v; tot+=len(bs)
            for b in bs:
                if np.polyval(coeffs_from_e(b),4.0)<0:
                    totb4+=1
                    if poly_gcd_deg(a,b)==0: totgcd+=1
        print(f"gen_b sieve={use}: vectors={tot} b4neg={totb4} coprime_after_b4={totgcd} nodes_visited={vis} time={time.time()-t0:.1f}s")
    P16=[1,1,-1,-4,-6,-7,-7,-7,-6,-4,-2,-1,0,1,2,2,1]
    P38=[1,2,-1,-13,-37,-74,-123,-182,-247,-313,-376,-435,-489,-537,-577,-607,-625,-630,-621,-599,-566,-525,-479,-431,-382,-333,-285,-239,-195,-153,-113,-77,-47,-24,-8,1,4,3,1]
    for name,P in [('deg16',P16),('deg38',P38)]:
        a,b,m=ab_from_P(P,3)
        print(name,f"m={m} Sa={a[0]} Sb={b[0]} reject_depth={pair_reject_depth(a,b)} b4={np.polyval(coeffs_from_e(b),4.0):.3f} gcd_deg={poly_gcd_deg(a,b)}")
        print('  a_e=',a); print('  b_e=',b)
