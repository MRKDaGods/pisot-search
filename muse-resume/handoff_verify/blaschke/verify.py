import numpy as np
from sympy import Poly, symbols, cyclotomic_poly, resultant, ZZ
z=symbols('z')

def poly_from_desc(c):
    d=len(c)-1
    return Poly(sum(int(a)*z**(d-i) for i,a in enumerate(c)), z, domain=ZZ)

def analyze(name, coeffs, k, primes):
    P=poly_from_desc(coeffs); d=P.degree()
    Ps=Poly(z**d*P.as_expr().subs(z,1/z), z, domain=ZZ)  # exact reciprocal
    # safer: reverse coefficients
    Ps=poly_from_desc(list(reversed(coeffs)))
    T=Poly(Ps.as_expr()-P.as_expr(),z,domain=ZZ)
    S=Poly(Ps.as_expr()+P.as_expr(),z,domain=ZZ)
    A,rem=Poly(T.as_expr(),z,domain=ZZ).div(Poly(z*(z-1),z,domain=ZZ))
    print(f"\n== {name}: d={d}, trace coeff k={k}, c1={coeffs[-2]}, c0={coeffs[-1]}")
    print("P(1)=",P.eval(1)," T deg",T.degree(),"rem",rem.as_expr()," A deg",A.degree(),
          "A lead",A.LC(),"A(0)",A.eval(0),"A(1)",A.eval(1))
    # coefficient of z in A = A'(0)
    a1=A.nth(1); L=int(A.LC())
    print("a1=A'(0)=coeff_z =",a1," L=",L," L=c1-k?",int(coeffs[-2]-k))
    F0=2*a1/L**2-(2*k+2)/L-1
    print("F0 adapted 2a1/L^2-(2k+2)/L-1 =",float(F0))
    if primes:
        prod=Poly(1,z,domain=ZZ)
        for p in primes: prod=Poly(prod.as_expr()*cyclotomic_poly(p,z),z,domain=ZZ)
        print("A == prod Phi_p ?", A.as_expr()==prod.as_expr(), "primes",primes)
    # roots of P (numpy, descending coeffs)
    rp=np.roots(np.array(coeffs,dtype=float)); mods=np.sort(np.abs(rp))[::-1]
    print("P root moduli: max",mods[0],"2nd",mods[1],"min",mods[-1],
          "root max-mod",rp[np.argmax(np.abs(rp))])
    # winding of B on unit circle by phase unwrap
    t=np.linspace(0,2*np.pi,20001); zz=np.exp(1j*t)
    Pv=np.polyval(np.array(coeffs,float),zz); Psv=np.polyval(np.array(list(reversed(coeffs)),float),zz)
    ph=np.unwrap(np.angle(Psv/Pv)); print("winding numeric",(ph[-1]-ph[0])/(2*np.pi),"expected",2-d)
    # residues r_zeta for A roots + zeta=1
    def eval_desc(c,x): return np.polyval(np.array(c,float),x)
    Tc=[float(x) for x in T.all_coeffs()]; Tdc=np.polyder(Tc)
    ra=np.roots(np.array([float(x) for x in A.all_coeffs()]))
    print("A roots |.| min/max",np.min(np.abs(ra)),np.max(np.abs(ra)))
    rvals=np.abs(eval_desc(coeffs,ra))/np.abs(np.polyval(Tdc,ra))
    r1=abs(float(P.eval(1)))/abs(float(A.eval(1)))
    print("sum_A r =",rvals.sum()," r1=",r1," total=",rvals.sum()+r1," F0=",float(F0),
          " diff=",rvals.sum()+r1-float(F0))
    print("r1 lower bound 1/|A(1)|=",1/abs(float(A.eval(1))))
    # AM-GM per cyclotomic factor
    tot_lb=1/abs(float(A.eval(1)))
    if primes:
        for p in primes:
            g=Poly(cyclotomic_poly(p,z),z,domain=ZZ); e=g.degree()
            gr=np.roots(np.array([float(x) for x in g.all_coeffs()]))
            prodDp=np.prod(np.abs(np.polyval(Tdc,gr)))
            lb=e*(1.0/(abs(int(g.LC()))**d*prodDp))**(1.0/e)
            actual=np.sum(np.abs(eval_desc(coeffs,gr))/np.abs(np.polyval(Tdc,gr)))
            res=int(resultant(P.as_expr(),g.as_expr(),z))
            prodP=np.prod(np.abs(eval_desc(coeffs,gr)))
            print(f"  Phi_{p}: e={e} LB={lb:.9f} actual_sum_r={actual:.9f} "
                  f"|Res(P,g)|={abs(res)} prod|P(zeta)|={prodP:.9f} ratio={abs(res)/prodP:.9f}")
            tot_lb+=lb
        print("total LB incl r1 bound =",tot_lb," F0=",float(F0)," slack=",float(F0)-tot_lb)

coeff38=[1,2,-1,-13,-37,-74,-123,-182,-247,-313,-376,-435,-489,-537,-577,-607,-625,-630,-621,-599,-566,-525,-479,-431,-382,-333,-285,-239,-195,-153,-113,-77,-47,-24,-8,1,4,3,1]
analyze("degree38 trace-2",coeff38,2,[2,3,5,7,11,13])

# degree16: exponents 16..0
c16=[0]*17
terms={16:1,15:1,14:-1,13:-4,12:-6,11:-7,10:-7,9:-7,8:-6,7:-4,6:-2,5:-1,4:0,3:1,2:2,1:2,0:1}
for e,v in terms.items(): c16[16-e]=v
analyze("degree16 trace-1",c16,1,[2,3,5,7])

# Generic algebraic identity test (not Pisot): signed residues of H sum to -2*F0
print("\n== generic signed-residue identity ==")
for name,coeffs in [("caseA c0=+1",[1,2,1,0,0,4,1]),("caseB c0=-1",[1,2,1,0,2,-4,-1])]:
    P=poly_from_desc(coeffs); d=P.degree(); Ps=poly_from_desc(list(reversed(coeffs)))
    if coeffs[-1]==1:
        D=Poly(Ps.as_expr()-P.as_expr(),z,domain=ZZ)
        A,_=D.div(Poly(z*(z-1),z,domain=ZZ)); L=int(A.LC()); a1=int(A.nth(1))
        F0=2*a1/L**2-6/L-1; sign=+1  # Res H = +2P/(z D')
    else:
        D=Poly(Ps.as_expr()+P.as_expr(),z,domain=ZZ)
        A,_=D.div(Poly(-z,z,domain=ZZ)); L=int(A.LC()); a1=int(A.nth(1))
        F0=2*a1/L**2-4/L-1; sign=-1  # Res H = -2P/(z D')
    Dc=[float(x) for x in D.all_coeffs()]; Ddc=np.polyder(Dc)
    roots=np.roots(Dc); roots=roots[np.abs(roots)>1e-8]
    res=np.sum(sign*2*np.polyval(np.array(coeffs,float),roots)/(roots*np.polyval(Ddc,roots)))
    print(name,"D deg",D.degree(),"A deg",A.degree(),"L",L,"a1",a1,"F0formula",F0,
          "sum signed Res(H,zeta!=0)",res,"-2F0",-2*F0)
