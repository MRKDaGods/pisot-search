import mpmath as mp
from sympy import Poly, symbols, cyclotomic_poly, ZZ, rem
z=symbols('z')
A=Poly(1,z,domain=ZZ)
for p in [2,3,5,7,11,13]:
    A=Poly(A.as_expr()*cyclotomic_poly(p,z),z,domain=ZZ)
S=Poly(-z*A.as_expr(),z,domain=ZZ)
# omega*S'(omega) reduced mod Phi_3=z^2+z+1, exact in Z[omega]
expr=Poly(z*S.diff().as_expr(),z,domain=ZZ)
r=rem(expr.as_expr(), cyclotomic_poly(3,z), z)
print('omega*Sprime(omega) mod Phi3 =', r, ' (claim 1-omega)')
# sublattice: P(omega)=a+b*omega, r=(a+b w)/(1-w) real => a+b=0, r=a
# verify algebra symbolically with basis {1,w}, w^2=-1-w
def mul(x,y): # (a+bw)(c+dw)
    a,b=x; c,d=y
    return (a*c-b*d, a*d+b*c-b*d)
# (a+bw)(2+w)/3 where 2+w=conj(1-w), norm(1-w)=3
for a,b in [(1,-1),(2,-2),(5,-5),(1,0),(0,1)]:
    num=mul((a,b),(2,1))
    print(f'a={a} b={b}: (a+bw)/(1-w)=({num[0]}+{num[1]}w)/3')
# LB arithmetic
terms={2:mp.mpf(1),3:2/mp.sqrt(3),5:4/mp.mpf(5)**(mp.mpf(3)/4),
       7:6/mp.mpf(7)**(mp.mpf(5)/6),11:10/mp.mpf(11)**(mp.mpf(9)/10),
       13:12/mp.mpf(13)**(mp.mpf(11)/12)}
print('AMGM terms', {p:float(v) for p,v in terms.items()}, 'sum', float(sum(terms.values())))
terms[3]=mp.mpf(2)
print('tightened sum', float(sum(terms.values())), '> F0=7')
# Case A analogue: omega*T'(omega), T=z(z-1)A
T=Poly(z*(z-1)*A.as_expr(),z,domain=ZZ)
exprA=Poly(z*T.diff().as_expr(),z,domain=ZZ)
print('caseA omega*Tprime(omega) mod Phi3 =', rem(exprA.as_expr(), cyclotomic_poly(3,z), z),
      ' => r=P(w)/(-3w), min positive r=1/3, pair>=2/3 = AMGM term, no tightening')
