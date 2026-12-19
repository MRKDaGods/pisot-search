#!/usr/bin/env python3
import math
from math import lgamma, log, exp, factorial
# Selberg beta=1 on [0,1]^t: prod_{j=0}^{t-1} Gamma(1+(j+1)/2)Gamma(1+j/2)^2/Gamma(1+(t+j)/2) ??? verify t=1: Gamma(1.5)Gamma(1)^2/Gamma(1.5)=1 ok. t=2: j0: G1.5/G2=0.886; j1:G2*G1.5^2/G2.5=0.785/1.329=0.591; prod=0.524. Direct int int |x-y|=1/3. So formula wrong factor.
# Correct Selberg: S_n(a,b,g)=prod_{j=0}^{n-1} G(a+jg)G(b+jg)G(1+(j+1)g)/[G(a+b+(n+j-1)g)G(1+g)]
# a=b=1,g=1/2: term=G(1+j/2)^2 G(1+(j+1)/2)/[G(2+(n+j-1)/2)G(3/2)]
def logS01(t):
    s=0.0
    for j in range(t):
        s+=2*lgamma(1+j/2)+lgamma(1+(j+1)/2)-lgamma(2+(t+j-1)/2)-lgamma(1.5)
    return s
for t in range(1,9):
    print('t',t,'S01',exp(logS01(t)))
# count approx L^t/t! * 4^{t+t(t-1)/2} S01(t)  (no sum constraint)
def logcount(t,L):
    return t*log(L)-lgamma(t+1)+(t+t*(t-1)/2)*log(4)+logS01(t)
print("\nSelberg no-sum-constraint count approx, and ratio t->t+1 (L=1 base):")
for t in range(4,19):
    print(t, f"{exp(logcount(t,1)):.3g}", 'ratio_next', f"{exp(logcount(t+1,1)-logcount(t,1)):.3f}")
print("\ncompare actual B1 t7: L2 730 L3 7573 L4 15972 ; A1/B0 t7 L5 1670")
for L in range(2,16):
    print('L',L,'selberg t7',f"{exp(logcount(7,L)):.3g}",'t10',f"{exp(logcount(10,L)):.3g}",'t13',f"{exp(logcount(13,L)):.3g}",'t17',f"{exp(logcount(17,L)):.3g}")
# constant-ratio extrapolation from last observed per family
# B1 (most permissive, d=2t+3): t6 counts L2..11, t7 L2..4
B1_6={2:225,3:1649,4:2627,5:4196,6:2741,7:1861,8:606,9:213,10:39,11:2}
B1_7={2:730,3:7573,4:15972}
B1_5={2:66,3:330,4:384,5:479,6:264,7:138,8:33,9:6,10:1}
print("\nconst-ratio extrap B1 to t17 (ratio from t5->6 or 6->7):")
tot=0
for L in range(2,12):
    if L in B1_7: base,bt,ratio=B1_7[L],7,B1_7[L]/B1_6[L]
    else: base,bt,ratio=B1_6[L],6,B1_6[L]/B1_5[L]
    est=base*ratio**(17-bt); tot+=est
    print('L',L,'ratio',round(ratio,2),'t17~',f"{est:.3g}")
print('sum L2..11 t17 B1 const-ratio',f"{tot:.3g}")
# A1/B0 family t7 counts
A1_7={2:74,3:746,4:1066,5:1670,6:871,7:456,8:92,9:15,10:1}
A1_6={2:21,3:147,4:149,5:173,6:75,7:29,8:4}
print("\nconst-ratio extrap A1(=B0 Q) to t17:")
tot=0
for L in range(2,9):
    ratio=A1_7[L]/A1_6[L]; est=A1_7[L]*ratio**10; tot+=est
    print('L',L,'ratio',round(ratio,2),'t17~',f"{est:.3g}")
print('sum',f"{tot:.3g}")
# cumulative const-ratio all t<=17 both cases approx: geometric sums dominated last term * ratio/(ratio-1)
# nodes/Q ratio
print("\nnodes per Q top tasks: B7,1L4",4142273/15972,"A7,1L5",1166815/1670,"B6,1L5",277783/4196)
print("elapsed per Q: B7,1L4",870/15972,"s")
# F0 / volume table
print("\nE0=F0^n/(n!2^n) lower-bound scale (times Qfactors>=1, A1 x8):")
for n in [10,13,15,16,17,18]:
    print('n',n, {F0:f"{F0**n/(factorial(n)*2**n):.2g}" for F0 in [1,2,3,4,5,7,8]})
