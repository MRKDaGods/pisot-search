#!/usr/bin/env python3
"""Brief checks for handoff claim groups 2+3 (non-units). Run with nice."""
import numpy as np
import sympy as sp

# 1. Symbolic S/T coefficients and symmetry, d=3..9
for d in range(3, 10):
    z = sp.symbols('z')
    a = sp.symbols('a0:%d' % d)
    coeff = {i: a[i] for i in range(d)}
    coeff[d - 1] = 2
    P = z**d + sum(coeff[i] * z**i for i in range(d))
    Pstar = sp.expand(z**d * P.subs(z, 1 / z))
    S, T = sp.expand(Pstar + P), sp.expand(Pstar - P)
    assert sp.expand(z**d * S.subs(z, 1 / z) - S) == 0      # palindromic
    assert sp.expand(z**d * T.subs(z, 1 / z) + T) == 0      # anti-palindromic
    assert sp.Poly(S, z).all_coeffs()[:2] == [a[0] + 1, a[1] + 2]
    assert sp.Poly(T, z).all_coeffs()[:2] == [a[0] - 1, a[1] - 2]
print("symbolic S/T: OK")

# 2. Window arithmetic at d=37: endpoints <-> sum-y bounds
pos = {2:(9,27),3:(16,40),4:(25,52),5:(36,66),6:(49,80),7:(64,95),
       8:(81,109),9:(100,124),10:(121,139),11:(144,154)}
neg = {-2:(-21,-8),-3:(-32,-15),-4:(-43,-24),-5:(-55,-35),-6:(-67,-48),
       -7:(-78,-63),-8:(-91,-80),-9:(-103,-99)}
d = 37
assert all(lo == (c0 + 1)**2 for c0, (lo, hi) in pos.items())
assert all(hi == -abs(c0) * (abs(c0) + 2) for c0, (lo, hi) in neg.items())
for c0, (lo, hi) in pos.items():
    L = c0 + 1
    print(f"c0={c0:3d} L={L:2d} sumy in [{d-(hi+2)/L:.4f}, {d-(lo+2)/L:.4f}]"
          f"  implied Smin in ({d-(hi+3)/L:.4f}, {d-(hi+2)/L:.4f}]")
for c0, (lo, hi) in neg.items():
    L = abs(c0) + 1
    print(f"c0={c0:3d} L={L:2d} sumy in [{d-2+(lo-2)/L:.4f}, {d-2+(hi-2)/L:.4f}]"
          f"  implied Smin in ({d-2+(lo-3)/L:.4f}, {d-2+(lo-2)/L:.4f}]")

# 3. Synthetic Pisot-like root sets (real coeffs, trace -2, prescribed c0):
#    S/T root locations; c1 vs Schur bound c1 > c0^2+2c0-1 (c0>0).
def synth(d, beta, target, real_sign):
    npairs = (d - 1) // 2
    has = (d - 1) % 2
    rho = (target / beta) ** (1 / (d - 1))
    need = -2 - beta - (real_sign * rho if has else 0)
    cosv = need / (2 * rho * npairs)
    if abs(cosv) >= 1:
        return
    roots = [beta] + ([real_sign * rho] if has else [])
    th = np.arccos(cosv)
    for _ in range(npairs):
        roots += [rho * np.exp(1j * th), rho * np.exp(-1j * th)]
    coeff = np.poly(np.array(roots)).real
    c1, c0 = coeff[-2], coeff[-1]
    out = []
    for name, poly in [('S', coeff[::-1] + coeff), ('T', coeff[::-1] - coeff)]:
        r = np.roots(poly)
        off = sorted([round(x.real, 3) for x in r if abs(abs(x) - 1) > 1e-4])
        out.append(f"{name}: {len(r)-len(off)} unit, off-unit real {off}")
    print(f"d={d} beta={beta} c0={c0:.2f} c1={c1:.3f} "
          f"(c0+1)^2-1={(c0+1)**2-1:.1f} | " + "; ".join(out))

synth(12, 2.01, 2, 1)   # c1 -> 7+ : Schur bound sharp, below (c0+1)^2=9
synth(12, 3.0, 2, 1)    # c0>0: S positive pair, T negative pair
synth(12, 3.0, 2, -1)   # c0<0: S negative pair, T all unit
synth(13, 3.0, 2, 0)    # c0<0 odd d
