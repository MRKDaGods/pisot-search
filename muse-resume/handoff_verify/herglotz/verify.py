#!/usr/bin/env python3
"""Exact / brief verification of handoff claim 1 (Herglotz family).
Polynomials as coeff lists low->high, Python ints (exact)."""
from fractions import Fraction
import math

def primes(n):
    ps, c = [], 2
    while len(ps) < n:
        if all(c % p for p in ps if p * p <= c):
            ps.append(c)
        c += 1
    return ps

def mul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r

def add_scaled(acc, poly, scale, shift=0):
    need = shift + len(poly)
    if len(acc) < need:
        acc += [0] * (need - len(acc))
    for i, x in enumerate(poly):
        acc[shift + i] += scale * x
    return acc

def construct(ps, m):
    """Return P, T, S=FT coeff lists low->high, exact ints.
    FT = (-2+2z^2)(z-1)Prod - sum_j z(1+z^{p_j})Prod_{i!=j} + m z(1+z)Prod
    T  = z(z-1)Prod ;  P = (FT - T)/2"""
    prod = [1]
    for p in ps:
        prod = mul(prod, [1] * p)          # [p] = 1+...+z^{p-1}
    # T = (z^2 - z) Prod
    T = add_scaled(add_scaled([], prod, -1, 1), prod, 1, 2)
    # A = (-2+2z^2)(z-1)Prod = (2 -2z -2z^2 +2z^3) Prod
    FT = []
    for shift, c in enumerate([2, -2, -2, 2]):
        FT = add_scaled(FT, prod, c, shift)
    for j, p in enumerate(ps):
        sub = [1]
        for i, q in enumerate(ps):
            if i != j:
                sub = mul(sub, [1] * q)
        FT = add_scaled(FT, sub, -1, 1)        # -z * Prod_{!=j}
        FT = add_scaled(FT, sub, -1, 1 + p)    # -z^{1+p} * Prod_{!=j}
    FT = add_scaled(FT, prod, m, 1)            # + m z Prod
    FT = add_scaled(FT, prod, m, 2)            # + m z^2 Prod
    n = max(len(FT), len(T))
    FT += [0] * (n - len(FT)); T += [0] * (n - len(T))
    assert all((a - b) % 2 == 0 for a, b in zip(FT, T)), "parity fails"
    P = [(a - b) // 2 for a, b in zip(FT, T)]
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    return P, T, FT

def deg(P): return len(P) - 1

P60 = primes(60)
print("p58,p59,p60 =", P60[57], P60[58], P60[59])
for r in (4, 6, 8, 10, 58, 59, 60):
    s = sum(Fraction(1, p) for p in P60[:r])
    d = 3 + sum(p - 1 for p in P60[:r])
    print(f"r={r}: sum1/p = {float(s):.12f}  (>2: {s > 2})  "
          f"3+sum(p-1) = {d}  exact sum>2 check num-den sign: {s.numerator - 2*s.denominator}")
print("D(k)=3+sum_{j<=2k+2}(p_j-1) for k=1..8:",
      [3 + sum(p - 1 for p in P60[:2*k+2]) for k in range(1, 9)])
print("D(29) (r=60,m=1) =", 3 + sum(p - 1 for p in P60[:60]),
      " alt (r=59,m=2) =", 3 + sum(p - 1 for p in P60[:59]),
      " margin =", (3 + sum(p - 1 for p in P60[:60])) - (3 + sum(p - 1 for p in P60[:59])),
      "= p60-1 =", P60[59] - 1)

known38 = [1,2,-1,-13,-37,-74,-123,-182,-247,-313,-376,-435,-489,-537,-577,-607,
           -625,-630,-621,-599,-566,-525,-479,-431,-382,-333,-285,-239,-195,-153,
           -113,-77,-47,-24,-8,1,4,3,1]   # high->low as given
for r, m in ((4, 1), (6, 1)):
    P, T, FT = construct(P60[:r], m)
    d = deg(P)
    # checks: monic, c0, trace, P*+P=FT, P*-P=T (T padded to deg d)
    Pstar = P[::-1]
    S_chk = [a + b for a, b in zip(Pstar, P)]
    D_chk = [a - b for a, b in zip(Pstar, P)]
    Tpad = T + [0] * (d + 1 - len(T))
    print(f"\nr={r},m={m}: deg={d} (formula {3+sum(p-1 for p in P60[:r])}), "
          f"leading={P[-1]}, c0={P[0]}, coeff_{{d-1}}={P[-2]}, trace={-P[-2]} "
          f"(formula {-(r+m-3)//2}), c1={P[1]}")
    print("  P*+P==FT:", S_chk == FT[:d+1], " P*-P==T:", D_chk == Tpad,
          " sum1/p>m:", sum(Fraction(1,p) for p in P60[:r]) > m,
          f"({float(sum(Fraction(1,p) for p in P60[:r])):.6f} vs {m})")
    print("  P high->low:", P[::-1])
    if r == 6:
        print("  matches known degree-38 list:", P[::-1] == known38)

# beta for r=59,m=2 via F(x)=1, x>1, stable form:
# F(x)=2x-2/x-r+m - sum 2/(x^p-1) + 2m/(x-1)
def Fminus1(x, r, m, ps):
    s = sum(2.0 / math.expm1(p * math.log(x)) if p * math.log(x) < 700 else 0.0
            for p in ps)
    return 2*x - 2/x - r + m - s + 2*m/(x - 1) - 1
lo, hi = 28.0, 29.0
for _ in range(200):
    mid = (lo + hi) / 2
    if Fminus1(mid, 59, 2, P60[:59]) < 0: lo = mid
    else: hi = mid
print(f"\nbeta(r=59,m=2): bracket [{lo:.12f}, {hi:.12f}]  "
      f"F(lo)-1={Fminus1(lo,59,2,P60[:59]):.3e} F(hi)-1={Fminus1(hi,59,2,P60[:59]):.3e}")
for x in (28.96424, 28.96425):
    print(f"  F({x})-1 = {Fminus1(x,59,2,P60[:59]):.6e}")

# small-case numeric roots (sanity only; proof is analytic)
try:
    import numpy as np
    for r, m in ((4, 1), (6, 1)):
        P, _, _ = construct(P60[:r], m)
        roots = np.roots([float(c) for c in P[::-1]])
        mags = sorted((abs(z) for z in roots), reverse=True)
        beta = max(roots, key=lambda z: z.real)
        print(f"numeric r={r}: beta={beta.real:.12f} (imag {beta.imag:.2e}), "
              f"largest other |root|={mags[1]:.12f}, #|root|>1: {sum(1 for v in mags if v > 1)}")
except Exception as e:
    print("numpy root check skipped:", e)
