#!/usr/bin/env python3
"""Hint scores for trace -2 enumeration prefix tasks. RANKING ONLY.

Family example: degree-38 P, padded F=zP to N=39 (m=19). Its a/b have
root sum 36 (between the search cases S=35 a-case and S=37 b-case),
e_m(a)=1, e_m(b)=3. Coefficients computed exactly (see README_RACE.md):
  a e_i: 1,36,591,5869,...  u-coeffs a2=-21,a3=55
  b e_i: 1,36,593,5927,...  u-coeffs a2=-19,a3=45
Scores are kept separate:
  s1_cyclotomic_proxy: log-distance of normalized (E2,E3) to family.
     (Exact cyclotomic divisibility of P*-P does NOT translate to a(t_j)=0
      under padding; see README. This is a moment-proximity proxy only.)
  s2_shape_proxy: normalized power-sum (p2,p3) distance to family.
     (Bump/zero/dominant-root are pair (a,b) conditions at t>4; proxy only.)
  s3_unit_minus1: |log U - log target|, U=E_k*(E_k/E_{k-1})^(m-k) is the
     Newton future-product upper bound on e_m; target e_m=1 (a-case,
     |P(-1)|=1) or 3 (b-case family value k+2). Small U forces small e_m.
Lower is more family-like. No task is ever excluded by score.
"""
import math

FAMILY = {  # req=0 -> a, req=1 -> b ; m=19, root sum 36
    0: {"e": [1, 36, 591, 5869, 39425], "u_prefix": [-21, 55], "em": 1},
    1: {"e": [1, 36, 593, 5927, 40189], "u_prefix": [-19, 45], "em": 3},
}
FAMILY_M = 19

def prefix_to_e(m, S, coord, prefix):
    """Return [e1,e2,...] r-coordinate elementary symmetric values known
    from a task prefix [e2,e3,...] (r) or [a2,a3,...] (u)."""
    if coord == "r":
        return [S] + list(prefix)
    T = 2 * m - S
    a = [1, -T] + list(prefix)  # a0,a1,a2,...
    e = []
    for i in range(1, len(a)):
        ei = sum(math.comb(m - j, i - j) * 2 ** (i - j) * a[j] for j in range(i + 1))
        e.append(ei)
    return e

def scores(m, S, req, coord, prefix):
    fam = FAMILY[req]
    e = prefix_to_e(m, S, coord, prefix)
    # normalized E_i = e_i/binom(m,i); family E_i at m=19
    def E(vals, mm, i):
        return vals[i - 1] / math.comb(mm, i) if i - 1 < len(vals) else None
    s1 = 0.0
    for i in (2, 3):
        if i - 1 < len(e) and e[i - 1] > 0:
            s1 += abs(math.log(E(e, m, i) / E(fam["e"][1:], FAMILY_M, i)))
    # power sums p2=S^2-2e2, p3=S^3-3S e2+3e3 (per-root normalized)
    def psums(Sv, e2, e3, mm):
        return ((Sv * Sv - 2 * e2) / mm, (Sv ** 3 - 3 * Sv * e2 + 3 * e3) / mm)
    if len(e) >= 3:
        p = psums(S, e[1], e[2], m)
        pf = psums(36, fam["e"][2], fam["e"][3], FAMILY_M)
        s2 = sum(abs(math.log(max(abs(p[i]), 1e-9) / abs(pf[i]))) for i in range(2))
    else:
        s2 = s1
    # future-product upper bound on e_m from deepest known level
    k = len(e)  # e_k known (e list index k-1), need k>=2
    if k >= 2 and e[k - 1] > 0 and e[k - 2] > 0:
        Ek = e[k - 1] / math.comb(m, k)
        Ek1 = e[k - 2] / math.comb(m, k - 1)
        U = Ek * (Ek / Ek1) ** (m - k) if Ek1 > 0 else float("inf")
        s3 = abs(math.log(max(U, 1e-12) / fam["em"]))
    else:
        U, s3 = None, 0.0
    return {"s1_cyclotomic_proxy": round(s1, 6), "s2_shape_proxy": round(s2, 6),
            "s3_unit_minus1": round(s3, 6), "em_upper_bound": U,
            "combined": round(s1 + s2 + s3, 6)}

def candidate_scores(e_list, m, req):
    """Score a full candidate from its e_1..e_m list (r-coordinates).
    Exact translations: e_m(a)=|P(-1)|-type quantity; see README."""
    fam = FAMILY[req]
    return {"em": e_list[-1], "em_target": fam["em"],
            "s3_unit_minus1": abs(math.log(max(e_list[-1], 1) / fam["em"]))}
