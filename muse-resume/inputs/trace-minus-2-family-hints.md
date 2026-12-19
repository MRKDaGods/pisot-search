# Trace −2 search — hints from the degree-38 family polynomial

These are **ranking hints**, not necessary conditions. Do not exclude a candidate from an exhaustive search because it scores poorly or lacks one of these features. Continue to apply the existing exact sieve and Pisot verification independently. Record search order, scores and results in the existing journal.

## 1. Reciprocal-difference structure

For monic degree-d P, define P*(z)=z^d P(1/z). The degree-38 family example satisfies

    P*(z) − P(z) = z(z−1)[2](z)[3](z)[5](z)[7](z)[11](z)[13](z),

where [n](z)=1+z+...+z^(n−1).

Possible ranking signals:

- Count exact divisibility of P*−P by [2], [3], [5], [7], [11] and [13]. These are cyclotomic polynomials for the listed primes.
- Consider small remainders as a softer, separately reported signal. Define the remainder norm and coefficient convention before comparing scores.
- Explore other small cyclotomic factor combinations, including combinations with fewer factors and lower degree.

Use exact integer arithmetic for divisibility. A candidate with no matching factors remains eligible for exact testing.

## 2. Bump, zero and dominant root

For Q(u)=P(u/2), the degree-38 target has approximately:

- local maximum at u=0.68410045, height 2.15657202;
- following positive interior zero at u=0.99201794, corresponding to x≈0.49600897;
- dominant real root β≈3.00138694.

Use distances from these values or a sampled-curve distance as ranking hints. Record weights, search intervals, precision and tolerances. Place candidates with missing or ambiguous features in a separate queue; do not discard them.

## 3. Behavior at −1 and unit status

The degree-38 example has P(−1)=1 and P′(−1)=−20. For an even-degree candidate, closeness to P(−1)=1 and to P′(−1)=−(d+2)/2 may be useful ranking signals. The equalities hold for the corresponding constructed family members and have not been proved necessary for all candidates.

The example has constant coefficient P(0)=1. Prioritizing unit candidates may be useful, but retain nonunit candidates in an exhaustive search.

## Suggested integration

Keep three independent scores for reciprocal-difference structure, bump/zero shape, and behavior at −1. Log them separately so their predictive value can be measured. Compare candidate rankings against exact root-test results, and eventually process all candidates if claiming completeness.

The separate exact sieve at −1 is a necessary-condition test; these hints do not replace it.

