# A Pisot polynomial for every member of the prime recurrence

Proof draft for independent review · 19 December 2026

## Theorem

Let [m](z)=1+z+...+z^(m-1), and let p₁,p₂,...=2,3,5,7,11,... be the primes. Set Aₖ(z)=∏ⱼ₌₁²ᵏ⁺² [pⱼ](z). Define

P₁(z)=z¹⁶+z¹⁵−z¹⁴−4z¹³−6z¹²−7z¹¹−7z¹⁰−7z⁹−6z⁸−4z⁷−2z⁶−z⁵+z³+2z²+2z+1.

For k≥1 take a=p₂ₖ₊₃, b=p₂ₖ₊₄ and define

Pₖ₊₁(z)=[a](z)[b](z)Pₖ(z)−zAₖ(z)[a+b](z).  (1)

Claim: Every Pₖ is the minimal polynomial of a Pisot number of trace −k, with degree 3+∑ⱼ₌₁²ᵏ⁺²(pⱼ−1). This does not establish minimal degree for a given trace. No novelty claim is made.

## Base case

McKee and Smyth prove that P₁ is a Pisot polynomial of degree 16 and trace −1 [1, §9.1]. It is monic, P₁(0)=1 and P₁(1)=−37. Direct multiplication gives

P₁*(z)−P₁(z)=z(z−1)A₁(z), where P₁*(z)=z¹⁶P₁(1/z).  (2)

Also gcd(P₁,A₁)=1. An exact certificate is Euclidean division modulo 2. The descending coefficient strings for P₁ and A₁ are 11100111000101001 and 10111011011101. The successive nonzero remainder strings are:

1110110101
110011011
10000011
11110
1011
11
1

Both polynomials are monic, so coprimality modulo 2 proves coprimality over Q, and hence they have no common complex root.

## Induction hypothesis

Suppose P=Pₖ is a monic integer polynomial of degree d, with P(0)=1, P(1)<0, exactly one root outside the closed unit disk, and all other roots strictly inside. Suppose also A=Aₖ is monic, reciprocal, of degree d−3, coprime to P, and

P*(z)−P(z)=z(z−1)A(z).  (3)

The base case satisfies all these conditions. Let a,b be the next two distinct primes, absent from A, and put B=[a][b], C=[a+b], D=d+a+b−2. For real t in [0,1] define

Fₜ(z)=B(z)P(z)−t zA(z)C(z).  (4)

The target polynomial is F₁=Pₖ₊₁. Every Fₜ is monic of degree D with constant coefficient 1.

## Reciprocal identity and exclusion of unit-circle roots

For a polynomial F of degree D set F*(z)=zᴰF(1/z). A and C are reciprocal. Because deg A=d−3 and deg C=a+b−1, zAC has degree D−1 and is reciprocal when reversed as a degree-D polynomial. Hence, for every real t,

Fₜ*−Fₜ=B(P*−P)=z(z−1)AB.  (5)

Suppose t>0 and Fₜ(ζ)=0 with |ζ|=1. Real coefficients give Fₜ*(ζ)=ζᴰ conjugate(Fₜ(ζ))=0. By (5), ζ=1 or ζ is a root of AB. Each case is impossible:

• Fₜ(1)=abP(1)−t(a+b)A(1)<0.
• If A(ζ)=0, then B(ζ)≠0 because the new primes are distinct from the old ones, and P(ζ)≠0 by coprimality. Hence Fₜ(ζ)=B(ζ)P(ζ)≠0.
• If [a](ζ)=0, then A(ζ)≠0 and C(ζ)=[b](ζ)≠0. Hence Fₜ(ζ)=−tζA(ζ)C(ζ)≠0. The b case is identical.

Thus Fₜ has no roots on the unit circle for 0<t≤1. The same evaluations at t=1 prove gcd(F₁,AB)=1. Equation (5), deg(AB)=D−3 and F₁(1)<0 establish the algebraic induction hypotheses for the next step.

## Motion of the new roots

At t=0, F₀=[a][b]P. The newly added roots are the distinct simple nontrivial a-th and b-th roots of unity. P has no unit-circle roots, so none coincides with an inherited root.

Let ζ≠1 be an a-th root of unity and z(t) the local root of Fₜ with z(0)=ζ. The implicit function theorem applies. Since C(ζ)=[b](ζ) and [a]'(ζ)=aζ⁻¹/(ζ−1), differentiating (4) yields

z'(0)/ζ = ζ(ζ−1)A(ζ)/(aP(ζ)) = (P*(ζ)/P(ζ)−1)/a.  (6)

For |ζ|=1, |P*(ζ)/P(ζ)|=1. The quotient is not 1, since equation (3) and A(ζ)≠0 give P*(ζ)−P(ζ)≠0. Therefore Re(z'(0)/ζ)<0. Equivalently, the derivative at t=0 of |z(t)|² is negative. Each new a-th root moves strictly inside the unit circle for sufficiently small positive t. The same argument applies to the b-th roots.

The inherited roots remain on their original sides of the circle for sufficiently small positive t by continuity of polynomial roots and their positive separation from the circle. Hence, for sufficiently small t>0, Fₜ has exactly one root outside and all other roots inside. No root can cross the unit circle for t in (0,1] by (5). The argument principle therefore makes the root count constant on (0,1], and F₁ has exactly one outside root with every other root strictly inside.

## Pisot property, irreducibility, degree and trace

The unique outside root is real, because a nonreal root would have a distinct conjugate outside too. It is greater than 1 because F₁(1)<0 and F₁(z) tends to +∞ as z tends to +∞.

If F₁ factored nontrivially over Z into monic factors, some nonconstant factor would omit that outside root. All its roots would lie strictly inside the unit disk, so its nonzero integer constant coefficient would have magnitude less than 1, impossible. Thus F₁ is irreducible and its outside root is Pisot.

The degree rises by (a−1)+(b−1). In descending powers, the second coefficient of BP is k+2 and that of zAC is 1, so the second coefficient of F₁ is k+1. Its trace is therefore −(k+1). Induction proves the claim and the degree formula.

## Requests for independent review

1. Check (2), the modulo-2 certificate, and the recurrence indexing.
2. Check the reversal degree D of zAC and the derivative (6).
3. Check the unit-circle exclusion for all t>0 and continuity of inherited roots at t=0.
4. Verify that the proof establishes irreducibility and excludes all unit-circle roots.
5. Search the literature for this exact recurrence or induction before asserting novelty.

[1] J. McKee and C. Smyth, “Salem Numbers and Pisot Numbers via Interlacing,” Canadian Journal of Mathematics 64 (2012), 345–367, §9.1, https://doi.org/10.4153/CJM-2011-051-2.

