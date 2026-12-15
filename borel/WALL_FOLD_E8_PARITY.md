# An odd meridian for every nontrivial irreducible E8 character

## Theorem and scope

Let \(G\) be complex simple of type \(E_8\), let \(\lambda\ne0\) be any dominant integral weight, and use the [Kostant–Michor map](https://arxiv.org/abs/math/0109066) of \(V_\lambda\). On the ordered torus its geometric inverse group contains an **odd permutation**, realized by a meridian about a nonconical irreducible branch divisor. This holds also over the simultaneous Weyl quotient and the Lie algebra. In particular, proving alternating containment on the ordered torus would suffice for the full symmetric answer for each such weight.

Here is the more precise geometric statement. On the compact circle in direction \(a=\omega_1^\vee=2e_8\) the axial coordinate of the map, divided by \(i\) and with positive real normalization, attains its maximum at a unique point. This maximum is positive and nondegenerate. The transverse log Hessian of the character there is positive definite. Thus the full map has an ordinary fold there. On the resulting branch, the sum of **ramification indices minus one** over geometric critical inverses of a general point is odd.

This is a project deduction extending the [open-chamber proof](E8_REGULAR_SYMMETRIC.md) to every wall. There is no finite exception. We use the Weyl formula, the degrees of Weyl invariants ([Talamini](https://doi.org/10.1016/j.jalgebra.2018.01.017)), and [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) as published inputs. This particular argument leaves open the number of critical points on the selected branch and possible additional branch components. Oddness alone gives neither primitivity nor a transposition.

## Why the scalar assertion proves oddness

In covector coordinates use \(F=D\chi_\lambda\), the logarithmic gradient. The trace form changes the target by a fixed invertible linear identification. It is positive in the real weight frame. The derivative at the identity is invertible. There are no central lifts to restore, since \(P=Q\).

Use the elementary abelian two-group of even sign changes on the first seven Euclidean positions. Its whole fixed subgroup in the torus is the circle complexified. Indeed differences between a half root and its image under a sign change in two of those positions give all \(D_7\) roots. They generate the full perpendicular intersection with the \(E_8\) lattice. Pairing with \(a\) identifies the quotient with \(\mathbb Z\).

The transverse Hessian does not mix with the fixed line by symmetry. At a simple extremum on that line the nonzero transverse determinant gives an ordinary fold, by solving in the transverse coordinates. Its normal is axial and pairs nontrivially with the image, so the branch is nonconical. There is no divisorial escape above a general point. Indeed the residue of \(d\chi=F\cdot d\log t\) at a place over such a divisor forces any nonzero order vector to annihilate the general target, which would make that divisor a linear hyperplane through zero.

Apply the [weighted compact parity argument](WEYL_PARITY_AUDIT.md) to the **specified smooth branch germ**. For clarity, count each generic critical inverse with weight \(e-1\), its contribution to the meridian sign exponent. The action preserves these weights. Include \(t\mapsto1/\bar t\), since self-duality gives \(F(1/\bar t)=-\overline{F(t)}\). The resulting group still has two-power order and preserves the germ. Embed the branch field into an iterated Laurent field in transverse eigenparameters, chosen real for this compact involution by scaling. Decompose the generic critical inverse algebra on reduced points into fields there, with the same ramification weights. Every nonfixed orbit contributes even weighted degree.

On a fixed factor the unique extension of each successive complete discrete valuation is invariant. A first nonzero vector of character orders would be axial and would annihilate the final target by the same residue identity. Thus all orders vanish and reduction gives an actual torus point, fixed also by compact conjugation. The prescribed maximum has only one compact preimage on the fixed circle. Exactly one generic point reduces there. Indeed the critical equations given by the transverse outputs and the Jacobian determinant have invertible linearization there. The fold gives a section and successive unit-Jacobian lifting excludes any other reduction to that point, including among conjugate embeddings. Its component has \(e=2\), so the total is odd. This counts higher ramification correctly even if the full determinant has repeated factors.

Passing from the ordered map to the quotient retains ordered permutations by pullback over the free Weyl open. For regular semisimple target \(h\), equivariance puts each inverse in its torus, since it centralizes its own image. Thus loops on the ordered Cartan in the corresponding open transport those same inverse points for the full group map.

## Normalization and moments

Choose a weight \(\mu\) with multiplicity divided by dimension as probability. Put
\[
 X=(\mu,a),\quad \sigma^2=E X^2,\quad U=X/\sigma,\quad
 M_{2j}=E U^{2j},\quad t=\sigma\theta,\quad
 f(t)=E[U\sin(tU)] .
\]
The spectrum is symmetric and \(a\) is primitive. The function \(f\) is odd, of period \(2\pi\sigma\), and is a positive multiple of the indicated axial coordinate on \(\exp(i\theta a)\). We will prove uniqueness of its positive maximum on the entire circle, attained at some \(0<t_*<1.35\).

For \(x=\lambda+\rho,\ Q=(x,x)\), put
\[
 S_j=\sum_{\alpha>0}(\alpha,x)^j,\qquad
 u=S_8/Q^4,\qquad z=620/(Q-620).
\]
The invariant degrees through ten are generated by degrees two and eight. In particular \(S_4=18Q^2,\ S_6=15Q^3\) by evaluation at \(\rho\). Cauchy–Schwarz and \((\alpha,x)^2\le 2Q\) give
\[
                   25/2\le u\le 30 .
\]
This wider angular interval suffices because we bound the Taylor polynomials jointly.

Use the [Weyl alternant computation](E8_AXIS_MOMENTS.md), whose algebraic identities apply to **every** nonzero dominant weight. In the notation of that note, \(B_j(x)=c_j(u)Q^j\) through \(j=5\). The coefficient table and the derivation are there. We also reconstruct the table in the accompanying exact check. In particular
\[
 \sigma^2=(Q-620)/62,\qquad
 M_4=2.976-0.048z,\qquad
 M_{2j}=c_j(u)[62(1+z)]^j
  -\sum_{k<j}{2j\choose 2k}M_{2k}B_{j-k}(\rho)(z/10)^{j-k}.
\]
Consequently the moments through order ten are affine in \(u\).

At the maximum let \(V\) denote any transverse weight coordinate rescaled to unit variance. The fourth moment is rotationally invariant by the basic degrees, so polarization gives \(E[V^2U^2]=M_4/3\). It follows that
\[
                 E[V^2\cos(t_*U)]\ge1-t_*^2M_4/6>0
\]
as soon as \(t_*<1.35\). This proves the transverse assertion simultaneously in every direction.

## The entire range \(\sigma^2\ge5\)

Now \(0<z\le2\). All terminating decimals below are exact. Set
\[
 h=1.07,\quad c=0.605,\quad T=1.815+0.1325z,\quad
 P_j(t)=\sum_{k=0}^{j}
       \frac{(-1)^k M_{2k+2}t^{2k+1}}{(2k+1)!}.
\]
Alternating Taylor inequalities follow globally by successive integrations of \(1-\cos y\ge0\) for \(y\ge0\). Applying them to \(t|U|\) gives the following tests on the initial interval.

* \(f(1)\ge P_3(1)>c\).
* \(f'(0)=1\) and for \(0<t\le h\), \(f''(t)\le-t(M_4-t^2M_6/6)<0\).
* On \([h,1.5]\) we have \(f'(t)\le P_4'(t)<0\).
* On \([1.5,T]\) we have \(f(t)\le P_4(t)<c\).

The strict polynomial inequalities are certified over the entire box. At \(u=25/2,30\) substitute \(z=2s\) and write \(t\) by affine interpolation in its displayed interval, with parameter \(b\). Each required positive difference has strictly positive tensor Bernstein coefficients on \(0\le b,s\le1\). For degree \(n\) in one variable a power \(x^j\) contributes \(\binom{k}{j}/\binom n j\) to coefficient \(k\), with tensor products for the two variables. This works also when the right endpoint \(T\) depends on \(z\). The exact verifier checks every coefficient. Affineness proves the intermediate \(u\) cases. In the test for \(f''\) use \(M_4-h^2 M_6/6\).

Negative values cannot tie the peak in this interval. For \(y\ge0\), \(\sin y\ge-y/4\) by the elementary bound \(y-\pi\le y/4\) between \(\pi\) and 4 and the trivial bounds elsewhere. Thus \(f(t)\ge-t/4\ge-0.52\) up to \(T\). The maximum on this initial interval is unique and nondegenerate, at \(0<t_*<h\).

For the rest of the half circle, use the two commuting-root decompositions of the [strict proof](E8_REGULAR_SYMMETRIC.md). They use no label restrictions. For reference, the normalized \(SU_2\) character \(p_d(s)=\sin(ds)/(d\sin s)\) satisfies
\[
       |p'_d(s)|\le1.08/\sin s\quad(0<s\le\pi/2).
\]
After multiplication by \(\sin s\) the derivative becomes \(\cos y-(s\cot s)\sin(y)/y\), \(y=ds\). Test the multiplier at zero and one. At one use Cauchy–Schwarz for \(y\ge2.5\). For \(0\le y\le2.5\) the absolute difference is \(y\int_0^1u\sin(yu)\,du\), bounded by \(y^2/3-y^4/30+y^6/840<1.08\).

* On \(T/\sigma\le\theta\le\pi/2\), the orthogonal roots \(e_8\pm e_1\) give a diagonal \(SU_2\) with cocharacter \(a\). Restricting the representation gives a convex combination of normalized characters. Hence \(|f|\le1.08/(\sigma\sin\theta)<c\). For the last inequality use
  \[
    \sigma\sin(T/\sigma)\ge
    T-zT^3/60+z^2T^5/12000-z^3T^7/5040000 >1.08/c ,
  \]
  whose strict part again has positive Bernstein coefficients.
* On \(\pi/2\le\theta\le\pi\), eight orthogonal half roots summing to \(2a\) give products of \(p_d(\theta/2)\). Use the order-eight Sylvester Hadamard rows, divided by two with constant column last. Each nontrivial factor has modulus at most \(1/\sqrt2\). A product with \(k>0\) nontrivial factors contributes at most
  \[
    \frac{1.08}{\sigma\sqrt2}\, k(1/\sqrt2)^{k-1}
    \ \le\ \frac{1.08}{\sqrt{10}}\frac32<c
  \]
  after differentiation and normalization. A trivial product contributes zero.

Oddness handles the other half. This proves the scalar assertion in the infinite range.

## Small variance and an independent check

The remaining inequality \(620<Q<930\) leaves exactly 30 dominant weights. The inverse Cartan matrix has strictly positive entries. Adding fundamental weights in weakly increasing index order, halting when \(Q\ge930\), therefore enumerates the list without a guessed cutoff.

Compute their circle characters by the Weyl alternant after cancellation of the transverse \(D_7\) denominator, as derived in the [moment note](E8_AXIS_MOMENTS.md). If \(m_j\) is the multiplicity at frequency \(j\), use the Chebyshev polynomial of the second kind \(U_{j-1}^{\rm Ch}\) and form
\[
 P(x)=\sum_{j>0}j m_j U_{j-1}^{\rm Ch}(x),\qquad
 H(x)=xP(x)-(1-x^2)P'(x),\qquad
 G(x)=(1-x^2)P(x)^2 .
\]
Up to positive scaling the function is \(\sin\theta\,P(\cos\theta)\) and its derivative in \(\theta\) is \(H(\cos\theta)\). Isolate all real roots of \(H\) on \([-1,1]\) by rational intervals. For each of the 30 weights rational interval evaluation separates a unique largest value of \(G\), strictly positive. At the winning root \(x\) it verifies \(0<x<1,\ P(x)>0,\ H'(x)>0\). Thus the positive maximum is unique on the full circle and is nondegenerate. Finally it verifies
\[
 x>1-w/2+w^2/24,\qquad w=1.35^2/\sigma^2.
\]
Here \(\sigma^2\ge60/62\) by the same enumeration. The cosine upper bound gives \(t_*<1.35\) as needed.

Run the [exact verifier](tools/check_wall_fold_e8_axis.py) from the borel directory.

~~~sh
python tools/check_wall_fold_e8_axis.py
sage -python tools/check_wall_fold_e8_axis.py --modular
~~~

The first run also reconstructs the moment coefficients from Weyl alternants at two independent rows. The existing [moment audit](tools/audit_e8_axis_moments.py) checks those inputs separately with actual weight multiplicities. The optional Sage run checks all 30 small weights again for the **odd-meridian conclusion** using modular simple-root lifting, transverse jets and a gcd over the residue field via the [algebraic verifier](tools/check_e8_weyl_parity.py). This second test can use a different fold from the compact maximum. It supplies a separate proof of oddness in the finite range, while the maximum assertion uses the real interval test.

A natural next target is to connect this branch to the [vertex branch](ALL_SUPPORT_SINGLE_FOLD.md). Equality cannot be inferred solely from their nonconicality on a wall. Even if they coincide, a connected action of the conjugates of a single packet transposition still needs proof.
