# The adjoint Springer–Cayley cover in type \(F_4\)

## Theorem

For the complex simple group \(G\) of type \(F_4\), the geometric monodromy groups of all three adjoint Springer–Cayley maps
\[
 T\longrightarrow\mathfrak t,\qquad
 T/W\longrightarrow\mathfrak t/W,\qquad
 G\longrightarrow\mathfrak g
\]
are the full \(S_{384}\) in the generic inverse action. The group has trivial center, so the simply connected and adjoint forms agree. Monodromy here means the Galois group of the normal closure over the indicated complex function field, acting on a geometric generic fiber.

This is a deduction using two exact finite-field witnesses. It says nothing about the minimum Cayley degree, the geometry of individual branch components or arbitrary representations. We make no novelty claim.

## A general arithmetic test

Let a dominant map of geometrically integral varieties over \(\mathbb Q\), with target affine space, have generic degree at most \(m\ge5\). Assume smooth integral charts are available at the residue points used below. Suppose that over two targets modulo the **same** prime \(p\) one exhibits \(m\) distinct geometric preimages with invertible differential, stable under Frobenius. Suppose also that

* the two Frobenius permutations have opposite parity, and
* one contains a cycle of prime length \(m/2<\ell\le m-3\).

Then the generic degree is \(m\) and the complex geometric group is \(S_m\).

**Proof.** In each specified target residue ball, choose coordinates in \(\mathbb Z_p\) algebraically independent over \(\mathbb Q\). One can choose them successively by countability. This embeds the generic base field in \(\mathbb Q_p\). Multivariate Hensel lifting sends each simple residue point uniquely to a point over the unramified extension with its residue field. All \(m\) points remain distinct. The degree bound now gives equality, including exhaustion of the geometric generic fiber. In particular these Frobenius permutations lie in the arithmetic generic group. Indeed an arithmetic Frobenius lift acts on the complete set of roots by uniqueness and preserves the embedded splitting field they generate. This reasoning needs no blanket good-reduction assertion about the entire cover.

The arithmetic group is transitive by integrality. Raising the displayed permutation to the least common multiple of its other cycle lengths gives a single \(\ell\)-cycle. In a nontrivial block system both block size and block count would be at most \(m/2\). An element of order \(\ell\) would have to fix every block and then every point. Thus the action is primitive. [Jordan's theorem, as stated by Jones, Theorem 1.1](https://arxiv.org/pdf/1209.5169), gives \(A_m\), and odd parity gives \(S_m\).

Geometric monodromy over \(\overline{\mathbb Q}\) is normal and transitive by geometric integrality. Hence it is \(A_m\) or \(S_m\). The former would make the sign quadratic a constant extension. Explicitly, the sign character would factor through the absolute Galois group of \(\mathbb Q\), since its geometric kernel contains the absolute group over \(\overline{\mathbb Q}(h)\) for target coordinates \(h\). Both \(p\)-adic embeddings would then have the same Frobenius sign. They induce the same local quadratic character, unramified because all the points lift over unramified fields. This contradicts opposite parity. Extending algebraically closed constants to \(\mathbb C\) preserves the geometric group (the connected normal closure remains geometrically integral). This proves the test.

## The equations and upper bound

Use orthonormal coordinates \(e_i\) and \(\delta=(e_1+e_2+e_3+e_4)/2\). The actual character lattice is \(M=\mathbb Z^4+\mathbb Z\delta\). Put \(z_i=e^{e_i}(t)\), \(u=e^\delta(t)\), \(D=\prod_i z_i\). The torus has \(u^2=D\) and all coordinates invertible. Write \(\Phi\) for the 48 roots, namely \(\pm e_i\), \(\pm e_i\pm e_j\) for \(i<j\), and all half-sign vectors. The ordered target equations are
\[
 \sum_{\alpha\in\Phi}\alpha\,e^\alpha(t)=18h.
\]
Zero weights differentiate to zero and \(\sum\alpha\alpha^t=18I\) gives the adjoint trace normalization. In particular the map is dominant by its differential at the identity.

The [mixed-volume upper bound](https://doi.org/10.1007/BF01075595) applies using the long-root polytope for each row, including its interior origin. Its normalized volume in \(M\) is \(384\). Indeed there are 24 congruent octahedral facets. Triangulating \(x_1=1\) along an opposite pair gives four tetrahedra, each of determinant two when coned to the origin. The covolume of \(M\) is \(1/2\), giving \(24\cdot4\cdot4=384\). See the [independent mixture degree calculation](F4_MIXTURE_DEGREES.md) for the facets and the separate proof of equality. Only the upper bound is needed here.

## The two witnesses

Take \(p=32003\). The coordinates below are normalized ordered targets in the displayed equations.

| \(h\) | Frobenius cycle lengths | Sign |
|---|---|---|
| \((1,2,3,5)\) | \(1,5,23,132,223\) | odd |
| \((1,2,3,8)\) | \(1,1,10,15,42,49,90,176\) | even |

The prime \(223\) satisfies the bounds in the test. Both rows supply 384 distinct simple geometric torus points, as verified below. This proves the ordered statement.

The [stored data](tools/f4_arithmetic_witnesses.json) contain, for each row, a monic polynomial \(f(q)\) of degree 384 and the five coordinates as polynomials in \(q\), coefficients in ascending order. Run the [independent checker](tools/check_f4_arithmetic_witnesses.py) from this directory with Python and NumPy.

~~~sh
python tools/check_f4_arithmetic_witnesses.py
~~~

The checker works directly in \(\mathbb F_p[q]/(f)\). It verifies squarefreeness, unit coordinates, \(u^2=D\), and \(q=u+2z_1+3z_2\). Thus all roots of \(f\) produce distinct torus points with exactly the indicated Frobenius action once the degrees are checked. For the degree check it computes \(\deg\gcd(f,q^{p^k}-q)\) for every divisor \(k\) of every claimed cycle length. A cycle of length \(d\) contributes \(d\) when \(d\mid k\), and zero otherwise. The divisor sums determine the counts for all claimed lengths and their sum exhausts the degree.

For each root \(\alpha\) the checker forms the polynomial \(m_\alpha=uD e^\alpha\). For half-sign roots this is \(D\) times the product of the positive coordinates. For integral roots it is \(u\prod z_i^{1+\alpha_i}\). It verifies
\[
 \sum (2\alpha)m_\alpha=36uDh,\qquad
 \gcd\left(f,\det\sum(2\alpha)(2\alpha)^t m_\alpha\right)=1.
\]
The determinant is a unit multiple of the logarithmic Jacobian determinant. The \(z_i\) are étale local coordinates since \(2u\) is a unit. These checks justify Hensel lifting on the actual torus without any count of extraneous affine solutions.

For independent regeneration run the [Sage producer](tools/make_f4_arithmetic_witnesses.py).

~~~sh
sage -python tools/make_f4_arithmetic_witnesses.py
~~~

It differentiates the factored character \(4+\sum x_i+\sum_{i<j}x_ix_j+\prod(1+z_i)/u\), where \(x_i=z_i+z_i^{-1}\). It imposes the torus condition, computes a Gröbner basis and rewrites the five coordinates in the powers of \(q\) using a multiplication matrix. Sage factors the characteristic polynomial. The direct checker uses none of that elimination or factorization code. The first row was found by refactoring the existing mixture calculation. The second was selected for opposite parity at the same prime.

## Transfer to the other two bases

Restrict to a \(W\)-stable dense open of regular semisimple ordered targets on which the torus cover is finite étale. Over an orbit of targets, each orbit of inverse points has exactly one representative above a chosen ordered target, since that target has trivial Weyl stabilizer. Equivalently, pulling the simultaneous quotient cover back along the free target quotient recovers the ordered cover. Consequently the quotient monodromy contains the ordered \(S_{384}\) in the same degree.

For a group inverse \(g\) with \(\theta(g)=h\), equivariance gives \(\operatorname{Ad}(g)h=h\). Thus over a regular semisimple \(h\in\mathfrak t\) all group inverses lie in \(T\). Along the orbit directions the differential sends the tangent generated by \(X\) to \([X,h]\), spanning the non-Cartan directions, and the torus differential is invertible on the chosen open. More globally, after ordering the Cartan by \(G/T\times\mathfrak t_{\rm reg}\to\mathfrak g_{\rm rs}\), the inverse family there identifies by conjugation with the product of \(G/T\) and the ordered family. This gives the same degree and contains the ordered permutations by restricting to a fixed conjugator. Both larger bases therefore have symmetric monodromy. [Kostant–Michor, Corollary 3.3](https://arxiv.org/pdf/math/0109066), gives a published comparison of degrees with the invariant base. The permutation conclusion here uses the pullback argument.

The arithmetic test applies in any rank with the stated hypotheses. Its cost moves to finding sufficiently many verified residue points, particularly when a boundary correction makes the mixed-volume upper bound too large. A sharper independent generic degree bound can be substituted in that situation. The method alone does not classify the remaining exceptional types.
