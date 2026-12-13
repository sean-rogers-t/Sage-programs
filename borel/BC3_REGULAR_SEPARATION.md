# A generically isolated fold orbit for every strictly dominant B3 or C3 weight

## Statement

Use the complex simply connected group, an irreducible character \(\Phi\) with all three Dynkin labels strictly positive, and the logarithmic torus map \(F=D\Phi\), equivalent by a linear target change to the [trace map](https://arxiv.org/abs/math/0109066) in [explicit coordinates](https://arxiv.org/abs/1701.01538). Work on the effective torus. There is a nonconical irreducible branch surface with exactly one ordinary fold over its general point, or exactly one such **pair** if the central character is nontrivial. Every other inverse over that general point is étale. In the latter case the pair is exchanged by \(t\mapsto z/t\), with \(z\) the central minus sign. Thus there is an individual transposition in the permutation action on deck orbits. This is a project deduction. To conclude a full group result by the matching criterion one must also exclude other nonconical branch components. That is a separate determinant problem.

The proof extends the [A3 fold argument](A3_REGULAR_MONODROMY.md). We include the singular angular calculation, since looking only at smooth charts or at the first face Hessian would miss some of the possible limits.

## Reduction

Use the three inward simple-root variables at the highest weight \(\lambda\). The vertex has first coefficients \(1,1,1\) because the weight is regular dominant. Thus the vertex proof for A3 applies verbatim through reduction to singular facet zeros. In more detail, write \(\lambda=\sum a_i\alpha_i\) with \(a_i>0,\ \sum a_i>1\), and take a normal \(v=v_0+\epsilon v_1\) with \(v_0\) general in \(\lambda^\perp\), \(\lambda(v_1)=1\). No root is parallel to the regular weight. The equations \(D(v\cdot F)=0\) have a unique small solution in simple-root variables, each of order one in \(\epsilon\). It gives ordinary folds because the unit part of the character has invertible logarithmic Hessian there and the third derivative along \(v\) has nonzero first coefficient by the sum of squares test in the linked proof. The normals vary over an open set and the branch is nonconical. Any general competing critical inverse has this same kernel by symmetry of the differential.

In a chamber for the competing valuation, the leading vertex has pole order at least \(\sum a_i\) by comparison with the target. In case of equality, the critical equations \(x_i\partial_i f=a_i f\), with \(f\) the vertex-normalized \(v\cdot F\) of order one, force all three simple-root orders at most one and hence exactly one. This puts the competitor at the original or opposite vertex. Uniqueness in root coordinates and comparison of the actual target scaling give just the original lift or the stated mate, using self-duality and center of order two. Strict inequality forces vanishing of the gradient of the leading face, hence also of its value by the height. Edges are reduced strings, so only singular torus zeros on facets remain, finitely many by [reducedness](UNIVERSAL_TORUS_DECK_THEOREM.md). Faces of type A1 by A1 give only ordinary nodes. At any node the scaled limiting ambient Hessian has rank two and its fixed kernel cannot contain a general \(v_0\). We now exclude higher singularities.

## A2 facet

Use signed vector coordinates for B or C. The Weyl numerator is the determinant of three rows evaluated at the three torus coordinates, with columns \(t^{k_i}-t^{-k_i}\), \(k_1>k_2>k_3>0\) the shifted orthogonal coordinates \(\lambda+\rho\). Half-integral powers in B are taken on a local finite cover. The denominator has the same form with the coordinates of \(\rho\).

At the all-positive diagonal normal, the leading numerator is the ordinary A2 alternant with exponents \(k_1,k_2,k_3\). The A3 angular argument therefore gives only nodes and ordinary triples. At a triple the three angular phases \(\xi_j\) are distinct and their powers for both gaps \(k_1-k_2,k_2-k_3\) agree across the three positions. Use logarithmic displacements \(Z\) in the sum-zero plane. Up to a unit the leading cubic is its Vandermonde \(P(Z)\).

All further terms come from negating nonempty subsets of the three columns' frequencies. At the triple each specialized column is proportional to one of just two vectors \((\xi_j^{\pm k_3})_j\), so **every constant term vanishes**. The first lower radial order comes uniquely from negating \(k_3\). If these two vectors are proportional, every signed term is divisible locally by \(P\), since after row and column units its angular determinant is that of exponentials evaluated at the displacements. Otherwise the first lower term has nonzero linear part proportional to
\[
                   \det(\mathbf 1,Z,(\xi_j^{-2k_3})_j).
\]
Its direction is a root or is not projectively real, by the circle argument in A3.

For clarity let \(p\) be the smallest angular displacement order and \(u>0\) the order of the first lower radial coefficient. In the linear case if \(p\ge u\), including identical zero displacements, the leading target direction is that linear form, impossible since the actual target points toward a regular real weight. Otherwise the leading Hessian after removal of the radial monomial is supported on the angular block and proportional to \(P''(Z_0)\), with \(Z_0\ne0\) the order-\(p\) displacement. The same holds in the pure divisible case, where identical zero displacements would give zero target. A Vandermonde cubic on this plane is harmonic for the real Euclidean form. Every nonzero such Hessian has kernel either zero or an isotropic line, as follows immediately in the coordinates \(X^3-3XY^2\). The angular projection of general \(v_0\) is nonisotropic, which excludes this case. One may choose \(v_0\) first real and general, since its plane projects nontrivially into each angular plane.

## B2 or C2 facet. What singularities can occur?

Take the normal along the first coordinate axis, with angular variables \(x,y\) in local additive coordinates (\(t=\exp(i x)\), and similarly for \(y\)). The angular numerator, up to units, is
\[
  \det(V(x),V(y)),\qquad V(x)=(\sin(kx),\sin(lx)),\quad
                 k=k_2>l=k_3>0 .
\]
Divide by the angular Weyl denominator. It is locally a unit times a product of distinct root lines through the point, of degree \(\delta\), by the Weyl denominator formula. The signed tuple of any possible leading weight direction in this chamber has three nonzero entries of **distinct absolute values**. In particular its radial component is nonzero, its angular component is fixed by no angular reflection, and the angular projection of \(v_0\) can be prescribed generally in the full two-plane. These three facts are used separately.

We claim every singularity after division is a node, an ordinary triple or an ordinary quadruple. Here are the details.

1. With neither column zero, a multiple zero of the determinant requires equality and stationarity of the projective ratios at both arguments. Zeros and poles are simple there. At any other stationary point \(R=\sin(kx)/\sin(lx)\) has \(R''=-(k^2-l^2)R\ne0\), by the sine equations. Thus the leading term is a nonsingular quadratic. Division by a vanishing denominator can only lower the order.
2. If just one column vanishes, its derivative has ratio \(\pm k/l\). For a singular zero the other column must have this same direction and is then nonstationary. In fact simultaneous stationarity and that value would force \(\cos(kx)=\pm\cos(lx)\) by differentiation, then both sines zero by the sine-square identity. Thus the leading term is again a product of distinct lines (the mixed term is nonzero and one entire line is a zero).
3. If both vanish and the first derivative columns are independent, the leading product is already the two distinct coordinate lines. If they are dependent, the local Taylor expansion starts precisely with
\[
                 P_4(X,Y)=XY(X^2-Y^2)
\]
up to scalar, where \(X,Y\) are the displacements. Indeed the first and third derivative vectors are independent at one point, and the sign change relating the first derivatives at the two points applies equally to the third derivatives. The denominator removes \(\delta\) distinct factors from this quartic. For \(\delta=2\) the remaining pair gives a node. Larger \(\delta\) leaves no singularity.

We need only treat the last situation with \(\delta=0\) or one. Every further angular numerator in the full Weyl expansion comes from replacing one of \(k,l\) by \(K=k_1\), or repeating one of the same minors with another radial power, by expanding along the isolated coordinate. The first new minor uses \(K,l\). In its two columns the \(l\)-sines vanish at both angular points. Accordingly there are just three possibilities for this minor, and **the same order type holds for the other new minor**.

* If at least one new \(K\)-sine is nonzero, the leading term is a nonzero linear form.
* If both vanish and the derivative signs are incompatible with the previous common ratio of signs between the two points, the leading term is a nonzero multiple of \(XY\).
* Otherwise all minors are locally divisible by \(P_4\). This follows by oddness in each displacement and proportional rows at \(X=\pm Y\).

The full Weyl denominator is a radial monomial times the angular denominator times an analytic unit near the angular point. These expansions therefore apply to the full scaled character after division by the indicated lines and multiplication by a unit. Use \(u>0\) for the order of the first new radial coefficient on the candidate arc. The remaining new terms have strictly higher radial order.

## Excluding triples on the B2 or C2 facet

Here \(\delta=1\). Write \(P_3\) for the squarefree remaining homogeneous cubic. With smallest displacement order \(p<\infty\), if \(p<u\) the order-\(p\) scaled Hessian is purely angular and proportional to \(P_3''(Z_0)\). For a squarefree binary cubic the Hessian pencil is injective as a linear function of \(Z_0\) and has determinant not identically zero. This follows by transforming the three projective roots to any prescribed triple. Its possible kernel lines therefore form a finite set. None contains the general angular projection of \(v_0\). This argument works with no comparison to \(u\) in the fully divisible case, where a zero displacement would give zero target.

Suppose now \(p\ge u\). In the first type the linear term divided by the denominator line gives a nonzero constant, because every minor is divisible by that line. At order \(u\) the radial target is either zero or comes from this term. Its angular derivative in the direction normal to the reflection wall is zero by reflection symmetry of the full character at that wall (the radial coordinate is fixed). Contributions from the cubic have order at least \(2p>u\). If the radial derivative is nonzero to order \(u\), this cannot give a regular weight direction. It remains to address possible **radial resonance** when even the radial derivative vanishes to this order. The following calculation handles this point.

Take a radial parameter which is the reciprocal first vector coordinate, on an étale or ramified power chart if needed. In the original character the first new minor has radial exponent \(k_2-\rho_1\). Corrections from the leading minor times denominator units still vanish at the angular point. Resonance requires \(k_2=\rho_1\). In B, \(\rho=(5/2,3/2,1/2)\), and in C, \(\rho=(3,2,1)\). Since strict dominance gives \(\lambda_2>\lambda_3>0\), one has \(\lambda_2>1\) in both integral types and also in the half-integral B case. Thus \(k_2>\rho_1\), ruling out resonance. Reflection invariance here uses the actual torus. A zero of a Weyl denominator factor means the corresponding root takes value one, so its reflection fixes the point on any group torus. It also fixes the whole radial line through it.

In the second type division gives a nonzero linear term at radial order \(u\). The gradient then has purely angular direction, again impossible. This also treats identical zero displacement in either type.

## Excluding quadruples

Now there is no denominator line. In the linear perturbation case compare \(3p\) with \(u\). If unequal, the leading gradient is purely angular, since \(\nabla P_4(Z_0)\ne0\) by squarefreeness. This includes \(p=\infty\) with linear term leading. If equal, cancellation is necessary to have a radial component. But the order-\(2p\) scaled Hessian is then purely angular, proportional to \(P_4''(Z_0)\). For nonzero \(Z_0\) this matrix cannot kill a general angular vector. Indeed
\[
 P_4''=\begin{pmatrix}6XY&3(X^2-Y^2)\\3(X^2-Y^2)&-6XY\end{pmatrix},
\]
with nonzero determinant except on the two isotropic lines, where it has rank one. The possible kernels are finite in number.

In the quadratic perturbation case identical zero displacements give zero target. Compare \(2p\) with \(u\). If unequal, the leading target is purely angular since both homogeneous gradients are nonzero off the origin. If equal, \(Z_0\ne0\) must be stationary for \(P_4+cXY\) with \(c\ne0\). Every such stationary point is Morse. On an axis this follows from a nonzero mixed derivative, and off the axes the equations give \(X^2=-c/4,\ Y^2=c/4\), with Hessian determinant \(2c^2\). The order-\(2p\) Hessian is thus invertible on the angular block, excluding the kernel once more. Finally, in the fully divisible case the leading direction is purely angular for any finite displacement order, and otherwise the target is zero.

This finishes the competing-inverse proof. In particular the assertion includes singular angular limits caused by noncoprime shifted labels, removable denominator zeros, and motion normal to a reflection wall. The angular analysis uses the rank-three structure of the signed alternant. It does not assume a description of critical determinants in larger ranks.
