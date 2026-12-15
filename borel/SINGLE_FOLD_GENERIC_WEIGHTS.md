# A single vertex fold for all weights outside finitely many affine subspaces of codimension two

## Theorem and scope

Fix any irreducible root system of rank \(r\ge3\). Work over \(\mathbb C\) with a strictly dominant integral highest weight \(\lambda\). Write
\[
       \lambda=\sum_{i=1}^r a_i\alpha_i,\qquad A=\sum_i a_i,
       \qquad q=\operatorname{ord}(\lambda\bmod Q),
\]
where \(Q\) is the root lattice. All \(a_i>0\) and \(A>1\). Let \(F=D\chi_\lambda\) be the torus Springer–Cayley map with its common trace scalar removed, in the log frame. Use the effective torus with character lattice \(Q+\mathbb Z\lambda\).

**Theorem.** There is a finite collection of rational affine subspaces of codimension at least two in weight space, depending only on the root system, with the following property. Outside their union the nonconical vertex branch has just **one ordinary fold over a general point**, counting modulo deck. More explicitly the full critical fiber there is a singleton, with one additional point \(z/t\) precisely when \(\lambda\) is self-dual and \(q\) is even, where the effective central element \(z\) acts by minus one. The simply connected torus restores the translation kernel.

This is a project deduction. It does not assume the face Hessians are nonzero. The proof does not use classification of permutation groups, parity, or a hypothesis of irreducibility of the residual determinant. When the [single-divisor determinant theorem](ADE_REGULAR_DETERMINANT.md) applies, this supplies a transposition directly on deck orbits. The theorem controls a general point of the specified branch. Other branch components, if present, require separate study.

**Limitation.** Finiteness is uniform in the weight but the bound here is ineffective in practice. It proves that the number of unresolved strictly dominant labels in a growing box of side \(N\) is at most \(O(N^{r-2})\) for fixed type and rank. It does not certify a particular small label by density. The exclusions for [nonzero Hessians](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md) and [mixed Hessians](CROSS_HESSIAN_SEPARATION.md) are independent and do apply on exceptional subspaces.

## Inputs

The representation formula is the [explicit Springer torus formula](https://arxiv.org/abs/1701.01538) applied to the actual character. We use the standard Weyl character formula and the following published finiteness theorem from real geometry. In the real field with restricted analytic functions, a fixed definable family of subsets of real affine space has a uniform finite bound on the number of connected components of each fiber. See van den Dries, [O-minimal structures and real analytic geometry](https://archive.intlpress.com/site/pub/files/_fulltext/journals/cdm/1998/1998/0001/CDM-1998-1998-0001-a004.pdf), the discussion of the restricted analytic structure and Corollary 3.3. We only use sine, cosine and exponential on bounded intervals. Complex coefficients are pairs of real coefficients.

We use the project's [vertex reduction](STRETCHED_VERTEX_SEPARATION.md), [scaled projection](DOUBLE_TRANSITIVITY_THEOREM.md) and [nonproperness result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Here are the required pieces and the new argument.

## 1. Scaled targets

Choose \(\nu\) with \(\lambda(\nu)=1\). Near the highest vertex use the targets
\[
                     \epsilon^{-A}(R\lambda+\epsilon Y),
                  \qquad Y(\nu)=0 ,
\]
where \(R\) is near one. Write \(Y=\sum_i Y_i\alpha_i\). Replace \(\epsilon\) by a finite power of a local parameter whenever needed.

Put \(t^{-\alpha_i}=\epsilon X_i/R\). Every first lowering has multiplicity one. The leading radial equation says the leading coefficient of \(t^\lambda\) is \(R\), so
\[
              \prod_i(X_i/R)^{q a_i}=R^{-q}.                           \tag{1}
\]
The transverse equation is \(Y=-\sum_i X_i\alpha_i\) modulo \(\lambda\). Thus for a scalar \(z\) the leading inverse and fold equations are
\[
 \boxed{\quad X_i=a_i z-Y_i,\qquad
       \prod_i X_i^{q a_i}=R^{q(A-1)},\qquad
       \sum_i\frac{a_i^2}{X_i}=0 .\quad}                                \tag{2}
\]
The last equation is the derivative of the middle equation along \(z\). At \(R=1\) a general fold parameter has all \(X_i\ne0\), and no nonempty proper subsum of the last equation vanishes. Indeed take general \(v\in\ker\lambda\), \(X_i=c a_i/\alpha_i(v)\), with \(c\) chosen by the product. The only linear relation on the root evaluations on that hyperplane is the one prescribed by \(\lambda\). The second log derivative along \(z\) is \(-q\sum_i a_i^3/X_i^2\), generically nonzero as seen by taking \(v\) real. These observations give a smooth local branch germ in \((R,Y)\), carrying solutions of (2) with the indicated open conditions. Solving the radial lift and the independent transverse equations and continuing the simple critical point gives a local analytic equation \(b(\epsilon,R,Y)=0\) for the actual vertex branch, whose reduction is precisely that germ. The local choices may be taken algebraic analytic since the equations are Laurent after clearing powers. See also [the support parametrization](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md).

Follow a general algebraic arc on this branch, limiting to the stated general point. By the vertex reduction the known fold and any deck mate exhaust all competitors of chamber height at most \(A\). To recall the argument, the limiting normal \(v\in\ker\lambda\) is general and kills no root. The common pairing of the moving normal with the target has pole order \(A-1\), by the nonzero support formula. If the competing height equals \(A\), the corresponding normalized pairing divided by the top monomial has order one. Its log stationary equations in chamber coordinates \(x_i\) have the form \(x_i\partial_i f=a_i f\). Hence every \(\operatorname{ord} x_i\le1\), forcing equality in every coordinate by height. The vertex direction is therefore the same or its opposite by lengths. The unique small kernel solution and the distinct central scalings give precisely the indicated count. Height below \(A\) cannot produce the target.

Any additional generic critical inverse can therefore be followed by a convergent Puiseux arc \(s\) of height \(h>A\). Indeed finiteness near a general point holds since the branch is nonconical. Its points are approached through smooth general values with the generic critical count and common normal. We may work in a fixed lattice frame on a finite torus cover, for instance the full weight torus.

## 2. A positive-dimensional target above a fixed source limit

Use torus coordinates \(t=s(\epsilon)\,u\), with \(u\) varying freely in the torus. Over \(\epsilon\ne0\) form the graph
\[
        \det DF(t)=0,\qquad
        \epsilon^A F(t)=R\lambda+\epsilon Y,\qquad Y(\nu)=0.
\]
Take its closure in the product of the parameter curve, the \(u\)-torus and affine target \((R,Y)\). This is an algebraic construction after taking a smooth parameter curve supporting the chosen algebraic arcs, all required powers and a chosen place. Restrict near that place. The reduced total graph is pure of dimension \(r\), and its special fiber is pure of dimension \(r-1\). Indeed the critical equation on the torus is a nonzero hypersurface equation (the identity has nonsingular Hessian), and the closure has no component confined to parameter zero.

Near the limiting graph point at \(u=1\), at least one analytic component of dimension \(r\) lies on
\[
                              b(\epsilon,R,Y)=0.
\]
For punctured general parameter values the critical germ through \(s(\epsilon)\) maps into the smooth vertex branch at the general target. This holds on a dimension \(r\) germ in the total graph there. Equivalently the nearby branch equation cuts out a set of full graph dimension arbitrarily close to the limiting point. Analytic local finiteness then gives the assertion through that point. Consequently an analytic branch of a component of the special graph lies on \(b(0,R,Y)=0\), since its dimension is \(r-1\). Work near the original general limit so that the open conditions in (2) remain true.

On the other hand, **the projection of the special graph onto the \(u\)-torus has dimension at most \(r-2\)**. Multiply the actual gradient by \(\epsilon^h\) and reduce. Since \(h>A\), the log gradient of the leading proper face, translated by the Puiseux units, vanishes there. Its value vanishes as well by pairing with the exposing vector of positive height. The face polynomial is reduced. For example any repeated nonunit factor would repeat on some edge by the Minkowski sum rule, but each edge is an extremal weight string with simple zeros. The singular locus thus has codimension at least two, including on finite torus covers.

It follows that for some fixed source limit \(u_*\) there is a **positive-dimensional irreducible component \(T_*\) of the whole algebraic special target fiber there**, with (2) and its open conditions holding at a general point. To see the component assertion, choose a nearby general point on the analytic branch just found, away from other components and in the smooth locus of the projection onto its image. Set \(u_*\) equal to its source coordinate. The resulting local target fiber is smooth of dimension at least one there and is an open analytic piece of an actual component of the full special fiber over \(u_*\). Condition (2) with the open requirements is constructible. It contains this analytic piece, hence holds generically on that component. This choice avoids assuming that a subvariety in a possibly larger fiber directly over \(u=1\) has bounded degree.

## 3. Uniform degree by counting separated neighborhoods

**Lemma.** Every irreducible component of every special target fiber over a fixed torus point \(u_*\) in the preceding construction has degree at most \(B\), where \(B\) depends only on the root system.

First consider actual graph targets over a punctured parameter value with source in a small ball of rescaled log coordinates
\[
                   u=u_* \exp(Z/M),\qquad \|Z\|<\delta<1 .
\]
Here \(M\ge1\) can be as large as needed for the weight, then stays fixed while taking limits. Intersect the resulting targets with an open tube of radius \(\eta>0\) about any complex affine subspace. These subsets of the real and imaginary target coordinates belong to **one definable family of fixed format** in the restricted analytic structure.

Indeed the Weyl numerator and denominator each have at most \(|W|\) terms. Choose \(M\) so all the frequencies of both divided by \(M\) lie in the unit ball. Each term in the chart is a constant times \(\exp(c\cdot Z)\) with bounded real \(c\). Its real and imaginary parts on this ball are restricted analytic in the joint variables \((c,Z)\). Coefficients at \(s(\epsilon)u_*\), derivative factors, coordinate matrices and powers of the punctured parameter are just scalar parameters, with no bound required. Form the derivatives through order two by the quotient rule off the Weyl denominator. Take the closure of this derivative graph within the open chart **for each fixed parameter** to recover the actual derivatives everywhere. This is definable by the neighborhood condition, and is exact for the parameters at issue because the character is analytic and the denominator complement dense. Now impose the vanishing Hessian determinant, use the linear target scaling and project to the tube. No global torus parametrization and no definability of the family of highest weights or arcs is required. By the cited uniform component theorem there is a common bound \(B\) for these punctured target sets.

To transfer this to degree, let \(T\) be an irreducible component of the algebraic special target over \(u_*\). Intersect it with a general affine subspace \(P\) of codimension \(\dim T\). The resulting \(\deg T\) points are distinct affine points, isolated in the intersection of \(P\) with the **entire** special target there. Indeed a general slice avoids all intersections of \(T\) with other components. Surround these points by disjoint small closed balls with boundaries disjoint from that intersection.

For sufficiently small positive \(\epsilon,\delta,\eta\), none of those boundaries meets the punctured target set in the corresponding tube. Otherwise a sequence tending to parameter zero with both radii tending to zero, and a converging boundary subsequence, would give a point on the excluded intersection by graph closure. Fix such small positive radii. For all sufficiently small positive parameters every ball interior is met simultaneously. Each isolated point is a special graph point and can be approached from punctured graph values along an algebraic curve, hence by a local Puiseux arc over all sufficiently small positive parameters. The finitely many arcs need not share a source displacement. Thus there are at least \(\deg T\) connected components of the punctured set. This proves the lemma.

The order of these steps is useful. One need not claim that arbitrary limits preserve numbers of components, or that the special fibers themselves form a definable family as the weights vary.

## 4. Two bounded integer relations

Cut \(T_*\) by further general affine hyperplanes if necessary to obtain an irreducible curve of degree at most \(B\), still meeting the open conditions generically. Lift its function field to include \(z\) in (2). The cleared reciprocal equation has degree \(r-1\) in \(z\), with nonzero constant leading coefficient
\((\prod_i a_i)\sum_i a_i\). Hence this lift costs degree at most \(r-1\). On the smooth projective model of the lifted curve all of \(R,Y_i\) have poles bounded by the pullback of the hyperplane at infinity, of degree at most
\[
                               M_0=(r-1)B.
\]
The same bound holds for \(z\). At any place a pole of strictly greater order than the allowed bound would make the leading term of its homogeneous monic equation the unique term of smallest valuation. It holds in turn for \(X_i=a_i z-Y_i\). Both their zero and their pole orders are consequently bounded by \(M_0\), as are those of \(R\).

Write \(d_i=\operatorname{ord}X_i,\ m=\operatorname{ord}R\) at any place. The product equation gives
\[
                    \boxed{\ \sum_i (d_i-m)a_i=-m.\ }                \tag{3}
\]
These integer equations come from one finite list independent of the weight. At least one order vector is nonzero, since constant \(R,X_i\) would force constant target.

Suppose first that the order vectors over all places span dimension one. All \(X_i,R\) are constants times powers of a common nonconstant function. Indeed choose the primitive integer generator \(v\) of the order-vector line, and take a monomial in those functions with exponent pairing one with \(v\). Divide each original function by the corresponding power of this monomial. The quotient has zero divisor and is constant. In the reciprocal equation group terms by exponent. Each group must sum to zero separately, so the absence of proper vanishing subsums forces **all \(X_i\) to use the same power**. At any nonzero order vector we now have \(d_i=d\) for every \(i\) and \(A(m-d)=m\). In particular \(m-d\ne0\) and \(A\le M_0\). Only finitely many strictly dominant integral weights have this bounded height.

Otherwise there are at least two independent order vectors. The map from \((d_1,\dots,d_r,m)\) to the augmented equation row \((d_1-m,\dots,d_r-m,m)\) is invertible. Two independent rows passing through the same \(a\) give independent equations in its coordinates. There are only finitely many resulting rational affine codimension-two spaces. Include the finitely many bounded-height possibilities too. This proves the theorem.

## What remains

The method limits the weight directions where an additional complex critical inverse can persist. A bounded affine relation is only a necessary condition. It is not evidence for a second inverse in any particular family. Along a resonant subspace the product and reciprocal equations can genuinely have curves of bounded degree, so eliminating all such weights needs additional information about which special graph components come from the actual character.

