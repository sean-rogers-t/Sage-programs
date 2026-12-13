# Exterior characters by contact with facet hyperplanes

This argument determines both an auxiliary projective monodromy group and the generic number of effective critical inverses for exterior powers. It uses the elementary determinant lemma below. Its method of separating critical images is independent of the ridge argument. All groups are geometric over \(\mathbb C\).

Write \(e_j\) for an elementary symmetric function. In \(r\) variables let
\[
 P_i(x)=x_i e_{s-1}(x_{\hat i}),\qquad
 p_{r,s}:[x]\longmapsto[P_1:\cdots:P_r].
\]
We use the projective torus of ratios, with compactification \(X_{r,s}\) by the hypersimplex of \(s\)-subsets. The angular map extends to a finite map to \(\mathbb P^{r-1}\). Indeed a face polynomial is a monomial times an elementary symmetric polynomial on the free variables. Its logarithmic gradient cannot vanish simultaneously with its value on the face torus. To see this, vanishing of all \(e_{s-1}(x_{\hat i})\) implies \(e_{s-1}=0\) by summation, hence all \(e_{s-2}(x_{\hat i})=0\) by subtraction and division. Iteration gives a contradiction. The argument on a face is unchanged after lifting to the coordinate torus, by homogeneity. There are no base points, and the line bundle is ample. This is the projective version of the [exterior degree argument](A_EXTERIOR_MONODROMY.md).

**Angular theorem.** For \(2\le s\le r-2\) the reduced angular branch \(B_{r,s}\) is a nonlinear irreducible hypersurface with a single fold over its general point. Thus angular monodromy is symmetric on the Eulerian number \(E(r-1,s-1)\) of inverse points. For \(s=1,r-1\) the angular map has degree one.

**Application to the irreducible \(\Lambda^k\) character of \(SL_n\).** Take \(2\le k\le n/2,\ n\ge5\), \(d=\gcd(n,k)\), \(m=(n/d)E(n-1,k-1)\). Use the ordered Cartan and divide the source by the translation kernel \(\mu_d\). The reduced effective branch is irreducible. For \(2k<n\) its general point has one fold, with monodromy \(S_m\). For \(2k=n\) there are two folds exchanged by \(\iota:t\mapsto z/t\), where \(z\) is a scalar with \(z^n=1,\ z^k=-1\). On the \(m/2\) pairs, all permutations occur with precisely the even sets of flips. The marked reduced branch degree is \((n-1)m\) divided by the number of folds. The dual exterior power is transported by inversion and target negation. The self-dual six-dimensional representation in \(n=4\) is a vector case, excluded here.

These conclusions are project deductions. Standard inputs include toric orbit charts and the volume degree formula, projective biduality in characteristic zero, and the Eulerian volume of the hypersimplex (see [Lam–Postnikov](https://arxiv.org/abs/math/0501246)). The trace normalization follows from the [weight formula](https://arxiv.org/abs/1701.01538). No priority claim is intended.

## Determinants

Put \(W_{r,s}=\det(\partial P_i/\partial x_j)\). On the projective torus this cuts the critical divisor, since the radial derivative maps to the radial direction by homogeneity. There is no ramification component on the boundary. On the open facet \(x_j=0\), the output \(P_j\) vanishes simply at a general point and the remaining map is finite separable. The opposite facet follows by complement and inversion. A toric variety is smooth on its ray orbits.

We give the elementary induction for clarity. \(W_{r,s}\) is irreducible for \(2\le s\le r-2\). The matrix of logarithmic derivatives is \(\sum_S x^S{\bf1}_S{\bf1}_S^t\), and its determinant is \((\prod x_i)W_{r,s}\). Complementing subsets makes an invertible linear change on the columns and inverts the monomials up to a common factor. Consequently \(W_{r,s}\) is proportional to \((\prod x_i)^{r-2}W_{r,r-s}(1/x)\). Its constant and leading coefficients in \(x_j\), of exponents 0 and \(r-2\), are up to scalars
\[
 e_{s-1}W_{r-1,s},\qquad e_s W_{r-1,s-1}
\]
in the other variables. The first follows by expanding the derivative row at zero, the second by reciprocity. The endpoint determinant \(W_{r,1}=1\).

For the base \(r=4,s=2\), up to scalar the polynomial is \(e_1e_3-4e_4\). In the last variable its coefficients in ascending order are \(ac,ab-3c,b\) with \(a,b,c\) the first three elementary functions in the remaining variables. They have gcd one. Its discriminant \((ab-c)(ab-9c)\) has a simple factor \(x_1+x_2\), as \(ab-c=\prod_{i<j\le3}(x_i+x_j)\). This gives absolute irreducibility.

Now complement to assume \(s\le r/2,\ r\ge5\). Every homogeneous factor keeps its degree on setting a variable equal to zero, since the entire specialization is nonzero. By induction this specialization has just two irreducible factors, of different positive degrees. Here ordinary \(e_j\) in more than \(j\) variables is irreducible by linearity in one variable and coprimality of successive elementary functions, also immediate by induction. A proper factorization must contain a factor of degree \(s-1\) specializing to \(e_{s-1}\) on every coordinate hyperplane. The scalars agree on pair intersections. Its degree forces the factor itself to be \(e_{s-1}\). For \(s\ge3\) its leading coefficient \(e_{s-2}\) cannot divide \(e_s W_{r-1,s-1}\) by induction and degrees. For \(s=2\) on the torus with \(e_1=0\) the derivative matrix is \(\operatorname{diag}(x_i)({\bf1}{\bf1}^t-2I)\), invertible. This proves the claim.

For the affine exterior problem use centered indicators \(a_S={\bf1}_S-(k/n){\bf1}\). Let \(J\) be the determinant of \(\sum x^S a_Sa_S^t\) on the sum-zero space. Its homogeneous degree is \(k(n-1)\). The bottom and top coefficients in \(x_i\), at exponents \(0,n-1\), are proportional to \((\prod_{j\ne i}x_j)\) times \(W_{n-1,k}\) and \(W_{n-1,k-1}\), respectively. Indeed the corresponding centered columns are invertible linear images of the smaller indicator configurations. In the stated range \(W_{n-1,k}\) is irreducible.

Each pair plane \(x_i=x_j=0\) lies in a unique simple factor of \(J\), by the bottom coefficient. The equality relation among these factors is invariant under \(S_n\) on pairs, hence either all equal or all different. Indeed equivalence between intersecting pairs propagates by connectivity, and equivalence between disjoint ones gives two intersecting pairs equivalent to the same third pair for \(n\ge5\). The all-different case is impossible by degree for \(2k<n\). When \(2k=n\) it would require linear factors. On specializing \(x_i=0\) every such factor must be a coordinate variable up to scale since \(W_{n-1,k}\) is nonlinear. Varying \(i\) rules out a linear form with support of size at least two, and a coordinate itself cannot divide \(J\).

Thus one factor contains all the pair planes. If there is any further factor, its specialization at every \(x_i=0\) must consume \(W_{n-1,k}\) in full. The first factor then specializes to the product of the remaining variables at each such hyperplane and has degree \(n-1\). Its coefficients on these products are equal because it is semi-invariant under permutations, and a transposition fixing one product forces trivial character. It must equal \(e_{n-1}\) up to scalar. Its leading coefficient \(e_{n-2}\) cannot divide \((\prod_{j\ne i}x_j)W_{n-1,k-1}\). For \(k=2\) the last determinant is constant. For \(k\ge3\) it is irreducible of degree \((n-1)(k-2)>n-2\). This proves irreducibility and multiplicity one on the projective torus.

The simply connected determinant-one torus maps to the ratio torus by forgetting common scale. On the chart \(x_b=1\) recover that scale by \(u^n=(\prod x_j)^{-1}\). On the hypersurface \(J=0\), a general unit point of \(W_{n-1,k}=0\) at \(x_i=0\), \(i\ne b\), is transverse to that coordinate hyperplane. Thus \(\prod x_j\) has valuation one there. Eisenstein applied to \(u^{-1}\) proves irreducibility on the determinant-one torus, and hence on its effective quotient. These covers are étale on the tori. For both problems, finiteness and simple Jacobian multiplicity imply a general ordinary fold on the critical divisor by the characteristic-zero divisorial ramification formula. The number over each general branch value still needs proof.

## Recovering the angular critical point from hyperplane contact

We will exhibit two families of hyperplanes tangent along images of codimension-two loci. The lower contact is recovered by ordinary projective duality. Complementation gives the upper contact needed for the affine comparison.

On the lower facet \(x_j=0\) take \(L:P_j=0\). Its pullback is \(x_j e_{s-1}(x_{\hat j})=0\). Let \(Z\) be the smooth irreducible intersection \(x_j=e_{s-1}(x_{\hat j})=0\), and the remaining outputs there are
\[
 x_i e_{s-1}(x_{\widehat{i,j}})
 =-x_i^2 e_{s-2}(x_{\widehat{i,j}}).
\]
Writing \(u_i=1/x_i\) gives exactly the derivatives of \(e_{s-1}(1/u)\) in \(u_i\). Clearing the monomial denominator does not change the projective gradient on the hypersurface. This is the ordinary projective Gauss map of the reciprocal hypersurface \(e_{r-s}(u)=0\). Its image has dimension \(r-3\) by finiteness, so it is generically one-to-one by biduality. The upper case follows by complementing, which exchanges \(P_j=0\) with \(\sum P_i-sP_j=0\) projectively. Explicitly in the upper chart \(x_j=a^{-1}\) with one other coordinate fixed at one, multiply the outputs by \(a\). The latter contact hyperplane pulls back to \(sa e_s(x_{\hat j})=0\), up to sign. Its contact locus comes from \(a=e_s(x_{\hat j})=0\).

For precision, the conormal graph is the closure of the pairs consisting of a general critical point and the target hyperplane annihilating the differential and containing the image point. Away from singularities of the source, this annihilation persists at limits. For the lower contact \(L\), the only codimension-two critical locus of the pulled-back hyperplane is the indicated intersection on the facet, up to closure. On the open torus \(e_{s-1}\) is smooth. On another facet a nonzero restriction is multiaffine up to a monomial, hence has no repeated Laurent factor. The only identically zero facet is the chosen one. At any positive-dimensional ridge the toric variety is smooth. Indeed a face with free subset size strictly between zero and the number of free slots fixes exactly its codimension many coordinates, and the corresponding signed coordinate rays are part of a lattice basis modulo the diagonal. If the entire ridge maps into \(L\), one first normal derivative is nonzero generically. A vertex of the ridge can be moved by one exchange across any one fixed-coordinate constraint, keeping the other fixed and using a free slot. For the coordinate hyperplane at least one such layer has a nonzero coefficient. Distinct monomials there do not cancel. Smaller orbits have insufficient image dimension, including singular vertices. At the chosen facet the ordinary singular set is precisely \(Z\) on its torus. The same statements apply to the upper contact by complement.

At a general point of the lower \(Z\), the facet restriction is étale. Indeed its determinant \(W_{r-1,s}\) does not vanish identically on \(e_{s-1}=0\), by the determinant lemma or the endpoint monomial formula. For the upper contact use complement. Consequently the full differential has rank \(r-2\) there. Use target tangential coordinates as local source coordinates \(y\) together with a normal parameter \(a\) vanishing on the facet. The remaining target coordinate defining \(L\) has the form \(a b(a,y)\) with \(b_y\ne0\) on the intersection. The critical equation is \(b+a b_a=0\), smooth transverse to the facet. In the conormal graph the derivatives in \(y\) of the last output are \(a b_y\). Some component has nonzero derivative in \(a\) at the intersection. Therefore the map from the critical locus to the pair (target point, tangent hyperplane) is immersive there, since the tangential coordinates already detect directions with \(da=0\).

Over a general such pair there is just one point by the preceding Gauss recovery and the exclusion of all other possible centers. Properness of the closed graph and this local immersion imply generic degree one to the target conormal variety. Indeed the fiber has a single reduced point and the map is finite in a neighborhood. Since a general smooth branch point determines its tangent hyperplane uniquely, the critical mapping degree is one. The branch is nonlinear since it admits the distinct coordinate contacts. Its meridians are transpositions. They normally generate by simple connectivity of projective space and avoidance of codimension at least two. This proves the angular theorem.

## Separating the affine facets

Compactify the effective affine map as \([1:F]\) on the root-of-scale cover of the ratio torus given by the weight polytope, with \(F\) the centered moment vector. This finite toric model and its degree are described in the [degree argument](A_EXTERIOR_MONODROMY.md). In the hyperplane at infinity, directions are represented by centered \(h\), \(\sum h_i=0\). On the lower facet at \(i\) the angular output in coordinates \(y_a=h_a-h_i\) for \(a\ne i\) is \(p_{n-1,k}\). In fact before passing to the limit,
\[
 F_a-F_i=(x_a-x_i)e_{k-1}(x_{\widehat{a,i}})
\]
up to the common scale. On the upper facet use complement and \(p_{n-1,n-k}\). The covering chart and the first-order displacement are discussed below.

The lower angular branch has contact of dimension \(n-4\) with
\[
 L_{ij}: k h_j+(n-k)h_i=0,\qquad j\ne i,
\]
by the upper contact of the angular theorem. No other affine facet has the same angular branch, except possibly the opposite one when \(2k=n\). To prove this, suppose another facet is indexed by \(\ell\), with subset size \(s=k\) or \(n-k\) in its frame. A simplex angular map has no branch. Otherwise choose \(j\) distinct from \(i,\ell\). On this other frame put \(y_a=h_a-h_\ell\). Then \(h_\ell=-\sum y_a/n\). If \(\ell\ne i\), the proposed contact form is
\[
 k y_j+(n-k)y_i-\sum y_a .
\]
If \(\ell=i\) and the sizes differ, it is \(k y_j-\sum y_a\). We show that the pullback to this angular model has no singular locus of codimension two dominating a contact of dimension \(n-4\).

For \(\ell\ne i\), the coefficient on an \(s\)-subset is
\(k{\bf1}_j+(n-k){\bf1}_i-s\). None of the facets lies entirely in its zero set. In fact fixing one coordinate still allows at least two sums, since \(2\le s\le r-2,\ r=n-1\). On the open torus, after interchanging \(i,j\) if necessary, the equation is
\[
 c_0 e_s+c_1 x_i e_{s-1}+c_2 x_i x_j e_{s-2}=0
\]
in which the elementary functions use the \(r-2\) other variables, \(c_0 c_2\ne0\), and \(c_1\) can vanish. Singularity forces \(e_{s-2}=e_s=0\) by differentiating in the two special variables and using the equation. If either is a monomial this is impossible. Otherwise they are coprime and the first is smooth. One further derivative in an ordinary variable imposes a genuine extra condition because its \(x_i x_j\) coefficient is nonzero. This leaves codimension at least three. This count may be done on the full torus before common scaling, which preserves codimension.

For \(\ell=i,\ s=n-k\ne k\), the pullback is \(c_0 e_s+c_1 x_j e_{s-1}\) in the remaining \(r-1\) variables with both coefficients nonzero. Again their common zero locus costs two conditions and a tangential derivative a third. No facet is contained. For both comparisons the restrictions to facets are squarefree when nonunit by multiaffinity up to a Laurent unit. At a ridge entirely contained in the hyperplane, some first normal derivative is generically nonzero. To see this for any linear form on the indicator configuration, vanishing on the ridge forces equal coefficients on all free slots. If both one-exchange layers vanished, the coefficients of both fixed slots would equal the free coefficient, hence the entire form would vanish. The primitive ridge charts described above identify these layers with first derivatives. This proves the asserted exclusion. Equality of angular branch images would give equal closed conormal varieties, contradicting the contact of dimension \(n-4\) just found. In the balanced case inversion identifies the two opposite images.

## The local critical germ in the affine compactification

Put \(a=k/d,\ b=n/d\), so \(\gcd(a,b)=1\). Near a general point of the lower facet fix one ordinary ratio to one and denote the ratio of the omitted variable by \(q\). If the other ratios have product \(D\), imposing determinant one gives a common scale \((qD)^{-1/n}\) on the simply connected torus. On the effective torus its \(k\)-th power is retained. All the ratios are effective characters. The extension over them has degree \(b\), and locally, after extracting roots of units, is given by \(q=w^b\), with common output factor a unit times \(w^{-a}\). This identifies just one effective facet chart over each ratio point, with primitive normal parameter \(w\). In projective coordinates the radial output is \(\tau=w^a\) times a unit near a nonzero leading output. The angular map is the projectivization of
\[
 P(x)-q\,Q(x),\qquad Q_j=e_{k-1}(x_{\hat j})
\]
on the \(r=n-1\) retained variables. This calculation uses the previous difference identity. On the open facet torus \(P\) never vanishes simultaneously.

At a general angular fold the normal displacement from \(Q\) is nonzero. It suffices to test on the upper contact used above, since the angular critical divisor is irreducible. In a chart \(x_j=1/v\), multiply \(P,Q\) by \(v\). At \(v=0\), \(e_k(x_{\hat j})=0\), the unique conormal is \(k y_j-\sum y_a\). Its pairing with \(vQ\) in the limit is
\[
 -\sum_{a\ne j} e_{k-2}(x_{\widehat{a,j}})
 =-(r-k+1)e_{k-2}(x_{\hat j}) .
\]
This does not vanish identically on the indicated irreducible elementary hypersurface, including \(k=2\). Thus the displacement is generically transverse.

The closure of the torus critical divisor cuts the lower facet in precisely the angular determinant on its torus, simply at a general fold. This follows either from the bottom coefficient of \(J\), or by dividing the local projective Jacobian by the ubiquitous radial factor \(w^{a-1}\). It is smooth transverse there. Use tangential coordinates on the angular branch as additional parameters. The map of the critical closure, sliced at fixed such parameters, has the two leading orders
\[
 \operatorname{ord}_w\tau=a,\qquad
 \operatorname{ord}_w\delta=b,
\]
where \(\delta\) defines the angular branch in the angular chart. Indeed the scaled critical equation and angular map depend analytically on \(q=w^b\). The source correction to first order in \(q\) pairs to zero with the angular conormal and the direct displacement just computed pairs nontrivially. To see generic degree one uniformly in the tangential parameters \(u\), absorb the radial unit into a new analytic coordinate \(w'\), so \(\tau=(w')^a\) and \(\delta=C(u)(w')^b+O((w')^{b+1})\) with \(C\) nonzero. For any two distinct \(a\)-th roots over the same \(\tau\ne0\), the leading terms of \(\delta\) differ since \(\gcd(a,b)=1\). Shrinking around a general \(u\) makes the separation uniform.

Over a general point of the chosen angular branch at infinity there are no additional centers of the critical closure. Lower-dimensional toric faces have image in linear spans and cannot contain this nonlinear hypersurface. On other facets the angular branch was excluded, except the opposite one in the balanced case. On the chosen facet generic uniqueness was proved above. Finiteness and the local degree computation therefore give critical mapping degree one for \(2k<n\). When \(2k=n\), \(\iota\) identifies the two opposite germs over the same targets and supplies exactly degree two. Since the torus Jacobian is reduced, these are precisely the generic numbers of folds.

The determinant homogenizes in \((n-1)\) times the polytope class. Its facet restrictions are nonzero, for instance by positive spanning at the unit point, so no boundary divisor is included. The finite map pulls a hyperplane back to the polytope class. The degree formula follows by projection. For the monodromy, single swaps normally generate in the nonbalanced case. In the balanced case the involution has only finitely many fixed points, so the two general folds lie at distinct exchanged points. A meridian swaps two pairs with opposite phases and fixes the other labels. These swaps generate a transitive permutation group on pairs, necessarily symmetric. Choose pair origins on a spanning tree so that the tree swaps have zero phase. If all remaining generating swaps had zero phase, the action on individual sheets would be intransitive. At least one swap therefore gives a pair difference of flips upon removal of its plain permutation. Conjugation gives all even flip vectors. All meridians were even, so equality holds. This finishes the ordered effective calculation.
