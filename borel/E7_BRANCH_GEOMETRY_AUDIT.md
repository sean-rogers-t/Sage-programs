# Geometric monodromy in adjoint \(E_7\)

## Statement and proof dependencies

**Theorem.** Take the trace-projection Springer–Cayley map defined by the adjoint representation over \(\mathbb C\). Put \(m=16832\). On the ordered Cartan the effective inverse group is \(S_m\). On the simply connected torus the group on \(2m=33664\) inverse points is
\[
 \{(a_1,\ldots,a_m)\in(\mathbb Z/2)^m:\sum a_i=0\}\rtimes S_m .
\]
These groups persist over the invariant quotient and full Lie algebra. On the ordered Cartan the effective reduced affine branch divisor is irreducible of degree \(140224\). General branching there consists of one ordinary fold. In the simply connected inverse field there are also 28 branch hyperplanes, each with 160 simultaneous pair flips. These statements concern branch divisors of the **function fields**, so a point escaping the torus can contribute ramification.

The input from [Kostant–Michor](https://arxiv.org/abs/math/0109066) is the trace construction and its relation to the torus and quotient inverse problems. Earlier project work supplies the [facet, Morse and degree calculations](EXCEPTIONAL_DEGREES.md), [sheet-product constraint](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md), and an independent [arithmetic central-lift argument](LOW_RANK_CENTRAL_LIFT_AUDIT.md) conditional on the effective group. The present argument uses the [long-coroot proof](EXCEPTIONAL_GAUSS_WORK.md) that the torus Jacobian is irreducible, reduced, and generically a fold. The number of folds above the general branch target needs a separate proof. The exact finite input to that step is isolated below so that it can be audited separately.

## The two kinds of facets

Use the root-lattice torus first, with logarithmic gradient \(M=\sum_\alpha\alpha z^\alpha\) and Jacobian determinant \(J=\det\sum_\alpha\alpha\alpha^t z^\alpha\). This amounts to an invertible linear normalization. On the projective toric variety \(X\) of the root polytope, denote its ample Cartier class by \(L\). The rational map \([1:M]\) comes from sections of \(L\).

* There are 576 simplex facets of primitive height two. Their seven root columns have absolute determinant two. The lattice of differences on the facet thus has index one, by factoring the determinant into the height and the corresponding tangent determinant. The angular map on the facet torus is an isomorphism onto the projective open where all coordinates in this root basis are nonzero. Indeed the ratios of the seven monomials are precisely an integral character basis.
* There are 56 facets of primitive height one, in 28 opposite pairs. Use node 7 for the standard one. The 27 roots there restrict on nodes 1 through 6 to the weights of \(V(\omega_1)\) of \(E_6\). Their differences generate the \(E_6\) root lattice. Use local coordinates on a finite étale cover of the facet torus with the \(E_6\) weight lattice, and a radial parameter \(t\) transverse to the facet. A root of height \(k\) then contributes \(t^{-k}z^\mu\) with \(\mu\) its restricted weight. This chart is étale at the facet since the tangential lattice has finite index in characteristic zero and the height is primitive. The facet torus itself identifies the three central translates. Write
\[
 f=\sum_{\mu\in 27}z^\mu,\qquad g=\sum_{\beta\in E_6}z^\beta,\qquad
 f^-=\sum_{\mu\in 27}z^{-\mu}.
\]
In coordinates on the target given by restriction to \(E_6\) and seventh height, one has
\[
 M' = t^{-1}Df+Dg+tDf^-,\qquad M_7=t^{-1}f-t f^- ,
\]
where \(D\) denotes the six logarithmic derivatives. Constants in the adjoint character have no effect. At \(f\ne0\) put \(\tau=1/M_7\), a transverse parameter, and \(h=M'/M_7\), the six angular coordinates. Then
\[
  h=P(z)+\tau Dg(z)+O(\tau^2),\qquad P=Df/f .
\]
In particular the first normal displacement depends on the full adjoint character at height zero.

## Base points and effective inertia at finite escape

These conclusions do **not** depend on the single-fold witness. The complete base locus consists of 80 points in each height-one facet torus, cut out there by \(f=Df=0\) with nonsingular logarithmic Hessian \(A=D^2 f\). The earlier degree calculation proves this in characteristic zero, including the absence of lower-face base points. The ray charts are smooth. In local logarithmic displacements \(u\) from one of these points the defining projective sections, after multiplying by \(t\), are
\[
 [t:\ Df+tDg+t^2Df^-:\ f-t^2 f^-].
\]
The linear parts are \(t,\ Au+tDg(0),\ 0\), where \(0\) refers to the centered local coordinates. Hence the base ideal is the full maximal ideal. Blow up each of the \(4480\) points. The resulting map is a morphism from a proper variety, with hyperplane class \(L-\sum E\), using \(L\) also for its pullback. Each exceptional divisor \(E\simeq\mathbb P^6\) maps isomorphically onto the projective hyperplane with last coordinate zero. All strict transforms of toric boundary divisors map to infinity.

On the blowup chart \(u=tv\), the tangential affine target has restriction \(Av+Dg(0)\), and
\[
 M_7=t\left(\tfrac12 v^tAv-f^-(0)\right)+O(t^2).
\]
The factor in parentheses is a nonzero polynomial. Thus each exceptional divisor is generically unramified over its affine hyperplane, compatibly with the [logarithmic nonproper analysis](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Over a general point of any such hyperplane exactly \(2\cdot80=160\) places escape, each with residue degree and ramification index one. Properness ensures exhaustion. More explicitly, any prime divisor over an affine target divisor in the finite normalization has a center in the proper model. The center dominates the target divisor and therefore has codimension one, so the valuation agrees with its divisorial local ring on the normal model.

All remaining affine inertia can only be over the image closure \(D_0\) of \(J=0\) in the torus. It is an irreducible hypersurface by the long-coroot argument. It cannot be an affine hyperplane, because it is Weyl-stable and the reflection representation has no invariant line of linear forms. In particular none of the 28 hyperplanes coincides with it. The torus map is finite off those hyperplanes, being proper there by the blowup and affine. This proves that the ordinary branch multiplicity is the last issue for the effective group.

## The precise finite input

The [angular certificate](E7_ANGULAR_CERTIFICATE.md) and [independent reconstruction](E7_FACET_INDEPENDENT_AUDIT.md) prove all three conditions below, including the ordered marking and the checks on the open facet tori. In that certificate the projected target is called \(b\) and the kernel vector is called \(v\).

One needs a projective direction \(y\) in the seven-dimensional target, with the following properties. A modular witness with unchanged units as described below suffices.

1. All seven coordinates in each simplex facet root basis are nonzero. All 56 minuscule heights evaluated on \(y\) are nonzero.
2. For one minuscule facet take the corresponding angular coordinate \(h_0\) of \(y\). On the **effective facet torus**, \(P=h_0,\ f\ne0\) has at least 278 distinct simple solutions and one additional ordinary fold. In particular at that point \(DP\) has corank one. For a nonzero kernel vector \(b\), require \(D^3\log f(b,b,b)\ne0\) and \(b^tDg\ne0\). Here all derivatives are logarithmic in the torus variables. The third derivative is the third centered weight moment divided by \(f\). The symmetric matrix \(DP\) identifies \(b\) with a normal to the angular image at this fold.
3. For one representative of each other opposite pair, the corresponding angular equation has at least 280 distinct simple solutions with \(f\ne0\) on the effective facet torus. Inversion gives the same angular counts on opposite facets.

On the \(E_6\) weight torus the required counts are multiplied by three. If using a simultaneous Weyl quotient one must justify recovering the ordered counts via a regular free target marking and check multiplicities on the open \(f\ne0\). Solutions supported on the base locus do not count. The verification must distinguish reduced points from a length count alone.

To lift a modular witness, first lift the distinguished **source** point while imposing the single determinant equation for \(DP\). The nonzero third derivative gives a nonzero directional derivative of this determinant by the corank-one adjugate identity, so Hensel lifting applies at good odd characteristic. Use the resulting angular image to define the lifted direction. Every indicated simple solution then lifts by the implicit function theorem over the strict henselian base, also after transporting to the other frames since all indicated heights are units. Distinct reductions stay distinct and all nonvanishing conditions persist. The lifted finite set and units give the required complex witness by scalar extension from the finitely generated characteristic-zero field of the data. This argument needs lower bounds on the listed points and does not infer a generic degree from a single modular fiber.

## Why the witness gives one ordinary transposition

Consider a small complex neighborhood of \(y\) in the projective target including a radial coordinate vanishing on the infinity hyperplane.

Near each listed simple minuscule-facet solution the full projective map is a local isomorphism by the displayed expansion. At the distinguished point it is an ordinary fold, because \(\tau\) is a coordinate and the second derivative of the remaining angular map in the kernel direction, paired with its normal, equals \(D^3\log f(b,b,b)\ne0\). In coordinates with \(\tau\) and five independent outputs fixed this is precisely a one-variable nondegenerate quadratic critical point. Its local two sheets branch on a smooth graph with tangent equation
\[
 b^t(h-h_0)=\tau\, b^t Dg.
\]
A varying source point does not alter the displayed linear term since \(b^t DP=0\). Inversion maps to the opposite source point and sends \(M\) to \(-M\). In the same target coordinates it fixes \(h\) and negates \(\tau\). Thus the opposite fold graph has the **opposite nonzero slope**. For small nonzero \(\tau\) a meridian can circle just one graph.

For a simplex facet there is one point over the given angular value on its open torus. The angular coordinates are locally invertible along the facet, and the radial output is \(t^2\) times a unit by primitive height two. After taking a local square root of the unit this contributes two sheets, unramified away from the infinity hyperplane.

The neighborhoods used are disjoint in the toric source. On taking a sufficiently small target neighborhood, the numbers of sheets they furnish over a general point add to
\[
 576\cdot2+56\cdot280=16832.
\]
This is the entire effective degree, independently known as \(21312-56\cdot80\). Thus no unaccounted sheets can alter the local permutation, even in principle from the projective base locus. Choose a general point of one local fold graph off infinity and off the other graph. The minuscule heights remain nonzero, so this is inside the affine finite open. A small meridian acts by exactly one transposition. By irreducibility this is the generic inertia of \(D_0\), and the generically folded torus divisor maps to \(D_0\) with degree one.

Meridians of the affine branch and escape divisors normally generate the complement group by filling loops with disks transverse to their smooth general points and avoiding smaller closed sets. The escape meridians act trivially on effective sheets. The transitive group from an irreducible source is thus generated by transpositions, giving \(S_m\).

## Simply connected lifts by two methods

On any escaping branch the valuation is primitive in the facet direction and the primitive minuscule coweight pairs with \(\omega_7\) as \(3/2\) modulo integers up to sign. Thus the weight-lattice double cover has ramification index two there. On all interior branches it is étale. A wall meridian therefore acts by a pure flip on precisely 160 positions. This nonconstant vector and its conjugates under the full permutation quotient give every even vector. Indeed the difference with a translate exchanging a flipped and an unflipped position is supported on just that pair. Independently, the three smooth split-prime witnesses in the central-lift audit give the same lower bound.

The sheet product is the identity for this adjoint character. Its Weyl-fixed lift gives the even-total upper bound over both the ordered and unmarked targets. Equality follows by group orders. For the Lie target, the regular semisimple inverse problem is the pullback of the quotient inverse problem since equivariance forces inverses into the target torus there. The generic orbit is geometrically integral, so this base extension preserves the group.

## Two degree checks for the reduced effective branch

**Projective intersection.** Homogenize \(J\) as the determinant of the matrix of sections of \(L\). No boundary divisor occurs, since each facet has a spanning set of root columns and its matrix at the positive identity is nonsingular. At a base point the matrix in tangent and normal coordinates is
\[
 \begin{pmatrix}
 D^2 f+tD^2 g+t^2D^2 f^- & Df-t^2Df^-\\
 (Df-t^2Df^-)^t & f+t^2 f^-
 \end{pmatrix}.
\]
Its tangential block is a unit matrix up to invertible change of basis. The scalar Schur complement starts at degree two with \(-u^tAu/2+t^2 f^-(0)\). Hence the strict transform has class \(7L-2\sum E\). It maps birationally onto the projective branch closure by the single-meridian argument. Its degree there is
\[
 (7L-2\sum E)(L-\sum E)^6
 =7\cdot21312-2\cdot4480=140224 .
\]
Mixed terms vanish since \(L\) is pulled back from the variety before the point blowups, and \(E^7=1\).

**Affine norm.** At a generic direction at infinity the same degree count gives all \(m\) sheets with nonsingular leading Hessians. For the minuscule facets this follows by perturbing off the two folds, since the facet Hessian determinant on \(f\ne0\) is proportional to \(f^7\det DP\) by a Schur complement. On simplex facets it follows from the independent columns. Hence \(J\) grows as the seventh power of the line parameter on each sheet, also on the two local simplex sheets, since the radial output has the same pole order as each leading Hessian entry before cancellation and the scaled determinant is nonzero. The rational norm grows to order \(7m\). Its affine zeros consist of \(D_0\) with coefficient one. On each escaping place its order is \(-5\), from six tangential directions of order \(-1\) and a scalar normal Schur derivative of order \(+1\). Equivalently the homogenized determinant vanishes to order two on the blowup while the original has denominator \(t^7\). The pole degree is \(28\cdot160\cdot5\). This recovers
\[
 7m+28\cdot160\cdot5=140224 .
\]

The intersection number alone only gives the degree with multiplicities. The angular calculation establishes critical mapping degree one, which is why both computations give the reduced degree.
