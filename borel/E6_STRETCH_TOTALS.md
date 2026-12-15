# What the smooth proper-face condition buys for central rotations

## A zero-total theorem including non-self-dual E6

Let \(G\) be simple simply connected of type \(E_6\) over \(\mathbb C\), with Weyl vector \(\rho\). Let \(\nu\) be zero or any dominant integral weight whose inverse degree reaches its full weight-polytope volume. By the [E6 classification](E6_FULL_VOLUME.md) the nonzero choices in Bourbaki numbering are
\[
               \omega_1,\quad\omega_6,\quad
             3\omega_1,\quad 3\omega_6,\quad 2\omega_2 .
\]
For every integer \(m\ge2\) take the irreducible with highest weight
\[
                       \lambda=(m-1)\rho+m\nu .
\]
Use the [Kostant–Michor projection](https://arxiv.org/abs/math/0109066) and [Rogers's torus formula](https://arxiv.org/abs/1701.01538), with the constant trace identification suppressed in the proof. Let \(d\) be the degree on effective inverse points and \(C\) the central kernel.

**On actual inverse points the geometric group is**
\[
                 \ker(C^d\xrightarrow{\sum}C)\rtimes S_d.
\]
It is the same on the ordered Cartan, simultaneous Weyl quotient and Lie algebra bases. Here \(C\) is trivial for the \(\omega_1,\omega_6\) seeds with \(3\nmid m\), and cyclic of order three otherwise. Thus the total vanishes even on the non-self-dual \(3\omega_1\) and \(3\omega_6\) families, with no divisibility condition on the stretching parameter. Also each of these stretches has **exactly one** critical inverse on the effective torus over the general point of the nonconical branch, by the [vertex separation theorem](STRETCHED_VERTEX_SEPARATION.md) and [ADE determinant theorem](ADE_REGULAR_DETERMINANT.md). The latter assertion uses a separate proof from the total computation.

The restriction on the seed matters. The [full wreath example](E6_TOTAL_SESSION.md) has a nonzero total at every \(m\equiv2\bmod3\), from the different seed \(4\omega_1+\omega_3\). That seed has useful transverse facets for testing a single meridian. At least one other proper face has singular zeros by the classification.

We prove a more general facet formula first. The [earlier proper-face criterion](FACE_NONDEGENERACY_CLASSIFICATION.md), [rotation rule](GENERAL_ROTATION_FORMULA.md), [conormal count](E6_TOTAL_SESSION.md) and their cited classical inputs are used below. The new application and the stretch formula are project deductions. A further published input is [Huh, Theorems 1 and 4.1](https://arxiv.org/abs/1207.0553).

## Factoring every escape valuation through the facets

For this argument allow any irreducible root system of rank at least three. Use the root lattice \(Q\) as effective character lattice, thus assume \(\lambda\in Q\). Write \(P^\vee\) for its dual. Suppose every proper face character of \(\nu\) has smooth zero scheme on its torus, or \(\nu=0\). The [volume criterion](FACE_NONDEGENERACY_CLASSIFICATION.md) gives this hypothesis. No smoothness condition on the zero scheme of \(\chi_\nu\) in the full torus is needed. The Weyl formula splits the actual highest-weight character as
\[
   \Phi(t)=t^{(m-1)\rho}\prod_{\alpha>0}
       (1+\cdots+t^{-(m-1)\alpha})\ \chi_\nu(t^m).
\]
Monomials in this expression may use lifts. Removing the highest monomial leaves root-lattice polynomials. Use the root letters for the resulting charts.

Every divisorial place escaping to infinity above a finite target has valuation parallel, up to Weyl action, to a fundamental coweight. Indeed by the [residue identity](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) it maps onto its orthogonal hyperplane. Move the negative valuation to a closed positive chamber and let \(I\) be the simple roots pairing to zero. Pull out the top monomial. The only factors of the product that can vanish are now simple arrangement factors supported on the retained root system,
\[
        t^{m\alpha}=1,\quad t^\alpha\ne1,\qquad \alpha\in R_I^+.
\]
The normalized residual \(\chi_\nu\) on the boundary is the top Levi character \(f_I\) at the \(m\)-th powers of the retained letters, up to a unit. It is smooth at each zero. Indeed every such proper subset \(I\) exposes a proper face for nonzero \(\nu\), since the nonzero weight polytope is full-dimensional.

**Transversality holds automatically.** On the root torus of \(I\), write \(z\) for the tuple of powered letters. At a zero of \(f_I(z)\), every reflection in a root \(\alpha\) with \(z^\alpha=1\) fixes its logarithmic differential. The normalized character transforms by a monomial in \(z^\alpha\) with value one there, and the derivative of the monomial multiplies the zero value. Hence that nonzero differential annihilates all the corresponding coroots. In the invariant metric the root span is the complexification of a positive definite real space. The differential therefore gives a normal independent of all active wall normals. The same statement holds on taking \(m\)-th powers, which scales log differentials by \(m\).

Here is a direct proof that no lower-dimensional face can give a general target on a hyperplane. Near the angular limit write the character as a diverging monomial times a unit, the product of active wall logs and the actual moving residual factor if it vanishes in the limit. The character is nonzero at the generic inverse, so these log derivatives can be taken along the valuation. At least one factor vanishes. Otherwise the gradient has a pole in the exposing direction. Among the wall logs and the moving residual vanishing, take those of largest positive order. In \(D\Phi/\Phi\) their limiting normal covectors divided by the corresponding leading coefficients cannot sum to zero. The residual differential, if present among these, is independent. The wall terms alone cannot cancel since pairing with the angular displacement coefficient at that order counts those terms. Log derivatives in the omitted coordinates of the normalized residual vanish at the limit. In fact it is analytic in the retained letters and the inverse simple-root letters tending to zero, so those derivatives have a vanishing coordinate as factor. Unit and monomial log derivatives stay bounded. Thus the leading direction of \(D\Phi\) is in the span of \(I\). The limit is a general point of a target hyperplane, forcing \(|I|\ge \operatorname{rank}(G)-1\), as asserted.

## A formula with a bounded period for the whole stretch family

Fix such a facet by deleting one simple root \(i\). Put \(q=\operatorname{rank}Q_I\). The angular lattice is exactly \(Q_I\). Write \(E_i(m)\) for the oriented radial sum, so the valuation contribution is \(-E_i(m)\omega_i^\vee\) before adding its opposite, as in the [local rule](E6_TOTAL_SESSION.md). The following computation uses the seed and root data independent of \(m\).

Choose \(A\subseteq R_I^+\), the proposed exact set of active walls. Let \(L\) be its saturated span in \(Q_I\) and \(s=q-\operatorname{rank} L\). Take each character \(\delta:L/\mathbb ZA\to\mathbb C^\times\). This indexes the \(s\)-dimensional coset \(Z_\delta\) of powered angular points \(z\) whose restriction to \(L\) is \(\delta\). Regard \(\delta\) also as a character of \(L\).

Define \(g(A,\delta)\) as follows.

* For \(s=0\) take 1. The residual cannot vanish at this point by transversality.
* For \(s>0\) count on \(Z_\delta\) the zeros of \(f_I\) whose logarithmic differential along the coset has a prescribed general projective direction. Use zero for an empty zero scheme or nondominant image. Equivalently take \((-1)^{s-1}\) times the Euler characteristic of these **whole coset zeros**, by [Huh, Theorem 1](https://arxiv.org/abs/1207.0553) applied componentwise to the smooth closed hypersurface in the coset torus. A constant log one-form is critical exactly where its restriction to that hypersurface vanishes.

Indeed if the residual is inactive only \(s=0\) can contribute, since otherwise a fixed nonzero flat tangent direction annihilates the target. With active residual the conormal condition restricts on the flat to the prescribed projective log direction. Any additional root with powered value one must belong to \(L\) at such a general solution. For a root outside the span, the same reflection argument would force all possible normal covectors into
\[
       \operatorname{span}(A)+
               \operatorname{span}(A\cup\{\alpha\})^\perp,
\]
a fixed proper subspace. Thus no additional deletion for larger powered root spans is needed in the definition of \(g\).

Write \(N(A,\delta,m)\) for the number of characters \(\epsilon:L\to\mathbb C^\times\) with
\[
 \epsilon^m=\delta,\qquad \epsilon(\alpha)\ne1\ (\alpha\in A),\qquad
 \epsilon(\gamma)=1\quad
  (\gamma\in R_I^+\cap L,\ \gamma\notin A,\ \delta(\gamma)=1).
\]
These are exactly the restrictions of angular lifts with the specified active walls. Each gives \(m^s\) lifts over a counted \(z\) since \(L\) is saturated.

Set \(b=|A|+\mathbf1_{s>0}\) and let \(\mu(A)\) be the normal log derivative degree of the product of the linear forms in \(A\), on their essential normal space. Use one for the empty product. An independent extra linear factor does not change that degree. For these real arrangements one can also compute it by the absolute constant coefficient of the essential arrangement characteristic polynomial, as proved with published inputs in the [arrangement note](RHO_ESCAPE_AND_DEGREE.md). The value is positive. The [local normal count](E6_TOTAL_SESSION.md) now gives
\[
          E_i(m)=\sum_{A,\delta:\ b\ge2}
              (b-1)\mu(A)g(A,\delta)\,m^s N(A,\delta,m).
          \tag{1}
\]
That count retains the full moving residual in local coordinates. It counts source valuations with residue degrees, including places unramified over finite target, and introduces no target ramification multiplier.

In particular these sums are **quasi-polynomials in \(m\) of degree at most \(q\)**, evaluated whenever the effective lattice is \(Q\). To compute \(N\), use inclusion-exclusion on \(\epsilon(\alpha)\ne1\). In each term let \(K\) be generated by all roots on which the term requires \(\epsilon=1\), including the final list of \(\gamma\)'s. They all kill \(\delta\). In
\(L/K\simeq\mathbb Z^e\oplus\bigoplus_j\mathbb Z/d_j\),
the count is \(m^e\prod_j\gcd(m,d_j)\) if the torsion restriction of \(\delta\) has an \(m\)-th root as a character of the torsion subgroup, and zero otherwise. Thus the period divides the least common multiple of the torsion exponents for sublattices generated by subsets of roots. The degree bound follows from \(e\le q-s\). On each residue class the polynomial has integer coefficients.

For the E6 facets the period bound is two. The proper diagrams in question are products of A chains or \(D_5\). In A a set of differences generates the saturated direct sum of difference lattices on connected blocks. For D use vector letters, joining indices for the roots \(e_i\pm e_j\). Change signs to make a spanning tree in each block use differences only. Additional sums, if any, generate together with the differences all vectors of even sum on that block. Differences alone give the zero-sum lattice. Thus twice every vector of the saturation is in the span over \(\mathbb Z\), also when intersecting with the ambient even-sum lattice.

Formula (1) and the [ordinary norm rule](GENERAL_ROTATION_FORMULA.md) give consequences beyond E6. For an unpaired cover, add opposite oriented vectors at each wall and reduce modulo the simply connected cocharacter lattice. The resulting classes generate the ordered translation total. In particular for a center of exponent dividing \(m\), all totals vanish. Indeed every \(s>0\) term has a factor \(m\). The \(s=0\) terms involve only the arrangement and match exactly in opposite orientations by Weyl opposition, which identifies the unlabelled retained root systems and their root lattices. The two fundamental coweights have opposite classes. For paired covers there is a different one-orientation rule in the [transfer theorem](UNIFORM_MONODROMY_TRANSFER.md). One must keep the two counts separate before applying that rule.

## Completing the E6 calculation

The [odd-sign theorem](E6_SIGNED_SESSION.md) and the [lift rule](UNIFORM_MONODROMY_TRANSFER.md) give the symmetric permutation of the \(d\) effective points and all independent zero-total rotations. Only the translation total is in question. If \(3\mid m\), it vanishes by the preceding result. For \(3\nmid m\), the minuscule seeds have trivial central kernel. Self-dual seeds, including zero and \(2\omega_2\), give zero total by inversion. By the classification we need only \(\nu=3\omega_1\), with its dual following by inversion and target negation.

Only walls with omitted \(1,3,5,6\) matter modulo the simply connected cocharacters. Their fundamental coweights are precisely the ones outside \(Q\). We show every \(s>0\) contribution vanishes modulo three. Here is the volume input used for this purpose. For a Laurent hypersurface of dimension \(s-1\) in an \(s\)-torus, with full-dimensional Newton polytope, smooth zeros and smooth zeros on every proper face, its log Gauss degree is the normalized Newton volume by [Huh, Theorems 1 and 4.1](https://arxiv.org/abs/1207.0553). We include a direct explanation. Take the normal toric compactification of the polytope, using the character lattice of the actual torus under consideration. Intersect the equation with \(s-1\) general linear combinations of its logarithmic derivatives, all sections of the same polytope bundle. On a boundary orbit these specialize up to monomials to face equations and derivatives, adding multiples of the face equation if a monomial is removed. At a face zero the log gradient is nonzero and lies in the proper linear space parallel to that face. A prescribed general direction avoids them all. In the torus the general intersections are simple by separability, or empty if the direction map is nondominant. Hence the top self-intersection, the normalized volume, counts exactly the log Gauss points. This also covers curves of parameters with \(s=1\), where we just count roots.

* Omitting node 1 leaves constant residual. Omitting node 3 leaves a cubic complete symmetric function on the \(A_1\) factor. Omitting node 5 gives a cubic complete symmetric function on the \(A_4\) factor. On the latter two faces a contributing positive-dimensional powered flat can have free directions only on the active A chain, since a direction on an inactive component would force a general target to vanish there. On the active chain write letters modulo common scaling. A flat repeats letters within each block. The residual on a flat of dimension \(s\) is \(h_3\) on \(s+1\) letters with these repetitions, up to a monomial. Its projective Newton simplex has size three. Smoothness on every face follows from the complete symmetric derivative proof in the [classification](E6_FULL_VOLUME.md), since setting letters to zero omits them, and derivatives in a repeated block coincide and add with a nonzero multiplier. Thus \(g=3^s\).
* Omitting node 6 leaves a trace-free vector cubic on \(D_5\). The powered flat can be studied on the vector torus covering its root torus with kernel of order two, simultaneous negation. Sum over the connected preimage components. Their log Gauss counts add to twice \(g\), by étaleness, with the pullbacks of the same general direction. On each component the relations \(z_i z_j^{\pm1}=1\) in vector letters give pins \(\pm1\) and independent free blocks with letters equal or inverse. This description uses the equations from \(A\), taking components to impose the specific torsion character \(\delta\). Choose one free letter per such block as coordinate. For \(x_i=z_i+z_i^{-1}\) the character on this cover is \(h_3(x)-7h_1(x)\) up to a unit monomial. The zero scheme is already smooth by transversality. The Newton polytope after substitution and monomial removal is the \(s\)-dimensional radius-three cross-polytope. Indeed all powers have vector one-norm at most three and each pure cube and inverse cube occurs positively. On a proper face the leading polynomial uses only the maximizing signed free letters, with repetitions, and is \(h_3\) there. All its torus zeros are smooth as just proved. The volume is \(2^s3^s\) by decomposition into orthants. Each component count is divisible by three, and therefore so is \(g\).

Thus all oriented differences give total zero. Forgetting the marking cannot add a nontrivial map from the reflection group to the order-three kernel. The usual transfer to the Lie target gives the theorem on all bases.

## Scope and checks

Formula (1) assumes smoothness of the retained residuals. The local version can still work one facet at a time without the global condition, as in the [nonzero-total example and exact count](E6_TOTAL_SESSION.md) and its [independent calculation](E6_TOTAL_AUDIT.md). A purely zero-dimensional arrangement intersection count fails when free flats carrying residual zeros have dominant conormal projection. These are exactly the \(s>0\) terms here.

The [small verifier](tools/check_e6_stretch_totals.py) checks the classification of the relevant facet lattices, the norm residue data and the signed-flat Newton reductions independently in fixed dimension. The [full-degree verifier](tools/check_e6_full_volume.py) checks the finite smoothness inputs. The argument giving the period bound and proving vanishing in every stretch is in the text. Neither the isolated list of full-volume seeds nor the vanishing conclusion applies to arbitrary strictly dominant E6 weights outside the stated families.
