# All exterior powers in type A by comparing two adjacent facets

Let \(G=SL_n(\mathbb C)\) and \(\rho=\Lambda^k\mathbb C^n\), \(1\le k<n\). Work in characteristic zero. The torus cover is over the **ordered** Cartan. Let \(d=(n,k)\), \(a=k/d,\ b=(n-k)/d,\ r=a+b=n/d\), \(E(N,j)\) the Eulerian number of permutations with \(j\) descents, and \(m=rE(n-1,k-1)\). Write \(T=\{t\in(\mathbb C^\times)^n:\prod t_i=1\}\). The effective torus divides by the translation kernel \(\mu_d\). The effective degree is \(m\), and the degree on \(T\) is \(dm\).

## Results for interior powers with \(n\ge5\)

Assume \(n\ge5,\ 2\le k\le n-2\). All groups below are geometric groups on the actual inverse points. The same groups occur on the simultaneous Weyl quotient and on the full Lie target.

* If \(n\ne2k\), the effective group is \(S_m\). On the simply connected points it is \(\ker((\mathbb Z/d)^m\to\mathbb Z/d)\rtimes S_m\), using the sum of coordinates.
* If \(n=2k\), put \(p=m/2\). The effective group is the group of even total flips of \(p\) pairs together with all their permutations. On the simply connected points use \(D=\mu_k\rtimes\langle J\rangle\), where \(J(t)=\zeta_n t^{-1}\) for a primitive \(n\)-th root \(\zeta_n\), and \(J\) acts by inversion on \(\mu_k\). Then the group is
\[
 \ker\left(D^p\longrightarrow D_{\rm ab}\right)\rtimes S_p.
\]
The arrow multiplies in the abelianization. Each of the \(p\) blocks is a regular \(D\)-torsor, and the shifts act on the side commuting with deck transformations.
* The ordered reduced affine branch divisor is irreducible. Its projective degree is \((n-1)m\) in the first case and \((n-1)m/2\) in the second. A general branch point has respectively one and two effective folds.

These are research deductions. The [degree and interpolation note](A_EXTERIOR_MONODROMY.md) gives the background, including the weight formula and an independent stable-range proof. We prove the new assertions below. Complementary powers correspond by inversion on the source and negation of the target.

## Two determinant lemmas

Write
\[
 G_i(t)=t_i e_{k-1}(t_{\hat i}),\qquad H_{ij}=t_j\partial_jG_i .
\]
Here \(e_j\) is an elementary symmetric polynomial, and the hat removes one variable. Up to a constant the desired map is \(M=\Pi G\), with \(\Pi\) subtraction of the coordinate average. Its projective toric compactification by \([1:M]\) on the normal toric variety of the projected hypersimplex is finite, as proved in the degree note. The analogous **angular** map \([G_1:\dots:G_n]\), invariant under scaling all \(t_i\), extends on the normal projective toric variety of the hypersimplex in its difference lattice. It too is finite. Indeed all faces, including the whole polytope, are monomial times elementary characters, with no singular torus zero. The sum of the coordinates recovers \(k e_k\), so no base point occurs. Its degree is \(E(n-1,k-1)\), by normalized volume in the root lattice.

**Angular determinant.** Set \(W_{n,k}=\det(\partial_jG_i)\). For \(2\le k\le n-2\) this homogeneous polynomial of degree \(n(k-1)\) is irreducible. The determinant is nonzero for all \(1\le k<n\), also seen from the positive definite sum of weight outer products at \(t_i=1\). Direct restriction and complementation give
\[
 W_{n,k}|_{t_i=0}=e_{k-1}(t_{\hat i})W_{n-1,k}(t_{\hat i}),\qquad
 W_{n,k}(t)=\mathrm{const}\,(\prod t_i)^{n-2} W_{n,n-k}(1/t).
\]
The first equality uses the single nonzero entry in row \(i\), and holds when \(k<n-1\). For the second, complement each weight \(v\mapsto\mathbf1-v\), an invertible linear transformation on the weight columns since \(\sum v_i=k\). Apply it to \(\det H=(\prod t_i)W_{n,k}\). In particular inversion preserves irreducibility since coordinate factors are absent in the indicated interior range.

For \(n=4,k=2\), restriction to \(t_i=0\) is proportional to the product of the three remaining variables times their sum. A linear divisor must restrict to a coordinate or that sum on every such hyperplane. A coefficient support of size two or three has a restriction of size two, a contradiction. Size one gives a forbidden coordinate, and size four forces the full sum \(S\). But at \(S=0\) the derivative is \(\operatorname{diag}(t)(\mathbf1\mathbf1^t-2I)\), generically invertible for every \(n>2\). A factorization into quadratics would require a square term \(t_j^2\) in one factor by restriction. At every \(i\ne j\) that factor then restricts to a fixed nonzero scalar times \(t_j\sum_{l\ne i} t_l\). Hence it equals that scalar times \(t_j S\), by degree less than three. This too is impossible.

Induct on \(n\), using inversion to take \(2\le k\le n/2\). Now \(W_{n-1,k}\) is irreducible. The elementary polynomial of degree \(k-1\) in \(n-1\) variables is irreducible as well. For instance any nontrivial factorization of a multiaffine polynomial separates the variables, and homogeneity would give a fixed number of variables from each part in every monomial, impossible here. Every homogeneous factor restricts nontrivially at each coordinate hyperplane, with degree unchanged. Thus reducibility forces a factor of degree \(k-1\), restricting everywhere to the elementary polynomial up to a scalar. The scalars agree by double restriction. Since \(k-1<n\), the factor is the full \(e_{k-1}\). For \(k=2\) this was ruled out by the sum-zero test. For \(k\ge3\), apply the same restriction in the complementary problem (also \(n-k\le n-3\)). Its two possible proper factor degrees are \(n-k-1\) and \((n-1)(n-k-1)\), neither of which is the degree \(n-k+1\) of the inverted elementary factor. This proves the lemma.

The angular map has precisely the reduced irreducible divisorial ramification given by the closure of this zero set. On the torus this follows by Euler homogeneity, which supplies an isomorphism in the radial direction. Every boundary divisor maps to the hyperplane of its face. For \(t_i=0\) the normal output \(G_i\) vanishes to order one by the displayed formula for \(G_i\). The valuation here is primitive since weight differences include all coordinate differences. The opposite facet follows by inversion. Restrictions are generically separable, so no boundary divisor adds ramification.

**Affine determinant.** For \(n\ge5\) and \(2\le k\le n/2\), put
\[
 J_0=\mathbf1^t\operatorname{adj}(H)\mathbf1 .
\]
This is a nonzero constant times the determinant on the sum-zero logarithmic directions with projected target. It is homogeneous of degree \(k(n-1)\), and
\[
 J_0|_{t_i=0}=\big(\prod_{j\ne i}t_j\big)W_{n-1,k}.
\]
The latter has distinct irreducible factors. At a general point of \(t_i=t_j=0\) the first-order part is a nonzero multiple of \(t_i+t_j\), by symmetry and the nonzero double restriction of the angular factor at \(t_j=0\). Thus there is a unique factor through each such coordinate plane.

Equality of these factors partitions the two-element subsets equivariantly under \(S_n\). The action is primitive for \(n\ge5\). Indeed equivalence of two intersecting pairs propagates to all pairs, while equivalence of two disjoint pairs forces equivalence of intersecting ones by choosing two different pairs disjoint from the first. If all assigned factors were different, fix \(i\). Every factor of an edge avoiding \(i\) must restrict to a nonconstant divisor of \(W_{n-1,k}\) at \(t_i=0\), since a coordinate factor there would also assign it to an edge through \(i\). This contradicts the single occurrence of that irreducible polynomial. So one factor accounts for all edges.

If another factor exists, it must receive the angular factor at every \(i\), and the first factor must restrict to a scalar times \(\prod_{j\ne i}t_j\) at each \(i\). These scalars agree by the first-order calculation. By degree the first factor would equal \(e_{n-1}\) up to a unit. Test at \(t_1=\dots=t_{n-1}=1,\ t_n=-1/(n-1)\), where \(e_{n-1}=0\). On the standard differences among the first \(n-1\) entries the derivative eigenvalue is
\[
 \binom{n-3}{k-1}-\frac1{n-1}\binom{n-3}{k-2}\ne0 ,
\]
by \(G_i-G_j=(t_i-t_j)e_{k-1}(t_{\widehat{i,j}})\). On the remaining tangent line, take \(t_i=x\) for \(i<n\), \(t_n=-x^{1-n}/(n-1)\). The difference \(G_1-G_n\) is a positive constant times \(x^{k-1}(x-t_n)\). Its derivative at one is nonzero. This proves irreducibility of \(J_0\).

Irreducibility persists on imposing \(\prod t_i=1\). In the projective hypersurface \(J_0=0\), the generic point of \(t_i=0,\ W_{n-1,k}=0\) with all other coordinates nonzero is smooth and has \(t_i\) of order one in an affine chart, by squarefree restriction. Hence adjoining the common scaling needed for determinant one is a degree \(n\) field extension by Eisenstein, applied to the product in the chart. On the projective open torus this extraction is finite étale. Thus the critical divisor on the simply connected torus, and also on its effective quotient, is reduced irreducible. Its general point is an ordinary fold, since the map is finite and Jacobian order one gives ramification index two in characteristic zero. We still need the number of these folds at a general point of their common image.

## A primitive auxiliary cover

For \(2\le s\le q-2\), the angular map of the \((q,s)\) hypersimplex has primitive geometric monodromy. Here primitivity means there is no proper intermediate function field, equivalently no nontrivial invariant partition. Write \(X\) for its normal projective toric source, in the angular difference lattice.

First, \(X\) is simply connected after deleting its singular points and any other closed set of complex codimension at least two. Indeed off the vertices it is smooth. A nonvertex face fixes at most \(q-2\) coordinate entries at zero or one. Its normal cone is spanned by the corresponding signed coordinate vectors, which extend to a basis of \(\mathbb Z^q/\mathbb Z\mathbf1\). Vertices are singular since each has \(q\) incident facets in dimension \(q-1\). The torus surjects on the fundamental group of the smooth locus by general position. Its cocharacter loops along the primitive rays contract across the corresponding boundary divisors. Those rays generate the cocharacter lattice. Further codimension-two deletions do not change this conclusion by transversality.

Second, the angular map has no nonidentity deck automorphism. Any such automorphism fixes all vertices since they are exactly the singular points and have distinct images. It preserves the polytope line bundle pulled back from \(\mathcal O(1)\). The complete monomial basis has only the vertex monomials, since there are no other lattice points. Thus the induced projective transformation fixes each coordinate point and is diagonal. The coordinate sections \(G_i\) of the map must all transform by the same scalar, using the isomorphism of the pulled-back line bundle (any two such identifications differ by a constant). Every vertex occurs in some \(G_i\), forcing the diagonal to be scalar. The complete monomials separate the torus since their differences generate its lattice.

Now suppose the finite map factors as \(X\to Y\to\mathbb P^{q-1}\) with both degrees greater than one, taking \(Y\) normal by integral closure. Some target divisor must ramify in \(Y\), by simple connectivity of projective space after codimension-two deletion. Every divisor over that ramification in \(X\) is then also ramified. The reduced irreducible ramification calculation forces index two already exhausted there, and forbids ramification anywhere in codimension one for \(X\to Y\). Remove singularities and the remaining branch locus on \(Y\), all in codimension at least two. Their inverse images also have codimension at least two by finiteness. The resulting cover is universal by the first observation, hence regular with a nonidentity deck transformation. This extends to \(X\) by normalization, contradicting the second observation. This proves primitivity.

A consequence will separate the critical values at a mixed ridge. Put \(q=n-2,\ s=k-1\), and use \(x=(x_l)\) modulo common scale on its angular torus. The rational function
\[
 L(x)=\frac{e_{s-1}(x)^a e_{s+1}(x)^b}{(\prod x_l)^a}
\]
is scale-invariant since \(na=kr\). Its values at the angular inverses of a general point are distinct and nonzero. For \(s=1\) there is only one inverse. Otherwise \(2\le s\le q-2\) in the chosen range \(k\le n/2\). It suffices by primitivity to show that \(L\) is not a pullback from the angular target. On a boundary divisor \(x_l=0\) it has a pole (both elementary factors stay generically nonzero), so a downstairs function would have a pole at the corresponding target coordinate hyperplane. But \(e_{s-1}(x_{\hat l})=0\) has points in the torus, and its divisor also dominates this hyperplane by finiteness. There \(L\) has no pole. The contradiction proves the consequence by separability.

## Isolating the folds at a mixed ridge

Use the normal projective effective toric compactification for \([1:M]\). An angular point at infinity lies in \(\mathbb P(\mathbf1^\perp)\). Pick distinct indices \(i,j\). The ridge with indicator coordinate \(i\) absent and \(j\) present maps onto the hyperplane
\[
 \delta(c)=(n-k)c_i+k c_j=0
\]
there. Indeed the ridge columns span this hyperplane and its projective angular map is the angular problem of \((n-2,k-1)\) in the other coordinates. To see this explicitly, let \(w\) be a ridge indicator. The \(n-2\) free coordinates determine it, and its fixed 1 is their sum divided by \(k-1\). Projection along \(\mathbf1\) is injective on that linear span. The ridge character differences are the full root lattice on the free coordinates. They are saturated in the tangential lattice: an element of the effective weight lattice lying in that real span of differences has zero entries at \(i,j\), so all its entries are integral since their differences are integral. This avoids any extra angular isogeny.

Take a general point \(c_0\) on the indicated hyperplane. We first account for every kind of limiting inverse.

* Faces strictly smaller than ridges cannot occur by dimension. A ridge fixing two equal entries maps to a hyperplane \(c_l=c_h\), distinct from the displayed one. Among mixed ridges the equation identifies the ordered pair, except when \(n=2k\) it identifies the unordered pair. Indeed as linear forms modulo constants there is a unique repeated coefficient of multiplicity \(n-2\), with the remaining coefficients distinct from it, possibly equal to each other.
* In an open facet torus the angular map is unramified over a general point of this hyperplane. The pullback equation is a nonzero linear combination of distinct face monomials. On a covering torus, after removing a unit, these are squarefree monomials in the free coordinates, hence every nonzero combination is a reduced Laurent polynomial by degree at most one in each variable. Finiteness and generic separability on the pullback divisor give the assertion. This argument includes an empty pullback. In a primitive toric ray chart the radial target equation is a power of the boundary parameter times a unit. Keeping the angular outputs as local coordinates shows that these inverses are unramified away from infinity near the chosen point.
* The open mixed ridge torus has precisely its ordinary angular inverses, unramified at \(c_0\), with \(L\) separating them. In the balanced case include also the opposite ridge, considered below.

Fix a linear form \(\lambda\) nonzero at \(c_0\) and work with \(\lambda(c)=1\). Let \(y\) be the remaining angular coordinates besides \(\delta=\delta(c)\), chosen to be linear in the chart. Let \(\tau\) be the radial coordinate, so \(M=c/\tau\) on the affine target. At a mixed ridge solution use a common scale \(U\) and set
\[
 t_l=U x_l\quad (l\ne i,j),\qquad t_i=U z,\qquad t_j=U/w,
 \qquad U^n=\frac{w}{z X},\quad X=\prod_l x_l
\]
where a single free \(x_l\) is fixed to be one. Near the ridge \(z,w\) tend to zero and the \(x_l\) tend to their indicated nonzero ratios. This follows from ratios of vertex monomials, including replacing a free member by \(i\) or replacing \(j\) by a free nonmember. Conversely for nonzero \(z,w\) these data together with \(w/U^k\) determine the inverse uniquely modulo the translation kernel. Indeed the \(n\) possible scalings give exactly \(r\) choices of \(w/U^k\), with equal values differing only by \(\mu_d\). Every vertex off the ridge has positive order in \(z,w\) relative to a ridge vertex, so these parametrizations approach the indicated ridge point. Equivalently all tangent character ratios have their prescribed limits and the valuation is interior to the ridge normal cone. No smoothness of the toric variety at the ridge is assumed.

Write \(M=(U^k/w)P(z,w,x)\) by grouping subsets according to their two chosen entries. Then
\[
 c=P/\lambda(P),\qquad
 \tau^r=\frac{z^a w^b X^a}{\lambda(P)^r}.
\]
Fixing \(y\), the angular implicit theorem solves the \(x\) uniquely as analytic functions of \(z,w,y\). At the limiting \(x\) put
\[
 A=\frac{(n-k)e_{k-2}(x)}{\lambda(P(0,0,x))},\qquad
 D=\frac{-k e_k(x)}{\lambda(P(0,0,x))}.
\]
Indeed the linear form \(\delta\) takes values \(n-k\) and \(-k\) on projected indicators containing both or neither of \(i,j\), respectively. These produce \(z\) and \(w\) terms. Thus at fixed \(y\) we have
\[
 \delta=Az+Dw+O((z,w)^2),\qquad
 \tau^r=z^a w^b V(z,w,y),\qquad V(0,0,y)=X^a/\lambda(P(0,0,x))^r .
\]
All three leading coefficients are nonzero. On \(zw\ne0\), take logarithmic derivatives of the second equation and clear the two coordinate factors. The critical equation has linear part \(bAz-aDw\). Hence there is exactly one critical graph in \(z,w\), with
\[
 z=\frac{a\delta}{rA}+O(\delta^2),\qquad
 w=\frac{b\delta}{rD}+O(\delta^2).
\]
At small nonzero \(\delta\) this is a simple zero of the determinant also with \(\delta\) fixed, since the gradient of the linear part is independent of the gradient of \(\delta\). It gives an ordinary fold. The critical values obey
\[
 \lim_{\delta\to0}\frac{\tau^r}{\delta^r}
 =\frac{a^a b^b}{r^r (n-k)^a(-k)^b}\frac{1}{L(x)}.
\]
Different ridge inverse points give different limits. For one such point the \(r\) choices of \(\tau\) are distinct at nonzero \(\delta\), each recovering exactly one effective critical point. Varying \(y,\delta\) gives open branch germs. The preceding exhaustion of the projective fiber, properness and the local equations rule out any other simultaneous fold, apart from a possible opposite ridge.

When \(n=2k\), inversion negates \(M\) and scalar translation by \(\zeta_n\) also negates \(M\). Their composition \(J\) preserves \(M\) and is an effective deck involution. It exchanges the two ridges, bijecting all their nearby affine critical points over each fixed target. Thus there are exactly two effective folds in this case. The irreducibility proved above makes the one-fold or two-fold count the generic degree of the critical divisor over the reduced branch.

## Monodromy, lifts and branch degree

In the nonmiddle case the effective meridians are single swaps. In the middle case quotient the effective points further by the deck involution. Its fixed locus in the torus is finite, so at a general branch point the two folds form one orbit and all remaining points are unramified on the quotient. A meridian is a single swap there too. The base is affine space, so meridians and their conjugates generate by the usual transverse filling disk argument. Transitivity follows from irreducibility. A transitive group generated by swaps is symmetric.

Here is one group argument for both simply connected lifts. Let \(D=\mu_d\) in the nonmiddle case or the indicated order-\(2k\) dihedral group in the middle case. The blocks just permuted are free transitive \(D\)-sets over a general target. For the middle case the action is free there because fixed-point sets of all nontranslations are finite. A general meridian acts by a supported block swap with mutually inverse shifts in \(D\). To see this, the full map is finite, and every folded point in the chosen block orbit has index two and a free neighborhood for the deck action. Every unramified inverse is fixed pointwise under continuation around the small disk. Choose right-torsor conventions for the deck action so the shifts act by left multiplication. After any conjugation the meridian still has this form.

Consequently multiplying all shifts in \(D_{\rm ab}\) always gives one. Choose origins along a spanning tree of swaps so the tree swaps are plain permutations. They supply all block permutations. Removing the permutation from each generating swap gives an opposite pair of shifts \(g,g^{-1}\). The entries obtained this way generate \(D\), by transitivity on all points. By conjugation their positions are arbitrary. If \(D\) is abelian this proves equality with the claimed kernel. Otherwise there are at least three blocks since \(E(5,2)=66\) and the middle Eulerian numbers increase thereafter by the Eulerian recurrence. Taking commutators on overlapping pairs places a commutator at just the shared position. Conjugating by rotations realizing any one specified entry there yields the full derived subgroup at that position, since commutators of generators normally generate it. Modulo the independently realized derived subgroups, the abelian argument finishes. Applying the same proof to the effective middle cover with deck group of order two gives its stated even-flip group.

Over the unmarked target, Weyl permutations commute with all deck operations, including \(J\). Thus they introduce no linear change of the block shifts. The only possible enlargement is detected by the total shift in the abelianization. This character is trivial on ordered loops, so it factors through \(S_n\) acting on the marking. Test a coordinate exchange by a small half-loop around the corresponding root wall. The inverse problem is unramified at a generic wall point by the reduced-pullback test in the degree note. Hence the half-loop acts on individual inverses just as the coordinate exchange on this specialized fiber, identifying by analytic continuation in the disk. Two exchanged blocks contribute opposite shifts because the exchange squares to one. A fixed block would require the coordinate exchange on a point to be a deck operation. A scalar operation must be trivial by an unchanged nonzero coordinate. For an inversion times a scalar, the unchanged \(n-2\) coordinates have prescribed squares and the exchanged pair has prescribed product. This locus has dimension at most one and cannot reach a general wall point of dimension \(n-2\). Thus every fixed block contributes zero and the groups coincide. Conjugation over regular semisimple targets transfers this to the Lie base as in the degree note.

Finally homogenize the affine logarithmic determinant on the effective compactification. It gives a section of \((n-1)L_\Delta\) with no boundary components, since each facet has spanning columns and its sum of outer products at the positive identity is nonsingular. Projection formula gives \((n-1)m\) for the ramification pushforward degree. Dividing by the generic critical mapping degree found above proves the reduced branch-degree statements.

## Two endpoint families and the exceptional small middle case

For \(k=1\) or \(n-1\) there is no translation kernel. On the standard torus the derivative of the projected defining map drops rank exactly at \(\sum 1/t_i=0\), with kernel \(v_i=1/t_i\). Indeed the restricted determinant is proportional to \((\prod t_i)\sum 1/t_i\) by the adjugate formula. In reciprocal coordinates this sum cuts a reduced hyperplane before imposing product one. For \(n\ge3\) it stays reduced irreducible there by the same scaling argument, since the product on the projective hyperplane has order one along a generic coordinate section. The target normal therefore recovers the point up to common scaling. The target is nonzero generically and scales by that scalar, giving uniqueness. The ordered group is \(S_n\), and the effective branch has degree \(n(n-1)\) by the same projection argument. In rank one the double cover has two simple branch values directly. The groups persist on all bases. This also agrees with the earlier [trace-polynomial result](SL_TRACE_POLYNOMIAL_MONODROMY.md).

For \(n=4,\ k=2\), put \(x=t_1t_2,\ y=t_1t_3,\ z=t_1t_4\). These are effective torus coordinates, and the simply connected cover adjoins \(u=t_1,\ u^2=xyz\). In a linear frame the map has independent outputs \(x-1/x,\ y-1/y,\ z-1/z\). The effective degree-eight cover is Galois with group \((\mathbb Z/2)^3\) generated by the independent operations \(x\mapsto-1/x\) and analogues. The six branch hyperplanes give four simultaneous effective swaps each. Upstairs lift each operation by \(u\mapsto\mathrm i u/x\) or the corresponding formula. The lifts are commuting involutions. Together with the central sign change of \(u\) they give sixteen deck operations. Thus the ordered degree-sixteen inverse group is \((\mathbb Z/2)^4\) in its regular action.

The Weyl group acts on \(x,y,z\) by permutations and inversion of any even number of coordinates. For example the exchange of indices 1 and 2 interchanges and inverts \(y,z\), sending \(u\) to \(u/(yz)\). These formulas and permutations of \(2,3,4\) suffice. Conjugation on effective deck operations merely permutes the three generators. On lifted operations each inverted coordinate also adds the central sign change to the corresponding generator by direct substitution. Thus the images on the two deck groups are \(S_3\) and the faithful \(S_4\), respectively. Because the ordered actions are regular abelian, every unmarked loop acts affinely on that torsor, with linear part the deck automorphism induced by returning the marking. Every such linear part occurs by connectedness of the free marked open, and all translations already occur. The unmarked and Lie groups are therefore \((\mathbb Z/2)^3\rtimes S_3\) and \((\mathbb Z/2)^4\rtimes S_4\) in the specified actions.

## Additional lifts to connected torus isogenies

Here the source may be a torus cover with no corresponding simple group. Let \(\pi:T'\to T_{\rm eff}\) be any isogeny with connected source, with kernel \(C\). A simultaneous quotient statement assumes the cocharacter sublattice of \(T'\) is stable under the ordinary Weyl action, which we use upstairs. We give the groups as explicit permutation actions.

### Nonmiddle powers

For \(n\ge3,\ n\ne2k\), the ordered group is the sum-zero lift with \(C\) in place of \(\mu_d\), by the same supported-swap proof. The quotient can have an extra constraint coupling a return automorphism and a block shift. Write \(c\) for the product in \(T_{\rm eff}\) of all effective inverse points, and \(c'\in T'\) for any lift. As in the [interpolation proof](A_EXTERIOR_MONODROMY.md), the product is constant by finiteness and is central by Weyl invariance. Choose one origin in each inverse torsor so their product is \(c'\). The quotient group consists of
\[
 (i,g)\mapsto(\sigma(i),b_i\,w(g)),\qquad
 \sigma\in S_m,\quad w\in W,\quad b_i\in C,\quad \prod_i b_i=w(c')/c'.
\]
Indeed continuation keeps the product fixed and the return changes it as indicated. Every \(w\) occurs on the connected free marked open, and ordered continuation fills every allowed shift and permutation for fixed \(w\). Weyl elements with the same action on \(C\) need not be separated as parameters in this permutation description.

There is a formula for the product. The character \(t_i^d\) descends to \(T_{\rm eff}\) and distinguishes all central elements. With \(E=E(n-1,k-1)\),
\[
 (t_i^d)(c)=(-1)^{(r-1)E}.
\]
To prove this, specialize at output zero with scheme multiplicities using finite flatness. Its torus points up to common scaling are precisely the angular inverses of \([1:\cdots:1]\). No point over that angular target lies on a boundary facet. Indeed the facets lie in \(G_i=0\) or \(kG_i=\sum G_l\), with neither containing this target. Each angular point gives \(r\) effective choices of scaling. Multiplicities agree since the local passage to ratios is étale and the zero equations are the angular fiber equations after removing a common unit. The product of \(t_i^d\) over those choices is
\[
 (-1)^{r-1}\, x_i^n/\prod_l x_l
\]
in any angular representative \(x\). In the product over angular points every ratio \(x_i/x_l\) contributes one, by pairing under the exchange of \(i,l\) with matching multiplicities. A fixed ratio point has equal corresponding coordinates since a third coordinate is nonzero and unchanged. This proves the formula. In particular if \(c=1\) we can take \(c'=1\). A genuine obstruction to a zero-total convention occurs for the squaring isogeny of the standard torus when \(n\ge6,\ n\equiv2\bmod4\). Then \(c=-I\), and no central lift squares to it. A zero-total convention for every return would force a Weyl-fixed product of origins, which must be central. The qualification \(n\equiv2\bmod4\) is necessary in this example.

The identical product calculation applies to the [symmetric-power theorem](A_SYMMETRIC_POWER_MONODROMY.md) with \(E=k^{n-1}\) on its stated range. There only the coordinate-zero angular facets occur.

### Middle powers with \(n\ge6\)

Let \(z\) be the scalar \(\zeta_n\) in \(T_{\rm eff}\), choose a lift \(z'\in T'\), and put
\[
 D=C\rtimes\langle j\rangle,\qquad j(y)=z'/y .
\]
Then \(D_{\rm ab}=C/2C\oplus\mathbb F_2\), using additive notation there. Write \(K=\ker(D^p\to D_{\rm ab})\). The ordered and simultaneous quotient groups respectively are
\[
 K\rtimes S_p,\qquad K\rtimes(S_p\times\operatorname{im}(W\to\operatorname{Aut}D)).
\]
The last factor acts by the same automorphism in every block, using conjugation on deck transformations. In particular \(w j w^{-1}\) equals \(j\) followed by translation by \(w(z')/z'\). The ordered result follows from the same supported-swap proof, now for this \(D\). In the quotient the linear action on deck transformations is detectable on the free labels and every \(w\) occurs. It suffices to choose origins so that every quotient return has zero total shift in \(D_{\rm ab}\). Then the displayed group is filled by multiplying each return by the ordered kernel.

Here are the details of this adjustment. Write \(Q^\vee\subset\Lambda\subset P^\vee\) for the coroot lattice, the effective cocharacter lattice and the coweight lattice. We have \(C=\Lambda/\Lambda'\) with \(\Lambda'=X_*(T')\). Choose \(\lambda\in P^\vee\) representing the central scalar \(\zeta_n\) on the simply connected torus and take \(z'=\exp(2\pi i\lambda)\) upstairs. Then \(P^\vee=\Lambda+\mathbb Z\lambda\), and \(P^\vee/\Lambda\) has order two. A simple reflection \(s=s_\alpha\) with coroot \(h\) acts on \(D_{\rm ab}\) by
\[
 (q,e)\mapsto(q-\langle\alpha,q+e\lambda\rangle h,e).
\]
Here \(q\) is represented in \(\Lambda\), and \(e=0,1\). Ordered loops have zero total, so the return total depends only on \(w\) and satisfies the cocycle law. A change of origins with total \(b\) changes a reflection total by \(sb-b\), with either inverse convention since this abelianization has exponent two.

Use a small half-loop at a general root wall point, where the entire inverse extends étale. The return then acts as \(s\) on that fiber. For two exchanged blocks, the total of their two shifts belongs to \((1-s)D_{\rm ab}\), since the return squares to one. This is contained in the span of \(h\). A fixed block cannot exchange its two effective sides. Indeed the inversion case in the previous wall argument restricts its effective point to the image of a locus of dimension at most one, by taking a simply connected lift. So the effective point \(x\) is fixed, with \(x^\alpha=1\) by the unchanged-coordinate argument upstairs on the determinant-one torus. Represent a chosen lift \(y\) of \(x\) in \(T'\) as \(\exp(2\pi i u)\). Then \(\langle\alpha,u\rangle\) is integral, and \(s(y)/y\) is a translation by an integral multiple of \(h\). This proves that every simple-reflection total is of the form \(c_i h_i\) with \(c_i\in\mathbb F_2\).

Choose a coweight \(\kappa\) with \(\langle\alpha_i,\kappa\rangle=c_i\bmod2\) simultaneously. Write it \(q+e\lambda\) as above and change one origin by an element with class \((q,e)\). The displayed reflection formula cancels every simple total, hence all totals. Compare the [exceptional isogeny calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md), where escaping points require an additional argument.

### Independent one-coordinate factors

For the exceptional \(n=4,k=2\) effective coordinates \(x,y,z\), and also \(n=2,k=1\) with just \(x\), the outputs are independent \(x_i-1/x_i\). Write \(l=3\) or \(1\), \(A=\mathbb Z^l\) for the effective cocharacters, and \(\Lambda'\subset A\) for the chosen source. Let \(S\) be the full group of coordinate sign changes on \(A\), \(B=\bigcap_{\sigma\in S}\sigma\Lambda'\), and
\[
 \mathcal G=(A/B)\rtimes S,\qquad H'=\Lambda'/B.
\]
The ordered permutation group is \(\mathcal G\) acting on the right cosets \(H'\backslash\mathcal G\) by right translation (that is, the cosets written \(H'g\)). The simultaneous quotient group is generated by this action and the natural Weyl conjugations on those cosets, described below.

Indeed on \(\mathbb C^l/B\), using \(x_i=\exp(2\pi i u_i)\), the transformations translating by \(A/B\) and independently replacing \(u_i\) by \(1/2-u_i\) give the indicated deck group. They are algebraic on the torus and account for the full degree, making this a Galois cover. Its intermediate source is the quotient by \(H'\), whose core is trivial by the definition of \(B\). This proves the ordered assertion. A Weyl element acts linearly on \(u\) by the signed permutations already specified (ordinary inversion in rank one), preserving \(B\) and \(\Lambda'\) and normalizing \(\mathcal G\). In particular negating a coordinate changes its lifted flip by the corresponding integral translation up to sign. Label the full Galois fiber using one origin. A Weyl return acts by this conjugation followed by a right translation, descending to the stated cosets. Since every return occurs and all right translations are already present, these are explicit generators for every allowed lattice.

## Independent checks

The [facet-contact proof](EXTERIOR_ANGULAR_PROOF.md) obtains the same critical multiplicities without using mixed ridges. The [stable interpolation proof](A_EXTERIOR_MONODROMY.md) recovers the result by a third method in its stated range. The [fiber checks](EXTERIOR_ANGULAR_AUDIT.md) test actual affine and angular multiplicities.

Run the [ridge check](tools/audit_exterior_ridge.py) from this directory.

~~~sh
sage -python tools/audit_exterior_ridge.py
~~~

It constructs rational angular fiber algebras by elimination. Multiplication by \(L\) has squarefree characteristic polynomial with nonzero constant term in the full expected lengths \(4,11,26\) for \((n,k)=(6,3),(7,3),(8,3)\), respectively. The \(SL_4\) test uses all 24 original coordinate permutations on the cocharacter lattices to compute the conjugations of the affine flip lifts. The effective and lifted return image orders are six and 24. These checks passed. The general statements use the proofs above.
