# Branching at a crosspolytope facet and exceptional adjoint monodromy

## Result and scope

Over \(\mathbb C\), take the adjoint representation, the effective torus with character lattice the root lattice \(Q\), and ordered Cartan target. Up to a fixed linear change of coordinates the map is
\[
 M(z)=\sum_{\alpha\in\Phi}\alpha z^\alpha,\qquad
 H(z)=d_{\log}M=\sum_{\alpha\in\Phi}\alpha\alpha^t z^\alpha,\qquad J=\det H .
\]
The zero weights contribute nothing. The following are deductions here.

* In \(F_4,E_6,E_7,E_8\), the critical divisor \(R=V(J)\) is reduced and irreducible. Its image closure is a hypersurface. At a general point of \(R\) the map has ramification index two.
* In \(F_4,E_8\) the map on \(R\) is generically one-to-one onto its image. The geometric inverse groups are respectively \(S_{384}\) and \(S_{328320}\), on the ordered Cartan, invariant quotient and full Lie algebra. These centers are trivial. The reduced ordered branch degrees are \(1536\) and \(2626560\).
* The [E6 arithmetic proof](E6_ARITHMETIC_MONODROMY.md) and [E7 angular proof](E7_BRANCH_GEOMETRY_AUDIT.md) handle the remaining types separately. The first assertion by itself leaves the number of simultaneous folds open. The geometric argument for the second assertion uses a finite compactified map with crosspolytope facets. The adjoint \(E_6,E_7\) maps have base points at infinity and require a separate argument.

The degree and boundary inputs are the earlier [\(F_4\) computation](F4_MIXTURE_DEGREES.md) and [\(E_8\) toric proof](E8_ADJOINT_TORUS_DEGREE.md). The trace projection and relation of inverse problems are from [Kostant–Michor](https://arxiv.org/abs/math/0109066). We use ordinary characteristic-zero geometry, the orbit and chart description of projective toric varieties, and finite-field certificates detailed below. No priority claim is intended.

## One direction suffices to certify an entire critical divisor

For a Laurent polynomial over a field, the width along a cocharacter is the difference between largest and smallest pairings in its support. Width is additive under products because the leading and trailing forms multiply. Fix a Weyl orbit \(V\) of cocharacters whose rank-one squares span the full symmetric square over \(\mathbb Q\). Any two nonunits in a Laurent polynomial ring have positive width simultaneously along some \(v\in V\). Indeed take a nonzero difference of exponents from each support. If no such \(v\) exists, the product of the resulting two nonzero linear forms vanishes on \(V\), contradicting the span assumption.

Suppose a Weyl-invariant polynomial retains full width on specializing along one such direction to a one-variable Laurent polynomial over \(\mathbb F_p\), irreducible there up to Laurent units. Weyl transport gives such a specialization along every member of \(V\). Every factor keeps its width along each successful section, so two nonunits, even equal ones, are impossible over \(\mathbb F_p\). A smooth rational zero gives absolute irreducibility, since otherwise the distinct geometric factors permuted transitively by Frobenius would all pass through this point. Finite fields are perfect. For the lift to characteristic zero it suffices that these widths were already maximal over characteristic zero. In any putative factorization over a number field, work at a place over \(p\) and rescale the factors to integral primitive Laurent polynomials. Their reductions are nonzero, and their product reduces to the original polynomial up to a unit by the content rule. Each factor retains all the indicated widths by additivity. Every nonunit therefore remains a nonunit, contradicting absolute irreducibility in the residue field. This proves geometric irreducibility with multiplicity one.

Apply this test to \(J\), invariant because Weyl basis changes have determinant \(\pm1\). Use the first simple coroot in Bourbaki order. Every root has pairing at most two in absolute value, with exactly one root of pairing two and its negative of pairing minus two. Cauchy–Binet expresses the determinant using sets of \(n\) independent roots, so every exponent on a section \(zX^v\) lies between \(-(n+1)\) and \(n+1\), with \(n\) the rank. The following data are checked by [the long-coroot script](tools/check_exceptional_gauss.py) over \(\mathbb F_{1009}\). It generates the roots, checks the symmetric-square span by rational rank, and verifies that \(X^{n+1}J(zX^v)\) has nonzero constant, degree \(2(n+1)\), and is irreducible for the indicated simple-root values \(z\).

| Type | \(z\) for irreducibility | \(z'\) for a smooth zero | \(X'\) |
|---|---|---|---:|
| \(F_4\) | 657,827,267,820 | 69,21,412,563 | 793 |
| \(E_6\) | 813,588,842,83,497,781 | 825,747,272,679,823,625 | 362 |
| \(E_7\) | 120,506,61,224,787,295,133 | 332,971,155,405,667,50,75 | 733 |
| \(E_8\) | 32,471,500,465,400,507,587,197 | 233,380,986,385,130,198,722,45 | 906 |

At \(z'(X')^v\) the sectional determinant has a simple zero. The matrix has corank one, and for a nonzero kernel vector \(u\) the test verifies
\[
 \sum_\alpha (\alpha^t u)^3 z^\alpha\ne0
\]
at this point. This expression, times a unit, is the derivative of the determinant in the logarithmic kernel direction by the rank-one adjugate formula. Lift the simple root with fixed integral unit coordinates by Hensel's lemma. The rank and nonvanishing persist in characteristic zero. Hence at a general point of \(R\) the kernel is transverse to \(R\), the restriction has rank \(n-1\), and the map has an ordinary fold. In local coordinates with the first \(n-1\) output coordinates used as source coordinates, the remaining function has vanishing first and nonvanishing second derivative in the last variable. This proves the first assertion including the image dimension, without asserting uniqueness in a fiber.

## The compactified map for \(F_4,E_8\)

Use Euclidean coordinates with long roots \(\pm e_i\pm e_j\) and half-sign roots \((\pm1,\ldots,\pm1)/2\). In \(E_8\) include only even minus parity. In \(F_4\) include all signs and also \(\pm e_i\). Write \(d=n-1\), and put \(c=1\) for \(F_4\), \(c=0\) for \(E_8\).

On the normal projective toric variety \(X\) of the root polytope \(\Delta\), the sections with coordinates \([1:M]\) define an everywhere finite map to \(\mathbb P^n\). Indeed the facets are crosspolytopes, with also simplex facets in \(E_8\). On a simplex the root columns are linearly independent. At a crosspolytope use the facet exposed by \(e_n\), all others being Weyl translates. The roots there are \(e_n\pm e_j\) for \(j\le d\), and also \(e_n\) when \(c=1\). In the facet torus write
\[
 x_j=s_j+s_j^{-1},\qquad w_j=s_j-s_j^{-1},\qquad S=c+\sum x_j .
\]
The projective value at infinity is \([w_1:\cdots:w_d:S]\). Here \(s_j\) parametrize the torus exactly in \(F_4\) and modulo simultaneous negation in \(E_8\). In fact \(Q\cap e_n^\perp\) is \(\mathbb Z^d\) or the even-sum sublattice \(D_d\), respectively, and the facet differences generate it. If all \(w_j=0\), then \(S=c+2\sum\pm1\ne0\) in both cases. All proper subfaces of facets are simplices supported only at vertices. This proves absence of base points. The pulled-back hyperplane bundle is ample, giving finiteness. The affine inverse image is precisely the torus.

Let \(\bar R\) be the closure of \(R\). Homogenize \(J\) as a section of the bundle of \(n\Delta\) by taking the determinant of the homogenized \(H\). Its restriction to each facet is the determinant obtained using only that facet's roots. It is nonzero at the positive real identity of the facet torus because the roots span and all weights are positive. Thus the divisor of this section is exactly \(\bar R\), with no boundary components. On simplex facet interiors there are no zeros. On the standard crosspolytope the determinant, up to the torus trivialization, equals
\[
 \det\begin{pmatrix}\operatorname{diag}(x_j)&w\\ w^t&S\end{pmatrix}
 =\left(\prod x_j\right)\left(c+4\sum 1/x_j\right).
\]
Points with any \(x_j=0\) require at least two of these coordinates to vanish and have codimension at least two in the facet. Thus they cannot dominate a hypersurface in the target at infinity.

## Recovering one critical point in a facet from a normal

On \(\prod x_j\ne0\) let \(C\) be the facet critical equation \(c+4\sum1/x_j=0\). It is irreducible even on the covering \(s\)-torus. Indeed set \(y_j=2/x_j=2s_j/(s_j^2+1)\). The first \(d-1\) variables determine \(y_d=-c/2-\sum_{j<d} y_j\). Solving for \(s_d\) is quadratic with nonsquare discriminant proportional to \(1-y_d^2\). Holding the first \(d-2\) variables generic, \(y_d=1\) has simple roots in \(s_{d-1}\) since the only branch values of \(2s/(1+s^2)\) are \(1,-1\). On the open used here \(y_d\) is a unit, so the monic quadratic gives no vertical component. The equation cuts the facet simply at a general point. It follows that \(\bar R\) is smooth and transverse to the facet there since the toric chart of a ray is smooth.

By finiteness the image \(B\) of \(C\) has dimension \(d-1\) in \(\mathbb P^d\), and by separability its tangent hyperplane at a general point is obtained by differentiating the facet map. The normal covector is
\[
 b=(-w_1/x_1,\ldots,-w_d/x_d,1).
\]
It annihilates the value and all first derivatives by the displayed matrix equation. Its variation shows \(B\) is nonlinear. From it one recovers \(y_j^2=1-b_j^2\). At a general point the signs subject to \(c+2\sum y_j=0\) are unique except for simultaneous negation when \(c=0\). Indeed the \(y_j\) vary densely in this affine hyperplane and each inequivalent sign pattern cuts it properly. Thus \(x,w\) and \(s=(x+w)/2\) are recovered up to exactly the allowed identification. A general point of \(B\) has one critical preimage on this facet.

### Separating the facets

Opposite facets give the same \(B\) by inversion. No other crosspolytope facet gives this \(B\). Here is a small exact certificate for the latter claim. For a frame carrying the standard facet to a chosen facet, write the normal \(b\) in that frame as \(b'\). A necessary closed condition to be in the closure of its tangent hyperplanes is that some square-root choices satisfy
\[
 c b'_n +2\sum_{j=1}^d \sqrt{(b'_n)^2-(b'_j)^2}=0 .
\]
The product over signs is polynomial, including when \(b'_n=0\). Different transporting frames merely permute or negate axes on the crosspolytope.

The [normal separation script](tools/check_cross_facet_normals.py) transports frames by root reflections, retaining one per oriented normal. In the following table take the last component of \(b\) equal to 1. Modulo \(1000003\) these data satisfy \(y_j^2=1-b_j^2\) and \(c+2\sum y_j=0\). All entries are nonzero. Among 24 or 2160 oriented facets the displayed closed condition holds only for the standard facet and its opposite. To check all signs it suffices to work over the quadratic field, separating the real and imaginary signed sums since the prime is 3 modulo 4.

| Type | \(b_1,\ldots,b_d\) | \(y_1,\ldots,y_d\) |
|---|---|---|
| \(F_4\) | 318032,108178,221002 | 351955,557615,590434 |
| \(E_8\) | 600966,201569,940929,870865,93917,795895,57904 | 446199,661361,941880,890060,90767,780747,188998 |

Lift the first \(d-1\) entries of \(y\) arbitrarily to integral units, impose the linear relation for the last, and lift each \(b_j\) by the simple-root test. Then \(x_j=2/y_j,\ w_j=-b_jx_j,\ s_j=(x_j+w_j)/2\) realize the characteristic-zero normal on \(C\). The other sign products remain nonzero. Thus equality of any other \(B\) with this one is impossible, since equality would force the closed condition identically on the dense tangent normals and hence everywhere on this chart of \(C\). Lower-dimensional boundary orbits also cannot cover \(B\). Their images lie in proper linear spans and \(B\) is a nonlinear hypersurface.

## Separating the two opposite germs

There are now exactly two points of \(\bar R\) over a general point of \(B\), one on each opposite facet. Counting these points alone would give only an upper bound of two on the generic degree. The next layer of roots separates their image germs.

The primitive facet valuation is \(2e_n\) in the dual lattice. After taking local roots of the torus units, write
\[
 z^\alpha=t^{-2\alpha_n}\prod_{j\le d}s_j^{\alpha_j}.
\]
This is an étale local parametrization at a general facet point. Indeed it is étale on the facet torus by the lattice descriptions above and has order one on a uniformizer since \(2e_n\) is primitive. Then
\[
 [1:M]=[t^2:P_0(s)+tP_1(s)+O(t^2)],\qquad P_0=(w,S).
\]
The layer of height one consists of the roots \((\epsilon,1)/2\) with all signs in \(F_4\), even minus parity in \(E_8\). Thus
\[
 b\cdot P_1=\tfrac12\sum_\epsilon
 (1-\sum_j\epsilon_j w_j/x_j)\prod_j s_j^{\epsilon_j/2}.
\]
This is generically nonzero. Take \(s_j=1\) with coherent square roots \(1\) for \(j<d\) and solve the facet equation for \(x_d\), giving \(x_d=-4/5\) or \(-1/3\), respectively. Each final sign occurs equally often and the sum is a nonzero multiple of
\[
 (1-w_d/x_d)\sqrt{s_d}+(1+w_d/x_d)/\sqrt{s_d}
 =2(s_d^{-1/2}+s_d^{1/2})/x_d .
\]
The nonvanishing is intrinsic under a different choice of local uniformizer and trivialization. Irreducibility of \(C\) gives the generic assertion.

Project near the point at infinity to the angular coordinates \([M]\). On \(\bar R\) the differential along \(C\) has rank \(d-1\) by separability. A tangent vector with \(dt=1\) exists by transversality. Its angular image is transverse to \(B\) because the derivatives of \(P_0\) pair to zero with \(b\), while \(P_1\) pairs nontrivially. Thus angular projection on \(\bar R\) is a local analytic isomorphism. In particular its image under the full projective map is a graph over the angular chart. In radial coordinate \(\tau=1/M_i\) for some \(P_{0,i}\ne0\), and a local angular equation \(\delta=0\) of \(B\), this graph has
\[
 \tau=\delta^2 \cdot\text{a holomorphic unit}.
\]
Indeed \(\tau=t^2/(P_{0,i}+O(t))\), and \(t,\delta\) define the same reduced hypersurface on the graph. Inversion extends to the toric variety by central symmetry. It preserves \(J\), sends \(M\) to \(-M\), and hence sends this graph to the opposite one by \(\tau\mapsto-\tau\) with angular coordinates unchanged. These two graphs are distinct.

Since the compactified map is finite, sufficiently close to this target every critical preimage comes from the two indicated neighborhoods. On either graph off their intersection there is exactly one preimage in \(\bar R\). Such an analytic open meets the algebraic open of constant generic degree, proving that degree is one.

## Monodromy, degrees and limitations

The finite affine map has irreducible source. Its sole branch hypersurface has a single simple fold over the general point. Meridians about smooth general points and their conjugates generate the complement group since disks filling loops in affine space can be perturbed transverse to the smooth divisor and away from codimension two. Their images are transpositions. A transitive group generated by transpositions is symmetric, by connectivity of the graph of swaps. The invariant quotient contains the ordered group on equally many sheets by marking a regular target, and the full Lie algebra gives the same group as the quotient by the geometrically integral generic conjugacy orbit. Equivalently the ordered Cartan embeds by restriction over regular semisimple targets with inverses in its torus by equivariance and regular centralizers.

If the map degree is \(m\), projection formula gives branch degree \(nm\). Indeed \([\bar R]=n c_1(\mathcal O(\Delta))\), the angular-and-radial projective map pulls back the hyperplane class to \(c_1(\mathcal O(\Delta))\), and \(\bar R\) maps birationally to its image. This yields the two numbers above.

For \(E_6,E_7\), neither global projective finiteness nor this crosspolytope separation argument applies to the adjoint maps. The coroot test handles the ordinary torus critical divisor only. The other issues are treated separately in the [\(E_6\) ridge proof and audit](EXCEPTIONAL_DEGENERATION_AUDIT.md) and the [\(E_7\) geometric argument with its finite input](E7_BRANCH_GEOMETRY_AUDIT.md). The [independent Euclidean replay](EXCEPTIONAL_GAUSS_AUDIT.md) checks the certificates in this note.
