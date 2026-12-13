# Simultaneous monodromy for every irreducible in rank three

## Statement

Fix **one** simple simply connected complex group of rank three. Take any finite list of nontrivial irreducible representations. Identify all the Springer–Cayley targets by the same Cartan coordinates and restore the trace normalization \(d\theta_1=1\) from the [original construction](https://arxiv.org/abs/math/0109066) and [weight formula](https://arxiv.org/abs/1701.01538). The question is which actions occur by continuing **all** inverse problems around the **same** loop.

Delete duplicate weights. In type A3 also identify contragredients whenever their central character has even order. They are related over the common target by inversion followed by a central minus sign. One may take simply connected inverse sheets, effective sheets or an intermediate central lift in each factor. Repeated copies at several levels are projections of the largest cover chosen there.

**Theorem.** Apart from the identifications above, the nonconical branch hypersurfaces in the ordered target are pairwise distinct. This includes all singular highest weights. In the product of the known individual groups the exact simultaneous group is obtained by the following rules.

* **A3.** On each of the ordered, simultaneous Weyl quotient and Lie bases there is at most one common translation bit. Use the order of the central character and \(E_1,E_3\) from the [degree formula](A3_REGULAR_DEGREES.md). On simply connected lifts, mark a factor in either of the following cases. At central order one, mark it if \(E_3-E_1=2\bmod4\). At central order two, mark it if it is self-dual with all three labels odd. In these factors the possible total translations form a group of order two. Impose equality among those bits. In intermediate projections drop the bit if its image is zero.
* **B3.** On the ordered base take the full product. On the unmarked and Lie bases, all spinorial weights (odd last label) have the **same** total flip bit in their inversion pairs. Impose its equality across those factors. If the simply connected lift of the defining vector map is included, require also that this bit equal the parity of the coordinate inversions in that factor's Weyl action. This last requirement disappears on projecting that vector factor to effective sheets.
* **C3.** On each base take the full product.

In particular on the **ordered effective torus level** the actions are independent. In general permutations of deck orbits of the nonvector factors are independent, including their signs. The rules describe subgroups of the individual groups. For example an ordered individual even-flip constraint still applies on that base.

The vector exceptions in this statement are the independent quadratics, namely the defining vectors of B and C and the \(D_3\) vector \(\omega_2\) in A3. The defining \(SL_4\) representation is among the nonvector factors for this convention. By a total translation or flip we mean the product of the shift labels over the deck orbits in the abelianized deck group, as explained in the [joint comparison](JOINT_MONODROMY_AUDIT.md). For the Spin vector lift, coordinate inversions can be read directly in the linear part of its affine action. They are precisely the indices whose coordinate deck generator is sent to a permuted generator times the central involution.

This is a project deduction using the separate rank-three monodromy proofs. Its new issue is separation **between** weights, including when one degeneration points along a root. A comparison using only strictly dominant directions does not settle this. We give all details of the extra estimates below. The general [rational rigidity theorem](JOINT_MONODROMY_RIGIDITY.md) is useful background, but separate permutation-group rigidity would still leave open common discriminant signs.

## Inputs and a pole comparison

For each nonvector weight use its individual theorem. On the ordered target it has one irreducible nonconical branch hypersurface, generically an orbit of ordinary folds. A meridian acts by one matching transposition of deck orbits. The ordered group contains all deck-orbit permutations with all shifts of trivial total. These facts come from the following notes.

* [All regular weights](RANK_THREE_REGULAR_MONODROMY.md), [A3 adjacent](A3_ADJACENT_MONODROMY.md), [A3 two ends](A3_TWO_END_MONODROMY.md), [ordinary type A symmetric powers](A_SYMMETRIC_POWER_MONODROMY.md).
* [Signed adjacent first](BC3_ADJACENT_FIRST.md), [adjacent last](BC3_ADJACENT_LAST.md), [two ends](BC3_TWO_END_MONODROMY.md), [middle](BC3_MIDDLE_NODE.md), [last](BC3_LAST_NODE.md).
* [Signed vector tensors](SIGNED_ALL_SYMMETRIC_POWERS.md), also for the middle A3 ray by \(D_3\). The actual vector exception uses its [separate quadratic answer](VECTOR_AND_SHORT_ROOT_MONODROMY.md).

Use \(F=D\Phi\) for a torus character gradient, suppressing a nonzero trace scalar in local estimates. Fix an invariant real Euclidean frame. We use a degeneration of a fold with normal
\(v=v_0+\epsilon v_1\), for \(v_0\) general in \(\lambda^\perp\), \(\lambda(v_1)=1\). An overall scaling of the normal is allowed. On the chosen arc the following hold for a positive rational number \(H=H(\lambda)\):
\[
     [F]\longrightarrow[\lambda],\qquad
     \operatorname{ord}F=-H,\qquad
     \operatorname{ord}(v\cdot F)=1-H,\qquad
     D(v\cdot F)=0 .                                      \tag{1}
\]
Orders are in \(\epsilon\), allowing Puiseux extensions. The normal hyperplane is identified by the symmetric logarithmic Hessian. These degenerations fill a dense subset of the branch as the normal varies. In particular they compare genuine generic branch germs.

Here is the list of \(H\). Labels are ordinary Dynkin labels. In signed types put \(l=1\) in B and \(2\) in C, and use dominant vector coordinates \(p\ge q\ge r\ge0\).

| weights | \(H\) |
|---|---|
| strictly dominant, any type | sum of coefficients in the simple **root** basis |
| A3, adjacent labels \((a,b,0)\) or dual | \((3a+2b)/4+2(a+2b)/4\) |
| A3, \((a,0,c)\), \(ac>0\) | \(a+c\) |
| A3, \(k\omega_1\) or dual | \(3k/4\) |
| A3, \(k\omega_2\), \(k>1\) | \(k\) |
| B3 or C3, \(p>q>0=r\) | \(2p+q\) |
| B3 or C3, \(p=q>r>0\) | \(2p+(2p+r)/l\) |
| B3 or C3, \(p>q=r>0\) | \(p+(p+2r)/l\) |
| B3 or C3, \(p=q=k,\ r=0\) | \(2k\) |
| B3 or C3, \(p=q=r>0\) | \(3p/l\) |
| B3 or C3, \(p=k>1,\ q=r=0\) | \(k\) |

On each positive ray \(H\) scales linearly, and it is unchanged by duality. For signed regular weights the explicit expression is \(p+(p+q)+(p+q+r)/l\).

For regular, adjacent, two-end, middle signed and last signed weights (1) is the vertex construction in their proofs. These are real directions, but the actual folds need not be real. We give a few clarifications for the endpoints of those results and for the symmetric tensors.

1. For the \(SL_4\) symmetric powers use the simplex edge construction in the [joint audit](JOINT_MONODROMY_AUDIT.md). Even \(H=3/4\) works since the implicit linearization requires just \(H\ne1\).
2. For the A3 adjoint the equal-end jet still joins the necessary two directions, as explicitly checked in the [singular audit](RANK_THREE_SINGULAR_AUDIT.md). For \(C_3,\omega_2\) the map has the very same nonzero weights in the \(D_3=A_3\) frame, so this gives (1) with \(H=2\). For \(B_3,\omega_2\) the leading construction of the [middle proof](BC3_MIDDLE_NODE.md) only needs the first jet for **existence** of its B fold. The terms \(1+(x+y)(t+1)\) still hold. The same simple leading stationary equations, nonzero order-one minor and cubic at \(t=1,c^2=2\) work for \(k=1\). There is no need to repeat the next-order separation test within this weight.
3. For signed symmetric vector tensors of order \(k>1\), including the \(D_3\) interpretation, use \(x=t_1^{-1}\) and \(u=t_2,\ w=t_3\) angular. Then
\[
 x^k\Phi=1+x(U+W+\delta)+x^2(UW+\text{separate terms})+\cdots ,
 \quad U=u+u^{-1},\quad W=w+w^{-1},
\]
where \(\delta=1\) in B and zero otherwise. Separate terms have zero mixed derivative in \(u,w\). This follows from the complete symmetric generating series, including trace removal. Use \(v=(\epsilon/k,b,c)\) in the original torus frame. Put \(x=\epsilon X\). The scaled directional function \(x^k v\cdot F/\epsilon\) starts at \(1+X L\), with
\(L=b(u-u^{-1})+c(w-w^{-1})\). The leading stationarity equations give \(u,w=\pm i\) independently and \(X L=-k/(k-1)\). They are simple for general \(b,c\). After eliminating the nonzero radial pivot of the Hessian divided by \(x^{-k}\), the mixed angular entry begins at order \(x^2\) with coefficient
\[
    (u-u^{-1})(w-w^{-1})
                   \left(1-(k-1)^2/k^2\right)\ne0
\]
at those limits. Indeed the original mixed term uses the \(UW\) coefficient one, and the two radial-angular first-order coefficients use the exponent \(k-1\). The imposed kernel therefore has corank one. The third derivative divided by \(x^{-k}\) has first coefficient proportional to
\(b^3(u-u^{-1})+c^3(w-w^{-1})\ne0\).
This is an ordinary fold and gives (1) with \(H=k\).

Suppose two nonconical branches coincide. Choose \(\lambda\) with
\[
                      H(\lambda)\ge H(\mu).
\]
For ties in B put the **middle ray first**, then the first ray, before other families. Follow a critical inverse for \(\mu\) over the degeneration (1). Generic separability on the fold locus and Hessian symmetry force the same normal. Divisorial escape is conical by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md), so an actual torus fold is available at the generic point. Thus (1) holds also for this competitor with the *same* \(H=H(\lambda)\) and direction \(\lambda\). We will force \(\mu=\lambda\) or its dual.

Let \(h\) be the largest pole order of a weight monomial of \(\mu\) along this arc. Necessarily \(h\ge H\). Equality means that the leading face gradient is nonzero in direction \(\lambda\). Strict inequality forces the leading face gradient to vanish and by positive exposing height the face value vanishes too. The latter situation requires more work.

## Higher valuation than the actual pole is impossible

All proper edge strings are simple. On facets use the complete angular singularity lists in the [A3](A3_REGULAR_MONODROMY.md) and [signed](BC3_REGULAR_SEPARATION.md) proofs, including the [all-label calculation](BC3_REGULAR_DEGREES.md). We summarize the needed classification. The middle split facets have just products of strings. On a three-letter \(A_2\) alternant one gets nodes and harmonic cubic triples. On a signed axis facet one gets nodes, triples and ordinary quadruples. The singular loci on the angular tori are finite. These statements hold for singular labels, since the classification uses positivity of the shifted gaps. On each possible proper face the zero-dimensional and one-dimensional cases were already excluded.

At a node the limiting normalized full Hessian has an invertible angular block and vanishing radial row and column. No one of these finitely many kernel lines can contain general \(v_0\) in its plane. This suffices for all families with only nodes.

Here are details for the higher points, since \(\lambda\) may now lie on any number of root walls. Use a radial coordinate \(s\) and centered logarithmic angular coordinates \(Z=(X,Y)\), allowing rational radial powers. Set \(\tau=\operatorname{ord}s>0\). Write
\[
                     \Phi=s^{-d} f(s,Z)
\]
with \(d>0\) the face height in this frame. Angular and radial log directions are independent and fixed. The local expansions below may multiply by analytic units with nonzero value. Such units only rescale the indicated leading pieces when lower angular jets vanish. Let \(p_0\) be the minimum of the two displacement orders, possibly infinite. Take a real general limiting normal or work at its complex generic point. The angular projection of its plane contains a nonzero real direction. Thus it avoids any finite collection of nonreal projective lines even if its projection is only a line. The following two observations will be used repeatedly.

**Leading Hessian test.** For a harmonic binary cubic or quartic of the shapes here, its Hessian at any nonzero displacement cannot kill this general angular projection. The cubic can be rotated and scaled to \(X^3-3XY^2\). The quartic is \(P=XY(X^2-Y^2)\). Both Hessians have possible kernel lines only on the two complex isotropic directions. The same conclusion needed here holds when a line is removed from the quartic. After real rotation the cubic is \(Y(X^2-Y^2)\), whose Hessian applied to any nonzero real vector is invertible **as a linear map in the displacement**, by its explicit two-by-two determinant. Thus whenever the first full Hessian is supported on just such an angular block, the kernel equation fails.

**Radial derivative test.** Let \(F_j\) be contributions to the gradient from radial terms \(s^{j-d}\) of the potential. They are eigenvectors term by term for \(D_s=s\partial_s\), with eigenvalues \(j-d\). This holds with the angular variables held fixed, even though they vary along the arc. If the contribution to the first nonzero order \(1-H\) of \(v\cdot F\) comes from a single radial exponent, and no other exponent enters through that order, criticality forces that exponent to be zero. Indeed \(D_s(v\cdot F)=0\). In particular a single leading **pole** layer cannot account for this pairing on its own.

### Three-letter triples

For these choose \(s\) in primitive root-facet units. At an end of A3 compare a single separated letter with the others, and on a signed diagonal facet take the common inverse scaling to the power \(l\). Thus the regular radial gaps are integers. The height \(d\) is strictly less than \(H(\mu)\) whenever a triple exists. In A3 it is the appropriate end fundamental height. In the signed case it is \((p+q+r)/l\). These inequalities follow directly from the table. A scalar vector tensor has smooth proper faces and a signed middle triangle is a complete row, also smooth.

At a triple the first piece of \(f\) is a harmonic cubic up to unit. Either it divides all terms locally or the first perturbation at some integral gap \(j\ge1\) has a nonzero angular linear term \(\ell\). Every angular constant vanishes. In the latter case \(\ell\) points along a root or is not projectively real. Moreover **when its direction is projectively real, all angular linear terms are proportional to it**. To see the last fact directly, the leading three phases become identical on both leading exponent gaps. In the four-letter expansion every further alternant at this point uses columns proportional to one of just two phase vectors, the constant one and the new one. The same holds for the signed three-letter expansion using positive and negative frequency. Linearizing the determinant contracts the angular displacement against those two columns. More explicitly the two proportional columns, divided by their common phase vector row by row, leave \((1,Z_i)\) to first order. In the signed case the third column is then the original phase ratio or its inverse. When the first direction is projectively real, the ratio vector has only two distinct entries by the circle test. Its inverse yields the same linear form up to scalar. Equivalently, the two equal phases give a persistent translated coincidence line in every term.

Set \(u=j\tau\). If \(p_0<u\), the order-\(p_0\) Hessian after removing the radial pole is the cubic angular block alone. The leading Hessian test excludes it. This argument always works in the divisible case at finite displacement order, and zero displacement would there give zero target. If \(p_0\ge u\) in the linear case, the leading target is the direction of \(\ell\) at scaled order \(u\), hence real projectively, possibly the root \(\lambda\). Now
\[
                         H=(d-j)\tau .
\]
If \(u>1\), through scaled order \(u+1\) the only contributions come from angular linear terms of \(f\). Indeed the cubic contributes gradient order at least \(2p_0>u+1\), and the perturbations of higher angular degree give order at least \(u+p_0\). Radial derivatives of those linear terms evaluated at the displacement also start too late. All these angular linear gradients are parallel to \(\lambda\), so pairing with \(v\) delays each by one more order. Thus through \(u+1\) only the very first radial layer contributes to the pairing. The radial test contradicts its nonzero exponent. Consequently \(u\le1\), giving \(H\le(d-j)/j<H(\mu)\), also impossible.

### Signed axis triples

The only weights \(\mu\) for which an axis triple or quadruple is possible are regular and last-adjacent ones. For two-end labels the shared sine zeroes leave at least two denominator lines in the matching-sign case by the [two-end analysis](BC3_TWO_END_MONODROMY.md). For first-adjacent labels the smallest frequency gives only pinned common zeroes. For the single rays use the smooth or nodal lists in the individual proofs. Set \(s\) to the reciprocal escaping vector coordinate. Here
\[
                d=p,\qquad H(\mu)\ge 2d .
\]
Use the first shifted frequency gap \(j=a+1\ge1\), with \(a=0\) for last-adjacent weights. The common signed expansion before angular division has leading minor \(P=XY(X^2-Y^2)\) times a unit. Its two other minors start either both divisible by \(P\), both with linear terms proportional to one fixed form, or both with quadratic terms proportional to \(XY\) and divisible by \(XY\). The first new term occurs at gap \(j\). This is precisely the sine minor expansion in the [angular calculation](BC3_REGULAR_DEGREES.md). Corrections from denominator units multiplying the leading minor preserve its angular order. In a triple one denominator line divides from all minors.

The leading Hessian test again excludes the fully divisible case and \(p_0<u=j\tau\) otherwise. Suppose \(p_0\ge u\). For a linear perturbation before division we have a nonzero angular constant after division. The radial exponent \(j-d\) is nonzero and negative, since \(d-j=q-1>0\) in these two weight families. Thus the scaled gradient starts precisely at order \(u\). If \(\tau>1\) the first radial layer alone accounts for the pairing through order \(u+1\). All further layers are delayed by at least \(\tau\), and the leading cubic contributes only from \(2p_0\). This violates the radial test. Otherwise \(H=(d-j)\tau<H(\mu)\).

For a quadratic perturbation before division the divided terms have proportional linear parts and no constant. With \(p_0\ge u\) apply exactly the linear-gradient radial argument for three-letter triples. This excludes even a target parallel to the surviving root direction.

### Signed axis quadruples

There is no denominator line now. The fully divisible case is excluded by the quartic Hessian test at finite displacement, and zero displacement gives zero target. In the linear perturbation case the same Hessian test excludes \(2p_0<u\). Thus \(2p_0\ge u\), the leading scaled target has order \(u\) and \(H=(d-j)\tau\). The angular linear terms are again proportional at every gap by the signed expansion. If \(p_0>1\), angular gradients of the leading quartic have order at least \(3p_0\ge u+p_0>u+1\). All higher-degree perturbation terms and radial derivatives on the linear terms again start strictly after \(u+1\). The radial derivative test gives a contradiction as before. Hence \(p_0\le1,\ u\le2\), so \(H\le2(d-j)/j<H(\mu)\).

It remains to consider a quadratic perturbation, with \(XY\) dividing the full expression. Identically zero displacement gives zero target. If \(2p_0<u\) use the quartic Hessian. If \(2p_0>u\) the angular quadratic Hessian is invertible and leads alone. We must thus have \(2p_0=u\). Scale \(X,Y\) by \(s^{j/2}\), writing \(\xi,\eta\) for the scaled variables. The leading polynomial up to scalar is
\[
                P_c=\xi\eta(\xi^2-\eta^2+c),\qquad c\ne0 .
\]
Every stationary point of this polynomial is Morse, by the axis and off-axis calculation in the [angular proof](BC3_REGULAR_DEGREES.md). Such a limit would give an invertible leading angular Hessian. Otherwise its gradient is nonzero, gives the leading target and is purely angular. Thus \(H=(d-3j/2)\tau>0\).

Write the angular projection of \(v_0\) as \((a_0,b_0)\). It annihilates both that gradient and the Hessian. As the target direction is real and angular, this projection is projectively real. The directional derivative \(D_{(a_0,b_0)}P_c\), here in ordinary additive variables, is the sum of a cubic and a linear form. It vanishes together with its gradient. By Euler both parts vanish separately. The linear form forces
\((\xi,\eta)\) proportional to \((a_0,-b_0)\). Substitution there into the cubic gives \(-2a_0b_0(a_0^2+b_0^2)\) up to scale. So one entry is zero.

By symmetry take \(b_0=0\). At the limit \(\eta=0,\ \xi\ne0,\ 3\xi^2+c=0\). The target direction is the \(Y\) covector, so \(v_Y\) has order one. Use the exact divisibility by the axis to write
\[
 \Phi=s^{2j-d}\eta U(s,\xi,\eta),\qquad
 U(0,\xi,\eta)=\xi(\xi^2-\eta^2+c)
\]
up to a nonzero scalar. The function is analytic after the power chart. At the limit \(U\ne0,\ U_\xi=0,\ U_{\xi\xi}\ne0\). The directional function has the form
\[
 v\cdot F=s^{3j/2-d}\left(\eta V+v_Y W\right),
 \qquad V\to a_0 U_\xi,\quad W\to U+\eta U_\eta
\]
as identities of the limiting functions. Indeed the original radial derivative in these scaled coordinates includes the Euler correction in \(\xi,\eta\), but preserves the factor \(\eta\) and is multiplied here by \(s^{j/2}\). Criticality in \(\xi\) gives \(\eta=o(v_Y)\) since \(V_\xi\) tends to a nonzero value and \(W_\xi\) tends to zero. Now take the radial log derivative **at fixed scaled coordinates**, holding \(v\) fixed. It also vanishes by criticality. After removing the displayed power and \(v_Y\), its limit must be
\[
                             (3j/2-d)U .
\]
Indeed radial log derivatives of the analytic coefficients vanish in the limit. This is nonzero, a contradiction. This last step is needed for a possible root-direction target. Merely asserting an invertible quartic Hessian at all scaled critical displacements would be insufficient.

We have proved \(h=H\).

## Equal height forces a vertex

The leading face gradient is now nonzero. The normalized directional function \(g=(v\cdot F)/t^\mu\), using the exposed vertex of the competitor in its current frame, has order one. In any log direction \(D\) the exact stationarity equations read
\[
                            Dg=-\mu(D)g.                     \tag{2}
\]

**Edges are impossible.** The limiting direction is rational. At a simple edge string zero the normalized Hessian has a nonzero mixed radial and string derivative and zero radial square, hence rank at least two. Otherwise the gradient direction, normalized by positive exposing height, determines the string moment \(P=D_x\log(1+\cdots+x^d)\) for edge length \(d\). This is rational since it specifies the affine position on the edge line. As proved in the [two-end note](BC3_TWO_END_MONODROMY.md), \(P\) has no rational stationary value on \(\mathbb C^\times\). The Riccati identity forces rational \(x\), whereas the stationary numerator after monomial removal is monic integral with constant one and neither unit sign is a root. Thus again the radial and angular minor is nonzero. There are finitely many possible moments and points, up to the inessential radial monomial. None of the resulting kernel lines can contain general \(v_0\).

**Facets.** Except as specified just below, every facet height \(d\) for the primitive normal dual to the root lattice is strictly below \(H(\mu)\). This can be checked by taking the three fundamental coweights. Only nodes whose complementary Levi orbit has dimension two give facets. More explicitly, the signed candidate heights are \(p,p+q,(p+q+r)/l\). The middle height is present only if both end labels are positive. The axis height is absent on the first ray, and the diagonal height is absent on the last ray. In A3 the three candidates at labels \((a,b,c)\) are
\((3a+2b+c)/4,\ (a+2b+c)/2,\ (a+2b+3c)/4\).
Again the middle facet needs both ends, the first is absent if \(b=c=0\) and the third if \(a=b=0\). In particular, in the \(D_3\) interpretation of the middle A3 ray the triangular facet heights are \(k/2\). The exceptions to strict inequality are just the diagonal facets for the middle and first rays in B.

When \(H>d\), the first positive transverse order of a root-lattice monomial is at least \(H/d>1\). Applying (2) in the exposing direction is impossible, since the left side only sees off-face terms and the right side has order one.

Thus a competing facet requires \(H=d=H(\mu)\) on one of the two exceptional B rays. By the tie order, for two different weights the only comparison still needed has \(\lambda\) on the middle ray and \(\mu\) on the first ray. Indeed distinct weights on a single ray have distinct \(H\), and the middle is taken first. In this remaining case the face is a three-variable complete homogeneous polynomial \(h_k\) in the three signed coordinates. Its projective log gradient is a finite morphism of the projective plane by the [complete symmetric proof](A_SYMMETRIC_POWER_MONODROMY.md), including on the coordinate strata. Thus only finitely many projective limits give the specified signed-pair direction.

At any such limit the full Hessian has rank at least two. If \(h_k=0\), homogeneity maps the radial vector to a nonzero multiple of the leading gradient, while the radial square vanishes. Otherwise rank one would imply vanishing of the whole logarithmic Hessian of \(\log h_k\), since it kills the radial direction and the log-gradient square is nonzero there. At the missing index \(i\) of the signed-pair direction the ordinary derivative \(\partial_i h_k=0\), so also \(\partial_i\partial_j h_k=0\) for every \(j\ne i\). But
\[
            (x_i-x_j)\partial_i\partial_j h_k
                       =\partial_i h_k-\partial_j h_k
\]
by the generating series. This contradicts the nonzero remaining entries. Again the finite list of kernel lines is impossible.

This proves that the competing direction must be an actual vertex direction. In particular \(\lambda\) is parallel to a Weyl translate of \(\mu\).

## Comparing scales at a vertex

We claim \(h\le H(\mu)\). Combined with \(h=H(\lambda)\ge H(\mu)\) this gives height equality and hence equality of the weight or of its dual. In these tests all relevant first-step directional coefficients are taken against general \(v_0\) perpendicular to the competing vertex, as now justified by parallelism.

* For a simple vertex with independent first steps forming a root basis, normalize in those steps \(x_i\) as in the [vertex comparison](JOINT_MONODROMY_AUDIT.md). All coefficients of the vertex in that basis are strictly positive. Equation (2) forces \(\operatorname{ord}x_i\le1\), since \(g\) has order one and is polynomial in the step variables. Thus the height is at most the sum of those coefficients. This includes regular weights, A3 adjacent and ordinary symmetric powers, signed last-adjacent weights and C first-adjacent weights. It also works for the B last ray directly in the vector coordinates, with fractional vertex exponent allowed.
* For the A3 and signed two-end cases use the four outer steps in the respective proofs. All have strictly positive orders at a vertex. The first step terms of \(g\) have nonzero limiting coefficients. A minimum order below one would force cancellation of their derivative vectors at that order. In A3 every proper subset is independent. If all tie, height is that order times \(H(\mu)\), impossible. In the signed case the four extremes again form a circuit. In C one must include the extra midpoint. If it attains the minimum so do the two steps on its sides. Exactly one of the other two extremes cannot join them by the \(U\)-derivative in the [signed chart](BC3_TWO_END_MONODROMY.md). With neither, cancellation forces \(4(A^2-4k^2)=A^2\) in the notation of its normal test, impossible for general \(k\). Thus every order is at least one.
  
  Now all grade-one contributors at order one are required by (2) to span the vertex vector. If some step has order greater than one, those attaining one lie in a proper face of the deficit cone. Indeed subtract the common grading, which is one on every step, from the actual valuation. This gives a nonzero linear functional nonnegative on the steps and zero on those contributing. The vertex vector is a strictly positive combination of all four extremes, so cannot lie in that face span. Hence all orders equal one, giving \(h=H(\mu)\).
* On the B first-adjacent ray family the [same comparison](BC3_ADJACENT_FIRST.md) uses one independent step and the two ends plus midpoint on the opposite side. At minimum below one the independent step cannot participate. A single extreme cannot cancel, and cancellation in the full three-term string would require a double root of \(-A+(k-A)s+(-A-k)/s\), impossible in that proof's general direction. Thus all orders are at least one. Subtracting the common grading as above proves equality.
* For the C last ray use the [quadratic vertex](BC3_LAST_NODE.md) in the three reciprocal vector coordinates. A minimum order below \(1/2\) would force zero log derivatives of the first directional quadratic restricted to the coordinates attaining the minimum. This contradicts the nonsingular principal-minor test there. Since every nonconstant term has total degree at least two, (2) now forces every order to be exactly \(1/2\). The vertex exponent is nonzero in each coordinate.
* For the signed middle ray in the chart with \(x=t_1^{-1},y=t_2^{-1},z=t_3\) use the vertex \(k(e_1+e_2)\). When \(z\) is finite nonzero, the normalized potential is polynomial in \(x,y\) with angular Laurent coefficients. Thus (2) bounds both orders by one, giving the claim. If \(z\) escapes, orient it to infinity. The other chart in the [middle proof](BC3_MIDDLE_NODE.md) uses \(X=t_3/t_2,\ Y=t_3/t_1,\ w=1/t_3\), all of positive order at this vertex. The first terms \(1+X+Y\) of the normalized character at the corner show by (2) that \(X,Y\) have order exactly one. Indeed each log derivative of \(g\) has nonzero corresponding linear coefficient and all its terms contain that variable. But every nonconstant term contains \(X\) or \(Y\), including at \(k=1\) by the weight inequalities. Thus \(D_w g\) starts strictly after order one, contradicting (2) since the vertex monomial has \(w\)-exponent \(-2k\).
* For signed symmetric vector tensors, including in \(D_3\), take the vertex \(k e_1\). Then \(x=t_1^{-1}\) tends to zero and \(x t_j^{\pm1}\) have strictly positive order for \(j=2,3\). Neither remaining coordinate can escape. Otherwise the corresponding derivative \(D_{t_j} g\) starts with a unique nonzero term from \(x t_j^{\pm1}\) in its growing orientation. Indeed every contributing monomial involving that position with that sign contains the same step, and any additional weight deficit has positive order, by the crosspolytope bound \(\sum|\beta_i|\le k\). The opposite single step has higher order. This contradicts (2), whose right side vanishes for this derivative. With both angular coordinates bounded units, (2) gives \(\operatorname{ord}x\le1\) as required.

A distinct dual can only arise in A3. Invert the competing solution. It now gives the same weight with **negative** target, preserving the kernel and returning to the original vertex. In the simple vertex chart the normal equations have one small solution in root coordinates by invertible linearization. For unequal two-end labels, use the [separated scale](A3_TWO_END_MONODROMY.md) tending to infinity or zero in its auxiliary parameter. The other solution has bounded nonzero scale and cannot match even up to sign. The selected solution again lifts uniquely at fixed root phase. Thus in every case the negated scale must come from a monomial lift. This requires even central order. Exactly those pairs had already been identified.

This proves separation of all the nonvector branches. The argument compares pole orders and singular limits at fixed weights. It does not assert finite maps or smooth toric faces.

## Assembling the joint group and changing the marking

Every nonvector factor has at least three deck orbits. Every oriented facet gives at least one effective inverse on a common general ray at infinity, since normalizing the face gradient by its normal component gives a map with invertible angular derivative at positive real multiplicative coordinates. This derivative is the positive definite covariance matrix of the angular weights, up to a scalar. Solve first projectively, then lift to large magnitude by the positive radial height. The orientations give distinct valuation rays. A three-polytope has at least four facets. A paired case is centrally symmetric and has at least six, since its unoriented normals span dimension three. Effective pairing divides the count by only two.

On the ordered target the [private meridian argument](JOINT_MONODROMY_AUDIT.md) now gives the product of the full kernels of total shift. Explicitly a meridian of each branch acts just in that coordinate, by a matching transposition. Its conjugates can carry any matching label by an opposite shift against a third index. Products give all opposite shifts and then all single-index commutators. This supplies the whole zero-total group individually, signs included. The A3 translation result follows from the [end-wall support calculation](A3_REGULAR_DEGREES.md). Every active bit takes its nonzero value on precisely the same orbit of unoriented end walls. For the D3 vector-tensor middle ray the total vanishes independently by finiteness and its separate proof. In B and C the individual ordered totals all vanish.

For the actual independent vector quadratics the ordered hypersurfaces are pairs of parallel translated coordinate planes, including in Spin by étaleness of the isogeny. None coincides with a nonvector branch, which has varying normals by (1). The normal closure of their meridians supplies the entire ordered vector action in that factor alone, by simple connectivity before deleting branch values. Thus this exception is independent as well.

Forgetting the marking gives the following comparisons.

* In A3 each return at a general reflection wall has zero translation total on the nonvector factors. There is no escape there since possible escape normals are fundamental coweight directions, never coroot directions. The interior tests in the [A3 return proof](A3_REGULAR_MONODROMY.md) apply unchanged. A translation on return must belong to the coroot torus and is then trivial by surjectivity of root-lattice evaluation. A return involving inversion would force a fixed locus of dimension at most one over a general wall point. In particular the common A bit is independent of the \(D_3\) vector action.
* In C the individual totals remain zero.
* In B the only extra nonvector coordinates are the flip totals for spinorial weights. Each is a Weyl character, the short reflection giving one and the long reflection zero, by the [signed return argument](SIGNED_TRANSFER_AND_ESCAPE.md). Equivalently a short wall gives the spin sign, while at a long wall interior inversion returns are excluded by dimension, and escaping angular representatives in one orientation, if present, occur in equal pairs under the nontrivial effective central translation. Indeed the coroot evaluates surjectively on the root lattice there, so the effective angular lattice still has index two over the root angular lattice. The translation multiplies the character by minus one, preserving angular multiplicities for general tangential outputs by target negation. Thus the extra bit is exactly the parity of coordinate inversions. On the full Spin vector lift this is visible via the Weyl shear in the [vector formula](VECTOR_AND_SHORT_ROOT_MONODROMY.md). On the effective vector action it is invisible, since the linear part retains only the permutation of the axes.

Every Weyl return occurs by connectedness of the common marking cover. Together with the already independent ordered actions this gives exactly the stated groups. The regular semisimple Lie base has geometrically integral generic conjugating orbit, so base extension preserves this entire simultaneous comparison.

The theorem uses rank three in classifying angular singularities and comparing the vertex equations. The radial derivative test itself has no rank restriction. A higher-rank application needs a bound on the competing angular displacements and control of all layers that could contribute to the directional pairing.
