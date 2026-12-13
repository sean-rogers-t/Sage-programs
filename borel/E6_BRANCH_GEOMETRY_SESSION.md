# A second derivation of the fixed-plane argument in E6

This is an internal mathematical audit of the [individual sign theorem](E6_SIGNED_SESSION.md), [D5 edge calculation](E6_AXIS_SESSION.md), [parallel case](E6_PARALLEL_EDGE.md) and [joint separation theorem](E6_JOINT_BRANCH.md). I recover the last four labels from a local Taylor series. I also give a complex multiplicity lemma for the edge, and check which parts of the proof still use reality. All statements below are deductions. The general geometric inputs are identified separately. The calculations are in characteristic zero.

## Scope and geometry

Take a strictly dominant weight of complex simply connected E6. Use its irreducible character \(\Phi\), and work on the torus modulo the kernel of the representation. By the [weight formula](https://arxiv.org/abs/1701.01538) its Springer map, in a common invariant metric, is \(F=D\Phi/c\), with \(D\) the log gradient and \(c>0\) the trace scalar. For branch comparison one can use any positive \(c\). All exponents below refer to the **actual** weight. Only shifted labels in the Weyl numerator use the \(\rho\)-shift.

Here is what the localization at the selected fold must establish.

1. The ambient critical section of the selected weight is real and an ordinary fold. Hence each small nonzero point of the section has a smooth local hypersurface image \(B_0\) and a distinguished single critical lift over that germ.
2. The degree over the algebraic branch can be read modulo two from the fixed points over this particular germ, with multiplicities. In particular a fixed limit point alone need not contribute one. Conversely if another map has odd critical degree over the same algebraic branch, a critical lift for that map must specialize over the **same germ** to a fixed point. At a limiting ordinary fold this implies equality of the two smooth germs, including transverse directions.
3. We must exclude all other real plane candidates satisfying both value and normal conditions, including ones escaping as the selected point varies to infinity.

I use the project's [ADE determinant](ADE_REGULAR_DETERMINANT.md), [alternating lower bound](REGULAR_ALTERNATING_THEOREM.md), [simultaneous lifting](REGULAR_LIFT_AND_SIGN.md) and [conical escape](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) results as inputs, with the present audit focused on fixed-plane specialization and branch geometry. In particular over a general point of the nonconical branch the relevant critical degree counts ordinary folds, and the meridian has this degree as its number of exchanges on effective points. The original [trace projection](https://arxiv.org/abs/math/0109066) and classical Weyl formulas supply the representation-theoretic setup.

The elementary group of even D4 sign changes has difference lattice exactly the D4 roots on either effective lattice. The projected end roots supply the half-spin differences, and saturation follows since any enlargement index divides both four and three. Thus its fixed group is connected and precisely the plane torus. The degree over the two root coordinates is one or three, so the real lift is unique. The full D4 acts trivially on this torus. The leading character layer is a nonzero end monomial times the D4 character with the retained positive labels. The transverse second moment of this layer is positive definite. Its mixed second derivatives vanish by symmetry. Consequently the plane vertex construction in the main proof, using first corrections \(8x,8y\), is indeed a full fold. In the notation there the third derivative divided by the leading layer has nonzero first coefficient \(-\sum a_i(b_i')^2/(A-1)\). Its conormal \(v\) satisfies \(v\cdot F\ne0\). A conical hypersurface would contain its radial tangent at general smooth points.

For an independent way of following the critical degree, choose simultaneous real sign parameters on \(B_0\), by projection along the normal. Expand the generic critical algebra on the iterated Laurent field in these parameters as in [Weyl parity](WEYL_PARITY_THEOREM.md). This field sees the algebraic generic degree, since a nonempty sheet of dimension five is Zariski dense in its irreducible hypersurface. Include real conjugation among the commuting involutions. A field factor contributing odd dimension after orbit summation must be stable. Each successive valuation then has unique extension, and the final residue is complex. At the first nonzero order vector \(w\) of source characters, invariance forces \(w\) into the fixed plane. The vanishing constant term of the logarithmic derivative of the character along a Puiseux parameter gives \(w\cdot F=0\) in that residue, hence also at final specialization. The selected point avoids every rational plane line at very general parameter, since the projective direction varies to first order. This excludes such an order vector. All coordinates can therefore be reduced, ending at a real fixed point.

The conormal kills the log derivative there by closure and generic separability along the branch. At a fold, transverse output coordinates together with vanishing Jacobian have an invertible local Jacobian. They uniquely determine the inverse over the germ, by successive lifting along the valuation flag. Indeed one can use the unique formal graph given by the implicit function theorem and compare algebraic solutions with it in the iterated field, first at final reduction and then successively lifting, with invertible Jacobian at every step. If this point contributes, its graph of the remaining target coordinate agrees as a power series with \(B_0\), hence analytically. The distinguished section itself gives such a degree-one factor. Thus equality of **ambient** germs in the second assertion really follows if the only possible fixed point of the second map is also an ordinary fold.

The comparison can use real Puiseux arcs for all sufficiently small parameters. Indeed the value and kernel equations and the implicit vertex arc in multiplicative coordinates are semialgebraic. An accumulation of other real solutions yields an arc after a finite parameter change. The local logarithms used below preserve convergent Puiseux expansions around nonzero limits.

## Angular zeros and the role of reality

The D5 vector-axis specialization of the shifted Weyl numerator is, after removal of harmless factors,
\[
       N(z)=\sum_{i=1}^5 c_i \cosh(t_i z),
       \qquad
       c_i=\frac1{\prod_{j\ne i}(s_i-s_j)},\qquad s_i=t_i^2,
\]
where \(e^z=y\) and \(t_i\) are shifted D5 vector coordinates, possibly signed. They have distinct squares, including the possibility one is zero. One can obtain this directly by splitting the even sign sum into all signs and the sign product. At the four identity variables the leading degrees are \(0,2,4,6\) in the first sum, whereas the second begins four orders higher. Vandermonde expansion along the moving variable gives the formula. The denominator has no zero away from \(y=1\), and positive real \(y\) is excluded by weights.

**Complex bound.** At a nonidentity argument every zero has multiplicity at most four, except for roots of unity where the order divides every shifted D5 label. At each of the latter the multiplicity is exactly eight.

Indeed suppose the first five Taylor coefficients vanish. Interpolate polynomials \(A,B\) of degree at most four on the five nodes by
\[
          A(s_i)=\cosh(t_i z),\qquad
          B(s_i)=t_i\sinh(t_i z).
\]
The three even moment equations give \(\deg A\le1\), since the functional with weights \(c_i\) reads off the fourth coefficient. The two odd equations give \(\deg B\le2\). Thus \(B^2-s(A^2-1)\) has degree at most four and vanishes at all five nodes. It vanishes identically. The even degree of a nonzero square is incompatible with the odd degree of \(s(A^2-1)\) if \(A^2\ne1\). Hence \(B=0\), \(A=1\) or \(-1\). Equivalently \(e^{t_i z}\) is the same sign for all five indices. This holds exactly when all \(y^{t_i\pm t_j}=1\) for pairs, since all D5 roots generate the simple-root lattice. Translation to zero and \(\sum c_i s_i^4=1\) give order eight. This proof works also at a zero vector coordinate.

**Real bound needed here.** The fourth-order alternative can be excluded on negative real arguments. At \(-1\), integral \(t_i\) give an even function of the displacement with values \(\pm1\) in the cosine entries at zero. The two vanishing even moments force those signs to interpolate by a quadratic. Its square minus one vanishes identically by degree. Half-integral \(t_i\) give an odd function, so order at least four already implies order at least five, treated above.

At \(-e^s,\ s\ne0\), take \(s>0\) by inversion and order by increasing absolute coordinate. Fourfold vanishing forces all five signs multiplying the hyperbolic cosines (integral case) or sines (half-integral case) to coincide. In fact after clearing a monomial the ten or fewer terms have at most eight sign changes in the cosine case, nine in the sine case. The two fourfold reciprocal roots saturate this bound, including the extra positive root at displacement zero for sines. Any change among those five signs loses two variations since the \(c_i\) alternate. Cosines with equal signs would give the positive-torus numerator, impossible. Sines with equal signs would give a quadratic interpolant for \(\sinh(s\sqrt x)\), by the zeroth and second moments. But its third derivative is strictly positive on \(x>0\), since \((z^2+3)\cosh z-3z\sinh z>0\) there. This contradicts Rolle's theorem. Thus real multiplicities through three and the eightfold pin exhaust what we need. The stronger bound two in the companion note is unnecessary for the argument here.

## A local test for parallel approach

Write \(P=x^{-L}p(x,u)\) at a competing edge, with \(x\) radial tending to zero, \(u\) the log angular displacement, \(L\) the positive end exponent and \(p\) analytic. Take orders in \(x\). At an edge of higher height the limiting angular point is a multiple zero of order \(m\). Removing the monomial and the denominator units gives \(p=u^m V+O(x^2)\), \(V\) a unit, by the shifted Weyl gap. Use the notation \(A\) for the selected weight's sum of end exponents, \(A'\le A\) for the competitor's, \(r=\operatorname{ord}\epsilon\) and \(d=Ar\). Then \(0<r<L/A<2/3\) and \(d>r\). In parallel approach the angular gradient has order \(-d\), radial order \(-d+r\), and the log Hessian kills \((1,\kappa)\) in \((\log x,u)\) with \(\operatorname{ord}\kappa=r\). These statements are invariant under the radial sign conventions in the other proofs.

Here is a local exclusion allowing multiplicity four too under a slightly stronger slope bound. Suppose
\[
       m r<2,\qquad (m-2)r<1 .
\]
If \(\operatorname{ord}u\le r\), the pure leading term gives a Hessian determinant with coefficient \(-mL^2 V(0,0)^2\) at \(x^{-2L}u^{2m-2}\), nonzero. Otherwise \(\operatorname{ord}u>r\). Differentiate \(P,P_u\) along the arc by \(x\,d/dx\). The first derivative is led by the radial gradient and has negative order \(-d+r\). The second has order \(-d\) and equals \((x u'-\kappa)P_{uu}\). Therefore
\[
       \operatorname{ord}p=L-d+r,\quad
       \operatorname{ord}p_u=L-d,\quad
       \operatorname{ord}p_{uu}=L-d-r .
\]
At \(m=2\) the last order is zero but \(\operatorname{ord}p_u>r\), impossible.

For \(m\ge3\) choose the closest small root \(u_0\) of \(p_{uu}\) for small positive \(x\), working on a Puiseux branch. All such roots are \(o(x^r)\) by \(p_{uu}=u^{m-2}\) times a unit plus \(O(x^2)\). On the segment to this root the size of \(p_{uu}\) is at most a fixed multiple of its initial size, by Weierstrass preparation and the triangle inequality on each linear factor. Hence \(p_u,p\) at the root keep their leading terms, by integration and the orders above. They belong there to a Puiseux field with ramification \(e\le m-2\). Their order difference \(r>0\) must be at least \(1/e\), impossible. Ties can be settled by taking a subsequence, since there are finitely many Puiseux roots. This covers all real small orders even for joint comparison. It also excludes a complex fourfold parallel competitor in the individual comparison, where \(r<1/2\).

### The exceptional eightfold order

On the real plane all five retained shifted labels must now be even. With omitted shifted label \(h\) even, the global doubled Weyl string factors supply exactly \(u^8\) times a unit. The pure determinant again excludes competition, and the identically vanishing angle has zero gradient. For odd \(h\ge3\), the actual two leading terms suffice in the form
\[
        p=u^8 U+x^h u W+O(x^{h+1}),\qquad U,W\ \text{units}.
\]
Indeed the second coset increases one spin label by \(h\). Signed shifted coordinates there may be taken all congruent modulo two, half-integral, all positive except possibly the smallest in absolute value. The derivative at the pin is proportional to the fourth divided difference of \(\sqrt s\), with at most the smallest value negated. It is strictly negative by the fourth derivative, and negating that value subtracts a positive term. This checks the deformation independently of any stronger gap estimate.

Put \(q=\operatorname{ord}u\). Comparing the mixed and angular Hessian entries first avoids assuming too much about the radial remainder.

* For \(7q<h\), they have orders \(7q-L,6q-L\). Hence \(q=r<1\), so \(8q<h+1\) and the pure determinant excludes this case.
* For \(7q>h\), the mixed entry has order \(h-L\) since \(L>4h/3\) by the inverse Cartan row and positivity. The angular entry would need order \(h-L-r\), forcing \(6q=h-r\), whence \(q>r\). But the radial entry then has strictly larger order than the required \(h-L+r\). This includes the limiting possibility of zero angular displacement.
* For \(7q=h\), the angular entry has order \(6q-L\), forcing \(r\ge q\). Thus \(h=3\), since \(7r<14/3\). Write \(u\sim Y x^q\) and \(D=W(0,0)/U(0,0)\). If \(r>q\), the first possible mixed and radial coefficients must both vanish. This would require
  \[
       8L Y^7+(L-h)D=0,\qquad L^2Y^7+(L-h)^2D=0 ,
  \]
  impossible since \(L>4h/3\). Thus \(r=q=3/7\). The two leading gradient coefficients cannot both vanish either, since they would require \(8Y^7+D=LY^7+(L-h)D=0\). Their known orders force \(d=L-3\). But \(A\) is even integral since the selected projected vertex is parallel to an A2 root, and \(3L\) is even integral by the retained parity. Now \(3L=9+9A/7\) is odd, a contradiction.

The repaired \(7q<h\) step in the [parallel note](E6_PARALLEL_EDGE.md) does exactly the necessary order comparison before using the pure determinant. It is valid with only the \(O(x^{h+1})\) remainder.

## Other possibilities and conclusion of the check

At equal height in the two-coordinate chamber, the normal logarithmic derivative of the character divided by its leading monomial has order one. Stationarity forces both chamber orders at most one. Hence \(A=A'\), both orders one, and the matching vertex must give the same ordered pair \(a,b\) up to simultaneous opposition and swap. Opposition changes the leading gradient sign, since the leading small letters just swap, and the odd-degree real lift preserves the sign of the leading monomial. This uses positivity of the scaling. In the matching chamber the implicit two-equation computation determines the small letters uniquely. For the individual comparison this completes that case. For different inputs it identifies two full ordinary folds as required above.

At a higher competing edge with nonparallel leading target, differentiate the gradient along the radial arc. Together with the conormal this tests the Hessian on a uniformly independent pair. The scaled character \(p\) has order \(L-d\) by differentiating the character itself. Its first two angular derivatives are \(O(p)\). This rules out order two immediately. At order three centering at the analytic root of \(p_{uu}\) gives a displacement \(O(p)\) and no quadratic term. Thus \(p\) has integral order, and both \(p_u/p\) and \(xp_x/p\) are constant modulo \(O(x)\). For the latter, differentiating in the centered coordinate changes it by only \(O(x)\), since the center is analytic and \(p_u/p\) bounded. The radial gradient denominator after division by \(p\) tends up to sign to \(d\ne0\). The angular-to-radial ratio would be constant modulo \(O(x)\), contradicting exact order \(r<1\) of departure. At order eight a pure factor fails the first derivative bound. In the deformed case \(7q<h,7q>h\) fail that same bound and equality fails the second. These checks justify every real exclusion in both comparisons.

There is therefore an odd meridian on effective points. The project group-theoretic inputs give the claimed symmetric action and the exact central lift rule. Only meridians away from escape were used to supply the sign. Total shifts at escape still require the norm rule. In particular this argument does not claim any universal vanishing of the totals. It does not exclude nonfixed or nonreal critical competitors over the same general branch.

## Independent recovery of the full weight by derivatives at a point

Here is an alternative to the polytope recovery in the [joint proof](E6_JOINT_BRANCH.md). Keep its notation \(H\) for the retained D4 character and \(U,V\) for the two universal triality orbit sums as functions of the transverse log coordinate \(z\). Set \(L=\log H,\ K=a\log U+b\log V\) in this section only.

The full ambient germ determines the analytic function
\[
     J(Y)=L(z(Y))+K(z(Y))-\log c,\qquad
                           \nabla L(z(Y))=Y .
\]
For another derivation use **normal coordinates**. Perturb the selected plane normal by a transverse part \(\epsilon\zeta\) and keep the plane part \(v_0+\epsilon v_1\) with \(\eta(v_1)=1\). Write \(b_1',b_2'\) for the two nonzero plane root evaluations at \(v_0\). The normal pairing with \(F\), after removing the common monomial and positive scale, starts as
\[
       H\{\epsilon(1+\zeta\cdot\nabla L)-b_1'xU-b_2'yV\}.
\]
Terms omitted are at least quadratic in \(\epsilon,x,y\). The Hessian kernel condition is stationarity of this pairing **including** the removed monomial. Put \(A=a+b,\ E=1+\zeta\cdot\nabla L\). The two plane equations divided by \(\epsilon\) after scaling \(x,y\) by \(\epsilon\) have a unique nonsingular solution at zero parameter,
\[
       x/\epsilon=\frac{aE}{(A-1)b_1'U},\qquad
       y/\epsilon=\frac{bE}{(A-1)b_2'V}.
\]
This is the linear system of the plane fold, with the two nonzero orbit sums included. Substitution gives the leading coefficient of the normal pairing, after multiplying by \(\epsilon^{A-1}\) and dividing by a common nonzero signed constant,
\[
                      \exp(L+K)\,E^{1-A}/c .
\]
The remaining stationarity equations say to take its stationary value in \(z\) near zero. At zero parameter and \(\zeta=0\) its log Hessian is positive definite. The full scaled system therefore has a unique analytic small solution by implicit elimination. For each sufficiently small nonzero fixed \(\epsilon\) the normal coordinates vary on an open set of projective normals (the radial plane ratio varies with \(\epsilon\)). They give an inverse to the Gauss map locally at the selected fold, since the analytic stationary points give critical points on the fold germ with the prescribed normals. Thus equal germs give equal normal pairings in a neighborhood of those parameters. The scaled coefficients agree at zero by analytic continuation. Fractional monomial powers may be handled by cubing before taking the limit and using real logarithms after removing the common constant.

Call the log of that stationary value \(S(\zeta)\). Differentiating at stationarity recovers
\[
         \nabla S=(1-A)Y/(1+\zeta\cdot Y),\qquad Y=\nabla L(z).
\]
This determines \(Y\) uniquely near zero, and hence \(J=S+(A-1)\log(1+\zeta\cdot Y)\). The variable \(Y\) is a genuine coordinate. Indeed at zero let \(D^2L=sI,\ D^2K=tI\), where \(s,t>0\) by Weyl invariance on D4 and positivity of the two weight covariances. Implicit differentiation gives
\[
                  D_\zeta Y=(A-1)s^2 I/(s+t).
\]

Now \(D^2J(0)=(s+t)I/s^2\) determines \(s>0\) uniquely since \(t\) is known. Suppose two retained characters first differ in their normalized logs at homogeneous order \(n\ge3\), with difference polynomial \(P_n\). The inverse gradients differ to first order of discrepancy by
\(-s^{-1}\nabla P_n(Y/s)\), in degree \(n-1\). Taylor expansion and Euler homogeneity give the degree \(n\) discrepancy in \(J\),
\[
                        \big(1-n(s+t)/s\big) P_n(Y/s).
\]
It cannot vanish. Equal germs therefore imply equal normalized log series. Finite sums of distinct exponentials are linearly independent, by restriction to a line with distinct projected exponents. The retained D4 supports agree and their unique dominant vertex recovers the other four labels. Together with the two end exponents these fix the full weight, and then \(J(0)\) fixes the scale.

This independently checks the local-to-global implication in the joint theorem. In the polytope proof the same information is read from the boundary of the domain of the real inverse gradient. The orbit factors really are bounded below on that domain since the triality orbits are centered. The scaled output calculation there also gives the claimed powers \(a^2,b^2\) in the constant by solving \(X-T=w,\ aT+bX=0\).

## Limits of the argument

The complex fourfold bound does not by itself permit discarding real conjugation in the main proof. In particular a nonparallel complex edge with order four would require a separate analysis. Nor does the absence of a second fixed competitor exclude an even number of other competitors in the full torus. The degree of the critical cover has been controlled modulo two. The three-primary norm question is separate. No external review or priority conclusion is implied.

## Reproduction

Run the [exact checker](tools/check_e6_branch_geometry_session.py) with Python and SymPy from this folder.

~~~sh
python tools/check_e6_branch_geometry_session.py
~~~

It checks 185 D5 numerators over the rationals, including nonreal torsion, by polynomial gcds retaining the root multiplicities. It differentiates the parallel two-monomial model and computes its resonance resultants. It checks the normal-coordinate stationary equations symbolically and computes inverse-gradient series by reversion through degree ten to test the first-discrepancy formula. These are controls on the algebra. The geometric comparison and all-order Taylor induction above are separate arguments.
