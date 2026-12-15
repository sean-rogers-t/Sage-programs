# Independent checks of the unrestricted F4 determinant proof

I reviewed the [new F4 argument](F4_UNRESTRICTED_DETERMINANT.md) against the [three-node](F4_THREE_NODE_DETERMINANT.md), [double-bond](BC_EDGE_GCD_DETERMINANT.md) and [special-end](BC_SPECIAL_END.md) proofs. I found no remaining label condition in these steps. This is an internal proof audit. The underlying edge reduction, winding, alternating containment and odd meridian arguments remain separate inputs.

## Dependencies

With the new proof's numbering relative to the center, the earlier exclusions require either incompatible \(mq\) or compatible \(mq\) and incompatible \(p\) at a nonreal root. The first is the actual hypothesis used in the double-bond path and delayed-layer tests. In the second, the old three-node argument uses only the nonzero coefficient \((\zeta^p-1)/P\), compatibility of \(mq\), the root-list layers, and strict positivity and height inequalities at the chosen center. No condition at the remote label \(h\) enters that calculation. For the local shared sign unit test the derivative \(-1-2b_3\) is still nonzero at the two possible coefficient values \(0,-1-2/P\), and the odd-label test needs only \(1<a_3/a_1<3\). Thus the preliminary alternatives in the new proof are valid.

Exact binomial persistence on a face permits removal there with full multiplicity, including all Weyl translates. If \(S\) is the reciprocal edge polynomial being removed, its full product has edge degrees exactly \(\deg S\) on that length and zero on the other. This follows by maximizing each positive-root segment in the same chamber and reflecting across a chamber facet, or by the support-function argument in the main proof. Consequently the previous triangle and reversal tests still apply after unrelated factors are removed as local units. In particular when both residual long degrees are positive, \(p\) is even, so the extra \(p=q=3\) subcase in the old sign test cannot be needed.

## Central-face curvature zero

For long center \(x\), use the realization
\[
 \alpha_y=e_2-e_3,\quad\alpha_x=e_3-e_4,\quad\alpha_z=e_4,\quad
 \alpha_u=(e_1-e_2-e_3-e_4)/2 .
\]
The roots extending \(y\) by the center pair are the five vectors \(e_2-e_3,e_2-e_4,e_2,e_2+e_4,e_2+e_3\). Those extending \(u\) are the four half-sums with \(e_1,e_2\) positive. They give exactly
\(1+x+xz+(x+x^2)z^2\) and \(1+z+xz+xz^2\). At a compatible sign, take \(a^2=-1\). For \(q=2\), the relative first lower coefficient in the neighboring vector letter is minus \((1+2/P)a^2\), hence the coefficient in \(z^2\) is \(-(1+2/P)\). For larger compatible \(q\), the first change has degree four. At the short cube, \(q\) is a multiple of three and the first change has degree three. In the latter two tests a tie of denominator and numerator gaps is harmless since \(E_1/E_0>1\).

After removing the two exact powers at the central root from the face divisibility expression and a monomial in \(z\), the only possible moving root comes from a simple zero of the Schur curvature divided by \(z\). Its first displacement follows by evaluating at \(\zeta\), since the inverse \(xx\)-pivot then vanishes to second order. In particular the long sign has linear coefficient \(c_1=4(1+2/P)\) for \(q=2\), zero otherwise.

At this moving zero the kernel of the zeroth matrix has the two directions \(n,k'\) of the proof. The first log layers contribute mixed entry
\[
 b_uY\, kL_y - b_yU\, kL_u+(b_y d/b_u) U L_u .
\]
The outer square contributes nothing on the kernel to first order. Substituting \(U=-b_u^2L_yY/(b_y^2L_u)\) recovers (3). At the long sign the first term of the bracket divided by \(z\) is \(-1-(b_z/b_y)(c_1-1)\), nonzero since \(b_z>b_y\) and either \(c_1>1\) or \(c_1=0\). At the short cube the limiting bracket is \(-(b_z/b_y)(1+\zeta)\ne0\).

The order-two determinant coefficient on this direction is therefore nonzero by restriction to the kernel. The derivative in \(x\) of the order-one coefficient is zero there, because both factors vanish separately, one from face curvature and one from the first \(nn\) layer. At fixed general \(z\) the moving root is simple in the face bound. Thus if selected it must continue analytically, and substituting its linear correction cannot annul that second determinant coefficient. This excludes it even in an edge factor selecting other roots at the same time.

## Free neighboring letter and last incompatibility

After persistence and sign reduction the only remaining candidates satisfy
\(\zeta^p=\zeta^{mq}=\zeta^P=1\), \(\zeta^{mh}\ne1\).
Every zero of the leading selected-face unit as a function of \(T\) has order dividing \(\delta P\) as a root of unity. The same-length directions use exponent \(\delta\) and edge order dividing \(P\). On the other length, the reverse multiplier is \(\delta\), so the argument \(a/T\) or \(1/(aT)\) has order dividing \(\delta P\). Also \(a^{\delta P}=1\).

In the zero-\(u\) numerator, central reflection cancels the terms at the tested root. This uses only the three compatible labels, with coefficient two for long positions in short coroots. Every other term uses \(u^h\). Since the face zero is simple for general \(T\), the displacement \(s_0\) has this exact divisibility in \(w=u/T\). At its least ordinary cost the coefficient is therefore obtained by setting \(y=0\) and using the two-row expansion. Its error may start one order earlier than in the pure classical proof, which does not affect the result here.

Indeed on the constrained plane the leading two forms are independent, since \((0,h)\) does not annihilate \((b_u,-b_y)\). The ordinary determinant after removing its common small parameter has order two near the central root by the nonzero curvatures \(H_B\) and \(b_u^2 D_yY+b_y^2 D_wW\). At the first scale \(h-1\), restriction to this latter direction gives the unique nonzero coefficient
\[
       \frac{S_0h^2 b_y^2}{b_u^2D_yY+b_y^2D_w W}.
\]
Its genuine pole prevents selection. At scale \(h\) the two independent forms fill the whole constrained plane, so their determinant has a simple finite zero and requires no information at order \(h+1\). The shift to \(s\) gives \(S_0H_A/H_B\), even if zero. This leaves at most one selected copy.

When \(A\) is nonconstant, the curvature count in [the special-end audit](BC_SPECIAL_END_AUDIT.md) uses \(a^{2E_0}=a^{2q}=1\), \(a\ne\pm1\), and \(E_1=E_0+q\). These are satisfied in both orientations. The forbidden pole thus lies away from the possible face denominators computed above.

For the two constant cases, \((\delta P,h)=1\) in gcd notation. This kills the opposite edge degrees and leaves width two in the last vector letter. At \(w=\epsilon^M W,\ y=\epsilon Y\) the limiting first curvature remains \(H_B\). The one other constrained direction has nonzero \(y\)-component, giving first regular coefficient of order exactly one there. Therefore for \(0<\operatorname{ord}v<Mh-1\), the \(s_0\) terms are too small and the determinant is nonzero, including the pivot correction. The arbitrary-\(M\) coefficient argument gives \(w^h\) divisibility of the unique selected root. Reversal of width two then forces identically zero specialization. But on the three-node face the earlier proper-face calculation applies with the first incompatible position two steps from the special end. Its first correction has nonzero Hessian determinant coefficient because the matrix with diagonal \(T+1/T\) and off-diagonal \(T-1/T\) is positive definite for real \(T>0\). Thus neither the character nor the required log determinant vanishes identically. This gives the contradiction and completes the checks.

