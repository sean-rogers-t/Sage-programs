# Regular B,C and F4 weights with a gcd condition only at the double bond

The main argument below treats B and C. A section below extends the same theorem to F4 numbered from the long end under \(\gcd(P_2,P_3)=g_L\) and \(\gcd(P_3,2P_2)=g_S\).

Let \(R=B_r,C_r,\ r\ge3\) in ordinary vector numbering. The special end is \(r\), the only simple root of its length. Let the irreducible highest weight \(\lambda\) be strictly dominant, with shifted Dynkin labels \(P_i\ge2\). Use
\[
 g_L=\gcd_i P_i,\qquad
 g_S=\gcd\big(\{P_i:\alpha_i\text{ short}\}
                      \cup\{2P_i:\alpha_i\text{ long}\}\big).
\]
We assume that the double bond attains the relevant gcds as follows.

* In B require \(\gcd(P_r,2P_{r-1})=g_S\).
* In C require only \(\gcd(P_r,P_{r-1})=g_L\). In the first pass of the proof we additionally impose \(\gcd(2P_r,P_{r-1})=g_S\). The final section removes this extra assumption.

No gcd test is imposed at any single bond. In particular this includes cases with no global stretch, \(g_L=g_S=1\). These conditions are sufficient, and some other cases already follow from the [stretched single-node theorem](STRETCHED_BC_DETERMINANT.md).

Put \(m_\beta=g_L\) or \(g_S\) according to length, and \(R'=\{m_\beta\beta\}\), an ordinary or dual stretch since \(g_S/g_L\) is one or two. Allow stretch one. With \(\rho'\) its Weyl vector, put
\[
 \Phi=\chi_\lambda,\qquad
 \Theta=t^{\rho'-\rho}\prod_{\beta>0}S_{m_\beta-1}(t^{-\beta}),\qquad
 S_l(x)=1+\cdots+x^l .
\]

**Theorem (project deduction).** Up to Laurent units, \(\det D^2\Phi=\Theta^{r-2}K\) in logarithmic torus coordinates, where \(K\) is reduced irreducible, also on every connected torus cover of the effective torus. The removed component images under \(F=D\Phi\) are contained in root lines. Thus these weights have the same reduction of the [Springer–Cayley monodromy](https://arxiv.org/abs/math/0109066) problem to a single critical component as in the [regular simply laced theorem](ADE_REGULAR_DETERMINANT.md). The [alternating-group bound](REGULAR_ALTERNATING_THEOREM.md) and [lift and sign decision](REGULAR_LIFT_AND_SIGN.md) therefore apply throughout the indicated ranks at least four. This note does not itself count competing folds.

For rank three use the [regular B3,C3 proof](BC3_REGULAR_DETERMINANT.md), which needs no extra gcd hypothesis. The gcds there are precisely \(g_L,g_S\). In B the signed shifted coordinates are \(k_1>k_2>k_3>0\) with consecutive differences \(P_1,P_2\) and \(2k_3=P_3\). Their pair sums and differences have gcd \(g_L\), their doubles gcd \(g_S\). In C use \(k_3=P_3\), so the single coordinates have gcd \(g_L\), and pair sums and differences gcd \(g_S\).

## Edge and face setup

Take \(r\ge4\). The proof applies the [regular ADE argument](ADE_REGULAR_DETERMINANT.md), including its referenced local determinant results. We give the changes for the double bond. Write \(x_i=t^{-\alpha_i},\ f=\Phi/t^\lambda\), and \(a_i>0\) for the coefficients of \(\lambda\) in simple roots. The Weyl formula gives \(\Phi=\Theta\chi'_{\lambda+\rho-\rho'}\), the second character taken in the stretched system. Thus string divisibility and the root-line assertion hold as in that proof. The vertex and winding arguments again reduce to excluding any nonconstant normalized product \(A\) of factors beyond the distinguished one. The Weyl orbit polytope and face divisibility (2) there apply. At edge \(i\) use \(x=x_i\) and transverse variables \(y_j=x_j\). The layers are
\[
               L_j=S_{h_{ij}}(x),\qquad
               h_{ij}=-\langle\alpha_j,\alpha_i^\vee\rangle .
\]
All edge and off-unit curvature arguments apply with these layers. Any nontrivial edge root of \(A\) must be

1. a genuine root \(\zeta^{P_i}=1,\ \zeta^{m_{\alpha_i}}\ne1\), or
2. the shared root \(-1\) at an interior edge with both neighbors having \(L=1+x\). In C this omits the penultimate edge.

### A nongenuine shared root

For \(P=P_i\) even and a nongenuine root at \(-1\), the normalized character has its exact central arrangement string there. The two-neighbor displacement proof from the [single-node B,C calculation](STRETCHED_BC_DETERMINANT.md) works unchanged. To specify the coefficients, put
\[
      b_j=1-\mathbf1_{\text{double bond to }j}
                   -\mathbf1_{P_j=2}(1+2/P) .
\]
This uses just the denominator roots and the two reflected numerator terms, since the tested Cartan row entries have magnitude one. The regular logarithm is analytic after the central string removal. In that displacement proof a single-bond neighbor with an extra position beyond it can always be chosen. Its rescaled pure coefficient has derivative \(\eta-2b_j\ne0\) in the extra variable, where \(\eta=1\) only for an extra C long end and zero otherwise. This is independent of all other labels since no numerator exponent can be one. So the primitive quadratic and persistence arguments there apply.

For odd \(P\) use instead the pure coefficients \(b_j=1-\mathbf1_{\text{double}}-\mathbf1_{P_j=2}\). When both bonds are single, use exactly the odd-central test of the [adjacent-gcd note](ADE_EDGE_GCD_DETERMINANT.md) with \(c_j=4b_j+2\), \(\tau=1+4/(P^2-1)\). In the needed height comparison if the center is next to the penultimate position, its neighbor height still exceeds half of the center height by strict dominance. The same inequalities thus hold.

For the B penultimate edge, call the two heights \(a=a_{r-2}, b=a_r\). We have \(1<b/a<2\) by summing the strictly decreasing positive vector coordinates. The coefficients in the test are \(c_y=6\) or \(2\) and \(c_z=2\) or \(-2\) for the special neighbor \(z\). The expression \(c_y a^2+c_z b^2-\tau(a+b)^2\) cannot vanish. With \(c_z=-2\) it is negative since \(b>a,\tau>1\). For \(6,2\) use the lower bound \((3a-b)^2/2\). For \(2,2\) equality would require \((a-b)^2/(a+b)^2=4/(P^2-1)\), impossible over the rationals. This concludes the unit test.

## Path formulas with root lengths

At a genuine root use \(w=f,\ x=\zeta\exp X(w,y),\ X_0=X(0,y)\). The independence-polynomial identity from the [path argument](STRETCHED_ADE_DETERMINANT.md) has the following immediate change. The term scaling a first position \(v\) uses \(x^{h_{iv}P_v}\). Indeed each used transverse position in that truncation occurs just once without any earlier neighbor, by strict positivity of every increment and of every bond multiplicity. The final central reflection sees those increments with the row multipliers \(h_{iv}\). Consequently all terms using position \(j\) are still divisible by the path monomial \(U_j\) with exponents \(P_l\) along the path \(i\to j\) excluding \(i\), and
\[
                     [U_j]X_0=(\zeta^{h_{iv}P_v}-1)/P_i              \tag{1}
\]
where \(v\) is the first position of that path. There is still no positive exponent \(P_j+1\) by the same repeated-reflection estimate, since all nonzero multipliers are at least one.

### The special end

At \(i=r\) the hypotheses guarantee (1) is nonzero for every genuine root. In B this uses the doubled adjacent label and in C the ordinary one. Thus the strictly increasing path costs and the single-arrival test from the [row proof](STRETCHED_ROW_DETERMINANT.md) exclude every root on this edge. Only the first layer of the first arrival can vanish there. In that event the scalar pole uses a later direction, exactly as in the row proof. More explicitly its formula (4) uses \(b_j\) equal to our tail heights, \(d_j=L_j(\zeta)Y_j\), the path exponents \(P_l\), and numerator constant \(P_j^2(x\partial_x f)(\zeta,0)[U_j]X_0\). The pivot and preparation proof needs only the path divisibility and the nonzero coefficients just proved. In particular this handles all order-two and order-three special end degeneracies. Hence the edge degree of \(A\) at \(r\) is zero.

### Nonreal roots on the main chain

Take a nonreal candidate \(\zeta\) on positions \(1,\ldots,r-1\). Call a position there blue if \(\zeta^{P_j}=1\). Give position \(r\) the same criterion in B, and in C call it blue if \(\zeta^{2P_r}=1\). At least one position is red by genuineness. Propagate the edge multiplicity along the connected blue component of the **main chain** by the A2 argument of the regular ADE proof. In using (2) there we can always omit the one remaining layer which may have a zero at this edge, namely from the C long end if adjacent and \(\zeta\) a primitive cube root. Thus this propagation is valid in that case also.

In B we can count the special end in finding the red frontier if it is blue, since it is terminal and adds no new red boundary. In C, whenever the penultimate position is blue at a genuine candidate, the special end is red by \(\gcd(2P_r,P_{r-1})=g_S\). Thus we can choose a red frontier position of minimum label \(h\) and an adjacent blue center \(i\) **on the main chain**, with the root still present. If this center is the C penultimate edge at a primitive cube root we defer it below.

At the chosen center the delayed-cost proof of the regular ADE theorem applies as follows. In pairing the normalized numerator terms by central reflection, failed cancellation requires a red position on the support of \(\sigma^{-1}\alpha_i\). Indeed its coroot expansion has integral coefficients, and when \(\alpha_i\) is short, its coefficient at a long simple root is even by the length formula. This accounts for the special rule in C. The chronological chain bound (4) there still holds, since each neighboring deficit in the reflection update is multiplied by at least one. The nearest-red cost is therefore still a lower bound on the added cost along a blue first arm.

For red first arms use (1) at the unmodified path costs. For a blue first arm there is exactly one other first position \(k\), the chosen minimum red neighbor. At the delayed cost \(h+\deg U_j\) the leading part involving \(j\) is again \(U_j C_j\), with
\[
 C_j=\frac{h_{iv} P_v(\zeta^{h_{ik} P_k}-1)}{P_i^2}\,y_k^h
                   +\eta_j y_v^h .                                  \tag{2}
\]
Here \(\eta_j=0\) unless the path continues immediately through a red position of label \(h\) after \(v\). The lower bound and possible additional monomial follow by combining the chronological chain bound with the path divisibility. The nonzero first coefficient follows by the same mixed implicit derivative as in the regular ADE proof, using the indicated row multipliers. Thus (5) there applies with the actual \(L_j\) and these \(C_j\)'s, or (1) for a red first arm.

All layers are now nonzero, the C cube case having been deferred. We give the required checks for poles of the roots of that restricted determinant.

* For the nonfinal trace numerator, the proof of (6) there works unchanged unless two simultaneous immediate arrivals each have shifted label two, one across the double bond. In B those two terms still have the same phase. In C the new coefficient ratio apart from positive factors is
  \[
               (1+\zeta^2)(1+\zeta)^2/(1+\zeta+\zeta^2)^2.
  \]
  Order four would make the long side blue and is excluded by the C hypothesis. Order three is deferred. At order at least five the principal primitive conjugate makes the ratio strictly positive. Thus the pole persists. To check the only other possible issue in that proof, a blue first position cannot itself be a simultaneous arrival of shifted label two. It is tested with exponent one in the Cartan row unless it is the C long end, which cannot be blue here.
* There are at most two final leaves. In a final pair the cancellation condition (7) there requires a common shifted label. As the diagram is a chain of rank at least four, the two preceding paths differ. Comparing their dependence in (1)–(2), the only proportional coefficients possible after removing the two final powers are for one immediate blue leaf and the other a distance-two leaf reached via the minimum red position. This is precisely the one-immediate test in the regular ADE proof. Here the active center must have a single-bond connection to its red neighbor if the other immediate position is blue and the red path has length two. The blue immediate connection is also single, except possibly for B with a short blue terminal. In all these cases both relevant Cartan row magnitudes are one. Thus the ratio used there is still \(t/P_i\), where \(t\) is the common leaf label, and the cancellation test again reduces to orders four and six, \(t\ge4\).
* Formula (10) of that proof for the next coefficient now excludes cancellation. Its needed checks are the same path orders and absence of exponent \(t+1\), the first layers and their pure log coefficients. For a nonimmediate leaf the latter is \(1/2\). For an immediate leaf with layer \(L=1+\zeta\) it is \((1+\zeta^2)/2\), except on the B short terminal where the additional root with argument \(x z^2\) adds \(\zeta\), giving \(L^2/2\). In both cases the ratio to \(L^2\) is real nonnegative for these orders. The nonimmediate height \(a\) still satisfies \(2a>t-1\) by strict dominance. Hence the same strict sign and pole follow, with the earlier Schur estimate unchanged.

No nonreal candidate remains except possibly in C when the propagated component reaches the penultimate edge at a primitive cube root.

## A two-node degree bound at the special end

We give one argument for two remaining cases. In both, use the last two-node face \(I\) and denote its coordinates by \(x=x_{r-1}, z=x_r\), with \(x=t_2/t_1,\ z=t_2^{-\delta}\) in vector letters for that face, \(\delta=1\) in B and \(2\) in C. Suppose \(A\) has degree \(l>0\) on the \(x\) edge. Its degree at the special end is zero by the earlier proof. Thus the centered highest weight of its face polygon is \(l e_1\), by the Weyl orbit description. The reflection taking \((t_1,t_2)\) to \((t_2^{-1},t_1^{-1})\) fixes \(x\) and takes \(z\) to \(x^{-\delta}/z\). Consequently \(A_I(x,z)\) is carried to itself up to the Laurent monomial in this symmetry. Its \(z\) exponents range from zero to \(2l/\delta\), by the four vertex orbit. At any fixed \(x=\zeta\ne0\), the specialized coefficients in degrees \(d\) and \(2l/\delta-d\) are proportional by a nonzero scalar. Thus
\[
                    \operatorname{ord}_{z=0}A_I(\zeta,z)
                                   \le l/\delta                       \tag{3}
\]
if the specialization is not identically zero.

In both applications, \(\zeta\) is genuine at the penultimate node and \(\zeta^{h_{r-1,r}P_r}\ne1\). The specialization is then **not** identically zero. Indeed the normalized face character at this fixed \(x\) has exact order \(P_r\) in \(z\) by (1) and has nonzero log \(x\) derivative at \(z=0\). So \(f_I^3\det D^2\log f_I\) does not vanish identically either. In its expansion as
\[
        f_I\det D^2 f_I-(D f_I)^t\operatorname{adj}(D^2 f_I)D f_I
\]
the term \(-(D_x f_I)^2 D_z^2 f_I\) gives a nonzero coefficient of \(z^{P_r}\). All other terms have higher order since mixed log derivatives using \(z\) are at least of order one and the pure \(z\) derivatives have order \(P_r\). In face divisibility (2) of the regular ADE proof omit the only possible attached position, \(r-2\). The normalized string factor is a unit at the edge point. The claimed nonvanishing follows.

### A primitive cube root at the C penultimate edge

This position cannot carry a genuine root \(-1\) in C since \(\gcd(2P_r,P_{r-1})=g_S\). Its layers are \(1+x\) on the left and \(1+x+x^2\) at the end \(z\), so there is no shared root. If a primitive cube root \(\zeta\) survives, these cubics are the only possible edge roots there. The two primitive roots have equal multiplicities \(l/2\) by reflection. Genuineness and the C hypothesis give \(3\nmid P_r\).

If \(P_r=2\), the zero layer is at a first arrival. For precision, the edge center in the deferred case was chosen at a minimum red label. Here the right end is red with the least possible label two, so it is a valid choice. Use the same cost test as before with this single zero diagonal \(D_z\). If the terminal position arrives alone the first root has a pole in a later variable, exactly as in the row proof. If two arrive together the nonfinal two-arrival quadratic with one vanishing layer is irreducible with a sum pole, by (5) of the single-node B,C proof. In detail it is primitive linear in the sum of the later reciprocal directions, with only one nonconstant diagonal affine in the root variable. Its leading coefficient in that variable is independent of the sum and its next coefficient depends on the sum with nonzero slope. All later arrivals are single along the remaining arm, with nonzero layers. This excludes the root as before.

For \(P_r>2\) use (3). In the full neighborhood of the edge root, all small prepared roots have orders at least one at general directions \(y=\epsilon Y\). Moreover every selected root has order **greater** than one on the \(z\)-axis. Here is a check. In the frame test at \(w=\epsilon Z\), the only possible term of degree two in \(X_0\) is a pure square at the left neighbor, since \(P_r>2\). Consequently the restricted form at this scale is the diagonal \(Z D_j\) with just a possible added multiple of \(Y_{\rm left}^2\) in that position. Since \(D_z=0\) and the end height is nonzero, restriction to the height hyperplane simply uses all the positions other than \(z\). Its determinant has degree \(r-2\) in \(Z\), with roots all zero apart from a possible constant times \(Y_{\rm left}\). This accounts for the full edge order \(r-2\). More explicitly the sheared angular block has order two, and the mixed column tends to a nonzero multiple of the heights. Thus the extracted power beyond the common edge power \(r-2\) is again \(r-2\), proving the order bound by preparation as before. The limiting monic equation of a selected subset thus has all its roots zero when only the \(z\)-direction remains. Its coefficients are polynomial in the directions by analyticity, so this specialization is valid even when the unrestricted leading determinant loses degree there. Also \(w=f(\zeta,z)\) has order \(P_r>2\) on the axis. Hence \(A_I(\zeta,z)\) has order greater than \(l/2\), from its \(l/2\) prepared roots. This contradicts (3) and removes the last nonreal case.

## The remaining root \(-1\)

All positive edge degrees are now on the main chain with genuine \(-1\). We can use the shared null-direction calculation and the unit product of slopes argument from (11)–(13) of the regular ADE proof. We specify its applicability.

A main position supporting this root has one or two neighbors with layer \(1+x\). In C the penultimate position is already excluded by the gcd condition. For the other positions the shared calculation uses only single-bond neighbor terms to quadratic order, except for the B penultimate center. Its double-bond neighbor \(z\) contributes the extra root monomial \(xz^2\) subtracting one from the pure quadratic log coefficient. No extra mixed term in degree two occurs. Terms using one of the tested neighbors and one further position cancel by central reflection, as in the unit test. Formula (1) at \(-1\) gives the same pure cubic coefficients for shifted label three, since the tested central row entries all have magnitude one.

Thus all small roots have order at least one, and using \(Z=(x+1)/\epsilon\) to first order, the nonzero slopes for a proposed factor must form a monic divisor of the same limiting polynomial. At a terminal main position there are no nonzero slopes. At a two-neighbor position the polynomial, writing \(Y,T\) for the two directions of heights \(a,b\), is
\[
 \begin{split}
 H={}&(b^2Y+a^2T) Z^2\\
     &+\big(4b^2 b_yY^2+4a^2 b_z T^2-(a-b)^2YT\big)Z\\
     &- b^2d_yY^3-a^2 d_z T^3 ,
 \end{split}
\]
where \(P\) is the center's shifted label,
\[
       b_j=1-\mathbf1_{P_j=2}(1+2/P)-\mathbf1_{\text{double bond}},
       \qquad d_j=\mathbf1_{P_j=3}\,18/P .
\]
This follows directly from the same implicit expansion and adjugate argument, since all changed degree-two coefficients have been included.

Suppose a positive edge degree borders a zero edge degree **on the main chain**. Their face is an A2 triangle. As in the ADE proof its top monomial has coefficient one by the edge polynomials and reflection. Thus on the axis of the zero-degree neighbor all selected slopes must be nonzero with product one. The terminal main case is impossible. Otherwise these slopes must be drawn from \(Z^2+4b_jZ-d_j\) for that single-bond neighbor. As before the only possibility has central shifted label eight and neighboring shifted label two, with edge degree one. The face polynomial would be \(1+x+xy_j\). But the same A2 evaluation in the regular ADE proof at \(x=-1/3,\ y_j=2\) excludes it by (2) there. Indeed the face character and its log Hessian determinant are nonzero and there is no string pole. One must check the possible additional layers across a double bond in the larger diagram. If the center is the B penultimate position, omit its double-bond neighbor. Otherwise omit a further neighbor of the center if present. A layer attached on the zero-degree side is \(1+y_j+xy_j\) for an ordinary single continuation or a B short end, hence nonzero. For a C long end attached to this short side it is the complete quadratic in the three letters \(1,y_j,xy_j\), by the C3 roots with one at the long end, and is nonzero at the stated point as well. All other omitted layers are one. This proves the exclusion.

It follows that any positive degree must occur on the **entire** main chain. In C this was already excluded at the penultimate position. In B it requires every main shifted label even and \(P_r\) odd, since otherwise \(g_L\) is even. Use the last two positions and (3) at \(\zeta=-1\). All \(l\) edge roots coincide there, and the nonvanishing hypothesis of (3) holds since the last shifted label is odd. Every selected slope on the terminal \(z\)-axis must be nonzero. Otherwise evaluating the prepared factor at \(x=-1\) on that axis would give order greater than \(l\), contradicting (3).

Here \(b_z=0\). On the axis the two available slopes solve \(Z^2-d_z=0\). If \(P_r>3\) they vanish. Otherwise \(P_r=3\). The other neighbor \(y\) has even shifted label, so \(d_y=0,\ b_y\ne0\). The polynomial \(H\) has no monic homogeneous divisor of positive degree. For degree two its leading coefficient would have to divide its constant term proportional to \(T^3\), impossible. A linear root would have to be a nonzero multiple of \(T\), and the \(Y^2T\) coefficient could not then vanish since \(b_y\ne0\). This is the last contradiction.

The conditions at the special end matter in this proof. Without its gcd equality, roots on that terminal edge may have no incompatible immediate neighbor. Unlike the main chain, there is no second simple node of the same length to which one can propagate before testing the root. The first displacement may then involve a whole path at once, giving nondiagonal initial Hessian pivots. We leave the unrestricted double-bond case open here. For C the genuinely retained special-end hypothesis is just \(\gcd(P_r,P_{r-1})=g_L\), as proved in the final section.

## Independent checks

Run `sage -python tools/audit_regular_ade.py`. The [exact checker](tools/audit_regular_ade.py) includes the B,C extensions of the implicit calculations by direct Weyl matrices over cyclotomic fields. The B4 and C4 examples test all positions at the indicated centers, including a blue special terminal, paths across the double bond, and a doubled Cartan row exponent. On both two-node double faces it computes the actual nonzero angular determinant order by differentiation, checks the reversal of Laurent powers on explicit orbit sums and evaluates the C attachment layer from the root list. The checks passed. The [separate alternant checker](tools/audit_stretched_determinants.py) also tests relevant double-bond initial forms on actual Hessians. The universal arguments above use the order and pole identities rather than extrapolating from these checks.

## Extension to F4

Number \(1,2,3,4\) from the long end. Define \(g_L,g_S\) by the same all-node formulas and suppose
\[
                      \gcd(P_2,P_3)=g_L,\qquad
                      \gcd(P_3,2P_2)=g_S .
\]
Then the determinant theorem at the start of this note holds also here. We retain the general strictly dominant hypothesis with no further stretch or support condition.

The preliminary string, edge and winding proofs are unchanged. Only position 2 can have a shared layer. At a nongenuine shared root with \(P=P_2\) even, use the displacement argument of the [F4 single-node proof](STRETCHED_F4_DETERMINANT.md). Its inputs still hold. In particular the derivative in position 4 of the rescaled pure quadratic coefficient at 3 is \(-1-2b_3\ne0\), with \(b_3=0\) or \(-1-2/P\). For odd \(P\) the B penultimate odd-label test above works with \(1<a_3/a_1<3\) instead of the bound two, by the inverse Cartan rows in that same proof.

### Nonreal roots

Propagate along the bond of equal lengths as above when compatible. If a candidate at an endpoint has an incompatible immediate neighbor, the ordinary first path coefficient (1) is nonzero on every path. The strictly increasing single arrivals exclude it. Thus it suffices to test a center \(i=2,3\) at a genuine root. The across-double neighbor is always red in the relevant sense by the gcd hypotheses. The other immediate neighbor may be blue. For \(i=2\) use the ordinary red criterion at all positions, and for \(i=3\) use the doubled criterion at both long positions, by the same coroot argument. If the single-bond neighbor is blue, its only opposite neighbor at the center is the red frontier to use. It is itself an endpoint, so (2) reduces to the direct mixed coefficient. If both are red all paths have their ordinary coefficients (1).

Except at a primitive cube root for \(i=3\), the first layers are nonzero. The same pole tests apply. To check the hypotheses explicitly, simultaneous immediate arrivals of label two have the same phase at \(i=2\) and use the C phase test at \(i=3\). Order four is impossible in the latter coincidence by the red criterion across the bond. In a final pair the preceding factors can be proportional only for the delayed single-bond endpoint tied with the farther position across the double bond. Their coefficient ratio is still the common leaf label divided by \(P_i\), since (2) uses row magnitude one on the delayed neighbor. Thus the one-immediate calculation in the regular ADE proof gives the next pole also here. In that calculation the leaf pure log coefficients through order two are unchanged, since the immediate leaf is across a single bond, the other not immediate, and they have label at least four at any potential cancellation.

### A late vanishing layer at the short center

Let \(i=3\), \(\zeta\) a primitive cube root. Denote positions \(4,2,1\) respectively by \(y,z,u\) with heights \(a,b,c\), shifted labels \(p,q,h\), and directions \(Y,T,U\). Thus \(L_y=1+\zeta,\ L_z=0,\ L_u=1\). The across-double position \(z\) is red. If \(z\) is among the first arrivals, use the isolated zero test for the first cost as already detailed in C. All later tests just described still apply, including the delayed final pair, for which order three cannot give a cancellation. It remains to assume that \(y\) is red and \(p<q\).

At the first cost \(p\), the diagonal restriction has the single simple nonzero root
\[
 R_0=\frac{C_y Y^{p-1}}{L_y},\qquad
 C_y=B_* p^2(\zeta^p-1)/P_i,\qquad B_*=(x\partial_x f)(\zeta,0).
\]
At the second cost \(q\) the terminal new position \(z\) with zero layer gives one simple root with a pole at \(U=0\), by the single-arrival formula. This accounts for the two small roots. A factor selecting both requires a separate exclusion, since a higher coefficient of the first root could in principle cancel the pole of the later one.

We exclude both joint and individual selections by the following trace computation. Set \(w=\epsilon^{p-1}R\). After shear and the unit two-by-two pivot using the original first direction and position \(z\), use the remaining two angular representatives perpendicular to the actual mixed column, with limits
\[
                       n=(b,-a,0),\qquad n_u=(0,c,-b)
\]
in the \(y,z,u\) slots. For example use these same formulas with \(a,b,c\) replaced by the components of the mixed column divided by its limiting common factor. All Taylor coefficients in \(\epsilon\) are polynomial in directions and \(R\). The two-by-two remaining block divided by \(\epsilon^p\) has leading diagonal
\[
              b^2(R L_y Y-C_yY^p),\qquad b^2 R U
\]
and off-diagonal \(\epsilon G(R,Y,T,U)+O(\epsilon^2)\). The key needed value is
\[
 \begin{aligned}
 G(R_0,Y,T,0)
   ={}&-c R_0\left[b-a+\mathbf1_{p=2}\frac{12a}{P_i}\right]YT\\
     &+\mathbf1_{q=p+1}\,ac C_z T^q,\qquad
 C_z=B_*q^2(\zeta^{2q}-1)/P_i .                                   \tag{4}
 \end{aligned}
\]
In particular the coefficient of \(T\) does not vanish. Indeed \(b>a\) by comparing the inverse Cartan rows \((3,6,4,2)\) and \((2,4,3,2)\).

We justify (4). At \(U=0\) every direct log entry involving \(u\) vanishes in the implicit and regular angular Hessians. On the constrained plane the order being tested in the mixed entry can therefore only use a correction involving \(z\), since the representative \(n_u\) has no \(y\)-component and the \(z\) diagonal vanishes at leading order. The implicit root part at that order contributes only the pure \(z^q\) term if \(q=p+1\), giving the last term. The quadratic terms involving \(z\) in \(\log B\) at \(w=0\) consist of \(-yz\) here. Indeed the roots with one each at \(y,z\) use central exponents one and two, summing to \(-1\) at \(\zeta\). The pure-square denominator terms at \(z\) sum to zero by the three cube roots, and \(q>2\) excludes any numerator or implicit contribution at \(z\) through degree two. Contracting the mixed monomial gives the term with \(b-a\).

For \(p=2\) the variation of the linear \(z\)-layer with \(w\) is also needed. In the sheared formula of the row proof the linear angular entry after restriction at fixed \(w\) is \(L_z(x(w,0))z\) in the coefficient of \(w\). Indeed the \(z\)-linear coefficient of the implicit \(X\) at fixed \(w\) is \(-w L_z(x(w,0))/B(w,0)\). The shearing terms involving the height vector and \(\nabla\log B\) have zero restriction at linear order since that vector is normal to the plane at zero angular coordinates. Higher angular terms times the variation in \(w\) do not enter this order. Since \(x(w,0)=\zeta\exp(w/B_*+O(w^2))\), the additional diagonal correction in the scaled calculation at \(R_0\) is
\[
      R_0 (R_0/B_*)\,\zeta(1+2\zeta)T
                   =R_0 (12/P_i)YT .
\]
This uses \(R_0/B_*=4(\zeta-1)Y/P_i\) when \(p=2\). Contracting gives the stated sign. Pivot corrections start at order \(2p\) before division since both constrained vectors have zero entry against the first direction and the angular pivot row is \(O(\epsilon^p)\). They cannot enter the displayed first correction. This proves (4).

The first correction to the root near \(R_0\) is polynomial in \(U\) over the other direction field. At the second correction the elimination of the last row contributes a simple pole at \(U=0\). Up to a nonzero factor independent of \(T,U\), its residue is
\[
                             G(R_0,Y,T,0)^2 .
\]
Indeed the inverse pivot starts with \(1/(b^2R_0 U)\), the off-diagonal is zero at leading order, and the derivative of the first diagonal in \(R\) is \(b^2L_yY\). Other Taylor terms cannot give a pole at this order. In particular the residue has a nonzero term of degree **two** in \(T\).

To exclude selecting both roots, it is enough to keep track of degrees in \(T\) of the later one. In fact that later root's entire series in \(w\) is divisible by \(T^q\) over the coefficient field of \(Y,U\), with regular coefficients at \(T=0\). Here is a direct justification. At the later cost substitute instead \(w=\epsilon^{q-1}T^q R\), and use the sheared frame. The first angular pivot \(y\) has leading order \(p\) with nonzero coefficient independent of \(T\). In every remaining angular entry involving \(z\) or \(u\), the unperturbed \(X_0''\) is divisible by \(T^q\), since both positions require the \(z^q\) power. The perturbation is also divisible by \(T^q\). Thus eliminating the \(y\) pivot preserves this divisibility in the remaining angular block, with no pole at \(T=0\) in the coefficients. Mixed entries with the first frame direction remain regular in \(T\). Expanding the resulting bordered determinant and dividing its common angular factor \(\epsilon^q T^q\) gives at \(\epsilon=0\), up to a nonzero scalar, the linear equation
\[
                             b^2 R U-c^2 C_z=0 .
\]
This is the ordinary second-cost calculation with \(T^q\) removed. The first diagonal of the border after the earlier pivot can have an \(\epsilon^{-p}\) pole, harmless since the term using it contains two angular factors and \(q>p\). The limiting equation has unit derivative over the indicated field also at \(T=0\). Implicit inversion proves the divisibility assertion. Since \(q>2\), this later root cannot cancel the quadratic-in-\(T\) pole of the earlier one at order \(\epsilon^{p+1}\). One may take the \(T^2\) coefficient first in these rational functions and then the pole in \(U\). This excludes every possible selection and finishes the nonreal roots.

### Final sign check in F4

Only genuine roots at \(-1\) remain. Position 3 cannot have one by \(\gcd(P_3,2P_2)=g_S\). Neither endpoint can have positive degree next to a zero-degree position, by the A2 triangle slope test and absence of any nonzero linear motion at an endpoint. Thus position 4 has degree zero, and any nonconstant product must have positive degree at position 2. Here \(P_2\) must be even and \(P_3\) odd by \(\gcd(P_2,P_3)=g_L\).

Apply (3) on positions \(2,3\) with \(\delta=1\). The nonvanishing argument there remains valid. Omit position 1 in the face coefficient, since the layer for position 4 equals one at \(z=0\) where \(z\) denotes position 3. Hence all slopes must be nonzero on the special axis of position 3. As in B, \(b_z=0\), so \(P_3=3\) is required for a nonzero slope. The other neighbor \(y\) may now have an odd shifted label. If \(P_1\ne3\) the same pure cubic argument works, since \(b_y\ne0\). If \(P_1=3\) too, the quadratic in \(Z\) from the last B proof has both pure cubes, with equal nonzero coefficient apart from the heights. A monic quadratic factor is impossible since the leading linear coefficient \(b^2Y+a^2T\) cannot divide the constant \(b^2Y^3+a^2T^3\) for \(a<b\).

For a linear root \(uY+vT\), divisibility by the constant term and the pure equations give
\[
       u^2+4u=v^2=18/P_2,\qquad u/v=(b/a)^{2/3}>1 .
\]
Here \(u,v\) are real. In the single-node setting \(P_2\ge6\) would finish the argument by magnitudes. For arbitrary even \(P_2\), compare also the coefficient of \(YT^2\). It gives
\[
                       b^2 v^2+2a^2 uv-(a-b)^2 v=0 .
\]
The positive solution for \(u\) is smaller than \(|v|\), so \(u,v\) must both be negative. But then every term in the last equation is positive, a contradiction. This excludes the last root and proves the F4 extension.

### F4 check

The [alternant checker](tools/audit_stretched_determinants.py) includes two independent tests of the late-layer correction (4). For shifted labels \((2,4,3,2)\) and \((2,5,3,4)\), it computes the earlier root through the second correction by implicit inversion of the determinant of the actual log Hessian over truncated series modulo 1009. It varies \(U\) over five nonzero values and extrapolates the constant of \(U\) times that correction by polynomial interpolation. The results \(758,402\) respectively agree with the residue from (4) divided as in the Schur argument. The first test includes the term \(12a/P_i\), and the second includes the pure \(T^q\) contribution. These are numerical checks in a finite field of the characteristic-zero pole calculation.

A [separate exact check](tools/audit_f4_late_pole.py) uses all contributing Weyl matrix terms over \(\mathbb Q(\zeta_3)[T,U]\), with \(Y=1\), on the same two label lists. It solves the implicit equation and computes the full four-by-four character Hessian determinant before extracting the two root corrections. It obtains the predicted entire residue polynomial directly, without interpolation. In particular the coefficients of \(T^2\) are \(-9634816\zeta_3/923521\) and \(-853776(1+\zeta_3)/2825761\), respectively, both nonzero. Run `sage -python tools/audit_f4_late_pole.py` here.

## Removing the auxiliary assumption in C

Retain only \(\gcd(P_r,P_{r-1})=g_L\). The terminal edge argument remains valid, including the conclusion that this edge has degree zero in \(A\). In the main-chain propagation and frontier argument we may now allow the special terminal to be blue as well, with the same doubled criterion as before. As in B this adds no further boundary if that position is blue. We check the resulting changes.

### A blue long endpoint in the delayed path calculation

The new situation requires the penultimate position as center \(i=r-1\) and the long endpoint \(v=r\) blue. Otherwise the only change could be an extra farther blue position, which does not affect the lower bound (4) of the regular ADE proof or the mixed coefficient (2) here. Write \(P=P_i,\ t=P_r\) and \(\zeta\ne-1\) for the genuine central root. Its order \(d\) divides \(2t\). It cannot divide \(t\), by the retained gcd hypothesis. Thus \(d\ge4\) is even. In particular the layer \(L=1+\zeta+\zeta^2\) is nonzero. There is an immediate red neighbor \(k=r-2\) with minimum label \(h=P_k\), and (2) applies to \(v\) with \(h_{iv}=2\). The other arm has red first step. The only change to (2) is thus the already displayed multiplier, and the nonzero mixed coefficient is guaranteed.

We check the two places where coefficient comparisons now differ.

* **Nonfinal trace numerator.** For a cancellation both simultaneous leaf-direction exponents must again be two. Here the delayed arrival has \(t=2\), so \(d=4\), \(L^2=-1\). The common preceding factor \(y_k^h\) can occur on the red arm only at position \(r-3\), also of shifted label two. Comparing the constants in (1),(2) and dividing by the squared layers, the cancellation would require
   \[
                          a_{r-3}^2/a_r^2=4/P .
   \]
   But \(P\ge4\), and a nonfinal tie here requires \(r\ge5\). In C, \(a_{r-3}\) is the sum of the first \(r-3\) vector entries of \(\lambda\), and \(a_r\) half the total. At \(r\ge6\) the first strictly exceeds the second by strict decrease. At \(r=5\) the last entry is one since \(t=2\), so again the sum of the first two exceeds the sum of the last three.
* **Final pair.** For a cancellation we need equal terminal labels \(t\) and proportional preceding factors, forcing \(r=4\), \(P_1=t\). With \(a=a_1,\ b=a_4\) equation (7) of the regular ADE proof now becomes
   \[
                      (-L)^t(a/b)^{2t-2}=-2t/P .                    \tag{5}
   \]
   Indeed the delayed coefficient divided by the ordinary one is \(2t/P\). Take a principal primitive conjugate \(\zeta=e^{i\theta}\). Since \(L=\zeta(1+2\cos\theta)\), rationality of its \(t\)-th power in magnitude implies \(d=4\) or \(6\). For \(d>4\) the principal \(1+2\cos\theta\) exceeds one, and no negative conjugate can have its magnitude. All conjugates must therefore agree, so \(2\cos\theta\) is an integer. In order six \(-\zeta\) has order three and \(3\mid t\), ruling out the sign in (5). In order four \(|L|=1\) and
   \[
         (b/a)^{2t-2}=P/(2t),\quad
         a=2t+h+P-4,\qquad b-a=(t+P-2)/2 .
   \]
   Thus \(1<b/a<3/2\). The denominator of \(b/a\) in lowest terms is at least three, so its \((2t-2)\)-th power cannot divide \(2t\) for \(t\ge2\). This excludes (5).

Thus there is no extra nonreal root except the already isolated primitive cube possibility, which requires the penultimate edge to have that root by propagation.

### Separating a sign factor before the cube-root degree bound

At a genuine primitive cube candidate on the penultimate edge, \(3\nmid P_r\) by the retained hypothesis. Thus the ordinary exclusion when \(P_r=2\) and the linear-motion proof when \(P_r>2\) are unchanged. But the edge degree \(l\) used in (3) could now also count copies of \(-1\). Remove them as follows.

Suppose there are \(a>0\) such copies. On the two-node face with variables \(x,z\) the character has the **exact** factor \(1+x\), simple at the edge point. Indeed reflection at the short center pairs numerator terms whose central exponents differ by an even integer, since \(P_{r-1}\) is even and the terminal label enters with multiplier two. Equivalently every short coroot pairing of the C2 shifted weight is even. The face divisibility argument of the regular ADE propagation proof now shows that \(A_I\) contains \((1+x)^a\). To be explicit, omit the only further attached position in that divisibility test. At \(x=-1\) the retained \(z\) layer is \(1+x+x^2=1\). Hence the lowest coefficient of that face expression after removing the transverse \(z\) power has exact edge order \(r-2\). This uses genuineness so the global string is a unit. All \(r-2\) orders persist on the exact binomial because the face log Hessian determinant has at most its central double pole there. Thus all \(a\) copies in \(A_I\) must persist too.

By C2 symmetry the same holds at \(1+xz\), the other short root direction. Divide \(A_I\) by
\[
                           ((1+x)(1+xz))^a .
\]
The resulting polynomial still obeys the reversal in \(z\), now with degree range \(0,\ldots,l-a\), since that product itself obeys it with range \(0,\ldots,a\). The product is a unit at the cube edge point \(x=\zeta,\ z=0\). Thus the cube test using (3) now applies to \(l-a\), exactly twice the cube multiplicity. This excludes the cube whether or not the sign root was present.

### The penultimate sign root

After all nonreal exclusions, if the penultimate edge carries \(-1\), it has just one zero layer, on the left main neighbor. The first displacement \(X_0\) starts in degree at least three. Indeed no position of exponent two contributes in (1) and longer paths have cost at least four. So all selected roots have zero linear motion. As in the cubic linear-scale test, the restricted diagonal is just \(Z\operatorname{diag}(D_j)\) with precisely one zero entry, and its restriction has nonzero determinant for \(Z\ne0\).

The neighboring zero-degree triangle test now applies on the whole main chain, including when the positive side is this penultimate position. In the latter case the necessary nonzero slopes are absent, which is already a contradiction. If every main position had positive degree, their shifted labels would all be even. Then \(g_S\) is even by definition, so the sign root would not be genuine. This proves the announced C result with just the one terminal condition. The [path checker](tools/audit_regular_ade.py) also tests the new mixed coefficient in C4 and C5 for a compatible long terminal at order four, with a final and a nonfinal tie respectively.
