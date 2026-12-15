# Removing the proportional-growth exception on adjacent E nodes

## Theorem

Fix \(E_6,E_7\) or \(E_8\), two adjacent nodes, and an upper bound for all ordinary Dynkin labels away from those two nodes. **All sufficiently large such highest weights have symmetric ordered packet monodromy.** Consequently they join the [large-weight joint theorem](PRIMITIVITY_SUFFICES_E.md), with its stated deck totals and no further constraints. As elsewhere this is a project deduction for internal review, without a claim of priority. The bound is ineffective.

The [two independent labels theorem](WALL_FIELD_TWO.md) reduces the result to rational affine lines. Along an unbounded part of any such line with both labels growing we may write
\[
    \lambda=m\mu+\delta,\qquad
    \mu=a\omega_i+b\omega_j,\quad a,b>0,\quad m\longrightarrow\infty ,
\]
where \(a,b\) are fixed integers and the offset \(\delta\) is fixed and dominant. The remaining unbounded lines are covered by the [one growing label theorem](WALL_SHIFTED_RAYS.md). We use the proof framework and published inputs of those notes, including the trace-gradient formula and classical Weyl theory. The new issue is that two independent phase variables have become one. A useful triangular face disappears. By going to an inactive root pole we instead expose a long edge that did not exist in the original polygon. Its irreducibility can be proved **simultaneously for every positive \(a,b\)**.

## Universal coefficients

As in the earlier phase notes work over the ultraproduct constant field \(k\), with \(m\) transcendental over the rationals. The Weyl formula gives
\[
 \Psi(x,U)=\sum_v U^v f_v(x),\qquad
 f_{w\mu}=w\left(h_\delta\prod_{\beta\in R^+\setminus R_I^+}
                      (1-x^{-\beta})^{-1}\right).
\]
Here \(v\in W\mu\), \(I\) omits \(i,j\), and \(h_\delta\) is the full Levi character. Use \(\partial=D_x+mD_U\), \(F=\partial\Psi\), \(H=\partial^2\Psi\). Write \(G_v,C_v,T_v\) for the first three derivatives of one term divided by that term. The same near-identity calculation as in [the two-label tests](WALL_FIELD_TWO.md) shows that each \(C_v\) is invertible and \(G_v\ne0\) at independent \(x\). Moreover the vectors \(C_v^{-1}G_v\) do not all lie on one line. Indeed the very same rank-two test applies to the first correction
\[
                       \tau=m\mu+\tau_0,
\]
a nonzero element of the two-dimensional weight plane, with fixed \(\tau_0\) from the offset and denominators. For this use only the vertex coefficients are needed. The tested triple need not be a face.

We prove that \(\det H\) is irreducible in the phase variables over \(k(x)\), and that \(\partial_n^3\Psi\ne0\) generically on this divisor for the kernel line \(n\). We work in Laurent rings, ignoring monomial units.

## One pole changes the hexagon

Let \(\Delta=\operatorname{conv} W\mu\). The phase polytope of the determinant is \(r\Delta\) by the vertex invertibility. Expose the face for the two adjacent nodes, a hexagon. Up to translation its vertices in the type A2 plane are
\[
                a e_u-b e_v,\quad u\ne v,\quad u,v\in\{1,2,3\}.
\]
Denote a vertex by \(uv\) here. The original one is \(13\), with \(s_i,s_j\) the successive adjacent index swaps.

Orient \(i,j\) so \(i\) has an inactive neighbor \(k_0\) different from \(j\), as in the coefficient checks below. Put \(\alpha=\alpha_{k_0}\). Work near \(x^\alpha=1\), writing \(h=\log x^\alpha\) and using tangential coordinates \(x'\). We can split the torus integrally since \(\alpha\) is primitive. In Lie coordinates we can also use the remaining simple-root coordinates on its mirror. Their monomials may have finite index but their log directions are a basis. We use a local linear splitting keeping these coordinates fixed.

The vertex coefficients \(f_{uv}\) have simple poles at this mirror exactly for \(u\ne1\). Indeed \(\alpha\) is orthogonal to \(j\) and neighboring \(i\); applying the six inverse permutations to \(\alpha\) gives membership in \(R^+\setminus R_I^+\) exactly in the stated four cases. The Levi numerators are nonzero generically on the mirror since their value at the identity is a positive dimension. Write \(A_v\) for the pole coefficient of \(f_v\).

In the normal and tangential log frame put \(S=\operatorname{diag}(h,1,\ldots,1)\). Multiply the exposed Hessian on both sides by \(S\) and by the scalar \(h\). Regular vertex terms disappear at \(h=0\). A pole vertex contributes
\[
       U^v A_v M_v,\qquad
       M_v=\begin{pmatrix}2&-g^t\\-g&L\end{pmatrix},
\]
where \(g,L\) are the normalized first and second tangential derivatives of \(A_v\) with the shift \(m v\) included. Equivalently take derivatives of \(x'^{m v}A_v\) formally and divide by this expression. This formula follows immediately from the first two derivatives of \(1/h\). Each \(M_v\) is invertible generically by the calculation below.

The new determinant polytope is \(r\) times the trapezoid on \(23,32,21,31\). The edge \(23,32\), exposed by maximizing the first coordinate, is its long base. The primitive step is the root \(\alpha_j\), and the vertex difference has length \(a+b\) in these units. The short base has length \(a\). In the direction measuring second coordinate minus third coordinate the full width of the **original** hexagon is retained, as the extreme vertices were \(23,32\).

We will prove that the following edge polynomial is irreducible over the function field of the mirror:
\[
        \det\!\left(M_v+\frac{A_w}{A_v}\,
                      z^{a+b} M_w\right),\qquad
                   v=s_i\mu,\quad w=s_j s_i\mu.                    \tag{1}
\]
These are precisely the two vertices \(23,32\), and \(z=U^{-\alpha_j}\) is a primitive Laurent coordinate.

Here is why (1) suffices. Every phase factor with nonpoint polytope on the hexagon has positive width in the direction just used. Indeed all its possible edges are parallel to hexagon edges, none perpendicular to that direction. On reducing the product at the pole, after removing a scalar order in \(h\) from each factor, no such width can be lost, since widths add, can only decrease on reduction and the total stays unchanged. Every nonpoint summand of the resulting trapezoid reaches its long base with positive length. To see this, its edge displacements must close and are nonnegative fractions of the corresponding trapezoid edges. The two nonparallel legs therefore get the same fraction by their heights. The long base length equals the short one plus that fraction times the original length difference. If the long base length vanishes, every displacement vanishes.

By (1) exactly one phase factor thus owns all edges of this hexagon, once. All Weyl translates obey the same conclusion. At a vertex, the incident edges are obtained by the inactive parabolic from the two simple edges. Inactive simple reflections either fix a simple edge or connect it to its translate via a triangular face, with the same owner by closure of edge displacements. More explicitly all the translated edges are fully owned by a single factor individually since each is on a translated hexagon. Any triangle ties together the owners of its edges, and translating the whole incidence argument along words in the stabilizer ties all edges at the vertex. Connectivity now proves irreducibility and simple occurrence of the phase determinant.

## Reducing the pencil on the mirror

Work first with \(\det(M_v+uM_w)\) in its unpowered parameter. Put \(N=|R^+\setminus R_I^+|\). On the mirror take \(x'=\exp(\epsilon y)\), \(y\) tangential and generic. For each pole vertex \(d=l\mu\), project the \(N-1\) roots in \(l(R^+\setminus R_I^+)\) other than \(\alpha\) to the mirror, counting repetitions. Call this list \(B_d\). Its members span since the original roots span. No projected root is zero. Signs have no effect on the following derivatives. Put
\[
 g_d=-\sum_{\beta\in B_d}\frac{\beta}{\beta(y)},\qquad
 L_d=g_dg_d^t+\sum_{\beta\in B_d}\frac{\beta\beta^t}{\beta(y)^2},
 \qquad t_d=(l\tau)|_{\alpha=0}.
\]
The tangential expansion of \(x'^{m d}A_d\) begins with a nonzero constant times
\(\epsilon^{-(N-1)}\prod_{\beta\in B_d}\beta(y)^{-1}
(1+\epsilon t_d(y)+O(\epsilon^2))\).
Indeed take the residue in the full identity expansion. The simple pole factor removed in this way contributes no linear correction along its own mirror.

Scale the tangential rows and columns of \(M_d\) by \(\epsilon\). The first two terms are
\[
   M_d^0=\begin{pmatrix}2&-g_d^t\\ -g_d&L_d\end{pmatrix},\qquad
   M_d^1=\begin{pmatrix}0&-t_d^t\\-t_d&g_dt_d^t+t_d g_d^t\end{pmatrix}.
\]
Since \(g_d^t y=-(N-1)\) and \(L_d y=-N g_d\), the vector
\[
                     e=(1,-y/N)
\]
is taken by every \(M_d^0\) to \(((N+1)/N,0)\). Thus these matrices are invertible, using positivity of \(L_d\) on generic real inputs. In the frame consisting of \(e\) and the tangent space, their pencil reduces to the direct sum of
\[
                       \frac{N+1}{N}(1+u)
                 \quad\text{and}\quad L_v+u L_w.                   \tag{2}
\]

### Precise finite facts

The [chord checker](tools/check_wall_field_chord.py) gives the following facts for a choice of orientation and \(k_0\) on **every adjacent E pair**. The last section describes the verification. Points in the second and third tests can be taken over characteristic zero, with all listed denominators nonzero. For a tangential vector \(p\) put
\[
 Q_d(p)=-\left((\sum l_\beta)^3+
            3(\sum l_\beta)(\sum l_\beta^2)+2\sum l_\beta^3\right),
 \qquad l_\beta=\beta(p)/\beta(y),\quad \beta\in B_d.
\]
This is the normalized third derivative of the reciprocal product.

* \(\det(L_v+uL_w)\) has group \(S_{r-1}\) over \(k(y)\). At a generic root \(u\) with kernel \(p\), \(Q_v(p)+uQ_w(p)\ne0\).
* There is a point \(y_0\) where \(L_v,L_w\) are invertible and \(L_v-L_w\) has corank one, with kernel \(p\) such that
  \[
      p^tL_w p\ne0,\qquad Q_v(p)-Q_w(p)\ne0,\qquad
          \alpha_j\big(p+g_v(p)y_0\big)\ne0.                       \tag{3}
  \]
* There is a point \(y_1\) where \(L_w\) is invertible, \(L_v\) has corank one with kernel \(p\), and
  \[
                      p^tL_w p\ne0,\qquad Q_v(p)\ne0.             \tag{4}
  \]

## The first correction joins the two factors

If the unpowered pencil were reducible over \(k(x')\), the monic factors would specialize at the identity with the same degrees. Indeed scale tangentially as above, embed the mirror field in \(k(y)((\epsilon))\), and use integrality of monic factors over the power series valuation ring. The field embedding follows by independence of formal exponentials at distinct slopes. By (2) the only possible proper factorization includes a rational root reducing to \(-1\).

Consider \(y=y_0+s d\) with an independent generic direction \(d\). Work in two formal parameters \(\epsilon,s\), allowing algebraically closed constants containing \(d\). After the same scaling the matrices are regular in both parameters. The leading coefficient in \(u\) stays a unit by invertibility at \(y_0\). A rational root would therefore be a power series by normality of the two-variable series ring. On putting \(\epsilon=0\) it must still be \(-1\) identically in \(s\). To see this, expand first over the Laurent series field in \(s\). The independent \(d\) makes \(y\) generic there, so the original root reduces as before.

Use \(z=u+1\). At \(\epsilon=s=z=0\) the two kernel directions in (2) are \(e,(0,p)\). In the moving frame \(e(y)\) the off-diagonal entries between these two directions come in first order only from \(\epsilon\). The coefficient is
\[
 (0,p)^t(M_v^1-M_w^1)e
             =-\frac{1}{N}(t_v-t_w)\big(p+g_v(p)y_0\big).
\]
Indeed \(g_v(p)=g_w(p)\) by \(L_d y=-N g_d\). The difference \(t_v-t_w\) is a nonzero multiple of the restriction of \(\alpha_j\), since \(w=s_jv\) and the coefficient of \(m\) is \(a+b\). Thus (3) makes the coupling nonzero.

On the tangential kernel line the \(z\)-coefficient is \(p^tL_w p\) and the \(s\)-coefficient is nonzero by the second test in (3). For the latter assertion differentiate in direction \(p\) first. The derivative of the normalized Hessian paired with \(p,p\) is \(Q_d(p)-g_d(p)p^t L_d p\). Taking the difference cancels the latter terms. Hence the derivative is nonzero also for generic \(d\).

Eliminating the complementary invertible block does not affect the linear entries on the kernel block. Consequently the degree-two initial of the determinant is, up to a unit,
\[
        (c z+A\epsilon)(d_1z+d_2 s+B\epsilon)-C^2\epsilon^2,
               \qquad c=(N+1)/N,\qquad d_1d_2 C\ne0.
\]
This is a nonsingular ternary quadratic, by using its two linear factors before subtraction and \(\epsilon\) as independent coordinates. A series root with constant term zero in \(z\) would supply a linear root of this quadratic by its first-order term. This is impossible. The unpowered pencil is therefore irreducible.

### All powers of the parameter

At the point in (4), \(u=0\) is a simple root of (2). The same derivative computation shows that the determinant there has nonzero derivative also in some \(y\)-direction at fixed \(u=0\). Substitute \(y=y_1+s d\) with generic independent \(d\) again. The formal implicit function theorem gives a unique root \(u(\epsilon,s)\) reducing to zero at the origin, with nonzero linear \(s\)-derivative. The series \(u\) is thus itself a regular parameter together with \(\epsilon\).

Inside the fraction field of the two-variable series ring take the valuation along \(u=0\). On the field generated by the mirror coordinates and this root it gives an order of exactly one to the root. Both \(A_v,A_w\) have order zero there. Indeed each is a power of \(\epsilon\) times a unit at the two-variable origin by the choice of \(y_1\), and \(\epsilon\) remains a unit for the chosen valuation. The field substitutions are injective for the mirror coordinates by the same independent-direction argument, and the unpowered pencil is already irreducible. Therefore adjoining a solution to
\[
                         z^{a+b}=u A_v/A_w
\]
has degree exactly \(a+b\) over the root field by Eisenstein. This completes (1). Notice that taking a root of a general phase ratio without this valuation check could have split the edge.

### The cubic on the full phase factor

The first finite test proves that the cubic is nonzero on the kernel at a general point of the full phase divisor. Here are the specialization details. In the last tangential homogeneous limit take a simple residual root from (2) other than \(-1\), with kernel \((0,p)\). On it the scaled third derivative reduces exactly to the displayed combination of normalized tangential cubics up to a nonzero scalar. It is nonzero by the test. The root lifts first under the tangential identity deformation by simplicity. In the mirror limit the ratio is \(u\); the extra extraction in (1) is at a nonzero root and is also simple in characteristic zero. Lift next off the long edge to the trapezoid, off the mirror to the hexagon, and off the hexagonal face to the full phase divisor, each time by the ordinary implicit equation in an edge coordinate or its lifted transverse parameter. Scalar normalizations of the determinant are removed before lifting. At every step the scaled matrix has corank one at the chosen point by simplicity, so a nonzero adjugate column transports the kernel line. For the cubic use the same scalar used for the Hessian and the same row scaling in each of its three arguments, always as substitutions after differentiating. These cubics are regular at each limit. In particular \(h\) times the third derivative with every normal input scaled by \(h\) is regular at the mirror by the simple pole, and the tangential input scaling by \(\epsilon\) gives the normalized derivatives above. Thus identically zero on the full component is impossible.

## From phase irreducibility to paired-branch rigidity

Let \(n\) denote the kernel along the unrestricted phase divisor. For scalars \(b_v\in k\), suppose
\[
                       n^t\sum b_v U^v f_vG_v=0 .
\]
Then \(\operatorname{adj}(H)\sum b_v U^v f_vG_v\) vanishes there. Every coordinate is divisible by \(\det H\) over \(k(x)\). Its phase polytope lies in \(r\Delta\), precisely the polytope of the divisor equation. Newton additivity shows that each quotient is constant in \(U\). Multiplying by \(H\) and comparing coefficients gives the same vector \(b_v C_v^{-1}G_v\) for every vertex. The inverse-gradient independence from the beginning forces it to be zero. Thus every \(b_v=0\). Taking all coefficients one shows \(n^t F\ne0\). Taking \(b_v=\langle q,v\rangle\) proves that \(n^t D_{U,q}F=0\) forces \(q=0\).

We detail the remaining application of the [two-label descent argument](WALL_FIELD_TWO.md). Strict weights already have the [strict result](STRICT_EXCEPTIONAL_MONODROMY.md). For wall weights the [geometry theorem](WALL_GEOMETRY.md) excludes all actual binomial primes. Clear the root denominators and remove the vertical content before the power substitution. Its specialized width is bounded with multiplicity. Every actual prime from the remaining factor has unrestricted closure equal to the phase divisor by the [log tangent argument](WALL_FIELD_PHASE.md), applied along any offending sequence. No additional vertical relation can hold. The corank, cubic and normal tests just proved give actual simple folds on nonconical branches.

For any co-ramified inverse, the joint comparison of conormal differentials now forces both projections of the minimal coset to be finite, even if the competing divisor was not selected. There is just one growth variable, so comparison of powers gives the rational tangent graph \(\operatorname{diag}(B,B)\) as in the fundamental proof. On a common finite cover the lifted joint divisor has positive phase width. Every such factor above our irreducible phase equation has polytope homothetic, up to translation, to \(\Delta\). Indeed on the product cover the finite deck translations permute these factors transitively, so their polytopes agree up to translation and add to the full one. Consequently
\[
                               B^*\Delta=c\Delta,\qquad c>0.
\]

Take any edge initial on the common lifted divisor. The leading target is nonzero there on either side, since the two endpoint \(G\)'s on each edge are independent. One can also see this directly in the full identity limit. For any ordinary edge the two normalized leading gradients are
\(-\sum_{\beta\in R_v}\beta/\beta(y)\) and the corresponding sum for the reflected vertex, with \(R_v=l(R^+\setminus R_I^+)\) for \(v=l\mu\). Both pair to \(-N\) with \(y\), so proportionality would mean equality of their root hyperplane sets. If these sets differ, independence follows. When the sets coincide, take the next correction. In this case the two \(f\)'s need not agree, but their first corrections differ by a nonzero multiple of the edge root, with coefficient growing in \(m\). The common leading gradient is not everywhere parallel to that root since the reciprocal forms have poles on a spanning root list. This again gives independence. For precision in taking an edge initial even at a multiple leading root, use a primitive edge variable and generic complementary units after scaling. The leading polynomial of the chosen factor is nonconstant up to units with a nonzero root. That root lifts over a fractional power series field, possibly with splitting. Indeed the scaled polynomial has some unit coefficient, and its specialization at any finite nonzero root lifts by formal preparation and algebraic closure. No kernel limit is needed in this comparison.

Since the edge support maximum is positive, equality of leading orders gives \(c=1\). The edge directions give the root lines. More precisely \(B^*\) permutes the finite set of edge displacement vectors, which is \(aR\cup bR\). Their outer products sum to a scalar matrix so \(B^*\) is orthogonal and preserves the roots and the weight lattice. The coset thus gives a translated monomial graph on the original tori. Compare the two targets there. Their difference has phase polytope contained in \(\Delta\) and vanishes on the irreducible full phase determinant having polytope \(r\Delta\). This forces identity, since \(r>1\). The power substitution transfers that identity to a genuine deck operation on actual indices, as in the earlier proofs.

All selected actual primes therefore give single packet transpositions, and the omitted determinant product has bounded width with multiplicities also on the effective torus. The [adjunction obstruction](WALL_ADJUNCTION.md) yields symmetric packet monodromy on the proposed proportional sequence. This excludes any infinite failure set there and finishes the theorem.

## Arithmetic and reproduction

Run

~~~sh
python tools/check_wall_field_chord.py
~~~

The script considers the 18 adjacent pairs across the three E diagrams, in Bourbaki numbering. It gives the orientation \(i,j\), inactive neighbor \(k_0\) and trial numbers finding the required witnesses over the prime field of order 257. Projecting to the tangent space just omits simple-root coordinate \(k_0\). Signs of projected roots cancel throughout these tests. Poles are rejected. All the details depend only on these finite root lists.

For the first test it exhibits squarefree full-degree reductions with the three cycle types used in the [two-label check](WALL_FIELD_TWO.md), now in degree \(r-1\). This proves symmetric arithmetic group by specialization of the finite etale ordering cover. Opposite Frobenius signs at the same prime prove nonsquare discriminant over algebraically closed constants by the same ratio argument. Normality gives the symmetric geometric group since \(r-1\ge5\). The linear factor witness tests a kernel column from the adjugate at a simple root, with the cubic nonzero. Thus the generic cubic does not vanish. Otherwise the adjugate identities would be divisible by the monic pencil and this would survive good reduction. Since the pencil is irreducible, this applies to all its generic roots.

For the crossing and zero tests the checker works directly at modular determinant zeros, verifying all the inequalities of (3) and (4). The nonzero adjugate gives corank one. In both cases the indicated cubic derivative proves that the determinant hypersurface is smooth in the \(y\)-variables at the modular point, by the derivative computation in the proof. Hold the other coordinates at integral lifts and use a simple one-variable root lift to characteristic zero, after clearing only denominators that are units. For example Hensel lifting gives an algebraic root since the equation is a nonzero polynomial over the rationals. The checked inequalities persist, so the needed points exist over algebraically closed constants of characteristic zero. In particular no characteristic-zero rank assertion here rests solely on the existence of a singular point modulo a prime.

This argument uses adjacency to produce the hexagon and the exposing pole. For a longer path the corresponding face is a higher-dimensional orbit polytope. Direct use of its ordinary edges can meet genuinely repeated leading eigenvalues. The argument here does not remove the proportional-growth exception in that setting.

