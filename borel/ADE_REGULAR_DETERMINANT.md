# The critical determinant of every regular highest weight in A, D and E

Let \(R\) be an irreducible simply laced root system of rank \(r\ge3\). Work over \(\mathbb C\) on the maximal torus of the simply connected group. Let \(\lambda\) be **any strictly dominant integral highest weight**. Put
\[
 P_i=\langle\lambda+\rho,\alpha_i^\vee\rangle\ge2,\qquad
 m=\gcd_i P_i,\qquad
 \Phi=\chi_\lambda,\qquad
 \Theta=\chi_{(m-1)\rho}
       =t^{(m-1)\rho}\prod_{\beta>0}S_{m-1}(t^{-\beta}),
\quad S_l(z)=\sum_{j=0}^l z^j .
\]
In particular \(\Theta=1\) for \(m=1\). Write \(D\) for logarithmic differentiation.

**Theorem (project deduction).** Up to Laurent units,
\[
                         \det D^2\Phi=\Theta^{r-2} K
\]
where \(K\) is reduced irreducible. The residual component is reduced irreducible even after any connected finite torus cover of the effective torus. All the components removed in \(\Theta\) have gradient image contained in root lines.

The [Springer–Cayley map](https://arxiv.org/abs/math/0109066) restricts up to scalar to \(F=D\Phi\) by the [weight formula](https://arxiv.org/abs/1701.01538). The theorem reduces the effective ordered monodromy problem for these representations to **separating one nonconical fold branch**. More precisely, if a general point of one such branch has just one effective orbit of ordinary folds under the deck transformations, the group is symmetric except in the case paired by central twisted inversion, where it gives all permutations of the pairs with even total flips. Indeed divisorial escape is [conical](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md), and the theorem gives no other nonconical branch. Apply the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) as for [stretched rows](STRETCHED_ROW_DETERMINANT.md). This note proves the determinant statement and leaves fold separation as a distinct requirement. Even without separation, the [double-transitivity result](DOUBLE_TRANSITIVITY_THEOREM.md), [alternating-group bound](REGULAR_ALTERNATING_THEOREM.md) and [lift and sign test](REGULAR_LIFT_AND_SIGN.md) use the theorem below to give a terminating group decision for strictly dominant weights. A [double-bond extension](BC_EDGE_GCD_DETERMINANT.md) covers further types under explicit gcd hypotheses.

## Background for the proof

For rank three use the [regular A3 proof](A3_REGULAR_DETERMINANT.md). Take \(r\ge4\) below. The proof uses four local results already established in this project. We recall the inputs carefully.

1. The vertex, edge and winding arguments of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md), as restated for the [independent-support theorem](STRETCHED_ADE_DETERMINANT.md), use only positivity of the labels for this reduction. Put \(x_i=t^{-\alpha_i}\), \(f=\Phi/t^\lambda\), and let \(a_i>0\) be the coefficients of \(\lambda\) in simple roots. By the Weyl formula \(\Phi=\Theta\chi_{(\lambda+\rho)/m-\rho}(t^m)\). On each simple string divisor the log gradient is in the corresponding root line. Its derivative has rank at most two there, proving the asserted divisibility. The normalized quotient after removing monomials is polynomial with vertex initial form \(\sum_i a_i^2\prod_{j\ne i}x_j\) up to scalar. This gives a distinguished factor, shared by all chambers and occurring once.
2. Let \(A\) be the product of **all** further factors with multiplicity in the root-coordinate ring, normalized to be polynomial with constant term one. It is stable up to a Laurent unit under every Weyl element. Any nonconstant \(A\) must have a nonzero root along some edge. This follows also from its exponent polytope, described below. Ruling out \(A\ne1\) proves the theorem since the smooth winding loops of the vertex argument prove irreducibility on all connected covers. At edge \(i\) use \(x=x_i\), \(y_j=x_j\) for \(j\ne i\), and
   \[
     L_j(x)=1+x\ \ (j\sim i),\qquad L_j(x)=1\ \ (j\not\sim i).
   \]
   The leading transverse layers of \(f\) are \(S_{P_i-1}(1+\sum L_j y_j)\). The edge determinant formula and its exclusion of off-unit central curvature roots leave only
   * genuine string zeros \(\zeta^{P_i}=1,\ \zeta^m\ne1\), and
   * the shared first-layer root \(-1\) when at least two neighbors occur.

   The shared root is already excluded if it is not genuine. Indeed the entire **unit** test of the [adjacent-gcd proof](ADE_EDGE_GCD_DETERMINANT.md) applies with no adjacent gcd assumption. For odd \(P_i\) it allowed both values of the pure square coefficient, including a neighbor of shifted label two. For even \(P_i\) with a nongenuine root, \(m\) is even, precisely as required for its displacement and three-neighbor tests. Its exceptional \(D_4\) test concerns exactly shifted labels \((2,4,2,2)\), already covered by that theorem. Consequently every root of \(A\) on every edge must be genuine.
3. At a genuine zero put
   \[
           w=f,\qquad x=\zeta\exp X(w,y),\qquad X_0(y)=X(0,y).
   \]
   These are analytic coordinates since the edge root is simple. Let \(N\) be the normalized Weyl numerator. The Weyl denominator and normalized \(\Theta\) are units here. The displacement \(X_0\) is determined by \(N=0\). We use the **path identity** (1)–(2) of the independent-support proof, valid for arbitrary strictly positive labels. In particular, for
   \[
            U_j=\prod_{l\ {\rm on\ the\ path}\ i\to j,\ l\ne i}y_l^{P_l},
   \]
   every term of \(X_0\) involving \(j\) is divisible by \(U_j\), and
   \[
                     [U_j]X_0=(\zeta^{P_v}-1)/P_i,                  \tag{1}
   \]
   where \(v\) is the first node of that path after \(i\). No positive exponent in a transverse position \(j\) equals \(P_j+1\), by the reduced-word argument in the adjacent-gcd proof.
4. The sheared log frame in the row proof gives successive determinant tests from the leading angular log Hessians of \(X_0\). We apply this below after establishing their orders. The point requiring a different argument from the adjacent-gcd proof is that (1) can now vanish on a whole arm, so its old path costs cannot simply be used.

## Restricting to a face

Here is a common observation used several times. Take a subset \(I\) of the nodes and retain only these variables. On that face the normalized character \(f_I\) is the normalized character of the indicated subsystem, by the Weyl formula. Put \(J=I^c\ne\varnothing\). For \(j\in J\) write \(L_j^I\) for the coefficient of \(x_j\) in the transverse expansion divided by \(f_I\). It is the sum of the root monomials with coefficient one at \(j\), no other transverse positions, with \(x_j\) factored out. This follows from the Weyl denominator since all positive shifted deficits at \(j\) are at least two.

The restriction \(A_I\) divides, for every \(s\in J\), the following expression at points with nonzero retained coordinates, up to units:
\[
   \frac{f_I^r}{\Theta_I^{\,r-2}}\,
       \det\big(D_I^2\log f_I\big)
                        \prod_{j\in J\setminus\{s\}}L_j^I .          \tag{2}
\]
Here \(\Theta_I\) is normalized on the face, and rational expressions use their canceled values where defined. Indeed this is the coefficient of \(\prod_{j\in J\setminus\{s\}}x_j\) in the full normalized residual determinant up to a nonzero constant, including the missing squared height \(a_s^2\). Use the log Hessian plus gradient square decomposition, with a zero missing row and column in the log Hessian. Each other transverse direction then contributes its first-layer diagonal. Every determinant monomial uses at least \(r-1\) variables by independent columns, also after string division. Hence its order in the transverse ideal is at least \(|J|-1\), and this is true of its distinguished factor since \(A_I\ne0\) identically. This proves divisibility by \(A_I\).

For two adjacent retained variables \(x,y\), the layers from another neighbor of the first position are \(1+x+xy\), and of the second \(1+y+xy\), with all others one. For a three-node chain they are similarly the normalized elementary symmetric functions in four vector letters corresponding to the attachment position, if attached. Indeed these root lists are single-bond intervals for an attachment at an end. At the middle of a three-node chain the six terms are those of the middle fundamental weight, also obtained directly from \(D_4\).

We also recall the Newton polygon description. Translating the exponent polytope of \(A\) by its barycenter gives a Weyl invariant polytope in weight space. There is a unique maximizing vertex throughout the open dominant chamber since only the constant monomial has zero deficit. Every vertex is thus in its Weyl orbit. Its Dynkin labels are the degrees of \(A\) on the corresponding edges by reflection. A face retaining only \(I\) is the hull of the orbit by that parabolic Weyl group, since the maximizing chambers on the corresponding wall intersection are exactly the incident ones. These observations do not assume irreducibility of \(A\).

## Nonreal edge roots propagate

Fix a candidate root \(\zeta\ne-1\), hence nonreal. For this proof call a node **blue** if \(\zeta^{P_i}=1\), **red** otherwise. Both colors occur by genuineness. We claim the root of \(A\) propagates with unchanged multiplicity throughout its connected blue component.

Indeed take an adjacent blue position with variable \(y\). On this A2 face the character has the exact factor \(x-\zeta\), by the Weyl numerator or the common stretch on the two nodes. The root is simple locally. Consequently the two-variable log Hessian determinant has pole order at most two on this factor, since the pole is confined to one entry. Expression (2), after division by \(y\), is analytic near \((\zeta,0)\) and divisible by \((x-\zeta)^{r-2}\). To see both assertions, one may first work at general \(y\), then use the analytic transverse determinant coefficient and its divisibility by \(y\). Also \(A_I\) still divides after dividing by \(y\), since it is not identically zero on the edge.

At \(y=0\) this expression has order **exactly** \(r-2\) in \(x-\zeta\), by the ordinary edge determinant coefficient. The central curvature numerator does not vanish at the simple string root, and no first layer vanishes. Thus the remaining factor is a local unit. It follows that the edge multiplicity of \(A\) is precisely the multiplicity of the exact binomial \(x-\zeta\) on this face. One can read this by local unique factorization and restriction to \(x=\zeta\) at general nearby \(y\). Weyl symmetry of \(A_I\) exchanges this with \(y-\zeta\), since some A2 Weyl element sends the first simple root to the second. The same reasoning at that edge proves the claim.

Choose now a red neighbor of this entire blue component with **minimum shifted label \(h\)** among all its red neighbors. Use the adjacent blue node as the center \(i\) of our edge test. The propagated root is still present there. The minimum taken over the whole frontier is essential.

## Delayed path costs at this edge

For a transverse position \(j\), retain \(v\) for the first node on its path after \(i\). Set
\[
 s_j=\begin{cases}
       \deg U_j,&v\text{ red},\\
       h+\deg U_j,&v\text{ blue}.
     \end{cases}
 \qquad
 T_0=\sum_{k\sim i,\ P_k=h,\ k\ {\rm red}} y_k^h .
\]
The following is the main new local assertion.

* Every term of \(X_0\) involving \(j\) has degree at least \(s_j\).
* Their part at degree \(s_j\) is \(U_j C_j\). On a red first arm use \(C_j=(\zeta^{P_v}-1)/P_i\). On a blue first arm use
  \[
    C_j=\frac{P_v(\zeta^h-1)}{P_i^2}\,T_0+\eta_j y_v^h,             \tag{3}
  \]
  where \(\eta_j\) is some constant, **zero unless** the path continues from \(v\) through an immediately following red node of label \(h\). We will not need its value.
* Thus each leading polynomial is nonzero, uses only earlier-cost variables besides \(j\), and has exact exponent \(P_j\) in that new position.

For a red first arm these facts are already (1). To prove them for the other arms we first give a lower bound using the full numerator.

### A chain forced by failure of reflection cancellation

Pair terms indexed by \(\sigma,s_i\sigma\) in \(N(\zeta,y)\). They cancel unless
\[
                 \zeta^{\langle\lambda+\rho,\sigma^{-1}\alpha_i^\vee\rangle}\ne1 .
\]
Thus the support of \(\sigma^{-1}\alpha_i\) must include a red position, since we are simply laced. In a reduced reflection word for \(\sigma\), with actions read in time order on \(\lambda+\rho\), there is an ordered subsequence
\[
                     v_t,\ v_{t-1},\ldots,v_1
\]
on the path \(i=v_0,v_1,\ldots,v_t=k\) to some first red node \(k\). Indeed read the word backwards acting on \(\alpha_i\). The first introduction of any new position into the support requires a neighbor already present, by the reflection formula. Thus the first appearances on the unique path to the red position occur in outward order. Stop at the first red node of that path. In particular \(P_k\ge h\).

In the original deficit of \(\sigma\), the exponent at \(v_b\) must be at least
\[
                         \sum_{l=b}^t P_{v_l}\qquad(1\le b\le t).  \tag{4}
\]
For precision, use the first occurrence of \(v_t\), then greedily the next occurrence of each predecessor. Such choices are possible by the subsequence just proved. Deficits never decrease along the reduced word. At a reflection in position \(u\), its deficit changes from \(d_u\) to
\[
                          P_u-d_u+\sum_{j\sim u} d_j.
\]
The first chosen step at \(v_t\) gives at least \(P_{v_t}\) plus the then-current deficit at \(v_{t-1}\). This latter offset is unchanged until its chosen reflection, so it cancels the negative old term there. Induction gives the bound at each chosen step with the corresponding next predecessor offset still available, proving (4).

Therefore \(N(\zeta,y)\) belongs to the monomial ideal generated by the products imposed by (4), for all first-red paths. So does \(X_0\), since the derivative in the free edge variable is a unit. Combine this with the earlier divisibility by \(U_j\) of each term using \(j\). If the first step toward \(j\) is blue, a chosen first-red path on another arm costs at least \(h\) additional degree, with equality only for one immediate minimum red neighbor. A first-red path on this same arm adds at least \(P_k\) at \(v\) by (4). Equality in the total additional cost can occur only when \(P_k=h\), \(k\) immediately follows \(v\), and \(k\) itself is on the path to \(j\). This proves the lower bound and the asserted list of possible monomials.

### Noncancellation of the mixed terms

Let \(k\) be an immediate minimum red neighbor and \(v\) the blue first step to \(j\). To find the coefficient of \(y_k^h U_j\), use the squarefree log independence-polynomial identity of the linked path proof with variables \(y_l^{P_l}\). The equation there is \(P_i X_0\) equal to the unscaled log independence polynomial minus the one scaling the first variables by \(x^{P_v}\), with \(x=\zeta\exp X_0\). Both polynomials split additively over the arms, so no explicit term uses both arms. On the blue arm, the term for the full path has coefficient
\[
                   x^{P_v}-1=P_v X_0+O(X_0^2).
\]
Inserting the coefficient \((\zeta^h-1)/P_i\) of \(y_k^h\) gives (3) after division by \(P_i\). No other term contributes. A shorter explicit blue-arm path could not reach \(j\) by an implicit correction without repeating its first position. An explicit term from the red arm would need a pure blue-arm correction at \(U_j\) or a submonomial using \(j\), already excluded by the cost bound. The same reasoning excludes higher powers of the displacement. This proves (3) and the local assertion.

## The determinant at the delayed costs

Put \(y=\epsilon Y,\ D_j=L_j(\zeta)Y_j,\ B_*=(x\partial_x f)(\zeta,0)\ne0\), and
\[
                   M_j=B_*P_j^2 U_j(Y) C_j(Y).
\]
Every \(D_j\) is nonzero for general directions here. At an attained cost \(s\) let \(T=\{j:s_j\ge s\}\) and \(S=\{j:s_j=s\}\). For \(|T|\ge2\), take \(w=\epsilon^{s-1}Z\). The ordinary test of the independent-support proof now applies at these new costs. The limiting polynomial, up to scalar and parameter power after earlier pivots, is
\[
        \sum_{j\in T} a_j^2 \prod_{l\in T,\ l\ne j}
                           (ZD_l-\mathbf1_{l\in S}M_l).              \tag{5}
\]
Indeed in that frame the angular block after shear is \(-B X_0''+wT_*\), with \(B\to B_*\). On the height hyperplane \(T_*/\epsilon\) tends to the restriction of \(\operatorname{diag}(D_j)\). By (3) every leading angular Hessian block on the still uneliminated positions is diagonal at its cost, since each term involving a new position uses no other new or later one, and its log derivative twice there multiplies by \(P_j^2\). The earlier mixed entries have at least the cost of the later position, capped at the present cost. The pivot estimates thus apply exactly as before, and the remaining mixed column tends to a nonzero multiple of the tail heights. Expanding by it gives (5). In particular a simple nonzero root of (5) gives an actual small determinant root at that order with that leading coefficient.

After removing the edge power \(\epsilon^{r-2}\), there are exactly \(r-2\) small determinant roots by the edge formula and preparation in \(w\). We show (5) finds all of them and excludes any factor through this edge root. As before such a factor selects a nonempty subset of the roots by its own monic preparation. At the earliest selected cost, the selected leading roots must form a polynomial over the rational direction field by scaling this prepared equation and dropping zero roots. Also every coefficient in \(\epsilon\) of the sum of the selected roots must be a polynomial in directions.

### Nonfinal costs

Put \(p_j=M_j/D_j,\ b_j=a_j^2/D_j,\ W=\sum_{j\in T\setminus S}b_j\). When \(T\setminus S\ne\varnothing\), after dropping zero roots (5) becomes
\[
          W\prod_{j\in S}(Z-p_j)
           +Z\sum_{j\in S} b_j\prod_{l\in S,\ l\ne j}(Z-p_l).
\]
The \(p_j\) are distinct since each uses a positive power of its own arriving direction, with coefficients depending only on earlier ones. The equation is primitive linear in \(W\) and hence irreducible of degree \(|S|\) over the direction field, since \(W\) can replace a later free variable rationally. Thus it supplies simple nonzero roots that could only be selected together. Their sum has a pole at \(W+\sum_{j\in S}b_j=0\), occurring with all directions nonzero, provided
\[
                         \sum_{j\in S} b_j p_j\ne0 .                \tag{6}
\]

Here are the noncancellation details. Each term with \(P_j>2\) has its own new variable. Suppose all \(P_j=2\). No arrival is then a blue first neighbor since \(\zeta\ne\pm1\). Among terms on red first arms, each uses its preceding path monomial. Equal preceding paths give terms with the same phase by the common first step, or by the equal labels of two immediate red steps. These terms use no blue first variable. Each term on a blue first arm does use the blue first variable. In (3) retain the terms involving \(T_0\). They cannot cancel with the remaining pure arm terms, which use no immediate minimum red variable. For each preceding path their coefficients again have the same phase. All these comparisons include the squared layer denominators, equal whenever the preceding paths agree. This proves (6), excluding selection here.

### Final cost with three positions

The final positions are leaves. With a single leaf no new root is needed. With three, use the quadratic
\[
                         \sum_{j=1}^3 b_j\prod_{l\ne j}(Z-p_l).
\]
The local discriminant proof in the independent-support note applies since all earlier coefficients are independent of the leaf variables. Namely put the third leaf at zero after dividing by \(b_3\), equalize \(p_1,p_2\) at nonzero coordinates, and move the first and third variables. The initial discriminant is a product of two distinct linear forms, so the quadratic is irreducible. Its two roots are nonzero generically. For example after dividing by \(b_3\) at the third leaf zero its constant term is \(p_1 p_2\ne0\).

Their sum has a pole on \(\sum b_j=0\). If some \(P_j>2\), let its direction go to infinity on that hypersurface, keeping another direction fixed and the third bounded away from zero and infinity. Then \(b_jp_j\) is unbounded while the other two terms stay bounded. If all \(P_j=2\), the numerator there is nonzero by (6), since that noncancellation argument did not need a later position and now uses no final variables. This excludes the triple case.

### Final pair. Locating a possible cancellation

Denote the two final leaves by \(y,z\) locally, with direction variables \(Y,Z'\), heights \(a,b\), layer constants \(L_y,L_z\) evaluated at \(\zeta\). The unique new root is
\[
             R_0=\frac{b^2 M_y+a^2 M_z}{b^2 L_y Y+a^2 L_z Z'} .
\]
A pole excludes it unless the numerator vanishes identically on the denominator line. Since each \(M\) uses only the indicated leaf variable apart from earlier directions, this requires a common leaf label \(t=P_y=P_z\). Write
\[
             M_y=C Y^t,\qquad M_z=C'(Z')^t,\qquad
             q=-a^2 L_z/(b^2 L_y).
\]
The cancellation condition is
\[
                           b^2 C q^t+a^2 C'=0.                     \tag{7}
\]

When both leaves are immediate they are exchanged by diagram symmetry, so they have equal heights and their earlier coefficients agree. When neither is immediate we need no condition beyond (7). There is one qualification if just \(z\) is immediate. Then it must be blue for (7) to hold. Indeed the coefficient for an immediate red step is constant while that of the other leaf has positive degree in earlier directions. The immediate blue coefficient is proportional to \(T_0\). By (3) and the path monomial, the other coefficient can be proportional to \(T_0\) only for a path of length two through the **unique** immediate minimum red position. A longer path contributes a further earlier variable, and a blue first arm contributes its own blue variable. Consequently
\[
                C'/C=t/P_i>0,\qquad \zeta^t=1 .
\]
It follows from (7) that \(|1+\zeta|^t\) is rational. Hence \(2+\zeta+\zeta^{-1}=|1+\zeta|^2\) is rational too, since all its conjugates are positive with the same \(t\)-th power. The only nonreal possibilities have order \(3,4,6\). In order three \((-(1+\zeta))^t=1\), impossible in (7). In orders four and six we have
\[
                         \frac{1+\zeta^2}{(1+\zeta)^2}\ge0 .        \tag{8}
\]

### Final pair. The next term has a pole

We give the next-order check to cover all these possibilities, including gaps of one and earlier pivots which are not monomials. Put
\[
 g_j=\begin{cases}
          (1+\zeta^2)/2 &\text{for an immediate leaf},\\
          1/2 &\text{otherwise}.
      \end{cases}
\]
In the immediate case where the leaf label is two the pure log coefficient may differ from this expression. **No cancellation under consideration needs that case** for an immediate leaf. If both are immediate, (7) with identical labels and heights needs odd \(t\). If only one is immediate, \(t\) is divisible by four or six by the preceding argument. For a nonimmediate leaf of label two the direct cancellation test below makes this coefficient unnecessary.

First suppose \(t\ge3\). Let \(N_0=b^2 C Y^t+a^2 C'(Z')^t,\ D_0=b^2L_y Y+a^2L_z Z'\), so \(R_0=N_0/D_0\). The relative next coefficient of the root must divide by \(D_0\) again. Evaluate its numerator on \(Y=qZ'\). The part of degree \(t+1\) in \(Z'\), with earlier variables fixed, is that of \(N_1-R_0 D_1\), where
\[
 \begin{aligned}
 N_1&=-2b L_z Z' C Y^t-2a L_y Y C'(Z')^t,\\
 D_1&=4b^2g_y Y^2+4a^2g_z(Z')^2
                   -2(a+b)L_y L_z Y Z'.
 \end{aligned}                                                     \tag{9}
\]
Here \(R_0\) on the line means its polynomial continuation there if (7) holds, namely \(C t q^{t-1}(Z')^{t-1}/L_y\).

We justify the degree comparison. Use the last-pair proof of the [adjacent-gcd note](ADE_EDGE_GCD_DETERMINANT.md), with the following details allowing (3). On the final leaves the mixed column after shear is proportional to \((a-\epsilon L_yY,b-\epsilon L_z Z')\) through order one. The projected leaf equation contracts the implicit log Hessian and the log Hessian of \(B=x\partial_x f\) against the perpendicular. At relative order one the leaf terms of degree two in \(\log B\) are the regular denominator contributions, since the labels exceed two. A possible \(YZ'\) term from both leaves being immediate is killed by the height difference being zero. A term involving an earlier direction gives leaf degree at most one here. This explains \(D_1\). From the leading path terms, the mixed-column correction gives \(N_1\). Terms one order higher in \(X_0\) contribute no leaf degree \(t+1\). There is no exponent \(t+1\) in either leaf, and terms using both have degree at least \(2t\). A common unit multiplying the leading numerator does not matter on the denominator line.

More explicitly, first pivot on the first direction and last leaf in the sheared frame of the row proof. This is a unit two-by-two pivot. Represent angular directions perpendicular to the actual mixed column by adjusting the last leaf. The pivot correction to this restricted block uses two factors from the angular last-leaf row, hence is \(O(\epsilon^{2s})\) since that row is \(O(\epsilon^s)\). Here \(s\ge3\). Thus through the required order the scalar leaf restriction uses the same contraction as in (9), with the \(w=0\) formula for the sheared perturbation, since \(w=O(\epsilon^2)\). Earlier pivots remain valid after this basis choice since their costs are below \(s\). The inverse of the earlier block has order at worst \(\epsilon^{1-s}\), from the successive invertible leading diagonals. The leading inverse coefficients have no poles in leaf variables, since all earlier leading pivots are independent of them. At (7) on the line, a mixed entry between the remaining leaf direction and any earlier direction is \(O(\epsilon^s)\) with degree at least \(t\) in \(Z'\) at that order. Indeed the implicit part needs a leaf power \(t\), and the perturbation there is \(R_0\) of degree \(t-1\) times the diagonal first-layer pairing with the leaf direction, of degree one. Terms removed by restriction vanish on the height hyperplane. Thus even if an earlier gap is one its Schur correction has leaf degree at least \(2t\) in order \(s+1\). This proves the comparison.

For two immediate leaves (9) is the symmetric calculation in the adjacent-gcd proof. Its vanishing would give
\[
                   \operatorname{Re}\zeta=-(t-1)/(t b+t-1),
\]
impossible since twice this number is strictly between \(-1\) and zero and must be an algebraic integer.

In the other cases label the nonimmediate leaf \(y\). Put \(L=L_z\), so \(L_y=1\). By (7), after dividing by \(2 C q^{t-1}\), the tested coefficient becomes
\[
             b q(-L+b q/a)
                  -t\left(2 b^2 g_y q^2+2a^2g_z-(a+b)Lq\right).
                                                                    \tag{10}
\]
Divide by \(L^2\). This is strictly negative since \(q/L<0,\ 2g_y=1,\ g_z/L^2\ge0\) by (8) or nonimmediacy, and \(t>1/a\) by \(2a=a_{\rm parent}+t-1\). Thus the next coefficient has a genuine pole.

Finally suppose \(t=2\). Only nonimmediate leaves could still be in question. In fact (7) cannot then hold. If both paths have red first steps, proportional preceding monomials require the same parent, and their coefficients agree. If just one has blue first step, the factor from that blue arm cannot occur in the other. If both have blue first steps, compare the terms involving \(T_0\) in (3). Proportionality again requires the same preceding path and the ratio is positive there. Since \(L_y=L_z=1\), (7) is impossible. This avoids using any next log coefficient at a shifted-two leaf.

Counting one simple nonzero root per new position except for one fewer at the final cost, all \(r-2\) small roots are exhausted. The tests exclude every earliest selection. We have proved that **no nonreal edge root of \(A\) exists**, without any restriction on adjacent gcds.

## The only possible root is now \(-1\)

Assume \(A\ne1\). Let \(l_i\) be its edge degrees. Then its edge polynomials are \((1+x_i)^{l_i}\). Every positive \(l_i\) requires \(P_i\) even and \(m\) odd by genuineness. Thus the positive-degree set is nonempty and proper, since at least one shifted label is odd. Also \(A\) has equal coefficients one at all its chamber vertices. Each simple reflection transforms \(A\) by a monomial with scalar one, by comparing the two endpoint coefficients on that edge, or the fixed coefficient for degree zero.

Fix a positive-degree position \(i\). Write \(p=1,2,3\) for its number of neighbors. For each neighbor \(j\) put
\[
 b_j=\begin{cases}
        -2/P_i,&P_j=2,\\
         1,&P_j>2,
      \end{cases}
 \quad c_j=4b_j+2,\qquad d_j=\mathbf1_{P_j=3}\,18/P_i .
\]
Write \(Y\) locally for the neighbor directions in \(y=\epsilon Y\), and \(a\) for their heights. Use \(D_0=P_i/2\), and let
\[
 w=f=D_0\epsilon Z,\qquad S=\sum_{j\sim i}Y_j.
\]
To first order \(\epsilon Z=x+1\). In fact the first-layer formula gives \(f=D_0(x+1)+O((x+1,y)^2)\).

### Possible linear motions

All \(l_i\) prepared roots of \(A\) move at most on the linear scale, in the sense that their orders of displacement in \(\epsilon\) are at least one for general directions. Their limiting polynomial in \(Z\) is monic with polynomial coefficients in all directions, homogeneous of degree \(l_i\) with \(Z,Y\) given degree one. Its part after dropping zero roots divides
\[
 H(Z,Y)=a^t\operatorname{adj}
     \left(\operatorname{diag}
       (Y_j[Z^2+Z(c_jY_j-S)-d_jY_j^2])-ZYY^t\right)a .            \tag{11}
\]
In particular a terminal position has no nonzero linear motion, since the adjugate of a one-by-one matrix is one. These assertions allow actual roots of fractional order after the linear scale.

We verify this adaptation of the shared-layer calculation from the independent-support proof. The first displacement \(X_0\) now starts no earlier than degree three. Indeed an immediate exponent two gives zero in (1), an exponent three gives \(-2/P_i\), and a longer path costs at least four. For a neighbor of shifted label two, the angular term at exponent two in the shifted numerator is exactly
\[
                             -(1-x^{P_i+2})y_j^2 .
\]
Relative to the edge numerator \(1-x^{P_i}\) this contributes the regular coefficient \(-(1+2/P_i)\) at \(x=-1\). Thus the corresponding regular log coefficient from numerator and denominator is \(b_j\) as stated, and is never zero. More explicitly the neighbor terms needed in \(X=\log(x/(-1))\) through order three are
\[
 (w/D_0)^2\sum_j y_j+
 (w/D_0)\left(\sum_j b_j y_j^2-\sum_{j<k}y_jy_k\right)
                    -D_0^{-1}\sum_{P_j=3}y_j^3 .
\]
As in the linked proof, numerator terms have no exponent one. The denominator interval terms mixing one neighbor and one further position at degree two cancel at \(x=-1\). These facts justify the expansion with any nonneighbor labels, including two.

The same two-by-two unit pivot on the first direction and one neighboring direction leaves \(p-1\) null directions on the neighbor height hyperplane. Their leading order-three block is the angular log Hessian of the last display there up to scalar. Cross terms with the remaining \(r-1-p\) directions are of order at least three, and on these remaining directions there is an order-two diagonal with entries proportional to \(Z\) times their free directions. Indeed the estimates of the linked proof use only vanishing first layers, \(X_0=O(\epsilon^3)\), and the displayed terms on neighbor directions. Thus (11) multiplied by \(Z^{r-1-p}\) is the limiting determinant up to a nonzero scalar independent of \(Z\). This includes \(p=1\) with no null directions. The extracted order beyond the common edge power \(r-2\) is
\[
              2(r-1-p)+3(p-1)-(r-2)=r+p-3,
\]
the full edge order in \(w\) by the \(p-1\) extra common layers. It equals the degree of the limiting polynomial. This proves the asserted bounds and the monic factor condition by preparation, including polynomiality after division by zero roots since the divisor is monic.

### A neighboring zero degree forces unit product of slopes

Choose \(i\) of positive degree with a neighbor \(j\) of degree zero, which exists by connectedness. On their A2 face the exponent triangle in the variables \(x,y_j\) has vertices
\[
                           (0,0),\qquad(l_i,0),\qquad(l_i,l_i).
\]
At \(x=-1\) the coefficient of \(y_j^{l_i}\) is exactly \((-1)^{l_i}\), by uniqueness of its monomial and the vertex coefficient one. But the degree \(l_i\) initial part at this edge root is precisely the monic linear-scale limiting polynomial, using displacement \(x+1\). Indeed preparation in this variable has leading unit one by the edge polynomial, and all roots have order at least one. Thus upon setting just \(Y_j=1\), all others zero, the \(l_i\) limiting slopes are **nonzero** and their product is **one**. In particular the entire monic polynomial must divide (11), even after dropping the extra powers of \(Z\) in the limiting determinant.

This is impossible for \(p=1\). For \(p=2\) the slopes, with their multiplicity bounds, must come from
\[
                         Z^2+4b_j Z-d_j .                           \tag{12}
\]
Indeed the restriction of (11) to that axis is (12) times a nonzero scalar. For \(p=3\) there is at most **one additional slope 1**. To see this restrict first to a two-neighbor coordinate section containing \(j\). After a scalar and the monomial in these two directions, (11) on that section is
\[
 \begin{aligned}
 T={}&(Z^2+Z(4b_jY_j-Y_k)-d_j Y_j^2)\\
    &\quad\cdot(Z^2+Z(4b_kY_k-Y_j)-d_k Y_k^2)-Z^2Y_jY_k.         \tag{13}
 \end{aligned}
\]
The monic polynomial must divide this even after removing the scalar and monomial. Then on the single axis (13) is (12) times \(Z(Z-1)\).

When \(d_j>0\), (12) has product \(-d_j<0\) and neither root equals one, since that would require \(18/P_i=5\). When \(d_j=0\) its only nonzero root is \(-4b_j\), equal to one only for \(P_i=8,\ P_j=2\). Thus \(l_i\le2\). For \(p=2\) we would need the latter exceptional labels and \(l_i=1\). The A2 triangle then forces the face polynomial to be exactly \(1+x+xy_j\).

That polynomial cannot divide all (2) for these labels. Use \(x=-1/3,\ y_j=2\) on its zero set. The normalized A2 face character for shifted labels \((8,2)\) is
\[
 \frac{1-x^8-y_j^2+x^{10}y_j^2+x^8 y_j^{10}-x^{10}y_j^{10}}
      {(1-x)(1-y_j)(1-xy_j)} .
\]
Its value and its two-variable logarithmic Hessian determinant are respectively
\[
                         2816/2187,\qquad -18225/10903552 .
\]
There is no string division issue at this point. Every layer from the \(j\)-side is nonzero. Since \(p=2\), the one remaining layer from the \(i\)-side can be omitted in (2). This contradiction proves that **every boundary from positive degree to zero degree must leave a three-neighbor position**.

## The three-neighbor boundary

Suppose \(p=3\) at such a boundary. We first show that none of its \(d_k\) in (11) can be positive.

If the zero-degree neighbor \(j\) has \(d_j>0\), consider any other neighbor \(k\). If \(d_j=0\) but another has \(d_k>0\), use that pair instead. For both positive, (13) is irreducible by the quartic discriminant and norm proof at (7) in the independent-support note. It cannot have the required monic factor of degree at most two.

With just one positive, rename the pair so it is the first. Write \(Y_1,Y_2\) for its variables, \(d=18/P_i\), \(g=4b_2\). Then (13) is \(Z\) times
\[
 (Z^2+Z(4Y_1-Y_2)-d Y_1^2)(Z+gY_2-Y_1)-ZY_1Y_2 .
\]
This cubic is irreducible. A linear root must divide its constant term. Substitution of \(uY_1\) forces \(ug=0\) by the \(Y_1Y_2^2\) coefficient, impossible. For \(Z=u(gY_2-Y_1)\), divide by \(gY_2-Y_1\) and specialize at \(Y_1=gY_2\). This gives
\[
                      -d g(u+1)-u=0 .
\]
But setting \(Y_1=0\) requires \(u=-1\) or \(1/g\). The first is impossible, and the second gives \(d g(g+1)=-1\). For \(g=4\) this is impossible by sign. For \(g=-8/P_i\) it gives \(144(P_i-8)=P_i^3\), impossible since \(P_i^3-144P_i+1152\) is positive for real \(P_i>0\) by its minimum. Thus the only small monic divisor on this section is \(Z\), which fails the nonzero slope test on the prescribed axis. This proves the claim.

Consequently (11) is \(Z^2 Q\), with
\[
 Q=a^t\operatorname{adj}
      \left(\operatorname{diag}(Y_j[V+c_j Y_j])-YY^t\right)a,
                 \qquad V=Z-S .
\]
Use the three-neighbor test (3) of the adjacent-gcd proof. A degree-two monic factor of \(Q\) would force \(c_j a_j=\sum_l a_l\) at every neighbor. This is impossible. Indeed all \(c_j\) would have to be positive, with \(\sum1/c_j=1\). They cannot all be six, or all less than two. A mixture would force a ratio of heights greater than three, whereas each neighbor height lies strictly between half the central height and the central height by strict dominance at all four positions.

For a degree-one factor all coordinate-section quadratics of \(Q\) would have to be reducible, requiring
\[
                         (c_j-1)(c_k-1)=1
\]
for every pair by the rank test. The possibilities \(c_j=6\) and \(2-8/P_i\) therefore leave only **all three zero**, hence \(P_i=4\) and all neighbors have shifted label two. Moreover the only linear slopes in the section, after monomial removal, are \(Z=Y_j+Y_k\) and \(Z=2(Y_j+Y_k)\). The unit product requirement and comparison of all three sections thus force \(l_i=1\) and the linear motion \(Z=S\). In particular the selected root moves nontrivially along **each** neighboring axis.

## Eliminating the last diagram pattern

There is at most one branch vertex in the diagram. Since only this position can start a boundary from positive to zero degree, all positions of each arm after it are either positive-degree together or zero-degree together. We exclude a positive-degree arm.

First record a two-node persistence fact. On an A2 face between positive-degree positions, both shifted labels are even. At \(x=-1\) the face character has the exact simple root \(x+1=0\) because the two shifted labels are even. For a neighboring variable \(y\) put \(u=x+1\). Every local root of \(A\) on this face near \(u=0\) is either the **exact** root or moves with **nonzero** linear slope.

Indeed use (2). The face character is \(u\) times a unit near the edge point, and the arrangement is a unit there. Beyond the exact factor, the only moving roots can come from the log Hessian determinant or from layers \(1+x+xy\). For the former,
\[
       \frac{u^2}{y}\det D^2\log f_{\rm face}
                       =-(u+4 b_y y)+O((u,y)^2).
\]
Here \(b_y\) uses the neighboring shifted label as above. This follows by differentiating \(\log u\) plus the regular part with first layer \(u y\) and pure square coefficient \(b_y\) at \(u=0\). The coefficient is nonzero, so this simple moving root and the indicated linear layer roots have nonzero slope. This proves persistence. Also presence of an exact binomial on this face is symmetric between the two simple positions by the A2 Weyl action.

Now start from the branch vertex toward the first positive-degree neighbor. There is no exact binomial on their face since the only selected branch-vertex root moves with slope one there. Hence at that next position **all** its roots must move with nonzero slope back along the arm, by persistence. This already contradicts a terminal position by (11). At a two-neighbor position of this arm, both neighbors have even shifted labels. Thus (11) is \(Z\) times a linear polynomial in \(Z\) whose coefficient at \(Z\) and whose constant term both specialize to nonzero values on each neighboring axis, by (12) with \(d_j=0\). Since all selected roots have nonzero slope along the incoming axis, the selected polynomial is coprime to \(Z\) and must divide that linear polynomial. Hence the position has degree one, and also has nonzero motion toward the next position. Repeat along the arm to get a contradiction at its terminal position. No positive-degree arm exists.

Only the branch position could now have positive degree, equal to one. Retain it and two neighbors, an A3 face. By the same orbit and coefficient argument as in the \(D_4\) face test, the restriction of \(A\) is a monomial times the elementary symmetric \(e_2\) in four vector letters. Its orbit polytope is the middle minuscule polytope and all vertex coefficients agree. The shifted labels on the face are \((2,4,2)\). At
\[
                         (1,2,3,-11/6)
\]
the function \(e_2\) vanishes, while the face character and its log Hessian determinant are nonzero by the rational evaluation in the independent-support proof. Also \(e_1,e_3\) are nonzero. Any omitted position attached to an end therefore gives a nonzero layer in (2). There is just **one** omitted position attached to the middle, which we take as \(s\) in (2). This contradicts that divisibility.

We have excluded the last possible extra factor. This completes the proof for every strictly dominant highest weight in the simply laced types of rank at least three.

## Independent checks and scope

Run these with Sage's Python in this directory.

~~~sh
sage -python tools/audit_regular_ade.py
sage -python tools/audit_stretched_determinants.py
~~~

The [exact checker](tools/audit_regular_ade.py) solves the edge equation directly from Weyl matrices by transverse degree over a cyclotomic field. Its A4, D5 and E6 tests include the mixed costs and the extra pure delayed monomials in (3). It checks the first degree of **every** reached position and its coefficients, leaving the directions symbolic. It separately differentiates the two-leaf restricted quotient on the cancellation line, checks the symbolic coefficient in (10) and the relevant cyclotomic signs, gives the rational exceptional A2 evaluation, and verifies the mixed-cubic exclusions algebraically.

The [full alternant checker](tools/audit_stretched_determinants.py) includes a direct check of a delayed cost in A4 with shifted labels \((2,6,3,2)\). It checks (11) including simultaneous shifted labels two, three and five at a D4 branch with central shifted label eight. It also checks the relative order-one leaf correction across a gap of one on an actual D4 determinant. These tests use the original unreduced log Hessian of the character, modulo 1009. The [earlier path checks](tools/audit_ade_path.py) include the final A3 face value and the quartic irreducibility identities. The tests passed.

The all-rank exclusions above are arguments over characteristic zero. The computations test specific expansions and exceptional identities. The proof uses simply laced reflection paths, equal-length propagation and the single-bond coordinate sections explicitly. It makes no claim here for arbitrary multiply laced labels, singular highest weights, or a generic fold count without separation.
