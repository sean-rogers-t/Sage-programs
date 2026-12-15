# A single vertex fold when two adjacent Dynkin labels are positive

**Theorem.** Fix any irreducible reduced crystallographic root system of rank \(r\ge3\). Among dominant integral weights with **two neighboring positive Dynkin labels**, all but finitely many have the following property. The indicated nonconical vertex branch of the logarithmic gradient of the irreducible character has just one general effective critical inverse modulo deck, and it is an ordinary fold. The only extra effective point allowed by this description is the central twisted inverse when the weight is self-dual and has even order modulo the root lattice.

No other label condition is needed. In particular the inactive Levi can have arbitrary type and arbitrarily many attachments. There is no numerical threshold or assertion that exceptions occur. The conclusion concerns a specified branch and makes no assertion that its meridians generate a transitive group. The [common-end theorem](INDEPENDENT_ZERO_SINGLE_FOLD.md) treats some other supports.

This is a project deduction. The two new ingredients here are cutting the first root layer at an active edge and a separation lemma for weighted logarithmic derivatives. The latter adapts the project's [primitive-element argument](CHARACTER_PRIMITIVE_ELEMENT.md). We use Weyl's formula, basic root theory and the previously proved [bounded graph](SINGLE_FOLD_GENERIC_WEIGHTS.md), [successive truncation](SINGLE_FOLD_SURROGATE.md) and [unit propagation](SINGLE_FOLD_UNIT_PROPAGATION.md) arguments. In particular their uniformity inputs are still needed for the finite-exception conclusion.

## 1. A separation lemma for varying logarithmic derivatives

Write \(D\) for log-coordinate differentiation on a torus. Let \(P_j\) be finite sums of monomials with strictly positive real coefficients. We allow rational monomial shifts, hence the individual functions can be evaluated on a finite cover. Their logarithmic derivatives descend provided exponent differences are integral. Assume these differences, taken together, generate the full character lattice. Assume also \(D\log P_j(1)=0\). Given positive integers \(n_j\), take
\[
             Q=\prod P_j^{n_j}, \qquad
             L_U=\sum_j U_j D\log P_j
\]
where \(Q\) has integral exponents. Use the open on which all factors are nonzero.

**Lemma.** Take independent general \(U,t\), with \(t\) a point of the torus. If \(t'\) over their algebraic closure satisfies
\[
           L_U(t')=L_U(t), \qquad Q(t')=c Q(t)
\]
for a fixed complex constant \(c\ne0\), then \(c=1\) and \(t'=t\). Only ratios of the \(U_j\) matter. The conclusion for each constant allows exclusion on a generic correspondence on which that ratio is constant. It makes no assertion for \(c\) chosen separately at each point.

**Proof at \(U=n\).** Put \(p=D\log Q(t)\). This map has invertible differential at the identity. Its log Hessian there is a positive weighted sum of covariance matrices, positive definite by the spanning assumption. Consequently \(t\) is algebraic over the generic \(p\), and the generic projective direction fiber \([p]\) is geometrically integral. For the last assertion, as in the [radial curve argument](SHIFTED_TRACE_MONODROMY.md), the formal inverse at the identity embeds the source field in the one-variable Laurent series field over the projective direction field \(K\). Hence \(K\) is relatively algebraically closed in the source field. This also covers torus dimension one.

Suppose \(t'\) is another such inverse with the stated scalar ratio. Put \(d_i=t'_i/t_i\) in lattice coordinates. On a common finite extension of the generic \(p\)-field one has
\[
                 \sum_i p_i\,d\log d_i=0 .
\]
Exterior differentiation shows that \((\partial_{p_j}\log d_i)\) is symmetric. Therefore each \(d_i\) is killed by the radial Euler derivation and is algebraic over \(K\), for instance by differentiating its minimal polynomial over the generic radial rational function field. After extending to \(\overline K\), translation by \(d\) carries the generic point of the radial curve back to the same curve and preserves \(p\). It acts on the closed curve in the torus by equality of dimensions. It has finite order since the curve field has finite degree over the radial parameter field. Thus \(d\) is torsion and already complex constant. Then \(Q(dt)=cQ(t)\) identically. Positivity of coefficients ensures the support differences of \(Q\) include all the individual differences. Hence \(d=1\) and \(c=1\).

**Specializing general \(U\).** Hold \(t\) generic. Approach \(n\) along a line \(U=n+sV\) of generic direction over the residue field, using a Puiseux extension for \(t'\). This substitution embeds the generic parameter field. The map \(L_U\) is generically finite since it is so at \(U=n\). Let \(b\) be the rational order vector of \(t'\). Taking residues along the parameter of
\[
        L_U(t)\cdot d\log t'
                    =\sum_j U_j\, d\log P_j(t')
\]
gives \(b\cdot p=0\), because the right residue is the order of the constant \(Q(t')=cQ(t)\). Use a common uniformizer, multiplying both sides by its ramification index as needed. Since \(p\) is generic, \(b=0\). Thus \(t'\) remains in the torus, and every factor remains a unit by positivity of the exponents \(n_j\). The result at \(n\) forces \(c=1\) and limit \(t\). The invertible differential there at generic \(t\) gives unique local lifting, hence \(t'=t\). For torus dimension zero the assertion is immediate.

## 2. The first character layer splits

Let \(J\) be the active nodes (positive labels) and \(I\) the remaining nodes. Use simple-root coordinates and write
\[
    \lambda=\sum_i a_i\alpha_i,\qquad A=\sum_{j\in J}a_j,
    \qquad q=\operatorname{ord}(\lambda\bmod Q_{\rm root}).
\]
Every \(a_i>0\). Assume \(A>1\), losing only finitely many weights. Give active simples height one and inactive simples height zero. Cut the Dynkin tree at an edge with both ends active, obtaining two blocks \(B\), each with active nodes. Use \(a_B\) for the root-coordinate part of \(\lambda\) in that block and \(A_B\) for its active height.

The weight is not parallel to any root. Indeed for a dominant root \(\omega\) and the highest root \(\theta\), one has \(\langle\omega,\theta^\vee\rangle\le2\), with equality only at \(\omega=\theta\). All simple coroot coefficients of \(\theta^\vee\) are positive integers. Two adjacent positive labels of \(\omega\) would therefore force equality, just these two labels, and both corresponding coroot coefficients equal to one. At either such node its positive pairing with \(\theta^\vee\) would forbid any further neighbor, since the other active node already subtracts at least one from the diagonal value two. This contradicts connectedness and rank.

Let \(\Gamma_j\) be all positive roots of active height one using \(j\). Each lies in the same block as \(j\) since its support is connected. Set
\[
   \beta_j=\operatorname{mean}\Gamma_j,\quad
   \eta_\gamma=\gamma-\beta_j\quad(\gamma\in\Gamma_j),\qquad
   P_j(t)=\sum_{\gamma\in\Gamma_j} t^{\eta_\gamma}.
\]
Here \(t\) denotes the tuple of **inactive lowering letters**. The \(\eta\)'s use only inactive coordinates. All \(P_j\) satisfy the hypotheses for the separation lemma within each block. Indeed differences generate the inactive root lattice. From any inactive node follow a simple path to the nearest active node. Successive partial sums of simples starting at the active node are roots, by the root string property and negative pairing with the next simple. Their differences yield every inactive simple. The means \(\beta_j\) are fixed by the inactive Weyl group, which preserves the sets \(\Gamma_j\). Their active coordinates are the standard basis vectors, so
\[
                     \lambda=\sum_{j\in J}a_j\beta_j .
\]
The same assertions apply on each block.

Use lowering letters \(x_i=\epsilon z_i\) on active nodes and \(x_i=z_i=t_i\) on inactive nodes. In the normalized Weyl formula all numerator terms of active height zero sum to the inactive denominator \(D_0\). Every other numerator term has active height at least two by the first use of an active reflection in a reduced word and strict dominance of \(\lambda+\rho\). Thus the first layer of the normalized character is
\(\epsilon\sum_{j,\gamma\in\Gamma_j}z^\gamma\). Here and below each root is counted once.

Define bare moments and active masses by
\[
 W=\sum_\gamma z^\gamma\gamma,\quad
 M=\sum_\gamma z^\gamma\gamma\gamma^t,\quad
 U_j=\sum_{\gamma\in\Gamma_j}z^\gamma=z^{\beta_j}P_j(t).
\]
The masses are rational coordinates together with \(t\) on the open where the \(P_j\)'s are nonzero, since each \(U_j\) is linear in the corresponding active letter alone. The centered notation introduces no actual choice of branch for these masses. Write \(K=\ker\lambda\) in the log tangent space, and bars for projection of weights to \(K^*\). In the target convention \(\epsilon^{-A}(R\lambda+\epsilon Y)\), the limiting map on the effective torus is
\[
        R^q=z^{-q\lambda},\qquad Y=-R\bar W .
\]
In particular on constant \(R\) its angular differential uses the restriction of \(M\) to \(K\).

## 3. A simple critical hypersurface with enough normals

Work where all the \(P_j\)'s and \(M\) are invertible. Put
\[
        v=M^{-1}a,\qquad H=a^t v,\qquad
        H_B=a_B^t M_B^{-1}a_B .
\]
Here \(a\) is the column of all \(a_i\) and \(M_B\) the corresponding block of the block diagonal \(M\). Our support \(\mathcal H_a\) in the \(z\)-torus is the closure of
\[
                    H=\sum_B H_B=0,\qquad H_B\ne0
\]
on this open. It is an irreducible smooth graph there. Indeed common scaling of the active letters of one block scales its \(M_B\) linearly and \(H_B\) inversely. Thus the equation fixes exactly one relative scale. The remaining data, including each block's inactive tuple and all its internal mass ratios, are freely independent. The open is nonempty since on positive real choices the moments are positive definite by spanning.

On \(H=0\) the angular form on \(K\) has kernel precisely \(v\). Its determinant vanishes simply by the bordered determinant identity, since up to a fixed nonzero scalar it equals \((\det M)H\). If \(l\) is the active height vector, then \(W=Ml\), \(W(v)=A\), and \(W_B(v)=A_B\). A conormal to the limiting image is
\[
                        n=((A-1)/R,\ v/R).
\]
Indeed \(dW=M\,d\log z\) and \(dR/R=-a^t d\log z\). Its pairing with the target is \(-1\).

Here are some useful formulas, also needed for limits of normalized weights. Use inactive coordinates on vectors dual to the \(\eta\)'s and write \(v_I\) for that part of \(v\). Denote
\[
   m_j=D\log P_j,\quad C_j=D^2\log P_j,\quad
   C_U=\sum U_j C_j,\quad m_a=\sum a_j m_j .
\]
The indices in these sums are active. By taking moments within each group,
\[
 \begin{aligned}
 W &=\sum U_j(\beta_j+m_j),\\
 v_I &=-C_U^{-1}m_a,\qquad
 \beta_j(v)=a_j/U_j-m_j(v_I),\\
 H &=\sum a_j^2/U_j + m_a^t C_U^{-1}m_a.
 \end{aligned}                                                     \tag{1}
\]
Indeed in the basis of the \(\beta_j\)'s and inactive simples, subtracting the conditional means from each active column and row gives the mass diagonal and covariance block \(C_U\) by congruence. Solving \(Mv=a\) then gives (1).

At uniform inactive letters \(t=1\), all \(m_j=0\) and the \(C_j\)'s are positive semidefinite with positive definite sum. Choose \(U_j=c_B a_j\) in each block, with nonzero real constants of opposite signs satisfying \(\sum_B A_B/c_B=0\). Then \(C_U\) is invertible by blocks and \(H=0\). Log differentiation of \(H=a^t M^{-1}a\) along the kernel gives
\[
                D_v H=-\sum_\gamma z^\gamma\gamma(v)^3
                       =-\sum_j a_j^3/U_j^2<0
\]
there. Thus the critical point is an ordinary fold on a dense open of every power lift. It continues to an ordinary fold for the true scaled map. The nonzero normal pairing gives a nonconical branch exactly as in the one-wall comparison. Also \(z\mapsto\bar W\) restricted to \(\mathcal H_a\) is generically étale, since \(d\bar W\) has just the kernel \(v\), transverse there.

We record two facts uniformly valid for **every positive real** tuple on the same inactive walls, including limits after division of the coefficients by \(A\).

* The vectors \(v\) on the support span \(K\). At \(t=1\) one gets the full span in the \(\beta_j\)-evaluations with just the relation \(\lambda(v)=0\), by varying \(U\) on the reciprocal hyperplane near the preceding point. Along any variation of inactive letters, adjusting one block scale to stay critical, the derivative of \(v_I\) there is
  \(-C_U^{-1}\big(\sum a_j C_j\big)d\log t\), invertible on the inactive space. This proves the claim. In particular the initial point may have \(v\) killing no root.
* The irreducible Laurent equation of the support has Newton dimension \(r-1\). We verify this by diagonal stabilizers. Let \(b\) be an infinitesimal scaling preserving the support and \(h=b_I\). At uniform letters, (1) and tangency on the reciprocal hyperplane force all \(\beta_j(b)\) equal. Subtract the corresponding multiple of active height, which preserves the support. Then \(D_b\log U_j=m_j(h)\). Differentiate the identity \(D_bH=0\) along the support at the chosen uniform point with arbitrary inactive velocity \(g\). Put \(C_a=\sum a_j C_j\) there. Formula (1) gives
  \[
        h^t\left(-\sum_j (a_j^2/U_j) C_j
                   +2 C_a C_U^{-1} C_a\right)g=0.
  \]
  Variations of \(U\) contribute nothing extra since \(m_j=0\). On each block the matrix equals \(C_a/c_B\), invertible. Hence \(h=0\) and the adjusted \(b=0\). The stabilizer has just the height direction. For an irreducible Laurent hypersurface this dimension is the codimension of the span of exponent differences, by multiplying the defining polynomial by units. This proves the assertion.

In particular the support is never contained in a level of a nonconstant monomial, and we may avoid the inactive denominator and prescribe general inactive letters.


## 4. Comparing all leading inverses of the same growth

Use the vertex arc and moving normal of the [one-wall comparison](ONE_WALL_SINGLE_FOLD.md), starting generally on the chosen support. We review the reduction in order to specify its hypotheses for arbitrary inactive systems. A generic extra critical inverse can be followed by Puiseux expansion. Its differential kills the moving conormal by tangency and separability. Escape contributes no extra sheet over the general nonconical branch by the [nonproperness theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).

We seek one of two alternatives. Either the limiting point identifies the known local fold up to deck, or the selected special graph component in translated source and scaled target coordinates projects to a locus of dimension at most \(r-2\) in its leading source coordinates. This second alternative will be called dimension loss. Each leading-term condition below holds on the selected piece, since its translating growth vector is fixed and one can approach the general special point there by arcs with nonzero limiting torus multipliers.

**Initial faces.** Growth height below \(A\) cannot produce the radial target. Above \(A\) the top face has vanishing log gradient, giving dimension loss by homogeneity and reducedness. Reducedness follows from the simple edge strings, since a nonpoint repeated summand would contribute a repeated edge factor. At equality, a nonmonomial face gives the same dimension loss or is impossible, by the nonmonomial proof in the one-wall note. For clarity, the required inputs there are as follows.

* The prescribed radial direction \(\lambda\) is not parallel to a root and the leading conormal kills no root.
* Edges of weight faces have primitive directions given by roots and complete simple strings. At a deleted vertex in the Newton argument, the height cut still works. After taking that vertex to dominant position, all its edges are translates by the inactive Weyl group of active simple edges. Indeed the normal cone is the union of chambers fixing the same maximizing vertex, so its facets come from the outer walls of these chambers. The first lattice step on each edge has active height one in deficit coordinates. Cutting there after cancellation of a vertex leaves a connected network of simple strings as required.
* The single-edge curvature exclusion uses only a complete geometric progression and rational Puiseux exponents.

This leaves a monomial vertex of equal height. It must be \(\lambda\) or \(-\lambda\). First consider \(\lambda\) and use its stabilizer to put the growth orders \(b_i\) in the nonnegative chamber, positive at all active nodes. As in the one-wall argument they are at most one. In detail pull the scaled conormal back to an ordinary target functional tending, up to nonzero scalar, to \(v\), by multiplying the scaled pairing by \(\epsilon^{1-A}\). Its evaluation on the gradient divided by the competing vertex monomial has order exactly one by nonzero target pairing. As a function \(L\) of the candidate's lowering letters this evaluation is polynomial with bounded coefficients along the arc. Stationarity with the functional held fixed says \(x_i\partial_i L=a_iL\). Thus \(b_i\le1\).

**An early active letter.** Suppose the minimum active order \(p<1\). The order-\(p\) correction to the gradient modulo \(\lambda\) must vanish. Apart from a nonzero scalar it is the projection of the log gradient of
\[
      Q_0=\sum_{j:\,b_j=p,\ j\in J} u_j
             \sum_{\gamma\in\Gamma_j^0}u^{\gamma-\alpha_j},
\]
in leading letters \(u\). Here \(\Gamma_j^0\) retains only contributions using inactive nodes of order zero. Higher layers cost at least \(2p\). The unprojected gradient omits at least one simple coordinate, since otherwise every active order is \(p\) and every inactive order is zero, contradicting height equality. Thus this gradient must itself vanish. It follows that \(Q_0=0\) as well by active homogeneity.

The latter hypersurface is reduced. Any repeated factor must be independent of every active letter up to a monomial, by degree one in those variables. Each coefficient in them is reduced. Indeed the Newton hull before removing the simple shift is the orbit hull of \(\alpha_j\) under reflections in the retained inactive nodes. The root set is stable under these reflections since its active coefficient stays one. In an antidominant direction for those nodes the maximum is reached at \(\alpha_j\), proving the hull assertion. Every edge therefore has root direction and a full root string with coefficient one throughout, by the same chamber description and the root string property. This excludes a repeated factor also in nonsimply laced types. Consequently the early correction gives dimension loss.

**All active orders one.** Equality of heights forces all inactive orders zero. These orders are invariant under the vertex stabilizer, so work in the original chart. Call a competing leading point \(z'\), with primed quantities for its moments. Its radial value \(R\) agrees and \(W'=W+c a\) for some scalar \(c\). Moreover
\[
                             M'v=a .
\]
Indeed the scaled normal \(((A-1)/R,v/R)\) annihilates the limiting differential there, and \(W'(v)=W(v)=A\). This calculation needs no invertibility assumption on \(M'\).

Contract with active height **on just one block**. Since \(M'\) is block diagonal, it follows that \(W'_B(v)=A_B=W_B(v)\). Therefore \(c H_B=0\), giving \(c=0\). Hence \(W'=W\) and all \(U'_j=U_j\ne0\) by their active coordinates. In particular no vanishing character denominator \(P_j\) is lost here.

For each block take
\[
            Q_B(t_B)=\prod_{j\in B\cap J}P_j(t_B)^{q a_j}.
\]
This has integral exponents since the combined centering shift is \(q a_B\). The two limiting inverse conditions become
\[
 \sum_{j\in B\cap J}U_j m_j(t'_B)
       =\sum_{j\in B\cap J}U_j m_j(t_B) \quad\text{in each block},
 \qquad
             \prod_B Q_B(t'_B)/Q_B(t_B)=1 .
\]
Indeed the last condition follows by writing
\(\prod U_j^{q a_j}=z^{q\lambda}\prod_B Q_B\).
The first conditions use only **internal** mass ratios. These and the inactive letters are independent generic tuples across the blocks by Section 3. For each block \(t'_B\) is algebraic over its own tuple, since its weighted derivative map is generically finite by the identity covariance test. The product identity therefore forces each quotient individually to be a complex constant. One justification is that algebraic extensions of independent rational parameter fields over the algebraically closed constants have no common transcendental element, by transcendence degree. Now apply the separation lemma blockwise. It gives \(t'=t\) and every quotient one. The active letters follow from the masses, and \(R\) fixes the lift. The ordinary fold has locally injective critical restriction, so no further inverse can limit there.

An opposite vertex is possible only in the self-dual case. Invert the competitor and use target \((-R,-Y)\), preserving the ratio \(-Y/R\) and the same normal line. The bare moment comparison is unchanged except that the product of the \(Q_B\)-quotients is the constant \((-1)^q\) from the lift equation. Again every individual quotient must be constant and hence one. This requires even \(q\). Negation of the lift then gives exactly the central twisted inverse, with local uniqueness as before.

## 5. Finite exceptions

We spell out why the existing high-degree argument applies. Any additional critical inverse has now given dimension loss on the special graph. The [bounded-curve argument](SINGLE_FOLD_GENERIC_WEIGHTS.md) supplies a positive-dimensional target component over a fixed translated source, and a sliced curve of uniformly bounded degree, meeting the open vertex piece. The graph on the competitor side still uses boundedly many Weyl terms and relative-unit charts, and the scaled target has the same form. Lift that curve by the selected limiting branch, recording \(R,Y,z\). This again has bounded degree. Indeed with \(R\ne0\), impose
\[
                       \bar W=-Y/R,\qquad H=0 .
\]
These are of uniformly bounded degree for the fixed root system and locally isolate the chosen lift since \(D_vH\ne0\). Thus Bézout bounds the lifted component. The high-degree relation \(R^q z^{q\lambda}=1\) holds on it but is unnecessary in the degree estimate.

For an occurring positive active height \(h\) write
\[
 d_w=\lambda+\rho-w(\lambda+\rho),\qquad
 B_h(z)=\sum_{\operatorname{ht}_J d_w=h}\det(w)\,z^{d_w}.
\]
In the [successive truncations](SINGLE_FOLD_SURROGATE.md) keep \(D_0\) as the height-zero numerator and retain the full denominator, starting away from \(D_0=0\). All truncations therefore have the same simple leading fold. The first omitted numerator gives leading normal discrepancy
\[
                           -D_v(B_h/D_0).
\]
Here differentiate before imposing \(H=0\), keeping \(v\) fixed. The omitted character term has order \(\epsilon^h\) after vertex normalization, so only the transverse gradient, divided by \(\epsilon\), contributes at order \(h-1\). Its factor \(R\) cancels the divisor in the transverse normal \(v/R\). With this convention \(v\) is the vector called \(\widetilde v\) in the common-end proof. All surviving chart coefficients are rational functions of bounded degree on the lift once the lower Weyl monomials have bounded pole degrees. The isolated-approximation proof thus gives the same uniform pole-degree bound for this discrepancy as in the one-wall case.

For clarity about the last propagation step, the [common-end proof, Section 4](INDEPENDENT_ZERO_SINGLE_FOLD.md) needs only the following properties.

1. The support is irreducible of uniformly bounded degree and its general point may avoid any prescribed finite list of nonidentical subsum zeros. These hold by the rational graph in Section 3. Its Newton dimension \(r-1>1\) permits the full-rank valuation curve test there. Thus exponent differences in each minimal invisible subsum are bounded by the curve unit estimate.
2. After taking subsequences, the normalized \(a/A\) tend to a positive tuple on the same inactive walls, by positivity of the inverse Cartan matrix. The limiting support is still irreducible of Newton dimension \(r-1\), with general points lifting to nearby supports by the graph formula. The limiting normals \(v/A\) span the entire limiting kernel by Section 3. These facts apply to real limits as well.
3. Bounded differences in an invisible group lie in a Weyl translate of a proper parabolic root span (the stabilizer span of the limiting weight, translated by a fixed group element). Indeed the corresponding Weyl images agree in the normalized limit and the stabilizer differences lie entirely in that span before taking limits. The differences also have zero active height. Their dimension is at most \(r-2\). Otherwise the full active-height kernel would be root-spanned, impossible since all height-zero roots are inactive and there are at least two active nodes.

In detail, for invisible groups pass to fixed differences, writing their signed sum \(z^{d_*}B_0(z)\) with fixed nonzero Laurent \(B_0\). This polynomial cannot vanish identically on the limiting support by (2)–(3) and Newton additivity. Decompose \(d_*=b+\tau a\) with \(b\) perpendicular to \(a\) in tuple coordinates and \(\tau\) bounded. If \(\|b\|\) were unbounded, divide
\[
           b(v) B_0/D_0 +D_v(B_0/D_0)=0
\]
by \(A\|b\|\) and pass to limits on general points. The limiting unit direction of \(b\) would annihilate every limiting normal, contradicting its perpendicularity to the limiting coefficient tuple. Thus \(b\) is bounded, and \(R^q z^{q\lambda}=1\) bounds the height of \(z^{d_*}\) by taking orders, including for singleton invisible groups.

As in the [unit propagation proof](SINGLE_FOLD_UNIT_PROPAGATION.md), induction now bounds the pole degree of every \(z^{d_w}\). At least one \(z_i\) is nonconstant on the lifted curve since \(R,Y\) would otherwise be constant. A nonzero order vector with bounded entries exists by the curve-degree bound. Fix it on a subsequence. For unbounded weights it would annihilate all orbit differences of the nonzero normalized limiting weight, contradicting irreducibility of the reflection representation. This excludes any infinite sequence of exceptions.

The active-edge cut was used to obtain independent parameters on the two blocks and to determine the unresolved displacement by \(cH_B=0\). For pairwise nonadjacent active nodes this proof does not by itself supply a replacement.


## Checks

The [exact root test](tools/check_adjacent_active_single_fold.py) builds individual positive roots by reflections. For every eligible cut in the listed diagrams it checks the centering and inactive difference lattices, block supports, and the stated uniform critical point by solving the full moment matrix over the rationals. It also evaluates the cubic fold test directly. All checks pass, including nonsimply laced orientations and rank three. For example there are \(42,92,198\) eligible labeled supports in E6, E7 and E8, respectively. Their union with the supports meeting the common-end condition has sizes \(50,103,208\) respectively, out of \(63,127,255\). These are counts of sufficient diagram conditions only.
