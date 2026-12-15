# All ranks for a stretched classical row

## Result

Let \(R\) be of type \(A_r,B_r,C_r,D_r\), with ordinary vector-coordinate numbering, and \(r\ge3\) (use \(D_r\) for \(r\ge4\)). Take integers \(m\ge2,\ d\ge1\). Use either of the following systems \(R'\) of stretched roots, with corresponding simple roots \(\alpha_i'=m_i\alpha_i\).

1. Take \(m_\beta=m\) at all roots and \(R'=mR\).
2. In B or C one can instead take \(m_\beta=m\) at long roots and \(m_\beta=2m\) at short roots. Then \(R'\) is a scaled dual root system.

Put \(\nu=d\omega_1'\), a row on \(R'\), and take the irreducible representation of the simple simply connected group for \(R\) with highest weight \(\lambda\) having Dynkin labels
\[
                      \lambda_i=m_i(1+d\mathbf1_{i=1})-1 .
\]
For a uniform stretch, \(\lambda=(m-1)\rho+md\omega_1\). All diagram transports, including dualizing in A, have the same conclusions.

Use the character \(\Phi\) and the logarithmic gradient \(F=D\Phi\), the [Springer–Cayley construction](https://arxiv.org/abs/math/0109066) in [weight coordinates](https://arxiv.org/abs/1701.01538) up to an invertible scalar. Write \(S_l(z)=1+\cdots+z^l\). The Weyl formula gives
\[
 \Phi=\Theta\chi'_\nu,\qquad
 \Theta=t^{\rho'-\rho}\prod_{\beta>0} S_{m_\beta-1}(t^{-\beta}),
\]
where primes refer to \(R'\). In particular the first factor has reduced zero divisor and is itself a Weyl-vector character in the uniform case.

**Theorem (project deduction).** The log Hessian determinant \(J=\det DF\) factors as
\[
                           J=\Theta^{r-2} K
\]
where \(K\) is reduced and irreducible even on the simply connected torus. Up to Laurent units the statement persists on the effective torus and every connected torus isogeny above it. Every divisor removed in \(\Theta\) has image in a root line. There is precisely one nonconical divisorial branch over the ordered Cartan. At a general point of it there is one effective ordinary fold, except for a pair in the self-dual case with nontrivial central character of order two.

Consequently, if \(M\) is the effective degree, the ordered effective geometric group is \(S_M\) in the single case. In the paired case it is the group of even total flips and all permutations on the \(M/2\) pairs. On any connected torus lift, use translations in its kernel and, for the paired case, add any lift of central twisted inversion of the form \(z'/t\), obtaining a group \(D_0\). The ordered inverse group is contained in the wreath product on the corresponding regular \(D_0\)-torsors and contains its full kernel of total shift in \((D_0)_{\rm ab}\). Thus only this total remains to be determined for a full lift calculation. In the unpaired inversion-symmetric case the ordered total is zero by the [rotation formula](GENERAL_ROTATION_FORMULA.md).

The group consequences follow from the [stretched separation theorem](STRETCHED_VERTEX_SEPARATION.md) and [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). Indeed proper exposed faces of rows have smooth zero sets up to units, by the complete homogeneous polynomial test in the separation note. The paired sign constraint follows from the same conical proof. The number of effective or paired blocks is at least three, by the vertex radial degree bound in the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md), which uses only strictly positive labels. The degree itself can be defined algebraically as the dimension of the effective generic inverse algebra. No polytope-volume or general extra-total formula is assumed here. The remaining work in this note is to prove the critical determinant assertion.

## Reduction to edge roots

The underlying method is that of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md). We summarize the common steps and detail all differences. The rank-three result also follows from the proofs for [A3](A3_REGULAR_DETERMINANT.md) and [B3,C3](BC3_REGULAR_DETERMINANT.md), as verified below. Hence for the edge argument take rank at least four.

* On each string-zero component \(F\) lies on a root line and its derivative has rank at most two. Thus \(\Theta^{r-2}\) divides \(J\).
* In the coordinates \(x_i=t^{-\alpha_i}\) with \(\lambda=\sum_i a_i\alpha_i\), \(a_i>0\), the normalized character \(f=\Phi/t^\lambda\) starts with \(1+\sum x_i\). Removing monomial units, the residual determinant is a polynomial in these coordinates with initial \(\sum_i a_i^2\prod_{j\ne i} x_j\), up to scalar. Each monomial uses at least \(r-1\) distinct variables by the independent-column expansion of \(J\). This yields one distinguished factor, shared by all vertices and occurring once. Any further factor has nonzero normalized constant at each vertex and must have a nonzero root in some edge restriction. Once these are excluded the smooth winding loops at the vertex, with orders all one and all two except for a single one, prove irreducibility on every connected torus lift.
* Fix an edge coordinate \(x=x_i\) and write the others as \(y_j\). Put
  \[
  L_j(x)=1+x+\dots+x^{-\langle\alpha_j,\alpha_i^\vee\rangle},
  \quad S=S_{\lambda_i},\qquad W=S^2(x\partial_x)^2\log S .
  \]
  The expansion is \(f=S(1+\sum_j L_j y_j)+O(y^2)\). Indeed in the Weyl numerator each nonconstant term has deficits which are sums of shifted labels times positive roots, by the telescoping reflection formula for a reduced word. No positive coordinate of a deficit is one. The transverse linear terms therefore come from the denominator. The lowest part in \(y\) of the residual determinant, after stripping monomial units, is
  \[
     W \left(\frac{S}{S_{m_i-1}}\right)^{r-2}
                  \sum_j a_j^2\prod_{l\ne j} y_l L_l(x).
  \]
  This is the same expansion as in the Weyl-vector argument, with the new string quotient shown. Any additional factor must divide every coefficient upon restriction to the edge. The nonzero roots of \(W\) are simple and off the unit circle. They admit no such factor by the local irreducible initial form (5) of that argument, using \(2a_i-\sum_{j\ne i}(-\langle\alpha_j,\alpha_i^\vee\rangle)a_j=\lambda_i\).

Thus only two kinds of roots require attention. At an **inactive** edge, \(i\ne1\), only \(x=-1\) can occur, and only if at least two \(L_j\)'s equal \(1+x\). At the **active** end \(i=1\) one must consider all \(x_0\) with \(x_0^{m_1}\ne1\) and \(x_0^{m_1(d+1)}=1\). In rank three the analogous global divisor removed in the cited determinant theorems agrees with \(\Theta\) up to units. For A3 this follows from the common shifted-label gcd \(m\). For B3 or C3 in the uniform case substitute the other two labels \(m,m\) in the two gcds there. In dual B the shifted labels are \(m(d+1),m,2m\), giving gcds \(m,2m\). In dual C they are \(2m(d+1),2m,m\), giving gcds \(2m,m\). Thus the rank-three use is justified.

## The active end. Orders of the implicit character root

Fix such a root \(x_0\). Set \(N=r-1\) and renumber the remaining coordinates as \(y_1,\ldots,y_N\) starting next to the active end. In D use consecutively the stem and then the two fork leaves. Use \(b_j\) for the corresponding coefficient of \(\lambda\), and \(h_j\) for the corresponding stretch. Thus each \(h_j\ge2\). Write
\[
                 w=f,\quad x=x_0\exp X(w,y),\qquad X_0(y)=X(0,y).
\]
These are analytic coordinates by the simple string root. The arrangement factor is a unit after removing its monomial here. Therefore \(X_0\) is obtained just by setting the vertex-normalized row character of \(R'\) equal to zero.

For each index \(j\) let \(P_j\) consist of the nodes on the unique path from the active end through \(j\), excluding the active end itself. Set
\[
              U_j=\prod_{l\in P_j} y_l^{h_l},\qquad
              s_j=\sum_{l\in P_j}h_l .
\]
These orders are strictly increasing with gaps at least two, except that the two final D leaves tie. We need the following **monomial test**.

* Every term of \(X_0\) involving \(y_j\) is divisible by \(U_j\).
* The coefficient of \(U_j\) in \(X_0\) is nonzero. In D the two final coefficients agree.
* In uniform D, every monomial of \(X_0\) has exponents divisible by \(m\).

Here is a direct check. In A the row character is the complete symmetric polynomial \(h_d\), using the usual function notation only in this paragraph. After dividing by its highest monomial the letters are \(1,\xi,\xi U_1,\ldots,\xi U_N\), with \(\xi=x^{m_1}\) variable. In signed types use the vector letters, divided by the highest letter. They start with \(1,\xi\). For a direct verification, in vector coordinates \(t_l'\) of the stretched system take the simple inverse-root coordinates \(t_{l+1}'/t_l'\) along the usual chain, and \(1/t_r',1/(t_r')^2,1/(t_{r-1}'t_r')\) at the B, C, D final node respectively. These are precisely \(x^{m_1},y_j^{h_j}\) in the indicated system. Each new node contributes exactly one letter \(\xi U_j\). In B the last new letter comes from zero weight. In C it comes from the negative last vector weight. In D the two final new letters come from the two signs of the last vector weight. Every remaining letter using a node is divisible by its path monomial and is strictly higher than that monomial. Indeed the letters are \(t_l'/t_1'\) and \(1/(t_l't_1')\), and \(1/t_1'\) in B. In the orthogonal cases subtract the trace term \((t_1')^{-2}h_{d-2}\) in the same normalized letters. Its prefactor is among those higher monomials.

At \(\xi=x_0^{m_1}\), the initial two-letter character \(S_d(\xi)\) vanishes simply. The coefficient of \(U_j\) is \(\xi S_{d-1}(\xi)=-1\). A product of earlier letters alone cannot use \(y_j\), and no other product can contribute the exact path monomial involving it. Implicit inversion at the simple root gives the three claims. In particular no assumption of generic independent character coefficients is needed.

### Reading the small determinant roots

We prove that each possible small root of the determinant in \(w\) develops a pole in a homogeneous coefficient when \(y=\epsilon Y\). The pole is in the free direction variables \(Y_j\). No nonempty collection of these roots can therefore define the proposed analytic factor with nonzero edge restriction.

Here are the matrix details of that argument. Use log derivatives \(\nabla\) and Hessians denoted by double primes in \(y\), holding \(w\) fixed. Put
\[
  B=x\partial_x f,\quad v=b+a_1\nabla X,\quad g=\nabla\log B,\quad c=v-g .
\]
The value \(B_*=B(0,0)\) in the \((w,y)\) chart is nonzero. Use the frame of the log \(x\)-direction and the log directions keeping \(f\) fixed. The latter add \((\nabla_j X)x\partial_x\) to \(y_j\partial_{y_j}\). The log Hessian of \(\Phi\), divided by \(t^\lambda\), becomes
\[
        \begin{pmatrix}
        H_* & C^t\\ C & -B X'' + w vv^t
        \end{pmatrix},\qquad
        C=-B c+a_1 w v,                                             \tag{1}
\]
with \(H_*\) regular. This follows by differentiating \(f\) in that frame, including its variation, as in the [A3 calculation](A3_REGULAR_DETERMINANT.md).

To read the determinant use a shear adding \(\eta w v_j\) times the first frame vector to each other frame vector. Choose the regular local solution of
\[
             1+2\eta(-B+a_1w)+\eta^2 w H_*=0,\qquad
                         \eta(0,0)=1/(2B_*).
\]
The new mixed vector is \(-Bc+O(w)\) and the lower block becomes
\[
 -B X_0'' + w T,\qquad
 T=-B(X-X_0)''/w+\eta B(vg^t+gv^t).
\]
Since \(X_w=1/B\), at \(w=0\)
\[
              T=(\log B)''-gg^t+(vg^t+gv^t)/2 .                    \tag{2}
\]
In particular its restriction to \(c^\perp\) equals that of \((\log B)''\), with bilinear orthogonality. At \(y=0\), \(T=0\) for all small \(w\). If \(L_i\) denotes the first-layer coefficient at \(x_0\) for the renumbered node \(i\), then \(L_1=1+x_0\), all other \(L_i=1\), and
\[
          \log B(0,y)=\mathrm{const}+\sum_i L_i y_i+O(y^2).
\]
Here \(B(0,y)\) uses \(w=0\). Indeed \(X_0\) has order at least two, and differentiating the first-layer formula in \(x\) gives these same relative coefficients at \(x_0\). Thus at \(y=\epsilon Y\), \(w\to0\), \(T/\epsilon\) tends to \(\operatorname{diag}(L_iY_i)\) plus terms vanishing upon restriction to \(b^\perp\).

For each \(j=1,\ldots,N-1\), substitute
\[
                       w=\epsilon^{s_j-1} Z .
\]
Consider the determinant first for general \(Y\), then over its rational function field. Eliminate angular rows and columns \(1,\ldots,j-1\). After dividing out their pivot factors, the first relevant term tests the restriction to the \(b\)-orthogonal hyperplane in the tail \(j,\ldots,N\) of
\[
        Z\,\operatorname{diag}(L_l Y_l)_{l\ge j}
          -\sum_{\substack{l\ge j\\s_l=s_j}}
                      \kappa_l U_l(Y) e_l e_l^t ,                  \tag{3}
\]
where \(\kappa_l=B_* h_l^2[U_l]X_0\ne0\) and \(e_l\) denotes a coordinate vector. We spell out the order estimates to justify this reduction.

* For an earlier index \(i<j\) the angular pivot has leading term \(-\epsilon^{s_i}\kappa_i U_i(Y)\) by the monomial test. A mixed entry joining \(i\) to \(l>i\) has order at least \(\min(s_l,s_j)\), since the unperturbed term using \(y_l\) must contain \(U_l\) and the perturbation \(w T\) has order \(s_j\). Eliminating \(i\) preserves these estimates, changing a later angular entry only at relative order at least the gap to the next scale. These pivots are thus valid for general \(Y\). Each elimination changes each remaining mixed entry with the first frame direction by order at least the gap, since the old mixed column is bounded.
* In the tail, divide the angular block by \(\epsilon^{s_j}\). Among terms of \(X_0''\) involving the tail, only the indicated path monomials contribute in the limit. Each uses a single tail variable, also for the two tied D leaves. The corrections from elimination have positive relative order. The first-direction mixed vector tends to \(-B_* b_{\rm tail}\). The first diagonal is at worst of order \(-s_{j-1}\), using \(s_0=0\) when there were no eliminations.
* Hence after further dividing the determinant by \(\epsilon^{s_j(N-j)}\), its limiting expression up to a nonzero scalar is the determinant on the hyperplane asserted in (3). Indeed the first diagonal times the full tail determinant has extra order at least \(s_j-s_{j-1}\), and the mixed adjugate expression gives exactly this restriction. This proves convergence of the scaled polynomial or analytic expansion including its \(Z\)-derivatives near any fixed \(Z\). Its simple nonzero roots therefore give actual simple small roots.

First suppose \(s_j\) is attained just once. Write \(d_l=L_lY_l\) temporarily. The determinant on the hyperplane has exactly one nonzero root \(Z_j\), simple. Explicitly
\[
 Z_j=\kappa_j U_j(Y)
       \frac{\displaystyle\sum_{l>j} b_l^2/d_l}
            {\displaystyle b_j^2+d_j\sum_{l>j} b_l^2/d_l}.          \tag{4}
\]
Indeed the restricted determinant of a diagonal form with entries \(g_l\) is proportional to \(\sum_l b_l^2\prod_{i\ne l}g_i\) on the tail. Use \(g_j=Z d_j-\kappa_jU_j(Y)\), \(g_l=Z d_l\) otherwise. Formula (4) also covers \(L_1=0\), since no \(d_l\) for \(l>j\) is zero generically.

The rational function (4) is not a polynomial in \(Y\). If \(L_j\ne0\), vary \(Y_j\) over the field of all other variables. There is a genuine pole at a finite nonzero value, since \(U_j(Y)\) is monomial. If \(L_j=0\) there are poles at later coordinate zeros, as \(U_j\) contains none of those variables.

In A, B, C this accounts for all \(N-1\) roots near \(w=0\). Indeed after dividing the determinant by \(\epsilon^{N-1}\) and keeping \(w\) free, the specialization at \(\epsilon=0\) has order exactly \(N-1\) at \(w=0\). This follows from the edge formula, since \(W(x_0)\ne0\), \(x\) at \(y=0\) is a local coordinate in \(w\), and the initial diagonal restriction is nonzero for general \(Y\), even if \(L_1=0\). Division by \(\epsilon^{N-1}\) is valid throughout this chart by the independent-column monomial condition. The elementary local preparation theorem now gives exactly this number of small roots with multiplicities. The roots constructed from (3) have strictly increasing positive orders, so each occurs once.

If an additional global factor vanished at this edge root, its local equation would also have finite positive order in \(w\) at \(y=0\). By preparation, after a unit it is monic in \(w\) with coefficients analytic in \(y\), and must select a nonempty subset of the small roots on substituting \(y=\epsilon Y\). One may do this formally over the rational direction field, since all the roots just constructed have simple nonzero leading equation and lift recursively. The first term of the sum of the selected roots is precisely \(Z_j\epsilon^{s_j-1}\) for the earliest selected index. But the coefficient of each power of \(\epsilon\) in any analytic function of \(\epsilon Y\) is a polynomial in \(Y\). This contradicts (4). We have excluded every additional factor at an active edge in these types.

### The last two D directions

In D we have the same exclusion up to the final step \(j=N-1\). Write \(Y,Z'\) for the two remaining direction variables, and \(b>0\) for their common height coefficient in \(\lambda\) by the fork symmetry. Write \(U\) for the common path monomial on the earlier stem. The restriction in (3) is now one-dimensional. Its single simple nonzero root is
\[
               \kappa U\,\frac{Y^m+(Z')^m}{Y+Z'}.
\]
Here \(\kappa\) is the common nonzero coefficient. This accounts for the same number \(N-1\) of small roots. The earlier ones cannot occur in an analytic factor. For even \(m\) the last one also has a pole, so only odd \(m\ge3\) requires more work.

We compute **one further term**. Each earlier-pivot gap in D is \(m\ge3\), so the eliminated corrections and the first-diagonal determinant term above have relative order at least three. The next monomials of \(X_0\) also have gap at least \(m\) by divisibility of all exponents. In the two-dimensional tail the mixed column is proportional, to the needed accuracy, to
\[
                 c_{\rm tail}=(b-\epsilon Y,\ b-\epsilon Z')
                                      +O(\epsilon^2) .
\]
This follows from (1) after shear and the linear expansion of \(\log B\). Terms \(O(w)\) are negligible, including after the division of \(T\) by \(\epsilon\) since \(T(w,0)=0\). The factor \(B\) multiplying \(X_0''\) supplies a common unit depending polynomially on directions at each order.

By (2) we may therefore contract the diagonal block from \(X_0''\) against \(c_{\rm tail}^\perp\) and divide by the contraction of \((\log B)''/\epsilon\) against that same vector, through relative order one. In this last matrix the two diagonal entries are
\[
       Y+\epsilon(2Y^2+\gamma Y),\qquad
       Z'+\epsilon(2(Z')^2+\gamma Z')
\]
up to higher orders, and the off-diagonal is zero to this accuracy. Indeed the normalized Weyl numerator has no pure or mixed angular corrections through degree two since the stretch is at least three. In evaluating \(B=x f_x\) at \(w=0\), the implicit displacement also starts at degree at least three. Thus the angular terms of \(\log B\) through degree two come from the negative log denominator at the edge root. Each fork leaf gives the pure coefficient \(1/2\), the leaves are not adjacent, and terms involving any other angular coordinate give a common \(\gamma\) by fork symmetry. This includes \(D_4\), where the central stem position is adjacent also to the active node.

Remove the harmless common unit and \(\kappa U\) from the root expression. The numerator and denominator for its first two coefficients are thus
\[
\begin{aligned}
 N&=(b-\epsilon Z')^2Y^m+(b-\epsilon Y)^2(Z')^m,\\
 D&=(b-\epsilon Z')^2\big(Y+\epsilon(2Y^2+\gamma Y)\big)
       +(b-\epsilon Y)^2\big(Z'+\epsilon(2(Z')^2+\gamma Z')\big).
\end{aligned}
\]
At \(Z'=-Y\) the polynomial constant quotient \(N_0/D_0\) has value \(mY^{m-1}\). The numerator of the next quotient before dividing by \(D_0\), namely \(N_1-(N_0/D_0)D_1\), has value
\[
                    4b\big(1-m(b+1)\big)Y^{m+1}\ne0
\]
there. Hence that next coefficient has an actual pole. Restoring the common unit cannot remove it, and \(U\) uses neither last coordinate. This excludes the final candidate by the same analytic coefficient argument.

## The inactive edges

It remains to test \(x=-1\) at nodes \(i\ne1\) with at least two neighbors \(j\) such that \(L_j=1+x\). We use the local calculation at (6) of the [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md), including the second-family changes in the [binomial classification](BINOMIAL_CHARACTER_CLASSIFICATION.md). The extra normalized factor \(h=\chi'_\nu/t^\nu\) is a unit near this edge point, since reaching any term of \(h\) other than one requires lowering at the active node. Thus the relevant determinant up to a unit is
\[
               \Phi^2\big(\det M_0+g_0^t\operatorname{adj}(M_0)g_0\big),
             \qquad g_0=D\log\Phi,\quad M_0=D^2\log\Phi .
\]
Only terms through degree two in the neighbors in the regular logarithm matter for the initial-form test. The edge string itself is the string of label \(m_i-1\), giving \(\tau=1\) for even \(m_i\), \(\tau=1+4/(m_i^2-1)\) otherwise.

Here is the detailed applicability check.

* Without the extra unit, at a relevant neighbor \(j\) put \(c_j=4(e_j-\delta_j)+2\), where \(e_j=-1\) for \(m_j=2\) and \(e_j=1\) otherwise, and \(\delta_j=1\) only across the double bond (zero elsewhere). These are exactly the coefficients in the linked proofs. The heights \(a_j\) entering the local form are always those of the **actual** weight \(\lambda\), since its vertex monomial is used.
* An extra quadratic term in those positions from \(\log h\) is possible only for \(i=2\) and \(m_1=2\). Indeed it must involve the active variable at least to power \(m_1\), and to affect a tested coefficient that node must be a neighbor. In rank at least four the first two nodes are connected by a single bond and of equal length. In this case \(m_2=2\) as well. The coefficient added at the square of the active variable is **two**, from the two terms lowering once at the active node of the stretched system and optionally once at the second. They give \(1+x^{m_2}=2\) at \(x=-1\). Consequently \(c_1\) changes from \(-2\) to \(6\). Corrections using variables outside the tested neighbors do not affect the homogeneous initial calculation. In particular if the active node is elsewhere its quadratic term contributes only to higher orders after the other, first-order pivots.
* Whenever this change does not occur, the linked tests work unchanged, apart from checking the possible equality for a double bond. In D all three neighbor coefficients at a branch point then coincide. In B the possible double-bond test has a short neighbor at the final node \(r\) and long neighbor at \(r-2\), and requires \(a_r/a_{r-2}\ne3\). This holds for both stretches. Indeed the vector entries of the actual \(\lambda\) are strictly decreasing and positive, and the ratio of their full sum to the first \(r-2\) sum is less than \(r/(r-2)\le2\). In C no node with a double-bond neighbor has two neighbors satisfying the required first-layer test.

Now take \(i=2,m_1=m_2=2\), so \(\tau=1\). The other tested neighbors have \(c_j=-2\), including in the dual case, since these nodes all have the same length in the applicable diagrams of rank at least four.

### Two tested neighbors

For the two neighbors \(1,3\) the local quadratic is primitive linear in the edge displacement if
\[
       (c_1-1)a_1^2+(c_3-1)a_3^2-2a_1a_3
                        =(a_1-a_3)(5a_1+3a_3)\ne0 .
\]
This excludes the root as in the linked proof. In B, C and in D with two neighbors, \(a_3>a_1\) by the partial-sum formulas in vector coordinates. In A equality can occur. We give a separate test using the **other** coordinates, without freezing them to zero.

Work near \(x=x_2=-1\), \(y=x_1=0,\ z=x_3=0\), and keep \(x_4,\ldots,x_r\) small and generally nonzero. Write \(w=x+1\) and define
\[
 {\cal U}=\{1,x_4,x_4x_5,\ldots,x_4\cdots x_r\},\qquad
               T=\sum_{u\in{\cal U}}u,\qquad V=\sum_{u\in{\cal U}}u^2 .
\]
Only the central string \(1+x\) vanishes in the product at \(w=y=z=0\). In the regular logarithm of the normalized character after division by that string, the terms involving \(y,z\) through degree two in \(w,y,z\) are
\[
                w y+w T z+y^2-V z^2-T yz.                          \tag{5}
\]
Indeed every A root is an interval. Intervals starting at or passing through node three supply the pairs of arguments \(u z,x u z\), giving \(w T z-V z^2\). Those reaching from node one across node two and through node three contribute \(-T yz\). For \(y\) alone use the same two root strings as before and add the correction two from \(h\).

To check the determinant here, first eliminate the log Hessian block of the other coordinates. It is invertible for the general small choices since it is the angular log Hessian of their product of strings at \(w=y=z=0\), starting with its diagonal of coordinates near zero. The other coordinates are disconnected from the central node when \(y=z=0\). Their mixed entries with the central log direction have order at least one, and those with \(y,z\) have order at least two by (5). The central pivot is a double pole in \(w\), which the squared central string cancels. Consequently the initial form, up to a unit, comes from contracting the two-variable Hessian of (5) with the perpendicular to \((a_1,a_3)\). Explicitly, in the case \(a_1=a_3\) it is proportional to
\[
                       w(y+Tz)+4y^2-4V z^2 .
\]
This is also obtained by the two Schur eliminations in the Weyl-vector proof. Corrections from the other coordinates do not change the leading two-variable block or its limiting vector by the mixed-order estimates. The expression is irreducible since \(T^2\ne V\) generally, as \({\cal U}\) has at least two terms.

Finally an extra edge factor would pass through this displaced point too. In the chart where only \(x_2,x_4,\ldots,x_r\) are active, \(y=z=0\), it might a priori move away from \(x_2=-1\). But the coefficients of terms linear in \(y,z\) force the root to remain there. Indeed the determinant vanishes identically for \(y=z=0\) by the independent-column condition, and the distinguished factor alone vanishes there generically, since every other factor is a unit near the chamber vertex. Hence each linear coefficient is divisible by every extra factor restricted to this chart. Near the displaced point the coefficient of \(y\) has a **simple** root at \(w=0\), by the last displayed initial form. To exclude the possibility of another nearby root belonging to the extra factor, one needs this test uniformly as the other coordinates tend to zero. The following exact computation does that.

On \(y=z=0\) with general \(x\) the character is, up to the monomial, the product of \(1+x\) and the other-position strings. Its logarithm has first layers \(L_y y+L_z z\) with \(L_y=1+x,\ L_z=(1+x)T\). There is no contribution to these layers from \(h\). In the determinant expression above, the coefficient at \(y\) comes from the log Hessian pivots in the active directions, the \(L_y y\) pivot and the squared missing \(z\)-direction height. Indeed the missing row and column of the logarithmic Hessian vanish at \(z=0\), so only that adjugate position contributes. The active directions separate into the central entry \(D_x^2\log(1+x)=x/(1+x)^2\) and the other block. Thus up to a nonzero function of the remaining coordinates and monomial units the linear coefficient is exactly \(x(1+x)\), by cancellation with the squared central string. A proposed extra edge root is simple upon setting the remaining coordinates to zero. It persists nearby by the implicit function theorem, so it must still be \(-1\). The displaced irreducible quadratic now excludes it.

### Three tested neighbors

This only occurs in \(D_4\), with the changed coefficients \(6,-2,-2\). For clarity write the tested neighbors as \(1,2,3\) **locally**, with the active one first. Their local matrix and form are
\[
 B=\operatorname{diag}(y_j(V+c_j y_j))-yy^t,\qquad
 Q=\mathbf a^t\operatorname{adj}(B)\mathbf a,
 \qquad V=x+1-\sum y_j ,
\]
as in (6) of the linked proof. Here \(\mathbf a\) lists the three neighbor heights. An extra factor through the edge would give a homogeneous factor of \(Q\) of degree one or two containing the corresponding pure power of \(V\). On each two-coordinate section \(y_l=0\) the remaining quadratic after removing the monomial is
\[
       (V+(c_i-1)y_i)(V+(c_j-1)y_j)-y_i y_j .
\]
This is irreducible by rank three since \((c_i-1)(c_j-1)\ne1\). Thus the proposed factor would have degree two and, after making it monic, its \(V\)-coefficient would be \(\sum_j(c_j-1)y_j\). The other quadratic would have to be \(\sum_i a_i^2\prod_{j\ne i}y_j\) by the same sections. Comparing the \(Vy_1 y_2 y_3\) coefficient gives
\[
                \sum_i(c_i-1)a_i^2=2\sum_{i<j}a_i a_j .
\]
But \(a_2=a_3\) here by fork symmetry, so \(t=a_1/a_2\) would be a rational root of \(5t^2-4t-8=0\). There is none. This excludes the last case and proves the theorem.

## Direct checks

Run the [stretched determinant checker](tools/audit_stretched_determinants.py) here.

~~~sh
sage -python tools/audit_stretched_determinants.py
~~~

For a fixed edge root and directions the script forms the two actual signed Weyl alternants in truncated series modulo 1009. It solves for \(x\) by power series inversion at each prescribed \(w=\epsilon^s z\), checks the equation, differentiates the alternants and computes the full original determinant before extracting its first coefficient. Across six different values of \(z\) at each tested scale this coefficient agrees, up to a common nonzero scalar, with the prediction from (3). The row tests include a dual stretch of the row of size two in each of \(B_4,C_4\). For \(D_4\), \(m=3,d=1\), the next fork-root coefficient predicted above is 624 at the script's directions in this field. Inserting that correction really raises the determinant order. The tests passed. The same script checks the [two-arm extension in type A](STRETCHED_A_COLUMN_DETERMINANT.md). The all-rank arguments use the order estimates and polynomial pole obstructions rather than inference from the tests.
