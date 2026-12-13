# Every multiple of the Weyl vector, in every simple type

**Later results.** For the degree, return and second binomial family see [degree](RHO_ESCAPE_AND_DEGREE.md), [transfer](RHO_TRANSFER.md) and [classification](BINOMIAL_CHARACTER_CLASSIFICATION.md).

## The theorem

Let \(G\) be complex simple and simply connected, of rank \(r\ge3\). Write \(\rho\) for half the sum of the positive roots. Use the irreducible representation of highest weight
\[
                             \lambda=d\rho,\qquad d\ge1.
\]
Here \(d\) is an integer. In particular **every Dynkin label is \(d\)**. Let \(P,Q\) be the weight and root lattices and put \(M=Q+\mathbb Z\lambda\). Use the character \(\Phi\) on the effective torus with lattice \(M\), and the logarithmic gradient \(F=D\Phi\). This is the Springer–Cayley map up to the invertible trace-form normalization. Let \(m\) denote its generic degree there, and let \(q=[M:Q]\), either one or two.

**Theorem (project deduction).** Over the ordered complex Cartan the following hold.

1. In the torus, the logarithmic critical determinant \(J=\det DF\) equals
   \[
                                J=\Phi^{r-2} K
   \]
   with \(K\) reduced irreducible even on the simply connected torus. The character zero factors map into root lines. The divisor \(K=0\) maps onto a dense subset of one nonconical branch hypersurface. There is exactly one orbit of ordinary folds over a general point of this branch, under the effective deck group.
2. If \(q=1\), the effective permutation group is \(S_m\). On the simply connected torus, put \(C=\operatorname{Hom}(P/M,\mathbb C^\times)\). The group is
   \[
               \ker(C^m\longrightarrow C)\rtimes S_m ,
   \]
   multiplying the labels for the arrow. This uses the inversion-symmetric norm rule.
3. If \(q=2\), effective points are paired by \(J_0(t)=z/t\), where \(z\) is the central element on the effective torus taking value \(-1\) on \(\lambda\). Put \(p=m/2\). The group on effective points consists of all even total flips on the \(p\) pairs and all \(S_p\) permutations.
4. On any connected torus isogeny of the effective torus, write \(C\) for its translation kernel and take \(D=C\) when \(q=1\), \(D=C\rtimes\langle j\rangle\) when \(q=2\), where \(j\) is any lift of \(J_0\) of the form \(t\mapsto z'/t\). Write \(p=m\) when \(q=1\). The ordered group contains
   \[
        \ker\big(D^p\longrightarrow D_{\rm ab}\big)\rtimes S_p
   \]
   and is contained in the wreath product \(D^p\rtimes S_p\), on \(p\) regular \(D\)-torsors. The remaining possibility concerns only the total shift in the abelianization.

The effective descriptions hold also on the simultaneous Weyl quotient and Lie base, as explained below. Detailed lift and transfer calculations can be separated from the critical-divisor proof. No formula for \(m\) by polytope volume is implied. One may compute it as the dimension of the effective general fiber algebra from the explicit Laurent equations below, or use the [generic-level method](SIGNED_STABLE_DEGREE_LIFTS.md).

These weights are all regular dominant. Many proper faces have singular zeros. Moreover the map itself is **not finite**. The divisors \(\Phi=0\) already have dimension \(r-1\) and map into lines. Thus a proof relying on a finite polytope compactification or counting all projective angular inverses without resolving base loci would be inadequate.

The inputs are the [trace construction](https://arxiv.org/abs/math/0109066), the [torus formula](https://arxiv.org/abs/1701.01538), standard Weyl character theory, the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md) and [conical inertia argument](CONICAL_INERTIA_THEOREM.md). The determinant, edge and separation arguments below are internal research deductions. We make no claim of publication priority.

## Coordinates and the contracted part

Use simple roots \(\alpha_i\), coordinates \(x_i=t^{-\alpha_i}\), and write \(\lambda=\sum a_i\alpha_i\), \(a_i>0\). Put \(a=\sum a_i>1\). These \(x_i\) are coordinates on the adjoint torus. On the effective torus adjoin \(u=t^\lambda\) with sole relation \(u^q x^{q\mathbf a}=1\). The effective lattice claim follows from the occurrence of the extremal weight and each simple lowering by one step, together with the root-lattice coset of the weights. Since \(2\rho\in Q\), we have \(q=1\) or \(2\). The character is inversion symmetric by longest-element duality. The Weyl character and denominator formulas give
\[
 \Phi=u\prod_{\beta>0} S(x^\beta),\qquad
 S(z)=1+z+\cdots+z^d .
\]
Here exponents in \(x^\beta\) are the simple-root coefficients. In the adjoint lattice every root is primitive. Each string has simple nonzero roots. Distinct positive roots are nonproportional, hence \(\Phi\) has reduced zero divisor, also on the finite étale covers. The logarithmic gradient on a component \(x^\beta=\zeta\), \(S(\zeta)=0\), lies on the line of \(\beta\). There the log Hessian has rank at most two, by differentiating a vanishing binomial times a regular factor. Thus \(J\) vanishes to order at least \(r-2\) there by row reduction over the local discrete valuation ring. It follows that
\[
 K=J/\Phi^{r-2}
\]
is a Laurent polynomial. It descends to the adjoint torus, as the net weight coset is \(2\lambda\). It is Weyl invariant, since a change by a Weyl matrix in the Hessian determinant enters with square determinant.

For determinant calculations use the logarithmic \(x\)-basis, allowing the constant nonzero change of determinant. Off the character zeros put
\[
 g=D_x\log\Phi,\qquad M_0=D_x^2\log\Phi,\qquad D_{x_i}=x_i\partial_{x_i}.
\]
To avoid confusion with the lattice, we write \(M_0\) for this matrix, not its value at any point. Then
\[
       K=\Phi^2\left(\det M_0+g^t\operatorname{adj}(M_0)g\right).       \tag{1}
\]
In particular \(K\ne0\) by the positive Hessian at the identity.

## One factor reaches all vertices

At the positive chamber vertex multiply \(K\) by \(x^{2\mathbf a}\). Call the resulting local polynomial \(k(x)\). It is a polynomial since the Laurent expression is regular at \(x=0\), by also using \(J\) and the product of strings, a unit there. Its first nonzero homogeneous term, up to nonzero scalar, is
\[
                         E(x)=\sum_i a_i^2\prod_{l\ne i}x_l .           \tag{2}
\]
Indeed \(M_0=\operatorname{diag}(x_i)+O(x^2)\), \(g=-\mathbf a+O(x)\). The polynomial (2) is irreducible for \(r\ge3\), by inversion to a linear form on the torus and absence of coordinate factors. Furthermore **every monomial of \(k\) contains at least \(r-1\) different variables**. In \(J/u^r\) only products of terms from \(r\) independent weight columns occur by Cauchy–Binet. All these weights have form \(\lambda\) minus sums of simple roots with nonnegative coefficients. If the collective deficits used fewer than \(r-1\) simple roots the columns would be dependent. Dividing by a local unit preserves this monomial condition.

Normalize each Laurent factor of \(K\) to have coordinate minima zero in this chamber. The product of these local polynomials is \(k\) up to a nonzero scalar, since (2) gives coordinate minima zero. By irreducibility of (2), precisely one factor vanishes at the origin, and it occurs once. It receives all of (2). The same analysis applies in each Weyl chamber.

These distinguished factors are the same global Laurent factor up to units. Indeed on the angular edge with \(x_i=x\) variable and all other variables \(y_j=x_j\) zero, \(k\) has order \(r-2\ge1\) in \(y\) generically. This follows already from the monomial condition and (2). All factors other than the distinguished one are generically units there, since their value at the vertex is nonzero. In the neighboring chamber the corresponding test uses \(x^{-1}\) and \(y_j\) multiplied by powers of \(x\), by simple reflection. Orders in the individual \(y_j\) used to normalize a Laurent factor are unchanged under this substitution. Hence normalized factors differ on that edge chart only by units in \(x\). Exactly one factor vanishes along the edge at both ends, proving the claim by chamber connectivity.

It remains to show that no other Laurent factor is possible. Any such factor has a nonzero constant term in every chamber normalization. If it is nonmonomial, on **some** edge its restriction must have a nonzero root. Indeed its finite support has a unique coordinatewise minimal exponent in each chamber basis before normalization. If these minima were the same in every chamber they would be the only exponent, by the opposite-chamber test. Across a neighboring pair where the minima differ, both minimize every coordinate except the changed direction, by the reflection formula. Thus both survive on the edge after normalization. We now rule out every possible such root.

## The generic edge test

Fix \(i\) and use the preceding edge coordinates. Put
\[
 m_j=-\langle\alpha_j,\alpha_i^\vee\rangle,\qquad
 L_j(x)=1+x+\cdots+x^{m_j} \quad(j\ne i),
\]
and write \(D=x\partial_x\), \(P=DS/S\), \(W=S^2 DP\). The coefficient of \(y_j\) in the log of the product of all strings except that of \(\alpha_i\) is \(L_j\). Indeed the roots supported there with coefficient one at \(j\) are exactly \(\alpha_j+l\alpha_i,\ 0\le l\le m_j\). Consequently, off zeros of \(S\), to first order in the remaining variables
\[
\begin{aligned}
 (M_0)_{ii}&=DP+\sum_j y_j D^2 L_j+O(y^2),\\
 (M_0)_{ij}&=y_j DL_j+O(y^2),\\
 (M_0)_{jl}&=\delta_{jl} y_j L_j+O(y^2)\qquad(j,l\ne i),\\
 g_i&=P-a_i+O(y),\qquad g_j=-a_j+O(y).
\end{aligned}                                                        \tag{3}
\]
In this edge calculation unlabeled \(j,l\) range over the remaining indices. Equation (1) gives the full degree-\((r-2)\) part in \(y\) of \(k\) as
\[
                       W(x)\sum_j a_j^2\prod_{l\ne j} y_l L_l(x).     \tag{4}
\]
This is a polynomial identity and therefore includes zeros of \(S\).

In a connected finite Dynkin diagram of rank at least three, \(m_j\) is \(0,1\) or \(2\). A double bond occurs at most once and no triple bond occurs. Thus a common root in all coefficients of (4), away from \(x=0\), is either a root of \(W\), or is \(-1\) when at least two \(m_j\)'s equal one. In the latter case put \(P_0=\{j:m_j=1\}\), \(p_0=|P_0|\). Then \(p_0=2\) or \(3\), with every other \(m_j=0\). The multiplicity of \(-1\) in the common factor is \(p_0-1\), by (4) and the separation from \(W\) proved next. Every proposed extra Laurent factor is generically a unit along the edge and must divide (4) upon restriction there, in the sense of dividing every coefficient.

### A root of \(W\)

The nonzero roots are simple and lie off the unit circle. At a string zero \(S=0\) one has \(W=-(DS)^2\ne0\). Elsewhere \(P=\sum_\zeta x/(x-\zeta)\) over the unit roots of \(S\). On the unit circle away from these roots every derivative term \(-x\zeta/(x-\zeta)^2\) is positive. For simplicity, direct differentiation gives
\[
 DP=-P^2+(d+1)P+(d-2P)x/(x-1).
\]
At a zero of \(DP\) one cannot have \(2P=d\). Differentiating once more gives \(D^2 P\ne0\).

Let \(x_0\ne0\) be such a root. Use \(h=DP\) as local parameter. All \(L_j,S\) are units. From (3) the degree-\((r-1)\) initial part of \(k\), up to a nonzero scalar, is
\[
 \left(h+\sum_j\gamma_j y_j\right)\sum_j a_j^2\prod_{l\ne j} y_l L_l
                  + \Delta^2 \prod_j y_j L_j ,
\quad
 \gamma_j=D^2 L_j-(DL_j)^2/L_j,\quad
 \Delta=P-a_i+\sum_j a_j DL_j/L_j .                                \tag{5}
\]
The coefficients here are evaluated at \(x_0\). To see this take the adjugate quadratic term of (1) for the linear part of (3). Eliminate its diagonal lower block, or work on its invertible locus and use the polynomial identity. The correction to the first kernel coordinate is \(g_i-\sum_j (DL_j/L_j)g_j\). The determinant without the adjugate is of higher order.

Crucially \(\Delta\ne0\). Indeed \(2a_i-\sum_j m_j a_j=d\). For any root of unity \(\zeta\),
\[
         \operatorname{Re}\frac{x}{x-\zeta}-\frac12
                     =\frac{|x|^2-1}{2|x-\zeta|^2}.
\]
Thus the real part of the centered string derivative \(P-d/2\) has strict sign given by \(|x_0|-1\). Each nonconstant \(DL_j/L_j-m_j/2\) has the same strict sign in real part. Their positive linear combination forming \(\Delta\) cannot vanish. It follows that (5) is primitive linear in \(h\), since the coefficient of \(h\) has no coordinate factor. It is irreducible. The distinguished global factor already vanishes here by its positive order in \(y\). Hence no further factor can have this edge root.

### The remaining root at \(-1\)

Write \(w=x+1\). In this paragraph indices \(j,l\) in \(P_0\) are the neighbors with \(m_j=1\). For each such neighbor let \(\delta_j=1\) when the other Cartan integer on that bond has magnitude two, and zero otherwise. Set
\[
 e=\begin{cases}1& d\ge2,\\ -1&d=1,\end{cases}
 \quad b_j=e-\delta_j,\quad c_j=4b_j+2,\qquad
 \tau=\begin{cases}1&d\ {\rm odd},\\
                  1+4/(d(d+2))&d\ {\rm even}.
       \end{cases}
\]
Thus \(1\le\tau\le3/2\). Use \(V=w-\sum_{j\in P_0}y_j\), and the \(p_0\)-square matrix
\[
        B=\operatorname{diag}\big(y_j(V+c_j y_j)\big)-\tau yy^t,
        \qquad y=(y_j)_{j\in P_0}.
\]
With \(\mathbf a_0=(a_j)_{j\in P_0}\), put \(Q_0=\mathbf a_0^t\operatorname{adj}(B)\mathbf a_0\). The full homogeneous initial part at \(w=y_{\rm all}=0\) of \(k\), up to nonzero scalar, is
\[
                   \left(\prod_{l\notin P_0,\ l\ne i}y_l\right) Q_0. \tag{6}
\]
Here \(Q_0\) has degree \(2p_0-2\), and (6) has degree \(r-2+(p_0-1)\). We give the derivation, including when the central string vanishes.

In the log of the regular product of strings other than \(S(x)\), the terms through degree two involving only \(w\) and the chosen neighbors are
\[
                   \sum_j w y_j+\sum_j b_j y_j^2-\sum_{j<l}y_j y_l .
\]
Indeed the strings at \(\alpha_j,\alpha_i+\alpha_j\) contribute \(e\) to the square term together. A double bond with \(\delta_j=1\) contributes also \(x y_j^2\) from \(\alpha_i+2\alpha_j\). For a pair of these neighbors the root contributing to their product is \(\alpha_j+\alpha_i+\alpha_l\). These lists follow directly in \(A_2,B_2\) and the three-node paths \(A_3\) or the double-bond path with both indicated Cartan integers one in magnitude. In the latter the further roots involve an endpoint with coefficient at least two. There is no mixed term at degree two between a chosen neighbor and another node outside \(P_0\). If those two are adjacent, their sum and their sum with \(\alpha_i\) contribute \(1+x=0\) at \(x=-1\), since the outside node is orthogonal to \(\alpha_i\). This is again the rank-three root string, or follows by reflecting their sum in \(\alpha_i\). Nonadjacent pairs with that outside node have disconnected support even after adjoining \(\alpha_i\).

Thus the chosen block of \(M_0\) through order two has diagonal
\(w y_j+4b_j y_j^2-\sum_{l\ne j}y_j y_l\) and off-diagonal \(-y_j y_l\). Its mixed entries with \(i\) start with \(-y_j\). The extra nodes have invertible leading block \(\operatorname{diag}(y_l)\) at general homogeneous directions, with mixed entries to other positions of order at least two. Eliminating these extra nodes contributes their product in (6) and does not change the indicated leading entries of the chosen block or its limiting vector \(-\mathbf a_0\).

Next eliminate \(i\). For even \(d\), \(S(-1)=1\) and \(DP(-1)=d(d+2)/4\) by differentiation. The Schur correction subtracts \(4yy^t/(d(d+2))\) from the chosen block. For odd \(d\), \(S\) has a simple zero at \(-1\), \(P\) a simple pole and \(DP\) a double pole, but \(S^2DP\) is a unit there. The correction to this block has order strictly higher than two. In both cases the block after elimination has initial matrix \(B\) as stated. The adjusted vector in the adjugate term tends to \(-\mathbf a_0\) since \(P/DP\) stays bounded.

For precision one can substitute a common small parameter times generic constants for \(w\) and every \(y\), and use
\(\det M_0(1+g^tM_0^{-1}g)\)
in (1). After the two eliminations the chosen block has order two and generically invertible leading matrix, as seen using its highest \(V\) term. Its inverse quadratic contribution is of order \(-2\). The eliminated extra positions contribute at worst order \(-1\) and the eliminated central position order zero. The factor \(S^2\) cancels the possible double pole of the central pivot. Hence the leading term is exactly (6). It is nonzero by its \(V^{p_0-1}\) coefficient. This verifies (6) as a polynomial initial form by generic substitution.

Now suppose an additional global factor vanishes on this edge at \(-1\) with multiplicity \(b>0\). By (4), \(b\le p_0-1\). The local initial term of that factor must have degree exactly \(b\) and contain \(w^b\). Indeed its order is at most \(b\), and by dividing the degree-\((r-2)\) part in the edge variables in (4), the remaining factor has order at most \(r-2+(p_0-1-b)\). Equality in both bounds is forced by (6). Therefore \(Q_0\) must have a homogeneous factor of degree \(1\le b\le p_0-1\) containing \(V^b\). The extra monomial variables cannot supply such a factor. We rule this out directly.

* If \(p_0=2\), renumber the neighbors \(1,2\). Then
  \[
  Q_0=V(a_1^2 y_2+a_2^2 y_1)
      +a_1^2(c_2-\tau)y_2^2+a_2^2(c_1-\tau)y_1^2
      +2\tau a_1 a_2 y_1 y_2.
  \]
  It is primitive linear in \(V\). In fact on \(a_1^2y_2+a_2^2 y_1=0\) the constant term is nonzero generically precisely when
  \((c_1-\tau)a_1^2+(c_2-\tau)a_2^2-2\tau a_1 a_2\ne0\).
  For \(d=1\) every term is strictly negative. Otherwise each \(c_j\ge2\), with at least one equal to six. When both equal six the expression is positive. When one equals two, say \(c_1=2\), the quadratic has positive diagonal entries and determinant \(12-8\tau\ge0\). Equality requires \(d=2\) and \(a_1/a_2=3\), where index one denotes the neighbor across a double bond. The only diagrams admitting such a central node with an additional neighbor and both indicated Cartan magnitudes one are \(B_n\) and \(F_4\). In \(B_n\) the central node here is \(n-1\), and the ratio for \(\rho\) and its multiples is \(n^2/(n^2-4)\) from the coefficients \(i(2n-i)/2\). In \(F_4\), numbering from the long end, the central node is the second and the coefficients of \(\rho\) are \(8,15,21,11\), giving \(21/8\). Neither ratio equals three.
* If \(p_0=3\), all \(c_j\) coincide, say \(c=6\) or \(-2\). At \(y_3=0\),
  \[
  Q_0=a_3^2 y_1 y_2
  \big((V+(c-\tau)y_1)(V+(c-\tau)y_2)-\tau^2 y_1 y_2\big).
  \]
  The quadratic in parentheses has rank three since \(\tau\ne0\) and \(c(c-2\tau)\ne0\), by direct determinant. The same holds on both other coordinate sections. Thus a proposed factor containing \(V^b\) would have \(b=2\). Normalize its leading coefficient to one. The complementary quadratic must be
  \(a_1^2 y_2 y_3+a_2^2 y_1 y_3+a_3^2 y_1 y_2\)
  since this holds on every coordinate section. The coefficient of \(V\) in the proposed factor must likewise be \((c-\tau)\sum y_j\). Comparing the coefficient of \(V y_1 y_2 y_3\) with \(\mathbf a_0^t\operatorname{adj}(B)\mathbf a_0\) gives
  \[
             (c-\tau)\sum_j a_j^2=2\tau\sum_{j<l}a_j a_l .
  \]
  This is impossible by sign when \(c=-2\), and by \(c-\tau>2\tau\) when \(c=6\).

This excludes the last possible edge root. Thus \(K\) is reduced irreducible on the adjoint torus.

## Irreducibility after any torus isogeny

Use the same vertex chart. Pick positive integer orders \(v_i\) with the largest order attained at least twice. By the monomial condition after (2), the lowest term on substituting \(x_i=\epsilon^{v_i}X_i\), after dividing by the common power of \(\epsilon\), is
\[
          \mathrm{const}\ \Big(\prod_i X_i\Big)
                      \sum_{i:v_i=\max v} a_i^2/X_i .
\]
Indeed each higher monomial contains a product of at least \(r-1\) different variables and has strictly larger order. This initial polynomial has a smooth torus zero. The implicit function theorem supplies a punctured disk in the smooth part of \(K=0\), with this exact winding vector. Take all \(v_i=1\), and take all \(v_i=2\) except one equal to one. These satisfy the tie requirement in rank at least three and generate \(\mathbb Z^r\). Connecting base points in the smooth locus, their loops generate the whole covering kernel on any connected isogeny. Thus the pullback of that locus is connected, smooth and irreducible. Étaleness and density prove the desired irreducibility and reducedness of the full pulled-back divisor.

## Constructing a fold whose critical competitors are controlled

We next prove that a general branch value receives only the claimed orbit of folds. This needs an argument beyond irreducibility. In particular some other sheets might approach singular zeros of face characters during a degeneration.

Pair log tangent vectors with target weights in the natural convention, so \(D_v t^\mu=\mu(v)t^\mu\). Choose \(v_0\) generally in \(\lambda^\perp\), annihilating **no** root. This is possible. A regular dominant weight in rank at least three cannot be parallel to a root. Indeed Weyl orbits are transitive within each root length, and each length has a simple representative orthogonal to some root. For a path of at least four nodes every node either has a nonneighbor or one uses a same-length node that does. For a branched diagram use a leaf in the simply laced case. In rank three use the two nonadjacent endpoints, which cover both lengths in a double-bond diagram. Thus no root is regular.

Let \(v=v_0+\epsilon v_1\) with \(\lambda(v_1)=1\), and put \(b_i=\alpha_i(v_0)\). The polar Laurent function \(\Psi_v=v\cdot F=D_v\Phi\) has expansion at the vertex
\[
                  \Psi_v=u f,\qquad f=\epsilon-\sum_i b_i x_i
                                              +O((\epsilon,x)^2).
\]
A critical point of \(\Psi_v\) is exactly a point with \(v\) in the log Hessian kernel. Its equations are
\[
                            x_i\partial_i f=a_i f.                    \tag{7}
\]
Their linearization in \(x\) is invertible since all \(b_i\ne0\) and \(a\ne1\). Thus there is exactly one local solution in \(x\), analytic, with
\[
             f=\epsilon/(1-a)+O(\epsilon^2),\qquad
             x_i=\frac{a_i\epsilon}{(a-1)b_i}+O(\epsilon^2).
\]
Take any of the \(q\) choices of \(u\). After finite base change it has order \(-a\). We have
\[
 F=u(\lambda+O(\epsilon)),\qquad
 \operatorname{ord}\Psi_v=1-a .                                     \tag{8}
\]
These are genuine ordinary folds for small nonzero \(\epsilon\). Indeed the log Hessian divided by \(u\) is a rank-one perturbation of an invertible matrix, by (1) and the nonzero leading diagonal of \(M_0\) at the indicated \(x\). Thus the kernel has dimension one. Symmetry makes \(v\) the cokernel as well. The second derivative of the map in direction \(v\), paired with \(v\), is
\[
         D_v^3\Phi
          =u\left(-\frac{\epsilon}{a-1}\sum_i a_i b_i^2
                             +O(\epsilon^2)\right)\ne0
\]
by the vertex expansion. The quadratic sum is nonzero generally, as seen on real vectors. This is the ordinary fold criterion by the implicit function theorem on the other target coordinates. The normal has nonzero radial pairing \(\Psi_v\), so the local branch is nonconical. The divisor is \(K=0\), since no binomial string vanishes nearby.

As \(v_0\) varies in \(\lambda^\perp\) and \(\epsilon\) varies, the projective normals fill an open set. Since the fold determines its normal, these points are dense in the irreducible critical divisor \(K=0\). Their images are dense in its hypersurface image closure. Here and below one can take \(v_0\) transcendental generic, with a fixed \(v_1\) as above, and work over a Puiseux field. Alternatively a general complex ray in the normal parameters avoids every fixed exceptional proper algebraic condition generically along its germ. This uses the analytic solutions of (7) varying in the parameters. All \(u\)-choices give the same denseness conclusion.

Over the general branch point there is no escaping sheet, by the [logarithmic residue argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) excluding divisorial escape off linear hyperplanes. Use a proper graph compactification and remove boundary images to get a finite neighborhood. No positive-dimensional torus fibers can persist over a general target divisor by dimension, since that would give a full-dimensional inverse of a proper locus. The contracted character components have image of dimension at most one. Every competing critical point therefore has kernel line spanned by the same \(v\), by generic separability on its source divisor. Its torus coordinates along the chosen degeneration admit Puiseux expansions. They might still go to infinity as \(\epsilon\to0\). We address every such possibility.

## Excluding singular face competitors

Move the order vector of a competing point to a Weyl chamber. In that chamber write its coordinates again as \(x_j\), all with orders \(w_j\ge0\). Its vertex weight is denoted by \(\lambda'\) in the original frame, and its vertex monomial \(u'=t^{\lambda'}\) has order \(-h=-\sum a_j w_j\). Use \(f'=\Psi_v/u'\), a polynomial in the new coordinates. The same critical equations (7) hold for \(f'\). Since \(F/u'\) is regular as a polynomial in the new coordinates, (8) forces \(h\ge a\).

If \(h=a\), \(f'\) has order one. Equations (7) then imply every \(w_j\le1\), since the ordinary partial derivatives have nonnegative orders. Positivity of every \(a_j\) forces **all** \(w_j=1\). This is a vertex limit. The leading direction in (8) now gives \(\lambda'=\lambda\) or \(-\lambda\). We return to these two cases shortly.

Suppose \(h>a\). Then \(F/u'\) tends to zero. By the positive height \(h\), the leading face of the character must also vanish. Indeed pairing its moment vector with the exposing cocharacter gives \(h\) times its value. In the product formula at least one string thus vanishes. Only strings in roots supported on coordinates of order zero can vanish. We show that the full normal equation precludes this, even when several strings vanish at very different rates.

Use logarithms of the unit coordinates divided by their limiting values, defined by the local power series. For each vanishing string with root \(\beta\), let \(\ell_\beta\) be the corresponding linear form on these angular log displacements. Denote its differential in the original log torus frame by \(\gamma_\beta\), equal to \(-\beta\) in the chamber's root convention. Each string is \(\ell_\beta\) times a unit at the limit. No string vanishes identically along the competing arc, since that maps to a root line. Put
\[
        g_* = F/\Phi,\qquad M_* = D^2\log\Phi
\]
in the original frame, using log derivatives of the product locally. The monomial has constant log derivative and every remaining unit factor has bounded first and second log derivatives. Thus
\[
  g_*=\sum_\beta\frac{\gamma_\beta}{\ell_\beta}+O(1),\qquad
  M_*=-\sum_\beta
          \frac{\gamma_\beta\gamma_\beta^t}{\ell_\beta^2}+O(1),
                                                                          \tag{9}
\]
over the vanishing strings. These statements are about rational derivatives, so no branch of a logarithm of a vanishing quantity is required.

Let \(L>0\) be the **largest** order among the \(\ell_\beta\) and \(S_0\) the subset attaining it. Their leading coefficients are \(\gamma_\beta(z)\) for one common vector \(z\), obtained at order \(L\) of the angular displacements, extended to the whole log space. Terms of smaller order in those displacements may cancel. The coefficient at order \(L\) still gives the claimed common vector. The leading sum
\[
                  h_0=\sum_{\beta\in S_0}
                         \frac{\gamma_\beta}{\gamma_\beta(z)}
\]
is nonzero, since \(h_0(z)=|S_0|\). Thus (9) and (8) imply \(h_0\) is proportional to \(\lambda\).

Now choose a complex realization and rescale \(z\) so that \(h_0\) becomes real. This scaling leaves the direction unchanged and multiplies the next matrix by a nonzero scalar. The reality has a strong consequence,
\[
           0=\operatorname{Im}(h_0)(\operatorname{Im}z)
            =-\sum_{\beta\in S_0}
                    \frac{\gamma_\beta(\operatorname{Im}z)^2}
                         {|\gamma_\beta(z)|^2}.
\]
Hence **every** number \(\gamma_\beta(z)\) in the rescaled sum is real. This argument is valid also for generic coefficients by embedding the finitely generated field of the displayed data in \(\mathbb C\), fixing a real algebraic root frame. No reality of the competing inverse has been assumed.

The kernel equation is \((M_*+g_*g_*^t)v=0\). Multiply by the parameter to power \(2L\) and take the limit. The rank-one term kills \(v_0\) since \(\lambda(v_0)=0\). It follows that
\[
                 \sum_{\beta\in S_0}
                   \frac{\gamma_\beta\gamma_\beta^t}
                        {\gamma_\beta(z)^2}v_0=0 .
\]
This is now a real positive semidefinite matrix. Its complex kernel is the common annihilator of all these roots, by the Hermitian quadratic form. This contradicts the choice of \(v_0\). It rules out \(h>a\).

## Finishing the critical count

At the original vertex, (7) already gives the unique coordinate solution. Since \(\lambda\) is regular its Weyl stabilizer is trivial. There is no chamber ambiguity. The \(q\) monomial lifts scale the target by the \(q\)-th roots of unity, so only the original lift has the prescribed nonzero target. At the opposite vertex invert the competing point. This preserves \(\Phi\), negates \(F\), preserves the kernel line and returns to the original vertex. The unique solution there can yield the negative target precisely when \(q=2\), in which case it gives the pair mate. This proves the asserted critical count. The argument explicitly allows inverse arcs over singular boundary faces, which a comparison of just the ordinary vertex charts would miss.

All other torus critical components are contracted, and no nonconical divisorial escape occurs. The [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) now yields the permutation and lower lift assertions from matching transpositions. Twisted inversion has finite fixed locus and no divisorial inertia even at escape by negation of its order vector, so ordered effective flips have even total. When there is only a translation kernel the total is trivial by the [inversion norm argument](GENERAL_ROTATION_FORMULA.md). There are enough blocks for the nonabelian matching argument. Here is a direct lower bound. Near the vertex solve \([F]=[\lambda]\) in the \(x_i\), using \(F/u=\lambda(1+\sum x_i)-\sum_i\alpha_i x_i+O(x^2)\). The derivative to the angular target has rank \(r-1\) with kernel spanned by \((a_i)\). Thus there is a smooth curve \(x_i=a_i s+O(s^2)\). At \(F=C\lambda\) the equation for \(C^q\) has a pole of order \(qa\) in \(s\). For large \(C\) this gives \(qa\) distinct local inverses, each with one compatible monomial lift. They are étale since the angular equations have independent derivatives and the radial function is unramified on the small punctured disk. Hence \(m\ge qa\). The effective number of blocks is at least \(a>2\), since half the sum of positive root heights in rank at least three exceeds two already using the simple roots and their sums on adjacent nodes.

## Degrees, returns and a larger family

See the [arrangement proof](RHO_ESCAPE_AND_DEGREE.md) for the degree and escape formulas, and the [transfer analysis](RHO_TRANSFER.md) for the remaining lift totals and Weyl returns. These arguments also show that passing to the unmarked and Lie bases preserves the effective answer. The [binomial character theorem](BINOMIAL_CHARACTER_CLASSIFICATION.md) identifies exactly which irreducible characters factor completely into torus binomials, and extends the determinant and fold arguments here to the other regular family. It also explains why the remaining singular cases compare with short-root subsystems.

## Independent checks

Run the [determinant and line test](tools/audit_rho_multiple.py) from this directory.

~~~sh
sage -python tools/audit_rho_multiple.py
~~~

The script expands the entire product of root strings first in the shifted edge chart and takes its normalized logarithmic Hessian by direct polynomial differentiation. Truncated convolution compares **all coefficients** of the initial form with (6) over the rationals. It includes \(A_3,B_3,D_4,F_4\), multipliers one and two and the additional regular binomial family in the two nonsimply laced types. This tests both parities of the central string and both two- and three-neighbor mechanisms. In particular the sign of the even central pivot matters: subtracting the mixed square gives \(\tau=1+4/(d(d+2))\).

For an independent end-to-end test take \(A_3,d=1\). In the ratio frame \(x_4=1\) use the full degree-six representation character \(\prod_{i<j}(x_i+x_j)\). Denote by \(F_i\) the three log derivatives subtracting the fourth log derivative. A prescribed target \(h\) corresponds to \(F=c h\), \(c^2=(x_1 x_2 x_3)^3\); each compatible ratio gives a unique effective point since the scalar choices satisfying determinant one and the required sixth power differ by the order-two kernel. The direct effective fiber at \(h=(1,5,31)\) has length 96 and nonvanishing Jacobian. For the affine line
\[
           h_1+7h_2+19h_3=1,\qquad h_3=31h_1+11h_2
\]
the actual residual determinant equations give 384 simple critical ratios. Multiplication by \(h_1\) on their algebra has characteristic polynomial the square of a squarefree polynomial of degree 192. These algebra tests use exact arithmetic modulo 65537. They include saturation by the actual denominators. Simplicity on that open permits characteristic-zero lifting, keeping at least the indicated numbers of distinct values. This checks attainment of both independent counts from the [arrangement proof](RHO_ESCAPE_AND_DEGREE.md). For branch degree one may also perturb the lifted line generically. Isolated transverse critical intersections persist, with distinct groups of target values still separated. Thus the lower bound needs no assertion about other points on the chosen line. The chosen affine offset matters, since a radial line might intersect a singular branch at the origin with high multiplicity. All checks passed.

An independent check of the determinant pole orders in that arrangement proof follows directly from (1) before dividing \(J\) by \(\Phi^{r-2}\). At escape multiply each angular row and column of \(M_0+gg^t\) by the transverse target coordinate \(y\). In the limit \(M_0\) so scaled has zero radial row and column, and its angular block is the invertible derivative \(Z\) of the arrangement log gradient at the limiting angular displacement. The radial component of the scaled \(g\) tends to minus the nonzero facet height \(h\). Hence the scaled determinant tends to \(h^2\det Z\), by expansion of the rank-one correction. Since \(\Phi\) has order one, the actual \(J\) has order \(r-2(r-1)=2-r\) in target units. At infinity the same calculation without angular scaling gives the nonzero leading coefficient from the angular log Hessian and the squared height. This recovers the pole order \(r\) there.
