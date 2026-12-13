# The last \(E_8\) mark, with the full leading cubic in the radial variable

## Result and outline

This proves the [stretched exceptional theorem](STRETCHED_EXCEPTIONAL_SEPARATION.md) at
\(\lambda=(m-1)\rho+m\omega_5\) in \(E_8\), for every \(m\ge2\). Thus all eight single fundamental inputs are covered. These are project deductions. The mark needs a nonordinary \(D_7\) face and three special \(E_7\) positions. One of those has no first or second pure radial term. We will keep its entire cubic, including the radial variable.

We use the [Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md), the [higher rank test and cubic argument](STRETCHED_E8_CUBICS.md), and the [node-seven proof](STRETCHED_E8_SEVEN.md). Those notes specify the normal degeneration and notation. All other subdiagrams were already treated in the exceptional proof.

## The fourth column of \(D_7\)

By the [signed column recursion](SIGNED_COLUMN_RECURSION.md) the only nonordinary zeros arise by adding one arbitrary position to a rank-six ordinary core. That core has one pin of each sign and two distinct free pairs, of gap two. The exact multiplicities and absence of other possible cores are checked below using the rational moment ideals.

When the appended trace differs from all four old traces and is unpinned, the Hessian is invertible on the six core positions. Indeed at each old trace its first nonzero moment has the old order and is multiplied by the nonzero difference with the appended trace, by partial fractions in that recursion. The only possible active vanishing strings are one difference line in each free pair, orienting the two entries to agree. Take the complement of those two lines in the six positions. It is invariant by reflection and the Hessian is invertible on it. Its dimension is four, the projection of \(\lambda^\perp\) has dimension at least three, and the projective matrices vary in at most one dimension. The moving complement test applies. At the finite set of coincidences or pin additions, every old value other than the one joined still contributes its nonzero Hessian block by the same moment rule. The finite Hessian test suffices.

## Three residual orbits in \(E_7\)

Use the fundamental character Gram matrix \(G\), the Jacobian \(J=J_5\) of column 5, and the singular quotient ideal \(I_5\) in the [exceptional proof](STRETCHED_EXCEPTIONAL_SEPARATION.md). The actual limiting target lies outside this face span since its radial direction is the root \(\omega_8\). The singular quotient has dimension one. Adjoin \(\operatorname{tr}J,\operatorname{tr}(J^2)\) to \(I_5\). This gives dimension zero. By the stronger rank argument, all points not satisfying these additional equations are excluded. Add all entries of \(JG\) also, since the finite Hessian argument handles the complement in that finite set. The resulting radical has quotient dimension three. The following three distinct character tuples exhaust its points.
\[
\begin{array}{c|c|c|c}
  & (X_1,\ldots,X_7)&\text{stabilizing system}&\text{first inward value}\\ \hline
 S&(-7,0,-35,350,0,27,0)& A_7&189\\
 P&(-1,0,25,-10,0,-9,0)& A_3+A_3&-9\\
 Z&(2,0,1,-1,0,0,0)& A_2+A_1+A_2&0
\end{array}
\]
Use radial coordinate \(u\) measuring loss of the powered simple root eight. Divide the powered input by its highest radial monomial to obtain \(R\), so \(R|_{u=0}=X_5\). The first inward coefficient is
\[
          F_1=X_5 X_7-\chi_{\omega_5+\omega_7}
                     =X_1 X_6-X_7^2+X_4+X_6+1.
\]
The following exact recipes and the checker at the end establish the table and jets.

* Write \(d_j=2(\mu,\omega_j)\) on \(E_7\) weights, with roots of square two. At \(S\) use torus evaluation \(i^{d_2}\), \(i^2=-1\). At \(Z\) use \(\exp(2\pi i(d_4+d_7)/12)\). At \(P\) use
  \(i^{d_2}\eta^{4d_2-2d_4}\)
  with \(\eta^{16}+4\eta^8+1=0\), taking a root in the factor used by the checker. Thus no assumption of compactness at \(P\) is made.
* For ordered simple roots of the three stabilizers, use respectively
\[
 (0,1,3,4,5,6,7),\qquad
 (0,1,3),(5,6,7),\qquad
 (1,3),(2),(5,6).
\]
  Zero denotes the negative highest root. Test the consecutive sums and count all roots of value one.
* Compute angular Taylor derivatives by the corresponding moments of the full weight list. Invariant theory here requires just permutation symmetry in each trace-zero block. Thus in degree two test one root square per block and all central entries. In degree three test a repeated root and its neighbor for each internal cubic, together with each root square times a central entry, and the pure central tensor. The first derivative vanishes by membership in \(I_5\). All quadratic terms vanish.
* At \(S\) the cubic is a nonzero multiple of the trace-zero sum of cubes. At \(P\) use central direction \(8\omega_2-4\omega_4\). The cubic is a sum of nonzero multiples of the two trace-zero sums of cubes plus the central variable times a nonzero multiple of each internal norm square. Its pure central cubic is zero.

## The first two positions

At \(S\) the pure-block argument in the [cubic proof](STRETCHED_E8_CUBICS.md) applies directly. At \(P\) use its one-extra-central-variable argument with the following modifications.

First the generic cubic contraction is still invertible. Near a nonzero central vector the internal Hessian block is invertible. Add a small generic displacement in one internal block. The central row now has a nonzero mixed portion linear in the displacement. Its Schur complement has nonzero quadratic term, a nonzero multiple of that displacement's norm square. This proves the assertion. At a solution of the limiting stationary system with at least one string edge, the same central row cannot vanish, since otherwise both internal positions would be zero. Thus the rank bound of two there also holds. For fixed nonzero central value both blocks are finite by the same shifted stationary lemma. At zero at least one block carries edges, and the other contributes at most one parameter by the balanced-sign test. So the stationary dimension bound of one is unchanged.

Second, compactness was used for an estimate when there are no vanishing strings. Here is a replacement. Let \(h\to0\) be the largest angular displacement in size. We need \(u=o(h)\), which suffices to make \(R=o(h)\), \(U=D R=o(h)\), with the leading angular Hessian from the cubic alone on dividing by \(h\). If instead \(h=O(|u|)\), \(R\) is asymptotic to \(-9u\). The log gradient \(g=D\Phi/\Phi\) has a nonzero limit since the radial direction pairs nontrivially with \(\lambda\). Its variation from this limit is \(O(|s|)\), where \(s^m=u\) is the unpowered radial variable. Indeed the angular face gradient vanishes quadratically at the center, so the log derivatives of \(R\) differ from their limits by \(O(|u|)\), and the other factors are monomials or chart units with variations \(O(|s|)\).

Write \(a_j\) for the strictly positive simple-root coefficients of the stretched weight and \(A=\sum a_j\). The target pole order in the vertex degeneration parameter \(\epsilon\) is \(A\). But \(\Phi\) has size \(|s|^{m-a_8}\) and \(g\) tends to a nonzero vector. This requires \(a_8>m\) and \(\operatorname{ord}_\epsilon s=A/(a_8-m)>1\). It would make the projective target constant to order one in \(\epsilon\), impossible. Indeed the original vertex expansion gives a nonzero linear projective displacement, represented up to common scalar by
\(\sum a_j\alpha_j/\alpha_j(v_0)\).
It cannot be parallel to \(\lambda\), since equal \(\alpha_j(v_0)\) are excluded by \(\lambda(v_0)=0\) and nonvanishing on each simple root. This proves \(u=o(h)\). With strings, reflection projection gives the required stronger estimates independently of compactness. This finishes the first two positions.

## The full cubic at \(Z\)

Let \(x=(a,b,h,d,e,z,w)\) now be angular log displacements in the ordered root directions \((1,3,2,5,6)\), followed by \(2\omega_4,2\omega_7\), **all multiplied by \(i\)**. This complex linear coordinate change simplifies the certificate. All Hessian statements can equivalently be read as bilinear-form statements in these coordinates. For reflection arguments use the underlying real Euclidean decomposition, complexified. Put
\[
 N(a,b)=a^2-ab+b^2,\qquad
 \begin{aligned}
 C_c&=-10656z^3-9936z^2w-3456zw^2-576w^3,\\
 Q_c&=720z^2+576zw+144w^2,\qquad L=-36z-18w.
 \end{aligned}
\]
Then \(R\) begins in total degree three with
\[
 \begin{aligned}
 D(x,u)&=C_0(x)+u Q(x)+u^2 L+u^3,\\
 C_0&=-36ab(a-b)-36de(d-e)+C_c\\
    &\quad +(288z+72w)N(a,b)-(216z+108w)h^2+72wN(d,e),\\
 Q&=-6N(a,b)+12h^2-6N(d,e)+Q_c .
 \end{aligned}                                                     \tag{1}
\]
Here \(D\) names a polynomial, and derivatives in what follows are written explicitly. We justify every layer.

* \(C_0\) follows from the invariant-moment tests specified above. In particular the two \(A_2\) cubic mixed derivatives \(aab,dde\) equal \(-72\). The adjacent roots are in the indicated order.
* \(F_1\) has zero value and differential. Its quadratic term \(Q\) uses root-square derivatives \((-12,24,-12)\) and central second derivatives \((1440,576,288)\) in the displayed frame.
* For the next layers, group the shifted Weyl numerator into Levi alternants. Through loss three the successive words are the identity, \(s_8,\ s_8s_7,\ s_8s_7s_6\). Indeed a minimal left Levi representative of loss at most three has length at most three by the positive inversion costs, starts with 8 unless empty, then must use the successive adjacent chain (the repeated braid would have Levi left descent). Direct reflection of \(\omega_5+\rho_{E_8}\) gives losses \(0,1,2,3\) and residual alternants for the characters
  \[
       X_5,\quad \chi_{\omega_5+\omega_7},\quad
              \chi_{\omega_5+\omega_6},\quad \chi_{2\omega_5}
  \]
  with alternating signs. The outside denominator is a unit series with constant one. At \(Z\) the first two characters have zero value and differential. The third has value zero and differential \(L\). The fourth has value \(-1\). Hence the denominator does not change these contributions in total degree three. These claims are tested by the same tensor-product and moment algorithm as the Gram calculation.

We record two exact facts about (1).

**Contraction.** For a general angular vector \(v_*\) the equation
\[
               D_{xx}(X,U)v_*=0
\]
in a nonzero pair \((X,U)\) is incompatible with \(D_x(X,U)=0\). Indeed by symmetry in the two angular arguments and linearity in the base point, \(C_{0,xx}(v_*)X=-U Q_{xx}v_*\). The first matrix is generically invertible, forcing \(U\ne0\). Normalize \(U=1\). At \(v_*=(0,0,0,0,0,1,2)\) it is invertible and the determined \(X\) fails \(D_x(X,1)=0\), as tested below.

**Stationary finiteness.** Take any nonempty set of vanishing strings from this stabilizer. Its product of centered linear equations, up to a nonzero scalar, is denoted \(P\). In each trace-zero block the edges form a complete multipartite graph. Thus up to internal permutations take
\[
      P=P_i(a,b)\,h^j\,P_k(d,e),\quad
      (P_0,P_1,P_2)=(1,(2a-b)(a+b),(2a-b)(a+b)(2b-a)),\quad
      j=0,1.
\]
These choices respect (1), since the cubic is Weyl-invariant. The two \(A_2\) blocks can also be exchanged with the central change \((z,w)\mapsto(-z,w+4z)\).

On \(P\ne0\) consider
\[
       D_x(x,U)+D(x,U)\nabla\log P(x)=0,\qquad D(x,U)\ne0.           \tag{2}
\]
Writing \(p=\deg P\), contraction with \(x\) and Euler give \(U D_u=(3+p)D\), hence \(U\ne0\). By homogeneity put \(U=1\). Then there are only finitely many solutions. Here is a reproducible rational certificate.

Write \(t=D(x,1)\). Put \(F=C_c+Q_c+L+1\), and
\[
 K=(288z+72w-6,\ -216z-108w+12,\ 72w-6).
\]
Let \(V=(N(a,b),h^2,N(d,e))^t\). The two central derivatives and the Euler equation determine \(V\) by the constant invertible matrix equation
\[
 \begin{pmatrix}K_z\\ K_w\\-6\quad12\quad-6\end{pmatrix}V
    =\begin{pmatrix}
      -F_z\\-F_w\\ (3+p)t-Q_c-2L-3
    \end{pmatrix}.
\]
The size-two block gives \(2 K_2 V_2+j t=0\). For each \(P_l\) above compute an eliminant \(B_l(k,t,N)\) in the lex ring with variables
\(q,a,b,k,t,N\)
in that order. Put \(f=-36ab(a-b)+k N(a,b)\), and use the ideal
\[
 (N(a,b)-N,\ qP_l-1,\ P_l f_a+t(P_l)_a,\ P_l f_b+t(P_l)_b).
\]
Take the first nonzero reduced Gröbner basis member involving only \(k,t,N\). With the original two block choices \(i,k\) now fixed, form in \(\mathbb Q[z,w,t,q]\)
\[
      (qt-1,\ 2 K_2 V_2+j t,\
                      B_i(K_1,t,V_1),\ B_k(K_3,t,V_3)).
\]
The checker gives dimension at most zero for every choice. This bounds \(z,w,t\). It also bounds the original positions: \(h^2\) is fixed, and for each \(A_2\) pair its quadratic invariant and its cubic invariant are fixed. The latter follows by contracting that block's equation with its own variables, since the degree of its \(P_l\) is fixed. In trace-zero coordinates these invariants determine the three entries up to permutation by the ordinary cubic equation. This proves finiteness.

At every solution the angular derivative matrix
\[
 D_{xx}+D\big(\nabla^2\log P-(\nabla\log P)(\nabla\log P)^t\big)    \tag{3}
\]
is nonzero. Indeed at \(U=1\) its central principal block is \(F_{zz},F_{zw},F_{ww}\), which do not vanish simultaneously by the three affine equations in the checker.

## Excluding the actual arcs at \(Z\)

Use \(H\to0\) for the largest size of the angular displacements and \(u\) together. Then \(R=O(H^3)\). The radial log derivative of \(R\) is \(O(H^3)\), the angular gradient \(O(H^2)\) and the angular Hessian \(O(H)\), with leading limits given by (1) on rescaling \(x,u\) by \(H\). A mixed angular and radial log derivative is \(O(H^2)\). The joint limiting projection \(v_*\) of the prescribed normal is general in the angular space, and the actual target divided by the factor \(B\) of the Hessian proof is \(Y=R g=O(R)\), by radial nonorthogonality.

If no string vanishes, the target and kernel equations (2) of the Hessian proof, scaled in angular rows by \(H^2,H\) respectively, give exactly the two equations excluded by contraction, since \(T,T'\) are bounded. Otherwise take deepest scale \(\delta\lesssim H\). Reflection integration gives
\[
                      R=O(H\delta^2)
\]
as before: the angular gradient projected on the deepest span is \(O(H\delta)\), while the corresponding block of \(T\) has size comparable to \(1/\delta\). If \(R=o(H\delta^2)\), then the gradient is \(o(H\delta)\), and the two scaled equations again contradict contraction.

If \(|R|\asymp H\delta^2\) and \(\delta=o(H)\), the [tighter-wall argument](STRETCHED_E8_CUBICS.md) applies. Indeed the limiting angular Hessian divided by \(H\) preserves the deepest root lines by reflection symmetry and their vanishing at the rescaled limit. Its variation on log displacements of order \(O(\delta)\) is \(o(1)\) after division. All mixed angular and radial log entries disappear. Thus integration and projection give the same zero-right-hand-side arrangement equation and its invertible matrix contradiction.

Finally if \(|R|\asymp H^3,\ \delta\asymp H\), every vanishing string is deepest. After scaling, the limiting tuple \((X,U)\) satisfies (2) here, with nonzero \(D,P\). This follows from the target equation after division by \(H^2\). After division by \(H\) in angular rows the kernel equation says exactly that (3) annihilates \(v_*\), by substitution of the target equation. Homogeneous normalization leaves the kernel unchanged. Stationary finiteness and nonvanishing of (3) exclude general \(v_*\). This completes the fifth mark.

## Checks

~~~sh
PYTHONPATH=src:tools sage -python tools/check_stretched_e8_five.py
sage -python tools/check_stretched_e8_five_alternants.py --full
~~~

Run here with assertions enabled. The first certificate includes the quotient ideals, full torus evaluation of all three residual tuples, tensor decompositions and the jet, contraction and elimination tests.

The second certificate checks (1) independently. Enumerate all 240 left cosets by the orbit of the eighth fundamental weight. For each loss at most three, fold the shifted image to the Levi dominant chamber with sign. This verifies the complete list of contributing numerator layers. Then expand each signed \(E_7\) Weyl numerator and the Levi denominator directly, traversing all 2,903,040 regular orbit positions each time. The denominator vanishes to order seven on each chosen ray, from the seven positive stabilizing roots. Thus at inward degree \(j\) the numerator coefficients below degree \(10-j\) must vanish, and that leading coefficient divided by the denominator's seventh coefficient must equal the corresponding angular form in (1). Since all earlier total degrees vanish, the remaining denominator unit does not affect the test. The full option uses twelve exact rational directions in the indicated frame and verifies interpolation rank for the entire invariant cubic, quadratic, linear and constant spaces. This calculation avoids tensor products and the quotient coordinate formulas.

This argument uses the actual first three layers and explicit finite ideals. It supplies no automatic extension to arbitrary starting weights.
