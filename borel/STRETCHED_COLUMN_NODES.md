# Separating stretched vertex folds above singular exterior faces

## Theorem

Use the ordinary or dual stretch in the [vertex separation theorem](STRETCHED_VERTEX_SEPARATION.md) in B,C,D, with rank \(n\ge3\) (D from rank four). For the input \(\nu\) take an exterior column of length \(k\) in the transformed system, primitive in C. Use \(k\le n\) for B,C and \(k<n\) in D. In addition to the smooth-face cases of that theorem the same **full vertex separation** conclusion holds if the following condition is satisfied.

* In each residual rank \(n-s\), \(1\le s<k\), all singular zeros on the vector torus of the column of length \(k-s\) are ordinary nodes.

This includes \(k=n-1\) and \(k=2,3\), in addition to the top columns already handled. The condition is decidable from the [ordinary-node recursion](SIGNED_COLUMN_RECURSION.md), since failure is equivalent to a lower node in rank at most \(n-2\) of gap at least one. The condition tests the residual torus after removing the escaping coordinates. A positive-dimensional toric factor of an exposed face itself is allowed.

For \(k=n-1\) use the [Jacobi node theorem](SIGNED_COLUMN_DEGREES.md). For \(k=2\) a residual vector character can be singular only at pins, with nonzero Hessian diagonals there. For \(k=3\) the only possible obstruction by the recursion is positive gap for a residual vector node (lower ranks still have to exceed the deficit). Its first next moment is nonzero in the present range. Indeed B has no singular vector zero since its value at signs is odd. In C,D at a singular zero the residual rank \(r\) is even with balanced signs. The next moment is the earlier character's constant-term functional applied to \(X A\), or equivalently the sum of exterior coefficients at degrees two and zero, since the residual length is one. Its value in D is \(1-r\), and in C is \(-r\), both nonzero. Here the degree-two coefficient is \([z^2]\,(1-z^2)^r\) in D with an additional \(1-z^2\) factor in C. In the ordinary D range a residual vector rank is at least two. The recursion also deals with potential additional passive pin coincidences.

The result concerns an actual branch and all its competing critical points. Combine with the [B,C determinant theorem](STRETCHED_BC_DETERMINANT.md) or the [simply laced determinant theorem](STRETCHED_ADE_DETERMINANT.md) for the single residual divisor needed in the global monodromy application. All arguments below are project deductions. They use the same vertex construction and earlier character facts, and standard local Puiseux analysis.

The later [face Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md) also proves this theorem directly since the ordinary active nodes give only finitely many projective Hessians. In particular the trace argument there is a separate check on the possible zero coordinate in D. See the [separation audit](STRETCHED_SEPARATION_AUDIT.md).

## What remains after the smooth-face test

Use the vertex degeneration from the linked proof. The competing normal \(v\) tends to a general \(v_0\in\lambda^\perp\). The leading target points along the real regular weight \(\lambda\), and \(D^2\Phi\,v=0\). For a competitor of greater chamber height the leading face gradient vanishes. Whenever the scaled exterior factor has nonzero log differential at a face zero we are done by the mixed angular comparison there. The only new case is a singular zero of this factor.

In vector coordinates on a finite torus chart, the stretched character is a product of the root strings, a monomial and the exterior input evaluated at a common positive integral power of the vector variables. This holds for both dual stretches by direct comparison of vector roots. Finite covers for fractional monomials do not affect any log calculation. A singular exterior face zero requires \(1\le s<k\) escaping positions, as explained in the [column calculation](SIGNED_COLUMN_INERTIA.md). After orienting signs, use \(w_i\) equal to reciprocal \(x_i\) on these positions, where \(x_i\) uses the **powered** vector variable. Use additive log displacements \(z\) from the limiting points in the other positions. All derivatives are in the ordinary Euclidean vector log frame before powering, with any sign reorientation applied throughout, including to \(\lambda\). The point being tested is an ordinary residual node. In these coordinates write
\[
  R=\mathcal L\left(A(X)\prod_{i=1}^s(1+X w_i)\right),\qquad
        \Phi=B R .
\]
Here \(A\) is the varying product on the nonescaping positions in the notation of the column calculation. The factor \(B\) comprises monomials, the reciprocal boundary factors and the root arrangement. We call the two sets of log coordinates escaping and finite.

Every vanishing string is on a root either wholly finite, or a difference between two escaping positions of equal order and equal powered leading coefficient. Near the arc it contributes a factor \(\ell_\gamma\) times a unit, where \(\ell_\gamma\) is the centered log root variable with real differential \(\gamma\). None vanishes identically along the competing arc, since it would force a root-line target. All nonvanishing strings can be normalized to units by monomials. Their log derivatives of every fixed order are bounded. Consequently, with \(T=D\log B\),
\[
 T=\sum_\gamma\gamma/\ell_\gamma+O(1),\qquad
 T'=-\sum_\gamma\gamma\gamma^t/\ell_\gamma^2+O(1).                 \tag{1}
\]
We allow \(R=0\) along the arc. We never divide by it. Define \(U=D R\), where here \(D\) means log differentiation in all positions. The exact target and kernel equations reduce to
\[
      Y=F/B=U+RT,\qquad
       0=U'v+U\,T(v)+T\,Y(v)+R\,T'v .                            \tag{2}
\]
Write \(K\) for the order of magnitude of \(Y\), so its leading vector is a nonzero scalar times \(\lambda\), and \(Y(v)=o(K)\). We use positive magnitudes on a real positive Puiseux parameter tending to zero. The coefficients and vectors remain complex.

## Estimates at the node

Let \(H\) be the ordinary invertible Hessian of the residual character in the finite log variables at the limiting node. Let \(W\) be the largest magnitude of any squarefree product of \(g+1\) of the \(w_i\), where \(g\) is the residual moment gap. Put \(W=0\) when \(g+1>s\). Define
\[
                         Z=\max\big(W,\|z\|\big).
\]
Powers and inequalities involving \(Z,K,W\) below compare orders, with constants immaterial. In particular \(Z\to0\). It cannot be identically zero for a nonzero target, by the support calculation below. We have
\[
 R=O(W+\|z\|^2),\qquad
 \|U\|\asymp Z,\qquad U'_{\rm finite,finite}=H+o(1),\qquad
 U'_{\rm escaping,*}=O(Z).                                      \tag{3}
\]

To verify these bounds, the pure block support in the [local estimate](SIGNED_COLUMN_INERTIA.md) says that every term contains either two powers of the finite displacements (ordinary nodes), or a squarefree product of \(g+1\) escaping reciprocals. The latter pure terms have one common nonzero coefficient, by the definition of the gap. Thus finite derivatives are
\(H z+o(\|z\|)+O(W)\).
When \(W\) is comparable to \(Z\), the escaping gradient has size comparable to \(W\). Its leading terms are derivatives of the elementary cutoff face, since terms with two finite displacements are then negligible. These derivatives cannot vanish together at the leading torus point, and changing from reciprocal log coordinates to actual ones gives limiting units. When \(W=o(Z)\) use the finite Hessian. This proves (3), as well as the order bounds uniformly on short segments that keep the \(w_i\) at comparable magnitudes.

There are two sharper estimates along the vanishing roots. A finite such root acts by reflection fixing the powered center and preserving \(R\). Hence \(H\gamma=h_\gamma\gamma\) for a nonzero scalar. Also
\[
             \gamma^t U=h_\gamma\ell_\gamma+o(|\ell_\gamma|).     \tag{4}
\]
Indeed the indicated component is odd about that reflection wall and its transverse derivative tends to the indicated Hessian value. The reflection here can include the sign and phase changes needed to center log coordinates. On the powered torus the corresponding root takes value one, and the signed exterior character is invariant. On an escaping vanishing root the analogous estimate is
\[
                          \gamma^t U=O(|\ell_\gamma| Z).           \tag{5}
\]
Indeed when the two powered escaping variables coincide, interchanging them preserves \(R\). Integrate the escaping Hessian estimate over a segment to that equality. The factors \(\prod(1+X w_i)\) are symmetric. For any subset of the finite roots, \(H\) acts by a scalar on each orthogonal component of their span, since nonorthogonal eigenvectors of a symmetric matrix here must have the same eigenvalue.

If there are no vanishing roots, (2) in finite rows at order one gives \(H v_{\!0,\rm finite}=0\) by (3). This is impossible, as there are at least two finite positions in the singular case. Indeed the case of zero deficit has no node and otherwise the residual rank exceeds the positive deficit.

## Two facts about a real root arrangement

For a deepest set of vanishing roots with common scale \(\delta\), write \(E\) for its real span, complexified when needed. Their leading forms divided by \(\delta\) are \(\gamma(y)\) for a common \(y\in E_\mathbb C\). This follows by taking log displacements at that order and projecting, including for escaping variables by removing their common growth in the relevant differences. Put
\[
      L(y)=\sum_{\gamma}\gamma/\gamma(y),\qquad
      L'(y)=-\sum_\gamma\gamma\gamma^t/\gamma(y)^2,\qquad
      p=\#\{\gamma\}.
\]
Then \(y^t L=p\). The following two elementary facts will be used.

**Reality.** If \(L\) is proportional to a nonzero real vector, \(L'\) is invertible on \(E\). Rescale \(y\) to make \(L\) real and use the sum-of-squares identity for its imaginary part in the [mixed angular proof](STRETCHED_VERTEX_SEPARATION.md). The denominators become real and the negative root-square sum is definite on \(E\).

**A finite exceptional set.** Let \(H_E\) be invertible and act by a scalar on each orthogonal component of the roots. For any fixed vector \(\lambda_E\) the family
\[
             H_E y+L(y)=b\,\lambda_E,\qquad b\in\mathbb C           \tag{6}
\]
is finite over the \(b\)-line. Moreover both matrices
\[
      H_E+L'(y),\qquad
      H_E+L'(y)+(H_E y)L(y)^t                                    \tag{7}
\]
are invertible except at finitely many points of the family.

To prove finiteness exclude escape over bounded \(b\). If \(y\) diverges, take a nonzero leading vector \(y_0\) after scaling. Project off the span of roots annihilating it. Then \(H_E y_0\) is nonzero and survives the projection, while the remaining inverse linear terms tend to zero. This is impossible. A bounded \(y\) approaching a forbidden root wall is also impossible by the deepest-root calculation \(y_*^t L(y_*)=p_*>0\) on those approaching fastest. This proves properness by the graph criterion. The family is affine and hence finite.

At \(b=0\) rescale independently by the square root of the negative scalar of \(H_E\) on each orthogonal component. In the resulting variables the equations read \(L(y)=y\). Then
\[
       \|\operatorname{Im}y\|^2
             =-\sum_\gamma
                    \frac{\gamma(\operatorname{Im}y)^2}{|\gamma(y)|^2}
\]
makes \(y\) real. Thus the first matrix in (7) is invertible, reducing to \(I-L'\) up to scalar and sign on the components. Back in the original variables,
\((H_E+L')y=2H_E y\).
The second determinant therefore differs by the factor \(1+p/2\). The closed exceptional images on the \(b\)-line omit zero and hence are finite. This proves the assertion.

## Bounding cancellations and removing escaping roots

Let \(\delta\to0\) be the common scale of the deepest roots among **all** vanishing strings, with \(E,L\) as above. Then \(T\sim L/\delta\) and \(\delta^2T'\to L'\). We first prove
\[
                        K\gtrsim Z,\qquad |R|/\delta=O(K).         \tag{8}
\]
If \(K=o(Z)\), (2) and (3) require \(|R|/\delta\asymp Z\) and a leading cancellation of \(U\) with \(RT\). No escaping root can then belong to the deepest set, by (5) and the nonzero pairing of \(L\) on each component. Thus \(E\) is finite-coordinate. On \(E\), (4) gives \(U_E=\delta H_E y+o(\delta)\) by projection, so \(Z\asymp\delta\). Put \(\tau=\lim R/\delta^2\ne0\). The cancellation reads \(H_E y+\tau L=0\). Project the kernel equation (2) onto \(E\), noting \(Y(v)=o(\delta)\). The limit gives
\[
            (H_E+\tau L'+(H_E y)L^t)\,v_{0,E}=0 .
\]
After replacing \(y\) by \(y/\sqrt\tau\), this is the second matrix of (7) at \(b=0\). Its invertibility contradicts generality of \(v_0\), which annihilates no root. This proves the first assertion of (8), and the second follows by the triangle inequality from (2) and (3).

In fact **no escaping root can vanish**. Otherwise take the deepest escaping set, at scale \(\delta_e\ge\delta\). Denote its corresponding quantities by \(E_e,L_e\). By (5), \(U_{E_e}=O(\delta_e Z)\). Since \(\lambda\) is regular its projection onto \(E_e\) is nonzero. Thus \(K\asymp |R|/\delta_e\), forcing \(\delta_e\asymp\delta\) by (8), and \(L_e\) is proportional to that real projection. Project (2) onto \(E_e\) and divide by \(K/\delta_e\). The first term disappears by (3), the second by (5), and the third by \(Y(v)=o(K)\). Thus \(L_e'v_{0,E_e}=0\), impossible by reality.

## Analyzing the deepest finite roots

Now (4) applies on the whole deepest span \(E\). Projection of \(Y\) onto \(E\) has magnitude comparable to \(K\) because \(\lambda\) is regular.

If \(|R|/\delta^2\to\infty\), the term \(RT_E\) dominates \(U_E\), so \(K\asymp |R|/\delta\) and \(L\) is proportional to the real projection of \(\lambda\). Project (2) onto \(E\) and divide by \(|R|/\delta^2\). Again only the last term survives. Reality gives a contradiction.

If \(R=o(\delta^2)\), including identical vanishing, then \(K\asymp\delta\) by (4). The limit of (2) on \(E\) is
\[
                       H_E(I+yL^t)v_{0,E}=0 .
\]
But \(1+L^t y=1+p\ne0\).

The remaining case has \(R/\delta^2\to\tau\ne0\). Again \(K\asymp\delta\), now by (4), (8) and \(Z\gtrsim\delta\) from the finite displacements. Absorb \(\sqrt\tau\) into the common scale and replace \(y\) accordingly, so the limiting ratio becomes one. Then for some \(b\ne0\) the leading target equation on \(E\) is exactly (6), and the kernel equation there uses the second matrix of (7). Thus \(b,y,L\) belong to a **finite set independent of \(v_0\)**. The arrangement and the active centers also had only finitely many choices by the node assumption and the finite power lifts.

If \(\lambda\) has nonzero escaping projection, divide no further and take the limit in the escaping rows of (2). The Hessian rows there are \(O(Z)\), escaping components of \(T\) and their derivatives are bounded, and the escaped portion of \(U/\delta\) tends to the nonzero corresponding portion of \(b\lambda\). Hence \(L^t v_{0,E}=0\), impossible for general \(v_0\) as \(L\ne0\) is one of finitely many vectors supported only in finite coordinates.

## The possible zero coordinate in D

Only D now remains, with a single escaping position and \(\lambda\) supported in the finite coordinates. Indeed a regular signed weight has all coordinates nonzero in B,C, and at most one zero in D. For this part \(n-s=n-1\ge3\).

Let \(A_1\) be the complement of \(E\) in the finite space. The limiting finite rows of (2), acting on the finite portion \(v\) of \(v_0\), are
\[
 H v+ L'v + (b\lambda-L)L^t v=0,                                 \tag{9}
\]
extending \(L,L'\) by zero. Here \(U_{\rm finite}/\delta\to b\lambda-L\) by (2), independently of the detailed scales of the single reciprocal. Since (6) has reduced the choices to a finite set, (9) would have to hold for **all** \(v\in\lambda^\perp\) in the finite space.

We use two sign facts about the node Hessian in the D case.

* In a free value block, after orienting finite signs to a common powered coordinate, the Hessian is zero on the diagonal and constant nonzero off it. The entry includes the common squared change of variable. Its eigenvalues on the common direction and on differences have strictly negative real ratio. All vanishing root directions in that block are differences.
* If there are only pins, both signs must occur since the exterior trace at uniform signs is nonzero. The two scalar Hessian entries on the two pin blocks have strictly negative real ratio. Here is a direct trace proof of the latter fact. In the residual orthogonal vector space the sign point has two copies of each torus sign, in a diagonal orthonormal basis. On the exterior basis a squared infinitesimal plane rotation acts by minus one exactly on subsets containing one of the two positions, and zero otherwise. Summing over all planes gives a scalar, so the sum of its traces weighted by the sign point is zero. Opposite-sign planes contribute zero by swapping the two positions. Equal-sign planes of a given sign all contribute the same, equal to the corresponding Cartan second derivative up to one common nonzero factor. Both multiplicities are positive and both derivatives nonzero by the node condition, proving the sign claim.

Blocks have no mixed Hessian terms, and deepest roots do not connect different powered values. In a pin block all such roots are supported within that block.

If \(\lambda\in E\), equation (9) forces \(A_1=0\) by invertibility of \(H\) there. This leaves only pins, since a free block contributes a common direction outside \(E\). Each of the two pin blocks must have dimension at least two, as the roots in D are supported on pairs and must span each block. Write subscripts \(i=1,2\) for these blocks, and \(h_i\ne0\) for their Hessian scalars. In (9) the off-block matrix from block \(j\) to block \(i\) is
\((h_i y_i)L_j^t\), by (6). Both factors are nonzero. To annihilate \(\lambda^\perp\), each \(L_j\) must therefore be proportional to \(\lambda_j\), and so must \(y_j\). Write \(y_j=z_j\lambda_j\). On \(\lambda_j^\perp\) within the block, (9) gives
\(h_j I+L'_j=0\).
By real definiteness after scaling \(y_j\) to \(\lambda_j\), the scalar \(h_j z_j^2\) is positive real. From (6) and \(L_j^t y_j>0\) (the root count), \(b z_j\) is positive real too. Thus \(b^2/h_j>0\) for both blocks, contradicting their opposite signs.

If \(\lambda\notin E\), the complement \(A_1\) must have dimension one by (9) on \(A_1\cap\lambda^\perp\). Every vector on \(E\) is the projection of one in \(\lambda^\perp\), so
\[
                  H_E+L'+(H_E y)L^t=0
\]
as a matrix. This excludes two distinct orthogonal root components by the nonzero off-block term just used. Consequently \(H_E=h I\) for a scalar \(h\). Either all positions form one free block, or there are only pins with \(E\) filling one pin block and \(A_1\) the other single position. Indeed any free block needs at least two positions and uses one common direction in \(A_1\). Its remaining directions must then lie in \(E\), so there is no room for any other block. In either case \(H|_{A_1}=h_1 I\) with \(h_1/h<0\) real.

Apply the zero matrix on \(E\) to \(y\), using \(L'y=-L\). This gives
\[
         (p+1)h y=L,\qquad b\lambda_E=\frac{p+2}{p+1}L .
\]
Pairing \(L\) with \(y\) now gives \(b^2/h>0\) real. In the \(A_1\) row of (9) use
\(v_{A_1}=-\lambda_{A_1}(\lambda_E^t v_E)/\|\lambda_{A_1}\|^2\).
It gives \(bL=h_1\lambda_E/\|\lambda_{A_1}\|^2\), so also \(b^2/h_1>0\), again impossible.

This completes all greater-height exclusions. The original vertex and possible opposite are handled by the general vertex construction, proving the stated separation.

The argument uses the invertible residual Hessian twice, in (3)–(4) and in the last D analysis. At a nonisolated residual singular locus neither argument is automatic. The ordinary-node reduction for **unstretched** exterior degrees does not by itself settle these additional stretched competitors.
