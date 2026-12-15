# A polynomial-curve obstruction to hidden vertex folds

**Status.** Project deduction, partial. This compares *complex* competing critical inverses. It does not require a compact real form or an arithmetic specialization. The goal is to strengthen a monodromy statement to geometric uniqueness of a folded inverse modulo deck mates. Odd parity alone does not imply this stronger conclusion.

**Exceptional consequence.** The weighted theorem below and [the mixed-Hessian exclusion](CROSS_HESSIAN_SEPARATION.md) together eliminate every nonzero full face Hessian for strictly dominant E6, E7 and E8 weights. The main unresolved case has order at least three.

## Result

Use a strictly dominant weight \(\lambda=\sum a_i\alpha_i\) in rank \(r\ge3\), \(a_i>0\), \(A=\sum a_i>1\). Let \(\Phi\) be its character, \(F=D\Phi\) its logarithmic gradient on the effective torus. Follow the general [vertex fold](STRETCHED_VERTEX_SEPARATION.md). The reduction there gives just the expected inverse or deck mate among competitors of chamber height at most \(A\). Any other competitor \(s\) has height \(h>A\) and limits, after removing its leading monomial, to a singular zero of a reduced proper face. Write \(w\) for its growth vector in the *original* frame, so \(s=\epsilon^{-w}\) times a vector of Puiseux units. Let \(H\) be the actual face log Hessian at its limiting angular point, in the same frame, including all factors of that face.

**Exclusions.** Such a higher competitor is impossible in either situation

* the image of \(H\) modulo \(\mathbb C\lambda\) has dimension at least two
* \(w\cdot\lambda\ne0\) and \(H\ne0\).

No finiteness of the set of projective face Hessians is assumed. These first exclusions leave zero Hessians and the orthogonal growth case with projected rank at most one.

The proof actually applies to suitable Laurent potentials with the same simple first lowerings and reduced faces. We use no Weyl PDE in the first two exclusions. For the earlier vertex reduction and the representation normalization see the [vertex proof](STRETCHED_VERTEX_SEPARATION.md), the [double-transitivity note](DOUBLE_TRANSITIVITY_THEOREM.md) and the [explicit Springer torus formula](https://arxiv.org/abs/1701.01538).

## The limiting support and its projections

Choose any source vector \(\nu\) with \(\lambda(\nu)=1\). For scaled targets
\[
                    F=\epsilon^{-A}(\lambda+\epsilon Y),\qquad Y(\nu)=0,
\]
the limiting branch in transverse target space \(\lambda^\perp{}^*\) has the following support description. Here \(\lambda^\perp\) means the kernel of \(\lambda\) in the source log frame. Up to harmless constants and a local choice of root,
\[
              P(v)=c\prod_i\alpha_i(v)^{a_i/A},\qquad
              Y=dP|_{\lambda^\perp}(v).
\]
Indeed, put \(x_i=t^{-\alpha_i}=\epsilon X_i\) in the vertex chart. The leading radial equation imposes \(\prod X_i^{q a_i}=1\), \(q\) the central order, and the transverse equation is \(Y=-\sum X_i\alpha_i\) modulo \(\lambda\). A normal \(v\) at a critical projection satisfies \(X_i\alpha_i(v)\propto a_i\). Eliminating \(X_i\) gives the formula. For a general real normal off the root walls the differential of \(dP\) has only the radial kernel. Indeed \(D^2P/P\) is minus the weighted covariance of the linear forms \(\alpha_i/\alpha_i(v)\), with positive weights \(a_i/A\). The projection is a simple fold there. One can see this by differentiating the product relation twice in the kernel direction \(X_i\mapsto X_i+t a_i\), whose second log derivative is \(-q\sum a_i^3/X_i^2\ne0\) generically. Thus there is a local algebraic analytic defining function \(b(\epsilon,Y)\) continuing a smooth germ \(C\) of this limiting branch near a general \(y\). This follows by implicit lifting of the radial and transverse equations and the simple critical point. Equivalently use Section 2 of the double-transitivity note. Fractional powers can always be cleared in the parameter. Normals on \(C\) are precisely the \(v\) in this parametrization, projectively.

**Polynomial-curve lemma.** Let \(L\subset\lambda^\perp\) be any complex subspace meeting the complement of the walls. If a polynomial vector \(\gamma(z)\in L^*\) has, at its general point, a lift
\[
                      \gamma(z)=d(P|_L)(v(z)),
\]
then it is constant. Only an algebraic lift is needed. Existence over the generic point suffices, since the support equations are algebraic after taking powers and have a solution over a finite extension. In particular this applies to an analytic arc satisfying these algebraic equations generically.

To prove it, approach \(z=\infty\) in Puiseux series, choosing a projective representative tending to \(v_*\ne0\). The derivative is homogeneous of degree zero and all choices of branch differ by constants. Away from the arrangement the derivative stays bounded. Hence a nonconstant polynomial requires \(v_*\) on the arrangement, where \(P(v(z))\to0\). But
\[
   \gamma(z)(v_*)=P(v(z))
       \left(\sum_{\alpha_i(v_*)\ne0}a_i/A+o(1)\right).
\]
The sum is positive because the forms span. A nonzero polynomial cannot tend to zero. This proves the lemma over the complex numbers even for singular or multiple projections of the support. In particular the smooth germ \(C\) contains no germ of an affine line.

**Repeated-pullback test.** If \(0\ne\ell\in(\lambda^\perp)^*\), \(B(0)=0\) is a polynomial vector in variables \(Z\), and \(B\) is nonconstant modulo \(\ell\), then
\[
                    b(0,y+u\ell+B(Z))
\]
does not have a square divisor through \((u,Z)=0\). It is nonzero even with \(Z=0\), by the line assertion. Otherwise restrict \(Z\) to a general line \(z Z_0\). The square remains a nonunit square. By Weierstrass preparation it gives a repeated root \(u(z)\), finite over the \(z\)-germ. The normal \(v\) there annihilates \(\ell\) by differentiation in \(u\). Put \(L=\ker\ell\subset\lambda^\perp\). Restricting the support relation to \(L\) gives exactly the polynomial curve forbidden by the lemma. For a formal square one gets the same conclusion, since algebraic equations with a solution over a formal Puiseux extension also have a solution over the algebraic closure of the rational function field.

## Why a competing fold supplies a square

At a general branch value all competing critical inverses are over the smooth branch and map onto it generically. The pullback of a local branch equation vanishes doubly along their critical germ, since the image tangent hyperplane contains the differential image. This requires only separability and finiteness near the general nonconical branch. For finiteness use the [escape result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Alternatively one may use the fold structure when the determinant is generically reduced.

We use this property after parameter-dependent substitutions through the moving inverse. Assume the resulting series in the cleared parameter and source variables has nonzero reduction. Its reduction still has a nonunit square through the origin. For a direct justification, prepare in a general source direction with nonzero restriction at parameter zero. The discriminant of the resulting monic polynomial in that direction vanishes identically. Indeed a repeated formal divisor through the moving origin forces a repeated factor of the prepared polynomial over the fraction field with the other variables adjoined, by Weierstrass division. Explicitly prepare that divisor after inverting the parameter. It is regular in the chosen direction because the whole function is. The square of this second monic polynomial divides the original prepared polynomial in the power-series ring. Ordinary polynomial division by the monic square gives the same zero remainder by uniqueness of Weierstrass division. Thus the discriminant also vanishes after reduction. The monic polynomial reduces to a distinguished polynomial, so a repeated factor remains through the origin by unique factorization. A direct substitution cannot erase the square by vanishing identically since reduction is assumed nonzero. See also [the compatibility argument](E8_HARMONIC_BOUNDARY.md).

Write \(D=h-A>0,\ \tau=\epsilon^{D+1}\). Center logarithmic displacements \(X\) at the competing inverse and set
\[
 f(\epsilon,X)=\epsilon^h\Phi(s\exp X),\qquad G=d_X f .
\]
Both are regular in the cleared parameter, and \(f_0=f(0,\cdot)\) is the limiting face (including its monomial). We have \(G(0,0)=0\), \(d_XG(0,0)=H\), \(w\cdot G(0,X)=h f_0(X)\). At the moving center
\[
 G(\epsilon,0)=\epsilon^D\lambda+\tau(y+o(1)).
\]
Choose the radial normalization above, or change \(\epsilon\) by a unit tending to one to make the prescribed radial magnitude exact. Suppose a substitution \(X(\epsilon,u,Z)\) reduces the transverse change divided by \(\tau\) to \(u\ell+B(Z)\), and the radial magnitude \(R=G(\nu)/\epsilon^D\) still tends to one. Then the branch equation pulled back is
\[
 b\left(\epsilon R^{-1/A},
        R^{-(A-1)/A}G|_{\lambda^\perp}/\tau\right).
\]
Its reduction is the expression in the repeated-pullback test. This excludes any such substitution with the stated nonconstancy modulo \(\ell\). In particular \(X=\tau X'\) works directly whenever \(H\) has projected rank at least two. This proves the first exclusion.

## A fast direction and the next scale

Suppose \(H\ne0,\ w\cdot\lambda\ne0\). Use \(\nu=w/(w\cdot\lambda)\). Since \(Hw=0\), the restriction of the Hessian quadratic form to \(\lambda^\perp\) is nonzero. By the first exclusion the projected image has dimension one, a line \(\mathbb C\ell\). Restrict displacements to \(\lambda^\perp\).

On that slice \(f_0\) is reduced because \(f_0(X+tw)=e^{ht} f_0(X)\) and the face is reduced. The gradient components of its restriction have no common hypersurface through zero. Such a component would have constant critical value zero and be repeated. Also these components do not always give vectors on the fixed line \(\mathbb C\ell\), since then the restricted germ depends on one linear coordinate and cannot have a reduced singular zero.

Choose \(e\in\lambda^\perp\) with \(H(e,e)\ne0\), so that on
\(G(0,X)(e)=0\)
the restricted gradient is nonconstant modulo \(\ell\). Such a choice exists. Otherwise a fixed nonzero component modulo the line would vanish on each of these smooth hypersurfaces. There are infinitely many distinct hypersurface germs, since any finite list would force one of their equations to divide \(G(0,X)(e)\) for a spanning set of \(e\), a common divisor.

Solve for the displacement along \(e\) by
\[
            G(\epsilon,X)(e)-G(\epsilon,0)(e)=\tau u .
\]
Write \(Z'\) for the remaining free source coordinates on the slice. First take \(u=0\). The transverse change is a regular series in \(Z'\) and the parameter, vanishing at \(Z'=0\), with a nonconstant term at parameter zero. Choose \(q'>0\) so that at \(Z'=\epsilon^{q'}Z\) the transverse change first has order \(D+1\). Explicitly take the maximum of \((D+1-\operatorname{ord}c_j)/j\) over positive degrees \(j\), where \(c_j\) is the homogeneous coefficient vector with valuation taken entrywise by minimum. This maximum exists. The reduction after dividing by \(\tau\) is a nonzero polynomial vector \(B(Z)\) annihilating \(e\), hence nonconstant modulo \(\ell\).

We check the radial component since otherwise the support in the test could change. At \(u=0\) take total \(Z\)-differentials and log parameter derivatives (dots), put \(W=-\dot s/s=w+o(1)\) in log coordinates. Symmetry of the log Hessian gives the exact relation
\[
             d_ZG\cdot(W-\dot X)=(hG-\dot G)\cdot d_Z X.
\]
The right side is \(O(\tau)\), since displacements lie in \(\lambda^\perp\). The transverse part of \(d_ZG\) is \(O(\tau)\) too. Now \(W-\dot X\to w\), so nonorthogonality makes the radial change \(O(\tau)\), using zero change at \(Z=0\). Restoring \(u\) changes all components only by \(O(\tau)\). Indeed the implicit derivative gives, after division, precisely \(uH e/H(e,e)\) in the limit. Its transverse projection generates \(\mathbb C\ell\). This gives the prohibited substitution and proves the second exclusion.


## Stronger theorem for exceptional simply laced groups

Here is an extension that does **not** need \(w\cdot\lambda\ne0\). It uses two hypotheses

1. Every \(a_i>1\).
2. The restriction of the limiting face to \(\lambda^\perp\) is reduced through zero.

Under these hypotheses a hidden competitor must satisfy
\[
                         H|_{\lambda^\perp\times\lambda^\perp}=0 .
\]
In particular the full Hessian has rank at most two and can only be a sum \(\lambda\ell^t+\ell\lambda^t\).

Both hypotheses are automatic for strictly dominant weights in \(E_6,E_7,E_8\). For the first, the minimum simple-root coefficient of \(\rho\) is respectively \(8,27/2,29\) (inverse Cartan row sums), and all inverse Cartan entries are positive. For the second, no regular weight in these groups lies in a rank-two root span. Indeed the roots perpendicular to a root form respectively \(A_5,D_6,E_7\). Two orthogonal roots still admit a common perpendicular root in these systems. For two nonorthogonal nonparallel roots a common perpendicular also exists. Up to a sign change and Weyl conjugacy they are adjacent simple roots. They are the simples of their parabolic plane, by choosing a general point in the perpendicular complement and then a chamber at that point. Adjacent pairs are conjugate along the connected diagram by the \(A_3\) Weyl moves. Choosing an end pair in any of these diagrams gives the required orthogonal root directly.

Project the face polytope modulo \(\mathbb C\lambda\). Each projected vertex lifts to just a vertex and each projected edge to just an edge. Otherwise the exposed preimage has a root direction parallel to \(\lambda\) or a two-dimensional root span containing it. In particular there is no vertex cancellation after restricting to any translated subtorus with log space \(\lambda^\perp\). Every edge polynomial is a monomial times a simple string with its variable rescaled, possibly powered by a lattice index. Its zeros are simple in characteristic zero. Consequently the restricted face is reduced. Indeed a repeated nonunit factor would give a repeated nonunit factor on an edge, by exposing a general edge of its polytope and using the Minkowski sum rule (the other summand then exposes a point or parallel edge). This test concerns the full restricted Laurent polynomial, including any singular point and any monomial normalization.

For an independent finite check, [this script](tools/check_single_fold_root_planes.py) generates every root in the Cartan frame, sums the positive roots and checks every nonparallel pair. The minimum counts of common perpendicular roots in order are 12, 26 and 60. The analytic argument is separate.

### Weighted support has no lines

Put \(\beta=(A-1)/A\). For any \(L\) as in the polynomial-curve lemma consider the family
\[
               (R,Q)=\bigl(R,R^\beta d(P|_L)(v)\bigr),
               \qquad R\ne0,\quad\prod_i\alpha_i(v)\ne0.
\]
No nonconstant affine line has its **general** point in this family. Constant \(R\) follows from the polynomial-curve lemma. Otherwise take \(R=t\) and approach infinity with a lifted normal \(v(t)\). Choose its projective representative to have minimum component order zero in \(1/t\). Write \(b_i=\operatorname{ord}\alpha_i(v)\ge0\) and \(p=\sum a_i b_i/A\). For each occurring order \(b\), let \(z_b\in L\) be the coefficient of \((1/t)^b\) in that representative. Pairing \(Q\) with \(z_b\) gives a nonzero leading term of growth degree
\[
                        m_b=\beta+b-p .
\]
Indeed forms with higher order vanish on \(z_b\), forms of lower order give lower growth, and forms with order exactly \(b\) give a common leading scalar times the positive sum of their \(a_i/A\). Since \(Q\) is affine linear, \(m_b\in\{0,1\}\). Thus \(\sum_i a_i(1-m_{b_i})=1\), impossible if every \(a_i>1\). This argument forbids lines admitting lifts generically. It does not need a statement about arbitrary lines on the closure.

### Polynomial gradient images contain lines

For any complex polynomial \(p\) on a vector space \(V\) with nonconstant gradient, the closure \(M\) of \(dp(V)\subset V^*\) is swept out by affine lines. Here are details to avoid any generic nondegeneracy assumption on the polynomial.

Let \(y=dp(x)\) and use general smooth points. By generic smoothness the Hessian has image \(T_yM\). Its kernel is \(K_y=(T_yM)^\perp\) by symmetry. Thus each general gradient fiber is locally an open part of a translate of \(K_y\), because its tangent is constant there. Polynomiality extends the constant-gradient identity over the full translate. Take a local inverse section \(x(y)\) and any local section \(n(y)\in K_y\). For every complex \(t\),
\[
                 dp(x(y)+t n(y))=y .
\]
Differentiate in \(y\). The derivative \(dx+t\,dn\) is invertible modulo \(K_y\), since the Hessian there kills \(K_y\) along that whole translate. It follows that \(dn:T_yM\to V/K_y\) is singular. Otherwise the nonconstant determinant polynomial has a complex zero.

On the conormal bundle of the smooth open of \(M\) consider \((y,n)\mapsto(n,n\cdot y)\). The differential has nonzero kernel at a general point. Indeed choose a nonzero tangent in the kernel of \(dn\bmod K_y\) and compensate the change of \(n\) by varying it vertically in \(K_y\). The second coordinate also stays fixed to first order. Let \(d<\dim V\) be the image dimension. At a general image point every tangent \((\dot n,\dot c)\) satisfies \(\dot c=\dot n\cdot y\) for each general preimage, by smoothness and the conormal relation. These are \(d\) independent affine equations on \(y\), since a vertical tangent has to be zero. Their solution space has dimension \(\dim V-d\), precisely the general fiber dimension. Thus it is filled densely by the fiber and lies in \(M\). This elementary duality argument also covers \(M=V^*\), with zero conormal. In particular a dense constructible subset of \(M\) contains the general point of some nonconstant line.

### Proof by weighted rescaling

Write \(S=\lambda^\perp\). Suppose \(H|_{S\times S}\ne0\). By the first exclusion the projected image is one-dimensional. As before choose \(e\in S\) with \(H(e,e)\ne0\) such that the restricted gradient on \(S\) varies modulo its initial line along \(G(0,X)(e)=0\). The same argument works since we have separately established reducedness on \(S\). Use
\[
               \ell=(H e)|_S/H(e,e),\qquad L=\ker\ell\subset S,
               \qquad X=\epsilon T\nu+Z+a e,\quad Z\in L .
\]
Solve
\(G(\epsilon,X)(e)=G(\epsilon,0)(e)+\tau u\)
for \(a\). At \(u=0\), consider the functions
\[
             R=G(\epsilon,X)(\nu)/\epsilon^D,\qquad
             Q=G(\epsilon,X)|_L/\tau .
\]
They are exactly the gradient in \((T,Z)\) of the reduced potential
\[
          \frac{f(\epsilon,X)-a G(\epsilon,0)(e)}{\tau}.
\]
This is why the extra factor \(\epsilon\) in the radial source displacement matters.

Replace the whole tuple \((T,Z)\) by \(\epsilon^{q'}(T,Z)\) at the first scale where both \(R,Q\) remain finite and at least one has nonconstant reduction. Such a positive \(q'\) exists by the same coefficient-maximum argument. The original coefficient valuations are bounded below, and at \(T=0\) an unscaled transverse coefficient of \(Q\) has negative valuation by choice of \(e\). Thus the leading pair \((R_0,Q_0)\) is polynomial. Its Jacobian is symmetric because of the common scaling of all variables. Hence it is itself a nonconstant polynomial gradient (integrate along lines).

Restore \(u\). This changes \(X\) by order \(\tau\), so the limits \(R_0,Q_0\) do not change. Indeed \(R\) has the extra \(\epsilon\) and \(H(e,L)=0\). The remaining transverse target component on \(e\) changes by \(u\) exactly. At the origin \(R_0=1\) and the whole target is centered on \(y\). The branch pullback therefore reduces to
\[
 b\left(0,\ R_0^{-\beta}
       [\widetilde Q_0+(y(e)+u)\ell]\right),
\]
where the tilde means extension by zero on \(e\). Its restriction to the \(u\)-axis is nonzero by the polynomial-curve lemma. Its nonunit square thus supplies a repeated \(u\)-root over general nearby \((T,Z)\), as in the repeated-pullback test (prepare in \(u\)). At that root the normal belongs to \(L\). Consequently the general point of the gradient image \((R_0,Q_0)\) belongs to the weighted support family on \(L\). For precision this is a constructible condition by algebraicity after clearing powers. The formal Weierstrass relation gives a lift at the generic point after a field extension, enough to obtain membership on a dense constructible subset. But the image is swept by lines and the family admits none. This contradiction proves the stronger theorem.

**Remaining gap.** The argument needs an eliminable fast direction. The mixed-Hessian argument in the companion note supplies one when the full Hessian is nonzero. When the full Hessian vanishes completely the first nonconstant weighted gradient can be nonlinear in every direction. A repeated pullback could then live on *part* of a polynomial gradient image. Ruledness of the entire image says nothing comparable about its discriminant. Thus the unconditional single-fold statement does not yet follow.

