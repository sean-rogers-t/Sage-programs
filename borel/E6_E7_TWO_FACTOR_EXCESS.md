# Two interacting derived factors in \(E_6\) and \(E_7\), with a factor of rank at least three

Take the complex, simply connected group and its adjoint generalized Cayley map. On a dense open of the centralizer-exact target stratum, the table gives the set of excess dimensions of the actual regular group fiber. Adding the number of roots of the derived Levi gives the component dimensions. For a component of a Levi with a \(D\) or \(E\) derived factor the existing [unit derivative exclusion](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md) applies, so this note treats the remaining all-\(A\) factors.

| Type | Derived factors | Standard representatives and orbit sizes | Generic excess |
|---|---|---|---|
| \(E_6\) | \(A_3+A_1\) | 1245 (4) | empty |
| \(E_6\) | \(A_4+A_1\) | 12346 (2) | empty |
| \(E_7\) | \(A_3+A_1\) | 1245 (9), 2457 (2) | \(\{0\}\) in both |
| \(E_7\) | \(A_4+A_1\) | 12346 (5) | empty |
| \(E_7\) | \(A_3+A_2\) | 13467 (3) | \(\{0\}\) |
| \(E_7\) | \(A_4+A_2\) | 123467 (1) | empty |
| \(E_7\) | \(A_5+A_1\) | 124567 (1) | \(\{1\}\) |

## A common elimination and its root justification

For each retained path \(A_p\) use its fundamental characters, in order along the path. An external root has derived projection of squared length strictly less than two, with roots normalized to length squared two. On each \(A\) factor its possible nontrivial highest weights are fundamental. Thus each external constituent contributes at most one factor from each retained path. The internal adjoint contributes the product of the two endpoint fundamental characters minus one, including the square of the fundamental character minus one on \(A_1\). The charge of each root is given, up to a finite central lattice change, by its coefficients at omitted simple roots. Include the central Cartan summand.

In particular the two endpoint variables \(x,\bar x\) of the larger path occur as \(x\bar x+P x+Q\bar x\). Completing the product eliminates both with no denominator and subtracts \(PQ\) from the constant-in-\(x,\bar x\) part. The central derivatives before and after this substitution agree modulo the eliminated equations. Write \(T(a)=a+a^{-1}\). The [exact root and transfer checker](tools/check_e6_e7_two_factor_excess.py) verifies each reduced polynomial below. It enumerates all standard subsets of the indicated types; starting from each representative it applies the longest Weyl element of each one-node enlargement to exhibit conjugacy paths. Thus the numbers in the table record actual transfers. No criterion that identical diagrams must be conjugate is needed. The two \(A_3+A_1\) models in \(E_7\) are both retained.

## The constant scalar and the disappearing target directions

In \(E_6/A_3+A_1\) the residual is \(T(a)t(m-T(a^2b^2))-2\), with independent central parameters \(a,b\). Shift \(m\) by \(T(a^2b^2)\). Off \(T(a)=0\) the critical value is constant; on the zero divisor the scalar is still constant and the central moment can have only an \(a\) component. Neither image is dense.

For \(E_6/A_4+A_1\) the residual is \(t(am+a^{-1}n)+t^2-2\). It gives \(t=0,\ am+a^{-1}n=0\), and the central moment vanishes on every solution.

For \(E_7/A_4+A_1\) the residual is
\[
 am(t+b)+a^{-1}n(t+b^{-1})
 -T(a^5b^2)t-T(a^5b)-2 .
\]
The multipliers force \(b=\pm1,\ t=-b\). On each resulting \(a\)-torus the scalar value is \(-2\). Along the stationary set, the \(a\) derivative vanishes because differentiating the constant scalar agrees with the central derivative there. Explicitly the \(t\) equation determines \(am+a^{-1}n=T(a^5)\), and the logarithmic \(a\) derivative of the other scalar terms cancels when \(t=-b,\ b^2=1\). The central moment lies on a line.

For \(E_7/A_4+A_2\) the residual is \(amv+a^{-1}nu-a^5u-a^{-5}v-2\). The \(m,n\) equations set \(u=v=0\), leaving critical value \(-2\) and zero central moment.

## Three occupied models with zero excess

For the \(E_7/A_3+A_1\) representative \(1245\) choose independent central parameters up to finite isogeny and put \(A=T(U),\ B=T(V),\ C=1+T(W)\). The residual is
\[
 m(At+B)-C(t^2+ABt+A^2-1)-2.
\]
On \(A\ne0\) the critical incidence is a graph with scalar \(-C(A^2-1)(1-B^2/A^2)-2\). Its logarithmic Hessian at \(U=1,V=2,W=1\) has diagonal entries \(-117/8,\ 153/4,\ 27/8\), so its central gradient dominates. At \(A=0\) compatibility forces \(B=0\), a central codimension-two locus. Where \(C\ne0\), \(t=0\), and only \(m\) is free. When \(C=0\) as well, the central locus is finite and two variables are free. Both boundaries have dimension at most two and cannot dominate the three-dimensional target.

For the other \(E_7/A_3+A_1\) representative \(2457\), use the regular \(A_3+A_3+A_1\) system. Write \(A,P,B\) for the three fundamental characters on the complementary \(SL_4\) torus, with \(P\) its exterior-square trace. The residual is
\[
 mP+(1-AB)t^2+AB-3.
\]
The root check verifies this independently: for three independent parameters \(U,V,W\) up to a finite torus change, \(P=T(U)+T(V)+T(W)\) and \(AB=4+T(U)T(V)+T(V)T(W)+T(W)T(U)\). One can take \(U=v_1v_2,V=v_1v_3,W=v_1v_4\) for determinant-one eigenvalues \(v_i\).

The multiplier forces \(P=0\). On \(AB\ne1\), \(t=0\), and the target map on the \(m\)-line bundle over the surface is \(D(AB)+mDP\). At \(U=V=1,\ T(W)=-4\), one has \(AB=-8\). The logarithmic gradient \(DP\) is nonzero in the \(W\) direction and the restriction of the logarithmic Hessian of \(P\) to the tangent directions \(U,V\) is \(\operatorname{diag}(2,2)\). Consequently the coefficient of \(m^2\) in the target Jacobian determinant is nonzero, proving dominance; the source has dimension three. On \(P=0,\ AB=1\) the characteristic polynomial is \((\lambda-A)(\lambda^3-A^{-1})\). The eigenvalues are \(A,r,r\omega,r\omega^2\) with \(r^3=A^{-1}\) and \(\omega\) a primitive cube root. Thus this central locus is a union of translated one-dimensional subtori. The scalar value is constant on each and both \(m,t\) are free. Along each torus the central covector annihilates its fixed tangent direction. Finitely many intersection points with two free variables also have nondense image. This excludes the entire boundary from a generic target.

For \(E_7/A_3+A_2\) take independent \(U,V\) up to finite isogeny, \(C=1+T(V)\). The residual is
\[
 m(u/U+Uv)-C(uv+U^2u+v/U^2)-2.
\]
The \(m,u\) equations eliminate \(u,m\) through a Laurent unit. Shifting the remaining variable gives \(C(w^2-h(U))-2\), with \(h(U)=(U^3-U^{-3})^2/4\). Where \(C\ne0\) only \(w=0\) occurs. At \(U=2,V=1\) the logarithmic Hessian of \(-Ch-2\) has diagonal entries \(-110619/64,-3969/128\), giving dominance. Where \(C=0\) the \(U\)-component of the moment always vanishes, also on the entire free \(w\)-line.

## The surviving one-parameter family

For \(E_7/A_5+A_1\), let \(u\) be the derived \(SL_2\) trace, \(P=zu+z^{-2}\), \(Q=z^{-1}u+z^2\). From the \(A_5+A_2\) branching the residual is \(x_2P+x_4Q+PQ-2\), with the unused \(SL_6\) fundamental character \(x_3\). The two multiplier equations give \(z^6=1,\ u=-z^{-3}\) scheme-theoretically. The \(u\) equation gives \(x_4=-z^2x_2\) and \(D\Phi=-6z^{-2}x_2\). Thus on every exact target, the quotient fiber is a union of lines on the cover; \(x_3\) remains freely variable. The actual group fiber has pure dimension \(33\). [Second derivation and tangent interpretation](ADJOINT_NORMAL_PACKET_AUDIT.md)

In each case the generic-smoothness and actual group transfer theorem applies to the entire quotient, including regular nonsemisimple representatives. Dominant branches of source dimension equal to the central target dimension give generic finite reduced quotient fibers. Dimensions below that target dimension, and images confined to proper linear subspaces, cannot affect the generic answer. The calculations above are deductions using those earlier project results. [Scheme transfer](GENERAL_CAYLEY_FIBER_CRITICAL.md) · [Generic smoothness](ADJOINT_GENERIC_FIBER_THEOREM.md)
