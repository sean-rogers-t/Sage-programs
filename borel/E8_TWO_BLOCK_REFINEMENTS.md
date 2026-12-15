# Two-block refinements of the \(A_4\times A_4\) subsystem of \(E_8\)

For the adjoint Springer–Cayley map of simply connected \(E_8\), let the derived group of a proper Levi have type \(A_p\times A_q\), where \(p=3\) or \(4\) and \(1\le q\le3\). The generic regular-source fiber over targets with centralizer exactly that Levi is nonempty, smooth and pure of dimension \(p(p+1)+q(q+1)\). The statement also holds for a single \(A_3\) or \(A_4\), with \(q=0\). The same branching proof covers every standard embedding. A constant nonsingular Hessian on a larger full-rank subgroup proves existence; the dimension bounds below rule out extra components on every rank-drop locus.

## The larger root subsystem and its Morse point

The extended \(E_8\) diagram with node 5 removed gives \(A_4\times A_4\). Its two paths in the ambient Euclidean root space are \(1,3,4,2\) and \(6,7,8,-\theta\), where \(\theta\) is the highest root. Denote the fundamental exterior-power characters of the two \(SL_5\)'s by \(x_j,y_j\), \(1\le j\le4\), choosing dual conventions so that the full restricted character is
\[
 \Phi=x_1x_4+y_1y_4-2+x_1y_2+x_4y_3+x_2y_4+x_3y_1.       \tag{1}
\]
The two internal adjoints and four exterior tensor modules have dimensions \(24+24+4\cdot50=248\). The [companion audit](tools/audit_e8_two_block_refinements.py) also checks their joint weights, including all zero weights, by independent Cartan reflections.

Set every \(x_j=y_j=0\). Each \(SL_5\) has a regular representative (the five distinct roots of \(T^5-1\)). In (1) the gradient vanishes. The Hessian is nonsingular: the four interior coordinates pair perfectly with the four endpoint coordinates across the blocks. Thus the torus Hessian is nonsingular. The [regular quotient Morse test](ADJOINT_NONEMPTINESS_CRITICAL_VALUES.md) provides a zero-excess component over generic centralizer-exact targets for every Levi with roots contained in this regular subsystem. Our standard seeds use a subchain of length \(p\) in the first block and a subchain of length \(q\) in the second. The full lists of standard subsets in the eight categories have sizes

| \(p\) | \(q=0\) | \(q=1\) | \(q=2\) | \(q=3\) |
|---|---:|---:|---:|---:|
| 3 | 7 | 20 | 10 | 2 |
| 4 | 6 | 12 | 4 | 1 |

The checker enumerates the induced subdiagrams and reaches each one from the indicated seed by parabolic opposition, implemented as simple reflections. These are conjugacies in \(E_8\). The central isogenies used to write block scalar parameters are finite étale. The root Morse point alone proves occurrence. The following estimates supply the upper bounds on all components.

## A full first block

For \(p=4\), the first block's derivatives force \(y_1=y_4=0\) and determine \(x_1,x_4\). Once the paired endpoints have been removed, the exact residual is
\[
 y_1y_4-y_2y_3+x_2y_4+x_3y_1-2 .                          \tag{2}
\]
With \(q=0\) the two equations \(y_1=y_4=0\) cut codimension two in the second torus. Indeed its four fundamental characters give a finite map to \(\mathbb A^4\). Both free multipliers together leave the incidence dimension at most the center dimension \(s\).

For \(q\ge1\), the second defining five-dimensional space is one block \(tV_{q+1}\) and \(4-q\) singleton eigenvalues \(w_i\), with \(t^{q+1}\prod_iw_i=1\). Set \(T=\sum_i w_i,\ T^\vee=\sum_iw_i^{-1}\). For \(q=1\) the two endpoint traces read \(y_1=t h+T,\ y_4=t^{-1}h+T^\vee\). Eliminating \(h\) gives \(W=T^\vee-t^{-2}T=0\). This is a genuine equation on the central cover: at \(w_1=w_2=w_3=2,\ t^2=1/8\) it does not vanish. The derivative in \(h\) fixes one of the two multipliers by a unit. Thus the incidence has dimension at most \(s\), including points where the derivative of \(W\) on the center vanishes.

For \(q=2,3\), the two endpoint traces of \(V_{q+1}\) are independent fundamental coordinates. Their unit coefficients allow eliminating both endpoint coordinates and both multipliers globally. For \(q=2\) this leaves no derived variable. For \(q=3\), an interior coordinate \(Y\) remains. In \(y_2y_3\) its coefficient of \(Y^2\) is \(t^2(t^2w_1)=1\) by the determinant condition. Its derivative determines \(Y\) uniquely. Hence these cases also have incidence dimension at most \(s\).

## A first block of size four

For \(p=3\), write the first five-dimensional defining space as \(zV_4+z^{-4}\). Put \(A=z^{-4}\) and use \(u=x_1,\ v=x_4,\ m=z^2\chi_{\wedge^2V_4}\) as derived coordinates. These are an isomorphism over the center torus. Exterior multiplication gives
\[
 x_2=m+Au-A^2,\qquad x_3=A m+A^{-1}v-A^{-2}.
\]
Equation (1) still has a unit \(uv\) block. Eliminating it leaves
\[
 mW+Q,\qquad W=y_4+A y_1,\qquad
 Q=y_1y_4-A^2y_4-A^{-2}y_1
       -(y_2+A y_4)(y_3+A^{-1}y_1)-2.                    \tag{3}
\]
If \(q=0\), \(W\) is a nonzero Laurent polynomial on the center (at the identity it is 10). Its zero scheme has support of dimension at most \(s-1\). Even the entire free \(m\)-line brings the incidence dimension only to \(s\).

If \(q=1\), the multiplier equation is
\[
 (t^{-1}+At)h+(T^\vee+AT)=0 .
\]
When \(t^{-1}+At\ne0\) it determines \(h\); the \(h\)-derivative of (3) also determines \(m\). At rank drop one must have \(A=-t^{-2}\) and \(T^\vee-t^{-2}T=0\). These two conditions have codimension at least two: the first makes the first-block parameter \(z\) finite over the independent second-block parameters, and the second is the nonzero Laurent equation already checked above. Even arbitrary \(h,m\) cannot give incidence dimension greater than \(s\).

For \(q=2,3\) use \(Y=y_1\). The equation \(W=0\) eliminates \(y_4\) by a unit, and its dual derivative determines \(m\). The remaining potential is
\[
 -A Y^2+(A^3-A^{-2})Y
       -(y_2-A^2Y)(y_3+A^{-1}Y)-2,\qquad y_4=-A Y .       \tag{4}
\]
For \(q=2\), all the \(y_j\) are affine-linear functions of the two original derived traces, by multiplying the defining characteristic polynomial of \(tV_3\) by the two singleton factors. Consequently (4) is quadratic in the single remaining coordinate. Its degree-two coefficient is not identically zero in the central parameters. At their identity \(A=t=w_1=w_2=1\), one has \(y_2=Y-5,\ y_3=-Y-5\) and (4) is \(-Y^2-27\). On the open where the coefficient is nonzero its derivative determines \(Y\). Over the divisor where it vanishes even an entirely free \(Y\) gives dimension at most \(s\).

For \(q=3\) set \(B=t^{-4}\), \(n=t^2\chi_{\wedge^2 V_4}\). Exterior multiplication gives \(y_2=n+B Y-B^2\) and \(y_3=B n+B^{-1}y_4-B^{-2}\). The coefficient of \(n^2\) in (4) is the unit \(-B\). Eliminate \(n\) globally. The residual is at most quadratic in \(Y\) and has a nonzero generic degree-two coefficient, since at \(A=B=1\) the potential just before the last elimination is \(-Y^2-(n-1)^2-2\). As in the preceding case this bounds the entire incidence dimension, including the locus where the last coefficient vanishes.

Every chart bound above uses the original support of the critical equations before taking central target fibers. Thus a component dominating the target has generic quotient-fiber dimension at most zero, by the dimension theorem. Smoothness of the actual generic fibers follows from the [project's earlier generic-smoothness theorem](ADJOINT_GENERIC_FIBER_THEOREM.md), and the independent existence witness ensures nonemptiness. No point was required to be regular semisimple in the eventual group fiber. The regular quotient adds the orbit dimension exactly. This result uses unit elimination, affine-kernel dimension bounds and a common root witness in place of separate high-degree elimination on the individual Levis.
