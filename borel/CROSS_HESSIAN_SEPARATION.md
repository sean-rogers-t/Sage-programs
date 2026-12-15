# The mixed Hessian cannot hide a second vertex fold

This note concerns the **original** Springer–Cayley map. Use the notation and the repeated-pullback and polynomial-curve lemmas of [the vertex comparison](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md). We give the missing case where the face Hessian disappears on the hyperplane of transverse variables but is nonzero on the full space.

**Conclusion.** For a strictly dominant E6, E7 or E8 weight, any additional complex fold over a general value on the vertex branch, beyond the known deck orbit, must limit in the stated comparison to a face zero with **zero whole Hessian**. This is a partial geometric separation result. The [permutation theorem](STRICT_EXCEPTIONAL_MONODROMY.md) uses only oddness and already holds without the conclusion. We do not claim geometric uniqueness in the zero-Hessian case.

## Set-up

In the original frame put \(K=\ker\lambda\), \(A=\sum a_i\) for \(\lambda=\sum a_i\alpha_i\). Along a competing branch of height \(h>A\) put \(D=h-A>0\), \(\tau=\epsilon^{D+1}\). In centered local logarithmic displacements \(X\), write
\[
  f(\epsilon,X)=\epsilon^h\chi_\lambda(s\exp X),\quad
  G=d_X f,\quad f_0=f(0,-),\quad H=d_X^2f_0(0),
\]
where \(s\) is the moving competitor. Work formally after clearing the Puiseux denominators. The face \(f_0\) includes its monomial and angular translate. It has value and differential zero at the origin. The target at the center starts with
\[
             G(\epsilon,0)=\epsilon^D\lambda+\tau(y+o(1)).
\]
Take any radial coordinate \(\nu\) with \(\lambda(\nu)=1\), renormalizing the parameter by a unit if needed. The following two inputs are proved in the linked comparison.

1. The restriction of \(f_0\) to \(K\) is a reduced germ. In these exceptional types one may project the face weights modulo the regular weight \(\lambda\). Every projected edge comes from one edge, since \(\lambda\) lies in no span of two independent roots. Its polynomial is a translated extremal root string with simple zeros. The Minkowski edge argument excludes repeated factors. Finite isogenies and analytic logarithms preserve reducedness.
2. Suppose a shrinking source substitution through the center is invertible formally in its source variables over the parameter fraction field. If the radial target divided by \(\epsilon^D\) still tends to one, the transverse target change divided by \(\tau\) **cannot** reduce to
   \[
                         u\ell+B(Z)
   \]
   with \(\ell\ne0\) a fixed line direction in \(K^*\), \(B\) polynomial vanishing at zero and nonconstant modulo that line. Indeed the scaled vertex image equation would pull back with a nonunit square. Differentiating in \(u\) and projecting to \(\ker\ell\) would then give a nonconstant polynomial curve in the corresponding projected support, impossible by the polynomial-curve lemma.

The weighted comparison deals with \(H|_{K\times K}\ne0\). Suppose from now on this restriction vanishes, but \(H\ne0\).

## A rank-one exception is impossible

At the angular point the face character is an eigenfunction of the angular radial Casimir, after removing any shift exponential in the orthogonal directions. The shift has no effect on second derivatives at a critical zero. More explicitly, on the span of the retained roots use an orthonormal real frame. Applying the constant Laplacian to the Weyl numerator and denominator gives, by their alternant formulas, the scalar eigenvalue equation with principal term \(\Delta\) and first-order drift
\[
                  \sum_{\alpha>0}
                     \frac{t^\alpha+1}{t^\alpha-1}\partial_\alpha
\]
for the Levi positive roots, with \(\partial_\alpha\) in the metric root direction. This works on a local simply connected cover. At a root with \(t^\alpha=1\) the character is reflection invariant about the point in log coordinates. Evaluating the removable term by displacement along \(\alpha\) gives \(2H(\alpha,\alpha)/\|\alpha\|^2\). All regular drift terms and the eigenvalue side vanish. The Hessian has no orthogonal entries because the omitted directions act by a monomial and the value and gradient vanish. Thus
\[
     \operatorname{tr} H+
       \sum_{\alpha>0,\ t^\alpha=1}
                    2 H(\alpha,\alpha)/\|\alpha\|^2=0 .
\]
This is a trace with a real positive definite metric for each prescribed set of pinned roots. If \(H\) had rank one, its vanishing on \(K\times K\) would make it a nonzero complex scalar times \(\lambda^2\), impossible since \(\lambda\) is real. Consequently its rank is two.

## Two implicit coordinates

The mixed linear form \(\ell=H(\nu,-)|_K\) is now nonzero. Choose \(e\in K\) with \(\ell(e)=1\), and let \(L=K\cap\ker\ell\). Then \(L=\ker H\), and the Hessian on \((\nu,e)\) has determinant \(-1\).

Write \(X=a\nu+b e+Z\), \(Z\in L\). Regard \(r,u,Z\) as free formal variables and solve for \(a,b\) by
\[
 \begin{aligned}
    (G(\epsilon,X)-G(\epsilon,0))(\nu)&=\epsilon^D r,\\
    (G(\epsilon,X)-G(\epsilon,0))(e)&=\tau u.
 \end{aligned}
\]
In fact solve first with independent right sides \(R,U\), giving regular series \(X(\epsilon,R,U,Z)\) by the two-by-two determinant. Denote the remaining output difference in \(L^*\) by \(J(\epsilon,R,U,Z)\). At the origin its \(U\)-derivative vanishes since \(L=\ker H\). Consider
\[
                        J(\epsilon,\epsilon^D r,0,Z).
\]
**Every coefficient in \(r,Z\) has parameter order at least \(D+1\).** Otherwise shrink \(r,Z\) simultaneously by \(\epsilon^q\), taking the largest positive
\[
              q=(D+1-\operatorname{ord}c)/j
\]
over nonzero coefficients \(c\) of total degree \(j>0\). This maximum exists by nonnegative orders. The constant term in \(r,Z\) is zero. Dividing by \(\tau\) now gives a nonconstant polynomial reduction. Restoring \(U=\tau u\) makes no change to that reduction since the \(U\)-derivative vanishes at the origin and all other inputs shrink. The radial target has unchanged limit in its normalization since \(q>0\). The transverse change has therefore become exactly the prohibited line plus nonconstant polynomial modulo the line. This is a substitution through the center, invertible over the fraction field by its construction. This proves the coefficient bound.

## Why that bound contradicts reducedness

First set \(r=0\) and reduce at parameter zero. On the whole smooth formal germ
\[
                      S:\quad X=X(0,0,0,Z)
\]
all components of \(df_0\) vanish. This follows from the bound and the two chosen coordinates. Hence \(f_0=0\) there and \(d^2 f_0\) annihilates every tangent vector to \(S\).

Next take the coefficient **linear in \(r\)** before reduction. The same bound, after dividing by \(\epsilon^D\), gives
\(\partial_R J(0,0,0,Z)=0\) identically. Thus along all of \(S\)
\[
                  d^2f_0\,\partial_R X=\lambda ,
\]
since the \(\nu\) component is one and every other component zero. Symmetry of the Hessian implies that \(\lambda\) annihilates every tangent to \(S\). Therefore \(S\) lies in the fixed hyperplane \(K\), as it passes through zero.

Inside \(K\) this germ is a smooth hypersurface, parametrized by \(Z\in L\). Both \(f_0|_K\) and its differential vanish all along it, forcing a square factor. This contradicts reducedness. One can take all the series at parameter zero analytically by the same implicit equations if preferred.

This proves the exclusion even when the original growth vector is annihilated by \(\lambda\). The use of two independent local output coordinates requires a nonzero mixed Hessian. At higher-order singularities this implicit step can be ramified. The proof gives no substitute there.

