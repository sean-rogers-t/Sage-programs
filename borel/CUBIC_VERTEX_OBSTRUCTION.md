# A cubic obstruction to additional complex folds

## Statement

Use the [vertex comparison](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md) for the **original** trace projection and the [mixed Hessian exclusion](CROSS_HESSIAN_SEPARATION.md). Any hidden competitor over the general vertex branch in strictly dominant E6, E7 or E8 must escape at height \(h>A=\sum a_i\), where \(\lambda=\sum a_i\alpha_i\). In the original frame \(K=\ker\lambda\). After the normalization in those notes the limiting face germ at the competitor has zero value, gradient and Hessian. Here we give a further exclusion when its restriction to \(K\) starts with a cubic \(g\).

**Cubic test.** The competitor is impossible under the following hypotheses.

1. Up to nonzero scalar the possible restricted cubics form a **fixed finite list** as the chosen vertex normal varies generally. For each cubic let \(W\subset K^*\) be its essential variable space, meaning the span of all gradients of the cubic. Suppose \(W\) is defined over the real form, of dimension at least two.
2. On its essential space of arguments \(W^*\), the cubic is squarefree and its Hessian determinant is not the zero polynomial.

This includes products of three independent real linear forms from any prescribed finite list. It also covers a cubic whose projective zero set on the essential arguments is smooth, under the same fixed-list and reality conditions. Indeed smoothness gives a gradient without projective base points. The projective gradient map is then finite by its positive pullback degree, so its affine version is dominant and generically separable. Squarefreeness is automatic there.

The proof handles growth vectors orthogonal to \(\lambda\), arbitrary orders of deformation of the quadratic term, and complex competitors. It uses \(\min_i a_i>1\), automatic for the strictly dominant exceptional weights considered. This is a project deduction. The [monodromy theorem](STRICT_EXCEPTIONAL_MONODROMY.md) needs no hypothesis about these cubics. We have not ruled out arbitrary higher-order hidden folds.

## 1. Two restrictions on the limiting branch

Here are the extra geometric facts used in the proof. Work on a smooth generic germ, allowing local determinations of rational powers. All lifts may be taken algebraically after extending a function field. As in the vertex comparison the limiting section at normalized radial target one has support function
\[
                  P(v)=c\prod_i\alpha_i(v)^{a_i/A},
                  \qquad v\in K,\qquad c\ne0 .
\]
Its points are \(y=dP(v)\) and their projective normals are \(v\). We take \(v\) general and off all the indicated walls. The full weighted limiting hypersurface with radial coordinate \(R\) is
\[
             (R,\ R^{(A-1)/A}dP(v)).
\]
It is itself parametrized by a gradient on \(V=\mathbb C\oplus K\). Use the homogeneous function of degree one
\[
           S(u,v)=c'\,u^{1-A}\prod_i\alpha_i(v)^{a_i}
                         =c''\,u^{1-A}P(v)^A .
                         \tag{1}
\]
Indeed \(R=(1-A)c''(P/u)^A\), and the transverse gradient is \(A c''(P/u)^{A-1}dP\). Choose \(c''\ne0\) accordingly. The full normal is \((u,v)\) up to scale. A fixed rescaling or determination of (1) has no effect on the following arguments.

### No affine lines on any projected support

For any linear subspace \(L\subset V\) meeting the complement of the arrangement of \(u\) and the \(\alpha_i\), consider the set
\[
                     d(S|_L)(x),\quad x\in L
\]
off the arrangement. No affine line has its general point in this set. This version permits projection along an arbitrary mixed direction.

First every fiber of this gradient has only finitely many **projective** arguments. Indeed, for a fixed value \(b\in L^*\), Euler's identity gives \(S(x)=b(x)\ne0\) and the equation on \(L\)
\[
             \sum_i a_i\,d\log\alpha_i-(A-1)d\log u
                                -d\log b=0
                         \tag{2}
\]
at every solution. A positive-dimensional family would have a projective limit \(x_*\ne0\) on the deleted arrangement including \(b=0\), since its complement is affine. Normalize representatives tending to this limit. Apply (2) to \(x-x_*\). The limit is
\[
        \sum_{\alpha_i(x_*)=0}a_i
          -(A-1){\bf1}_{u(x_*)=0}-{\bf1}_{b(x_*)=0}.
\]
It cannot vanish. Any proper nonempty partial sum is strictly between one and \(A-1\). If all the positive forms vanish then \(u(x_*)\ne0\), and if none vanish we are on a negative wall. This proves finiteness.

Now suppose \(b_0+t b_1\) is lifted generically by \(x(t)\in L\), \(b_1\ne0\). Pairing with \(x(t)\) and differentiating Euler's identity gives \(b_1(x(t))=0\). On this smaller subspace the gradient is the fixed restriction of \(b_0\). Its projective arguments are finite, contradicting nonconstant values of the full degree-zero gradient.

### A generic affine slice cannot have a rational inverse Gauss germ

Let \(W\subset K^*\) be fixed, real-defined and of dimension at least two. Cut the section \(y=dP(v)\) by the affine subspace \(y_0+W\) through a general such \(y_0\). Its normal within the slice is the restriction of \(v\) to \(W\), denoted projectively by \(\eta\in\mathbb P(W^*)\). The slice is smooth at \(y_0\) and its Gauss map is locally invertible there. For this last assertion it suffices to test a general real normal. The form
\[
        D^2P/P=-\operatorname{Cov}_{a_i/A}
                      (\alpha_i/\alpha_i(v))
\]
is definite modulo the radial line there, by spanning. Thus the second fundamental form of the section on the real tangent space, up to one common scalar and identification by the derivative, is definite. Its restriction to the slice tangent is nondegenerate. These open conditions hold generically. Also \(y_0|_{W^\perp}\) is general on that quotient, since projection there is submersive when \(v|_W\ne0\). Here \(W^\perp\) denotes the annihilator in \(K\).

Write a local inverse as \(y_0+Y(\eta)\). Its scalar support \(h(\eta)=\eta\cdot Y(\eta)\) is homogeneous of degree one, using unprojectivized normal coordinates. We claim that **\(h\) is not rational** on \(W^*\). Otherwise \(Y=dh\) is rational too, since tangential variations are annihilated by \(\eta\). A nonconstant \(Y\) forces a pole divisor of \(h\), since a homogeneous polynomial of degree one is linear.

Approach a general point of this pole divisor by an arc with finite nonzero limiting \(\eta\). Lift algebraically to a normal \(v\) for the full support, choosing a projective representative tending to \(v_*\ne0\) after a Puiseux extension. The support relation holds generically because it holds on an open germ and is algebraic after clearing powers. Write \(v|_W=\kappa\eta\). Euler's identity gives
\[
                     \kappa h=P(v)-y_0\cdot v .
\]
The right side stays bounded, so \(\kappa\to0\). In particular \(v_*\in W^\perp\). Some positive form must vanish there, since otherwise \(dP(v)\) stays bounded. Hence \(P(v)\to0\). In
\[
        y_0|_{W^\perp}=dP(v)|_{W^\perp}
           =P(v)\sum_i\frac{a_i}{A}
                  \frac{\alpha_i|_{W^\perp}}{\alpha_i(v)}
\]
all terms with \(\alpha_i(v_*)\ne0\) tend to zero. The limit therefore belongs to the span of the other restricted forms. They kill \(v_*\), so this is a proper subspace. Only finitely many such spans exist, contrary to generality. This proves the claim. If \(W=K^*\), the contradiction occurs already at \(v_*\in W^\perp\).


## 2. How a free target direction is excluded

Write \(b\) locally for a smooth defining function of the weighted limiting hypersurface at a general selected point \((1,y)\). If a limiting polynomial target map \(Q_0\) through that point has a free line direction, meaning
\[
                   Q_0(u,Z)=u\ell+B(Z),\qquad \ell\ne0 ,
\]
then \(b(Q_0)\) is nonzero even on the \(u\)-axis, by the no-line result. Suppose it has a nonunit square through the origin. Preparing in \(u\) gives a repeated root over general \(Z\), so the normal to the hypersurface at that root annihilates \(\ell\). Thus the general projected value \(B(Z)|_{\ker\ell}\) belongs to the projected support of (1) on \(\ker\ell\). For formal germs this assertion still follows, since the local normal lifts to (1) and the resulting algebraic relations have a solution over a field extension of the rational function field. A dense constructible set of values is sufficient.

Recall from the [weighted comparison](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md) that the image closure of a nonconstant polynomial gradient is swept by affine lines, with their general points available in any specified dense constructible open. Consequently we get a contradiction whenever that projected map itself is a nonconstant polynomial gradient, or when its restriction to a **general** translate of some input subspace has that property in the corresponding projected coordinates.

## 3. What the competing inverse would give

Keep the parameter and centered function \(f\) of the [mixed proof](CROSS_HESSIAN_SEPARATION.md). Put \(D=h-A>0,\ d=D+1\) and choose \(\lambda(\nu)=1\). Use **weighted source** arguments \(x=(T,Z)\in V\) with actual log displacement \(\epsilon T\nu+Z\). Then the normalized radial and transverse outputs together are
\[
                 \epsilon^{-d}\nabla_x f(\epsilon,\epsilon T\nu+Z).
\]
Their value at zero tends to \(p=(1,y)\). In this formula the function \(f\) is already multiplied by \(\epsilon^h\). Its weighted gradient has linear term \(H_\epsilon x\), with \(H_\epsilon\) symmetric of strictly positive order, possibly identically zero. Its quadratic term reduces to \(\nabla g\), viewing \(g\) as a cubic independent of \(T\). All higher coefficients are regular. Orders here are entrywise minima.

We will use that for any shrinking substitution through the center, invertible in the source variables over the Puiseux field, with bounded scaled outputs, if the limiting pullback of \(b\) is nonzero then it has a nonunit square through the origin. Indeed the actual branch pulls back doubly at the competing fold by the conormal equations. Use the scaled branch equation which specializes to \(b\) and Weierstrass preparation as in the [repeated-pullback proof](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md). At the center its scaled radial coordinate is a unit, so choosing the needed local fractional powers is harmless. The square conclusion holds even if the new limiting target map is singular.

### If the linear term becomes visible first

Let \(\gamma=\operatorname{ord}H_\epsilon<d/2\). Shrink \(x=\epsilon^{d-\gamma}x'\). The scaled variation reduces to \(M x'\), where \(M\ne0\) is the leading symmetric matrix. If its rank is at least two, take one free line. Its projection modulo that line contains a further line, giving the contradiction of Section 2. Thus the only case to consider has rank one.

Use instead \(x=\epsilon^\gamma X\). Subtract the center from the **unscaled** weighted gradient and divide by \(\epsilon^{2\gamma}\), obtaining a regular gradient family \(J_\epsilon(X)\) with reduction
\[
                         J_0(X)=MX+\nabla g(X).
\]
The original scaled output is now its center plus \(J_\epsilon/\delta\), with \(\delta=\epsilon^{d-2\gamma}\to0\). The components of \(J_0\) have no common hypersurface germ at zero. Their degree-two parts, the partials of \(g\), have no common polynomial divisor by squarefreeness and Euler's identity. Thus neither do the full polynomials, and their common zero set has codimension at least two also locally. The image is nonconstant modulo the line \(\operatorname{im}M\) by the essential dimension hypothesis.

Choose \(e\) with \(M(e,e)\ne0\) such that on the smooth germ \(J_0(e)=0\) (evaluation of the output on \(e\)) the remaining output is nonconstant modulo \(\operatorname{im}M\). Otherwise some fixed nonzero component modulo that line would vanish on every such germ. There would be only finitely many distinct germs by factorization, so one germ would occur for a spanning set of \(e\)'s. This would give the forbidden common divisor.

In coordinates \(X=a e+Z'\), \(Z'\in L=\ker M(e,-)\), solve
\(J_\epsilon(X)(e)=\delta u\)
for \(a\) by the unit linear coefficient. At \(u=0\) the \(L\) output is a gradient in \(Z'\), by differentiating the potential after substitution. Its reduction is nonconstant. Shrink \(Z'\) isotropically until this output divided by \(\delta\) is bounded with a nonconstant polynomial reduction. Explicitly take order
\[
        q=\max_{j>0}(d-2\gamma-\operatorname{ord}c_j)/j
\]
over the degree-\(j\) homogeneous coefficient vectors. This is positive and attained. The polynomial reduction is itself a gradient by symmetry of the derivatives. Restoring \(u\) adds just the free direction \(u M(e,-)/M(e,e)\) in the limit, by implicit differentiation and shrinking. All source changes were invertible over the fraction field. Section 2 gives the contradiction.

### At the quadratic gradient scale

It remains that \(\operatorname{ord}H_\epsilon\ge d/2\). With \(x=\epsilon^{d/2}X\) the limiting target is
\[
                       Q_0(X)=p+MX+\nabla g(X),
\]
with \(M\) the coefficient at order \(d/2\), possibly zero. Regard \(W\) as a subspace of \(V^*\) in the transverse coordinates.

If \(M e=\ell\ne0\) for some \(e\in W^\perp\) in \(V\), translation along \(e\) gives a free line. Thus the general projection of \(Q_0\) modulo \(\ell\) is on the restricted support. Restrict the input to any general translate of \(L=\ker\ell\). The projected map to \(L^*\) there is a gradient, since it is the derivative of the restricted polynomial potential. By Section 2 it must be constant on each general translate. Therefore its Hessian in two \(L\) directions vanishes everywhere. In particular the homogeneous cubic has degree at most one in those directions, making it divisible by \(\ell^2\), impossible.

Thus \(M\) annihilates \(W^\perp\), and by symmetry the whole map has image in \(p+W\) and factors through the essential arguments \(W^*\). In particular the radial coordinate stays one. Write \(\eta_0\) for the normal within this slice at \(p\), represented by the restriction of the general \(v\). By the fixed-list hypothesis we may take it general for the cubic. Then the bilinear form \(T_{\eta_0}=d^3g(\eta_0,-,-)\) is nonsingular on \(W^*\) and \(g(\eta_0)\ne0\).

The limiting pullback in these variables is **not identically zero**. The map \(MX+\nabla g(X)\) is dominant on the essential space since the top homogeneous part of its Jacobian determinant is nonzero. Hence the nonunit square survives. In particular the linear term gives \(M\eta_0=0\). Normalize a local scalar equation of the slice to have differential \(\eta_0\), and let \(B\) be its second derivative. The pulled-back Hessian is
\[
                   T_{\eta_0}+M^t B M .
\]
Its rank is at most one by the square, and it is nonzero on the pair \((\eta_0,\eta_0)\) by \(6g(\eta_0)\ne0\). Nonsingularity of \(T_{\eta_0}\) now forces \(\operatorname{rank} M=\dim W-1\). The square is a unit times the square of a smooth germ, whose tangent does not contain \(\eta_0\). One can see this directly by preparing in that direction to degree two. A formal square forces identically zero discriminant, giving an analytic double root. Variables ignored by \(Q_0\) can be set to zero in this preparation.

It follows that the smooth double locus maps onto an open germ in the slice, since \(M\) is injective on its tangent. For each nearby slice normal \(\eta\), the quadratic scalar function
\[
                 X\longmapsto \eta\cdot (MX+\nabla g(X))
\]
has a stationary point there by repeated vanishing. Its Hessian \(T_\eta\) is generically nonsingular. Thus this stationary point, and its value, are rational in \(\eta\), by solving a linear system. That value is exactly the local scalar support of the affine slice in Section 1. The impossibility of a rational inverse support finishes the proof.

## What this buys and what it leaves

The fixed-list assumption can be replaced by the exact generic conditions used. One needs the slice direction to be good for the no-rational-support argument, and the actual projected normal to give both an invertible cubic contraction and nonzero cubic value. Finiteness up to scale with real essential spaces guarantees these without having to establish independence between the competing point and the normal. We do **not** infer that arbitrary moving projective cubics satisfy them.

For three independent simple-root strings vanishing together on a face with no other active nodes, the cubic is a scalar times the product of those roots. If the three forms stay independent on \(K\), its Hessian determinant in those coordinates is twice their product, so this case is excluded. Two such zeros have nonzero Hessian already. Higher multiplicity, varying cubics and singular essential Hessians can require other arguments. A stationary equation of degree greater than one need not produce a rational support.

