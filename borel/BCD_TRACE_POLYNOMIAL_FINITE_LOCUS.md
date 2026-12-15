# A degree and finite-locus formula for trace-polynomial characters in types B, C and D

Work over \(\mathbb C\). Let \(V\) be the defining representation of \(SO_{2n+1}\), \(Sp_{2n}\), or \(SO_{2n}\), where \(n\ge2\) and in type D take \(n\ge3\). Suppose an actual locally faithful representation has character \(F(\operatorname{tr}_V g)\) for a polynomial of degree \(d\ge1\). Sums of tensor powers supply examples. Set \(D=F'\) and let \(\delta=1\) for \(SO_{2n+1}\), \(0\) otherwise. Write \(h_1,\ldots,h_n\) for the ordered diagonal coordinates of the scaled Lie target. Define
\[
 \mathcal H=\bigcup_{\epsilon\in\{\pm1\}^n}
       \{\epsilon_1h_1+\cdots+\epsilon_nh_n=0\}.
\]
Define \(\mathcal R\) to be the union of the walls \(h_i=\pm h_j\) in all three types, together with \(h_i=0\) in type B. For a Weyl-stable arrangement its inverse image in the Lie algebra means the preimage of its image in \(\mathfrak t/W\) under the adjoint quotient. These sets include the nonsemisimple targets with the specified characteristic data.

**Theorem.** The generic degree of the Springer–Cayley map on the matrix group, its torus, and its adjoint quotient is \(2^n d\). On a spin double cover with the pulled-back representation the degree is \(2^{n+1}d\), with the same target loci. On the matrix torus the nonproper-value locus is \(\mathcal H\) if \(d\ge2\) and empty if \(d=1\). On the full Lie algebra it is the inverse image of \(\mathcal R\cup\mathcal H\) if \(d\ge2\), or of \(\mathcal R\) if \(d=1\). A nonproper value means there is no neighborhood of the value over which the map is finite. For \(n=2\), \(\mathcal H\) already consists of the two pairwise walls.

At a generic point of any component of \(\mathcal H\), the torus scheme has length
\[
       2^nd-2(d-1)-2\mathbf1_{D(\delta)=0}.
\]
For \(d=1\) the two corrections are zero. This is also the full group length if the target is regular semisimple, as it is generically on these components when \(n\ge3\). For pullback to Spin all lengths double. The length does not by itself assert simplicity of the remaining points on a branch divisor.

The published inputs include the trace-projection definition, equivariance and identification of generic group and quotient degrees in [Kostant–Michor, §§1–3](https://arxiv.org/pdf/math/0109066). The signed radical presentation, nonproper arrangement and wall loss below are deductions for this representation family. They complement the [type A trace-polynomial result](SL_TRACE_POLYNOMIAL_FINITE_LOCUS.md).

## A finite scheme before removing the roots of the derivative

Put \(A=\operatorname{tr}_V(g)\), \(N=\dim V\). The trace form is \(D(N)\operatorname{tr}_V(XY)\) by expansion at the identity, and \(D(N)\ne0\) by local faithfulness. Orthogonal projection to the orthogonal or symplectic Lie algebra sends \(g\) to \((g-g^{-1})/2\). Differentiating the character gives the scaled target
\[
 H=2D(N)\theta_\rho(g)=D(A)(g-g^{-1}).
\]
On the matrix torus let \(z_i\) be the eigenvalues in reciprocal pairs. Then
\(A=\delta+\sum_i(z_i+z_i^{-1})\) and \(h_i=D(A)(z_i-z_i^{-1})\).
Introduce \(a\) for \(A\) and \(b_i=D(a)(z_i+z_i^{-1})\). The equations read
\[
 b_i^2=h_i^2+4D(a)^2,\qquad
          (a-\delta)D(a)=\sum_i b_i.
\]
After inverting \(D(a)\) these are exactly the torus scheme, since \(z_i=(b_i+h_i)/(2D(a))\) and \(z_i^{-1}=(b_i-h_i)/(2D(a))\). For any nonzero target every torus solution lies in this open.

Over \(\mathbb C[h_1,\ldots,h_n,a]\) the radical algebra given by just the square equations is free of rank \(2^n\), with squarefree monomial basis. The determinant of multiplication by \((a-\delta)D-\sum b_i\) is the polynomial
\[
 P_h(a)=\prod_{\epsilon}
 \left((a-\delta)D(a)-\sum_i\epsilon_i\sqrt{h_i^2+4D(a)^2}\right).
\]
The degree in \(a\) is \(2^n d\) with nonzero constant leading coefficient: the first term has degree \(d\), while each radical grows at most as \(a^{d-1}\). Thus the full equation algebra before inverting \(D\) is finite over target space. For each fixed target its length is \(\deg P_h\), by the determinant/index formula over the PID \(\mathbb C[a]\) (or Smith normal form of this multiplication operator). At a root of \(D\) the determinant equals \(\prod_\epsilon(-\sum_i\epsilon_i h_i)\). Off \(\mathcal H\) the derivative is therefore already a unit. If \(D\) is constant the algebra presents the torus globally. At the generic target it is reduced by separability in characteristic zero. Regular semisimple inverse points on the full group lie in the torus by equivariance, since \(g\) commutes with its image. The cameral product description on the regular semisimple open, or the invariant field equality of Kostant–Michor, gives the same degree on the full group and its quotient. The finite étale spin isogeny has degree two and preserves the finite locus.

## Exactly which branches escape

Fix a general point \(h^0\) of one signed hyperplane and let \(a_0\) be a root of \(D\). The \(h_i^0\) are all nonzero, exactly two opposite sign vectors vanish, and the radical algebra has \(2^n\) separate analytic branches near \(a_0\). To see an escaping arc explicitly take \(a=a_0+t\) and set \(b_i(0)=\epsilon_i h_i^0\) for a vanishing sign vector. Choose \(b_1,\ldots,b_{n-1}\) constant at those values and \(b_n=(a-\delta)D-\sum_{i<n}b_i\). Pick the analytic square roots \(h_i(t)^2=b_i(t)^2-4D^2\) with limits \(h_i^0\). At every index at least one of \(b_i+h_i\) and \(b_i-h_i\) tends to a nonzero number. The corresponding \(z_i\) or \(z_i^{-1}\) has a pole. The nonproper locus is closed (it is the boundary image in a projective compactification). This proves the torus assertion on the entire arrangement.

At \(h=h^0\), a root \(a_0\) of \(D\) of order \(e\) contributes only the two opposite zero-sum branches. Along either, \(\sum_i b_i=\pm 2D^2\sum_i\epsilon_i/h_i^0+O(D^4)\). If \(a_0\ne\delta\), the order of the trace relation is exactly \(e\). If \(a_0=\delta\), its order is \(e+1\): this is smaller than \(2e\) for \(e>1\); if \(e=1\) a cancellation would require an equality \(1=\pm 2D'(\delta)\sum_i\epsilon_i/h_i^0\). The sum either vanishes or scales inversely under rescaling of \(h^0\), so this equality is excluded generically. Thus saturation at all roots of \(D\) removes exactly the length in the theorem. For a nongeneric nonzero target the same finite radical algebra with \(D\) inverted gives the exact torus scheme, even when some radicals collide.

## Passage to the full Lie algebra

For types B and D the complement of the Lie discriminant is the regular semisimple open. Over that open a cameral change of base gives the torus map times \(G/T\), and the finite locus follows immediately from the torus calculation. In type C one must also show finiteness on the open set where the \(r_i=h_i^2\) are distinct but one \(r_i\) can be zero. After the finite étale base change ordering the \(r_i\), the generalized \(r_i\)-eigenspaces for \(H^2\) form mutually orthogonal symplectic two-planes. On each plane the traceless matrix \(H_i\) satisfies \(H_i^2=r_iI\), including a nilpotent Jordan block at \(r_i=0\). A source commutes with \(H\). On the two-plane the determinant-one identity \(g_i+g_i^{-1}=(\operatorname{tr}g_i)I\) gives the unique reconstruction
\[
     g_i=(H_i+b_i I)/(2D(a)),\qquad b_i^2=r_i+4D(a)^2 .
\]
The radical algebra is finite and \(D\) is a unit off \(\mathcal H\), or everywhere for \(d=1\). The formula also constructs a rank-two matrix of determinant one commuting with \(H_i\) and having trace \(b_i/D\), so the presentation covers the fiber scheme over the entire indicated open. Finiteness descends from the étale cover. This treats the long-root wall in type C, including its regular nonsemisimple generic orbit.

To verify nonproperness on the pairwise root walls, first suppose \(h_i=h_j\). Take \(z_j=-z_i^{-1}\). The two trace terms cancel and \(D(a)\) depends only on the other coordinates. For \(n>2\) the remaining map is dominant by the same monic radical calculation with \(n-2\) variables: the constant shift in \(a\) is arbitrary and the generic derivative is a unit. For \(n=2,d=1\) the derivative is a nonzero constant. Hence a generic wall value in these cases admits a torus source on which \(z_i/z_j\ne1\). The inverse-coordinate choice at the \(j\)-th position proves the same for \(h_i=-h_j\), with the root character now \(z_i z_j\). In B at \(h_i=0\) take \(z_i=-1\), so the short-root character differs from one and the other coordinates again dominate, with constant trace shift \(\delta-2\).

Here is why such a point gives escaping sources over the generic regular Jordan target on that wall. Choose a torus arc through it with image \(h(t)\) leaving the wall \(\alpha(h)=0\); the whole torus map is dominant, so such arcs exist. Conjugate the arc by \(u_\alpha(-1/\alpha(h(t)))\), in a root subgroup normalized by \(e_\alpha\). The targets tend to \(h^0+e_\alpha\). The sources escape because their root coefficient contains the unbounded parameter multiplied by a factor with limit \(1-\alpha(z(0))\ne0\). In rank two when \(d\ge2\), a signed wall coincides with the pairwise wall and the escaping torus arc already constructed works instead. It can be chosen off the wall for \(t\ne0\): the identity \(h_i=\pm h_j\) along such an arc would force \(z_j\) to equal one of \(z_i^{\pm1},-z_i^{\pm1}\), and hence force \(a\) to be constant or unbounded at its opposite-sign, escaping limit. Root conjugation cannot bound this arc, since the diagonal component in the Borel is still its unbounded torus part. The regular Jordan and semisimple orbits exhaust the rank-one nilpotent choices over a general wall invariant. Conjugation invariance and closure fill the component: the regular orbit is dense in every adjoint quotient fiber; alternatively \(\chi^{-1}(\overline{S})=\overline{\chi^{-1}(S)}\) for dense open \(S\) in a component using flatness of the adjoint quotient. Outside the root walls, nonproperness over \(\mathcal H\) passes directly from the torus by the cameral presentation.

In rank one the torus has no such nonproper hyperplane: \(D(\delta+z+z^{-1})(z-z^{-1})\) has poles at both ends of its projective completion, so the torus map to the affine line is finite. The two-dimensional defining case on the full group is covered by the [SL₂ trace-polynomial theorem](SL_TRACE_POLYNOMIAL_FINITE_LOCUS.md). The arguments above concern characters factoring through the defining trace; an arbitrary character, including the adjoint characters in higher rank, need not be of this form.
## Independent exact checks

[The SageMath check](tools/audit_bcd_trace_polynomial_locus.py) uses multiplication matrices for the tensor product of the rank-two algebras and interpolates their determinants at integer traces. It verifies eight wall lengths through rank five, including a multiple derivative zero at the trace shift, and verifies that saturating at the derivative removes no length at three off-wall targets. A separate symplectic four-dimensional matrix with a nonzero nilpotent block checks reconstruction on the long-root wall.
