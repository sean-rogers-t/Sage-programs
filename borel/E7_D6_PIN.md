# Angular orders at the D6 negative pin and a symmetry test for slow variation

These are local deductions for the E7 fixed-plane comparison. They apply to the full range of strictly dominant labels. The restricted D6 character is evaluated at two **equal** vector letters and four identity letters. We exclude a competing arc approaching the common letter \(-1\). The local comparisons retain all cosets of the shifted E7 weight.

## The orders

Take any D6 irreducible character and let \(d_i\) be the six absolute vector coordinates of its shifted highest weight, with \(X_i=d_i^2\) distinct. They are all integral or all strictly half-integral. Put \(c_i=1/\prod_{j\ne i}(X_i-X_j)\), and use \(y=-\exp u\) as common letter. The order \(m\) in \(u\) at zero is as follows.

* For half-integers, \(m=2\).
* For integers all of the same parity, \(m=16\).
* For integers of one parity except for exactly one, \(m=6\).
* For all other integers \(m\le4\).

Here is a derivation from the Weyl formula. Put
\[
 f(u)=\sum_i c_i\cosh(d_i(u+\pi i)),\qquad g=f'' ,
\]
where the \(i\) multiplying \(\pi\) denotes the imaginary unit. The order is that of \(fg'-f'g\) minus one. Indeed confluence at the four identity letters kills the sine determinant, as in the [D5 argument](E6_AXIS_SESSION.md). In the cosine determinant this leaves the four rows \(1,X,X^2,X^3\) and two equal evaluation rows separated by a derivative. The annihilator of the first four rows has basis \((c_i),(c_i X_i)\) by interpolation. For the denominator the uncoalesced determinant is proportional to the Vandermonde in the sums of each vector letter and its inverse. Conflating the equal pair by the \(u\)-derivative gives a simple zero at zero from \(\sinh u\). The other factors involving that pair are units. Equivalently, if a basis of the span of \(f,g\) has distinct orders \(j,k\), then \(m=j+k-2\).

For half-integers, put \(b_i=2(-1)^{\lfloor d_i\rfloor}d_i\). All six are \(1\bmod4\). The first and third Taylor rows on the two remaining evaluations, modulo constant nonzero factors, are \(b_i,b_i^3\). The six rows thus involve powers \(0,2,4,6,1,3\) of \(b_i\). Their determinant is up to sign the nonzero Vandermonde times \(\sum b_i\), by reduction of the power six by the monic polynomial of the six nodes. The sum is \(2\bmod4\). Consequently the two orders are exactly one and three.

For integers write \(M_k=\sum_i c_i(-1)^{d_i}X_i^k\). These are the even derivatives of \(f\) at zero. Whenever the first \(j\) successive moments of values \(v_i\) with weights \(c_i\) vanish, the values interpolate by a polynomial of degree at most \(5-j\), for \(0\le j\le5\). This follows by Lagrange interpolation or dimension and the vanishing through fourth powers for the constant signs.

If \(M_0=0\), take the first nonzero \(M_k\). Then \(m=4k-4\). For \(k\ge3\) the signs interpolate by a quadratic, whose square must be identically one by evaluation at six nodes. Thus the signs are constant, \(k=5\) and \(m=16\).

If \(M_0\ne0\), take \(R=M_1/M_0\) and write the order of \(g-R f\) as \(2j\), so \(m=2j-2\). Here \(j\ge3\) forces \((X_i-R)(-1)^{d_i}\) to interpolate by a quadratic. Its square is identically \((X-R)^2\). Thus there is exactly one exception to equal signs, at \(X_i=R\). Conversely for such signs \(M_0\ne0\) and \(g-R f\) has order eight, by interpolation applied to the linear polynomial \(\pm(X-R)\). This proves the list.

## Why multiplicity six is harmless here

The following local observation is useful independent of the root system. Let \(p(t,u)\) be analytic and **even** in \(u\), with \(p(0,u)\) of order six. Assume
\[
                  p=u^6 V+O(t^2)
\]
for a unit \(V\), where the error is divisible analytically. Use Puiseux order in \(t\). Consider an arc tending to the origin with finite \(s=\operatorname{ord}p>0\) on which
\[
           p_u/p\longrightarrow e\ne0,\qquad p_{uu}=O(p).
\]
Then \(s\) is a half-integer (integers allowed) and
\[
             p_u/p=e+O(t^{1/2}),\qquad t p_t/p=s+O(t^{1/2}).
 \tag{1}
\]
In particular the target ratio \(p_u/(a p-tp_t)\), if \(a>s\), cannot have first variation at order strictly between zero and \(1/2\).

Indeed \(u\) has order at least \(1/2\). Otherwise \(p_{uu}\) has order \(4\operatorname{ord}u\), strictly smaller than the order of \(p\). By Weierstrass preparation \(p_{uu}\) is a unit times a monic even quartic in the angular variable. Every nearby root likewise has order at least \(1/2\). Choose a closest such Puiseux root \(v(t)\) to \(u(t)\), maximizing the order of the difference. On the segment between them the second derivative has order at least \(s\). To interpret this algebraically, substitute \(u+\ell(v-u)\), using a polynomial variable \(\ell\) in each series coefficient. In each linear factor of the quartic, the new term has at least the original order by the nearest choice. If the original argument was a root take \(v=u\).

Since \(v-u=O(t^{1/2})\), integration first for \(p_u\) then for \(p\) shows their values at \(u\) and \(v\) agree up to \(O(t^{s+1/2})\). The values of \(t p_t\) agree to the same accuracy by taking total derivatives \(t\,d/dt\) of the comparison for \(p\) and subtracting the angular terms at both arguments. Now \(v^2\) lies in an extension of degree at most two of \(\mathbb C((t))\). If \(v\) were quadratic over that extension, its conjugate would be \(-v\). Every conjugate preserves Puiseux order and leading constants of units. But \(p_u/p\) is odd with **nonzero** limiting constant at \(v\). This contradiction gives \(v\in\mathbb C((t^{1/2}))\), including the unramified case. The estimates (1) follow at \(v\), hence at \(u\). For the second estimate use the total derivative of \(p(t,v(t))\) and \(t v'=O(t^{1/2})\).

## Applying the orders in E7

Use Bourbaki E7, roots of square length two, and the plane perpendicular to nodes \(2,3,4,5,7\). Grow in the omitted node 1 direction so the top Levi is D6. Its node 6 is the second from the long end, with fundamental coweight the sum of the first two vector coordinates. Use angular movement on that coweight, orthogonal to the radial direction \(\omega_1\). This makes the two D6 vector letters equal. Use \(t\to0\) in the negative \(\omega_1\) direction, allowing a fixed nonzero radial multiplier. Up to this choice
\[
                 \Phi=t^{-a}p(t,u),\qquad a=(\lambda,\omega_1).
\]
The expansion has integral powers in \(p\). Orthogonal coordinates can absorb a unit power of \(y\) in the radial parameter. The angular powers are integers even on the full weight lattice, since the angular coweight is a D6 coroot. Simultaneously inverting the two vector coordinates is a D6 Weyl symmetry preserving the radial coordinate. Therefore \(p\) is even at the pin. These properties hold with complex constants as well.

In the vertex comparison under consideration, the target has nonzero radial and angular leading components. As in the [E6 nonparallel comparison](E6_SIGNED_SESSION.md), differentiating along the arc and applying its prescribed limiting kernel gives \(p_{uu}=O(p)\), \(p_u/p\) with nonzero limit, and \(0<s=\operatorname{ord}p<a\). In detail, \(P=t^{-a}p\) has radial derivative \(-tP_t\) of pole order \(d>0\). Its angular derivative has the same order. The total radial derivative differs from the partial one by a lower term, so \(P\) has pole order \(d\), \(s=a-d\), and the scaled radial ratio tends to \(d\). Each Hessian row kills the normal, which has nonzero limiting angular component, and is bounded by \(O(t^{-d})\) on the arc tangent. Hence its entries have that same bound. Singularity of the edge zero is required. The projective target direction departs from its limit at an order strictly between zero and one half in the radial variable. These are the only geometric hypotheses used below.

Group the Weyl numerator by left D6 cosets and cancel the D6 denominator. After the top monomial, the first other coset is represented by \(s_1\), at defect \(h=l_1+1\ge2\). All later cosets have larger defect. Indeed \(\omega_1\) is the highest E7 root and the orbit consists of roots. Every positive lowering path from \(\omega_1\) starts with node 1. The defect of \(w\) is \((\omega_1-w^{-1}\omega_1,\lambda+\rho)\). Remaining denominator factors are units. In particular the expansion for an angular zero of order \(m\) is \(p=u^m V+O(t^2)\).

For \(m=2\) the second derivative bound is impossible. For \(m=4,6\) use (1). In the quartic case the same proof works with a quadratic for \(p_{uu}\), and all angular orders used there are at least one. The ratio cannot vary as required.

For \(m=16\), all six retained shifted labels are even. When \(h\) is even, factor by doubled arguments as in E6. The squared angular point is the identity in D6, and the residual character after monomial removal is a unit. Exactly the D6 roots pairing oddly with \(e_1+e_2\) supply pin factors. There are sixteen positive such roots. Hence \(p=u^{16}\) times a unit, inconsistent with bounded \(p_u/p\).

When \(h\) is odd, write \(X=\lambda+\rho\). Then \(X\equiv\omega_1\bmod 2P(E_7)\). Every nonleading coset at defect below \(2h\) has coefficient one on \(\alpha_1\) in \(\omega_1-w^{-1}\omega_1\). The coefficient in \(\omega_1-w\omega_1\) is the same by orthogonality of the Weyl action. Thus \(w\omega_1\) restricts modulo the D6 root lattice to the projection of \(-\alpha_1\), a spin weight by adjacency at node 3. Projection of twice an E7 weight has integral D6 vector coordinates. Consequently \(wX\) projects to half-integer D6 vector coordinates in every such coset. After making these shifted coordinates dominant the corresponding D6 character has exact pin order two, as proved above. Absorbing units gives
\[
       p=u^{16}V+t^h u^2 W+O(t^{2h}),\qquad V(0,0)W(0,0)\ne0 .
\]
Write \(q=\operatorname{ord}u>0\), possibly infinite. If \(14q\ne h\), the second derivative has order \(\min(14q,h)\), strictly less than the order of \(p\). If \(14q=h\), put \(u\sim c t^q\). The first and second derivatives must both cancel in their leading terms since \(p\) has order at least \(16q\). This requires both \(16c^{14} V(0,0)+2W(0,0)=0\) and \(240c^{14} V(0,0)+2W(0,0)=0\), impossible. This finishes the local exclusion.

For the surrounding comparison and its [exact replay](tools/check_e7_signed_plane.py) see the [signed plane proof](E7_SIGNED_PLANE.md).

