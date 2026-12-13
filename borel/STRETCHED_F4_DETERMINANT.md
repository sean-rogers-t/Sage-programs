# Stretched fundamental multiples in F4

Number the diagram \(1,2,3,4\) from the long end. Allow the ordinary stretch \(m_i=m\) or the dual stretch \((m,m,2m,2m)\), \(m\ge2\). With notation as in the [B,C determinant proof](STRETCHED_BC_DETERMINANT.md), put \(R'=\{m_\beta\beta\}\), take \(\nu=d\omega_k'\) for any \(k\) and any \(d\ge1\), and write
\[
 P_i=m_i(1+d\,\mathbf1_{i=k}),\qquad
 \lambda_i=P_i-1,\qquad
 \Phi=\chi_\lambda=\Theta\chi'_\nu,\qquad
 \Theta=t^{\rho'-\rho}\prod_{\beta>0}S_{m_\beta-1}(t^{-\beta}).
\]

**Theorem (project deduction).** The log Hessian determinant of \(\Phi\) is \(\Theta^2\) times one reduced irreducible Laurent polynomial up to units, also on every connected torus cover. The removed string components have gradient images in root lines.

In particular whenever the vertex fold separates, as under the hypotheses of the [stretched separation theorem](STRETCHED_VERTEX_SEPARATION.md), the effective ordered torus group of the [Springer–Cayley map](https://arxiv.org/abs/math/0109066) is symmetric in its generic degree. Indeed the center is trivial. The deduction is as in the linked B,C proof, using its cited nonproper locus and conical inertia results. A separate separation argument is required wherever the fold hypothesis is unavailable.

We prove the determinant theorem by detailing every change in the B,C proof. Use its notation for edge coordinates, layers, heights, implicit root and path costs. The initial vertex, winding and edge arguments apply unchanged. The shared layer can occur only at position 2, where \(x=x_2,\ y=x_1,\ z=x_3,\ u=x_4\). The other possible edge roots are genuine transformed zeros at the unique active position.

## A shared layer where the transformed factor is a unit

At \(x=-1\) on edge 2, keep \(u\) small and generally nonzero. The displacement proof for even \(P_2\) in B,C works with this modification. We vary the spectator across the **double** bond side \(z\). Its pure quadratic log coefficient \(B_z\), after removing the central string, and the other quantities of that proof satisfy through first order in \(u\)
\[
 \begin{aligned}
 T_y&=1,\qquad T_z=1+u,\qquad B_y=b_y,\\
 B_z&=b_z-u,\qquad B_{yz}=-(1+u),\qquad
 b_z=-\mathbf1_{P_3=2}(1+2/P_2).
 \end{aligned}
\]
Here the linear layers are \((1+x)T_y,(1+x)T_z\). Indeed the extra root with two at \(z\) and one at \(u\) is the root with monomial \(xz^2u\), giving \(-u\) at \(x=-1\). With one each at \(y,z,u\) only the full interval \(xyzu\) occurs. With one at \(z,u\) and none at \(y\) one gets \(zu,xzu\). These are the ordinary F4 roots, also checked by the simple-root lists. No numerator terms can have exponent one at \(u\). The pure constant terms are as in B,C by the rank-two calculation. Thus the derivative of \(B_z/T_z^2\) is \(-1-2b_z\ne0\), and that of the rescaled mixed term is zero. This excludes a persisting factor by the same primitive quadratic test. The linear layer factorization is exact by reflection at the center, and the central string separates from \(u\) at \(y=z=0\), as required for persistence.

For odd \(P_2\), the undisplaced estimate in B,C gives the lower bound \((3a_1-a_3)^2/2\) in the primitivity test. It is strictly positive. The two rows expressing the heights \(a_1,a_3\) in the positive labels are \((2,3,2,1),(4,8,6,3)\), so \(1<a_3/a_1<3\).

## Genuine transformed zeros and a delayed path of length two

At the active edge \(k\), put \(\xi=x_0^{m_k}\ne1,\ \xi^{d+1}=1\), and use \(w=\Phi/t^\lambda\). For each path from \(k\), the monomial divisibility and coefficient (2) of the B,C proof apply by the identical lowering argument. Each ordinary path monomial has exponent \(m_j\) on its nodes other than \(k\). Its implicit coefficient multiplied by the edge log derivative is
\[
                        S_{m_k-1}(x_0)S_{h-1}(\xi),
\]
where \(h\) is the magnitude of the first Cartan entry with **active coroot in the transformed system**.

There is one new point in extending the delayed case of that proof. Suppose the active position is the transformed short node at the double bond, with \(\xi=-1\) and \(d\) odd. For this paragraph name the opposite long neighbor \(z\), its further long neighbor \(u\), and the single-bond neighbor \(y\), regardless of their original indices. In transformed simple coordinates put \(Y=y^{m_y},\,Z=z^{m_z},\,U=u^{m_u}\). The corrected path monomials for \(z,u\) are respectively \(YZ,YZU\). In both coefficients replace \(S_{h-1}(\xi)\) by \(2/(d+1)\).

To verify this, setting \(y=0\) gives a transformed B3 system with the active short terminal node and shifted short label \(d+1\) even. In the normalized numerator the active reflection pairs all terms at the active value \(-1\), since the signed coordinates of the shifted weight are integral and the active coroot pairings are even throughout the orbit. Thus any implicit displacement involving \(z\) or \(u\) is divisible by \(Y\). Also \(Z\) is necessary to reach \(u\), as before. At \(u=0\) the transformed C3 calculation (3) of the B,C proof gives exactly the asserted nonzero \(YZ\) coefficient.

For the \(YZU\) term, write \(N_1\) for the three-node numerator at \(U=0\), and \(N_2\) for the same numerator with shifted label at \(z\) increased from one to two. All are normalized to remove the highest monomial. Then the four-node transformed numerator is
\[
                           N_1-U N_2\pmod{U^2}.
\]
Indeed a term using the terminal \(u\) exactly once must apply that reflection before any \(z\) reflection and only once, by the positive deficit argument of the [path identity](STRETCHED_ADE_DETERMINANT.md). After commuting disconnected steps this amounts to putting that reflection first and acting by the other three reflections, with the incremented shifted label. The remaining deficit at \(u\) stays one. Now \(N_2\) has no term linear in \(Z\), and \(N_2|_{Z=0}=N_1|_{Z=0}\). Solve for the implicit log displacement to first order in \(Z\), at general \(U\) modulo \(U^2\). Relative to the \(U=0\) solution this simply divides its \(Z\)-linear coefficient by \(1-U\). Thus the mixed \(YZU\) coefficient equals the \(YZ\) coefficient as claimed.

## Excluding all the roots

Use (4) and (5) in the B,C proof. Their hypotheses are exactly the indicated monomial divisibility, nonzero coefficients, and the fact that each path monomial only uses earlier positions apart from its own. For the delayed paths the three costs are strictly increasing in the order \(y,z,u\). On an active end edge all costs are strictly increasing as well, and a possibly vanishing single first layer is at the first position.

At an interior active edge away from the shared genuine zero, a single vanishing layer can only occur for position 3 active. At \(x_0=-1\) a genuine zero requires the uniform stretch with \(m\) odd, and the vanishing layer is on the single-bond side, which arrives first in the delayed calculation. At a primitive cube root there is no delay, and the vanishing layer is on the long side which arrives at least as early as the other. Thus the isolated zero test in B,C applies. For simultaneous ordinary arrivals with one further position, the two roots are excluded by the same irreducibility and sum pole. Indeed the only possible monomial coincidence in the numerator of the pole occurs at both immediate stretches two. The uniform case there is exactly the B,C phase test, including the principal cyclotomic conjugate argument for the active short node. Two final tied positions have different preceding monomials, so their single root has a pole. This exhausts the ordinary cases.

Finally at a shared genuine zero at position 2, \(m,d\) are odd. Apply (8) of the B,C proof with \(\delta=0,\ \sigma=1\) in the uniform case and \(\delta=\sigma=0\) in the dual case by the delayed calculation. All local inputs through cubic order are the same. In particular the neighbor coefficient mixed with the spectator in degree two cancels by the two roots \(zu,xzu\), in the initial numbering. In the cubic linear-root test with \(\sigma=1\), use the height bound already proved, giving
\[
                 1<(a_3/a_1)^{2/3}<3^{2/3}<4/\sqrt3 .
\]
This still contradicts the two pure equations. All other exclusions there are unchanged. Thus an extra factor would have only this edge root and all its selected roots would move to order strictly above one in \(w\). The Newton degree obstruction on the A2 face of positions 1 and 2 from that same proof rules this out. This proves the theorem.

## Checks

The [exact path checker](tools/audit_ade_path.py) includes the F4 spectator root lists. It also evaluates the transformed numerator directly from all Weyl matrices for \(d=1,3,7\), solving for the coefficient linear in \(Y\) modulo \(Z^2,U^2\) over the rationals. The delayed \(YZ,YZU\) coefficients agreed with the formula. The [alternant checker](tools/audit_stretched_determinants.py) differentiates the full original character via the Weyl quotient modulo 1009. It tests ordinary and delayed scales including both shared cubic equations. These tests passed. Run both with Sage's Python in this directory.
