# A small parity test for the non-self-dual E6 problem

**Later results.** The [all-directions theorem](E6_ALL_DIRECTIONS.md) now gives arithmetic progressions from three seeds in every dominant direction. The [independent review and propagation theorem](E6_REGULAR_AUDIT.md) extends the first infinite-family calculation below to arithmetic progressions and proves Zariski density in every central class.

The [folding proof](E6_SELF_DUAL_SYMMETRIC.md) works for every strictly dominant self-dual weight. Here we drop self-duality. We give a one-variable sufficient test for **symmetric** effective inverse monodromy, prove that successful tests can propagate through infinitely many unbounded highest weights, and give explicit such families. This is a project deduction. It does not prove symmetry for every E6 weight.

## The circle, used over the complex numbers

Use Bourbaki numbering, roots of norm squared two and the axis \(a=3\omega_1\), of norm squared 12. Retain strict dominance. Let \(M=Q+\mathbb Z\lambda\) be the effective lattice. Let \(k=3\) for \(M=Q\), and \(k=1\) otherwise. Our parameter \(z\in\mathbb C^\times\) evaluates \(\mu\) at \(z^{(a,\mu)}\) and covers the axis torus with redundancy \(k\).

Use all even sign changes of the perpendicular D5 (omit node 1). Their entire fixed group on the effective torus is that axis torus. To see the difference lattice, the coefficient-one roots restrict to a D5 half-spin orbit. Indeed there are sixteen by the simple root list, and the root \(\alpha_1\) has the extremal pairing at a spin node, hence its sixteen-element orbit supplies all. Sign changes in two positions on those weights give every D5 root by subtraction. The differences lie in the D5 lattice by the reflection formula. The kernel of pairing with \(a\) on \(Q\) is just this lattice, and on \(P\) there is no enlargement since \((a,\omega_1)=4\) generates modulo 3.

Write \(D=z\,d/dz,\ P(z)=\chi_\lambda(z^a),\ f=DP,\ g=Df\). The transverse log Hessian is scalar by D5 symmetry. Denote its entry in an orthonormal frame by \(T\). If \(g(z_*)=0\) is simple with \(f(z_*)T(z_*)\ne0\), and the only roots of \(g\) with that value of \(f\) are the \(k\) equivalent parameters, the [Weyl parity theorem](WEYL_PARITY_THEOREM.md) applies on effective points. There is no inversion pairing in E6. Thus the meridian is odd. By [alternating containment](REGULAR_ALTERNATING_THEOREM.md) the effective group is symmetric on every base. Use the [total rules](UNIFORM_MONODROMY_TRANSFER.md) for lifts when \(k=3\). The nonconical meridian has trivial total, being a product of local exchanges on lifts, so the sign and total for this individual weight are independent.

## Computing the polynomials

For \(x=\lambda+\rho\) and \(u\in Wa\) put
\[
 c_u(x)=(-1)^{\#\{\beta>0:(u,\beta)<0\}}
 \frac{\prod_{\beta>0,\ (u,\beta)=0}(x,\beta)}
      {\prod_{\beta>0,\ (a,\beta)=0}(\rho,\beta)},\qquad
 N_x(z)=\sum_{u\in Wa}c_u(x)z^{(u,x)} .
\]
Use only 27 summands. The Weyl formula gives \(P=N_x/B,\ B=N_\rho=z^{-24}(z^3-1)^{16}\). Indeed group terms by the 27 D5 cosets and cancel the transverse denominator, using the Weyl dimension formula. The sign counts inversions of the representative carrying positive D5 roots to positive roots. Replace each term of \(N_x\) by itself times
\[
               ((x,x)-(u,x)^2/12)/45
\]
to form \(N_{x,2}\). Then \(T=(N_{x,2}-P N_{\rho,2})/B\). In fact the normalized transverse second moment of a D5 irreducible with shifted weight \(\xi\) is \((\|\xi\|^2-\|\rho_{D5}\|^2)/45\), by the quadratic Casimir and invariance of trace (45 is the dimension of D5). The coset weight is the projection of the shifted weight onto that D5 space. The common constant term cancels under the quotient rule and transverse first derivatives are zero.

For a good prime \(\ell\) keep both extreme coefficients of \(g\) nonzero, with all polynomials integral locally. A simple root \(z_*\) modulo \(\ell\) with the nonvanishings above and gcd of \(g\) and \(f-f(z_*)\) of degree \(k\) after clearing Laurent powers suffices, taking \(\ell>3\). Indeed all characteristic-zero critical arguments are units at the prime. Hensel lifting gives the desired argument, and any competitor must reduce to one of the \(k\) simple roots already accounted for. This proves a complex geometric statement. No Frobenius permutation in a group over rational constants is being confused with complex monodromy.

## Why one check can prove an infinite family

Fix a successful seed above with \(z_*\in\mathbb F_\ell,\ z_*^3\ne1\). Assume \(\ell>20\), prime to the fixed coefficient denominators. Take any nonzero dominant direction \(\gamma\). In characteristic \(\ell\) set
\[
 N(z,w)=\sum c_u(x)z^{(u,x)}w^{(u,\gamma)},\quad
 H=B D_z N-N D_zB-f(z_*) B^2 .
\]
Here \(D_z\) holds \(w\) fixed. Suppose \(H=D_zH=0\) has only finitely many points with \(zw(z^3-1)\ne0\), at most \(b\). For **every positive multiple \(j\)** of \(2\operatorname{lcm}(1,\ldots,b)\), the same success holds at
\[
              \lambda+\ell(\ell^j-1)\gamma .
\]

Indeed the new numerator modulo \(\ell\) is exactly \(N(z,z^{\ell(\ell^j-1)})\). The coefficients and transverse norm factors are unchanged modulo \(\ell\). The substituted second variable is killed by logarithmic differentiation. At \(z_*\) it equals one, hence the component, simple derivative test and transverse entry agree. The center is unchanged. Extreme coefficients survive since the maximizing and minimizing members of \(Wa\) stay the same for every strictly dominant shift, and their exponents are unchanged modulo \(\ell\) after division by the fixed denominator.

Any competing argument away from \(z^3=1\) supplies a point of the fixed finite system. Its residue field has degree at most \(b\), so that argument satisfies \(z^{\ell^j}=z\). Thus \(w=1\) and the old gcd test excludes any extras. At a cube root \(\zeta\), the substituted \(w\) equals \(1+O((z-\zeta)^\ell)\), since \(3\mid\ell^j-1\). Cancelling the denominator loses only 16 orders. The first and second derivatives at \(\zeta\) are unchanged, so no new competitor occurs there either. This proves propagation.

## Explicit families and checks

Run the [checker](tools/check_e6_axis_rays.py) from this directory with Sage. Six positive labels instead run only the sufficient individual test. A failed search is inconclusive.

~~~sh
sage -python tools/check_e6_axis_rays.py
~~~

For each seed below take any fundamental direction or \(\gamma=(1,2,3,4,5,6)\). Use \(\ell=1009\). The large common bound \(b=160398\) suffices for all fourteen choices.

| Seed | \(k\) | \(z_*\) | \(f(z_*)\) | \(T(z_*)\) |
|---|---:|---:|---:|---:|
| \((2,1,2,1,2,3)\) | 1 | 990 | 737 | 473 |
| \((1,2,3,4,5,6)\) | 3 | 502 | 586 | 140 |

For finiteness remove monomial and cube-root factors from both equations. Specialize each variable in turn to 2. Both remaining degrees in the other variable are preserved and each gcd is constant. A common component of positive degree in either variable would survive the corresponding specialization, a contradiction. The product of total degrees bounds the point count by Bézout. One can drastically reduce the displayed exponent period by determining the actual residue degrees. The purpose here is the general propagation principle. Its progression can be extremely sparse.

## A stronger sufficient test that survives collisions

The simple separated value is convenient for propagation. There is a more forgiving test for the unrestricted question. It uses the same one-variable data \(f,g,T\). Work over the complex numbers, on the effective axis, or count each set of \(k\) equivalent arguments just once. Choose any nonzero \(c\) attained at a zero of \(g\). Suppose

* at **every** such argument mapping to \(c\), \(T\ne0\), and
* the sum of the vanishing orders of \(g\) at those arguments, counted on the effective axis, is **odd**.

Then the effective geometric group is symmetric. Arbitrary multiplicities and multiple coincident values are allowed under these two conditions.

Here are details of the deduction. We use the [simply laced determinant theorem](ADE_REGULAR_DETERMINANT.md). The noncontracted critical divisor \(R\) is reduced and irreducible and the other factors map into lines. Write \(B_*\) for its branch and \(d\) for its generic degree onto that branch. We will prove \(d\) odd. The group conclusion then follows as above.

Let \(h_*\) be the axis target specified by \(c\), working in gradient coordinates. At a fixed preimage in the test (so \(g=0\)) above \(h_*\), the derivative has rank five by the transverse assumption. A contracted factor cannot pass through it. Indeed the derivative restricted to that factor at smooth points has rank at most one, hence full rank at most two there and by closure everywhere on it. Use the transverse target coordinates \(u\) and an invariant local parameter \(s\) along the axis as local source coordinates. For instance take the logarithm of a nonconstant axial character divided by its value at the point. By the implicit function theorem and symmetry the slice \(u=0\) is exactly the fixed axis locally. In these coordinates write the map as
\[
                          (u,s)\longmapsto (u,A(u,s)).
\]
The equation of \(R\) is \(A_s=0\) up to a unit. Its projection to \(u\) is finite locally of degree \(\operatorname{ord}g\), by Weierstrass preparation. This computation preserves the whole multiplicity even at a higher collision. The germ is reduced since the ramification divisor there is reduced.

Take the union of **only** the local branch sheets at \(h_*\) obtained as images of these finitely many fixed critical germs, counting each distinct irreducible germ once. Each maps finitely to \(u\) locally, for instance by taking the characteristic polynomial of \(A\) in the prepared algebra. The union is invariant under the elementary abelian group of D5 sign changes. There is no need to assume that the whole algebraic branch intersects the axis properly.

Choose sign eigenparameters in \(u\), and pass to the iterated Laurent field in them as in the [specialization proof](WEYL_PARITY_THEOREM.md). Denote the total degree of this union over \(u\) by \(b\). Its generic points give \(b\) distinct geometric targets, all specializing to \(h_*\). To justify using the algebraic generic degree there, the chosen germ factors can equivalently be taken in the completed local ring. They are finite and generically separable over the formal transverse base. Each lies on \(B_*\) and maps dominantly to the algebraic \(B_*\), since the five free coordinates are algebraically independent. Their last coordinates are integral over the formal power series ring and reduce to the axis value. The full composite valuation is nonnegative on this ring and strictly positive on its maximal ideal. Over these targets take **all** \(d\) critical preimages on \(R\), for a total of \(bd\) geometric points.

Count field factors modulo two as in the parity proof. An invariant factor cannot escape since every nonzero first order vector would be on the axis and would annihilate \(h_*\). It must end at a fixed torus point above \(h_*\). It must also satisfy \(g=0\). Indeed each selected generic branch point has a lift in at least one of the chosen critical germs. There its branch conormal is \((-A_u,1)\), by separability on the branch and the equation \(A_s=0\). At specialization this is the axial normal since symmetry gives \(A_u=0\) at the original fixed point. The same conormal kills the differential at every other generic critical lift, hence the axial normal kills the differential at an interior limit. This excludes fixed points critical only in a transverse direction. Conversely the total number of geometric points specializing to the fixed points is exactly the sum of orders in the test. Indeed the completed local critical algebra at each such point is the prepared algebra finite over the transverse parameters. Its generic solutions all map into the selected union. Every solution specializing there is counted by it. One way to see the last assertion without evaluating arbitrary formal series in a higher-rank valuation is to use the algebraic local projection \(R\to u\), quasi-finite at that point. By the local form of Zariski's main theorem embed a neighborhood as an open in a finite scheme over the transverse base. Over the completed base this splits by the closed-fiber points. The factor for the specified point is its completed local algebra. Any solution ending there belongs to this factor by the valuative criterion for the finite scheme, and all its generic solutions end there since the closed fiber of this factor is local. One can shrink to the open neighborhood throughout this factor since the complementary closed subset has closed image avoiding the closed base point. This also verifies the multiplicity count independently by finite local degree.

All geometric solutions of a given field factor have the same final specialization, since valuation extensions are unique and the final residue field is complex. The property of ending at one of the fixed torus points is stable under the symmetry. The complementary field factors therefore contribute even total dimension. This gives
\[
                bd\equiv \sum_{\substack{f=c,\ g=0\\
                          \text{effective arguments}}}
                                \operatorname{ord}g\pmod 2 .
\]
An odd right side forces odd \(d\), as claimed. A second internal review checked the finite local degree and the transport of the conormal. In the completed factor the change of coordinates remains invertible. Thus the displayed conormal also follows directly from the rank-five differential of the map at the generic lift.

There is also a useful refinement when all the critical arguments above \(c\) are simple folds with nonzero transverse entry. Group them by the scalar \(D T/T^2\) at the argument. An odd size in **any one group** suffices. Indeed the transverse quadratic term of the smooth image graph distinguishes these groups. In orthonormal frames the transverse second derivative of the axial output as a function of transverse output is the displayed scalar times a common nonzero normalization, by symmetry, the inverse function theorem and equality of mixed third derivatives of the character. More explicitly, the axial critical parameter varies to first order by zero in transverse directions (there is no invariant transverse linear form), and a second-order change of source is killed by the axial normal. Each first-order transverse displacement uses \(T^{-1}\). This leaves the derivative of the transverse Hessian in the axial direction divided by \(T^2\). Select just the image germs in the chosen group. A fixed competitor with a different quadratic term cannot approach over any of those generic germs. The identical count now gives the refined criterion. This suggests testing oddness and transverse jets before attempting to prove complete critical-value separation.

### How to run the collision test using just polynomials

Change to the effective axis parameter \(s=z^k\) first. A fixed nonzero derivative scale does not change any order or any equality of curvatures. In characteristic zero take the finite algebra
\[
                     A=\mathbb C[s,s^{-1}]/(g).
\]
Keep its nilpotents. Form the characteristic polynomial \(R(c)\) of multiplication by \(f\) on \(A\), and similarly \(R_{\rm bad}(c)\) on \(A/(T)\), with polynomial one for the zero algebra. Any irreducible factor occurring to odd multiplicity in \(R\) and prime to \(cR_{\rm bad}\) certifies symmetry. This computation may be performed over the rationals without splitting the factors. Indeed each local summand of \(A\) has length equal to the corresponding order of \(g\). Multiplication by \(f\) is its residue value plus a nilpotent there, proving the claimed multiplicity rule. The support of the second polynomial removes exactly the values with a bad transverse entry. Separability of rational irreducible polynomials justifies working over the rationals.

For the curvature refinement work over the residue number field of a surviving nonzero transverse-good value, even if its multiplicity in \(R\) is even. Impose \(f=c\) and first check that the derivative of \(g\) is a unit in the resulting algebra. This is exactly simplicity at all arguments in that fiber. Then take the characteristic polynomial of multiplication by \(D T/T^2\) there. Any factor of odd multiplicity suffices by the refined argument. Failure of both tests leaves the sign undecided. These are one-variable characteristic polynomials on the fixed axis, so their dimensions need no knowledge of the degree of the full Springer map.

As an algebra check, for the synthetic axis functions \(f=1+(s^3-1)^e,\ T=s\), the Sage multiplication matrix gives \(R(c)=(c-1)^3\) at \(e=2\) and \((c-1)^9\) at \(e=4\). Dropping nilpotents would lose the latter multiplicity. For \(f=1+(s^2-1)^2,\ T=s\) the first polynomial is \((c-1)^2\), but the curvature polynomial is \(X^2-1\). These checks concern the polynomial operations only. The functions here are unrelated to any claim of a new E6 weight.
