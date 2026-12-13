# Arithmetic progressions and a dense set of symmetric E6 cases

**Subsequent improvement.** The [moving critical value argument](E6_ALL_DIRECTIONS.md) now covers every dominant direction. The smaller tests here remain useful when one wishes to work with a single fixed critical value.

The [all-directions theorem](E6_ALL_DIRECTIONS.md) now removes the restrictions on directions by varying the test critical value. This note gives the fixed-value arguments and independent checks used there.

Work over \(\mathbb C\), in Bourbaki order, with strictly positive labels. We extend the [axis argument](E6_AXIS_RAYS.md). We also check its two seeds by full Weyl alternants and audit the [self-dual result](E6_SELF_DUAL_SYMMETRIC.md). These are project deductions. The inputs include the classical Weyl formula, Hensel lifting, plane Bézout and the project's [parity](WEYL_PARITY_THEOREM.md) and [alternating containment](REGULAR_ALTERNATING_THEOREM.md) theorems.

## Theorem

For either seed in the following table there is an explicit homogeneous quartic \(A\) on directions modulo \(1009\). **For every nonnegative integral direction \(\gamma\) with \(A(\gamma)\ne0\), an entire arithmetic progression**
\[
                  \lambda+m\Delta(\gamma)\gamma,\qquad m=0,1,\ldots
\]
**has full symmetric effective geometric inverse monodromy**, with or without the Weyl marking. The [lift rules](UNIFORM_MONODROMY_TRANSFER.md) apply to the actual points. The period below is effective and can be very large.

| \(\lambda\) | Parameter redundancy \(k\) | Test argument \(z_*\) | Critical value \(c\) modulo \(1009\) |
|---|---:|---:|---:|
| \((2,1,2,1,2,3)\) | 1 | 990 | 737 |
| \((1,2,3,4,5,6)\) | 3 | 502 | 586 |

Each quartic factors into two linear forms and a quadratic. Its test accepts every coordinate vector and \((1,2,3,4,5,6)\), and at least \(1-4/1009\) of all direction residues by the polynomial zero bound.

**Stronger conclusion.** For either seed the same progression result holds for **every direction outside a fixed finite union of proper rational linear subspaces**. In particular the admissible nonnegative integral directions have density one in expanding boxes. The quartic gives a much smaller sufficient test, including some special directions where the easy bound on the subspaces is inconclusive.

**Corollary.** The strictly dominant non-self-dual weights giving the full symmetric effective group are Zariski dense in the entire six-dimensional weight space, separately for each central character. Indeed for either seed a polynomial vanishing on these weights must vanish on every line through the seed in an allowed direction. Each such line contains infinitely many successes, and at most one self-dual point since the seed is non-self-dual and the self-dual space is linear. The directions include all nonnegative \(\gamma\equiv(1,0,0,0,0,0)\pmod{1009}\), a Zariski dense grid. Take the periods divisible by three, preserving the seed's central character. These two seeds give the trivial class and one generator. Duality, acting on the gradient by source inversion and target negation, supplies the other generator.

This gives no lower bound for the natural density of successful **weights**. The period depends on the direction. Uniform symmetry for all strictly dominant non-self-dual E6 weights remains open by this method.

## Arithmetic progression from any finite system

Use the notation of the [axis proof](E6_AXIS_RAYS.md). Thus \(a=3\omega_1,\ x=\lambda+\rho,\ u\in Wa,\ i_u=(u,x),\ d_u=(u,\gamma)\). Reduce modulo \(\ell=1009\) and use
\[
 B=z^{-24}(z^3-1)^{16},\qquad
 N=\sum_u c_u(x)z^{i_u}w^{d_u},\qquad
 H=B D_zN-N D_zB-c B^2 .
\]
Here \(D_z=z\partial_z\) holds \(w\) fixed. At \(w=1\) the restricted character is \(P=N/B\). Write \(f=D_z P,\ g=D_z f,\ c=f(z_*)\).

Suppose \(H=D_zH=0\) has at most \(b\) geometric points on \(zw(z^3-1)\ne0\). Take \(b\ge1\). For either successful seed use
\[
                    \Delta=\ell\operatorname{lcm}_{1\le j\le b}(\ell^j-1).
\]
Indeed each point has Frobenius orbit of length at most \(b\), even if the system has multiplicities. Hence \(z^\Delta=1\) there. Also \(3\mid\Delta\).

For the shifted weight the reduced numerator is exactly \(N(z,z^{m\Delta})\). All coefficients and transverse norm factors are unchanged since \(\ell\mid\Delta\), and the logarithmic derivative kills the substituted second variable. At \(z_*\) this substitution equals one. Thus the simple fold check, transverse Hessian entry and critical value are unchanged. Any competing argument off \(z^3=1\) gives a point of the finite system, since \(H=B^2(f_{\rm shifted}-c)\) after substitution and its derivative must vanish. The second argument is therefore one, so the seed check gives just the \(k\) equivalent parameters. At a cube root \(\zeta\), substitution agrees with one modulo \((z-\zeta)^\ell\). Division by \(B\) costs sixteen orders. The first and second derivatives agree there as well.

The extreme coefficients of the shifted \(g\) remain units. Strict dominance gives unique maximizing and minimizing **orbit elements** \(u\) for \(i_u\), unchanged after a dominant shift. Their coefficients are unchanged modulo \(\ell\), as are the two extreme exponents after division by \(B\). The same Hensel argument as for the seeds therefore gives the characteristic-zero conclusion. Explicitly all critical arguments are units in any algebraic closure of the local field. A characteristic-zero competitor to the lifted value reduces to one of the equivalent arguments. Each is a simple root of the reduced \(g\), hence has only one lift, already supplied by the parameter redundancy. The values and arguments are algebraic so this excludes complex competitors too. This proof applies to every multiple of \(\Delta\).

## Finiteness from three low-order coefficients

Define \(A=LQJ\) over \(\mathbb F_\ell\) by
\[
\begin{aligned}
 L(\gamma)&=\sum_u c_u(x)i_u^5 d_u,\\
 Q(\gamma)&=\sum_u c_u(x)d_u^2,\\
 J(\gamma)&=\sum_u c_u(x) z_*^{i_u}
               (i_u B(z_*)-(D_zB)(z_*))d_u .
\end{aligned}
\]
In particular \(J=\partial_w H(z_*,1)\). The [checker](tools/check_e6_regular_audit.py) prints all coefficients and verifies, identically in the six direction variables, the additional input
\[
                    \sum_u c_u(x)i_u^j d_u=0\qquad (0\le j<5).
\]
It suffices to verify these five linear forms on six basis vectors. This finite test uses only the two fixed seeds. Assume now \(LQJ\ne0\).

Put \(R=H/(z^3-1)^{15}\), a Laurent polynomial. Its two extreme \(z\)-coefficients are units times monomials in \(w\). Indeed the numerator extremes come from the unique extremes in \(N\) paired with the corresponding extremes in \(B\). They exceed the \(B^2\) range on both sides because \(P\) has positive and negative powers. Their coefficients survive differentiation by the seed unit check. Division preserves this property. In particular the degree in \(z\) after clearing its lowest power is preserved at \(w=1\) and no root specializes to zero there.

We show that all roots become simple over an algebraic extension of \(\overline{\mathbb F}_\ell((w-1))\). The verifier also checks separability directly by bivariate gcd on all fourteen original rays, retaining every cube factor left after division by \((z^3-1)^{15}\). At \(w=1\) the equation is
\[
                    R=z^{-48}(z^3-1)^{17}(f-c).
\]
All simple roots lift. Away from the cube roots the only multiple roots are the \(k\) equivalent test arguments, double by simplicity of \(g\). At each of these the \(w\)-derivative is nonzero by \(J\). For \(k=3\) all \(i_u\) are multiples of three, so the same test works at all three parameters. With \(w=1+v^2\) and \(z\) the old root plus \(vY\), division by \(v^2\) gives a quadratic binomial with distinct nonzero roots at \(v=0\). They lift separately.

At a cube root \(\zeta\), use \(s=z-\zeta,\ t=w-1\). All \(i_u\) agree modulo three, since \(a=3\omega_1\). Also \(f(\zeta)=0\) because the parameter gives a central element and the weight sum with multiplicities vanishes. Thus the \(t^0\) coefficient of \(R\) has exact order 17 in \(s\).

* The \(t^1\) coefficient of \(N\) has exact order five by the five zero forms and \(L\ne0\). One can use logarithmic derivatives since \(\zeta\ne0\) and \(\ell>5\).
* Its \(t^2\) coefficient has order zero by \(Q\ne0\), since the order-zero linear form vanishes and \(\binom{d_u}{2}=(d_u^2-d_u)/2\).
* If either coefficient has order \(h=5\) or \(0\), applying \(B D_z-(D_zB)\) and dividing by \((z^3-1)^{15}\) preserves that order. The leading multiplier includes \(h-16\), a unit. The term \(-c B^2\) contributes only at \(t^0\).

Consequently the three lowest terms for \(t^0,t^1,t^2\) have exponents \((17,0),(5,1),(0,2)\) in \((s,t)\). Put \(t=v^{60}\). For \(s=v^5Y\) and division by \(v^{85}\) the reduction is \(Y^5\) times a degree-twelve binomial. For \(s=v^{12}Y\) and division by \(v^{120}\) it is a degree-five binomial. In both calculations all terms divisible by \(t^3\) have higher order. These give twelve and five simple nonzero roots, respectively. They lift separately and the two groups have distinct valuations. This accounts for all seventeen roots at each cube root.

We have proved separability over \(\mathbb F_\ell(w)\) with the full degree. Hence \(H=D_zH=0\) has no component dominating the \(w\)-line away from the excluded locus, including in positive characteristic. No vertical component is possible because an extreme coefficient of \(R\) is a Laurent monomial. This proves finiteness. An explicit \(b\) for the progression is the maximum of one and the product of the total degrees of \(H,D_zH\) after clearing Laurent powers and removing all factors supported on \(zw(z^3-1)=0\), by plane Bézout. On the original fourteen rays a common bound is \(160398\).

## Why almost every integer direction works

Here the quartic theorem serves as one way to prove a fixed polynomial is nonzero. A single verified separable specialization also suffices.

In the definition of \(R\) replace \(w^{d_u}\) by the Laurent monomial \(Y^{p_u}\) in six variables, where \(p_u=((u,\omega_i))_{i=1}^6\) is integral. Clear the lowest \(z\)-power to obtain an ordinary polynomial \(S\) in \(z\). Both its extreme coefficients remain Laurent units in the \(Y\)'s, as proved above. Let \(d=\deg_z S\), and form the polynomial
\[
   \mathcal D(Y)=\operatorname{Res}_z(S,\partial_z S)
                  \in\mathbb F_{1009}[Y_1^{\pm1},\ldots,Y_6^{\pm1}].
\]
The two degrees \(d\) are 135 and 225, from the displayed Laurent ranges below and the factor \((z^3-1)^{17}\) at \(w=1\). They are prime to the characteristic. On substituting \(Y_i=w^{\gamma_i}\), polynomial formation, differentiation in \(z\) and the resultant commute, with no degree loss. The specialization for \(\gamma=(1,0,0,0,0,0)\) is nonzero by the local splitting argument. Thus \(\mathcal D\ne0\).

For any other direction, nonvanishing of the resulting Laurent polynomial in \(w\) proves finiteness exactly as before. A nonzero polynomial can become identically zero under this substitution only when two **distinct** support vectors \(v,v'\) have \((v-v')\cdot\gamma=0\) as integers. This gives the finite union of proper subspaces. The number of nonnegative directions in their union with labels at most \(M\) is \(O((M+1)^5)\). If an elementary explicit list of hyperplanes suffices, take all nonzero integer normals with each absolute coordinate bounded by
\[
                 2(2d-1)\max_{u,i}|(p_u)_i|.
\]
Indeed each coefficient of \(S\) is a linear combination of one and the original monomials, and each resultant term multiplies \(2d-1\) coefficients. The bound can be very wasteful.

For an exact description of **failure of this resultant test**, partition the support of \(\mathcal D\) in every way for which each block has zero sum of coefficients modulo \(1009\). Within each block equate all pairings with \(\gamma\). The union of the resulting rational linear subspaces is precisely the failure set. In one direction one groups equal powers of \(w\) in a vanishing substitution. Conversely further mergers of zero-sum blocks still give zero. Even failure here can allow the original finiteness condition, for example if the resultant detects only repeated factors on the excluded cube roots. No claim of nonsymmetry follows from failing either test.

## Independent reconstruction of the seeds

The verifier starts with the full \(51840\)-term Weyl alternant. It avoids the coset formula and transverse Casimir in the original calculation. Take \(b'\perp a\) regular on the perpendicular D5 roots and integral in the root basis. Write
\[
             A_{x,j}(z)=\sum_{w\in W}\det(w)
                   (wx,b')^j z^{(wx,a)} .
\]
These are the transverse derivatives of the alternant. For \(x\) equal to either shifted seed or \(\rho\) all orders below twenty vanish, corresponding to the twenty positive perpendicular roots. Thus \(P=A_{x,20}/A_{\rho,20}\). The first transverse derivative of the quotient vanishes by symmetry, checked at order 21. The product rule at order 22 gives the orthonormal transverse Hessian entry
\[
          T=\frac{A_{x,22}-P A_{\rho,22}}
                  {231\,(b',b')\,A_{\rho,20}} .
\]
D5 irreducibility makes this independent of transverse direction. We recompute it twice, projecting the vectors with labels \((1,1,1,1,1,1)\) and \((2,1,3,5,4,2)\) and clearing denominators. Both full Laurent polynomials \(P,T\) agree exactly between directions. Retaining \(w^{-1}a\) in the sums also gives the coefficients needed for the bivariate and directional tests, after dividing by the nonzero scalar relating \(A_{\rho,20}\) to \(B\).

| Seed in table order | Laurent range of \(P\) | \((f,g,D_zg,T)(z_*)\) modulo \(1009\) | Monic gcd of \(g,f-c\) off zero |
|---|---|---|---|
| first | \([-43,41]\) | \((737,0,551,473)\) | \(z+19\) |
| second | \([-93,81]\) | \((586,0,455,140)\) | \(z^3+394\) |

The extremes of \(g\) survive reduction. For the original fourteen rays we also compute each **bivariate gcd directly**, independently of both the two specializations in the original note and the local splitting proof above. Every gcd is constant after removing excluded factors. The degree products in coordinate order followed by \((1,2,3,4,5,6)\) are

* \(20304,20304,21168,22050,21168,20304,96408\) for the first seed.
* \(54054,54054,55458,56880,55458,54054,160398\) for the second.

## Audit of the fixed circles and self-dual argument

For the D5 argument, take the conjugates in \(W(D_5)\) of the product of the two spin-node reflections. These are exactly the ten double sign changes. For the folded argument, use the diagram involution and lift the three single sign changes fixing the first coordinate by enumerating the subgroup generated by \(s_2,s_4,s_3s_5,s_1s_6\). Its order is \(1152\). In each case the verifier tests commutation and computes Smith factors of the sum of the difference images \((h-1)M\) on the full rank-six character lattice. They are five ones with rank five, both on \(Q,P\) in the D5 case and on \(Q\) in the folded case. Hence there are no hidden fixed components. The resulting cocharacter lines are the asserted ones.

For the self-dual argument the extra involution preserves the actual character. It acts on the torus, on the gradient via the invariant metric, and on the local fold germ used in parity. These actions and commutation suffice throughout the valuation proof of parity. No membership of that involution in the Weyl group is needed. Self-duality kills the order-three central character, so this calculation on \(Q\) applies to every weight claimed there.

An alternative check of the maximum near the origin is the [joint moment bound](E6_AXIS_MOMENTS.md) through \(t=2\). It gives a unique strict maximum of height above \(0.6102\), at \(0<t_*<1.06\), and positive transverse Hessian up to the common compact sign. This uses the full six-dimensional invariant quartic. Beyond that interval and through \(\pi/2\) in the compact angle, the long-root diagonal estimate in the folded proof is below \(0.60\) since \(\sigma\sin(2/\sigma)\ge2-8/72\). For the remaining half circle, each doubled half-root splits into orthogonal roots, each evaluating to one on the axis. Restriction to their commuting root groups therefore uses two angles of magnitude \(\theta/2\), up to centralizing phases of modulus one. Differentiation along their sum moves both angles at unit speed. The four dimension bounds for the product in the folded proof are at most
\[
              \max(1.08\sqrt2,\sqrt2,1.08+\sqrt2/3,4(1.08)/3)<1.60.
\]
The average of those sums is precisely the axis. Division by \(\sigma\ge\sqrt{12}\) suffices. Oddness and the near-origin lower bound exclude any reflected competitor. This checks the compact fold argument independently of the separate one-dimensional polynomial envelopes. The parity result only counts critical inverses modulo two.

## Replay

Run with assertions enabled from the directory containing this note.

~~~sh
sage -python tools/check_e6_regular_audit.py
sage -python tools/check_e6_axis_moments.py
~~~

Both passed. The first checks lattices, seed characters, Hessians, reductions, all fourteen direct gcds and the directional polynomial identities. The second supplies the near-origin estimates and full-space invariant calculation.
