# Audit of compact parity on the \(E_7\) root axis

## Conclusion

I find the [regular \(E_7\) argument](E7_REGULAR_SYMMETRIC.md) valid, taking the earlier determinant, alternating-containment and transfer results cited there as inputs. I checked its fixed-subgroup calculations independently, including all possible pair swaps. I also recomputed the moment bounds used for the compact maximum through order ten using actual fundamental weight multiplicities, then checked the inequalities by real-root isolation.

There is an additional simplification. At a finite limit, a pair stable under the specified Weyl subgroup already has **both lifts fixed individually**. This is particular to the choice of group and lattice here. It cannot simply be assumed at an escaping pair. I give the order argument separately below.

This audit concerns the passage from compact parity to the group. It does not supply an independent proof of the underlying general permutation classification. For the [stretched exceptional fundamentals](STRETCHED_EXCEPTIONAL_SEPARATION.md) there is a different, local algebraic proof giving the stronger count of exactly one generic fold modulo deck. The compact proof only needs oddness and applies to arbitrary strictly positive Dynkin labels.

## Lattice calculations

Use \((v,r)\) for \(v+(r/2)a\), \(a=e_7-e_8\), with dot product matrix \(E=\operatorname{diag}(1,\ldots,1,1/2)\). Put
\[
 D=\{(v,0):v\in\mathbb Z^6,\ \sum v_i\ \text{even}\},\qquad
 h=\tfrac12(-1,1,1,1,1,1,2).
\]
The six usual simple roots \(e_i-e_{i+1},e_5+e_6\) of D and \(h\) give a basis of \(Q\). In fact every \(r=1\) root differs from \(h\) by an element of \(D\), and \(a-2h\) also belongs to \(D\). If \(B\) has these basis rows, the determinant of \(B E B^t\) is two. Its inverse times \(B\) gives a basis of \(P\). The weight
\(\eta=((1/2)^6,0)\)
lies in \(P\) and outside \(Q\), as does each \((e_i,1)\), by direct dual-basis calculation. Changing evenly many signs of \(\eta\) preserves its class. Write \(z\) for the nonidentity center, so evaluation there is minus on this class. The axis circle has primitive period at both levels since \(h(a)=1\), while every weight pairs integrally with \(a\).

For the effective root-lattice problem, take all even sign changes in six positions. In this basis the image of all differences \(s-1\) on \(Q\) has exactly the row lattice of \(D\) and six unit elementary divisors. This gives one connected fixed circle. On \(P\), \(P/D\) has an order-two torsion generator \(\eta\) and a free generator \(h\). Thus the compact points killing \(D\) are precisely the axis circle and its translate by \(z\). One must distinguish which problem uses which of these statements.

## An alternative finite-limit test for the faithful case

Let \(S\) consist of the two independent whole-block sign reversals on blocks of sizes four and two, the regular Klein translations on the four positions and the transposition of the last two. Let \(s_0\) reverse all six signs and \(j(t)=z/t\). The subgroup has rank five over \(\mathbb F_2\).

Suppose \(t\) is any complex torus point with unordered pair stable under \(S\).

1. We cannot have \(s_0 t=jt\), since evaluation on \(\eta\) would give \((t^\eta)^{-1}=-(t^\eta)^{-1}\). Hence \(s_0 t=t\) and \(t^\eta=\pm1\).
2. Extend evaluation to a finite overlattice containing the vector characters \(e_i\) and \(a/2\). Such an extension exists by divisibility of \(\mathbb C^*\). Write \(y_i=t^{e_i}\). Evaluating \(s_0 t=t\) on \((e_i,1)\) gives \(y_i^2=1\).
3. Every permutation generator fixes \(\eta\). It cannot exchange the pair because \(jt\) takes the opposite value there. Hence it fixes \(t\), and evaluating on \((e_i,1)\) makes \(y_i\) constant on each block.
4. A whole-block reversal changes \(\eta\) by minus the sum of the vector characters on its block. Their product value is one, by even size. Thus it too cannot exchange the pair.

This includes all generators. Moreover the compact involution \(\tau(t)=1/\bar t\), if preserving the pair, must fix \(t\) as well since \(t^\eta=\pm1\). This places \(t\) on the compact torus.

**Independent Smith test.** Even without the preceding argument one can solve for every possible homomorphism \(S\to\{\pm1\}\) specifying returns. For generators \(s\) and assigned signs \(\epsilon_s\), stack the rows
\[
                (s-\epsilon_s)\mu,\qquad \mu\in\text{a basis of }P.
\]
Prescribe value \(1\) for a positive return, and \(\mu(z)\) for a negative one. Write these prescribed signs as \((-1)^{b_i}\). If \(U M V\) is Smith form of the row matrix \(M\), compatibility requires every entry of \(U b\) on a zero row to be even. Conversely these conditions suffice by divisibility. Each of the 31 nontrivial assignments fails this test. For the trivial assignment the nonzero elementary divisors are \(1,1,1,1,2,2\). Thus the full fixed compact subgroup consists of four circles, before the two unwanted circles are excluded analytically. The script computes these data from the displayed root basis.

## Why this calculation is legitimate after valuation specialization

A generic point on the specified local branch sheet is studied over
\(\mathbb C((u_1))\cdots((u_6))\).
The simple fold and transverse invertibility make the projection to the transverse target a local parameter system. These parameters can be taken in simultaneous sign directions, and multiplied by \(i\) to be real under the compact involution. The germ is stable under all the actions since the original compact fold point is fixed. This deals with the chosen germ even if other branch sheets also pass through the axial value.

There are two different counts to keep apart. A nonfixed orbit of **field factors** in the generic finite reduced pair algebra has even total degree. For an invariant factor one can choose an embedding in an algebraic closure and then choose a geometric lift of its pair. For each symmetry extend its action on the base to the closure. Since the factor is preserved, composing by a base-field automorphism of the closure lets us compare the transformed pair with the chosen one. Its lift can return to either member. Such choices need no group law.

These comparisons preserve the successive valuation flag by uniqueness over complete discrete valuation fields, repeated in residue extensions. They also preserve the full ordered value of each element after identifying the value group rationally with the base group. Indeed on a finite extension the valuation group contains the base group with finite index, and a torsion-free ordered group admits at most one such extension of the identity into its rational span. Equivalently a positive power has value in the base group, which all the sign and conjugation operations fix. The coordinates of the value vector can therefore be compared on all levels at once.

Let \(w\) be the resulting order homomorphism on \(P\) for the lift. If \(w\ne0\), each Weyl comparison must send \(w\) to \(w\) or to \(-w\) with one common choice across levels. Thus the nonzero rows belong to one simultaneous character space. These spaces are the axis, four lines from the regular four-position permutation action and two lines from the regular two-position action. Whole-block sign changes distinguish even the two constant block lines from one another and from the axis. Each line on a block has equal absolute entries there. The checker also intersects rational eigenspaces explicitly for all 32 characters.

* For the axis, the first nonzero row would pair to zero with the limiting axial target. At its level all earlier torus coordinates reduced as units. In a one-variable Puiseux expansion the log derivative of the reduced character has zero constant coefficient. On the other hand it is the pairing of the finite reduced outputs with the log velocities, whose constant terms are the orders. Reduce that pairing through the remaining levels. This gives the claimed impossible orthogonality.
* For a block line \(s_0\) must exchange the lifts in the comparison. Choose a sign change of \(\eta\) with exactly half of the block signs matched and half opposed to this line, adjusting parity off the block. This odd-central-class weight \(\xi\) has **zero full valuation**. Its value has a nonzero terminal complex residue. Since \(s_0\xi=-\xi\) while the compared return is \(j\), this residue would equal its negative (equivalently their inverses would agree). The final action on coefficients for this holomorphic comparison is the identity, even if the corresponding extension acted nontrivially on earlier residue fields.

Thus invariant factors specialize in the torus and only **now** can the finite-limit test be applied. The composite valuation point of the lift gives a complex limit \(t\) with the above stable pair and compact involution. Every embedding of a fixed factor has the same terminal pair by uniqueness of the valuation at every step and algebraic closedness of the final residue field.

## Removing the extra circles and lifting back

When both blocks have the same sign, \(t\) kills \(D\). The two circles here are exchanged by \(j\). The strict compact maximum on the first circle selects just one pair above the specified value.

When signs differ, each of the four orthogonal half-root evaluations constructed in the main note is the same. Indeed any difference changes signs in whole matched pairs, whose sign contribution is one. Reversing one initial sign in each block multiplies the common evaluation by \(-1\). The checker enumerates all 32 allowed starting patterns and both opposite assignments to the two blocks. In every case the four roots are orthogonal, sum to \(2a\) and give these two opposite possible evaluations. Hence one frame has all root values at distance at least \(\sqrt2\) from 1. Restriction to the four commuting compact rank-one groups **with a complementary torus** then bounds the axial component uniformly below the selected maximum. The complementary phases are constant along \(a\). The possibly nontrivial finite kernel of the torus product does not change the estimate.

Finally a fixed field factor cannot hide several geometric pairs converging to the selected pair. Choose the lift with the specified terminal point. Use the equations of the transverse outputs and the vanishing Jacobian. Their source derivative is invertible at that point by the simple one-dimensional critical point and transverse nonsingularity. Given two such lifts in a common finite extension, subtract the equations at the last residue level. The matrix of divided differences is a unit there, hence the lifts agree at that level. Repeat up the tower. The Jacobian remains a unit since the final reduction is nonzero. Therefore there is at most one geometric pair among fixed factors, and it exists already over the Laurent field by the local analytic fold. The resulting parity is odd. This argument does not require other inverses over the special axial target to be isolated.

## Independent analytic and moment computation

~~~sh
sage -python tools/check_e7_regular_audit.py
~~~

I ran the checker with assertions enabled. It passed in about thirteen seconds in the shared Sage environment.

In addition to the lattice tests, it recomputes the moments by a third route. Use direct weight multiplicities of all seven fundamental modules. Restrict to the highest root, multiply the normalized exponential series by the Weyl denominator series without its leading zeros, and include the trivial module. For each coefficient through order ten interpolate on these eight rows in the invariant monomials given in the [moment proof](E7_AXIS_MOMENTS.md), checking full rank. This uses the standard basic degrees cited there. Expand into translated Dynkin variables and compare **every** coefficient ratio. The extrema agree exactly at all four required even degrees above variance, including \(49125413197/58556160\) as the upper tenth moment. This reconstruction uses neither the singular-axis orbit alternant nor the radial differential recursion.

For the peak proof the checker isolates real roots of the rational comparison polynomials. The replacement sine bound follows on the first interval by comparison with the degree-25 Taylor upper bound, and beyond it by positivity after translating by seven. The lower sine estimate also controls negative excursions on the initial interval. The short gap in the first tail estimate is covered by the seventh-degree sine lower bound at \(1.94/3\) and monotonicity of sinc. The second tail uses the same four-root inequality as the extra-circle exclusion. The transverse estimate needs the quartic polarization for all real transverse vectors, giving a definite real form and hence complex nonsingularity.

I found no missing valuation, disconnected fixed subgroup or peak hypothesis in this step from alternating containment to the stated regular \(E_7\) groups.
