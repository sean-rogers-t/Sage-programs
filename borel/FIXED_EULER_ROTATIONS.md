# Reducing boundary orders modulo a prime by restricting the character

This is a deduction from the [boundary Euler theorem](BOUNDARY_EULER_ROTATIONS.md). It lowers the dimension in the E6 central transfer test even for singular face restrictions. Simply setting the target equal to a fixed vector in a generic inverse computation could land on a branch or an excess locus. The proof instead specializes the **source potential**.

## Fixed tori

Let \(A\) be a finite \(p\)-group acting on a complex torus \(T\) by group automorphisms preserving a Laurent polynomial \(\Phi\). Write \(M,N\) for the character and cocharacter lattices. Let \(v\in N^A\) be primitive and assume that some integral character \(m\in M^A\) has
\[
                         p\nmid\langle m,v\rangle.
                         \tag{1}
\]
Write \(T^A=\coprod_j T_j\) for the components of the whole fixed subgroup. Each is a translate of the torus with cocharacter lattice \(N^A\), so \(v\) remains primitive there. Use translation to view \(\Phi_j=\Phi|_{T_j}\) as a Laurent polynomial on that torus. Assume the log gradients of \(\Phi\) and every \(\Phi_j\) are dominant. Then the oriented sums of source orders satisfy
\[
                    E_\Phi(v)\equiv\sum_j E_{\Phi_j}(v)\pmod p .
                    \tag{2}
\]
The same formula works for the opposite ray. The choice of translating points makes no difference. For rotation totals the relevant difference of oriented orders therefore also satisfies (2).

**The condition on the integral character is substantive.** Let a cyclic group of order \(p\) permute \(p\) coordinates cyclically, \(\Phi=\sum x_i\), \(v=(1,\ldots,1)\). The target is the vector of coordinates itself, with \(E_\Phi(v)=0\) since simultaneous vanishing does not give a hyperplane. The diagonal fixed torus has \(\Phi_1=p t\) and \(E_{\Phi_1}(v)=1\). Every invariant character pairs with \(v\) in \(p\mathbb Z\).

### Proof of (2)

Choose an equivariant compactification \(X\) as in the boundary theorem, with simple normal crossings boundary \(D\) and regular map to the scalar projective line. One can start with an invariant projective toric model, for instance from a full-dimensional lattice polytope summed over the group, close the scalar graph, then resolve equivariantly away from the original smooth open torus and resolve the boundary. This uses characteristic-zero functorial resolution and principalization, as in [Bierstone and Milman](https://arxiv.org/abs/math/0702375). We may further arrange that distinct translates of any one boundary component are disjoint. Blow up the intersections of boundary components in order of decreasing number of components, using strict transforms. In normal crossings coordinates this is barycentric subdivision of the coordinate cones. At each step centers of equal depth are disjoint after the deeper ones are processed, so each simultaneous blowup is equivariant. A set of new components meeting at a point comes from a chain of nested index sets. Distinct translates have index sets of equal cardinality and cannot belong to the same chain.

The closure \(Y\) of \(T^A\) is a union of smooth components of \(X^A\). Indeed near a fixed point one can linearize by lifting a basis of cotangent coordinates equivariantly by averaging and using the inverse function theorem. Components meeting the torus have that intersection as dense open. At a point of \(Y\), every incident \(D_i\) is individually stable by the disjointness property. Its normal character is trivial. Otherwise choose a local defining function transforming by the corresponding nontrivial character on the conormal line, using the character projection by averaging, which preserves a nonzero linear term. That function vanishes on the fixed locus locally, impossible for the closure in question. The simultaneous transverse restriction of all the local boundary coordinates now follows by averaging each one with its nonzero independent linear term. Thus \(Y\) has simple normal crossings boundary given by the reduced restrictions of the \(D_i\). In particular an open boundary component in \(Y\) lies exactly over the open part of one \(D_i\), and has the same cocharacter orders, read in \(N^A\) by restricting all ambient characters. Here and below one allows several disjoint pieces for one \(D_i\).

For each \(Y_j=\overline{T_j}\), the scalar map restricts and \(Y_j\) dominates a complete toric compactification of \(T_j\). Indeed take the translated subtorus closure downstairs in the toric model and normalize. The torus action lifts, and the map from the smooth \(Y_j\) factors through the normalization by normality. Thus the boundary theorem applies on \(Y_j\).

Now compute the ambient Euler sum modulo \(p\). Choose one general scalar level good for all the finitely many components upstairs and in \(Y\). Nonstable components contribute zero together with their translates. For a stable component of cocharacter order \(a v\) with \(p\nmid a\), the Euler characteristic of its open part with poles and that general level deleted is congruent to the Euler characteristic of the fixed locus in the same open part. For instance stratify by stabilizers up to conjugacy. The strata outside the fixed locus have orbit cardinal divisible by \(p\), and Euler characteristic multiplies by the orbit cardinal under the corresponding finite covering of the quotient. This follows also by stratifying the quotient and using compactly supported Euler pushforward.

Every such fixed point belongs to \(Y\). To see why, write the invariant character locally as a unit times a power of a defining function. There is only one boundary divisor there and the exponent is \(a\langle m,v\rangle\), possibly negative but prime to \(p\). Comparing leading coefficients at the fixed point shows the normal character to that power is trivial. Its order is a power of \(p\), so the normal action itself is trivial. Linearization, or the averaged local defining function, now gives a fixed germ transverse to the boundary. This proves the assertion. It explains where (1) rules out a contribution from points fixed **only on the boundary**.

Consequently every surviving ambient term is precisely the sum of the corresponding fixed-boundary terms, up to the common sign \((-1)^{\dim T-\dim T^A}\). That sign is one modulo \(p\). For odd \(p\), the determinant of the action on the complementary real space is trivial, but one still needs even dimension. For example build the fixed space by taking invariants successively under cyclic order-\(p\) subquotients along a normal series. Nontrivial eigenvalues at every step occur in conjugate pairs. This proves (2).

## Consequence for strictly dominant E6

Take a root-lattice highest weight \(\lambda\), so the effective lattice is \(M=Q\), \(N=P^\vee\), and the actual central rotation group is \(P^\vee/Q^\vee\) of order three. Move any proposed ray to the dominant chamber. If \(v\in Q^\vee\) it gives no total. Otherwise let \(I=\{i:\langle\alpha_i,v\rangle=0\}\).

* If \(I\) contains adjacent nodes \(i,j\), one may compute **both residues modulo three in dimension four**, by restricting the entire character to \(t^{\alpha_i}=t^{\alpha_j}=1\). Indeed \(w=s_i s_j\) has order three and \((w-1)Q=\mathbb Z\alpha_i+\mathbb Z\alpha_j\). For the reverse inclusion, order the pair so \(i\) has a neighbor outside it. The difference on that neighbor is \(\alpha_i\), and its cyclic orbit spans the pair. Reversing the order does not change the image lattice. Hence the fixed torus is connected. The restricted gradient is dominant. The weights span the whole real character space before restriction and span its quotient afterwards. Coefficients are positive, so the restricted Hessian at the identity is positive definite. Finally take \(m=3\omega_h\) for any \(h\) in \(\{1,3,5,6\}\) outside the pair, in Bourbaki order. It belongs to \(Q\) and is fixed by \(w\). Each such \(\omega_h\) generates \(P/Q\) by the inverse Cartan matrix. The perfect pairing of the two order-three quotients into \(\mathbb Q/\mathbb Z\) proves (1).
* Otherwise \(I\) is independent, of size at most three by the diagram matching \((1,3),(2,4),(5,6)\). The leading face is a product of rank-one strings, up to a monomial, by the usual highest-weight restriction. For the orientation using minima instead of maxima one uses the opposite highest weight, with the same assertion. If \(|I|\le1\), **both orders vanish**. An escaping angular point must kill the full leading gradient because the scalar face has nonzero pole height by strict dominance. Pairing with the radial vector shows that the face value must vanish, and angular derivatives must vanish as well. A monomial or one nontrivial string has no such zero on the angular torus. With two or three separate strings this test only requires at least two simultaneous string zeros. No vanishing in those cases is inferred here.

Thus any total test requiring the unreduced rank-six calculation can have only two or three disconnected rank-one factors on its leading face. The rank-four restrictions can still be singular. There is no automatic second disjoint-pair reduction for a relevant ray. The only disconnected \(A_2+A_2\) in the diagram uses exactly \(1,3,5,6\), leaving \(v\) in the span over the integers of \(\omega_2^\vee,\omega_4^\vee\), already in \(Q^\vee\).

## Independent test with excess and disconnected fixed locus

Take \(p=3\) and
\[
 \psi=y+z+(yz)^{-1},\qquad
 \Phi=x+x^{-h}(\psi-3)^b,\qquad b,h\ge1 .
\]
Cyclically permute the three angular monomials. Take \(v\) giving order one to \(x\) and zero to \(y,z\). The character \(x\) verifies (1). Dominance also follows from the independent radial and angular support. More explicitly for a scalar Laurent polynomial with spanning exponents the log Hessian determinant is nonzero by Cauchy–Binet. A generic linear order on the distinct exponents picks a unique maximum-weight basis by the greedy algorithm. Its monomial in that expansion cannot cancel since any other basis with the same exponent sum would have equal weight. The three fixed tori have \(y=z=\zeta,\ \zeta^3=1\). Only \(\zeta=1\) has finite scalar limit at \(x=0\). It gives order one, so (2) predicts \(E_\Phi(v)\equiv1\).

Compute the actual integer directly for general angular target \(\beta=(A,B)\). Write \(r=\psi-3\). On an escaping branch \(x\to0\) with angular units, bounded radial output requires \(r\to0\). Write \(D\psi=u\beta\), so
\[
 (y,z,(yz)^{-1})=(1+r/3,1+r/3,1+r/3)
             +u(A-a,B-a,-a),\qquad a=(A+B)/3.
\]
The product is one and the angular target equation is \(x^h=b r^{b-1}u\). At \(r=0\) the product equation has a double root \(u=0\) and one nonzero simple root, since both its quadratic and cubic coefficients are generically nonzero. Near the double root its derivative in \(r\) is one, so \(r\) has order two in \(u\). Near the simple root use \(r\) itself as parameter. The radial output is \(x-h r/(b u)\), bounded at both. The sum of \(x\)-orders is thus
\[
                      (2b-1)+(b-1)=3b-2.
\]
Indeed on a local angular parameter where \(x^h\) has order \(l>0\), normalizing \(x^h=\text{unit}\cdot t^l\) gives total \(x\)-order \(l\), including all branches. For \(l=0\) there is no contribution. This also explains why an extra multiplication by ramification would spoil the congruence.

The [independent exact checks](tools/check_fixed_euler_rotations.py) use Smith forms for the E6 fixed lattices and full angular graph ideals for this last family through \(b=6\). The latter retain the bounded radial output before cutting at \(x=0\). Omitting it would admit spurious points over the other two angular stationary values where the scalar has a pole.
