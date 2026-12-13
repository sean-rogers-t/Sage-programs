# Stretch divisibility on independent faces

The [disconnected-face exclusion](E6_DISCONNECTED_FACES.md) requires some coprimality for its path coefficients. For central transfers there are two other tests which can avoid those hypotheses. Both keep track of all multiplicities. The first uses [Aluffi's specialization function](https://arxiv.org/pdf/1009.2483), Definition 2.1 and Lemma 2.2. The rest of the argument is a deduction here from that construction and the [boundary Euler formula](BOUNDARY_EULER_ROTATIONS.md).

Use the same notation as in the disconnected-face calculation. In particular \(m=\gcd_i(\lambda_i+1)\), \(P_i=(\lambda_i+1)/m\), \(x_i=t^{-\alpha_i}\), \(X_i=x_i^m\), \(w_i=\langle-\alpha_i,v\rangle\ge0\), \(I=\{i:w_i=0\}\). The scalar is the full character \(\Phi=\chi_\lambda\). Work on any torus isogeny on which the character is defined and \(v\) is primitive.

**Theorem.** If \(I\) is independent of any size and at least two nodes lie outside \(I\), then
\[
                             m^2\mid E_\Phi(v).
\]
This holds in every simple type without a coprimality condition on the reduced labels. It applies to strict weights as above and also to nonzero dominant weights. In particular **every strictly dominant root-lattice E6 weight with \(3\mid m\)** needs at most rank four to compute all its affine total rotations. Indeed the independent faces drop out modulo three, including in the opposite orientation, and the other directions reduce by the [fixed-torus congruence](FIXED_EULER_ROTATIONS.md). The theorem concerns finite-target escape. It does not assert the same divisibility for the poles above target infinity.

## A local form of the Euler sum

Choose the toric compactification in the boundary formula to contain the primitive ray \(v\). The one-ray chart is \(\mathbb A^1_\tau\times O\) with \(O\) the angular torus and \(\tau\) a character pairing to one with \(v\). Use the closure \(V\) of the graph of \(\Phi\) into the scalar projective line on this chart. Let \(Z\) be the scheme fiber of \(\tau=0\) on \(V\), and let \(\psi_{Z,V}\) be the specialization function. Then
\[
 E_\Phi(v)=(-1)^{n-1}
       \int_{Z\cap\{z\ne\infty,c\}}\psi_{Z,V}\,d\chi_c
\]
for general scalar \(c\), where \(z\) is the projective scalar coordinate and the Euler integral uses compact supports. Extend the integrand by zero off \(Z\) if necessary.

Indeed restrict the resolution in the boundary theorem to the chart. It is proper birational over the graph, unchanged off \(Z\), and pulls back \(Z\) to a normal crossings divisor with multiplicities. Exactly the boundary components with order vector \(a_i v,\ a_i>0\), meet this chart. Their entire open boundary strata lie over \(O\). To see this, a transverse arc at any point of such an open stratum has order vector \(a_i v\), and hence specializes to that orbit in the toric model. The multiplicity of the pullback of \(\tau\) there is exactly \(a_i\). The specialization function is the proper Euler pushforward of \(a_i\) on each single open component, zero at intersections, giving the formula.

The formula partitions additively by any finite constructible stratification of \(O\). Use a simultaneously general level for all the finitely many comparisons. Two observations are useful.

* Specialization is local and is unchanged under étale coordinate changes at corresponding complex points. This can be seen directly by pulling back a normal crossings resolution. The multiplicities and pointwise Euler contribution on the fibers are unchanged. Thus where \(\Phi=\tau^{-h}\) times a product of \(b>0\) smooth transverse factors vanishing at the point, times a unit, the integral over the finite scalar line minus \(c\) at the point depends only on \(b,h,n,c\). The transversality here includes \(\tau\). Absorb the unit in a factor and use those functions with \(\tau\) in an étale coordinate system. Graph closure in this local comparison commutes with the étale pullback by flatness. For \(b=0,\ h>0\), there is just a scalar pole and the finite integral is zero.
* Translating points in an angular stratum by a torus element extends to the chart. If the translated potential divided by the original one extends as a local unit restricting to the **same constant** on the stratum, the two stratum contributions agree. Indeed this unit acts on the projective scalar coordinate and identifies the local graphs and specializations. On the stratum the deleted general level changes by a single constant multiplier, which has no effect by constructibility for general levels. Translation scales \(\tau\) by a constant too, leaving the scheme fiber unchanged.

## Partition by angular string zeros

The normalized character on the chart is, up to units,
\[
      \prod_{i\in I}\frac{1-x_i^m}{1-x_i}
                 \ \frac{N_P(X)}{\prod_{i\in I}(1-X_i)} ,
\]
where \(N_P\) is the shifted normalized Weyl numerator. The actual scalar has an extra pole monomial of order \(h>0\) and an angular unit. The displayed quotient involving \(N_P\) is regular. This follows by canceling all the vanishing simple denominator factors in the Weyl formula. At \(\tau=0\) that quotient is the product of the reduced strings \((1-X_i^{P_i})/(1-X_i)\), since all positive-order variables vanish. Call the zeros in the first product common, and zeros of the reduced strings active. These kinds are disjoint and the roots on each string are simple. Partition \(O\) by specifying the indices and exact values of all such zero letters \(x_i\), leaving the rest in the complements. These strata involve only the letters in \(I\).

At strata with at most one active index the scalar has precisely the local transverse model in the first observation. The common factors are independent coordinates, and in the one-active case there is a further smooth factor independent to first order of those coordinates and \(\tau\). Thus the integrand after integrating out the scalar is constant on each such stratum. But the stratum has Euler characteristic zero. The simple letters in \(I\) are independent, and
\(\dim O=n-1>|I|\), so a positive-dimensional torus is free as an extra factor. Explicitly one can split off the connected kernel of the map to the \(I\)-letters by a choice of lattice basis. Hence none of these strata contributes.

On any remaining stratum, let \(b\ge2\) be the number of active indices. Hold all other simple letters fixed and independently multiply each active letter by any \(m\)-th root of unity. One can do so by a torus translation, since even on an isogenous torus the map to the full simple-root torus is surjective. This gives \(m^b\) distinct strata. The normalized numerator in the \(X\)-variables is unchanged and the pole monomial changes only by a constant. In the **full denominator**, all positive roots of zero order are precisely the independent simple roots in \(I\). Denominator factors of positive order in their root monomial restrict to one, and the denominators involving the translated active letters \(x_i\) are nonzero since \(x_i^m\ne1\). The other possibly vanishing denominator factors are unchanged and cancel in the ratio. Consequently the ratio of scalar potentials is a local unit constant on this stratum. The second observation proves equality of all \(m^b\) contributions. Summation proves the theorem.

## A second relaxation by cyclotomic degrees

For the E6 **modulo three** application of the disconnected-face proof, in its two coprimality tests it suffices that no common prime divisor be \(3\) or \(2\bmod 3\). In other words, common factors made entirely of primes \(1\bmod 3\) can be ignored. This statement needs no assumption on \(3\mid m\).

To justify the relaxation, use the actual generic-wall valuation definition of \(E(v)\). Count the finitely many normalized branches over a generic geometric point of the wall, with positive oriented source orders. Automorphisms of the algebraic constants act on these data because the gradient and the wall have rational equations. Equivalently normalize the generic radial target line over the algebraic closure of a pure transcendental field of tangential coordinates. The source orders are preserved, and the unit simple letters on \(I\) have well-defined angular limits in the residue field. Group the branches according to exact finite tuples of relevant roots of unity occurring among those limits, fixing their indices. For instance one can specify exactly which of the limits \(X_i\) have finite multiplicative order and all their values. Algebraic automorphisms extend to the algebraically closed residue field fixing the independent parameters, and preserve whether an element is a root of unity. All conjugate tuples contribute equally. For a tuple of joint order \(L\) its orbit has size \(\varphi(L)\), since the entries generate the full group of \(L\)-th roots. Thus it contributes zero modulo three whenever \(L\) contains a prime \(1\bmod3\), or a factor nine.

For every remaining tuple all the path and arm tests apply. Indeed the adjacent test was needed only to ensure \(X_i^{k_{ij}}\ne1\) at a nonidentity active \(P_i\)-th root, and the extra bridge test only to exclude a nonidentity simultaneous root of the two bridge powers. Either failure under the relaxed conditions would have put the tuple among those discarded. The other estimates are unchanged. This proves the asserted modulo-three relaxation, which need not give integral vanishing.

These deductions leave cases in which active orders use small common primes and the path or arm coefficient vanishes. A vanishing coefficient alone gives neither an escape valuation nor a nonzero transfer.
