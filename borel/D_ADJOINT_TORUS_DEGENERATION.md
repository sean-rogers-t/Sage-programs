# Type D torus degree and the target hyperplanes where sheets escape

On the defining matrix torus of \(SO_{2n}\), \(n\ge4\), put \(x_i=z_i+z_i^{-1}\), \(w_i=z_i-z_i^{-1}\). Up to an invertible common scalar, the adjoint generalized Cayley map is
\[
 \Gamma_i=w_i\sum_{j\ne i}x_j .
\]
The simply connected Spin torus maps to this torus with degree two. All counts below are on the indicated original lattice. Write \(C_n=\binom{n-1}{(n-1)/2}\) when \(n\) is odd, and \(C_n=0\) when \(n\) is even.

**Theorem.** The generic degree on \(\operatorname{Spin}_{2n}\) equals
\[
 d_n=2\bigl[\,2^n(2^n-n)-2n C_n\,\bigr].
\]
The same degree applies to the group, torus, and adjoint-quotient maps. In even rank the torus map is finite flat. In odd rank its nonproper-value locus is exactly the union of the coordinate hyperplanes in the target. At a generic point on any one such hyperplane the actual number of solutions is \(d_n-4 C_n\); they are reduced. The target still has torus centralizer in type D. Thus the cardinality can drop even while the target centralizer stays the same. For example, the \(\operatorname{Spin}_{10}\) degree is 1608, and the generic count at one zero coordinate is 1584. [Kostant–Michor, Corollary 3.3](https://arxiv.org/abs/math/0109066) · [Independent classical spectral count](SPIN_ADJOINT_BLOCK_COUNTS.md)

## The generic degree by faces

The character, up to its constant, is \(\sum_{i<j}x_i x_j\). Its Newton polytope in the matrix character lattice \(\mathbb Z^n\) is \(\Delta=\{|u_i|\le1,\ \sum|u_i|\le2\}\). In each orthant this is the radius-two simplex minus the \(n\) unit corner simplices. Its normalized volume is \(2^n(2^n-n)\). Each sign facet has the translated degree-two elementary symmetric character on a torus modulo a common scalar. At a singular zero, homogeneity and the first derivatives would force every coordinate to equal their sum, which is impossible for the nonzero torus coordinates. Its subfaces have the same elementary symmetric form in a smaller set of coordinates, a monomial times a nonempty linear sum, or a monomial. None has a singular zero.

On each coordinate facet the translated character is \(\sum_{j\ne i}(z_j+z_j^{-1})\), in the induced lattice \(\mathbb Z^{n-1}\). Its singular zeros are exactly the \(C_n\) balanced choices \(z_j=\sigma_j=\pm1\) with \(\sum_{j\ne i}\sigma_j=0\). Each has nonsingular logarithmic Hessian. The proper faces of this crosspolytope are simplices with nonvanishing coefficients. Thus there are precisely \(2n C_n\) isolated boundary points for a generic target. In the toric compactification of \(\Delta\) the intersection number of the \(n\) cleared logarithmic-gradient equations is \(\operatorname{Vol}(\Delta)\); the boundary analysis shows they intersect properly there. Each identified boundary point has length one at a generic target by the height-one normal equation (its linear coefficient includes the generic normal target). The generic group degree follows by subtracting these lengths and passing to the Spin torus. This is the earlier \(B\)-type face proof with zero short-weight coefficient; the hull and its lattice are unchanged. [Face and local-intersection argument](BC_MIXTURE_DEGREES.md) · [Root polytope geometry](https://arxiv.org/abs/0809.5123) · [General degree theorem](GENERAL_CAYLEY_DEGREE.md)

## An exact nonproperness criterion

Consider more generally the maps on the matrix torus
\[
 \Gamma^{a}_i=w_i\Big(a+\sum_{j\ne i}x_j\Big),\qquad a\in\mathbb C .
\]
The D adjoint case is \(a=0\). The normalized type B defining/adjoint mixtures with a nonzero adjoint coefficient have this form after scaling.

If a sequence leaves every compact subset of the torus while its targets stay bounded, pass to a subsequence on \((\mathbb P^1)^n\). At least one \(x_i\) is unbounded. For each unbounded coordinate, \(\Gamma^{a}_i\) bounded implies \(a+X-x_i\to0\), where \(X=\sum_j x_j\). Thus \(X\) is unbounded, and every unbounded \(x_i/X\) tends to one. The bounded coordinates have zero limit after division by \(X\). Hence exactly one coordinate can be unbounded. For \(j\ne i\), \(w_j\to0\) with \(z_j\to\sigma_j=\pm1\); we must have \(a+2\sum_{j\ne i}\sigma_j=0\).

Conversely, take such signs and put \(s=z_i\) or \(s=z_i^{-1}\), so \(x_i=s^{-1}+s\). Fix arbitrary finite targets \(c_j\), \(j\ne i\). Near each \(\sigma_j\) use \(w_j\) as coordinate and \(x_j=\sigma_j\sqrt{4+w_j^2}\) with square root \(2\) at the origin. The tangential equations are
\[
 w_j\Big(1+s^2+s(a+\sum_{k\ne i,j}x_k)\Big)=s c_j .
\]
Their Jacobian in the \(w_j\) is the identity at \(s=0\). Thus \(w_j=s c_j+O(s^2)\) on the unique local branch. Since \(w_i=\pm(s^{-1}-s)\), the missing normal equation has limit and expansion
\[
 \Gamma^{a}_i=\pm \frac{s}{4}\sum_{j\ne i}\sigma_j c_j^2+O(s^2).
\]
This also applies with the \(c_j\) varying near any fixed finite values. In particular every escaping sequence has limiting target coordinate \(c_i=0\), and every point of this hyperplane is reached as a limit along such a branch. The compactified graph is proper over the target, so this analytic description of its boundary image gives the algebraic nonproper-value locus.

Consequently, in every type B exceptional mixture ratio of the earlier degree theorem, the nonproper-value locus on the matrix torus is exactly \(\bigcup_i\{c_i=0\}\); otherwise it is empty. The same statement holds for its finite torus covers and descends to the quotient by the Weyl group. In type D balanced signs exist precisely in odd rank. For even \(n\) the torus map is proper, affine and therefore finite; the smooth source and target of the same dimension give flatness. [Mixtures and the earlier finite-locus question](BC_MIXTURE_DEGREES.md)

## What happens at a generic point of the hyperplane

Take \(c_i=0\) and the other \(c_j\) generic. For every allowed sign choice the quadratic coefficient \(\sum_{j\ne i}\sigma_j c_j^2\) is nonzero. Each chart above is locally a biholomorphism to the target when the normal coordinate is retained. It accounts for precisely one escaping matrix sheet. No further chart can escape by the bounded-sequence argument. Finite preimages at the central value contribute one each. To see this, the pullback divisor \(\Gamma^a_i=0\) is
\[
 w_i\Big(a+\sum_{j\ne i}x_j\Big)=0 .
\]
Its two factors have no common component and are squarefree for \(n\ge3\): the second has torus gradient \((w_j)_{j\ne i}\), whose simultaneous zeros are finite in those \(n-1\) variables. Over a generic point of the target hyperplane every dominating component is generically finite and separable; the intersections of components and the singular locus miss a dense open. The pullback divisor is reduced there and the restricted map is étale, so the full Jacobian is nonsingular at these finite preimages. Properness of the compactified graph then shows that the only difference from the generic degree is the number of escaping sheets.

For type D there are \(2C_n\) matrix charts for a fixed diverging coordinate; the twofold Spin cover doubles this loss in cardinality. The cover may introduce inertia at infinity, but each matrix point before and at specialization has precisely two Spin lifts. For type B with \(a+2(n-1-2k)=0\), the matrix loss is \(2\binom{n-1}{k}\) in ranks \(n\ge3\). This last statement counts torus solutions; a zero coordinate in type B is itself a root hyperplane. In type D a generic point here has no root vanishing, so every group preimage actually commutes with the target and lies in its torus.

As a low-rank cross-check, the same calculation in \(D_3=A_3\) gives degree 56 and count 48 on the zero-coordinate hyperplane. In \(SL_4\) that target has eigenvalues \(a,-a,b,-b\); it is generically regular semisimple. The independent type A sign count removes exactly four zero-sum choices instead of two, giving \(4(16-4)=48\). [Type A matrix count](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md)
