# Cartan squares, real inverses and central rotation parity

## A theorem independent of type and regularity of the weight

Let \(G\) be simple and simply connected, in characteristic zero over \(\mathbb C\). Use a split real form for real statements. Take a nonzero dominant integral highest weight \(\lambda=2\nu\), allowing walls. Write \(\Phi=\chi_\lambda\) and \(F=D\Phi\) for its logarithmic torus gradient. The original Springer–Cayley map in common coordinates is \(F/a_\lambda\) for \(a_\lambda>0\). Also consider
\[
                    \frac{F}{a_\lambda(\Phi-c)}
\]
as in the [shifted trace problem](SHIFTED_TRACE_MONODROMY.md). The irreducible of weight \(2\nu\) is the **Cartan square**, the highest-weight summand in the tensor square of the irreducible of weight \(\nu\).

**Real theorem.** On every sign chamber of either the original or effective split real torus the original map is proper and surjective, with topological degree of absolute value one. For an explicit interval of real shifts, on every such chamber the shifted map hits every point of the interior of the scaled weight polytope \(\operatorname{conv}(W\lambda)/a_\lambda\). Over regular values there each chamber has an odd number of preimages. Thus in the original problem every regular split semisimple real Lie target has at least \(2^{\operatorname{rank}G}\) real group inverses. The shifted version has this bound on regular split targets in the indicated interior.

**Rotation theorem.** Let the rank be at least two, and write \(K\) additively for the central kernel. For both the original map and general shifts every total rotation on the actual inverse points belongs to \(2K\). This holds on the ordered, unmarked and Lie bases. More precisely, every divisorial order of the product of all effective inverse points is an **even cocharacter**. The sums measure how the lifts over the effective inverse points rotate in their central torsors, counting all packets.

In particular for **every even highest weight of E7**, the total is zero. In the shifted problem the monodromy on actual inverse points is exactly the kernel of sum in \(K^d\rtimes S_d\) by the [general projection theorem](SHIFTED_TRACE_MONODROMY.md), where \(d\) is the degree after dividing by \(K\). Here \(K\) has order two. The parity restriction holds simultaneously for any list, and for all simple types with central kernel of exponent two it gives zero total, including type B. We make no general assertion of equality with \(2K\).

The split real compactness and degree argument, the parity application and the norm identity below are project deductions. The inputs are highest-weight theory and Schur averaging on a compact form, standard real topological degree, the [Kostant–Michor construction](https://arxiv.org/abs/math/0109066) in [Rogers's torus coordinates](https://arxiv.org/abs/1701.01538), and the earlier project results specifically linked here. We make no priority claim.

## 1. A positivity bound over every sign chamber

Take a maximal compact form \(U\) with the standard compact torus, invariant Hermitian metrics and unit highest vector \(v\) in \(V_\nu\). Write \(d_\eta=\dim V_\eta\). With probability Haar measure, and inner product linear in the first variable, Schur averaging gives
\[
 \frac{\chi_{2\nu}(g)}{d_{2\nu}}
        =\int_U \langle g k v,k v\rangle^2\,dk.
\]
Indeed \(v\otimes v\) lies in the irreducible \(V_{2\nu}\), and its rank-one projector averaged there is the identity divided by dimension.

For a real point \(t\) of the effective torus lift to any complex point of the original torus. Divide the diagonal operator on \(V_\nu\) by its highest eigenvalue \(t^\nu\), meaning evaluation of the highest weight on that lift. All remaining eigenvalues are **real**, since weight differences lie in the root lattice contained in the effective lattice. Orthogonality of different weights thus makes the normalized operator \(A\) Hermitian. The integrand after division by \(t^{2\nu}\) is a real square and is positive near \(k=1\). In particular
\[
       \operatorname{sign}\Phi(t)=\operatorname{sign}t^\lambda .
\]
This also applies to any Levi face character divided by its highest monomial, since the retained highest weight is itself even. Thus **no face character has a real torus zero** in its natural angular lattice.

We will use the quantitative bound
\[
       |\Phi(t)|\ \ge\ C\max_{w\in W}|t^{w\lambda}|,
       \qquad C=\frac{d_{2\nu}}{d_\nu^2}>0.
       \tag{1}
\]
For any matrix \(A\), the functions \(k\mapsto\langle A k v,k v\rangle\) span a left-translation invariant space of dimension at most \(d_\nu^2\). For an orthonormal basis in \(L^2(U)\) the sum of squared absolute evaluations is constant by translations and equals the dimension by integration. By Cauchy–Schwarz, the square of any evaluation is therefore bounded in absolute value by \(d_\nu^2\) times the squared norm. Apply this at representatives of the Weyl group with the above Hermitian \(A\), and multiply back by \(|t^\lambda|\). This proves (1).

## 2. Properness, real degree and the shift

Write \(t=\epsilon\exp x\) in each chamber, with \(\epsilon\) its two-torsion sign and \(x\) a real cocharacter vector. The effective torus has all \(2^n\) signs for rank \(n\). The original torus may cover some effective chambers multiple times and miss others. The same argument holds directly on each original chamber.

Let \(\Delta=\operatorname{conv}(W\lambda)\). It contains zero in its interior by irreducibility of the Weyl action. Along a sequence escaping to infinity pass to a subsequence with \(x/\|x\|\to u\). Write \(h=\max_{\mu\in\Delta}\langle\mu,u\rangle>0\). After dividing all monomials by \(\max_w|t^{w\lambda}|\), those outside the exposed face go to zero exponentially. The denominator in (1) grows exponentially and the bound prevents cancellation. It follows that
\[
                 \langle F/\Phi,u\rangle\longrightarrow h .
\]
Since \(F/\Phi\) stays bounded, one may also pair with \(x/\|x\|\). In particular the original map is proper and, after multiplying by the chamber sign of \(t^\lambda\), points strictly outward on every sufficiently large sphere even after subtracting any fixed target. Its degree after that sign is \(+1\), by straight homotopy on the sphere to the radial map. Degrees here use compatible real coordinates for vector and dual spaces.

For \(|c|<C\) real the shifted denominator never vanishes by (1), since the maximum there is at least one. The same limiting pairing proves the outward property after subtracting any target in the interior of \(\Delta/a_\lambda\). All its inverses are bounded. This gives degree \(+1\) there for each chamber.

We will also need parity over generic exterior real targets. For these the shifted degree is **zero** on every chamber. To see this, multiply both numerator and denominator by the sign of \(t^\lambda\). Deform the sign-corrected potential by linear interpolation to \(\chi_\lambda(\exp x)\), and the sign-corrected constant linearly to zero. Use the gradient of the interpolated potential upstairs. The potentials are positive and satisfy (1) uniformly, so the denominators stay nonzero. Any escaping sequence throughout this compact deformation has a subsequence whose limiting output lies in the affine span of a proper face of \(\Delta/a_\lambda\), by the same normalized monomial calculation. A generic exterior target avoids these finitely many proper affine spans. Thus degree at that target is unchanged. At the positive endpoint the output is a scaled positive weighted average of weights, entirely inside the polytope.

Even at the starting map, regular values therefore have the same inverse parity on all chambers off the exceptional spans. For the original map this holds everywhere on the regular values. Surjectivity in the stated regions follows also at critical values by the nonzero degree. For Lie targets conjugate into the split real Cartan use equivariance. An inverse of a regular semisimple target centralizes it, so the torus count is the relevant one.

## 3. An exact comparison of products, valid for arbitrary weights

We separate a general observation about the shift. Allow any nonzero irreducible input here. In the effective torus let \(N(y)\) and \(N_c(y)\) be the products of all generic effective inverses for the original and shifted projections. These are rational maps, by taking field norms of characters.

For each affine polar hyperplane in the [shifted theorem](SHIFTED_TRACE_MONODROMY.md), write its equation as \(\ell_H(y)=1\) with \(\ell_H\) linear, and let \(v_H\) be its full cocharacter order in the shifted product, before reducing modulo the kernel lattice. These hyperplanes and orders are real and independent of the general \(c\). Use the notation \(b^v=v(b)\) for a scalar raised to a cocharacter. Then
\[
       \boxed{\displaystyle N_c(y)=N(y)\prod_H
                       (1-\ell_H(y))^{v_H}.}
       \tag{2}
\]

Indeed the [common polarization](SCALAR_PROJECTION_THEOREM.md) and shifted prime comparison identify the orders along all through-origin hyperplanes with the original orders, leaving exactly the displayed affine ones. There are no other prime orders. Consequently the ratio of the sides is constant in \(y\), by unique factorization. It is fixed by \(W\), since \(W\) permutes the normalized affine equations with their orders and the products are equivariant. Only finitely many torus points are \(W\)-fixed. The ratio varies rationally in \(c\), by taking the norm over the parameter field and specializing on a common generic finite étale open. Thus this constant is independent of general \(c\).

Moreover \(N\) is homogeneous of degree zero. Its order vectors over through-origin hyperplanes sum to a \(W\)-fixed cocharacter, hence zero. To identify the constant evaluate at \(y/(-c)\) and let \(c\) tend to infinity for a general \(y\). The rescaled shifted map converges near the ordinary inverse points to the original, regularly in \(1/c\). Each distinct ordinary inverse lifts by the implicit function theorem, accounting for the entire fiber by equality of degrees. Equivalently take a general \(y\) for which the product identities specialize at \(y/(-c)\) for general \(c\). The product therefore tends to \(N(y)\) while the affine factors tend to one. This proves (2).

For any list this identifies the effect of forgetting the marking. After quotienting translations by the ordered shifted subgroup, **the Weyl discrepancy equals the original discrepancy mapped to this quotient**. Indeed the normalized affine factor tuple in (2) has a rational lift there obtained by lifting its order cocharacters. These cocharacters lift by definition of the ordered subgroup and the lifts are unique for an isogeny. Thus they lift Weyl equivariantly, and so does their rational product because all affine equations are normalized at the origin. The only added ordered generators are the polar columns. One must group coincident hyperplanes across maps before applying this argument.

## 4. Positivity forces the parity result

Return to \(\lambda=2\nu\) and rank \(n\ge2\). Take either the original map or a small real shift which is also general. For a generic real target and any effective character, nonreal pairs of inverse points contribute **positive** factors to its norm. Real contributions have product sign determined by the inverse parity on each sign chamber. Those parities agree. The product of the values of any sign character over all \(2^n\) signs is positive, because a nontrivial sign character takes the value \(-1\) exactly \(2^{n-1}\) times. Thus the entire norm tuple lies in the positive real torus.

Every order vector occurs on a real hyperplane. For the original map this is the [hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md), and for the shifted problem it follows also from (2). An odd order of a real rational function along such a prime would change its sign across a general real point there. Therefore all cocharacter orders are even. Formula (2) extends this result, and positivity of the generic product, to every general shift.

The quotient of the effective cocharacter lattice by the original one identifies with \(K\). Thus even orders give ordered totals in \(2K\) by the [norm rule](GENERAL_ROTATION_FORMULA.md). To check unmarked totals pass to the original torus modulo \(2K\). There the product has a rational lift, since every order cocharacter lifts. This follows by factoring the product into powers of irreducible equations and lifting the constant. The lift's discrepancy at a simple reflection is a constant element of \(K/2K\).

At a generic real point of the corresponding reflection wall the product has order vector zero. Indeed any through-origin order there would be normal to the wall, yet equivariance makes it reflection-fixed. Thus the lift also specializes there. The product specializes to a **positive** reflection-fixed point. It has a unique positive lift by the isomorphism of real logarithm spaces. That lift must be fixed, and all other lifts differ by the central kernel, fixed too. Consequently the reflection discrepancy is trivial. This treats every type, even when a coroot torus meets the center. Passing to the Lie base gives the same constraint by the [transfer argument](UNIFORM_MONODROMY_TRANSFER.md).

## 5. Checks and sharpness

* The rank hypothesis matters. In rank one an even nonzero highest weight has kernel of order two. Each top pole has angular dimension zero and weight one, so the shifted total there is nontrivial.
* In higher rank evenness cannot be raised uniformly to divisibility by four. For \(\mathrm{SL}_4\) take \(\lambda=2\rho\), in the root lattice, with kernel of order four. For the facet omitting node one the [top pole rule](POLAR_ROTATION_TEST.md) uses the \(A_2\) angular complement. By the Weyl product this excludes nontrivial cube roots at \(x,y,xy\). Its Euler characteristic is ten. The torus and individual walls have Euler zero, the three pairs of directions contribute four intersections each, and two triple points are subtracted. The normal has order four modulo the coroot lattice, giving a shifted total of exact order two.
* For a direct algebraic check of (2) with both horizontal and polar factors, take the reducible tensor character of the defining \(\mathrm{SL}_3\) representation to power \(3k\), \(k>0\). On effective letters \(x,y\) use \(\Phi=(1+x+y)^{3k}/(xy)^k\). Put \(p=(x,y,1)/(1+x+y)\), so \(\Phi=(p_1p_2p_3)^{-k}\). Normalize the first two outputs by \(3k\) and extend them by \(y_3^{\rm out}=-y_1^{\rm out}-y_2^{\rm out}\). Write \(b_i=y_i^{\rm out}\). Both inverse problems give \(p_i=1/3+s b_i\). The respective scalar equations are
  \[
       s=(p_1p_2p_3)^k,\qquad s=1-c(p_1p_2p_3)^k .
  \]
  Both give \(3k\) sheets generically, recovered by the ratios. Evaluate each scalar polynomial at the roots \(-1/(3b_i)\) of the linear factors and take quotients. The products of \(p_i/p_j\) are respectively
  \[
        (b_i/b_j)^{3k-1},\qquad
        (b_i/b_j)^{3k-1}\frac{1+3b_i}{1+3b_j}.
  \]
  This example verifies the normalization including the constant independently of the irreducible theorem.

These degree statements allow nonconvex signed chambers. For example in type A2 with highest weight twice the defining weight, \(2\Phi=\sum x_i^2+(\sum x_i)^2\). Along \((16,-e^t/4,-e^{-t}/4)\) its second derivative is negative at zero.

The [exact replay](tools/check_cartan_square_rotations.py) checks the last formulas by multiplication determinants, the order-two example by an independent angular degree computation and the signed character behavior in a small case. The all-weight proofs are the averaging, degree and norm arguments above.

~~~sh
python tools/check_cartan_square_rotations.py
~~~
