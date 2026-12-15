# Counting the E6 jump by projected Newton facets

This gives an independent derivation of the local jump in the [odd-stretch theorem](E6_ODD_STRETCH.md). It also handles several compact Newton facets. It uses the common [fixed resolution rule](STRETCH_QUASIPOLYNOMIAL.md) with [equality included](STRETCH_ALL_LEVELS.md), and no diagonal power substitution or degree comparison across singular quotients. This is a project deduction using classical toric geometry. The local calculation works in arbitrary dimension.

## What to count

Fix the local setting of Sections 1–3 of the odd-stretch proof. In particular the rank-four comparison in E6 has a radial parameter \(T\) and three angular root parameters \(A_i\), all vanishing at the specified point of the powered toric boundary. There is one common ray to count there. For a lift label the scalar order function, in powered units, is that of
\[
                        T^{-H} f(T,A)\prod A_i^{b_i}
\]
with \(H>0\) rational, \(b_i\) nonnegative integers and omitted unit factors. This describes orders. It need not be a single-valued meromorphic function in these coordinates. After fixing the angular lift, the \(m\) radial choices and the \(1/m\) in the radial vector cancel as in the odd-stretch proof. Use the resulting one-label count, **before** the common ambient sign.

Work on a piece with nonzero angular parameters precisely in \(S\), of size \(s\). Keep its residual zero set as well as its complement. Suppose no \(b_i>0\) lies outside \(S\). If there is such an index the whole piece has zero scalar for either residual, so there is no difference to compute. Let \(f_S\) be the restriction to the indicated coordinate subspace. Suppose first it vanishes at the origin, is convenient (some positive pure power occurs on every remaining axis) and its Newton polynomial on every compact face has smooth zero set in the corresponding torus. Test this also on subfaces. These conditions pass to the coordinate restrictions. A unit case will be included separately.

Use the lower Newton polyhedron of \(f_S\), the convex hull of its exponent set plus the nonnegative orthant. Each compact facet \(F\) has a primitive positive **inward** normal \(a\), with coordinate \(a_0\) on \(T\), and support minimum \(d_F\). Write \(V_F\) for the normalized \(s\)-volume of its projection **forgetting the radial exponent**. For \(i\in S\) let \(C_i\) be the sum of the corresponding projected volumes for the facets after setting \(A_i=0\), in dimension one less. A point has normalized volume one.

Then the local horizontal contribution from this piece over the indicated point in the Newton model is
\[
 \boxed{\displaystyle
 (-1)^s\left(
     \sum_{i\in S} b_i C_i+
     \sum_{F:\, H a_0\le d_F+\sum_i b_i a_i} V_F\right).}             \tag{1}
\]
For \(s=0\) this is the radial order test, with the single point facet at the first nonzero power. For a **unit**, take just \(-b_i\) if \(S=\{i\}\) and zero otherwise. These are contributions in specified compactifications. No general localization principle permitting arbitrary unrelated changes over intersecting strata is asserted.

## Proof

Take a smooth subdivision of the Newton fan in the positive orthant, retaining its rays. One can keep the original proper coordinate cones. Indeed if just some weights are zero the minimum is zero by convenience and the minimizing face is exactly the intersection with that coordinate subspace. Thus there is no subdivision on a proper coordinate cone. In a regular toric chart, remove the monomial of least orders from the residual. On each orbit over the origin its remaining equation restricts, up to a unit, to the corresponding face polynomial. Smoothness on zeros gives transversality with every such orbit. This proves the needed normal crossings assertion near the fiber, including on the residual zero piece by restriction. The construction works in étale parameters and is unchanged away from their common zero. This is the usual Newton construction, compare [Khovanskii, *Newton polyhedra and toroidal varieties*](https://www.math.utoronto.ca/askold/1977-Faa-4-english.pdf). Further compactification away from these good charts is as in the fixed resolution proof.

Write \(v_i\) for the order of \(T\), \(W_i\) for the scalar order, and \(P_i=1\) if \(W_i<0\), zero otherwise. In the following computation subscripts on order data index **boundary divisors**, including the transverse residual divisor \(R\) on the complement piece. In particular for \(R\) we have \((v_R,W_R)=(0,1)\) on each component meeting the relevant fiber. The total pair contribution is the sum over unordered open pairs above the origin of
\[
       (P_i-P_j)(W_i v_j-W_j v_i)\,
                            \chi_c((E_i\cap E_j)^\circ).             \tag{2}
\]
This is the polarized form of the mixed term, including zero scalar order on the nonpolar side.

For any exceptional component \(E_i\) **over the origin**, one may change its bit \(P_i\) in (2) without affecting the sum. Indeed \(E_i\) is proper and all its incident pairs are being included. The divisor with coefficients \(W_i v_j-v_i W_j\) is locally rationally principal near the whole fiber, up to clearing the denominators, with zero coefficient on \(E_i\) itself. Use the powers of \(T\) and the displayed scalar order function, omitting units. Restrict to \(E_i\) and intersect with the dimension-one part of its log tangent Chern class. Log adjunction gives exactly the open Euler numbers of the pairs, so the resulting sum is zero. This also proves independence from any subdivision used in the following computation. The change is made **only in (2)**. The open-divisor contribution still uses the actual sign including equality.

Set every exceptional bit in (2) to one. The radial coordinate divisor is polar, and the angular ones are nonpolar, of orders \(b_i\). Each mixed pair with \(R\) now cancels the corresponding open-divisor term of the zero-scalar **residual zero piece**. In fact the latter is the same open intersection, weighted by \(v_i\), while (2) gives \(-v_i\). This cancellation would be missed if residual zeros were simply discarded. We are left with open exceptional divisors for the true test \(W\ge0\) and mixed pairs against angular coordinate axes. For the latter use the weight \(-v b_i\), where \(v\) is the radial order at the other divisor.

On an orbit of dimension \(j\) with exposed face \(F'\) the Euler characteristic after removing its residual equation is
\[
                       (-1)^j \operatorname{Vol}_j(F')
\]
in the orbit lattice, zero for a lower-dimensional face. To recall the hypersurface proof, a lower-dimensional polynomial after monomial removal factors through a smaller torus, so the Euler number is zero by the free torus factor. Otherwise refine the normal fan to compactify the orbit smoothly. The face equation on its torus closes to a smooth transverse hypersurface by the same face check. The ambient toric log tangent bundle is trivial. Adding the hypersurface to the boundary divides its total log Chern class by one plus the divisor class, by the residue sequence. The Euler number is the signed top self-intersection of the Newton divisor, which is its simplex-normalized volume by the toric degree formula. The zero-dimensional convention gives one on the nonzero monomial.

Consequently only compact facets matter for open exceptional divisors. Multiplication of intrinsic facet volume by the radial order \(a_0\) gives exactly \(V_F\). Indeed projection from the lattice perpendicular to the primitive normal onto the angular lattice has index \(a_0\), by solving its one integral equation. This proves the threshold sum in (1).

For pairs with angular coordinate divisor \(i\), restrict the fan to its star modulo the coordinate ray. The resulting fan on the remaining orthant refines the Newton fan of \(f_S|_{A_i=0}\). This follows also by giving that one variable arbitrarily large weight. The open pairs over the origin with nonzero Euler weight correspond to its compact facets, now on the coordinate divisor. The projected other generator of a smooth two-cone is primitive in this quotient and retains its radial coordinate. The identical index calculation gives \(C_i\) after summing. The minus sign with the pair term and the orbit dimension \(s-1\) give exactly the first term of (1). This proves the formula. For a unit take the unmodified coordinate chart. There is no residual divisor. For \(s=1\) just the radial and one angular axis meet, giving \(-b_i\). For \(s=0\) there is a pole, and in larger dimension the origin is deeper than an open pair.

## Independent check of the odd E6 jump

The [one-orbit theorem](STRETCH_UNIFORM_CONGRUENCE.md) and reduction to the rank-four fixed torus show why it suffices to compare the two residuals over one point. In the notation there the three bit choices have exponents \((3e,j,k)\) and multiplicity \((-1)^{e+j+k}\) modulo three. For each \(S\) it suffices to set bits outside \(S\) to zero because the other lift pieces agree. For \(|S|>1\) the signed sum of the linear terms in (1) vanishes by the unused bits. For a singleton the coefficient is universal because \(C_i=1\). Hence in comparing two such residuals only finite differences of the **threshold sums** remain. A unit has no threshold sum. Finally insert the original outer sign, minus in rank four.

For the spin example \(f\) has first weighted form
\(c_0 T^q+c_1 A^3+c_2 B^2+c_3 C^2\),
with all four coefficients nonzero. Every compact face including those of all coordinate restrictions qualifies, because differentiating a monomial in its own variable suffices. There is just one facet in each restriction. Write \(p_i=3,2,2\) for the angular powers. Then \(V_F=\prod_{i\in S}p_i\) and the test is
\[
                         H\le q(1+\sum b_i/p_i).
\]
Every term containing the cubic axis disappears modulo three. The empty set contributes nothing since \(H>q\). Each singleton quadratic contributes \(2\,\mathbf1_{H\le3q/2}\) before the outer sign. The two together give \(4\,\mathbf1_{H\le2q}-8\,\mathbf1_{H\le3q/2}\). This confirms the nonzero interval, the sign and the endpoints of the [odd-stretch result](E6_ODD_STRETCH.md). This check works on the primitive downstairs lattice. It shares the earlier global comparison and root reduction with the original proof. The [numerical identities](tools/check_newton_pin.py) include a genuine several-facet control, using regular cones directly.

The formula needs convenience and nondegeneracy as stated. A singular compact face requires additional resolution. Vanishing of its determinant at a pin by itself does not imply a nonzero total.

