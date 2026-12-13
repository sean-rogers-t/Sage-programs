# Returning to the adjoint representation in every exceptional type

The strictly dominant theorem and the following consequence apply to different weights. The adjoint highest weight is on a chamber wall here. Take the split simply connected group over a number field, one **adjoint** Springer–Cayley map and a general line \(a+sb\) in the ordered Cartan. Let \(p\) be the effective degree, \(D\) the degree of its affine branch, and \(r_s\) the degree of an algebraic parameter over the number field. Work with actual inverse points.

**Conclusion.** For all but finitely many parameters through the indicated \(r_s\), the Galois group over the parameter field is the entire geometric group in the [adjoint theorem](EXCEPTIONAL_ADJOINT_MONODROMY.md), augmented by a simultaneous reversal in E6 if the parameter field lacks the third roots of unity.

| Type | \(p\) | \(D\) | Allowed \(r_s\) |
|---|---:|---:|---:|
| G2 | 18 | 36 | 1 |
| F4 | 384 | 1536 | 2 |
| E6 | 918 | 8748 | 4 |
| E7 | 16832 | 140224 | 4 |
| E8 | 328320 | 2626560 | 4 |

This uses the earlier project proofs of the degrees, the single affine transposition branch and the lifted group. In particular it is **not** inferred by treating a wall weight as a limit of strict ones. The result concerns the individual adjoint map. It makes no claim about joint independence of this entry and the strictly dominant entries.

## The minimizing intermediate field

Write \(C\) for the geometric center, trivial or cyclic of prime order here. The geometric group is
\[
                G_*=\ker(C^p\xrightarrow{\sum}C)\rtimes S_p.
\]
Consider the smooth complete coset curve of any proper subgroup \(H<G_*\) on the general ordered line. Write \(n=[G_*:H]\). Connectedness for all subgroups follows by taking general hyperplane sections on the finite projective normalization. Let \(R_f,R\) be its finite and total ramification degrees. For **each** of
\[
                               R_f/n,\qquad R/n
\]
a minimum is attained by the ordinary field of one effective inverse. In particular the exact first minimum is \(D/p\). This assertion is about the normalized ramification bound and gives sufficient arithmetic ranges. It does not assert the ranges are optimal.

Here are details. For the effective field the only finite contribution comes from \(D\) separate transpositions, with index one each. Its normalized total is less than \(D/p+1\) since infinity is a single base place. If the packet projection \(U\) of \(H\) fixes a letter, its curve maps to that effective curve. For each meridian power the fixed fraction can only decrease under passage to the larger coset action, by the equivariant surjection with equal fibers. Averaging powers proves the desired index comparison.

Otherwise suppose \(U<S_p\) is proper. Draw edges for transpositions in \(U\). On each connected component they generate its full symmetric group. The largest size is at most \(p-2\), for a component of size \(p-1\) would leave a fixed letter by uniqueness. Thus at most \(\binom{p-2}2+1\) transpositions lie in \(U\). The fixed fraction of any lifted branch transposition on \(G_*/H\) is at most this count divided by \(\binom p2\), by conjugating uniformly. At least half the moved fraction contributes to normalized index. Hence
\[
                        R_f/n\ \ge\ D\,\frac{2(p-2)}{p(p-1)}
                                 \ >\ D/p+1 ,
\]
using \(p\ge18,\ D/p\ge2\).

Finally take \(U=S_p\) and \(H\) proper. Here \(C\ne1\). The intersection with the shift kernel consists only of constants. Indeed otherwise permutation differences and conjugation would give all independent zero-sum shifts. This applies to every conjugate. Let \(\tau\) be a lifted branch transposition. Commuting with a shift difference \(u\) between a moved and a stationary letter gives a nonconstant vector. Thus \(\tau\) and \(u\tau u^{-1}\) have disjoint fixed sets on cosets, and at most half the cosets are fixed by either one. Now \(R_f/n\ge D/4>D/p+1\). This completes the minimum proof.

## Arithmetic details

In G2, F4 and E8 some ramification at infinity must be counted to obtain the displayed inclusive endpoints. Take a facet with primitive normal on the root character lattice. Its height \(a\) is at least two, since each coefficient of the highest root is at least two in these types. In the chamber of the normal, a primitive integral dominant cocharacter pairs with at least one simple root positively. As in the [facet proof](ORDERED_LOG_RAMIFICATION.md), the leading root-face gradient has invertible logarithmic derivative at the positive identity by spanning. At a general direction of a target pole there is therefore a simple leading solution. Extracting the \(a\)-th root of a local parameter and lifting gives a cycle of length \(a\), since the normal is primitive. Thus the minimum total ramification ratio is strictly larger than \(D/p\) in those three cases.

Over the forced constants the arithmetic group on the ordered base is the geometric one. Only E6 and E7 need a lift check. The product of all effective inverses is identically one, by the [adjoint product theorem](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md), so the product of chosen lifts is central. Adjust one origin so that the product of the chosen lifts is one. In these coordinates every Galois element has zero total displacement, also in the reversing coset. The upper bound is attained geometrically, also on the general line. When needed, the action on the center forces one common reversal by the [arithmetic argument](STRICT_ARITHMETIC_MONODROMY.md), which here only uses the product and zero-total group.

Over a number field containing the forced constants, [Song–Tucker, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf) applies to every proper coset curve since \(R/n>2r_s\) by the table and the minimum just proved. There are only finitely many algebraic parameters in the range having a point of the same residue field on one of those curves. As in the [specialization proof](GENERAL_LIE_LINE_SPECIALIZATION.md), this is enough after any fixed enlargement of constants. Restore the orientation action for the actual parameter field. No effective exception bound is asserted.

In particular the [point-count law](INVERSE_POINT_STATISTICS.md) applies to each adjoint entry separately with the packet counts in the table, using singletons in G2, F4, E8, pairs with zero total in E7 and triples with zero total in E6. For instance for the adjoint map on simply connected E6 the ordered effective degree is 918. With orientation preserved no one-cycle Frobenius on all 2754 inverse points is possible. Under reversal the probability in the group law is \(2/(3\cdot918)=1/1377\).


## Exact minimum genus and changes of parameter

In this case one can compute the contribution at infinity exactly. Write \(a^b\) for \(b\) cycles of length \(a\), and \(J\) for the permutation index there. The genus column is \(g_0=1+(D+J)/2-p\).

| Type | Effective cycles at infinity | \(J\) | \(g_0\) |
|---|---|---:|---:|
| G2 | \(3^6\) | 12 | 7 |
| F4 | \(2^{192}\) | 192 | 481 |
| E6 | \(1^{918}\) | 0 | 3457 |
| E7 | \(1^{15680}2^{576}\) | 576 | 53569 |
| E8 | \(2^{138240}3^{17280}\) | 172800 | 1071361 |

For each generic angular solution on a facet of primitive height \(a\), simple lifting gives a full \(a\)-cycle. A circuit of the pole parameter multiplies the radial leading coordinate by a primitive \(a\)-th root. Adding a constant term to the target line does not change the leading problem or these simple lifts.

* In E6 and E7 use the [large-target exhaustion](EXCEPTIONAL_LARGE_TARGET_AUDIT.md). The E6 contributions all have height one. In E7 the 576 simplex facets have height two with one angular solution each. The remaining \(56\cdot280\) choices have height one. These counts require the actual angular calculation with base points.
* For F4 and E8 use the [finite facet models](EXCEPTIONAL_GAUSS_WORK.md). On each facet the angular degree equals its normalized volume in the facet lattice, since the linear system has no base point. The 24 and 2160 crosspolytope facets have height two and angular degrees eight and 64, respectively (the latter uses the even-sum lattice of index two). In E8 the other 17280 simplex facets have height three and angular degree one. In G2 the long-root hexagon has six edges of height three and lattice length one. Its endpoint gradients are independent. In all these counts the lifted cycles exhaust \(p\).

**The smallest genus of any nonbase intermediate field is \(g_0\), and the minimizers are precisely the conjugates of the one-effective-inverse field.** Indeed for \(n\ge p\) this follows from the normalized minimum and Riemann–Hurwitz since \(g_0>1\), with strict inequality if \(n>p\) or the projection fixes no letter. At \(n=p\) fixing a letter identifies its stabilizer. For \(n<p\), simplicity and order kill the pure alternating group in the coset action. Its commutators with sum-zero shifts kill those shifts too, leaving only the sign quadratic field. This has genus \(D/2-1\), strictly larger in every row. Indeed exactly the \(D\) transpositions ramify at finite values, and infinity is unramified on sign by parity.

It follows that **every** nonconstant geometric substitution from a curve of genus less than \(g_0\) preserves the whole ordered group. At genus \(g_0\) the only possible losses are obtained by using one effective inverse field itself as the new base. This is immediate by intersecting function fields and applying Riemann–Hurwitz. It makes no assumption on the degree of substitution.

For a general rational vector path with prescribed poles of orders \(e_j\) and total pole degree \(m\), the exact minimum total ratio becomes
\[
           \frac{mD+\sum_j\sum_{a^b} b\big(a-\gcd(a,e_j)\big)}p .
\]
Indeed the finite intersections repeat \(m\) times, and a pole meeting a general point at infinity with contact \(e_j\) takes the corresponding inertia to its \(e_j\)-th power. General paths have the full group by the graph argument in the [Lie path audit](GENERAL_LIE_LINE_AUDIT.md). The same minimum proof works, replacing the upper estimate \(D/p+1\) by \(m(D/p+1)\). Any parameter degree strictly below half this ratio is therefore sufficient in the finite-exception statement. This describes the range given by that inequality alone.

The [root and cycle checker](tools/check_adjoint_specialization.py) independently computes heights, orbit sizes, crosspolytope triangulation degrees and genera. It takes the earlier affine degree, single-branch and exceptional angular proofs as inputs. The subgroup and arithmetic arguments are separate from this calculation.


For a separate geometric comparison see [mixing the adjoint and strict problems](ADJOINT_STRICT_COMPARISON.md). It proves independence in E8 and for non-self-dual lists in E6.

