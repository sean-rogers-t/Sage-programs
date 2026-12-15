# How often do all E6 triple rotations occur?

The [27-height test](E6_HEIGHT_RULE.md) permits an exact asymptotic answer on its sublattice. The sampling convention is part of the statement. Use all strictly dominant E6 Dynkin labels \(l\) with
\[
                   l_i+1\equiv0\bmod3,\qquad \sum_i l_i\le B
\]
and give each such representation equal weight. Work with the original map on actual inverse points.

**Result.** As \(B\to\infty\), the fraction with the full central wreath product tends to
\[
                       0.10549327673113432\ldots
\]
with error \(O(B^{-1})\). The complementary fraction has the zero-total subgroup. The limit is rational. The exact integer calculation is given below. Both answers therefore occur in sets of positive density, far beyond individual rays. Relative to **all** root-lattice weights with the same cutoff, this shifted sublattice itself has density \(1/243\), since its index in the weight lattice is \(3^6\) and the root lattice has index three. The displayed percentage is conditional on the sublattice. It would be unjustified to use it as the overall percentage or as a statement about a distribution weighted by dimension or generic degree.

## Proof and exact computation

Put \(\eta=(\lambda+\rho)/3\). Its six labels are arbitrary positive integers with sum at most \(M=\lfloor(B+6)/3\rfloor\). The 64 classes modulo two have equal limiting weight. On each class the two signed tests have fixed types. The top signed height \(a\) and the comparison maximum entering \(d\) when required are fixed linear forms in the six labels throughout the positive cone. Indeed the relevant orbits in the [parity proof](E6_PARITY_CHAMBERS.md) have unique maximizing weights at every regular direction. They cannot change on the connected chamber. Equivalently, in the computation one finds a maximizer at a single interior tuple, then checks its coefficient vector dominates all competing vectors coordinate by coordinate. Thus each bit comparison \(a-8\le t d\) can use the half-space \(td-a\ge0\) for density. For a nonzero linear form the fixed-width discrepancy slab has \(O(M^5)\) lattice points. If the form vanishes identically both inequalities are always true. Equality endpoints of the original rule still matter on finite inputs.

For any intersection of these half-spaces, take its relative volume in the positive simplex. This yields the limiting probability within one parity class, with \(O(1/M)\) error. Tile by translates of the scaled parity lattice cell. Only cells meeting the finitely many faces can change the count, giving the same bound. Since the half-space tests are homogeneous, one may compute the relative volume either in the six-dimensional unit simplex with coordinate sum at most one or in its face with coordinate sum exactly one, by coning.

Here is an exact expression for the answer, also specifying a short rational algorithm independent of decimal precision. For each of the 64 classes use the three possible return values of each pass of the height test. Expand each indicator \(I_{\pm,j}\) for returning \(j\) as a sum of a constant and signed indicators of \(td-a\ge0\), using upper minus lower at each interval. For the no-comparison cases use their constant answers. Let \(V\) extend linearly the operation of taking the relative simplex volume of an intersection. Then the required rational number is
\[
           1-\frac1{64}\sum_{\rm classes}\sum_{j=0}^2
                          V(I_{+,j}I_{-,j}).
\]
Every intersection uses at most two cuts. At a cut with positive and negative vertex values \(a_i,a_k\), split the simplex along the zero of that form on their connecting edge. The two relative volumes are \(t=a_i/(a_i-a_k)\) on the side containing \(i\) and \(1-t\) on the other side. Replace the opposite vertex by that zero point in each child. Interpolate **all** cut evaluations there linearly. Repeat until every remaining cut accepts the simplex or one excludes it up to measure zero. This terminates since each split decreases the number of vertices with nonzero value for the present cut. The all-zero case accepts.

The [exact checker](tools/check_e6_rotation_density.py) implements this recursion using rational arithmetic and prints the reduced fraction. The option below repeats the volume computation separately on the six-dimensional coned regions with Sage rational polyhedra. All 166 distinct cut requests agreed. For a convenient independent target, the limiting probabilities of the ordered pairs \((J_+,J_-)\), in percent, rounded, are

| First pass | Second 0 | Second 1 | Second 2 |
|---|---:|---:|---:|
| 0 | 55.718319 | 0.928731 | 0 |
| 1 | 0.928731 | 33.676324 | 4.345933 |
| 2 | 0 | 4.345933 | 0.056029 |

Duality interchanges the two axes. The off-diagonal entries give full rotations. This deduction uses the project height theorem and elementary geometry of numbers. The two volume calculations share that theorem.

~~~sh
sage -python tools/check_e6_rotation_density.py --polyhedra
~~~

