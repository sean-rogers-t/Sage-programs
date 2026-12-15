# A uniform congruence for the original central rotations

This is a consequence of the [fixed resolution formula](STRETCH_QUASIPOLYNOMIAL.md) with its [horizontal equality rule](STRETCH_ALL_LEVELS.md). It compares entire families by the angular **root lattice**. It does not require a nonsingular residual character, coprime residual labels, or a large power.

## Theorem

Use a fixed irreducible root system of rank \(n\), weight lattice \(P\), root lattice \(Q\), and a torus with character lattice \(Q\subseteq M\subseteq P\) and cocharacter lattice \(N\). For each proper standard parabolic root system \(R_I\), take every subset \(J\) of roots spanning its real span. Let \(b\) be the lcm of the exponents of the finite groups
\[
                             Q_I/\mathbb ZJ ,
\]
where \(Q_I\) is the root lattice of that subsystem. The empty subsystem contributes one. This finite root-system constant involves no representation.

Fix \(m\) divisible by \(b\). Allow **every** dominant integral \(\nu\) such that
\[
                   \lambda=m(\nu+\rho)-\rho\in M,\qquad
                   \lambda\ne0 .
\]
For each oriented primitive ray \(v\in N\), take the integer \(E_\lambda(v)\) for the original torus derivative of the character. It counts positive escaping orders above a general finite point of \(v^\perp\), with their whole magnitudes and residue degrees. Equivalently \(E_\lambda(v)v\) is the horizontal tropical vector in the [pencil construction](ADDITIVE_TROPICAL_PENCIL.md). Give an absent ray weight zero.

**The entire function \(v\mapsto E_\lambda(v)\bmod m\) is independent of \(\nu\).** In particular
\[
                E_\lambda(v)-E_\lambda(-v)=0\bmod m .
\]
Indeed the dual weight is allowed on the same torus, and inversion of that torus negates the gradient target and reverses the source orders. This leaves the general-point counting convention unchanged.

On the effective torus, take \(M=Q+\mathbb Z\lambda\). Put \(K=N/\operatorname{Hom}(P,\mathbb Z)\), the central translation group upstairs on the simply connected torus. Every ordered total rotation in \(K\), summed over **effective points**, belongs to \(mK\), by the [meridian formula](GENERAL_ROTATION_FORMULA.md). This applies to the original additive map. The extra affine walls for division by a shifted character involve poles, outside this congruence. Additional pairing conventions can also require separate information.

In particular this gives an infinite open-chamber class of exactly determined actual groups in **E6**. If
\[
                 6\mid\gcd_i(\lambda_i+1)
\]
then **all triple rotations have total zero**, in every list and on every base. Here \(\lambda_i\) are Dynkin labels. There is no restriction on their ratios. The result on the whole group now follows from the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md). Indeed \(b=2\) by the root calculation below, \(\rho\in Q\), and the central group has order three. The Weyl group adds no total. For type A the same congruence on oriented sums works for **every** \(m\) since \(b=1\).

These are project deductions. The proof uses the Weyl character formula, resolution preserving an already smooth normal crossings locus, elementary toric geometry and the results just linked. We make no claim to priority.

## 1. Why only the maximal root ranks matter modulo the stretch

Compare two allowed inputs, using the same power \(X=x^m\). Work on the powered \(M\)-torus. Stratify simultaneously by the exact sets of root equalities \(X^\alpha=1\) and by vanishing of the two normalized residuals \(f=X^{-\nu}\chi_\nu(X)\), with smooth subpieces as needed. Use the same compactification of each piece for both tests. The fixed resolution formula permits this refinement by additivity of the dimension-one Chern class on the ambient torus compactification. We will specify convenient models in Section 2.

On an open boundary stratum \(S\) of depth \(s=1,2\), let \(u_i\in N\) be the orders of \(X\) on the incident axes, \(l\) their span dimension, and \(R_S\) the positive roots taking value one on \(S\). We need \(l>0\). The orders lie in a common closed Weyl chamber. Thus the roots perpendicular to all of them form a proper parabolic system \(R_I\) up to Weyl action, of rank at most \(n-l\). It contains \(R_S\). For a fixed label of which lifted roots take value one, the local choice count \(C\) in the formula is a signed sum of integers
\[
                    m^{n-\operatorname{rank}J}\kappa_J
                      \qquad (J\subset R_S).
\]
Each counts choices requiring equality on \(J\), with \(\kappa_J\) a nonnegative integer. Nonzero count means the limiting unit parts \(\xi\) of the powered coordinates admit an \(m\)-th root \(\zeta\) trivial on \(J\).

Suppose no nonzero summand has \(\operatorname{rank}J=n-l\). Then the entire horizontal vector from these data vanishes modulo \(mN\).

* For one axis the vector is an integer multiple of \(C u_1/m\), including the case of identically zero scalar. This suffices since \(l=1\).
* For two independent orders the vector is an integer multiple up to sign of
  \[
                       (C/m^2)(k_2u_1-k_1u_2)
  \]
  or zero, with \(k_1<0\le k_2\). Both \(k_i\) are integers. In (5) of the fixed resolution proof the possibly fractional terms combine into the pairing with \(\lambda\in M\). Here \(l=2\).
* For two dependent orders the vector in parentheses already lies in \(mN\). Indeed (5) can be written in their common chamber as \(k_i=\langle a,u_i\rangle+m d_i\) for **one** linear functional \(a\) and integers \(d_i\) (the residual and root vanishing orders). The linear parts cancel when the orders are proportional, including a zero order. Since \(m^2\mid C\) this suffices.

Working with the entire oriented vector matters here. The primitive direction can have a changing gcd. A vector in \(mN\) on any specified primitive ray has integer magnitude divisible by \(m\).

If a maximal-rank summand survives, then \(J\) spans \(R_I\). Since \(b\mid m\), each \(\alpha\in I\) has \(m\alpha\in\mathbb ZJ\). Therefore
\[
                        X^\alpha|_S=\xi^\alpha
                                  =\zeta^{m\alpha}=1
                                  \qquad(\alpha\in I).
\]
This is the reason for the parabolic exponent, even on a torus larger than the root torus. We are left only with boundary points where **every tied root takes value one**.


## 2. A common model near those points

Start with a smooth projective toric refinement of the Weyl fan for \(N\). In an orbit chart use the opposite chamber if necessary so \(X^{-\alpha}\) for a chosen simple system are regular. The tied roots are the ones of order zero on the whole orbit cone. At a point of this orbit where they all take value one, the residual for each input is, up to a monomial, a **unit**. In fact normalize by the extremal monomial for this chamber. All lower terms are products of the simple inverse letters, with positive coefficients. On the orbit all terms using untied letters disappear and the value is the sum of the remaining coefficients, strictly positive. This also applies to the zero seed.

Here are details ensuring that this local statement can be used with global Euler weights. First take the root-equality strata in the powered torus, before deleting any residual zeros. Their closures in these orbit charts are smooth where nonempty after separating connected components. In the smooth toric chart at an orbit, use the product of the affine coordinate orthant with the remaining angular torus. Every root taking value one at the point belongs to its tied system and is a character of the angular torus alone. The exact equalities define open pieces of cosets there. Roots with nonunit or different limiting values have no equality divisor through the point. The closure of a given piece locally is the full product with its coset, since the other equality exclusions merely removed proper closed sets. Distinct components of any one system of equations are disjoint in the chart. The additional root equations cut an arrangement on that coset, also independent of all radial coordinates. Local logarithms make the arrangement linear.

Resolve this arrangement on each closure by blowing up its intersection components, smallest dimension first, omitting redundant Cartier blowups. This can be done globally by taking closures of the connected intersections. The same product charts show they include every local intersection, commute with restriction to a chart, and are smooth at their successive stages. To recall the linear argument, in an arrangement of linear hyperplanes blow up the common intersection after splitting off its free directions. On an exceptional projective chart the strict transforms through any point are given by the linear arrangement in the direction chart, independent of the exceptional parameter. The remaining intersections through that point are exactly the transforms of the corresponding strictly larger intersections. Induction on the number of essential variables gives normal crossings, including the exceptional divisor. Incomparable centers of the same dimension have separated after blowing up their intersections. Thus the resolution is locally a product in the radial variables. The resulting boundary near the orbit consists of **toric coordinates and angular arrangement divisors only**.

On the common open part of each root stratum where neither residual vanishes, use this compactification followed by resolving the extra deleted loci, preserving the locus already smooth with simple normal crossings. Such relative resolution is standard in characteristic zero, for instance [Bierstone–Milman, functorial resolution](https://arxiv.org/abs/math/0702375) and [Bierstone–Milman, preservation of simple normal crossings](https://arxiv.org/abs/1107.5595). Near the specified points there are no extra deleted loci by the unit observation. All pieces on residual zeros can have arbitrary suitable resolutions dominating their toric closures. They never meet the specified points. One can use pieces of smaller dimension or splits by connected component throughout. On every model the strata retained in Section 1 map to just the orbit points covered by this argument. Indeed the toric cone of the image is the smallest cone containing all the incident \(u_i\), as seen by monomial orders on a general arc with positive transverse orders. Its tied roots are the common annihilators used there.

## 3. Comparing the nonzero terms

On a label where the scalar is identically zero because a root equal to one on the powered stratum lifts away from one, this happens for both inputs. The contribution (4) is identical. Otherwise work near the points of Section 2.

* Along a toric coordinate divisor, the scalar has **strict pole order** for either input. The generic leading coefficient does not vanish. The residual is a unit after its extremal monomial is removed. Each tied root factor at the generic divisor is either nonvanishing there or comes from an identical root equality lifted to one, giving the nonzero constant \(m\). Indeed a root taking value one generically along the toric coordinate divisor would take that value at the specified point too and its equation depends only on the angular variables. If identically one on the divisor, it is identically one on the piece. Thus the scalar pole height is the positive support height of the nonzero highest-weight polytope, adjusted for the power cover.
* Along an angular divisor the torus order is zero. The scalar order is nonnegative and **the same for both inputs**, coming just from the string factors. The chamber monomial has order zero there and both residuals are units after chamber normalization.

Consequently no nonzero horizontal vector comes from (6) here. In (7) two toric axes are both polar. With one toric axis and one angular axis the vector depends only on the order of the angular factor and the torus order of the toric axis. In particular it is independent of the varying toric pole height. The counts \(C\), Euler numbers and orientation convention are common. This proves equality of all surviving contributions. Section 1 proves the theorem.

## Root calculation and controls

For A use the incidence matrix of a graph on the vector letters. A spanning list contains a tree, which generates the entire root lattice. In E6 all proper systems have components A or D of rank at most five. For D use signed edges \(e_i\pm e_j\). A full-rank subset splits by graph components. In each, change signs to make the edges of a spanning tree differences. Full rank requires at least one sum as well. Hence the generated lattice on this component is exactly the vectors of even sum, including all doubled coordinates. Over all components this gives exponent at most two inside the full root lattice. The four orthogonal roots \(e_1\pm e_2,e_3\pm e_4\) in a proper D4 realize exponent two.

The [independent tests](tools/check_stretch_all_levels.py) include the mixed determinant, both signs at exact equality, proper parabolic indices, and oriented orders computed without a resolution for a family with singular leading faces. The [nonzero E6 total](E6_TOTAL_SESSION.md) shows why one must retain hypotheses. The congruence does not decide all weights when the stretch misses a parabolic exponent, and it supplies no converse.


## 4. Only one possible common rotation direction for all E6 multiples of three

Even the condition \(3\mid m\) alone has a strong joint consequence. The only hyperplanes which can supply an additive total belong to the single Weyl orbit of
\[
                    H_1=(\omega_1^\vee)^\perp .
\]
It includes the wall at \(\omega_6^\vee\) by opposition. Hence for **any finite list** of E6 characters with all shifted labels divisible by three, all their possible total vectors are spanned by the **one** vector of meridian totals at \(H_1\). This holds even for unrelated weights or stretches. If nonzero, this quotient of the joint group is cyclic of order three. Every pair with individually nonzero totals in such a list would have correlated totals. The statement allows the possibility they all vanish.

To prove it, compare a representation and its dual as above, modulo three, using the root torus \(M=Q\) and a Weyl-equivariant refinement. Discard all terms divisible by \(m\) as before. At maximal rank every tied-root value has square one, since it comes from the restriction of \(\zeta^m\) and the parabolic exponent divides two. At identity on all tied roots the same comparison of unit contributions applies. For type A components all tied values are necessarily one. The only remaining proper parabolics of rank five or four that can occur are D5 and D4. Indeed the common annihilator must have rank \(6-l\), \(l=1,2\). The E6 diagram has just the stated D5 deletions and the central D4 of these types.

On \(D_j\) the tied point is described by a list of signs on its vector coordinates modulo common sign. This follows from the full-rank signed graph description above. Each connected component forces equal signs internally. Each sign must occur at least twice, since the roots taking value one must span. Thus in D4 the remaining choices are precisely the three unordered pairings into blocks of two. A cyclic permutation of three letters acts freely on these choices. The entire D4 contribution at each oriented ray vanishes modulo three. Indeed the parabolic fixes every \(u_i\) and hence every ray formed from them. A Weyl element transports each stratum and lift label with the same order, count and Euler characteristic. One can use the smooth chamber fan for \(Q\), take all root and residual strata equivariantly and use equivariant resolution in Section 2. Equivalently use functorial resolution, taking the Weyl translates together. Inversion of a chosen positive root in this accounting does not affect the condition of evaluating to one, and \(k_i\) measures the order of the entire invariant scalar. Taking the three terms together gives zero.

For D5 we must have \(l=1\), so both orders, if present, are proportional to one fundamental coweight. This proves the assertion about hyperplanes. Weyl conjugation gives exactly the same vector at every such hyperplane. It preserves a positive meridian and acts trivially on the central group. The quotient by the Weyl marking adds no exponent-three total, as in the strict theorem.

**Practical version.** Compute just the two oriented counts at \(\pm\omega_1^\vee\), modulo three, taking their difference. For this purpose the [fixed Euler restriction](FIXED_EULER_ROTATIONS.md) permits restricting the whole character to a rank-four torus obtained from any adjacent pair inside that D5. Keep the full character on this smaller torus. The recipe does not assert that an angular leading face alone computes the difference.

There is a further sufficient vanishing test. At each D5 deletion evaluate its **residual** Levi character at vector signs \((+,+,+,-,-)\). For spin conventions choose any lift. Vanishing is independent of the lift or ordering. If both values are nonzero, both contributions compare as in Section 2, since the chamber-normalized residual is again a unit near every surviving powered point. Thus all totals vanish. There are ten such sign patterns modulo common sign, so the D4 orbit cancellation alone would fail here.

For clarity there is a simple arithmetic test for the last nonvanishing condition. Write the D5 residual highest weight in the usual orthogonal coordinates, and add \((4,3,2,1,0)\) to obtain \(d_i\). The value is nonzero exactly when all \(d_i\) are integral and their two parity counts are two and three in either order. To see this, use the sum of the two D-type alternants, with columns \(z^{d_i}\pm z^{-d_i}\), divided by the denominator alternant at \(\rho\). Approach the pins with small independent log displacements. The denominator plus determinant has initial degree \(3\cdot2+2\cdot1=8\) in the displacements, nonzero by the integral test below for \(\rho\), and the minus determinant is zero. In the half-integral case the plus columns at negative pins are odd and at positive pins even. The minus columns have opposite parity. The determinant must use different Taylor orders within each pin cluster, giving order at least ten for either determinant. In the integral case the minus determinant also has order greater than eight. For the degree-eight coefficient of the plus determinant remove the two within-cluster Vandermondes in squared displacements. The remaining five columns, up to nonzero constants, are
\[
               1,\ d^2,\ d^4,\ (-1)^d,\ (-1)^d d^2 .
\]
The squares are all distinct. Recombine the first and fourth, and second and fifth, into separate degree-zero and degree-one columns on each parity. This requires at least two rows of each parity. If so the extra quadratic column completes a Vandermonde on the three-row side. This proves the test.

An independent proof review confirmed the comparison through the mixed term, including the case of zero torus order on one of the axes. The D4 reduction uses an additional Weyl orbit count. We have not used an assumption that special singular pin values must contribute.

