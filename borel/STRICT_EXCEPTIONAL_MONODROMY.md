# Inverse Springer–Cayley monodromy in the open exceptional simply laced chambers

**Result.** There is an exact answer for every strictly dominant weight in all three types, including non-self-dual E6, and for all simultaneous finite lists within each type. The table below states the individual answer. The [review guide](STRICT_EXCEPTIONAL_REVIEW.md) separates its proof from the extra work needed for lists. These are internally checked project deductions.

**From the generic theorem to a single equation.** On a general line in the ordered Cartan over a number field, all but finitely many rational targets have exactly the predicted arithmetic Galois group. The same holds on an ordinary general line in the Lie algebra, where the Weyl marking varies independently. On a special Kostant line there can be an infinite family of losses, detected by one explicit determinant in E6. See the [comparison of specializations](INVERSE_SPECIALIZATION_GUIDE.md) for precise hypotheses, including the stronger versions allowing the parameter field to vary.

## What the torus formula lets us ask

Take \(G\) simple, simply connected, complex of type \(E_6,E_7\) or \(E_8\). Fix \(T\subset G\), positive roots, Weyl group \(W\), weight lattice \(P\) and root lattice \(Q\). Use Bourbaki labels. Let \(\pi_\lambda\) be the irreducible representation with highest weight \(\lambda=\sum l_i\omega_i\). Throughout the main theorem **every \(l_i>0\)**. The weight need not be minuscule, self-dual or in a one-parameter family.

For the [Kostant–Michor construction](https://arxiv.org/abs/math/0109066), put
\[
 B_\lambda(X,Y)=\operatorname{tr}(d\pi_\lambda(X)d\pi_\lambda(Y)),
 \qquad
 B_\lambda(\theta_\lambda(g),X)
       =\operatorname{tr}(\pi_\lambda(g)d\pi_\lambda(X)).
\]
This normalization gives \(d\theta_\lambda(1)=1\). The torus calculation of [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) gives, in covector form,
\[
       B_\lambda(\theta_\lambda(t),-)=D\chi_\lambda(t)
            =\sum_\mu m_\mu t^\mu\mu,\qquad
       \chi_\lambda(t)=\sum_\mu m_\mu t^\mu .
\]
Here \(D\) differentiates in logarithmic torus coordinates. This formula evaluates the map and is the starting point for pulling functions back along it, including in the Springer–Borel program. We now use the same formula **in the inverse direction**. For a general \(h\), solve \(\theta_\lambda(t)=h\). Continue every solution around a loop of allowed target values that ends at \(h\). Which reorderings of the solutions occur?

The group of all such reorderings is geometric monodromy, equivalently the Galois group of the normal closure acting on the generic embeddings over complex constants. One works over a dense open where all relevant covers are finite étale. Global finiteness is unnecessary. We allow **one common loop for a finite list of different weights of the same group**, always identifying targets by the trace normalization above.

## Theorem on actual inverse points

Write \(N_\lambda\) for the generic degree on the simply connected group. Use the same \(N_\lambda\) on \(T\). The following is the full permutation group for a single weight.

| Type and condition | Packets of solutions | Every allowed permutation |
|---|---|---|
| \(E_8\) | Singletons | \(S_{N_\lambda}\) |
| \(E_7,\ \lambda\in Q\) | \(p=N_\lambda/2\) central pairs | Every permutation of pairs and every even total number of reversals |
| \(E_7,\ \lambda\notin Q\) | \(p=N_\lambda/2\) pairs under \(t\mapsto z/t\), \(z\ne1\) central | Same group \((\mathbb Z/2)^{p-1}\rtimes S_p\) |
| \(E_6,\ \lambda\notin Q\) | Singletons | \(S_{N_\lambda}\) |
| \(E_6,\ \lambda\in Q\) | \(p=N_\lambda/3\) central triples | Every permutation of triples and precisely the rotations whose sum belongs to \(B_\lambda^{\rm rot}\subseteq\mathbb Z/3\) below |

Pairing in faithful \(E_7\) follows because inversion negates the gradient of the self-dual character and central multiplication negates it again. On actual group inverses replace \(z/t\) by \(zg^{-1}\). Quotienting by the representation kernel removes central packets but leaves this faithful pairing. A triple carries its cyclic action, so an individual reversal is forbidden. Choose one origin per packet. The sum of displacements is independent of these choices. In the even-flip formula the symmetric group acts on the sum-zero subgroup of the \(p\) coordinates.

**Reading the table.** The integer \(N_\lambda\) counts generic solutions. The group measures how those solutions can move. For example, if a loop exchanges two E7 pairs, it may reverse the chosen labeling inside just those two pairs, or neither. It may also reverse one of them if it compensates elsewhere. Reversing exactly one pair in the entire fiber is impossible. The group has order \(2^{p-1}p!\). In the E6 triple case the group order is either \(3^{p-1}p!\) or \(3^p p!\). The distinction is whether one can rotate exactly one triple by one step and leave everything else fixed. Both answers occur even among non-self-dual weights.

**All three bases give these groups.** This includes the ordered map \(T\to\mathfrak t\), the simultaneous quotient \(T/W\to\mathfrak t/W\), and \(G\to\mathfrak g\). In particular none of the permutations lost to the total constraint comes back when one forgets the torus marking.

**Several weights.** In \(E_7\) and \(E_8\) take the direct product for any finite list of distinct weights. In \(E_6\) every combination of permutations of the packets occurs, and the rotations are free subject only to their vector of sums belonging to a single explicit space \(B^{\rm rot}\). The next rule computes this space for lists of any length, including one. It accounts for dependencies between different triple covers. Repeated copies of an identical map are identified.

These are project theorems with internal proofs and checks. The proofs combine earlier project results with the strict chamber arguments linked below. The cited forward formula and other published tools are inputs. We have no external verification or publication priority claim. See the [internal review guide](STRICT_EXCEPTIONAL_REVIEW.md) for the dependency order, independent checks and limits.

**What closed the gap.** Previously the alternating-group result allowed all even packet permutations in the missing E6 family. It was enough to find one odd permutation. A real fold of a two-variable restriction suggests a swap, but other complex folds over the same value could cancel its sign. The proof works with the full ambient critical locus. It keeps multiplicities, pairs contributions by involutions and excludes the other fixed contributions using the actual D5 edge coefficients. This proves oddness even for non-self-dual weights. Lifting the permutations to actual inverse points and comparing several different weights then require separate arguments below.

## How to get the degree and decide the E6 total

Let \(M=Q+\mathbb Z\lambda\) and let \(T_{\rm eff}\) have character lattice \(M\). It is the quotient of \(T\) by \(\ker\pi_\lambda\). Indeed roots occur as weight differences by faithfulness on the Lie algebra, and all weights are congruent to \(\lambda\) modulo \(Q\). To test membership in \(Q\), apply the inverse Cartan matrix to the labels and test integrality.

For a completely algebraic recipe put \(y\) equal to a tuple of independent target variables. Form
\[
 A_\lambda=\mathbb C(y)[M]/(D\chi_\lambda-B_\lambda(y,-)).
\]
This is the finite generic inverse algebra on effective points. Use the actual trace form in common coordinates. Its dimension times \([P:M]\) gives \(N_\lambda\). Equivalently
\[
       N_\lambda=[P:M]\,(-1)^{\operatorname{rank}G}
          \chi_c\{t\in T_{\rm eff}:\chi_\lambda(t)\ne c\}
\]
for a general constant \(c\), with compactly supported Euler characteristic. See the [projection argument](SCALAR_PROJECTION_THEOREM.md). Straight weight-polytope volume always overcounts here, since two nonadjacent positive labels give a singular face. The [E6](E6_FULL_VOLUME.md) and [E7/E8](E78_FULL_VOLUME.md) full-volume results address all dominant inputs.

For the triple entries in \(E_6\), \(M=Q\). For each basis monomial take the determinant of multiplication in \(A_\lambda\), a nonzero rational function of \(y\). For each irreducible affine divisor \(H\) take orders of these functions. They define a cocharacter \(n_{\lambda,H}\in P^\vee=\operatorname{Hom}(Q,\mathbb Z)\). Almost all are zero. Under positive winding, reduction modulo the simply connected \(Q^\vee\) identifies their classes with central rotations. Using one fixed identification with \(\mathbb F_3\), set
\[
 \boxed{\displaystyle B^{\rm rot}
    =\operatorname{span}_{\mathbb F_3}
       \left\{([n_{\lambda,H}])_{\lambda\ {\rm with\ triples}}
                    : H\text{ common target divisor index}\right\}.}
\]
Use a zero entry for a weight whenever its order vanishes. Only linear hyperplanes through zero can contribute. For a single input any nonzero column gives the full wreath product. Otherwise the group is \(\ker((\mathbb Z/3)^p\xrightarrow{\sum}\mathbb Z/3)\rtimes S_p\).

This is an exact highest-weight decision. An [alternative integer formula](WEIGHT_MOMENT_ROTATIONS.md) gives \(N_\lambda\) and every joint constraint from the weight multiset by Gram matrices and univariate gcds. It needs no generic target or solution of inverse equations. Both versions can be expensive. The [degree deficit theorem](DEGREE_DEFICIT.md) bounds the wall orders in terms of missing Newton volume. There are also tests that use just the boundary of the character.

* For a primitive cocharacter \(v\), let \(E_\lambda(v)\) count the positive multiples of \(v\) among the order vectors of places over \(H=v^\perp\), summing their integer magnitudes with residue degrees. Then
  \[
            n_{\lambda,H}=(E_\lambda(v)-E_\lambda(-v))\,v .
  \]
  An extra ramification multiplier would give an incorrect formula.
* The [boundary theorem](BOUNDARY_EULER_ROTATIONS.md) computes both integers from signed Euler numbers on any suitable resolution of the **scalar** character. Alternatively take the length of a slice of the initial **whole gradient graph ideal** over the generic tangential target. Keep its nilpotents. A finite Gröbner fan gives candidate rays. The [pencil theorem](ADDITIVE_TROPICAL_PENCIL.md) reads the same integers as oriented tropical weights.
* The [fixed-point congruence](FIXED_EULER_ROTATIONS.md) reduces every total-relevant ray with an adjacent pair of zero simple-root pairings to dimension four modulo three. Conjugate to the closed dominant chamber first. A face with at most one tied node contributes nothing.

## Why a test is needed, even in the strict chamber

Self-duality gives zero total by inversion. There are also infinite non-self-dual families with zero total. For example \((m-1)\rho+3m\omega_1\), \(m\ge2\), works by [smooth-face stretching](E6_STRETCH_TOTALS.md). Here \(\rho\) is the Weyl vector.

In the other direction take
\[
                  \lambda=(m-1)\rho+m(4\omega_1+\omega_3).
\]
This has triples for every \(m\ge2\). On the wall normal to \(\omega_3^\vee\), the orientation difference is congruent to \(m(m-1)\bmod 3\), and the normal is nonzero modulo \(Q^\vee\). Thus **all rotations** occur for \(m\equiv2\bmod3\). At labels \((9,1,3,1,1,1)\) the two integer counts are 78206 and 3960. The [angular calculation](E6_TOTAL_SESSION.md) and [independent audit](E6_TOTAL_AUDIT.md) count them in different ways. Vanishing at this one wall would not suffice to conclude zero total.

There is even a necessary **joint** qualification. Pair a non-self-dual triple weight with its dual. Since \(\theta_{\lambda^*}(t)=-\theta_\lambda(t^{-1})\), the product of the effective inverse points for the dual at \(y\) equals the inverse of that for \(\lambda\) at \(-y\). The trace forms are identical. Negation preserves every contributing hyperplane and its divisor order. The two column entries are therefore opposite, using the same central generator. For the example just given the exact joint constraint is that the two rotation sums add to zero. Each representation separately allows every rotation. Their triple permutations are still completely independent.


### A much shorter E6 test on a sublattice

For a reproducible comparison, run the following from this directory with ordinary Python. The six arguments are ordinary Dynkin labels in Bourbaki order.

```sh
python tools/check_e6_height_rule.py 50 2 5 2 2 2
python tools/check_e6_height_rule.py 101 5 11 5 5 5
```

Both are non-self-dual and both have triples. The first allows every rotation. The second requires sum zero. Its shifted weight is precisely twice the first shifted weight. Thus even along one shifted ray the answer changes. This small calculator handles the sublattice specified below. For other labels use the general rule above.

Suppose \(3\mid(l_i+1)\) at all six nodes. There are triples. Compute the 27 integers
\[
                      (\lambda+\rho,\mu),\qquad \mu\in W\omega_1,
\]
with roots of squared length two. The [height rule](E6_HEIGHT_RULE.md) uses only parity, extrema and rational comparisons on these integers. It returns \(j_\lambda\in\mathbb F_3\). For any list in this sublattice
\[
                       B^{\rm rot}=\mathbb F_3(j_\lambda)_\lambda .
\]
Thus even unrelated entries with full individual rotation can have just **one common total**. For instance \((50,2,5,2,2,2)\) has \(j=1\). When six divides all shifted labels the answer is always zero. Under a cutoff on the sum of labels, the [exact limiting proportion](E6_ROTATION_DENSITY.md) allowing full rotation is about 10.55 percent **conditional on this sublattice**. This uses the [one-orbit reduction](STRETCH_UNIFORM_CONGRUENCE.md) and [two-sided count](E6_PARITY_CHAMBERS.md).

## Proof and reading order

### A. The individual permutation theorem

The earlier [alternating and lift argument](REGULAR_LIFT_AND_SIGN.md) gives the alternating group on packets together with all rotations of total zero. Its inputs are substantial. The [ADE determinant proof](ADE_REGULAR_DETERMINANT.md) isolates a reduced nonconical critical divisor. A vertex degeneration provides an ordinary fold. The [two-point argument](DOUBLE_TRANSITIVITY_THEOREM.md) and [alternating theorem](REGULAR_ALTERNATING_THEOREM.md) establish the permutation lower bound using the actual group action and degree bounds. The [lifting argument](ALTERNATING_DECK_LIFTS.md) supplies independent differences of rotations, including for lists. None of this presupposes an isolated transposition.

Above the general nonconical branch the critical points are ordinary folds. A small loop acts as a product of disjoint transpositions on packets, one per critical packet. The [escape theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) excludes extra sheets from infinity there. Thus an **odd number of critical packets** already forces the full permutation group on packets. A single fold proved only at one inverse point would leave open how many other folds lie over its image.

* [E8](E8_REGULAR_SYMMETRIC.md) and [E7](E7_REGULAR_SYMMETRIC.md) use a compact fixed-circle maximum, with the pair check in E7. They were already known in the project. The new E7 plane proof also gives oddness.
* The obstacle for E6 was the absence of a general self-duality symmetry. The [signed plane proof](E6_SIGNED_SESSION.md) specializes the generic critical cycle along a smooth local image of a real fold. The order-two operations are the even sign changes in a central \(D_4\), together with ordinary real conjugation. Nonfixed contributions have even size, including specializations with multiplicity. A fixed toric boundary point would force a rational relation on the varying projected target direction by the logarithmic residue identity. The whole fixed torus is a connected plane. On it a vertex expansion gives the chosen fold once. All other fixed real possibilities are excluded by height, [D5 divided differences](E6_AXIS_SESSION.md) and a [separate parallel-edge calculation](E6_PARALLEL_EDGE.md). This proves oddness for every strictly dominant E6 weight. See also the [independent geometric audit](E6_BRANCH_GEOMETRY_SESSION.md).

The rotation sum in the central cases follows by lifting the product of inverse points. On an affine meridian, its change is precisely the cocharacter order vector modulo the original lattice. Such meridians normally generate, so they give all totals. For self-dual inputs the product at \(-y\) is the inverse product, forcing integral order zero on each possible wall. Faithful E7 instead uses the [inversion-pair argument](UNIFORM_MONODROMY_TRANSFER.md). A nonconical meridian has zero total. Combining it with the alternating lower bound gives all packet permutations with zero shift, independently of the allowed totals. Indeed any lift of total zero can be adjusted by the entire sum-zero shift group. Forgetting the Weyl marking adds no total by the same transfer argument in E7. In E6 any extra total would be a map from a group generated by involutions to an exponent-three quotient, hence trivial.

For the final base comparison, an inverse of a regular semisimple element centralizes it, by conjugation equivariance applied to the inverse itself. Over the regular semisimple open the unmarked problem thus pulls back to the full group problem. The generic conjugacy orbit is geometrically integral, preserving the splitting group. This also explains why all torus lifts are required.

**This completes the individual theorem.** It has no dependence on the joint E8 argument below.

### B. Why different strict weights can be moved separately

The stronger geometric result is that, within each type, the unique nonconical branch determines the weight even up to positive rescaling of the target. More precisely equality of one such branch with a positive multiple of another implies equal weights and scale one. The proofs are [E6](E6_JOINT_BRANCH.md), [E7](E7_SIGNED_PLANE.md) and [E8](E8_JOINT_BRANCH.md).

The common idea is to specialize above a corner of a two-dimensional fixed torus. Odd degree over the second branch forces a real fixed match on the chosen **image germ** of the first. Height controls corner matches. Once all edge competitors are excluded, the matched vertex recovers two linear combinations of labels. Varying the remaining target coordinates recovers the other labels. In suitable coordinates the first coefficient of the branch uses the retained Levi character \(H\) and two fixed root orbit sums \(U,V\) in the form
\[
     C H(z)U(z)^a V(z)^b,\qquad
                         \xi=\nabla\log H(z).
\]
Here \(z\) is a real logarithmic coordinate, \(a,b>0\) are the recovered exponents, and \(C\) absorbs fixed normalizations. The log gradient parametrizes the interior of the Levi weight polytope. The coefficient diverges at its boundary. Hence the germ recovers the polytope, and its dominant vertex recovers the retained labels. The comparison uses the whole ambient map, including directions not fixed by the involutions.

The hardest additional step occurs on a possible high-order E8 edge zero. The [scaling argument](E8_SCALE_SESSION.md) uses the radial Casimir equation and a repeated divisor in the pullback of the selected image equation. The [harmonic argument](E8_HARMONIC_BOUNDARY.md) excludes a vertical repeated component by a real sign and boundary comparison. There is a separate [audit](E8_SCALE_INDEPENDENT_AUDIT.md). This is a priority for further scrutiny if the stronger simultaneous theorem is used.

Now a general meridian of one nonconical branch supplies an odd sign in just that factor, with all totals zero. All other branch or escape divisors can be avoided there. Here is a short way to finish using only the **individual** groups and branch separation. The normal closure in the joint group still acts in just that factor. Its packet projection is symmetric since it is normal there and contains an odd element, with at least five packets by the earlier size bounds. For any two packets \(i,j\) take a lift in this normal closure of their transposition. Commute it with a joint element acting in this factor by a pure rotation \(e_i-e_k\), for some third packet \(k\). Such an element exists by the individual result. The commutator belongs to the normal closure and gives \(e_j-e_i\) in this factor alone. Thus the entire individual zero-total group occurs independently. For singleton entries omit the commutator step. Taking the vector of products computes precisely the remaining subgroup. This proves the list assertion. The earlier [simultaneous lower bound](ALTERNATING_DECK_LIFTS.md) gives a second way to finish.

The same proof works for distinct **pairs of a strict weight and a positive scale multiplying its map**, including different scalings of the same weight. The branch results separate the pairs. Linear escape hyperplanes and their orders do not change with scale. Repetitions use the same permutation. A negative real scale can be converted to a positive one by dualizing and inverting the source. In that conversion the identification of central translations is inverted too.

## Further consequences

1. **One varying coordinate suffices.** On a general translate of any prescribed line direction in the Cartan one gets the entire joint group. On a general line through zero precisely the zero-total subgroup remains. Fixing a general value of one homogeneous target polynomial with coprime factor multiplicities costs at most one ternary quotient, with an exact test. See [restrictions to lines and levels](STRICT_LINE_MONODROMY.md).
2. **Over number fields the center matters again.** On split generic targets, E7 and E8 have the same arithmetic group. In E6 with triples there is one common reversal of their cyclic orientations if the constants lack cube roots of unity. In the shifted three-sublattice, when a nonzero total occurs, the common radical is the cube root of the determinant of the minuscule 27 evaluated on the Lie target. One can even [prescribe its cube class](PRESCRIBED_CUBIC_SPECIALIZATION.md) over number fields. See the [arithmetic proof](STRICT_ARITHMETIC_MONODROMY.md) and [descent to outer forms](OUTER_E6_MONODROMY.md).
3. **The degree varies systematically.** Along any family \(m(\nu+\rho)-\rho\) one fixed [resolution](STRETCH_QUASIPOLYNOMIAL.md) computes every degree, eventually quasi-polynomial of exact degree equal to rank. Every \(m\ge2\) forces [actual escape](STRETCH_FACET_INERTIA.md) in every facet direction. A zero rotation sum alone would miss this phenomenon.
4. **One parameter even with a moving centralizer.** Fix all lower invariants and vary the highest on a [Kostant line](INVARIANT_LINE_MONODROMY.md). Every generic permutation occurs, independently of all Weyl markings. [Low-genus subfields](LOW_GENUS_INVERSE_THEOREM.md) control changes of parameter and the possible cubic loss at numerical values.
5. **A common finite exception as fields vary.** For a general line defined over a number field, exclude finitely many algebraic parameters. On an [ordinary Lie line](GENERAL_LIE_LINE_SPECIALIZATION.md) every remaining parameter of degree at most \(6,9,15\), respectively, gives the full arithmetic group with independent marking. On an [ordered Cartan line](ORDERED_LOG_RAMIFICATION.md) the corresponding bounds are \(3,3,4\), with the marking fixed. The field for the answer is the residue field of the parameter. These are sufficient ranges depending on the type, with the line and exceptional set chosen for the list.
6. **Counting rational inverses after reduction.** The [point-count formulas](INVERSE_POINT_STATISTICS.md) give the entire limiting distribution. For fixed weights, a uniform finite-field target has an inverse with probability very close to \(1-e^{-1/a}\) in the limiting law, where \(a\) is the packet size. Use \(a=1\) for reversed E6 triples. The exact corrections detect joint dependence and the note gives both error conventions.

## Boundaries of the result

* For arbitrary triple weights the rule is a finite algebraic or geometric test. A short formula in the Dynkin labels for the rotation condition is still desirable.
* Odd critical degree does not determine the number of complex folds sharing one general branch value. The [finite-exception theorem](FINITE_EXCEPTION_MONODROMY.md) proves one critical packet outside a finite set in each fixed type, with no useful cutoff at present. [Certain stretches](STRETCHED_VERTEX_SEPARATION.md) have separate direct proofs.
* On chamber walls some other project theorems apply, including [minuscule cases](MINUSCULE_MONODROMY_CLASSIFICATION.md). There is also an [independence result mixing adjoint and strict weights](ADJOINT_STRICT_COMPARISON.md) in E8 and for non-self-dual lists in E6. A universal classification there for the original map is open.
* There is now a useful comparison. For **any** simple group and **all** nontrivial irreducibles, division by \(\chi_\lambda-c\) with common general \(c\) preserves the degree and gives independent full symmetric groups on effective points. The [shifted trace theorem](SHIFTED_TRACE_MONODROMY.md) also describes every central lift directly from data of the original inverse problem. The proof projects irreducible plane curves from a moving center, using classical projective geometry. It cannot be specialized without further argument to the fixed center giving the original map.
* Neither the geometric nor the arithmetic theorem determines the group at every numerical specialization, the smallest possible degree over all equivariant rational maps, the integral Borel image, or every special fiber. See the [classification guide](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) for the larger program.

