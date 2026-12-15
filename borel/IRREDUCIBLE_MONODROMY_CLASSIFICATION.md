# How much freedom is there to permute the inverses of a Springer map?

**Type A wall update, 15 December 2026.** For \(n\ge5\), take
a list with each support a consecutive interval of at least
two nodes. The [interval theorem](A_WALL_INTERVAL_GUIDE.md)
gives a full decision by signs and deck totals. The
[sign theorem](A_WALL_THREE.md) removes the sign test entirely
if each wall entry has at most three odd labels. Any strictly
dominant entries are allowed in the same list. The
[six-letter proof](A_WALL_SIX.md) removes the condition
for every interval in that size.

**Strict type A, 14 December 2026.** The [joint theorem and proof guide](A_STRICT_SECOND_GUIDE.md)
gives the product of full symmetric groups on the retained
packets in every rank of \(\mathrm{SL}_n\), with the rank-one
conventions stated separately. On individual inverse points
keep the simultaneous deck totals. The [two-function count](A_STRICT_SECOND_SIGN.md)
settles changing incidence even when the endpoint cover has
positive genus. The proof also needs the higher contact
comparisons, [independent checks](A_STRICT_SECOND_SESSION.md)
and the [group transfer](A_STRICT_CHANGE_GLOBAL.md).
The exact number of complex folds over the branch is a
stronger question and remains open.

**E8 update, 14 December 2026.** The [all-weights theorem](E8_ALL_CLASSIFICATION.md)
gives the full symmetric group on actual inverses, with
independence for distinct E8 entries. See the [proof guide](E8_ALL_GUIDE.md)
and the [classification for all five exceptional types](EXCEPTIONAL_ALL_CLASSIFICATION.md).
These supersede the earlier restrictions on supports and
joint lists in the exceptional monodromy problem. The
stronger local single-fold question retains its own hypotheses.

**E7 update, 13 December 2026.** The [all-weights theorem](E7_ALL_CLASSIFICATION.md)
and [proof guide](E7_ALL_GUIDE.md) supersede earlier finite
qualifications on the E7 **group**. All nonzero irreducible
highest weights are covered, including joint lists and lifts.
The local count of ramified packets remains a separate problem.

**E6 update, 13 December 2026.** The [all-weights theorem](E6_ALL_CLASSIFICATION.md)
and [proof guide](E6_ALL_GUIDE.md) supersede earlier finite
qualifications on the E6 **group**. All nontrivial irreducibles
are covered, including central triples and joint lists. A single
local packet exchange in every weight remains a separate question.

**F4 update, 11 December 2026.** The [complete F4 proof](F4_CLASSIFICATION_SESSION.md)
covers every nonzero dominant integral highest weight. The actual
actions are full symmetric and independent across distinct weights.
The [single-fold proof](F4_SINGLE_FOLD_GUIDE.md) gives one
transposition at the general nonconical branch point and a
separate route to the group theorem. The F4 result supersedes
the earlier support restrictions and finite exceptions
for F4 below and in the wall report. The universal question across
all simple types remains open.

**Later exceptional results.** The [wall report](EXCEPTIONAL_WALL_SESSION.md)
supersedes earlier ranges below. It includes every fundamental ray
and the [exact simple-vertex theorem in E](WALL_FACE_SIEVE.md).
The classification for arbitrary highest weight is still open.

For the consequences at numerical targets see the [specialization guide](INVERSE_SPECIALIZATION_GUIDE.md). It distinguishes the ordered torus formula, ordinary Lie lines, general lines in the quotient and highest Kostant lines. A possible infinite family of cubic losses on the last kind of line disappears on the first three.

**Research statement and proof guide, 3 December 2026.** These are project deductions and internal checks. The classification for arbitrary highest weight remains open. This guide takes precedence over earlier progress reports. The [research log](IRREDUCIBLE_MONODROMY_SESSION.md) records intermediate claims and changes of method.

## What changed

The original torus formula tells us how to evaluate the map in every representation. We can now answer a different question uniformly across large families. **If we continuously move the target and come back to the same value, how freely can we rearrange its inverse points?**

The [strict exceptional theorem](STRICT_EXCEPTIONAL_MONODROMY.md) answers this for **every finite list** of distinct strictly dominant highest weights in E6, E7 or E8. In E8 every permutation occurs. In E7 every permutation of pairs occurs, subject only to even total reversal inside the pairs. In E6 faithful representations give every permutation. For central triples every permutation of the triples occurs, and the only constraints on individual rotations are explicit linear conditions on their sums. A single character can have either possible total subgroup. Different characters can have dependent sums even when each allows every rotation.

For proofs, start with that theorem, then the [independent review guide](STRICT_EXCEPTIONAL_REVIEW.md). The [finite-exception theorem](FINITE_EXCEPTION_MONODROMY.md) controls individual geometric folds across all types in fixed rank at least three. The [shifted trace theorem](SHIFTED_TRACE_MONODROMY.md) gives a companion classification for a rational variant in every weight. There are also complete results for the original map for all labels in ranks one through three, and an all-weight theorem describing rational symmetries in every rank.

The [earlier review and replay guide](IRREDUCIBLE_MONODROMY_REVIEW.md) describes the foundations. The [exact check report](irreducible-monodromy-verification.json) lists commands and scope. The [current session record](STRICT_EXCEPTIONAL_SESSION.md) preserves changes of approach.

For a direct calculation from the published weight formula, see [degree and rotation by weight moments](WEIGHT_MOMENT_ROTATIONS.md). On one E6 sublattice [27 integers](E6_HEIGHT_RULE.md) suffice for the entire joint rotation test. See also [one varying target coordinate](STRICT_LINE_MONODROMY.md), [arithmetic Galois groups](STRICT_ARITHMETIC_MONODROMY.md), [diagram descent](OUTER_E6_MONODROMY.md) and [specialization with a prescribed cubic field](PRESCRIBED_CUBIC_SPECIALIZATION.md).

## The problem in terms of the original map

Take a complex simple simply connected group \(G\), a maximal torus \(T\), Lie algebras \(\mathfrak g,\mathfrak t\), and any nonzero dominant integral highest weight \(\lambda\). Write \(V_\lambda\) for the irreducible, \(\pi\) for its action, \(m_\mu\) for its weight multiplicities, \(W\) for the Weyl group and \(P,Q\) for the weight and root lattices. Use **the same normalization for every comparison**. With \(B_\pi(X,Y)=\operatorname{tr}(d\pi(X)d\pi(Y))\), put
\[
 B_\pi(\theta_\lambda(g),X)=\operatorname{tr}(\pi(g)d\pi(X)).
\]
Then \(d\theta_\lambda(1)=1\). The [Kostant–Michor map](https://arxiv.org/abs/math/0109066) and [Rogers's explicit determination, Theorem 1](https://arxiv.org/abs/1701.01538) put our whole inverse problem on a torus. For \(t\in T\),
\[
 \Phi(t)=\chi_\lambda(t)=\sum_\mu m_\mu t^\mu,\qquad
 B_\pi(\theta_\lambda(t),-)=D_{\log}\Phi(t)
                          =\sum_\mu m_\mu t^\mu\mu .
\]
The invertible linear identification on the left matters when comparing different weights.

The forward formula evaluates \(\theta\) at a point. For the inverse question fix a general \(h\), solve \(\theta_\lambda(t)=h\), and move \(h\) around a loop avoiding bad values. The solutions can return in a different order. **Which permutations actually occur?** Equivalently compute the Galois group of the normal closure of the generic function-field extension over complex constants, with its action on the solutions. Degree counts solutions. Monodromy also detects which subsets must move together and which choices of lifts are linked. This question concerns a fixed map. It neither minimizes degree over other equivariant maps nor changes the integral Borel image.

There are three bases.

* **Ordered.** Vary \(h\in\mathfrak t\), retaining its Cartan marking.
* **Unmarked.** Use \(T/W\to\mathfrak t/W\). Paths may end at a Weyl conjugate of the starting lift. Apply the inverse Weyl change of marking to compare solutions. The extra action is sometimes essential.
* **Lie algebra.** Use \(G\to\mathfrak g\). A preimage centralizes its image by equivariance. Above a regular semisimple value this puts every inverse in its torus. The generic pullback of the unmarked problem is the group problem. The generic conjugacy orbit is geometrically integral, so the unmarked permutation group survives this base change. Use **all** torus lifts here.

One works on a common nonempty finite étale open, allowing sheets to escape outside it. The main question is geometric generic monodromy. The arithmetic results require separate arguments, and smoothness of every special fiber is a different question.

## First theorem. What is forced for every weight?

Let \(C=\ker\pi\), a finite central subgroup. Effective inverse points live on \(T/C\) with lattice \(M=Q+\mathbb Z\lambda\). Write \(N\) for the full generic degree and \(m=N/|C|\) for the effective degree.

1. **One number labels each effective inverse.** The values of \(\Phi\) separate them. Their monic polynomial over the ordered target is irreducible, of degree and total degree \(m\). This remains a useful reduction when the map is nonproper. See [character as primitive element](CHARACTER_PRIMITIVE_ELEMENT.md).
2. **All rational symmetries are known.** A deck operation is one rational change of inverse point commuting with continuation, equivalently a function-field automorphism over the ordered target. Every one extends to the torus. In rank at least two set aside the independent vector quadratics in B, C, D, their accidental isomorphisms and triality. Else the effective deck group is trivial except precisely when \(\lambda=-w_0\lambda\) and \(\lambda+Q\) has order **two**. In that case there is the involution \(j(t)=z/t\), with \(z\) acting as minus the identity. Upstairs the deck group \(D\) is \(C\) or \(C\rtimes\langle j\rangle\) with inversion action, using any central lift of \(z\). Its action on a general fiber is free. This classifies all invariant pairings. It leaves room in principle for larger invariant partitions. See [rational extension](UNIVERSAL_TORUS_DECK_THEOREM.md), [root calculation](IRREDUCIBLE_DECK_THEOREM.md) and [rank one](A1_IRREDUCIBLE_MONODROMY.md).
3. **Most representations cannot be rationally identified.** In rank at least three outside the vector exceptions, divide the inverse covers by their full deck groups. A dominant rational map from one such cover to another over the same normalized ordered target exists exactly for equal weights or dual weights of even central character order. Then it is an equivalence. A [log-volume transfer](RECIPROCAL_JACOBIAN_REPRESENTATION.md) also distinguishes canonical constituents in their permutation representations. See the [rational comparison proof](JOINT_MONODROMY_RIGIDITY.md).
4. **Only part of the branch is needed for transitivity.** A local inverse through the identity over zero implies that the normal subgroup generated by inertia around nonconical divisors is already transitive. This works even with escape. See [conical inertia](CONICAL_INERTIA_THEOREM.md), [escape estimates](ESCAPE_JACOBIAN_AND_BLOCKS.md) and [logarithmic trace](BLOCK_LOG_TRACE_THEOREM.md).

For the independent vector quadratics there is a different reason for small groups. Each coordinate satisfies its own quadratic. The ordered effective group consists of independent flips, regular of order \(2^{\operatorname{rank}G}\). Forgetting the marking adds coordinate permutations. Restoring the Spin lift can add shears. Use the [exact vector action](VECTOR_AND_SHORT_ROOT_MONODROMY.md).

## Second theorem. A large normal subgroup and an exact decision

Here is the main higher-rank result. Take rank at least four. A **strictly dominant** weight has every Dynkin label positive. Use any finite list of such weights in A, D or E, including a single weight. The theorem also applies throughout strict B, C and F4 by the determinant proofs below. Remove equivalent copies as in part 3 above, restoring them at the end by the specified identification.

Each general fiber consists of \(p=N/|D|\) free deck orbits. Number these and choose an origin in each. A continuation permutes the orbits and acts by a right shift on each one in left deck coordinates. Its ambient group is the wreath product \(D^p\rtimes S_p\), with right multipliers inverted if using left composition. Changing origins does not change the total shift in the abelianization \(D_{\rm ab}\). Define
\[
 b(d_1,\ldots,d_p;\sigma)=
       \left(\operatorname{sgn}\sigma,\ \prod_i[d_i]\right),\qquad
 P(D,p)=\ker b=\ker(D^p\longrightarrow D_{\rm ab})\rtimes A_p .
\]

**The simultaneous geometric group contains the product of the \(P(D,p)\), independently for the inequivalent weights, already over the ordered base.** It is the full inverse image under the product of the \(b\)'s of a computable abelian subgroup. This gives an exact highest-weight decision for all three bases. For a single weight, every proper invariant partition is obtained by a subgroup of the deck group acting on the sheets. Project to the effective level or any intermediate central level as desired.

For example, for every strictly dominant \(E_8\) weight the only possibilities are \(A_N,S_N\). Every even permutation occurs. One explicit discriminant square test decides between them. This decision can be impractically large. The later compact argument below proves that in E8 it **always** returns \(S_N\), without computing that determinant. In \(E_7\) with nontrivial central character the sign here is on the \(N/2\) **pairs**. The parity of flips *inside* them is a different question.

**Why the old double-bond restrictions can be dropped.** For B and C use the [main chain](BC_MAIN_CHAIN_UNRESTRICTED.md) and [special end](BC_SPECIAL_END.md), with [chain](BC_MAIN_CHAIN_AUDIT.md) and [end](BC_SPECIAL_END_AUDIT.md) reviews. For F4 use the [unrestricted determinant proof](F4_UNRESTRICTED_DETERMINANT.md) and [review](F4_UNRESTRICTED_AUDIT.md). The [earlier gcd proof](BC_EDGE_GCD_DETERMINANT.md) and [three-node improvement](F4_THREE_NODE_DETERMINANT.md) remain alternative routes in their stated ranges.

### Why this works

1. [The simply laced determinant proof](ADE_REGULAR_DETERMINANT.md) uses root strings and compatible factorizations along diagram paths. After removing factors contracted into lines, there is one reduced irreducible torus critical divisor accounting for nonconical branch. The vertex degeneration produces a fold on it. Irreducibility alone would allow many coincident folds.
2. [Double transitivity](DOUBLE_TRANSITIVITY_THEOREM.md) uses logarithmic differential forms summed over orbits on ordered pairs. A scaled inverse pair near a vertex has a distinctive residue. That pair can be swapped while preserving **all relations on pairs** invariant under continuation. Conjugacy and transitivity propagate this property. Such a swap need not itself be realized by continuation.
3. [Alternating containment](REGULAR_ALTERNATING_THEOREM.md) uses actual permutations on a selected collection of inverse points near the vertex. The induced actions there, a dimension estimate, volume bounds and the published classification of finite doubly transitive groups exclude the other groups. See also the [small-degree audit](REGULAR_SMALL_DEGREE_BOUNDS.md).
4. [Recovering lifts](ALTERNATING_DECK_LIFTS.md) uses meridian generators fixing some sheet each, then group theory to isolate opposite shifts and independent commutators. Rigidity rules out common alternating factors for distinct problems.
5. [The sign and total decision](REGULAR_LIFT_AND_SIGN.md) takes a discriminant on deck orbits and norms of powers of deck eigenfunctions. One can compute the simultaneous abelian group by integer row reduction. Factor the rational functions over algebraically closed constants and use the vectors of divisor orders. Over the unmarked base add the half-orders along reflecting hyperplanes before reducing modulo the character orders. Keeping whole rows retains correlations among different bits and different representations. The Laurent equations and multiplication matrices give a terminating procedure from the highest weight.

There is a stronger conclusion whenever the only nonconical branch has **one ordinary fold modulo deck**. Its meridian gives an actual transposition on the orbits. The conical theorem and the matching argument then give the full symmetric action with all shifts of trivial total, even without invoking the finite group classification. For rank at least three see the [total and partition rules](UNIFORM_MONODROMY_TRANSFER.md), including the [torus norm formula](GENERAL_ROTATION_FORMULA.md). A fold exhibited in one chart is insufficient without controlling the other charts.

## Third theorem. The missing odd permutation in exceptional types

The following advances supersede the open individual sign tests in the earlier decision note.

| Every strictly dominant input in the stated range | Result on actual inverse points |
|---|---|
| [E8](E8_REGULAR_SYMMETRIC.md) | \(S_N\) |
| [E7](E7_REGULAR_SYMMETRIC.md) | On \(p=N/2\) pairs, \(\ker(C_2^p\to C_2)\rtimes S_p\) |
| [E6 outside the root lattice](STRICT_EXCEPTIONAL_MONODROMY.md) | \(S_N\) |
| [E6 in the root lattice](STRICT_EXCEPTIONAL_MONODROMY.md) | On \(p=N/3\) central triples, all of \(S_p\) and rotations with sum in the computed subgroup of \(C_3\) |
| [F4](F4_JOINT_BRANCH.md) | \(S_N\), independently for distinct entries |

These answers hold on all three bases. In E7 the pairs are central translates for root-lattice weights and twisted inverses otherwise. In the first case the effective group is symmetric on \(p\) points. In the second case the full and effective sets coincide. A single permutation of two positions in the table may exchange **two** pairs of actual sheets. Always read the sign on the correct set.

### How the proof uses the compact group

One does not have to classify every degeneration near infinity to find an odd meridian. The [Weyl parity theorem](WEYL_PARITY_THEOREM.md) specializes the critical inverses over one specified smooth local branch. Choose commuting Weyl involutions and a fold they fix. Count the general critical points modulo two by following a complete flag of parameters in their common eigenvectors. All nonfixed field factors drop out. In favorable cases only a circle of possible limits is left. A compatible real involution reduces the remaining test to its compact points. A [second proof](WEYL_PARITY_AUDIT.md) uses proper specialization of zero-cycles with multiplicities. The paired E7 argument has to exclude fixed pairs at infinity and inside the torus, including a possible interchange. See the [separate E7 audit](E7_REGULAR_AUDIT.md).

On the compact circle write \(X\) for the frequency of a weight sampled with its multiplicity, \(\sigma^2=E X^2\) and \(U=X/\sigma\). The normalized component of our map is
\[
                        f(t)=E[U\sin(tU)].
\]
Low-degree Weyl invariants make it possible to bound the moments uniformly over **all positive integral Dynkin labels**. Taylor inequalities give a unique large strict maximum near the identity. Restrictions to commuting root \(SU_2\)'s control the rest of the circle. The transverse Hessian test turns that maximum into a genuine complex fold. For self-dual E6 we add the diagram involution, restrict to its folded F4 torus and check transverse directions in the original E6 space. See [E6 moments](E6_AXIS_MOMENTS.md), [E8 moments](E8_AXIS_MOMENTS.md), [E7 moments](E7_AXIS_MOMENTS.md) and their exact checks. This gives oddness, which is enough together with the alternating theorem. It leaves open the stronger geometric assertion of exactly one fold modulo deck.

There is also a [split real argument](REGULAR_REAL_ODDNESS.md) applying across types. In particular all labels even or all labels odd suffice for an odd vertex meridian in any type. Where alternating containment holds this gives symmetric permutations on deck orbits. The proof combines a signed Weyl numerator comparison with conjugate pairing of otherwise uncontrolled competitors. The [signed classical plane proof](SIGNED_PLANE_PARITY.md) gives additional ranges by leaving **two** torus coordinates free and comparing local branch curvature. It treats all regular integer-coordinate B, C and D inputs when \(n-2\) is a power of two and all regular half-integral inputs in odd D rank. Together with the paired spin test and triality this gives symmetric permutations on deck orbits for every strictly dominant weight of D4, D6 and D10. These were sufficient ranges. The missing determinant inputs have since been proved above.

For E6 without self-duality the [D5 axis test](E6_AXIS_RAYS.md) gives a much smaller sufficient test. The [all-directions theorem](E6_ALL_DIRECTIONS.md) starts from three weights, one for each central character. From each seed \(\lambda\), in **every** nonzero dominant integral direction \(\gamma\), it supplies a period \(\Delta(\gamma)>0\) such that every \(\lambda+j\Delta(\gamma)\gamma\) for \(j\ge0\) has symmetric effective monodromy. The proof compares 57 moving critical values with at most 54 arguments able to approach poles in the auxiliary calculation. The progression can be extremely sparse. The [E6 review](E6_REGULAR_AUDIT.md) checks the folded and unfolded tests separately.

The decisive [E6 argument](E6_SIGNED_SESSION.md) instead keeps a real plane of a D4 fixed torus. It gives oddness for **all** strictly dominant weights. The proof controls real boundary competitors including the [parallel edge](E6_PARALLEL_EDGE.md). This eliminates any need for a uniform one-circle assertion. In classical types the newer [integer mixed argument](INTEGER_MIXED_PLANE.md), [quarter turns](SPIN_QUARTER_TURNS.md) and [spin singleton](SPIN_ODD_SINGLETON.md) go beyond the power-of-two tests. They give oddness throughout strict B, C and D. Combined with alternating containment this resolves the packet permutation throughout strict B, C and D. Actual lift totals still have to be treated with the indicated conventions.

## Fourth theorem. When different representations move independently

For any one of E8, E7 or E6 take **any finite list of distinct strictly dominant weights**. Every combination of packet permutations occurs along one common loop. In E7 and E8 all individual actions occur independently on actual points. In E6 compute the joint central totals by the common meridian rule. For instance, distinct duals with triples can individually admit every total while their two totals must sum to zero. All statements hold on all three bases. See the [joint theorem and proof](STRICT_EXCEPTIONAL_MONODROMY.md). It separates even incomparable weights by identifying a vertex profile on a local image branch. In E8 this needs the additional [harmonic boundary argument](E8_HARMONIC_BOUNDARY.md).

The [signed classical comparison](SIGNED_JOINT_BRANCH.md) and [F4 comparison](F4_JOINT_BRANCH.md) also give independent symmetric packet actions, with the usual even-order dual identifications in the signed classical types. In B, C and D one must still compute the joint deck totals in the correct abelianization on the chosen base. In F4 there are no lifts. The [strict type A theorem](A_STRICT_SECOND_GUIDE.md) now supplies the remaining unrestricted packet signs. Together these results cover all strictly dominant inputs, with the low-rank conventions stated in the respective theorems.

There is a separate proof for dominance chains in E7, E8 and self-dual E6. It remains useful in other types and avoids the hardest boundary calculations.

The [dominance and independence proof](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md) extracts a number from the branch hypersurface. In trace normalization it is the height of the distinguished compact maximum. If two nonconical branches coincided, oddness and fixed-point specialization would force equality of these heights. Using [Harish-Chandra's compact orbital integral](https://arxiv.org/abs/1712.03995), the moment polynomials and a convex Taylor remainder, we prove that the height **strictly decreases** in the stated order. Distinct branches give independent signs. This works even for adjacent comparable weights. Distinct heights also suffice for incomparable weights. Equal heights would leave that particular test undecided.

The [second comparison proof](EXCEPTIONAL_DOMINANCE_AUDIT.md) obtains the same inequalities by pairing reflections and checking one-variable polynomials. It extends this independence theorem to F4 lists satisfying the individual one-divisor hypothesis.

**What if signs are still unknown?** There is a separate [classification of joint intermediate fields](JOINT_INTERMEDIATE_FIELDS.md) throughout the simultaneous alternating range. The fields of individual inverse points are linearly disjoint after the stated identifications, even when the splitting fields have correlated signs. Every rational intermediate field comes from discarding some coordinates and dividing the remaining joint choices by a subgroup of the product deck group. Such a subgroup can be diagonal. This classifies rational information shared by several inverse points without assuming independence of every permutation.

## Where we have stronger or complementary answers

Here “symmetric modulo deck” only describes permutations of deck orbits. Use the cited total rules for lifts. Results on several maps refer throughout to loops on the **same** trace-normalized target. Independent individual actions need not occur simultaneously.

### Every weight in ranks one, two and three

The individual and simultaneous answers cover **all** positive or nonzero dominant inputs as appropriate, including every wall. The rank-specific notes give formulas and small exceptions.

| Scope | Individual proof or table | Joint result |
|---|---|---|
| \(A_1\) | [One-variable theorem](A1_IRREDUCIBLE_MONODROMY.md) | [Shared Weyl bit on even lifts](A1_JOINT_MONODROMY.md) |
| \(A_2,B_2=C_2,G_2\) | [Vertex proof](RANK_TWO_VERTEX_MONODROMY.md), [walls](RANK_TWO_SINGULAR_MONODROMY.md), [audit](RANK_TWO_VERTEX_AUDIT.md) | [Ordered product and common Weyl return](RANK_TWO_JOINT_MONODROMY.md) |
| \(A_3,B_3,C_3\) | [All labels, degrees, partitions and lifts](RANK_THREE_ALL_MONODROMY.md), [wall audit](RANK_THREE_SINGULAR_AUDIT.md) | [Exact correlations](RANK_THREE_JOINT_MONODROMY.md) |

For example in rank three outside the independent quadratics the nonconical branch has one general fold modulo deck. In A3 certain lifts have a shared translation bit even over the ordered base. In B3 all spinorial representations acquire the same flip bit on forgetting the marking. In C3 distinct factors are independent. The rank-two statement includes all of the exceptional group \(G_2\).

### Distinguished weights in arbitrary type

* The [minuscule and quasi-minuscule tables](MINUSCULE_MONODROMY_CLASSIFICATION.md) give exact degrees and actions on both levels and both markings. They use in particular the [half-spin proofs](SPIN_MINUSCULE_MONODROMY.md), [type A exterior argument](A_EXTERIOR_GLOBAL.md) and [exceptional minimal proof](EXCEPTIONAL_MINIMAL_MONODROMY.md). The earlier [all-type adjoint result](EXCEPTIONAL_ADJOINT_MONODROMY.md) supplies the adjoint inputs. The distinction matters for two root lengths.
* For \(E_6\) at \(\omega_1,\omega_6\) the group for each is \(S_{1080}\). For \(E_7\) at \(\omega_7\) there are 7,272 points, with every permutation of 3,636 pairs and exactly the even-total flips. This already disproves a rule predicting a full symmetric group on all effective inverses.
* For [all four fundamental weights of F4](F4_FUNDAMENTAL_MONODROMY.md), the groups are symmetric of degrees \(384,4992,1128,96\) in Bourbaki order. They also occur independently. The irreducible branch hypersurfaces have different degrees (respectively \(1536,21696,4872\) and \(384\)). Private meridians give independent transpositions and conjugation gives each factor.
* [Binomial products](BINOMIAL_CHARACTER_CLASSIFICATION.md) are classified by the labels. See [multiples of the Weyl vector](RHO_MULTIPLE_MONODROMY.md), [degree and escape](RHO_ESCAPE_AND_DEGREE.md), [totals](RHO_TRANSFER.md) and the small-weight cases. These families give one fold modulo deck on the nonconical branch even though root-string factors of the Jacobian may contract. The degree can have substantial corrections to polytope volume.

### Classical families without requiring strict dominance

* All **fundamental weights** are covered individually in the classical types by the small-weight tables and the [signed column theorem](SIGNED_ALL_EXTERIOR_POWERS.md). Its [degree recursion](SIGNED_COLUMN_RECURSION.md) and [inertia analysis](SIGNED_COLUMN_INERTIA.md) handle boundary effects. The two irreducible halves of the middle exterior power in D are outside that column statement.
* All vector symmetric highest weights are covered in [A](A_SYMMETRIC_POWER_MONODROMY.md) and [B, C, D](SIGNED_ALL_SYMMETRIC_POWERS.md). In orthogonal types take traceless tensors. For instance in \(C_n,\ n\ge3\), highest weight \(k\epsilon_1,\ k\ge2\), there are \((2k)^n\) actual inverses. For even \(k\) translation pairs them. For odd \(k\) twisted inversion pairs them. The group allows every permutation of the pairs and every even total of flips in both cases. At \(k=1\) the independent quadratic model intervenes.
* Every **fixed diagram pattern** in the following sense is covered eventually. Set \(h(\alpha)=\alpha_1+\ell(\alpha)-1\) for a nonempty partition and zero for the empty partition. For \(SL_N\) take the positive entries \(\alpha\), a zero interval, then the reversed negatives of \(\beta\). It suffices that
\[
                    N\ge4(h(\alpha)+h(\beta))+4 .
\]
  See [one end](A_STABLE_SCHUR_MONODROMY.md) and [two ends](A_STABLE_MIXED_SCHUR.md). For signed vector coordinates pad a fixed partition \(\alpha\) by zeros. The sufficient bounds on rank are \(4h(\alpha)+1\) for [tensor weights](SIGNED_STABLE_SCHUR_MONODROMY.md), \(4h(\alpha)+5\) after adding a [B spin weight](B_STABLE_SPINOR_MONODROMY.md), and \(4h(\alpha)+9\) after adding either [D spin weight](D_STABLE_SPINOR_MONODROMY.md). Use the small-weight theorem for vector and pure spin inputs. The bounds are sufficient, with sharper results for special shapes including [A hooks](A_HOOK_MONODROMY.md), [mixed hooks](A_MIXED_HOOK_MONODROMY.md) and [signed hooks](SIGNED_HOOK_MONODROMY.md).
* Outside the vector exceptions these stable proofs give symmetric permutations on deck orbits by controlling nonconical folds. They exploit freely varying character moments and rule out critical components invisible in a generic moment slice. For degrees and lifts distinguish [stable computations](SIGNED_STABLE_DEGREE_LIFTS.md), [D spin transfer](D_STABLE_SPINOR_TRANSFER.md), [signed branch irreducibility](SIGNED_IRREDUCIBLE_BRANCH.md) and [general totals](UNIFORM_MONODROMY_TRANSFER.md). Some answers use finite algebraic tests. There is no all-shape closed degree formula here.

### Stretched weights and the exceptional groups

Increasing rank with a fixed pattern is different from moving out in a fixed chamber. Put \(\rho=\tfrac12\sum_{\alpha>0}\alpha\) and take
\[
                     \lambda=m(\nu+\rho)-\rho,\qquad m\ge2 .
\]
Here \(m\) is a stretch parameter local to this paragraph. There is also a two-length version using dual labels and a lacing multiplier on short roots. The Weyl numerator then splits the analysis into strings and a powered input. [Smooth residual faces](STRETCHED_VERTEX_SEPARATION.md), a [Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md) and [cubic separation](STRETCHED_CUBIC_SEPARATION.md) give successively stronger sufficient conditions to exclude every other fold. The separate determinant requirement must still be met to deduce the group from this one branch.

In particular for \(\nu=\omega_i\), the [exceptional proof](STRETCHED_EXCEPTIONAL_SEPARATION.md) and its extensions give **symmetric permutations of deck orbits** and one general fold modulo deck for all the following stretches.

* F4, every node, ordinary and dual.
* E6 and E7, every node, ordinary.
* E8, every node, ordinary. See [node seven](STRETCHED_E8_SEVEN.md), [cubic boundaries](STRETCHED_E8_CUBICS.md), [spin boundaries](STRETCHED_E8_SPIN_FACES.md) and [node five](STRETCHED_E8_FIVE.md).

The more intricate boundary arguments are particularly suitable for further scrutiny. These results are about stretched weights, which have strictly positive labels. They do not assert the same theorem for every original \(\omega_i\) in E. The [independent checks](STRETCHED_SEPARATION_AUDIT.md) include a second computation of the node-five jets. Corresponding classical results include [stretched rows](STRETCHED_ROW_DETERMINANT.md), [type A columns](STRETCHED_A_COLUMN_DETERMINANT.md), [signed columns](STRETCHED_COLUMN_NODES.md) and [double-bond determinants](STRETCHED_BC_DETERMINANT.md).

For **arbitrary** fixed seed \(\nu\), a [single resolution](STRETCH_QUASIPOLYNOMIAL.md) gives every degree and oriented wall sum throughout the ordinary stretch family, including the [order-zero boundary](STRETCH_ALL_LEVELS.md). The actual degree is eventually quasi-polynomial of exact degree equal to rank. The leading coefficient is the gradient degree of the fixed Weyl alternant. In E6 the eventual joint total test has period dividing six. The [uniform congruence](STRETCH_UNIFORM_CONGRUENCE.md) eliminates every total already at each multiple of six, independently of the seed. The [odd family](E6_ODD_STRETCH.md) shows why the parity matters.

### Two reasons to keep the levels and the base explicit

First, a product relation for the adjoint representation does not justify imposing zero total on every other representation. For example [the product-character transfer theorem](RHO_TRANSFER.md) gives nontrivial translation totals in paired A and odd D families, invisible on the effective inverse.

Second, forgetting a marking can change even a central translation sign. For tensor weights of type B the [binary restriction formula](B_TENSOR_BINARY_RETURN.md) reduces the return test to a character calculation. There is an explicit [negative example and infinite families](B_TENSOR_NEGATIVE_RETURN.md). In \(\operatorname{Spin}_{33}\) take vector coordinates
\[
 (25,25,24,24,20,20,19,19,6,6,5,5,1,1,0,0).
\]
An independent evaluation of the full confluent Weyl character gives 5,005 constant binary restrictions in the test. The sign is negative. This certifies enlargement on the Spin lift without needing the full effective group for that example.

## A single conjecture to organize the remaining work

**Proposed permutation conjecture.** In rank at least three, apart from the independent vector quadratics and their identifications, let \(D,p\) be the deck group and number of its free orbits on the simply connected inverse as above. For every nonzero dominant integral highest weight, the ordered inverse group contains
\[
                   \ker(D^p\to D_{\rm ab})\rtimes S_p .
\]
Equivalently, every permutation of positions and every lift with trivial total should occur independently. If true, only the already described total-shift subgroup would be needed to recover the full group, including changes of base. This conjecture allows a nonzero total, as actual examples require. It neither asserts that a single local meridian realizes a transposition nor requires a unique branch component. No general proof is known here.

One decisive counterexample would be an additional invariant partition on deck orbits. Another would be a character whose entire ordered orbit discriminant is a square despite having at least two positions. Conversely, proving a unique fold modulo deck over a branch is useful only together with an argument propagating such exchanges through the full inverse set. The proof guide separates these requirements because different representations admit different routes to them.

## What is still open and where to resume

1. **Propagate symmetric actions on chamber walls.** For
   [type A intervals](A_WALL_INTERVAL_GUIDE.md) the outstanding
   uniform sign step starts at four odd labels. A two-cluster
   initial form can already have degree six. Seek a bound
   on actual moving inverses at such contacts. For other
   supports the [finite-exception theorem](FINITE_EXCEPTION_MONODROMY.md)
   and [wall extension](INDEPENDENT_ZERO_SINGLE_FOLD.md)
   provide methods for obtaining a transposition. Connectivity
   of its conjugates is a separate obligation.
2. **Reduce the lift calculations.** Give a short rule for joint deck totals in classical types on each base. In type A the [one-letter theorem](A_STRICT_LIFTS.md) already reduces the calculation for strict weights to selected coefficients and a reflection evaluation.
3. **Turn the E6 total test into a short rule in the labels.** We now know both possible outcomes in infinite families and can compute the subgroup for arbitrary input. The 27-height rule already does this on the shifted three-sublattice. A general short classification would avoid the large boundary or matrix calculations. The same question makes sense simultaneously for several weights.
4. **Count actual folds.** In fixed type only finitely many strictly dominant weights can fail the single-packet prediction. No useful cutoff or counterexample is known here. Either an effective small bound or an argument excluding simultaneous folds even there would strengthen the geometry.
5. **Compute degree more directly.** General elimination, Euler and weight matrix tests terminate. The [degree deficit](DEGREE_DEFICIT.md) and [forced facet inertia](STRETCH_FACET_INERTIA.md) quantify two kinds of loss. A practical closed degree rule without large matrices or a resolution would go further. Arithmetic specialization and the minimum over all equivariant rational maps are separate problems.
