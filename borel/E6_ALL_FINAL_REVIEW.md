# Final audit of the E6 packet classification

## Scope and conclusion

I found no gap in the deductions of
[the classification](E6_ALL_CLASSIFICATION.md), §§3–4, from
the cited determinant, leading-branch, sign, and group inputs.
This audit concerns geometric inverse monodromy for the original
irreducible representations of a simply connected E6 in
characteristic zero. It does not assume an individual global
meridian consisting of one transposition, nor does it prove
that stronger assertion for arbitrary weights.

I checked the support partition, the leading charts and passage
to actual labels, the ramification index used in adjunction,
the group-size inequalities, and the sign and lift arguments.
I also checked the statements and hypotheses used from the
[ray](WALL_DET_END_ALTERNATING.md),
[internal ray](WALL_DET_INTERNAL_ALTERNATING.md),
[simple vertex](WALL_FACE_SIEVE.md),
[mixed vertex](E6_ALL_VERTEX.md), and
[width](E6_ALL_SIEVE.md) proofs. Those proofs and their
component calculations remain dependencies. This is not a new
derivation of all the edge exclusions, an independent execution
of every width certificate, or an audit of the published
classifications of finite doubly transitive groups and varieties
of minimal degree.

## 1. Supports and numerical bounds

I separately enumerated the subsets of the diagram with edges
\(13,34,45,56,24\). After the six singleton supports, delete
each support whose inactive components are chains singly
attached at an end to distinct active nodes, including the
empty inactive diagram. This removes twelve more supports.
On the 45 remaining ones the counts of marked active positions
in the four rows of §3B are \(100,27,6,3\). The last two rows
really consist of \(134,1346,12346\) at 1 with their opposites,
and \(13,56,24\) at \(1,6,2\), respectively. In the last row
the [pencil proposition](E6_ALL_OUTER.md) needs the
[actual layer reduction](E6_ALL_EDGES_REVIEW.md), §5.
The active edge exclusions are stronger than the input of
the main width sieve. For a mixed support each end deletion
leaves an active node in the connected remainder. Hence both
exposed end faces of the weight hull \(P_\lambda\) supply six
independent exponent vectors at nonzero height. Positive squared
minors give the full width \(6w_u(P_\lambda)\) for the determinant
in those directions. Widths add, so equality at the threshold
\(5w_u(P_\lambda)\) already contradicts strict interior containment.

For the small-label step I enumerated the positive Dynkin labels
of sum at most five on those supports and retained integral
simple-root coordinates. There are 123 inputs without imposing
primitivity. On defining arms the linear lower bound is
\(\sum_i A_i+\sum_h A_h^*-\sum_{i\in I_1}A_i\)
in the notation of [the packet proof](E6_ALL_BRANCH.md), §2.
The last sum counts an active node only once even if several
singleton attachments occur. On the other eight diagrams and
their opposites use \(4\sum_i A_i\) over active nodes.
The minimum is 16. The smallest ratio
\[
       \frac{7\cdot2^{t_0(m_*-1)-5}}{2200\|\nu\|^6}
\]
is greater than \(3.25\), attained at the unit labels on
\(123\) and its opposite. In the volume calculation,
\(q=[M:Q]\), \(M\) has covolume \(\sqrt3/q\),
and \(\lambda=g\nu/q\). Thus the six-ball bound has constant
\(120\pi^3/(\sqrt3 q^5)<2200\) after extracting
\(g^6\|\nu\|^6\). For label sum \(s\ge6\), the lower bound
\(m_*\ge20s/3\) used there suffices starting at six since
\(\|\nu\|^2\le6s^2\). Increasing \(g\) gives at least
\(2^{15}\) per step against a factor at most \(2^6\).

## 2. Actual labels, orbitals and adjunction

The primitive vector is taken in \(Q\). Fixing the leading
coefficient of \(t^\lambda\) selects the effective lift of
a solution in root coordinates. Hence the \(g\) positive
radial slices do not have an additional central multiplicity.
The opposite chart occurs exactly for self-duality, forcing
central class zero in E6. It then has the opposite radial
sign and gives another \(g\) slices. In the defining-arm
argument generic variation of critical levels uses homogeneity
in the masses and the angular target together. In the
reciprocal-mass argument the logarithmic differential identity
(7) controls the second point *before* taking a finite limit.
The separate [balanced 16 check](E6_ALL_GLOBAL_REVIEW.md)
uses the D5 weight lattice and the fourth-power change of
radial level, consistent with this count.

The leading transpositions separated across slices generate
independent symmetric groups on the selected subsets by
[conical inertia](CONICAL_INERTIA_THEOREM.md). The local
section over zero is needed for that implication. Simultaneously
continuing finitely many paths at small nonzero scale supplies
an action on actual subsets as required by the
[configuration argument](REGULAR_ALTERNATING_THEOREM.md).
It allows arbitrary action on the other sheets.

For the second use of those charts the nonselected **log
residues** vanish. With six-forms, one proper scaling-invariant
relation on the leading units suffices. The potential extra
monomial-face case has some active cost below one. The first
projected correction omits a coordinate unless every active cost
is that minimum and every inactive one zero, contrary to the
prescribed vertex height. It therefore gives the needed relation.
At the selected fold the residue difference is a nonzero
multiple of \(e_i-e_j\). Both an orbital matrix and its transpose
preserve this line by the scalar log-trace identities. Thus the
projector \((e_i-e_j)(e_i-e_j)^t/2\) commutes with each matrix.
The graph swap preserves every ordered-pair orbit.

For the resulting component partition the graph is invariant
under monodromy and under Weyl transport, which can permute
the orbitals. Consequently the component field is Weyl stable.
An actual inertia generator taking \(i\) to \(j\) in the
deformed degree-two neighborhood fixes their component, even if
it permutes other components. Its orbit lengths on this point
and component are two and one. This gives index **two over
the component field** on the corresponding prime. The simple
initial and the full-dimensional branch deformation identify
the required prime. Transport by the isogeny kernel with scalar
base return and by Weyl elements preserves the argument.
If the graph were disconnected, [adjunction](WALL_ADJUNCTION.md)
would put a translate of this prime hull strictly inside
\(5P_\lambda\), contradicting the end width. Connectivity
therefore forces two orbitals. The doubly transitive list can
now be used with the actual subset bound. In particular \(m\ge16\)
excludes the small isolated actions by the order divisor 13,
and the stabilizer of a selected label still induces a nonsolvable
group on its companions, excluding solvable point stabilizers.

## 3. Signs, lifts and the marked target

For the [ordinary sign rows](WALL_E6_JOINT.md) I checked the
specialization to the **chosen** smooth image germ with
ramification weights \(e-1\), the real and compact boundary
tests, the parallel-edge valuation exclusions, and the use
of trace normalization when comparing tied vertices. Oddness
does not follow from uniqueness of a point of a reduced special
fiber. The weighted cycle and the local degree one of the
critical section at an ordinary fold supply the parity step.
In particular the order-two [D5 edge bound](E6_AXIS_SESSION.md)
applies to arbitrary ordinary labels. For the deformed order-eight
pin, the angular and mixed entries give \(q\le r<2/3\) before
using the radial expansion. At resonance \(7q=h\) this leaves
only \(h=1,3\). The parity of \(3L\) rules out the remaining
equality. For the last three entries one may use the conic
and compact-circle rows of [the joint proof](E6_ALL_JOINT.md),
§§5–6. Both orientations of a distinct dual pair must be kept.
The triangular signs imply the full product of symmetric
packet groups by successive Goursat comparisons.

Cubing a lifted star transposition kills rotations on every
stationary packet and gives an involution on the exchanged pair.
The resulting choices of origins are simultaneous across entries.
A nonconstant shift now yields an isolated pair difference by
a pure swap. In the remaining hypothetical constant-shift case
the point stabilizer in \(S_p\times C_3\) lies in \(S_p\),
so the unique cyclic cubic subfield lies in the actual inverse
field. The eigenfunction argument uses étaleness at the identity
only to remove every affine divisor of its cube through zero.
Normality then makes the adjusted eigenfunction a unit on the
whole zero fiber. The Coxeter isogeny gives a point there where
the Weyl ratio is simultaneously one and a primitive cube root.
This argument works also for \(3\mid p\).

Finally the product of the values of \(t^{\omega_1}\) at one
lift per packet detects the total, since \(3\omega_1\in Q\)
and the chosen central generator acts by a primitive cube root.
Kummer relations in the common ordered base therefore give
exactly the column space in §2 of the classification. On passing
to the quotient, the central translations commute with Weyl
transport and the extra total modulo that space factors through
a group generated by involutions. It vanishes. Over a regular
semisimple Lie target equivariance puts every inverse in its
centralizing torus. The generic orbit over the adjoint quotient
is geometrically integral, so no geometric group is lost there.

## 4. Local replay

I reran the following existing checks from the borel directory.
All passed. They supplement the arguments above.

~~~sh
python -B tools/check_e6_all_joint.py
python -B tools/check_wall_e6_joint.py
python -B tools/check_e6_all_branch.py
python -B tools/check_e6_all_branch_review.py
python -B tools/check_e6_axis_session.py
~~~
