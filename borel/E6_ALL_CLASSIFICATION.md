# Inverse monodromy for every irreducible representation of E6

## 1. The answer on the actual inverses

Let \(G\) be the simply connected complex group of type E6. Choose
a maximal torus \(T\), with weight lattice \(P\), root lattice \(Q\)
and Weyl group \(W\). The edges in Bourbaki order are \(13,34,45,56,24\).
Let \(\lambda=\sum_{i=1}^6 d_i\omega_i\) with \(d_i\ge0\) integers,
not all zero. Use the irreducible module \(V_\lambda\). Its map
\(\theta_\lambda:G\to\mathfrak g\) is defined by trace projection:
\[
 B_\lambda(\theta_\lambda(g),X)
  =\operatorname{tr}(\rho_\lambda(g)\,d\rho_\lambda(X)),\qquad
 B_\lambda(X,Y)=\operatorname{tr}(d\rho_\lambda(X)d\rho_\lambda(Y)).
\]
Over the Cartan \(V=\mathfrak t\), its torus equation is
\[
               B_\lambda(h,-)
                  =\sum_\mu m_\mu\,t^\mu\mu
                  =D\chi_\lambda(t).
\]
Here \(m_\mu\) are weight multiplicities and \(D\) denotes logarithmic
differentiation. This is the construction of
[Kostant–Michor, §§2–3](https://arxiv.org/pdf/math/0109066)
in [Rogers's coordinates, Theorem 1](https://arxiv.org/pdf/1701.01538).
The inverse question concerns the permutation of geometric points
over a general target by analytic continuation. Equivalently take
the Galois group of the normal closure over the complex function
field of the target in its action on embeddings.

Put \(M=Q+\mathbb Z\lambda\), \(T_M=\operatorname{Hom}(M,\mathbb C^*)\).
The torus equation defines a map \(F_\lambda:T_M\to V\).
It is generically finite and dominant, since its differential at
the identity in the trace identification is the identity. Its degree
\(p_\lambda\) is the number of **packets**. A packet is the set of
all lifts of one inverse to \(T\). Write
\[
         c_\lambda=d_1-d_3+d_5-d_6\bmod 3 .
\]
Indeed \(P/Q\) has order three, and this formula gives the central
class in units of \(\omega_1\). Every simple root occurs as a
difference of weights since the Lie action is injective. Hence the
weights generate precisely \(M\).

**Theorem (project deduction).** There is **no highest-weight
cutoff**. On the ordered Cartan, on \(T/W\to V/W\), and on
\(G\to\mathfrak g\), the geometric group on the actual inverse
points is as follows. Write \(p=p_\lambda\) and \(C=\mathbb Z/3\).

| Condition | Number of points | Group in the indicated action |
|---|---:|---|
| \(c_\lambda\ne0\) | \(p\) | \(S_p\) |
| \(c_\lambda=0\), total zero | \(3p\) | \(\ker(C^p\xrightarrow{\sum}C)\rtimes S_p\) |
| \(c_\lambda=0\), total unrestricted | \(3p\) | \(C^p\rtimes S_p\) |

In the last two rows identify the center with \(C\) by making
\(1\) act by \(\exp(2\pi i/3)\) on \(V_{\omega_1}\). In each packet
choose an origin. The entries of a vector in \(C^p\) add to the
individual cyclic coordinates, and \(S_p\) permutes the packets.
The choices of origins do not affect the total. The full deck group
is precisely the translation kernel of \(T\to T_M\). In fact the
centralizer of either displayed triple action first has to preserve
each packet by its distinct stabilizer under the sum-zero subgroup,
then commute with the rotations there, then use the same translation
everywhere by the symmetric group. On singletons the centralizer is
trivial. We have \(p\ge27\) by the facet bound below.

**Lists.** For any finite list first identify repetitions of the
same weight. The packet permutations of distinct weights are
independent, including for two distinct duals. For triple entries
\(i\in J\), the entire joint group is
\[
 \left\{((a_i)_i,(\sigma_i)_i):
   \sigma_i\in S_{p_i},\quad a_i\in C^{p_i}\ (i\in J),\quad
                 \big(\textstyle\sum_j a_{ij}\big)_{i\in J}\in B
 \right\} ,
\]
with the indicated semidirect product law. The same theorem holds
on all three bases. For a list on a quotient use **one common**
Weyl marking of the target.

## 2. A finite decision from the labels

The numbers and the subspace \(B\) do not require first computing
a monodromy group. Use the Weyl character formula and work with
the six independent coordinates of \(h\) as indeterminates in
\(K=\mathbb C(V)\). In any lattice basis of \(M\) form
\[
  \mathcal A_\lambda =
       K[M]/\big(D\chi_\lambda-B_\lambda(h,-)\big).
\]
Here the ideal uses all six components. It is a field, by generic
localization of the domain \(\mathbb C[M]\) and generic finiteness.
Then \(p_\lambda=\dim_K\mathcal A_\lambda\). This can be computed
by an ordinary polynomial quotient with a variable inverting the
product of the six letters. It is important to work on the actual
torus. Counting the full polytope volume instead fails, for example,
for the adjoint.

In each triple entry find the determinant \(R_i\) of multiplication
by the Laurent monomial \(t^{3\omega_1}\) on that finite-dimensional
space. In simple roots \(3\omega_1=(4,3,5,6,4,2)\). For each affine
prime divisor \(H\) occurring in any numerator or denominator form
the column \((\operatorname{ord}_H R_i\bmod 3)_{i\in J}\), using zeros
for missing factors. **Take the span of the columns over \(\mathbb F_3\).**
That is \(B\). For one entry a nonzero column selects the full
wreath product. There is no unknown scalar or genericity test in
this rule. The possible divisors are rational linear hyperplanes
through zero by [the residue theorem](GENERAL_ROTATION_FORMULA.md).

One can also use the [integer moment matrices](WEIGHT_MOMENT_ROTATIONS.md)
with the following wall conventions. The first two sections already
apply to all weights. For the monomial test in §3 use the normalized
volume of the hull with \(3\omega_1\) adjoined if necessary, and
use its maximum over the list for the line parameter bound. This
also bounds the hull volumes with any \(w(3\omega_1)\) adjoined by
symmetry. The remaining univariate gcd test is unchanged. These
are exact algorithms. Their cost can be large.

For a self-dual weight the total is zero. Dual entries have opposite
totals since \(F_{\lambda^*}(t)=-F_\lambda(t^{-1})\) and every
contributing hyperplane is homogeneous. Both individual total cases
occur. The adjoint gives \(p=918\) and total zero by
[the adjoint calculation](E6_ARITHMETIC_MONODROMY.md). The family
\((m-1)\rho+m(4\omega_1+\omega_3)\), \(m\ge2,\ m\equiv2\bmod3\),
has full total by [the separate oriented count](E6_TOTAL_SESSION.md).
For the 27 the degree is 1080 with singleton packets by
[the minuscule calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md).
No universal shortcut depending only on central character is possible.

For a second elimination procedure, including a test for genuine
single-swap branch inertia, see [the cycle determinant](E6_ALL_CYCLE.md).
For the sharp two smallest packet degrees and the reversal on
the simply connected group see [the face bound](E6_ALL_MINIMUM.md)
and [the second proof, §7](E6_ALL_GROWTH_REVIEW.md). Only the
minuscule pair attains 1080 actual points. The adjoint alone
comes next at 2754.

## 3. How the finite exceptions disappear

It suffices to prove that each individual ordered action on packets
contains \(A_p\), by §4. Use \(F=D\chi_\lambda\) for an individual
map after the trace change of frame. For the six one-node supports
apply the [end-ray](WALL_DET_END_ALTERNATING.md) and
[internal-ray](WALL_DET_INTERNAL_ALTERNATING.md) theorems. Twelve
more supports have a simple tangent basis at a vertex. Apply the
[simple-vertex proof](WALL_FACE_SIEVE.md), including the
[strict result](STRICT_EXCEPTIONAL_MONODROMY.md). The following
steps handle the other 45 mixed supports, 27 modulo opposition.
They replace the size-dependent part of
[the earlier E6 argument](WALL_FIELD_E6_COMPLETE.md).

**A. One prime through the leading fold.** Scale the simple
lowering letters at active nodes by \(\epsilon\) and leave the
other letters unchanged. Let \(\ell\) be the indicator of the
active nodes, \(U=\sum_{\gamma>0,\,\ell(\gamma)=1} z^\gamma\)
in the scaled letters. After removing its highest monomial the
character starts \(1+\epsilon U\). The first determinant is,
up to a scalar, \(\det(D^2 U|_{\ker\lambda})\).
The [vertex theorem](E6_ALL_VERTEX.md) identifies a simple
geometrically irreducible factor \(K_0\), and the corresponding
prime \(K_1\) of the full log Hessian determinant \(J_\lambda\).
The prime is Weyl stable up to a Laurent unit. It receives
the shared linear sums of the first layer as well. The remaining
product \(A=J_\lambda/K_1\), with multiplicities, can be translated
and scaled to have constant term one in the lowering letters.
Its hull is a Weyl orbit hull up to translation. The vertex theorem
bounds its inactive labels and specifies the inactive edges.
See also [the independent vertex reconstruction](E6_ALL_VERTEX_REVIEW.md).

**B. Control the size of the remaining ramification.** At every
active position the complementary edge polynomial has only the
possible root \(-1\). We give the precise division of work because
long labels and collisions of several costs are the main obstacles.
The [two-scale calculation](E6_ALL_EDGES.md) with its
[independent check](E6_ALL_EDGES_REVIEW.md) first removes the
curvature roots and the shorter string, apart from \(-1\).
For nonreal zeros of the full string the pointed supports
are partitioned as follows, counting both diagram orientations.

| Type of active node | Number | Argument |
|---|---:|---|
| Has an inactive neighbor | 100 | [Enlarge the retained face](E6_ALL_TOUCH.md) |
| All neighbors active, one of those next to an inactive node, at least three active nodes | 27 | [Free-node proof](E6_ALL_FREE.md) |
| Two consecutive free nodes with the first at the end of the long arm | 6 | [Propagation through the second node](E6_ALL_BRIDGE.md) |
| Two active nodes only, with the marked one free | 3 | [Angular pencil](E6_ALL_OUTER.md) and [reduction, §5](E6_ALL_EDGES_REVIEW.md) |

In the third row the relevant orientations are \(134,1346,12346\)
at 1 and their reflections. In the last they are \(13\) at 1,
\(56\) at 6 and \(24\) at 2. The separate
[full-character checks](E6_ALL_BRANCH_TOUCH.md) test the first
and third rows. All four proofs are uniform in the positive labels.

Now put \(P_\lambda=\operatorname{conv}(W\lambda)\).
For each end coweight \(u\), \(w_u(J_\lambda)=6w_u(P_\lambda)\).
Indeed the retained facet spans affinely and has nonzero height
on both sides. Cauchy–Binet and positivity give the extremes. If
\(w_u(K_1)<5w_u(P_\lambda)\) at all ends, the labels of \(A\)
would have to exceed those of \(\lambda\) after pairing with both
\((2,2,3,4,3,2)\) and \((1,2,2,3,2,1)\). Bounded edge powers turn
these two requirements into a finite search by positivity. On
each connected face of rank at most four, affine moments of
the retained character and first layers of its attachments give
necessary divisibilities. No assignment survives. The
[main certificate](E6_ALL_SIEVE.md) even permits certain extra
nonreal edge orders. An [independent proof of the bound](E6_ALL_SIEVE_REVIEW.md)
uses the actual edge conclusion and a different computation of
characters and divisibility. Thus at some end
\[
                        w_u(K_1)\ge 5 w_u(P_\lambda).
\]

**C. From the leading inverse problem to actual packet pairs.**
Use the [packet proof](E6_ALL_BRANCH.md), with an
[independent review](E6_ALL_BRANCH_REVIEW.md).
In the scaled target \(\epsilon^{-H}(\lambda-\epsilon Y)\),
\(H=\ell(\lambda)\), take the first equation in the radial
direction, then divide the complementary equations by
\(\epsilon\). The resulting maps on connected radial slices are
the gradients of \(U\) projected modulo \(\lambda\).
All nonconical critical values on these slices have a single
ordinary fold at a general point, even among different slices.
This uses one-variable critical levels for defining arms and a
specialization of the reciprocal-mass fold for the other attachments.
The latter keeps potential escaping competitors by the differential
identity in §3 of the packet proof. The equal two-end case on
\(16\) uses the D5 half-spin configuration.

The vertex input required there is precisely the one in A. Among
the eight rows with nondefining attachments, \(125\) has the only
additional factor. Its vanishing forces both attached masses at
2 and 5 to be zero and hence a homogeneous linear condition on
the projected target. In the defining cases vanishing angular
factors and sums of masses are checked separately in the scalar
coordinates. Thus the nonconical leading folds mark \(K_0\).
Their local ramification persists on \(K_1\) by simplicity.
Other actual inverses can have different growth. In particular
a full meridian might move other labels.

Join two packet labels when their single swap preserves every
orbit of the actual monodromy group on ordered pairs. A residue
of the invariant logarithmic top form identifies the leading
fold pair as such an edge. The reason is that the orbital
matrices act scalarly on the column of inverse top forms. Only
the selected leading labels survive in its scaling residue.
Near the leading fold two entries have opposite simple square-root
singularities. Isolating their difference shows that every
orbital matrix and its transpose preserve this line, hence
commute with the swap. This reasoning applies to the same two
labels at the actual fold. It does not identify that swap with
the complete local monodromy.

The components of this graph are a Weyl-stable block system.
For a disconnected graph the corresponding field would be
strictly larger than the target field. The prime \(K_1\) has
index two over this intermediate field since its fold pair is
internal to a block. The [adjunction theorem](WALL_ADJUNCTION.md)
would therefore put a translate of the Newton polytope of \(K_1\)
strictly inside \(5P_\lambda\), contradicting B. The graph is
connected. Its swaps generate the symmetric group preserving
every orbital, proving double transitivity of the original action.

**D. From pairs to the alternating group.** The leading slices
simultaneously give independent full symmetric actions on actual
subsets, with no assertion of pointwise fixation outside their
union. If there are \(b\) slices of size \(m\), then \(m\ge16\).
The configuration bound in §6 of the packet proof excludes every
remaining finite doubly transitive alternative to alternating
containment. For the growing families it gives the incompatible
bounds
\[
        7\cdot 2^{b(m-1)-5}\le p_\lambda
           \le 6!\operatorname{vol}_M(P_\lambda)
           < 2200\,g^6\|\nu\|^6,\qquad
        \nu=[M:Q]\lambda/g
\]
where \(g\) is chosen so that \(\nu\) is primitive in \(Q\).
The contradiction uses the explicit lower bounds for \(m\) in
terms of \(\nu\), including the finite small-label check there.
This proves the required individual alternating containment.
It is here that the proof uses the published finite-group
classification cited in [the configuration argument](REGULAR_ALTERNATING_THEOREM.md).

## 4. Signs, lifts and the return to the group

For the simultaneous statement retain the trace normalization.
The [independent signs theorem](WALL_E6_JOINT.md) constructs
nonconical meridians whose packet signs form a triangular matrix
over \(\mathbb F_2\) with diagonal ones. Consequently all individual
groups are symmetric and there is no packet correlation by Goursat's
lemma. Every packet count is at least 27. A facet of the orbit
polytope gives an étale inverse of its face gradient over a general
direction by the positive second moment at the identity. It lifts
near infinity there. Distinct facets have distinct order vectors,
and the smallest E6 facet orbit has size 27.

The [joint proof](E6_ALL_JOINT.md) supplies another lift argument
and an alternative ending to the sign comparison. Cubing lifts of
star transpositions lets us choose origins with a pure independent
permutation subgroup. Nonconstant shifts give independent pair
differences by commutation. If the shifts in one triple entry
were all constant, a cyclic cubic subfield in its inverse field
would have an eigenfunction \(u\) with \(u^3=f(F_\lambda)\).
Étaleness at the identity permits making it a unit everywhere
over zero. Weyl stability forces \(u(wt)/u(t)=1\) on that fiber.
But for a Coxeter element \(w\), \(1-w\) has determinant three.
One can solve \(w(t)=zt\) for a central generator \(z\).
Then \(F_\lambda(t)\) is fixed by \(w\), hence zero, while
\(u(zt)/u(t)\) is a primitive cube root. This excludes constant
shifts as the only available ones. The full sum-zero subgroup
occurs independently in each triple entry.

Multiplying \(t^{\omega_1}\) over one lift per packet gives a cube
root of \(R_i\). Its change under continuation measures the total
shift. By Kummer theory and unique factorization the simultaneous
possibilities are exactly §2. The marking cannot add totals since
its group is generated by involutions. Nor can it add any other
permutation, since the centered action already commutes with the
central translations and is maximal under those totals.
For a regular semisimple target \(h\), each group inverse
centralizes \(h\) by equivariance, so after conjugation all
inverses lie on the marked torus. The ambiguity of conjugation
is precisely the Weyl marking, since that torus acts trivially
on the inverses. The generic orbit over the adjoint quotient is
geometrically integral, completing the passage to the Lie algebra.

### Two consequences for fields and simultaneous equations

These consequences use the original common trace-normalized
frame. All base fields here are the indicated complex function
fields. For a sublist \(I\) put \(L_I\) equal to the joint
splitting field on **actual** inverses, without adjoining the
marking, and \(\mathcal R_I\) equal to the span of the classes
of its triple norms modulo cubes. On the ordered target these
are the \(R_i\) of §2. On each other base take the Kummer
classes for the corresponding total characters. They restrict
to the same classes under marking in the quotient calculation,
since a group generated by involutions has no quotient of
order three. Pullback to the Lie algebra preserves these
relations by geometric integrality.

**Common splitting field.** For disjoint lists \(I,J\) of
distinct weights the intersection \(L_I\cap L_J\) is exactly
the Kummer extension for
\(\mathcal R_I\cap\mathcal R_J\). In particular two distinct
weights have either trivial intersection or just one common
cyclic cubic field. To see this, put \(a_i=1\) on singleton
entries and \(a_i=3^{p_i-1}\) on triples. Over the common
base \(K\) the group formula gives
\[
         [L_I:K]=3^{\dim\mathcal R_I}
                             \prod_{i\in I}a_i\,p_i! .
\]
The common Kummer field is contained in the intersection.
Computing the intersection degree by dividing the product
of degrees by \([L_{I\cup J}:K]\) gives exactly its degree.
This uses the Galois splitting fields. If both fields also
include the common Weyl marking, include that factor in
the intersection as well.

**Choosing individual solutions.** In each entry select
an ordered tuple of inverse points. Prescribe which positions
lie in the same packet, and within each such packet prescribe
the directed differences in \(C\). Assume a consistent pattern,
including distinct packets for different blocks. Let \(D\)
consist of the triple entries for which the tuple uses **all**
\(p_i\) packets. On the common finite étale open the number
of connected components of this space of choices is
\[
                      3^{|D|-\dim\operatorname{pr}_D B}.
\]
Indeed packet permutations act transitively on each prescribed
pattern of packet labels. Once these labels agree, the required
translation is specified at each occupied packet. A single
unused packet in an entry absorbs any discrepancy in its total.
In the completely occupied entries the sums of required
translations are fixed. Their class modulo
\(\operatorname{pr}_D B\) is the only obstruction to matching
two choices. All classes occur by changing one chosen packet
per complete entry. This counts monodromy orbits and hence
components, and each component is irreducible by smoothness.

In particular choosing **one actual solution per distinct
weight** gives a single irreducible cover. The corresponding
individual inverse fields are linearly disjoint as a family.
This remains true after adjoining all inverse points for any
disjoint list. Indeed the subgroup fixing that list still
contains all independent packet permutations and sum-zero
shifts on the chosen entries. Each chosen triple entry has
at least one unused packet. Thus even two distinct duals
sharing a cubic splitting subfield impose no dependence on
a choice of one inverse for each. These conclusions concern
the generic fibers. No assertion is made about extra components
of a fiber product over special target values.

## 5. Interpretation and limits

The trace projection, weight formula, representation theory,
classification of finite doubly transitive groups, and the
classification of varieties of minimal degree used in the
adjunction proof are external inputs. The inverse group theorem
here combines earlier project arguments with the new mixed-support
proofs. It is an internal mathematical result, without a publication
priority claim. See the [research record](E6_ALL_SESSION.md) for
the audit and computation inventory.

The classification does **not** require that the full critical
determinant be irreducible. It also does not prove that an actual
meridian of every map is a single packet transposition. That is
a stronger geometric question than membership of transpositions
in the global group. The [large-weight fold result](ALL_SUPPORT_SINGLE_FOLD.md)
retains its separate finite-exception qualification. The theorem
above concerns E6 and makes no all-wall assertion for E7 or E8.

The [asymptotic rigidity theorem](E6_ALL_RIGIDITY.md) controls
the remaining factors of the log Jacobian as labels grow. For
further results on branch degrees, target restrictions and
arithmetic, see the [guide](E6_ALL_GUIDE.md). For an audit
focused on the logical dependence of the group proof see
[the final review](E6_ALL_FINAL_REVIEW.md).
