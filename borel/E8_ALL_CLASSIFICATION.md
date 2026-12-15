# Inverse monodromy for every irreducible representation of E8

## Statement

Let \(G\) be the simply connected complex simple group of type
E8, \(T\) a maximal torus, \(V=\mathfrak t\) and \(W\) the Weyl
group. Its weight and root lattices coincide, \(X^*(T)=P=Q\).
Use squared root length two and Bourbaki diagram
\(13,34,45,56,67,78,24\). For every nonzero integral dominant
weight \(\lambda=\sum_i d_i\omega_i\), let \(\rho_\lambda\)
be the irreducible representation of highest weight \(\lambda\).
Define
\[
 \begin{split}
 B_\lambda(X,Y)&=\operatorname{tr}
         \big(d\rho_\lambda(X)d\rho_\lambda(Y)\big),\\
 B_\lambda(\theta_\lambda(g),X)
       &=\operatorname{tr}\big(\rho_\lambda(g)d\rho_\lambda(X)\big).
 \end{split}
\]
The map is dominant and generically finite since its
differential at 1 is the identity. Let \(N_\lambda\) denote its
generic degree. The geometric inverse group is the permutation
group obtained by continuing all inverse points along loops on
a dense finite étale target open. Equivalently it is the Galois
group of the normal closure acting on the embeddings of the
one-inverse field.

**Theorem (project deduction).** The geometric inverse group is
\[
                        \boxed{S_{N_\lambda}} .
\]
For every finite list of distinct weights the simultaneous
group over the **same** moving target is
\[
                        \boxed{\prod_\lambda S_{N_\lambda}} .
\]
These are the actions on the actual inverse points. They hold
over the ordered Cartan \(V\), the common quotient \(V/W\)
for the maps \(T/W\to V/W\), and the Lie algebra \(\mathfrak g\).
If a common Weyl marking is also recorded over the quotient,
its group \(W\) is an independent direct factor. The conclusion
covers all chamber walls without a finite exceptional set.

More generally use the same metric to identify \(V\) and \(V^*\)
and allow independent positive denominators \(c\) in the maps
\(D\chi_\lambda/c\). Index the product by **distinct pairs**
\((\lambda,c)\). Repetitions have the diagonal action. For
the original maps \(c\) is the trace scalar of the representation.

## 1. Determining the size

The [generalized Cayley map of Kostant–Michor, §§2–3](https://arxiv.org/pdf/math/0109066)
and [Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538) give
the forward construction and torus coordinates. Specifically,
\[
             D\chi_\lambda(t)=\sum_\mu m_\mu\,\mu\, t^\mu
                   = B_\lambda(\theta_\lambda(t),-),
 \qquad c_\lambda=\frac18\sum_\mu m_\mu(\mu,\mu).
\]
Use invariant proportionality and take the trace of the second
moment to get the displayed scalar. Over \(k=\mathbb C(V)\)
let \(h\) denote the generic target. There is an exact rule
from the labels, even when faces have singular zeros,
\[
     N_\lambda =
       \dim_k k[Q]/\big(D\chi_\lambda-B_\lambda(h,-)\big).
\]
The ideal uses all eight components. The algebra is a field,
the localization of the integral torus algebra at the generic
target. Compute the character by the Weyl formula, invert the
product of the eight simple-root letters and count standard
monomials over \(k\). This gives a terminating rule without a
claim that this computation is small. This dimension already counts
the inverses over the quotient, with no division by \(|W|\). The [minimum theorem](E8_ALL_MINIMUM.md)
gives \(N_\lambda\ge328\,320\), attained only by the adjoint
\(\omega_8\). In particular the smallest group here is
\(S_{328\,320}\). This extremum concerns the irreducible
trace projections, not minimization over rational maps.

## 2. All individual groups

There are 255 nonempty choices for the support
\(S=\{i:d_i>0\}\). Once a support is chosen its positive labels
are still unbounded. Here are the inputs and how their
quantifiers fit together.

| Supports | Count | Argument over \(V\) |
|---|---:|---|
| One node | 8 | [End](WALL_DET_END_ALTERNATING.md) and [internal](WALL_DET_INTERNAL_ALTERNATING.md) rays, with [wall review](WALL_E_REVIEW.md) |
| At least two nodes, simple tangent cone | 22 | [Simple-vertex theorem](WALL_FACE_SIEVE.md), including the open chamber |
| Remaining supports | 225 | Mixed argument below |

A simple cone here means that the primitive edges form a basis
of the root lattice. Each inactive component is then a chain
attached by one end to a single active node, with the attaching
active nodes distinct. In each of the first two rows the prior
results supply alternating containment on the ordered base.
There is no central quotient or twisted pairing to restore.
Inversion negates the output and E8 has trivial center.

For the last row put \(\Delta=\operatorname{conv}(W\lambda)\).
The [mixed-vertex theorem](E8_ALL_VERTEX.md) factors the first
active layer of the log-coordinate Jacobian
\(J=\det D^2\chi_\lambda\). One geometric prime of that initial
carries all the relevant nonconical branching of the leading
slices. It occurs simply, and a single Weyl-stable prime \(K\)
of \(J\) contains it in its initial. Up to a Laurent unit the
complement \(A=J/K\), with multiplicities, is polynomial in
the lowering letters with constant term one. Its coefficients
are rational by descent. Indeed the distinguished initial is
unique among the factors carrying a nonconical fold, a property
preserved by field automorphisms, and both the full determinant
and its normalization are rational.

For every active edge, [curvature and the shorter string](E8_ALL_EDGES.md)
leave only \(-1\) and nonreal zeros of \(1+x+\cdots+x^{d_i}\)
as possible zeros of the corresponding edge of \(A\).
The inactive bounds required in this step are supplied by the
vertex theorem. The [path argument](E8_ALL_PATH.md) excludes
the nonreal zeros using [the angular tests](E8_ALL_ANGLES.md)
and [the minuscule E6 calculation](E8_ALL_MINUSCULE.md).
These results verify the hypotheses of the [width bound](E8_ALL_SIEVE.md).
For at least one of the three end coweights \(u\) it gives
\[
                     w_u(\mathcal N(K))\ge 7w_u(\Delta).
\]
Here \(\mathcal N\) is the Newton polytope and \(w_u\) is
the difference between the largest and smallest pairing
with \(u\).

These are exactly the two inputs to the
[ordered monodromy argument](E8_ALL_BRANCH.md). In brief, the
leading slices on translated subtori have single critical
inverses over their general nonconical branch points. Their
transpositions persist as actions on selected subsets. A
logarithmic top-form comparison shows that the corresponding
individual swaps preserve every orbit on ordered pairs of
actual inverses. If their graph were disconnected, the induced
intermediate field and [adjunction](WALL_ADJUNCTION.md) would
place a translate of \(\mathcal N(K)\) in the interior of
\(7\Delta\), contradicting the width. Connectivity implies
double transitivity. The configuration bound from
[the finite group argument](REGULAR_ALTERNATING_THEOREM.md)
then gives alternating containment. This use of the published
classification of finite doubly transitive groups is described
in [the branch proof](E8_ALL_BRANCH.md), §6.

Finally [oddness for every E8 character](WALL_FOLD_E8_PARITY.md)
upgrades the group to symmetric. There is a second sign proof
below. Neither proof relies on an unsupported identification
of the local permutation on all sheets with a single swap.

## 3. One common target

The [all-weight sign theorem](E8_ALL_SIGNS.md) proves that
every tuple of signs occurs on a common good open. Its proof
orders the meridians by projected heights and separates the
end families. It uses the entire character when the first
quadratic comparison fails. This supplies more than individual
oddness.

Let \(M\) be the joint group for the distinct pairs. It projects
onto each symmetric group since shrinking the good open does
not decrease monodromy. Induct on the list. The projection
onto the first factors is their full product by induction.
If \(M\) is proper, Goursat gives a common nontrivial quotient
of that product and the final \(S_N\). Since \(N\ge5\) any
such quotient of \(S_N\) has a sign quotient. Composing on
both sides imposes equality between the last sign and a product
of preceding signs, contradicting independence. This proves
the direct product and hence linear disjointness of the generic
normal closures. Exact repetitions give the asserted diagonal
because their inverse sets are already canonically identified.

## 4. Returning to group inverses

For regular semisimple \(h\in V\), equivariance forces every
inverse \(g\) to centralize \(h\), hence to lie in \(T\).
Each Weyl orbit over the class of \(h\) has exactly one such
representative over that marking since \(W_h=1\). This
identifies the ordered and quotient inverse sets after marking.
The quotient group contains the ordered product and preserves
each inverse set, so already equals the product. With a marking
adjoined its kernel over \(W\) induces the entire product, and
the combined image in the product with \(W\) is therefore full.

Diagonalization gives the same identification over the regular
semisimple Lie base. The ambiguity of conjugating by a centralizer
torus acts trivially on these inverses. The generic fiber of
\(\mathfrak g\to V/W\) is geometrically integral, being a
regular semisimple orbit after algebraic closure. Thus base
extension to the Lie function field preserves the generic
splitting groups. This recovers the degree comparison of
Kostant–Michor and also identifies the actual permutation actions.

## 5. Consequences and limits

* The generic deck group is trivial. The point stabilizer in
  \(S_N\) fixes just its own label. It is maximal, so the
  field generated by one inverse has no proper intermediate
  extension over the target field.
* In characteristic zero, whenever the indicated maps and
  individual targets are defined over the ground field, the
  arithmetic generic group on the inverse points is the same
  product. It contains the geometric group and is contained in
  that product. This statement requires the individual maps to
  be defined over the field, and concerns the generic fiber.
* Group equality alone does not say that a specified branch
  meridian exchanges only two sheets. The [earlier asymptotic
  theorem](ALL_SUPPORT_SINGLE_FOLD.md) gives this outside an
  unspecified finite set of weights. The local count for
  arbitrary weights remains a separate question. The
  [highest-root ray](E8_ALL_ROOT_RAY.md) and
  [the 3875](E8_ALL_3875.md) do satisfy this stronger
  assertion. Special numerical targets can have a smaller
  arithmetic group.
* The [complex-scale theorem](E8_ALL_COMPLEX.md) also gives
  independence for arbitrary nonzero complex normalizations
  when the weights are distinct. Repeated weights have extra
  qualifications in that setting.

The [session record](E8_ALL_SESSION.md) distinguishes earlier
inputs, calculations and new deductions. These are internal
mathematical proofs and computational certificates without a
claim of publication, external verification or priority.
