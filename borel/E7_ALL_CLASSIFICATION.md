# Inverse monodromy for every irreducible representation of E7

## 1. Question and result

Let \(G\) be the simply connected complex group of type E7, \(T\)
a maximal torus, \(V=\mathfrak t\), \(P=X^*(T)\), \(Q\) its root
lattice and \(W\) its Weyl group. Use Bourbaki edges \(13,34,45,56,67,24\).
For any dominant integral weight \(\lambda=\sum d_i\omega_i\ne0\)
let \(\rho_\lambda\) denote the irreducible representation of
highest weight \(\lambda\). Consider the morphism
\(\theta_\lambda:G\longrightarrow\mathfrak g\) given by
\[
 B_\lambda(\theta_\lambda(g),X)
   =\operatorname{tr}(\rho_\lambda(g)d\rho_\lambda(X)),\qquad
 B_\lambda(X,Y)=\operatorname{tr}(d\rho_\lambda(X)d\rho_\lambda(Y)).
\]
Its differential at 1 is the identity. We ask how the finite
set of inverses of a general target is permuted when the target
varies around loops in a dense open over which the map is finite
étale. Equivalently we seek the Galois group of the normal
closure as a permutation group on the embeddings.

The trace construction and reduction to the torus are those of
[Kostant–Michor, §§2–3](https://arxiv.org/pdf/math/0109066).
On the torus the equation in
[Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538) is
\[
             B_\lambda(h,-)=D\chi_\lambda(t)
                         =\sum_\mu m_\mu\,t^\mu\mu .
\]
Here \(D\) is logarithmic differentiation and \(m_\mu\) is the
weight multiplicity. We use this common trace normalization when
comparing representations over the same \(h\).

Let \(N_\lambda=2p_\lambda\) be the actual degree and let \(z\)
be the nontrivial central element. The pairing on the inverse
points depends only on
\[
                         c=d_2+d_5+d_7\bmod 2 .
\]
Indeed the displayed functional on Dynkin labels kills every
Cartan column and is onto, and \(\det C=2\). The Weyl group
contains \(-1\), so \(D\chi_\lambda(t^{-1})=-D\chi_\lambda(t)\).
Central translation acts on the output by \((-1)^c\).
This proves the following rules, including for the full map
by density and conjugation.

| \(c\) | Involution on the actual inverses | Meaning of a packet |
|---|---|---|
| 0 | \(g\mapsto zg\) | the two lifts of one inverse on the adjoint group |
| 1 | \(g\mapsto zg^{-1}\) | the two inverses exchanged by twisted inversion |

Both involutions act freely on a generic fiber. In particular the
second pairing persists even for a faithful representation.

**Classification (project deduction).** For every such weight, put
\(p=p_\lambda\) and choose an origin in each two-point packet.
The geometric monodromy on the **actual** \(2p\) points is
\[
 \boxed{\quad H_p=V_p\rtimes S_p,\qquad
       V_p=\{a\in\mathbb F_2^p:\ \textstyle\sum_i a_i=0\}.\quad}
\]
The notation \(V_p\) here denotes the indicated vector group.
This is the even signed permutation group \(W(D_p)\) in its
action on the positive and negative coordinate vectors. Every
permutation of the pairs occurs, and independently one can
reverse any even number of pairs. The parity does not depend on
the choices of origins. The packet count \(p\) is itself even.

For every finite list of **distinct** weights the group is the
full direct product of the indicated groups. Repetitions give
the diagonal action on the repeated copies. These statements
hold on the ordered base \(V\), the quotient \(T/W\to V/W\)
using one common Weyl marking for the list, and the Lie base
\(\mathfrak g\). If the marking itself is retained over the
quotient its group \(W\) is an independent factor.

The proof uses the finite doubly transitive classification in
the form specified in [the branch argument](E7_ALL_BRANCH.md), §6.
The conclusion about inverse monodromy is a deduction in these
notes. The published forward formulas alone do not imply it.

## 2. A decision from the highest weight

Put \(M=Q+\mathbb Z\lambda,\ q=[M:Q]\), so \(q=1+c\) for
\(c=0,1\). The weights generate \(M\), since each simple root
is a difference of weights by injectivity of the Lie action.
For the field \(K=\mathbb C(V)\) with seven indeterminate
coordinates \(h_i\), form the finite algebra
\[
 \mathcal A_\lambda=
     K[M]/(D\chi_\lambda-B_\lambda(h,-)).
 \qquad
 p_\lambda = \dim_K\mathcal A_\lambda/q .
\]
Indeed the seven Laurent equations give the generic localization
of the coordinate ring of the effective torus. It is a field by
dominance and generic finiteness. The isogeny from \(T\) has
degree \(2/q\). Thus the formula handles both rows of the table.
The Weyl character formula followed by polynomial elimination in
a basis of \(M\) with the product of the letters inverted gives
an exact finite procedure, possibly expensive. Replacing that
dimension by the volume of the weight polytope would overcount
even for the two examples below.

| Highest weight | \(q\) | Effective degree | Actual degree | \(p\) |
|---|---:|---:|---:|---:|
| \(\omega_7\), dimension 56 | 2 | 7272 | 7272 | 3636 |
| \(\omega_1\), adjoint | 1 | 16832 | 33664 | 16832 |

These two degree evaluations are from the
[earlier degree calculations](EXCEPTIONAL_DEGREES.md).
The [facet lower bound](E7_ALL_MINIMUM.md) shows that these
are the two smallest degrees, each attained uniquely.
The classification concerns representation-induced morphisms.
It gives no minimum over unrelated rational equivariant maps.

## 3. The substantive step on ordered packets

It suffices here to prove containment of \(A_p\) on each
individual packet set. We have \(p\ge7\) by the
[facet bound](WALL_E_REVIEW.md), or simply by observing in
§5 that any nonzero pole vector has at least 56 Weyl translates. We spell out how the arguments fit together.

1. On the seven one-node supports use the
   [end-ray](WALL_DET_END_ALTERNATING.md) and
   [internal-ray](WALL_DET_INTERNAL_ALTERNATING.md) proofs.
   Seventeen other supports have simple highest vertex, including
   full support. Use [the simple-vertex argument](WALL_FACE_SIEVE.md)
   and [the strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md).
   Simplicity here means that each inactive component is a chain
   attached at one end to just one active node, with at most one
   chain per active node.
2. For each of the other 103 supports, take the initial at
   minimum total active cost of the full critical determinant
   \(t^{-7\lambda}\det D^2\chi_\lambda\). The
   [vertex proof](E7_ALL_VERTEX.md) constructs a simple prime
   \(K_0\) of the initial accounting for every nonconical
   divisorial critical image of the leading radial slices.
   The unique full prime \(K_*\) receiving it is simple and
   geometrically irreducible even on lifting to the weight
   lattice. It is stable under the Weyl action up to units.
3. The [critical width proof](E7_ALL_UPPER.md) gives
   \(w_u(\mathcal N(K_*))\ge6w_u(\operatorname{conv}W\lambda)\)
   in an end direction. This is where the edge calculations,
   moving-zero argument and rank-five face tests enter. None
   restricts the size of the Dynkin labels.
4. Apply the [branch theorem](E7_ALL_BRANCH.md) to these two
   inputs. The leading systems give large symmetric actions on
   selected subsets of actual packets. One must still rule out
   preservation of a smaller relation on all the packets.
   Comparing residues of inverse logarithmic forms shows that
   swapping the two packets of the selected fold preserves every
   orbit on ordered pairs. In the faithful case use six-forms
   because the involution negates the top form. The edge
   contributions to their residues are single-valued at the
   chosen comparison. The components of the graph of such swaps
   would, if disconnected, yield a proper intermediate field
   absorbing the selected ramification. The
   [adjunction bound](WALL_ADJUNCTION.md) would force a translate
   of \(\mathcal N(K_*)\) strictly inside six times the weight
   polytope, in contradiction to step 3. Thus the full packet
   action is doubly transitive.
5. The independent symmetric actions on the selected subsets
   exclude the remaining finite doubly transitive alternatives
   by the configuration and degree bounds in §6 of that theorem.
   This proves alternating containment. A swap preserving all
   ordered-pair orbits need not itself be in monodromy. This
   last step is needed.

This proof makes no assumption that the whole determinant is
irreducible or that one small loop exchanges just two packets
and fixes every other packet.

## 4. From packets to actual points and lists

The prior [plane comparison](WALL_E7_JOINT.md) and
[highest-root ray extension](WALL_E7_LAST_RAY.md) give every
vector of packet signs in a list under the trace normalization.
In particular each individual packet group is \(S_p\).
For both pairings the ordered total of the flips is zero by
the [total theorem](UNIFORM_MONODROMY_TRANSFER.md).
For the central case see also the product proof below. For the
twisted case an affine inertia cycle on packets could reverse
orientation only if its limit in the torus were fixed by twisted
inversion, or its nonzero order vector were its negative. The
first gives finitely many targets, the second is impossible.
Affine meridians normally generate.

The [lifting proof](WALL_LIFTS.md) gives \(V_p\) in the packet
kernel. Its key step excludes a kernel consisting only of constant
vectors. Otherwise choices of origins would give a coloring
of the two members at each packet, unique up to simultaneous
reversal, translated by continuation. The local inverse through
1 normalizes this coloring near the target zero. Weyl invariance
and continuity would then give the same color at a suitable
point over zero and its Weyl translate to its mate, contrary
to the coloring rule. Given one nonconstant vector, permuting
and adding yields all two-coordinate differences, generating
\(V_p\). This proves the individual assertion.

Here is a short group argument for the joint assertion.
The only nontrivial simple quotient of \(H_p\) is the sign on
packets. A nonabelian simple quotient would kill \(V_p\) and
descend from \(S_p\), which has none. Its abelianization is
packet sign since commutators of three-cycles with differences
generate all differences. Induct on the number of entries.
A proper subdirect product of the preceding product with the
next factor would give a common nontrivial quotient by Goursat's
lemma. Taking any simple quotient of that common quotient
gives a linear relation on signs, which was excluded. This
proves the direct product assertion.

## 5. Parity at infinity and forgetting the marking

The [general transfer proof](UNIFORM_MONODROMY_TRANSFER.md)
already gives zero total after forgetting the marking. We
give an alternative check specific to E7, avoiding a comparison
of escaping points at the reflection walls.

For a generic target \(b/s\) at \(s=0\), take all actual torus
inverses in Puiseux series over an algebraic closure of the field
of the independent entries of \(b\). Every order vector
\(v\in\operatorname{Hom}(P,\mathbb Q)\) is nonzero, since a
torus point with all coordinates units cannot map to the pole.
The multiset is Weyl invariant by changing \(b\) and using
equivariance. In the central case pass to effective inverses.
Negation in \(W\) pairs opposite vectors there, proving \(2\mid p\).

In the faithful case the total number of actual points is divisible
by four. Indeed the orbit of any nonzero vector has size divisible
by the orbit size of any fundamental coweight in its dominant
support, by the inclusion of parabolic stabilizers. These sizes
are \(126,576,2016,10080,4032,756,56\). Only the ray of
\(\omega_1^\vee\) and its translates can cause trouble. In the
fiber over \(b/s\) apply the bijection
\(t(s)\mapsto zt(-s)\), using a compatible substitution on
fractional powers fixing the coefficient field. It preserves
each order vector. At \(v\) along \(\omega_1^\vee\) the character
\(\beta=\omega_7-\alpha_1\) has order zero, since
\((\omega_7,\omega_1)=1\). Its nonzero leading coefficient changes
sign because \(\beta(z)=-1\). Thus each such vector occurs an even
number of times. This proves \(2\mid p\) also here, independently
of the [fixed-torus congruence](FIXED_DEGREE_RESIDUES.md).

A possible additional total character on the quotient factors
through \(W\). Its abelianization has order two and is generated
by \(-1\), whose determinant is negative in rank seven. In the
faithful case choose a representative of each pair near the
generic pole by the sign of the first nonzero entry of its order
vector. A half-turn in \(s\) preserves this orientation. Returning
by \(-1\) reverses it in every packet, giving total \(p=0\bmod2\).
The computation may be made on a sufficiently general complex
line using convergent Puiseux expansions. Equivalently use the
same substitution over the generic pole followed by inversion,
which lifts the marking element \(-1\) and fixes all quotient
coordinates.

For a central pair take the product of the effective inverses
in the adjoint torus. It is the identity by
[the product argument](STRICT_ARITHMETIC_MONODROMY.md), §1.
Indeed nonzero affine orders could occur only on homogeneous
hyperplanes by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Inversion at \(-h\) forces those orders to vanish. The resulting
constant is Weyl fixed, hence the identity in the adjoint torus.
The product of chosen lifts lies in the center and is unchanged
even by Weyl return. Its displacement is the total of the flips.

Thus passage to the quotient adds no permutation outside the
ordered group. The group with the marking adjoined is the product
since its kernel over \(W\) already induces the entire group on
the inverses. Over a regular semisimple Lie target any inverse
commutes with its image by equivariance and so belongs to the
centralizing torus. Diagonalizing identifies the inverse set
with the quotient inverse set. Changing the diagonalization by
a torus element acts trivially. The generic conjugacy orbit
is geometrically integral, so pulling back the quotient splitting
field to the Lie field preserves its group.

## 6. Consequences and limits

* The only nontrivial proper invariant partition is into pairs.
  A point stabilizer moves all points outside its own pair
  transitively, using a spare pair to compensate a flip.
  Consequently the packet field is the unique strict intermediate
  field of one inverse over the target. The only nonidentity
  deck transformation is the displayed involution, since the
  stabilizer of a point fixes precisely its own pair.
* Over any split field of characteristic zero the arithmetic
  group on the generic inverses equals the geometric group.
  For central pairs the product just used is rational even
  after lifting, since both central elements are rational.
  For twisted pairs the possible extra arithmetic character is
  constant as it is trivial geometrically. Over \(k(b)((s))\)
  the choice by nonzero order vectors is Galois invariant.
  A constant square class trivial there is trivial over \(k\).
  Now apply [the arithmetic transfer](STRICT_ARITHMETIC_MONODROMY.md),
  §§3–4. The same Lie-base statement holds under inner descent
  of the normalized morphism. No assertion about existence of
  a particular representation over a nonsplit field is required.
* On a common unmarked base the splitting fields for distinct
  weights are linearly disjoint. This means the generic fields.
  A special line or a particular numerical target may have a
  smaller group. Fixed degrees on arbitrary walls are determined
  by §2, without asserting a simple closed polynomial in the
  seven labels.

The [independent sign argument](E7_ALL_SIGNS_REVIEW.md)
extends the joint theorem to distinct pairs of weights and
positive scales. The [lifting audit](E7_ALL_LIFTS_REVIEW.md)
checks the central and twisted packet kernels independently.
The [rigidity theorem](E7_ALL_RIGIDITY.md) addresses polynomial
changes of target. For arbitrary covers of the torus the
[isogeny calculation](E7_ALL_ISOGENIES.md) gives the replacement
for even signed permutations.

See [the proof audit](E7_ALL_FINAL_REVIEW.md) for the
dependencies, [the guide](E7_ALL_GUIDE.md) for interpretation,
and [the session record](E7_ALL_SESSION.md) for the separate
extensions and unresolved local and arithmetic questions.
