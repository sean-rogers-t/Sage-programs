# Rigidity of the E7 packet problem under changes of target

## 1. Equality of splitting fields

Let \(F_\lambda\) denote the torus map with the
[trace normalization](E7_ALL_CLASSIFICATION.md). It is
defined on \(T_{M_\lambda}\), where \(M_\lambda=Q+\mathbb Z\lambda\).
Write \(X_\lambda=T_{M_\lambda}\) for a central entry and
\(X_\lambda=T_P/\langle j\rangle\) for a twisted entry,
\(j(t)=z/t\). In each case the packet field is
\(\mathbb C(X_\lambda)\) over \(\mathbb C(V)\) via \(F_\lambda\).
We compare the **normal closures in the same algebraic closure**
after changes of the common base.

**Theorem (project deduction).** For nonzero irreducible highest
weights of complex simply connected E7 the following statements
hold.

* On the ordered Cartan let \(L\) be any polynomial automorphism.
  The packet splitting fields for \(F_\lambda=h\) and \(F_\mu=L(h)\)
  coincide exactly when \(\lambda=\mu\) and \(L\in W\).
* On the Lie algebra let \(L\) be an invertible affine map.
  Equality holds exactly when \(\lambda=\mu\) and
  \(L\in\{\pm\phi:\phi\in\operatorname{Aut}\mathfrak g\}\).
  For any polynomial automorphism of the Lie target the
  criterion is \(\lambda=\mu\) and \(q_{\rm ad}L=q_{\rm ad}\)
  for the adjoint quotient \(q_{\rm ad}\).
* In these cases the actual inverses are identified on a dense
  open. Otherwise the intersection
  of the two actual splitting fields has degree at most two,
  and the only possible common quadratic is packet sign.

The main difference from [the E6 argument](E6_ALL_AFFINE.md)
is that a twisted packet source need not be a torus. The next
lemma handles this issue also in even ranks. The critical
determinant recovers the root lattice itself by an exchange
of weights.

## 2. A lifting lemma for rational maps into a packet quotient

Let \(T_0,T_1\) be complex tori of equal dimension \(n\ge3\).
Suppose \(\Phi\) is Laurent on \(T_1\), zero lies in the interior
of its full-dimensional Newton polytope, and every edge polynomial
is squarefree. Let \(D\Phi\) be dominant. Take \(X=T_1\) or
its quotient by an involution \(j(t)=a/t\) preserving \(D\Phi\).
If
\[
                 f:T_0\dashrightarrow X
\]
is dominant and the coordinates of \((D\Phi) f\) are regular
on \(T_0\), then \(f\) lifts to a translation times a torus
isogeny \(T_0\to T_1\).

**Proof.** By [the edge argument](UNIVERSAL_TORUS_DECK_THEOREM.md)
all proper face polynomials are squarefree. Lift the generic
point along \(T_1\to X\), taking a component of the pullback.
The field \(E\) so obtained has degree one or two over
\(\mathbb C(T_0)\). Denote the logarithmic volume of a torus
in lattice coordinates by \(\omega\), with subscript for the
torus. In \(E\) the rational **square**
\[
                     R=(f_{\rm lift}^*\omega_1/\omega_0)^2
\]
descends to the source and is nonzero by dominance. On a smooth
complete toric compactification of \(T_0\) it has no poles at
the toric divisors. Indeed at a prolongation of such a divisor
\(\omega_0\) has order \(-1\), and a top wedge of log differentials
has at worst a simple pole.

Consider a prime of \(T_0\) and a prolongation to \(E\) of
index \(e\). The order of the pulled-back \(\omega_0\) is
\(e-1\) by characteristic zero. The following exhaust the possibilities.

1. If the \(T_1\)-characters have nonzero order vector, then
   \(e=1\). Inertia cannot negate that vector. Choose one radial
   coordinate of positive order and \(n-1\) unit angular
   coordinates. The limiting angular tuple lies on a singular
   zero of the initial face character, since all gradient
   coordinates are integral and the radial height is positive.
   It has transcendence degree at most \(n-3\) by squarefreeness.
   In a log frame at the valuation the wedge matrix modulo the
   uniformizer has rank at most \(1+(n-3)\). Consequently its
   determinant has order at least two in that frame, giving
   order at least one for the ordinary differential. Thus \(R\)
   has a zero.
2. If all characters are units and \(e=2\), their residues must
   be fixed by \(j\). The fixed locus is finite, so the residue
   tuple is constant. In an ordinary differential frame the
   reduced matrix has rank at most one, coming from the normal
   direction. The wedge has order at least \(n-1>e-1\).
   Again \(R\) has a zero.
3. With unit characters and \(e=1\) the wedge is regular.

Here frames can be taken near the generic point on the normal
finite model, which is smooth there. Thus \(R\) is regular at
every prime of a complete model and is a nonzero constant.
The first two cases never occur. If \(E\) were quadratic it
would therefore be obtained by adjoining the square root of a
Laurent monomial, by unique factorization and even orders on
\(T_0\). This is a connected double cover by a torus. The lifted
characters are units everywhere on it by the absence of the
first case. Hence they are constants times monomials. Its
nontrivial deck translation cannot act on a dominant system
of monomials by \(t\mapsto a/t\), since that would negate each
exponent without changing it. This proves \(E=\mathbb C(T_0)\).
The same unit argument finishes the proof.

The rank assumption is used specifically to exclude a double
ramification at a fixed limit. For odd \(n\ge3\) there is also
a useful second method. Every invariant logarithmic
\((n-1)\)-form on \(T_1\) descends through \(j\), and its pullback
is a constant logarithmic form on \(T_0\). At a nonzero order
vector the possible residue vanishes by the angular dimension
bound just used. At unit characters the lift is regular and
therefore so is the descended rational differential: a pole
of a differential downstairs would pull back to a pole, since
the normal differential gains only \(e-1\). Along the toric
boundary logarithmic poles are allowed and tested in the log
frame. Thus the assertion follows from the free logarithmic
cotangent sheaf of a smooth toric compactification. The
\((n-1)\)-st exterior power of the local logarithmic derivative
matrix is now constant invertible. Its adjugate determines the
matrix up to a finite scalar, hence it too is constant. A deck
exchange would negate the matrix. This again excludes a
quadratic lift and gives monomials by logarithmic differentiation.

## 3. Recovering the root system

Equality of the packet splitting fields gives equality of their
degrees by the order of the symmetric group, and identifies
the packet actions up to relabeling since \(p>6\). See
[the elementary automorphism proof](E6_ALL_AFFINE.md), §1.
Thus the one-packet fields are isomorphic. Apply §2 to the
map from the first effective torus, via its packet field, to
the second packet source, and likewise in reverse. Character
edges are geometric strings with simple roots, and both target
changes are regular. We obtain lifted monomial maps. Their
compositions are deck transformations on the effective tori,
so the lifts are isomorphisms. In particular the two entries
are of the same kind. For differing kinds the composition
of degrees in the lift diagrams would be impossible.

In fact suppose only that there is a dominant rational map
from the first effective torus to the second packet source
over a polynomial \(L\) with nonzero **constant** Jacobian.
Let \(S:M_\mu\to M_\lambda\) be the exponent pullback of the
lift obtained in §2. It has full rank. Write \(J_\lambda\)
for the Laurent log Jacobian determinant in a constant frame,
without removing a monomial. The chain rule gives
\[
 \operatorname{supp}(J_\lambda)
               =S\operatorname{supp}(J_\mu).
\]
The translation changes coefficients by nonzero factors.
The difference lattice of either support is precisely \(Q\).
Indeed Cauchy–Binet gives all sums of bases of nonzero weights,
with no cancellation by positivity. Every difference of sums
belongs to \(Q\). Conversely two weights in one minimal
dependence can be exchanged in a basis by extending that
dependence less one element. Connectedness of the weight
configuration by [the support theorem](IRREDUCIBLE_DECK_THEOREM.md)
therefore gives the difference of any two nonzero weights.
A nontrivial edge at the highest weight supplies a difference
equal to a root, with neither endpoint of that step zero since
the edge is a proper face. Weyl conjugation gives all roots.

Hence \(S Q=Q\). The sum of outer squares of the vertices of
either determinant hull is positive scalar in a Weyl orthonormal
frame, by irreducibility and the full difference lattice.
Therefore \(S\) is a similarity and has absolute determinant
one. The isometry permutes the norm-two vectors of \(Q\),
precisely the roots. In E7 there is no diagram automorphism,
so \(S\in W\).

A common end facet normal \(v\) exists since each weight misses
at most one of the three end tests. Use \(S\) to identify the
second hull first. Let the respective heights be \(a,b\).
On a facet the unnormalized gradient is dominant by the
positive definite second moment there. The determinant height
is therefore \(7a\) or \(7b\), giving \(a=b\). If \(L\) has
degree \(d\), the maximum component height of \(L(F_\lambda)\)
is \(da\) by this same dominance. The other side gives \(b\).
Thus \(d=1\). The constant term vanishes since no logarithmic
character gradient has a constant term.

Comparing supports now gives equality of the weight hulls
after applying \(S\), so \(\mu=\lambda\). Each nonzero weight
is an eigenvector of \(L\) after removal of the Weyl action.
The associated eigenvalue is its evaluation at the source
translation. Minimal linear dependencies force a common
eigenvalue by connectedness. That translation kills all
roots, by the same edge argument. Thus the scalar is \(1\)
or \(-1\), already in \(W\). Conversely Weyl transport
identifies the actual covers. This proves the ordered claim,
including the strengthened constant-Jacobian implication.

## 4. Lie algebra frames

For one weight consider the reduced ramification divisor of
packet sign on the Lie algebra. On the regular semisimple
open its pullback under the Weyl marking is the product of
the orbit coordinate with the corresponding Cartan divisor.
Let \(D\) be the closure of that latter divisor away from the
root walls. It is Weyl stable, with a nonconical component
on which the invariant quadratic form is nonconstant.
Indeed the real plane fold in [the sign proof](WALL_E7_JOINT.md),
or the mixed circle and real arc of
[the ray proof](E7_ALL_SIGNS_REVIEW.md), approaches infinity
with leading target a nonzero multiple of a real nonzero
vector. The minuscule case may use the original real square
arc. The quadratic value is unbounded there. Oddness gives
ramification on the supporting irreducible component.

The affine Lie algebra on the Cartan decomposes under \(W\) as
\[
                 V\oplus\mathbf1\oplus
                 \bigwedge^2V\oplus\operatorname{Sym}^2_0V .
\]
The four summands are pairwise inequivalent irreducibles.
Here is a direct verification for the last two. Use the D6
perpendicular to \(\omega_1\), with coordinates \(e_1,\ldots,e_6\),
and a perpendicular unit \(e_0\). Under even sign changes and
permutations, the alternating space splits into the two
irreducible spans of \(e_0\wedge e_i\) and \(e_i\wedge e_j\).
Their individual coordinate lines have distinct sign characters.
The traceless symmetric space has the analogous two off-diagonal
parts, the diagonal contrasts on the six positions and the
line of \(7e_0e_0^t-I\). Each is irreducible for D6, with no
repetitions. The remaining reflection has root with coordinates
of absolute value \(1/\sqrt2\) on \(e_0\) and \(1/2\) on the
six positions, by the spin attachment. It mixes the two
alternating parts. On symmetric tensors it mixes the last
line with both off-diagonal parts and sends a diagonal contrast
to a tensor with nonzero mixed entry at \(0,i\). These connections
prove irreducibility since the reflection is self-adjoint.

The infinitesimal affine stabilizer of \(D\) is zero. It cannot
contain all translations, scalar dilations or the orthogonal Lie
algebra, by the nonempty proper divisor, nonconicality and
variation of the quadratic value, respectively. Traceless
symmetrics generate the skew part by brackets. This excludes
each irreducible summand. Projecting an infinitesimal affine
symmetry of the Lie divisor onto every Cartan now kills its
constant term and shows its linear part to be inner by the
[Cartan tangent argument](F4_LIE_RIGIDITY.md), §2, including
its direct root proof. Concretely, at a general regular
semisimple point of \(D\) the tangent space is its Cartan
tangent plus the orbit tangent. The projected affine field
is therefore tangent on every component and preserves the
reduced divisor infinitesimally. The connected affine
stabilizer on the Lie side is precisely the adjoint group.

Equality of the packet fields identifies their sign divisors.
The affine transformation normalizes the common connected
stabilizer, hence fixes zero and is a scalar times a Lie
automorphism by simplicity and Schur's lemma. Transport a
common marking by this automorphism. Removing the geometrically
integral orbit factor gives equality on the Cartan, where §3
forces the same weight and scalar \(1\) or \(-1\). Conversely
use conjugation and inversion on the source. This proves the
Lie assertion.

## 5. Polynomial changes on the Lie algebra

We give a second argument using the packet field itself. We
first show that the Lie reflection discriminant is a branch
divisor of this field, including for twisted packets. This is
a statement about a permutation containing a two-cycle, with
no assertion about its sign.

**An inverse off the fixed torus.** For any root \(\alpha\)
a general point of \(H_\alpha=\alpha^\perp\) has a regular
effective torus inverse \(t\) with \(s_\alpha t\ne t\).
It suffices to prove this for one root. Factor
\(J_\lambda=K_* A\) up to units on the effective torus as in
[the classification](E7_ALL_CLASSIFICATION.md), §3. Its main
prime has nonconical image. Every nonzero edge root of the
normalized complement is on the unit circle. For mixed supports
use [the edge result](E7_ALL_UPPER.md), for simple vertices
[the earlier edge argument](WALL_FACE_SIEVE.md), for strictly
dominant weights [the Weyl product](ADE_REGULAR_DETERMINANT.md),
and on rays the complement is one.

Except at \(\omega_7\), choose an active node \(i\) and a
positive root \(\alpha\) with \((\alpha,\alpha_i)=1\) and
\(q_0=(\lambda,\alpha)\ge\max(d_i,2)\).
If \(d_i\ge2\) take the sum of its simple root and a neighbor.
If two or more labels are one take the path between two of
them. For one unit label outside node 7 its coefficient in the
highest root \((2,2,3,4,3,2,1)\) is at least two. Starting with
that root, reflect down at any positive pairing away from
\(i\) until none remains. Its coefficient at \(i\) never
changes, and the final positive pairing must be at \(i\)
and equal one. In all cases the root uses another node.

The edge at \(i\) of the stripped wall equation is
\[
              \sum_{l=0}^{d_i}(q_0-l)x_i^l .
\]
This nonconstant polynomial has every zero outside the unit
circle. Multiply by \(1-x_i\) and use the triangle inequality,
with strictness at any point of the circle except one. Thus
there are points on the actual wall equation with \(x_i\)
near such a zero, the other letters tending to zero and
\(A\ne0\). This follows by continuity of roots, after lifting
the simple letters through the isogeny. There \(t^\alpha\)
has a pole in the limit, so the points are off the fixed
torus. A component through one of them cannot be the remaining
critical prime \(K_*\), since its image lies in the wall.
Hence the component has general point with nonzero Jacobian.
This proves dominance over the wall by étaleness.

At \(\omega_7\) use
\[
    (\alpha,D\chi)=(1-t^{-\alpha})
                  \sum_{(\mu,\alpha)=1}t^\mu .
\]
The last sum has twelve monomials by the weight second moment
\(56\cdot(3/2)/7=12\) in the unit-normal direction, with root
length squared two. They remain distinct modulo \(\alpha\).
Its zeros therefore have a component off the fixed torus.
Irreducibility and nonconicality of the whole determinant
again give the assertion. In all twisted cases the possible
condition \(s_\alpha t=z/t\) has dimension at most one, by
the rank of \(1+s_\alpha\). It can be avoided on the chosen
component. Thus the two regular inverses give **different**
packets. The half-turn at the wall exchanges them, as does
the Lie meridian by a transverse rank-one matrix slice.

**Detecting the quotient.** Write \(\Delta\) for the Lie
discriminant, restricting to the product of squared positive
roots. Apply the argument of [the polynomial Lie comparison](E6_ALL_AFFINE_REVIEW.md),
§§3–4, with E7. Here are the dependencies. Irreducibility
and reducedness follow by connectedness, absence of group
characters, and transitivity on roots with even wall orders
on the Cartan. Equality of splitting fields forces
\(\Delta\circ L\) to define an invariant component of the
branch support by the preceding meridian. Thus \(\Delta\circ L\)
is invariant. Along any root subgroup orbit of a general point
its value is a nonzero constant. A polynomial Cartan lift of
the transported orbit exists since the étale marking over
the affine line splits. All its root values are polynomial
units, hence constant. Therefore \(q_{\rm ad}\circ L\) factors
through \(q_{\rm ad}\) by Chevalley restriction. The same
holds for the inverse, giving an automorphism of \(V/W\).

It preserves the discriminant, the locus of critical values
of \(q_{\rm ad}\), so lifts to the Cartan. Indeed the subgroup
of the marking cover is characterized by normal generation by
squares of meridians, and the lift extends by normalization.
A polynomial automorphism permuting the root hyperplanes pulls
back the linear root equations to scalar multiples of linear
root equations. It is linear. Comparing the three lines in an
A2 and using connectedness shows that, up to scalar, it is a
root automorphism. Thus it acts on \(V/W\) by a scalar.
Remove the common geometrically integral orbit factor and
pull back the comparison to the Cartan. Section 3 forces the
same weight and a scalar in \(\{\pm1\}\), both acting trivially
on \(V/W\). Conversely identity on that quotient suffices by
the common pullback description of the inverse sets. This
proves the polynomial assertion.

## 6. Lists in arbitrary frames

For any finite list in the stated frames, transport identified
copies and keep one representative per equivalence class.
Use the discriminant of the trace pairing of each packet field,
denoted \(\delta_i\), in its own target frame. It measures the
sign by the determinant of the matrix of embeddings.
Then the joint group on actual points consists of the tuples
in \(\prod_i H_{p_i}\) for which the vector of packet signs
belongs to
\[
          \operatorname{span}_{\mathbb F_2}
                 \{(\operatorname{ord}_L\delta_i\bmod2)_i:
                                       L\text{ an affine prime}\}.
\]
Indeed the joint derived subgroup surjects onto every
\(V_p\rtimes A_p\). These groups are perfect with only simple
quotient \(A_p\). Failure of the full product would identify
two alternating projections by Goursat's lemma. The full
joint group normalizes that graph, so a permutation trivial
in one packet action would centralize the entire alternating
group in the other and would be trivial there too. This
would identify those two packet splitting fields, already
excluded. Hence all derived groups occur independently.
The remaining sign test is Kummer theory and unique
factorization over the complex rational base. For two
unidentified entries the group is either the full product
or the fiber product over sign, giving the asserted intersection.

Both bases permit arbitrary polynomial automorphisms in this
comparison. On the Lie side a polynomial conjugation depending
on the target can preserve the quotient without being linear.
No claim is made here for arbitrary rational changes of frame.
