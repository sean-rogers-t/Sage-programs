# E6 monodromy outside a finite set in the entire chamber

**E6 update, 13 December 2026.** The [all-weights theorem](E6_ALL_CLASSIFICATION.md)
and [proof guide](E6_ALL_GUIDE.md) supersede earlier finite
qualifications on the E6 **group**. All nontrivial irreducibles
are covered, including central triples and joint lists. A single
local packet exchange in every weight remains a separate question.

## Result and status

Work on the simply connected complex E6 torus and take the
Springer–Cayley maps of nontrivial irreducible representations.
**Outside a fixed, unspecified finite set of dominant integral
highest weights**, the ordered inverse packets have symmetric
monodromy. For arbitrary finite lists outside this set, identify
repeated identical maps. Distinct duals retain separate packet
permutations by the [E6 sign theorem](WALL_E6_JOINT.md). The joint action on
actual inverse points is the full one of the
[large E theorem](PRIMITIVITY_SUFFICES_E.md). In particular the
packet permutations are independent. For weights nontrivial on
the center the packets are singletons. For root-lattice weights
they are central triples, with rotations subject exactly to that
theorem's joint total constraints. This includes the simultaneous
quotient and Lie bases.

This is an internal deduction for review, using the published
[trace map](https://arxiv.org/abs/math/0109066),
[torus expression](https://arxiv.org/abs/1701.01538), Weyl
character theory and the linked project results. The word
“entire” concerns the range of directions. This proof does not
determine the finite set or assert that it is nonempty.

We refer to the [specialization proof](WALL_FIELD_SPARSE.md),
[three-label proof](WALL_FIELD_THREE.md) (**III**),
[interior proof](WALL_FIELD_INTERIOR.md) (**I**) and
[four-label proof](WALL_FIELD_FOUR.md) (**IV**). The new step is
to use two first layers simultaneously, as suggested by IV §5.
In particular the argument does **not** require the previously
unresolved scalar multiplicity two to disappear on the original
path face.

## 1. Which directions suffice?

Use Bourbaki nodes with ends \(1,2,6\) and interior nodes \(3,4,5\).
The [simple-vertex theorem](WALL_FACE_SIEVE.md) already suffices
without size restrictions for the following supports.

* Full support and every five-node support missing an end.
* The only four-node supports outside IV, namely \(3,4,5\)
  together with one end. The two inactive ends in this case
  attach to distinct active nodes.

All other supports with at most four nodes are covered up to
finitely many weights by I, IV and their predecessors. Thus it
suffices to treat supports missing exactly one interior node.
By diagram symmetry the missing node \(p\) may be taken to be
3 or 4.

For **each** of those five-node sets we prove below that **every**
dominant direction \(\sigma\) of that exact support, with **any**
dominant integral background \(\lambda\), passes the three
unrestricted phase tests in III §1. These tests use the full
weight-lattice phase torus. In the notation there, the determinant
of \(D_x^2\Psi\) is irreducible as a Laurent polynomial up to
units over \(\mathbb C(x)\), and at its general zero the kernel
is simple with nonzero cubic and nonzero gradient pairing.

Here is why this settles even arbitrarily unequal growth. On
each of the two five-node coordinate subspaces, every direction
of smaller support has already passed the phase tests. Indeed
each four-subset of that space contains at least two ends. The
new tests therefore enable specialization on **every** dominant
direction there. Apply the specialization proof recursively to
the resulting proper rational affine subspaces, exactly as in
I §9. If the recession cone spans the direction space, integral
extremal rays cover every varying coordinate. Otherwise project
modulo its rational span to get finitely many lower dimensional
slices. Recursion ends with finitely many possible exceptions.
This even allows any fixed bound on the missing label. For the
whole-chamber assertion we only need that label zero. Finally
combine the finitely many supports and invoke the large E theorem.

## 2. Path and common plane

Use the following choices.

| Missing \(p\) | Ordered path \(i,p,j\) | Activated \(k,l\) | Other active \(b\) |
|---|---|---|---|
| 3 | 1,3,4 | 2,5 | 6 |
| 4 | 3,4,5 | 1,6 | 2 |

The exposed path has the four slots of type \(A_3\) and highest
root mirror of III §2. Its scalar polynomial is \(\Phi\). The
untouched space \(W_0\) varies the simple-root log coordinates
\(k,l,b\) in that order. All path terms \(f_{w\sigma}\) have
the same log gradient \(c\) there and common log Hessian columns
there. Indeed the only inactive reflection is \(s_p\). The two
exponents of each alternating numerator differ from
\(\lambda+\rho\) by sums of path roots, and the denominator is
common. This persists on taking the projected coefficients.

Thus in I we have \(t=3\), \(m=2\), a plane \(V=\ker c|_{W_0}\),
and a common metric \(G\) on \(V\). The determinant on the path
is \(\Phi^2 J\). We claim the argument of I §§1–4 proves
\(\Phi,J\) irreducible up to Laurent units. We spell out the
inputs since two features differ from the earlier uses of the
proof.

## 3. The pencil now ends in a quadratic

Use the full two-pole pencil and its common three-plane \(l(W_0)\)
from I §2, writing \(l(w)=(c(w),w)\) only in that pencil.
After dividing the **tangential** homogeneous determinant by
\((1+u)^3\) the degree is \(5-3=2\). The exact tests in §6 give
squarefree specializations of both types, split and irreducible,
at one odd prime, retaining the leading coefficient. This already
proves geometric irreducibility. If the discriminant were square
over algebraically closed constants, its ratio at independent
arguments would be square over the rational coefficient field.
Indeed a rational function over the rationals which becomes a
square over algebraically closed constants is a rational constant
times a square, by prime factorization in the polynomial ring
and geometric squarefreeness in characteristic zero. Reduce the
ratio as a unit of the local ring at the pair of modular points.
A square root would be integral there, hence regular by normality,
contradicting the opposite square characters. In degree two no
higher permutation-group test is needed. The
[independent E6 review](WALL_E6_QUADRATIC_REVIEW.md) derives the
quadratic directly by a rank-two determinant identity and also
checks it at a third prime.

The same simple zero, cubic and Euler norm tests as I §2 and §8
hold, with no change to the proof. Thus the exact pencil after
removing the common scalar power has irreducible cubic quotient,
including irreducibility after the chord power substitution in
the sense of I §2 (the degree in the powered variable increases).
The projected root lists differ by one on a line, giving the
scalar binomial test.

### The returning contraction

Use the **vanishing leading contraction** calculation of I §3.
Here its two-block hypothesis also follows immediately from the
path. The poles are \(P=12,Q=34\), and the returning vertex is
\(R=32\). Denote slot costs on the mirror by \(y_1=y_4,y_2,y_3\)
and use the covectors \(X(y)=y_3-y_1,\ Z(y)=y_2-y_4\).
At each vertex the only omitted root line is the one between
the two complementary slots. At \(R\) this is the mirror itself.
At \(P,Q\) remove the normal pole as well. Their projected lists
are therefore the list at \(R\) minus the line of \(X,Z\),
respectively, counting one copy. These covectors form a basis
on the two retained coordinates after deleting \(W_0\). Thus
in the notation of I §3,
\[
 B=-\frac{X X^t}{X(y)^2}+\frac{Z Z^t}{Z(y)^2},
 \qquad H_0=-X/X(y).
\]
Let \(A,A'>0\) be the two path endpoint labels of the inactive
average \(\tau\) of \(\lambda+\rho\). Then
\(t_R-t_P=A X,\ t_Q-t_R=A' Z\) by the same slot permutations.
Both labels are positive since \(s_p\) preserves positivity of
every simple root other than its own. It follows that the first
correction of the contraction in I (1), multiplied by \(2T(y)\),
is \(-4AA'X(y)Z(y)\ne0\) at the required test points. This holds
for every background. The tests give smooth metric crossings
with \(T(y)\ne0\) as specified below.

Consequently the weighted collision of I §4 joins the last scalar
on the complementary quotient and proves the claim about
\(\Phi,J\). We still have the two copies of \(\Phi\).

## 4. Two simultaneous layers join both scalar copies

Use the second metric point of I §6. The tested conditions lift,
giving an actual point on the smooth path scalar locus where the
Hessian kernel equals \(V\) and \(G\) has rank one, changing
transversely to full rank. Write \(n\) for its radical vector.
We impose the additional open conditions
\[
               c_b\ne0,\qquad n_k n_l\ne0 .
\]
Thus the coordinates \(k,l\) restrict to a basis of the dual of
\(V\). In these coordinates both diagonal entries of \(G\) are
nonzero. The finite tests verify these conditions **before** the
successive lifts, so they persist. This specifies the role of the
third free direction \(b\), even in the second row where it
neighbors the inactive node. It is never activated here.

Expose the face adding both \(k,l\). Each of these nodes \(a\)
commutes with the sole inactive reflection and neighbors exactly
one path endpoint and no interior path node. It need not be a
diagram end and both may neighbor the same endpoint. The
exponential identity of IV §2 works unchanged. For each path word
\(w\), the ratio for its vertex in the first layer of \(a\) is
exactly
\[
      f_{w s_a\sigma}/f_{w\sigma}
             = -x^{-\langle\lambda+\rho,\alpha_a^\vee\rangle
                        w\alpha_a}.
\]
This follows by comparing both terms of the alternating numerator.
The restriction of \(w\alpha_a\) to \(W_0\) is just coordinate
\(a\). Hence on \(V\), the log gradient of the new coefficient
is a nonzero constant multiple of that coordinate, and its log
Hessian is still \(G\). Its Hessian divided by the coefficient is
therefore \(G\) plus a nonzero multiple of the corresponding
coordinate square. This multiple depends only on \(a\).

We need the two first-layer **scalar sums** nonzero simultaneously.
Apply the longer-path endpoint comparison of IV §3 to each
separately. Its endpoint label increases by the positive
\(e_a=\langle\sigma,\alpha_a^\vee\rangle\), leaving the other
unchanged. The pole pattern is unchanged. Thus the returning
vertex and just one pole lead under the weighted substitution,
with nonzero coefficients. Their sum does not vanish identically
on the original three-term scalar relation, by independent
exponent differences. More explicitly solve that relation for
the returning parameter. Up to phase monomials and independent
units the remaining pole contributes the constant or the
nonconstant chord power, while the returning term contributes
a nonzero multiple of a binomial with both powers. For fixed
small nonzero identity parameter the scalar relation is
parametrized by the chord units near the root used for the rank
test. Thus both nonvanishings hold generically on **the same**
local patch. Keep them together when lifting to the actual path
with zero metric determinant as in I §6.

We can now apply IV §5. Weight the two new active variables so
their first layers have equal order. No term using both appears
at this order, by positive deficits in the shortest-word proof.
Thus we have independently adjustable nonzero multiples of the
two coordinate squares modulo \(G\). For clarity, write
\[
          G=\begin{pmatrix}a&b'\\ b'&d\end{pmatrix},
       \qquad ad=(b')^2\ne0 .
\]
Choose the coefficients of the two squares to be \(a,-d\).
Then
\[
       \det\big(z G+\operatorname{diag}(a,-d)\big)=-ad
\]
is constant and nonzero, unchanged by any translation of \(z\).
The weight-lattice power cover and multiplicity argument of I
§5 now rule out *every* separate factor restricting to
\(\Phi\) or \(\Phi^2\) along the path.

## 5. Remaining global tests

The path contains the inactive node in its interior. All its
edges thus have one owner in full and the transport lemma I §10
applies, including transport to the remaining active node. In
particular for a rectangle crossing an outside active edge, at
least one path endpoint is a nonneighbor. Both endpoints are
reachable from the inactive node, as required at the start of
the consecutive-chain argument. This proves global determinant
irreducibility.

The nonzero cubic on the simple tangential root lifts exactly as
in III §5. For the gradient pairing use III §1 with the comparison
map on **five** shift columns. Its injectivity is tested for the
identity against all five simple active reflections. This completes
all three phase claims and hence the theorem of §1.

## 6. Certificates and independent checks

Run the following with assertions enabled.

~~~sh
python tools/check_wall_field_five.py
sage -python tools/check_wall_field_five_sage.py
~~~

The [primary calculation](tools/check_wall_field_five.py) uses
the root and pencil tests of I at 257. It orders the free
coordinates as \(k,l,b\), verifies the reciprocal list hypothesis,
and checks \(c_b n_k n_l\ne0\) at the last crossing. The
[independent calculation](tools/check_wall_field_five_sage.py)
uses Sage root lattices, prime 173, a different tangent basis
and full-pencil variations. It compares the changes in both
alternating exponents on a basis of background weights. At the
last crossing it forms the actual constrained matrix in the
two activated coordinates and tests the constant determinant
directly. Both use the inverse-gradient test with five inputs
and the same dimension-independent identities as the cited notes.

Each calculation checks both quadratic factor patterns with
nonzero leading and constant terms, excluding the root \(-1\),
and a nonzero cubic at a simple root. Separately it checks the
transverse simple zero at \(u=0\) with nonzero derivative in
\(u\), and the smooth Euler, returning and final metric tests.
For each of these last three tests two independent evaluations
of the two-column \(T\) ensure that, after lifting at a common
prime, at least one point works for every allowed correction.
See I §8 and III §6 for the characteristic-zero justification.
Both saved-seed replays passed for both rows. Passing the checks
certifies finite inputs to the proof. The conclusions for
arbitrary labels and the absence of remaining infinite exception
families require the arguments above.

