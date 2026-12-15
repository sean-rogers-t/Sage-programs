# Which E8 irreducible has the fewest Springer inverses?

**Theorem (project deduction).** For simply connected complex
E8 the least generic degree of a Springer–Cayley morphism from
a nontrivial irreducible representation is \(328\,320\).
Equality holds exactly for the adjoint representation
\(\lambda=\omega_8\). Consequently the smallest symmetric
group in the [all-weight classification](E8_ALL_CLASSIFICATION.md)
is \(S_{328\,320}\), acting on that many points.

The [adjoint calculation](E8_ADJOINT_TORUS_DEGREE.md) gives
the value, including the needed absence of boundary correction
for that character. This proof supplies a strict lower bound
for all other weights. It applies to the ordered torus,
simultaneous Weyl quotient and Lie bases by the generic degree
comparison. The Cayley degree allows arbitrary dominant
equivariant rational maps and is a separate invariant.

## 1. What a facet counts

Use Dynkin labels \(d\), simple-root coefficients \(a=C^{-1}d\)
and \(P=Q\). For node \(j\) let \(I\) denote its deletion.
Use this deletion exactly when every connected component
\(R\) of \(I\) contains a positive label. Write \(D_R\)
for the degree, on the **root torus** of \(R\), of the
logarithmic derivative of the logarithm of its retained
character, divided by its highest monomial before taking
logarithms. This division changes only the origin of the
angular target.

By the [facet and restriction lemma](E6_ALL_MINIMUM.md), §2,
\[
 N_\lambda\ \ge\
       \sum_{j\ {\rm usable}} a_j o_j\prod_{R\subset I} D_R ,
 \qquad
 o=(2160,17280,69120,483840,241920,60480,6720,240).
\]
The \(o_j\) are the indices of the retained Weyl groups.
For a general target tending to infinity on a ray, the
normal equation fixes the top value and the seven tangential
ratios give the angular systems. Each simple angular inverse
has \([Q:Q_I+\mathbb Z\lambda]=a_j\) lifts. The implicit
function theorem gives actual inverses and distinct facets
give distinct orders. Further cancellation elsewhere could
only increase the count. By the same lemma \(D_R\ge1\)
and restricting to an active connected subdiagram gives a
lower bound for it. The restriction argument scales the omitted
letters successively by the first possible degrees of their
lowerings. This use of an angular degree does not assume
that the ordinary gradient on a Levi has degree \(D_R\).

## 2. Reduction to the end fundamentals

Put \(u_i=\min(d_i,2)\). Take the **maximum** of the following
bounds on connected subdiagrams in each active component,
starting from one. All entries of each indicated chain not
specified are zero. They are the [chain computations](E6_ALL_MINIMUM.md),
§3.

| Chain | Labels on the chain | Lower bound |
|---|---|---:|
| \(A_k\) | sole end has \(u_i=2\) | \(2^k\) |
| \(A_2\) | \(1,1\) | 3 |
| \(A_3\) | \(0,1,0\) | 4 |

For the first row the earlier bound is \(1+(2^k-1)(d_i-1)\).
Thus the table holds throughout each box. Only the heights
in the facet sum are replaced directly by the capped heights,
justified by positivity of \(C^{-1}\). No assertion of
monotonicity of the generic degree is needed.

Of the \(3^8-1\) nonzero boxes only three give a bound at
most \(328\,320\). They are \(\omega_1,\omega_2,\omega_8\)
with bounds \(86\,880,\ 11\,520,\ 56\,160\) respectively.
No label in these boxes is capped. For efficiency the checker
prunes partial vectors using
\(\sum_i u_i\sum_{j\in\{1,2,8\},\,j\ne i} o_j(C^{-1})_{ji}\).
Each term used ensures that the corresponding end deletion
is active, and together they count at most that facet's
height with angular factor one.

## 3. Two strict inequalities

For \(\omega_2\), deletion of node 1 retains D7 half-spin.
Further restriction to D6 on nodes 2–7 retains half-spin.
The [D6 computation](E7_ALL_MINIMUM.md), §3, gives at least
49 angular inverses on the root torus, including the identity
and 48 nonsingular points found by factoring the spin character.
Hence
\[
             N_{\omega_2}\ \ge\ 2160\cdot5\cdot49=529\,200.
\]

For \(\omega_1\), deletion of 8 retains the E7 adjoint.
On its root torus give simple root 4 value \(\mathrm i\)
and all others value one. The adjoint character has value
\(-3\), its first log derivative vanishes and its second
log derivative matrix in simple coordinates, multiplied by
the E7 Cartan matrix, has eigenvalues \(-4\) six times and
\(4\) once. The check sums \(7+\sum_{\alpha} \mathrm i^{[\alpha]_4}\)
and the corresponding weighted first and second moments over
the 126 roots. Thus this is a simple angular inverse.
The Weyl orbit in \((\mathbb Z/4)^7\) has 1260 elements by
closure under the transposed simple reflections. The same
stationarity and invertibility hold throughout the orbit.
All these points remain distinct under a general perturbation,
so
\[
             N_{\omega_1}\ \ge\ 240\cdot2\cdot1260=604\,800.
\]
Both inequalities are strict relative to the adjoint degree.

~~~sh
python -B tools/check_e8_all_minimum.py
~~~

The proof does not use a lower bound derived from the proposed
monodromy, so its estimate can be used in that argument.
