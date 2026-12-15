# Angular support degree without strict dominance in F4

This uniform deduction lets us use the [critical-value length
test](F4_SINGLE_FACE_REVIEW.md), §5, on a wall. It applies on
the eleven supports \(S\) with at least two positive ordinary
labels. Write \(\lambda=\sum a_i\alpha_i\),
\(A=\sum_{i\in S}a_i\), \(g=\gcd d_i=\gcd a_i\) and let
\(\ell\) denote the active indicator. Use the homogeneous
critical component \(K_0\) of the [mixed vertex map](F4_MIXED_GEOMETRY.md),
after removing the extra factor on support 13 as there.
All root and weight tori are the original F4 torus.

## Theorem

Every primitive-level slice
\[
                      K_0\cap\{z^{\lambda/g}=c\},\qquad c\ne0
\]
is irreducible. More precisely, for the projective Gauss map
from \(K_0/\mathbb C^\times\) to \(\mathbb P(\ker\lambda)\),
where the scaling acts on the active letters, denote the
generic degree by \(b\). The limiting transverse support
\(P(v)=v\cdot Y\) on a fixed leading radial slice has degree
\[
                      [\mathbb C(v,P):\mathbb C(v)]=b A/g .
\]
Here \(Y\) is the transverse target at the chosen vertex
fold and \(v\) any general affine representative of its
normal. Either sign of the target convention and any constant
normalization give the same result. In particular a competing
critical inverse at a **fixed** connected-facet angular point
with \(m(e)\ne0\) requires polar length at least \(A/g\)
whenever that test applies. No monomial formula for \(P\) on a
wall is assumed.

## 1. A primitive character on the critical component

Let \(p\) be any prime. The function \(z^{\lambda/g}\) on
\(K_0\) is not a \(p\)-th power. We give the valuation check.
Use the same shortest paths as in
[the torus lift argument](F4_TORUS_LIFTS.md), §1, first
giving every active node cost one and then adding a small
positive multiple of the costs below. Orders along the latter
vector expose an edge of the lowest active layer. All shortest
paths shown contain just one active node. The last column is the
difference \(\beta_i-\beta_j\) of the two farthest path sums,
in simple-root coordinates. Also reverse each row with distinct
reversed support, reversing costs and differences. Reversal
here concerns the graph only.

| Support | Additional costs | Farthest | Difference |
|---|---|---|---|
| 12 | 3,1,1,1 | 1,4 | \(1,-1,-1,-1\) |
| 13 | 1,2,2,1 | 2,4 | \(1,1,-1,-1\) |
| 14 | 1,1,1,1 | 2,3 | \(1,1,-1,-1\) |
| 23 | 1,1,1,1 | 1,4 | \(1,1,-1,-1\) |
| 123 | 2,1,1,1 | 1,4 | \(1,0,-1,-1\) |
| 124 | 3,1,1,3 | 1,4 | \(1,0,0,-1\) |
| 1234 | 2,1,1,2 | 1,4 | \(1,0,0,-1\) |

Indeed the [Newton formula](WALL_DET_NEWTON.md) gives the
two endpoints of the full determinant for this perturbed
cost, and no others. The difference \(\Delta\) is primitive
so the exposed polynomial is a simple binomial. Taking the
lowest active layer first gives the identical face. On 13 the
removed factor \(1+z_2\) contributes just one endpoint,
since the cost on 2 is positive.

For every integral vector \(c\) in the relative interior
of this edge's normal cone, leading units at any simple
binomial zero lift to a Laurent-series point on \(K_0\) of
orders \(c\), by solving in a coordinate with nonzero
partial derivative. One can choose a general lift so all
rational functions involved are defined, for instance by
taking the other three leading units algebraically independent.
If \(z^{\lambda/g}\) were a \(p\)-th power we would have
\(\langle c,\lambda/g\rangle\equiv0\bmod p\) for all these
orders. They generate the entire integral lattice
\(\Delta^\perp\), since an arbitrary vector in the lattice
is the difference of two vectors sufficiently far inside the
cone. Thus \(\lambda/g\bmod p\) must lie on the line of
\(\Delta\).

Every inactive simple reflection preserves the component and
fixes the weight. On support 13 the removed factor is preserved
up to a Laurent unit, also evident from the two independent
inactive roots. For the six rows with inactive nodes, the gcd
of the pairings of \(\Delta\) with the inactive coroots is one.
This holds also on reversal, using the actual F4 Cartan matrix
in both orientations. In particular for every \(p\) one such
reflection changes the line modulo \(p\): it changes only that
simple coefficient, leaving a coefficient \(1\) or \(-1\)
elsewhere. This is impossible since the primitive weight does
not vanish modulo \(p\). In full support use any second pair
of farthest nodes by permuting the costs, obtaining independent
differences in every characteristic. This proves the assertion.

## 2. The slice and its Gauss map

An active coordinate \(z_j\) trivializes the scaling and gives
\(K_0\simeq \mathbb C^\times\times C\), where \(C\) is the
slice \(z_j=1\) and is irreducible by the initial prime theorem.
Write \(z^{\lambda/g}=z_j^{A/g}B\) for \(B\in\mathbb C(C)\).
If \(p\mid A/g\), then \(B\) cannot be a \(p\)-th power by §1.
Thus over \(\mathbb C(C)\) the equation \(z_j^{A/g}=c/B\)
is irreducible. Indeed adjoining one root gives a splitting
field, and if the group has order \(h<A/g\), its \(h\)-th
power is in the base field, making \(c/B\) a proper power
with exponent dividing \(A/g\). The slice is finite free over
\(C\), so has no further components. This proves irreducibility
and degree \(A/g\).

By [the normal calculation](F4_HEIGHT_REDUCTION.md), §1, the
projective normal map is dominant, hence generically finite
from the surface \(C\). Its composite with the slice projection
has degree \(b A/g\). At the general fold the transverse
target is recovered from the scalar support by \(Y=d_v P\)
in the transverse quotient. This follows simply by differentiating
\(P=v\cdot Y\), since \(v\cdot dY=0\). In characteristic zero
these derivatives belong to \(\mathbb C(v,P)\) by implicit
differentiation of a separable polynomial. The leading critical
point is recovered uniquely from \(Y\) by
[separation of the actual slices](F4_MIXED_GEOMETRY.md), §§3,7.
The field generated by the support and the normal therefore has
the full composite degree. Adjoining a free scalar to pass from
projective to affine normals does not change degree.

The argument in [the polar review](F4_POLAR_REVIEW.md), §§2–3
and 11, needs the support degree at the leading-value comparison.
It then applies with \(bA/g\) by this theorem, subject to the
same hypotheses of fixed angular center, \(m(e)\ne0\), and
the indicated local length or modified-length hypotheses.
The substitution by the independent general normal uses the
dominance in §2. In particular this comparison does not supply
a length bound on the competing scheme when \(m(e)=0\).

The [root check](tools/check_f4_support_degree.py) computes all
exposed exponent lists directly in the active layer, with
arbitrary positive labels, and the stated coroot pairings.
