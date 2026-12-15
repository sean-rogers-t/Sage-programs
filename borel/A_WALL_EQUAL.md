# Equal height and separating branches in type A

Here are the interfaces between the real jet tests and the
permutation argument. Results in this note are project
deductions. We work in characteristic zero. The trace map,
the effective inverse and the meaning of packet are as in
[the strict theorem](A_STRICT_SECOND_GUIDE.md), §1.

## 1. Equal height forces a vertex

Let \(n\ge5,\ r=n-1\). Mark an \(\mathrm{SL}_n\) weight
\(\lambda\) whose positive Dynkin labels form a single
interval of length at least two. Write
\(\lambda=\sum a_i\beta_i\) in its primitive simple-vertex
lowering roots, \(A=\sum a_i\). By the
[vertex argument](A_WALL_EVEN_SIGNS.md) the real marked
family has scaled target and conormal
\[
     \epsilon^A y=\lambda+\epsilon Y+O(\epsilon^2),\qquad
     v_\epsilon=v+O(\epsilon),\qquad [v]\in\mathbb P(K)
              \text{ general},\quad K=\lambda^\perp .
\]
Projection of \(Y\) to \(K\) gives the differential of the
degree-one support function
\(c\prod |\beta_i(v)|^{a_i/A}\) on the chamber, \(c\ne0\).
There is just the one linear relation
\(\sum a_i\beta_i(v)=0\) there, with every \(a_i>0\).
Its Hessian is definite modulo scaling by weighted variance.

For a real effective competitor \(s\) of another irreducible
\(\mu\), let \(\Phi\) denote its character divided by its
trace scalar. Impose the actual equations
\[
            D\Phi(s)=y,\qquad D^2\Phi(s)v_\epsilon=0 .
\]
Let \(w=-\operatorname{res}\dot{\log s}\),
\(H=\max_\nu \nu(w)\) on the character support, and
assume here \(H=A\).

**Proposition.** The exposed face must be a vertex.
The competing weight is arbitrary. Its vertex height
necessarily equals \(A\). Only the same weight or the
identified dual can occur, in the marked packet.
The conclusion does not require an ordering of heights.

To verify this, all spatial Taylor coefficients of
\(g(X)=\epsilon^A\Phi(s\exp X)\) are integral in the
valuation ring. By the
[zero-value exclusion](A_WALL_ZERO_VALUE.md) we have
\[
 t=g_0(0)=\lambda(w)/A\ne0,\qquad
                D\log g_0(0)=\lambda/t
\]
for the reduction. That exclusion only used the definite
angular identity, the root edges and that \(\lambda\)
is not a root direction. The latter follows from the
support hypothesis since the highest root has positive
labels at the two ends only. In particular \(t\) and the
prescribed log gradient are rational. Suppose for
contradiction that the face has positive dimension.

Use [the log-gradient fiber bound](A_WALL_EVEN_SIGNS.md),
§2, for a nonvertex gradient and the extension below
for a vertex gradient. An edge is impossible by the
rational critical-value test there. The same test applies
to an odd label \(d\) as well, since
\((1+x+\cdots+x^d)^2=(d+1)^2x^d\) is impossible at
a negative \(x\) then, and the positive log variance
is strictly positive. The conormal projects nontrivially
on the edge since \(v\) is general in \(K\).

### A prescribed vertex gradient

Here is the extra argument when the prescribed log gradient
is a vertex \(u\) of that face. Divide off a monomial and
work in the span of the face, of dimension at least two.
A divisor where \(D\log f=u\) on \(f\ne0\) would imply
a repeated prime of \(f-ct^u\), \(c\ne0\), by constancy
of \(ft^{-u}\) and vanishing differential there. This
uses the generic smooth point of the divisor and
characteristic zero. We can work in root difference
coordinates. Power covers are étale on the torus.

If \(c\) differs from the vertex coefficient, the
polytope stays the same. All edges away from the vertex
are unchanged. Delete the vertex from its graph and
use the connectedness argument of §2 of the even proof.
The repeated summand has a common vertex over the
remaining vertices. Its change at \(u\) is parallel to
every incident edge, hence zero. No reducedness of the
changed strings through \(u\) has been assumed.

If the vertex coefficient cancels, measure height of
the **loss** from \(u\) as follows. The face is a
product of permutations of ordered blocks of entries.
Within each assign consecutive integral levels in
increasing order of the distinct coordinate values
of \(u\), with equal levels on ties. Evaluate the
difference from \(u\) by these levels, positive for
every other weight. Indeed the rearrangement inequality
gives a unique maximizing vertex and weight differences
are in the root lattice. Each primitive outgoing edge
step has height one. An edge exchanges two neighboring
distinct levels in a block. This follows by sorting
against an exposing functional for the edge, since
only one tie of two slots with different assigned
values can vary on a one-dimensional face.

All first edge steps occur with coefficient one.
The new Newton polytope is exactly the old polytope
cut at height one on the side away from \(u\).
Indeed every other weight is retained, and each vertex
created by the cut is a first edge step. Edges away
from the cut are unchanged or shortened geometric
strings. Edges in the cut join two first steps. Their
difference is a difference of two distinct roots,
which cannot be opposite since both have height one.
It has an entry of absolute value one and is primitive
in the root lattice. Thus each cut edge is a reduced
binomial. This also handles the case where the entire
remaining polytope lies on the cut. Every edge remains
reduced on a torus power cover. Any positive-dimensional
repeated summand would contribute positive length to
some edge. To see this expose an edge of the summand
by a general functional in its normal cone. Any ties
in the other summands are parallel to the same edge.
This contradicts reducedness and proves the codimension
bound also at a prescribed vertex.

Scaling by \(w\) fixes the log gradient but changes the
face value with weight \(A\ne0\), giving another
independent condition. Thus the leading units have
dimension at most \(r-3\).

### The angular comparison

We now check the angular implication, in particular in
the presence of repeated leading letters. Suppose
\[
     \pi D^2 g_0(0)\ne0\quad\text{or}\quad
                         \pi D^3 g_0(0)\ne0,
\]
where \(\pi\) projects the output to \(K\).
Apply §4 of the [bounded-jet argument](A_WALL_SIGN_REVIEW.md)
with the above \(\beta_i\) in the support function. Its
hypotheses are integrality of the full Taylor series,
nonzero radial pairing, the leading dimension bound
and the actual moving target and normal. In particular
it does **not** need a bound on root contacts. To see
the precise role of the assumed nonvanishing, normalize
the radial coordinate to fix \(s^\lambda\) on a power
cover and diagonalize the angular velocities. Their
largest order \(c\) is positive by the dimension
bound. At that scale the first nonconstant order
\(a\) of \(\pi Dg(\epsilon^c X)\) satisfies
\(c\le a\le2c,\ a\le1\). Thus its first map is
at most quadratic. On the fastest displacements one
gets either a low-degree hypersurface dominating the
corresponding section of the angular targets, or
a polynomial parametrization thereof, both excluded
by the top differential in that proof. The top
differential uses just the basis of lowering roots
and the single relation with positive coefficients.
It has the same logarithmic pole cancellation here.

Consequently both projected tensors vanish. Symmetry
and contraction with \(w\) give
\[
           D^2g_0(0)=\lambda^{\otimes2}/t,\qquad
           D^3g_0(0)=\lambda^{\otimes3}/t^2 .
\]
Equivalently the second and third log derivatives
vanish. Homogeneity extends these identities to
unrestricted diagonal variables, and factorization
gives the same identities separately on every
nonconstant Schur block. A real common rescaling
of representatives causes no problem, since only
ratios affect these derivatives.

This is impossible for a nonconstant stripped Schur
block by [the uniform jet identity](A_WALL_JET.md), §8.
The positive-dimensional case is excluded.

If the face is a vertex, the leading gradient puts that
vertex on the line of \(\lambda\). Taking the dominant
representative therefore gives a positive multiple of the
marking or of its dual. In particular the competitor
itself has simple-vertex support. Its primitive lowering
letters all have positive order. In its vertex frame
write \(f\) for the directional pairing with the actual
conormal divided by the vertex monomial. It has order
one and obeys \(x_i\partial_i f=a_i^\mu f\) with
\(a_i^\mu>0\). The derivative \(\partial_i f\) is a
unit by the single lowering term and nonzero root
pairing with \(v\). Thus each order is exactly one.
The vertex determines the target line, while the
height sum fixes the scale. The same implicit
uniqueness and central minus condition as in
[the strict proof](A_STRICT_SECOND_GUIDE.md), §2,
apply. This proves the proposition.

## 2. Application to mixed lists

Take arbitrary strict inputs and weights on genuine walls
with positive labels forming an interval of length at least
two, of which at most two are odd. Use the determinant and
group inputs of [the interval guide](A_WALL_INTERVAL_GUIDE.md).
The marked fold gives a dominant real family on the unique
nonconical branch. Away from the excluded conical loci
the inverse is finite and the generic critical points are
folds. Translations act freely, and the fixed points of any
translated inversion form a finite set. Thus a meridian
there has trivial deck total and sign \((-1)^b\) on
packets, where \(b\) is the number of critical packets
over the general branch point.

For a single wall input, even \(b\) would give another
real packet after removing the marked one. The argument
works over a real closed field of the moving parameters
since the remaining finite set has odd size, and inversion
cannot pair two conjugate effective representatives by
the negative norm test. [The two-odd comparison](A_WALL_TWO_SIGN.md)
rules out \(H>A\). At equality the normal equations
bound every lowering order by one, so in this
same-weight case every order is one. The marked inverse
is unique there, counting its opposite only if the
central minus identifies it, a contradiction. Two such
wall inputs are separated by the identical argument
marking in order of decreasing height and using individual
oddness to get the competitor. The strict cases are
already covered by the strict theorem.

For a strict entry versus one of these walls, always
mark the strict one, even if its height is smaller.
The competing wall input has odd count, so a common
branch would yield a real competitor. The greater-height
exclusion still applies. At equality the strict ray
cannot be a wall vertex line in either orientation.
Section 1 now excludes the competitor. This proves
separate odd meridians with zero total for every retained
entry and hence the joint symmetric conclusion.

For clarity, the two-label higher-height obstruction
uses another proof of a multiplicity estimate from the
[earlier strict work](A_STRICT_PARITY_MULTIPLICITY.md).
The new conclusions here require the group inputs for
actual walls and the opposite-order comparison. The
argument gives neither a single complex fold nor a
general exclusion of higher-height competitors with
many odd labels.
