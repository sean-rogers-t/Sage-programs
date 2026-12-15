# The first interval walls with three odd labels

Here we finish the comparison for \(n=5\) when the support
is a single interval of length at least two. We work with
the actual normalized trace maps as in
[the interval guide](A_WALL_INTERVAL_GUIDE.md).
All deductions here are internal. In particular we do not
make an assertion about disconnected supports in this note.

## 1. A higher-height obstruction with one outside letter

Let the **competing** input \(\mu\) have three odd
labels on consecutive nodes and the fourth label zero.
Let the marked weight \(\lambda\) be strict or have
support of length three on consecutive nodes. The only
possible repetition in the entries of \(\lambda\)
is a single pair.

Suppose a real critical family has competing height
\(H>A\) in [the marked comparison](A_WALL_EQUAL.md).
The exposed character must vanish through order two
by the [rank and projection proof](A_WALL_RANK_TWO.md).
Here we can also see the restrictions directly.
The total size of the growth blocks is five and the face
is proper. Two or more nonconstant blocks can only have
sizes \(2,2\) or \(2,3\). A two-letter block has at
most a simple zero. A three-letter block with a double
zero has two odd gaps in the ordinary Dynkin labels by
[the two-cluster calculation](A_WALL_TWO_SIGN.md).
This would require both of those odd labels and the
odd label internal to the other block, with an inactive
cut **between** them. That is impossible on the prescribed
support. A single block through size three or one with
at most two odd labels has order at most two by the same
calculation and its [alternative](A_WALL_RANK_TWO.md).
Thus four letters are in one block, including all three
odd labels, and the fifth is alone.

By opposition and inversion put that last letter at
the small end. Its normalized letter \(t\) tends to zero.
An overall sign change of the competing gradient does
not affect the following direction tests. After a
common shift the increasing numerator exponents are
\[
                 0,b_1,b_2,b_3,b_4,\quad b_1=1,
\]
with all four \(b_i\) odd. Expand in \(t\) as in
[the four-letter smoothing calculation](A_STRICT_END_SMOOTHING.md).
Retain the common monomial and the invertible denominator
factors as a prefactor. The first coefficient has exponents
\(b_1,b_2,b_3,b_4\) on the four letters. It is a unit times
the product of all pair sums, by the Vandermonde on squares
and positivity of Schur polynomials on positive arguments.
The next coefficient \(R\), up to its fixed sign, uses the
exponents \(0,b_2,b_3,b_4\). Higher terms have strictly
larger orders than \(t\), including after logarithmic
differentiation. All leading letters on the block are
nonzero real up to common scaling.

A zero of multiplicity at least three now requires either
a split \(2+2\) or a split \(3+1\) at two opposite letter
values. Indeed each group with a fixed absolute value
contributes the product of the two sign counts to the
number of vanishing pair sums. In centered log coordinates
on the block the vanishing factors are units times
the linear differences across the split.

**Two and two.** At \(1,1,-1,-1\) the next coefficient
vanishes with a nonzero derivative along the relative
mean of the two sign clusters. This follows by replacing
one first-derivative column in the confluent alternant
by the second derivative, as in the cited smoothing
calculation. Its gradient has equal entries on both
pairs, so it cannot give the marked leading direction.
The four linear differences form a cycle with every
three independent modulo translation. Thus the product
obstruction of that calculation applies, since the
general limiting conormal avoids every root hyperplane.

**Three and one.** Here the next coefficient at
\(1,1,1,-1\) is nonzero. In the notation
\(A_j=(b_2^j,b_3^j,b_4^j)^t\), its confluent columns
up to nonzero factors are
\[
           (1,A_0),\quad(0,A_1),\quad(0,A_2),\quad(1,-A_0),
\]
independent by Vandermonde. Use coordinates \(Z\) consisting
of the three log differences across the split. If their
minimum order \(s\) is less than the order of \(t\), the
Hessian equation gives
\[
             D^2(Z_1 Z_2 Z_3)(\bar Z)\,v=0
\]
on these coordinates, where \(\bar Z\) is the nonzero
leading vector after division by \(\epsilon^s\) and \(v\)
is evaluated on the three differences. Indeed the first
gradient has order at least \(2s\) after the common
monomial is removed, so differentiating the prefactor
cannot affect the Hessian at order \(s\).
By cubic symmetry the displayed matrix-vector product
equals \(D^2(Z_1 Z_2 Z_3)(v)\bar Z\). The latter matrix
has determinant \(2v_1v_2v_3\ne0\) in the indicated
coordinates. This is impossible.

Otherwise the first gradient has order strictly greater
than that of \(t\), including when \(Z=0\) identically.
The leading gradient comes from the **entire** next term
including its prefactor. It is nonzero, since its growth
weight is the extremal weight minus one in the outside
direction. Indeed, with the outside letter small and the
remaining letters fixed, the highest power at infinity
in \(1/t\) is
\[
             \frac{d_1+2d_2+3d_3}{5}\ \ge\ 6/5 .
\]
This follows by centering the partition with last
label zero. The exponent on the next term is therefore
still nonzero. Equivalently pair its gradient with the
growth direction. The next term is symmetric on the
four letters, hence has equal derivatives on the triple.
It cannot give the marked leading direction either.
This proves the higher-height obstruction in both cases.

## 2. Joint use

For one of the three-label wall weights just considered,
mark it against itself. Greater height is impossible by
§1 and equal height is the unique vertex argument.
Hence its branch count is odd. Compare two of these
weights by marking in order of decreasing height.

Compare with a strict input by marking the strict one.
Section 1 applies irrespective of the order of the
heights. At equal height apply the
[nonvertex exclusion](A_WALL_EQUAL.md). Finally compare
with a wall having at most two odd labels by marking
the **three-odd** member, of support length three. The
[other higher-height proof](A_WALL_TWO_SIGN.md) applies
on the competing side. If its supporting vertex is on
the marked line in either orientation, then its support
also has length three. In that case we may instead mark
in decreasing height since both greater-height arguments
are available in both directions. Otherwise the
nonvertex exclusion in five letters applies.

The marked inputs in these comparisons, together with the
strict case and the earlier two-odd case, exhaust the
interval supports of length at least two for \(n=5\).
Thus on this full family, including mixed lists, the
packet signs are separately available at zero total.
The group argument in the interval guide gives the
assertion on actual inverse points.
