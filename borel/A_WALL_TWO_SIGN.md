# Two odd labels. Excluding excess height on the real branch

This is a project deduction. The character input is the type A
Schur alternant. The [one odd difference argument](REGULAR_REAL_ODDNESS.md)
is used for smooth components. We give the confluent calculation
at two odd differences, including repeated real letters. All
field arguments below work over a real closed field.

## 1. A two-cluster lemma

Let \(f\) be a Schur polynomial on \(l\) letters whose partition
has exactly two odd adjacent differences. In particular \(l\ge3\).
Strip off the common power of the product and let
\[
    M(t)=(t^{p_1},\ldots,t^{p_l})^t,\qquad
             0=p_1<\cdots<p_l .
\]
The superscript \(t\) on a vector means transpose.
Exactly two successive gaps are even. At a singular zero
on nonzero real letters the following are necessary.

* There are exactly two distinct letter values \(x,y\),
  up to permutation with multiplicities \(p\ge2,\ q\ge1\),
  respectively, \(p+q=l\). Their ratio belongs to a finite
  list depending only on the exponents.
* The logarithmic Hessian has rank at least two. Up to
  multiplication by a nonzero scalar it belongs to a
  finite list.

We first bound the evaluation rank. For a cluster \(x\) of
multiplicity \(p\) take the \(p\) columns
\(M_h(x)=M^{(h)}(x)/h!\) for \(0\le h<p\).
The determinant divided by the corresponding Vandermonde
determinant is the Schur value. The denominator after this
replacement is a unit.

By Descartes on the two signs, every nonzero combination of
the \(l\) monomials has at most \(l+1\) nonzero real roots
with multiplicity. Each odd gap contributes one variation
over the two sign lists and each even gap at most two.
One can insert missing coefficient signs before counting.
Delete an interior endpoint of one even gap. Such an endpoint
exists, including when the two even gaps are adjacent.
The remaining \(l-1\) terms have at most one even gap,
since merging an even gap with either kind preserves the
parity of the other gap. The new bound is \(l-1\).
If the evaluation matrix had corank at least two, a
nonzero combination omitting this term would vanish
with all \(l\) prescribed multiplicities, impossible.
It has corank exactly one.

Also there is a subsystem of \(l-2\) terms giving an
alternating list of exponent parities. From the shortened
list, delete one endpoint of its one even gap if present.
Thus **any** \(l-2\) confluent columns obtained by shortening
clusters at their upper ends are independent by the same
argument, the bound now being \(l-3\).

Write \(P\) for the nonzero combination annihilating all
columns and \(c\) for their unique dependence, both up to
scale. At a cluster \(x\) of size \(p\), differentiate by
moving the entire cluster. Modulo the original columns,
only its last column moves, by \(pM_p(x)\).
The derivative of the determinant is a common nonzero scalar
times \(p\,c_{x,p-1} P^{(p)}(x)/p!\), by the rank-one
adjugate. Thus every nonzero last coefficient in \(c\)
costs one *extra* root of \(P\) at a singular point.
There is room for at most one. At most one last coefficient
can be zero, since dropping two last columns leaves
independent columns. A single cluster is impossible by
the Wronskian of the distinct powers at a nonzero point.
Consequently exactly two clusters occur, one with last
coefficient zero, called \(x\), and the other called \(y\).
The zeros of \(P\) have orders **exactly** \(p,q+1\)
there. The multiplicity \(p\) is at least two, since
otherwise the dependence is entirely within a single
cluster, again impossible by the Wronskian. Moreover
\(c_{x,p-2}\ne0\) by dropping the last two columns there.
Homogeneity and \(f(1,\ldots,1)>0\) give only finitely
many ratios via \(f(1^p,(y/x)^q)=0\), using powers here
to record repetition.

For the Hessian, use variations \(h_1,\ldots,h_p\) of
the \(x\) letters. To divide out their internal Vandermonde
exactly, replace the cluster columns by the coefficients
in degrees \(0,\ldots,p-1\) of the vector remainder
\[
           M(x+z)\pmod{\prod_{i=1}^p(z-h_i)}.
\]
Evaluation at \(z=h_i\) proves this formula off coincidences
and hence everywhere after cancellation. The remaining
Vandermonde is a unit. When \(\sum h_i=0\), there is
no linear change. The quadratic changes are
\(-e_2(h) M_p(x)\) in the penultimate column and
\(-e_2(h) M_{p+1}(x)\) in the last, by reducing
\(z^p,z^{p+1}\). Only the former contributes to the
quadratic determinant, since \(c_{x,p-1}=0\).
It is a nonzero multiple of
\(-e_2(h)=\tfrac12\sum h_i^2\).

Move the other cluster together by \(t\). In its column
\(j\) the new coefficient of degree \(a\) in \(t\)
is \(\binom{j+a}a M_{j+a}(y)\). All columns occurring
through degree two lie in the hyperplane annihilated by
\(P\), except for the quadratic correction
\(\binom{q+1}2 M_{q+1}(y)\) to its last column.
This gives a nonzero quadratic term by \(c_{y,q-1}\ne0\).
The mixed terms with the sum-zero \(x\) variations vanish
by permutation symmetry. The Hessian therefore has rank
at least \(p\), in particular at least two.
The ordinary and log Hessians are congruent at a critical
point of the polynomial. The scalar direction is already
in the kernel by homogeneity. Restricting to the sum-zero
space does not change the rank. The finite ratio list proves
the claim about the Hessians.

## 2. Excluding greater height

Use \(G=\mathrm{SL}_n,\ n\ge5\), and a simple vertex marking
\(\lambda\) with at least two consecutive positive labels
and none elsewhere. This includes every strict marking.
Its direction is never a root. Indeed the dominant root
has support \(\{1,n-1\}\). Use the real marked branch and
general \(v\in\mathbb P(\lambda^\perp)\) from
[the comparison](A_WALL_EVEN_SIGNS.md).
Suppose a competing irreducible \(\mu\), with at most
two odd Dynkin labels, has the same target and conormal
over the marked parameters. Its monomial height \(H\)
cannot exceed the marked height \(A\).

Otherwise, after multiplying the competitor's character
by \(\epsilon^H\), the reduced gradient is zero. The value
is zero too by Euler in the exposing direction, since
\(H>0\). Thus we have a real singular zero of the
exposed face character. Its Hessian kills \(v\) by
the reduced conormal equation. On the face, up to a
nonvanishing monomial, that character is a product of
Schur polynomials on disjoint blocks. The adjacent
differences in each block are consecutive Dynkin labels
in its sorted order, so at most two odd differences
occur among all the factors.

An all-even block has no real torus zero by Descartes.
A block with one odd difference has only smooth zeros by
[confluent interpolation](REGULAR_REAL_ODDNESS.md).
If just one block vanishes at a singular zero it must
have exactly two odd differences. The lemma makes the
Hessian kernel a member of a finite list of subspaces
of codimension at least two in the full Cartan. Neither
the monomial nor the nonzero factors affect the kernel.
This is impossible for general \(v\) in a hyperplane.

The only remaining case has two vanishing blocks, each
having one odd difference. Their zeros are smooth and
their log gradients are independent on different blocks,
including modulo common scalar. Now apply the
[two-factor argument](A_WALL_RANK_TWO.md). The rank-two
Hessian forces the leading units to be dense on the
intersection component, with \(\lambda\) normal along it.
At least one factor would have constant projective log
gradient there. This would give a binomial factor with a
root normal, annihilating the general \(v\), impossible.
This concludes the greater-height exclusion.

In particular, among the indicated simple vertices with
at most two odd labels, mark in order of decreasing \(A\)
as in [the real face proof](A_WALL_EVEN_SIGNS.md), §1.
The equality argument there only uses the simple-vertex
normal equations and a real effective competitor. For
a self-dual weight of central order two, complex conjugation
cannot exchange the two effective representatives of a
real packet, since it would give
\(|s^\mu|^2=-1\). Hence the same argument proves individual
oddness and pairwise distinctness up to the prescribed
identifications. Comparison with an arbitrary strictly
dominant member in the other height order needs a separate
equal-height argument.
