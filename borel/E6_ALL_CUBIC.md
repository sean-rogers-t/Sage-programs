# The minuscule cubic on an ordered E6 path of arbitrary degree

## 1. Statement

Let \(V\) be the Cartan of simply connected E6, and
\(\Omega=W\omega_1\) the minuscule orbit of size 27.
Take \(m\ge1\), and a general section
\(h\in V\otimes H^0(\mathbb P^1,\mathcal O(m))\).
Let \(f:X\to\mathbb P^1\) be the cyclic cover
\[
              z^3=\prod_{\mu\in\Omega}\mu(h),\qquad
                       z\in\mathcal O(9m).
\]
This is the exceptional ternary subfield when a product of
[total rotations](E6_ALL_CLASSIFICATION.md) is supported on
just the minuscule hyperplanes. Clearing a common pole divisor
of a path introduces only a cube. A constant twist is harmless
for the geometric results.

**Theorem (project deduction).** The geometric generic Jacobian
of this family is simple. For a general path over a number field
there are only finitely many closed points of degree \(d<18m\)
of \(X\) having the same residue field as their image.
The finiteness statement holds over each fixed finite extension,
and its strict range is sharp after a suitable such extension.
The assertion holds for ordered paths as well as Lie paths,
giving an alternative to the
[Lie simplicity proof](E6_ALL_LIE_DEGREES.md), §4.

The distinction is important. On an ordered path the branch
polynomial factors into 27 forms of degree \(m\). An argument
requiring their product to have full symmetric Galois group
cannot apply. We will use only selected **triple** collisions.

## 2. A winding calculation

Work over the complex numbers. There are \(N=27m\) simple
branch points, all with the same local monodromy. The genus
is \(N-2\) by Riemann–Hurwitz. Write \(\tau\) for a deck
generator, \(L=H_1(X,\mathbb Z)\), and \(\langle-,-\rangle\)
for algebraic intersection. There is no invariant rational
homology since the quotient is a sphere. Thus
\(1+\tau+\tau^2=0\) on \(L\), and \(L_{\mathbb Q}\) is a
vector space over \(K=\mathbb Q(\zeta_3)\).

There is a canonical identification after labeling the points
\[
       L/(1-\tau)L \ \simeq\
       \{(a_i)\in\mathbb F_3^N:\textstyle\sum a_i=0\}
                          /\langle\mathbf1\rangle.               \tag{1}
\]
Project a cycle avoiding the ramification points and record the
winding vector around the punctures. Its ambiguity on the sphere
is a multiple of the all-ones vector. Filling any puncture upstairs
adds three times its meridian downstairs. A closed lift has total
winding zero modulo three. Conversely any such vector is
represented by a loop of trivial deck monodromy, so this map
is onto. The kernel contains \((1-\tau)L\), and its index is
exactly right since \(1-\tau\) has determinant \(3^{N-2}\).
Also \((1-\tau)^2=-3\tau\).

The symmetric pairing
\[
               \langle x,(\tau-\tau^{-1})y\rangle\bmod 3
\]
descends to a nondegenerate form in (1). Indeed the inner
operator is \(\tau(1-\tau)\) and the intersection lattice
is unimodular. Thus its radical before passing to the
quotient is exactly \((1-\tau)L\). In the coordinates (1)
this is a nonzero scalar multiple of the dot product.
Every permutation of branch points is realized by an
orientation-preserving homeomorphism of the sphere lifting
to a homeomorphism commuting with \(\tau\), since the
monodromy homomorphism assigns the same element to each
positive meridian. This statement concerns the topology of
one curve. It makes no claim that our algebraic family can
perform all permutations. The form is consequently invariant
under every transposition. Pairing with \(e_i-e_j\) must be
a multiple of the difference of the two coordinates, by the
minus eigenspace of the transposition, and the multiple is
common to all pairs. These differences span, proving the claim.

## 3. Which triple twists occur

Normalize the bilinear form by three times the usual form with
squared root length two. The 27 weights have squared norm four
and pairwise inner products 1 or \(-2\). Select triples of
weights whose three pairings are all 1. Their Gram matrix is
\(3I+\mathbf1\mathbf1^t\), so they are independent. No other
weight lies in their span. Indeed for its three pairings
\(a_i\in\{1,-2\}\) the squared projection is
\(\sum a_i^2/3-(\sum a_i)^2/18<4\).

Take one marked zero of each of the three chosen forms.
Every choice is available by continuation. For a fixed
triple the incidence with three specified distinct points
of \(\mathbb P^1\) is a vector bundle before restriction
to the simple-root open, since the three weights are independent.
Thus this opening is irreducible, giving the transitivity
on the choices. To produce a collision, specialize \(h\)
to have a general value in the common kernel at a chosen
point of the base. All other forms are nonzero there.
The three derivatives are nonzero for general first jet.
There are no other collisions generically. Away from that
point the path values are free by two-point interpolation.
Two simultaneous zeros impose codimension two, and simplicity
for every single polynomial follows by varying its coefficients
with the first value fixed. These arguments include \(m=1\).

Perturbing the value separates the three zeros with distinct
first-order velocities. A loop of the parameter around zero
therefore gives a full twist of the three marked points in
a small disc, with all other points stationary up to isotopy.
This is the Dehn twist about the boundary of the disc: rotate
the inner disc through a full turn, tapering the angle on
an annulus. The boundary has three disjoint lifts of degree
one. The lifted twist is the product of their twists, up to
a deck transformation. Cubing removes any such ambiguity.

## 4. Irreducibility over the cyclotomic field

Let \(\delta\) be one lift of the circle transported back to our
reference fiber. Its image in (1) is the indicator of the three
specified points, up to orientation. It is therefore nonzero.
The corresponding monodromy has a power acting as
\(1+cN_\delta\), where \(c\) is a nonzero integer and
\[
    N_\delta x=\sum_{i=0}^2
       \langle x,\tau^i\delta\rangle\,\tau^i\delta .
\]
Indeed a twist adds one oriented circle per transverse crossing
with the sign of that crossing, the usual
[homological twist formula](https://margalit.droppages.net/papers/homology_dilatations.pdf#page=11).
The three circles are disjoint. Hence \(N_\delta^2=0\),
and every finite-index subgroup of the parameter monodromy
contains such a power for each choice. The operator commutes
with \(\tau\). Its image is the \(K\)-line \(K\delta\), and
its kernel the intersection-orthogonal of that line. The only
rational relation on the three vectors is their sum, while
the three pairing coefficients sum to zero.

Here are the two finite inputs for \(m=1\), obtained by
[exact reflection enumeration and row reduction](tools/check_e6_all_cubic.py).

* The 720 selected triples have indicator rank 26 over
  \(\mathbb F_3\), hence span the sum-zero space before taking
  the quotient by constants.
* Their intersection graph is connected, with every weight used.

Both properties extend to every \(m\). Taking differences of
two triples varying one specified zero gives every within-weight
difference. Modulo these, summing coordinates separately for
each weight reduces spanning to the 27-coordinate problem.
For connectivity one can change a single zero at a time and
choose matching zeros on any common weight of successive
weight triples. Adjacent distinct triples have one or two
points in common. Their dot product is nonzero modulo three,
so their \(K\)-lines are not intersection-orthogonal by §2.

The \(K\)-lines span over characteristic zero. Indeed the
\(\mathbb Z[\tau]\)-span of their integral representatives
surjects in (1), hence also modulo three by
\((1-\tau)^2=-3\tau\). This implies full rational rank.
Every nonzero \(K\)-subspace invariant by a finite-index
subgroup therefore contains at least one such line by the
kernel and image descriptions. Connectivity forces it to
contain them all.

## 5. From monodromy to simplicity

An abelian subvariety at the geometric generic point spreads
over a finite cover of a nonempty open in parameter space.
Its rational homology is invariant under a finite-index
subgroup of the original monodromy. Indeed one may shrink to
make the parameter cover finite étale, and removing a proper
closed subset from the smooth base surjects on fundamental
groups by perturbation of loops. For a Lie path the simple-zero
parameter open contains the ordered family. Intersecting a
finite-index subgroup with the ordered monodromy still gives
finite index in that monodromy. Thus §4 applies in either case.

If the subvariety is nonzero and proper, its homology \(U\)
need not be a \(K\)-space. But \(U+\tau U\) and \(U\cap\tau U\)
are \(K\)-spaces by \(1+\tau+\tau^2=0\), invariant under
the same subgroup. Hence \(L_{\mathbb Q}=U\oplus\tau U\).
This is a direct sum of Hodge structures, with \(\tau\)
acting by the companion matrix of \(x^2+x+1\) on two copies
of \(U\). The two nontrivial deck eigenspaces on
\(H^1(X,\mathcal O_X)\) would have equal dimensions. In fact
\[
 f_*\mathcal O_X=\mathcal O\oplus\mathcal O(-9m)
                           \oplus\mathcal O(-18m)
\]
by the monic equation. The dimensions are \(9m-1\) and
\(18m-1\), a contradiction. This proves geometric generic
simplicity without an assertion about the full endomorphism ring.

## 6. Arithmetic range

Apply the [closed direction argument](E6_ALL_LIE_DEGREES.md),
§4, to the relative Abel images \(W_d\). At the geometric
generic point no such image for \(d<18m<27m-2\) contains a
positive-dimensional abelian translate, so all these absences
hold on one nonempty Zariski open. A prime divisor preserving
its residue field projects to \(d\) distinct geometric points.
They impose independent conditions on the pullbacks of
degree \(18m-2\) forms in \(K_X=f^*\mathcal O(18m-2)\).
Riemann–Roch therefore gives a unique effective representative.
Mordell–Lang gives finiteness of the rational Abel images,
proving the claim. The [degree \(18m\) pencil](E6_ALL_LIE_REVIEW.md)
applies unchanged after a finite extension on the ordered family.
This shows sharpness for this subcover. Simplicity on each
arithmetic specialization has not been used or asserted.

**Ordered endpoint without extending constants.** There is an
even simpler pencil for an ordered path on any smooth projective
geometrically integral base \(Y\) with the path conventions of
[the general curve proof](E6_ALL_PATH_PENCILS.md). Take \(b\)
to be the product of nine of the weight sections, a section of
\(\mathcal O_Y(9A)\). At each of the \(9m\) simple zeros of
\(b\), the function \(z/b\) has order \(1-3=-2\) upstairs.
It has no other pole. This gives a degree \(18m\) map to the
projective line defined over the split ground field, even with
a constant twist. A general fiber has distinct projections
since \(z\) is specified by the projected point and the
parameter. By Hilbert irreducibility infinitely many rational
parameters give primes of degree \(18m\) with unchanged residue
field. This works whenever the minuscule cubic occurs. The
general curve proof gives the corresponding strict finiteness
range without assuming \(Y\) rational.
