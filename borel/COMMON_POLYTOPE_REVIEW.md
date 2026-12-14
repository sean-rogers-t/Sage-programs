# Independent checks on the generic Weyl-polytope result

This note audits [the common polytope theorem](COMMON_POLYTOPE.md).
It includes a different derivation of the line genus and affine
branch degree, an independent E8 count and an obstruction for
**every odd** dilate of the E8 \(\rho\)-polytope. The volume
and boundary-volume numbers themselves are already recoverable
from published tables, as detailed in §4.

## 1. The family and its critical divisors

The multiplicities are complex affine parameters until the
last specialization. All conclusions for actual representations
are on the specified open set of nonnegative integer tuples.
The parameter space contains the directions used in
[the shared perturbation](COMMON_QUADRATIC_PERTURBATION.md).
In particular \(\chi_{V_j}^2\) uses \(V_j\otimes V_j\), whose
weights lie in the doubled orbit hull. One may split off these
directions by linear algebra. In the argument with all parameters
present the added common polynomial cancels in the difference of
two offsets. The universal determinant remains irreducible on the
free chart by its unit top coefficient and the same off-diagonal
test over the complementary parameter field. Vertical divisors
over those extra parameters cannot divide a polynomial with unit
top coefficient. This supplies a full-family open.

One can also check the conical and incidence issues using full
matrices. The hypotheses already allow **all** quadratics in
the fundamental characters \(u_j\), by averaging \(2\omega_i\)
and \(2\omega_j\). At each free point the first differential
and the symmetric log Hessian are therefore arbitrary and
independent before trace scaling. The universal incidence
over that point for singular Hessian is an affine bundle
locally over the product of a covector with the symmetric
determinant hypersurface. At corank one the covector
pairs nontrivially with the kernel on a dense open.
This condition survives dividing by the trace scalar.
The bad incidence has dimension at most parameter dimension
plus \(r-2\). A conical divisor would have zero pairing
at generic points, by the radial tangent direction.
Separability at a branch and corank one identify the normal
with the Hessian kernel. These estimates exclude conical
free branch components on a parameter open.

At a generic nonfree divisor the stabilizer in log coordinates
acts by a single reflection. Indeed elements fixing a divisor
pointwise have fixed subspace of codimension at most one in
the reflection representation, and the only nonidentity
possibility at a given hyperplane is that reflection. This
applies on translated components too. In local quotient
coordinates \(s=x_1^2,x_2,\ldots,x_r\), prescribe the
two-jet of the character to agree with
\(s+\sum_{i>1} x_i^2\) at the chosen point, with local
coordinates centered there. All two-jets are available since
the \(u_i\) are also coordinates on the smooth quotient.
Upstairs the Hessian is invertible. Thus these divisors
cannot be components of the critical locus generically.

With degree four allowed, the two-point evaluation argument
requires only gradients and Hessians. Arbitrary *values*
at both points together with all those derivatives are not
needed. The first and second derivatives along their line
are prescribed by a cubic derivative in one variable.
The transverse terms of degrees one and two use, respectively,
cubics and linear polynomials along that line. This is
surjective onto both sets of derivatives. With points in
distinct Weyl orbits the resulting incidence is irreducible
because over the irreducible pair base it is locally a
product with affine space and two irreducible symmetric
determinant loci. The latter consist of all \(AA^t\)
with \(A\) of size \(r\) by \(r-1\), by congruence over
\(\mathbb C\).

To check the descent of this irreducibility, let \(K\) be
the parameter function field and \(X\) the free critical
locus over \(K\). Its geometric components have dimension
\(r-1\), positive in the rank range here. In
\(X_{\bar K}\times X_{\bar K}\), each product of two
components still has a dense open after removing the
Weyl orbit diagonals. With more than one component the
unions indexed by equal and by unequal components would
be proper closed subsets after restriction, each Galois
stable, covering the full pair incidence. They descend
over \(K\), contradicting irreducibility of its generic
fiber over \(K\). Geometric irreducibility spreads to a
nonempty open by the [Stacks Project, §37.27](https://stacks.math.columbia.edu/tag/0553).

## 2. A calculation by adjunction

The monomial on each face is available in the invariant
system because one Weyl orbit meets the face in just one
point. After division by that unit the constant parameter
excludes all critical zeros generically. This holds
simultaneously on finitely many faces. The constant section
and the gradient sections thus have no common zero on
the projective toric variety \(X_\Delta\). On a boundary
orbit at positive height, Euler contraction would force a
zero of the face polynomial, and the tangential components
would force a singular zero. Ampleness of the polytope
divisor \(D\) and properness make the morphism finite.
Its affine preimage is precisely the torus because zero
is interior. Thus a line has no missing finite sheets.

Use the usual [toric divisor and polytope formulas](https://dacox.people.amherst.edu/toric.html).
A general line pulls back to the complete intersection
of \(r-1\) members of the given linear system of class \(D\).
Irreducibility follows by Bertini, since successive maps
are finite and the image has dimension at least two before
the last cut. One may also restrict this argument to the
smooth locus. The singular locus of the normal ambient
variety has codimension at least two, so its finite image
misses the general line and adds no component to this
complete intersection. The same argument with ordinary
Bertini smoothness gives a smooth curve \(C\). In rank
one the smooth toric curve itself is used. The Bertini
inputs are the usual [irreducibility and smoothness results](https://encyclopediaofmath.org/wiki/Bertini_theorems)
over \(\mathbb C\).

Write \(D_F\) for a toric boundary divisor. A torus volume
form has simple poles along every \(D_F\) and no other
divisor, giving \(K_X=-\sum D_F\). We need this formula
only near \(C\). By adjunction,
\[
   2g(C)-2=(K_X+(r-1)D)\cdot D^{r-1}
           =(r-1)N-\sum_F n_F .
\]
Here \(D^r=N\), and \(D_F D^{r-1}=n_F\) uses the saturated
lattice parallel to the facet. In particular a lattice
generated by differences of the chosen support could give
an incorrect normalization.

Each of the \(n_F\) intersections with \(D_F\) has local
degree \(h_F\) over infinity, because the facet map is
generically étale in characteristic zero and the constant
section vanishes to order \(h_F\). Thus
\(\sum h_F n_F=N\). Riemann–Hurwitz gives total
ramification \((r+1)N-\sum n_F\), of which
\(N-\sum n_F\) is at infinity. This gives **\(rN\)**
in the affine chart without computing a Jacobian pole.
The simple-branch statement is essential to read this
as the degree of the reduced branch. On a general line
the images of ramification points are distinct and the
affine ramification is simple by the perturbation theorem
and §1.

## 3. Counting by products of reflections

Run the [independent SageMath checker](tools/check_e8_all_polytope_review.py)
from this directory. It uses Sage's root lattices and GAP
conjugacy representatives in the root permutation action.

~~~sh
sage -python tools/check_e8_all_polytope_review.py
~~~

We compute each required volume directly, including E8
itself. The starting point is the standard identity
\[
         \operatorname{conv}(W\rho)
               =\sum_{\alpha>0}[-\alpha/2,\alpha/2].
\]
For example their support functions agree on the
dominant chamber, and both sets are invariant. Lattice
volume is the sum of the absolute maximal minors of
the positive-root matrix in the lattice basis. See
[Chapuy–Douvropoulos, §8.3, equation (49)](https://arxiv.org/pdf/2012.04519#page=42)
for the zonotope formula and the related reflection
subgroup approach.

Here is the alternative count used in the script. In
rank \(s\), write \(C\) for the simply-laced Cartan
matrix and \(A\) for a square matrix of \(s\) positive
root columns \(\alpha_i\) in simple-root coordinates.
Take \(w=s_{\alpha_1}\cdots s_{\alpha_s}\). Then
\[
                     \det(1-w)=\det(C)\det(A)^2 .
\]
Indeed expand \(1-w\) as the sum of successive
prefix products times \(1-s_{\alpha_i}\). The latter
is \(\alpha_i\alpha_i^t C\). The resulting matrix
of transformed columns has \(i\)-th column equal to
\(\alpha_i\) plus a linear combination of preceding
columns of \(A\). Thus it is \(A\) times a unit
triangular matrix. This argument also covers singular
\(A\). It follows that ordinary root-lattice volume is
\[
       \frac1{s!}\sum_{\text{ordered reflection words of length }s}
                          \sqrt{\det(1-w)/\det C}.
\]
A nonzero summand comes from a basis, so all its roots
are distinct and every ordering is counted.

The checker starts at the identity and counts words by
conjugacy class. From a representative of a class
multiply by each reflection. The transition counts are
independent of representative because conjugation
permutes all reflections. The script checks that
cycle type on the roots together with the histogram
of \((\alpha,w\alpha)\) distinguishes the conjugacy
classes for each group used. For E8 this needs only
112 states. As a separate square-minor test it verifies
\(\sum \det(A)^2=\det(M^tM/2)\) over unordered bases,
where \(M\) lists **all** roots in rows. This is
Cauchy–Binet on the positive-root matrix.

The E8 result by lattice index is as follows.

| Index | Unordered positive-root bases |
|---:|---:|
| 1 | 273643237440 |
| 2 | 64294456320 |
| 3 | 7276236480 |
| 4 | 3033892800 |
| 5 | 189000000 |
| 6 | 156764160 |
| 8 | 12625200 |
| 9 | 907200 |
| 16 | 2025 |

Weighting the counts by the index gives the lattice
volume \(438191214480\). The following are the facet
contributions at \(d=1\). Deleting a node gives the
root system of the segments parallel to that facet.
The ambient E8 lattice is the root lattice, so the
parallel lattice has exactly the remaining simple roots
as basis. For disconnected diagrams multiply ordinary
lattice volumes before the factor \(7!\). The stabilizer
of the outward normal is the indicated parabolic group.

| Deleted | Type | Number | \(n_F\) | Contribution to \(L\) |
|---:|---|---:|---:|---:|
| 1 | D7 | 2160 | 41686686720 | 90043243315200 |
| 2 | A7 | 17280 | 1321205760 | 22830435532800 |
| 3 | A6+A1 | 69120 | 84707280 | 5854967193600 |
| 4 | A4+A2+A1 | 483840 | 1890000 | 914457600000 |
| 5 | A4+A3 | 241920 | 10080000 | 2438553600000 |
| 6 | D5+A2 | 60480 | 119024640 | 7198610227200 |
| 7 | E6+A1 | 6720 | 4513501440 | 30330729676800 |
| 8 | E7 | 240 | 1252209974400 | 300530393856000 |

The heights at \(d=1\) are \(46,68,91,135,110,84,57,29\).
The independent E8 volume matches the facet contributions
weighted by these heights, a further check. Dilation gives
\[
      N=17667869767833600\,d^8,\qquad
      L=460141391001600\,d^7.
\]
For **even** positive \(d\), the generic sum has ordered
affine branch degree \(141342958142668800\,d^8\) and
general line genus
\[
             1+61837544187417600\,d^8
                        -230070695500800\,d^7.
\]
Already \(d=1\) includes all \(4\omega_i\) by the
inverse Cartan inequalities in the checker, so the
irreducibility conclusion applies throughout the even
family, including \(d=2\).

## 4. Published numerical cross-check

The E8 volume in the root lattice and the total number
of bases already occur in [De Concini–Procesi, §2.4,
p. 56](https://webusers.imj-prg.fr/~julien.marche/Ref_GL_GT/De%20Concini_Procesi.pdf#page=77).
Both numerical inputs \(N,L\) also follow from [Schützer,
*Journal of Lie Theory* 22 (2012), Table 4, p. 826](https://www.heldermann-verlag.de/jlt/jlt22/schula2e.pdf#page=10).
For E8 the top coefficients in the Ehrhart polynomial of
\(\operatorname{conv}W\rho\) are \(438191214480\) and
\(45648947520\). The first becomes \(N(1)\) after
multiplication by \(8!\). By Ehrhart reciprocity the
boundary count has twice the second coefficient in
degree seven. The leading boundary term also equals the
sum of the facet lattice volumes, since their pairwise
intersections are lower dimensional. Consequently
\(2\cdot7!\cdot45648947520=L(1)\). The calculation
in §3 used neither table. These published numbers do
not by themselves describe a Springer–Cayley branch.

## 5. Why the parity matters for E8

There is a converse for **full volume** in this family.
Let \(d\ge1\) be odd. Every dominant torus logarithmic
gradient of a Weyl-invariant Laurent polynomial supported
in \(d\operatorname{conv}(W\rho)\) has generic degree
**strictly less** than \(N(d)\).

Choose two nonadjacent simple nodes \(i,j\). Expose the
square by a dominant covector with just those two zero
nodes. Its lattice points are
\(d\rho-a\alpha_i-b\alpha_j\), \(0\le a,b\le d\)
integral, because \(P=Q\) in E8. In lowering letters
\(x,y\) the face polynomial up to its vertex monomial is
\(\sum c_{ab}x^a y^b\). The two commuting reflections
give
\[
           c_{ab}=c_{d-a,b}=c_{a,d-b}.
\]
For odd \(d\) this forces divisibility by both \(1+x\)
and \(1+y\), hence by their product. At \(x=y=-1\)
the face polynomial and every first derivative vanish,
also when the whole face sum is zero. Thus the projective
linear system of the constant and gradient sections has
a base point.

Here is the strictness argument, which allows a base
locus of positive dimension. On the closure of the
graph of the rational map let \(A\) be the pullback
of the ample polytope divisor and \(B\) the pullback
of the target hyperplane class. The pulled-back base
ideal is the ideal of an effective Cartier divisor
\(E\) with \(A-B=E\), since the graph is the blowup
of that ideal. Equivalently, on the graph chart of
one nonzero projective coordinate all other sections
are multiples of its chosen section. The common
factor vanishes along the preimage of the base locus,
so \(E\ne0\) by proper surjectivity of the projection.
Both classes are nef, and \(A+B\) is ample by restriction
from the product. Thus
\[
  N(d)-\deg F=A^8-B^8
       =E\cdot\sum_{j=0}^7 A^j B^{7-j}>0.
\]
Indeed each summand is nonnegative, and their binomially
weighted sum is positive by ampleness. Dominance gives
\(B^8=\deg F\), and the graph is birational to the source.

This proof uses only a pair of nonadjacent simple roots
spanning their saturated rank-two lattice in \(P\).
It applies in any type with such a pair, replacing eight
by the rank. It gives a strict loss, without computing
the odd-dilate correction or claiming that the affine
torus map must be nonfinite.

## 6. Large invariant polytopes on connected reductive groups

Here is a consequence combining the two perturbation arguments.
Let \(G\) be any connected complex reductive algebraic group
of positive rank \(r\), with torus \(T\), character lattice
\(M=X^*(T)\) and Weyl group \(W\). Let \(\Delta_0\) be a
full-dimensional \(W\)-invariant lattice polytope with zero
in its **interior**. For every sufficiently large \(d\)
divisible by \(|W|\), put \(\Delta=d\Delta_0\). For each
fixed finite list of representations supported in \(\Delta\),
vary the multiplicities of all irreducibles of \(G\) with
highest weight in \(\Delta\) in a common summand. Identify
entries differing by constants in their characters.

**Corollary (project deduction).** On a nonempty Zariski open
of these multiplicities, with the same interpretation at
nonnegative integers, all conclusions of
[the polytope theorem](COMMON_POLYTOPE.md) hold with lattice
\(M\). In particular the common degree is
\(N=r!\operatorname{vol}_M\Delta\), the reduced affine
branch of each entry has degree \(rN\), and the general
line genus is
\[
              1+\frac{(r-1)N-\sum_F n_F}{2}.
\]
The branch is irreducible for \(r\ge2\). The common ordered
inverse group is the full product of the symmetric groups
on actual inverses, also after passage to the common
quotient and Lie algebra. The threshold for \(d\) may
depend on \(G,\Delta_0\). The parameter open may depend
on the list. The normalization uses the trace form on
the **entire** Lie algebra including its center.

**Proof.** Use the finite character coordinates \(z_j\)
constructed in [the central-quotient and reductive
extensions](COMMON_QUADRATIC_REVIEW.md), §§5–6. These are
genuine characters with zero first derivative at 1. They
give a finite map from \(T\) to affine \(r\)-space,
generically étale. In rank one use the indicated coordinates
on \(\mathrm{SL}_2,\mathrm{PGL}_2,\mathbb G_m\).
For rank at least two impose a further open condition in the
choice of the linear projection there. For each reflection
fixed divisor take one general point of it above a smooth
point of \(X=T/W\) off the identity class. This is possible
because the quotient is finite and normal, the divisor has
positive dimension and its generic stabilizer is a single
reflection. The map \(U\) preceding the projection in that
construction has injective differential on the smooth
quotient locus off the identity. Require the projection
to be invertible on these finitely many chosen tangent
images. The condition is open and nonempty simultaneously,
so positive integral coefficients can still be chosen.
In rank one the standard semisimple coordinates are global
quotient coordinates, and the torus has no reflection walls.

For large \(d\) the finite list of supports of products
of the \(z_j\) through total degree four lies in \(\Delta\).
Here zero interior is important in central directions.
The space of allowed characters is the invariant Laurent
space on this support by highest-weight triangularity,
also with central characters. In particular all the
polynomial directions through degree four occur.
The \(z_j\) are algebraically independent by finiteness,
so the directions used in the shared perturbation are
independent. The remaining common parameters can be retained
in that argument. The extra terms are polynomials in
torus letters, are rational in the étale differential
frame and cancel between the two offsets. In the moving
zero-section argument one scales these extra offsets along
with each fixed entry. Equivalently use the argument for
each fixed value of the extra parameters and the universal
dimension estimates of §1. Even where the offset has
nonzero first derivative at 1, an étale preimage of zero
persists on a nonempty parameter open by the argument in
§6 of the reductive extension.

For a face exposed by \(p\), take one maximizing lattice
vertex and average over the stabilizer \(W_p\), scaling by
\(d\). This is integral because \(|W_p|\) divides \(d\).
It belongs to the face and its Weyl orbit meets it just
there. Indeed every maximizing member of a Weyl orbit
belongs to the same \(W_p\)-orbit. To see this, take \(p\)
dominant and move a maximizing member to dominance under
its zero-root subsystem. Any remaining negative simple
label would strictly improve the pairing by reflection.
Uniqueness of the dominant orbit representative proves
the assertion, since the Weyl group acts trivially on
the center. Thus the boundary and finite-map arguments
of §2 apply.

On the open where \(dz\) is invertible, the full gradient
and Hessian argument of §1 applies in the \(z\)-frame.
With a matrix trace normalization \(C^{-1}\) the normal
becomes \(Cv\) and its pairing with the position \(C^{-1}y\)
is still \(y(v)\) by self-adjointness. The additional
free divisors at which \(dz\) degenerates do not occur
in the critical determinant for general parameters, by
the corank-one calculation in §5 of the central-quotient
extension. It applies unchanged with extra Laurent offsets.
On reflection divisors the chosen \(z\) are generically
local quotient coordinates by construction, giving the
wall Hessian test of §1. In the two-point argument omit
pairs with \(z(t)=z(t')\). By finiteness these pairs
cannot contain any product of two positive-dimensional
components. Thus the same geometric irreducibility proof
works. The adjunction and pole computations of §2 require
no changes. The full product assertion uses precisely the
normalization and separation argument of the reductive
extension.

## 7. The lattice of regular E8 labels attaining full degree

The [regular-weight criterion](COMMON_POLYTOPE_E8.md)
has an arithmetic consequence. Use the free lattice
\(\mathbb Z^8\) of Dynkin labels and let \(K\) be the
sublattice cut out by the eligible path congruences.
The actual application here is to **positive labels**.
Zero labels in \(K\) are not being used to draw any
conclusions on singular walls.

**Corollary (project deduction).** The invariant factors
of \(\mathbb Z^8/K\) are
\[
                  2,\quad 6,\quad
                  60,\quad60,\quad60,\quad60,\quad60,\quad420.
\]
Thus the proportion of regular label vectors in
\(\{1,\ldots,B\}^8\) allowing the general character to
attain full degree tends to
\[
                              \frac1{3\,919\,104\,000\,000}.
\]
This density concerns the choice of polytope. Within a
successful polytope the allowed general multiplicities
still have density one in their own integer boxes.

For a fixed positive vector \(d\), the least successful
positive dilation is
\[
      \operatorname{lcm}_{J=(j_1,\ldots,j_s)}
             \frac{s+1}{\gcd(s+1,\sum_{a=1}^s a\,d_{j_a})},
\]
over eligible paths. All and only its positive multiples
work. It divides 420, attained for \(\rho+\omega_4\).
Indeed paths \(134,24,1342,245678\) then require divisibility
by \(4,3,5,7\), respectively.

### Two computations of the quotient

Up to reversal, the number of eligible paths with
\(1,2,3,4,5,6\) nodes is \(8,7,7,6,3,1\) respectively,
and there are none longer. First work prime by prime.

* Modulo two all labels vanish. Modulo four the three-node
  tests then require equality of the two endpoint labels.
  Sharing these equalities across the diagram makes the
  residues constant on each color class of its bipartition,
  with independent values zero or two. Thus the 2-primary
  quotient has six factors of order four and two of
  order two.
* Modulo three the edge tests require a common residue,
  leaving seven factors of order three. The five-node
  tests modulo six add nothing because the labels are even
  and \(1+2+3+4+5\) is divisible by three.
* Modulo five the six paths
  \(1342,1345,2456,3456,4567,5678\) give six independent
  rows. Explicitly the solutions are
  \[
       d_1=d_6=d_7,\qquad d_2=d_3=d_5=d_8,\qquad
       d_4=-2(d_7+d_8)\pmod5.
  \]
  These follow by subtracting the first two and the middle
  two rows, then eliminating successively. Equivalently
  the minor on the first six coordinates has
  determinant \(-8\), nonzero modulo five. Substitution verifies the
  two free columns.
* Modulo seven there is just the nonzero row for \(245678\).

Combining these independent primary parts gives the displayed
factors. Their product is the index. Counting by residue
classes modulo 420 gives the density.

Independently, the [reflection checker](tools/check_e8_all_polytope_review.py)
has a separate function for this calculation. It recovers
connected subdiagrams as positive-root supports. Conversely
the simple-root sum on any connected subset is a root,
by adjoining leaves one at a time. A connected subdiagram
on \(s\) nodes is type A exactly when it has \(s(s+1)/2\)
positive roots. For every such diagram with a separate
node, the script embeds **all rows** of its inverse Cartan
matrix in eight coordinates. Their integrality on a label
vector is precisely triviality of the weight coset, with
no orientation or specified charge formula needed.
It multiplies these rows by 420 and adjoins the rows of
\(420 I_8\) to get a full integral row lattice \(M\).
Every non-A connected block of every proper face has its
scaled inverse rows in \(M\), checked directly. If the
elementary divisors of \(M\) are \(s_1,\ldots,s_8\),
each divides 420 and
\[
       K=\{d:Md\subseteq420\mathbb Z\}
\]
has quotient factors \(420/s_8,\ldots,420/s_1\), by
diagonalization in a unimodular basis. This gives the
same eight factors. The checker also tests every smaller
positive dilation for the sharp example.

### Geometric checks on the criterion

For a failed path charge the fixed eigenvalue tuple of
the path component has a cyclic permutation action on
its sum-zero log tangent space. Each nontrivial character
occurs once. Thus the derivative along that component is
a scalar Laurent polynomial in the separate letter times
one fixed covector. If either extreme coefficient is zero,
restriction to that end face already has zero value and
zero differential at the chosen tuple. Otherwise a root
exists inside the torus because the separate positive
label makes the two extremes distinct. This reasoning
excludes a special choice of coefficients rescuing full
degree, including when the whole face polynomial vanishes.

For the converse, the type A calculation in §5 of the
regular-weight proof must handle repeated eigenvalues.
One can verify the rank assertion using velocities of
the distinct eigenvalue clusters. If their values and
multiplicities are \(x_a,m_a\), let \(h_a\) be the
common log velocity in cluster \(a\), so
\(\sum m_a h_a=0\). The variation of the characteristic
polynomial divided by that polynomial is
\[
                           -\sum_a \frac{m_a x_a h_a}{X-x_a}.
\]
It has zero residues only if every velocity is zero.
Thus the coefficient map on these velocities is injective.
For \(b\) scalar cycles of length \(p\), it has rank
\(b\) on the eigenspace for each nontrivial charge, since
the determinant constraint cuts only the trivial space.
The required coefficient derivatives are available in
the given support. Each missing charged elementary function
can be multiplied by a nonvanishing product of at most
\(n/p-1\) factors to reach the desired central charge,
and its differential is changed just by a nonzero scalar
at the point. Total degree at most \(n\) suffices because
the simple-root coordinates of \(n\omega_j\) are bounded
by those of \(2\rho\). No restriction to distinct letters
or divisibility assumption on \(n\) enters the rank
argument.
