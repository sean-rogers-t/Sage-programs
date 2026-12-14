# Rigidity of the E6 critical determinant under isogenies and growth

Use the conventions of [the determinant theorem](E6_ALL_RIGIDITY.md)
over \(\mathbb C\), and Dynkin edges \(13,34,45,56,24\).
Let \(Q\subseteq M=Q+\mathbb Z\lambda\subseteq P\) be the
root, effective and weight lattices for a nonzero dominant
integral weight. The log gradient of the character on \(T_M\)
is \(F\), up to the constant trace normalization.
Write \(J=\det D^2\chi_\lambda\), and \(K\) for its
distinguished simple prime.

**Further assertion (project deduction).** For **every**
such weight, \(K\) remains reduced irreducible on **every**
connected finite torus cover of \(T_M\), including covers with
no Weyl action. In particular the wall irreducibility outside
a finite set in the determinant theorem holds on all these
covers with the same exceptional set. The proof of the further
assertion uses neither a large-weight limit nor separation
of the folds.

I also give a second proof of the large-weight assertion on
walls, using a curve section, a torus associated to sequences
of frequencies, and pairs of perpendicular roots. The last
section separates its consequences for the branch from those
of the earlier single-fold theorem.

## 1. Identifying a primitive edge

The following inputs on \(T_M\) suffice.

* The [end](WALL_DET_END_RAYS.md) and
  [internal](WALL_DET_INTERNAL_RAYS.md) rays have \(J=K\)
  up to units there. No lifting result about these rays is
  needed.
* For [simple vertices](WALL_FACE_SIEVE.md) and
  [mixed vertices](E6_ALL_VERTEX.md) the distinguished prime
  is simple and Weyl stable. The complementary product has a
  translated orbit hull. In the mixed case the unique
  five-dimensional first-layer prime receives the shared sums
  as well. Consequently a strictly dominant exposing vector
  gives a single exponent of the complementary product.
  This last fact would not follow merely from knowing the
  projected active labels.
* In the [strict case](ADE_REGULAR_DETERMINANT.md) one may take
  \(K=J/\chi_{(m-1)\rho}^{\,4}\), \(m=\gcd_i(d_i+1)\), using
  ordinary labels \(d_i\). The removed product has a unique
  maximum in the open chamber as well. All factors removed
  are contracted to root lines. The same \(K\) is obtained
  by following the simple reciprocal vertex factor.

These properties can be taken on the root-coordinate ring
after removing a monomial. In particular the extra factors
are measured there by integral deficits. A change of lattice
does not affect the exposed faces or the determinant up to a
nonzero constant for an invertible linear change of frame.

Give the simple roots strictly positive costs \(c_i\).
For each node \(j\) let \(\beta_j\) be the sum along the
cheapest inclusive path from an active node to \(j\), and
write \(l_j=c(\beta_j)\). Use costs such that every cheapest
path is unique and exactly two nodes \(a,b\) maximize \(l_j\).
By the [greedy formula](WALL_DET_NEWTON.md) the exposed face
of \(J\) is a two-term polynomial whose exponent difference
is, up to sign,
\[
                            \delta=\beta_a-\beta_b .
\]
Both coefficients are nonzero since the omitted terminal
coordinates of \(\lambda\) are strictly positive. This is an
edge of \(K\) itself, since the complementary face is a point.
All Weyl translates are edges of \(K\) up to translation
of the polytope.

For all 63 nonempty supports the
[finite test](tools/check_e6_all_rigidity_review.py) finds
costs in \(\{1,\ldots,5\}^6\) as above and a simple
reflection \(s_i\) such that
\[
                 \mathbb Z\delta+\mathbb Zs_i\delta
                      \quad\text{is saturated of rank two in } P.
                                                               \tag{1}
\]
It takes the unique diagram paths, tests the two minima
conditions, converts the two root-coordinate differences
to fundamental-weight coordinates by the Cartan matrix,
and checks that the gcd of the two-row minors is one.
For example with just node 2 active, all costs one give
the two terminals 1 and 6 and
\(\delta=\alpha_1+\alpha_3-\alpha_5-\alpha_6\).
The search uses no sample values of the positive labels.
In particular (1) holds in \(M\) and in \(Q\).

## 2. A deck-group proof on all covers

Here is a general criterion. Let \(R\) be an irreducible
Laurent polynomial with two edges whose exponent differences
span a saturated rank-two lattice in the character lattice
\(M\). Then \(R\) stays irreducible after any finite
enlargement \(M\subseteq M'\).

Indeed above the irreducible hypersurface a finite torus
isogeny is étale, so the divisor is reduced. Its deck group
\(\operatorname{Hom}(M'/M,\mathbb C^\times)\) is transitive
on the irreducible components, by taking a general fiber.
If there are \(b\) components, all their Newton polytopes
agree up to translation because deck translation changes
coefficients only. By Minkowski addition the polytope of
each is a translate of \(1/b\) times the original. Hence
each of the two edge differences divided by \(b\) belongs
to \(M'\). They generate a subgroup of order \(b^2\) in
\(M'/M\), by saturation.

A deck transformation stabilizing one component multiplies
its irreducible equation by a scalar. Indeed a Laurent unit
relating the equations cannot translate the identical finite
support nontrivially. That transformation kills every exponent
difference of the component, including the two divided edges.
Its entire stabilizer thus has index at least \(b^2\) in
the deck group, by finite abelian duality. The actual index
is \(b\), proving \(b=1\).

Apply this argument to (1). Alternatively begin in the root
lattice after stripping the determinant monomial. If the
prime is first known on \(T_M\), the edge criterion there
already handles every enlargement. The argument does not
require the enlarged lattice to be preserved by any simple
reflection. In particular auxiliary torus isogenies introduce
no extra copies of the distinguished critical **divisor**.
This statement is compatible with multiple lifts of each
critical **point**.

## 3. What can remain on a wall

For the rest of the irreducibility proof work in the
weight lattice. We can also use the root lattice for the
complementary product. Suppose contrary to the determinant
theorem that on an unbounded sequence of wall weights the
complement \(A=J/K\) is nonconstant, after stripping units.
Pass to one support and normalize \(A\) to constant one
in the simple lowering letters.

The bound on its orbit hull here uses the complete
[edge conclusion](E6_ALL_CLASSIFICATION.md), §3B, for
active edges and the [angular table](E6_ALL_VERTEX.md)
for inactive edges. In the mixed case each active edge
of \(A\) has only the possible root \(-1\). In the
[one-node test](E6_ALL_SIEVE.md), §2, curvature is a unit
there, the full and shorter geometric strings have simple
zeros if any, and a possible extra factor \(1+x\) adds
at most one per layer. There are four layers. Thus eight
is a uniform bound at an active node. The inactive angular
powers are bounded independently in the table. The simple
vertex case has the analogous bounds from the
[face proof](WALL_FACE_SIEVE.md), §1. The rays are
already settled. In particular one can pass to a fixed
normalized complementary hull with all its vertex
coefficients one, by Weyl symmetry evaluated at the
identity. The edge polynomials are \((1+x_i)^{\ell_i}\).

The [wall binomial exclusion](WALL_GEOMETRY.md) is needed
on each actual member of the sequence. The Newton fan test
alone would leave full support minus node 4. In that case
the additional two-node calculation there retains nodes
\(2,4\), with normalized character
\[
             f=\sum_{j=0}^{d_2} y^j(1+x+\cdots+x^j)
\]
on the retained face. The log Hessian of \(\log f\) has
determinant starting with \(x y^2\) at each fixed nonzero
\(x\). The first layers use \(1\) and \(1+x+xy\)
beside \(f\), and none vanishes identically at a fixed
nonzero \(x\). Consequently even \(x=-1\) cannot be
the equation of a component. Isogenies preserve the
property of being a translated codimension-one subtorus
in either direction. This verifies the nonbinomial
hypothesis on every prime used below. We impose no such
hypothesis on limiting equations.

## 4. A curve version of the bounded relation argument

Consider a nonbinomial irreducible Laurent hypersurface
with ordinary degree \(\le D\) after monomial translation,
in a fixed rank \(r\). A zero sum of at most \(s\) constant
multiples of characters splits into zero sums whose
exponent differences are bounded in terms of \(D,r,s\).
Here is an independent proof of the bounded relation step
using [the one-dimensional estimate](SINGLE_FOLD_UNIT_PROPAGATION.md).

Take a very general projective plane section of the closure
and normalize the resulting curve \(C\). In rank two take
the original curve. The section is irreducible by successive
Bertini cuts and has genus at most \((D-1)(D-2)/2\).
Each coordinate has pole degree at most \(D\), by the
hyperplane linear system. No nonconstant character becomes
constant. Indeed for each given nonzero exponent the
character is nonconstant on the hypersurface, since it is
nonbinomial. Its differential is nonzero at a general
point. A general cutting plane through such a point is
transverse to the hypersurface and gives a tangent line
not in the kernel of that differential. In the incidence
of a point and a cutting plane this is an open dense
condition. Thus a general cutting plane has the required
property for this character. Use the uncountability of
\(\mathbb C\) for all characters simultaneously. One can
also require that no nonidentically vanishing subsum of
the given finite list become identically zero.

There are at most \(2rD\) zeros and poles of the coordinates
in total as a set. In any minimal vanishing subsum of at
most \(s\) terms the Wronskian estimate on the curve bounds
the pole degree of each ratio by
\[
          (s-1)\binom{s-1}{2}
                 \max(0,\,2g(C)-2+2rD).
\]
The factor \(s-1\) allows a chain of linear dependence
circuits inside a minimal vanishing sum. The coordinate
order matrix on the curve has rank \(r\) over \(\mathbb Q\),
since no nonzero character is constant, and all entries
have absolute value at most \(D\). Cramer's rule at \(r\)
independent rows now bounds each exponent difference in a
subsum by the preceding quantity times \(r!D^{r-1}\).
All these subsums vanish on the original hypersurface by
the choice of section. The bound is independent of the
coefficients and of the hypersurface within the degree
bound.

## 5. The limiting torus of exponents

We recall the coefficient compactness needed here because
unbounded degree alone would not control a limit of divisors.
Choose a strictly positive cost \(c\) integral on the weight
lattice, separating each of the bounded supports in use.
This is possible even before factoring \(A\), since widths
are additive and there are finitely many possible summand
supports up to translation. Require distinct costs for
different path vectors. The initial coefficient of
\(t^{-6\lambda}J\) is then a fixed nonzero constant times
the squared omitted simple coefficient of \(\lambda\),
bounded below by a positive constant times
\(n^2=(6+\sum d_i)^2\). Positivity of every entry of the
inverse Cartan matrix is what keeps the bound uniform
up to walls.

In the specialization \(x_i=z^{c_i}\), a term of degree
\(k\) uses six deficits of size \(O(k)\). Their numbers
and multiplicities are bounded by fixed polynomials in
\(k+1\), using ordered products of negative-root vectors.
After subtracting one weight from the other five in a
minor, only one column can still cost a factor of \(n\).
Thus the coefficient is bounded by \(C n^2(1+k)^a\)
for fixed \(C,a\). The initial degree depends only on
the paths, hence is fixed. These inequalities give a
uniform punctured zero-free disc. Every divisor normalized
at its least cost specializes to constant one and bounded
degree if its support is bounded. Its coefficients are
then bounded by the reciprocal root formula. The choice
of \(c\) reads each multivariate coefficient separately.

It follows that \(A\) has a subsequential limit with
the same hull and edges. Factor on the weight torus,
using the same least-cost normalization. There are boundedly
many factors since the total lattice widths are bounded.
All limits are nonzero. At least one sequence of irreducible
factors \(R_j\) has a nonmonomial limit \(R_\infty\).
No prime \(R_0\) of \(R_\infty\) divides the Weyl
denominator \(\Delta\). Indeed such a prime would be
a root binomial \(1-t^\alpha\), since roots are primitive
in \(P\). Conjugating to a simple root and exposing its
wall in the limit of \(A\) would give a zero of a simple
edge at one. The edge data of §3 exclude this. It is
harmless if \(R_\infty\) itself has several components.

Write \(L_j=\lambda_j+\rho\), \(n_j=6+\sum d_i\),
and pass to \(L_j/n_j\to\nu\ne0\). Use the finitely
generated abelian group of sequences in \(P\) generated
by the sequences \((w L_j)_j\) and all constant sequences.
We may first restrict to an infinite subsequence such
that every element of this group is either constant or
tends to infinity in norm. Here is a precise way to
obtain this property. Start with the given sequence of
weights. Whenever an integral linear combination of the
generators, nonconstant on the current sequence, is
bounded on an infinite subsequence, make it constant
there by passing to a further subsequence. This increases
the rank of the kernel modulo constants since the target
lattice has no torsion. There are only finitely many
rank increases.

Let \(\Lambda\) be the resulting group modulo constant
sequences. It is free abelian, since a multiple constant
already implies constant. Let \(Z=\operatorname{Hom}
(\Lambda,\mathbb C^\times)\), with no chosen basis required.
Write \(g_w\in\Lambda\) for the class of \((w L_j)_j\).
There is a real linear limit map
\[
                    g_w\longmapsto v_w=w\nu
\]
on these classes, obtained by dividing by \(n_j\) and
taking limits. It need not be injective. In particular
there can be frequencies diverging at a slower scale.

## 6. A determinant on the auxiliary torus

Clear denominators in the log Hessian by multiplying each
entry by \(\Delta^3\), and scale the matrix by \(n_j^{-2}\).
Its determinant has a fixed finite expansion before collecting
terms, by the Weyl character formula. Every coefficient
converges, every exponent is a sequence in the preceding
group, and the whole sum vanishes modulo \(R_j\).
Section 4 implies that for each fixed class in \(\Lambda\)
its corresponding partial sum already vanishes modulo
\(R_j\) for all large \(j\). Indeed distinct classes
eventually differ by more than the bound of §4.

Freeze all exponents at any one retained member \(L_*\)
while keeping their coefficients at the varying member.
Within one class this changes the sum by a monomial only.
The class sums now have fixed supports and limiting
coefficients. At any zero of \(R_0\) on the torus, their
limits vanish. To see this restrict to a general small
complex line through the zero so \(R_\infty\) is nonzero
as a function there. Uniform convergence on closed discs
and the argument principle give nearby zeros of \(R_j\)
converging to the chosen zero, even at a multiple root.
Apply this to the frozen class sums and pass to the limit.

Equivalently append the variable \(z^g\) to each frozen
term of class \(g\), with \(z\in Z\). Both evaluation at
the fixed index and taking the class preserve addition
of exponents. They therefore preserve products, allowing
one to recompute the limiting determinant directly.
A scaled derivative on a denominator term contributes
zero in the limit. A scaled derivative on a numerator
term contributes \(w\nu\). Consequently in the Laurent
ring of \(Z\) over the function field of \(R_0\) we have
\[
       0=\Delta^{12}\det\left(
          \sum_g z^g B_g\, v_gv_g^t
                          \right),
       \qquad B_g=\sum_{w:\,g_w=g}\det(w)t^{wL_*}.             \tag{2}
\]
Here the sum in the matrix runs over distinct classes
represented by Weyl numerator terms, and \(v_g=w\nu\)
for any such representative.

Before restriction each \(B_g\) is nonzero since \(L_*\)
is regular. It has width zero along \(v_g\), since
\((wL_*,w\nu)=(L_*,\nu)\). Fix a nonzero exponent
difference \(u\) of \(R_0\). If \((u,v_g)\ne0\) then
\(R_0\) cannot divide \(B_g\) by additivity of widths.
Thus all these coefficients survive in (2).

### A span argument by two reflections

For any nonzero real \(x\) the symmetric tensors
\[
                        wx\otimes wx,\quad w\in W,
\]
span the entire symmetric square in E6. Move \(x\) to
the closed dominant chamber and choose a node \(i\)
where its label is positive. There are perpendicular
roots \(\alpha,\beta\) both pairing nontrivially with
\(x\). Take \(\alpha=\alpha_i\) and for \(i\ne2\) use
\(\beta=\theta=\omega_2\), the highest root. For \(i=2\)
take \(\beta=\alpha_2+\alpha_3+2\alpha_4+\alpha_5\),
the highest root of the central \(D_4\). Applying
\((1-s_\alpha)(1-s_\beta)\) to \(x\otimes x\) gives
a nonzero multiple of the symmetrized \(\alpha,\beta\)
product. All ordered perpendicular pairs are conjugate.
Indeed move the first root to \(\theta\). Its orthogonal
roots are exactly the \(A_5\) on nodes \(1,3,4,5,6\),
whose Weyl group is transitive on those roots.

Any symmetric form vanishing on all perpendicular root
pairs has every root as an eigenvector, since the roots
orthogonal to a given root span its full orthogonal
complement. Adjacent simples must have the same eigenvalue
by symmetry. The form is thus scalar and vanishes if it
also annihilates \(x\otimes x\). This proves the claim.

In particular the orbit vectors \(v=w\nu\) with
\((u,v)\ne0\) span the six-dimensional real space.
Otherwise the product of the linear forms of \(u\)
and a nonzero annihilator of those vectors would be a
nonzero quadratic vanishing on the orbit.

The surviving \(v_g\) in (2) therefore contain a basis.
Order the finitely many surviving classes \(g\) by
distinct scores of a general real functional on
\(\Lambda\). Take the first independent vectors in
decreasing order until they form a basis. This basis
uniquely maximizes the total score, since the ranks of
prefixes put the position of its \(i\)-th selection no
later than that of the \(i\)-th selection of any other
basis. Its monomial in the determinant is consequently
unique at the highest score. Its coefficient is a nonzero
squared determinant times a product of nonzero \(B_g\)'s.
Also \(\Delta\) is nonzero in this field. This contradicts
(2), proving the asymptotic wall assertion.

The auxiliary torus keeps distinct unbounded classes
separate even when their limiting vectors agree. The
determinant proof in the cited note takes a smaller group
of exponents by using the limiting vectors directly.
That works as well, since the combined coefficient over
a single vector is again nonzero before restriction by
regularity of \(L_*\), with the same zero-width property.

## 7. An effective stopping criterion for the determinant alone

The proof can in principle bound the exceptional weights by
an algorithm that never makes a qualitative subsequence
choice. This is an effectivity observation. The resulting
finite search spaces are very large.

1. Use the edge caps, the path formula and the explicit
   coefficient bound of §5. For example, for a fixed support
   and costs, the number of ordered deficit lists and the PBW
   multiplicity bound can each be replaced by powers of
   \(1+k\) using the six coordinates and the 36 positive
   roots. The resulting majorant series with polynomial
   coefficients is rational. A positive rational disc radius
   can be obtained by halving until the tail is less than the
   uniform initial lower bound. This bounds all normalized
   coefficients for the finite list of possible hulls.
2. For the fixed formal expansion of the determinant in §6,
   let \(s\) be the number of terms and let \(D\) bound the
   ordinary degree of the translated prime equations. Use
   the uniform exponent-difference bound \(B\) of §4 in
   the maximum norm. Join two term indices whenever their
   actual frequencies differ by at most \(B\). On each
   connected component all frequency differences have
   norm at most \((s-1)B\). Enumerate all partitions into
   such components and all these integral differences.
   For each case retain the within-component affine
   equalities on \(L\), requiring that a strictly dominant
   rational \(L_*\) solving them exist. No inequalities
   between components are needed for this relaxed test.
3. Use the compact parameter \(\nu=L/n,\ \epsilon=1/n\),
   with \(\sum\nu_i=1,\ \nu_i\ge\epsilon\) in Dynkin
   coordinates. Homogenize the within-component affine
   equalities with \(\epsilon\). For each component
   translate one frequency to zero and impose divisibility
   of the sum with the prescribed fixed relative exponents
   by a common nonconstant factor \(R\) of \(A\). Impose
   the bounded supports, normalization, coefficient bounds
   and specified vertex and edge coefficients of \(A\).
   To ensure a nonconstant limit of \(R\), require its
   normalized constant coefficient one and at least one
   other coefficient of modulus at least one. Such a
   prime is available on every actual input. Use a
   fixed vertex of \(A\) other than the normalized vertex.
   The coefficients at the corresponding vertices of
   all the primes multiply to one. At least one of
   these vertices is nonconstant since their sum is
   nonzero. The constant coefficients are one, so some
   nonconstant vertex coefficient has modulus at least one.
4. All these conditions are semialgebraic over the reals.
   Divisibility can be expressed by polynomial multiplication
   with finite support bounds for the quotients, by addition
   of coordinate widths and orders. There is no sequence
   in this test with \(\epsilon>0\) tending to zero.
   Indeed compactness of the coefficients and the fixed
   nonconstant lower bound give a limiting common prime
   divisor as in §5, and within each component all limiting
   frequencies divided by \(n\) agree. Append just the
   formal characters of those limiting frequency vectors
   as at the end of §6 and freeze exponents at \(L_*\).
   If rational, these exponents use a fixed finite
   enlargement of the weight lattice. One takes any
   component over the common prime on this enlargement.
   The Weyl denominator remains nonzero there, as its
   vanishing on such a component would descend. The
   same span argument contradicts divisibility. This
   proof needs no irreducibility of \(R\) in the relaxed
   test.

Real closed field decision, for instance applied successively
with \(0<\epsilon<1/N\), therefore gives a finite stopping
bound for this test. All actual extra factors for the
determinants on walls must occur below that bound. Factoring
the individual polynomials in the remaining finite set would
then decide the wall exceptions. This argument does not
compute that set or bound the separate exceptions of the
single-fold theorem.

## 8. The branch and the distinction between divisors and sheets

Use the earlier [single-fold result](ALL_SUPPORT_SINGLE_FOLD.md)
as a separate input, with the scope reviewed in the
[wall audit](WALL_FOLD_AUDIT.md). Its supports cover all
nonempty sets. In E6 a pair is adjacent, meets the common
chain test, or is a pair of leaves. A single node is
covered by the chain test or by the end transfer including
the root-parallel adjoint ray. The multi-active result
allows arbitrary growth on supports with at least three
nodes. The dual inversion alternative requires even central
order and does not occur in E6. The result supplies one
nonconical branch with one general critical **packet**
outside its finite exceptional set. We use this theorem,
without attempting to replace its different-growth
comparison by determinant irreducibility.

Outside the union of the two exceptional sets, \(K\) is
the only prime that can supply such a branch. In the
strict case the other primes have image in root lines,
of codimension five. Thus \(K\) maps generically with
degree one onto its image \(B_\lambda\), since the
characteristic is zero. The finite escape hyperplanes
cannot contain its general point. At a general intersection
with an ordered line the full local index contribution
from inside the torus is therefore one. In particular
[the escape identity](E6_ALL_ESCAPE_ORDERS.md), §3, yields
\[
 \deg B_\lambda=6p_\lambda+\sum_\infty\delta_\infty+
                          \sum_{\rm esc}\operatorname{ord}(1/J).
\]
The lower estimate is strict unless one is in a full-volume
case, by the equality criterion of
[the path calculation](E6_ALL_PATH_REVIEW.md). Indeed equality
forces no finite escape by the positive last terms, and then
the finite ramification sum is exactly \(6p_\lambda\).
The upper estimate by isolated Bézout in the determinant
theorem is unaffected by contracted components, since the
general line misses their images. For a list outside the
exceptional sets, the triangular [packet signs](WALL_E6_JOINT.md)
show that the unique nonconical prime branches are distinct.
The nonconical degrees thus add.

On an isogeny of degree \(b\), the critical prime over
\(K\) remains irreducible by §2, and the map from that
prime to the same \(B_\lambda\) now has generic degree
\(b\). The \(b\) critical points are the étale lifts of
the one packet fold. Thus the simple-fold count on the
effective torus and the reduced image degree must be used
before any such change of source. For ordered arithmetic
paths the subset exclusion \(d<9m\) of the escape calculation
applies outside the same finite exceptional sets, whenever
the subgroup preserves a subset of size between two and
\(p_\lambda-2\). That exclusion is obtained by projection
to packets and is unchanged by the extra lifts.

## Reproduction

From the package directory run

~~~sh
python -B tools/check_e6_all_rigidity_review.py
~~~

The output is 63 successful supports, with largest cost
four among the first witnesses. Use the option
`--witnesses` to print the cost, tied positions,
simple reflection and difference for each support. The
proof of the limiting determinant and the decision procedure
are mathematical arguments. The script does not carry
out the large semialgebraic search.
