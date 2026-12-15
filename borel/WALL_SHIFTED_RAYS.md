# Monodromy when one Dynkin label grows

## Theorem on the original inverse points

Fix a simply connected group of type F4, E6, E7 or E8 over
\(\mathbb C\) and a nonnegative integer \(B\). Allow **every**
irreducible representation with at most one ordinary Dynkin label
greater than \(B\). There is a threshold depending on the type and
\(B\) such that, when the largest label exceeds it, the full
geometric group on the generic inverses of the trace-projection
Springer–Cayley morphism is as follows. Use the actual simply
connected torus. Let \(p\) count the packets below.

* F4 and E8 have singletons, with group \(S_p\).
* In E7 there are pairs, with all packet permutations and all
  reversals of even total parity. In the root lattice the pairing
  is central translation. Otherwise it is \(t\mapsto z/t\) with
  \(z\) the nonidentity central element.
* In E6, weights outside the root lattice give \(S_p\) on singletons.
  In the root lattice the packets are central triples. All packet
  permutations occur and the rotations are exactly the vectors whose
  sum belongs to the norm subgroup in \(\mathbb Z/3\).

For **any finite list of distinct such weights above the threshold**
of one type, all permutations and shifts are simultaneous, subject
only to the joint version of the E6 norm condition. For that condition
take the product, in the effective torus, of the effective inverses
of each triple representation. For a fixed generating weight of
\(P/Q\), evaluate its triple on these products. Take their orders
modulo three at each prime divisor of the common affine Cartan target.
The allowed vector of sums belongs to the span of these order vectors.
Use the same central generator in each entry. See the
[rotation formula](GENERAL_ROTATION_FORMULA.md) for conventions and
the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) for an explicit
description of the packets, products and bases. In E7 the analogous
total is always zero. The answer holds over the ordered Cartan,
the simultaneous Weyl quotient and the Lie algebra. For the group
pairing replace inversion of the torus point by group inversion.

This is a project deduction. There is **no effective threshold** in
the argument. In particular this does not settle every fundamental
multiple, or sequences where even the second largest label tends to
infinity. G2 was handled [separately](G2_CAYLEY_MONODROMY.md).
The [strict result](STRICT_EXCEPTIONAL_MONODROMY.md) has no size
exception on its domain in E. The [unshifted phase argument](WALL_FIELD_PHASE.md)
proves more about every nonconical branch on its rays. Here the
bounded entries may be arbitrary and the type may also be F4.
The proof admits an uncontrolled factor of bounded degree in the
critical determinant. Its key steps are a homogeneous limit which
removes the fixed labels, an independence test at each phase edge,
and [adjunction](WALL_ADJUNCTION.md).

## 1. Universal equations

It suffices to work along sequences \(\lambda=m\mu+\nu\), where
\(\mu=\omega_i\) is fundamental, \(m\to\infty\) and \(\nu\)
is fixed dominant integral with label zero at \(i\). There are
only finitely many such backgrounds for fixed \(B\). For comparisons
we allow two independently increasing sequences, with possibly
different nodes and backgrounds. We always identify targets by
the **original trace normalization**. In a fixed invariant metric
this is multiplication of each raw gradient by a nonzero scalar,
kept in all equal-target comparisons.

Use the Weyl character formula, grouping its numerator by cosets
of \(W_I\) for \(I\) the complement of \(i\). On the simply
connected torus this gives the following exact expressions. Put
\(\Delta=\operatorname{conv}(W\mu)\), \(R_v=\{\beta:
\langle v,\beta^\vee\rangle>0\}\) among the roots. Let \(h_\nu\)
be the character of the Levi of type \(I\) with highest weight
\(\nu\), **including its central monomial**. For \(v=w\mu\) put
\[
 f_v(x)=\frac{(w h_\nu)(x)}
                    {\prod_{\beta\in R_v}(1-x^{-\beta})},\qquad
 \Psi(x,U)=\sum_{v\in W\mu} U^v f_v(x),\qquad
 \partial=D_x+mD_U.
\]
Here \(x,U\) are independent torus variables, \(D\) denotes
logarithmic differentiation, \(F=\partial\Psi,\ H=\partial^2\Psi\).
Setting \(U=x^m\) gives the original character, raw gradient and
Hessian. This is the torus form of
[Kostant–Michor trace projection](https://arxiv.org/abs/math/0109066)
by the [weight formula](https://arxiv.org/abs/1701.01538). Independent
variables give bounded Laurent supports after denominators are cleared.

Use the characteristic-zero ultraproduct convention and the
[differential lemma](WALL_FIELD_PHASE.md), equation (1). Constants
form an algebraically closed field \(k\), with \(m\) transcendental
over \(\mathbb Q\). This is a way of proving existence of a uniform
threshold by contradiction. Every claimed identity in fixed finitely
many coefficients transfers to a common set of indices. In
particular the argument does not infer a statement for every integer
from a Zariski dense list of examples.

Write
\[
 G_v=\frac{(D_x+mv)f_v}{f_v},\qquad
 C_v=\frac{(D_x+mv)^{\otimes 2}f_v}{f_v}
      =D_x^2\log f_v+G_vG_v^t .
\]
All vertex terms in \(\det H\) are nonzero by the next calculation.
For an edge \([v,w]\) of \(\Delta\) the leading Hessian along an
exposing direction is, up to common scaling,
\[
                   C_v+u C_w,\qquad
              u=U^{w-v} f_w/f_v.                                  \tag{1}
\]
All edges are conjugate to the simple one \([\mu,s_i\mu]\).
Indeed the normal cone of \(\mu\) is the union of the chambers of
its stabilizer, and its outer walls are the translates of wall \(i\).

## 2. A limit independent of the background

Set \(x=\exp(\epsilon Z)\) in formal coordinates, with \(Z\)
generic in the Lie algebra. Put \(N=|R_v|\) and
\[
 a_v=\prod_{\beta\in R_v}\beta(Z)^{-1},\quad
 g_v=-\sum_{\beta\in R_v}\frac{\beta}{\beta(Z)},\quad
 H_v=g_vg_v^t+\sum_{\beta\in R_v}
                     \frac{\beta\beta^t}{\beta(Z)^2}.
\]
The letters \(H_v\) here refer to the **normalized leading matrices**.
These are invertible, for instance by positivity on real arguments
since \(R_v\) spans. For the latter fact, take the simple paths out
from \(i\), each a root, giving a triangular basis, and conjugate.

The value of \(h_\nu\) at the identity is its positive dimension
\(d\). Absorb the derivative of \(x^{mv}\) by the formal exponential.
Then
\[
 e^{\epsilon m v(Z)} f_v(\exp(\epsilon Z)) =
 \epsilon^{-N}d a_v(1+\epsilon b\,v(Z)+O(\epsilon^2)),\qquad
                        b=m+b_0\ne0.
\]
The linear form after removing the homogeneous term is invariant
under the stabilizer of \(v\), hence proportional to it, and
\(b_0\) is fixed by the background. Differentiation gives
\[
 G_v=\epsilon^{-1}g_v+bv+O(\epsilon),\qquad
 C_v=\epsilon^{-2}H_v+\epsilon^{-1}b(g_vv^t+vg_v^t)+O(1).
\]
Because \(H_v Z=-(N+1)g_v\) and \(g_v^t Z=-N\),
\[
 C_v^{-1}G_v=-\frac{\epsilon Z}{N+1}
  +\frac{b\epsilon^2}{N+1}
       \left(H_v^{-1}v-\frac{v(Z) Z}{N+1}\right)+O(\epsilon^3).
                                                               \tag{2}
\]
The second term is essential. The leading vectors alone are equal
for all vertices.

### Fixed root calculations

Here are all the finite assertions used in the proof. They concern
only the four diagrams and their 25 node positions. The
[exact checker](tools/check_wall_homogeneous.py) works in simple
root coordinates with Cartan rows indexed by coroots, using
Bourbaki numbering. It tries integer specializations modulo
\(1000003\), rejects poles, singular endpoint matrices and repeated
pencil roots, and requires each stated witness. Its deterministic
search order has no role in the logical implication.

1. The homogeneous polynomial in the pencil parameter
   \(p(u)=\det(H_v+u H_w)\) has geometric group \(S_r\) over
   \(\overline{\mathbb Q}(Z)\). Here and below homogeneity refers
   to the common scaling in \(Z\). To verify this, the lists of
   factor degrees in squarefree good reductions
   supply an \(r\)-cycle, a cycle fixing just one letter and cycling
   all the others, and a permutation with one 2-cycle and only odd
   cycles besides it. The last yields a transposition by taking a
   power. The first two imply double transitivity. Good squarefree
   full-degree specialization embeds each such cyclic permutation
   in the arithmetic group by finite étale specialization. Indeed
   normalize to monic in the normal parameter ring with the leading
   coefficient, denominators and discriminant inverted. The cover
   ordering the roots is finite étale and its connected components
   remain disjoint over this base. Frobenius preserves the component
   containing the chosen ordering up to choosing its conjugate as
   base component. The resulting permutation belongs to that
   component's stabilizer, the generic group in that ordering.
   The arithmetic group is therefore \(S_r\). The discriminant
   takes opposite quadratic characters at two good points over the
   same prime. It is not a square over algebraically closed constants.
   Otherwise unique factorization would make it a constant times
   a square over \(\mathbb Q(Z)\), and the ratio at two independent
   arguments would be a square there. Its square root specializes
   at the indicated pair by normality since the ratio is a unit.
   The geometric group is normal and contains an odd permutation,
   forcing \(S_r\) also in rank four. Extending algebraically closed
   constants preserves the result.
2. The two \(g\)'s are independent, and
   \(H_v^{-1}v-H_w^{-1}w\) is linearly independent from the vector \(Z\). These are
   nonzero minor tests. In particular (2) makes the two
   \(C^{-1}G\)'s independent, as are the two \(G\)'s.
3. At a pencil root let \(n\ne0\) span the kernel. The cubic
   \[
    a_v^{-1}\partial_n^3 a_v+u a_w^{-1}\partial_n^3 a_w
   \]
   is nonzero generically at every root. It is enough to test one
   simple root at one good reduction. Indeed use each adjugate
   column for \(n\). Vanishing at even one generic root for every
   column would give polynomial divisibility by the irreducible
   pencil, surviving the test. With \(l_\beta=\beta(n)/\beta(Z)\)
   the first term is
   \((g_v^t n)^3+3(g_v^t n)\sum l_\beta^2-2\sum l_\beta^3\).
4. In F4, when \(i\) is a middle node and \(j\) the other middle
   node, the rank-two face is a square. Write
   \(w=s_i v,\ h=s_jw,\ l=s_i h\) starting at \(v=\mu\).
   With \(b_v=a_v^r\det H_v\), and correspondingly for the other
   vertices, \(b_v b_l\ne b_w b_h\). This too is tested at a
   regular modular point.

It follows that the pencil (1) has simple nonzero roots and is
irreducible over \(k(x)\), even after replacing \(x\) by any finite
torus cover. Indeed a monic factorization would specialize to one of
the same degrees over \(k(Z)\) at \(\epsilon=0\), after scaling both
matrices by \(\epsilon^2\) and normalizing the leading coefficient.
Monic factors are integral over the valuation ring, which is normal.
Torus characters on covers also have Taylor coefficients rational
in \(Z\). Injectivity of this expansion on the function field follows
from independence of distinct formal exponentials at generic \(Z\).

A useful stronger fact holds for any primitive character \(\alpha\).
There is no rational root even after adjoining an algebraic closure
of \(k(x^\alpha)\) to \(k(x)\). Indeed impose \(\alpha(Z)=1\)
and \(x^\alpha=\exp\epsilon\). The remaining coordinates are still
generic tangentially. Any finite set of algebraic coefficients
admits a common Puiseux expansion with coefficients in \(k\)
by characteristic zero. This gives a field substitution since
the complementary monomials are algebraically independent over
that one-variable algebraic extension, by distinct exponential
slopes in the free coordinates. Indeed differentiation in a generic free direction gives the invertible Vandermonde system for any finite linear relation, even over constant-coefficient Puiseux series. The limiting monic pencil again
remains irreducible. Its coefficients are homogeneous of degree zero
in \(Z\), so a rational root on this affine chart would extend to
the entire generic space by scaling. This argument also allows
multiplication of the pencil parameter by a rational unit before
asking for such a root.

## 3. The part depending on phases

Over \(k(x)\) the Newton polytope in \(U\) of \(\det H\) is
\(r\Delta\), since at every vertex the determinant coefficient
\(f_v^r\det C_v\) is nonzero. **Over this field the determinant
is irreducible up to units.** On each exposed edge (1) is irreducible
in the one primitive Laurent coordinate, since the root difference
is primitive even in the weight lattice. Thus exactly one factor
receives that edge, once, with its entire length. Triangular faces
force the same assignment on all their edges by closing the three
displacement vectors of each Minkowski summand.

For adjacent simple nodes \(i,j\), the original edge and its
\(s_j\)-translate occur together in the face for that rank-two
parabolic. It is a triangle except at the F4 double bond, when it
is a square. Different assignments on the square would separate
the two edge directions in every summand. Indeed the opposite
edge lengths in a given direction of each summand must agree.
The face polynomial would be a product of two one-direction
polynomials up to a monomial. This forces equality of the two
opposite products of vertex coefficients, contrary to test 4
on taking the leading homogeneous terms at the identity. Thus the
assignment agrees there as well. Other simple generators of the
vertex stabilizer fix the initial edge. The same reasoning at each
Weyl translate ties all edges at every vertex. By connectivity a
single factor takes the entire polytope, once. Every other factor
is a unit over \(k(x)\).

On finite covers in both variable sets, every factor of positive
phase width has phase polytope homothetic, up to translation, to
the pulled-back \(\Delta\). Indeed deck translations on both tori
permute the preimage components of this irreducible divisor
transitively. Their phase polytopes agree up to translation and
sum to the full polytope. Thus **every** such factor reaches
**every** edge, even on a cover. Work over the indicated function
field of the first variables in this assertion.

At the generic point of the phase-dependent divisor we have:

1. \(H\) has a one-dimensional kernel, say spanned by \(n\),
   and \(\partial_n^3\Psi\ne0\), evaluating the cubic tensor with
   \(n\) held fixed. Indeed take an edge initial. A nonzero pencil
   root lifts to a formal point of the component under the edge
   scaling by simplicity, with the kernel tending projectively to
   the pencil kernel. This follows by using the primitive edge
   coordinate for the implicit equation, keeping other units
   generic, and choosing a nonzero adjugate column. On a finite
   cover the same argument applies to a root of the selected edge
   factor. The leading cubic of the edge at \(x=\exp(\epsilon Z)\)
   is the one in test 3 up to a nonzero common scalar and power
   of \(\epsilon\). Each log derivative that differentiates a phase
   or the regular exponential factor contributes a lower pole
   order. Thus identically vanishing cubics are impossible.
2. For a constant phase direction \(q\),
   \[
               n^t D_{U,q}F=0\quad\Longrightarrow\quad q=0.          \tag{3}
   \]
   More precisely, on each edge vanishing would give
   \(p^t(aG_v+b'u G_w)=0\) at a pencil root with kernel \(p\),
   where \(a=q(v), b'=q(w)\). Use an adjugate to propagate the
   identity to every root by irreducibility. The \(r\) kernels
   form a basis since the generalized eigenvalues are distinct.
   As \(p^t C_v=-u p^t C_w\), this forces
   \(a C_v^{-1}G_v=b' C_w^{-1}G_w\). Test 2 and (2) give
   \(a=b'=0\). The vertices span.
3. Also \(n^t F\ne0\), by exactly the same edge test with
   \(a=b'=1\).

The specializations here can all be made on identities in the
adjugate columns. In particular one need not continue a chosen
normal field through singular points of the divisor.

## 4. What can be discarded at bounded cost

All widths in this section are measured in fixed lattice coordinates.
We explain precisely why all but a bounded-width part of the
**actual** determinant can be treated by the unrestricted equations.

### Binomial primes

By the [fan test](WALL_GEOMETRY.md), any binomial prime of the actual
determinant has a root normal \(\alpha\). We allow all such primes,
including roots of the Weyl denominator. Their combined width with
multiplicities is bounded. Here is a proof also applicable in F4.

Clear the fixed root denominators in \(\det H\). In coordinates
starting with primitive \(\alpha\), a binomial at \(x^\alpha=c\)
forces this numerator to vanish identically on
\[
                   x^\alpha=c,\qquad U^\alpha=c^m.
\]
Indeed the remaining bounded pairs of exponent vectors \((a,b)\)
have distinct \(a+mb\) for distinct pairs once \(m\) is large,
so no nontrivial cancellation among different pairs is possible.
The locus of \((c,d')\) where the restriction at
\(x^\alpha=c,\ U^\alpha=d'\) vanishes identically is defined by
boundedly many coefficients of bounded degrees in the two
parameters. Its projection to the first coordinate is finite.
Otherwise work at generic \(c\), with \(d'\) algebraic over
\(k(c)\). Expose the phase polytope along a generic direction
perpendicular to \(\alpha\). The top face is a vertex or an edge
parallel to \(\alpha\), since only parallel differences can tie
generically and no three vertices are collinear. A vertex gives a
nonzero coefficient. An edge would give a pencil root in the
forbidden extension by algebraic functions of \(x^\alpha\)
from Section 2. Here \(U^{w-v}\) is a power of \(d'\).
This contradiction proves finiteness in the universal setting.
Equivalently apply the identity-limit argument for every sufficiently
large ordinary \(m\), since \(b\ne0\) there as well. The cardinality
bound is uniform by bounded-degree elimination, for instance by
summing degrees of the components of that affine algebraic set
after adjoining inverse coordinates. Multiplicity is bounded too.
A nonzero Laurent polynomial with at most \(s\) terms has order
at most \(s-1\) at a nonzero univariate point by the Vandermonde
matrix of log derivatives. Apply this to any nonzero coefficient
in the complementary letters after the actual substitution.
Clearing denominators could only increase the order.

### All other primes

Use the unique phase factor over \(k(x)\). More explicitly, in the
root-denominator localization over \(\mathbb Q(m)\), factor out
the vertical content \(V_0(x)\) of the phase coefficients with
multiplicities, leaving a primitive factor \(R(x,U)\), up to
Laurent units. It stays primitive after extending constants.
Indeed the common zero set of the primitive coefficients has
codimension at least two or is empty, a dimension statement
unchanged by field extension. The irreducibility just proved over
\(k(x)\) therefore leaves exactly one nonvertical prime. This
description is uniform. After clearing finitely many scalar
denominators it specializes to the exact identity before putting
\(U=x^m\). The specialized vertical part has bounded width.
We can equivalently work throughout over a sequence and choose
the factorization there, since the variable \(m\) is transcendental
over \(\mathbb Q\).

Consider **any sequence** of actual nonbinomial primes from the
specialized \(R(x,x^m)\), at their generic points \(t\). The smallest
constant coset of \((t,t^m)\) in the ultraproduct is the entire
product torus. Indeed any fixed relation would give a nonconstant
actual monomial constant on the actual hypersurface, which would
make it a binomial prime. All root denominators are defined there.
The [log tangent identity](WALL_FIELD_PHASE.md) shows the closure
has codimension at most one. In detail the power tangent has
dimension \(r\) and its intersection with the closure tangent
contains the \(r-1\) independent actual derivatives in the
ultraproduct. Since \(R=0\), the closure is the phase-dependent
prime itself. In particular no additional vertical condition can
hold.

By Section 3 the actual Hessian has corank one, its kernel is
transverse to the determinant and the critical image is nonconical.
Indeed the derivative of the determinant in the kernel direction
is a nonzero multiple of the cubic there. These are identities and
nonvanishings of bounded expressions on \((t,t^m)\), so hold at the
actual generic points on a set in the ultrafilter. This gives a
simple fold by eliminating \(r-1\) coordinates, ensures divisorial
image, and identifies \(n\) as its normal. The nonzero \(n^tF\)
excludes dilation invariance. Thus higher multiplicity, contraction
or a conical image cannot persist along any sequence of selected
primes. Since the primes in the sequence were arbitrary these
conclusions hold simultaneously for all of them for large \(m\).
This also handles a proposed common factor with the vertical part.
The remaining determinant, counting all omitted multiplicities,
has bounded width as claimed. The greedy support formula shows
there must be selected primes for large \(m\).


## 5. Isolation even against a different ray

Fix a selected actual fold from Section 4. Suppose along a sequence
there is another ramified inverse over its generic image. The other
weight is allowed to be the same or any growing member
\(\lambda'=m'\mu'+\nu'\) of our finite collection of backgrounds.
At a finite nonconical target divisor no inverse escapes. Indeed,
at an escaping valuation \(d\Phi=F\cdot d\log t\) gives by residue
a nontrivial linear equation on the target from the order vector.
An interior inverse over the generic divisor gives a source divisor
by dimension. This accounts for every ramified place. At both
sources the target differential has rank \(r-1\) by generic
separability of the divisorial image and ramification. They have
the same kernel line \(n\) since their matrices are symmetric and
the target normal is unique. All these statements are made before
taking the ultraproduct.

Put the generic pair in a common finite extension of the target
branch field and take the ultraproduct. Write \(A\) for the minimal
constant torus coset of \((x,U,s,V')=(t,t^m,s,s^{m'})\), \(L\)
for its log tangent and \(Y\) for the closure of the tuple over
\(k\). As in the [phase argument](WALL_FIELD_PHASE.md),
\[
       T_{\log}Y+(L\cap\Gamma)=L,\qquad
       \Gamma=\{(a,ma,b,m'b)\}.
\]
The proof there uses only that the actual derivations have their
tuples in \(L\cap\Gamma\), so allows different powers. When the
second inverse is off the root mirrors the one-form
\[
               n^t(dF-dF')
\]
with trace factors understood annihilates all of \(L\). It kills
the first summand by equality on the closure, and the second by
the two actual kernel equations.

**Mirror detail.** If \(s\) is on a root mirror, the second prime
is that mirror component. One must remove the apparent denominator
before using this argument. Choose a primitive character normal
to it and complementary coordinates. On the second pair the two
normal coordinates are constant on the minimal coset, with values
\(c,c^{m'}\). In the unrestricted expression for \(F'\) replace
them by \(c\exp h,c^{m'}\exp(m'h)\) leaving complementary variables
free. Take the constant term at \(h=0\). This is a rational function
of the free coordinates of bounded complexity. Only a bounded
pole order is possible and every denominator from a nonparallel
root is generically invertible on the actual prime. After the power
substitution the expression agrees with the actual gradient along
the mirror, since the latter is regular. Thus it also agrees after
all tangential power derivatives there. Use this rational function
in the difference form. The required vanishing on \(L\cap\Gamma\)
follows since these directions have zero normal coordinate on
the second pair, and vanishing on \(T_{\log}Y\) follows as before.

A rational vector \((a,b,0,0)\) in \(L\) must now satisfy
\(n^t D_{U,b-ma}F=0\). By (3) and transcendence this forces
\(a=b=0\). The kernel of projection of the coset to the second
pair therefore has dimension zero, as its tangent is defined over
\(\mathbb Q\). But the first projection is onto \(2r\) dimensions.
So **both** projections are finite onto the whole product torus.
This in particular rules out the mirror case. The tangent is an
invertible rational graph with blocks \(B,C,D,E\), in that order
by rows. Clearing fixed denominators gives monomial relations up
to constants. Comparing powers componentwise gives
\[
                  m'(B+m C)=D+m E .
\]
Any mismatch would impose a constant monomial relation on the
actual first prime, impossible even with varying exponents.
Since \(m,m'\to\infty\) in the sequence, division by \(mm'\)
forces \(C=0\). Hence \(B\) is invertible,
\(m'=a+b m\) for fixed rationals with \(b>0\), and
\(D=aB,\ E=bB\).

Parametrize the coset by a fixed isogeny, clearing denominators
with \(N_0>0\), so the two pairs are
\[
 (X^{N_0},S^{N_0}),\qquad
 (c_0 X^{N_0B},\, d_0 X^{N_0 a B} S^{N_0 b B}).
\]
Take a component over the joint closure. It is a common divisor
of the pulled-back determinants and has positive phase width by
its first projection. In particular it cannot lie on a vertical
component of the second determinant either. Section 3 applied
to both shows \(b B^*\Delta'=c_1\Delta\), with \(c_1>0\).
Here \(B^*\) acts on exponents and translations of the centered
polytopes disappear by vertex barycenters.

Take an edge initial on the common divisor as in Section 3.
The exposing direction has strictly positive support maximum,
since zero is interior. Both leading target vectors are nonzero
on it by independence of each pair of \(G\)'s. Equality of pole
orders gives \(c_1=1\). Now the two expressions have identical
phase exponent sets. In their difference, every coefficient on
the edge must vanish. Otherwise equality at the selected root
would make the ratio of the two phase monomials rational over
\(k(X)\), by reading a nonzero coordinate. This would supply
a pencil root in that field, excluded even on covers in Section 2.
Taking all edges proves equality of the normalized target functions
**identically** on the parametrized coset, since every phase term
is at a vertex.

Transfer this fixed-coefficient identity back to actual indices.
The generic tuple lies on the parametrized coset there and admits
a lift after algebraic extension, by the fixed isogeny relations.
At such a lift \(S=\zeta X^m\) with \(\zeta^{N_0}=1\). Plug that
same substitution into the identity for a free \(X\).
The second phase variable then equals the \(m'\)-th power of
the second point identically. The exponents agree by \(m'=a+bm\)
and the constants agree from the actual lift. Thus there is an
identity on a covering torus between the two **ordinary normalized
gradients** at \(X^{N_0}\) and \(c_0 X^{N_0B}\).

Comparing vector coefficients, \(B^*\) carries the nonzero weight
set of the second representation onto that of the first, and
every nonzero weight is an eigenvector. To see that \(B^*\) is
scalar, use the connected weight configuration in the
[deck proof](UNIVERSAL_TORUS_DECK_THEOREM.md). There is also a
direct argument here. In the irreducible second representation,
weights along each translate of the long string at its growing
node include the endpoint \(\eta\) and \(\eta-\beta,\eta-2\beta\)
for the corresponding root \(\beta\). They are nonzero and span
a plane, since the endpoint is not root-parallel for large \(m'\)
unless the ray itself is root-parallel and the background zero.
Even then the incident simple edge direction is not parallel
to that endpoint, by connectedness of the diagram. Thus the
endpoint and that edge direction have one eigenvalue. More
generally **every** translate of the three-term string gives
the root direction as an eigenvector. In E these are all roots.
In F4 they include all roots of one length, forming an irreducible
D4 system. In either case adjacent simple roots of that subsystem
and their sum force equal eigenvalues throughout a basis.

Edge strings are consecutive with primitive root steps, so the
scalar is \(1\) or \(-1\). The first identifies the weights and
the representations. The second identifies duals, whose trace
indices are also equal. In the negative case the translation
would have to be \(-1\) on every nonzero weight of the second
representation. The long strings force it to be trivial on all
roots in E, so it is central there. This rules out the negative
case in E6. In F4, E7 and E8 every representation is already
self-dual. Consequently **the two highest weights coincide**.
For the same map, \(B=\pm1\) gives a genuine deck transformation
on the original torus by the gradient identity. The generic pair
we started with is related by this very transformation.

This proves that for large weights every selected prime gives
a nonconical branch with just one packet of ramified points
over the generic value, all ordinary folds, and with no ramified
inverse for any *different* weight in our range above a common
threshold. The assertions are uniform over pairs. Failure for
arbitrarily high thresholds would have given the two growing
sequences just considered. We did not assume that an unknown
competitor was itself selected.

## 6. Monodromy and checks on the conclusion

Restore effective lattices before applying adjunction. A selected
meridian acts by a single packet swap. Indeed all actual folds
are related by free deck operations there, since translations
are free and the twisted involution has only isolated fixed
points. Each two-sheet neighborhood therefore exchanges different
packets. Other inverses are fixed. In actual coordinates the swap
matches the two packets with opposite shifts. Passing between
the simply connected and effective tori is finite étale and
preserves the indices. All selected primes upstairs lie over
simple primes of the same kind downstairs. In particular, after
taking all downstairs primes of this kind, the omitted determinant
product still has bounded widths. Pullback preserves its Newton
widths in common real coordinates and cannot introduce a selected
prime into the omitted product. The [adjunction theorem](WALL_ADJUNCTION.md)
now gives the symmetric group on packets. This proves individual
and joint assertions in F4 since each selected meridian fixes
every different entry in the list. Its normal closure gives that
symmetric factor separately.

For E use the [large-weight implication](PRIMITIVITY_SUFFICES_E.md)
now that the ordered groups are primitive. Alternatively, only
its individual color argument and the established total formulas
are needed. Each individual group contains all differences of
shifts and maps onto \(S_p\). A matching swap supported in one
entry normally generates its whole zero-total group. Indeed its
commutator with a difference involving a third packet gives a
difference on the swapped pair, also in characteristic two.
Conjugation gives all differences and all projected transpositions.
The packet number grows, as in the large-weight implication.
Thus the joint group contains the product of these kernels, and
its projection to totals is exactly the known norm space.
The [base comparison](UNIFORM_MONODROMY_TRANSFER.md) restores the
simultaneous quotient and Lie base. No additional rotation totals
are available there in E. F4 is already unrestricted.

The proof uses neither a generic-coefficient prediction for
Galois groups nor a count of real folds as a substitute for a
geometric transposition. Its finite checks concern fixed root
lists, with the use of specialization confined to Section 2.
The sequence argument, the adjunction obstruction and the lift
to permutations are mathematical arguments requiring separate
review.



The [independent homogeneous replay](tools/check_wall_homogeneous_sage.py)
uses Sage roots, series products and another prime. See the
[review](WALL_FIELD_REVIEW.md) for the scope of these controls.
