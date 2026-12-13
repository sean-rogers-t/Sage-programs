# Arbitrarily many growing labels in E via specialization of the phases

## Theorem

**Current scope.** In addition to the one- and two-node directions
proved usable below, the covering list can now include **any three**
nodes and **any four containing at least two diagram ends**.
The additional proofs are the [three-label argument](WALL_FIELD_THREE.md),
[interior argument](WALL_FIELD_INTERIOR.md) and
[four-label argument](WALL_FIELD_FOUR.md). In particular the current
dimension bound for possible failures with \(s\ge3\) variable
labels is \(s-3\) by the interior argument, §9. The statements
below record exactly what the original shorter list gives.

Work over \(\mathbb C\), with the simply connected group of type E6,
E7 or E8. Use its weight lattice \(P\), Weyl group \(W\) and positive
roots \(R^+\). We use the [trace construction of Kostant and
Michor](https://arxiv.org/abs/math/0109066) with
[the torus formula](https://arxiv.org/abs/1701.01538). For dominant
integral \(\lambda\ne0\), write \(D\chi_\lambda\) for its logarithmic
torus gradient. The trace normalization is invertible and fixed in
each individual problem. A packet is an orbit of the deck
transformations on its generic inverses, as in the
[deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).

Let \(\mathcal L\subset P_{\mathbb Q}\) be a rational affine space
of positive dimension meeting the integral dominant cone. Write
\(H\) for its direction space and \(S\) for the nodes at which some
vector in \(H\) has a nonzero ordinary Dynkin label. Suppose that

> **Each node of \(S\) occurs in a dominant direction of \(H\)
> supported on at most two nodes.**

The directions may differ and need only cover the support. Then
outside a finite union of **proper rational affine subspaces**
of \(\mathcal L\), every nonzero integral dominant weight there has
symmetric ordered packet monodromy. After possibly removing finitely
many additional weights the [large E theorem](PRIMITIVITY_SUFFICES_E.md)
gives the full individual group on actual inverses and joint groups
for arbitrary finite lists, including mixtures with any other
sufficiently large weights of that type with primitive ordered packet
action. This works also on the simultaneous quotient and Lie bases.
Thus one has all permutations on singletons, every permutation of E7
pairs with all even-total reversals, and every permutation of E6
central triples with rotations constrained exactly by the joint norm
test. The E7 pairs are central for root-lattice weights and use
twisted inversion otherwise. Singletons occur for E8 and for E6
outside the root lattice.

This is a project deduction. It uses the Weyl formula, the internal
[one-label](WALL_SHIFTED_RAYS.md), [adjacent](WALL_FIELD_ADJACENT.md)
and [longer path](WALL_FIELD_PATH.md) pencils, and the arguments cited
below. The bound is ineffective and gives no list of failing weights.

### Consequences

Allow any \(s\ge2\) labels to vary, fixing the rest or bounding them.
Then the possible failures lie in a finite union of rational affine
subspaces of dimension **at most \(s-2\)** in these \(s\) variables.

Indeed apply the theorem first with all \(s\) coordinate directions.
For each resulting exceptional hyperplane write its equation as
\(\sum a_i\lambda_i=c\). If there are coefficients of both signs,
each node with nonzero coefficient belongs to a positive two-node
direction by pairing with an opposite sign. The remaining nodes
have their own coordinate directions. Apply the theorem again. If
all nonzero coefficients have the same sign, nonnegativity bounds
every corresponding label. Two or more such labels already give
the claimed dimension bound. For just one, freeze it and use the
theorem on the others. There are only finitely many fixed backgrounds.

In particular for **three** unrestricted labels the only remaining
infinite possibilities lie along finitely many rational affine lines
on which all three grow proportionally. Indeed a line bounded in the
dominant cone contributes only finitely many weights. Lines growing
at just one or two nodes already have only finitely many possible
exceptions, by [the two-label result](WALL_FIELD_PATH.md).
We do not know from this proof that any genuine exception exists.

## 1. The unrestricted variables

Suppose a failure set escapes every finite union of proper rational
affine subspaces. By countability choose a sequence eventually
avoiding each of them. By the
[strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) we can take wall
weights throughout. Write \(k\) for a nonprincipal ultraproduct of
the complex constant fields. It is algebraically closed of
characteristic zero. Fixed finite polynomial identities and
inequations transfer on a common set of indices in the ultrafilter.

Take any integral dominant \(\delta\in\mathcal L\) and a basis
\(\mu_1,\dots,\mu_h\) of \(H\cap P\). Write
\[
             \lambda=\delta+\sum_{\ell=1}^h m_\ell\mu_\ell .
\]
The integers \(m_\ell\), read in \(k\), are linearly independent
together with 1 over \(\mathbb Q\) by construction. Polynomial
relations are allowed. Fix a covering list of primitive integral
directions \(\sigma\) as in the hypothesis. Their sum \(\mu_+\)
is positive exactly on \(S\). Write \(I\) for its inactive nodes.

On copies \(x,U_1,\ldots,U_h\) of the weight torus put
\[
 \boldsymbol\mu=(\mu_1,\ldots,\mu_h),\quad
 U^v=\prod_\ell U_\ell^{v_\ell},\quad
 \Delta=\operatorname{conv} W\boldsymbol\mu,
\]
\[
 \Psi(x,U)=
 \frac{\sum_{w\in W}\det(w)x^{w(\delta+\rho)}U^{w\boldsymbol\mu}}
      {\sum_{w\in W}\det(w)x^{w\rho}}
 =\sum_{v\in W\boldsymbol\mu} f_v(x)U^v .
\]
By the Weyl formula \(f_{\boldsymbol\mu}\) is the full Levi character
of \(\delta\) on \(I\), including its central part, divided by
\(\prod_{\beta\in R^+\setminus R_I^+}(1-x^{-\beta})\).
Other coefficients are its translates. Indeed \(W_I\) is the
simultaneous stabilizer since it fixes each basis vector, with
the reverse inclusion by \(\mu_+\).

Use \(\partial=D_x+\sum m_\ell D_{U_\ell}\), \(F=\partial\Psi\),
\(M=\partial^2\Psi\). At \(U_\ell=x^{m_\ell}\) at each actual
index these specialize to the raw map and Hessian. On dividing the
first and second derivatives of a vertex term by that term write
\(G_v,C_v\). As in [the identity expansion](WALL_FIELD_TWO.md),
at \(x=\exp(\epsilon y)\), \(y\) generic, put
\(B=w(R^+\setminus R_I^+)\), \(N=|B|\), \(v=w\boldsymbol\mu\).
Then
\[
 g_v=-\sum_{\beta\in B}\frac{\beta}{\beta(y)},\quad
 H_v=g_vg_v^t+\sum_{\beta\in B}\frac{\beta\beta^t}{\beta(y)^2},
 \quad H_v y=-(N+1)g_v,
\]
\[
 G_v=\epsilon^{-1}g_v+w\tau+O(\epsilon),\quad
 C_v=\epsilon^{-2}H_v+O(\epsilon^{-1}),\quad
 C_v^{-1}G_v=-\frac{\epsilon y}{N+1}+O(\epsilon^2).                 \tag{1}
\]
The leading Hessian is positive definite for general real \(y\),
since \(B\) spans, by taking all simple paths from one supported
node. Here \(\tau\) at each actual index is the average of
\(\lambda+\rho\) over \(W_I\). Indeed the Levi character contributes
the average of \(\delta\), by symmetry and its weight coset, the
denominators contribute \(\rho-\rho_I\), and the phase derivatives
give \(\lambda-\delta\). This average has strictly positive labels
on \(S\). Subtracting from a dominant weight any nonnegative
combination of simple roots in \(I\) cannot lower those labels.

Projection along the coefficients of \(\mu_+\) carries the
simultaneous orbit bijectively to \(W\mu_+\), all vertices. Thus the
phase Newton polytope of the determinant equals \(r\Delta\), \(r\)
the rank. Edges exposed from the ordinary polytope of \(\mu_+\)
lift to edges and they connect every vertex. Their displacements
come from the simple edges at the highest vertex and all their Weyl
translates, by the normal cone description as a union of chambers.

## 2. Regrouping without taking a limit in the labels

Over \(k(x)\), consider the irreducible Laurent factors of \(\det M\)
in \(U\), up to units. At actual indices fix their representatives by
transferring this finite product identity, clearing denominators in
\(x\). We make **no** assumption about irreducibility of the transferred
individual factors. For a direction \(\sigma=\sum b_\ell\mu_\ell\) of
our covering list, make the following substitution at actual indices,
leaving a single free torus \(V\):
\[
                  U_\ell=x^{m_\ell}V^{b_\ell}.                    \tag{2}
\]
For any given finite list of Laurent polynomials the new phase polytope
of each nonzero polynomial is exactly the projection of the original
by \(\pi_b(v)=\sum b_\ell v_\ell\), on one common set in the
ultrafilter. Indeed different monomials \(x^a U^v\) in each fixed
finite support have distinct new \(x\)-exponents
\(a+\sum m_\ell v_\ell\) there, by independence. This also handles
Laurent factors over \(k(x)\) by clearing their denominators first.
The \(m_\ell\) can grow at entirely different rates.

By the chain rule \(\partial\) now acts as \(D_x\), holding \(V\)
fixed. The exact alternating sum regroups by \(w\sigma\), replacing
\(I\) above by the inactive set \(J\) of \(\sigma\), replacing the
background \(\delta\) by the **actual** \(\lambda\) of that index
and replacing the phases \(U^v\) by \(V^{w\sigma}\). In particular the
new correction \(\tau'\) is the \(W_J\)-average of \(\lambda+\rho\).
It has positive labels at every node of \(\sigma\).

We use three conclusions about this regrouped equation for **each**
such index over \(\mathbb C(x)\).

* Its Hessian determinant is irreducible up to Laurent units in \(V\).
* Its kernel at a general determinant zero has dimension one, with
  nonzero third derivative on that line.
* That line pairs nontrivially with the gradient at a general zero.

These are exactly the unrestricted polynomial conclusions from
Sections 2–3 of [the one-label proof](WALL_SHIFTED_RAYS.md) and the
mirror proofs for [adjacent](WALL_FIELD_ADJACENT.md) and
[nonadjacent](WALL_FIELD_PATH.md) pairs. We explain why their
coefficient arguments work with this replacement, since their final
asymptotic monodromy theorems would be insufficient here.

1. The one-node direction is fundamental by primitivity. Its leading
   identity pencil and cubic tests are unchanged since they use only
   the Levi dimension being nonzero. The inverse-gradient test also
   uses the first correction \(b'\sigma\). Here \(b'>0\), so it
   applies. Its edges are primitive root steps.
2. For two nodes the homogeneous matrix, crossing and simple-zero
   tests on the mirror again use only the fixed root lists. At each
   pole the Levi character has nonzero value at the identity, the pole
   coefficient after tangential scaling has nonzero leading term,
   and the first correction on the mirror is the restriction of
   \(w\tau'\). In the adjacent case the two corrections used in the
   crossing test differ by a nonzero multiple of the indicated root,
   since that coefficient up to sign is the sum of the two positive
   labels of \(\tau'\). On longer paths two independent functionals
   detect every nonzero \(\tau'\) on their plane. This gives the
   crossing needed for unpowered irreducibility. The simple-zero
   valuation then permits **every** exponent in the primitive
   Laurent variable. The cubic test follows in the same degeneration.
   Inverse-gradient independence uses the rank-two test from the
   [triangle calculation](WALL_FIELD_TWO.md), again valid for every
   nonzero first correction in that plane.

No argument here requires estimates uniform in the higher terms of
the expansion as the background varies. We applied the exact
function-field tests separately at each index. In particular no use
has been made of the finite-exception statement for a growing
background.

### A single irreducible determinant in all the phases

It follows that for each \(\sigma\) exactly one unrestricted factor
has positive projected width, and this factor occurs once. Indeed
the projection equality for Newton polytopes and the product identity
hold simultaneously for the list, and more factors or higher
multiplicity would contradict irreducibility at an actual index.
Call this factor the owner of \(\sigma\).

For an active simple edge at node \(i\), its phase displacement is
up to sign
\((\langle\mu_\ell,\alpha_i^\vee\rangle\alpha_i)_\ell\). It projects
nontrivially under every direction using \(i\). In Minkowski addition
of the factor polytopes any nonpoint contribution on this edge is
parallel to that displacement. Thus the entire edge belongs to one
factor and all directions using \(i\) have that same owner. This holds
also for all Weyl translates of the edge.

Suppose \(i,j\) have different owners and are joined by a path with
no interior active node. Then the two label functionals at \(i,j\)
on \(H\) are independent, as there are directions using one without
the other in each order. Expose the path face using the ordinary
projection along \(\mu_+\). Up to translation and an injective affine
coordinate change its vertices are
\[
                (e_u,e_v),\qquad u\ne v,\quad 1\le u,v\le n
\]
where the path is of type \(A_{n-1}\). Indeed each \(\mu_\ell\)
restricts there as a linear combination of the defining and dual
defining weights with precisely the two label functionals as
coefficients, so both simplex coordinates are retained independently.
The original point is \((1,n)\) in index notation.
The vertices \((1,n),(2,n),(n,1)\) form a triangle face. For instance
use row scores 1 at \(n\), 0 at 1 and 2, negative elsewhere, and
column scores 1 at \(n\), 0 at 1, negative elsewhere. Another
triangle is \((1,n),(1,n-1),(n,1)\) by transposition and reversal.
Any Minkowski summand uses equal fractions of the three displacement
vectors on a triangle, since they must close. These two triangles
share an edge and tie the owners of the two ordinary simple edges.
This is a contradiction.

The active nodes are connected by paths of the kind just used, so
all directions have the same owner. All lifted ordinary edges belong
to it, hence any other summand is a point. To spell out the last
step, each vertex decomposes uniquely in the Minkowski sum, and
along those edges every other summand's vertex stays constant.
They connect every vertex. Every vertex of a summand occurs in such
a decomposition by exposing it with a generic functional. Thus
\(\det M\) is irreducible over \(k(x)\) in the phases.

### Kernel tests

The gradient and the cubic pair nontrivially with the kernel at a
general zero of this unrestricted phase determinant. Indeed corank
one follows from generic simple vanishing. If either pairing vanished
generically, contract with each adjugate column. The resulting Laurent
polynomials would be divisible by the determinant over \(k(x)\).
Transfer those fixed identities and apply (2) for just one direction.
The same adjugate identities would hold on the regrouped determinant,
contradicting the preceding tests.

If \(n\) spans the kernel, we also have, for a constant phase tangent
\(q\in k^{hr}\),
\[
               n^tD_{U,q}F=0\quad\Longrightarrow\quad q=0          \tag{3}
\]
when the equality holds generically. Indeed the adjugate times this
derivative is divisible by \(\det M\), and its phase support is
contained in \(r\Delta\). Newton addition forces a quotient independent
of the phases. Multiplying through by \(M\) and comparing vertex
terms gives a single vector
\(\langle q,v\rangle C_v^{-1}G_v\), the same for all \(v\). Comparing
the first term in (1) already makes all \(\langle q,v\rangle\) equal.
They sum to zero. The vertices span all copies together since the
simple edge displacements and their Weyl translates give every
root direction multiplied by the column of labels at that node,
and these columns span the index space by independence of the basis.
This proves (3).

## 3. From the unrestricted polynomial to the actual group

We give details of the application of the
[log tangent lemma](WALL_FIELD_PHASE.md) to avoid any assumption of
generic independence among the actual powers.

Clear denominators in \(\det M\) and remove the Laurent content in
\(x\) before putting \(U_\ell=x^{m_\ell}\). This is a bounded-width
product with multiplicities, by the fixed supports. One may take the
content over \(k\) and transfer the product identity. Consider any
actual critical primes contributed by the remaining primitive factor.
No root hyperplane is lost, by [the binomial exclusion](WALL_GEOMETRY.md)
for all wall weights. No prime there admits any nontrivial monomial
constant on it, even with exponents varying by index.

Choose generic points \(t\) of such actual primes and take their
ultraproduct. The tuple
\((t,t^{m_1},\ldots,t^{m_h})\) has full ambient torus for smallest
coset over \(k\), by the monomial exclusion and independence. Its
\(k\)-closure is divisorial. Indeed its logarithmic tangent together
with the subspace
\(\Gamma=\{(a,m_1 a,\ldots,m_h a)\}\)
spans the ambient tangent, by the same proof as the log tangent
lemma. The actual \(r-1\) independent tangent derivations belong to
their intersection. Thus codimension is at most one. The primitive
factor vanishes, so its irreducible phase divisor is exactly that
closure by Gauss's lemma, excluding also coincidence with a removed
factor depending just on \(x\). All three kernel tests apply there.
Corank one and nonzero cubic give ordinary simple folds on the actual
primes, since the determinant derivative along the kernel is nonzero.
Their branches are nonconical by the gradient pairing. This transfer
holds for every selected prime on a common set in the ultrafilter,
since otherwise one could choose a bad prime at each offending index.

No inverse escapes above a general point of such a branch. A nonzero
order vector at escape kills the finite target by the residue of
\(d\chi_\lambda=F\cdot d\log t\), forcing a linear wall. If a
second ramifying inverse \(s\) lies above the same branch, use the
joint closure and smallest coset of the two tuples of powers, now
over the ultraproduct of their common branch extensions. By
separability onto the branch, both Hessians kill the same normal
\(n\). Thus \(n^t(dF_t-dF_s)\) kills the whole tangent to this coset
by the joint log tangent lemma, since it kills the tangent of the
closure and \(\Gamma\oplus\Gamma\). A rational vector in the kernel
of projection onto the second tuple, with first entries
\(a,b_1,\ldots,b_h\), gives (3) with \(q_\ell=b_\ell-m_\ell a\)
after subtracting the graph tangent. Thus all those entries are zero.
The first projection already surjects at the coset level. Hence both
projections of this smallest coset are finite surjections.

The rational tangent graph has the form
\(\operatorname{diag}(B,\ldots,B)\). Indeed it preserves \(\Gamma\)
by comparing the actual power relations componentwise after clearing
denominators in the rational graph. More explicitly the second tuple
raised to a common integer power equals monomials in the first up to
constants, on the coset. After transfer and actual substitution, the
rows for \(s^{m_\ell}\) must give \(m_\ell\) times the exponents
for \(s\), by the monomial exclusion. For any coordinate \(u\) of
the first block output from a standard input basis vector on
\(\Gamma\), both \(u\) and every \(m_\ell u\) therefore belong to
\(L=\mathbb Q+\sum\mathbb Q m_\ell\). Multiplication by \(u\)
preserves \(L\), forcing \(u\) algebraic over \(\mathbb Q\).
Since it is represented componentwise by rationals this makes it
a fixed rational in \(k\). Independence now gives the stated graph.

On a common finite cover parametrizing this coset the joint closure
lifts to a common divisor over both phase determinants. Indeed each
projection is finite, the first closure is divisorial, and its phase
width is positive. No factor depending just on \(x\) on the other
side can intervene, by the block form. Under such a separate finite
monomial cover all factors over our irreducible phase divisor have
the same Newton polytope up to translation, since finite deck
translations act transitively on the components. By Newton addition
this gives
\[
                (B^*,\dots,B^*)\Delta=c\Delta,\qquad c>0
\]
with translations removed by vertex barycenters. The same holds after
projection along the coefficients of \(\mu_+\).

On any lifted ordinary edge the leading target is nonzero at every
torus root of the initial determinant over generic \(x\), since its
two endpoint \(G_v\)'s are independent. Indeed if the lists of
mirror hyperplanes in (1) differ then the leading \(g_v\)'s are
independent by their poles and equal contraction with \(y\).
If identical, the first corrections differ by a nonzero multiple
of the edge root, by positivity of \(\tau\). The common leading
vector is not everywhere parallel to that root since the pole list
spans. This proves the independence. Lifted ordinary edges correspond
on the two sides by the projected homothety and vertex bijection.
On the common divisor an initial root for such an edge can be lifted
even if multiple, by one-variable preparation in a primitive Laurent
coordinate with other units generic, allowing fractional powers.
Its initial polynomial is nonconstant up to units, since every
lifted factor has homothetic polytope. Thus the two equal targets
have orders given by the corresponding support maxima. These are
positive (the polytope is centered and full dimensional), forcing
\(c=1\).

The ordinary projected edge vectors are a union of positive multiples
of the entire root system, with multiples the positive labels of
\(\mu_+\). Their shortest ones are preserved because \(B^*\)
preserves the whole set, hence its sum of outer products, a scalar
positive matrix. Thus \(B^*\) preserves the roots and the weight
lattice. The smallest coset is a translated graph on the original
tori by connectedness. Along this graph the target difference
vanishes on our irreducible phase divisor. Its phase support lies
in \(\Delta\), too small for nonzero multiples of a determinant
of polytope \(r\Delta\). Hence the equality holds identically.
Transfer the coefficient identities back. By the paired point
relations the phase translations are the actual powers of the first
translation. Consequently the graph gives a genuine deck operation
between the actual points. This whole comparison, applied along any
offending sequence, excludes other ramified packets on a common set
in the ultrafilter.

Every selected meridian thus gives a single packet transposition.
Deck operations are free here since twisted inversion has only
isolated fixed points. Passing down the finite étale central quotient
to the effective torus preserves indices. After taking all primes
giving such swaps the omitted determinant width there is bounded too,
since the pullback of that omitted product has no selected factor.
The [adjunction bound](WALL_ADJUNCTION.md) now gives symmetric ordered
packet action on a set in the ultrafilter as the norm tends to infinity.
This contradicts the chosen sequence and proves the theorem.

## Dependencies and remaining problem

There is also a short independent ownership argument that works
without any path or root-length hypothesis. If two directions
had different owners, project the full determinant polytope onto
these two directions together. Each owner would have point
projection onto the other coordinate, so Minkowski addition would
give the Cartesian product of the two separate projections.
But every simultaneous orbit pair has the same inner product.
A Cartesian product would require every pair of orbit vertices,
impossible since each orbit spans and has average zero. Hence there
is one owner. The coverage argument using the lifted ordinary
edges still disposes of all other summands. This argument also
works when the two tested directions use more than two nodes.

This deduction needs no pencil computations beyond the prior ones.
See the [audit](WALL_FIELD_REVIEW.md) for those checks. Its main
limitation is precise. A single proportional direction with at least
three positive labels does not admit the specialization (2) onto a
one- or two-node system. Splitting its phase by hand would discard
real power relations and invalidate the tangent comparison. It would
suffice to prove the analogous unrestricted irreducibility and fold
tests for one direction with larger support and **every** dominant
background, to enlarge the covering list in this proof. The finite
exceptions would still need separate treatment.
