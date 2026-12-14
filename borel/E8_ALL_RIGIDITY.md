# E8 inverse fields and their signs after polynomial changes of target

## Results

Use the [classification](E8_ALL_CLASSIFICATION.md) over
\(\mathbb C\). Write \(F_\lambda=D\chi_\lambda/c_\lambda\)
on the ordered Cartan target \(V\), where \(c_\lambda\) is
the trace scalar. On \(\mathfrak g\) use the corresponding
Springer–Cayley map and put \(q:\mathfrak g\to V/W\).
Compare the normal closures of the inverse problems for
\(\lambda\) at \(h\) and \(\mu\) at \(Lh\) inside the same
algebraic closure of the target field. Both weights are nonzero,
integral and dominant. Here \(Lh=L(h)\) can be nonlinear.

**Field theorem (project deduction).** For any polynomial
automorphism of the indicated target, equality of the
splitting fields is equivalent to the corresponding row.

| Target | Necessary and sufficient condition |
|---|---|
| Ordered Cartan \(V\) | \(\lambda=\mu,\ L\in W\) |
| Lie algebra \(\mathfrak g\) | \(\lambda=\mu,\ qL=q\) |
| Lie algebra with \(L\) affine | \(\lambda=\mu,\ L=\pm\phi,\ \phi\in\operatorname{Aut}\mathfrak g\) |

In these cases the inverse sets are identified. In all other
cases the intersection is either trivial or the quadratic
field of the common permutation sign. Section 6 gives an
exact test for any list, including nonlinear frames.

**Sign restrictions (project deductions).** Write
\(D_\lambda\subset V\) for the reduced affine branch divisor
of the sign field. Equality of signs under \(L\) means
\(L^{-1}D_\mu=D_\lambda\). The following restrictions on
that equality are stronger than the field theorem alone.

* For any two weights an **affine** Cartan equivalence of
  signs must be \(L=cw\), \(c\in\mathbb C^\times,\ w\in W\).
  An affine Lie equivalence must be \(L=c\phi\).
* The Cartan assertion holds for **all polynomial**
  automorphisms of the Cartan. Two ingredients are needed.
  An inverse Jacobian estimate handles all rays. A trace
  of logarithmic forms isolates a distinguished branch on
  every support with at least two active nodes.
* For either asserted sign equivalence, the
  [complex phase theorem](E8_ALL_COMPLEX.md) now forces
  \(\lambda=\mu\) and \(c\) an odd-order root of unity
  up to sign. For real \(c\) only \(\pm1\) remain, and the
  same holds for arbitrary complex \(c\) on the
  [highest-root ray](E8_ALL_ROOT_SCALES.md), on each
  [weight of the form \(\omega_7+q\omega_8\), and on positive multiples of the Weyl vector](E8_ALL_PHASE_AXIS.md).
  The Lie assertion for signs here uses affine frames. Neither
  limitation applies to the field theorem.
* The valuation argument also gives
  \(\deg B_\lambda\ge8N_\lambda-O((\max_i d_i)^7)\)
  on the distinguished branch, using the earlier asymptotic
  single-fold theorem. See the degree consequence after §4.2.

For trace maps the normalizations are fixed throughout. A
comparison using independently rescaled gradients is obtained
by first absorbing their constants in the target frames.

## 1. The ordered field and a stronger factorization test

By the classification the groups are \(S_{N_\lambda}\) and
\(S_{N_\mu}\), both degrees larger than six. Equality of the
normal closures implies equal degrees and identifies the
point actions up to relabeling, since these symmetric groups
have only inner automorphisms. Thus there is an isomorphism
of one-point fields over the indicated targets.

More generally take a connected torus isogeny
\(\pi:T'\to T\) and a dominant polynomial map \(L:V\to V\).
Suppose a rational map \(f:T'\dashrightarrow T\) satisfies
\[
                         F_\mu f=L F_\lambda\pi .                 \tag{1}
\]
We claim that \(L\) is a Weyl element, \(\mu=\lambda\),
and \(f=L\pi\) with that Weyl action on the torus. This also
treats the ordinary field comparison by taking \(\pi=1\).

Dominance and the [toric volume lemma](UNIVERSAL_TORUS_DECK_THEOREM.md)
make \(f\) a translated isogeny, since the right side of (1)
is regular. The face condition of that lemma holds because
the edges of a highest-weight character are geometric strings.
Their nonzero roots are simple. Write
\[
 E=\mathbb C(T'),\quad k=\mathbb C(F_\mu f),\quad
 M=\mathbb C(f),\quad K=\mathbb C(F_\lambda\pi).
\]
If \(k\subsetneq K\), the intermediate field \(K\) yields
a proper block for \(E/k\). By the [isogeny argument](E8_ALL_POWERS.md)
every such block lies inside a single \(M\)-packet. Indeed
the point stabilizer moves transitively on all points outside
its packet, using a spare packet to balance translations.
It follows that \(M\subset K\). But \(E/M\) is abelian Galois
while the closure of \(E/K\) surjects onto \(S_{N_\lambda}\).
This is impossible. Hence \(k=K\) and \(L\) is birational.

The inverse of \(L\) is polynomial. Every prime of the
affine target is met densely by \(F_\mu\). Otherwise, over
that prime an inverse would escape on the normalized finite
model, placing the prime on a homogeneous hyperplane by
[logarithmic residue](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
But \(F_\mu\) is étale at 1 above zero and meets each such
hyperplane densely. Since \(f\) is surjective, a pole of
\(L^{-1}\) would give a pole of \(L^{-1}F_\mu f=F_\lambda\pi\)
on a prime dominating that pole divisor. This proves the claim.

All exponents on the right of (1) lie in \(\pi^*Q\).
The distinct nonzero weights on the left stay distinct under
isogeny. They generate \(Q\), since a nontrivial edge contains
consecutive weights differing by a root and the Weyl group
is transitive on roots. Thus \(f\) descends to a translated
isogeny \(T\to T\). Its kernel acts by deck transformations
of \(F_\lambda\), as \(L\) is invertible. That deck group is
trivial by the full symmetric action. The exponent map \(S\)
is consequently unimodular on \(Q\).

Write \(J_\nu\) for the logarithmic Jacobian determinant with
no monomial stripped. By the chain rule and the constant
nonzero Jacobian of \(L\),
\[
             \operatorname{supp}J_\lambda
                       = S\operatorname{supp}J_\mu .
\]
A source translation only rescales coefficients. Each support
is Weyl stable and has some nonzero vector. In Cauchy–Binet
choose a basis of nonzero weights and replace one member by
its opposite. The two sums are different and have positive
coefficients. The sum of outer squares of the support is
therefore positive scalar in an orthonormal frame by Weyl
irreducibility. Hence \(S\) is a similarity and unimodularity
makes it an isometry. The vectors of squared length two in
\(Q\) are exactly the roots. The E8 diagram has no symmetry,
so \(S\in W\).

Remove this Weyl action. Choose an end node whose deletion
leaves an active node for both weights. There are three ends
and each weight can exclude at most one. For its fundamental
normal write the two highest heights as \(a,b>0\). The
retained diagram is connected, so the top weights span an
affine hyperplane, hence the whole space linearly. Their
positive second moment is invertible. This proves dominance
of each top gradient and gives Jacobian heights \(8a,8b\),
so \(a=b\). The maximum height of \(L F_\lambda\) is
\((\deg L)a\) by that same dominance. Thus \(\deg L=1\).
The constant term vanishes by comparing the Laurent gradients.

Equality of the two weight hulls gives \(\lambda=\mu\).
With Weyl action removed, each nonzero weight \(\nu\)
is an eigenvector of \(L\) of eigenvalue \(t_0^\nu\), where
\(t_0\) is the translation. Eigenspaces coincide along every
minimal linear dependence. The weight configuration is
connected by the [support argument](IRREDUCIBLE_DECK_THEOREM.md).
In E8 this also follows directly. The span decomposition by
connected components is permuted by the Weyl group. If it
has several summands, a reflection moving two of them has
rank at least their common dimension after subtracting the
identity. Since its rank is one, transitivity forces a
monomial action in eight lines. The permutation image would
then be generated by transpositions and act transitively,
hence be \(S_8\). Each reflection has nontrivial permutation
image by conjugacy, so each exchanges two lines. Its root
therefore lies in one of the 28 corresponding two-planes.
A rank-two simply laced subsystem has at most three root
lines, giving at most 84 in all, short of 120. This excludes
a nontrivial decomposition.

It follows that \(L\) is scalar. The edge differences again
give \(t_0^\alpha=1\) for all roots, so \(t_0=1\) and the
scalar is one. This proves (1) and the ordered assertion.
Conversely Weyl transport gives exactly the required
identification.

## 2. The full Lie target and the reflection discriminant

We detail why the Lie argument in
[the E7 comparison](E7_ALL_RIGIDITY.md), §5, applies here.
In particular a reflection need not have odd sign.

**An inverse moved by a reflection.** Let \(i\) be active.
Start with the highest root of coefficients
\((2,3,4,6,5,4,3,2)\). Reflect down at positive pairings
away from \(i\) until none remains. Its coefficient at \(i\)
stays at least two, so the root stays positive and is
never simple. Some pairing must be positive by its norm.
The final root \(\alpha\) satisfies
\[
          (\alpha,\alpha_i)=1,\qquad q_0=(\lambda,\alpha)
                                 \ge 2d_i .
\]
It uses at least one other node. In lowering letters
\(x_j=t^{-\alpha_j}\), strip the highest monomial from
\((\alpha,D\chi_\lambda)\). Its \(i\)-edge is
\[
                  R(x)=\sum_{j=0}^{d_i}(q_0-j)x^j .
\]
Every zero has modulus greater than one. Indeed
\((1-x)R=q_0-\sum_{j=1}^{d_i}x^j-(q_0-d_i)x^{d_i+1}\);
the triangle inequality leaves only \(x=1\) on the closed
unit disc and \(R(1)>0\).

Write \(J_\lambda=K_*A\) up to units with the distinguished
nonconical prime. \(A\) can be normalized polynomial with
constant term one and all its edge zeros on the unit circle.
For rays it is one by the [end](WALL_DET_END_RAYS.md) and
[internal](WALL_DET_INTERNAL_RAYS.md) results. For strict
weights use the [Weyl product](ADE_REGULAR_DETERMINANT.md).
For other supports see the [simple edge](WALL_FACE_SIEVE.md)
and [mixed edge](E8_ALL_PATH.md) results. Let the other
letters approach zero with \(x_i\) close to a root of \(R\).
The complex root continuity theorem gives solutions of
the full wall equation with \(A\ne0\) and \(t^\alpha\ne1\),
the latter monomial having a pole in the limit. Such a wall
component cannot equal \(K_*\), by its nonconical image.
Thus it meets the étale locus densely and dominates the
wall. A general ordered wall value has distinct regular
inverse sheets \(t,s_\alpha t\). Across the Weyl quotient
a half-turn and the change of marking exchange them, giving
nontrivial inertia. Equivalently use the transverse rank-one
Lie slice with characteristic equation \(X^2-z=0\).
This proves branching of the splitting field along the Lie
discriminant \(\Delta\).

**Recognition of the quotient.** The restriction of \(\Delta\)
is the product of squared positive roots. It is reduced and
irreducible on \(\mathfrak g\). Any factor would be invariant
by connectedness and absence of group characters. Its
restriction has constant even order on all reflecting
hyperplanes. This leaves only zero or two. Equality of
splitting fields makes \(\Delta\circ L\) a branch component
for the first field and hence invariant by the same argument.

For a general \(x\) move along \(\operatorname{Ad}(u(t))x\)
for a root subgroup \(u\). Its \(L\)-image avoids the
discriminant for every finite \(t\) by invariance. The
Cartan marking splits over this affine line because it is
finite étale. On a polynomial lift every root value is a
polynomial unit and thus constant. Roots span, so \(qL\)
is invariant under all root subgroups and hence under
the adjoint group. Chevalley restriction gives \(qL=Mq\).
Using \(L^{-1}\) too proves \(M\) is a polynomial
automorphism.

The critical values of \(q\) are precisely the discriminant
on the quotient. The map is submersive at regular semisimple
points. At a semisimple wall point each differential kills
all root directions and a Cartan direction by reflection.
Thus \(M\) preserves that discriminant, and lifts to a
polynomial automorphism of \(V\). For detail, the subgroup
of the Weyl cover on the open is normally generated by
squares of discriminant meridians. They lift by simple
order-two ramification. Conversely upstairs the meridians
of the hyperplanes normally generate, by filling loops in
the vector space and perturbing discs transversely. Such
meridians project to the squares. The lift is algebraic
by the finite étale fiber product and extends across the
boundary by normalization.

This lift permutes root hyperplanes, so the pullbacks of
linear root forms are constants times linear root forms.
It is linear. For adjacent simple roots use the third
root line in their A2 plane to see that the two constants
agree up to sign. Connectedness then gives a common
scalar times a root automorphism. Equivalently compare
the inner products by the adjacent sums and the two-line
planes of nonadjacent roots. The lift belongs to
\(\mathbb C^\times W\).

After marking, the inverse comparison is therefore the
ordered comparison up to a scalar. The common regular
orbit factor is geometrically integral. Adjoining its
function field cannot turn unequal finite Galois extensions
into equal ones, by linear disjointness from their
compositum. Section 1 gives \(\lambda=\mu\) and the scalar
is \(\pm1\), both inducing the identity downstairs.
Conversely the generic inverse problem on \(\mathfrak g\)
is pulled back from the quotient by \(q\), as in
[the classification](E8_ALL_CLASSIFICATION.md), §4.
This proves the Lie field assertion. Section 3 below gives
the affine form. Nonlinear changes really can preserve \(q\).
For a root vector \(e\) and Killing form \(B\), the map
\(x\mapsto\exp(B(x,e)\operatorname{ad}e)x\) is polynomial,
preserves \(B(x,e)\), and has polynomial inverse by negating
the exponent.

## 3. What sign alone forces in affine frames

The Cartan sign support is Weyl stable. It has a nonconical
component on which the quadratic form varies. Indeed the
[inner corner](E8_ALL_SIGNS.md) and the
[end arcs](E8_ALL_ENDS.md) approach infinity on an odd
branch with leading direction a nonzero multiple of a
real vector. Even on the last mixed real and circular arc
the radial coordinate dominates. The quadratic value has
a pole there. An affine equivalence between sign supports
necessarily fixes zero. Each support is invariant under
negation. Two different centers would yield a nonzero
translation, hence a line of translations by polynomiality.
Its Weyl translates span the space, impossible for a proper
nonempty divisor.

**Finiteness.** The linear stabilizer of the reduced Cartan
divisor is finite. Its Lie algebra is Weyl stable, and
\[
   \operatorname{End} V
            =\mathbf1\oplus\bigwedge^2 V\oplus
                              \operatorname{Sym}^2_0 V
\]
is multiplicity free with irreducible summands. For the
alternating space use the D8 subgroup. The coordinate
lines have distinct even-sign characters and are permuted
transitively. The off-diagonal symmetric lines give the
same test and the diagonal contrasts give a second
irreducible of different dimension. Reflection in the
half-root \((1,\ldots,1)/2\) mixes these two pieces.
This proves the assertions without a character table.
The scalar Lie algebra is excluded by nonconicality.
The full orthogonal Lie algebra is excluded by variation
of the quadratic form on a component, since each nonzero
level is one orbit. The traceless symmetrics generate
skews under brackets. Thus the stabilizer Lie algebra is
zero, proving finiteness.

**Recognizing the E8 reflections.** In any finite linear group
containing \(W\), each involutive reflection belongs to
\(W\). Average a positive Hermitian form. Its Weyl invariance
makes it a multiple of the standard form. Let \(v\) be a
unit complex normal for the given reflection \(s\). For
each of the 120 root lines take a representative \(\alpha\)
and set
\[
  b_\alpha=4|\langle v,\alpha/\sqrt2\rangle|^2
      =\operatorname{tr}(s s_\alpha)-4,\qquad
  \sum_{\alpha/\pm} b_\alpha=60 .
\]
The sum follows from the scalar sum of orthogonal projectors.
On the plane of the two normals the product has eigenvalues
\(\zeta,\zeta^{-1}\) with \(\zeta\) a root of unity, using
\(\zeta=1\) for identical reflections. Thus
\(b_\alpha=2+\zeta+\zeta^{-1}\) is a totally nonnegative
algebraic integer. In a common number field each nonzero
one has average trace at least one by its nonzero integral
norm and the arithmetic-geometric mean inequality. Averaging
the sum proves that at least 60 lines are perpendicular
to \(v\).

A generic real combination of its real and imaginary parts
has just the same orthogonal roots. Move that real vector
into a closed chamber. The root counts on the eight
fundamental rays are
\[
                  84,\ 56,\ 44,\ 28,\ 32,\ 46,\ 74,\ 126 .
\]
Beyond the last ray none can have 120 perpendicular roots,
since a positive combination imposes all the individual
vanishings. The last ray is the highest-root line, with
perpendicular E7 spanning a hyperplane. Hence the original
complex normal is on a root line too. This proves the
reflection assertion.

An affine identification \(L\) of signs transports \(W\)
into the finite linear stabilizer of the other divisor.
Its conjugated generating reflections belong to \(W\)
by the assertion. Thus \(L\) normalizes \(W\), and the A2
argument in §2 gives \(L\in\mathbb C^\times W\).

**Lie frames.** The Lie sign support contains the saturation
of the Cartan support off the walls and can also have a
component on the Lie discriminant. Only the former is needed.
Indeed the marking comparison is étale over regular semisimple
values, and the nonconical component above meets this open
densely. The Cartan divisor obtained by closing the off-wall
part has the same finiteness proof. By the
[Cartan tangent argument](F4_LIE_RIGIDITY.md), §2, the
connected linear stabilizer of the Lie sign support is the
adjoint group. Explicitly, an infinitesimal stabilizer projects
on every Cartan to a field tangent to that Cartan divisor,
hence zero. The root proof there shows a linear field
everywhere tangent to general regular orbits is inner.
The same center-of-symmetry proof excludes translations
using adjoint irreducibility. An affine sign equivalence
therefore normalizes the adjoint group, so is \(c\phi\)
by simplicity and Schur's lemma. This proves the affine
claim for signs and also gives the affine specialization
of §2. For real \(c\), a sign comparison reduces to the
positive-scale theorem on the Cartan by marking and
\(-1\in W\). In the Lie case one can remove the same
geometrically integral orbit factor as above.

## 4. A polynomial sign criterion from the inverse Jacobian

Here is a sufficient criterion for finiteness of the **polynomial**
stabilizer of a Weyl-stable hypersurface \(D\) in the Cartan.
Write \(P\) for a reduced equation of \(D\). Suppose that

1. \(D\ne\varnothing\).
2. For one \(F=F_\lambda\), the image of each torus
   Jacobian prime having divisorial image is contained in \(D\).

In this section \(D\) denotes a target hypersurface, and
\(J\) is the logarithmic Jacobian of \(F\) in lattice
coordinates. The proof needs the squarefreeness of proper
character faces established by the edge argument. It does not
assume finiteness of the torus map over the whole affine target.

### 4.1. An escaping inverse contributes a zero, not a pole

Take the norm of \(1/J\) in the extension
\(\mathbb C(T)/\mathbb C(V)\). We claim that it has no
affine pole outside \(D\). At a prime on the base, consider
any prolongation to the torus field. If all characters
are units its center in \(T\) dominates the base prime
and has codimension one. Condition 2 then suffices.

Otherwise the order vector is nonzero and the base divisor
is its annihilating hyperplane by logarithmic residue.
Choose a torus basis \(t_1,\ldots,t_n\), \(n=8\), adapted to
the order vector, and the dual gradient coordinates
\((a,b_2,\ldots,b_n)\) on the target. Only \(t_1\) has
nonzero order and the hyperplane is \(a=0\). After a finite
residue extension and formal completion take a parameter
\(s\) with \(a=s^e\), \(e\) the ramification index. Thus
\(t_1=s^r u_1,\ t_j=u_j\) for \(j>1\) with all \(u_j\)
units in a power series ring over a finite extension of
\(\mathbb C(b_2,\ldots,b_n)\). This representation follows
by extracting an \(e\)-th root of a unit after a residue
extension in characteristic zero.

The matrix of inverse logarithmic derivatives is symmetric
because it is the inverse of a Hessian. In particular
\[
       \partial_a\log u_j
                 =\partial_{b_j}\log t_1
                 =\partial_{b_j}\log u_1,\qquad j>1 .
\]
These symbols denote logarithmic differentials evaluated
on the indicated derivations. The right side is regular
since \(s\) is fixed when differentiating \(b\). As
\(\partial_a=(es^{e-1})^{-1}\partial_s\), there are no
terms of orders \(1,\ldots,e-1\) in \(u_j\). The angular
residue tuple has transcendence degree at most \(n-3\)
by the [squarefree-face bound](UNIVERSAL_TORUS_DECK_THEOREM.md).
Thus the \((n-1)\)-square block
\((\partial_{b_i}\log u_j)_{i,j>1}\) is a matrix of rank
at most \(n-3\) plus \(O(s^e)\). Its determinant has
order at least \(2e\) and its first minors of size \(n-2\)
have order at least \(e\). Only the radial-radial entry
of the full inverse matrix can have a pole, of order at
most \(e\). Expansion by the two blocks proves
\[
                         \operatorname{ord}_s(1/J)\ge e .
\]
This gain accounts for arbitrary ramification at an affine
escape. Regularity of the logarithmic volume upstairs alone
would not prove it for large \(e\).

### 4.2. Integral pluriforms that recover the coordinates

Take a constant target volume \(\Omega\), let \(N=\deg F\)
and form the rational \(N\)-fold tensor
\[
              \sigma=\Omega^{\otimes N}\operatorname{Nm}(1/J).
\]
It is regular on \(U=V\setminus D\). For every geometric
divisorial valuation \(v\) of the target field one has
\[
         \operatorname{ord}_v\sigma+N\ge0,\qquad
         \operatorname{ord}_v\sigma+N=0
                         \ \Longrightarrow\ v(P)<0 .              \tag{2}
\]

Indeed extend \(v\) to a splitting field. There \(\sigma\)
pulls back to the tensor product over the \(N\) inverse
points of the logarithmic volumes
\(\bigwedge_i d\log t_i\), up to a constant. Each volume
has order at least \(-1\). Under a prolongation of
ramification index \(r\), the quantity on the left of
(2) multiplies by \(r\), since a normal differential gains
\(r-1\). Equality implies order \(-1\) for every volume.
In coordinates adapted to one inverse order vector,
this forces that vector to be nonzero and all \(n-1\)
angular residues to be algebraically independent. Otherwise
the logarithmic wedge residue would vanish. The resulting
valuation on this torus is monomial, because leading angular
terms of a Laurent polynomial cannot cancel on independent
residues. The Laurent polynomial \(P(F(t))\) is nonconstant
by dominance and has Weyl-stable support. Its Newton hull
contains zero in the interior by Weyl irreducibility and
opposition. It therefore has strictly negative order for
each such monomial valuation, proving (2).

Choose a smooth projective compactification of \(U\) with
simple normal crossings boundary by
[embedded resolution in characteristic zero](https://arxiv.org/abs/alg-geom/9508005).
Let \(h_i\) be the affine coordinates of \(V\), and put
\(h_0=1\). For positive integers \(\ell,k\) set
\[
              \eta_i=h_i\,P^{-\ell}\,\sigma^{\otimes k},
                       \qquad m=Nk .
\]
Choose \(\ell\) large enough to make
\(v(h_i)-\ell v(P)>0\) at the finitely many boundary
components where equality holds in (2). Then choose \(k\)
large enough that at every other boundary component
\[
            v(h_i)-\ell v(P)+k(\operatorname{ord}_v\sigma+N)>0 .
\]
All \(\eta_i\) are regular on \(U\). Each now has finite
integral of \(|\eta_i|^{2/m}\), understood in local
coordinates as \(|f|^{2/m}\) times Euclidean volume for
a coefficient \(f\) in the \(m\)-th power of the coordinate
volume. Indeed boundary orders strictly greater than
\(-m\) give local integrability in normal crossings
coordinates. The ratios \(\eta_i/\eta_0\) recover all
coordinates.

### A degree consequence independent of the stabilizer problem

The following estimate uses the inverse Jacobian in §§4.1–4.2.
No hypothesis on the parity of other critical images is
needed. For the distinguished critical prime put
\[
  B_\lambda=\overline{F_\lambda(K_*)},\quad
  e_\lambda=[\mathbb C(K_*):\mathbb C(B_\lambda)],\quad
  D_0=\max_i d_i .
\]
Then
\[
    e_\lambda\deg B_\lambda
                 \ \ge\ 8N_\lambda - O(D_0^7).
\]
The implicit constant is absolute for E8. In particular,
using the [asymptotic single-fold input](ALL_SUPPORT_SINGLE_FOLD.md)
and the [uniform degree theorem](E6_ALL_GROWTH_REVIEW.md),
\[
    \deg B_\lambda\ge 8N_\lambda-O(D_0^7),\qquad
    \deg B_\lambda\asymp N_\lambda\asymp D_0^8 .
\]
These are ordinary affine hypersurface degrees. On taking a
product of signs the earliest such branch survives at positive
scales by [triangularity](E8_ALL_SIGNS.md).

Indeed \(\sigma\) has order at least \(-N_\lambda\) at
ordinary infinity, whereas \(\Omega\) has order \(-9\).
Hence \(\operatorname{Nm}(1/J)\) has a zero of order
at least \(8N_\lambda\) there. Its principal divisor on
projective space has degree zero, so the sum of affine pole
degrees with multiplicity is at least \(8N_\lambda\).
Every finite escape contributes a zero by §4.1, even on an
affine prime that also sees regular torus inverses. Thus
the total of
\[
      \operatorname{ord}_{C}J\,
            [\mathbb C(C):\mathbb C(\overline{F_\lambda(C)})]\,
                       \deg\overline{F_\lambda(C)}
\]
over the torus Jacobian primes \(C\) having divisorial image
is at least \(8N_\lambda\), by the valuation formula for a
norm. This lower bound counts with degree and ramification.
Contracted primes contribute nothing. The selected prime
occurs simply by its ordinary fold.

First dispose of strictly dominant weights separately. Their
complementary product can have unbounded degree. But its
components map into root lines by [the regular determinant theorem](ADE_REGULAR_DETERMINANT.md),
so their entire divisorial contribution is zero.
On a ray the complement is a unit. On all **proper walls**
with at least two active nodes the edge bounds
of [the sieve](E8_ALL_SIEVE.md), §§1–3, apply whenever the
complement is normalized with constant term one and all active
edge roots equal \(-1\), by
[the simple-wall result](WALL_FACE_SIEVE.md), §1, or the
[mixed argument](E8_ALL_PATH.md). In the simple-wall case
the tail letters have nonnegative simple deficits, and the
degree of a single active edge is unchanged when those
letters are expanded in simple lowering letters. The labels
at inactive nodes then vanish. The cited sieve sections
use no other mixed-support hypothesis. In particular each
active edge degree is at most \(6\cdot2\), and each inactive
one at most five. Thus its centered dominant weight has all
labels at most twelve. In E8 the inverse Cartan matrix has
entry sum 620. The full degree in the lowering letters is
at most \(2\cdot620\cdot12\), by the range from the dominant
to the opposite vertex. For each affine linear combination
of the outputs, clearing Laurent denominators costs degree
at most \(2\cdot620\,D_0\) by the same argument. Intersecting
the complement with the seven equations of a general line
therefore bounds its displayed contributions by
\[
                     14880\,(1240 D_0)^7 .
\]
Indeed each divisorial image meets a general line transversely
in its degree many affine points and the map on the prime is
generically étale. The isolated intersection counts include
its exponent in the product, by restriction to a transverse
curve. Boundary components after clearing denominators cannot
decrease the Bézout bound on isolated solutions. This proves
the first inequality. Intersecting the full Jacobian instead
also gives an \(O(D_0^8)\) upper bound.

Outside a fixed finite set, \(e_\lambda=1\) by the earlier
asymptotic theorem, since its vertex fold is on this prime,
as verified in the [specialization comparison](E8_ALL_SPECIALIZATION.md),
§4. Increasing the constant accounts for the finite exceptions.
The degrees are positive there, so the order comparison follows.
For checks, the [adjoint degree](EXCEPTIONAL_GAUSS_WORK.md)
achieves \(8\cdot328\,320\). The [3875 branch](E8_ALL_3875.md)
has excess \(81\,454\,080-8\cdot9\,778\,560=3\,225\,600\).
The estimate does not assert equality or degree one of the
critical map for arbitrary weights.

### 4.3. Finiteness of the polynomial stabilizer

The space \(S_m\) of regular algebraic \(m\)-canonical forms
on \(U\) of finite integral as above is finite dimensional.
For example the coefficient of such a form can have poles
of order at most \(m-1\) at a general point of each component
of \(D\). Clear the denominator \(P^{m-1}\). Integrability
at the general hyperplane at infinity then bounds the
numerator degree since \(\Omega\) has pole order \(n+1\).
The space is intrinsic by change of variables. Pullback acts
by linear isometries of the functional
\(\eta\mapsto\int_U|\eta|^{2/m}\). A triangle inequality
for a norm is unnecessary. This functional is continuous
in the finite-dimensional space by dominated convergence
on bounded coefficient sets, and positive on its unit
sphere in any auxiliary Hermitian norm. Thus all pullback
matrices are bounded.

Since the coordinates are ratios in \(S_m\), the polynomial
automorphisms of \(V\) preserving \(D\) have uniformly
bounded degree. Indeed their coordinate functions are
ratios of two coefficients from a fixed finite-dimensional
space of rational functions and are polynomial, so clearing
common denominators bounds their degrees. The same holds for
their inverses. Parameterize the maps and inverses by these
bounded coefficients, with the equations of mutual inversion
and \(P\circ L=cP,\ c\ne0\). This is a variety of finite
type. The pullback matrices are regular functions of these
parameters, as one sees by evaluation at a finite set of
points of \(U\) separating \(S_m\). Every bounded regular
function on an irreducible complex variety is constant,
since a nonconstant one has cofinite image in the affine
line. The matrices therefore take only finitely many values.
They act faithfully by the coordinate ratios. This proves
the asserted finiteness.


### 4.4. A trace that isolates one critical prime

We now remove condition 2 whenever there are at least two
active nodes. This also gives a second proof for strictly
dominant weights. The key is to take the trace of one
logarithmic form with a pole at the distinguished prime.
The other critical primes need no restriction on their images.

Let \(K\) be a Laurent equation of the distinguished prime
\(K_*\), and write \(B=\overline{F(K_*)}\) and \(P_B\) for a
reduced equation of \(B\) on the Cartan. This is an irreducible
nonconical hypersurface in the sign divisor \(D_\lambda\)
by the [odd-branch theorem](E8_ALL_SIGNS.md). We may take
\(K\) Weyl invariant up to constants. Indeed the centered
complement in the Jacobian has integral dominant vertex
by \(P(E8)=Q(E8)\) and the integral edge lengths. Translate
it by a monomial to center it and use the complementary
equation for \(K\). The Jacobian itself is invariant.
Also \(P_B\) is Weyl invariant. A nontrivial scalar on a
reflection would be \(-1\) and force its wall as a factor.

For constant torus log tangent vectors \(u\) form the trace
of top differentials
\[
 \eta_u=\operatorname{Tr}_{\mathbb C(T)/\mathbb C(V)}
                   (d\log K\wedge\iota_u\omega)
                    =R_u(h)\,\Omega/P_B(h).                     \tag{3}
\]
Here the trace sums the pullbacks under the inverse sheets.
It has order at least \(-1\) at every divisorial valuation,
by the logarithmic wedge bound upstairs and the ramification
formula in §4.2. Its only possible affine pole is on \(B\).
For inverse letters that are units over an affine prime,
the torus center dominates that prime and only \(K=0\)
can contribute. At an escape the angular residues have
transcendence degree at most five. Even adding the residue
of the unit part of \(K\) and one radial log direction
gives log rank at most seven. Thus there is no residue
there. As a consequence \(R_u\) is polynomial. Equivariance
of \(F\) and the matching determinants on \(\omega,\Omega\)
give \(R_u(wh)=R_{w^{-1}u}(h)\).

At the general point of \(B\) the residue of (3) equals
\[
          \operatorname{Tr}_{K_*/B}
                        \bigl((\iota_u\omega)|_{K_*}\bigr).        \tag{4}
\]
Indeed at a general fold two inverse lifts each contribute
one half of the logarithmic residue, as is seen by pulling
back the target parameter to a square. Other critical
primes make no contribution, since \(K\) is a unit there.
The same local calculation works on an étale ordering of
the general points of \(K_*/B\). To prove finiteness of
the polynomial stabilizer it will suffice to prove that
(4) is nonzero for **some** \(u\). One cannot infer this
from generic finiteness of \(K_*\to B\) alone.

### 4.5. A residue on the branch itself

Let \(\ell\) assign cost one to each active simple root
and zero to each inactive one. Set \(H=(\ell,\lambda)\).
Use the [first-layer notation and calculation](E8_ALL_BRANCH.md),
§§1–3. Put
\[
     t^{-\alpha_i}=\epsilon^{\ell_i}x_i,\qquad
     U=\sum_{\substack{\gamma>0\\\ell(\gamma)=1}}x^\gamma,\qquad
     M=D^2 U.
\]
A bar denotes projection along \(\lambda\). At \(x^\lambda=1\)
the limiting system after radial normalization is
\(\overline{DU}=Y\). We use that at a general nonconical
branch point of this system the critical inverse is an
ordinary fold and is unique **on the leading systems**
\(x^\lambda=\pm1\) taken together. For mixed supports this
is precisely the leading comparison in the cited proof.
For a simple vertex take the independent first root
letters \(y_j\) of [the tail calculation](WALL_SIMPLE_VERTEX.md).
Here \(U=\sum y_j\), \(x^\lambda=\prod y_j^{b_j}\)
with \(b_j>0\). The kernel normal at a critical point
has entries \(b_j/y_j\). At any competing general
critical inverse the same normal must occur, by separability
on a dominant component. This forces a common rescaling
of every letter, and equality of the nonzero projected
target makes the scale one.

We also need that the limiting normal is general in
\(\mathbb P(\ker\lambda)\). In the centered coordinates
of the first-layer proof write the masses as \(B_i\)
and \(\lambda=\sum a_i\beta_i\), with \(i\) active.
At angular identity choose the reciprocal-mass point
\(\sum a_i^2/B_i=0\) there. Here \(M\) is invertible,
the angular block being the weighted sum of covariances
\(C_i\). This is the nonresonance check of that proof.
For simple vertices one may use the independent \(y_j\)
directly. In the mixed case \(Z=M^{-1}\lambda\) has
entries \(a_i/B_i\) and zero angular entries. The tensor
\(D^3U(Z,-,-)\) has active block
\(\operatorname{diag}(a_i)\), angular block \(\sum a_i C_i\)
and zero mixed block by centering. It is positive definite
in the real frame, since every inactive component is
attached. In the simple case it is \(\operatorname{diag}(b_j)\).
Rescaling to the selected level of \(x^\lambda\) multiplies
\(M\) and \(Z\) by inverse factors and leaves the tensor
unchanged. Its restriction to \(\ker\lambda\) is
invertible. The implicit theorem for
\((M|_{\ker\lambda})v=0\) now proves the required dominance.

Lift this leading fold along the ordinary branch chart as
in [the leading proof](E8_ALL_BRANCH.md), §5. Use six
independent parameters on its leading critical locus and
a radial variable \(\epsilon\). The radial target has
pole \(H\) and the projected first correction is
\(-\epsilon^{1-H}Y\). The chart dominates \(B\) since
the leading branch varies in six dimensions and the
radial direction is independent. It lies on \(K_*\)
by construction. The leading units of the selected
critical inverse have six algebraically independent
angular coordinates modulo the order scaling. Indeed
the leading slice has dimension six and \(x^\lambda=1\)
is transverse to that scaling because \(H>0\). Hence
the logarithmic seven-form \(\iota_u\omega\) has nonzero
\(d\epsilon/\epsilon\) residue there for some constant
\(u\). In a lattice basis adapted to the order vector
one may simply take six independent angular differentials
together with the radial one.

We claim that every **other** lift contributing to (4)
has zero such residue. Work in a common Puiseux field
over the general six parameters. Write the other order
vector as \(p\) in the convention \(t=\epsilon^{-p}\)
times units. Let \(h\ge H\) be the greatest weight
height at \(p\), and \(\psi\) the exposed character.
After Weyl transport write \(w\in W\lambda\) for the
transported leading target, suppressing the constant
trace scalar. At the leading unit we have
\[
 D\psi=\begin{cases}0&h>H,\\ w&h=H.\end{cases}
\]
Also \(D^2\psi\) kills a general line of
\(\mathbb P(\ker w)\), since the dominating critical
lifts have the same branch normal. The normal tends to
the slice normal by the scaled inverse function theorem:
in the leading equations the radial derivative fixes
\(x^\lambda\) and projection removes the top term.
Equivalently a limiting kernel vector first annihilates
the top rank-one term and then lies in the kernel of
\(M|_{\ker\lambda}\) by the order-one equation. A nonzero log residue
requires six independent angular units modulo the order
scaling. Thus **two** independent homogeneous conditions
on the leading units suffice to kill the residue.
Homogeneous here refers to \(p\)-scaling. A locus of
codimension at least two in the eight-dimensional torus
has angular dimension at most five after that scaling.

* At \(h>H\) the gradient equation forces a singular zero
  by the positive height. This imposes codimension at least
  two by squarefreeness.
* At \(h=H\) on a positive-dimensional face the necessary
  constraint is \(D\psi\in\mathbb C^\times w\). The
  codimension-two assertion for faces of dimension at
  least two, and exclusion of edges, are proved in §4.6.
* At an equal-height vertex the original vertex is
  \(\pm\lambda\) by the gradient line. Invert if necessary
  and make \(p\) dominant by the inactive Weyl group.
  Put \(s=\min_{i\ \mathrm{active}}p_i>0\). If \(s<1\),
  take \(U_s\) to be the first roots of \(U\) of
  \(p\)-cost \(s\). They give the entire correction at
  this cost. Projecting the target forces \(DU_s\)
  parallel to \(\lambda\). But \(p-s\ell\) kills all
  its exponents and pairs with \(\lambda\) to
  \(H(1-s)>0\). Thus \(DU_s=0\), giving \(U_s=0\) too.
  Its distinct exponents are all roots of the same norm,
  so each edge has only two terms, and \(U_s\) is squarefree
  by the edge argument. Again there are two conditions.
  If \(s\ge1\), the equality \((p,\lambda)=H\) with
  all simple coefficients of \(\lambda\) positive forces
  \(p=\ell\). This gives the original leading systems,
  including the minus sign for the inverted chart.
  Their uniqueness and ordinary lifting give just the
  selected section, since a degree-two fold neighborhood
  has only one critical point over its own branch.

The contraction on the selected section therefore contributes
the only nonzero residue in (4). A common ramified parameter
change multiplies this residue by a positive integer and
cannot destroy it. This proves \(R_u\ne0\) in (3).
Unlike a proof of a single actual swap, this argument allows
other critical inverses. Their angular dimension loss is
what matters.

### 4.6. The positive-dimensional face assertion

All exposed faces of the irreducible character in this
argument have geometric strings on their edges. Since
there are at least two active nodes, \(w\) cannot be
parallel to a root. The dominant root of E8 is
\(\omega_8\).

First suppose \((p,w)=0\). Euler homogeneity gives
\(\psi=0\). On a divisorial component of the gradient-line
locus, take its irreducible Laurent equation \(B_0\).
Then \(B_0\) divides \(\psi\) simply, and divides
\(\partial\psi\) for each constant log derivative
annihilating \(w\). Hence \(B_0\mid\partial B_0\).
The quotient is constant by containment of Newton hulls.
All exponent differences of \(B_0\) are parallel to \(w\).
Such a segment summand would force an edge in that
direction in the original face, impossible.

Now let \((p,w)\ne0\) and put
\(\tau=H w/(p,w)\). Then \(D\log\psi=\tau\)
on the locus. On any divisorial component, after adjoining
\(t^\tau\) on a finite torus cover, \(\psi/t^\tau\)
is a nonzero constant \(c\) by differentiation.
Thus \(\psi-c t^\tau\) has a repeated divisor. We show
this is impossible when the face has dimension at least
two. The slope is in the affine span of the face and
\(\|\tau\|\ge\|\lambda\|\) by opposition and maximal height.
Thus \(\tau\) is outside the face or one of its vertices,
since all vertices have the same norm.

If the subtracted exponent is a vertex of the resulting
hull, every edge avoiding it is unchanged and squarefree.
The graph of the other vertices is connected. For example
a generic linear function minimized at the distinguished
vertex gives increasing edge paths to the maximum avoiding
that vertex. In a Newton sum coming from a square factor,
the vertex contributed by that factor is constant along
each squarefree edge, by multiplication of initials.
Consequently it is the same at all the other vertices.
At the distinguished vertex its differences from that
common value must be parallel to each incident edge.
Two nonparallel edges force the difference to be zero.
Hence the putative factor is a monomial.

If an original vertex was canceled completely, move it
to the highest weight. Every nonconstant deficit has
total active degree at least one. The primitive outgoing
steps have degree exactly one, since they are inactive
stabilizer translates of active simple roots. Thus the
remaining hull is exactly the truncation at degree one.
Indeed all new intersections on outgoing edges are
actual weights by the root strings. The old vertices
except the removed one are connected along unchanged
edges, and each new vertex connects to an old endpoint
along a shortened geometric string. All these edges
are squarefree. The same Newton argument excludes a
square factor. The argument works on the finite cover
as geometric strings remain squarefree there.

Finally on an edge write \(\psi\) as a monomial times
\(f(x)=1+\cdots+x^d\). A nonzero radial component fixes
\(r=x f'/f\) at a rational value, hence fixes the letter
up to finitely many choices. A general limiting normal
therefore requires rank one of the face Hessian.
The radial Schur complement gives \(x\,dr/dx=0\).
At \(x=1\) this log derivative is strictly positive
by variance. Else put \(x=t^2\) and \(R=2r-d\).
The identity for
\(g=t^{-d}f(t^2)=(t^{d+1}-t^{-d-1})/(t-t^{-1})\),
obtained by differentiating twice, gives at such a point
\[
                R^2+2\frac{x+1}{x-1}R=d(d+2).
\]
This forces \(R\ne0\) and \(x\) rational. But
\((fD_x^2 f-(D_x f)^2)/x\), \(D_x=x\partial_x\),
is monic integral with constant term one by the
two-end coefficients of the string. Thus \(x=\pm1\).
At \(-1\) either \(f=0\) or the curvature numerator
equals \(d(d+2)/4\), excluding both possibilities.
The tangent case was already excluded above: on an edge
it would require a root-parallel target.

### 4.7. From a nonzero trace to finiteness

Put \(R_u=(u,R)\). The nonzero polynomial map
\(R:V\to V\) is Weyl equivariant and hence dominant
in E8. Indeed the eight orthogonal roots
\(e_{2j-1}\pm e_{2j}\), \(1\le j\le4\), give independent
coordinate sign changes in their orthogonal frame. All
components of \(R\) are nonzero by irreducibility. The
leading exponent in each component, for a common
lexicographic order, reduces modulo two to the corresponding
coordinate vector. The exponent matrix is therefore
invertible over \(\mathbb Q\), so the components are
algebraically independent by their leading monomials.

Let \(\mathcal L\) be the space of rational top forms
regular on \(U=V\setminus D_\lambda\) of order at least
\(-1\) at every divisorial valuation. With \(P\) the reduced
equation of \(D_\lambda\) its members have the form
\(Q\Omega/P\) where \(\deg Q\le\deg P-8\), by testing the
general hyperplane at infinity. It is intrinsic and finite
dimensional. Any polynomial stabilizer \(L\) has
\(P\circ L=cP\) and constant Jacobian. Applied to (3),
preservation of this space thus bounds the degree of
each \(R_u\circ L\), since its product with
\((P/P_B)\circ L\) has bounded degree. Dominance of \(R\)
bounds the degrees of all coordinates of \(L\) too.
Indeed every coordinate satisfies a fixed polynomial
relation over the \(R_i\) with nonzero leading coefficient.
After composing with \(L\), if that coordinate degree
exceeded the bound on all coefficient degrees, the
leading power could not cancel. As in §4.3 the polynomial
stabilizer is now an algebraic group of finite type.

Its identity component acts trivially on \(\mathcal L\).
Here is a direct verification. For a family \(L_t\) on
a smooth connected algebraic curve pull a form back by
\((t,x)\mapsto L_t(x)\). Compactify the parameter curve
smoothly. At the generic point over any missing parameter,
this rational map extends to a smooth proper compactification
of \(U\) with normal crossings boundary, by properness.
The form there has logarithmic poles only. Its pullback
has possible logarithmic poles at the missing parameter
only in terms involving the parameter differential:
a local boundary equation pulls back to a power of the
parameter times a unit. The coefficient along the eight
\(x\)-directions is therefore regular in the parameter
everywhere, so constant. This proves constancy on curves,
hence on the identity component, since regular functions
varying on a variety vary on some irreducible curve.

The connected group fixes the component \(B\) and acts
on its equation by scalars. By (3) its elements therefore
satisfy \(R\circ L=c_L R\) with a common scalar for all
eight coordinates. The kernel of this scalar character
is finite by dominance and generic finiteness of \(R\).
Conjugation by any Weyl element preserves the character
by equivariance. Thus the commutator with each Weyl
element varies in a finite group and is identically
trivial by connectedness. A polynomial automorphism
centralizing the Weyl group preserves its root hyperplanes
and is scalar by §2. Nonconicality of \(B\) excludes a
positive-dimensional scalar subgroup. This completes
the proof of finiteness for every support with at least
two active nodes.

## 5. From finite polynomial stabilizer to sign rigidity

Let \(\Gamma\) be any finite group of polynomial automorphisms
of \(V\) containing the linear \(W\). Then every element fixes
zero. To see this take \(\sigma\in\Gamma\), put \(z=-I\)
and \(g=z\sigma z\sigma^{-1}\). The fixed set of the
finite-order map \(g\) has Euler characteristic one by
[the finite-order Lefschetz formula](https://www.college-de-france.fr/media/jean-pierre-serre/UPL4128434684836727059_10___How_to_use_finite_fields.pdf),
§§7.2–7.3. In detail the compact-support Lefschetz number on
\(V\) is one and the complement of the fixed locus contributes
zero. The involution \(z\) preserves this fixed set since
\(zgz=g^{-1}\). It cannot act freely on a space of odd Euler
characteristic. Therefore \(g(0)=0\), and the unique fixed
point \(\sigma(0)\) of \(\sigma z\sigma^{-1}\) is zero.

The derivative there is faithful, since the first nonlinear
term of an automorphism tangent to the identity would be
multiplied by the order under iteration. By §3 all conjugates
of Weyl reflections under the derivative image are Weyl
reflections. Faithfulness and inclusion of the actual
linear Weyl group thus give the same assertion in
\(\Gamma\) itself. Every polynomial normalizer of \(W\)
is a scalar times a Weyl element by the root-hyperplane
argument of §2.

If \(L^{-1}D_\mu=D_\lambda\) and the polynomial stabilizer
of \(D_\lambda\) is finite, it contains both \(W\) and
\(L^{-1}WL\). Applying the preceding argument to this
stabilizer gives \(L^{-1}WL=W\) and hence \(L\in\mathbb C^\times W\).
One can interchange the two entries. For every ray the
critical determinant is irreducible, and its nonconical
image occurs in the sign by the [odd-branch result](E8_ALL_SIGNS.md).
For strictly dominant weights the extra factors of the
[regular determinant](ADE_REGULAR_DETERMINANT.md) map into
root lines of codimension seven. Both cases meet the two
hypotheses of §4. For a general wall the width bound
alone does not exclude other critical primes with even
branch image. Such primes could cause affine poles in
§4.1. Sections 4.4–4.7 avoid them by a trace having
poles only along the selected prime, completing the
polynomial Cartan assertion.

## 6. Exact test for arbitrary lists

Include any polynomial target frames, all over one indicated
base. Apply the field theorem to every \(L_j L_i^{-1}\).
Keep one representative of each identified field, transporting
its inverse labels to the other copies. For each remaining
entry take \(\delta_i\) to be the determinant of the field
trace pairing in any basis of the one-point field in its
own target frame. Its square class measures permutation
sign, since the determinant of the matrix of embeddings
squares to \(\delta_i\) and transforms by sign. The complete
joint group on the representatives consists of the tuples
in \(\prod S_{N_i}\) with sign vector in
\[
       \operatorname{span}_{\mathbb F_2}
        \{(\operatorname{ord}_H\delta_i\bmod2)_i:
                                  H\text{ an affine prime}\}.
\]
This is a finite calculation given the field algebras and
a factorization of the nonconstant numerators and denominators.
In particular two distinct entries share their quadratic
field exactly when their two parity divisors coincide.
There is no unconditional assertion of sign independence
for all unrelated nonlinear frames.

For the group argument, the derived joint group projects
onto every alternating group. Failure of the full product
would identify two simple alternating projections by
Goursat's lemma and induction. The entire group normalizes
that graph, so trivial action in one permutation group
would centralize the alternating group in the other and
be trivial there too. That identifies the two splitting
fields, already excluded. The derived product is therefore
full, and Kummer theory on a complex rational function
field gives the indicated parity test by unique factorization.
This also proves the intersection assertion.

## Checks and status

~~~sh
python -B tools/check_e8_all_rigidity.py
~~~

The [control script](tools/check_e8_all_rigidity.py)
reconstructs E8 from doubled Euclidean roots, verifies
the eight reflection-wall choices, the perpendicular counts
and the averaging identity, and tests §4.1 on an explicit
ramified escape of index two. For all 247 supports with
at least two active nodes it constructs the first-root
tensors in an ambient frame of active fundamental coweights
and inactive simple coroots. This confirms the definiteness
test of §4.5 and all two-mass nonresonance ratios directly.
It checks the edge identity in eleven degrees as a control
on the general calculation in §4.6. The proofs use ordinary
representation theory, the cited fixed-point and resolution
results, and the earlier project inputs indicated above.
The sign criterion and applications are project deductions.
This proof does not identify the scalar stabilizer
of every sign divisor or treat arbitrary polynomial
changes of the Lie target from sign alone.
