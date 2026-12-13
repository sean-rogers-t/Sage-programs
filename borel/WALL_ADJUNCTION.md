# How much ramification can remain outside a block?

## An obstruction from adjunction

Let \(G\) be simply connected of type F4, E6, E7 or E8 over
\(\mathbb C\). For any nonzero dominant integral \(\lambda\), work
on its effective torus \(T\), with lattice \(M=Q+\mathbb Z\lambda\).
Write \(\Phi=\chi_\lambda\), \(F=D\Phi\), \(V=M_{\mathbb C}\),
\(r=\dim V\), \(P=\operatorname{conv}(W\lambda)\),
\(J=\det D^2\Phi\). Fixed invertible trace normalization has no
effect. Write \({\cal N}(f)\) for a Newton polytope and
\(w_u\) for width in the covector direction \(u\).

**Theorem.** Suppose \(K\) is a \(W\)-stable intermediate field
\[
                 \mathbb C(V)\ \subsetneq\ K\ \subseteq\ \mathbb C(T)
\]
using \(F\). Normalize projective target space in \(K\). A general
line pulls back to a smooth connected curve of **positive genus**.
For any distinct prime divisors of the torus mapping onto affine
target divisors, write \(e_i\) for their indices over \(K\).
If \(A\) is the product of their Laurent equations to powers
\(e_i-1\), then
\[
         {\cal N}(A)+m\ \subset\ \operatorname{int}((r-1)P)
                      \quad\text{for some }m\in M.                \tag{1}
\]
In fact at least the sectional genus many lattice translates fit.

**Application.** Work on effective packets, including the twisted
pairing when present. Join two packets when their single transposition
is in ordered monodromy. This partition into connected components
gives a \(W\)-stable intermediate field. Indeed Weyl transport
normalizes the ordered group and preserves packets, so preserves
the partition, whose field consists of rational functions constant
on its parts. If there is more than one component the extension
over target is nontrivial. Every interior simple fold whose meridian
acts by a single packet transposition then has index two over
that field. Inertia fixes each component. Thus one can put *all*
such fold primes in \(A\). The action on packets is symmetric if (1)
fails, since a connected graph of transpositions generates that group.
This criterion needs neither irreducibility of \(J\) nor a bound
on the degree of a residual branch over its image.

Here is a useful asymptotic form. If the omitted product \(J/A\)
has width \(o(\|\lambda\|)\) in every fixed direction along a sequence
of growing weights, then the ordered packet action is eventually
symmetric there. Indeed for any fixed nonzero \(u\),
\[
               w_u({\cal N}(J)) = r w_u(P)+O_u(1)
\]
by the [greedy formula](WALL_DET_NEWTON.md), whereas \(w_u(P)\)
is bounded below by a positive constant times the norm, by
irreducibility and compactness of the unit sphere. Widths add.
More generally the exact test is
\(w_u({\cal N}(J/A))\le w_u({\cal N}(J))-(r-1)w_u(P)\)
in even one direction. This observation allows bounded extra
critical factors to be left completely unclassified when proving
large packet permutations. It does not compute deck shifts.

## Why the genus cannot be zero

Write \(X\) for the normalization and \(Y\) for a smooth projective
resolution, unchanged on the smooth part. The pullback \(L\) of
the hyperplane bundle is free, nef and big, \(L^r=n=[K:\mathbb C(V)]\).
Successively cut by general target hyperplanes. The cuts are smooth
irreducible by Bertini and the last curve misses the singularities
of \(X\) since \(X\) is normal and finite over the target. All cuts
down to a surface have irregularity zero. Indeed \(Y\) is dominated
rationally by a torus, so has no regular one-forms, by pullback to
a smooth rational resolution of that parametrization. Irregularity
is preserved down to the surface by the restriction sequences,
duality and Kawamata–Viehweg vanishing for the nef and big bundle
on each smooth cut.

If the genus is zero, lifting sections of \(L\) from the curve
gives \(h^0(X,L)=r+n\), denoting also the downstairs bundle by
\(L\). Sections on \(Y\) descend by normality. The complete map
on \(X\) is finite by ampleness. The image spans projective
\((r+n-1)\)-space, so has degree at least \(n\). It has degree
exactly \(n\), and the complete map is birational. The original
map is a finite linear projection on the image, with disjoint
center. All this is \(W\)-equivariant, by the natural lifted
action on the normalization. Use the del Pezzo–Bertini
classification as recalled in [Eisenbud, Green, Hulek and Popescu,
Theorem 0.1](https://arxiv.org/abs/math/0404517).

* A scroll of degree at least three, including a cone over one,
  has a unique sweeping ruling by linear hyperplanes in the variety.
  For the elementary argument see the
  [ordered line proof](ORDERED_CARTAN_SPECIALIZATION.md), Section 2.
  Their projected images would be a moving family of hyperplanes
  of \(\mathbb P(\mathbb C\oplus V)\), parametrized equivariantly
  by a rational curve. This is impossible. In the E types the
  derived subgroup acts trivially on every rational curve and
  fixes only the hyperplane at infinity, as proved in Section 1
  there. For F4 restrict the action on the curve to four orthogonal
  long reflections. Their commuting involutive images in
  \(\operatorname{PGL}_2\) have rank at most two. If one image is trivial all are, by conjugacy. Otherwise two coincide since there are at most three nonidentity elements.
  All orthogonal long pairs are conjugate in F4. For example even
  signed permutations handle pairs of a given coordinate pattern
  and reflection in a half-sum root interchanges the two patterns.
  Thus the kernel contains products of orthogonal long reflections.
  These include even sign changes and all double transpositions in
  four coordinates. They act irreducibly on \(V\), since the four
  sign characters are distinct and the permutations transitive.
  They again fix only infinity among hyperplanes.
* A cone over the Veronese surface has an invariant vertex of
  projective dimension \(r-3\). Its projection has the same dimension
  by finiteness. Irreducibility of \(V\) precludes such an invariant
  linear subspace for \(r\ge4\).
* Degree one is excluded. A quadric gives a quadratic field
  extension by a square root of a homogeneous quadratic discriminant
  in projective coordinates, since its projection center is a point
  off the quadric. This discriminant is squarefree, as a double linear
  factor would split the field. Its divisor is \(W\)-invariant.
  The polynomial is invariant too. A sign under any reflection
  would force divisibility by all the linear mirrors of that length,
  more than two. Hence on the affine target the discriminant is,
  up to a scalar, \(q(y)-c\), where \(q\) is a positive definite
  real invariant quadratic form extended to \(\mathbb C\).
  The pure constant alternative cannot give a field.

In the last case \(q(F)-c\) is a square in the Laurent ring
by integral closedness. If \(c=0\), the lowest term at the identity
is a nonsingular quadratic form, since \(DF(1)\) is invertible.
This cannot be a square. If \(c\ne0\), restrict to a one-parameter
subgroup on which \(F\) lies on a fixed real line complexified.
After scaling a coordinate on that line we would have
\(p(z)^2-b(z)^2=c\) for Laurent polynomials. Both factors are units,
so any nonconstant \(p\) has support confined to two opposite powers.

Take the coroot
of a highest long root \(\alpha\). Its perpendicular roots span a
hyperplane (A5, D6, E7 respectively in E types and rank three in
F4), so this line condition holds by symmetry. Up to scale the
scalar is
\[
                  p(z)=\sum_\mu m_\mu
               \langle\mu,\alpha^\vee\rangle z^{\langle\mu,\alpha^\vee\rangle}.
\]
If the largest pairing is \(d>1\), we get two distinct positive
exponents. Indeed the root string gives \(d-2\) when \(d>2\).
For \(d=2\), some pairing must be odd because differences of
weights generate \(Q\) (each simple root acts nontrivially by
simplicity) and \(Q\) pairs primitively with this coroot. Reflection
gives either sign. This rules out the square.

When \(d=1\) in E we have one of the minuscule weights. Instead
take the fundamental coweight at a minuscule node, multiplied
by its order in the coweight class group. The other simple
reflections force a line again. For E6 use node 1. The orbit
of \(\omega_1\) gives pairings \(4,1,-2\), and its dual gives
the negatives. For E7 use node 7, with \(3,1,-1,-3\).
For F4 the one remaining case is \(\omega_4\), with short
roots as nonzero weights. Use the coroot of a short root, with
perpendicular roots of rank three. Both pairings 1 and 2 occur.
No cancellation of a nonzero exponent is possible in the derivative.
This disposes of the quadric and proves positive genus.

## Lifting and measuring a canonical differential

Every differential on the final curve lifts to
\(H^0(Y,K_Y+(r-1)L)\) by adjunction and the exact sequences of
successive cuts. The obstruction on each higher-dimensional cut
vanishes by Kawamata–Viehweg, and on the surface by irregularity
zero. Thus we have at least the genus many independent sections.

Pull each section back rationally to \(T\). In the affine frame
of \(L\) it is \(g(t)\Omega\), for \(\Omega\) an invariant log volume
form. This pullback is injective on rational top forms in
characteristic zero. At each torus prime the map to \(Y\) extends
over its discrete valuation ring by properness and hence on some
neighborhood of the generic point. So \(g\) is Laurent, and at the
chosen primes it is divisible by \(A\). Indeed those divisors map
to divisors on the normal cover by the target dimension hypothesis.
At a generic smooth point a local parameter pulls back to a unit
times the \(e_i\)-th power, contributing at least \(e_i-1\)
zeros. We have made no such assertion for contracted primes.

For a primitive integral covector \(u\), take the toric divisor
with order \(-u\) on characters. One can take a smooth open model
by extending \(u\) to a basis. Properness again gives a map at its
generic point. The affine hyperplane frame vanishes to order
\(h_P(u)\) there. Indeed the coordinates of \([1:F]\) have maximal
pole exactly that height, since the nonzero top monomials cannot
all cancel in the residue torus. The log volume has order \(-1\).
Regularity of the pulled-back section therefore gives
\[
            -h_{{\cal N}(g)}(u)-1+(r-1)h_P(u)\ge0 .
\]
Taking facet normals puts the entire support strictly inside
\((r-1)P\). Products add Newton polytopes, so every exponent of
\(g/A\) supplies a translate in (1). Independence of the lifted
sections gives the stated count.

## Scope

This argument uses the published classification of varieties of
minimal degree and standard vanishing, adjunction and root theory.
The obstruction and its application here are project deductions.
It tests the *size* of the omitted divisor with multiplicities.
Bounding the number of its components alone would not suffice.
A method proving that all large components give individual packet
swaps still has to justify that statement, or supply enough other
internal ramification to use (1).

