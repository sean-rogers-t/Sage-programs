# Ordered E7 lines and the multiset of pole directions

**Theorem (project deduction).** Fix any nonzero dominant integral
highest weight of simply connected E7 and its trace-normalized
map. For a general affine line in the ordered Cartan, consider
the smooth complete curve of unordered subsets of size \(k\) of
the \(p\) inverse packets, \(1\le k<p\). Its geometric gonality
is at least **73**. In particular this is a bound on the packet
curve itself. No claim of optimality is intended.

We give the modifications of the [E6 surface and descent
argument](E6_ALL_PENCILS_REVIEW.md) in detail. Two difficulties
with simply using the E6 formulas are that twisted inversion
negates both the character and the log volume, and that a
single pole direction can have only 28 translates up to sign.
Using a multiset instead of a sum removes the need to estimate
the stabilizer of a quadratic form.

## 1. The plane and its canonical forms

Put \(N=\binom pk\ge p\ge3636\) by the [minimum theorem](E7_ALL_MINIMUM.md).
Let \(Z\) be the normalization of the projective ordered target
\(\mathbb P^7\) in the subset field, with hyperplane pullback
\(H\). Write \(\widetilde Z\) for a smooth projective resolution.
The inverse of a general plane on this resolution is a smooth
irreducible surface \(S\) with \(H^2=N\), by Bertini as in
[the plane construction](E6_ALL_PENCILS.md), §1. A general line
avoids the images of the singular locus and the exceptional
centers of the resolution, chosen unchanged over the smooth
locus. These fields are connected by the [group theorem](E7_ALL_CLASSIFICATION.md)
and general linear section.

Rescale the ordered target by a constant so that \(h=D\chi\)
in the Weyl metric, write \(B=D^2\chi\) in log coordinates and
\(J=\det B\). In a local labeling of the inverses over a set
\(I\) of \(k\) packets use the sections
\[
           q_I=\sum_{i\in I}\chi(t_i)^2,\qquad
           U_I=\sum_{i\in I} B(t_i)/J(t_i).
\]
They descend because the two factors of \(B/J\) both change
sign under twisted inversion, and central kernel translations
change neither. Then
\[
 q_I\in H^0(Z,2H),\qquad
 K_{\widetilde Z}+2H\ \text{effective},\qquad
 K_S-3H\ \text{effective}.                                  \tag{1}
\]

For the first assertion use \(d\chi=(h,d\log t)\) at any
divisorial valuation. A pole of \(\chi\) has order no greater
than the maximum pole order of the target coordinates, by
differentiating in a uniformizer in characteristic zero.
The individual squared characters are not all equal. For
example at a general pole §4 below exhibits multiple distinct
squared leading forms. Differences of incidence vectors of
two distinct subsets span the standard module under \(S_p\),
by subtracting a transposed vector and using all differences.
Thus \(q_I\) separates the general fiber. In particular the
sections of \(2H\) given by \(q_I\) and quadratics in the
target coordinates separate points on a dense open, also on \(S\).

For the other assertions, multiply a fixed entry of \(U_I\)
by the affine volume form. Each summand, up to a constant
sign in coordinates, is a wedge of six torus log differentials
and one \(dh_j\), by complementary minors of \(B^{-1}\).
It suffices to check orders on an extension splitting all
inverses. At finite targets the six-forms are regular. When
the inverse escapes, the six angular residues lie in the
singular locus of the leading face polynomial, of dimension
at most four in their six-dimensional torus. In fact the
exposed height is positive, so the vanishing leading gradient
imposes both the face equation and its derivatives. The face
is reduced, by the [face argument](E6_ALL_PATH_REVIEW.md),
§3, applied to the retained Levi character. The possible
residue of a six-form uses five angular differentials and
therefore vanishes. This argument uses any divisorial order
vector, even over higher codimension centers. Over infinity,
if the pullback of infinity has multiplicity \(a>0\), the
torus log forms belong to the log lattice and \(dh_j\) to
that lattice times a pole of order \(a\). The top form has
order at least \(-1-a\). Under an extension of index \(e\)
the order of a top form becomes \(e\,\mathrm{ord}+e-1\),
so these estimates descend. In particular the descended pole
is bounded by twice the pullback of infinity.

The matrix sum is not zero. Otherwise all \(k\)-subset sums
vanish by symmetry, forcing each matrix zero by exchanges.
Choose any nonzero entry for (1), and use adjunction on five
successive sections. A general section is not contained in
the fixed zero set. This proves (1) without using log top
forms on the packet torus itself.

A dominant rational map of \(S\) to the product of two projective
lines has degree at least three. Resolve the map. Trace of a
holomorphic two-form is holomorphic, by the same order rule
and the strict bound \(> -e\) for its coefficient relative
to pulled back regular volume. The trace vanishes on the
rational surface. At a general fiber this gives a dependence
with nonzero coefficients on the evaluations of canonical
forms. But (1) and the separating sections of \(2H\), multiplied
by a fixed nonzero section of \(H\), separate any two distinct
points of that fiber. A single point is also excluded.

## 2. A small pencil would extend to the ambient cover

Suppose a pencil of degree \(d\le72\) exists on the geometric
generic inverse line. Apply the dual evaluation kernel construction
of [the surface argument](E6_ALL_PENCILS.md), §3, on \(S\).
The bundle has Chern classes \(H,d\). Since \(N>4d\),
[Bogomolov instability, Lazarsfeld, Theorem 4.2](https://arxiv.org/pdf/alg-geom/9408011#page=21)
gives a rank-one quotient \(\mathcal I_\Xi(D)\) for which
\[
 0\le x=H\cdot D<N/2,\qquad x-x^2/N\le x-D^2\le d .
\]
The two constant sections remain independent in this quotient:
their nonzero combinations have only finite zeros, whereas
the subline has positive \(H\)-degree. The ratio restricts to
the original pencil up to a target change by the local columns
\((z,-u),(0,1)\) for inverse line \(z=0\) and pencil \((1,u)\).
Both sections cannot vanish along that line by \(x<N\).
Since \(74-74^2/3636>72\), we have \(x\le73\). After removal
of fixed divisors the moving class \(D'\) has nonnegative
square and \(H\)-degree at most 73.

For two such pencils, even for different lines in the plane,
Hodge index gives
\[
          D'_1 D'_2\le (2\cdot73)^2/(2N)<3.
\]
By §1 they cannot be independent maps to the product. Fix
one, resolve it and use its Stein factor \(S'\to B_0\).
All others therefore factor rationally through this same
curve, since their functions are algebraic over the first
pencil field. On a new general inverse line the degree \(b\)
to \(B_0\) is \(H\) intersected with the general connected
fiber. Such a line misses all fixed resolution centers. In
particular \(b\le72\) and all functions of degree at most
\(\lfloor72/b\rfloor\) on \(B_0\) restrict to low functions
on the line.

In fact \(b\ge3\). A general connected fiber is smooth of
genus at least \(1+3b/2\) by (1) and adjunction on \(S'\).
The separating system of \(2H\) gives a birational model of
degree at most \(2b\) on it. Projection to a general plane
preserves birationality, giving genus at most
\((2b-1)(2b-2)/2\). This excludes \(b=1,2\).

Use the intrinsic field generated by **all** functions of
degree at most 72 on the line curve, and call its smooth
target curve \(T_0\). Write \(b'\) for the degree to this
curve. Then \(3\le b\le b'\le72\). On general lines of the
plane this field is always obtained from the same subfield
of the Stein field by the preceding degree comparison.
The plane map inducing it is unique up to target isomorphism:
composing any other such map with the low generators gives
pencils of moving \(H\)-degree at most 72, so the same
intersection bound forces their functions into the Stein
field. Restriction of that field to a general line is injective.

Here are the details needed for the higher-dimensional descent
of [the intrinsic field proof](E6_ALL_PENCILS_REVIEW.md), §3.
One has \(g(T_0)\le(l-1)^2\) with \(l=\lfloor72/b'\rfloor\):
adjoin one generator at a time and use adjunction on the
product of the previous curve and a line, with degrees \(a,c\)
to the two factors. The resulting bound is
\(a(l/a-1)^2+(a-1)(c-1)\le(l-1)^2\) since \(a,c\le l\).
For every \(3\le b'\le72\),
\[
               b'\max\{2(l-1)^2+2,4\}<3636 .
\]
Thus at a general point of the base line at least \(N/b'\)
distinct values on \(T_0\) occur, more than a nonidentity
automorphism can fix, by Riemann–Hurwitz in genus at least
two and the elementary fixed point bounds in genera one and
zero. All comparisons can be made after extending algebraically
closed constants, since low pencils and failure to factor
through a specified curve are constructible in bounded degree.

For each dimension from three through seven fix a general
hyperplane and normalize the target of the map from another
general hyperplane by agreement on their intersection. This is
possible and unique by induction. On a pairwise intersection
of two varying hyperplanes the comparison automorphism fixes
the values on the triple intersection, hence is trivial by
the count above. In dimension three the triple intersection
is just one general base point with all its sheets. The maps
before normalization can be chosen independently of the other
hyperplanes, so this is a general point for the count and
avoids indeterminacies. Uniqueness descends the normalized map
to the generic hyperplane field over the fixed data, by
invariance under automorphisms of an algebraically closed
overfield. Agreement on double incidence descends through the
projective space of hyperplanes through a general point.
This gives a unique rational map \(Z\dashrightarrow T_0\) up
to target isomorphism.

## 3. The Weyl action and the count over infinity

Uniqueness yields an action of \(W\) on \(T_0\), with kernel
containing the even subgroup \(W^+\). Indeed
\(g(T_0)\le529\), so in genus at least two the Hurwitz bound
\(84(529-1)\) is smaller than \(|W|/2=1451520\). In genera
zero and one an elementary abelian group of rank four cannot
act faithfully (use the centralizer of a projective involution,
or two-torsion translations and the cyclic origin stabilizer).
The even sign changes of a D5 subsystem give such a group
inside \(W^+\). In all cases the kernel contains a noncentral
\(w\). Some root \(r\) has \(wr\ne\pm r\), since preserving
each root line implies scalar action by the connected diagram.
Thus the reflections in these two distinct lines have the
same image. Ordered pairs of orthogonal root lines are
conjugate, and so are ordered distinct nonorthogonal pairs:
the D6 stabilizer of a root acts transitively on its 30
orthogonal root lines and on the 32 lines represented by
roots pairing to one with it (the half-spin orbit).
Both graphs on simple nodes, adjacency and nonadjacency,
are connected. Either equality therefore identifies all
simple reflection images, proving the claim.

Take the normalized graph of the map to \(T_0\). Its intersection
of a fiber with \(H^6\) is \(b'\), by a general line. As in
[the orbit count](E6_ALL_PENCILS_REVIEW.md), §5, a single
\(W^+\)-orbit of prime divisors over the generic hyperplane
at infinity gives one of two bounds on \(b'\).

* If vertical, its members belong to a single fiber over
  \(T_0\). Their residue degrees over infinity sum to at most \(b'\).
* If horizontal, their multiplicities in the pullback of
  infinity sum to at most \(b'\). Intersect that pullback
  with a general fiber over \(T_0\) and \(H^5\). Each such
  prime has general fiber meeting its quasi-finite open over
  infinity, so contributes at least its multiplicity.

Strict transforms exist since a map from a normal variety to
a proper curve is defined at codimension one. All additional
contributions are nonnegative. Thus it suffices to find one
orbit of size at least 73 or to supplement a smaller orbit
by the two bounds.

## 4. Recovering a whole multiset from one prime

Fix a place of the full splitting field above generic infinity,
with \(h=s^{-e}h_*+\cdots\) and torus order vectors \(v_i\)
for chosen packet representatives. Put \(c_i=-v_i/e\),
viewed as linear functionals on the target in our gradient
normalization. None vanish. The derivative identity in §1
gives
\[
                 \chi(t_i)=s^{-e}c_i(h_*)+\cdots .
\]
The squared linear forms are independent of packet orientation.
The multiset of colors \(\{\pm c_i\}\) is Weyl stable since
prolongations of generic infinity are conjugate. For any
subset \(I\), restrict the place to its subset field. The
residue polynomial of
\[
                 \prod_{i\in I}
                  \bigl(X-\chi(t_i)^2/h_1^2\bigr)
\]
at this prime recovers the entire multiset of its colors.
Indeed it splits over the generic direction field with roots
\(c_i(h_*)^2/h_{*,1}^2\). Equality of two such rational
functions forces equality of their linear forms up to sign.
Hence the prime orbit is at least the orbit of the multiset.
Every subset can be used since the packet group is symmetric.

Every usable facet of [the minimum proof](E7_ALL_MINIMUM.md)
supplies a color \(\pm\omega_j^\vee/a_j\) for deletion \(j\),
\(a_j=(\omega_j,\lambda)\). Indeed the toric order for that
facet dominates the generic infinity divisor by positive
covariance of the angular map. This also proves the squared
forms are not all equal, as required in §1. Take \(k\le p/2\)
by complementation.

* Unless \(\lambda=d\omega_2\), deletion 2 is usable, with
  288 colors up to sign. Let \(M\) be their common multiplicity.
  Select \(\min(k,M)\) packets of one color. If any more are
  needed, take at most \(M-1\) of each other reserved color
  and allow every outside packet. Total capacity is \(p-287\),
  enough. Thus one reserved color is uniquely most frequent
  there, giving orbit at least 288 under \(W^+\). The even
  subgroup has the same orbits on colors as \(W\) because
  \(-1\) acts trivially.
* For \(d\omega_2\) reserve the 63 colors of deletion 1.
  If \(k\ge2\), distinguish an unordered pair of them. When
  \(k\le2M\) distribute all \(k\) among this pair with both
  present. Otherwise fill both to \(M\) and take at most
  \(M-1\) of each other reserved color, of total capacity
  \(p-61\) including outside packets. The marked pair is
  recovered in either case. Its orbit has size at least
  \(63\cdot30/2\) by the D6 orbit sizes above.
* Finally take a singleton for \(d\omega_2\). Use the actual
  toric prime for deletion 1 with primitive order
  \(\omega_1^\vee\), the highest coroot. Its height is
  \(a_1=2d\). For even \(d\) the central quotient leaves the
  order primitive since it takes value one on \(\alpha_1\).
  For odd \(d\) twisted inversion exchanges it with the
  opposite valuation, so the packet restriction also preserves
  the height. The residue degree is at least that of the D6
  angular map on the root torus: the six retained root letters
  are units of independent residues, unchanged by central
  translation, and the height-one direction of the target
  in projective coordinates records the angular logarithmic
  gradient. In the twisted case conjugate distinct valuations
  have trivial decomposition group in the double cover.
  The angular degree is at least two, by restriction to the
  active A1 for \(d\ge2\) or to the D4 vector node by triality
  for \(d=1\). In D4 the sign tuples with nonzero sum
  give five regular points after simultaneous sign, as in
  [the angular test](E6_ALL_PENCILS_REVIEW.md), §6. Hence
  the orbit of at least 63 primes contributes at least 126
  in either count.

Each case contradicts \(b'\le72\). This proves the theorem.
The use of the multiset is essential to this proof: the
stabilizer of a sum of squared linear forms can be much larger
than the stabilizer of the individual terms.
