# All E6 weights on coordinate lines of the adjoint quotient

## 1. The two results

Use simply connected E6 over \(\mathbb C\), any finite list
of distinct nonzero dominant integral weights, and the original
trace-normalized Springer–Cayley maps. Include the common Cartan
marking in the [joint inverse theorem](E6_ALL_CLASSIFICATION.md).
Let \(\Gamma\) be the group on actual inverses there, \(B\) its
space of totals, and \(W\) the Weyl group. A packet means an
inverse on the torus of lattice \(Q+\mathbb Z\lambda\). The
full group including the marking is \(\Gamma\times W\).

**Theorem A (project deduction).** Choose any homogeneous basic
generators of the adjoint quotient of degrees \(2,5,6,8,9,12\).
Fix general values of all but **one**, and vary the remaining
coordinate \(p_d\). We get precisely the same group, with this
one possible change on the line. In degrees 2 or 6 discard
the column of the 27 minuscule hyperplanes if their orbit
product \(\Delta_{27}\) does not involve the moving coordinate.
Use the span of the remaining columns as \(B\). Thus the
index is at most three. The polynomial test for the exceptional
choice of generators is [here](INVARIANT_LINE_AUDIT.md), §4.
This holds on the simultaneous quotient and, via a section,
for actual Lie targets. Unlike the [earlier line theorem](INVARIANT_LINE_MONODROMY.md),
there is **no regularity hypothesis on the highest weights**.

For the rest of the note take \(s=p_{12}\), the highest
coordinate. This is an affine line in the Kostant slice parallel
to a negative highest root vector by the grading argument
in §4 of that theorem. Let \(L/\mathbb C(s)\) be the resulting
joint splitting field with marking.

**Theorem B (project deduction).** Every intermediate field
of genus less than 49 lies in the joint marking and total field
with group \(W\times B\). In fact for each packet entry of
degree \(p\), the genus \(g\) of the curve of one packet satisfies
\[
                            g\ge p/9,\qquad g\ge54.                \tag{1}
\]
Among subfields not contained in the field of signs, marking
and totals, the minimum genus is the smallest of these packet
genera. It is attained only by conjugates of a minimizing packet
field. The number 49 is a sufficient cutoff.

Through genus four the full list of subfields consists of

* the base,
* the quadratic marking sign field of genus two,
* the conjugate 27-sheet minuscule marking fields of genus four,
* the rational cubic \(\mathbb C(s)(\sqrt[3]{s-b})\) if the
  class of \(\Delta_{27}\) by itself belongs to the span of
  the total classes, where \(\Delta_{27}=a(s-b)\) on the
  chosen line.

In particular arbitrary rational or elliptic changes of the
parameter can lose only this one cubic. There is no degree
bound on such base change. The group retained is exactly
the fixing subgroup of the intersection of the two fields.
That intersection is constrained by Riemann–Hurwitz, and
\(L\) is Galois. All genera refer to smooth projective models.
Generality is for the initial choice of lower invariants and
the fixed finite list, including all its subgroups.

## 2. A horizontal divisor in each packet sign

Take the distinguished nonconical branch \(B_\lambda\) of
[the sign orbit theorem](E6_ALL_SIGN_ORBITS.md). Its irreducible
polynomial on the Cartan is invariant. Indeed a reflection acting
by minus one would force a linear mirror factor. Its top
homogeneous component is therefore the highest weighted part
of the corresponding invariant polynomial \(b_\lambda\) in
the chosen basic generators. An invariant divisor of this
component depending on \(p_d\) forces dependence of
\(b_\lambda\) on \(p_d\), with at least the same degree.
Distinct invariant factors can be multiplied for this test.

Here are the precise divisors we need, with lower multiplicities.
They come from [two-node deletion](E6_ALL_SIGN_ORBITS_REVIEW.md),
§§1–4, taking \(d_1\ge d_6\) by diagram symmetry.

| Highest weight | Orbit of hyperplanes in the top part | Exponent at least |
|---|---|---:|
| Other than the families below | dominant normal with positive support \(13\), orbit size 432 | 5 |
| \(a(\omega_1+\omega_6)\) | dominant normal with positive support \(15\), orbit size 1080 | \(5a\) |
| \(a\omega_2,\ a\ge2\) | the 36 root mirrors | \(32a\) |
| \(\omega_2\) | the 36 root mirrors | 2 |

The root calculation in §3 of that proof works also at \(a=1\)
for **one** graph. Its angular polynomials are \(h_1\) and
\(s_{(1,1,1)}=e_3\), nonzero at the identity, and the normalized
transverse critical graph has order two. We do not use the
sixteen-graph argument at \(a=1\).

The mirror product squared involves every basic coordinate by
the polynomial lifting argument of [the line theorem](INVARIANT_LINE_MONODROMY.md),
§1. For the first two rows we give a direct projection test.
The hyperplanar orbit product is invariant because a reflection
sign would again require a mirror factor. These normals need
not have nonzero class modulo the root lattice, so the
order-three hypothesis of the column test would be too strong.

As in [the projection argument](INVARIANT_LINE_AUDIT.md), §2,
lift \(\partial/\partial p_d\) and multiply by the positive root
product. This gives an anti-equivariant polynomial vector field
of degree \(37-d\), normal to a root wall there and not identically
zero there by transitivity and degree. Take the highest root
wall, with A5 simples \(1,3,4,5,6\). The coefficient on the
normal already vanishes on 25 distinct hyperplanes in that wall,
the 15 A5 mirrors and 10 triple lines as normals. The remaining
degree is at most ten.

Independence of an orbit product from \(p_d\) would imply
tangency to each member. For every normal with nonzero pairing
with the highest root this forces another zero on the wall
along its projected hyperplane. A dominant normal in the
first two rows pairs positively with the highest root. Its
projection onto A5 in six sum-zero coordinates has successive
differences given by the labels on \(1,3,4,5,6\). Thus it has
three distinct levels with block sizes \(1,1,4\) or \(1,3,2\).
Neither is a triple line, and the only possible A5 root pattern
is \(1,4,1\) in this order. Permuting gives at least 30 additional
projective directions, since the first and last block sizes
differ. This is impossible. Diagram symmetry just permutes the
root frame and induces another homogeneous system.

We also need a quantitative assertion.
Each \(b_\lambda\) has **degree at least 100 in \(s\)**.
The first two orbit products have degrees \(432/12\)
and \(1080/12\), by the [Coxeter-plane test](WEYL_LINE_GENUS.md),
§4. Indeed no vector of either orbit vanishes on the regular
primitive-twelfth eigenvector. Every rational direction that
does so has stabilizer of type D4 or D5. The reflection
discriminant has degree six in \(s\). Thus the first three
rows give bounds \(180,450a,96a\), respectively.

For the last row use the [adjoint corner computation](EXCEPTIONAL_DEGENERATION_WORK.md),
section on the ridge. At a general direction in a minuscule
hyperplane it exhibits **50 distinct graphs**
\(\tau=-\delta^2/(4L_i)+O(\delta^3)\)
in the inverse radial coordinate \(\tau\) and the normal
coordinate \(\delta\). The \(L_i\) are nonzero and pairwise
different. They are all graphs on the same branch by the
[adjoint determinant theorem](E6_ARITHMETIC_MONODROMY.md).
In the homogenized branch equation each graph gives a distinct
prime factor in the regular local analytic ring, with the four
remaining directions varying in an open set. Setting \(\tau=0\)
shows that the minuscule hyperplane occurs at least 100 times.
By symmetry this gives \(\Delta_{27}^{100}\), already of degree
100 in \(s\). The additional mirror factors would add six.
This last use of the adjoint calculation requires distinct germs.
A count of source points without that comparison would not suffice.

## 3. Restoring the group

The meridians of the distinguished branches have packet signs
forming a triangular matrix with diagonal ones by
[the sign comparison](E6_ALL_SIGN_ORBITS.md), §3.
At a general point on each such branch the marking and the
totals are unramified. A row may have earlier nonzero entries.
We do not need purity of any row. On a general coordinate line
each branch gives simple, separate intersections, by
irreducibility over the remaining coordinates, separability
and resultants. Distinct branches on the Cartan have distinct
images since each is invariant. On the highest line the same
argument gives at least 100 distinct finite branch values of
**any** nonempty packet sign product, where the marking and
the totals are trivial on inertia.

The geometric line subgroup is normal for the geometric generic
line, and hence for general constants by spreading as in
[the line proof](STRICT_LINE_MONODROMY.md). It contains
horizontal inertia. The normal closure of these nonconical
meridians gives every packet permutation with no total or
marking restriction on the permutations. Indeed their signs
span, and commutation against a single independent symmetric
factor gives its alternating subgroup. Commuting with independent
zero-sum shifts now gives every pure zero-sum subgroup, by
permuting a pair difference with a permutation fixing one
of its positions. Thus the full kernel of the marking and
totals occurs independently. The irreducible reflection
discriminant supplies the whole marking normally. The
remaining ternary part has exactly the indicated columns
by [the column test](INVARIANT_LINE_AUDIT.md), §§2–4.
There is no ternary quotient of \(W\) as it is generated by
involutions. This proves Theorem A.

## 4. Counting degrees as well as components in degeneration

Use the scaling of [the pullback review](HIGHEST_LINE_PULLBACK_AUDIT.md),
§§1–2, and [the sum-of-genera argument](WEYL_SECOND_GENUS.md),
§2. We include the extra degree assertion that makes this work
even when many of the facets of a strict weight disappear.

Scale the independent lower coordinates to \(u_j t^{-j}\)
and \(s\) to \(z t^{-12}\), over \(K=\overline{k((t))}\) with
algebraically closed residue field \(k\) of characteristic zero
containing the general constants. Fix an extension of the Gauss
valuation in \(z\) to the simultaneous splitting field. Its
decomposition group \(D\) projects onto \(W\). Indeed the marked
Cartan value is \(t^{-1}h_0\) and \(h_0\) gives exactly the
general marking field in residue. Every packet has a nonzero
vector of character orders, since its gradient has a pole.
The decomposition group permutes these vectors by its Weyl
projection.

**The residue degree of a packet orbit under \(D\) is its full
size.** The constant value group is already \(\mathbb Q\) so
finite extensions leave it unchanged. Inertia is trivial.
For a nonidentity element of finite order in inertia, choose
a nontrivial eigenvalue and nonzero eigenvector in the field
by diagonalizing over the fixed field of this element. Scale
by a constant to make the eigenvector a unit. The residue
cannot be fixed since the eigenvalue remains nontrivial.
Consequently the residue degree of the Galois field is at
least \(|D|\). It is at most this by the fundamental valuation
inequality, since the number of prolongations is the index
of \(D\). For a packet stabilizer \(J\), the corresponding
residue contains the invariants of \(D\cap J\) by weak
approximation and averaging over \(J\). The reverse inclusion
is immediate. This gives degree \([D:D\cap J]\), as claimed.

In particular an orbit of size \(N\) and order vector \(v\)
has residue containing the marking field of that vector.
Let \(b_v\) and \(g_v\) be the degree and genus of the latter.
Riemann–Hurwitz gives a contribution to the packet genus of
at least
\[
                          1+N(g_v-1)/b_v .                     \tag{2}
\]
The bounds **add** over the orbits. Indeed each gives a different
valuation on the packet curve, hence a different component of a
regular semistable reduction after descent of finitely many
generators and separating elements to a finite Laurent field
extension. Resolve the map to the \(z\)-line by point blowups.
The transcendental residue of \(z\) forces component generic
centers. Only rational components can be added in this process,
and the sum of the component genera is at most the original
genus. See [semistable reduction](https://stacks.math.columbia.edu/tag/0E8C)
and the cited argument for the descent from algebraically closed
constants. Spreading the finite collection of curves and quotient
maps gives this bound on a nonempty open of lower coordinates.

For every nonzero vector,
\[
               (g_v-1)/b_v\ge 1/9 .
\]
For a minuscule direction this is \(3/27\). For a root direction
the ratio is \(24/72=1/3\), since a reflection fixes 30 of the
72 roots and the Coxeter cycles all have length 12. For any
other direction the parabolic stabilizer has at most 30 roots
by the diagram. Coxeter cycles on nonzero vectors have lengths
at least three by the characteristic polynomial. With \(m_v\)
the number of perpendicular roots and \(\kappa\) the number of
Coxeter cycles on the orbit, [the marking formula](WEYL_LINE_GENUS.md)
gives
\[
             (2g_v-2)/b_v=2-m_v/24-\kappa/b_v
                         \ \ge\ 2-30/24-1/3 .
\]
This proves the first bound of (1). It is useful that the
order vectors here are oriented.

## 5. A uniform numerical lower bound

For every weight other than \(a\omega_2\), the facet obtained
by deleting node 2 exists. The other five nodes are connected
and active somewhere. In each of the 72 root directions the
facet gives at least \(a_2=(\lambda,\omega_2)\) packets of
that order direction, by [the primitive-height argument](E6_ALL_ARITHMETIC.md),
§4. Indeed a leading solution lifts over the general marked
direction and scaling by the primitive normal gives \(a_2\)
distinct leading solutions. Here \(a_2\ge2\) except at
the minuscule weights. We have the following bounds.

* With at least two active nodes \(p\ge252\), and with a
  single internal one \(p\ge225\), by the same facet count.
  For \(a\omega_1\) or \(a\omega_6,\ a\ge2\), the opposite
  long end adds at least \(18a\) to \(72a\). At \(a=2\)
  the primitive height at this end is four since \(M=P\),
  so \(p\ge252\) here too. Thus \(p\ge225\) in all these
  cases. The root directions improve \(p/9\) by at least
  \(144(1/3-1/9)=32\).
* For the minuscule entries, \(\omega_2\) and \(2\omega_2\)
  the respective packet counts \(1080,918,179712\) suffice.
* For \(a\omega_2\) with \(a\ge3\) we give a useful extra
  angular estimate. Either of the two long-end facets has
  height \(a\). Its retained diagram D5 has the unique
  active end 2 of label \(a\). The projective gradient of
  the face character has at least \(a\) angular inverses.
  The two distinct orbits of 27 oriented normals therefore
  give \(p\ge54a^2\ge486\).

Here is the last angular assertion. After removing the
monomial on the face, the angular map up to constant shift
and sign is \(D\log H\) in the five lower letters for D5.
Keep the end letter \(x\) at 2 and put the letter at its
neighbor equal to \(\epsilon b\). The three remaining
letters \(z\) are units near the identity. By the one-layer
calculation of [the edge proof](E6_ALL_AFFINE_REVIEW.md), §2,
\[
      H=S_a(x)+\epsilon b x S_{a-1}(x)P(z)+O(\epsilon^2),
               \qquad S_a(x)=1+\cdots+x^a .
\]
Here \(P\) is the character in deficit letters on the remaining
chain, nonconstant with exponents affinely spanning its three
coordinates. The leading \(x\)-output is \(xS_a'/S_a\) of
degree \(a\) since \(S_a\) has simple nonzero roots. The
other four outputs divided by \(\epsilon\) tend to
\[
                     b\,\frac{xS_{a-1}}{S_a}(P,D_zP).
\]
Choose a general first output with \(a\) simple inverses avoiding
all indicated zeros and poles. For each take
\(b=S_a/(xS_{a-1})\), \(z=1\). The last four outputs now have
common limits and nonsingular differential in \(b,z\) by the
positive moment of \((1,\eta)\) over the exponents of \(P\).
The full limiting system is triangular, so the same general
nearby angular output has at least \(a\) regular solutions.
The five angular simple roots are the full level-zero lattice
in \(Q\), and the remaining radial equation has degree \(a\).
Hence the count is on the effective torus without any cover
overcount. This proves (1).

## 6. From one packet curve to all subfields

Let \(D_j\) be the independent alternating group together with
the sum-zero shifts in entry \(j\). If \(H\le\Gamma\times W\)
misses some \(D_j\), write \(p,g\) for the corresponding packet
degree and genus, \(n,g_H\) for those of the coset curve.
Use [the coset estimate](E6_ALL_COSET_REVIEW.md), §§1–6,
including its index dichotomy. It applies with a direct \(W\)
factor. In the proof, intersections with the pure packet or
shift groups are taken in the full product, and conjugations
testing fixed cosets use identity on the extra factor. In
particular if a pure alternating group is missing despite
full alternating projection, an additional correlation with
\(W\) does not circumvent the intersection test.

Either \(H\) is the full inverse image of the packet point
stabilizer in this entry, or \(n\ge2p\). Summing the permutation
index comparison over all branch points gives
\[
             g_H-1\ \ge\ \frac np
                  \left(g-1-\frac{g-1+p}{p-1}\right).
\]
In the second case this exceeds \(g-1\), since \(p\ge162\)
and \(g\ge54\). This proves the assertion about minimum packet
genus, with its equality cases.

Otherwise the coset action factors through the product of
binary signs, \(W\), and \(B\). If any pure packet sign
is missing, the intersection of the fixing subgroup with
the sign subgroup is annihilated by a nonzero binary character.
Its 100 branch values from §3 have pure sign inertia in this
quotient and act without fixed points by centrality. Thus
\[
                     2g_H-2\ \ge\ (100/2-2)n\ \ge\ 96 .
\]
This proves the genus cutoff in Theorem B. The remaining
classification through genus four is precisely the argument of
[the second marking theorem](WEYL_SECOND_GENUS.md), §5.
It uses only the direct product \(W\times B\), the marking genera
and the orbit products. A nonminuscule cubic already has at
least 18 distinct finite ramification values. Neither \(W\)
nor its sign kernel has a ternary quotient. Taking the minuscule
cubic together with the marking quadratic gives genus above
four. This proves the list.

## 7. Arithmetic and scope

For a split group over a number field and general rational lower
constants, the usual arithmetic consequence of
[the specialization theorem](LOW_GENUS_INVERSE_THEOREM.md), §6,
holds without strict dominance. Outside a finite set of rational
parameters the full geometric action and independent marking
are attained over the field including the forced constants,
subject only to the available rational cubic test. In using that
test over a number field one must retain the constant twist of
the Kummer equation. The argument applies Faltings to the finite
collection of remaining curves of genus at least two, and
restores the cyclotomic action on triples. This is a finiteness
assertion without an effective exceptional set.

The section is [Kostant's](https://doi.org/10.2307/2373130),
see also [Riche, Theorem 3.2.2](https://arxiv.org/pdf/1411.3112).
The inverse cover calculations, horizontal sign test and
residue-degree bounds here are project deductions, using the
earlier project results indicated above. The choice of general
constants is essential. In particular this argument does not
specialize by setting all lower invariants to zero.
