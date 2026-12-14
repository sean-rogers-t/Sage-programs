# Arithmetic E6 inverse groups, with arbitrary chamber walls

## 1. Statements

Use a split simply connected group of type E6 over a characteristic
zero field \(k\), a split maximal torus, and a fixed finite nonempty
list of distinct nonzero integral dominant highest weights.
Use the original trace-normalized Springer–Cayley maps. Write
\(\Gamma\) for the [geometric group](E6_ALL_CLASSIFICATION.md) on
**actual** inverse points, \(p_i\) for the individual packet counts
and \(B\) for the subspace of joint total rotations. Let \(k'=k\)
if there are no triples, and let \(k'=k(\mu_3)\) otherwise.

**Generic arithmetic conclusion.** Over the ordered Cartan,
simultaneous quotient or Lie function field the group is \(\Gamma\)
if \(k'=k\). Otherwise add one common involution, reversing the
cyclic coordinates of all triples and acting trivially elsewhere
in suitable origins. The algebraic constant field of the normal
closure is \(k'\). Over the quotient and Lie algebra the simultaneous
Weyl marking, if included, gives an independent factor \(W\).

**Specialization conclusion.** Suppose \(k\) is a number field.
Take a general affine line over \(k\) in the ordered Cartan or
a general affine line in the Lie algebra, \(h=a+sb\). In the Lie
case include the independent Weyl marking. For all but finitely
many algebraic \(s\) with
\[
                            [k(s):k]\le3
\]
the full predicted group occurs over \(k(s)\), using the rule
above for that **actual field**. For any preassigned finite
extension \(E/k\) containing \(k'\) the entire geometric group
also occurs over \(E(s)\) outside a finite set in that range.
The open set of line choices depends on the list. The exceptions
are not found effectively here. In particular there is no such
claim for every line through the origin.

These are project deductions. We extend the earlier
[arithmetic classification](STRICT_ARITHMETIC_MONODROMY.md) and
[ordered line estimates](ORDERED_LOG_RAMIFICATION.md) to arbitrary
E6 supports. The stronger [degree range on Lie lines](GENERAL_LIE_LINE_SPECIALIZATION.md)
for strictly dominant weights still applies under its hypotheses.
The argument below avoids any condition on a highest basic
invariant line in the quotient.

## 2. Generic arithmetic

The arithmetic argument of §§1–2,4 of the earlier classification
uses the geometric group and the product of effective inverses.
Here are its details to check how the hypotheses transfer.

For each triple entry the product of effective inverses is a
rational point of the adjoint torus on the ordered target.
By taking the logarithmic residue of \(d\chi=F\cdot d\log t\)
at each prime over an affine target divisor in gradient coordinates,
its order vector \(n_L\), if nonzero, is normal to a homogeneous
rational hyperplane \(L\). The trace scalar does not change this
hyperplane. More precisely each nonzero order vector upstairs
annihilates the target divisor, and the order of the product is
their sum weighted by residue degrees. These **integral** vectors
are Weyl equivariant. On an orbit with a nonzero vector choose
equations \(\ell_L\) by transporting one oriented normal, the
same convention for the whole list. A stabilizer cannot reverse
such a normal.

The product itself is \(\prod_L n_L(\ell_L)\) by factoriality.
Indeed the possible constant multiplier is Weyl fixed in the
adjoint torus, thus trivial, since the differences under reflections
generate \(Q\). Evaluating at \(3\omega_1\) gives the individual norm
\(R_i\) in the geometric classification without any missing constant.
Hence every geometric cube relation is already a cube relation
over \(k'\). The arithmetic group there commutes with the central
translation in each entry, so the Kummer relations give precisely
the geometric upper bound. Over \(k\) any extra action comes
from inversion of the cube roots. It is detected on the triples
by conjugation of translations. For one element giving inversion,
change origins to remove its shift totals, since multiplication
by two is invertible modulo three. Then strip its packet permutations
and remaining shifts using \(\Gamma\), as well as its actions on
the singleton entries. This gives the indicated common involution.

The ordered group equals the quotient group on inverses even
arithmetically. It contains the whole geometric group and surjects
onto the action on constants by geometric integrality of the marked
base. The marking over the quotient supplies the whole \(W\) with
kernel the same ordered action, giving the product. Passage to the
Lie algebra preserves both factors by the geometrically integral
generic orbit. This proves the generic statement. All these
geometric calculations over complex numbers apply over algebraically
closed fields of characteristic zero by base change of the split
covers defined over the rationals.

## 3. A comparison on arbitrary cosets

For any permutation \(g\) on \(n\) letters write
\(\operatorname{ind}(g)=n-\#\{\text{cycles including fixed points}\}\).
Write \(b(g)\) for the number of moved letters. The normalized
index is the average moved proportion over all powers in the
cyclic group.

**Lemma.** Let \(p\ge162\) and \(U\le S_p\) not contain \(A_p\).
For a permutation \(\pi\in S_p\), the moved proportion on \(S_p/U\)
is at least
\[
                 \left(1-\frac3{p-1}\right)\frac{b(\pi)}p .       \tag{1}
\]
The same lower bound holds with both moved counts replaced by
indices. Here the left side is normalized by the coset count.
This is a comparison for every permutation, including derangements
and their powers. We give the proof since an estimate on just one
branch type would require separate degree estimates on its locus.

**Intransitive action.** Use a preserved subset of size \(k\)
with \(1\le k\le p/2\). The coset action maps onto the \(k\)-sets
with equal fibers. Put \(V=k(p-k)\), \(b=b(\pi)>0\). For a uniform
\(k\)-set \(S\), count directed pairs \(i\in S,\ \pi(i)\notin S\)
by \(Z\). As in the [subset estimate](ORDERED_LOG_RAMIFICATION.md),
\[
 E Z=\frac{bV}{p(p-1)},\quad
 \frac{E Z(Z-1)}{E Z}
 \le \frac{(b-1)(V-p+1)}{(p-2)(p-3)}.
\]
Distinct counted pairs must use four different points. Apply
Cauchy–Schwarz and \(b\le p\) to obtain
\[
 \Pr(Z>0)\ge \frac bp
 \frac{V(p-2)(p-3)}{(p-1)((p-1)V-3p+5)}
 \ \ge\ \frac bp\left(1-\frac3{p-1}+
             \frac{2(7p-20)}{(p-1)(p^2+p-10)}\right).
\]
The last inequality uses \(V\le p^2/4\). The last positive term
exceeds \(10/p^2\) in the given range.

**Transitive imprimitive action.** Use a uniform partition into
blocks of size \(k\), \(2\le k\le p/2\), and mark a uniform block
\(S\). It is a uniform \(k\)-set. A moved block witnesses a moved
partition unless \(\pi S\) is disjoint from \(S\) and is another
block. When \(3\le k\le p/3\) the probability to subtract is at most
\[
             \frac bp\binom{p-k-1}{k-1}^{-1}.
\]
Indeed disjointness requires all its points moved, and given \(S\)
a prescribed disjoint set is a block with the indicated conditional
probability. The binomial coefficient is at least
\(\binom{\lceil 2p/3\rceil-1}{2}\), so the loss is within the
positive term above. If \(k=p/2\), swapping the two blocks requires
\(b=p\) and alternating colors around every cycle. The probability
is at most \(2^{p/2}/\binom{p}{p/2}\le (p+1)2^{-p/2}<10/p^2\).
This leaves \(k=2\), since \(k\mid p\). The chance of an invariant
pair is at most
\[
        \frac{(p-b)(p-b-1)+b}{p(p-1)}.
\]
Disjoint image blocks cost at most \(b/(p(p-3))\) more. Thus the
moved proportion is at least
\((b/p)(1-1/(p-1)-1/(p-3))\), sufficient.

**Primitive action.** There is no nonidentity permutation in
\(U\) supported on at most six points. In the primitive but
not doubly transitive case use
[Babai's minimum degree bound, Theorem 4.1 in this account](https://www.mi.fu-berlin.de/math/groups/discgeom/ziegler/Preprintfiles/016PREPRINT.pdf#page=14),
\(\sqrt{p-1}/2>6\). See also [Babai, 1981](https://annals.math.princeton.edu/1981/113-3/p06).
For a doubly transitive subgroup this small-support exclusion is
elementary. Given support size \(l\le6\), the expected intersection
size \(E X\) with a random group translate is \(l^2/p\), and
\(E[X(X-1)]/E X=(l-1)^2/(p-1)<1\). Thus some translate meets
the support once. The commutator of the two permutations is a
three-cycle. Its conjugate triples form a connected hypergraph by
primitivity and generate the alternating group. Indeed starting
with one triple, adjoin triples meeting two points of the current
set by conjugation inside its alternating group. When the overlap
is one, conjugating an old triple through that point by the new
one gives a triple meeting the old set twice.

Fix a moved \(i\) and conjugate \(\pi\) by each transposition
\((i\,j)\), \(j\ne i\). At least \(p-2\) results are distinct.
A coincidence requires a three-cycle on \(i,j,k\) commuting with
\(\pi\), so \(\pi\) itself must cycle those three points and at
most one pair of results coincides. Any two distinct results
differ by a permutation supported on at most six letters, since
the two transpositions together use three letters. No conjugate
of \(U\) can contain both. Their fixed sets on \(S_p/U\) are
pairwise disjoint, giving fixed proportion at most \(1/(p-2)\).
This proves (1) and averaging proves the index statement.

**Application to shifts.** Let \(H<\Gamma\) be proper. If its
packet projection at entry \(i\) misses \(A_p\) then the same
comparison holds on \(\Gamma/H\) by mapping onto the preceding
cosets for its projection. Alternatively, if some packet sign
combination vanishes on \(H\), retain that quadratic quotient.
When neither occurs, the packet projection of \(H\) is the full
product. Indeed each projection is symmetric and any failure by
Goursat would force a nontrivial sign relation.

Write \(R\) for the full kernel of packet permutations in \(\Gamma\)
and \(R_0\) for the independent sum-zero shifts. If \(H\cap R\)
has a nonconstant shift at an entry, conjugation by a lift in
\(H\) of a transposition there, trivial in the other packet
actions, gives independent differences in that entry. Thus if
\(R_0\not\subset H\) choose a triple entry where \(H\cap R\)
has only constant vectors. This holds also in every conjugate.
For any \(g\) whose permutation there is \(\pi\ne1\), examine
the cosets under conjugation of \(g\) by the pure sum-zero
shifts \(u\) in that entry. Two conjugates both fixing a given
coset require \((1-\pi)(u-u')\) constant. If \(c\) is the
index of \(\pi\), the map \(1-\pi\) on sum-zero vectors modulo
constant **output** has rank at least \(c-2\), by restriction
and projection from the full permutation module. It has rank
at least one as well. Take \(u=e_i-e_j\) for a moved \(i\)
and \(j\ne i,\pi(i)\), giving a nonconstant change. Averaging
over \(u\) gives fixed proportion at most
\(3^{-\max(1,c-2)}\). If \(b(\pi)\le p/2\) this suffices for
(1), and otherwise \(c\ge b(\pi)/2>p/4\), so the bound is
less than \(3/(p-1)\). Again average over powers. If instead
\(H\supset R_0\), the residual group is the product of the
symmetric groups and \(B\). No nontrivial quotient of the
former can be an elementary abelian three-group. Since \(H\)
is proper it then kills a nontrivial cubic total character.

Thus every proper subgroup either satisfies the index comparison
with **one fixed packet action at every value** or is contained
in the kernel of a nontrivial sign combination or cubic total.

## 4. Complete ramification on an ordered line

Take a general affine line, completed to a projective line.
Every coset action gives a smooth connected projective curve
after normalization. One may normalize projective target space
first, then use successive Bertini cuts and normality as in
[the ordered argument](ORDERED_LOG_RAMIFICATION.md), §1.
There are finitely many subgroup choices. In degree \(n\)
let \(R_{\rm all}\) denote the full ramification degree, including
infinity.

For **each** natural packet action one has
\[
                       p\ge162,\qquad R_{\rm all}\ge6p+27.       \tag{2}
\]
For the first inequality put \(a=C_{\rm E6}^{-1}d\) in the
simple basis. For each of the ends \(j=1,2,6\) with an active
node remaining after deletion, there is a facet. Let \(h_j\)
be its primitive integral height in the effective lattice.
This is \(a_j\), except that for \(M=P\) multiply \(a_1,a_6\)
by three. The facet gradient is étale at the identity since
the affine face spanning the facet has nonzero height. At a
general target it therefore has at least one regular inverse,
and scaling by the primitive normal gives \(h_j\) distinct
such inverses via roots of unity. In the equation with target
\(b/t+a'\), divide by the pole and make the corresponding
substitution with parameter \(t^{1/h_j}\). The regular
solutions lift, and primitivity gives one \(h_j\)-cycle at
infinity from every such scalar orbit. Different facets have
different valuation directions. Use all \(27,72,27\) facets
in the indicated end orbits respectively.

With at least two active nodes this gives
\(p\ge27(a_1+a_6)+72a_2\ge252\), by the inverse Cartan matrix.
For a single internal node the same formula gives at least
\(27\cdot3+72\cdot2=225\). For \(d\omega_1\) or its dual
use the opposite end and node two to get
\(p\ge 27(2d/3)+72d\), enough for \(d\ge2\).
For \(d\omega_2\) use both long ends to get \(p\ge54d\).
The remaining packet counts are 1080 for either minuscule
weight, 918 for the adjoint and 179712 for \(2\omega_2\)
by the [full-volume calculation](E6_FULL_VOLUME.md) and
[adjoint theorem](E6_ARITHMETIC_MONODROMY.md).

The finite contribution is at least \(6p\). Here is the
logarithmic argument to check its use on walls. On the
normalization \(X\) of the projective Cartan in the packet
field use the top invariant log form of the effective torus.
It is regular over the finite target in codimension one.
Indeed if some character has nonzero order, use a basis of
one radial character and five angular units. At a finite
target the exposed face gradient vanishes on the angular
residues since the maximal pole height is positive. This
includes the scalar equation by pairing with the order vector.
The angular residues thus have transcendence degree at most
four, enough for the residue of the six-form to vanish. If all
characters are units, regularity is immediate. At infinity
the form has at worst log poles. A general curve cut avoids
all codimension-two exceptions. Let \(E\) be the reduced
inverse of infinity on this curve \(C\) and \(L\) its
degree-\(p\) pullback of the hyperplane bundle. By the conormal
sequence the ambient log form restricts to a nonzero section of
\(\omega_C(E)\otimes L^{-5}\). Indeed the line is a transverse
cut by five hyperplanes at the reduced boundary and
restriction is as a section of the ambient bundle. Thus
\(2g-2+|E|\ge5p\), giving \(R_{\rm fin}\ge6p\) by
Riemann–Hurwitz. This uses no assumption of strict dominance
or irreducible critical locus.

At least one of the stated facet heights is at least two,
except for the adjoint. This follows from the same rows of the
inverse Cartan matrix, including the factor of three in the
minuscule case. Hence infinity contributes at least 27. For the
adjoint the branch of degree 8748 with a single fold already
gives more than \(6\cdot918+27\) finite ramification. This proves
(2). It is essential here to count infinity. A strict finite
inequality from a singular face need not transfer to smooth
proper faces.

**All intermediate fields.** In the comparison case of §3, sum
the index bounds over every branch value, including infinity:
\[
              R_{\rm all}/n\ \ge\
                     (1-3/(p-1))(6+27/p)>6 .
\]
The sign case gives at least \(13n/2\) by
[the sign degree bound](E6_ALL_SIGN_DEGREE.md). At each of those
distinct finite intersections there is no fixed coset because
the permutation is nontrivial in a quadratic quotient. The
cubic case has at least 27 hyperplanes, since a nonzero total
order takes its entire Weyl orbit and no element can reverse
the normal of a contributing hyperplane. Each gives cycles of
length divisible by three, hence at least \(2n/3\) ramification.
We have proved
\[
            R_{\rm all}>6n
             \quad\text{for every proper coset action}.           \tag{3}
\]
In particular \(g>2n+1\) for the corresponding intermediate
curves. This estimate applies to nonnormal intermediate fields.

## 5. Passing to an ordinary Lie algebra line with the marking

Let \(H<\Gamma\times W\) be proper and retain the degree-\(n\)
coset action. We claim (3) on a general Lie line as well.

First suppose \(H\) does not contain \(\Gamma\). Restrict the
coset set to \(\Gamma\). Every orbit has a proper stabilizer
in \(\Gamma\) by normality. Hence the ordered estimate, summed
over the orbits, gives (3) on a general ordered line, allowing
a disconnected comparison curve. We compare the **indices**
on ordinary Lie lines directly to those on ordered lines.

For an irreducible divisor downstairs on the adjoint quotient,
use a reduced equation in basic homogeneous invariants. The degrees
of its pullbacks to the Lie algebra and Cartan agree by algebraic
independence. The Lie pullback is reduced irreducible and the
quotient is a submersion at its general point, as in
[the general Lie argument](GENERAL_LIE_LINE_SPECIALIZATION.md), §1.
Indeed each irreducible factor would be invariant by connectedness
and absence of characters, so a factorization would already hold
downstairs. The Kostant section supplies a smooth point of the
quotient map over a general point of the divisor. Thus a transverse
Lie meridian has the same action as a meridian \(g\) downstairs.
The Cartan pullback can have several components, each of
multiplicity \(e\). The corresponding meridians act by conjugates
of \(g^e\), with index at most that of \(g\). Since the sum of
the degrees counted with these multiplicities is the Lie degree,
the total finite contribution cannot decrease on passing from
the ordered calculation to the Lie one. This includes reflection
divisors where \(e=2\).

At infinity a general leading Lie vector \(b\) is regular
semisimple. In the coordinate \(u=1/s\) the element \(b+ua\)
can be diagonalized analytically near zero, with Cartan value
\(b_0+O(u)\) and no marking monodromy. This follows by local
submersion of the regular semisimple conjugation parametrization.
Here \(b_0\) is general. The marked path after division by \(u\)
is transverse to projective infinity at this general direction,
so its inertia is conjugate to that on the ordered line. This
proves (3) in the first case.

If \(H\) contains \(\Gamma\), the action factors through a
nontrivial transitive coset action of \(W\). Each of the 36
reflections moves at least a fixed fraction of the letters.
Indeed a proper stabilizer contains at most 30 reflections.
One elementary bound suffices. For any missing reflection
\(s_\alpha\), among the 36 root lines, 15 are perpendicular to
\(\alpha\) (subsystem A5). The other 20 lines besides its own
form ten pairs interchanged by \(s_\alpha\). The reflections of
a pair generate the A2 containing \(s_\alpha\), so at least one
of each pair is missing. In fact at least 11 of the 36 are
missing. Double count using conjugacy to obtain moved proportion
at least \(11/36\) for each reflection. The Lie discriminant has
degree 72 by restriction to the Cartan, and each meridian acts
as a reflection. Hence the finite ramification is at least \(11n\),
giving (3) again. The general Lie sections of the full torsor
are connected by the same Bertini argument as before.

## 6. Arithmetic specialization

Use [Song–Tucker, Proposition 2.3](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6).
For a dominant degree-\(n\) map of smooth projective curves to
the projective line over a number field, the condition
\(g-1>(\nu-1)n\) implies finiteness of the points of degree
\(\nu\) generating the same field as their images. We use the
inequality of the proposition itself. By Riemann–Hurwitz it is
\(R_{\rm all}>2\nu n\), sufficient for all \(\nu\le3\) by (3).

Over any fixed finite extension \(E\) containing \(k'\) the
generic arithmetic and geometric groups agree. A specialization
to a proper subgroup over \(E(s)\) fixes a coset on some proper
coset cover, giving a point over \(E(s)\) above the parameter.
Its field over \(E\) is exactly \(E(s)\) and has degree at most
\([k(s):k]\). Apply the proposition to each of the finitely many
possibilities, excluding also the finite bad set. Over \(k(s)\)
restore the common inversion precisely when required by its
action on \(\mu_3\). This proves both assertions of §1.
The estimates bound the **degree of the parameter**, with
no effective bound here on the finite exceptional set itself.

## Scope

The published inputs in addition to standard invariant theory,
Bertini and Riemann–Hurwitz are the cited minimum degree theorem
and the arithmetic finiteness proposition. The classification,
branch bounds, permutation comparison and resulting application
are internal deductions. The general lines here are selected in
the original target vector spaces. No assertion follows for an
arbitrary fixed numerical target or a highest-coordinate line in
the affine quotient.
