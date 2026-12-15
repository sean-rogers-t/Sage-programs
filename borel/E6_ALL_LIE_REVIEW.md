# Independent checks on E6 Lie markings, the cubic field and low-degree pencils

Use a split simply connected E6, roots of square two, Dynkin
edges \(13,34,45,56,24\), and the trace-normalized maps in
[the classification](E6_ALL_CLASSIFICATION.md). For each of a
finite list of distinct nonzero integral highest weights \(\lambda\),
the effective character lattice is \(Q+\mathbb Z\lambda\) and the
actual lattice is \(P\). Include the common Weyl marking over the
Lie algebra. Work in characteristic zero, over an algebraically
closed field for the geometric statements and over a number field
containing the required constants for the arithmetic arguments.

I use [the general path theorem](E6_ALL_PATH_REVIEW.md), §§1–2,
as the source of general position and the full geometric group.
For a smooth projective geometrically integral base curve \(Y\)
let \(A\) be an effective divisor of degree \(m>0\) with
\(|A|\) base-point-free. A general Lie path is a general vector
of sections of \(\mathcal O_Y(A)\) written as functions with
these allowed poles. A point of a coset curve will be said to
preserve its residue field when that field equals the residue
field of its image in \(Y\).

## 1. A finite marking calculation

**Result.** For a fixed general path and **every** nontrivial
connected intermediate cover of the Weyl marking, only finitely
many points preserving their residue field have degree \(d<15m\).
This gives a uniform marking estimate for the
[Lie specialization argument](E6_ALL_LIE_DEGREES.md), including
base curves of positive genus.

Let \(H<W\) be proper. Let \(S\) be the set of lines of roots
whose reflections belong to \(H\), and \(r=|S|\). A reflection
fixes the fraction \(r/36\) of the cosets by conjugacy. There
are \(72m\) simple discriminant crossings and trivial marking
inertia at every pole. Thus on the coset curve \(f:X\to Y\)
the ramification degree divided by the degree of \(f\) equals
\((36-r)m\). For \(r\le6\), the strict Song–Tucker criterion
as used in [the interpolation argument](E6_ALL_INTERPOLATION.md),
§4, already gives the result.

The set \(S\) is closed under reflections in its own members,
and \(H\) normalizes \(S\). The
[independent checker](tools/check_e6_all_lie_review.py) builds
all closed sets from the empty set by adjoining one line and
closing under the rank-two relations. For distinct nonorthogonal
lines the reflection of one in the other gives the same third
line in either order. This algorithm is exhaustive since
adjoining only lines of a closed set never leaves it. It gives
5079 sets. For \(6<r<36\) the table lists the numbers of
minuscule weights in \(W\omega_1\) and of root lines fixed by
**every** reflection of the set.

| \(r\) | Fixed weights | Fixed lines | Number of sets |
|---:|---:|---:|---:|
| 7 | 0 | 1 | 360 |
| 7 | 1 | 2 | 540 |
| 8 | 1 | 2 | 270 |
| 9 | 0 | 0 | 40 |
| 10 | 2 | 1 | 216 |
| 11 | 0 | 1 | 216 |
| 12 | 3 | 0 | 45 |
| 15 | 0 | 1 | 36 |
| 16 | 0 | 1 | 36 |
| 20 | 1 | 0 | 27 |

A unique such weight or line is fixed by the normalizer.
Pass to its marking quotient, since a point preserving its
residue field projects to one with the same property on every
intermediate cover. The weight stabilizer has root system
\(D_5\), the line stabilizer \(A_5+A_1\). For the other two
rows take the normalizer of \(S\) itself. Its reflection set
is precisely \(S\) in each case. In fact the checker verifies
that the product of positive roots outside \(S\) transforms
trivially at \(r=12\), and by the sign of the component
permutation at \(r=9\). In the latter case a normalizing
reflection cannot exchange two two-dimensional summands
since then its moved space would have dimension at least two.
Any extra reflection would negate the product by evaluating
near a general point of its wall, impossible in both cases.

Write \(S'\) for the reflection set after passage to this
overgroup and put
\[
    D(h)=\prod_{\alpha>0,\ [\alpha]\notin S'}(\alpha,h)
\]
on a Cartan marking \(h\). With \(M\) the negative homogeneous
degree of \(U\) and \(c\) the homogeneous degree of \(q\),
use the following invariant functions.

| Marking | \(U\) | \(M\) | \(q\) | \(c\) |
|---|---|---:|---|---:|
| Weight \(w\) | \(1/D\) | 16 | \((w,h)\) | 1 |
| Line of \(\beta\) | \(1/D\) | 20 | \((\beta,h)^2\) | 2 |
| Normalizer at \(r=12\) | \(1/D\) | 24 | \(\sum_w(w,h)^2\) over the three fixed weights | 2 |
| Normalizer at \(r=9\) | \(\prod_{i<j}(u_i-u_j)/D\) | 21 | \(\sum_i u_i^2\) | 4 |

In the last row there are three components \(T_i\) of type
\(A_2\), and \(u_i=\sum_{\alpha>0,\ [\alpha]\in T_i}(\alpha,h)^2\).
The numerator is a nonzero polynomial of degree six correcting
the character of \(D\). The checker enumerates \(W\) on the
72 roots and 27 weights. It verifies one orbit of sets at each
of \(r=9,12,16,20\), with normalizer orders respectively
\(1296,1152,1440,1920\). For each representative it counts
negative images of positive complement roots for every
normalizing element. Exactly 648 negative signs occur at
\(r=9\), with the character just described, and none occur
in any of the other three checks. It also checks that every
\(q\) changes on a Weyl orbit of an explicit cocharacter.
Thus each \(q\) is outside the base field along a general path.

On the corresponding marking curve a simple ramification point
allows a pole of order one in \(U\). These are its only possible
finite poles since each factor of \(D\) is a local marking
parameter and its reflection moves the sheet. At a pole of
multiplicity \(a\) of the path, \(U\) vanishes to order at least
\(Ma\), and \(q\) has pole order at most \(ca\). This gives
\[
        f^*\omega_Y(MA)\ \longrightarrow\ \omega_X,\qquad
        \beta\longmapsto U f^*\beta .
\]
This is a nonzero inclusion even if \(U\) has further zeros.
The two-curve interpolation lemma applies for \(d<(M-c)m\).
Indeed its three interpolants live in
\(\mathcal O_Y(B-(M-jc)A)\), \(0\le j\le2\), with \(B\) the
reduced degree-\(2d\) image divisor. Their determinant after
double-pole cancellation has degree bound \(2d-2(M-c)m<0\).
The pole bound on a difference of the resulting interpolating
ratios is \(cm+2d-Mm<d\). All four rows therefore suffice.
Only finitely many subgroups have to be considered.

## 2. The minuscule total and its exact threshold

Now take \(Y=\mathbb P^1\). If the minuscule total alone is
present, its cubic field has geometric equation
\[
   z^3=P(s),\qquad P(s)=\det d\rho_{27}(x(s)),
\]
where \(x\) is the numerator path in homogeneous coordinates.
The denominator contributes a cube. We allow constant twists.
This part concerns that cubic curve whether or not the list
actually supplies such a character. We make no assertion here
that any list has to supply it.

**Root group.** The generic polynomial on the varying path
coefficients has group \(S_{27m}\) even over algebraically
closed constants. The irreducibility argument in
[the Lie note](E6_ALL_LIE_DEGREES.md), §4, uses the fact that
a factor invariant on the Lie algebra restricts nontrivially
to the Cartan unless constant, by density of semisimple
conjugates. Transitivity of \(W\) on the distinct weight
hyperplanes then proves irreducibility. At any pair of
distinct parameter points the evaluations from the full
degree-\(m\) numerator space are jointly onto. The ordered
pair incidence is locally trivial with irreducible fibers
and irreducible base. Restriction to the nonempty simple-root
open therefore gives double transitivity.

Here is a direct way to guarantee a single transposition in
every degree. With Dynkin labels, set
\[
    \alpha=\alpha_1,\qquad
    \mu=\omega_1,\qquad \nu=s_1\mu=-\omega_1+\omega_3 .
\]
The finite check gives only these two among weights supported
on the two coordinates 1 and 3. Take \(h_0\) general in their
common kernel and choose Cartan coefficients \(h_1,\ldots,h_m\)
generally. Each individual weight polynomial in
\(h_0+s h_1+\cdots+s^m h_m\) has arbitrary nonconstant
coefficients. Each pair has independently arbitrary nonconstant
coefficients, by nonproportionality. Thus every polynomial is
of degree \(m\) with simple roots, and the only collision is
at zero between the indicated two. In particular no first-jet
interpolation with an additional fixed value is needed for
\(m=1\).

Add \(e_\alpha+t e_{-\alpha}\) to this polynomial in the
Lie algebra with a normalized root triple. For the six
doublets of the minuscule representation the two linear
weight entries \(a,b\) give determinant \(ab-t\), while
the other 15 entries are unchanged. Near \(t=0\) there is
one simple square-root splitting at \(s=0\), and all other
roots are unramified. This proves both existence of the
simple-root open and the transposition there. Its conjugates
give every transposition.

**Simplicity and openness.** Put \(N=27m\). Adjoining a
root and taking that point for infinity puts the equation
in degree \(n=N-1\). In fractional linear coordinates one
multiplies \(z\) by the denominator to power \(9m\).
The remaining roots have the same splitting field over
the root field and group \(S_n\). In
[Zarhin, Corollary 1.8](https://arxiv.org/pdf/math/0605028#page=4)
the prime is three, \(n\ge26\), neither \(n\) nor \(n-1\)
is divisible by three, and \(A_n\) is a doubly transitive
simple nonabelian subgroup. The resulting geometric
endomorphism algebra \(\mathbb Q(\zeta_3)\) has no nontrivial
idempotent, so the geometric generic Jacobian is simple.

The family conclusion in the Lie note is justified by a
proper incidence. One can check its set-theoretic criterion
on complex fibers. At a point of a relative \(W_d\), choose
an invariant tangent vector representing a projective
direction on the Picard torsor. The vanishing of all its
iterated derivatives of local defining equations is closed
and independent of generators by Leibniz. Along the complex
one-parameter subgroup in this direction, the defining
functions then vanish to all orders. The inverse image of
the translate of \(W_d\) in the complex line is analytic,
so contains the whole line by the identity theorem. Zariski
closure gives a positive-dimensional abelian translate by
algebraicity of addition and inversion. The converse is
immediate. The same test works over the geometric generic
point by embedding the algebraic closure of the finitely
generated field of definition into \(\mathbb C\). A closed
incidence in the projective direction bundle over the proper
\(W_d\) has closed projection. Since \(d<18m<27m-2=g\),
simplicity excludes the incidence generically for every
indicated \(d\). This needs openness only of the exclusion
of these translates.

On the resulting open the cubic cover \(f:X\to\mathbb P^1\)
has \(\omega_X=f^*\mathcal O(18m-2)\) by its ramification
divisor. A degree-\(d\) prime divisor preserving its residue
field consists geometrically of \(d\) points over distinct
base points. They impose independent canonical evaluations
for \(d<18m\) by pulling back polynomials. Thus its complete
linear system has dimension zero. Mordell–Lang, applied to
\(W_d\) as in the interpolation argument, gives only finitely
many such divisors.

**Sharpness for this cubic.** After one fixed finite extension
of constants there are infinitely many points of degree
**exactly \(18m\)** preserving their residue fields. Indeed
choose a rational nonbranch infinity and a coordinate \(s\)
there with a simple pole. Write \(P\) as a polynomial of
degree \(27m\), including the twist in the coefficient,
and take a finite extension \(E\) containing the three cube
roots of its leading coefficient. There are three points
over infinity. Let \(r(s)\in E[s]\) be the polynomial of
strictly positive powers in the Laurent expansion of \(z\)
at one of them. Then
\[
                           u=z-r(s)
\]
has no pole there, and has order of pole exactly \(9m\)
at each of the other two. Hence \([E(X):E(u)]=18m\), with
\(E(X)=E(u,s)\). By
[Hilbert irreducibility](https://arxiv.org/pdf/2606.10584#page=1)
infinitely many fibers at \(u=c\in E\) are irreducible of
degree \(18m\). Discard the finitely many exceptional fibers
meeting infinity or branch points. In each remaining fiber
\(z=c+r(s)\), so its field is generated by the parameter
\(s\) alone. This establishes an endpoint obstruction for
the cubic whenever it occurs. It does not decide the first
failure degree for an arbitrary packet list.

## 3. The minuscule marking curve and specializing pencils

For \(Y=\mathbb P^1\) and \(m=1\) I find the
[spectral proof](E6_ALL_SPECTRAL.md) of gonality 25 valid.
The finite root checks give stabilizer orbits \(1,10,16\),
six transpositions per reflection and 16 oriented factors in
the ramification product. These give primitivity and genus
190. In the plane proof, a pair at squared distance four
cannot be parallel to a root, since the proportionality
factor would be irrational in rational weight coordinates.
The equality hyperplane is therefore different from every
root hyperplane. Triple equalities have codimension at least
two since distinct points on a Euclidean sphere cannot be
collinear in threes. The inverse image of a general such
ordinary double value has length two by immersion, giving
the upper bound by projection. For the lower bound, among
at most 23 other points with no group larger than 14 there
are enough pairs across groups to give a separating product
of at most 14 lines. This gives the 16 collinear points in
the proof. The remaining fixed divisor would be in the common
zero scheme of two independent line sections. Its length
cannot exceed two by the same immersion and multiplicity
test. This also checks the use of scheme lengths in the
projection argument.

Here is an elementary valuation proof of the specialization
step. Let \(K=\overline{k_0((t))}\) with algebraically closed
\(k_0\) and the extended \(t\)-adic valuation. Let \(F/K\)
be the function field of a curve with a valuation extending
that of \(K\), of residue transcendence degree one. Assume
its residue contains a specified curve field \(L/k_0\).
For every nonconstant \(u\in F\) of degree \(k\) we have
\[
                         \operatorname{gon}(L)\le k.
\]
Indeed the residue extension over the residue of \(K(u)\)
is finite, of degree at most \(k\), by the valuation degree
inequality. Hence some \(R(u)\in K(u)\) has transcendental
residue. Factor \(R\) into a scalar and integral powers of
linear factors \(u-a\) over \(K\). Each linear factor can be
scaled to a unit by a constant of \(K\). To justify this,
in the present application \(F\) is finite over the Gauss
valuation field \(K(Y)\), whose value group is the divisible
group \(\mathbb Q\). A finite-index extension of that ordered
group equals it. More generally one can instead take a lift
in \(F\) of any transcendental residue as the variable for
a Gauss valuation. After the scaling at least one affine
factor \(v\) has transcendental residue, since otherwise
the product has constant residue. The residue of \(K(v)\)
is exactly \(k_0(\bar v)\), again by the Gauss property.
Thus the full residue field has a pencil of degree at most
\(k\). Gonality can only increase on passing to a finite
cover. Indeed choose a constant \(b\) for which the norm
of \(\bar v-b\) down to \(L\) is nonconstant, possible
since otherwise every coefficient of its characteristic
polynomial is constant. Its pole degree is at most the
pole degree upstairs. This proves the assertion directly
on the specified residue field.

For clarity the same argument gives another geometric
statement on the general paths of §1. For \(m\ge2\) the
minuscule curve has gonality **at least 27**, with equality
when \(Y=\mathbb P^1\). In fact it still maps primitively
to \(Y\) with degree 27, and its canonical bundle is
\(f^*\omega_Y(16A)\) by the oriented product in §1. A pencil
of degree \(k<27\) would generate the full function field
together with the base by primitivity. Thus a general
pencil fiber has \(k\) distinct projections to \(Y\).
Canonical evaluations there are independent since
\(k<16m\), by duality on \(Y\). This contradicts movement
of the pencil by Riemann–Roch. For a rational base the
degree-27 map gives the upper bound.

The same lower bound 27 for \(m\ge2\) passes to any coset
curve with an intransitive packet projection. Indeed the
scaling in §3 of the spectral proof applies to a general
section vector \(x_0\) by replacing it with \(t^{-1}x_0\)
over the valued constants above. The marking of \(x_0\)
over \(k_0(Y)\) already has group \(W\), so the decomposition
group on the full splitting field maps onto \(W\). The
order vector of a packet in this marking transforms by the
Weyl action. Deleting a long end leaving a nontrivial
connected face supplies one minuscule direction, with
nonzero multiplicity, by the invertible leading face
gradient as in the spectral proof. Generality suffices here
because evaluation at an ordinary point of \(Y\) is onto.

There are then equally many packets of each color in this
27-orbit. For an invariant subset of size \(1\le j\le p/2\)
choose its conjugate so one of these 27 colors occurs uniquely
most often among them. If the common multiplicity is \(b\),
use \(\min(j,b)\) of that color. For \(j>b\) the capacity
remaining after excluding one of each other minuscule color
is \(p-b-26\ge j-b\), since \(p\ge162\). Full symmetric
packet action realizes this choice. The decomposition group
in this conjugate subgroup fixes the distinguished color.
The residue of the coset field therefore contains the
associated minuscule marking field. To see the inclusion,
lift an invariant residue with residue zero at the other
conjugate valuations by weak approximation. Average over
the subgroup and rescale by its order divided by the order
of its decomposition subgroup. This lifts the prescribed
residue into the fixed field. The valuation argument now
gives the bound for the geometric generic path, and the
proper relative symmetric product argument of the spectral
proof gives it on a Zariski open for each fixed list.
This concerns ordinary geometric gonality. For larger
degrees preserving residue fields the
[Hessian differential](E6_ALL_SPECTRAL_REVIEW.md) addresses
a different condition.

## 4. The pure cubic at degree \(9m\) on every base

For the general \(Y,A\) of §1, set \(L_0=\mathcal O_Y(9A)\).
Use the cyclic cubic cover \(f:X\to Y\) given by
\(z^3=\det d\rho_{27}(x)\), with the right side a section of
\(L_0^3\) and a general Lie vector \(x\) of sections as in §1.
The same proof works for **ordered Cartan** paths, and for
constant twists. The branch divisor has \(27m\) simple points.
Only finitely many closed points preserving their residue field
have degree \(d\le9m\), over any fixed number field of definition.
Below equality use the [strict ramification criterion](E6_ALL_INTERPOLATION.md),
§4, with ramification degree \(54m\). We prove equality.

### Why an elliptic quotient forces three fibers

Write \(d=9m\). By the ramification formula
\(\omega_X=f^*\omega_Y(18A)\). Exactly the argument of
[the marking proof](E6_ALL_MARKING.md), §10, up through
construction of its elliptic map applies with \(36A\) there
replaced by \(18A\). For clarity, infinitely many primes would
give a positive-dimensional abelian translate in \(W_d(X)\)
by Mordell–Lang. At its general class the divisor \(D_t\)
is unique by canonical evaluation on the distinct projected
points, since \(d<18m\). Choose the translate containing a
dense subset of the prime classes, so there is no fixed point.
Two general representatives have disjoint projections and
their sum moves by varying the two parameters with fixed sum.
The canonical dependence space for the sum embeds in the
dual-evaluation dependence on \(Y\), of dimension
\(h^0(Y,f_*(D_t+D_u)-18A)\le1\). Thus the latter line
bundle is trivial and \(f_*D_t\) has fixed class. The sum
linear system is a base-point-free pencil, since deleting
one point restores independence. For fixed general \(a\),
\(t\mapsto D_t+D_{a-t}\) has finite fibers in this pencil.
The translating variety is therefore an elliptic curve \(T\),
and \(t\mapsto D_t\) extends everywhere. Two distinct members
cannot share a point. Otherwise their sums with complementary
members in each general sum pencil would coincide, forcing
the nonempty positive part of their difference to be fixed
in a general member.

Thus incidence gives \(g:X\to T\) of degree \(d\). The map
\((f,g)\) is birational onto its image by distinct projections.
That image has line bundle \(L\boxtimes M\) for
\(\deg L=d,\ \deg M=3\), since its restrictions to the
\(Y\)-fibers have fixed class. Its arithmetic genus is
\(3g(Y)-2+3d=g(X)\) by adjunction and Riemann–Hurwitz.
Hence it is smooth and is \(X\) itself.

Push the divisor exact sequence on \(Y\times T\) down to \(Y\).
Since the cubic algebra has underlying bundle
\(\mathcal O_Y\oplus L_0^{-1}\oplus L_0^{-2}\), twisting the
result by \(L\) gives
\[
  0\longrightarrow LL_0^{-1}\oplus LL_0^{-2}
   \longrightarrow H^0(T,M)^*\otimes\mathcal O_Y
   \longrightarrow L\longrightarrow0 .
\]
Indeed the last map is the map on first cohomology on \(T\),
dual to multiplication of the constant section by the
incidence equation, with a trivialization of \(\omega_T\).
The degree-zero summand of the kernel forces \(L=L_0\)
up to isomorphism and gives a constant linear relation among
the three coefficients. The equation thus uses two sections
on each side. Neither pencil can have a base point or rank
one by integrality and positive projection degrees. It follows
that \(X\) is a fiber product of maps \(Y\to\mathbb P^1\)
and \(T\to\mathbb P^1\) of degrees \(d,3\). Their branch
values are disjoint by smoothness. Since \(f\) has only
total ramification, the elliptic pencil has only total
ramification too, hence exactly three branch values.
In particular the branch divisor of \(f\) must consist
of three fibers of a single degree-\(d\) pencil on \(Y\).

### A Cartan test for the partition

The three-fiber condition is closed on the simple-branch open.
On the finite labeling cover, test each partition into three
equal groups. The three effective divisors must have equal
classes, and the three defining section lines of that class
must span a pencil. To see closedness even where \(h^0\)
jumps, take the first divisor as the line bundle, and over
the equal-class locus use the identifications with the other
two locally up to scalars. The line bundles of differences
come from the parameter space by cohomology and base change,
since their restrictions to \(Y\) are trivial. After adding
one fixed sufficiently large divisor on \(Y\), the three
sections lie in a vector bundle of sections. Rank at most
two is closed and the disjoint supports give the pencil.
Descend by finiteness.

Choose \(u:Y\to\mathbb P^1\) of pole divisor \(A\), possible
by generation. It suffices to test the ordered Cartan path
\(h_0+u h_1\) with independent general Cartan vectors, since
this is also a Lie path. Its branch set is the union of
27 disjoint ordinary fibers of \(u\) at
\[
                 t_i=-\mu_i(h_0)/\mu_i(h_1),
                 \qquad \mu_i\in W\omega_1 .
\]
Work over the function field of \(h_0,h_1\) with algebraically
closed constants. Each fiber admits a transitive group of
permutations fixing the other 26 pointwise. Indeed this
coefficient field is purely transcendental over the field of
any one ratio \(t_i\). In the Galois closures of the 27
pullbacks of \(u\), the branch divisors for distinct \(i\)
are disjoint in codimension one. For a branch value \(b\)
they are the distinct hyperplanes
\(\mu_i(h_0+b h_1)=0\), using \(\mu_i(h_1)=0\) at infinity.
The undefined locus of any ratio has codimension two.
Hence the intersection of one Galois field with the
compositum of the others is unramified in codimension one
over affine coefficient space, thus trivial by purity and
simple connectedness. This also covers degree one.

Normalize the three values of a putative pencil to
\(0,1,\infty\). An automorphism supported on one fiber gives a
conjugate function agreeing with it at at least \(26m>2d\)
points. The functions coincide by the degree of the diagonal.
Every part therefore consists of nine whole fibers. Downstairs
the three polynomials with the respective nine roots must span
a pencil, since their sections pull back to the prescribed
divisors and pullback is injective.

Write the three index sets \(I,J,K\). For distinct
\(i,j\in I\) compare the ratio of the last two polynomials
at \(t_i,t_j\). This requires
\[
      \prod_{\ell\in J}[i,\ell]\prod_{a\in K}[j,a]
       =\prod_{\ell\in J}[j,\ell]\prod_{a\in K}[i,a],
\quad
  [i,\ell]=
    \mu_i(h_0)\mu_\ell(h_1)-\mu_i(h_1)\mu_\ell(h_0).
\]
These brackets are irreducible determinants and are associates
exactly when the corresponding weight spans coincide.
For fixed \(i\) the other 26 weights split into stabilizer
orbits of sizes 16 and 10 by the [finite check](tools/check_e6_all_lie_review.py).
The first consists of root neighbors, whose planes with
\(\mu_i\) have no third weight by §2 and symmetry.
Indeed the 16 roots of pairing one give 16 distinct neighbors
stable as a set under the stabilizer, so these form the orbit
of size 16 by the orbit counts. The other ten all have the same
pairing with \(\mu_i\). In any plane through \(\mu_i\) at
most two of them occur, by equal norm and fixed pairing.
Thus at most five such planes carry a third weight. Every
factor \([i,\ell]\), \(\ell\in J\), needs in its plane either
\(\mu_j\) or a weight from \(K\) to match the right-hand side.
Each eligible plane therefore accommodates at most one
weight from \(J\), contradicting \(|J|=9\). This excludes
the partition and proves the endpoint for both path spaces.

## 5. A criterion at the sharp cubic endpoint on arbitrary bases

Use a general path as in §4, ordered or Lie, and put
\(L=\mathcal O_Y(9A)\), \(d=18m\). Write the cubic as
\(z^3=P\), where \(P\in H^0(Y,L^3)\) has simple zeros.
One can incorporate a constant twist into \(P\).

**Endpoint criterion.** On a nonempty Zariski open of the
path space, the following are equivalent.

1. After some fixed finite extension of the ground field,
   infinitely many degree-\(d\) points of \(X\) have the same
   residue field as their projections on \(Y\).
2. Geometrically there is a degree-\(d\) base-point-free pencil
   on \(X\) whose general member has distinct projections.
3. Over algebraically closed constants there are
   \(s,b\in H^0(Y,L)\), \(c\in H^0(Y,L^2)\) with
   \[
                      P=s^3+bc,\qquad b\ne0 .
   \]

For ordered paths, \(s=0\) and the product of any nine weight
sections for \(b\) work on every base. For Lie paths on a
rational base, choose \(9m\) zeros of \(P\) for the zero
divisor of \(b\), again with \(s=0\). For an example where 3
fails, the [plane obstruction](E6_ALL_PLANE.md), §6, treats
a general Lie path on a smooth plane curve of degree greater
than 27 with its hyperplane bundle. The criterion proved
here is independent of that polynomial obstruction.
The condition concerns this cubic quotient, independently of
whether it occurs in a particular list of inverse problems.

The strict range \(d'<18m\) used for comparison is proved for
these two path spaces by the [path argument](E6_ALL_PATH_PENCILS.md),
§§5–7. Its geometric residual calculation will be used at
equality below. For a rational base there is also the
[independent triple-twist proof](E6_ALL_CUBIC.md), §§2–6.
In that proof, the three lift classes of a boundary circle
have just one rational relation, their sum, since a nonzero
class and its deck transform are independent over \(\mathbb Q\).
Thus the twist operator has the stated image and kernel. The
cyclotomic irreducibility suffices for simplicity by the
unequal Hodge multiplicities, even without assuming that
the homology of a proposed factor is deck invariant.

### The pencil equivalence

First suppose 3 holds. Use the function
\[
                         (z-f^*s)/f^*b .
\]
At a zero of \(b\) of order \(e\) outside the branch set,
the numerator cancels the pole completely on one sheet,
by \(P-s^3=bc\) and \(s\ne0\) there. The other two contribute
\(2e\) in total. At a common zero of \(b,P\) one has \(s=0\)
and \(P-s^3\) has simple zero, so \(e=1\). The numerator then
has order one and the denominator order three upstairs.
This gives degree \(2\deg L=d\). The function and the
projection together recover \(z\), so general members have
distinct projections. After fixing a finite number field of
definition, Hilbert irreducibility gives infinitely many prime
fibers with that property. This proves 2 and 1 from 3.

For the converse to 2 use the two maps on differentials
\[
 U f^*:f^*\omega_Y(18A)\longrightarrow\omega_X,\qquad
 U' f^*:f^*\omega_Y(9A)\longrightarrow\omega_X,\qquad
 U=z^{-2},\quad U'=z^{-1},
\]
in the rational frame. The first is an isomorphism by the
ramification calculation. Consequently any effective divisor
of degree less than \(d\) which maps isomorphically as a
scheme to a divisor on \(Y\) imposes independent canonical
conditions. Indeed the base evaluations surject by duality.
Such a divisor is rigid by Riemann–Roch. In particular no
smaller pencil has distinct projections in a general member.

Let \(D_t=\sum_i x_i(t)\) be a general member of the pencil
in 2, with projections \(S_t=\sum_i y_i(t)\) distinct, away
from poles and ramification. Take a local parameter \(t\)
on the pencil. Each velocity \(\dot y_i\) is nonzero since
the two maps from \(X\) are generically étale. The Abel
differential vanishes in this direction. For the two displayed
maps on forms this gives two zero functionals on the base,
represented by simple pole coefficients
\(U(x_i)\dot y_i\) and \(U'(x_i)\dot y_i\) at \(y_i\).
By [residue duality](E6_ALL_VARIATION.md), §5, they are the
principal parts of sections of \(S_t-18A,S_t-9A\), respectively.
The first is nonzero and nowhere zero as a section, by degree.
Their ratio \(s_t\) belongs to \(H^0(Y,L)\) and agrees with
\(z\) at all the \(x_i\).

The divisor of \(z-f^*s_t\) is \(D_t+R_t\) with
\(\deg R_t=9m\). Projection maps this zero scheme isomorphically
to the zero scheme of \(P-s_t^3\), by eliminating \(z\).
Hence \(R_t\) is rigid by the preceding evaluation test.
Its class is fixed, so \(R_t=R\) is fixed. The \(s_t\) cannot
all coincide, since a single zero divisor has only finitely
many effective subdivisors. A nonzero difference
\(b=s_t-s_{t'}\) vanishes on \(f(R)\) scheme-theoretically.
Both have degree \(9m\), so \(\operatorname{div}(b)=f(R)\).
In particular \(b\) divides \(P-s_t^3\), proving 3.

### Why a moving abelian translate also forces a pencil

It remains to exclude 1 in the absence of 2 on a nonempty
open. Suppose to the contrary that paths with 1 and without
2 are dense. The absence of 2 is constructible by its
equivalence with 3. On each such path every effective divisor
of degree \(d\) with distinct projections is the unique
effective representative of its class. Otherwise remove
the fixed part of its linear system and take a pencil
through the moving member using a second section avoiding
its support. This gives a forbidden pencil of degree at
most \(d\), with distinct projections in a general member
by openness.

By Mordell–Lang and the [bounded translate argument](E6_ALL_VARIATION.md),
§2, there would be a dominant family after generically finite
change of path parameters of positive-dimensional abelian
translates \(a+T\) in \(W_d(X)\). The number field used to
obtain a translate can vary with the path, since the bounded
data are geometric. For general \(t\in T\) there is a unique
effective representative \(D_t\) with distinct projections,
and the family has no fixed point. The moving incidence is
geometrically irreducible. Otherwise a component gives a
varying subdivisor \(E_t\) of degree at most \(d/2\). Its
class varies by a homomorphism up to translation. Varying
the decomposition of \(t+u\) makes \(E_t+E_u\) move in a
linear system, since a fixed sum has only finitely many
splittings. Two general such members have disjoint projected
supports by absence of a fixed point. This again gives a
forbidden pencil, even when the degree of the sum is \(d\).

Use [the path argument](E6_ALL_PATH_PENCILS.md), §§5–7, up
to its tangent calculation. There is a nonzero tangent
\(\ell\in\operatorname{Lie}T\) and a fixed divisor \(Z\) on
\(Y\) of degree at most \(m\) such that both
\[
    \ell_0(\gamma)=\ell(U f^*\gamma),\qquad
    \ell_1(\gamma)=\ell(U' f^*\gamma)
\]
are supported on \(Z\), on the two respective spaces of
base sections. In the case of nonzero variation this is
the symmetric pencil calculation with \(Z\) the zero
divisor of a section of \(\mathcal O_Y(A)\). In the constant
case take any nonzero tangent and \(Z=0\), since the
centered dual map factors through the base after multiplication
and both families of forms have trace zero. The proofs of
these steps require no injectivity of \(\ell\mapsto\ell_0\).
In particular we allow \(\ell_0=0\).

At a general \(D_t\), all projected velocities in direction
\(\ell\) are nonzero, by irreducibility of the incidence and
the Abel differential of the inclusion of the translate.
As in §7 of the path argument, interpolate the principal
parts at \(S_t\) with the additional allowed poles \(Z\).
Their ratio \(r_t\) is a meromorphic section of \(L\), with
pole divisor \(B_t\) of degree at most \(m\), agreeing with
\(z\) at all selected points. Indeed the denominator is a
nonzero section of \(S_t+Z-18A\) whether or not the functional
\(\ell_0\) vanishes. The two linear solutions are unique,
so these constructions vary rationally on a dense open.
Take \(B_t\) to be the exact pole divisor. Then
\[
    \operatorname{div}_{f^*(L(B_t))}(z-f^*r_t)=D_t+R_t,\qquad
         \deg R_t=9m+3\deg B_t\le12m ,
\]
where the subscript means pullback of \(L(B_t)\). This
divisor avoids the fibers over \(B_t\) and projects
isomorphically as a scheme to its image, by the same
elimination of \(z\) as for the pencil.

Differentiate the class identity in direction \(\ell\).
The right-hand side of
\([D_t]+[R_t]=f^*[L(B_t)]\) has derivative annihilating
\(U f^*\gamma\) by trace zero. Thus \(-\ell_0\) is the
functional given by the derivative of \([R_t]\) on these
forms. Discard fixed points of \(R_t\) with their generic
multiplicities. At a general \(t\) the remaining points
avoid the branch set, poles and fibers over \(Z\), and
their distinct supports have distinct projections. One may
label them locally with their constant multiplicities. Thus
\(\ell_0\) is supported both on \(Z\) and on a disjoint
divisor of degree at most \(12m\). Joint evaluations on
these supports are independent since \(13m<18m\).
This proves \(\ell_0=0\).

Two consequences at equality finish the argument. First,
the prescribed nonzero pole coefficients at \(S_t\) now give
a relation on all base forms in \(\omega_Y(18A)\).
One can therefore interpolate them without the added divisor
\(Z\). Thus
\(S_t\sim18A\), since its difference from \(18A\) has
degree zero and a nonzero section. It follows that the norm
\(f_*:J(X)\to J(Y)\) kills \(T\). Second, the derivative
of \([R_t]\) in direction \(\ell\) itself vanishes. Indeed
its evaluations on \(U f^*\gamma\) vanish, and these forms
already separate the projected moving points. Every
velocity there is zero, since the multiplicities are nonzero
in characteristic zero, \(U\) is nonzero there, and \(f\)
is étale at those points. The fixed points contribute
nothing. The differentiated class identity therefore puts
\(\ell\) in the tangent space of \(f^*J(Y)\).
Its intersection with the kernel of the norm differential
is zero because \(f_*f^*=[3]\). This contradicts
\(\ell\ne0\), proving the criterion.

## Reproduction and scope

Run the finite checker from the borel directory with ordinary
Python. It has no third-party dependencies.

~~~sh
python -B tools/check_e6_all_lie_review.py
~~~

The root, subgroup and character tests are exact integer
calculations. The arithmetic and specialization arguments use
the named external theorems and the preceding project inputs.
All extensions here are project deductions with no priority
claim.
