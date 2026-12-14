# Specialization of the E8 inverse theorem

## Statements

Let \(k\) be a number field, \(G/k\) split of type E8, and
fix a finite nonempty list of distinct nonzero irreducible
highest weights. Take the trace projection for each.
Let \(Y/k\) be a smooth projective geometrically integral
curve, \(A\) an effective divisor of degree \(m>0\) whose
line bundle is globally generated. Use a general vector of
sections of \(\mathcal O(A)\), viewed as rational functions,
in the ordered Cartan or the Lie algebra. The open of
allowed paths depends on the data. A general affine line
or a general polynomial path of degree \(m\) on
\(\mathbb P^1\) is allowed.

**Theorem (project deduction).** On either path the geometric
and generic arithmetic groups on the actual inverses are
\(\Gamma=\prod_\lambda S_{N_\lambda}\). On the Lie path
a Weyl marking, when retained, adds an independent \(W(E_8)\).

Write \(d=[k(y):k]\) at a closed point of the common good
open. Only finitely many parameters in the following ranges
have a smaller Galois group over \(k(y)\).

| Data retained | Range |
|---|---|
| All inverse points on a general affine line | \(d\le3568\) |
| All inverse points on a general path | \(2d<m(7138-7138^2/p_*)\), in particular \(d\le3491m\) |
| Inverse points and Weyl marking on a general Lie path | \(d<60m\) |

Here \(p_*=\min_\lambda N_\lambda\). The statements apply
after any fixed finite extension of constants. These
finiteness results are ineffective. They do not give a
method to recognize a prescribed exceptional parameter.

There is also a growth assertion. Forget the optional marking,
put \(D=\min_\lambda\max_i d_i(\lambda)\) and let \(a(h)\)
be the least degree in which infinitely many closed
parameters lose part of \(\Gamma\). Then
\[
                      a(h)\asymp mD^7\asymp m p_*^{7/8}.
\]
The constants depend only on E8. The growth lower bound
uses the earlier [large-weight local theorem](ALL_SUPPORT_SINGLE_FOLD.md).
The numerical table is independent of that asymptotic input.

## 1. From generic fields to curves

The [joint theorem](E8_ALL_CLASSIFICATION.md) gives the
original connected Galois normalization. Successive Bertini
sections give the full group on a general affine line, also
with the marking on the Lie base. For general paths use
[the path argument](E6_ALL_PATH_REVIEW.md), §2. Choose
a function with exact poles \(A\), parametrize a general
line by it and avoid all its finite critical values in the
branch set by general positioning. A common Galois quotient
of the two line covers could ramify only at infinity, so is
trivial. The pulled-back group is therefore full. The
finite crossings and the general pole directions persist
in an open family. Generating loops persist under small
perturbations and move on the connected open of transverse
paths. Thus the geometric group is as asserted. Since the
individual actions and the split marking are defined
over \(k\), the arithmetic group has no room to enlarge it.

The [sign degree theorem](E8_ALL_SIGN_DEGREE.md) gives
at least \(2\,626\,560m\) transverse nonconical crossings
of each nonempty product of signs. The same bound holds on
the Lie paths. Indeed the defining reduced polynomial on
the ordered Cartan is Weyl invariant. Each reflection
acts trivially on the polynomial by restriction to its
wall, which is not a nonconical component. Chevalley
restriction preserves its degree, and pullback to the
Lie algebra is reduced on the regular semisimple locus.
No component is supported on the adjoint discriminant,
by the same restriction to a general wall. The assertion
about crossings follows since the pole degree of a polynomial
of degree \(b\) is \(mb\) at general leading directions.

A specialization loss gives a point over \(y\) with
exactly its residue field on the smooth complete coset
curve of a proper subgroup \(H\). This is the fixed-coset
criterion on the étale open. One may pass to a larger
proper subgroup. There are only finitely many subgroups
for the chosen list.

## 2. Loss of transitivity

An intransitive projection yields a point on an unordered
subset curve of one entry, for some nonempty proper subset
size \(k'\). Put \(n=\binom{N_\lambda}{k'}\).
Infinitely many such parameters of degree \(d\) give a
pencil of degree at most \(2d\) with distinct projections
to \(Y\) in its general fiber. To recall the arithmetic
argument, use Faltings's Mordell–Lang theorem for the
Abel image of degree \(d\), as in
[Kadets–Vogt, §2](https://arxiv.org/pdf/2208.01067#page=5).
Retain infinitely many prime divisors with disjoint
projections and classes on one abelian translate contained
in the image, or with the same class. A repeated class
moves already. In the translate case the sum of any two
classes has infinitely many decompositions there, so the
sum of the two primes moves, since one divisor has only
finitely many subdivisors. Remove the fixed part and use
a pencil through the remaining simple member. Its points
have distinct projections since the original primes had
unchanged residue fields and disjoint projections.

For affine lines the [gonality theorem](E8_ALL_GONALITY.md)
immediately gives \(2d\ge7138\). For general paths use
[the ruled surface comparison](E6_ALL_PATH_PENCILS.md),
§§2–3. A line bound \(r\le n/3\) implies
\[
                          2d\ \ge\ m(r-r^2/n).
\]
Indeed compactify the extra parameter of \(h(y)+zu\)
with \(z\in\mathcal O(A)_y\), \(u\) a general fixed target
direction. On the resolved inverse surface the zero section
pullback is a nef curve \(C\) with \(C^2=nm\) and
\(C-mF\) numerically represented by an effective divisor
for \(F\) a ruling pullback. The cited construction
checks the normalized chart at the poles, including
multiple poles. Failure of the inequality extends the
pencil to moving class \(L\) with \(mF L\le CL<mr\)
by surface instability. It cannot factor through the
base since its general member on \(C\) has distinct
projections. Restriction to a general ruling gives the
contradiction. Substituting \(n\ge p_*\ge328320\) gives
the table. Substituting a sufficiently small constant
times \(D^7\) for \(r\) gives the growth bound in this case.

## 3. Transitive losses and common quotients

On a coset set of size \(n\), suppose all symmetric
projections of \(H\) are transitive and \(H\) does not
contain an independently supported alternating group in
some entry with \(p\) points. Any element moving a letter
in that entry moves at least \(n/8\) cosets. Here is the
argument of [the transitive comparison](E7_ALL_SPECIALIZATION.md),
§5, without the pair-flip module.

The pure three-cycles contained in \(H\) generate alternating
groups on the connected components of their triples.
Two triples sharing two letters generate the alternating
group on their union. With just one common letter, conjugate
one triple by the other to produce a two-letter overlap,
then adjoin successively. The components, including singletons,
have equal size at most \(p/2\) by transitivity. A pure
three-cycle thus fixes fewer than a quarter of all cosets,
by the proportion of its conjugacy class contained in \(H\).
Commute the given element with a pure transposition whose
pair it does not preserve. The result is a pure three-cycle
or a double transposition. In the latter case multiply by
a conjugate replacing one support letter by a new one to
get a three-cycle. Thus a three-cycle is a product of at
most four conjugates of the given element or its inverse,
which proves even the stronger moved proportion \(3/16\).

At each odd crossing in this entry the ramification
contribution on the cosets is therefore at least \(n/16\).
If all independent alternating groups are contained, a
proper unmarked subgroup kills a nonempty product of
signs. Use its quadratic quotient instead, giving ratio
\(1/2\) at the corresponding crossings. In either case
a relevant cover \(f\) has
\[
               \frac{\deg\operatorname{Ram} f}{2\deg f}
                         \ge 2\,626\,560m/32 .
\]
The finiteness result of Song–Tucker–Vojta in
[Faber et al., Theorem 4.3](https://websites.umich.edu/zieve/papers/preimage.pdf#page=11)
applies to points on smooth projective curves of unchanged
residue field and degree strictly below this ratio. This
is more than needed throughout the numerical ranges.

With the marking, a proper Weyl projection is handled
by the [marking comparison](E8_ALL_MARKING.md). When it
surjects, pass modulo the independent alternating groups
if these are contained. Commutators of lifts put the
whole derived Weyl group in the remaining subgroup.
The remaining quotient is elementary binary, since the
Weyl abelianization is generated by a reflection. A
nontrivial missing character must involve some inverse
sign by Weyl surjectivity. The Weyl sign is unramified
at the nonconical crossings, so the quadratic argument
applies without change.

## 4. Growth and the source of infinitely many losses

To get the correct exponent in §3, use the intersection
argument of [the E7 growth proof](E7_ALL_HEIGHT.md), §3.
For a single weight put \(D_\lambda=\max d_i(\lambda)\).
Choose two leaves avoiding a particular largest label.
The retained system is connected of rank six and the two
heights have sum \(\gg D_\lambda\). On the distinguished
critical prime \(K\), the [two-letter graph](E8_ALL_SIGN_DEGREE.md)
gives a divisorial place with those two letters of order
one and the six remaining letters independent in residue.
On the blowup of the two-letter origin, their ratio is
determined by the simple first-order Hessian equation.
The target has pole order the sum of the heights, and its
direction is the retained angular map up to change of
coordinates. Its residue degree over that projective
six-space is \(\gg D_\lambda^6\) by [angular growth](E6_ALL_GROWTH_REVIEW.md).
Use a proper model retaining this place and intersect
infinity with six general target hyperplanes. By the
projection formula
\[
     \deg(K\to B_\lambda)\,\deg B_\lambda\gg D_\lambda^7 .
\]
This estimate alone counts with multiplicities.
The [earlier asymptotic theorem](ALL_SUPPORT_SINGLE_FOLD.md)
supplies degree one off a fixed finite set. It uses an
actual lift of a nonconical first-layer fold on the
distinguished prime, by the [mixed-prime proof](E8_ALL_VERTEX.md),
the [simple vertex argument](WALL_EFFECTIVE.md) and
irreducibility on rays. A fold on an unrelated component
would not suffice. Lower the constant over the finite
exceptional set by positivity. The earliest distinguished
branch in any sign product survives, so §3 now gives
a lower bound \(\gg mD^7\) as claimed. This use of an
unspecified finite exceptional set is confined to the
growth estimate.

For an upper bound choose a weight of minimum label height
\(D\). On the one-inverse curve use \(u=\chi_{\rm Ad}(t)\).
This function is Weyl invariant and separates general
inverse points. Indeed descent to the target would force
it to be constant on the zero fiber by the local inverse
at the identity, as in [the gonality proof](E8_ALL_GONALITY.md).
At a nonidentity torus involution at least one root
has value \(-1\). Thus \(u\) varies there, and the full
symmetric group makes all its generic conjugates distinct.
This persists on general paths.

The degree of \(u\) is \(O(mD^7)\). Use eight homogeneous
basic invariants of E8 on the Cartan, also regarded as Lie
invariants by Chevalley restriction. The equations are
\[
     I_j(F_\lambda(t))=I_j(h(y)),\qquad u(t)=c
\]
with eight invariant equations and one last equation of
fixed torus degrees. On \((\mathbb P^1)^8\times Y\) the
first eight equations have torus degrees \(O(D)\) and
base degree \((\deg I_j)m\). One factor must supply the
base degree. The resulting intersection is \(O(mD^7)\).
Over the regular semisimple good open the markings give
isolated lifts of a general pencil fiber, so this bounds
the count even with additional components at infinity,
by deformation in the globally generated systems. For
ordered paths the redundant Weyl choices only enlarge
the count. This also proves the singleton Lie-line
upper bound used in the gonality proof.

Take infinitely many \(c\in k\) outside the finite
bad locus of this pencil and choose a closed point
in each fiber. Its residue field is the residue field
of its projection to \(Y\), since conjugates over that
projection have the same separating \(u\)-value. This
forces a fixed inverse and thus a proper Galois subgroup.
Infinitely many projected points occur by finiteness,
of degrees bounded by the pencil degree. Some one such
degree occurs infinitely often. This proves the upper
bound. The statement gives no lower bound for the
smallest individual exceptional degree.
