# Loss of independence before loss of inverse permutations in F4

The two Lie questions in [the path theorem](F4_PATH_GENUS.md),
§6, really have different answers. This is a project deduction
for the irreducible of highest weight
\[
                           \lambda=\omega_3+\omega_4 .
\]
We use the simply connected complex F4 and a general affine line.
On the ordered Cartan its inverse action first decreases at
genus **2617**. On the Lie algebra the threshold for loss of
independence from the surviving Weyl marking is **3167**, and
the threshold for an actual permutation loss is **3191**.
At genus 3167 one can force the sign of the inverse permutation
to agree with the sign of the Weyl marking while keeping each
projection surjective. The smaller genus 10 concerns a loss
confined to the marking itself.

## 1. Counting with the actual lattice

By the [binomial character identity](BINOMIAL_CHARACTER_CLASSIFICATION.md)
in its singular second family, \(\lambda\) is half the sum of
positive short roots, and
\[
  \Phi=t^\lambda\prod_{\beta>0,\ {\rm short}}(1+t^{-\beta}) .
\]
Indeed \(\lambda+\rho\) is the half-sum for the coroot system,
in the metric where long roots have square length two.
Use [the arrangement degree and ramification theorem](RHO_ESCAPE_AND_DEGREE.md)
on the actual lattice and on its projections along a long or
short root. The latter give the two fixed-torus counts of
[the path proof](F4_PATH_GENUS.md), formula (3).
All three products are centered and full dimensional,
and projection only introduces repeated factors or nonzero
constants. In particular, one must retain the **multiplicities**
when computing the heights. The projected target is identified
using the invariant metric. The same character can be viewed
on its D4 short-root subsystem for this calculation.

Here are the detailed lattice inputs. Each row describes a
collection of oriented facet normals \(\nu\). For each normal
write \(h=\sum_\beta |\langle\beta,\nu\rangle|/2\).
An entry \(b:u\) means that at the angular vertices with
\(b\) vanishing factors, the sum of the absolute Möbius numbers
is \(u\). The chamber count per normal is the sum of the
\(u\)'s. Each row contributes the number of normals times
\(h\) times this chamber count.

| Torus | Normals | Height | Angular contributions | Degree contribution |
|---|---:|---:|---|---:|
| Original, long normal | 24 | 3 | \(3:4,\ 4:9\) | 936 |
| Original, short direction | 24 | 5 | \(3:1\) | 120 |
| Fixed by a long reflection | 12 | 5 | \(3:1\) | 60 |
| | 8 | 6 | \(2:3\) | 144 |
| | 6 | 3 | \(4:5\) | 90 |
| Fixed by a short reflection | 12 | 3 | \(3:2,\ 4:1\) | 108 |
| | 6 | 5 | \(2:1\) | 30 |

The [integer calculation](tools/check_f4_path_product.py)
first converts the twelve short root lines to the simple-root
basis, picking a positive representative. For reflection
restriction delete the coordinate of a simple root of the
required length. This is an integral quotient basis since
the simple roots form a basis of the full character lattice.
For rank \(r=3,4\) take all independent \((r-1)\)-tuples
and both signs of their primitive cross products to obtain
all facet normals. This exhausts the facets since a face of
a zonotope is a translate of the sum of the segments parallel
to it.

For reproducibility, the angular vertices have equations
\(\langle\beta,x\rangle=1/2\bmod1\). For an independent
tuple let \(q\) be the gcd of its maximal minors. By integral
diagonal reduction every solution modulo the free radial
circle has a representative with denominator dividing \(2q\).
Equivalently choose coordinates adapted to the primitive normal
and apply the adjugate to the square system in the remaining
coordinates. Take the least common multiple \(D\) of those
denominators. Enumerating all \(D\)-torsion points thus sees
each angular vertex exactly \(D\) times, by the primitive
radial circle. At a vertex, summing \((-1)^{|J|-r+1}\)
over spanning subsets of its incident forms gives the
absolute Möbius number. Copies of a form can be omitted
in this sum by inclusion-exclusion, and must be counted
in \(b\). This explains both termination and the finite
calculation's implication.

The degrees are therefore
\[
          N=1056,\qquad f_{\rm long}=294,\qquad f_{\rm short}=138.
\]
The [direct angular calculation](F4_SHORT_PRODUCT_DEGREE.md)
obtains the first degree by a separate method. The single-fold
result identifies the reduced nonconical branch degree with
the actual interior ramification count \(6N=6336\) of the
arrangement theorem.

## 2. Escape cycles and Lie inertia

For an oriented normal of height \(h\), the contribution \(b:u\)
gives \(u\gcd(h,b-1)\) cycles of length \(h/\gcd(h,b-1)\)
at the finite escape wall. At infinity it gives \(u\) cycles
of length \(h\). The original torus therefore has 13 length-three
cycles per long oriented facet at infinity, and one length-five
cycle per short direction. The infinity index is 720.
At a long wall **per orientation** there are four cycles
of length three and 27 fixed escaping sheets. At a short
wall there is one cycle of length five per orientation.
There are twelve walls of each length with two orientations
each. Their total ordered index is \(12(16+8)=288\), and
all their permutations are even.

On the Lie algebra oppositely oriented equal-length cycles
join in pairs upon passing once round the discriminant.
Using [the half-turn formula](F4_PATH_GENUS.md), §6, gives

| Lie meridian | Fixed interior sheets | Interior swaps | Paired escape cycles | Index |
|---|---:|---:|---|---:|
| Long | 294 | 342 | \(2^{27}6^4\) | 389 |
| Short | 138 | 454 | \(10^1\) | 463 |

Indeed \(1056-2(39)=978\) sheets extend in the torus at the
long wall, and \(1056-2(5)=1046\) at the short wall. Both
Lie permutations are **odd**. Omitting the fixed escaping
sheets at the long wall would give a wrong calculation.

## 3. The four relevant curves

Every number in the following computation refers to smooth
complete normalizations, so ramification at infinity is included.
On the ordered path the one-point and sign genera are
\[
       1-1056+(6336+288+720)/2=2617,\qquad
                                      6336/2-1=3167 .
\]
On the Lie path the one-point genus is
\[
        1-1056+\big(6336+24(389+463)+720\big)/2=12697 .
\]
There are 24 transverse intersections with each of the two
Lie discriminants. The inverse sign genus is
\((6336+48)/2-1=3191\). Multiplying by the determinant
character of the Weyl group cancels exactly the 48 reflection
branches. Its double cover therefore has genus 3167.
The minimum assertions follow from the subgroup exclusions
in [the list theorem](F4_PATH_GENUS.md), §6, with \(m=1\).

Concretely let \(B(s)\) cut out the reduced nonconical branch
on the Lie line and let \(D_L(s),D_S(s)\) cut out the long and
short Lie discriminants. Up to nonzero constants the three
quadratic fields of interest are obtained by adjoining
\[
        \sqrt{B D_L D_S},\qquad
        \sqrt{D_L D_S},\qquad
        \sqrt B ,
\]
respectively for inverse sign, Weyl determinant, and their
product. This follows from the branch sets since a rational
function of even order everywhere on the complex projective
line is a square. Over the last field the joint group is
\[
    \{(\sigma,w)\in S_{1056}\times W(F_4):
                          \operatorname{sgn}(\sigma)=\det w\}.
\]
It projects onto each full factor. Thus no inverse permutations
are lost at this first failure of independence.

## 4. The minimizing field changes with the path degree

The same data illustrate why one should keep both tests even
for **ordered** targets. Let the target now be a general
polynomial path of degree \(m\ge1\). Put
\[
  I_m=24\big(13(3-\gcd(3,m))+(5-\gcd(5,m))\big).
\]
At infinity raising the cycles to the \(m\)-th power gives
index \(I_m\). The finite branch counts each multiply by \(m\).
Thus the ordered one-point and sign genera are
\[
             3312m-1055+I_m/2,\qquad 3168m-1 .
\]
Their difference \(144m-1054+I_m/2\) is negative for
\(m=1,\dots,6\) and positive for all \(m\ge7\).
Indeed it is negative through \(m=4\) by \(I_m\le720\),
then equals \(-22,-142,314\) at \(m=5,6,7\), and for
\(m\ge8\) even \(I_m=0\) gives a positive lower bound.
Hence the first possible ordered permutation loss is by
adjoining a single inverse through path degree six, then by
taking the sign double cover at every higher degree.

The Lie one-point genus is \(13392m-1055+I_m/2\). The
inverse sign genus is \(3192m-1\), and the sign multiplied
by the marking determinant gives \(3168m-1\).
Consequently for every \(m\) there is a gap of \(24m\)
in the first possible genera of the two kinds of Lie loss.
The group at the smaller genus is the same sign relation
as in §3.

## 5. A uniform sign rule for both binomial families

The sign relation above belongs to an infinite family.
Consider every nonzero irreducible F4 weight with shifted
Dynkin labels
\[
        (l,l,z,z),\qquad l\ge1,\qquad z=l\ \text{or}\ 2l .
\]
By the [binomial classification](BINOMIAL_CHARACTER_CLASSIFICATION.md)
these have, up to monomial translation, a root string of
length \(l\) on each positive long root and length \(z\)
on each positive short root. The row \(l=1,z=2\) is the
example in §§1–4. A string of length one is absent.

**Theorem.** The two Lie reflection meridians are both odd
if \(z\) is even, and both even otherwise. All finite ordered
escape meridians have even sign. Consequently for a general
polynomial path of degree \(m\), writing \(N\) for the generic
degree, the ordered sign genus and the Lie sign genus after
cancelling the reflection character are both \(3mN-1\).
The untwisted Lie sign genus is
\[
                   3mN-1+24m\,1_{\{2\mid z\}} .
\]
This compares the sign fields. For first losses one must
also compare the one-point genera as in the path theorem.

### Reduction to elements of order dividing two

Use the arrangement formula of §1. The inverse gradient
is self-dual under inversion in the sense \(F(t^{-1})=-F(t)\).
Every ordered escape hyperplane has identical contributions
from its two opposite normal directions. Thus its permutation
is even. This includes all nonroot contributions to the
Lie sign. For the reflection in a root \(\alpha\) let \(R_H\)
be the ordered permutation index over its hyperplane,
including both orientations, and \(f_\alpha\) the degree on
the fixed torus. By [the cycle formula](F4_PATH_GENUS.md),
§6, and \(24\mid N\),
\[
 \operatorname{ind}_{\rm Lie}(\alpha)
             \equiv f_\alpha/2 + R_H/2\pmod 2 .
\]
Both halves are integers, for \(f_\alpha\) by the opposite
facets of its projected product.

A string of length \(k\) is a product of the factors for
nonidentity \(k\)-th roots of unity. Inversion therefore
preserves every angular arrangement. On the compact real
angular torus the only fixed points have coordinates in
\(\{1,-1\}\) in an integral basis. At these points the
string contributes exactly one vanishing factor if \(k\)
is even and the corresponding root has value \(-1\), and
none otherwise. This holds also after projection. The
height parity in any fixed normal is determined by the
two ordinary label parities. Indeed
\[
 h=(l-1)\tfrac12\sum_{\beta\ {\rm long},+}|\beta(\nu)|
      +(z-1)\tfrac12\sum_{\beta\ {\rm short},+}|\beta(\nu)| .
\]
Both half sums are integral since each separate half sum of
positive roots is a weight, hence in \(Q\) for F4. The same
holds for projected products by lifting their normals.
As long as the present root directions are unchanged, their
facet normals are unchanged. We must distinguish \(l=1\)
from larger odd \(l\) because of the absent long directions.

For \(f_\alpha/2\), take one facet per opposite pair on the
projected three-torus. Only odd heights matter. The parity of
its chamber count equals the parity of the number of fixed
points in the complement of the angular arrangement.
Indeed the noninvariant chambers are paired. Each invariant
chamber lifts to a bounded convex chamber preserved by a
lift of inversion \(x\mapsto a-x\). It has the unique
fixed point \(a/2\) inside, by convexity, and the chamber
projects injectively. Conversely a fixed point in the
complement belongs to such a chamber. The same parity can
also be computed by retaining only fixed vertices in the
Möbius sum of §1.

For \(R_H/2\) take just the orientation of the simple coroot.
Both lengths occur as end-normal orbits. Each vertex gives
\(\mu(h-\gcd(h,b-1))\). Nonfixed vertices cancel modulo
two. Only even \(h\) and even \(b\) can give an odd contribution.
Thus this too is a finite calculation with the same parity
data and the angular lattice of the original four-torus.

### Exhaustive calculation

The [integer check](tools/check_f4_binomial_sign.py) uses
the simple-root basis in §1. Its representatives are lengths
minus one, reduced to 1 for odd values and 2 for positive
even values, retaining zero separately. In the fixed degree
calculation project by deleting simple coordinate 1 or 3.
Enumerate the unoriented primitive cross products of pairs
of independent projected roots. For each odd-height normal
test the eight integral signs and divide by two for radial
translation. This division is exact since the normal is
primitive. For the wall index, the simple coroot rows
\((2,-1,0,0),(0,-2,2,-1)\) each have a unit entry. Set
that sign coordinate to the identity to count the eight
angular points once. Compute the local Möbius numbers by
the spanning-subset sum in §1.

| Parities and support | Long \(f/2\) | Long \(R_H/2\) | Short \(f/2\) | Short \(R_H/2\) |
|---|---:|---:|---:|---:|
| \(l,z\) odd, both strings present | 0 | 0 | 0 | 0 |
| \(l=1,z=2\) | 1 | 0 | 1 | 0 |
| \(l>1\) odd, \(z\) even | 1 | 0 | 1 | 0 |
| \(l,z\) even | 0 | 1 | 1 | 0 |

For the last row the numbers of fixed complementary points
summed over the odd projected heights are 22 and 19.
On the long wall the surviving vertices have
\(3\) copies of \((b,\mu)=(4,3)\) and \(4\) of \((6,7)\),
with sum 37. The short height is odd. The computation
checks the projected parities twice, via the chamber
involution and via local intersections. In particular it
is a calculation for all lengths by a parity reduction,
not extrapolation from a bounded sample.

This proves the sign rule. The reduced nonconical degree
is \(6N\) throughout by the arrangement ramification count
and the [single-fold theorem](F4_SINGLE_FOLD_GUIDE.md).
Its meridians are odd. The two reflection classes together
contribute either 0 or \(48m\) odd line parameters, with
no odd sign at infinity by parity. Riemann–Hurwitz gives
the genus formulas.

### A second check for the projected parities

The projected rank-three root symmetry group acts by all signed
permutations in the corresponding vector frame. Every orbit
of unoriented normals except the coordinate axes has even
size. In fact for \(k\ge2\) nonzero coordinates there are
\(2^{k-1}\) sign choices for each placement of absolute values.
Only the three unoriented axes need be examined modulo two.

For a long reflection take \(\alpha=e_1-e_2\) and the axis
normal \(e_1+e_2\) of height \(a_1=5(l-1)+3(z-1)\).
In the perpendicular lattice after projection use the
basis \(b=e_3,\ c=(e_1+e_2+e_3+e_4)/2-e_2\).
These generate because the representative vectors satisfy
\(x_1+x_2=0\), and one can change the first coordinate
by an integer using \(\alpha\). The short directions include
\(b,c\). For a short reflection take \(\alpha=e_1\), with
axis normal \(2e_2\) of height \(a_4=6(l-1)+5(z-1)\).
Here the analogous basis consists of \(e_3,e_4\), both short.
All these normals are primitive. Thus if \(z\) is even,
only the identity among the four angular signs survives
in each axis complement. If \(z\) is odd then both strings
have odd length and all signs survive. This proves the
projected entries in the table without any facet enumeration.

For the only nonzero wall parity, \(l,z\) even on the long
wall, the angular C3 coordinates of the direct degree proof
give another check. The four all-zero-cosine classes in
that proof acquire three additional incident axial lines,
one per coordinate. The six resulting tangent hyperplanes
have six ordinary double and three triple lines of intersection,
so \(\mu=1-6+6+2\cdot3=7\). The three mixed pin classes
acquire no additional factors at those signs and have
\(\mu=3\). They exhaust the seven nonidentity angular signs.
The sum is odd, in agreement with the table.
