# Sharp monodromy thresholds on polynomial paths in F4

## 1. What the number means

Fix a nonempty finite list of distinct nonzero irreducible F4
representations. Choose a general complex polynomial target
\[
                  y(s)=y_0+s y_1+\cdots+s^m y_m,\qquad m\ge1.
\]
Here **general** depends on the list, the positive degree \(m\)
and the target space. A substitution means a nonconstant morphism
from a smooth complete connected complex curve to the parameter
line \(\mathbb P^1_s\). The question is how small the genus of
that curve can be if following the actual inverse points ceases
to realize all permutations.

On the ordered Cartan the group is \(P=\prod_i S_{N_i}\). On the
Lie algebra one can also keep the Weyl marking, which records
an ordering of the target up to the chosen Cartan frame, i.e.
the choices of an identification of the regular semisimple
centralizer with the reference torus by conjugation. The full
group there is \(P\times W(F_4)\).

**Theorem (project deduction).** The following are sharp lower
bounds for the genus of a substitution causing the indicated loss.

| Target and loss | First possible genus | Realization at equality |
|---|---:|---|
| Ordered Cartan, any permutation loss | \(96(2m-1)+1\) | A single inverse of \(V_{\omega_4}\) |
| Lie algebra, any loss including the marking | \(12m-2\) | A cubic marking field, of either length type |
| Lie algebra, loss of inverse permutations | \(192m-1\) | The sign double cover of \(V_{\omega_4}\) |

In the first and last rows the bound is attained precisely for
lists containing the minimal representation. The middle row
applies to every list. For the last row we prove slightly more.
Below that threshold the actual inverse group remains the full
product and is independent of whatever marking remains. At
equality the only way to violate this independence or lose
permutations is the stated sign substitution. The first loss
including the marking leaves **all** actual inverse permutations
intact. The three thresholds at \(m=1\) are 97, 10 and 191.

This is a geometric statement. There is no bound here on the
degree of the substituted rational functions. A small genus
is the controlling restriction. The proof uses the
[one-fold theorem](F4_SINGLE_FOLD_GUIDE.md),
[branch bound](F4_CLASSIFICATION_AUDIT.md), §22, and
[ordered genus calculation](F4_ORDERED_GENUS.md). It extends
the type of question in the earlier
[Lie-line work](GENERAL_LIE_LINE_SPECIALIZATION.md) to F4,
where there are two reflection lengths.

## 2. The group and the branch on a path

The full group on the Lie algebra before slicing follows by
pulling back to \(G/T\times\mathfrak t_{\rm rs}\) over the
regular semisimple locus. This connected marking cover has
group \(W\). Its inverse families are the ordered Cartan
families by [the marked restriction](F4_LIE_RIGIDITY.md).
Thus the kernel of marking already gives all of \(P\), and the
projection to \(W\) is surjective. This proves the product
claim because the two actions specify the joint permutation
faithfully.

The general affine line surjectivity argument of
[the line audit](F4_CLASSIFICATION_AUDIT.md), §21, works in
both vector spaces. For higher \(m\), take finitely many loops
giving generators on a good affine line. Small perturbations
of the polynomial coefficients, starting with the coefficients
of order \(>1\) zero, preserve those compact loops in the good
open and their permutations up to simultaneous conjugacy.
The image is constant up to conjugacy on the connected dense
open where all deleted hypersurfaces meet the path transversely
at distinct finite parameters with nonzero top coefficient.
Indeed the punctures move locally continuously without collision
and the loops transport with them. This open exists by generic
choice of the values and first derivatives at each parameter
and avoidance of codimension-two strata. Additional closed
bad sets can first be included in a deleted hypersurface.
This proves the full group on general paths.

Each ordered nonconical branch has degree \(\Delta_i\ge4N_i\).
Its reduced equation is Weyl invariant. Each simple reflection
acts by a scalar on the equation, and the scalar cannot be
\(-1\) since the branch does not contain its reflecting
hyperplane. By Chevalley restriction the invariant equation
extends to the Lie algebra with the same degree. It cuts the
corresponding branch with multiplicity one on the regular
semisimple locus, by the marked product description. It has
no other factor. Indeed the connected adjoint group fixes each
irreducible factor up to a character, necessarily trivial,
and restriction is injective on invariant polynomials.
Consequently each representation contributes \(m\Delta_i\)
distinct branch parameters on a general path in either
space. Each meridian is a transposition supported just in its
own factor. These parameters are away from
the Weyl discriminant and other bad divisors. Other inertia
is possible and cannot be subtracted in a lower bound.

For both cases take a subgroup \(H\) of the path group,
its coset degree \(n\) and the genus \(g\) of its smooth
complete coset curve. As in [the ordered argument](F4_ORDERED_GENUS.md),
§5, a substitution with induced group \(H\) has function field
containing the corresponding intermediate field, up to conjugacy.
Thus for \(g>1\) a minimum on coset curves is also a minimum
among substitutions, with equality requiring degree one to
the corresponding curve.

## 3. The two cubic marking fields

The products of the squared positive long and short roots
on the Cartan separately give invariant polynomials of degree
24. They yield distinct reduced irreducible discriminants
in the Lie algebra. In fact the orbit is transitive within
each length, and an invariant equation has even vanishing
order along each reflecting hyperplane by reflection. Thus
there is no proper factorization in the invariant ring, and
the connected-group argument above rules out additional factors.

Along each discriminant the inertia of the marking is the
corresponding reflection. For a local check take a point on
just one root hyperplane in the Cartan and add in its rank-one
centralizer a regular nilpotent in the \(\mathfrak{sl}_2\)
factor. Vary this factor by the matrices
\(\left(\begin{smallmatrix}0&1\\t&0\end{smallmatrix}\right)\).
The two diagonalizations use \(\pm\sqrt t\), interchanged by
the reflection. All other root factors remain units, so the
path is transverse there. This local monodromy describes a
meridian of the irreducible discriminant. At infinity the
leading Lie coefficient is regular semisimple and scaling
by the parameter's \(m\)-th power does not change the centralizer.
Thus the marking is unramified there. It has \(24m\) finite
reflections of each length.

For \(U<W\) of index \(n\), let \(r\) be the total number of
reflections in \(U\). The fixed fraction for each reflection
is the fraction of its 12-element conjugacy class in \(U\).
Riemann–Hurwitz therefore gives
\[
                       2g-2=n\big(m(24-r)-2\big).           \tag{1}
\]
At index two a whole class is absent, so \(r\le12\).
In general \(r\le16\), and at equality the 16 reflections
already generate an index-three subgroup. These last claims
have two checks. The roots of reflections present form a proper
reflection subsystem. In rank at most four the finite reduced
crystallographic list with these lengths gives at most 16
positive roots, equality only in B4 or C4. Such a system
contains all twelve lines of one length and four of the other,
and its Weyl group has order \(2^4 4!=384\). Independently
[the exact checker](tools/check_f4_ordered_genus.py) enumerates
all subsets of the 24 reflection lines closed under their
own reflections. It finds 637 subsets including the empty
and full sets, with six proper maximizers in total.

To see the two conjugacy types explicitly, the long reflections
generate the normal even signed permutation group \(W(D_4)\).
The short lines split into three packets of four mutually
orthogonal lines, the four coordinate axes and the two parity
classes of half-sums up to sign. Orthogonality characterizes
the packets. The action on them is transitive, and changing
one coordinate sign swaps the parity classes. Its image is
\(S_3\) and its kernel is \(W(D_4)\) by order. Taking the
stabilizer of a packet gives the index-three group with all
long reflections and four short reflections. Interchanging
lengths by the symmetry of the unoriented Coxeter diagram
gives the other class. The two cannot be conjugate since
conjugation preserves lengths. Their fixed fields give the
two types of cubic marking substitutions. Formula (1)
at \(n=3,r=16\) gives \(g=12m-2\). Index two gives at least
\(12m-1\), and \(n\ge4\) gives strictly more than \(12m-2\).

## 4. How many minimal inverses does a reflection move?

Write \(N=96\) for \(V_{\omega_4}\). Its
[torus map](F4_MINIMAL_DEGREE.md) is finite and has no
proper face singularity. At a general point of a Cartan root
hyperplane the ordered inverse is étale, since the single
branch is nonconical. On passing to a Lie meridian of that
root length, descent from a marked disc identifies the action
on this fiber with the reflection on the 96 points. Indeed
on the marked double disc the inverse family extends étale
in the angular frame and is trivial there. The deck
identification over the puncture is the Weyl action on the
central fiber by continuation. The torus factor in a choice
of diagonalizer acts trivially on the solutions.

For the reflection \(s_\alpha\) its fixed torus is
\(\ker\alpha\), connected since every root is primitive
and the coroot pairings with weights include one. Fixed
inverses are exactly the inverses of the restricted gradient
to this torus. The projected target is the dual of its Lie
algebra, identified with the fixed hyperplane. The restricted
Newton polytope is the projection of the short-root polytope
\(P_0\) in the lattice \(Q/\mathbb Z\alpha\). Its proper
faces are nondegenerate. Indeed lift their exposing normals
to covectors killing \(\alpha\), hence reflection invariant.
At a fixed torus point the ambient face gradient is reflection
invariant too. If the projected gradient vanishes, the
ambient one vanishes. This would give a singular proper face
of \(P_0\). Thus [the volume formula](FACE_NONDEGENERACY_CLASSIFICATION.md)
applies in dimension three.

Each facet of \(P_0\) has height one and normalized volume four
by symmetry and the total 96. Its primitive normals are
\(\pm e_i\pm e_j\), \(i<j\). The projected normalized volume
is four times the sum of \(\langle\alpha,e\rangle\) over
facet normals \(e\) pairing positively. Indeed the upper
facets project with disjoint interiors covering the shadow
up to lower dimensions, and the projection on each has
lattice index \(|\langle\alpha,e\rangle|\) by primitivity.
For a short root \(e_1\) there are six unit contributions.
For a long root \(e_1+e_2\) there are eight unit contributions
and one contribution two. Therefore

| Reflection | Fixed inverse points | Transpositions in its action |
|---|---:|---:|
| Short | 24 | 36 |
| Long | 40 | 28 |

A second exact calculation projects along the two simple
roots and triangulates both three-dimensional convex hulls
in their actual lattices in [the checker](tools/check_f4_ordered_genus.py).
Both actions are even. No other finite divisors enter for
the minimal inverse beyond these discriminants and the
nonconical branch, by finiteness on the torus and the marked
description over regular semisimple targets. At infinity,
a general leading target is regular semisimple with trivial
local marking. The height-one facet calculation in
[the ordered proof](F4_ORDERED_GENUS.md), §5, supplies
unramified lifts for all sheets there. In fact the finite
projective toric map is étale over a general point of
infinity, so replacing the simple pole by a pole of order
\(m\) does not create inertia.

The minimal nonconical branch has degree 384. Hence on the
Lie path the genus of the one-point field and that of its
sign are
\[
     1-96+\tfrac m2\big(384+24(36+28)\big)=960m-95,
            \qquad 1-2+\tfrac{384m}2=192m-1 .
\]
On the ordered path there are no reflection contributions.
The one-point genus there is \(192m-95\) and the sign genus
again \(192m-1\).

## 5. Excluding every earlier loss

All nonminimal degrees are at least 192. Here is a short
verification independent of the stronger degree comparison.
In [the degree estimate](F4_ORDERED_GENUS.md), §2, the two
end rays already meet this bound, excluding \(\omega_4\).
The only other positive weights with \(a_1+a_4<8\) are
\(\omega_2,\omega_3,\omega_1+\omega_4\). The first two
have degrees 4992 and 1128 by [the independent calculation](F4_FUNDAMENTAL_AUDIT.md).
For the last, each end omission gives exactly the angular
character of the retained end weight up to monomial, hence
\(b_e\ge4\) on both orbits. This suffices.

Consider either ambient group and suppose \(P\not\subseteq H\)
with \(P\) the product of the pure inverse factors. If some
pure \(A_N\) is missing, the clique argument of
[the ordered proof](F4_ORDERED_GENUS.md), §4, applies with
the extra Weyl factor left untouched. In its notation \(n\ge N\)
and \(1-f\ge2/N\) since the largest clique has size at most
\(N-1\). Thus
\[
         2g-2\ge n\big(m\Delta(1-f)/2-2\big)\ge n(4m-2).
\]
This is enough for nonminimal weights. For the minimal
one, if a clique has size 95 the coset curve dominates the
one-point curve just computed. Otherwise
\(1-f\ge4(96-2)/(96\cdot95)\). Already with \(n=96\)
the bound gives \(2g-2\ge 768m(94/95)-192>384m-4\).
This also proves uniqueness of the ordered minimum up to
conjugacy of the chosen sheet.

Finally suppose all the pure alternating groups lie in \(H\).
After quotienting by those groups, pure signs are central.
At least one is missing from \(H\), and as a central element
it fixes no coset. Its \(m\Delta_i\) transpositions contribute
index \(n/2\) each. Consequently
\[
                   2g-2\ge n(m\Delta_i/2-2)\ge384m-4.
\]
Equality requires \(n=2\) and only the minimal inverse sign
among the pure signs, since any other entry has larger degree.
A quadratic character can also contain a Weyl character,
but any nontrivial one changes sign on an entire reflection
class. Both such classes have even action on the minimal
inverses. A twist would add branch points, contradicting
equality. Thus the sole equality case here is pure minimal
sign. If \(P\subseteq H\), only the marking quotient remains,
settled in §3. This proves every entry of the table and the
independence assertion.

These proofs use the whole group before restriction, Chevalley
restriction, the elementary rank-one slice, the transposition
calculation, and Riemann–Hurwitz. The bounds above are sharp uniformly over lists. The next
calculation gives the corresponding test for each list.

## 6. Exact first loss for a specified list

We now allow any specified list, including one without the
minimal representation. This deduction extends
[the ordered-line calculation](F4_ORDERED_GENUS.md), §§3–4.
For each entry \(i\) and the chosen path type define

* \(g_i\) from adjoining one actual inverse,
* \(h_i\) from the sign of that permutation action,
* on the Lie path only, \(h_i^*\) from the sign multiplied by
  the unique Weyl character cancelling the two reflection
  signs of the action. The character is allowed to be trivial.

The last definition uses the abelianization of \(W(F_4)\),
of order four with independent signs on each length. This
follows directly from the Coxeter presentation. A single
reflection-class value here means the sign of the **whole**
inverse permutation at one general meridian of the corresponding
Lie discriminant. It is constant by conjugacy. In particular it
cannot be read off merely from the reflection in the marking.

The exact minimum for loss of actual permutations alone, on
either path, is
\[
                           \min_i\{g_i,h_i\}.
\]
For loss of the full inverse product **or** its independence
from the surviving Lie marking the exact minimum is
\[
                           \min_i\{g_i,h_i^*\}.
\]
Only the indicated fields attaining a minimum realize it,
up to conjugacy. If a nontrivial twist wins, its field can
destroy independence without reducing the projection to the
inverse factors. This is why the two questions are distinguished.
For \(\omega_3+\omega_4\), [the explicit calculation](F4_SHORT_PRODUCT_INERTIA.md)
gives both odd reflection signs. On a general Lie line the
independence threshold is 3167 and the actual permutation
threshold is 3191.

### Numerical inputs

For a single entry let \(R_f\) be the total permutation index
over all finite divisors other than the nonconical branch on
a general line of the specified type, and \(c_f\) the number
of their odd meridians. Use \(c_f^*\) after twisting for the
Lie path. Let \(\sigma_\infty\) be ordinary line inertia at
infinity and put \(R_\infty(m)=\operatorname{ind}(\sigma_\infty^m)\).
Then
\[
 \begin{split}
      2g_i-2 &=m(\Delta_i+R_f)+R_\infty(m)-2N_i,\\
      2h_i-2 &=m(\Delta_i+c_f)-4,\\
      2h_i^*-2 &=m(\Delta_i+c_f^*)-4 .
 \end{split}                                                   \tag{2}
\]
Here all finite hypersurfaces meet the path transversely
with \(m\) times their ordinary line counts. At infinity
the leading point of the projectivized path is general and
the transverse parameter has order \(m\). In the Lie case
divide the target by its leading power of \(s\), choose a
holomorphic diagonalization near its regular semisimple limit
and multiply back. This identifies the local comparison
with the ordered Cartan at a general point of infinity.
Thus \(R_\infty(m)\) is the same on the two types of path.
From the normalized graph of
[the boundary calculation](F4_CLASSIFICATION_AUDIT.md), §22,
it is the sum of
\((e_D-\gcd(e_D,m))m_D\) over primes visible over infinity.

For completeness the other inputs need only finitely many
local permutations. On the ordered line use the hyperplanes
of [the ordered computation](F4_ORDERED_GENUS.md), §3.
In the Lie algebra the nonroot escape hyperplanes descend
orbit by orbit. The product of their distinct linear forms
within one orbit is invariant, since otherwise a reflection
acting by \(-1\) would force a root factor. Its invariant
extension has degree equal to the number in that orbit and
is irreducible by transitivity and Chevalley restriction.
Its meridian is identified with the ordered one on the
regular semisimple open. For each of the two root orbits
use instead the corresponding Lie discriminant, with 24
general line intersections each. For example, take a general
point \(x\) of the Cartan hyperplane and set
\(y=x+\sqrt{t}\,\alpha^\vee\) on the transverse marked disc.
Continue the ordered inverses by a half-turn in \(\sqrt t\)
and identify endpoints by the reflection. This gives the
permutation by the rank-one slice of §3, including inverses
escaping on the marked disc. It can equivalently be computed
from the Puiseux solutions over the generic wall point, by
the action of the local inertia generator in \(t\), taking
\(\sqrt{t}\) to \(-\sqrt{t}\), followed by the reflection. Only for the étale ordered problem is a count of
fixed points on the center fiber alone justified.

There is also a direct cycle formula for this last calculation.
Let \(f_\alpha\) be the degree of the restriction to the fixed
torus \(\ker\alpha\), mapping to the fixed Cartan hyperplane.
This restricted gradient is dominant by its derivative at the
identity. Use all visible boundary primes \(D\) of the ordered
graph above that hyperplane, and the notation of §22 of
[the boundary proof](F4_CLASSIFICATION_AUDIT.md).
Then the index of the Lie meridian is
\[
             \boxed{\frac{N_i-f_\alpha+
                          \sum_D(e_D-1)m_D}{2}} .             \tag{3}
\]
In fact \(N_i-\sum_D e_Dm_D\) ordered sheets extend étale in
the torus at the generic hyperplane point, \(f_\alpha\) of
them fixed, the others paired by reflection. On the remaining
sheets the square of the Lie generator is the ordered inertia.
The meridian permutes its cycles by reflection on their limiting
centers in the normalized graph. This follows by lifting the
half-turn, then identifying the two ends by the Weyl action
on the graph. Every boundary center here has nonzero valuation
parallel to the root normal by the residue identity. Reflection
reverses it, so the center is changed. Thus cycles of length
\(e_D\) pair into cycles of length \(2e_D\), contributing
\(\frac12\sum_D(2e_D-1)m_D\) to the index. Adding the
interior contribution gives (3). One may compute \(f_\alpha\)
by the same finite generic-algebra method as \(N_i\), now
in rank three. No assumption of maximal projected volume
is needed.

These prescriptions give
\[
    c_f^*\le c_f\le\Delta_i-4N_i+48 .                          \tag{4}
\]
For nonroot hyperplanes use the positive correction of §22
for each hyperplane with odd inertia. There are at most
48 further line values from the Lie discriminants. The
ordered bound works even without that allowance. All these
odd counts are multiples of 12, by the hyperplane orbits,
so the infinity sign on a line is even. It remains even
on a degree-\(m\) path. This justifies the absence of an
infinity term in the last two formulas of (2).

In fact \(R_f\) and \(R_\infty(m)\) are multiples of 24,
by summing the graph terms over boundary orbits and, in
the Lie case, replacing the root contributions by multiples
of 24. Thus \(g_i\equiv1\bmod12\) and both sign tests give
genus \(-1\bmod6\). A one-point genus and a sign genus
cannot tie.

### Why the formulas exhaust the possibilities

For loss of actual permutations only, take cosets in \(P\).
For the independence question take cosets in \(P\times W\)
with \(P\not\subseteq H\). In both cases we can use for
comparison the upper bound
\[
                  2h_i-2\le m(2\Delta_i-4N_i+48)-4 .
\]
If the intersection with a pure factor misses its alternating
group, repeat [the clique proof](F4_ORDERED_GENUS.md), §4.
A clique of size \(N-1\) forces factorization through the
one-point field, where \(N=N_i\). For sizes from 3 to \(N-2\)
the lower bound for \(2g-2\) becomes
\(4m\Delta_i(N-2)/(N-1)-4N\), strictly above this comparison
since \(N\ge96\), \(m\ge1\), \(\Delta_i\ge4N\). For sizes at
most two the lower bound \(Nm\Delta_i(N-2)/(2(N-1))-2N\)
is stronger still.

Otherwise a missing pure sign acts freely on cosets. Their
number \(n\) is even. For \(n\ge4\) the earlier bound gives
\(2g-2\ge 2m\Delta_i-8>2h_i-2\). At index two a product of
two or more inverse signs contributes at least
\(2m\min\Delta_i\) to ramification, taking the minimum over
those signs. This too loses by (4), even with a Weyl twist.
Only one sign remains. With the marking present, minimizing
the genus cancels exactly the odd reflection classes and
changes nothing elsewhere, since the only branching of the
marking is at the two reflection divisors. This proves the
claimed list tests and their equality cases.
