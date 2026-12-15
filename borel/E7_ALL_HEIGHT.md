# How far the generic inverse group persists as the labels grow

## 1. A specialization question measured by highest weight

Use the split number-field setting of
[the E7 path theorem](E7_ALL_SPECIALIZATION.md), with a fixed
nonempty finite list of distinct nonzero highest weights.
For each write \(D_\lambda=\max_i d_i\), and take
\(D=\min_\lambda D_\lambda\) for the list. Let \(a(h)\) be the
**least** positive integer \(a\) such that infinitely many
closed parameters of degree \(a\) have less than the predicted
Galois group on the actual inverses. Count parameters on the
common finite étale open. The Weyl marking is forgotten.

The result in these notes is an order-of-growth formula on
general paths in either the ordered Cartan or the Lie algebra:
\[
                          a(h)\asymp m D^6 .                    \tag{1}
\]
The two implied positive constants depend only on the type.
The open of paths can depend on the list and the linear
system. In terms of the smallest packet count \(p_*\) this is
\(m p_*^{6/7}\), up to constants, by [degree growth](E6_ALL_GROWTH.md)
and its [second proof](E6_ALL_GROWTH_REVIEW.md). This is a
project deduction. The lower bound uses both the
[subset gonality estimate](E7_ALL_PENCIL_GROWTH.md) and
the earlier [large-weight single-fold theorem](ALL_SUPPORT_SINGLE_FOLD.md).
We isolate the use of the latter below. It has an unspecified
finite exceptional set. The all-weight group classification
and the explicit bounds in [the path theorem](E7_ALL_SPECIALIZATION.md)
do not use that asymptotic assertion.

In particular (1) does not assert that the smallest *isolated*
exception has large degree. Nor does it prescribe which of
many representations will lose permutations first at a
particular parameter.

## 2. A specialization of lines in the reverse direction

For any subset size in one entry, the geometric gonality of
the subset curve over a general Lie line is at least its
gonality over a general ordered Cartan line. This transfers
**all** ordered line lower bounds here. The assertion concerns
the inverse packets themselves, without imposing a condition on
the marking. We explain the transfer independently of the Lie
differential used in the path theorem.

Over an algebraically closed characteristic-zero coefficient
field take general \(x_0,x_1\) on the Cartan and independently
general \(g_0,g_1\) in the Lie algebra. Consider
\[
          x_0+s x_1+t(g_0+s g_1)
\]
as a Lie line in \(s\), with valued constants in the algebraic
closure of the Laurent series field in \(t\). At the Gauss
valuation in \(s\) the reduction of the generic target is
regular semisimple. On the regular semisimple locus, after
choosing a Cartan marking, the finite étale inverse cover
over a good ordered open is literally the torus inverse
cover by conjugation, and descends by Weyl transport. We
may intersect the good ordered open with its Weyl translates.
Thus there is a finite étale neighborhood of the generic
specialized parameter for the unmarked subset cover. Its
reduction is a **field** of the full subset degree by ordered
line monodromy. In the extension to the Lie subset field we
therefore have a valuation with precisely that residue field.
For example one can pass to the henselization and use the
finite étale correspondence, or normalize the local chart
over the Gauss discrete valuation ring first, then extend
the constants. Geometric connectedness of the residue cover
preserves the full residue degree under the latter extension.

A pencil of degree \(b\) on the generic Lie line curve
induces a pencil of degree at most \(b\) in that residue
field. For an elementary verification, descend its defining
function \(u\) to a finite complete constant extension, taking
algebraically closed residue constants. The valuation is
unramified over the Gauss valuation. Rescale \(u\) to a unit.
If its residue is constant, subtract the constant and divide
by the necessary power of the constant uniformizer, and repeat.
Infinite repetition would give a constant series equal to \(u\),
by completeness and separation. So after a change of pencil
coordinate the residue is nonconstant. The restriction to the
pencil field is then Gauss, and the residue degree inequality
bounds the resulting degree by \(b\). See also the
[independent valuation argument](E6_ALL_LIE_REVIEW.md), §3.
The general line bound follows by properness of relative
symmetric powers and semicontinuity on the smooth family over
the open of general lines.

The [ruled surface transfer](E7_ALL_SPECIALIZATION.md), §2,
applies to these Lie lines as well. In particular **both**
unmarked path families have finiteness for
\(2d<m(73-73^2/p_*)\), using only the first ordered line
argument. The [second proof](E7_ALL_GONALITY_REVIEW.md) raises this to
\(2d<m(105-105^2/p_*)\), within the transitive bound in §5
of the path theorem. More generally a uniform line lower bound
\(r_\lambda\gg D_\lambda^6\) in every subset size gives the
intransitive part of the lower bound in (1): one can decrease
\(r_\lambda\) to be at most \(p_\lambda/3\) since
\(p_\lambda\asymp D_\lambda^7\). All the open conditions
needed for a given list are finite in number.

## 3. Degree on the critical prime, with and without uniqueness

Let \(K\) be the distinguished critical prime on the effective
torus for a single weight as in the
[sign proof](E7_ALL_SIGNS_REVIEW.md), §6, and \(B\) its
nonconical branch in the ordered Cartan. Write \(\delta\) for
the generic degree of \(K\to B\). We first prove unconditionally
with respect to any single-fold question that
\[
                        \delta\,\deg B\gg D_\lambda^6 .         \tag{2}
\]
Here the constants are uniform even for weights approaching
arbitrary intersections of chamber walls.

Choose a node of largest label and delete two of the three
leaves \(1,2,7\) other than that node, choosing any two when
the maximum is internal. The retained rank-five diagram is
connected and active. Let \(i,j\) be the deleted nodes and
\(a=(\lambda,\omega_i), b=(\lambda,\omega_j)\). Both are
bounded below by a positive constant times \(D_\lambda\)
by strict positivity of the inverse Cartan matrix.
Use the lowering letters on the **root** torus, with \(x,y\)
at these two nodes and \(Z\) the five retained letters.
Remove the highest monomial after formal differentiation.
As in [the two-letter calculation](E7_ALL_SIGN_DEGREE.md), §2,
the leading scalar is a nonzero retained character \(H\)
up to a monomial, and the next terms are \(xX_i+yX_j\).
Both are nonzero by lowering along a path from an active node.
At general \(Z\) the leading Hessian has rank six by angular
covariance. Its kernel pairs to \(b,-a\) with the two omitted
simple roots and to zero with the retained ones, and annihilates
\(\lambda\). Thus the critical equation has linear part
\[
              b^2 xX_i+a^2 yX_j
\]
up to a unit, by the simple kernel cofactor. These zeros
belong to \(K\) since its complement has a monomial times
a nonzero retained initial at general \(Z\), by the orbit
polytope property. On rays the effective determinant itself
suffices. We have a divisorial order with \(x,y\) of equal
positive order, their ratio a unit rational in the residue
letters, and the five \(Z\)'s of independent residue.
Equivalently blow up \(x=y=0\) and use the unique simple
root of the indicated linear equation in \(y/x\).
Lift this order to the effective lattice, dividing or
multiplying only by finite indices. With normalized integral
orders the common order of the root letters is at least one.

On the projective graph of \(K\to B\) this prime has target
pole order at least \(a+b\), since the leading gradient is
nonzero. Its image at infinity is a linear projective
five-space. Indeed the quotient by the retained root span
is the fixed line of the projected \(\lambda\); taking its
coefficient as unit, the five remaining coordinates are
the angular logarithmic gradient of \(H\) up to a fixed
affine change. This map is dominant, with degree
\(\gg D_\lambda^5\) on the retained root torus by
[the uniform angular estimate](E6_ALL_GROWTH_REVIEW.md), §1.
Thus the residue degree over this five-space is at least
that large. Use a proper graph model retaining the prime,
for instance by closing the above blowup chart and resolving.
Intersect its pullback of infinity with five general
hyperplanes. The total intersection is
\(\delta\deg B\) by the projection formula, while the one
prime contributes its multiplicity times its residue degree.
All other contributions are nonnegative, proving (2).
This count uses no assertion that different angular inverses
give different **leading** phase coefficients.

Here is the additional input needed to remove \(\delta\).
The earlier large-weight theorem selects a single general
critical packet on the actual continuation of a **nonconical
first-layer fold at the highest vertex**. This choice matters:
existence of some other branch with that property would not
suffice. On rays the full effective determinant gives \(K\).
For mixed supports every such leading fold belongs to the
simple prime of [the vertex proof](E7_ALL_VERTEX.md), and
the unique full prime receiving it is \(K\). For simple
vertices one can use [the tangent basis proof](SIMPLE_VERTEX_SINGLE_FOLD.md):
the first-layer determinant is the reciprocal linear equation
in the independent tangent letters, the one used in
[the effective simple-vertex proof](WALL_EFFECTIVE.md).
Thus the earlier theorem gives \(\delta\le2\) outside a
fixed finite set, counting the possible twisted mate on
the effective torus. Equivalently the projective degree
calculation only needs a uniform bound on this multiplicity.
Lowering the positive constant for the finitely many weights
using the nonzero [sign degree](E7_ALL_SIGN_DEGREE.md) gives
\[
                              \deg B\gg D_\lambda^6 .
\]
This last inference relies on the earlier asymptotic work,
not on the existence of a transposition in the abstract
monodromy group.

For every nonempty product of packet signs the distinguished
branch of the first member in the triangular sign proof
survives. Hence the corresponding nonconical sign support
has degree \(\gg D^6\), uniformly in the length of the list.
By [the transitive comparison](E7_ALL_SPECIALIZATION.md), §5,
a transitive loss in the list then has ramification ratio
at least a positive constant times \(mD^6\) on the relevant
coset curve. The two-divisor argument there proves the
remaining lower bound in (1).

For a bound avoiding the large-weight input altogether use
only equation (1) of [the sign comparison](E7_ALL_SIGN_DEGREE.md)
with the same two omitted leaves. This always gives
\(\deg B\gg D_\lambda\), hence at least a linear range in
\(mD\) with the gonality input. The unconditional intersection
calculation (2) pinpoints the multiplicity needed to improve
this by that route.

## 4. An upper bound producing infinitely many exceptions

In one entry use the fixed auxiliary rational function
\(u(t)=\chi_{\mathrm{Ad}}(t)\). It is invariant under \(W\)
and either packet involution, so descends also to the
unmarked Lie packet curve. For every \(D_\lambda\) this one function separates a general packet
fiber. Here is a proof including the size estimate needed
for (1).

On a general line or path, the equations in seven torus
letters \(t\) and the base point \(y\) can be taken to be
\[
            I_j(F_\lambda(t))=I_j(h(y)),\quad
            j=2,6,8,10,12,14,18,\qquad u(t)=c ,
\]
where now \(I_j\) denotes any homogeneous basic invariant,
extended to the Lie algebra by Chevalley restriction. For
the ordered path this allows all Weyl reorderings, which
only enlarges the count. Over the regular semisimple open
each lift to the system before the last equation is locally
a sheet of the packet cover after étale markings and choices
of orientation. Whenever \(u\) is nonconstant on that curve,
a general \(c\) therefore gives isolated solutions accounting
for every point of the pencil fiber. Compactify in
\((\mathbb P^1)^7\times Y\). In a fixed weight basis the
character exponents have absolute coordinates \(O(D_\lambda)\).
So the first seven equations after clearing denominators
are bounded in each torus degree by \(O(D_\lambda)\) and
have base divisor bounded by \(jA\). The last has fixed
torus degrees and no base divisor. Multihomogeneous intersection
gives
\[
                             \deg u\ll mD_\lambda^6 .           \tag{3}
\]
In fact one factor must supply the base degree, leaving
six growing torus degrees. All linear systems used here
are generated by sections after taking common bounds since
\(\mathcal O_Y(A)\) is globally generated. Deforming to
general sections bounds the isolated count even if extra
components occur on the boundary. On a general pencil fiber
in the étale open all the isolated points used are simple.

There is a short all-weight separation test. If the adjoint
character descended to a rational function of \(F_\lambda\),
the étale inverse through 1 would make that function
holomorphic near zero. The identity with this function
then holds near every point above zero by density, even at
critical points. But every torus point of order two goes
to zero by inversion, and at a noncentral one at least one
root contributes \(-1\) instead of 1 to the adjoint trace.
Thus the adjoint values differ. See the
[independent bound](E7_ALL_HEIGHT_REVIEW.md), including an
explicit mixed-volume bound for (3).

For an alternative at large heights, take \(m=1\) first. If \(u\) were a
function on the generic ordered target, it would be a
nonconstant rational function there since the adjoint
character is nonconstant. Its restriction to a general line
would have degree at least \(p_\lambda\) on the packet
curve, in contradiction with (3) and
\(p_\lambda\gg D_\lambda^7\) for large \(D_\lambda\).
Thus the generic packet values are not all equal. Full
symmetric action makes them pairwise distinct. This property
persists after forgetting the marking and on general paths
by evaluation, so (3) applies. For the finitely many smaller
labels use instead \(\chi_\lambda^2\), already shown to
separate in [the ordered proof](E7_ALL_GONALITY.md), §1.
Its degree is bounded uniformly on this finite set.
No numerical threshold for changing functions is asserted.

Finally take an entry minimizing \(D_\lambda\). Infinitely
many \(c\in k\) avoid the finitely many images of bad points
and all collisions of the chosen function between distinct
packets. In every such fiber choose any closed point \(x\).
Its degree is bounded by (3), and \(k(x)=k(f(x))\): any
conjugate over its image would have the same \(u=c\), which
separates these packets. The projected parameter therefore
has a rational packet over its own residue field, forcing a
proper subgroup. Infinitely many projected points occur
by finiteness, and some one bounded degree occurs infinitely
often. This proves the upper bound in (1), even with the
specific obstruction of a fixed packet. It also gives the
upper bound on the gonality of the singleton Lie curve.
No assertion about a prescribed individual parameter is used.
