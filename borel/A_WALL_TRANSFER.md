# The first exponent exchange at a quartic contact

## Result and hypotheses

Use the setting of [the rank proof](A_WALL_RANK_TWO.md).
Thus \(n\ge5\), the marking has at least two consecutive
positive labels and none elsewhere, and the competitor has
at most three odd labels. We use the same real moving
family, actual target and conormal, and notation
\[
 H>A,\quad \delta=H-A,\quad L=1+\delta,\quad
 g(X)=\epsilon^H\Phi(s\exp X),\quad J=D^2g(0),\quad
 T=D^3g(0),\quad \kappa=\nu T .
\]
All orders are in \(\epsilon\); all spatial derivatives
are logarithmic. Suppose the leading face has multiplicity
four at the leading units.

**Theorem, project deduction.** There is no such competitor.
This excludes the remaining greater-height possibility for
the above marking against a representation with at most
three odd labels.

We use [the cubic proof](A_WALL_CUBIC.md) and the [rectangular Hessian calculation](A_WALL_EXTERIOR.md),
§2. The new issue is a first exchange with growth blocks
on either or both sides. Merely detecting some nonzero
coefficient in an exterior alternant is insufficient. Its
value at the exterior units may vanish, and contributions
from opposite sides could cancel at the same order.

## 1. Which matrices are possible before \(C+\kappa\)?

Use the angular orders \(C_i\le C\) as in the cubic proof,
with normalized velocities \(u_i\) of independent residues.
Write \(U=\langle\bar u_i\rangle\), not assumed in
\(K=\ker\lambda\) for this argument. We have
\(2C+\kappa\le L\) from the paired conormal differentiation
in that proof, written out again in §5 below.
We claim
\[
  \eta=\nu J<C+\kappa\quad\Longrightarrow\quad
     \operatorname{res}\epsilon^{-\eta}J
              \text{ has rank one}.       \tag{1}
\]
Indeed \(Ju_i=O(\epsilon^{L-C_i})\) and
\(Jv_\epsilon=0\). Thus this matrix kills \(U,v\).
For each fastest angular derivation \(D_a\), its derivative
is zero by \(D_aJ=\epsilon^C T[u_a,-,-]\). It therefore
also kills every \(\bar D_a v\). These derivatives,
\(v\), and the slower angular residues are independent
by the curvature and commutator argument in §3 of the
cubic proof. Indeed the slow span is stable under all
fastest residue derivatives and perpendicular to the
fast target columns. Strict curvature makes the fast
derivatives of \(v\) independent modulo that span,
and \(v\) adds one more independent class, since it
kills the fast targets and cannot itself be slow by
stability. This supplies \(r-1\) kernel vectors without
assuming their span is \(K\), proving (1).

## 2. An adjacent incoming exponent gives a smooth zero

Order slots by growth \(w=-\operatorname{res}\dot{\log s}\),
with the blocks of equal growth in decreasing order.
In the Weyl numerator take the strictly decreasing ordinary
shifted exponents of the competitor, after clearing the
common monomial shift. The ordered split assigns consecutive
exponent intervals in this order to the growth blocks.
Let \(I\) be the unique vanishing block, with
\(m=|I|=P+Q\), clusters of sizes \(P,Q\ge2\) at distinct
real nonzero letters \(x,y\) up to common scaling. The
following facts are from [the confluent calculation](A_WALL_RANK_TWO.md),
§7. This block uses all three even gaps in the exponent
list. In increasing order on that block write the
exponents \(e_1<\cdots<e_m\). At the two leading letter
values the confluent matrix has corank two, with both
the left and right pairs of top functionals proportional.
The other blocks have only odd gaps.

We spell out the consequences needed here. The right
nullspace contains a nonzero relation omitting the top
derivative at **both** clusters. Evaluating this column
combination at a variable integral row exponent \(e\)
gives
\[
                 R(e)=x^e B(e)+y^e C_0(e),\qquad
          \deg B\le P-2,\qquad \deg C_0\le Q-2 .                \tag{2}
\]
Indeed ordinary derivative columns are falling factorials
in \(e\) times the appropriate power, and log columns
span the same flags. Neither polynomial can be zero,
by independence at one point. We have \(R(e_i)=0\)
at each of the block's exponents.

The signs of \(x\) and \(y\) are opposite, since a
Schur polynomial at same-sign letters is nonzero.
At every exponent with \(B(e_i)C_0(e_i)\ne0\) the sign
of this product is therefore \(-(-1)^{e_i}\).
There are \(m-4\) odd gaps and hence that many prescribed
sign changes before accounting for possible common zeros.
For precision, remove the common polynomial divisor
of degree \(d\) and omit the \(b\le d\) rows on which
both polynomials vanish. At most \(2b\) sign changes
are lost. The product of the two reduced polynomials
has degree at most \(m-4-2d\), and has a root in each
remaining interval of sign change. Consequently all
these bounds are equalities. Both original polynomials
have their full allowed degrees, all their roots are
real and in \([e_1,e_m]\), and no extreme row was
omitted, since its deletion would lose at most one
sign change. In particular they do not vanish at
either extreme. This argument includes constant
polynomials when the cluster size is two.

Let \(a=e_1\) or \(e_m\) be the outgoing extreme
exponent on an available side, and let \(b_*\) be
the immediately adjacent exponent **outside** the
block on that side. The gap is odd. Outside the
interval the product \(B C_0\) keeps its sign at the
corresponding extreme. It follows that
\[
                            R(b_*)\ne0 .                       \tag{3}
\]

Consider the changed alternant with row \(a\) replaced
by \(b_*\). It has a simple Schur zero at these same
letters. To prove this, the original left kernel
contains a polynomial \(P_0(t)\) with powers in the
block list, having roots of orders at least \(P+1,Q+1\)
at \(x,y\), because the next-derivative functionals
on this two-dimensional kernel are proportional.
The orders are exact by Descartes on both signs, since
the bound is \(m+2\). Both extreme coefficients are
nonzero, since omitting either extreme gives at most
\(m+1\) roots.

Deleting the row \(a\) therefore preserves rank.
Adding \(b_*\) increases rank by one by (3), giving
corank one. A left null polynomial now is
\((t\partial_t-a)P_0(t)\). It omits \(a\), needs no
new exponent, and has exact root orders \(P,Q\).
On the right, both \(R(e)\) and \(eR(e)\) in (2)
represent column relations for the original matrix,
the second using the next derivative at each cluster.
In the changed matrix \((e-b_*)R(e)\) gives a column
dependence with both top coefficients nonzero, by
the exact degrees. Thus changing a single letter at
either cluster gives a nonzero derivative, by the
column formula in §6 of the rank proof. This proves
the assertion after division by the Vandermonde,
including any monomial shift. Its log gradient is
a nonzero multiple of the **same** vector \(N\)
on either side, constant on each cluster, with
coordinate sum zero on \(I\), and zero off \(I\).
Indeed the character vanishes, so its derivative
in the common scaling direction vanishes. This and
cluster symmetry specify the line.

## 3. The first two competing orders

Write \(b>0\) for the first order of a relative letter
change within \(I\) from its leading units, modulo
common scaling. Allow \(b=\infty\) if there is no
change. Write \(D>0\) for the minimum of
\[
         |b_*-a|\ |\text{growth on }I-
                         \text{growth on the adjacent block}|
\]
over the available sides of \(I\). At least one side
exists since \(H>0\). These are numerical valuations,
distinct from the velocity orders of §1.

To justify this comparison, expand the numerator in
products of minors over all growth blocks. Cancel their
within-block Vandermondes before evaluation. What remains
of the denominator, with its top monomial removed, is
a unit in the series ring of the spatial jets, since
between different growth blocks the ratios tend to zero
in one direction. The Schur products of minors with the
internal Vandermondes removed are regular also when
letters coalesce in residue.

The loss of a split relative to the ordered split
is the sum over cuts of the growth gaps multiplied
by the corresponding prefix exponent deficits.
This is summation by parts. Every changed prefix has
positive deficit at least its adjacent exponent gap,
attained only by exchanging the smallest exponent on
the high side with the largest on the low side.
A split changing the exponents assigned to \(I\)
changes at least one adjacent prefix. Thus the first
possible terms of that kind at order \(D\) are exactly
one adjacent exchange on a minimizing side, everything
else still ordered. Exchanges farther away with
unchanged assignment to \(I\) only change the unit
multiplying its original block character. This reasoning
uses no spacing bound on the exterior growth gaps.

Let \(W\) denote the internal sum-zero slot space on \(I\)
and \(W^\perp\) its complement in \(V\). For the original
assignment to \(I\), the normalized contribution is the
original block character times a unit. Indeed the other
ordered blocks are nonvanishing since their gaps are odd.
Its orders in degrees zero through three are at least
\(4b,3b,2b,b\), respectively, by Taylor expansion at its
quartic zero. Any leading Hessian contribution at \(2b\)
is supported on \(W\), the quartic Hessian at the first
internal displacement times a nonzero scalar. The other
assignments have order at least \(D\) in every degree.
It follows that
\[
       \kappa\ge\min(b,D),\qquad \eta\ge\min(2b,D).                       \tag{4}
\]
In particular the order in the trilinear tensor is not
estimated by extrapolating any Hessian cancellation.

## 4. Vanishing and cancellation in the exterior factors

Suppose \(D\le2b\). The gradient at order \(D\)
comes only from the minimizing adjacent exchanges.
Each such term is a multiple \(h_\sigma N\), where
\(\sigma\) records the side. Here \(h_\sigma\) is a
nonzero scalar times the corresponding exterior
product evaluated at the limiting letters. If their
sum is nonzero, then \(\delta=D\) and the marked
vector \(\lambda\) is proportional to \(N\).
Thus when \(N\not\parallel\lambda\), necessarily
\[
                          \sum_\sigma h_\sigma=0 .              \tag{5}
\]

Assuming (5), we show the Hessian coefficient at order \(D\) is
nonzero on \(W\times W^\perp\), while its restriction
to \(W^\perp\times W^\perp\) is zero. The latter
follows immediately because each exchanged active
factor still vanishes, and any original contribution
at \(D=2b\) is supported on \(W\). For the mixed
part there are two possibilities.

* Suppose both minimizing exchanges contribute nonzero
  gradients, canceling by (5). Take the displacement
  \(d=\mathbf1_I-(|I|/n)\mathbf1\in W^\perp\).
  Before multiplication by the common denominator
  unit, each split is homogeneous on this displacement,
  of degree the exponent sum on \(I\) minus a common
  scalar. Thus for the two changes the degrees differ
  by the difference of the signed shifts
  \(b_*-a\), which have opposite signs. The mixed
  Hessian against \(d\) is consequently a nonzero
  multiple of \(N\). Derivatives of the common unit
  do not affect this computation, since both the
  total gradient in (5) and the terms' values vanish.
* Otherwise each minimizing exchange has zero gradient.
  In its exterior product the only changed block has
  a single extremal exponent replaced by the neighboring
  outside one, at odd gap. Its previous gaps were
  all odd, so the new list has at most one even gap.
  Thus that factor must vanish and is smooth there
  by §6 of the rank proof. This includes confluent
  leading units. Its derivative is nonzero on the
  internal sum-zero space of that exterior block,
  contained in \(W^\perp\). Pairing with such an
  exterior direction gives a nonzero multiple of
  \(N\) from this exchange alone. Any exchange on
  the other side uses a different exterior block.
  Its vanishing exterior factor therefore stays zero
  in this direction.

A real symmetric matrix that is zero on
\(W^\perp\times W^\perp\) but nonzero on
\(W\times W^\perp\) has rank at least two, by the
minor on such a pair of vectors. This holds also at the exact
tie \(D=2b\).

## 5. Direct conclusion allowing two positive labels

Allow at least two consecutive positive labels in the
marking, \(n\ge5\). Assume first that the contrast \(N\)
is not proportional to \(\lambda\). This holds under the
three-label hypothesis, and also whenever there
are at least two slots outside \(I\), since \(\lambda\)
has at most one zero slot.

If \(D\le2b\), the gradient at \(D\) has to vanish as
in (5), since \(\lambda\not\parallel N\). The Hessian
coefficient \(J_D\) then has zero pure exterior block
and nonzero mixed block \(N\otimes m_0\), for a nonzero
exterior covector \(m_0\), by §4. It kills \(v\) by
the actual conormal equation, since there are no earlier
terms. Testing the exterior rows forces \(N(v)=0\).
But \(v\) is general in \(\ker\lambda\). This is
impossible, since \(N\) runs through a finite list of
lines given by the cluster assignments.

Suppose \(D>2b\). Thus \(b\) is finite. Let
\(Z\in W\) be the nonzero leading coefficient at order
\(b\) in the centered active log displacement. The base
two-cluster ratios are fixed constants by the finite
ratio assertion in §7 of the rank proof. Consequently
every angular velocity has active projection of order
at least \(b\). The normalized residues project to
\(W\) in rank at least \(\dim W-2\ge1\), by dimension
since their span has codimension two. Thus \(C\ge b\).
The raw valuation estimates (4) give \(\kappa\ge b\),
and \(L\ge2C+b\) by (1) of the cubic proof, which
only needs the valuation bound for the trilinear tensor
in differentiating the conormal. In detail,
\[
    \epsilon^{C_i}T[u_i,u_i,v_\epsilon]
         =-\epsilon^{L-C_i}(\bar D_i Y\cdot\bar D_i v+o(1))
\]
with nonzero pairing by strict angular curvature.

By §3 the leading Hessian coefficient at \(2b\) is
a nonzero scalar times \(D^2F(Z)\) on \(W\), extended
by zero, for the rectangular quartic \(F\). Its rank
is at least two by §2 of the exterior proof. If \(C>b\),
then \(2b<C+b\), which contradicts the rank bound (1)
using \(b\) in place of the lower bound for \(T\).
Thus \(C=b\), and \(L\ge3b\).

In fact through every order strictly below \(3b\) the
gradient is in the line of \(N\). The unchanged active
assignment contributes only from order \(3b\) on.
Any term changing the block by at least two exponents
costs at least \(2D>3b\). Indeed at each adjacent
prefix a change of \(k\) members of the high-side set
costs at least \(k\) times the adjacent gap by pairing
the missing and entering exponents. Each new member of
\(I\) from the left is missing in the left prefix and
each from the right enters the right prefix, so these
costs suffice. If just one row of the active alternant
has changed, it still vanishes at the fixed clusters by
the original corank two. Its gradient there is a multiple
of \(N\) by symmetry and homogeneity, possibly zero.
Evaluating that term's gradient instead at the moving
letters changes it only in orders at least \(D+b>3b\),
keeping all exterior factors at their actual values.
All common unit derivatives multiply values vanishing
at the fixed clusters. This proves the line assertion.
It excludes \(\delta<3b\), since the first nonzero
coefficient is \(\lambda\). In particular \(L>3b\).

Now \(J u_i=O(\epsilon^{L-C_i})\) gives
\(D^2 F(Z)\operatorname{pr}_W\bar u_i=0\) for all \(i\).
Only order-\(b\) angular columns can have nonzero
projection there, and their projections are precisely
\(\bar D_i Z\) by fixed base ratios. If \(P=Q=2\),
the same matrix kills \(\operatorname{pr}_Wv\), which
avoids all within-block root walls. This is impossible
by §2 of the exterior proof. Size five is impossible
there as well. In larger sizes the gradient fiber bound
in that section gives the contradiction directly. The
angular derivatives annihilate \(dF(Z)\) on a family of
directions of rank at least \(\dim W-2\) on \(Z\),
whereas every complex fiber of \(dF\) has dimension at
most \(\dim W-3\). Indeed use the fixed normalized
quartic of the exterior proof, with its varying
nonzero scalar removed before differentiation. The
derivations over the field generated by \(dF(Z)\)
then give the lower bound on the transcendence degree
of \(Z\) over that field in characteristic zero.

This proves the greater-height exclusion whenever
\(N\not\parallel\lambda\). A remaining proportional
case must have only one exterior slot and is covered by
[the one-exterior proof](A_WALL_EXTERIOR.md), §§3–5,
including its two-label marking. Thus the exclusion
holds for all the stated markings.

### Supplement using the joint angular estimates

Under the [angular order theorem](A_WALL_QUARTIC.md)
the conclusion also follows without the gradient fiber
test in §5. In those ranks with at least three consecutive
positive labels we have \(C>\kappa\), and
\(N\not\parallel\lambda\). Then (4) gives
\(\min(2b,D)<C+\kappa\). The nonzero Hessian coefficient
at that minimum must have rank one by (1). If \(2b<D\)
this contradicts the rank of \(D^2F(Z)\) as in §5,
while if \(D\le2b\) the mixed minor at the end of §4
already contradicts it.

## 6. Independent raw character checks

Run `sage -python tools/check_a_wall_transfer.py`
or use ordinary Python with SymPy. These are local controls
for the first terms, not purported competing families. The
checker sums all weights from integer interlacing arrays
without using the alternant or the cost estimates to select
terms. It multiplies every projected weight by \(n\) to
avoid fractions, and uses exact Taylor arithmetic.

* For labels \((1,1,1,0,0)\), growth \((1,1,1,1,-2,-2)\)
  and units \((1,1,-1,-1,1,-1)\) the exterior exchanged
  character vanishes. The order-three gradient is zero and
  the first Hessian has rank two, with the predicted mixed
  block and zero pure exterior block.
* Take \(m=4,6\), \(n=m+2\), labels \((0,1,1,1,0,\ldots,0)\),
  growth \((d,0^m,-d)\) and units
  \((1,1^{m/2},(-1)^{m/2},s)\). Test \(d=1\) at the exact
  clusters and \(d=2\) with first-order log displacement
  \((0,2,-2,1,-1,0,\ldots,0)\). The latter realizes
  \(D=2b\). The checker finds the cancellation using
  probes at \(s=\pm1\), then recomputes all terms at the
  proposed \(s\). At \(s=1,4\) respectively for \(m=4,6\)
  it finds zero order-\(d\) gradient and first Hessian of rank
  \(4,6\) respectively. Exterior columns span exactly
  \(\langle N\rangle\), with pure exterior block zero.
* In these same sizes, \(d=4\), \(s=-1\) and the same
  first-order log displacement give first Hessians of order
  two and ranks \(3,5\), supported on the active block.
  The checker also verifies the quartic Euler relation
  against the order-three gradient.
