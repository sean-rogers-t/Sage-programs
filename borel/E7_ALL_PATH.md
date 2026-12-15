# Displacing a string zero on a diagram with shared attachments

## Purpose

This is a project deduction over \(\mathbb C\). We use the Weyl
character formula, with the lowering-letter convention of the
[edge argument](E7_ALL_EDGES.md). Let \(S\) be one of the mixed
ordinary supports in E7, \(n_j=d_j+1\) the shifted labels, and
\(A\) the complementary product of the [vertex argument](E7_ALL_VERTEX.md).
It has constant term one and is Weyl invariant up to monomials.
Assume a nonreal zero \(\zeta\) of \(1+\cdots+x_i^{d_i}\)
occurs in its restriction to that edge. We derive the first
terms in the motion of the nearby zero of
\(f=t^{-\lambda}\chi_\lambda\). The critical determinant need
not vanish on that character zero. Its implications for \(A\)
come from [the pencils](E7_ALL_PENCILS.md).

The new issue is simultaneous attachment of several active
positions to a common inactive component. Replacing them by
independent copies of the component gives incorrect coefficients.
An active path uses the component at most once. Across it the
relevant operation is to remove the highest summand of a tensor
product, with a modification for a shifted label correction.

## 1. Where to start

Call an active node free if every neighbor is active. Color an
active node blue if \(\zeta^{n_j}=1\), red otherwise. The initial
node \(i\) is blue. Two conventions are used in this note.

* If \(i\) is not free, retain the component \(B\) of \(i\)
  obtained on deleting all other active nodes.
* If \(i\) is free, we may first change it to any node in its
  connected component \(C\) of free blue nodes. In this case
  \(B=\{i\}\) after the choice.

Here is the propagation proof for the second rule. With adjacent
active blue nodes \(i,j\), \(i\) free, assume \(j\) free or having
just one inactive neighbor which is a leaf. In the latter case
omit that leaf as farthest in the [face test](E6_ALL_SIEVE.md),
§1, by making its cost largest. On the retained A2 all other
included path coefficients are \(f_{ij}\) times units near
\((x_i,x_j)=(\zeta,0)\). In fact any omitted path starting next
to the face starts at an active node, and the attachment characters
restrict to 1 or \(1+\zeta\). Here \(f_{ij}\) denotes the normalized
A2 character. Its Weyl numerator
\[
 1-x_i^{n_i}-x_j^{n_j}
 +x_i^{n_i+n_j}x_j^{n_j}+x_i^{n_i}x_j^{n_i+n_j}
 -x_i^{n_i+n_j}x_j^{n_i+n_j}
\]
has the exact simple local factor \(x_i-\zeta\).
After dividing by \(x_j\), the two-dimensional bordered moment
determinant \(f_{ij}^3\det D^2\log f_{ij}\) has this factor
exactly once locally. Indeed the pole has order at most two
and the leading coefficient in \(x_j\) is the nonzero curvature
at \(\zeta\) times the edge string and \(1+x_i\).
Thus the face restriction of \(A\) must contain this binomial.
The A2 Weyl group permutes the simple roots within their root
orbit and preserves the face restriction up to units. This
transfers the zero to \(j\). In particular if a free blue node
has a blue neighbor with just one missing leaf we can transfer
to a nonfree node and use the first convention.

For a free component \(C\), a frontier node is a neighbor of
\(C\) outside it. All are active. Assign frontier cost \(n_v\)
if red, \(n_v+1\) if blue (then \(v\) is not free). There is
at least one such node since the whole support is not free.
Take the minimum \(h\) and choose \(i\in C\) adjacent to one
minimizer. Prefer a minimizer that is not free if one exists.
In the mixed E7 diagrams each connected component of free
nodes with at least two vertices has only one vertex incident
to a nonfree active node. This is checked in the
[diagram computation](tools/check_e7_all_path.py).
Consequently if \(i,u,v\) is a path with \(u\in C\) and
\(v\) red of cost \(h\), then \(v\) is free. Indeed otherwise
the preferred choice puts \(i\) at the unique boundary vertex.
This observation simplifies one extra coefficient below.

## 2. The retained branch

Use \(x=x_i,\ z=(x_b)_{b\in B-\{i\}}\). Near \((\zeta,0)\)
the normalized character \(f_B\) has a simple zero
\(x=\zeta\exp X_B(z)\). At a singleton \(X_B=0\). In general
for \(l\in B-\{i\}\) put \(Z_l\) equal to the product of letters
on the path from \(i\) to \(l\), excluding \(i\). Then
\[
 [Z_l]X_B=(\zeta-1)/n_i,\qquad
       Z_l\text{ divides every term involving }x_l.
\]
In fact, setting any intervening letter to zero disconnects the
character. On the path the character is the complete function
of degree \(n_i-1\) on \(1,x,xZ_{l_1},\ldots,xZ_l\).
This proves the displayed claims and makes the logarithmic
tangential Hessian of \(X_B\) generically invertible by dividing
each row by its path and ordering by distance.

Let \(B_*=\partial_{\log x} f_B\) at this zero, a unit,
\(f_{B,+t\omega_l}\) the normalized character with label at
\(l\) increased by \(t\), and \(L_l\) the normalized fundamental
character at \(l\), also evaluated there. Put
\(C_l(t)=f_{B,+t\omega_l}/B_*\). For a nonsingleton \(B\)
we use
\[
 \begin{array}{ll}
 l\ne i & C_l(t)=Z_l((\zeta-1)/n_i+O(z)),\\
 l=i,\ \zeta^t\ne1 & C_i(t)=(\zeta^t-1)/n_i+O(z),\\
 l=i,\ \zeta^t=1 & C_i(t)=
       t(\zeta-1)\sum_{b\sim i,\ b\in B} z_b/n_i^2+O(z^2).
 \end{array}                                                    \tag{1}
\]
These are [the retained-face identities](E6_ALL_TOUCH.md), §§1–2.
For the first one the increased shifted label prevents a numerator
term on the squarefree path at \(l\). The coefficient is just
the motion of the old zero. For the other two use the edge sum
or compare the two motions at \(n_i,n_i+t\). The same derivation
works in every path length here. In particular none vanishes
identically. At the corner \(L_l\) is \(1+\zeta\) or 1 according
as \(l=i\) or not.

## 3. Exterior positions and the ordinary path formula

Let \(E=S-\{i\}\) and let \(R\) be the remaining inactive
diagram outside \(B\). Root the tree at \(B\). Each \(j\in E\)
has one predecessor, either \(B\) at an adjacent \(l\), or the
previous active node along its path. Two successive active
nodes are adjacent or separated by a single connected component
of \(R\). Each such component is reached first from a unique
active node, its parent. Call it outgoing at that node. It is
private if no other active node meets it. An arriving position
includes the mass and all its outgoing angular components.

Use centered mass letters \(y_j\) at \(j\), projecting off the
span of \(R\) only. This is an invertible log change over a finite
monomial cover. Keep \(x,z\) unchanged. On a component \(D\)
adjacent to \(j\), let \(\nu_{jD}\) be the fundamental weight
at the attachment. Write \(P_j=\prod_D\chi_{\nu_{jD}}\),
\(\nu_j=\sum_D\nu_{jD}\) on the residual product. The first
transverse term of \(f\) is
\[
 f_B\sum_{j\in E}y_j L_j P_j,\qquad
 L_j=L_l\text{ for attachment at }l\in B,\quad L_j=1
       \text{ otherwise}.
\]
Indeed no active shifted label can occur at exterior degree one
in the Weyl numerator. Grade-one roots in the denominator give
exactly the attachment modules. The angular variables have zero
height in \(t^\lambda\). A cover used for centering has no effect
on the necessary divisibilities.

Use \(w=f,\ x=\zeta\exp X(w,z,y)\) locally and put \(X_0=X(0,z,y)\).
Cost means total degree in \(y\). Angular dependence is left
implicit. For the active path \(v=v_1,\ldots,v_k=j\) outside
\(B\), give each position its monomial \(y_b^{n_b}\) and its
angular character \(\chi_{n_b\nu_b}\). Multiply. Whenever two
successive positions \(a,b\) meet through a component \(D\),
replace its two character factors by
\[
 \chi_{n_a\nu_{aD}}\chi_{n_b\nu_{bD}}
                       -\chi_{n_a\nu_{aD}+n_b\nu_{bD}} .       \tag{2}
\]
Denote the product by \(U_j\). An adjacent active step needs
no replacement. In particular different steps use disjoint
components. Every bracket is positive at positive real letters,
by tensor product and strictness of the dimension inequality
for two nonzero weights on a simple component. For instance
use the Weyl dimension formula on a positive root meeting both
weights.

**Ordinary first step.** If \(B\) is nonsingleton, or \(v\)
is red, the first part of \(X_0-X_B\) involving \(j\) is
\[
                   C_l(n_v) U_j,\qquad
                   s_j=\sum_{\text{path}} n_b.                  \tag{3}
\]
For a free center this uses \(C_i(n_v)=(\zeta^{n_v}-1)/n_i\).

Here is the coefficient argument. Take minimal left cosets for
the retained Levi \(B\cup R\) in the shifted Weyl numerator,
summing the Levi alternants as characters. Equivalently expand
the numerator in lowering variables and divide by the retained
denominator. A used exterior row has deficit at least its shifted
label. At those minima the selected active positions form an
independent set in the original diagram. In time order a first
reflection at a neighboring node would increase the deficit,
and all later increments in a reduced word are positive.
Thus these reflections commute to the beginning before summing
the retained Levi. The sign for each is negative and its angular
highest weight adds to that of other selected positions on
the same component. At the first step its character on \(B\)
is the raised character in (1).

Setting a separating active letter to zero kills dependence
of the implicit zero on the other side, so every position on
the path is necessary. At minimum exponents retain only that
path. Each power \(y_b^{n_b}\) can be treated as square zero.
On the path, give adjacent positions interaction weight zero,
and give a shared pair the ratio of the subtracted character
in (2) to the ordinary product. Nonconsecutive positions have
weight one. The combined coefficient for a selected set uses
the product of these interactions by the tree property. In the
logarithm of this signed generating polynomial the full-path
coefficient is minus the product of the ordinary terms times
the product of one minus each interaction. Indeed expand each
interaction as \(1+(r-1)\). The logarithm on square-zero
letters keeps connected graphs, by the exponential formula
or by partitioning into connected components. On a path
there is just the whole set of edges. This proves (2).
For a nonsingleton \(B\), divide the numerator by the
series omitting the first step. The coefficient multiplying
the raised character is the same connected coefficient, since
the logarithm is linear in the first square-zero variable.
In solving for the displacement no further term can enter
without repeating that first step. The sign from solving
and the derivative \(B_*\) give (3).

## 4. A corrected first step at a free center

Suppose \(B=\{i\}\) and \(v\) is blue and nonfree. Use ordinary
terms (2) on the rest of the path but make these changes.

* Raise the exponent of \(y_v\) to \(n_v+1\). Sum over the
  inactive neighbors \(u\) of \(v\), using the angular
  highest weight \((n_v+1)\nu_v-\alpha_u\) in each summand.
* In (2) at the first step use that changed highest weight
  on the component. Omit the subtracted term if \(u\)
  also neighbors the next active node on the path.

Write \(\widehat U_j\) for this nonzero sum. The first part is
\[
          (1-\zeta)\widehat U_j/n_i,\qquad
                     s_j=1+\sum_{\text{path}}n_b.              \tag{4}
\]
The omitted subtraction is essential. An inactive reflection
before both adjacent active reflections raises *both* deficits.
It is forbidden when the next active deficit is at its minimum.

Here are details of the path rule through one extra degree.
With \(B=\{i\}\) the shifted numerator grouped over \(i,R\)
has the form \(D(x,y)-x^{n_i}D(x^{-1},y')\) with \(y'_v=x y_v\)
at each neighbor \(v\sim i\) and unchanged letters elsewhere.
This follows from the two terms of the A1 alternant. A minimal
representative with deficit \(e_i\) at the center contributes
\(x^{e_i}\) in the first half and \(x^{-e_i}\) in the second.
In particular \(n_iX_0=\log D(x,y)-\log D(x^{-1},y')\), with
\(x\) on the implicit zero. Through the row budgets below
\(D\) is independent of its first argument. If the first active deficit is \(n_v\)
its coefficient cancels at \(\zeta\), and a displacement
from elsewhere costs at least two. A first deficit \(n_v+1\)
comes from one neighboring inactive reflection followed by
the active reflection, with the opposite sign. More generally
at budgets \(n_b+1\) on any used active row, the minimal
representatives through those budgets use an independent set
of inactive neighbors first, then the independent active rows.
Each active row has at most one preceding neighbor.
Here is why, using the [word argument](E6_ALL_FREE_REVIEW.md),
§1. For a minimal left representative \(w=s_{b_1}\cdots s_{b_m}\),
each prefix inversion root \(\beta_a=s_{b_1}\cdots
s_{b_{a-1}}\alpha_{b_a}\) is positive and meets the exterior
positions. Otherwise a positive Levi root is made negative by
\(w^{-1}\). The shifted deficit is \(\sum n_{b_a}\beta_a\).
At a used exterior row \(j\), the coefficient coming from the
occurrences of \(j\) is positive. With squared root length two
it is \((\omega_j,(1-w)\omega_j)=\|(1-w)\omega_j\|^2/2\).
Indeed use the inversion sum for \(\omega_j\) and note that
a used row requires \(j\) in the word. Every active shifted
label is at least two, so the budget permits that coefficient
just once, and no different active contribution. Each occurrence
of an active reflection must therefore use its own exterior
row, and there is no repeat or reflection at \(i\).

In time order the deficit of the reflected node increases
strictly. Each inactive operation has to be followed by an
adjacent operation, since otherwise it could be commuted to
a left Levi descent. If an inactive deficit reached two, follow
later adjacent operations until reaching an active one. Every
intervening inactive node reaches at least two by the formula
for a first reflection or strict increase on reuse. The final
active row would exceed its budget. Thus every retained
inactive use has deficit one with no earlier neighbor. It feeds
a subsequent active reflection and can be commuted to the
beginning. Conversely the two independent sets just described
leave positive shifted labels on the Levi, giving exactly the
minimal representatives. For a single corrected first row no implicit product can reuse
it. Applying the same connected coefficient calculation with
its changed sign and interaction proves (4), including the
stated exception. Each corrected attachment is still nontrivial
at its original node since \(n_v\ge3\).

## 5. Passing through a free blue neighbor

It remains to treat \(B=\{i\}\) and \(v\in C\). Let \(X_h\)
be the sum of (3) and (4) over immediate frontier positions at
the chosen minimum \(h\), each for the path of length one.
It is nonzero by independence of their masses. Then
\[
 \begin{split}
 s_j&=h+\sum_{\text{path}}n_b,\\
 [X_0]_{\text{first involving }j}
   &= U_j\left(\frac{n_v}{n_i}X_h
      -\mathbf1_{\{k\ge2,\ v_2\ {\rm red},\ n_{v_2}=h\}}
                        \frac{\zeta^h-1}{n_i}y_v^h\right).
 \end{split}                                                     \tag{5}
\]
The two summands cannot cancel identically. In particular the
factor multiplying \(U_j\) involves earlier positions only.

For detail, the log difference in §4 at the minimum powers on
this path has multiplier \(x^{n_v}-1\), with first variation
\(n_v X_0\). Its leading displacement is \(X_h\).
To justify the cost assertion use the first-red argument in
[the terminal calculation](WALL_TERMINAL.md), §4, in the
original simple deficits. In a paired numerator term surviving
at \(\zeta\), the positive root obtained from \(\alpha_i\)
by the inverse word must meet a red position, counting all
inactive nodes red. Track support in the reverse word. In
time order there is a subsequence of reflections from such
a position toward \(i\) along its path. At each predecessor
the deficit is at least the sum of the shifted labels from
there through the witness. Indeed at the chosen next use
of \(b\) the new deficit is \(n_b-e_b+\sum_{a\sim b}e_a\).
Use the earliest possible consecutive choices in the
subsequence. The previous step already included the prior
deficit at \(b\), which cancels the subtraction. All deficits
are nondecreasing. This gives the bound, also for the terms
of the implicit displacement since the difference evaluated
at \(\zeta\) generates its ideal up to a unit.

On a different arm the least additional mass cost is \(h\),
attained only by an immediate frontier occurrence. On the
same arm the extra deficit at \(v\) alone is at least \(h\).
Indeed the first frontier position on that arm contributes
its shifted label if red, and at least its shifted label plus
one if blue, since the witness must go further. If the witness
is more than two steps from \(i\), the extra cost at the
second step, an active node because \(v\) is free, makes
equality impossible. Equality on this arm therefore requires
a red \(v_2\) of shifted label \(h\) on the path, free by §1.
At equality the time order is \(v_2,v\) with deficits
\(h,n_v+h\). The sign is positive. The pair can be treated
as a single term in the connected coefficient calculation
with the opposite sign. Indeed its first reflection at \(v\)
already attains this deficit if it follows \(v_2\). If \(v\)
had acted earlier, the first \(v_2\) deficit could not be
minimal. No \(s_i\) can precede this \(v\) since \(v_2\)
already contributes the full extra deficit. Any later \(s_i\)
could commute to a left descent, since \(v\) cannot act again
and no other neighbor of \(i\) occurs on this arm. Thus the
independence of the first argument of \(D\) needed in this
coefficient calculation holds here too. The witnessing term
has used the full deficit of \(v\), leaving none for any extra
derivative factor involving this row. Other rows on the path are at their minima, and the
next one cannot be simultaneous with \(v_2\) since they are
adjacent. Thus the pair gives the second term in (5).
For the different-arm contribution a minimum term in the
other branch uses either minimal rows or one corrected first
row. There is no internal use of \(i\) at the simultaneous
budgets, by §4. Thus the log series separates between the
branches through this multidegree, and only substitution of
\(X_h\) can contribute. This also proves that \(X_h\)
is the entire first displacement, since an activation through
a free blue neighbor costs strictly more.

## 6. Output used by the pencil arguments

Each arriving term is a monomial of degree \(e_j\ge2\) in
its own mass times a character in its outgoing components,
times a nonzero earlier coefficient. Here \(e_j=n_j\) except
at an immediate corrected blue position of (4), where it is
\(n_j+1\). The angular character at an arrival is
\(\chi_{n_j\nu_j^{\rm out}}\) in the ordinary case and
\(\sum_u\chi_{(n_j+1)\nu_j^{\rm out}-\alpha_u}\) at a corrected
arrival. Every component involved has a nontrivial representation
in this expression. A later position costs strictly more than
its predecessors. At a given cost the new terms have disjoint
new coordinates. In particular (5) introduces no dependence
between positions arriving together. This gives the disjoint
blocks of [the pencil proof](E7_ALL_PENCILS.md). The terms
one order higher needed in a terminal A1 are dealt with
[separately](E7_ALL_TAILS.md).
