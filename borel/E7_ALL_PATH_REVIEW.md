# Independent audit of the E7 path coefficients

## Scope and correction

Use the notation \(B,E,R,S,\zeta,X_0,X_B\) of the
[path argument](E7_ALL_PATH.md). This review addresses first
displacements, including ties through a free blue neighbor and
corrections from an inactive component shared by several attachments.
The stronger statements concerning a terminal A1 and monic
eigenvalue factors require the separate [tail](E7_ALL_TAILS.md)
and [pencil](E7_ALL_PENCILS.md) arguments.

An earlier draft omitted the center variable from a grouped
alternant. That omission is safe at the small row budgets in §2
below but is false as an unrestricted identity. Already in A2 the
minimal representative \(s_v s_i\) for the Levi at \(i\) has
nonzero deficit at \(i\). With \(B=\{i\}\) the exact expression
for the two halves is
\[
                   D(x,y)-x^{n_i}D(x^{-1},y'),
             \qquad y'_v=x y_v\quad(v\sim i).
\]
Indeed reflection at \(i\) changes the deficit there from \(b\)
to \(n_i-b+\sum_{v\sim i}e_v\). The current path proof includes
this correction. Sections 2 and 4 here check separately where
the center variable may be suppressed. Under these conventions
I find no outstanding gap in the first displacements.

## 1. A two-sided root bound

Here is an alternative to tracking subsequences of a reduced word.
In a simply laced diagram with squared root lengths two set
\[
       \Gamma_{ab}(w)=(\omega_a,(1-w)\omega_b).
\]
These are nonnegative integers. Every nonempty column \(b\)
has connected support containing \(b\). Indeed it is the simple
deficit of a weight of the fundamental module. Every connected
component of a nonzero lowering sequence must meet its active
set, which here consists of one node. By
\(\Gamma(w)^t=\Gamma(w^{-1})\), the same assertion holds
for rows. The shifted numerator deficit at position \(a\) is
\(e_a=\sum_j \Gamma_{aj}n_j\).

Take the first half of an \(i\)-pair, so \(w^{-1}\alpha_i\)
is positive. If the pair survives at \(\zeta\), some red
position \(k\ne i\) occurs in that root, because otherwise
\(\zeta^{\langle w(\lambda+\rho),\alpha_i^\vee\rangle}=1\).
Count inactive nodes as red. For this \(k\),
\[
  0<(\omega_k,w^{-1}\alpha_i)
      =\sum_{l\sim i}\Gamma_{lk}-2\Gamma_{ik}.
\]
Thus one neighbor of \(i\) lies in column \(k\). Even if it is
on a different arm, connectedness forces every vertex \(b\) of
the path from \(i\) to \(k\), excluding \(i\), into this column.
Row \(b\) now contains the path from \(b\) to \(k\). Consequently
\[
                    e_b\ \ge\ \sum_{j\in[b,k]} n_j .
\]
The argument gives all the inequalities simultaneously. It uses
only the tree and the fundamental weights. In particular it
does not require any general-position assumption on shifted
labels.

## 2. The ordinary and corrected row budgets

For \(B\) nonsingleton retain exterior rows through \(n_b\).
For \(B=\{i\}\) retain them through \(n_b+1\). Use minimal left
representatives for the Levi on \(B\cup R\). Every reduced
prefix inversion of a representative is positive and touches
an exterior row. Its shifted cost increases with every shifted
label. For an exterior row actually used, its diagonal coefficient
in \(\Gamma\) is at least one by the row support property.
It follows that the excess over the permitted budget on that
row is nondecreasing in every active shifted label. An unused
row has no effect. It therefore suffices to enumerate representatives
at \(n_i=3\), every exterior shifted label two, and all inactive
shifted labels one. This is a uniform bound on the representatives,
independent of the higher actual labels.

The [checker](tools/check_e7_all_path_review.py) builds them by
extending a written word on the right, adding \(w\alpha_b\)
to column \(b\) at the extension \(s_b\). It checks the entire
matrix and sign of each representative against the following
description. At minimal budgets choose an independent set \(H\)
of exterior rows, giving the product of their commuting reflections.
At the larger budgets one may additionally choose an independent
set \(L\) of inactive neighbors feeding \(H\), with at most one
chosen neighbor of each member of \(H\). These act first in time.
The columns at \(a\in H\) are the simple units, those at \(l\in L\)
are the unit at \(l\) plus the units of all incident members of \(H\),
and other columns vanish. Thus each allowed description stays valid
at every shifted label. In particular no representative within these
budgets has an internal \(s_i\). The two enumerations give precisely
3621 signed matrices with repetition over the 362 pointed mixed
supports. This checks the word input independently of the proof by
strictly increasing deficits.

For a nonsingleton \(B\), setting any intervening letter to zero
separates the implicit zero from the branch beyond. On a retained
path from \(i\) to \(l\) the unraised character is the complete
symmetric function of degree \(n_i-1\) on the letters \(1,x,x Z_b\)
for successive path vertices \(b\ne i\). Its coefficient on
\(Z_l\) at the edge zero is \(-1\). This follows from
\(x S_{n_i-2}(\zeta)=-1\). If \(l\ne i\), increasing its
label by any positive integer removes all terms linear in its
letter from the shifted numerator. At the unraised implicit
zero its new normalized character therefore has coefficient
one on \(Z_l\), since the coefficient from the old displacement
is retained. The denominator cannot alter this conclusion,
because at \(z_l=0\) the numerator already vanishes on the
branch. Dividing by \(B_*\) gives \((\zeta-1)/n_i\).
At \(l=i\) the two alternatives follow by evaluating the
strings \(S_{n_i-1}\), \(S_{n_i+t-1}\) and their log derivatives.
If both vanish, the first-order movement of the two zeros
differs by
\((\zeta-1)(1/n_i-1/(n_i+t))\sum_{b\sim i,\ b\in B} z_b\),
which after accounting for the derivative ratio gives
\(t(\zeta-1)/n_i^2\) on each such letter. All retained
directional coefficients are therefore nonzero.

## 3. A path recursion without taking the logarithm of the cluster series

The shifted numerator at minimal row powers sums over the
independent selections of §2. On one exterior path associate a
positive monomial times a character \(Y_a\) to each selected
position \(a\), with sign minus. The interaction \(r_{ab}\)
on consecutive selected positions is zero if they are adjacent
in the diagram. If they meet through an inactive component,
it is the highest constituent divided by the product of their
two characters on that component. This follows by adding the
attachment weights in the Levi alternant. No component can
be encountered twice on a tree path.

For a path suffix beginning at \(b\), divide the sum with
its previous vertex \(a\) selected by the sum with it absent,
leaving the weight of \(a\) out of both sums. At minimum
powers \(Y_b^2=0\), and the quotient satisfies
\[
            R_b=\frac{1-r_{ab}Y_b R_{\mathrm{next}}}
                           {1-Y_b R_{\mathrm{next}}}
                =1+(1-r_{ab})Y_bR_{\mathrm{next}}.
\]
The recursion ends with \(R_{\mathrm{next}}=1\). Consequently
the full-path coefficient contains one factor \(1-r_{ab}\)
for each step, recovering exactly the differences of characters
in (2) of the path argument. The first step multiplies by the
raised-character factor of §2 because it can occur only once
in solving the implicit equation.

For a corrected first position \(v\), choose an inactive
neighbor \(l\) acting before it. Its own active exponent becomes
\(n_v+1\), its normalized angular highest weight becomes
\((n_v+1)\nu_v-\alpha_l\), and its sign reverses. If \(l\)
also touches the next active row that row cannot be selected
simultaneously at its minimal exponent by the column description
in §2. Thus one sets that interaction to zero, omitting the
subtracted constituent. This gives (4), with its sign from the
reversal and the factor \(1-\zeta\). When restoring original
lowering letters there is an extra angular monomial \(x_l\)
in this corrected term. The checker keeps this monomial.

## 4. Equality through a free blue neighbor

Start at the free center chosen in the path proof, let \(v\)
be a free blue neighbor, and let \(h\) be the least frontier
cost. The group of free blue vertices is chosen connected.
In a mixed E7 support each nontrivial component of all free
vertices has exactly one vertex adjacent to a nonfree active
node, as tested directly. If a tied frontier minimizer is
nonfree the preferred choice of \(i\) is this boundary vertex.

Write the shifted numerator at \(x=\zeta\exp X\) as
\(N_0+X N_1+\cdots\), with \(N_1\) a unit at vanishing exterior
letters and generic angular values. Every monomial of the
implicit solution has a surviving witness from \(N_0\). Since
the solution vanishes in its dependence on a position beyond
any deleted separating mass, the ordinary lower powers \(n_b\)
are required on the whole path to the arriving node. The
witness in §1 costs at least \(h\) extra on another arm.
On the same arm it costs at least \(h\) extra at \(v\) alone,
because the path to a red vertex must reach a frontier and
cross a further letter if that frontier is blue. At equality
the solution can involve only one witness from \(N_0\).
The first immediate activations therefore give all of \(X_h\).

For the different-arm contribution at equality, the path powers
are minimal and the other arm uses only one immediate minimizing
position at exponent \(n_b\) or \(n_b+1\). Section 2 excludes any
internal \(s_i\) throughout that rectangle. The two arm sums
factor after removal of \(i\), so their logarithmic difference
has no cross term before substitution. The factor on the path
is \(x^{n_v}-1\), with first variation \(n_v X_h\).
Division by \(n_i\) gives the first coefficient of (5).

For the same-arm contribution, a witness farther than two
steps from \(i\) would also raise the second step, which is
active because \(v\) is free. Equality therefore requires a red
\(u=v_2\) of shifted label \(h\) on the path. By the boundary
choice it is free. In the witness representative \(e_u=h\) and
\(e_v=n_v+h\), with just the cost of the pair available there.
The first action of \(u\) in time precedes the first action
of \(v\), since otherwise \(e_u\) is too large. The first action
of \(v\) attains its full budget. An internal \(s_i\) cannot
precede this action, as that would increase \(e_v\), or follow
it, since no further neighbor of \(i\) is used on this arm
and it would commute to a left Levi descent. The other positions
are minimal, and any product term using the witness has exhausted
these two row budgets in that one factor. Hence the pair acts
as a single positive entry with weight
\(y_v^{n_v+h}y_u^h\). The next position, if present, is adjacent
to \(u\), so it is incompatible with that entry. The suffix
recursion gives the negative correction
\(-(\zeta^h-1)y_v^h U_j/n_i\). Its mass monomial differs
from every different-arm contribution.

## 5. Direct checks using unreduced torus coordinates

In addition to the all-label representative test, the checker
computes the shifted numerator without Levi grouping at several
finite controls. It walks in time order through the reflection
orbit of the strictly dominant shifted weight. Positive steps
only increase each deficit. It truncates exterior powers to a
rectangle and leaves angular letters formal. After differentiation
it reduces the center exponent modulo \(m=n_i\), working over
the integers modulo \(x^m-1\). In these rectangles the proposed
displacement \(X\) squares to zero. Thus the checker can verify
\[
              m N(\zeta)+(mX)\partial_{\log x}N(\zeta)=0
\]
by plain multiplication, with no division by small character
values or by a modular specialization.

For ties the possible configurations \((S,i,v,u,b)\), where
\(b\) is the different-arm minimizing position, are
\[
 (4567,5,6,7,4),\ (14567,5,6,7,4),\ (124567,5,6,7,4),
\]
\[
 (123457,3,4,2,1),\ (123457,4,3,1,2),\ (123457,4,3,1,5).
\]
Use \(m=3,4,6\), \(n_v=2m,\ n_u=h=2\) or \(m+1\).
Test the same arm with budgets \(n_v+h,h\), deleting the other
arm. Test the other contribution with budgets \(n_v,h,h\)
at \(v,u,b\) and \(n_b=h\). When \(b\) is nonfree and \(h=m+1\),
also use \(n_b=m\). These give 84 exact tests. For the 82
two-position arrivals through a shared inactive component,
use \(n_i=3\), the first label shifted to two or three,
and the next shifted to two. These give 164 more tests.
In 58 of the 82 configurations the attachments on the shared
component coincide, so the omitted subtraction is exercised.

~~~sh
python -B tools/check_e7_all_path_review.py
~~~

The finite evaluations supplement the proof and do not constitute
a cutoff on the order of the edge root or on any shifted label.
