# Several freely varying labels and missing end nodes in E

**Subsequent result.** The [face proof](WALL_FACE_SIEVE.md) now
removes all size exceptions in the individual simple-vertex theorem.
The intermediate arguments below retain their original hypotheses.

## Statement and strategy

In E6, E7 or E8 let the zero ordinary Dynkin labels be **any nonempty
subset of the three ends**, with every other label positive. Then,
outside a finite set of weights in each type, the ordered packet
action is symmetric. Thus these families enter the
[large E classification](PRIMITIVITY_SUFFICES_E.md), including
the joint statement with central lifts over all three bases.
There is no comparability, common divisor, fixed ratio or growth
condition on the positive labels. The finite qualification is real
as a limitation of the proof. This result does not enumerate the
possible exceptions or show any exception exists.

Here \(\Phi=\chi_\lambda\), \(D\) is logarithmic differentiation
on the torus of the simply connected group over \(\mathbb C\),
and \(J=\det D^2\Phi\). The map is \(D\Phi\) with the invertible
trace normalization. The [simple vertex theorem](SIMPLE_VERTEX_SINGLE_FOLD.md)
isolates a packet swap at a distinguished vertex component for
large weights. We prove a uniform statement for **all** weights
in the stated families. After taking out that simple irreducible
component the remaining determinant has **bounded Newton widths**.
This suffices by [adjunction](WALL_ADJUNCTION.md). We need not
settle whether the remaining polynomial is a unit.

The proof extends the [regular determinant argument](ADE_REGULAR_DETERMINANT.md)
to two transverse letters at the same position. We give the local
steps, including the case of a final pair of letters at a single
position. The representation input is the Weyl character formula.
The [trace construction](https://arxiv.org/abs/math/0109066) and
[explicit torus formula](https://arxiv.org/abs/1701.01538) are
published. The determinant and monodromy arguments are project
deductions.

## 1. Coordinates and a component visible in every chamber

Write \(P_j=1+\langle\lambda,\alpha_j^\vee\rangle\).
Call the nodes with \(P_j\ge2\) active. Each missing end \(u\)
has an active neighbor \(b\), different for different ends.
At \(b\) use **two** lowering letters, belonging to
\(\alpha_b,\alpha_b+\alpha_u\). Every other active node has just
its ordinary letter. A letter of root \(\gamma\) means \(t^{-\gamma}\).
This is an integral basis of \(Q\), the root lattice. Write
\(a_l\) for the coordinates of \(\lambda\) in this basis, indexed
by letters. They are positive. At a double position the original
simple coefficient of \(b\) is split equally, by the zero label at
\(u\). The two letters are exchanged by reflection at \(u\).

In these coordinates \(f=t^{-\lambda}\Phi\) is a polynomial
starting with one plus the sum of the letters. Indeed the deficit
at an inactive end is at most that at its parent, by reflecting
and using nonnegative deficits. A deficit of total degree one
lies on one of the stated simple strings or its reflected copy.
Every determinant monomial in \(t^{-r\lambda}J\) uses at least
\(r-1\) letters by independent weights in Cauchy–Binet. The lowest
part is proportional to
\[
                         \sum_l a_l^2\prod_{k\ne l}y_k
\]
in the letters \(y_l\). This is reduced irreducible on their torus
by linearity in the reciprocals. Exactly one simple factor \(K\)
receives it. Every other factor has one vertex maximizing throughout
the open positive cost cone of the letters. Indeed for any positive
costs the minimum terms come from the same displayed sum, by the
support bound. There is no monomial common factor since every
letter can be omitted. Normalize the remaining product \(A\) to
have constant coefficient one.

The component \(K\) stays reduced irreducible on all connected
finite torus covers, by the [winding argument](RHO_MULTIPLE_MONODROMY.md).
For clarity, take positive integral costs with the maximum attained
twice or more. The resulting initial of \(K\), up to monomials,
is a sum of the corresponding reciprocal letters. A smooth torus
zero lifts on a punctured disk by the implicit function theorem,
giving a loop of those winding numbers on the smooth part. The
all-ones costs and the vectors of twos with one entry reduced to
one generate \(\mathbb Z^r\). This proves connectedness of the
lift of the smooth locus on every finite torus cover. On this same
component the simple vertex proof produces the claimed fold,
since its tangent determinant at the vertex is precisely the
displayed initial up to units.

Take an active edge \(i\), using \(x=t^{-\alpha_i}\). Put
\(d=P_i-1,\ S=1+\cdots+x^d\), \(\partial=x\,d/dx\),
\(W=S\partial^2 S-(\partial S)^2\). In the transverse letters the
constant term is \(S\). The linear coefficients are \(S L_j\),
with
\[
 L_j=1+x\ \text{at neighbors},\qquad
 L_j=1\ \text{elsewhere},\qquad
 L_j=(S-1)/(x S)\ \text{at the second letter of }i .
\]
The last entry follows from the symmetric power on the A2 face
with the inactive end. At another active node the normalized
Weyl numerator starts beyond the first power and the two possible
denominator roots give the rule. A second letter there has the
same coefficient by reflection. The lowest transverse part of
the normalized determinant is proportional to
\[
                  W\sum_{j\ne i} a_j^2\prod_{l\ne i,j} S L_l y_l .
                                                               \tag{1}
\]
For a nonzero determinant at that order two weights are on the
edge and each of \(r-2\) other letters occurs once. The squared
difference of the two edge indices produces \(W\).

Over \(\mathbb C(x)\) the reciprocal sum gives one simple
nonmonomial factor. It belongs to \(K\), as seen by taking the
further initial at \(x=0\). Reflection at \(i\) preserves the
wall valuation and acts on the transverse letters by powers of
\(x\) times themselves. Thus \(s_iK\) must carry the same simple
nonmonomial factor and equals \(K\) up to units. Reflections at
the inactive ends preserve \(K\) too. This proves Weyl stability
of \(A\) up to units. Center its Newton polytope at its vertex
barycenter. It is then the orbit hull of its dominant vertex
\(\kappa\), since each chamber has one maximizing vertex.
The inactive simple labels of \(\kappa\) vanish by the letter
symmetries. Each active label is the degree of \(A\) on that
edge. In fact the exposed edge face of the hull is the interval
from \(\kappa\) to \(s_i\kappa\), with nonzero endpoint
coefficients. This also shows that the centered polynomial,
after a monomial shift on the weight torus, is Weyl invariant.
Any constant multiplier is one by evaluation at the identity
where \(J\ne0\).

## 2. Which edge zeros could be numerous?

The restriction of \(A\) divides the coefficient gcd in (1),
since the remaining factors alone must contribute the stated
transverse order. All zeros except curvature zeros of \(W\),
string zeros of \(S\) and possibly \(-1\) are excluded. Indeed
a zero of just one transverse coefficient can be avoided by
omitting that position. Multiplicities of all nonzero roots
are bounded in terms of rank, since the strings have simple
roots and the nonzero curvature roots are simple and off the
unit circle. For the latter facts, at a string root \(W\ne0\).
Elsewhere on the circle \(\partial^2\log S>0\) by the partial
fractions of the simple roots. At a curvature zero put
\(p=\partial\log S,\ n=d+1\). The identity
\[
 \partial p=-p^2+np+(d-2p)x/(x-1)
\]
implies \(2p\ne d\) and then \(\partial^2 p\ne0\).

Only boundedly many curvature zeros per edge can occur in \(A\).
Here are details allowing the extra letter. At such a zero \(\xi\)
all \(L_j\) are units. A factor \(A\) would continue the simple
root at \(x=\xi\exp(\epsilon h+\cdots)\), with \(h\) linear in
the directions \(Y_j\) for \(y_j=\epsilon Y_j\).
Use the log Hessian of \(\log f\) plus the outer square of
the log gradient of \(\log\Phi\). Subtract
\(\partial\log L_j\) times row \(j\) from the edge row and
likewise for columns. The transverse Hessian starts with
\(\epsilon\operatorname{diag}(L_jY_j)\), the mixed Hessian
now starts at order two, and the edge Hessian at order one
has coefficient linear in \(h,Y\). The modified gradient has
constant coefficients \((\Delta,-a_j)\), where
\[
              \Delta=p-a_i+\sum_{j\ne i}a_j\partial\log L_j.
\]
Expanding the rank-one update at order \(r-1\) and dividing
by \(\prod L_jY_j\) forces
\[
          \Delta^2+\text{a linear form in }(h,Y)
                       \sum_{j\ne i}a_j^2/(L_jY_j)=0.
\]
Choose all \(Y_j\ne0\) with the sum zero. Hence \(\Delta=0\).

On \(W=0\) put \(v=S/n\). The elementary geometric sum gives
\[
 S^2=n^2x^{n-1},\qquad x=(1-nv)/(v^2-nv),\qquad
              p=(nv-1)/(v+1).
\]
Indeed \(x^n=xv^2\) gives \(p=x(1-v)/(1-x)\). Here
\(|v|\ne1\) and \(v=n\) is impossible by the equation before
division. In \(\Delta\) each derivative term is zero,
\[
          x/(1+x)=(1-nv)/(v^2-2nv+1),
\]
or \(p/(nv-1)-1=1/(v+1)-1\). This rational function of \(v\)
has uniformly bounded degree. The sum of neighboring active
heights is positive, since the active tree is connected with
at least two nodes. The quadratic in the displayed denominator
has distinct roots different from \(-1,1/n\), giving genuine
poles. Thus \(\Delta\) cannot vanish identically. This proves
the curvature assertion.

It remains to exclude roots \(\zeta\) of \(S\) of order **greater
than six**. The bound six is sufficient here. No argument for
irreducibility of the entire determinant is intended.

## 3. Moving a large string zero

Color nodes blue if \(\zeta^{P_j}=1\), red otherwise. Inactive
ends are red. A zero in \(A\) at a blue **single** position
propagates to any adjacent blue position, including a double one.

To verify this keep the two letters \(x,y\) on this A2 face
and set the other letters to zero. Let \(f_0\) be its normalized
character. In \(J\) extract the coefficient with each other
letter used once, except one omitted letter. Omit the twin of
\(y\) if present. The resulting polynomial is, up to a constant,
\[
                  f_0^r\det(D^2\log f_0)
                           \prod_l L_l^{\{x,y\}},
\]
where the log Hessian is on the face, and each included transverse
coefficient of \(f\) is \(f_0 L_l^{\{x,y\}}\). This follows by
expanding the three face rows as in the [binomial test](WALL_GEOMETRY.md).
The ratios are polynomials here. For an ordinary active transverse
node use the unit layer of the inverse denominator, and its twin
has the same coefficient. They restrict at \(y=0\) to the units
in (1) at \(x=\zeta\). The face of \(A\) divides the extracted
polynomial by transverse order. The Weyl numerator on this blue
face supplies \(x-\zeta\) in \(f_0\), simple near \((\zeta,0)\).
Thus the log Hessian determinant has pole order at most two
there. Remove a factor \(y\) from the extracted polynomial.
Its specialization at \(y=0\) has order **exactly** \(r-2\)
in \(x-\zeta\), by (1). Locally it is therefore that power
times a unit. So \(x-\zeta\) divides the face of \(A\).
The A2 Weyl group carries this root to the other simple root
and preserves the face polynomial up to Laurent units, proving
propagation.

If the blue component meets a double position, move to the
first such position and use it as center \(i\). Keep its ordinary
inactive variable \(t^{-\alpha_u}\) instead of its second letter
in the transverse calculation below. This change multiplies
that variable by a unit near the chosen edge point. The minimum
shifted label on the red frontier is \(h=1\), attained next to
the center. Otherwise pick a red neighbor of the component with
smallest shifted label \(h\), and move to an adjacent blue center.
Then \(h\ge2\). In both cases a red node exists and the minimum
is immediate at our chosen center.

## 4. Path coefficients with a pair of letters

Use the active tree, adding just the inactive leaf at the center
when the center is double. The other attached inactive leaves are
represented by their second letters. In this section a *position*
means a transverse node of this tree and includes both letters
when double. Write \(y=\epsilon Y\) for all transverse letters.
Use the analytic coordinates
\[
              w=f,\quad x=\zeta\exp X(w,y),\quad X_0=X(0,y).
\]
The zero is simple on the edge. Use the Weyl numerator divided by
the factors \(1-q/p\) at the remaining double positions with
letters \(p,q\). The resulting normalized numerator has the same
implicit zero, since the other denominator factors are units.
It is polynomial by antisymmetry before normalization, or by
multiplying \(f\) by the remaining denominator. Here a positive
root other than a removed leaf has nonnegative exponents in the
letter basis, by reflecting at that leaf or by the root string
property.

For position \(j\), put \(H_j=Y_j^{P_j}\) at a single letter and
\[
             H_j=h_{P_j}(p,q),\qquad h_n(p,q)=\sum_{l=0}^n p^l q^{n-l}
\]
at two, now using \(p,q\) for directions. Write \(U_j\) for the
product of these \(H_l\)'s along the simple path to \(j\), omitting
\(i\). Write \(v\) for the first step and
\(T_0=\sum H_k\) over the immediate minimum red neighbors.
Define the cost \(s_j=\deg U_j\) if \(v\) is red and
\(s_j=\deg U_j+h\) if blue. Every term of \(X_0\) involving
position \(j\) has degree at least \(s_j\). The terms at exactly
that degree involving it have the following form.

* For red \(v\) they are \(U_j(\zeta^{P_v}-1)/P_i\).
* For blue \(v\) they include
  \[
                  U_j\,P_v(\zeta^h-1)T_0/P_i^2.                   \tag{2}
  \]
  The only possible extra contribution in the ordinary tree is
  a constant times \(U_jY_v^h\), when \(v\) is single and followed
  immediately on this path by a red node of shifted label \(h\).
* If the first blue position \(v\) is double, necessarily \(h=1\).
  Its extra contribution replaces \(H_v\) in \(U_j\) by
  \(-pq h_{P_v-1}(p,q)(\zeta^{P_v+1}-1)/P_i\).

In particular the leading part depends only on earlier directions
and the arriving position, with the nonzero displayed coefficient.
On a double arrival it is a nonzero earlier multiple of \(h_n\),
with the possible additional nonzero multiple of \(pq h_{n-1}\)
just specified.

### Why these coefficients follow from the numerator

Here are details because assigning an independent simple-root
power to each of the two letters would give an incorrect pencil.
Use the [regular path proof](ADE_REGULAR_DETERMINANT.md), including
its first-red lower bound, in the **original simple deficits**.
A position \(j\) requires each position on its path, with at least
the indicated shifted label there. Indeed setting an intervening
variable to zero splits the numerator into parabolic factors, so
the implicit solution loses dependence on the other side. The
first occurrence of a reflection in a reduced word, acting in
time order on \(\lambda+\rho\), gives at least its shifted label,
and subsequent deficits are nondecreasing. This carries over by
implicit inversion. At a double position the original deficit is
the **total** exponent in its two letters, unchanged by dividing
out the leaf denominator. These assertions can also be read
by temporarily treating \(q/p\) as an independent parameter.

At the simple zero, terms indexed by \(\sigma,s_i\sigma\) cancel
unless \(\sigma^{-1}\alpha_i\) has a red node in its support.
In the word there is then a subsequence running back from a first
red node \(k\) to the first step \(v\) on its path. This follows
by tracking new support in the reverse word on \(\alpha_i\).
At each step along that path the deficit is at least the sum of
the shifted labels from there to \(k\), including both ends.
Indeed reflecting at \(b\) replaces its deficit \(d_b\) by
\(P_b-d_b+\sum_{l\sim b}d_l\). Choose the first step at \(k\),
then greedily the next step at each predecessor. The prior
neighbor offset cancels the subtraction at that predecessor.
The resulting monomial ideal contains the numerator at \(\zeta\)
and hence \(X_0\). Division at a removed leaf preserves these
bounds on the counted positions.

Combine this condition with the path to \(j\) when its first
step is blue. On a different arm the additional degree is at
least \(h\), with equality only at an immediate minimum red
neighbor. On the same arm the extra cost at the first step alone
is at least \(P_k\) if \(k\) is the first red node. If the
path to \(k\) has more than two steps there is additional cost
at the second step. Thus equality on the same arm requires
\(k\) immediately beyond \(v\), of shifted label \(h\), and
on the path to \(j\) unless \(k\) is the uncounted attached
leaf of \(v\). In the latter case \(v\) is double and blue, so
the center was chosen double and \(h=1\). This gives all the
allowed total degrees.

For the actual coefficients at minimal exponents, first omit
the attached leaves. Truncate at the shifted label at each
transverse position. The normalized numerator is the signed
independent-set polynomial in the transverse shifted powers
minus \(x^{P_i}\) times that polynomial with first-step powers
multiplied by \(x^{P_v}\). Indeed two neighboring reflections
cannot both occur at their minimal shifted deficits, and the
free reflection can be placed last. The coefficient of a
squarefree connected path in the log of the independent-set
polynomial is \(-1\), by the end recursion deleting the end
or the end with its neighbor. Disconnected coefficients vanish.
This proves the red first-step formula by implicit substitution.
On a blue arm the log difference contains the displacement
multiplier \(x^{P_v}-1=P_v X_0+\cdots\) for the full path.
Insert the first term at an immediate minimum red neighbor to
get (2). Shorter implicit paths cannot reach \(j\) without a
repetition or a larger degree, exactly as in the regular proof.

To put a removed leaf back, at total exponent \(n=P_b\) of its
parent \(b\) replace the parent power by \(h_n(p,q)\). At total
exponent \(n+1\) take the coefficient obtained by **changing the
parent shifted label to \(n+1\)** in the leaf-deleted calculation,
at its minimal exponent there, and use \(-pq h_{n-1}(p,q)\).
These two rules hold for the normalized numerator and for the
implicit zero. One verification uses cosets for the leaf
reflection. Take representatives with no final leaf reflection
after the last use of the parent, commuting past other nodes.
With no leaf before the first parent, its first use at cost \(n\)
has no earlier neighbor. Pairing with the final leaf reflection
and dividing by \(1-q/p\) gives \(h_n\). With the leaf used first
it commutes to the start, contributes a sign and a factor \(q/p\),
and increases the parent label by one. Pairing now gives
\(-pq h_{n-1}\). Other original neighbors already cost at least
two if used before the parent. A repeat of the parent through an
ordinary neighbor also costs at least two extra units. For detail,
in a reduced word each increment is positive. After the first
parent at cost \(n\) or \(n+1\), each newly used neighbor contributes
at least that cost plus its shifted label. The only possible earlier
neighbor within budget is the leaf. If a second parent fits,
the intervening neighbor must be just the leaf after an initial
parent of cost \(n\), giving the A2 braid equivalent to the
leaf-first term with a final leaf. No further parent can fit.
This proves the two rules on the numerator. Its terms independent
of the parent are unchanged by the label shift, and \(2n>n+1\).
Thus implicit substitution obeys the same rules to these degrees.
This also justifies using the rules successively at different
double positions. In particular the attached-leaf exception on
the blue first step is exactly the red formula with shifted label
increased by one.

## 5. The matrix seen at each cost

We detail the analytic-factor test. Write \(B=\partial f\),
\(B_*=B(\zeta,0)\ne0\), evaluating the former at \(x(w,y)\).
Primes on angular expressions below mean log differentiation
at fixed \(w\). Heights \(a\) in this calculation are the
coefficients appropriate to the current letters, so undo the
split at \(i\) when its second letter was changed back to the
original inactive variable. In the log frame whose angular
vectors keep \(f\) fixed, the Hessian divided by \(t^\lambda\)
has lower block \(-B X''+w vv^t\) with \(v=a_{\rm ang}+a_i X'\)
and mixed column \(-B(v-g)+a_i wv\), \(g=(\log B)'\).
As in the [row proof](STRETCHED_ROW_DETERMINANT.md), shear by
adding \(\eta w v_j\) times the first vector to angular vector
\(j\), taking the regular root of
\(1+2\eta(-B+a_iw)+\eta^2 wH_{11}=0\).
This makes the lower block \(-B X_0''+wT\), where
\[
 T|_{w=0}=(\log B)''-gg^t+(vg^t+gv^t)/2 .
\]
The full mixed column tends to \(-B_*a_{\rm ang}\).
All angular corrections use at least one letter. Modulo the
height direction the leading \(T\) on ordinary positions is
\(\epsilon D\), with \(D_{ll}=L_l(\zeta)Y_l\), by the transverse
linear coefficients. Indeed \(X_0\) has no ordinary linear
term, so \(\log B\) has linear coefficient \(L_l\) there.
If the inactive leaf at the center is present, \(X_0\) has
nonzero linear term there. Pivot first at this unique cost-one
position. Its first layer in \(T\) is immaterial.

At a cost \(s>1\) denote the remaining letters (cost at least
\(s\)) by \(T_s\). Put \(w=\epsilon^{s-1} Z\).
Take \(M\) on these letters block diagonal, zero on later
positions and equal to \(B_*\) times the angular log Hessian
of the leading displacement from Section 4 on each arriving
position. Then, if at least two letters remain, the leading
determinant equation is
\[
                a^t\operatorname{adj}(ZD-M)a=0,                   \tag{3}
\]
using the remaining heights. Equivalently restrict the pencil
to the hyperplane \(a^\perp\). To see this, in the leading
angular perturbation discard terms with a height factor by
restriction. Earlier diagonal blocks of \(-B X_0''\) are
invertible at their order, as also verified below. A mixed
entry reaching a later block has at least that block's order
in \(X_0''\). At the current cost every such mixed entry into
the remaining block is therefore \(O(\epsilon^s)\), including
the \(wT\) contribution. Earlier pivots do not change the
leading remaining angular block or the limiting mixed heights.
The first diagonal entry can acquire poles from those pivots,
but of order strictly less than \(s\), hence does not enter
(3). This proves the assertion also when some cost gaps are one.

After removing the transverse power \(\epsilon^{r-2}\), (1)
shows the exact number of roots near \(w=0\), namely \(r-2\)
or \(r-3\) if the center is double. In the latter case omit
another transverse letter in (1), so the exceptional layer is
present and does not vanish at the edge point. Its nonvanishing
accounts for the first pivot. For general directions, at each
nonfinal ordinary cost (3) gives as many simple nonzero roots
as there are arriving letters. At the last cost it gives one
fewer. This will be verified below and accounts for the entire
count, lifting simple roots by the implicit function theorem.
If \(A\) has the edge zero, preparation in \(w\) selects a
nonempty collection by a monic equation analytic in all the
transverse letters. At the earliest selected cost, the selected
nonzero leading roots must form a monic factor over the rational
direction field. Indeed scale the prepared polynomial and take
its initial, dropping zero roots. **Every coefficient in the
sum of the selected small roots must also be polynomial in the
directions**, since the prepared trace is analytic in \(y\).
We will contradict this by a pole.


## 6. Nonfinal arrivals

Put \(P(Z)=\det(ZI-D^{-1}M)\) on the arriving letters only.
The arriving generalized eigenvalues are nonzero and distinct
generically, and every eigenline pairs nontrivially with the
height covector. This is immediate for single letters, as each
eigenvalue uses its own variable to a positive power with a
nonzero earlier coefficient. For a pair \(p,q\) the displacement
at that step has the form
\[
           C h_n(p,q)+E pq h_{n-1}(p,q),\qquad n=P_j\ge2,
                      \quad C\ne0.                                  \tag{4}
\]
The second term is present only for an immediate blue double
position. Both entries in \(D\) have the same multiplier \(L\)
and both heights are the same. Drop harmless scalars and let
\(q\to0\) in \(D^{-1}M\). With \(E=0\) its limit is
\[
                p^{n-1}\begin{pmatrix}n^2&0\\n-1&1\end{pmatrix}.
\]
Its two eigenlines pair nontrivially with \((1,1)\). For general
\(E\) the new terms have higher \(p\)-degree and the same test
works near \(p=0\). This also shows neither eigenvalue can be
identically constant in these variables. Blocks use separate
arriving directions.

Write \(W_0=\sum_{\rm later} a_l^2/D_{ll}\).
After removing zero roots (3) is proportional to
\[
 W_0 P(Z)+Z P(Z)a_{\rm arr}^t(ZD_{\rm arr}-M_{\rm arr})^{-1}a_{\rm arr}.
\]
This is irreducible of degree the number of arrivals over the
direction field. Indeed \(W_0\) can rationally replace one later
variable. The expression is primitive linear in \(W_0\), since
the displayed matrix scalar has genuine poles at every eigenvalue
by the pairing test. Its constant coefficient is nonzero.
The sum of the roots has a pole at
\[
             \Sigma=\sum_{l\in T_s}a_l^2/D_{ll}=0
\]
provided that
\[
                  {\cal R}=a^t D^{-1}M D^{-1}a\ne0 .               \tag{5}
\]
This follows by expanding the resolvent at infinity, giving
\(\operatorname{tr}(D^{-1}M)-{\cal R}/\Sigma\). Condition (5)
involves no later variable. A pair makes it automatic. Its term
has a genuine \(1/q\) pole since the coefficient of \(q\) in
(4) is \(Cp^{n-1}+Ep^n\).

With single arrivals the noncancellation is as in the
[regular argument](ADE_REGULAR_DETERMINANT.md). For precision,
each label \(P_j>2\) gives a positive power of its own arriving
variable. If all are two, terms on red first arms use just their
preceding path factors. Distinct paths have distinct multidegrees,
and equal paths give the same phase and layer multiplier. This
includes the immediate positions of equal label. Terms on blue
first arms use a blue first variable, since an immediate blue
would require label greater than six. Retain their part with an
immediate minimum red variable from (2). Pure arm terms cannot
interfere and equal preceding paths again give equal phases.
For a double earlier position the minimum homogeneous polynomial
in (4) is nonzero, or specialize its second letter to zero to
read the same nonzero monomial. Squared positive heights cannot
cancel like terms. This proves (5). The pole, with all letters
nonzero, excludes any selection at this scale.

## 7. Final arrivals at distinct positions

The final positions are leaves of the tree rooted at the center.
Their leading coefficients use only earlier variables and their
own letters. We work over the field of earlier directions.

### Single letters only

There are at most three final positions. One contributes no new
root. For three, put \(b_l=a_l^2/D_{ll}\), \(p_l=M_{ll}/D_{ll}\).
The quadratic \(\sum b_l\prod_{j\ne l}(Z-p_j)\) is irreducible.
Indeed divide by \(b_3\), put the third variable at zero and
equalize \(p_1,p_2\) at nonzero directions. The discriminant
has nonsquare lowest term on varying the eigenvalue difference
and the third variable. In detail, after centering at the common
nonzero eigenvalue the first-order two-by-two perturbation is
diagonal in the free difference plus a rank-one term in the third
variable, with both off-diagonals nonzero. This follows by
restricting to the height hyperplane, eliminating direction 3.
Its diagonal pencil entry is \(Z D_{33}+O(Y_3^2)\). The initial
discriminant is therefore a square of a linear form with nonzero
difference coefficient plus a nonzero multiple of \(Y_3^2\).
The two roots are simple and nonzero generically. Their sum
has the pole (5) on \(\Sigma=0\). Indeed with any label above
two let the associated letter tend to infinity, keeping a second
fixed and the third bounded and nonzero there. With all labels
two use the noncancellation just proved, independent of the
final variables.

For two distinct single leaves the root is the nonzero quotient
\[
      \frac{a_2^2 M_{11}+a_1^2 M_{22}}
                 {a_2^2 D_{11}+a_1^2 D_{22}} .
\]
Cancellation requires the same shifted label \(t\) and proportional
earlier coefficients. No two such leaves have the same parent.
Indeed the original three E ends have distinct neighbors, and
a node becoming a leaf by deleting an attached end has two
letters. If both first steps are red, compare the distinct
preceding paths. If both are blue, compare the terms containing
an immediate minimum red variable, again with distinct preceding
paths. In this last comparison an earlier double blue first
step may have an extra term in (4), but that term does not use
the minimum red variable. With one blue and one red arm, the
blue preceding path must be empty since its first variable is
absent on the red side. Hence the blue leaf is immediate and
\(t\) is divisible by the order of \(\zeta\). The other preceding
path must then consist of just the unique minimum red neighbor,
by (2). Even if it has two letters, its first homogeneous
polynomial is the same on both sides. The coefficient ratio is
\(t/P_i\) by (2), after removing the common path factor. The
two layer multipliers are \(1+\zeta\) and 1. Cancellation would
therefore require \(|1+\zeta|^t\) rational. All conjugates of
\(2+\zeta+\zeta^{-1}\) are positive, so their \(t\)-th powers
being equal makes the number rational. This is impossible at
order greater than six. The root consequently has a pole.

### At least one double position, and another position

Choose a double position \(p,q\), with displacement (4).
We prove that all roots of (3) must be selected together. Eliminate
the \(q\)-coordinate by the height relation. At \(q=0\) the
remaining pencil is block diagonal, the first scalar eigenvalue
being
\[
                          B_* C n^2 p^{n-1}/L .
\]
All other eigenvalues are distinct nonzero generically, independent
of \(p\), and their eigenvectors have nonzero height pairings by
Section 6. Thus the final equation has the required simple nonzero
roots generically.

Work over the algebraic closure of the other directions, with
\(p,q\) still free. At \(q=0\) make the first eigenvalue equal
to any one of the others by varying \(p\). This is a simple
crossing in \(p\). The coefficient of \(q\) in the off-diagonal
coupling to the chosen eigenvector is nonzero. In fact use
\(M-ZD\) and set \(Z\) to the crossing value. Up to the nonzero
height pairing divided by the common height at the double position,
the coupling is the coefficient of \(q\) in the \(qq\) entry
minus that in the \(pq\) entry. It equals
\[
       B_* \big[(2-n-n^2) C p^{n-1}+(1-n) E p^n\big].
\]
This is nonzero because the crossing value varies with the other
position's own independent variables. In an eigenbasis for the
other blocks each corresponding \(D\)-norm is nonzero, by
simplicity and nonsingularity of \(D\). Eliminating the noncolliding
directions does not change the first-order two-by-two perturbation.
Hence the local quadratic discriminant has lowest form the square
of a linear form with nonzero \(p\)-difference coefficient plus
a nonzero multiple of \(q^2\). It cannot be a square. This
forces the two colliding roots into the same factor. To make
this last step explicit, the restricted leading matrix of \(Z\)
is invertible at the crossing. A monic factorization over the
rational function field extends over its normal local ring by
integrality. Other roots split off in the completion by simplicity.
Reducing on \(q=0\) identifies exactly the two indicated factors
in the split polynomial there. They must be assigned together.
Repeating this for every other eigenvalue forces all roots together.

Their sum again has a pole on \(\Sigma=0\). Fix \(p\) generic,
send \(q\) to zero and choose a letter at another position of
order \(q\) to impose that equation. The term of order \(1/q\)
from the chosen pair in (5) has a nonconstant coefficient in \(p\).
All other terms of that order are independent of \(p\), since
the leading ratio of the two small letters is fixed by their
heights and layer multipliers. This proves nonvanishing on the
denominator and rules out selection.

## 8. A single final double position

The remaining root is proportional to
\[
           \frac{(\partial_p-\partial_q)^2
                          (C h_n+E pq h_{n-1})}{L(p+q)},
                  \qquad \partial_p=p\,d/dp.
\]
For even \(n\) its first numerator has nonzero value on \(p=-q\).
For odd \(n\) the same holds for the second numerator if \(E\ne0\).
These are the alternating sums of squared exponents on a string
of even degree \(l\), equal to \(l(l+2)\). The second case uses
\(n\ge3\). Thus we need only treat odd \(n\ge3\), \(E=0\).
This excludes an immediate blue double arrival because the
explicit extra coefficient there is nonzero.

Here is the relative next-order test. Write \(a>0\) for the
common height. Suppress the common scalar \(B_*\), or incorporate
it into both \(C\) and \(C'\). The leading quotient is
\[
 R_0=C\,(\partial_p-\partial_q)^2 h_n/(L(p+q)).
\]
At the next order of \(X_0\) the part of degree \(n+1\) in the
final letters is \(-C' pq h_{n-1}\) by the shifted-label rule.
If the position is immediate it is red and
\(C'/C=(\zeta^{n+1}-1)/(\zeta^n-1)\). If it is not immediate
and the first step is red, \(C'=C\). For a nonimmediate position
on a blue first arm compare just the term involving an immediate
minimum red variable. Its coefficients in \(C',C\) agree by
the connected-path calculation. Indeed increasing only the last
label does not change the first-step multiplier, and any term
using the contrasting immediate red variable at the required
degree must use exactly the path and that one neighbor. It
therefore suffices below to take \(C'/C=1\) in the nonimmediate
comparison.

Evaluate at \(p=1,q=-1\), keeping just degree \(n+1\) in these
last letters in the next numerator before division. The
perpendicular to the two mixed heights uses
\((a-\epsilon Lq,-a+\epsilon Lp)\) through first order, up
to a common unit and terms irrelevant to that degree. This
follows from \(v-g\) in Section 5 and \(\log B\) starting
with \(L(p+q)\) on the last letters. Write \(g_2\) for their
pure square coefficient in \(\log B\). Then
\[
 (L,g_2)=
 \begin{cases}
 (1+\zeta,(1+\zeta^2)/2)&\text{immediate},\\
 (1,1/2)&\text{otherwise}.
 \end{cases}
\]
Indeed the normalized numerator after division at the leaf has
no term of final degree one or two involving that position
since \(n\ge3\). The inverse denominator gives the coefficients
from the roots on this A or A2 attachment, including its leaf.
There is no root with two copies of the parent on this small
chain. A mixed \(pq\) term would in any event have zero
height-difference derivative. This proves the coefficients also
for \(\log B\), since the displacement uses that position first
in degree at least three.

For clarity, the contributions to the required numerator,
written as \(N_1-R_0 D_1\), are
\[
 \begin{aligned}
 R_0(1,-1)&=C(n+1)((n+1)^2-3)/(2L),\\
 N_1&=2a L C n(n+1)+a^2 C'(n^2-1),\\
 D_1&=8a^2g_2+4aL^2 .
 \end{aligned}                                                     \tag{6}
\]
The first equality differentiates the divisible numerator once.
It uses \(\sum_{k=0}^n(-1)^{n-k}(2k-n)^3
=(n+1)((n+1)^2-3)\). For the second, the correction to the
perpendicular contributes twice its pairing with the leading
Hessian. This uses the corresponding first sum \(n+1\) and
homogeneity of degree \(n\). The other term comes from the
even degree \(n-1\) and the minus sign before \(pq\).
The last equality uses the pure log square terms and the same
perpendicular correction on the diagonal linear terms.

No earlier elimination changes this degree comparison. Here are
the order details. At final cost \(s\ge n\), first pivot on the
edge and one final letter, a unit two-by-two pivot. Represent
angular vectors perpendicular to the mixed column by adjusting
that last letter. The correction from the unit pivot uses two
angular last-letter entries of order at least \(s\), on the
restricted directions, so does not contribute at \(s+1\).
Equivalently perform the restriction first, using the actual
mixed column to remove its rank-one couplings. In the sheared
block \(w=O(\epsilon^{s-1})\), and replacing \(T\) by its
\(w=0\) value changes angular entries by \(O(w^2\epsilon)\).
On the mixed hyperplane the term
\(-gg^t+(vg^t+gv^t)/2\) disappears at \(w=0\).
At degree two in the final letters only the indicated log
denominator squares survive, besides common units multiplying
the leading equation. Terms using an earlier letter in this
second-order log expansion have final degree at most one.
On \(p+q=0\) the continuation \(R_0\) has final degree \(n-1\).
Mixed entries between the remaining final direction and earlier
directions at order \(s\) have final degree at least \(n\)
there. Indeed the displacement requires \(n\) final powers and
the perturbation uses \(R_0\) times the diagonal linear term
in a final letter. The earlier block inverse has order at worst
\(1-s\) by the invertible successive pivots. Its leading term
at that order uses no final variables. Thus even a gap of one
gives final degree at least \(2n>n+1\) in this Schur correction.
This also explains why restricting only the **support** of the
leading equation would be insufficient in this case.

For cancellation (6) requires
\[
 \frac{C'}{CL}=
 \frac{(4g_2/L^2+2/a)((n+1)^2-3)-2n/a}{n-1}.                  \tag{7}
\]
For a nonimmediate leaf the left side is 1 and the right side
is strictly larger. For an immediate leaf apply the automorphism
of the cyclotomic field carrying \(\zeta\) to \(e^{2\pi i/d_0}\)
with \(d_0>6\) its order. Heights are rational. On the left
\(|(\zeta^{n+1}-1)/(\zeta^n-1)|\le2\), since the nonzero
denominator is at least \(|\zeta-1|\). Also \(|1+\zeta|>1\).
On the right \(4g_2/L^2=2\cos(2\pi/d_0)/(1+\cos(2\pi/d_0))>2/3\).
The remaining \(1/a\) contribution is positive and already
\((2/3)((n+1)^2-3)/(n-1)>2\).
This rules out cancellation. The next coefficient must have
a pole, excluding the last possible selection.

## 9. Conclusion

We have bounded the number of possible roots, counted with
multiplicity, of every edge restriction of \(A\), independently
of the labels. Hence the dominant vertex of its centered polytope
is bounded and so are all its Newton widths. For sufficiently
large weights the entire distinguished simple component is
internal to the partition generated by packet transpositions.
Indeed the single isolated vertex meridian fixes that partition
pointwise on blocks, so its index two is internal, and the
component is irreducible. Equivalently this can be checked at
a general point of the same prime, since ramification index is
a valuation invariant. If there were more than one block,
[adjunction](WALL_ADJUNCTION.md) would make the width of that
component strictly smaller than \((r-1)\) times the weight-hull
width in each fixed nonzero direction. The whole determinant
has width \(r\) times that width up to a bounded error. This
contradiction proves the theorem. Nothing here claims a specified
cutoff for the isolated vertex meridian or excludes every bounded
extra factor.



