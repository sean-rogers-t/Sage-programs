# Invariant-line audit and the only E6 column that can disappear

## Result

Keep the settings of the [invariant line theorem](INVARIANT_LINE_MONODROMY.md).
Fix **arbitrary homogeneous basic generators** of the adjoint quotient
in E6 and vary any one of them on a general line in those coordinates.

* **Every nonzero rotation column other than the 27 orbit survives.**
* The 27 orbit also survives for moving degrees **5, 8, 9 or 12**.
  In degrees **2 and 6** it can depend on the choice of generators.
  The exact polynomial test is in §4.
* Thus the line restricts the total space by at most **one** dimension,
  even for a list of arbitrary length. Deleting the 27 column only
  costs that dimension when the column was independent of the rest.
  The full zero-total group and the independent Weyl marking survive.

This is a project deduction. In particular the claim about every
other column does not need an enumeration of the actual escape
hyperplanes. It uses the basic invariant degrees, Weyl roots,
and the project's rotation and inertia theorems. I found no gap
in the main line argument. Here are the audit details, the general
orbit proof, and an independent calculation of the minuscule equation.
See the [exact checker](tools/check_invariant_line_audit.py).

## 1. Geometric checks

1. The tangency expansion uses the log gradient of the character,
   up to constant scale. It tests the **actual** irreducible
   distinguished branch. The [strict determinant and monodromy
   results](STRICT_EXCEPTIONAL_MONODROMY.md) put the vertex fold
   there. Local tangency does not require every point of an image
   sheet to be a smooth point of the algebraic image. It is an
   identity by restriction from the dense smooth open.
2. The first-order obstruction is essential if the moving degree
   is two. With the notation \(a,A,v,u,X\) of the line theorem,
   \(X(a)=c a\ne0\) would give
   \(v\cdot dX_a(u)=-c\). Homogeneity preserves the line of \(a\).
   Since \(u_i\equiv-a_i/((A-1)v_i)\) modulo that line,
   the simple poles in \(v\cdot a=0\) force every basis column
   of \(dX_a\) to be diagonal modulo the same line.
   Indeed multiply by \(v_i\) and set \(v_i=0\), avoiding all
   other poles. This works for every index by positivity and rank.
   Since \(a\) has full support the diagonal coefficients agree.
   The result on the quotient would be \(c(A-1)/A\) times identity,
   contrary to the eigenvalue \(-c(j-1)\) on each retained nonzero
   differential. This applies with special generator choices
   making all retained values zero at \(a\).
3. A general coordinate line cannot miss the reflection discriminant
   entirely, since an étale marking over the full affine line would
   supply polynomial lifts with all roots constant. That discriminant
   is irreducible here by transitivity on roots. Its horizontal
   inertia normally generates the Weyl marking. Each distinguished
   meridian contributes its full normal closure on a single packet
   factor, with trivial marking. The normal subgroup and spreading
   arguments in the [line proof](STRICT_LINE_MONODROMY.md) apply
   on the quotient coordinate chart. After obtaining the full
   simultaneous zero-total subgroup independently, the residual
   quotient on inverse sheets is elementary ternary or trivial.
   There is no homomorphism from \(W\) onto a nonzero subgroup
   of that quotient, so no remaining correlation with the marking.
4. A contributing E6 orbit equation is an invariant product of
   forms, irreducible downstairs by transitivity. Distinct such
   equations involving the moving generator give separable coprime
   polynomials over the field of retained coordinates, hence
   separate meridians at general retained values. The
   [invariant Kummer products](STRICT_ARITHMETIC_MONODROMY.md)
   give exactly the span of the retained columns and the upper
   bound. This reasoning uses a general member of the family.
5. In the principal slice the transported grading gives the largest
   parameter precisely the unique highest degree. Thus a line
   varying that invariant alone is affine in the negative highest
   root direction, including for triangular changes of generators.
   On its regular semisimple open the fiberwise identification by
   marking is exactly the conjugation identification over the Lie
   target, independent of the diagonalizer up to the Weyl return.
   The arithmetic extension on a general rational highest line
   uses only the already established cyclotomic constant action
   on the triple translations. This action is detected on each
   such line carrying the same geometric group.

## 2. Restrict the lifted coordinate field to a single reflection wall

Use E6 from now on. A nonzero column comes from \(H=\nu^\perp\)
with primitive \(\nu\) nonzero modulo the coroot lattice, identifying
weights and coweights by the metric with root lengths squared two.
Indeed each contributing order lies on the normal and its class
in the order-three quotient supplies the corresponding rotation.

Write \(X\) for the homogeneous rational vector field lifting
\(\partial/\partial p_d\), homogeneous of polynomial degree \(1-d\).
Let
\[
             \Delta=\prod_{\alpha>0}\alpha,\qquad P=\Delta X .
\]
The 36 positive roots account for the entire Jacobian of the six
basic invariants. It vanishes along every reflection wall, is nonzero
by independence, and has degree 36. Thus \(P\) is polynomial of
degree \(37-d\) and is anti-equivariant,
\(P(wy)=\det(w)\,wP(y)\).

Fix a root \(\alpha\). On \(\alpha^\perp\) this field is along
\(\alpha\), by reflection. It is not identically zero there.
Otherwise the Weyl orbit would force divisibility by \(\Delta\),
impossible by degree. Its scalar coefficient vanishes at every
intersection with a distinct reflection wall, since there the field
must be along two distinct root lines.

Here is an explicit count. Use the \(A_5+A_1\) description
\[
 \{(u;t): \textstyle\sum_{i=1}^6u_i=0\},\qquad
     \|(u;t)\|^2=u\cdot u+t^2/2,\qquad \alpha=(0;2).
\]
Let \(\bar e_i\) be the centered standard unit vectors on six
positions. The other roots are
\[
  (e_i-e_j;0),\quad
        (\textstyle\sum_{i\in I}\bar e_i;\pm1),\qquad |I|=3.
\]
One obtains this list from the adjacent A5 simples and
\((\bar e_4+\bar e_5+\bar e_6;1)\), with E6 diagram. A5 permutations,
negation and reflection give all displayed roots, including
\(\alpha\) from complementary triples. They account for all 72.
Consequently the nonzero polynomial on the wall already has
**25 distinct linear factors**, from the 15 A5 root lines and the
10 triple lines (complement gives the negative). This leaves degree
at most \(12-d\).

Suppose the orbit equation is independent of \(p_d\). Then \(X\)
is tangent to every hyperplane in the orbit on the regular locus,
so \(P\cdot\nu'\) vanishes on the hyperplane perpendicular to
each \(\nu'\in W\nu\). None is itself a root line, since a rational
weight on a root line is an integer multiple of the root (test an
adjacent simple root after moving it to a simple one).
Write \(\nu'=(u;t)\). Whenever \(t\ne0\), the wall coefficient
must therefore contain the factor corresponding to the direction
of \(u\).

These projections are nonzero and **none** is an A5 root or triple
direction. In fact \(t\) is integral and \(u\) is in the A5 weight
lattice. On each projected root or triple line the displayed
generator is primitive there, by integral differences of entries.
For all the excluded possibilities, including zero,
\(2u\) is in the A5 root lattice. Then \(2\nu'\) is in the E6 root
lattice, impossible for the nonzero order-three class.

## 3. Counting directions forces the minuscule hyperplane

There is some \(\nu'\) nonorthogonal to \(\alpha\) by irreducibility.
The preceding polynomial bound forces at most \(12-d\le10\)
projective directions among the projections of **all** such \(\nu'\).
The A5 permutations alone now require that each \(u\) is along
one of the six \(\bar e_i\). Indeed block sizes \(4+2\) give
15 projective directions, \(3+3\) is an excluded triple line,
and all other nonconstant multiplicity patterns except \(5+1\)
give more than 20 permutations before identifying proportional
vectors. The only possible proportionality between real vectors
of the same length is an overall sign.

Write one such weight as \((a\bar e_1;t)\) with \(a,t\ne0\).
Reflect in \(\beta=(\bar e_1+\bar e_2+\bar e_3;1)\).
The pairing is \((a+t)/2\) and the new last coordinate is
\((t-a)/2\). If \(t\ne\pm a\) then the reflected projection
has among the last five entries two distinct blocks of sizes
two and three. It cannot be along any \(\bar e_i\), a contradiction.
Hence \(t=\pm a\). The weight is on a minuscule line, since
\((\bar e_1;\pm1)\) pairs with every listed root in \(0,\pm1\).
These are just the two opposite minuscule orbits, giving the
**same hyperplane orbit** and the 27-dimensional determinant.
Already \(d>6\) is impossible under the verticality assumption,
since even this orbit needs the six projection factors.

## 4. Independent minuscule calculation

The following also checks the [27 determinant equation](E6_DETERMINANT_COORDINATES.md)
by direct polynomial restriction. In D5 coordinates take the
27 linear forms
\[
         4t,\quad \pm x_i-2t,\quad
          \tfrac12\sum_{i=1}^5\sigma_i x_i+t
          \quad(\sigma_i=\pm1,\ \prod\sigma_i=1).
\]
With \(x_i\) orthonormal and \(t\) perpendicular of squared norm
\(1/12\), take the D5 roots together with the signed differences
of \(4t\) and the last 16 forms. Reflection checks give this
minuscule orbit. Equivalently one may take D5 simple roots
and an attaching half root, giving the E6 diagram. The full power
sums \(P_j\) at \(j=2,5,6,8,9,12\) are homogeneous generators.
For example the checker verifies nonzero Jacobian at
\(x=(1,4,11,28,67),\ t=0\). Independence at precisely the basic
degrees gives generation by triangularity.

On the minuscule wall \(t=0\), write \(a,b,d,e\) for the first
four elementary functions of the five squares and \(c=\prod x_i\).
Set
\[
      D=d-ab/6,\qquad E=e+b^2/12-a^2 b/24,\qquad
      B=b-a^2/4,\qquad E'=E+a^4/192.
\]
Directly expanding the sums gives
\[
\begin{aligned}
 P_2&=6a,& P_5&=60c,\\
 P_6&=9a^3/4+18D,& P_8&=33a^4/16+24aD+60E,\\
 P_9&=189a^2c/2+126bc,\qquad
 &P_{12}&=-15 B^3+135 B E' +R(a,c,D,E)
\end{aligned}
\]
for a polynomial \(R\) of weight twelve, explicitly tested along
with all the other identities in the checker. Hence by triangular
changes there are homogeneous generators \(q_j\) restricting to
\[
   a,\quad c,\quad D,\quad E',\quad Bc,\quad B^3-9 B E'
\]
respectively. This makes the orbit equation, up to scalar,
\[
             q_9^3-9q_9 q_5^2 q_8-q_5^3 q_{12}=0.
\]
Indeed the expression vanishes on one wall, hence on all 27,
and is nonzero of their exact total degree.

In **any** homogeneous generators \(p\), \(q_5\) is a nonzero
multiple of \(p_5\), and each \(q_j\) has a nonzero coefficient
of \(p_j\) with the rest in smaller degrees. The \(p_{12}\)
coefficient of the orbit equation forces dependence on \(p_5\).
The \(p_9^3\) term forces dependence on \(p_9\), and the term
\(p_9 p_5^2 p_8\) forces dependence on \(p_8\).
For \(d=2,6\) the equation is independent of \(p_d\) **if and
only if** all of \(q_9,q_8,q_{12}\) are independent of it.
Indeed \(q_{12}\) cannot involve \(p_9\) by degree. Compare the
coefficients of \(p_9^2,p_9\), and then the remaining term.
These tests finish the exact criterion, including special choices
of generators.
