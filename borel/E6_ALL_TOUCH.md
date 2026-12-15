# Nonreal string roots next to a missing label in E6

## Conclusion

Use the notation and complementary product \(A\) of
[the edge calculation](E6_ALL_EDGES.md). In the mixed nonsimple
E6 supports suppose an active \(i\) has an inactive neighbor.
**No nonreal zero of \(1+x+\cdots+x^{d_i}\) is an edge zero
of \(A\).** There is no bound on any of the positive labels.
The argument is a project deduction. It uses the Weyl numerator
and determinant calculations of the
[terminal proof](WALL_TERMINAL.md) and the
[extension to several letters](WALL_SIMPLE_VERTEX.md).
Here the tangent cone need not be simple.

The idea is to continue the edge zero along all the adjacent
inactive components first. At a general point of this larger
face the log Gauss derivative already has full tangential
rank. The remaining pencil has independent letters except for
two kinds of small configurations. We give the exceptions
explicitly and prove the required exclusions for arbitrary
parameters. In particular we do not replace a common inactive
component by independent copies.

## 1. First enlarge the face

Let \(B\) be the connected component of \(i\) after removing all
other active nodes. Use \(x\) on \(i\), \(z\) in the other
simple lowering letters of \(B\). Put \(N=d_i+1\).
Write \(f\) for the full character with its highest monomial
removed, \(f_B\) for this normalized character on \(B\), and
\(\zeta^N=1,\ \zeta\ne\pm1\). We may use any algebraic conjugate
of \(\zeta\) when testing an identity forced by the determinant.
In particular use \(\zeta=\exp(2\pi\mathrm i/m)\) with \(m\)
its order. A hypothesized factor need not itself be rational.
The determinant, edge, and all equations determining the moving
root have rational coefficients, so an automorphism of the
complex numbers gives a factor at the indicated conjugate.

There is a unique analytic zero \(x=\zeta\exp X_B(z)\) of
\(f_B\) near this corner. For \(l\in B-\{i\}\), let \(Z_l\)
be the product of the letters on the path from \(i\) through
\(l\), omitting \(i\). In \(X_B\) every term involving \(l\)
is divisible by \(Z_l\), and
\[
                      [Z_l] X_B=(\zeta-1)/N.                    \tag{1}
\]
Indeed omission of any intervening letter separates the
character, and the squarefree path term is the first path
coefficient from [the numerator argument](ADE_REGULAR_DETERMINANT.md).
Directly on the path the character is \(h_{N-1}\) on the vector
letters \(1,x,xz_1,\ldots,xZ_l\). The term containing the last
letter contributes \(x(1+\cdots+x^{N-2})=-1\) at the edge.
Thus \(D_z^2 X_B\) in log coordinates is generically invertible.
Order by distance from \(i\) and divide row \(l\) by \(Z_l\).
At zero the resulting matrix is triangular with the indicated
nonzero diagonal.

Here are details on divisibility before using this zero.
Write \(E\) for the other active positions. Center their letters
\(y_j\) off the inactive components outside \(B\), called
residual components, with angular variables \(u\). As usual this
can be done on a monomial cover. Their first ratios in \(f\) are
\[
     L_j(x,z) P_j^*(u).
\]
Here \(L_j=1\) for a position not meeting \(B\), and otherwise
is the normalized fundamental character at the attachment in
\(B\). The other factor is the centered product at the residual
attachments. This follows by taking the roots of grade one
at \(j\) and no other exterior active grade in the denominator.
The numerator has no such term. At the corner \(L_j=1+\zeta\)
for attachment at \(i\), and is one otherwise.

Let \(b=|B|\), \(k=6-b\). In the initial of degree \(k-1\) in
the outside masses, the determinant after stripping monomials
is proportional to
\[
  G_B f_B^{k-1} h^t\operatorname{adj}\left(
       D^2_{y,u}\sum y_j L_jP_j^*\right)h,\qquad
  G_B=f_B^{b+1}\det D_B^2\log f_B .
 \tag{2}
\]
Here \(h\) is the exterior height covector with mass entries
\(a_j\) and angular entries zero. This follows by choosing
\(b+1\) weights on the face and \(k-1\) first layers, or by
the log Hessian and gradient square. At positive masses and
angles the latter exterior Hessian is positive definite after
absorbing \(L_j\) into the masses. The normalized \(G_B\)
divided by \(\prod_{l\in B-\{i\}} Z_l\) is a unit at
\((\zeta,0)\). To see the monomial divisibility use the path
basis \(e_i,\operatorname{path}(i,l)\) and expand the bordered
volume on its last \(b-1\) rows. A nonzero deficit coordinate
on row \(l\) requires the entire path. At minimum take exactly
one such deficit for each row, and two remaining weights on
the edge. The coefficient is proportional to \(W T^{b-1}\)
from that edge and the shorter strings. It does not vanish
here. This also proves generic nondegeneracy on \(f_B=0\)
without using log coordinates on a zero.

The restriction of \(A\) when all exterior masses vanish divides
each coefficient in (2). Each such coefficient separates in
\(B\) and residual angular variables since the mass degrees
fix the powers of the \(L_j\). The factor with constant one
therefore also separates. If its edge vanishes at \(\zeta\),
the above unit test shows it vanishes along \(X_B\) at general
\(z,u\), with positive multiplicity. In particular this is
already impossible if \(k=1\). For larger \(k\) we keep
\(z\) general close to zero and take limits in \(z\) **after**
deriving identities for the exterior directions.

## 2. The deformation at the larger face

Use \(w=f\) as a coordinate in place of \(x\), solving
\(x=\zeta\exp X(w,z,y,u)\), and put \(X_0=X(0,z,y,u)\),
\(B_*=\partial f_B(\zeta\exp X_B,z)\ne0\).
For an attachment \(l\in B\) and positive integer \(t\) write
\[
 C_l(t)=f_{B,+t\omega_l}(\zeta\exp X_B,z)/B_* ,
 \tag{3}
\]
using the normalized character with the **added** highest
weight on \(B\). The functions are nonzero. More precisely,
\[
\begin{array}{ll}
 l\ne i & C_l(t)=Z_l((\zeta-1)/N+O(z)),\\
 l=i,\ \zeta^t\ne1 & C_i(t)=(\zeta^t-1)/N+O(z),\\
 l=i,\ \zeta^t=1 & C_i(t)=t(\zeta-1)\sum_{b'\sim i,\ b'\in B}z_{b'}/N^2
                         +O(z^2).
\end{array}                                                     \tag{4}
\]
For the first, drop an intervening letter to see divisibility.
At the path monomial in the Weyl numerator the increased shifted
label at \(l\) prevents any use of that position. Thus only the
motion (1) remains, with denominator units canceling. Equivalently
on setting the last position to zero the normalized polynomial
is the old character on the shorter path, and changing the
denominator only multiplies its zero by a unit. The other two
identities follow from the edge string and the derivative of
(1) under replacement of \(N\) by \(N+t\).

First suppose every residual component is a chain attached at
one end to a single active position, with at most one such
chain per position. At each position the mass with its tail
is expressed as the list of letters along the initial segments
of the tail, beginning with the simple root. This is an integral
basis on the exterior positions and all exponents are nonnegative
by reflection of the tail, as in [the tail proof](WALL_SIMPLE_VERTEX.md).
In the list the individual heights are equal, summing to
\(a_j\). The coefficient \(L_j\) applies to each letter.
Continue to denote the full exterior height vector by \(h\).

Root the exterior active trees at \(B\). For an active \(j\)
use the active path \(j_1,\dots,j\) from \(B\), starting next
to \(l\in B\), and put \(t_v=P_v\). Give each exterior letter
order one, with independent directions. The first term of
\(X_0-X_B\) involving position \(j\) has cost \(s_j=\sum t_v\)
along this path and equals
\[
                C_l(t_{j_1})\prod_{v\ {\rm on\ path}}
                       h_{t_v}(\text{letters at }v).              \tag{5}
\]
Here \(h_t\) denotes complete symmetric degree \(t\).
For the proof first use just a single mass at each position.
Setting any path letter to zero removes the dependence, and
the first possible mass exponent is the shifted label.
In the Weyl numerator truncated at these exponents the allowed
exterior active sets are independent sets. Two adjacent
reflections cannot both occur at their smallest increments.
Reading the Weyl word in time order, each such first reflection
can commute to the start since no earlier neighbor is allowed.
Summing the remaining Weyl group on the retained diagrams
gives the indicated shifted character on \(B\) when \(j_1\)
is selected, and the complete functions on the tails.
This also proves the rule for lists, by keeping the total
degree at each position. In solving the implicit equation the
coefficient along the path is positive times the displayed
ratio with multiplier exactly one. In fact the ratio of the
independent-set polynomial deleting the first two positions
to that deleting the first one, with negative activity at each
vertex, has coefficient one on the product of the successive
activities after the first. This follows from the end recursion
\(1/(1-u R)\). Implicit corrections to the first ratio would
repeat the initial mass, so cannot enter this coefficient.

### Pencil test with a tangential pivot

Write the letters as \(\epsilon\) times their directions. At
successive costs \(s\) take \(w=\epsilon^{s-1}Z\).
On the remaining letters of costs \(\ge s\), put
\[
 D=\operatorname{diag}(L_j\,\text{direction}),\qquad
 M=B_*D_{\log}^2(\text{terms (5) of cost }s).
\]
In \(M\) differentiate only at the arriving positions
and put zero on later positions. Then the leading determinant
on this scale after previous pivots is, up to units,
\[
                     \det_{\ker h}(Z D-M).                      \tag{6}
\]
The statement also holds before changing from masses and
angles to letter coordinates, with \(D\) the log Hessian of
the first layer. We detail why the extra face variables in
\(B\) do not change the test.

In the log frame keeping \(w\) fixed on the remaining variables
write \(B_1=\partial f\), \(g=D_{\log}\log B_1\),
\(v=a_{\mathrm{ang}}+a_iD_{\log}X\) including all variables
other than \(x\). Up to a unit, use the shear in
[the terminal proof, §5](WALL_TERMINAL.md). The lower block
is \(-B_1 D_{\log}^2 X_0+wT_1\) with
\[
 T_1|_{w=0}=D_{\log}^2\log B_1-gg^t+(vg^t+gv^t)/2 .
\]
The mixed column starts at \(-B_1(v-g)\). For exterior entries
\(v=h+O(\epsilon^2)\), \(g=O(\epsilon)\) at \(w=0\), and the
linear term in \(\log B_1\) is exactly the first ratio by
differentiating \(f_B(1+\sum y_jL_jP_j^*)\) at its zero.
In particular the contraction on the mixed hyperplane uses
only the log Hessian term there. One may pivot on the edge and
one remaining letter of nonzero height, adjusting every other
direction to be perpendicular to the **actual** mixed column.
This is a unit two-by-two pivot. The corrections to the
restricted block have two factors from the adjusted last-letter
row, which is of order at least \(s\) on these directions.
For this estimate note that the shear eliminates the \(vv^t\)
term identically, and \(v-g\) differs from the actual mixed
direction, up to a unit, by \(O(w)g\) in that frame. This
last assertion follows by substituting the shear into the
mixed column. In particular with a retained face variable
there is no surviving order-\(w\) cross term with a height
factor after restriction at \(w=0\). Terms of order \(w^2\)
with a free exterior index after restriction have an extra
exterior letter or are multiples of the annihilated height.
Equivalently, at zero exterior letters the only dependence
of the Hessian on an exterior log direction is through the
highest monomial height, for **every** \(w\).

The retained tangential block has an invertible order-zero
limit by (1). Its mixed entries with the remaining directions
are \(O(\epsilon^s)\) by (5), by the first ratios and the
mixed-hyperplane restriction. It does not affect (6).
Earlier exterior blocks are invertible at their own order
by (5) and positivity of complete-function Hessians at
positive letters. Each mixed entry with the remaining
directions has order at least \(s\), so these eliminations
also preserve (6). As in the terminal proof this gives one
root per new letter through the nonfinal steps, and one fewer
on the last. Count with multiplicities by the scaled
polynomials, or use simple-root lifting when simple. The
total is \(k-1\), precisely the number of small roots from
(2). A factor through \(X_B\) would select a nonempty subset
by monic preparation in \(w\). At the first selected scale
it must give a monic factor over the direction field, and
every coefficient of the selected root sum in \(\epsilon\)
must be polynomial in the exterior directions. With separate
angular variables this means polynomial in the masses,
regular at angular points where the initial leading coefficient
of the factor is nonzero.

## 3. Excluding selections in the letter case

We give the adaptations of
[the terminal tests, §§6–8](WALL_TERMINAL.md) and
[the spectral proof, §4](WALL_SIMPLE_VERTEX.md).
All constants depending on \(z\) are taken in the meromorphic
germ field. Pole tests can equally be made with general small
fixed \(z\), since the failure of an identity is open.

* At a nonfinal cost the unrestricted arriving pencil has
  simple nonzero eigenvalues with every eigenvector coupling
  to the heights, by the complete-function calculation in
  the spectral proof. Independent mass scales separate different
  positions. A later reciprocal direction is free in the
  rank-one determinant formula, so the nonzero polynomial in
  (6) is irreducible over the direction field. Its trace has
  a pole on \(\sum h_j^2/D_{jj}=0\) provided
  \(h^tD^{-1}MD^{-1}h\ne0\). A multiple-letter block gives
  a pole in this last expression when one of its letters
  vanishes. For singles of shifted label greater than two
  the corresponding term uses its own arriving variable.
  If all are shifted two group by preceding path. Distinct
  nonempty paths have different multidegrees, and at equal
  paths the coefficients are equal up to positive heights.
  With no preceding path the coefficients before the positive
  height factors are \(C_l(2)/L_j^2\). For attachment at
  \(i\) the limit is nonzero and the same for all such terms.
  All other attachments start in distinct monomials \(Z_l\)
  with the same coefficient by (4). This proves noncancellation.
* If several final positions occur and one is multiple, the
  joining argument of the spectral proof applies verbatim.
  Eliminate a letter there and specialize it to zero. Each
  remaining eigenvalue of that block meets each eigenvalue
  of a different block by varying the scales. The first coupling
  (5) of that proof is nonzero. This connects all the roots
  by the nonsquare local discriminant test. The trace has a
  pole by varying another letter of the multiple position on
  the reciprocal denominator. Constants multiplying a block
  here are nonzero and independent of its own letters.
  When the only final position has at least three letters,
  the compressed-diagonal test at equal letters and the
  contraction at \(1,\ldots,1,-1/(d'-1)\), where \(d'\)
  counts those letters, give irreducibility and a trace pole
  by the same proof.
* At most three final positions can occur, since they are
  terminal in the diagram rooted at \(B\). For three singles
  use the quadratic of [the regular proof](ADE_REGULAR_DETERMINANT.md).
  At the third direction zero the first two roots cross
  simply, with nonsquare discriminant under the third
  perturbation. The trace pole follows by sending a direction
  of shifted label greater than two to infinity on the
  denominator, or by the preceding noncancellation at label
  two. A sole final single supplies no new root.

Two boundary tests require more detail.

### A final pair of singles

Write their directions as \(Y,Z'\), their heights as \(a,b\)
and first ratios as \(L_y,L_z\). For the unique ratio in (6)
to have no pole at \(b^2 L_yY+a^2 L_z Z'=0\), the final shifted
labels must coincide, say \(t\), with
\[
       b^2 C q^t +a^2 C'=0,\qquad q=-a^2L_z/(b^2L_y),             \tag{7}
\]
where \(C,C'\) are the two coefficients of the diagonal entries
of \(M\), including earlier path products. For \(t=2\) this is
impossible by exactly the noncancellation above.

The preceding paths in (5) must agree by the independent
variables. Two different final singles are original ends, so
they cannot have a common parent in E6. Thus both are directly
attached to \(B\), at different nodes. By (4), the only
remaining possibility has one attached to \(i\) and one to an
inactive \(b'\) adjacent to \(i\), with \(b'\) the only
inactive neighbor of \(i\) and \(\zeta^t=1\). Otherwise their
first monomials or linear forms are different.

For cancellation the following function must be constant:
\[
              \frac{C_i(t)}{C_{b'}(t)}
                 \left(\frac{L_{b'}}{L_i}\right)^t.              \tag{8}
\]
Here subscripts on \(L\) designate the attachment. Set all
retained variables other than \(x,z_{b'}=v\) to zero. The
normalized A2 numerator with shifted labels \(n,k\) is
\[
 A(n,k)=1-x^n-v^k(1-x^{n+k})+x^n v^{n+k}(1-x^k).
\]
The curve is \(A(N,1)=0\). The ratio of the two \(C\)'s
is \(A(N+t,1)/A(N,1+t)\), thus through degree one
\[
                  \frac{1-x^t}{1-x^N}x^N(1-xv).
\]
Indeed the numerator difference from \(A(N,1)\) is
\((1-x^t)x^N(1-xv)+O(v^{N+1})\), the other denominator
is \(1-x^N+O(v^{t+1})\), and \(t,N\ge3\).
The two linear factors in (8) are \(1+v+xv,1+x+xv\).
The value of (8) at zero is \(t/[N(1+\zeta)^t]\).
For \(m=3\) this has sign \((-1)^t\), contrary to the
sign \((-1)^{t+1}\) required by (7). For \(m\ge4\)
the log derivative of (8) at zero, multiplied by
\(2N(1+\zeta)/\zeta\), is
\[
       2Nt(u+1)-N(u+2)+t(2-u),\qquad u=\zeta+1/\zeta.
\]
It is strictly positive since \(0\le u<2\). This excludes
all final pairs of singles. Using just the last two terms of
the regular-edge proof without this comparison could miss
the effect of an inactive predecessor.

### A single final position with two letters

Denote its height per letter by \(a\), shifted label by \(t\),
and directions by \(p,q\). Let \(C\) be the coefficient of
\(h_t(p,q)\) in (5) with all earlier factors included.
Its angular equation is the ratio of the log second difference
of \(C h_t\) to \(L(p+q)\), up to the common \(B_*\).
For even \(t\) the numerator at \((1,-1)\) is nonzero.
For odd \(t\ge3\) we need the next coefficient. In final degree
\(t+1\) the next displacement is
\[
                    -C' p q h_{t-1}(p,q)-E h_{t+1}(p,q).
 \tag{9}
\]
With earlier active predecessor \(C'=C,\ E=0\).
For direct attachment at \(l\) we have
\[
 C=C_l(t),\qquad C'=C_l(t+1),\qquad
 E=\begin{cases}
    0 &l=i,\\
    z_l f_{B,+(t+1)\omega_l-\alpha_l}(\zeta\exp X_B,z)/B_* &l\ne i .
 \end{cases}
\]
To check (9), at the first reflection in the arriving node
its cost can increase by one if an adjacent shifted-one
node acted first. The tail gives the
[usual shifted-label correction](WALL_TERMINAL.md), since
\(s_j s_{\rm tail}\) gives the partition \((t,1)\).
When \(l\ne i\) is in \(B\), the word \(s_j s_l\) gives the
second displayed coefficient, now with the unaltered tail
string of degree \(t+1\). These are all the possibilities.
Indeed after quotienting on the left by the retained Weyl
group, each additional letter in a reduced expression costs
at least its shifted label at a transverse position, by the
inversion-root expansion. For an earlier active path, work at
its minimum positions as in (5). A preceding active neighbor
cannot increase the arriving deficit just by one. The extra
tail calculation leaves its contribution on the earlier path
unchanged. Implicit products repeating the arriving letter
have degree at least \(2t\).

In the second case \(E/C\to1\) when all retained letters
tend to zero, interpreting this as a limit along equal scale
with general directions. Indeed the new label at \(l\)
is \(t-1\), while its predecessor receives one additional
unit. The shortest changed path in the numerator ratio is
now the preceding one, with coefficient \((\zeta-1)/N\)
by (4), including the case where the predecessor is \(i\).
The extra factor \(z_l\) restores \(Z_l\). Also \(C'/C\to1\)
for \(l\ne i\).

Let \(g_2\) be the pure square coefficient in the exterior
part of \(\log B_1\) at \(w=0\). The pole test of
[the terminal proof, §8](WALL_TERMINAL.md), including (9),
requires
\[
 \frac{C'}{CL}-\frac{(t+1)(t+3)E}{(t^2-1)CL}
       =\frac{4g_2}{L^2}\frac{(t+1)^2-3}{t-1}
                         +\frac{2(t+2)}a .                     \tag{10}
\]
In detail, evaluate on \(p=1,q=-1\) the coefficient of
relative order one and final degree \(t+1\), keeping the
continued leading ratio
\(C(t+1)((t+1)^2-3)/(2L)\). The correction to its denominator
is \(8a^2g_2+4aL^2\), using the adjusted perpendicular
\((a-\epsilon Lq,-a+\epsilon Lp)\). The numerator correction is
\(2aLCt(t+1)+a^2 C'(t^2-1)-a^2 E(t+1)(t+3)\).
The last term is the even alternating second moment of
\(h_{t+1}\). Earlier pivots cannot change this comparison.
At order \(s\) with a final entry the displacement contains
\(t\) final powers, and the perturbation on that line has
the leading ratio of degree \(t-1\) times a final letter.
Thus even an earlier inverse of order \(1-s\) can only
contribute final degree at least \(2t\) at order \(s+1\),
as detailed in the cited proof. The retained tangential
inverse is bounded. Higher terms in \(w\) do not contribute
since \(s\ge t\ge3\) and the angular part after adjustment
vanishes with the exterior letters. Common scalar perturbations
of the leading equation cancel on the line.

If not attached at \(i\) itself, take the limit at the
corner. Then \(L\to1,\ 4g_2\to2\), the left side is at
most one and the right side is strictly larger. If attached
at \(i\), \(L\to1+\zeta,\ 4g_2\to2(1+\zeta^2)\) by the
denominator strings. The left side diverges if \(\zeta^t=1\).
Otherwise its limit is
\[
                 \frac{\zeta^{t+1}-1}{(\zeta^t-1)(1+\zeta)} .
\]
For \(m\ge5\) the absolute value is at most \(2/|1+\zeta|\)
by the shortest chord. The right side exceeds two since
\(2\cos(2\pi/m)/(1+\cos(2\pi/m))> 4/9\) and the remaining
multiplier is at least \(13/2\).
For \(m=3\) the limit is zero or one while the right side
is negative by \(3a>t-1,\ t\ge5\), using the Cartan equation
and the terminal tail.

For \(m=4\) take \(\zeta=\mathrm i\).
Only \(t\equiv1\bmod4\) is possible since the right side
is positive. Retain just one inactive neighbor variable \(v\)
of \(i\). Here \(L=1+x+xv,\ 2g_2=1+x^2+x^2v^2\) by the
A-chain denominator, and
\(C'/C=A(N+t+1,1)/A(N+t,1)\) with the numerator of (8).
The two nonconstant expressions \(C'/(CL)\) and \(4g_2/L^2\)
have derivatives at zero
\[
            -(1+\mathrm i)(N+t-1)/(2N),\qquad -2(1+\mathrm i)/N.
\]
Use \(x'/x=(\mathrm i-1)/N\). Equation (10) would force
\(N=3t+13+4/(t-1)\). As \(t\ge5,\ t\equiv1\bmod4\),
the only integral possibility is \(t=5,N=29\), impossible
since \(4\mid N\). This completes the letter case.

## 4. The two remaining configurations

Classify the residual components after growing \(B\) as in §1.
The [diagram and scalar check](tools/check_e6_all_touch.py)
checks this list for all 45 supports and every choice of \(i\),
including mirror images. In each description \(j\) is adjacent
to \(B\) and \(t=P_j\).

### One outside position with two private chains

This occurs for \(14,i=1\) or \(34,i=3\), up to diagram symmetry.
The remaining position 4 has two private chains of lengths one
and two. Use centered letters \(U,V\) for the defining modules
in sizes two and three. The mass equation removes the mass
direction in (6), giving just the angular Hessian pencil of
\[
       h_t(U)h_t(V)\quad\text{against}\quad h_1(U)h_1(V),
\]
up to nonzero scalars. Indeed the same independent-set
calculation uses the two Weyl characters at the assigned mass.
At \(U=1\) the one-dimensional root from the first chain is
proportional to \(h_t(V)/h_1(V)\). It has a pole at a general
zero of \(h_1(V)\). Modulo the elementary sum the complete
function of degree \(t\ge2\) is nonzero by the generating
function \(1/(1+e_2 s^2-e_3s^3)\). The two-dimensional
pencil on the other chain has no nonempty monic factor by
the last-multiple test in §3.

For precision about these pole arguments, the coefficient
ring for a selected monic factor can invert the angular part
of \(A\) from (2). For 14 the possible power on the private
A1 chain does not vanish at the identity. No power on the
private A2 occurs for either support by the
[vertex result](E6_ALL_VERTEX.md). The A2 pole test uses
the full vector letters of that position, while here we
have centered letters. The contrast pencil has irreducible
local initial at \(V=1\) also on the product-one torus.
The compressed diagonal variables acquire just the trace-zero
condition, with the eigenvalue variable supplying the missing
common translation. Its trace pole at
\((1,1,-1/2)\) persists after common rescaling to product one.
A monic selection specializes at \(U=1\) with unchanged
degree, since the leading determinant is generically nonzero
there. The scalar with a pole cannot be selected, and the
remaining quadratic cannot be selected either.

### A shared A1

The list of (support, edge) up to symmetry is
\[
       (145,5),(146,1),(146,6),(1245,5),(1246,1),(1246,6),
\]
where redundant symmetric entries may be retained.
The nearest active is \(j=4\). An inactive A1 with centered
letters \(U\) links it to a further active \(k'\). The node
2 is either another inactive A1 with letters \(V\) attached to
4, or another active \(l\) attached directly to 4. There are
no other remaining positions. Denote the masses by \(p,q,r\)
on \(4,k',l\), respectively, and set \(P=h_1(U)\).
The first exterior ratio sum is
\[
   LpP h_1(V)+qP \quad\text{or}\quad LpP+qP+r .
\]
The first displacement uses just position 4 and is proportional
to \(p^t h_t(U)h_t(V)\) or \(p^t h_t(U)\).
The active child behind the shared component cannot occur
earlier. Dependence on any child requires the 4 deficit.

At cost \(t\) apply (6) on the kernel of the exterior heights.
After absorbing constants, take the remaining parameters
positive. The displacement Hessian is positive definite on
the variables of \(p,U\) and, when present, \(V\).
Call this subspace \(E'\) and its form \(M'\).
Projection from the mixed hyperplane onto \(E'\) is onto.
Simultaneously scale \(q,r\) by \(\tau>0\), with \(r\)
absent in the first case. Eliminate the kernel of this
projection, on which the scaled form is positive definite.
The nonzero pencil on \(E'\) becomes
\[
                        M'-Z(D'+\tau H'),
\]
where \(D'>0\) is from the first mass and \(H'\ge0\).
Its kernel for \(H'\) consists of just the \(V\)-direction
in the first case, and is zero in the second. Indeed a zero
requires all child log masses and the \(U\)-direction to
vanish. The height condition then kills the parent log mass.

The first-scale roots stay bounded as \(\tau\) tends to
infinity. Any monic selection has polynomial coefficients
in the masses so would have constant roots in \(\tau\).
A constant root requires an eigenvector in \(\ker H'\) by
the same differentiation as [the shorter-string test](E6_ALL_EDGES.md).
The \(V\)-direction cannot work generically. At \(U=1\)
vary the log letter in \(V\) near zero. Relative to the
\(VV\) ratio at identity the ratio in the mixed mass-\(V\)
row tends to \(t\) times that value by homogeneity. This
contradicts proportionality since \(t\ge2\). This argument
rules out every first-scale selection.

When there is no further active besides \(k'\), the three
nonzero roots already exhaust \(k-1\). Otherwise they account
for two of three. The remaining angular direction is already
pivoted at cost \(t\). In the two remaining mass entries
the displacement leading coefficients at their respective
costs \(t+s\), where \(s\) is the child's shifted label, are
up to the same nonzero earlier coefficient
\[
  h_t(U)h_s(U)-h_{t+s}(U)\quad(k'),\qquad h_t(U)\quad(l).
\]
Indeed on adjacent active nodes the two minimal reflections
cannot occur together. Separated by the A1 they can occur,
shifting its weight by \(t+s\) instead. Subtracting that term
from the implicit product gives the first coefficient.
The two first ratios are \(P,1\). If the costs differ, the
first nonfinal pole test in §3 excludes selection. For equal
costs cancellation in (7) would require the first coefficient
to be proportional to \(P^s h_t(U)\), impossible since its
highest Laurent power cancels while the function is nonzero.
The mixed terms with the already pivoted angular variable are
of the current order at worst, so this calculation is unchanged
by that pivot. This finishes the proof.

## Independent scalar checks

The [checker](tools/check_e6_all_touch.py) reconstructs the
component types on the diagram, verifies the two-attachment
derivative and fourth-root obstruction from geometric series,
and checks path coefficients and the extra term in (9) by
a second method. These tests supplement the arbitrary-label
argument.

~~~sh
python tools/check_e6_all_touch.py
~~~
