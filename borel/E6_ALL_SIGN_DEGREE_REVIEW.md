# Independent check of the E6 sign divisors

**Result (project deduction).** In the setting of the
[sign degree theorem](E6_ALL_SIGN_DEGREE.md) the reduced union
\(D\) has ordinary degree **at least 24**. One irreducible component
dominates every nonconstant homogeneous polynomial on the Cartan.
The latter assertion uses a single component for all the polynomials.

Use simply connected E6 over \(\mathbb C\), the ordered Cartan,
Bourbaki numbering, squared root length two and the trace normalization
of [the classification](E6_ALL_CLASSIFICATION.md). Take any nonempty
product of packet signs for distinct nonzero dominant integral weights.
Packets are counted on the tori of character lattices
\(Q+\mathbb Z\lambda\) with \(Q\) the root lattice. Only nonconical
affine ramification of the product enters \(D\). In particular the
degree bound counts distinct components with multiplicity one.
A general affine line has at least 24 distinct finite intersections
with this part of the ramification.

The inputs here are the ordinary rows of the
[triangular sign proof](WALL_E6_JOINT.md), the
[weighted specialization and fixed torus argument](E6_ALL_SIGN_AUDIT.md)
and the [comparison at the 27 conic](E6_ALL_JOINT.md), §5.
I found no gap in the sign degree argument. This review gives a
second character and rank calculation, raises the bound and checks
the 650 using the same complex poles. Section 5 gives an optional
independent replacement for the two large ambient degree inputs.

## 1. Passage from a sign to plane curves

Use the order in the sign degree theorem with \(27,27^*,650\)
last, in that order. The first included row supplies a fold whose
meridian is odd there and even in all later entries. For the 650
use §4 below. At a fold the critical locus is smooth and lies on a
unique irreducible critical component. Along a connected arc of such
points this component is locally constant. Its image closure is one
hypersurface in \(D\), since the comparison was made at its general
meridian. The sign of each packet permutation is preserved by Weyl
transport, so \(D\) contains every Weyl translate of that hypersurface.

Write \(y\) for coordinates in the fixed plane of the central D4,
\(z\) for coordinates in the orthogonal D4 space and \(P(y,z)\)
for a reduced equation of \(D\). Take the lowest nonzero part
\(P_k(y,z)\) homogeneous in \(z\), allowing \(k=0\).
At a marked plane fold the smooth local image has nonzero planar
normal, so for any \(z_0\) it contains a curve
\((y_*+O(s),s z_0)\). The coefficient of \(s^k\) gives
\(P_k(y_*,z_0)=0\). Consequently **each** coefficient in \(z\)
of \(P_k\) vanishes along **all** the marked plane images,
including their translates by the plane A2 group. Choose one nonzero
coefficient \(L(y)\). We have \(\deg L\le\deg P\).
This use of a smooth local sheet allows \(P(y,0)\) to be identically
zero and allows other sheets through the point.

For an arc \((Y,YR)\) of pole order \(h>0\), take \(R-r\) as local
parameter. Write \(L_d\) for the leading form of \(L\).
Setting \(u=1/Y\), the equation \(u^d L(1/u,R/u)=0\) implies
\(\operatorname{ord}_{r} L_d(1,R)\ge h\) by comparing the constant
term in \(u\) with all the others. For \(h=m/l\) in lowest terms
with ordinary series units, the other terms of integral order
come only from powers \(u^{jl}\), so the lower bound becomes \(m\).
For two distinct integral-order analytic graphs \(u=u_i(R)\)
the product of the two monic linear factors divides the equation.
Indeed divide by the first and evaluate at the second in the domain
of convergent series in \(R-r\). At \(u=0\) this gives the sum
of their orders. Distinct projective directions add their lower
bounds on the degree of the binary form.

Now suppose a homogeneous \(f\) of positive degree \(e\) were
constant on the marked branch. Its value must be nonzero, since
every irreducible hypersurface contained in \(f=0\) is conical.
The restriction to the plane is therefore nonzero and
\(f(1,R)\) must have order \(eh\) at \(r\). All ordinary rows
and the 650 have \(h>1\), immediate contradictions. For the 27
and dual use two directions on one component as in §4.

## 2. Height reduction for degree 24

On the selected ordinary arcs, the lowering letters vanish to
order one, the slope changes to order one and the units are ordinary
power series after stripping the leading monomial. These are the
implicit equations in §2 of the [sign audit](E6_ALL_SIGN_AUDIT.md).
For a hexagon with projected coordinates \(a,b\) in the two
outside projected roots \(\beta_1,\beta_2\), the pole order is
\[
 H=a+b=2d_1+2d_2+3d_3+4d_4+3d_5+2d_6 .
\]
An interior A2 chamber vector has six projective directions unless
its negative is in the orbit. Returning the negative to the
dominant chamber interchanges \(a,b\), hence there are three
directions exactly at \(a=b\). At equality
\(2(d_1-d_6)+d_3-d_5=0\), so \(H\) is even. For a triangle on
an end ray \(d\omega_i\) the outgoing coordinates are both \(2d/3\).
There are three projective directions, with pole order \(4d/3\).
The lower bounds on \(\deg L\) are therefore
\[
 6H\quad(a\ne b),\qquad 3H\quad(a=b),\qquad
 12d/\gcd(3,d)\quad(\text{triangle}).
\]

Below 24 the unbalanced hexagon requires \(H=3\), giving
\(\omega_3,\omega_5\). The balanced one requires \(H=2,4,6\).
At \(H=2\) we have the adjoint. At \(H=4\) the ordinary choices
are \(2\omega_2,\omega_4\), with the 650 reserved for §4.
At \(H=6\) there are either two labels of cost three, a cost
four plus a cost two, or three costs two. Imposing balance gives
\(\omega_3+\omega_5,\omega_2+\omega_4,3\omega_2,
\omega_1+\omega_2+\omega_6\).
The ordinary triangle needs only \(d=3\).
Diagram symmetry handles both dual pairs in this list.
The [adjoint branch degree 8748](E6_ARITHMETIC_MONODROMY.md)
suffices for the adjoint, or one can use §5.

## 3. The independent plane certificate

The [checker](tools/check_e6_all_plane_degree_review.py) uses
the Weyl numerator on the D4-fixed plane. For \(\nu=\rho\) or
\(\lambda+\rho\) form
\[
 N_\nu(x,y)=
 \sum_{w\in W_{D_4}\backslash W}
 \det(w)\!
 \prod_{\alpha\in\Phi^+_{D_4}}\langle w\nu,\alpha^\vee\rangle\,
 x^{[\nu-w\nu]_1} y^{[\nu-w\nu]_6},
\]
with brackets denoting simple-root coefficients. To see this,
group the alternating sum by orbits under left multiplication
by the D4 Weyl group and move off the plane
in a generic D4 log direction. For \(w\nu\) D4 dominant regular,
the D4 alternating sum divided by its denominator tends to the
D4 Weyl dimension. The D4 denominator and the constant product of
coroot heights cancel in the ratio of the two E6 sums. Thus
\(N_{\lambda+\rho}/N_\rho\) is the character stripped of the
projected highest monomial. The checker generates 270 distinct
representatives with \(w\rho\) D4 dominant regular, exhausting
\(51840/192\), and divides exactly over \(\mathbb Z[x,y]\).
The first and last rows of \(3C^{-1}\) for the E6 Cartan matrix
\(C\) give three times the projected coordinates.
On \(3\omega_1\) change the outgoing basis to
\(\beta_1,\beta_1+\beta_2\), sending deficits \((i,j)\)
to \((i-j,j)\).

In these outgoing coordinates let \(m_{ij}\) denote the resulting
multiplicities and \(a,b\) the vertex. Use the moments
\[
 M_{rs}=\sum m_{ij}\,[3(a-i)]^r[3(b-j)]^s x^i y^j,\qquad
 J=M_{20}M_{02}-M_{11}^2,\quad U=M_{10},\quad V=M_{01}.
\]
At every tested vertex \(J(0,0)=0\) and both first derivatives
are nonzero at the primes used. Thus the selected plane critical
arc is the unique series \(y(x)\) through zero. Each coefficient
is obtained by division by \(J_y(0,0)\) after using earlier
coefficients. Put
\[
 Z=x^{a+b}\left(\frac{y(x)}{x y'(0)}\right)^b.
\]
The output is \((U/Z,V/Z)\) up to a fixed invertible linear change.
The power of a unit is computed from \(qT'=bq'T,\ T(0)=1\)
for \(T=q^b\). This handles \(b=4/3\) without choosing a cubic
root of a constant. The code checks the rank of
\(U^i V^j Z^{m-i-j}\), \(i+j\le m\).
The coefficient recurrences have unit denominators at the primes
used through the stated precision. A nonzero minor thus proves
linear independence over \(\mathbb C\).

| Highest weight | Dimension | Rank at \(m=12\) | Rank at \(m=23\) |
|---|---:|---:|---:|
| \(2\omega_2\) | 2430 | 91 | 300 |
| \(\omega_4\) | 2925 | 91 | 300 |
| \(3\omega_1\) | 3003 | 91 | 300 |
| \(\omega_3\) | 351 | | 300 |
| \(\omega_2+\omega_4\) | 105600 | | 300 |
| \(3\omega_2\) | 43758 | | 300 |
| \(\omega_1+\omega_2+\omega_6\) | 34749 | | 300 |
| \(\omega_3+\omega_5\) | 70070 | | 300 |
| \(\omega_2\) (plane control) | 78 | 90 | |

The first ranks use \(x^0,\ldots,x^{179}\) modulo 1013 and 1031,
the second \(x^0,\ldots,x^{419}\) modulo 1009 and 1013.
Each column reports the same answer for both primes.
The empty cells are unused. The control is a rank over those
finite fields only. The eight full ranks at 23 rule out a
nonzero \(L\) of degree at most 23 in every indicated case.

## 4. The two complex edge calculations

For the 27 use the Weyl orbit of \(\omega_1\), for the adjoint
the 72 roots and six zeros. The checker recovers both characters
and the moments on the coroot at node 2. In particular it obtains
the transverse 650 moment by tensor subtraction, using
\(12+4st/p\) for the adjoint in the notation of the
[degree theorem](E6_ALL_SIGN_DEGREE.md), §3. The plane first
derivative in the D4 direction vanishes by symmetry, so the mixed
term in the tensor second derivative is zero.
The checker confirms \(J_A\ne0\), the two exact slope derivative
residues, the two slope quadratics and the nonzero transverse
numerators at \(B=1,C=0,\ 2A^2+A+2=0\). Permuting the actual
letters at one root gives six different nonreal slopes for each
map. The transposition of the two nonzero letters already accounts
for the conjugate root, since the roots are reciprocal.
The sets of six are disjoint.

For the 27 the smooth conic \(2s^2-3t=0\) meets \(C=0\)
transversely at both roots. In this chart the determinant-one
lift adjoins a cube root of \(AC\), which has a simple zero there.
Thus the cover of the open conic is irreducible. The general folds
on it belong to one ambient critical component and the two pole
directions occur on the same branch. Their orders in the base
parameter \(C\) are both \(2/3\). Constancy in §1 would force
two different zeros of order \(2e/3\) in a binary form of degree
\(e>0\). This proves the homogeneous assertion, including the dual
by negation. For degree one may use the
[branch degree 6480](EXCEPTIONAL_MINIMAL_MONODROMY.md) or §5.

**The 650.** The projective tuple records the effective fixed
torus exactly. At each of the six coordinate-line points the
normalized determinant has nonzero derivative with respect to
the free coordinate on the line. Along its smooth zero set the
output slope \(R\) is a local parameter, by the derivative test.
Here \(Y\) has pole order two. At nearby points in the torus the
plane Hessian has rank one, and variation of slope gives a nonzero
nonradial tangent to the critical image. Together with the
invertible D4 block this is a full ordinary fold with planar normal.

To test for a second fixed critical inverse, pull the incidence
of plane critical inverses back to the selected **source** curve
and remove its diagonal section. If the remainder dominates this
curve then its generic fiber has a closed point over a finite
extension of the source curve's function field. Extend the pole
valuation to that field.
If all three letter orders agree the projective tuple is interior.
If they are all distinct the highest term in
\(\chi_{27}\chi_{27}^*-1-\chi_{78}\) is the square of the extreme
ratio of letters. Its log gradient is nonzero with real direction.
The two cases are impossible. With exactly two equal orders,
permutation and possibly inversion put us on \(B=1,C=0\)
with \(A\ne0\) finite. There
\[
 (U,V)=2A^2(2A^2+12A+1,\ A^2+12A+2),\qquad
 J=144A^5(2A^2+A+2).
\]
The outputs never vanish simultaneously, and the determinant
leaves only the six limits already tested after permutations.
Before inversion each limiting slope picks just one point.
At this point the inverse graph of the slope on the critical
curve is unique, even under ramified base change. Inversion
preserves criticality and the slope but negates the output,
since the character is self-dual. Thus it supplies a distinct
graph that cannot meet the prescribed general value. This
excludes a dominant family of second fixed plane inverses.

At a very general nearby fold, slope variation avoids all rational
lines in the fixed plane. By [weighted specialization](E6_ALL_SIGN_AUDIT.md),
§1, invariant boundary orders are impossible. Every fixed interior
competitor must kill the same planar conormal, hence must be
plane critical. The marked fold gives weight one, so the generic
meridian is odd. This is the last row, with no later signs to
exclude. All permuted and inverted arcs give the same parity
test. In each of six directions the two reciprocal-output
graphs are \(u\) and \(-u\), of order two. Section 1 gives
\(\deg L\ge 6(2+2)=24\). This proof only needs uniqueness among
fixed plane competitors.

## 5. Optional direct tests for 78 and 27

Here is a way to certify the bound without using the exact ambient
branch degrees of those entries. It also explains how to proceed
when the degree-12 plane test has deficient rank. Use the whole
ambient equation \(P\) from §1. It is Weyl invariant. Each
reflection preserves the reduced equation up to scalar and a
negative sign would force the reflecting hyperplane into \(D\),
excluded by the definition of \(D\).

In Dynkin weight coordinates \(h\), use invariants
\[
 I_j(h)=\sum_{\mu\in W\omega_1}(\mu^t 3C^{-1} h)^j,\qquad
             j=2,5,6,8,9,12 .
\]
Their Jacobian is nonzero at \((7,19,1,3,17,4)\) by integer
reduction in the checker. Its degree is 36 and it is alternating,
so it is a nonzero scalar times the product of the 36 distinct
reflecting forms. For an invariant homogeneous polynomial \(f\),
replace one row by \(df\). This determinant is again alternating,
hence divisible by every reflecting form. Cramer's rule gives
\(df=\sum_j c_j\,dI_j\) with invariant polynomial coefficients
of degree \(\deg f-j\) whenever nonzero. Euler's identity now gives
generation by induction. Algebraic independence follows from the
Jacobian. There are 162 basis monomials of total weighted degree
through 23.

To test these, perturb the selected torus arc by multiplying
the source by the cocharacter
\[
     r=\alpha_2^\vee+2\alpha_3^\vee+
                 3\alpha_4^\vee+4\alpha_5^\vee
\]
evaluated at \(1+t\), and solve again for criticality.
Use \((t,y)=(x,y)\) at the adjoint vertex and \((t,y)=(C,A)\)
at \(B=1\) for the 27. Here the letter \(C\) is distinct from
the Cartan matrix. If \(a_\mu,b_\mu\) are the projected root
coordinates of a weight, write
\[
 (i_\mu,j_\mu)=
 \begin{cases}
 (1-a_\mu,1-b_\mu)&78,\\
 (2/3-b_\mu,2/3+a_\mu)&27 .
 \end{cases}
\]
With \(s=-\min_\mu\langle\mu,r\rangle\), put
\[
 q_\mu=m_\mu t^{i_\mu}y^{j_\mu}
                 (1+t)^{s+\langle\mu,r\rangle},\qquad
 G=\sum_\mu q_\mu\mu,\qquad
 K=\det\left(\sum_\mu q_\mu\mu\mu^t\right).
\]
These are polynomials. The target up to an overall scalar is
\(G/Z\), where \(Z=(1+t)^s ty\) for the adjoint and
\(Z=(1+t)^s(ty)^{2/3}\) for the 27. The log derivatives in the
Hessian are taken on the full torus before making the substitution.

At \(t=0\) use \(y_0=0\) for the adjoint, or \(2y_0^2+y_0+2=0\)
for the 27. We have \(K(0,y_0)=0\) by the plane block splitting
and \(K_y(0,y_0)\ne0\) by the table below. To see that the new
curve still tests the selected branch, first replace \(1+t\)
by an independent variable \(u\) near 1. There is a unique
analytic critical graph \(y=y(t,u)\). At \(u=1\) it gives the
original plane arc because the scaled transverse block is
invertible at the limit. This also follows from \(K_y\ne0\)
and the vanishing of the planar determinant. At nearby marked
folds the graph maps into the chosen branch on an **open**
neighbourhood, by uniqueness of the local critical component.
After clearing denominators the identity \(P(G/Z)=0\) on this
open set continues to the full graph near the limit.
For the 27 take \(t=\tau^3\) and a local cube root of the unit
\(y(t,u)\) to obtain analytic expressions. For the adjoint the
normalized denominator is a polynomial. Thus specialization
to \(u=1+t\) is legitimate. The denominators on that curve
are nonzero as series, as the checker also verifies.

Test each basis monomial of weighted degree \(n\) on \(G\).
For the adjoint multiply by \(Z^{23-n}\). For the 27 group
the terms by \(n\bmod 3\) because distinct classes have distinct
fractional orders in \(t\) in the original substitution.
Within each group multiply by \(Z^{d-n}\) where \(d\le23\)
is maximal in that class. Only powers of the polynomial \(Z^3\)
are needed. The ranks use coefficients through \(t^{419}\).
The 27 reductions use the indicated roots of the quadratic.
Nonzero minors at these reductions lift to characteristic zero
since the only divisions in the implicit graph use the unit
\(K_y(0,y_0)\).

| Entry | Prime | \(y_0\) | \(K_y(0,y_0)\) | Ranks |
|---|---:|---:|---:|---:|
| 78 | 1009 | 0 | 286 | 162 |
| 78 | 1013 | 0 | 278 | 162 |
| 27 | 1009 | 536 | 250 | 46 + 53 + 63 |
| 27 | 1013 | 110 | 375 | 46 + 53 + 63 |

Thus no nonzero invariant polynomial of degree through 23 can
vanish on either of the two ambient branches. Negating the
target covers the dual 27. This supplies the same lower bound as
needed in §§2 and 4 independently of the large degree formulas.

## Reproduction and scope

Run the [checker](tools/check_e6_all_plane_degree_review.py)
from the borel directory with NumPy and SymPy.

~~~sh
python -B tools/check_e6_all_plane_degree_review.py
~~~

The same calculation runs under Sage's Python. The modular arrays
use integer convolution, row operations and matrix products.
Products in the convolution steps involve fewer than 2000 terms
with residues below 1031 and are reduced before the next product.
The determinant computation encodes a bivariate monomial \(t^i y^j\)
at index \(i+w j\) with \(w\) exceeding six times the largest
individual \(t\)-degree. Thus products in all six rows retain the
two indices without overlap.

The finite ranks address the stated low-height cases. The uniform
claim uses the sign and pole arguments. No sharpness of 24 or
exact degree for general weights is asserted.
