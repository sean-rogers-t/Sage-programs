# The exact threshold for an odd end return

Use the [two-end family](A_STRICT_LIFT_ENDS.md) with ordinary labels
\((1,\ldots,1,d)\) on \(SL_N\), \(d>0\) even,
\(N\equiv2\bmod4,\ N\ge6\). Put \(m=N-1,\ C=d+1\),
\(H=m(m-1+2d)/(2N)\), \(g=\gcd(N,NH)\) and \(q=N/g\).
Here \(g\) is even and \(q\) is odd. This note supplies the missing
small-label side of the [parity calculation](A_STRICT_LIFT_POLAR.md).

**Theorem.** The order \(E_+\) for the small singleton is odd exactly
when \(C\ge H\). Consequently the meridian of the end \(h_N=0\)
gives a nonzero two-primary central translation exactly when
\[
                        d\ge (N^2-5N+2)/2.
\]
The opposite order \(E_-\) is always even by the polar calculation.
This is a criterion for the end meridian. A zero bit here would not
exclude a nonzero bit on a different hyperplane.

The argument for \(C<H\) uses the earlier project
[prime reduction](FIXED_EULER_ROTATIONS.md) and the
[boundary Euler formula](BOUNDARY_EULER_ROTATIONS.md).
A useful way to retain contributions from singular angular loci
without listing resolutions is to apply proper pushforward to
nearby cycles. For this input see
[Achar–Riche, Proposition 9.1.4](https://riche.perso.math.cnrs.fr/central.pdf)
and the [constructible-function description](https://math.univ-cotedazur.fr/u/parus/publis/porquerollescours.pdf).
The application here is a project deduction.

## Nearby Euler form of one oriented order

For any primitive ray \(v\) of an effective torus use a toric chart
\(\mathbb A^1_r\times A\) at its open orbit. Here \(r\) has order one
and \(A\) is the angular torus. Take the closure of the graph of the
scalar potential into \(\mathbb P^1\) in this chart. Let
\(\psi(y,u)\) denote the nearby Euler characteristic of \(r\)
on this graph at \(r=0\), angular point \(y\) and scalar value
\(u\), extending by zero off the graph. This is the Euler
characteristic of a small local Milnor fiber over nonzero \(r\).
For general finite \(c\ne0\) one has
\[
 E(v)=(-1)^{\dim A}
              \int_{A\times(\mathbb C\setminus\{c\})}\psi(y,u)
                                                    \,d\chi_c .      \tag{1}
\]
Indeed use a complete toric model containing this chart and resolve
the scalar graph with normal crossings boundary, isomorphically on
the torus. Proper pushforward for nearby cycles computes \(\psi\)
from the resolution. Over the indicated chart the nearby Euler
function upstairs equals \(\kappa\) on an open component with order
\(\kappa v\), and zero at a crossing. This follows at once from a
monomial equation for \(r\), since a crossing gives a positive-dimensional
torus factor in the local fiber. Every open component with this
order maps into the chart, as seen by a transverse arc with this
order vector. Thus (1) is the boundary Euler formula. In particular
no smoothness of the angular zero set is required.

The calculation is local in the angular coordinates. A change of
radial coordinate by a unit leaves the nearby Euler function unchanged.
This follows by the same resolution argument with identical orders.
Multiplication of the potential by an analytic unit rescales the
finite graph coordinate \(u\) by its limiting unit value. The
identification is an analytic change on a graph neighborhood.

## Repeated letters and analytic normal form

From now on take \(C<H\). Write \(m\) in binary. Pin the last letter
and identify angular letters in groups of the powers of two in that
expansion. By the [permutation reduction](A_STRICT_LIFT_REDUCTION.md)
this preserves \(E_+\bmod2\), since \(x_N^g\) is invariant and has
order \(m\). There is one letter of mass one and all other angular
letters have masses divisible by four. Mass counts original letters
at that position. The valuation vector stays primitive, with
\(s=r^q\) locally, \(s\) the ratio of the small singleton to one
chosen angular letter. The independent angular ratios still parametrize
the entire angular torus. Indeed their kernel before the central
quotient consists of a common angular scalar, the singleton then fixed
by determinant. It is connected and remains connected after quotient.

Group angular letters by equal limiting squares. For each group fix
a sign list relative to a representative, and call a group mixed if
both signs occur. Index the mixed groups by \(i\), with masses
\(a_i,b_i\) of the two signs. Put
\[
 t_i=a_i+b_i,\quad d_i=t_i-1,\quad r_i=a_i b_i,\quad
 e_i=r_i-d_i=(a_i-1)(b_i-1).
\]
Use the forms \(R_i,S_i\) of the two-end note on the centered squared
offsets of the group, with repetitions given by the masses. Write
these variables as \(z_i\). By the polynomial interpretation,
repeated letters mean restriction of a polynomial, including the
divided differences. Their homogeneous degrees are \(r_i,e_i\).
Centers and outside parameters remain free. If no group is mixed
there is a pole at the central angle and no finite contribution.

For a mixed configuration the scalar has local form
\[
  r^{-B} U(r,z,y)
       \left(\prod_i R_i(z_i)+
        r^D\sum_i S_i(z_i)\prod_{j\ne i}R_j(z_j)\right),\qquad
           B=qH,\quad D=qC .                                       \tag{2}
\]
Here \(y\) denotes the free coordinates with their central values,
and \(U\) is a unit. To check this, first use independent angular
letters \(x_i\) before identifying them. Formula (5) in the two-end
note with small letter \(s\) gives, up to a constant,
\[
 s^{-H}\prod_i\frac{x_i^{C-H}}{x_i-s}\prod_{i<j}(x_i+x_j)
 \left(1-s^C\sum_i x_i^{-C}
 \frac{\prod_{j\ne i}(s^2-x_j^2)}
      {\prod_{j\ne i}(x_i^2-x_j^2)}\right).                          \tag{3}
\]
Split the rational sum into mixed-cluster weighted reciprocal products
and an analytic remainder by the divided-difference argument of the
two-end note. Factor the resulting regular \(1+O(s^C)\) out of the
parenthesis. Apply the analytic interpolation change from that note
to normalize the reciprocal products. The coordinate substitution
is the same function on every member of a given cluster, so it
preserves all repeated-letter diagonals. Its restriction has invertible
linear part. This proves (2). In each mixed group the scalar of that
linear part satisfies \(L_i^{d_i}=1/V_i(0)\), with \(V_i(0)\)
the limiting unit of the reciprocal-product coefficient. These
coefficients are rational functions of the centers with nonzero
values on each stratum.

## Which configurations can survive modulo two

First remove \(U\) by the finite graph-coordinate change. The nearby
Euler function for the remaining model is constructible in the scalar
variable \(u\). It depends only on the repeated-letter sign pattern.
The omitted unit changes the evaluation variable to \(u/U(0,0,y)\).
For a single pattern, if this function modulo two is constant on
\(\mathbb C^\times\), every angular point of the pattern has the same
contribution in (1). In general there is a constant contribution and
additional terms supported on equations
\[
                         U(0,0,y)=c/u_j                            \tag{4}
\]
for finitely many nonzero exceptional values \(u_j\). Indeed
integration over the entire affine \(u\)-line is unchanged by scaling.
Only deletion of \(c\) can introduce this dependence.

The following steps show that these additional terms can be
discarded modulo two for \(C<H\).

1. The model has a scaling with weight one on \(r\) and \(D/d_i\)
   on each variable of \(z_i\), clearing denominators if needed.
   Thus if
   \[
                         B\ne D\sum_i r_i/d_i,                     \tag{5}
   \]
   the scaling moves any nonzero value of \(u\) to any other.
   It multiplies the radial variable by a nonzero constant and
   preserves the nearby Euler characteristic. The function is
   constant there even integrally.
2. If some mixed block has odd total mass, both \(r_i,d_i\) are
   even. Negate all offsets of this block in (2) after removing the
   unit. This involution fixes \(r,u\) and preserves the model.
   Modulo two a local Milnor fiber has the Euler characteristic of
   its fixed locus, by taking an invariant ball and pairing the
   complement of the fixed locus. On nonzero radial fibers this
   just sets \(z_i=0\). For \(e_i>0\) the resulting scalar is zero
   identically. For \(e_i=0\) it is a constant times
   \(r^{D-B}\prod_{j\ne i}R_j\). If there is an additional factor,
   rescale it to move between all nonzero finite \(u\). Otherwise
   the pole \(D-B<0\) leaves no finite points. In all cases the
   function is constant modulo two on \(\mathbb C^\times\).
3. Suppose every mixed block has even total mass and equality holds
   in (5). Each sign mass in those blocks is divisible by four,
   since the unique mass-one letter cannot belong to a mixed block
   of even total mass. Every \(d_i\) is odd, and \(r_i\) is even.
   Thus \(B=D\sum r_i/d_i\) is even. Choose the mass-one angular
   letter as the pinned ratio \(1\). On the stratum of limiting
   angular ratios, pass to a cover taking \(q\)-th roots of the
   relevant letters and \(d_i\)-th roots in \(L_i\). This is a
   finite étale cover of odd total degree. On it the limiting unit
   in (2) is a square of a regular invertible function.

   To verify the square assertion, (3) first contributes powers
   \(C-H-1\) of the letters, which after taking \(q\)-th roots
   have exponent \(q(C-1)-B\), even. Every cross factor between
   distinct original compressed positions occurs with exponent
   equal to the product of their masses, even. For a mixed opposite
   factor converted to a difference of squares, the divided-out
   nonzero factor has that same even exponent. Factors internal
   to a compressed letter of mass \(l\) contribute a power
   \(\binom l2\) of twice its value, even for \(l=1\) or \(4\mid l\).
   The normalization of \(R_i\) contributes \(L_i^{-r_i}\), again
   an even power. The regular factor removed in the parenthesis
   of (3) has limit one. Constants have square roots.

   Computing after this cover is permissible since the total local
   contribution is intrinsic and unchanged modulo two by odd-degree
   pullback. If the limiting unit is \(W^2\), the Euler characteristic
   of (4) upstairs is even for general \(c\). It is the sum for the
   two fibers \(W=\pm\sqrt{c/u_j}\), which have equal Euler
   characteristics by constructibility away from finitely many values.
   This argument uses finitely many patterns, so one general \(c\)
   suffices.

For a fixed partition by squares and relative signs, the remaining
constant contribution modulo two is unchanged by reversing the signs
in any one group. Indeed in the divided difference normalization one
may always call the sign of a chosen representative positive. Thus
(2) is the same model. For \(p\ge2\) different square groups, the
limiting angular configuration of a fixed relative pattern is a
covering of degree \(2^{p-1}\) of the corresponding configuration
of distinct nonzero squares up to common scaling. Its Euler
characteristic is even. All these strata therefore contribute zero
modulo two. This argument uses the Euler characteristic of the whole
cover, without requiring a single-valued choice of all square roots.

Only a single mixed group containing all \(m\) original angular
letters remains. This mass is odd, so step 2 applies. On its fixed
locus \(z=0\) the scalar is identically zero for both sign masses
greater than one. This gives a single radial graph with nearby
Euler contribution one at zero. If one sign has mass one, then
\(e_i=0\) and there is only the pole, giving zero contribution.
Writing \(l\) for the number of binary digits equal to one in \(m\),
the number of unordered mixed sign patterns with both masses
greater than one is \(2^{l-1}-2\), even. Indeed one mixed split
isolates the unique mass-one letter, and \(l\ge2\). This completes
the proof for \(C<H\). The other side follows from the independent
[polar computation](A_STRICT_LIFT_POLAR.md).

## Direct control

For \(m=2^k+1\) the reduction leaves one angular ratio \(x\)
with the only possible mixed limit \(x=-1\). In a local angular
coordinate \(z\) vanishing there, (2) is a unit times
\[
             r^{-B}(z^{m-1}+\gamma r^D),\qquad \gamma\ne0 .
\]
For \(B>D\) the normalized tangential derivative equation requires
\(z^{m-2}=O(r^D)\), so \(z^{m-1}=o(r^D)\). The radial derivative
then has the uncanceled pole from \((D-B)\gamma r^{D-B}\).
For \(B\le D\) the one-variable rule in the end note gives \(m-2\).
Thus this fixed-torus control sees the jump directly. Discarding
the equality case in the nonzero range would change the answer.
