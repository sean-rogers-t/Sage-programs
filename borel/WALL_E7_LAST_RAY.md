# E7 simultaneous signs for all irreducible representations

## Theorem

Take a finite list of distinct nontrivial irreducible representations
of the simply connected complex E7. Identify targets by the original
Springer–Cayley normalization \(d\theta(1)=1\). Then every vector
of signs of the packet permutations occurs. Packets are pairs,
central or twisted as in [the plane argument](WALL_E7_JOINT.md).

Consequently, for every list on which **individual alternating
containment on packets** holds, the joint geometric action on actual
inverse points is the direct product, over the list, of
\[
          \ker\big((\mathbb Z/2)^{p}\xrightarrow{\sum}\mathbb Z/2\big)
                      \rtimes S_p
\]
where \(p\) is the corresponding packet count. This applies on
all three bases, namely the ordered Cartan, the simultaneous Weyl
quotient and the Lie algebra. In particular one may freely mix
strict weights, fundamental rays and the additional
[effective ranges](WALL_EFFECTIVE.md).

This is a project deduction with the published inputs and geometric
conventions of [the plane proof](WALL_E7_JOINT.md). We use the
Kostant–Michor map on the torus given by Rogers's log gradient
formula. The remaining obstacle for arbitrary joint lists is
the **individual** alternating assertion on the outstanding walls.
We neither settle it here nor address arithmetic monodromy.

## 1. Plan

The preceding argument covers all supports except the highest-root
ray \(d\omega_1,\ d\ge1\). We will use the same triangular sequence
of signs up to, but excluding, its last possible entry \(\omega_7\).
We prove that **every added ray weight is even on all those meridians**.
The key point is to control real stationary slopes on the D5 edge
even when the competing ray label is arbitrarily large.

Then put \(\omega_7\), if included, followed by all the added
weights in increasing order of \(d\). On this final list compact
peaks are strictly decreasing, giving the rest of the triangular
system. Only this step requires the common target normalization.
The group conclusion follows as in Section 5 of the plane proof,
using [the individual lift argument](WALL_LIFTS.md).

## 2. A uniform D5 curvature bound

Let \(p_d(y)\) be the character of the degree \(d\) harmonics of a
ten-dimensional orthogonal vector space, on the torus with one vector
letter \(y\) and four identity letters. This is the D5 representation
of highest weight \(d\) times the vector weight. For positive real
\(y\) the second log derivative of \(\log p_d\) is strictly positive
by variance. On the negative half put
\[
             R(u)=\frac{d}{du}\log |p_d(-e^u)| .
\]

**Slope lemma.** Real torus zeros of \(p_d\) are simple. Wherever
\(R\) is defined and \(R'=0\), either
\[
                0<|R|<1/2
       \qquad\text{or}\qquad d<|R|<d+4 .
\]
In the second range \(R''\ne0\).

For simplicity of zeros see the [Chebyshev argument](WALL_DET_E6_RAY_PARITY.md).
We give details of the additional estimate. It suffices to take
\(u\ge0\), by inversion. Set \(n=d+4\). For \(5\le n<20\) we use
the [exact checker](tools/check_wall_e7_last_ray.py). The harmonic
generating function is
\[
        \sum_{d\ge0}p_d(y)t^d=
               \frac{1+t}{(1-t)^7(1-yt)(1-t/y)} .
\]
Thus at \(z=e^{-u}\) the log slope is \(d-zP'/P\) for
\[
            P(z)=\sum_{j=0}^{2d}(-z)^j
                    {d-|d-j|+7\choose 7}.
\]
The checker isolates all roots of the numerator of its derivative
on \([0,1]\) and evaluates the slope there by rational intervals.
There are none for odd \(n\) and two for even \(n\), with slopes
in \((-1/2,0)\) and \((d,d+4)\), the latter at a simple root.

### Large degrees

Take \(n\ge20\). Put
\[
 t=\tanh(u/2),\quad p=t'=(1-t^2)/2,\quad
 h=2+2\cosh u=2/p,\quad T=2\cosh(nu).
\]
By the Taylor subtraction in the cited Chebyshev argument,
\[
 p_d(-e^u)=\frac{P+\delta T}{h^4},\quad
 P=c_3 h^3-c_2 h^2+c_1 h-2,\quad \delta=(-1)^n,\quad
 c_j=\frac2{(2j)!}\prod_{\ell=0}^{j-1}(n^2-\ell^2).
\]
Thus \(P\) now denotes a cubic. Write \(W=T/P\) and use log slopes
\[
       a=(\log(P/h^4))',\qquad
       b=(\log(T/h^4))'=n\tanh(nu)-4t,\qquad
       \Delta=b-a .
\]
The elementary estimates needed below are
\[
  P>n^5,\quad -t\le a\le-.97t,\quad
             -1.1p\le a'\le-.9p,\quad |a''|\le1.5p .
\]
Indeed write \(P=c_3h^3(1-E)\) and \(D=h\,d/dh\). Its leading
relative correction \(c_2/(c_3 h)=15p/(n^2-4)\) is below
\(.038p\). Relative to this correction the next two absolute
terms are below .0076 and .00001. Thus \(0<E<.021\),
\(DE<0\), \(|D^jE|<.041p\) for \(j=1,2,3\), and
\(|D^j\log(1-E)|<.05p\) in those orders by differentiation.
Use \(h'/h=t,\ p'=-tp\) to obtain the estimates, with the first
following from \(h\ge4\).

In particular \(\Delta\ge(n-4)\tanh(nu)>0\) for \(u>0\).
Hence \(W\) increases. While \(W<1\) we have \(t<1/2\), since
at \(u=\log3\) already \(T>3^n>P\), using
\(P<c_3(16/3)^3\). While \(W\ge1\) we have
\[
       -4p\le b'\le-3p,\qquad
       \Delta>.99n-4,\qquad n(1-\tanh(nu))<p .
\]
In fact \(T>n^5\) implies \(n^2\operatorname{sech}^2(nu)<p\),
using \(p\ge e^{-u}/2\) and \(e^u<T^{1/n}\).

For odd \(n\), \(R=(a-W b)/(1-W)\) and
\[
 (1-W)^2R'=(1-W)(a'-W b')-W\Delta^2 .
\]
This is negative. For \(W>1\) use the bounds above. For \(W<1\)
and \(b'\ge0\) both terms give the conclusion directly. When
\(b'<0\), \(\tanh(nu)>.99\) follows from its formula and
\(\Delta^2>4p\) suffices.

For even \(n\) put \(q=(1+W)^{-1}\). Then
\[
 R=q a+(1-q)b,\qquad
 R'=q a'+(1-q)b'+q(1-q)\Delta^2 .
\]
Suppose \(R'=0\). For \(nu\le4\) we have
\(W<56/n^5,\ \Delta\le n^2u,\ t\ge.49u\), so \(R<0\)
for \(u>0\), with \(R'(0)<0\) by the same linear bound.
For \(nu\ge4\), \(\Delta>.99n-4\), and \(R'=0\) forces
\(q(1-q)\Delta^2\le4p\le2\), hence
\(\min(q,1-q)<.017\).

* If \(W<1\), always \(R\ge-t>-1/2\). In the remaining range
  \(nu\ge4\), \(q>.983\) and
  \[
     R-a=(1-q)\Delta\le
       \frac{1.1p+4p(1-q)/q}{\Delta}<.8/n .
  \]
  Since \(t\ge\tanh(2/n)>1.9/n\), again \(R<0\).
* If \(W\ge1\), then \(nu>4\), \(q<.017\), and at stationarity
  \(3p\le q\Delta^2\le4.1p\). Thus \(0<b-R=q\Delta<.27p\).
  Now \(b>n-4t-p\), so \(d<R<d+4\) by \(1-t\ge p\).
  To see the stationary point is simple, differentiate again,
  \[
  R''=q a''+(1-q)b''+
      3q(1-q)\Delta(b'-a')+
      q(1-q)(2q-1)\Delta^3 .
  \]
  The mixed term is negative and the last term is below
  \(-40p\) by the displayed bounds, whereas \(b''\le4p\).
  Hence \(R''<0\).

This proves the lemma.


## 3. Excluding the ray over all the earlier meridians

Take an earlier selected corner meridian, with plane height \(A\)
as defined in [the comparison](WALL_E7_JOINT.md). Its target has
pole order \(A\) in \(\epsilon\), its normal pairing pole order
\(A-1\), and its direction changes to exact first order. The
limiting target is proportional to the selected vertex. If the
meridian is odd on \(d\omega_1\) as well, Section 1 of that proof
provides real plane critical competitors with the prescribed
target and kernel. Use real curve selection as there.

In coordinates \(\beta=e_1-e_2,\ \gamma=e_2\) the new polygon
has vertices \(\pm2d e_i\). This follows by the B2 action and
the top projected weight \(2d e_1\). Thus all its edges are
equivalent. A dominant exposing direction either singles out a
vertex or exposes the edge from \(2d e_1\) to \(2d e_2\).
The vertex case is impossible because the selected leading line
is never one of these axes and an isolated leading monomial cannot
cancel.

For this edge take as radial coordinate the inverse of either
\(e_i\)-letter adjusted by a local angular power so the radial
frame is symmetric. More precisely write the two letters as
\(t^{-1}y^{1/2},t^{-1}y^{-1/2}\), using local square roots. The
angular \(y\) has a real nonzero limit. The common \(t\) can
acquire a constant phase. By the D5 edge expansion (the other
factor A1 has trivial top),
\[
                  \Phi=t^{-2d}\big(p_d(y)+O(t)\big)
\]
with analytic coefficients. The leading gradient components in
\(-\log t,\log y\) are \(2d p_d,D_y p_d\), with
\(D_y=y\partial_y\). They cannot both vanish by simplicity of
real zeros. Therefore
\[
                        2d\operatorname{ord}_\epsilon t=A.
\]
The scaled limiting plane Hessian must be singular. Its determinant
is \((2d)^2(p_d D_y^2p_d-(D_y p_d)^2)\) to leading order.
In particular \(p_d\ne0\) and the limiting angular coordinate
is negative by the slope lemma. The stationary log slope \(R\)
at that coordinate is nonzero. Thus both limiting target components
are nonzero. This already excludes every selected square, since
its leading line is diagonal before any B2 transformations.

Also \(\operatorname{ord}_\epsilon t\le1\). Indeed the normal
pairing \(f=D_v\Phi\) has order \(1-A\), suppressing constant
normalization. At these points \(D_t f=0\) holding \(v,y\)
fixed, since the projected Hessian kills \(v\). Hence
\[
    2d(t^{2d}f)=t\partial_t(t^{2d}f).
\]
The parenthesized term is analytic in \(t,y,v\) and has order
one on the arc, proving the bound. Consequently \(2d\ge A\).

Now consider an octagon with \(a<b<2a\), \(A=a+b\), and write
\(c=2a-b>0\). Its vertex \(a e_1+(b-a)e_2\) can be moved by
signed permutations of the two axes. In the radial and angular
frame the absolute angular-to-radial ratio of this vector must
therefore be \(c/(2b)\) or \(b/(2c)\). It follows that
\[
                    |R|=dc/b\qquad\text{or}\qquad db/c .
\]
The first quantity is below \(d\) and above \(1/2\) since
\(2d\ge A>b,\ c\ge1\). It is excluded. The second exceeds \(d\).

In this second range the scaled plane determinant has a **simple**
angular zero by \(R''\ne0\). Thus \(y\) varies analytically in
\(t\) on the critical arc by implicit solution. The angular-to-radial
target ratio is likewise analytic, with nonzero limiting denominator.
It varies to exact order one in \(\epsilon\), so
\(j=2d/A\) must be a positive integer, namely the first varying
power in that analytic expansion. But the slope bound gives
\[
            4>|R|-d=\frac{2d(b-a)}{c}
                         =\frac{j A(b-a)}c>2j(b-a)
\]
because \(A>2c\). This forces \(j=b-a=1\), contradicting
\(2d=A=2a+1\). Thus no fixed competitor is possible. This proves
the required evenness **regardless of how large \(d\) is**.

## 4. Ordering the final compact signs

Use the highest root \(\alpha=\omega_1\) of squared length two.
For a random weight \(\mu\) counted by normalized multiplicity put
\(X=(\mu,\alpha)\), \(\sigma^2=E X^2\). As in
[the dominance comparison](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md)
the normalized compact peak on the axis is
\[
                  H=\max_\theta E[X\sin(\theta X)]/\sigma^2 .
\]
The [wall compact theorem](WALL_FOLD_E7_PARITY.md) supplies
an odd pair meridian on a specified sheet at this height.
Against a later \(d\omega_1\) with strictly smaller peak it
is even. Indeed these later weights all have trivial central
character. Their own compact parity test uses even sign changes
in the perpendicular D6 on the effective torus, with single
fixed complexified circle. The chosen compact sheet, including
the possible minuscule choice, is stable under these symmetries
and compact conjugation because its source is on the same axis.
The weighted specialization over that sheet would force a fixed
compact inverse there. Escape is excluded exactly as in the wall
proof by a nonzero invariant order annihilating the nonzero axis
target. No such inverse exists by the strict peak inequality.
This uses no uniqueness assumption on the global critical divisor.

Here are details proving the strict ordering
\[
                   H_{\omega_7}>H_{\omega_1}>H_{2\omega_1}>
                                H_{3\omega_1}>\cdots .
\]

For the finite segment through \(11\omega_1\) use the
[exact checker](tools/check_wall_e7_last_ray.py). It computes
axis coefficients by the confluent Weyl formula as in Section 4
of the wall proof. For clarity the numerator can be formed by
summing over positive roots \(\gamma\), with \(x=\lambda+\rho\).
Use
\[
 (-1)^{17-\operatorname{ht}\gamma}
 \left(z^{(\gamma,x)}-z^{-(\gamma,x)}\right)
           \prod_{\beta>0,\ \beta\perp\gamma}(\beta,x).
\]
Only one common scalar was omitted. Indeed take representatives
transporting \(\alpha\) to each root while preserving positivity
on the perpendicular subsystem. The transverse denominator
cancellation there gives the product. For positive roots the
minimal representative has length equal to height drop, by
successive simple reflections and the unit height steps between
adjacent positive roots. Reflection in the root itself then
accounts for its negative. Divide by the same sum at \(\lambda=0\).
The checker verifies the denominator, dimensions and variances,
then compares the maxima by squaring and using real polynomial
root isolation in \(\cos\theta\).

For adjacent \(d-1,d\) with \(d\ge12\) use specifically the
**orbital derivative estimate** in
[the dominance proof](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md).
We explain all its hypotheses here since the original theorem
assumed strict dominance. For these weights
\[
   V(\rho)=3,\qquad \sigma_d^2=\frac{4d(d+17)}{133},
\]
with \(V\) the orbital variance there, \(V(x)=2\|x\|^2/133\).
Thus
\[
    V(\rho)/\sigma_d^2\le1/3,\qquad
    (15/16)^2\le\sigma_{d-1}^2/\sigma_d^2<1 .
\]
For the middle inequality it suffices to check \(d=12\),
by monotonicity of the two linear ratios. Both shifted weights
are strictly dominant and the segment between them increases
in the positive root cone. By the wall compact theorem, since
\(\sigma_d^2\ge4\), the larger weight has
\(\sigma_d H_d>0.605\), at a maximizing angle with
\(0<\sigma_d\theta<1.07\).

These are exactly the bounds for the close-variance argument of
the dominance proof. The sinc estimate applies since
\(\theta\le1.08/3\), with all root-axis pairings at most two
in absolute value. The coefficient inequalities on the orbital
moment derivatives apply throughout the **shifted** segment,
even with equality of many unshifted labels. Thus its integration
estimate applies unchanged. More explicitly, for the denominator
factor \(b\) there put \(\delta=-\theta b'/b\),
\(G(y)=y\sin y-\delta\cos y\), and let \(Z_x\) be the orbital
axis variable at \(x\). That estimate bounds the increase of
\(E G(\theta Z_x)\) per unit increase of \(V(x)\) by strictly less
than \(0.60\,b\,\theta/\sigma_d\). Here \(b>0\). At either endpoint
the expectation equals \(\theta b E[X\sin(\theta X)]\), and
the variance increment is exactly the increment in \(\sigma^2\).
Since \(H_d>0.605/\sigma_d\), division gives a **larger** normalized
axis value for \(d-1\) already at the maximizing angle for \(d\).
No large-variance-ratio bound or strict unshifted label is needed.
This proves the peak ordering and completes the theorem.

## Checks and limits

In addition to the two small numerical ranges, the checker
independently verifies the moment inequalities **uniformly** on
this ray. In the orbital formula the alternating numerator above
at \(z=e^{i\theta}\), divided by \(\theta^{33}\), gives the orbital
transform up to scalar. The power is 63 minus the 30 positive
roots perpendicular to the axis, whose denominator cancellation
produced the product in that numerator. Normalize the constant term
to one. Thus even moments through degree ten come from derivative
ratios, dividing the ratio of orders \(33+2j,33\) by
\(\binom{33+2j}{2j}\) after stripping powers of \(i\).
Interpolate at labels zero through ten. Each orbital moment
of degree \(2j\) is polynomial of degree at most \(2j\) in the
label by the linear orbital variable. Comparing coefficients in
label minus eleven verifies all four directional moment bounds
used in the estimate on the entire remaining half-line. The checker
also repeats the integral estimate's parameter-box inequality by
mapping each interval to a positive half-line and testing polynomial
coefficients after clearing denominators. The analytic slope bounds,
orbital argument and two parity specializations are mathematical
deductions. A second internal reading checked both the plane
comparison (including the square cases) and the last-ray
argument. We have no external review. All peak comparisons
use the actual common
normalization. It remains possible to ask for independence under
arbitrary separate scalings on this last ray. The earlier
[plane theorem](WALL_E7_JOINT.md) already allows these scalings
away from the ray.
