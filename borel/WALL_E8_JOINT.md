# A highest-weight test for independent E8 signs

Here is a sufficient test using only two tensor decompositions
on a retained D6. It proves independence for every weight
with **both end labels positive and some inner label positive**,
and also for many weights missing one or both ends. In a second
version we can include the entire highest-root ray.

These are project deductions. We use the
[Kostant–Michor construction](https://arxiv.org/abs/math/0109066),
[Rogers's torus formula](https://arxiv.org/abs/1701.01538),
the Weyl and minuscule tensor formulas, and
[Harish-Chandra's integral formula](https://arxiv.org/abs/1712.03995).
Crucially we use the multiscale and harmonic lemmas from the
[project's strict comparison](E8_JOINT_BRANCH.md). We check their
hypotheses on the walls. The new finite checks here do not provide
a second proof of those analytic lemmas.

## The test

Take a dominant integral weight with labels \(l_i\) on the simply
connected complex E8 in Bourbaki order. Retain D6 on nodes 2 to 7.
Require \(\mu=(l_2,\ldots,l_7)\ne0\). Set
\[
 a=(4,5,7,10,8,6,4,2)\cdot l,\qquad
 b=(2,3,4,6,5,4,3,2)\cdot l .
\]
Thus \(a>b>a/2\). For \(i=1,8\) let \(\nu_i\) be the retained
fundamental weight at the attachment, respectively nodes 3 and 7.
Form
\[
                 V_\mu\otimes V_{\nu_i}.
\]
**If \(l_i=0\), remove its top summand \(V_{\mu+\nu_i}\)**.
Take \(\bar\delta_i\) to be the mean of \(\tau-\mu\) over
the remaining irreducible summands \(V_\tau\), weighted by
their dimensions and normalized to total mass one. Equivalently
use the minuscule orbit shifts \(\delta\) giving dominant
\(\mu+\delta\), with the indicated deletion. The tensor factors
have respectively 32 and 12 weights in those orbits.

Our sufficient condition is
\[
               a\bar\delta_1+b\bar\delta_8
       \ \in\ \mathbb R_{\ge0}\langle\text{D6 simple roots}\rangle.
                                                               \tag{1}
\]
We also admit **all** weights having both end labels positive
and \(\mu\ne0\), without testing (1).

**Theorem.** Take any finite list of distinct weights admitted
above. The permutation signs of the Springer–Cayley inverse maps
are jointly independent over the common ordered Cartan, allowing
arbitrary positive individual target scalings.

**With the original trace normalization**, one may also include arbitrary
distinct positive multiples of \(\omega_8\).

In either version, when each individual group contains its
alternating group the simultaneous geometric group is the
direct product of the symmetric groups. The results persist
on forgetting the Weyl marking and on the Lie base by
[the transfer theorem](UNIFORM_MONODROMY_TRANSFER.md).
In fact independence of signs gives the product by Goursat,
since every common nontrivial quotient of a symmetric factor
of these [sizes](WALL_E_REVIEW.md) with the product of others
would force a sign relation. There is no lift issue in E8.

## 1. Why this test controls the full corner function

Use the plane of the [strict comparison](E8_D7_EDGE_SESSION.md),
fixed by the even sign changes on six coordinates in D6. Put
\(\beta=(e_8-e_7)/2,\ \gamma=e_7\) for the projected simple
roots at 1 and 8. The vertex is \(a\beta+b\gamma\), the polygon
its B2 orbit hull, an octagon. The full fixed torus is connected.
In lowering letters \(x=t^{-\beta}, y=t^{-\gamma}\) and transverse
log variables \(Z\), write
\[
 \Phi=x^{-a}y^{-b}H(Z)
             (1+xU_1(Z)+yU_8(Z)+O((x,y)^2)).
\]
Here \(H\) is the retained character at \(\mu\) and **\(H U_i\)
is exactly the retained sum in the test**. Indeed group the Weyl
numerator by left D6 cosets and cancel the retained denominator.
The leading coset gives the top \(H\), then the inverse denominator
gives the two tensor products, using the 32 and 12 projected roots.
A shifted numerator term in the pure layer of degree one comes
only from reflection \(s_i\) when its shifted label is one, with
the retained top raised by \(\nu_i\) and negative sign. This
follows either by first omitted loss in a reduced lowering path,
or by the defect pairing of the shifted highest weight with
\((\omega_1+\omega_8)-w^{-1}(\omega_1+\omega_8)\). Total defect
one requires just one simple loss, necessarily at an omitted node.
Each first layer is nonempty. For an inactive end one can lower
from a positive retained label along the path to that end.

On real log space put \(\xi=\nabla\log H(Z)\), mapping analytically
and bijectively onto the interior of the retained weight polytope,
with analytic inverse. Here \(\mu\ne0\) implies full dimension,
positive definite covariance and the usual coercive minimization.
We need the function
\[
                   R(\xi)=H(Z)U_1(Z)^a U_8(Z)^b
\]
to diverge to positive infinity on approach to the boundary and
have a unique minimum at zero with positive definite Hessian.
Both-active ends give this directly, since each \(U_i\) is an
orbit sum minimized at zero. In general (1) is enough.

Indeed, for fixed real \(Z\) let \(f(X)\) be the logarithm of
the compact orbital exponential integral with input \(X\)
and parameter \(Z\). This is convex and Weyl invariant, so its
gradient at a dominant \(X\) pairs nonnegatively with each
simple root by reflection. By the integral formula,
\[
    \log\frac{\chi_\tau(Z)}{\dim V_\tau}
                    = f(\tau+\rho)-f(\rho)
\]
on D6, including singular \(Z\) by continuity. Jensen for the
dimension-weighted sum and the supporting plane of \(f\) now give
\[
   \log\frac{U_i(Z)}{U_i(0)}
            \ \ge\ (\nabla f(\mu+\rho),\bar\delta_i).
\]
Thus under (1), \(U_1^a U_8^b\) is minimized at zero. The other
factor \(H\) supplies strictness, positive definite Hessian and
divergence. This proves all the required assertions, also after
a positive power and a fixed invertible linear change of the
transverse target. The analytic germs are algebraic, as all
characters and their log derivatives are Laurent polynomials
on a common lattice and the inverse log gradient is locally
nonsingular.

## 2. The geometric implication on the walls

Order the list by decreasing \(A=a+b\), breaking ties arbitrarily.
The vertex calculation of the strict proof uses only the interior
B2 direction, two positive first layers and a nontrivial retained
module for the transverse Hessian. Thus we have its ordinary real
fold, varying toward the vertex, with target pole order \(A\),
first projective variation of order one and prescribed normal
pairing of pole order \(A-1\). Its nonconical meridian is well
defined even in the presence of other critical divisors.

Use [weighted specialization](WEYL_PARITY_AUDIT.md) with the
plane sign subgroup and ordinary conjugation over this particular
smooth image germ. Every generic critical inverse over its divisor
has the prescribed normal in its kernel by symmetry and generic
separability, and is counted with weight \(e-1\). Generic escape
is excluded there by log residue. Thus an odd competing sign
requires a real fixed competitor **specializing from this germ**.
Use the real Puiseux construction of
[the harmonic lemmas](E8_HARMONIC_BOUNDARY.md), retaining the
dominating incidence. A fixed limit cannot lie on the boundary
since the first nonzero invariant rational order would annihilate
the target by residue, and the target varies in plane direction.
The chosen ordinary fold contributes one by simple lifting.
If its own sign were even, apply exactly the same odd argument
to the remaining contributions, excluding that one section.

Here is the check that the geometric comparison continues to
apply. Test against the same or any later admitted weight.

* A competing corner of equal growth must have both letter
  orders one by the stationary normal pairing argument, since
  the competing height is at most \(A\). This leaves the same
  projected vertex, as the opposite vertex gives opposite sign
  of the leading target with integral exponents. The kernel
  equations have a unique small solution there.
* Greater growth requires an edge with a multiple negative real
  angular zero. The matching image germ pulled back to the
  competing source has a repeated factor by the étale incidence
  argument, valid also for higher ramification. Indeed the
  dominating critical graph is a divisor where both the sheet
  equation and its derivatives vanish. Retaining this condition
  is essential. A match of a target and a kernel alone would
  not justify the edge exclusion used here.
* Apply the [scaling proof, including its pin addendum](E8_SCALE_SESSION.md)
  and [harmonic boundary lemmas](E8_HARMONIC_BOUNDARY.md).
  To make the transfer precise, the selected side supplies
  the analytic graph in equations (1)–(3) of that proof.
  Its corner calculation uses only the displayed two first
  layers, positive at zero, as analytic Weyl-invariant functions,
  and the invertible transverse log-gradient differential. Its
  crucial real function is, up to constants, the \(1/A\) power
  of \(R\) above, with the supporting-plane, Hessian and boundary
  hypotheses now established. On the competing side both leading
  target components are nonzero by the open B2 direction. The
  plane Hessian estimate, curvature identity and radial character
  equation require no lower bound on an unshifted competing label.
  In the regular angular charts the required drift derivative
  is nonzero. On D7 the angular powers off D6 are one in absolute
  value. On E7 use the [11-adic nonvanishing argument](E8_E7_PIN.md)
  at the only possible failure, valid for every character.
  At the E7 negative pin use the extra reflection term and
  scaling addendum, which uses angular evenness, valid also with
  transverse motion. In particular we make no order-two radial
  error assumption at a missing end. These are precisely the
  inputs of the scale and repeated-divisor exclusions. They
  forbid the dominating match on either edge.

Hence the selected sign is odd. For another odd map at the same
meridian we are now at its own ordinary fold, and full image
germs must coincide by specialization over the prescribed sheet.
The same critical graph comparison as in Section 3 of the
[strict result](E8_JOINT_BRANCH.md) identifies the germs \(R\)
up to positive constants. In detail use longitudinal output \(Y\)
scaled to have leading term the top character monomial, projective
departure \(w\), and transverse output divided by \(Y\).
Along the critical graph the last coordinate tends to \(\xi\),
and \(w^A Y\) extends with limit a nonzero multiple of \(R\),
by the two-letter determinant calculation there. This uses the
actual first-layer ratios on each side, which may differ. Real
analytic continuation and divergence now recover identical
weight polytopes. Indeed if they differ, some ray from zero
meets one boundary inside the other. Thus the dominant retained
vertex agrees. Recover both omitted labels from \(a,b\).
This proves the triangular sign claim for these weights.


## 3. Adding the highest-root ray

Put the weights \(d\omega_8\) last, ordered by increasing \(d\).
In the orthogonal letters at \(\beta+\gamma,\beta\), their polygon
has four axis vertices of size \(2d\). The selected octagonal
vertex has coordinates \(b,a-b\). Over the earlier meridians an
axis vertex cannot account for this line. It remains to exclude
each of the four equivalent edges.

At such an edge the angular character after symmetric radial
normalization is \(p_d(y)\) of the D7 vector harmonics, with
one vector letter and six identity letters. Indeed the leading
Levi deletes node 1, leaving the label at the vector end.
We need precisely the following extension of the
[E7 slope lemma](WALL_E7_LAST_RAY.md).

**D7 slope bound.** Real nonzero zeros of \(p_d\) are simple.
Positive letters give no stationary log slope. If the log slope
\(R=(d/du)\log|p_d(-e^u)|\) is stationary then
\[
              0<|R|<1/2
     \quad\text{or}\quad d<|R|<d+6,\quad R''\ne0
                         \text{ in this second range}.
\]
There is no stationary slope for odd \(d\).

We give the changes needed in the proof, locally using its
\(a,b,q,t,h,p,T\) notation. The harmonic generating function
now has power 11 in place of 7 in the denominator. Consequently
with \(n=d+6\)
\[
 h^6 p_d(-e^u)=P+(-1)^nT,\qquad
 P=\sum_{j=0}^5(-1)^{j+1}c_jh^j,\qquad
 c_j=\frac2{(2j)!}\prod_{\ell<j,\ \ell\ge0}(n^2-\ell^2).
\]
For instance divide geometrically six times at the moving
denominator \((1-z)^2+hz\) in the generating series in \(z\).
After multiplication by \(h^6\) the remainder gives the Chebyshev
term of index \(n\). The polynomial of degree at most five is
fixed by Taylor subtraction at \(h=0\).

For \(n<40\) the [checker](tools/check_wall_e8_joint.py)
uses exact derivative root isolation on the reciprocal polynomial
with coefficients \((-1)^j{d-|d-j|+11\choose 11}\), finding
no stationary point at odd \(d\).
For \(n\ge40\) the estimates follow as in Section 2 of the E7
slope lemma with the following explicit bounds.

* Write \(P=c_5h^5(1-E)\). The first correction has size
  \(45p/(n^2-16)<.029p\). Successive ratios are below .009.
  Thus the same estimates on \(E\) and its first three Euler
  derivatives apply (for the third use
  \(\sum_{k=1}^5 k^3(.009)^{k-1}<1.08\)).
  Again \(P>n^5\), and \(a=(\log(P/h^6))'\) obeys the same
  bounds including on its first two derivatives.
* Now \(b=n\tanh(nu)-6t\), so \(\Delta=b-a>0\) for \(u>0\).
  The increasing ratio \(W=T/P\) gives simplicity also for
  odd \(n\), with no zero at \(u=0\). Once more \(W<1\)
  implies \(t<1/2\), since at \(u=\log3\) the bound
  \(P<c_5(16/3)^5<3^n\) applies. For \(W\ge1\),
  \(-6p\le b'\le-5p,\ \Delta>.99n-6\) by \(T>n^5\).
  For odd \(n\) the same derivative test gives \(R'<0\)
  off the poles. In the subcase \(W<1,b'<0\) use
  \(\Delta^2>6p\) by \(\tanh(nu)>.99\).
* For even \(n\), stationarity at \(nu\le4\) still forces
  \(-1/2<R<0\) by the small-\(W\) test, with \(R'(0)<0\).
  At \(nu\ge4\) we have \(\Delta>.99n-6\) and at stationarity
  \(q(1-q)\Delta^2\le6p\), so \(\min(q,1-q)<.003\).
  If \(W<1\), the bound
  \(R-a\le(1.1p+6p(1-q)/q)/\Delta<.8/n\)
  gives \(-1/2<R<0\).
  Otherwise \(5p\le q\Delta^2\le6.1p\), whence
  \(0<b-R<.19p\). Thus \(n-6<R<n\) by
  \(n(1-\tanh(nu))<p\). The same cubic term in \(R''\)
  is now below \(-150p\) while \(b''\le6p\), giving
  simplicity. Positive letters are handled by variance as before.

Return to the projected exponents \(a,b\). In the symmetric
radial letters of [the E7 last-ray proof](WALL_E7_LAST_RAY.md),
Section 3, the scaled leading gradient is \((2dp_d,D_y p_d)\)
and cannot vanish. Its scaled plane Hessian must be singular.
Hence \(p_d\ne0\) and the limiting slope is stationary.
Exactly the stationary normal pairing argument gives \(2d\ge A\).
Set \(c=2b-a\). By signed permutations of \(b,a-b\) we need
\(|R|=dc/a\) or \(da/c\). The former is between \(1/2\) and \(d\)
and is excluded. In the latter case the stationary slope is simple,
so the angular letter and projective ratio vary analytically with
the radial letter by implicit solution. The first variation in the
selected parameter is of order one. Therefore \(j=2d/A\) is an
integer. But
\[
             6>|R|-d=jA(a-b)/c>2j(a-b)
\]
by \(A>2c\). Thus \(j(a-b)\le2\). If \(a-b=1\), then \(A\)
is odd, so \(j=2,\ d=A\), contrary to odd-degree exclusion.
The last possibility is \(a-b=2,\ j=1,\ d=a-1\) even. Here
\(c=d-3>0\) and we require
\[
                   |R|=d+4+\frac{12}{d-3}.                       \tag{2}
\]

For \(d+6<120\) the checker rules out (2) exactly. Use inversion
to take \(u\ge0\), where the high stationary slope is positive
by the same proof and small checks. For the reciprocal polynomial
\(Q(z)\) above, \(z=e^{-u}\), we have \(R=d-zQ'/Q\).
A stationary value (2) forces a multiple root of
\((d-3)zQ'+4dQ\). For each candidate degree this polynomial
is squarefree modulo a prime retaining its degree.

For \(n=d+6\ge120\), return to the notation of the slope proof.
At a high stationary point \(u\ge0\) we have \(t<1/4\).
Otherwise \(e^u\ge5/3\). The estimate
\(5p\le q\Delta^2\) gives \(W<n^2/(5p)\le 2n^2 e^u/5\),
using \(\Delta<n\). Yet \(h\le4e^u\) gives
\(P<c_5 h^5<.00057\,n^{10}e^{5u}\). This is impossible
since \(T>e^{nu}\) and
\((5/3)^{n-6}>.00023\,n^{12}\) (check at 120 and compare
successive ratios). Now \(n^2\operatorname{sech}^2(nu)<p\)
and \(b-R<.19p\) yield
\[
            R>n-6t-(1/n+.19)p>d+4.4 ,
\]
again excluding (2). Thus the added weights have even signs
at every earlier meridian.

Finally apply [compact parity](WALL_FOLD_E8_PARITY.md) on the
axis \(\omega_1^\vee=2e_8\) to order the added weights internally.
As in Section 4 of the E7 last-ray proof, strict decrease of
trace-normalized peak heights suffices for triangular odd signs.
Here the axis orbital variance at \(\rho\) is 10 and
\(\sigma_d^2=8d(d+29)/248\).
For adjacent \(d-1,d\) with \(d\ge21\),
\(10/\sigma_d^2\le1/3\) and
\(\sigma_{d-1}^2/\sigma_d^2\ge(15/16)^2\).
The wall compact estimates in this range give the same
\(1.07\) and \(0.605\) bounds on maximizing angle in standard
deviation units and on the scaled peak. The small sinc argument
bound holds since all pairings have size at most two. The
[orbital derivative estimate](EXCEPTIONAL_DOMINANCE_INDEPENDENCE.md)
therefore gives strict decrease on the shifted segments, exactly
as for E7.

The checker verifies the finite initial segment through \(d=20\)
by the axis Weyl formula with transverse denominator cancellation
and rational peak isolation. It also verifies the orbital derivative
bounds uniformly by interpolating on the shifted ray, just as in
the E7 checker but using the 2160-element axis orbit, 42 perpendicular
positive roots and first alternating order 78. This finishes the
second version.

## Scope and the remaining obstruction

The [checker](tools/check_wall_e8_joint.py) evaluates (1) exactly
on every binary tuple with an inner label. It passes 247 of 252,
including 59 missing both ends. These counts describe **only the
zero-one labels**, not all weights on those supports. The whole
63-support family with both ends present and some inner label
present is unconditional for signs.

Condition (1) is sufficient. Failure need not imply that a sign
relation holds. The strict analytic mechanism itself can really
lose its required divergence. For example take \(\lambda=\omega_7\),
with \(a=4,b=3\). Let \(Z\) escape in the retained fundamental
coweight direction at 7. The top and first layers give maximal
exponent
\[
             L_7-a-b=6-4-3=-1
\]
for \(H U_1^a U_8^b\), where \(L_i\) are full simple coefficients.
Indeed both first layers must spend one lowering at 7 to reach
the missing end, and one suffices along the path. As in the
[E7 facet argument](WALL_E7_JOINT.md), before these losses the
pairing with the retained coweight is \(L_7\), by subtracting
the two omitted simple terms. Thus this function tends to **zero**
there. Simply extending the same boundary lemma to every D6 top
would be invalid. We also leave open lists involving a trivial
retained top outside the highest-root ray, and
other weights for which our sufficient criterion gives no answer.
