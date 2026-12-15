# E8 joint signs when only the two ends are active

## Result and hypotheses

Work over the common ordered Cartan for the simply connected
complex E8, with the Euclidean root metric of square length two.
Use Bourbaki edges \(13,34,24,45,56,67,78\), \(P=Q\), and the
torus maps
\[
                   F_{\lambda,c}=c^{-1}D\chi_\lambda,\qquad c>0.
\]
Here \(D\) denotes log differentiation, \(\lambda\ne0\) is dominant
integral and the character is irreducible. The trace normalization
is included by [Rogers, Theorems 1 and 2](https://arxiv.org/pdf/1701.01538)
for the [generalized Cayley construction](https://arxiv.org/pdf/math/0109066).

Call a weight *inner* when its restriction to D6 on nodes 2–7
is nonzero. Its plane projection is an octagon as in
[the original E8 plane test](WALL_E8_JOINT.md). Otherwise write
\[
                         \lambda=p\omega_1+q\omega_8.
\]
We refer to these last three supports as the end families.

**Theorem (project deduction).** On any finite list of distinct
pairs \((\lambda,c)\) from the end families, all signs of the
geometric inverse permutations occur independently. In addition,
at **any** inner weight's real plane corner sheet as in §1,
every end family has even meridian, without any height or scale
restriction. Thus any triangular sign proof on the inner weights
using those corners extends to the full list. Exact repetitions
of a pair give diagonal actions.

The proof uses the [weighted specialization criterion](WEYL_PARITY_AUDIT.md)
and the [rank-one curvature test](E8_D7_EDGE_SESSION.md). The
opposite-vertex test in §4 and the D7 rational-root argument in
§5 avoid the stationary-slope estimates of the earlier test.
For the last ray we adapt the [mixed real and circle test](E7_ALL_SIGNS_REVIEW.md).
The [independent review](E8_ALL_ENDS_REVIEW.md) includes a second
calculation of the end moments and the E7 alternant signs. The
comparison between two inner weights is a separate question.

## 1. A common plane for the comparisons

Write
\[
       \beta=(e_8-e_7)/2,\qquad \gamma=e_7,\qquad
       \eta=\beta+\gamma=(e_8+e_7)/2.
\]
The even sign changes on \(e_1,\ldots,e_6\) have connected fixed
torus of character lattice \(\mathbb Z\beta+\mathbb Z\eta\).
Indeed differences on half-roots give all the D6 roots, and the
image lattice has basis the projections of \(\alpha_1,\alpha_8\),
namely \(\beta,\gamma\). The projected Weyl action includes all
signed permutations on the orthogonal pair \(\eta,\beta\).
The Hessian at a fixed point splits into the plane and a scalar
\(T\) on the orthogonal D6 space, by the entire D6 Weyl group.

For an inner weight use lowering letters \(x=t^{-\beta}\),
\(y=t^{-\gamma}\) and let \(a,b\) be its simple coefficients
at 1 and 8. Then \(a>b>a/2\). The line of \(a\beta+b\gamma\)
is neither parallel nor perpendicular to a plane wall. For
\(p,q>0\) the same is true, now with
\[
                a=4p+2q,\qquad b=2p+2q.
\]
Indeed the plane coordinates in \(\eta,\beta\) are \(b,a-b\).
These are the octagonal cases. For \(p>0,q=0\) the polygon is
a square. Use \(x=t^{-\beta},y=t^{-\eta}\), with
\(a=b=2p\) in **these new letters**. The leading line is now
the \(e_8\) axis. In both conventions put \(A=a+b\) and write
\(\zeta=a\alpha+b\delta\) for the vertex in the chosen pair
\((\alpha,\delta)\). The last ray \(p=0,q>0\) has axis vertices
in the \(\eta,\beta\) basis. Its own folds will be chosen in §6.

For the real corners normalize the plane character by its top
value \(h_0>0\), obtaining
\[
  \Phi=h_0 x^{-a}y^{-b}
              \big(1+m x+n y+O((x,y)^2)\big),\qquad m,n>0.
\]
For inner weights this is the usual D6 top and its two first
layers from [the plane test, §1](WALL_E8_JOINT.md). It uses
only positivity of those layers at the identity, including
at missing end labels. For end weights \(h_0=1\), with
\((m,n)=(32,12)\) in the octagon and \((32,32)\) in the
square. The two letters at each corner give all nonnegative
deficits there by the projected polygon. In the square the
exponents are obtained by expressing a deficit
\(r_1\beta+r_8\gamma\) as \((r_1-r_8)\beta+r_8\eta\).

Choose the prescribed normal \(v=v_0+\epsilon v_1\), where
\[
       \alpha(v_0)=b,\qquad \delta(v_0)=-a,\qquad
       \zeta(v_1)=1,\qquad \epsilon>0 .
\]
The equations \(D^2\Phi\,v=0\), after removing the top term,
have a unique analytic small solution
\[
       x=\frac{a\epsilon}{(A-1)mb}+O(\epsilon^2),
       \qquad y=-\frac{b\epsilon}{(A-1)na}+O(\epsilon^2).
                                                        \tag{1}
\]
Indeed the linear terms in the two plane directions come from
\(\epsilon\zeta-mxb(\zeta-\alpha)+nya(\zeta-\delta)\).
The two coefficient vectors are independent since \(A>1\).
The transverse first derivatives vanish by symmetry.

The plane Hessian has rank one. Dividing by the top term,
the third derivative along \(v\) starts with
\(-\epsilon(ab^2+ba^2)/(A-1)\) and the normal pairing with
the gradient starts with \(-\epsilon/(A-1)\).
The target has pole order \(A\), with line \(\zeta\)
and first projective departure of order one since
\(mx/a-ny/b\) has a nonzero linear term. Thus an invertible
transverse scalar gives an ordinary nonconical fold.

### The parity and curvature implications

Use the smooth image sheet of the selected fold, over its
general point, even if there are other sheets through its
special value. Divisorial escape in the affine target is
[conical](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The meridian sign exponent counts critical inverses with
weights \(e-1\) for ramification indices \(e\). By
[weighted specialization](WEYL_PARITY_AUDIT.md), an odd count
on any competing map gives a fixed critical limit with the
same target and the prescribed Hessian kernel. Use the even
sign group with ordinary conjugation for (1). The full fixed
torus is the real plane just described. Fixed boundary
specialization is impossible because a nonzero rational order
in that plane would annihilate a target with varying projective
ratio. One can work at a very general parameter or directly over
the real Puiseux field by the [odd-degree construction](E8_HARMONIC_BOUNDARY.md).
The chosen ordinary fold contributes exactly one by local
lifting. Parity applies also to the remaining contributions.

Two consequences require retaining the actual image germ.

* At a competing specialization the pullback of that smooth
  sheet equation has a repeated factor through the point.
  Indeed at a general critical point dominating that sheet both
  the equation and its derivatives vanish along a divisor.
  This passes to the specified germ by the
  [incidence and preparation lemmas](E8_HARMONIC_BOUNDARY.md).
  Restriction through the point either gives zero or preserves
  such a square.
* Let \(S_\perp\) be the transverse derivative of the target
  normal on that sheet, normalized to \(v\) at the point.
  Then on the selected and any competing point
  \[
                       D_v T=-S_\perp T^2.                   \tag{2}
  \]
  Here \(T\) includes the target scaling \(c^{-1}\).
  Differentiating the Hessian kernel relation along the
  dominating critical divisor gives the
  [rank-one identity](E8_D7_EDGE_SESSION.md). Equivalently
  the Hessian of the pulled back sheet equation has rank at
  most one. Its transverse block is scalar by D6 symmetry
  and hence vanishes. No division by a possibly zero competing
  scalar is required.

## 2. The end folds and their transverse orders

On inner weights the D6 top has nonzero second moment. Thus
\(T\) has pole order \(A\), \(D_v T=O(\epsilon^{1-A})\),
and \(S_\perp=O(\epsilon^{A+1})\). Only this estimate, and
the local analytic corner chart in §4, are needed from those
selected folds.

For \(p,q>0\) the first layers are the D6 half-spin and vector
orbits. Their second moments on a unit transverse coordinate
are 8 and 2, respectively. Thus, after removing
\(c^{-1}x^{-a}y^{-b}\), the leading parts of \(T,D_v T\)
are
\[
        8x+2y,\qquad -8bx+2ay .
\]
At (1) their coefficients of \(\epsilon\) are
\[
       \frac{3a^2-2b^2}{12ab(A-1)},\qquad
       -\frac{a/4+b/6}{A-1}.
\]
Neither vanishes. These are ordinary folds and (2) gives
\(\operatorname{ord}_\epsilon S_\perp=A-1\).

### The diagonal square \(p\omega_1\)

Here the first layer cancels in \(T\) on the limiting line.
At total letter degree two write the plane character and
transverse scalar coefficients as
\[
              Q_{20}(x^2+y^2)+Q_{11}xy,\qquad
              T_{20}(x^2+y^2)+T_{11}xy
\]
after stripping the top monomial and the scalar normalization
as appropriate. The first layer has masses \(32,32\) and
second moments \(8,8\).

| Range | \(Q_{20}\) | \(Q_{11}\) | \(T_{20}\) | \(T_{11}\) |
|---|---:|---:|---:|---:|
| \(p=1\) | 67 | 244 | 20 | 94 |
| \(p\ge2\) | 529 | 1036 | 272 | 514 |

Indeed total degree is deficit at 1. The first D7 layer is
half-spin on 64 letters. The second for \(p\ge2\) is its
symmetric square plus the vector on 14 letters. This follows
from the two root layers in the Weyl denominator. The first
omitted numerator term costs \(p+1\). At \(p=1\) subtract
the Cartan square of the half-spin module. It is the appropriate
half of the middle exterior power in dimension 14, as checked
also by highest weight and dimension. The two halves exchange
by reflection in a transverse coordinate, so each has half
the masses and second moments at each plane weight. The
[alphabet calculation](tools/check_e8_all_ends_review.py)
and the [full Demazure characters](tools/check_e8_all_ends.py)
give the same table.

Write \(y=-x+u x^2+O(x^3)\) on the critical arc. Use the sum
and difference log directions. In the plane determinant, the
second-order equation after removing scalar units is
\[
       A^2(32u+8 Q_{20})-64^2(A-1)^2=0 .
\]
The leading transverse scalar after stripping is now
\[
 (8u+2T_{20}-T_{11})x^2
  =
  \begin{cases}
     388x^2,&p=1,\\
     \big(1024(A-1)^2/A^2-1028\big)x^2,&p\ge2.
  \end{cases}
\]
In both cases it is nonzero, and the stripped \(D_vT\)
starts with \(-16b x\). These too are ordinary folds, with
\(\operatorname{ord}_\epsilon S_\perp=A-3\).

## 3. All higher-growth end edges are excluded

At a fixed competing Puiseux point expose the polygon by the
orders of its plane letters. Write \(h\) for the maximal pole
order of its monomials before cancellation. Necessarily \(h\ge A\).
A vertex alone cannot have \(h>A\) because its leading gradient
is nonzero. On an edge write the potential in orthogonal
radial and angular coordinates as \(t^{-L}f(t,u)\), with
\(t\to0\), \(u\) the logarithmic displacement from a finite
nonzero angular letter. At \(h>A\) the scaled gradient tends
to zero. Hence \(f(0,0)=f_u(0,0)=0\).

The end edges have just two types. By the projected signed
permutations one may use the dominant chamber. At growth
orthogonal to D7 (deleting 1) the angular character is the
D7 harmonic vector power of highest weight \(q\omega_{\rm vec}\)
on one vector coordinate. At growth orthogonal to E7
(deleting 8) it is the E7 character of highest weight
\(p\theta\), with \(\theta=\omega_1^{E7}=2\beta\) the E7
highest root, on that root axis. These top characters follow
by allowing only Levi lowerings. A zero label giving a constant
angular character leaves a vertex. A change to orthogonal
coordinates only affects harmless units or a finite cover of
the plane chart.

**D7.** Every nonzero real zero is simple. Positive letters
give positive character. For \(y=-z,\ z>0\), the Weyl
alternant after canceling the perpendicular D6 uses the
seven shifted coordinates
\[
                  u_i=0,1,2,3,4,5,q+6 .
\]
The angular numerator up to scale is
\[
          \sum_i
           \frac{(-1)^{u_i}(z^{u_i}+z^{-u_i})}
                {\prod_{j\ne i}(u_i^2-u_j^2)}.
\]
This is the [D7 vector-axis formula](E8_D7_EDGE_SESSION.md)
from the cosine determinant with the six remaining rows
even powers through ten. The first six coefficients all
have the same sign. The last has relative sign \((-1)^q\).
After clearing negative powers there are at most two sign
changes. Descartes' rule and inversion leave at most one
simple zero on either side of 1. At 1 the character is
positive, as follows also from the generating series in §5.

**E7.** Every nonzero real zero has multiplicity at most two.
The following direct check handles all \(p>0\). Put
\(X=\rho+p\theta\). For a positive E7 root \(r\) write
\(k=(r,\theta)=r_1\), \(j=(r,X)=\operatorname{ht}(r)+pk\).
After perpendicular cancellation, the angular numerator at
\(y=-z\) up to one common sign and nonzero constant is
\[
  \sum_{r>0}(-1)^{pk}
      \left(\prod_{\substack{\delta>0\\(\delta,r)=0}}(\delta,X)\right)
                      (z^j-z^{-j}) .
\]
Indeed the sign in the [root-axis alternant](E7_AXIS_MOMENTS.md)
is \((-1)^{\#\{\delta>0:(\delta,r)<0\}}\), which equals
\((-1)^{\operatorname{ht}(r)-1}\) on these 63 roots. Substituting
the negative letter gives the displayed signs. The verifiers
also compute them by transporting the perpendicular positive
system from \(\theta\).

For \(k=0,1,2\) the exponent bands are \(1,\ldots,9\),
\(p+1,\ldots,p+16\), and \(2p+17\). For even \(p\) all
positive exponents have the same sign. For odd \(p\ge9\)
the disjoint bands give at most two changes. For \(p=1,3,5,7\)
the positive exponents after combining equal powers start
positive through \(6,7,8,8\) respectively, then negative
until the last exponent, which is positive. Thus at most
five changes occur after adding the opposite powers.
The numerator vanishes at 1. Its other positive roots occur
in inversion pairs, leaving multiplicity at most two on
either side. The denominator has no other zero there.
At \(z=1\) the denominator zero is simple and the character
is nonzero by the [28-root parity case](E8_E7_PIN.md),
also verified independently by two derivative calculations
in the [review](E8_ALL_ENDS_REVIEW.md).

For E7 edges the selected line in (1) always has nonzero
radial component, including the diagonal square. Therefore
the limiting prescribed conormal has nonzero angular
component. The scaled plane Hessian at a double zero would
have only its angular entry nonzero, contradicting that
kernel. The preceding D7 argument already excludes any
multiple zero. This proves \(h>A\) impossible, whatever
the competing height.

## 4. An inner real corner excludes every end family

Now suppose the selected weight in (1) is inner. Consider
\(h=A\). The following test on an edge keeps the angular
derivative and all six transverse variables, even though the
fixed point itself lies in the plane.

### The opposite-vertex test

Near the selected arc scale all targets by \(\epsilon^A\).
Use as free coordinates a longitudinal coordinate \(R\)
nonzero on the selected line and the six transverse components
\(Z'\). The sheet equation extends to
\[
                    N=\epsilon B(R,Z',\epsilon)
\]
near the limiting value, with \(N\) a fixed plane functional
killing \(\zeta\) and \(B\) analytic. This assertion requires
a nontrivial D6 top. To check it substitute \(x=\epsilon X\),
\(y=\epsilon Y\). The leading transverse-to-radial ratios
are proportional to the log gradient of the top character,
which is locally invertible by positive covariance. At zero
transverse displacement the limiting critical equation
after removing one power of \(\epsilon\) is proportional to
\(b^2 m X+a^2 n Y=0\). On that line \(R\) is proportional to
\(X^{-a}Y^{-b}\), of nonzero derivative at the chosen point.
The implicit function theorem therefore gives the graph,
whose leading normal coordinate vanishes. This is the local
corner computation of the [scaling argument](E8_SCALE_SESSION.md)
and requires no reconstruction at the boundary of a polytope.

At the competing edge freeze the radial letter at its
Puiseux value and vary the seven remaining log coordinates
about the competing point. Because \(h=A\), the scaled
gradient and its power series there are integral in the
Puiseux parameter, with limiting potential a nonzero
multiple of the edge character \(H\). The radial gradient
component in the limit is a nonzero constant times \(H\).
The selected line has both radial and angular components
nonzero at either edge. Thus the limiting pulled back
equation, up to a nonzero constant, is
\[
                   (D_{\rm ang}-r)H,\qquad r\ne0 .
\]
The origin is the chosen limiting point in these coordinates.
By the [scaled repeated-divisor lemma](E8_HARMONIC_BOUNDARY.md)
this polynomial must have a repeated factor, provided it is
nonzero. In detail the original repeated divisor passes through
the centered point and its square persists on the fixed radial
slice unless the restriction vanishes identically. The integral
power series then has nonsquarefree reduction by preparation,
including if its order at the origin increases. A nonzero
squarefree Laurent polynomial stays reduced in such a local
chart, including on finite étale covers. One can see this from
the codimension of its singular locus under completion.

In fact the displayed polynomial is nonzero and squarefree.
For either edge the following path in its weight polytope
connects a vertex to its opposite. In D7 take
\[
                       q e_1,\quad q e_2,\quad -q e_1 .
\]
In E7 take \(p\) times
\[
       e_1+e_2,\quad e_1+e_3,\quad -e_2+e_3,\quad -e_1-e_2 .
\]
All these vertices and the intervening edges are perpendicular
to the angular direction. In D7 they are edges of a cross
polytope. In E7 consecutive roots have product one, and
their sum exposes just those two vertices among the roots.
Every indicated edge of \(H\) is a full multiplicity-one
root string by the rank-one highest weight calculation.
Applying \(D_{\rm ang}-r\) multiplies the edge by \(-r\).
Its polynomial remains squarefree since a geometric sum
has distinct roots in characteristic zero, also after a
monomial cover.

A repeated factor must therefore have zero Newton displacement
along every edge of the path. It assigns the same vertex at the
two opposite endpoints. But the original orbit hull is centrally
symmetric and both endpoints survive. Opposite open cones of
functionals exposing those endpoints continue to expose them
after the operator. A summand with that same vertex maximizing
on both cones is a point. This proves the required squarefreeness
and excludes the edge without assuming an invertible transverse
Hessian there.

### A matching vertex

A square vertex cannot account for an open octagonal direction.
At an octagonal competing vertex parallel to \(\zeta\) place its
two letters in the appropriate plane chamber. The kernel equation
has the unique small solution (1), with the normal evaluations
adjusted for the competing vertex. In particular both letters
have order one. Indeed both first layers are nonzero and the
vertex pairing with \(v\) is a nonzero multiple of \(\epsilon\).
Thus the letter exponents sum to \(A\) despite the absence
of an ordering restriction. Direction and height force the
same two exponents up to opposition. At the opposite vertex
both normal evaluations and the vertex evaluation negate,
so the leading letters have the same signs. The integral
monomial has the same sign while the target reverses direction,
impossible for positive scalings. At the matching vertex
the competing transverse identity (2) would require
\(S_\perp\) of order \(A-1\) by §2. The inner weight instead
gives \(O(\epsilon^{A+1})\). This finishes the exclusion
of all end weights from the selected inner meridian.

## 5. Real end corners and the last competing ray

After all inner weights, order the end weights with \(p>0\)
by decreasing
\[
       A=6p+4q\quad(q>0),\qquad A=4p\quad(q=0)
\]
with ties arbitrary. Leave \(p=0\) until last. Select (1) at
each step. For a competitor with \(p'>0\) and \(A'\le A\),
use its octagon or square letters with nonnegative orders
\(w_1,w_2\) in an exposing chamber. The case \(h>A\) is
excluded by §3. At equality the normal pairing after stripping
the competing top monomial has order one. Write this stripped
pairing as \(P\). The kernel equation, before stripping,
says
\[
                     xP_x=a'P,\qquad yP_y=b'P .
\]
Since \(P\) is polynomial in the letters with bounded
coefficients, both orders are at most one. This holds also
if one letter is a unit. Consequently
\(A=h=a'w_1+b'w_2\le A'\le A\), forcing both orders one.
The leading line and the equal heights identify the same
letter pair, with opposition ruled out as in §4.
These exponents recover \(p,q\). For a diagonal square
the stabilizer can interchange the letters, which describes
the same local chart. Equation (1) with the specified normal
is unique in that chart. It is independent of the scale,
so equality of nonzero targets recovers the scale as well.
Only the chosen ordinary point remains.

### Highest-root rays of unrestricted size

A competitor \(d\omega_8\), \(d>0\), has no matching vertex.
All its edges are D7 edges of §3. It remains to exclude
\(h=A\) there. Take \(y\) the angular vector letter at the
limit. Let \(f=f_d(y)\) be the leading D7 character and
\(T_d(y)\) its scalar second moment in a unit transverse
direction. A zero of \(f\) would be simple. At such a point
the limiting scaled plane Hessian has zero radial-radial
entry and nonzero mixed entry, so is invertible, impossible.
Hence the radial target component is nonzero. The plane
kernel condition at the limit is exactly
\[
                  D_y R=0,\qquad R=D_y f/f,
                  \qquad D_y=y\partial_y .
\]
Moreover \(R\) is rational because the angular-to-radial
target ratio is rational, in the rational plane frame
where the radial exponent is a nonzero integer. This
includes \(R=0\) for a diagonal selected line and rules out
a purely angular leading line.

At \(h=A\) both \(\epsilon^A T\) and \(\epsilon^A D_vT\) of
the competitor are bounded. But the selected orders for
\(S_\perp\) are \(A-1\) and \(A-3\). Equation (2) therefore
forces the limit of \(\epsilon^A T\) to be zero. Equivalently
\(T_d(y)=0\).

For vector harmonics the two generating functions are
\[
 \begin{aligned}
  \mathcal F(t,y)=\sum_{d\ge0} f_d(y)t^d
     &=\frac{1+t}{(1-t)^{11}(1-ty)(1-t/y)},\\
  \sum_{d\ge0} T_d(y)t^d
     &=\frac{2t}{(1-t)^2}\mathcal F(t,y).
 \end{aligned}
\]
Indeed remove the invariant quadratic from the symmetric
algebra, then differentiate twice on another vector coordinate
at the identity. Both series have strictly positive coefficients
in their nonvanishing degrees at \(y=-1\). The second moment
is positive at every positive real \(y\). Direct differentiation
of the generating functions gives
\[
        D_y^2 f_d+12\frac{y+1}{y-1}D_y f_d+66T_d
                    =d(d+12) f_d.
\]
At a candidate point this reduces to
\[
                R^2+12\frac{y+1}{y-1}R=d(d+12).
\]
Thus \(R\ne0\) and \(y\) is rational. Yet
\(y^{d-1}T_d(y)/2\) is monic over \(\mathbb Z\) with
constant term one by the second generating function.
Its only possible rational roots are \(1,-1\), both excluded.
This elementary obstruction covers every degree and every
positive scale.

## 6. The highest-root rays among themselves

Put these rays in decreasing order of \(d\), with arbitrary
ties at different scales. Use \(X=t^{-\eta},Y=t^\beta\)
and adjoin to the even sign subgroup
\(\tau(t)=s_{2\beta}(\bar t)\). This is a commuting
conjugate-linear involution. On the plane it acts by
\((X,Y)\mapsto(\bar X,1/\bar Y)\). Thus \(X\) is real,
\(|Y|=1\), and the target entries along \(\eta,\beta\)
are real and purely imaginary respectively. Weighted
specialization applies in these real coordinates as in
[the E7 argument](E7_ALL_SIGNS_REVIEW.md). Here there
is no packet exchange. If both entries are nonzero,
no invariant rational order can annihilate the target,
excluding fixed boundary limits.

Set \(r=2d\), \(D_1=-X\partial_X\), \(D_2=Y\partial_Y\)
and use primes for \(D_2\). In the plane
\[
 \begin{aligned}
  \Phi&=X^{-r}(1+X P(Y)+X^2 Q(Y)+O(X^3)),\\
  P&=32+12(Y+Y^{-1}),\\
  Q&=\begin{cases}
   68+32(Y+Y^{-1})+Y^2+Y^{-2},&d=1,\\
   1+(P(Y)^2+P(Y^2))/2,&d\ge2 .
  \end{cases}
 \end{aligned}
\]
The first root layer consists of the 56 E7 minuscule weights,
and the second root layer is just the highest root. This
proves the first two corrections by the symmetric-square
formula when \(d\ge2\), since the first omitted numerator
term has degree \(d+1\). At \(d=1\) count the E7 roots at
zero radial height together with the eight zero weights.
The transverse second moment starts, after stripping the
top term, with \(X(8+2(Y+Y^{-1}))\).

The stripped plane Hessian starts with
\[
          \begin{pmatrix}
             r^2+O(X)&(r-1)XP'+O(X^2)\\
             (r-1)XP'+O(X^2)&XP''+O(X^2)
          \end{pmatrix}.
\]
Dividing its determinant by \(X\) gives simple limiting
roots \(Y=\pm\mathrm i\). Thus there is a unique analytic
critical arc at each, fixed by \(\tau\) for real \(X\).
Both transverse scalars are nonzero. With second kernel
coordinate one, the first equals
\(-(r-1)XP'/r^2+O(X^2)\). The stripped third derivative on
the kernel and the stripped gradient pairing begin with
\(XP'''\) and \(XP'/r\), respectively. These are ordinary
nonconical folds. Choose the positive imaginary limit
and \(X>0\).

A fixed competitor of degree parameter \(d'\le d\) has
\(|Y'|=1\). Its real \(X'\) tends to zero or infinity
because the first target grows. Infinity gives the wrong
sign by reflection in \(2\eta\). At zero comparison of the
first component gives \(|X'|\) of order \(X^{d/d'}\).
The target ratio is \(O(|X'|)\), while on the chosen arc
it has exact order one in \(X\). Thus \(d'=d\).
The prescribed plane kernel forces \(Y'\to\pm\mathrm i\).
At either limit
\[
      \frac{|F_2|}{|F_1|^{1-1/r}}\longrightarrow
                  \frac{24 c^{-1/r}}{r^{1-1/r}},
\]
recovering \(c\).

For the same map, suppress the common scale. At fixed
first output let \(w=\pm(r/F_1)^{1/r}\). Each arc at angular
limit \(Y_0\) then has
\[
 \begin{aligned}
 X'&=w+\frac{r-1}{r^2}P(Y_0)w^2+O(w^3),\\
 F_2&=w^{1-r}\left(P'(Y_0)+w\left\{
             Q'(Y_0)-\frac{(r-1)^2}{r^2}P(Y_0)P'(Y_0)
                    \right\}+O(w^2)\right).
 \end{aligned}
\]
There is no first angular-displacement correction since
\(P''(Y_0)=0\). The leading term permits only one alternative,
negative \(w\) and \(Y_0=-\mathrm i\). The bracket reverses
sign, while the power \(2-r\) is even. It is nonzero since
\[
   Q'(\mathrm i)/P'(\mathrm i)=
       \begin{cases}8/3,&d=1,\\32,&d\ge2,\end{cases}
              \qquad P(\mathrm i)=32 .
\]
So exactly the specified ordinary fixed point contributes.

## 7. Consequences and checks

Each selected fold contributes one to its own sign exponent.
All other specialized contributions on that map, and all
contributions on later maps, have even total weight.
This gives the triangular sign assertion and the stated
independence. It gives no count of the other critical inverses
over a general branch point.

For support 18 the chosen fold belongs to the
[distinguished critical prime](E8_ALL_VERTEX.md). Its
complement normalized to have constant term one in lowering
letters has initial 1 at total degree in 1 and 8 by the
zero angular bound on this support. The arc tends to this
stratum with other letters one. On the two rays use the
[end-ray determinant result](WALL_DET_END_RAYS.md).
In each case the same weighted specialization can count just
the critical component containing the ordinary fold. Its
generic degree over its image is therefore odd. Distinct
end pairs have distinct selected branch divisors, and
none of those can be an inner selected divisor on which
the inner meridian is odd.

Run from the borel directory.

~~~sh
python -B tools/check_e8_all_ends.py
python -B tools/check_e8_all_ends_review.py
~~~

The statement concerns geometric monodromy of the specified
inverse maps. Positive scalings are allowed. No comparison
of arbitrary complex scales or unrelated equivariant maps
is required.
