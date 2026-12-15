# Acyclicity at an isolated letter and the last nonzero pairing

These are project deductions for the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
Use the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md),
with \(n\ge7\), \(0<\rho\le p<C<1+\rho\),
\(0<\delta=C-p\le\alpha=C-\rho<1\). Take the hypotheses
and notation of the
[first active velocity calculation](A_STRICT_SECOND_LARGE.md).
In particular \(\lambda_o=0\), the only inactive slot,
and all the active letters have common growth, different
from that of \(o\). The pin jet at order \(p\) is
\[
 J=\epsilon^pD^2g(0),\quad T=\epsilon^{2p}D^3g(0),
 \qquad
 \bar J=k\lambda\lambda^t,\quad
 \bar T_{ijl}=\lambda_i\lambda_j b_l+
          \lambda_i b_j\lambda_l+b_i\lambda_j\lambda_l .
\]
We have \(0<\gamma=\nu g(0)<p\),
\(u=\epsilon^p/g(0)\), \(D_*=p-\gamma>0\).
We assume the full gradient at displacement order \(C\)
is bounded. The marked height is \(A=A_\lambda\ge A_\mu\)
as in the [growth-gap lemma](A_STRICT_DEFORM_HEIGHT.md).

Write \(d=\dot{\log s}\), \(\dot{\ }=\epsilon\partial_\epsilon\).
Subtract a common active entry of \(d\).
Thus \(\bar d_o=\Delta\ne0\), and with
\(r=\min(1,\gamma)\) the first active velocity calculation gives
\[
 d_i=\epsilon^r(z_i+o(1))\quad(i\ne o),\qquad
 L_*=\sum_{i\ne o}\lambda_i z_i
     =(\gamma-A)\Gamma\mathbf1_{\gamma\le1}
                       -\Delta Y_o\mathbf1_{\gamma\ge1},
 \quad \Gamma=\operatorname{res}\epsilon^{-\gamma}g(0).
 \tag{1}
\]
Each \(z_i\) is constant within its maximal pin cluster.

**Theorem.** In the applications of the
[augmented comparison](A_STRICT_SECOND_AUGMENT.md) and
[tangent-normal comparison](A_STRICT_CHANGE_TANGENT.md),
the only remaining possibility in this range is
\[
               C\ge2,\qquad \gamma=1<p,\qquad L_*=0 .
\]
Here the assertion about \(C\) can be strengthened to
\(C\ge 2n/(n-2)\). The theorem does not exclude this last
tie.

## 1. A stronger exchange bound

Let \(m=1\) if the isolated slot has larger growth and
\(m=n-1\) otherwise. Put \(\mu_*=\mu_1\) or \(\mu_n\),
respectively. We claim
\[
                     (1+d_m^\mu)|\Delta|\ \ge\ 2n .           \tag{2}
\]
Indeed the maximum individual monomial pole order is
\(H=-\Delta\mu_*\ge A_\mu\), since \(H\ge A\) by
the nonzero normalized gradient. Reverse the labels by
duality if needed so we can use \(m=1\), and write
\(d_i^\mu=d_i'\) in this paragraph. Then
\[
 |\Delta|\ge\frac{A_\mu}{\mu_1}
      =\frac n2\frac{\sum_i i(n-i)d_i'}{\sum_i (n-i)d_i'}.
\]
If \(d_1'\ge3\) the fraction is at least one. Otherwise
it is at least two, since
\(\sum_{i\ge3}(i-2)(n-i)d_i'\ge\binom{n-1}{3}>2(n-1)\)
for \(n\ge7\), and \(d_1'\le2\). This proves (2).

Assume \(C<2n/(n-2)\). The exchange lemma applies with
displacement order \(C\). The scalar at this displacement
is \(\epsilon^\gamma(\Gamma+o(1))\) coefficientwise by
boundedness of the gradient and \(C>p>\gamma\).
Therefore \(G_o(0)\) has order \(\gamma\) and leading
coefficient \(\mu_*\Gamma\), by evaluating the leading
polynomial in (2) of that lemma. Since
\(G_o(0)=\epsilon Y_o+O(\epsilon^2)\) with \(Y_o\)
nonconstant by strict curvature, we must have
\[
                      \gamma=1,\qquad Y_o=\mu_*\Gamma .
                      \tag{3}
\]

Let \(\partial\) be a fixed angular derivative and subtract
a common active value from its log velocity \(f=\partial\log s\).
The residues of the active ratios are constant in the
angular parameters by §4 of the
[weighted proof](A_STRICT_DEFORM_PIN.md) at order zero.
Consequently \(f_i=\epsilon(\partial z_i+o(1))\) on active slots.
Indeed (1) with \(r=1\) determines the coefficient of each
active log ratio at order one. Write \(f_*=\bar f_o\).

For active \(i,j\) contract \(T\) with \(d\), and separately
with \(f\). The results are respectively
\(\epsilon^p(\dot{\ }-A-p)J\) and \(\epsilon^p\partial J\),
of order greater than one. Eliminate the \(o\) term by
subtracting \(f_o/d_o\) times the first contraction from the
second. At order one this yields
\[
          \bar T[\partial z-f_*z/\Delta,\cdot,\cdot]=0 ,
\]
with vectors extended by zero at \(o\). The vector \(b\)
is nonzero. In fact with \(D\) the negative pin Laplacian
and \(S=\|\lambda\|^2\), formula (2) of the first velocity
proof gives \(3\lambda\cdot b=k^2 S-2\lambda^tD\lambda/S>0\).
Thus vanishing of the contraction forces
\(\lambda\cdot\partial z=f_* L_*/\Delta\): if \(b\)
and \(\lambda\) are independent, compare the mixed term,
and otherwise use the nonzero pure cube.

The scalar derivative and the mixed radial-angular identity
now give
\[
 \begin{split}
 \partial\Gamma&=\lambda\cdot\partial z+Y_o f_*
                      =(1-A)\Gamma f_*/\Delta ,\\
 A\partial\Gamma&=Y_o f_*-\Delta\partial Y_o .
 \end{split}                                                   \tag{4}
\]
For the latter take order one in
\(A\partial g(0)=\dot G(0)\cdot f-\partial G(0)\cdot d\),
a consequence of Hessian symmetry. Choose \(\partial\)
so that \(\partial Y_o\ne0\). Substituting (3) in (4)
forces \(A=AH/(A-1)\), contradicting \(H\ge A\).
This proves the stronger lower bound on \(C\).

## 2. A graph on active letters

Suppose now \(L_*\ne0\). By the
[first velocity proof](A_STRICT_SECOND_LARGE.md),
\(k=0,\ r=\gamma\le1\). Section 1 gives \(C\ge2\),
so that
\[
                   p\ge\rho>C-1\ge1 .
\]
Put \(m_i=b_i/\lambda_i\) on active slots and let
\(a_0\) denote the coefficient called \(a\) in that proof:
\[
   b=a_0\lambda-2D\lambda/S,\quad
   a_0=4\lambda^tD\lambda/(3S^2)<0,\quad
   t_i=m_i+a_0/2 .
\]
Use the pin evaluation matrix \(B\), pair products
\(P_{ij}=B_{ij}B_{ji}\), and oriented triangle products
\(V_{ijl}=B_{ij}B_{jl}B_{li}\) there. By (4) there,
\[
  Q_{ij}:=\operatorname{res}\frac{V_{oij}}{u\epsilon^\gamma},
  \qquad
  Q_{ij}+Q_{ji}=-\frac{L_*}{\Delta}
                          \lambda_i\lambda_j(t_i+t_j).
 \tag{5}
\]
Draw \(i\to j\) when \(Q_{ij}\ne0\). Recall directly
from §4 there, using only (5), the radial contraction and
the pair estimates, that there are no reverse arrows or
directed triangles, and every row sum of \(Q\) is zero.
The proof of these facts precedes the use of a common
velocity on nonsingleton clusters and requires no such
assumption.

## 3. The fourth degree bound

Use the following inputs from the angular calculations.
Here \(\nu R\) for a tensor is its least coefficient order.
We will verify their application below. There is
\(0<\eta<p-\gamma\) with
\[
    \nu J\ge\eta,\quad
    \nu R\ge-\delta,\qquad R=\epsilon^{3p}D^4g(0),\qquad
                        D_*>\delta-4\eta .                    \tag{6}
\]
For active \(i\),
\[
                  \nu P_{oi}\ge p+\eta .                     \tag{7}
\]
Indeed \(Jd=\epsilon^p(\dot{\ }-A)G(0)\), so
\(J_{io}=O(\epsilon^{\gamma+\eta})\), since
\(p-\eta>\gamma\) in the applications below.
In the identity \(P_{io}=P^0_{io}+u^2 G_iG_o-uJ_{io}\)
the reference term has order above \(2p\), while
\(2D_*+1>p+\eta\) by \(p-\eta>\gamma,\ \gamma\le1\).
This proves (7).

Every simple four-cycle on active letters has cost
(the sum of the orders of its entries) at least
\[
                      \min(0,D_*-\delta).
                      \tag{8}
\]
Indeed the mixed fourth log derivative of the normalized
numerator on four distinct active slots is the negative
sum of the oriented four-cycles on those slots, directly by
the exponential-column determinant and the log expansion.
The reference derivative is zero by the Vandermonde formula.
The difference is the fourth mixed derivative of
\(\log(g(\epsilon^p X)/g(0))\), whose order is at least
\(D_*-\delta\) by (6), since the first three derivatives
of the ratio have order at least \(D_*\).
A negative minimal four-cycle on a fixed support would be
unique. In the union of two distinct minimizing cycles take
an arrow of the second absent from the first, and return
along the first. This is a proper cycle, hence has
nonnegative cost by the pair and triangle bounds. The
balanced remainder splits into simple cycles and contains
at most one four-cycle. Its cost is no lower than the
presumed negative minimum, impossible for a union with
twice that minimum. Thus the derivative detects any
negative minimum, proving (8).

A directed four-cycle of \(Q\) would give an active
four-cycle of cost at most \(-4\eta\): multiply the four
triangle products \(V_{oij}\) to obtain the active cycle
times the four pair products \(P_{oi}\). Each triangle
has order \(p\), so (7) gives the claim. This contradicts
(8) and (6). A shortest directed cycle of length at least
five has no chord in either direction, whence
\(t_i+t_j=0\) on every nonconsecutive pair by (5).
The graph on the same vertices joining nonconsecutive pairs
is connected and has an odd cycle, the pentagon in length
five and a triangle thereafter. Thus all \(t_i=0\) on
the cycle, contradicting adjacency.

We have proved **acyclicity**. The
[velocity moment identity](A_STRICT_ROUTE_MOMENT.md)
now finishes the exclusion. Indeed the last two slots in
a topological ordering must both be sinks, since an
outdegree of one would contradict the zero row sum.
But the moment identity gives \(t_i=-3a_0/2\ne0\)
at every sink when \(L_*\ne0\). Equation (5) would
require an arrow between these two sinks.

## 4. Checking (6)

In the [augmented comparison](A_STRICT_SECOND_AUGMENT.md)
use \(a\) for the first nonconstant angular variation
order. If \(a=\alpha\), the pin cubic is radial, which
already forces \(D\lambda\parallel\lambda\) with nonzero
eigenvalue. Thus each active cluster has coefficient sum
zero and \(L_*=0\), contrary to the present case.
For later use **on that remaining tie**, still with
\(k=0\), we record (6) as well. At \(a=\alpha\)
the linear gradient has order \(\alpha\) since
\(C-h\le C-\rho\) and \(a\) is the first positive
spatial order. Thus \(h=\rho<p\). Take
\(\eta=p-\rho=\alpha-\delta>0\). By §3 of that
comparison \(2\delta<1\) and the projected gradient
has order strictly greater than \(2\delta\).
All potential terms through that order depend only on
the radial variable and have at most affine Laplacian,
hence degree at most three. Therefore \(\nu R>-\delta\);
also \(D_*\ge1-\delta>\delta\) and \(p-\eta=\rho>1\).
No nonzero projected cubic is required.

Otherwise \(\delta\le a<\alpha\), and \(a>\delta\)
since \(k=0\) and every potential coefficient below
\(2\delta\) in degrees at least two is a pure quadratic.
Set \(\eta=a-\delta\). The scaled Hessian and fourth
derivative bounds follow by regrading from order \(C\),
and \(p-\eta=C-a>\rho>1\). We have
\(a+1-\alpha\ge2\delta\) by §4–5 there if \(a<2\delta\),
and directly if \(a=2\delta\). Since \(\alpha\ge\delta\),
this implies \(2\delta-\eta\le1\). Consequently
\(D_*\ge C-\delta-1\ge1-\delta\ge\delta-\eta\).

In the [tangent-normal comparison](A_STRICT_CHANGE_TANGENT.md)
put \(h=-\nu DG(0)\). We have \(\rho<h<p\),
using \(k=0\). Take \(\eta=p-h>0\).
The projected order \(m\) satisfies \(2\delta\le m<1\),
and the degree-three gradient bound at order \(C\) is
at least \(\min(3\delta,m)\), by §3 there. This gives
the fourth derivative estimate in (6) and
\(D_*\ge1-\delta>\delta\). The same verification works
for \(h=\rho\) if the leading Hessian and the same
angular bounds are supplied. In particular it does not
assume that the omitted slot has a nonzero coefficient in
the leading Hessian.

## 5. An independent end argument using balanced blocks

We give another proof after acyclicity, without the
velocity moment identity. In the two applications either
\[
    \epsilon^{-\eta}J\to k'\lambda\lambda^t,\quad k'\ne0,
       \qquad\text{or}\qquad
                      J=o(\epsilon^\delta).
 \tag{9}
\]
For the augmented comparison this is the pure quadratic
property through order \(a\) (at \(a=2\delta\) use
divisibility by \(L^2\)). For the tangent-normal comparison
it is the leading Hessian assertion.

First take the nonzero \(k'\) case. The calculation for
(7) now gives
\[
       P_{oi}/(u\epsilon^{\gamma+\eta})
               \longrightarrow k' L_*\lambda_i/\Delta\ne0 .
\]
Conjugate diagonally to make \(B_{io}=1\) for every active
slot. Since \(B_{ij}=V_{oij}/P_{oi}\) in this gauge,
the active block after multiplication by \(\epsilon^\eta\)
is integral and reduces to the matrix
\[
    M_{ij}=
       \begin{cases}
           -\lambda_j(t_i+t_j)/k' & i\to j,\\
           0 &\text{otherwise}.
       \end{cases}
\]
In particular \(M\mathbf1=0\) by (5) and the row sum.
Writing \(Z=\operatorname{diag}(z_i)\), the radial
alternant equation gives
\[
                            M[M,Z]=0 .                         \tag{10}
\]
Indeed multiply the active block of
\(B[B,d]=\epsilon^p(\dot B-pB)\) by
\(\epsilon^{2\eta-\gamma}\). Use the gauge only after
differentiating in the original frame. Active terms on
the left have the indicated reduction. Terms through
\(o\) use a pair of order \(p+\eta\) in this gauge,
and the right side has order at least \(p+\eta-\gamma>0\).

Number the slots topologically. Set
\(S_i=\sum_{j>i}\lambda_j\) in this paragraph.
By (5) the row sum gives
\[
          \sum_{j>i}\lambda_j t_j=-S_i t_i,\qquad
          S_{i-1}t_{i-1}=(S_i-\lambda_i)t_i .
\]
The product at index zero is zero since \(\sum_j b_j=0\)
and \(\sum_j\lambda_j=0\). Split the ordered list at all
zeros of \(S_i\). Each resulting block has zero sums
of both \(\lambda_j\) and \(\lambda_j t_j\).
It starts with \(t_i=0\), by the second relation.
Once a nonzero value occurs it persists to the end
of this block because no interior \(S_i\) vanishes.
The nonzero suffix \(q,\ldots,f\), when present, has
\(t_{f-1}=-t_f\) and no other consecutive pair with
zero sum. Indeed a nonzero \(t_i\) with
\(t_{i-1}=-t_i\) forces \(S_i=0\).
The suffix has at least three slots: length one
contradicts its zero weighted sum and length two
would force equal coefficients \(\lambda_{f-1}=\lambda_f\).

For \(q<j\le f-1\) compare the \(j-2,j\) entry of
(10). There is exactly one intermediate path, through
\(j-1\), so \(z_j=z_{j-1}\). For \(j=f\) compare
the \(f-3,f\) entry instead. Only the intermediate
\(f-2\) contributes since \(t_{f-1}=-t_f\) but
\(t_{f-2}\ne t_{f-1}\); equality of consecutive nonzero
values is impossible by the second relation above.
Thus \(z\) is constant on each nonzero suffix.
We obtain
\[
                 0=\sum_i z_i\lambda_i t_i=\tfrac32 a_0 L_* .
\]
The last equality uses that \(D\lambda\) sums to zero on
each cluster of constant \(z\). This is a contradiction.

Finally if \(J=o(\epsilon^\delta)\), occurring only when
\(\eta=\delta\) above, (7) is strict. Every four-cycle
through \(o\) has cost at least \(p-\delta\).
Indeed \(\nu R_{oijl}\ge\gamma-\delta\) by contracting
with \(d\), using (6) and
\(R[d,\cdot,\cdot,\cdot]=\epsilon^p(\dot{\ }-A-2p)T\).
In lower derivatives of the scalar ratio involving \(o\),
the first derivative has order at least \(D_*+1\),
and the second and third at least \(D_*+\gamma\)
by the contractions in §2 of the first velocity proof.
Thus the mixed fourth log derivative on these four
indices has order at least \(p-\delta\). A least cycle
of smaller cost would again be unique. The union of two
minimizers decomposes as in (8), with at most one
four-cycle and at least one proper cycle through \(o\).
Every proper cycle through \(o\) has cost at least \(p\),
and the others are nonnegative. This proves the bound.

A path \(i\to j\to l\) would give
\[
                  V_{oij}V_{ojl}
             =P_{oj} B_{oi}B_{ij}B_{jl}B_{lo},
\]
with left side of order \(2p\) and right side strictly
above \(2p\), impossible. Thus each slot either has no
outgoing arrow or has no incoming arrow. In the latter
case \(t_i=0\), by summing (5) over the other slots,
using the zero row sum and \(\sum_j\lambda_jt_j=0\).
All slots with \(t_i\ne0\) are sinks, so any two
of them have opposite values by (5). There can be at
most two, impossible again by the weighted sum and
distinctness of the \(\lambda_i\), unless all vanish.
Then the same sum weighted by \(z_i\) gives
\(a_0L_*=0\), the final contradiction.

## Reproducible checks

Run [the exact controls](tools/check_a_strict_deform_block.py)
with

    python -B tools/check_a_strict_deform_block.py

They reconstruct the two height estimates and angular
elimination, test the four-cycle sign by taking the
logarithm from principal minors, split all ordered pairs
of distinct four-cycles, and verify the chord equations
through length eighteen. Two order grids give 9,000
augmented and 25,000 tangent comparisons. An independent
linear kernel computation tests the last implication
of (10) on 90 primitive blocks. The inequalities, cycles
and balanced-block argument in arbitrary rank are proved
above.
