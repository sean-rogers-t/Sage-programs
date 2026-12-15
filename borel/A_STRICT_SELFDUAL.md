# Strict self-dual type A with trivial central character

## Theorem and inputs

Let \(n\ge5\), and let \(\lambda\) be any strictly dominant
self-dual weight of \(\mathrm{SL}_n\) in the root lattice.
Write \(\lambda\) in decreasing sum-zero coordinates, so that
\(\lambda_j=-\lambda_{n+1-j}\) are integers. For the
[trace-normalized character gradients](https://arxiv.org/abs/1701.01538)
the nonconical branch has **odd critical degree on the effective
torus**. Distinct such weights have distinct branches.
Consequently the packet groups for any finite list of these
weights, after repetitions are removed, are independent symmetric
groups. Their signs can be produced with zero total displacement
on simply connected lifts.

These are project deductions. We use the classical Weyl character
formula and the [project results on strict type A](A_STRICT_SESSION.md),
in particular the [unique nonconical critical component](ADE_REGULAR_DETERMINANT.md),
the [alternating containment](REGULAR_ALTERNATING_THEOREM.md)
and the [simultaneous reduction](REGULAR_LIFT_AND_SIGN.md).
There are no paired effective letters here. The effective torus
consists of lists of \(n\) nonzero letters modulo common scalar.
This argument works uniformly even with arbitrarily many odd and
even Dynkin labels. It does not include non-self-dual weights or
central order two. See the [paired extension](A_STRICT_SELFDUAL_PAIRED.md)
for all self-dual weights and the [independent audit](A_STRICT_SELFDUAL_REVIEW.md).

The idea is to keep two reciprocal pairs of free letters. On this
plane the alternant splits into **two** determinants. This differs
from the [single determinant for the classical signed groups](INTEGER_MIXED_PLANE.md).
A displacement giving both members of a pair the same log increment
tests the difference of their two radial slopes. Its curvature has
a definite sign at our marked branch. We will use that sign and
an extra mixed derivative at a pinned letter to treat cancellations
of arbitrary order between the two factors.

## 1. A plane and its curvature

Write \(m=n-4\). Suppress a fixed positive scalar in each character
\(\Phi\) and keep it the same throughout each map \(F=D\Phi\).
Use the plane
\[
                 (x,x^{-1},y,y^{-1},1^{[m]}).
\]
The first two log coordinates are those of \(x,y\) with derivatives
\(D_1,D_2\). Other directions are the **pair means** \(L,M\),
adding the same log increment to the two letters in the first
or second pair, and centered logs of the tail. Use dual coordinates
for all outputs, so \(F_i=D_i\Phi\).

Let \(\pi=(12)(34)\). The map is equivariant for inversion followed
by \(\pi\) on the torus and \(-\pi\) on the target, by self-duality.
The fixed tangent space is the plane. Adjoin independent disjoint
transpositions pairing up the tail with one unpaired letter if
\(m\) is odd. This gives an elementary abelian two-group \(S\).

Set
\[
 a=2\lambda_1,\quad b=2\lambda_2,\quad A=2a+b,\quad
 z=y/x,\quad w=1/y,\quad U=C x^a y^b.
\]
Here \(C>0\) includes the dimension of the middle character and
the map scalar. Then on the plane
\[
                    \Phi/U=1+2z+2mw+O((z,w)^2).
\]
More generally with centered tail letters \(t_j\) and the means
\(L,M\) the three coefficients are
\[
 H(t),\qquad 2H(t)\cosh(L-M),\qquad
 H(t)(e^{-M} X+e^M Y),\qquad
 X=\sum t_j,\quad Y=\sum t_j^{-1},
 \tag{1}
\]
where \(H\) is the middle character divided by its dimension.
This follows from the Weyl formula. The top two and bottom two
positions are singletons, and each first lowering across a cut
comes only from the denominator because shifted gaps are at
least two. A cut incident to the middle block gives the sum
over all its letters, or their inverses.

Use the normal
\(v_*=D_2-\kappa_*D_1\), with \(\omega=(b-a\kappa_*)/(A-1)>0\)
small. Put \(\beta_1(v)=v_1-v_2,\ \beta_2(v)=v_2\).
Solve the two log Hessian kernel equations. With
\(v_0=(-b/a,1)\) they give
\[
     2z\beta_1(v_0)=a\omega+O(\omega^2),\qquad
     2mw=(a+b)\omega+O(\omega^2).
\]
Indeed the simple exponents are \(a,a+b\), and the first-order
linear matrix after diagonal scalings is identity minus
\((a,a+b)^t(1,1)\), invertible since \(A>1\). The third
derivative along \(v_*\) divided by \(U\) starts with
\(-\omega(a\beta_1(v_0)^2+(a+b))\), nonzero to first order.
The image is \((h_1,h_2,0)\) with pole order \(A\),
\[
  h_1/U\to a,\qquad S_*=h_2/h_1,\qquad
  S_*-b/a\sim - A\omega/a .
 \tag{2}
\]
The ratio is nonconstant. The varying normal pairs with the
image to leading order \(-U\omega\), so this is nonconical.

Let \(K_*\) be the full transverse Hessian, on means and centered
tail. There is no coupling of the two blocks by tail symmetry.
For forms on the means use \(B_1=dL-dM,\ B_2=dM\).
With \(p_i=(a,a+b)_i\) their contributions are
\[
 K_*/U=\omega\sum p_i B_i^2/\beta_i(v_0)+O(\omega^2),
 \qquad D_{v_*}K_*/U=-\omega\sum p_i B_i^2+O(\omega^2).
\]
Differentiation always freezes the normal. On centered tail the
leading Hessian divided by \(U\) is the positive scalar \(u_0\)
of the middle log Hessian times the identity. Its \(v_*\)
derivative before division, divided by \(U\), starts with
\(-\omega(u_0+(a+b)/m)\) by (1). For \(m=1\) omit that block.
In particular this is an ordinary ambient fold.

The second fundamental form of the image, meaning the second
target derivative paired with the fixed normal, in these transverse
target directions is
\[
            \Gamma_* = K_*^{-1}(D_{v_*}K_*)K_*^{-1}.
 \tag{3}
\]
Indeed the first lift is by \(K_*^{-1}\), with zero plane
component by inversion with \(\pi\). Source accelerations drop
out. Thus \(U\Gamma_*\) is negative definite, of size
\(\omega^{-1}\) on means and \(\omega\) on the tail.

## 2. What specializes from the general point

We compare to a second weight of the same kind, possibly the
first itself, with \(2a'+b'\le A\) for its top two doubled
entries \(a',b'\). In a tie choose the marked weight with
the larger \(C\). A second weight is tested when its nonconical
branch agrees with the marked branch.

Work over the real Laurent series field in \(\omega\), with
the independent transverse target parameters of the smooth
fold sheet adjoined in succession as Laurent variables in
simultaneous eigenvectors of \(S\). This is a general point of
the branch since one plane output varies and the other parameters
are free. As in [fixed-subgroup parity](WEYL_PARITY_AUDIT.md),
if the other critical points have odd number there is an
\(S\)-invariant field factor of odd degree. This applies to the
other points after deleting the marked section for a comparison
with itself, or to all points in a comparison across weights.
Under successive residues the field degrees stay odd by
valuation uniqueness and the degree formula in characteristic
zero. The final field is an odd extension of the real Laurent
field, and \(S\) acts trivially on it since a group of field
automorphisms has order dividing the extension degree.
We can embed it in real Puiseux series.

No escape occurs at an intermediate reduction. The first nonzero
order vector of torus letters modulo scalars would be \(S\)-fixed
by valuation uniqueness, and annihilated by the final target.
Indeed take the constant coefficient of the log uniformizer
derivative of \(\Phi\), using the chain rule and finite target.
But (2) excludes such a rational vector in the fixed plane.
Consequently we have an actual fixed point, with
\[
                    (x,x^{-1},y,y^{-1},\sigma_1,\ldots,\sigma_m)
                    \qquad(\sigma_i=\pm1).
\]
Normalize a tail letter to one, using the unpaired one when
present. The torus equations give this form directly. The tail
transpositions give equal signs within each pair.

Write \(P\) for the restriction of the competing potential and
\(K\) for its transverse Hessian. At this point the conormal
annihilates the Hessian and the plane gradient equals the
specified target. We also need the full equality
\[
                D_v K=K\Gamma K ,                           \tag{4}
\]
even if the competitor is no longer a fold. Here and below the
normal and graph curvature are written in the same frame and
with the same scalar. We give details since just a rank bound
would not suffice.

Pull the chosen smooth graph equation back by the competing map
in formal coordinates about the specialized point. It has a
repeated divisor through the origin. Indeed use the algebraic
smooth branch chart in the normalization near the marked
immersed critical section, or its étale graph chart over the
independent outputs. In the product with the source substitute
the independent outputs, an étale change of source. At the
generic lift over the chart the graph equation vanishes to
order at least two along a critical prime by conormality.
The specified lift specializes through the whole flag with the
same chart points, so that the closed critical prime contains
the resulting point. Local equations in the smooth local ring
and then its completion preserve this repeated divisor. Equivalently
one can use the [successive specialization of repeated factors](SINGLE_FOLD_POLYNOMIAL_CURVE_SESSION.md)
in the centered graph expansion.

The pullback is invariant under inversion with \(\pi\), fixing
the plane and negating its complement. Thus its mixed Hessian
block vanishes. If its transverse square block were nonzero,
the order would be two and the repeated divisor a unique smooth
germ with transverse normal. It is invariant, and contains the
entire plane germ. Indeed solve for one negated coordinate and
set the other negated coordinates to zero. This would place the
whole plane image in the graph. This is impossible. The nonconstant
scalar \(P\) has support spanning the plane by signed permutation
symmetry. Its gradient is dominant. For example choose a generic
linear ordering of its support and take the highest weight term
and then the highest independent term. This unique maximum-weight
independent pair gives a nonzero term of the Hessian determinant
by the squared-minors expansion. The transverse block of the
pullback Hessian therefore vanishes, giving (4) by the chain rule.
This proof requires neither a regular inverse of \(K\) nor
simple ramification on the competing plane.

At a competing ordinary fold the full graph germ must be the
same as the marked one. The critical equation and independent
target coordinates give a nonsingular implicit system there.
Lifting uniquely back through the valuations gives the critical
section in this germ. In particular a second point cannot
specialize to the marked fold.

## 3. Pinned alternants and height

Write \(N=\lfloor n/2\rfloor\) and \(E_j=\mu_j+(n+1)/2-j\)
for the competing weight \(\mu\). There are \(N\) positive
frequencies with successive gaps at least two, their negatives,
and also zero in odd dimension. At the two free pairs use the
row functions
\[
       p_{+,j}(x)=x^{E_j}+x^{-E_j},\qquad
       p_{-,j}(x)=x^{E_j}-x^{-E_j}.
\]
Include the constant at frequency zero only in the plus space.
Use compatible powers for negative real arguments. Each row and
all its logarithmic derivatives are real up to one common phase,
including at half-integral frequencies.

Separate even and odd columns in the reciprocal pairs of
frequencies and take sums and differences of the free letter rows.
At each sign with \(m_\sigma>0\) tail letters use confluent rows,
log derivative orders \(0,\ldots,m_\sigma-1\). Each row belongs
to precisely one of the plus and minus spaces. At \(+1\) or
integer frequencies even orders are plus, odd minus. At \(-1\)
with half-integral frequencies these assignments reverse.
The counts give two free rows in each space. Also, for
each space there is **at most one** pin where its last row is
followed by a row in the other space, counting only the transition
from the last included row to the first omitted one. Indeed the
two pins have opposite last-row types when both occur, by the
tail multiplicities just established.

All included rows in each space are independent since otherwise
\(P\) would vanish identically. In each space \(\pm\) form a
reduced echelon basis \(f,g\) of the kernel of its pins, naming
the associated functions of one letter by the same symbols.
Their leading frequencies are \(I>J\ge0\), with coefficients
one and with the other pivot absent. Use subscripts \(+,-\)
to distinguish the spaces when needed. Then
\[
 W_\pm=f_\pm(x)g_\pm(y)-g_\pm(x)f_\pm(y),\qquad
          P=\text{constant}\,\frac{W_+ W_-}{W_+^0 W_-^0},
 \tag{5}
\]
where the superscript zero uses the frequencies of \(\rho\).
Each \(W_\pm^0\) is a nonzero constant times
\[
                (X_x-X_y)B_\pm(x)B_\pm(y),\qquad X_x=x+x^{-1}.
\]
Here \(B_\pm\) contains the basic factor for the indicated
row type and one \(X_x-2\sigma\) for every included pin row
of that type at \(\sigma\). The basic factors for integer
frequencies are \(1,x-x^{-1}\), and for half-integral ones
\(x^{1/2}\pm x^{-1/2}\) respectively. This follows by writing
the denominator rows as that factor times polynomials of
successive degrees in \(X_x\). The two numerator functions
\(f,g\) divided by their \(B\) are likewise polynomials, by
the pin constraints. The orders of \(B_+,B_-\) at either
\(y_0=\pm1\) differ by exactly one, including absent pins.
Their leading powers at infinity both equal \(\rho_2\).

By swapping or inverting the free pairs, arrange growth orders
\(p_x\ge p_y\ge0\). The restricted polygon has vertex
\[
             a_0=I_++I_- -2\rho_1,\qquad
             b_0=J_++J_- -2\rho_2.
\]
Indeed each determinant quotient contributes the corresponding
single summand, by division of two leading powers by \(X_x-X_y\).
Its diagonal string has length \(I-J\), counting endpoints.
The full diagonal string is a product of two such strings, of
nonzero root multiplicity at most two. We have \(a_0>b_0\ge0\)
and \(a_0\le a',\ b_0\le b'\).
Thus height \(a_0 p_x+b_0 p_y\) is at least \(A\).

At equality the normal pairing after removing the vertex
monomial has order one, and its two chart log derivatives
equal \(a_0,a_0+b_0\) times that pairing by conormality in the
lowering coordinates. This forces the orders of \(z,w\) each
at most one. Hence by \(2a_0+b_0\le A\) both are one, all
top pivots are retained and \(2a'+b'=A\). Matching the leading
ray forces \(a'=a,\ b'=b\) and the original orientation or
its simultaneous inverse. The first coefficients relative to
the nonzero tail value are \(2,2\sum\sigma_j\) by (1). A
zero sum is impossible in the first kernel equations. The
leading magnitude of the gradient relative to the marked
one is
\[
      \frac{C'}{C}|H'(\sigma)|
              \left|\frac{\sum\sigma_j}{m}\right|^{a+b}
            \le1.
\]
Here primes on the constants and tail character denote the
competitor. The estimate uses the same first-order equations
as in §1. Equality requires common signs and \(C'=C\).
Normalize all tail entries to one. Inversion would negate
the leading gradient and is impossible. Consequently the
point is an ordinary fold of the same form as in §1, unique
for the fixed weight and normal by the implicit equations.

At greater height the leading face value and gradient vanish
by the exposing derivative. This excludes a vertex. At a
diagonal double zero the leading Hessian has rank one in
the angular difference direction. The limiting normal has
unequal coordinates even after all signed permutations, so
cannot lie in its kernel. This leaves only the case
\[
                 |x|\to\infty,\qquad y\to y_0\in\mathbb R^\times .
\]

## 4. Three curvature tests on the lateral edge

Put \(\tau=1/|x|\), use \(D_1=-\tau\partial_\tau\) and
\(D_2=\partial_u\) with \(u=\log(y/y_0)\). All orders from now on
use \(\tau\). Let the outputs have pole order \(d>0\). The
transformed marked normal and slope have the form
\[
  v=D_2-\kappa D_1,\quad S=P_2/P_1,\quad
  \kappa,S\to c\ne0,\quad
  \Delta=S-c\asymp\omega,\qquad
  \beta=\operatorname{ord}\omega=d/A\in(0,1).
\]
Here subscripts 1 and 2 are log derivatives, and
\(d\le a_0<A\). Differentiating \(P\) along the arc, where
the log velocity in the \(y\) direction tends to zero, gives
\[
                 P_1/P\to d,\qquad P_2/P\to dc\ne0.
\]
Indeed the arc derivative has leading term \(P_1\), so \(P\)
has the same pole order. Differentiating each \(P_i\) along
the arc and using \(D_vP_i=0\) gives
\[
       P_{ij}/P\longrightarrow (d,dc)^t(d,dc),\qquad
       D_1S\sim-\beta\Delta .                                 \tag{6}
\]
For the slope use \(D_v S=0\). In particular the Hessian of
\(\log P\) tends to zero, using absolute values as needed.
If \(u=0\) identically the nonconstant slope variation would
have integral order, impossible. Write \(q=\operatorname{ord}u>0\).

For transverse indices \(i,j\) set
\[
                k_{ij}=K_{ij}/P,\qquad
                R_{ij}=D_v K_{ij}/P .
\]
These derivatives are taken before restriction to the arc, and
\(R\) is a matrix, independent of the earlier notation for the slope.
By (3),(4) \(R\) is semidefinite of sign \(\operatorname{sign}\Delta\).
For a positive uniform constant in the inequality, write
\[
 |R_{ii}|\ \gtrsim\
     \omega^{-1}(k_{iL}^2+k_{iM}^2)+
                        \omega\sum_{\rm tail} k_{ij}^2,\qquad
        |R_{ij}|^2\le |R_{ii}R_{jj}|.                          \tag{7}
\]
Indeed \(R=k(P\Gamma)k\). In the original frame \(P/U\to a/d\)
and \(\Delta<0\). More generally for the signed permutation
matrix \(O\) of the plane, let \(a_1=(O(a,b)^t)_1\).
Then \(P/U\to a_1/d\), the normal multiplier from the
original frame tends to \(\det(O)a/a_1\), and the slope change
has the sign of \(\det(O)(S_*-b/a)\), giving precisely (7).
The tail sum is over a fixed basis of centered tail logs.
The same estimates with adjusted constants apply to any fixed
transverse direction such as moving one sign block alone.

The following identities give convenient direct tests. Set
\(A_{\pm,i}=D_i\log W_\pm\), with superscript zero as in (5).
Then for \(i=1,2\) and \(J=L,M\), respectively,
\[
      k_{JJ}=D_i^2\log P+
       (A_{+,i}-A_{-,i})^2-(A^0_{+,i}-A^0_{-,i})^2 .           \tag{8}
\]
Indeed a mean derivative of a free pair interchanges the plus
and minus spaces on its rows and differentiates them. Its second
derivative returns to the original spaces.
In the log determinant second derivative the two squares
\(A_{+,i}^2+A_{-,i}^2\) are therefore replaced by
\(2A_{+,i}A_{-,i}\). For the mixed entry use in each space
\[
       U_\pm=\frac{f(x)Dg(x)-g(x)Df(x)}{W_\pm},
       \qquad
       V_\pm=\frac{Df(y)g(y)-Dg(y)f(y)}{W_\pm}.
\]
These are the off-diagonal entries acting on the two free rows
after pin elimination. The same log determinant differentiation
gives
\[
              k_{LM}=-U_+V_- -U_-V_+ +O(\tau).                \tag{9}
\]
The last term subtracts the Weyl denominator contribution.
It is \(O(\tau)\) even for a limiting pin by the ordinary root
product, since only interactions between the two pairs occur.

We will need one trace bound. For \(y_0\ne\pm1\), if all plane
third derivatives divided by \(P\) are \(O(W)\) with \(W\ge1\),
then
\[
                        R_{ii}=O(W)                           \tag{10}
\]
in every fixed transverse direction. Use the radial identity
\[
 \Delta_{\rm Eucl}\Phi+
 \sum_{j<l}\frac{t_j+t_l}{t_j-t_l}(D_j-D_l)\Phi=c_\mu\Phi ,
\]
where here \(D_j\) mean the original individual letter derivatives.
It follows by applying the Laplacian to both alternants. At
repeated tail letters the corresponding term is the Hessian
on \(e_j-e_l\), by taking the limit. All other rational
coefficients and their plane derivatives are bounded since
the free pairs do not meet each other or a pin at this limit.
Differentiate with \(v\), divide by \(P\), and use (6). The
transverse contribution is a positive definite contraction of
\(R\), coming from the Laplacian and the extra repeated-letter
squares. Equations (7) and the plane bound prove (10).

## 5. The two angular brackets

In each space let \(G=g/B,\ T=f/B\) evaluated at \(y\), and
write \(\delta=I-J\ge2\) in that space. Up to a unit, analytic
in \((\tau,u)\), the determinant quotient is
\[
           \tau^{-(I-\rho_1)}
           \left(G(u)-\frac{g(x)}{f(x)}T(u)\right),
           \qquad g(x)/f(x)\sim c_0\tau^\delta .              \tag{11}
\]
All units have ordinary integral expansions after removing
the indicated powers. For the two terms of a bracket compare
their orders, using \(q=\operatorname{ord}u\).

We first rule out an equal-order balance. A cancellation at
equal order cannot reduce the leading coefficient of a bracket
to zero. Indeed write \(r=G/(G-g(x)T/f(x))\) for each bracket.
The second log derivative in \(x\) is, up to bounded terms,
\((\delta+O(\tau))^2 r(1-r)+O(\tau)(1+|r|)\).
The sum must be bounded by (6), impossible if any \(r\) is
unbounded since all are real. Thus a balanced bracket has
\(r\) tending to a real number other than zero and one.
Moreover (6) gives the limiting equation
\(\sum\delta^2 r(1-r)=0\), so **both** must balance.

Write the initial product after \(u=\tau^q t\) and removal of
its scalar power as
\[
                    B(t)=C t^l(t^{h}+b_1)(t^{H}+b_2),
\]
with \(h,H>0,\ l\ge0\), nonzero constants and
\(qh=\delta_+,\ qH=\delta_-\). The limiting \(t_0\ne0\)
has \(B(t_0)\ne0,\ B'(t_0)=B''(t_0)=0\) by the bounds on
the first and second log derivatives.
The two separate log derivatives of the stripped brackets,
multiplied by \(u\), have nonzero opposite limits. Indeed each
limit is of the form \(l_i+h_i r_i\) with \(l_i\ge0\),
\(l_1+l_2=l\), and one \(r_i\) lies strictly between zero and
one by the balance variance equation.

Write \(T_0>0\) for the positive limit and \(C_0\) for the
difference of the orders of the two denominator factors at
\(y_0\), taking that same space first. Thus \(C_0=0\) off a pin
and \(C_0=\pm1\) at a pin. By (8) and (6)
\[
 u^2 k_{MM}\to(C_0+2T_0)^2-C_0^2 .
\]
But \(R_{MM}=O(|u|^{-3})\) by differentiating (8),(11),
including the explicit denominator. Hence (7) requires this
limit to vanish. Necessarily we are at a pin and \(T_0=1\).

In this remaining case \(B'''(t_0)\ne0\). To see this name
the positive-limit space second, interchanging \(h,H\)
if needed. The two \(l_i\) are even since \(G,T\) in (11)
are even at the pin. Hence \(l_2=0,\ H r_2=1,\ h r_1=-1-l\),
since the interior \(r_i\) belongs to the positive-limit
space. Vanishing of the second log derivative gives
\(H-1=(1+l)(h+1+l)\). If the third also vanished, applying
\(t\partial_t\) once more would give
\(H(1-2r_2)=h(1-2r_1)\), since the two nonzero variance
terms cancel. Thus \(H-2=h+2(1+l)\). Combining gives
\(l(h+l)=2\), impossible for even \(l\ge0\) and positive
\(h\).

Now use the scaled plane determinant equation
\[
       (P_{11}/P)(\tau^{2q}P_{22}/P)-(\tau^q P_{12}/P)^2=0.
\]
It is analytic in \(\tau,\tau^q,t\), treating the first two as
independent series variables after the substitutions in (11).
At the limit its derivative in \(t\) is
\(d^2 B'''(t_0)/B(t_0)\ne0\) by (6). Thus \(t\) is an
analytic function of \(\tau,\tau^q\). In fact the scaled
quantities use only \(\tau,\tau^{2q}\), since the quotients
\(G,T\) are even in \(u\) at a pin, and a scaled angular
derivative is differentiation in \(t\). The other factors
depending on \(y\) in (11) are even as well. Consequently
\(\tau^q P_2/P\) is an analytic series in \(\tau,\tau^{2q}\)
of exact order \(q\) by (6). This forces \(q\) integral.
But the slope variation then has integral order, impossible.

## 6. A single dominant term in each bracket

Multiplication of the first log derivative by \(u\) now gives
the sum of the vanishing orders at zero of the chosen terms
in (11). It tends to zero, so both chosen terms are units
after removing their \(\tau\)-powers. At least one chooses
the second term, by the vanishing of the leading face.
Call such a space switched. Its factor has the form
\[
  \tau^{-(J-\rho_1)}
    \text{unit}\ (1+r),\qquad
       r=-\frac{f(x)g(y)}{g(x)f(y)}
          =\tau^{-\delta}u^h\,\text{unit},\qquad h\ge1 .
\]
Here \(r\) is new notation. An unswitched factor has power
\(-(I-\rho_1)\) times an analytic unit. Write \(E\) for the
chosen frequency, \(J\) or \(I\), respectively. Put
\[
       s=\min_{\rm switched}\{(h-1)q-\delta\},\qquad s+q>0.
\]
In particular the largest size of a \(D_2 r\) is comparable
to \(\tau^s\). The bounded smooth part in \(D_1\log P\)
is \(d+O(\tau)\). Its angular derivatives of positive order
are \(O(\tau)\). From (6), \(D_1 S=O(\tau+\tau^s)\)
if \(s\ge0\), so always \(s\le\beta<1\).

We first dispose of a limiting pin. For \(s>0\) it would
give \(P_2/P\to0\) by evenness. For \(s\le0\), the leading
terms of \(D_2 r\) of order \(s\) must have nonzero difference
between the two spaces, counting an absent term as zero.
Indeed the leading terms in \(D_2^2\log P\) of order \(s-q<0\)
must cancel. They are \((h-1)D_2r/u\) to first order, with
\(h\) positive even by the pin. This requires opposite signs.
But in (8) the difference of the denominator slopes in the
second direction is \(\pm1/u+O(u)\), and the numerator
difference changes this by a term of exact order \(s\).
For the latter assertion the smooth units in (11) are even,
so their derivative is \(O(u)\). Thus (8) gives
\(|k_{MM}|\asymp \tau^{s-q}\), and its derivative gives
\(R_{MM}=O(\tau^{s-2q})\). The derivative bound follows
by one more angular derivative costing at most \(q\) in order,
or a radial derivative preserving order. This violates (7)
since \(s<\beta\). Henceforth \(y_0\ne\pm1\).

Use (8) in the first direction. It gives
\[
 \begin{split}
      k_{LL}&\to(E_+-E_-)^2,\qquad R_{LL}=O(\tau^s),\\
      R_{ii}&=O(1+\tau^{s-2q}) \quad\hbox{for transverse }i .
 \end{split}                                                   \tag{12}
\]
Indeed \(D_vP/P=O(\omega)\) by (6) and the marked normal.
All terms in \(D_v k_{LL}\) other than smooth terms of order
at least one are \(O(\tau^s)\), since the first log derivative
in \(x\) sees a switched correction of order at least \(s+q\).
The second estimate uses (10) with the direct bound from (11).
In particular \(E_+=E_-\) if \(s\ge0\).

Here are two useful consequences of (9) and (12).

* If \(s<0\) then the leading \(D_2 r\)'s must cancel by
  boundedness of \(P_2/P\). Both spaces switch, with equal
  \(h\) and equal \(\delta\). Indeed multiply \(D_2^2\log P\)
  by \(u\) and compare the coefficients \(h-1\). The tie in
  \(s\) now identifies \(\delta\).
* Whenever both switch and tie for \(s\), their \(I\)'s are
  equal. In fact in each such space the exact orders of
  \(U_\pm,V_\pm\) in (9) are \(-I_\pm,s+I_\pm\)
  respectively. Use \(W\sim-g(x)f(y)\), the nonzero leading
  frequency gap in the first Wronskian and the zero of
  order \(h\) in the second.
  Unequal \(I\)'s would give \(k_{LM}\) exact order
  \(s-|I_+-I_-|<(\beta+s)/2\), contrary to (7),(12).

Thus \(E_+=E_-=E\) in all cases. In a tie the two gaps
\(\delta\) and zero orders \(h\) also agree. Use \(\delta\)
for the common or uniquely minimal space's gap.

## 7. The sign obstruction and its only cancellation

At order \(s\) write \(Z\) for the sum of the leading
\(D_2 r\)'s of minimal order, with the power of \(\tau\)
included. If \(Z\ne0\), then \(s\ge0\) and
\[
              D_1 S\sim \delta Z/d,\qquad
              R_{LL}\sim \delta^2 Z .                         \tag{13}
\]
Indeed in \(D_1\log P\) each switched correction starts
with \(\delta r\), since \(D_1 r=(\delta+O(\tau))r\).
In \(D_1^2\log P\) it starts with \(\delta^2r\).
Angular differentiation gives the displayed terms.
In the slope derivative the radial derivative of the denominator
is \(O(\tau+\tau^{s+q})\), and in (8) the squared slope
difference has higher derivative order by the common \(E\).
Also \(k_{LL}=o(1)\), so the term
\(k_{LL}D_vP/P\) is negligible. Now (6) gives \(R_{LL}\)
the **opposite** sign to \(\Delta\), contradicting (7).

Suppose \(Z=0\), so that both spaces switch with the same
pivots. If \(s<0\), (8) immediately gives
\(R_{LL}=o(\tau^s)\), since the contributions of order \(s\)
just canceled. If \(s\ge0\), then
\[
           2s+q\le\beta,\qquad R_{LL}=O(\tau^{2s+q}).          \tag{14}
\]
Here are the details to keep track of secondary cancellations.
In \(r_++r_-\) write the part with the leading radial power
as \(\tau^{-\delta} u^h L(u)\) with \(L\) analytic.
If \(L\) has order \(l\), its angular derivative contribution
has exact order \(s+lq\), and the undifferentiated term has
order \(s+lq+q\). For \(L=0\) take these orders infinite.
All other linear terms in the \(r\)'s after summation have
order at least \(1+s\) even with one angular derivative.
The same cancellation estimates hold after radial derivatives,
which at leading power just multiply by \(\delta\).
All terms quadratic or higher in the \(r\)'s have order at
least \(2s+q\) with at most one angular derivative.
Thus if \(s+lq<\min(1,2s+q)\), the very same comparison (13)
applies to the first surviving linear term, with \(Z\)
replaced by that angular derivative. In using this comparison
the undifferentiated \(k_{LL}\) has order at least
\(\min(1,s+lq+q,2s+2q)\) by (8). This case is impossible.
Otherwise both \(D_1S\) and \(R_{LL}\) are
\(O(\tau^{\min(1,2s+q)})\), proving (14) by (6).

## 8. A pin detects the canceled term

Continue with \(Z=0\). Write \(I=I_+=I_-\),
\(J=J_+=J_-\). We have \(J>\rho_1>0\) since
\(d=2(J-\rho_1)>0\). Both \(g\)'s vanish at \(y_0\)
to order \(h\), both \(f\)'s are units there. Differentiate
\(g_+\) in the letter variable. It changes row type because
\(D p_{+,j}=E_j p_{-,j}\). In the minus space all pin
constraints hold except possibly its last row at the sign
where the following row is plus and omitted. There is at
most one such row by §3. But
\[
                        Dg_+-Jg_-
\]
has order \(h-1\) at \(y_0\), so is not zero. Both its
pivot coefficients vanish. Consequently that exceptional row
must exist. Call its sign \(\sigma\). We have
\[
                Dg_+-Jg_-=b_\sigma H,
\]
where \(H\) is the minus-space column dual to that last row,
zero on the other pins and with both pivot coefficients zero,
and \(b_\sigma\ne0\) is the next row evaluated on \(g_+\).
This identity uses the same scaling of derivative rows,
without factorials. The leading frequency of \(H\) is below
\(J\).

Let \(N_\sigma\) move all letters at this pin by a common log
increment, leaving the other letters unchanged. This is a
fixed transverse direction modulo common translation. We claim
\[
 \begin{split}
       k_{L N_\sigma}&\asymp \tau^s,\\
       |R_{L N_\sigma}|&\asymp \tau^{s-q}
                                           \quad(h\ge2).       \tag{15}
 \end{split}
\]
For this assertion use \(s<0\) or (14), so in particular \(s<1\).
A pin derivative shifts each included row to the next derivative.
All shifts except the last duplicate another row even after
differentiating a free pair. The new row is a plus row. In
the mixed determinant the free plus row at \(x\) must therefore
change to a minus row. Equivalently, differentiating the log
determinant gives minus the product of the two corresponding
row replacement coefficients. The first, on the free plus
row, is
\[
       \frac{a_\sigma g_+(y)-b_\sigma f_+(y)}{W_+}
             \sim b_\sigma/g_+(x),
\]
where \(a_\sigma\) evaluates the same new row on \(f_+\).
The second, on the pinned minus row, is
\[
           DH(x)-A_{-,1}H(x)-U_- H(y).
\]
Indeed subtract the two free-row dual columns times \(H(x)\)
and \(H(y)\) from \(H\) before using the differentiated free
row. The last summand has exact order \(s-J\) by the order
of \(U_-\) and the order \(h-1\) of \(H(y)\). The other
two have order at least \(1-J\). The denominator contribution
is \(O(\tau)\) by the root product. This proves the first
assertion. For \(h\ge2\) the angular derivative on \(H(y)\)
alone drops the order by \(q\) at the leading term. Indeed
other units are analytic or involve \(1+r_\pm\), with
\(D_2r_\pm=O(\tau^s)\) and \(s>-q\). All higher terms
just bounded still have higher order after a possible loss
of \(q\). Radial derivatives preserve orders, and
\(D_vP/P=O(\omega)\), proving (15).

If \(h=1\) then \(s=-\delta\le-2\). Equation (7) gives
\(|R_{LL}|\gtrsim\tau^{\beta+2s}\) by (15), contradicting
(12). If \(h\ge2\), equations (7),(12),(15) require
\[
      \tau^{2s-2q}\lesssim |R_{LL}|(1+\tau^{s-2q}).
\]
For \(s<0\) this contradicts \(R_{LL}=o(\tau^s)\).
For \(s\ge0\) it contradicts (14) since
\(2s+q+\min(0,s-2q)>2s-2q\). This finishes the lateral
exclusion.

## 9. Reading the remaining weight from the full germ

The equal-height point was unique for the same weight.
Consequently the marked section is the only possible odd
contribution there. All other generic critical points together
must have even degree. This proves individual oddness. If two
branches agree, applying this to the second weight ensures that
the comparison also has a surviving odd-degree factor. Hence
the full ordinary fold germs in §3 agree.

To recover the whole middle character, set the two mean
outputs equal to zero and allow the centered tail outputs to
vary. Take \(R=h_1/a\) as radial parameter and \(g\) the
tail target divided by \(R\). In this paragraph \(R\) denotes
this scalar only. Write \(f=\log H\) near the tail identity.
For \(z,w\) small and comparable, the leading solution in (1)
is
\[
              L=M,\qquad e^{2M}=X/Y,\qquad g=D f .
\]
The first two equations have invertible linearization after
removing the common small factor for comparable \(z,w\) with
nonzero ratio. The last equation is invertible by positive
covariance. In the fold equation eliminate the transverse
Hessian block. At the kernel vector \(v_0\) the leading mean
coupling vanishes, since each of the two mean derivatives
vanishes in the respective first grade. The remaining coupling
with the centered tail is \(O(z,w)\) after removing the common
monomial, hence changes the first fold equation only in second
order. Thus its first relation is exactly that in §1 with
\(m\) replaced by \(\sqrt{XY}\). More explicitly set \(w=z t\)
and divide the mean equations and the Schur-complement fold
equation by \(z\). At \(z=0\) the mean equations give the
displayed solution independently of nonzero \(t\). The tail
equation is independent of \(t,L,M\), and the remaining
relation, after removing a nonzero scalar, is
\[
             2\beta_1(v_0)^2+2t\sqrt{XY}=0
\]
with nonzero derivative. The leading radial Hessian coefficient
after eliminating the centered tail contains
\(H-(DH)^t(D^2H)^{-1}DH\), nonzero by continuity near the
identity. The mean Hessian divided by the
monomial and by \(z\) is nonsingular there, so this elimination
is analytic. The radial parameter \(R^{-1/A}\) is \(z\) times
a unit on a fixed choice of root. This justifies recovering
the leading angular germ from the actual graph.

It follows that the limit of
\(R((h_2-bh_1/a)/R)^A\) is a nonzero constant times
\(H(XY)^{(a+b)/2}\) over \(g=Df\), by using
\(R\sim C H z^{-a}w^{-a-b}\) and (1). Normalize at zero
and take logs. This gives the function
\[
            (f+p)((Df)^{-1}g),\qquad
            p=\tfrac{a+b}{2}\log(XY/m^2).
\]
For \(m\ge2\) the two Hessians at zero are \(u_0 I,v_1 I\)
with \(u_0,v_1>0\). The second derivative of this germ gives
\(1/u_0+v_1/u_0^2\), determining \(u_0\). A first difference in
degree \(j\ge3\) by \(Q_j\) would change the germ in that
degree by
\((1-j(1+v_1/u_0))Q_j(g/u_0)\), as in
[the two singleton Taylor test](A_STRICT_CONTACT.md).
Thus the normalized tail characters coincide. Their highest
weights agree and the centered shift is fixed by self-duality.
For \(m=1\) the middle entry is automatically zero.

This proves the distinctness assertion. The nonconical meridians
have zero abelianized totals by lifting their inertia cycles
locally near the actual inverses, since generic escape is
conical. The [simultaneous reduction](REGULAR_LIFT_AND_SIGN.md)
now gives the stated permutation conclusion.

## Checks

Run [the standalone checker](tools/check_a_strict_selfdual.py)
with Python and SymPy. It uses the generating function for
complete symmetric functions and Jacobi–Trudi in the original
letters, independently comparing second derivatives to the
two separated pinned systems. In 48 weight and pin configurations
there are six vanishing restrictions and 1,134 scalar log
Hessian comparisons in the others. The checks include both
orders of confluence, negative letters, the off-diagonal
replacement and mixed free-pair and pin derivatives. They
are separate from the all-rank argument.

An audit caught an incorrect shortcut in §5. For positive
\(l\), \(B\) can have four nonconstant monomials and its
third derivative can vanish with the first two. For instance
at \(t=1\) take \(l=2,\ h=14,\ H=2,\ b_1=6,\ b_2=-3/2\).
The proof uses the curvature equation before differentiating
the balance a third time.
