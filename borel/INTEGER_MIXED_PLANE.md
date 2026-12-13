# Odd branch sign with arbitrary integer tail signs

See the [independent audit](INTEGER_MIXED_PLANE_AUDIT.md). The [unrestricted B and C determinant](BC_SPECIAL_END.md) now supplies the alternating bound throughout rank at least four. The [joint comparison](SIGNED_JOINT_BRANCH.md) separates the signs in that range.

## Result

Take a strictly dominant weight with **integer vector coordinates** in
\(B_n,C_n\) for \(n\ge3\), or \(D_n\) for \(n\ge5\).
On effective deck orbits the nonconical branch through the positive-tail
vertex fold has **odd generic critical degree and odd meridian sign**.
The same holds for integer \(D_4\) by the [signed plane proof](SIGNED_PLANE_PARITY.md).
There is no power-of-two restriction on \(n-2\).

This proves symmetry on those orbits in D using the existing
[determinant](ADE_REGULAR_DETERMINANT.md) and
[alternating containment](REGULAR_ALTERNATING_THEOREM.md) arguments.
It gives symmetry likewise in B and C whenever the alternating lower
bound is available. In particular the sign argument itself does not
need the [double-bond gcd hypotheses](BC_EDGE_GCD_DETERMINANT.md).
It concerns individual branches. It gives neither a count of exactly
one critical orbit nor joint independence of signs.

This is a research deduction. The classical inputs are Weyl's character
formula, the weight polytope and the radial identity (obtained below by
applying the ordinary log Laplacian to both alternants). We use the
[torus formula](https://arxiv.org/abs/1701.01538) and project results
on [deck maps](UNIVERSAL_TORUS_DECK_THEOREM.md),
[weighted parity and escape](WEYL_PARITY_AUDIT.md) and
[the signed plane](SIGNED_PLANE_PARITY.md), including its two-germ
calculation in odd D.

The extra difficulty is that the fixed tail signs may now vary
independently. Even many of the maximal minors of the pinned evaluation
rows can vanish. We use the **ambient branch Hessian** to test each
nonempty sign block separately, allowing even a zero transverse
derivative there. One row replacement per block then puts the two
blocks in direct contact with the same angular ordinary differential
operator. The parity test is over a Laurent field in the vertex
parameter itself. This excludes an even denominator in the one
remaining possible angular balance.

## 1. The prescribed branch and its curvature

Use \(k=n-2\) tail coordinates. Write the unscaled map as
\(F=D\Phi,\ \Phi=\chi_\lambda\), with \(D\) in log vector coordinates.
In B these letters are the effective torus. In C and D for even
coordinate sum divide them by common negation. For odd sum they
already are the effective torus. In this last case only, if the weight
is self-dual, take orbits of \(j(t)=-1/t\) coordinatewise. No other
pairing is used.

Write \(a=\lambda_1>b=\lambda_2>1,\ A=2a+b\). Use the starting plane
\((x,y,1^k)\), and \(U=x^a y^b,\ z=y/x,\ w=1/y\). Later we will allow
each tail sign independently. On all those planes \(F\) has zero tail
components by sign symmetry (even sign symmetry suffices in D).
Let \(S\) consist of the tail coordinate inversions, even in D.
The fixed Lie space is precisely the initial plane. At each such
point the tail Hessian is diagonal and constant on each sign block.
Indeed all coordinate sign characters in the tail are nontrivial
and distinct, also for \(k=3\) in D. The maps have no mixed
plane-tail second derivatives of the scalar there.

Choose the same vertex normal \(v=v_0+\epsilon v_1\) as in the
signed plane proof, with \((a,b)\cdot v_0=0,\ v_0\ne0,\ (a,b)\cdot v_1=1\).
On the positive-tail plane the implicit solution of \(D^2\Phi\,v=0\)
at \(z=w=0\) after removing \(U\) has \(z,w\) both of order one in
\(\epsilon\). Recall the ingredients explicitly. The projected
leading term has the tail character of highest weight
\((\lambda_3,\ldots,\lambda_n)\) as coefficient. Its first lowerings
in \(z,w\) have that same coefficient, respectively that coefficient
times the character \(V\) of the standard tail representation.
Indeed for either simple grade, the strict omitted label means no
extra Weyl numerator term at grade one. The first grade from the
denominator gives the root \(e_1-e_2\) in the first case and
\(e_2\pm e_j,\ j\ge3\), also \(e_2\) in B, in the second. This is
an equality of tail characters. Write \(D_+=V(1)\).

For a quick check use the simple plane directions
\(\beta_1=e_1-e_2,\ \beta_2=e_2\), and \(d_1=a,\ d_2=a+b\).
Both evaluations \(\beta_i(v_0)\) are nonzero, of opposite signs.
The linearized equations give
\[
 \beta_1(v_0)z=\frac{d_1\epsilon}{A-1}+O(\epsilon^2),\qquad
 \beta_2(v_0)D_+ w=\frac{d_2\epsilon}{A-1}+O(\epsilon^2).
\]
The linearization is invertible since \(d_1+d_2=A>1\).
The normalized third kernel derivative has first coefficient a
nonzero common factor times \(\sum d_i\beta_i(v_0)^2\).
Thus we have an ordinary plane fold. The tail Hessian \(h I\) has
nonzero leading coefficient after division by \(U\), since the
leading tail character has positive second moment in every direction.
So it is also an ordinary ambient fold.

Write \(H=F\) at this point. It has pole order \(A\), leading
line \((a,b)\), precisely first-order departure in projective
direction from that line, and \(v\cdot H\) has pole order \(A-1\).
Indeed the correction transverse to the vertex is proportional
in simple components to \(d_i/\beta_i(v_0)\), and the pairing
after normalization has first multiplier \(-\epsilon/(A-1)\).
In particular the branch is nonconical and its planar value over
\(\mathbb R((\epsilon))\) annihilates no nonzero rational planar vector.

Take either plane output and all tail outputs as independent
coordinates of the specified smooth formal branch. Use the equation
\(\mathcal L=0\) given by subtracting its graph from the other plane
output, scaled by a bounded unit to give normal \(v\) at \(H\).
The Hessian in the independent plane coordinate is \(O(\epsilon/U)\)
since the normal slope varies by \(O(\epsilon)\) and the plane
output has a pole of order \(A\). The mixed entries vanish by
symmetry. The tail part of the Hessian is
\[
                    -\gamma I,\qquad
                 \gamma=D_v h/h^2,\qquad
                    \gamma\asymp\epsilon/U.                   \tag{1}
\]
Here and below \(\asymp\) compares real magnitudes. As in the signed
plane proof lift first transverse variations on the critical locus
by \(h^{-1}I\), with zero plane velocity by symmetry. The normal
kills second source variations. For the **nonzero** leading term
of (1), relative to the leading character the normalized coefficients
of \(h\) at \(z,w\) are unchanged at the first and multiplied by
\(1+\eta\), \(\eta>0\), at the second. This follows by taking the
second moment of the tensor product with \(V\), whose own second
moment is positive and first moment zero. Thus
\[
        D_v h/h=-\frac{\epsilon}{A-1}(1+(a+b)\eta)+O(\epsilon^2).
\]
These estimates apply also after a signed change of plane frame
and rescaling the normal by any bounded unit.

## 2. Odd-degree specialization and two necessary identities

Work over \(K=\mathbb R((\epsilon))\). Consider the specified formal
smooth branch through \(H\) from the ordinary fold. Take as free
parameters changes in the first plane output and each tail output.
They diagonalize \(S\) and the graph and critical section are formal
over \(K\). Embed this formal chart into the iterated Laurent field
in these parameters over \(K\). This is a general point of the
algebraic branch since \(n-1\) coordinates are independent. One
may take the closure of the section's image as the branch. It
remains irreducible upon complexification since the ambient
iterated Laurent field is real with no algebraic constant extension
of \(\mathbb R\) inside it.

As in [weighted specialization](WEYL_PARITY_AUDIT.md), count general
critical orbits with weight one or with weight \(e-1\) for divisorial
ramification index \(e\). The second sum gives the meridian parity
since this branch is nonconical so the general inverse has no escape.
The generic inverse supports here are finite separable algebras and
the geometric counts agree with the sums of field degrees after
base change. The selected section supplies an invariant factor
of degree and weight one for either count. If either parity fails,
there must be a further \(S\)-invariant field factor of odd degree,
since \(S\) is a 2-group acting semilinearly and preserving weights.

Follow this factor down the iterated specializations. At each step
the valuation extends uniquely, and residue degree and ramification
index are odd by the characteristic-zero degree formula. The lifted
target stays finite. An escaping torus order vector \(\xi\ne0\)
must be killed by the reduced target. In fact the constant
coefficient of a log uniformizer derivative of \(\Phi\) is zero,
and the chain rule with finite \(F\) gives precisely this pairing,
using a coefficient field in the completed extension. Where a
simultaneous common negation is quotiented out, the order vector
is unambiguous on lifting to vector letters. Any invariant order
vector is planar and would still be killed on final reduction,
impossible by the choice of \(H\).

Here are details when taking pairs under \(j\). A nonsplit pair has
no nonzero order vector on a lift. Its two orders are opposite by
\(j\) and identical by valuation uniqueness. If the pair splits and
has nonzero orders, either an order is invariant as above or some
\(s\in S\) exchanges the two orientations. In the latter case the
first vector letter \(x\) has order zero, since \(s\) leaves that
coordinate alone. The semilinear action on its value sends it
to \(-1/x\). It remains a nonzero unit under every subsequent
specialization, by this same identity and valuation uniqueness.
But the final action of \(S\) on the residue field over \(K\) is
trivial since its degree is odd. This would give \(x^2=-1\),
impossible in an odd extension of a real ordered field. These
arguments apply step by step. Zero order vectors simply reduce
inside the torus or its quotient, by reducing unit letters on a
lift. The finitely many fixed points of \(j\) are avoided throughout
since the final target varies.

Thus the final point is fixed by \(S\) over an odd extension of
\(K\). In the common-negation quotient the first coordinate prevents
any fixing equation from involving simultaneous negation.
In the paired quotient both lifts are real in a real closure
(a conjugate exchange would give \(\bar x=-1/x\)), hence \(S\)
cannot exchange them either. Consequently all tail entries are
signs \(\pm1\). Where a pair or simultaneous negation remains,
choose the lift with first tail letter \(+1\). This unique lift
is defined over the odd extension as well.

We may calculate now in real Puiseux series, keeping one important
restriction. The final field has odd ramification over \(K\) and
residue \(\mathbb R\). Equivalently one may choose its uniformizer
to have an odd power \(\epsilon\), by extracting a unit root.
Thus the \(\epsilon\)-order of every nonzero displacement of a unit
from its constant value has **odd reduced denominator**.

At the surviving point of the full torus, besides \(F=H\) we need
\[
       (D F)^T v=0,\qquad
       \operatorname{rank}D^2(\mathcal L\circ F)\le1 .         \tag{2}
\]
To see both, work first at general inverses over the smooth graph.
The local branch equation pulls back along a ramification divisor
to order at least two. At a general smooth point of that divisor
its differential vanishes and its Hessian has rank at most one,
also in log coordinates. Equivalently take a local defining
equation raised to \(e\) times a unit. The equations use just the
first two derivatives of the smooth graph, which at a general
point are those of the algebraic branch in implicit coordinates.
The formal derivatives of the specified sheet agree there.
They specialize to its derivatives at \(H\), regular throughout
the iterated specialization. The remaining entries come from
Laurent polynomials on unit letters. Vanishing and the minor identities
therefore persist, with the same conclusion on lifting from either
quotient (the paired quotient is étale here). This makes no
assumption that the competing critical point is still a fold or
that its transverse derivative is invertible.

Specialization to the original fold itself on deck orbits cannot
give an extra factor. The implicit inverse on the critical locus
is unique there. Concretely take the independent target coordinates
and the equation for the critical determinant. Their source
Jacobian is invertible at that fold. At each reverse step it remains
invertible on the selected section and Hensel uniqueness forces the
same solution. Likewise any other ordinary fold reached this way
would have to give the identical formal branch germ. Its own
implicit critical inverse over the independent coordinates
would lift back uniquely, so its formal expression for the remaining
output must coincide in the iterated Laurent field.

## 3. Two-row formula and equal height

Write \(P=P(x,y)\) for the restricted scalar at the competing tail
signs. Reorder or invert \(x,y\) so their growth orders are weakly
decreasing and nonnegative. Transform target and conormal in the same
orthogonal frame. The restriction is invariant by all such changes.
In D an extra inversion can be absorbed by one tail inversion.

Use \(E_j=\lambda_j+\rho_j\) in decreasing order, taking the absolute
value of the last entry in D when needed. Here \(\rho_j=n-j\) in D,
\(n-j+1\) in C and \(n-j+1/2\) in B. Adjacent gaps are at least two.
For the relevant Weyl determinant use
\[
\begin{array}{c|cc}
 & p_j(t)& b_0(t)\\ \hline
 D&t^{E_j}+t^{-E_j}&1\\
 C&t^{E_j}-t^{-E_j}&t-t^{-1}\\
 B&t^{E_j}-t^{-E_j}&t^{1/2}-t^{-1/2}.
\end{array}
\]
Thus \(p_j/b_0\) is polynomial in \(T=t+t^{-1}\). In D the additional
sine determinant term contributes neither to \(P\) nor through
second order in tail logs, even after plane derivatives. Indeed
after removable Vandermonde division it is odd about each of the
pinned signs in its own log variable, or zero, and \(k\ge3\).

Write \(m_\sigma\) for the number of tail entries at sign
\(\sigma=\pm1\).
Put
\[
             B(t)=b_0(t)\prod_\sigma(T-2\sigma)^{m_\sigma}.
\]
The row at \(t=\sigma\exp s\) in the numerator has only even
or only odd powers of \(s\), according also to the denominator
row with \(E_j\) replaced by \(\rho_j\). Let \(\eta_\sigma=0\)
or \(1\) respectively. The derivative rows needed for confluence
are
\[
      R_{\sigma,l}=(c_{\sigma,j}E_j^{2l})_j,\qquad
       0\le l<m_\sigma,\qquad c_{\sigma,j}\ne0,                \tag{3}
\]
of orders \(2l+\eta_\sigma\). This follows directly by expansion.
Use a common scalar if needed, including at the negative B pin, to
take real rows. Use it consistently also on the next derivative
row \(R_{\sigma,m_\sigma}\). The denominator is a nonzero constant
times the product of the \(b_0\) factors and the Vandermonde of
the letter sums.

If the \(k\) rows (3) are dependent then \(P\) is identically
zero, impossible. Otherwise take a reduced echelon basis \(f,g\)
of the two-dimensional kernel, identifying coefficient columns
with linear combinations of \(p_j(t)\). Write \(i<j\) for their
respective first nonzero positions, normalized to one with zeros
at the other pivot. Then \(f/B,g/B\) are polynomials in \(T\)
by confluence at the two signs, and up to a nonzero constant
\[
              P=\frac{W}{(X-Y)B(x)B(y)},\qquad
   W=f(x)g(y)-g(x)f(y),\quad X=x+x^{-1},\quad Y=y+y^{-1}.       \tag{4}
\]
Their degrees are \(E_i-\rho_2,E_j-\rho_2\). It follows directly
that the projected polygon is the signed permutation polygon of
\[
                 (a',b')=(E_i-\rho_1,E_j-\rho_2)
                       \quad(a'>b'\ge0).
\]
Indeed the greatest \(X\)-degree and greatest total degree in
(4) are \(a'\) and \(a'+b'\), and the leading homogeneous terms
before passing back to \(x,y\) give exactly the diagonal string
by division by \(X-Y\). Thus at comparable growth of \(x,y\) that
edge has only simple zeros away from the endpoints. This also
allows \(b'=0\).

Let height mean the pole order, in \(\epsilon\), of
\(U'=x^{a'}y^{b'}\). We need height at least \(A\). If it equals
\(A\), then \(v\cdot D P/U'\) has order exactly one. By (2) its
two chart log derivatives equal the same value times the positive
exponents \(a',a'+b'\). Since the normalized expression is
polynomial in \(z,w\) with bounded coefficients, both chart
variables have order at most one. But
\[
                    A\le 2a'+b'\le 2a+b=A .
\]
Thus both orders are one and the pivots are 1 and 2. Matching
leading target lines allows just the original orientation or
its opposite.

The retained vertex coefficient \(C_{\rm tail}\) is the tail character
on those signs so \(|C_{\rm tail}|\le C_+\), the positive-tail dimension.
After dividing it out, the two first coefficients are \(1\) and
\(D_{\rm tail}=2\sum \text{(tail signs)}+\mathbf1_{\mathrm B}\)
by the grade calculation in §1. If \(D_{\rm tail}=0\) the first-order
kernel equations there are impossible. Otherwise the leading
gradient magnitude is proportional to
\[
                         |C_{\rm tail} D_{\rm tail}^{a+b}|
\]
with the same factor, since the second small coordinate scales
by \(1/D_\sigma\). This also holds in opposite orientation by
inverting both growing letters, which negates the restricted
gradient. Hence mixed signs and in B even the common negative
tail are impossible.

With common positive signs the only solution is the prescribed
point by implicit uniqueness. Its inverse has the wrong target.
In C and D with common negative signs use simultaneous negation
to compare. Either the points are identified by this negation,
or it negates the target and we must compare with the exact
twisted inverse \(j(t)=-1/t\). This is already identified in
the self-dual case.

In the remaining case D has odd rank and odd coordinate sum,
with \(\lambda_n\ne0\). The twisted inverse agrees in the fixed
plane but has a different ambient germ. Apply formula (12) and
its proof in the [signed plane note](SIGNED_PLANE_PARITY.md).
We specify why the hypotheses of that calculation are unchanged
for these integer letters. The pulled back gradient under \(j\)
reverses the sign of the sine part only, since simultaneous
negation acts by minus and inversion reverses the odd-rank sine
determinant. The coefficient \(T_*\) of the product of the \(k\)
distinct tail logs in that part has nonzero vertex coefficient,
by the same sine confluence at one giving a factor
\(\prod_{l\ge3}(\lambda_l+\rho_l)\) with signed last entry.
Its first grade multipliers relative to the scalar are unchanged
since the standard character is even in each variable. The
corresponding \(h\) multiplier at \(w\) is \(1+\eta\) as in §1.
Thus
\[
       D_v T_*/T_* - k D_v h/h
       = \frac{\epsilon}{A-1}\big[k-1+k(a+b)\eta\big]
                    +O(\epsilon^2)\ne0.
\]
This is the nonvanishing factor of the difference in degree \(k\)
of the two critical graph functions, by that formula. It uses
ordinary folds and includes \(k=3\). By §2 the twisted inverse
therefore cannot contribute.

## 4. Excess height forces an odd angular index

If height is greater than \(A\), the leading face gradient vanishes.
So does its character, by pairing with the growth vector. A vertex
or diagonal edge is impossible by §3. Thus \(x\) grows and \(y\)
tends to a nonzero real \(y_0\). Use \(\tau=1/x,\ u=\log(y/y_0)\),
measuring orders from now on in \(\tau\), and put
\(D_1=-\tau\partial_\tau,\ D_2=\partial_u\).
Set \(\delta=E_i-E_j\ge2,\ G=g/B,\ L=f/B\).
Equation (4) gives
\[
      P=\tau^{-a'} V(\tau,y)[G(y)-r(\tau)L(y)],\qquad
                  r=g(x)/f(x)\sim c_0\tau^\delta ,            \tag{5}
\]
where \(c_0\ne0\) and \(V\) is an analytic unit, constant in \(y\)
at \(\tau=0\). All apparent half powers cancel. Write
\(m=\operatorname{ord}_{y_0}G\ge2\) by the singular face condition.

Write \(P_i=D_iP\) and similarly for higher derivatives.
Both outputs have the same pole order \(d>0\). If
\(c=\lim P_2/P_1\ne0,\ e=dc\), then
\[
      P_1/P\to d,\qquad P_2/P\to e,\qquad
     (P_{ij}/P)_{1\le i,j\le2}\to(d,e)^t(d,e).                \tag{6}
\]
Differentiate along the arc in log \(x\). The derivative of log
\(y\) tends to zero, giving the first two limits by differentiation
of \(P\). For each Hessian row use its pairing with that same
arc tangent and the fact from (2) that it kills the normal, whose
second component is a unit.

The bracket in (5) therefore bounds its own first and second
angular derivatives in magnitude up to a constant. This forces
\[
 \begin{gathered}
 L(y_0)\ne0,\quad m\ge3,\quad
     u^{m-2}=O(\tau^\delta),\quad G=o(\tau^\delta),\\
 d=a'-\delta=E_j-\rho_1>0,\qquad e=(D_2L/L)(y_0).
 \end{gathered}                                               \tag{7}
\]
Indeed if \(L\) vanished to order \(l>0\) the first derivative
bound multiplied by \(u\) would require \(mG\sim l r L\) and
\(m>l\). The second bound multiplied by \(u^2\) contradicts this.
With \(L\) a unit the bounds successively give
\(u^{m-1},u^{m-2}=O(\tau^\delta)\), yielding the claims. When
\(u\) vanishes identically the same conclusions follow directly.
Since \(L\) is inversion invariant and \(e\ne0\), we have
\(y_0\ne\pm1\).

Put
\[
      S_* = P_2/P_1,\qquad \beta=d/A=\operatorname{ord}_\tau\epsilon
                 \quad(0<\beta<1/3).
\]
The strict inequality follows from \(d\le b-1\).
The order of \(S_*-c\) is exactly \(\beta\) by §1. Thus \(u\)
does not vanish identically, since otherwise the slope changes
only by \(O(\tau)\) in (5). Set \(q=\operatorname{ord}_\tau u>0\).
Let \(\ell\ge1\) be the order of \(D_2 L/L-e\) at \(u=0\).
It is finite since a nonconstant exponential of nonzero log
slope cannot be inversion invariant.

Rescale the normal so its derivative operator at the point is
\[
           D_v=D_2-\kappa D_1,\quad \kappa\to c .
\]
All differentiations with this normal **freeze its value**.
From (2), \(D_vP_i=0\) and \(D_vS_*=0\).
The two relevant terms of \(S_*-c\) are
\[
                      C u^\ell+J\tau^{-\delta}u^{m-1},
                 \qquad C J\ne0.                              \tag{8}
\]
Indeed divide numerator and denominator of \(P_2/P_1\) from (5)
by \(-\tau^{-a'} V r L\). Up to \(O(\tau)\), the denominator
is \(d+O(u^m/\tau^\delta)\) and the numerator is
\(D_2L/L\) plus a nonzero multiple of \(u^{m-1}/\tau^\delta\)
to leading extra order. More precisely the slope is analytic
in \(\tau,u,u^{m-1}/\tau^\delta\) near zero, with the last argument's
linear coefficient nonzero. Thus omitted terms have order higher
than the smaller displayed order, apart from terms of order at
least one. The same error comparisons hold after \(D_1\)
derivatives or \(uD_2\) derivatives by the chain rule.

The smaller displayed order is at most \(\beta<1\). Apply
\(uD_v\) to (8). The leading terms are multiplied by \(\ell,m-1\)
respectively. They must balance, so
\[
           \ell<m-1,\qquad (m-1-\ell)q=\delta,\qquad
                 \ell q=\beta .                              \tag{9}
\]
For the last equality the two coefficients cannot cancel also
before differentiation. In particular
\(\operatorname{ord}_\epsilon u=1/\ell\), which forces
**\(\ell\) odd** by §2.

We will use one more consequence. Put \(K_v=D_vP=P_1(S_*-\kappa)\).
Then
\[
 \begin{split}
 K_v/P&=O(\epsilon),\qquad D_i K_v=0,\\
 D_1^2 K_v/P&=O(u^\ell),\qquad
 D_2^2 K_v/P\sim C' u^{\ell-2},\quad C'\ne0 .                 \tag{10}
 \end{split}
\]
Here the first bound is the prescribed pairing. For the last two
use \(S_*-\kappa=O(u^\ell)\), (8), and boundedness after division
by \(P\) of both \(P_1\) and its derivatives through order two.
That boundedness follows from (5),(7), since radial derivatives
preserve powers and at most two angular derivatives occur.
The second angular derivative of (8) has nonzero leading coefficient
since the two powers balanced in its first derivative are distinct.
Errors stay smaller by the same comparison, including for \(\ell=1\).

## 5. A separate curvature identity on each sign block

For each present sign \(\sigma\), let \(T_\sigma\) be the
corresponding tail Hessian entry of the **full** scalar at the
point, viewed also as a function of \(x,y\). Set
\(t_\sigma=T_\sigma/P\).
We claim the exact equality
\[
               D_v T_\sigma/P=\Gamma\, t_\sigma^2,\qquad
                  \Gamma=\gamma P\asymp\epsilon .              \tag{11}
\]
Use the Hessian in (2). Its plane block is nonzero because
its second angular diagonal entry divided by \(P\) is
\(D_2^2 K_v/P\) plus \(O(\epsilon)\). Indeed the latter bound
on the graph term follows from (6) and (1) and its plane counterpart,
since \(P\) has the same order as \(U\) by (6). Now apply (10).
Mixed plane-tail entries vanish by symmetry. Hence rank at most
one forces every tail entry to be zero, giving (11) by the chain
rule and (1). In particular we did not divide by any \(T_\sigma\).

On this plane Weyl's radial identity is
\[
 \sum_\sigma M_\sigma T_\sigma
       = C_\lambda P-P_{11}-P_{22}-2R_1P_1-2R_2P_2,           \tag{12}
\]
where \(C_\lambda=\sum(E_i^2-\rho_i^2)\).
Here \(M_\sigma>0\) is the size of the block plus twice the number
of positive roots supported there whose value is one.
To check (12) apply the log Laplacian to the Weyl numerator
and denominator, eigenfunctions with the respective sums of
squares as eigenvalues. On division the first derivative term
for a positive root \(\alpha\) is
\((t^\alpha+1)/(t^\alpha-1)\) times the derivative of the
character in direction \(\alpha\). Each tail root at value
one contributes \(2T_\sigma\) by a general log limit, since
the Hessian is scalar within the block. Tail roots off those
walls contribute zero. The remaining log drifts \(R_1,R_2\)
are the plane derivatives of the log of
\((X-Y)B(x)B(y)\), regular in the present chart with limits
\(\rho_1,R(y)=D_2B(y)/B(y)\) respectively.

By (6), \(\sum M_\sigma t_\sigma\) is bounded.
Differentiate (12) with \(D_v\) and divide by \(P\).
From (10), all terms on the right are bounded except possibly
\(D_2^2K_v/P\). By (11) the left is
\(\Gamma\sum M_\sigma t_\sigma^2\).
Since these are real squares with positive weights, (9) yields
separate bounds
\[
   t_\sigma=O\left(
          |u|^{(\min(0,\ell-2)-\ell)/2}\right)
           =O(|\tau|^{-\beta}),\qquad
     D_v t_\sigma=O(|t_\sigma|).                              \tag{13}
\]
The derivative bound follows from (11), \(D_vP/P=O(\epsilon)\)
and the first bound. Also if \(t_\sigma\) is bounded then
\(D_v t_\sigma=O(\epsilon)\).

## 6. Replace the last confluent row

For each sign present choose the coefficient column \(h_\sigma\)
with zero entries at \(i,j\) and dual to the last row of that
sign among all the rows (3). These conditions determine it
uniquely by the echelon choice. Again we denote also the resulting
univariate function by \(h_\sigma\). Set
\[
   a_\sigma=R_{\sigma,m_\sigma} f,\qquad
   b_\sigma=R_{\sigma,m_\sigma} g .
\]
The action of \(D_2^2\) on the coefficient columns multiplies by
the squared frequencies. It shifts every row (3) to the next.
Consequently there are **exact** identities in \(y\)
\[
  (D_2^2-E_i^2)f=\sum_\sigma a_\sigma h_\sigma,\qquad
  (D_2^2-E_j^2)g=\sum_\sigma b_\sigma h_\sigma .                \tag{14}
\]
At least one \(b_\sigma\ne0\), since otherwise \(g\) is just
one frequency, impossible in the kernel by the first row of
any present sign.

Now replace the last row at \(\sigma\) by the next one in the
pinned determinant with the two free rows \(x,y\). The ratio
of the new determinant to the old one is
\[
       c_\sigma^*+
     \frac{p(x)h_\sigma(y)-h_\sigma(x)p(y)}{W},
            \qquad p=a_\sigma g-b_\sigma f,                     \tag{15}
\]
with \(c_\sigma^*\) constant. Indeed in a basis with columns
\(f,g\) and the duals to the pinned rows (with zero pivots),
only the three columns \(f,g,h_\sigma\) matter in the expansion.

The same replacement in the Weyl denominator gives a ratio
\(J_\sigma\). The transverse ratio \(t_\sigma\) is a fixed
nonzero constant times **(15) minus \(J_\sigma\)**.
To see it displace one letter of this block by a log variable
\(s\). In both determinants confluence of the others leaves
the first surviving derivative row at
\(l_*=2(m_\sigma-1)+\eta_\sigma\). The coefficient two orders
later uses the next row. Taking the quotient and its second
derivative gives the asserted difference with multiplier
\(2/[(l_*+1)(l_*+2)]\).
Moreover \(J_\sigma\) is bounded and
\[
                         D_v J_\sigma\to c_\sigma'\ne0.        \tag{16}
\]
In fact the variable part of the relative \(s^2\) coefficient
in the denominator is exactly
\(-\sigma/(X-2\sigma)-\sigma/(Y-2\sigma)\), from
\(X-2\sigma\cosh s,\ Y-2\sigma\cosh s\). The radial derivative
tends to zero and the angular derivative has nonzero limit
since \(y_0\ne\pm1\).

### The forced vanishing order

For **every** \(b_\sigma\ne0\) we claim
\[
     t_\sigma=O(1),\qquad
          \operatorname{ord}_{y_0} h_\sigma=m-\ell.            \tag{17}
\]
Fix such a sign. Let \(E_*\) be the largest frequency of
\(h_\sigma\), different from \(E_i,E_j\) by construction,
and \(H_*=\operatorname{ord}_{y_0} h_\sigma\).
Since \(p(y_0)\ne0\) and \(W\) has order \(-E_j\) by (5),(7),
the two separate terms in the fraction of (15) have exact orders
\[
                    \alpha=H_*q-\delta,\qquad
                       \zeta=E_j-E_* .
\]
The \(D_v\) derivative of the second term is of order at least
\(\zeta\). Indeed \(D_v W/W\) is bounded by (4),(10), and the
other factors have bounded log derivatives in the relevant
directions. For \(H_*>0\) the derivative of the first term
has exact order \(\alpha-q\), since differentiation of
\(h_\sigma(y)\) is alone at that order.

If \(\zeta<0\), then \(\zeta\le-2\). By (13) both terms must
cancel at that order, forcing \(\alpha=\zeta\). Hence \(H_*>0\)
since \(E_*\ne E_i\). But then the derivative of the first term
already violates (13), with no cancellation possible. Thus
\(\zeta>0\). Now \(\alpha\ge-\beta\), so again \(H_*>0\)
since \(\delta\ge2\). A negative \(\alpha\) violates
\(D_v t_\sigma=O(|t_\sigma|)\) by the same derivative growth.
Consequently \(t_\sigma\) is bounded and \(D_v t_\sigma\to0\).
By (16) the derivative of the first term in (15) must have
nonzero finite limit, requiring \(\alpha=q\).
This gives \(H_*=1+\delta/q=m-\ell\) by (9), proving (17).

## 7. Contradiction from the angular drift

Now **all** \(t_\sigma\) are bounded. This follows from the
undifferentiated (12) since there are at most two blocks and
at least one is bounded by (17). Hence the left side of the
differentiated (12) divided by \(P\) tends to zero by (11).

If \(\ell=1\), (10) makes \(D_2^2 K_v/P\) unbounded, the only
unbounded term, impossible. Since \(\ell\) is odd, we have
\(\ell\ge3\). Therefore this term instead tends to zero.
In the limit of the differentiated equation we are left with
\(e D_2 R(y_0)=0\). Thus
\[
                    D_2 R(y_0)=0.                             \tag{18}
\]

If only one \(b_\sigma\ne0\), the second identity of (14)
has left side of exact order \(m-2\) and right side of exact
order \(m-\ell\) by (17). This would give \(\ell=2\).
Therefore both signs occur with nonzero \(b_\sigma\).
By (17) both \(h_\sigma\) vanish to order \(m-\ell
=1+\delta/q>2\), using (9), \(\delta\ge2\) and \(\beta<1/3\).
Now (14) implies that \(D_2^2 f/f-E_i^2\) vanishes through
first order. But
\[
        D_2\log f=D_2\log L +R,\qquad
         D_2\log L=e+O(u^\ell).
\]
By (18) we have \(D_2^2\log f=0\) at \(y_0\). Differentiating
\(D_2^2 f/f=D_2^2\log f+(D_2\log f)^2\) now gives
\(D_2^3\log f=0\) there too, hence \(D_2^2 R(y_0)=0\).

This is impossible. Write \(y=\pm\exp s\) with the given
real sign fixed. By the formula for \(B\), the drift is
\[
                 R=A_0\coth(s/2)+B_0\tanh(s/2)
\]
with positive coefficients for a mixed tail. Each pin supplies
its count to one coefficient. The extra C factor contributes
one half to each and the B factor one half to one coefficient.
Any derivative zero at real \(s\ne0\) is simple, since after
multiplication by \(2\sinh^2(s/2)\) the derivative becomes
\(-A_0+B_0\tanh^2(s/2)\).

This contradiction excludes excess height and finishes the
odd-degree specialization proof.

## Checks and limitations

The [exact checker](tools/check_integer_mixed_plane.py) compares
the pinned formula and each individual transverse row replacement
against independent polynomial alternants. It tests rank loss,
skipped pivots, simple and multiple pins of both signs, the
drift and the angular resonance arithmetic. These are checks of
the identities. The argument excluding arbitrarily large angular
multiplicities is §§4–7.

The original one-sign proof uses an extra confluent row to couple
two free columns by a single differential identity. That operation
would leave the shift at the other sign uncontrolled here.
Keeping both next rows in (14) and using (11) separately resolves
that problem. The odd-degree argument is also specific to this
parity question. It leaves open the existence of extra inverse
contributions arriving in even degree.
