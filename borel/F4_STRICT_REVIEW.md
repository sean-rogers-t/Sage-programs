# An independent strict \(F_4\) determinant proof

## Result and scope

Work over \(\mathbb C\) on the original maximal torus, with character
lattice \(P(F_4)=Q(F_4)\). Let \(\Phi=\chi_\lambda\) for any irreducible
representation whose four Dynkin labels are **strictly positive**.
Number from the long end, put \(P_i=1+\lambda_i\), and use
\(x_i=t^{-\alpha_i}\), \(D_i=x_i\partial_{x_i}\). The torus map is
\(F=D\Phi\), up to constant invertible linear changes of target from
the trace form and the choice of bases. No parabolic is involved.

Put \(S_n(x)=\sum_{j=0}^{n-1}x^j\), write \(x^\beta\)
using the simple-root coefficients of \(\beta\), and denote
the \(n\)-th roots of unity by \(\mu_n\). Define
\[
 m_L=\gcd(P_1,P_2,P_3,P_4),\qquad
 m_S=\gcd(2P_1,2P_2,P_3,P_4),\qquad
 \Theta=\prod_{\beta>0} S_{m_{\mathrm{length}(\beta)}}(x^\beta).
\]
Then
\[
              \det D^2\Phi=\mathrm{unit}\cdot\Theta^2 K
\]
with \(K\) a **single reduced Laurent prime**. The removed divisors
map into root lines. The image closure of \(K=0\) is a nonconical
hypersurface and the map has ordinary folds there generically on the
source. The argument gives no count of folds over one target value.

This is an internal check of the [earlier theorem](F4_UNRESTRICTED_DETERMINANT.md)
and an alternative proof on this torus. I found no residual label restriction.
The proof first shows that every extra factor would have to
restrict to products of root binomials on the two single bonds.
It then compares the two possible motions of each binomial when
the omitted variables are restored. One motion has a pole in
the transverse directions. The other is controlled by the log
curvatures of two explicit functions of one variable.

The proof uses the [vertex argument](RHO_MULTIPLE_MONODROMY.md),
the [face test](ADE_REGULAR_DETERMINANT.md), the idea of keeping a
[single bond free](F4_THREE_NODE_DETERMINANT.md) and the
[two scales of a moving zero](BC_SPECIAL_END.md). The computations
are included to make the strict case independent of the general
classical determinant theorems. In particular it needs neither the
delayed path comparisons nor the late cube-root calculation in the
[double-bond proof](BC_EDGE_GCD_DETERMINANT.md). The separate claims
about connected covers and permutation groups are outside this check.

## 1. From the vertex to the edges

Write \(b_i\) for the coefficients of \(\lambda\) in simple roots.
In the order \(1,2,3,4\) these are the rows of
\[
 \begin{pmatrix}2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2\end{pmatrix}
\]
applied to the ordinary Dynkin labels. All are positive. Write
\(f=x^b\Phi=N/D_0\) by Weyl's character formula, with numerator
and denominator normalized to have constant one. The exponent
deficits in \(N\) are the simple-root coordinates of
\((1-w)(\lambda+\rho)\). A positive deficit in position \(i\)
is at least \(P_i\). In a reduced word every increment is positive,
and the first reflection at \(i\) adds \(P_i\) plus nonnegative
contributions from its neighbors.

Pairing numerator terms by the reflection of a root \(\beta\)
proves divisibility by each binomial of \(\Theta\). Indeed the
shifted weight pairs with every \(w\beta^\vee\) in multiples
of the gcd for the length of \(\beta\). For a short root, long positions
have even coefficients in the coroot expansion. Each root is primitive,
and the Weyl denominator is generically nonzero on these binomials.
Differentiation gives image in a root line and Hessian rank at most
two there. Thus the determinant vanishes to order at least two on
each binomial, by row reduction in the local discrete valuation ring.

The normalized residual determinant
\[
       k=\det\big((D_i-b_i)(D_j-b_j)f\big)/\Theta^2
\]
is polynomial since the numerator is polynomial and \(\Theta\)
has no coordinate factors. Its first homogeneous term and a support condition are
\[
       E=\sum_i b_i^2\prod_{j\ne i}x_j,\qquad
       \text{each monomial uses at least three different variables}.
\]
For the first assertion use \(f=1+\sum x_i+O(x^2)\) in the log
Hessian plus gradient square. For the second, Cauchy–Binet uses
four independent weight columns. Weights with deficits confined to
two coordinates span at most three dimensions. Division by the
vertex unit preserves the support condition.

The form \(E\) is irreducible by inversion to a linear form and
absence of coordinate factors. Normalize each Laurent factor by
giving it coordinate minima zero. Exactly one factor vanishes at
the vertex, with multiplicity one. It is the same Laurent prime in
all chambers. Indeed on an open edge every other normalized factor
is generically a unit, while \(k\) vanishes there. The neighboring
chamber inverts the edge variable and multiplies the transverse
coordinates by its powers. Thus the individual transverse minima
are unchanged, and normalized factors differ only by units in the
edge variable. Chamber connectivity proves the assertion.

Let \(\mathcal E\) be the product of all further factors including
multiplicities, normalized to an ordinary polynomial of constant one.
The character Hessian determinant is Weyl invariant and the
strings permute up to units. Thus \(\mathcal E\) is Weyl stable
up to Laurent units. At the identity \(k\ne0\)
by positive definiteness of the weight second moment, so all scalar
multipliers are one. For \(l_i\) the degree of its restriction to
the \(i\)-th edge,
\[
                  s_i\mathcal E=x_i^{-l_i}\mathcal E.          \tag{1}
\]
Indeed comparison of coordinate minima first leaves only a power
of \(x_i\), then restriction to this edge fixes the power. The same
formula holds on any face containing \(i\), by setting the omitted
coordinates to zero. In particular the edge polynomials are reciprocal.
If all \(l_i=0\), the longest element acts by inversion and the
ordinary polynomial must be constant.

### Face divisibility

Retain variables \(I\), omit a nonempty set \(J\), put \(g=f_I\),
and let \(g L_j\) be the coefficient of \(x_j\) alone among omitted
variables. The face \(g\) is the normalized character of the
subdiagram. Each \(L_j\) is the sum of the positive-root monomials
with coefficient one at \(j\) and all other omitted coefficients
zero, divided by \(x_j\). These statements follow from the
denominator product and the deficit bound for \(N\).

For every \(s\in J\) one has
\[
       \mathcal E_I\ \Bigm|
       \frac{g^4}{\Theta_I^2}\det(D_I^2\log g)
                              \prod_{j\in J\setminus\{s\}}L_j. \tag{2}
\]
Use canceled expressions. This is the coefficient of
\(\prod_{j\in J\setminus\{s\}}x_j\) in \(k\), up to \(b_s^2\).
Indeed at \(x_s=0\) the missing row in the log Hessian forces
the gradient square to use that position. The other omitted
directions contribute their first diagonal terms. The support
condition gives order at least \(|J|-1\) in the omitted variables,
also for \(k/\mathcal E\) since \(\mathcal E_I\ne0\).
This proves divisibility. We may remove any monomial factors
of the bound since \(\mathcal E_I(0)=1\).

### Roots outside the strings

On the edge \(x=x_i\) write \(P=P_i,\ S=S_P(x)\),
\(R=D_x\log S,\ W=S^2 D_xR\). The other layers are
\(L_j=S_{1+m_j}(x)\), \(m_j=-\langle\alpha_j,\alpha_i^\vee\rangle\).
The bounds (2) here are \(W(S/S_{m_{\mathrm{length}(i)}})^2\)
times each two-layer product. At a root of \(S\) we have
\(W=-(D_x S)^2\ne0\). Elsewhere on the unit circle \(D_x R>0\),
by summing \(-x\zeta/(x-\zeta)^2\) over the roots \(\zeta\) of \(S\).

For completeness, a nonzero root of \(W\) off this circle is
simple. The identity
\[
     D_x R=-R^2+P R+(P-1-2R)x/(x-1)
\]
shows first that \(2R\ne P-1\) there, then \(D_x^2R\ne0\).
Use \(h=D_xR\) as local parameter, and \(y_j=x_j\) for the other
variables. The first homogeneous term of \(k\) here is, up to a scalar,
\[
 \left(h+\sum_j \gamma_j y_j\right)
      \sum_j b_j^2\prod_{\ell\ne j} L_\ell y_\ell
               +\Delta^2\prod_j L_j y_j ,
 \quad
 \gamma_j=D_x^2L_j-(D_xL_j)^2/L_j,\quad
 \Delta=R-b_i+\sum_j b_j D_x\log L_j .
\]
All coefficients are evaluated at the root. To check this, the
linear log Hessian has transverse diagonal \(L_j y_j\), mixed
entries \(y_j D_x L_j\) and first entry \(h+\sum y_jD_x^2L_j\).
Eliminate that diagonal in the adjugate quadratic of the limiting
gradient. The pure determinant is of higher order.

Here \(\Delta\ne0\), since \(2b_i-\sum m_jb_j=P-1\) and
\[
     \operatorname{Re}\frac{x}{x-\zeta}-\frac12
                        =\frac{|x|^2-1}{2|x-\zeta|^2}
                         \quad (|\zeta|=1).
\]
All centered log derivatives contribute with the same strict sign
whenever their string is nonconstant. Thus the displayed homogeneous
term is primitive linear in \(h\), hence irreducible. The distinguished
prime already vanishes here, excluding an extra factor.

The remaining possibilities are a genuine root
\[
              \zeta^P=1,\qquad
              \zeta^{m_{\mathrm{length}(i)}}\ne1,
\]
or the shared layer root \(-1\) at position 2, where the two
neighbors both have layer \(1+x\).

## 2. Excluding the nongenuine shared root in both parities

Take \(x=x_2,\ y=x_1,\ z=x_3,\ u=x_4\), and write \(P,p,q,h\)
for the shifted labels in this order. Suppose \(-1\) is nongenuine.
If \(P\) is odd the normalized character \(f\) is a unit here.
If \(P\) is even
there is an exact removed string \(1+x\), and \(f/(1+x)\) is a
unit near this edge point. In either case (2) on \(x,u\) with
\(z\) omitted from the layer product gives at most one copy of
\(w=1+x\), and otherwise a unit near \(x=-1\) at general small
nonzero \(u\). Indeed \(f_{\{x,u\}}=S_P(x)S_h(u)\), the first
curvature is nonzero or has its double pole canceled as above,
and the remaining layer is \(w\). Removing an inessential \(u\)
gives the same unit statement also at \(u=0\).
Thus selection would require a simple analytic root through
\(w=0\) for every small general \(u\).

Hold \(u\) fixed, keeping its log derivative in the Hessian. In
the regular log, removing \(\log w\) in the even case and ignoring
terms independent of \(y,z\), the terms through total degree two
in \(w,y,z\) are
\[
    w(y+(1+u)z)+B_y y^2+B_z z^2+B_{yz}yz .
\]
With \(\eta=1\) for odd \(P\) and \(\eta=1+2/P\) for even \(P\),
the coefficients satisfy
\[
 B_y=1-\mathbf1_{p=2}\eta+O(u^2),\quad
 B_z=-\mathbf1_{q=2}\eta-u+O(u^2),\quad
 B_{yz}=-(1+u)+O(u^2).
\]
The denominator roots linear in \(z\) with \(y\) absent give
\((1+x)(1+u)z\). Through first order in \(u\), the monomials
\(xz^2,xz^2u\) give the additional pure quadratic terms, and
\(xyz,xyzu\) give the mixed ones. In the numerator there is no
positive \(u\)-exponent one. For a neighbor of shifted label
two the numerator correction is
\(-(1-x^{P+2})/(1-x^P)\), with value \(-\eta\) after cancellation.

Here are details of the determinant test. Let \(H=D^2\log\Phi\)
and \(g=D\log\Phi\). In \(\det H+g^t\operatorname{adj}(H)g\)
eliminate the \(x,u\) block of \(H\), invertible generically.
The \(xx\) entry of its inverse tends to \(\kappa=0\) in the even
case and \(\kappa=((D_x^2\log S_P)|_{x=-1})^{-1}\) in the odd case,
independent of \(u\). In the even case the inverse suppresses
the simple gradient pole, and the prefactor \(f^4/\Theta^2\)
cancels the double determinant pole. The remaining log Hessian
block starts in degree two. Its correction at this degree is
\(-\kappa (y,(1+u)z)^t(y,(1+u)z)\), since the mixed entries with
\(u\) have order two. The adjusted gradient tends to
\(-(b_y,b_z)\), and the term using the determinant of the remaining
block times the bounded eliminated scalar is of higher degree.

Consequently, writing \(Y=y,\ Z=(1+u)z\), the initial equation
up to a unit is
\[
 \begin{split}
   &w(b_z^2Y+b_y^2Z)
       +4b_z^2 B_yY^2+4b_y^2\frac{B_z}{(1+u)^2}Z^2\\
   &\qquad +(b_z-b_y)^2\frac{B_{yz}}{1+u}YZ
                  -\kappa(b_zY-b_yZ)^2 .
 \end{split}                                                    \tag{3}
\]
For a simple analytic root the part independent of \(w\) must vanish
on \(b_z^2Y+b_y^2Z=0\). Its derivative in \(u\) there at zero is
\(4b_y^2(-1+2\mathbf1_{q=2}\eta)Z^2\ne0\). This contradicts the
required identity in \(u\). Only genuine edge roots remain.

## 3. The single bonds, including all genuine signs

Take any candidate \(x=\zeta\), let \(y\) be its same-length
neighbor, \(z\) the center of the other length, \(u\) the remaining
endpoint. Use \(P,p,q,h\) for shifted labels in this order, and
\(m=1\) on the long pair, \(m=2\) on the short pair. Let \(X\)
be the center among \(x,y\), and \(Y\) the other one. On this
\(A_2\) face
\[
 \begin{aligned}
 N(P,p)&=1-x^P-y^p+x^{P+p}y^p+x^Py^{P+p}-x^{P+p}y^{P+p},\\
 g&=N(P,p)/((1-x)(1-y)(1-xy)),\\
 L_z=L&=\sum_{a=0}^m\sum_{c=0}^a X^aY^c,\qquad L_u=1.
 \end{aligned}
\]
The layer formula is the list of positive roots with coefficient
one at \(z\) and zero at \(u\). By (2), omitting \(z\) from the
product, near \((\zeta,0)\) we have
\[
       \mathcal E_{\{x,y\}}\mid g\,K_2/y,\qquad
                  K_2=g^3\det D^2\log g .
\]
The string denominator is a unit since the root is genuine.
The expression \(K_2\) is analytic by the bordered determinant
with block \(D^2g\), border \(Dg\), corner \(g\).

### The roots in this bound

Use \(s=\log(x/\zeta)\), \(v=s-s_0(y)\), \(g=v\exp(\ell)\)
locally, where
\[
       s_0=c y^p+O(y^{p+1}),\qquad c=(\zeta^p-1)/P .
\]
The numerator gives \(s_0\equiv0\) when \(c=0\). With primes
denoting \(D_y\) on \(s_0\), subscripts \(s,y\) on \(\ell\)
denoting \(\partial_s,D_y\), direct expansion gives
\[
 \begin{split}
 v^3\det D^2\log g={}&s_0''-v\ell_{yy}
     -v((s_0')^2\ell_{ss}+2s_0'\ell_{sy})\\
    &-v^2s_0''\ell_{ss}+v^3\det D^2\ell .
 \end{split}                                                     \tag{4}
\]
For \(\zeta\ne-1\), \(\ell_{yy}=(1+x)y+O(y^2)\), so \(K_2/y\)
has a simple root through the edge point. It is exactly \(x=\zeta\)
if \(c=0\). Otherwise it has
\(v=p^2 c y^{p-1}/(1+\zeta)+O(y^p)\).

For \(\zeta=-1\) put \(w=1+x\). Now \(s_0=O(y^3)\), and
\[
   \ell_{yy}=wy+4\beta y^2+O((w,y)^3),\qquad
             \beta=1-\mathbf1_{p=2}(1+2/P).
\]
Indeed the displacement has no effect up through order two in \(y\),
first at \(s\ne0\), then by analyticity at \(s=0\).
The regular quadratic log coefficient at the sign uses the same
single-bond numerator quotient as in §2. From (4), \(K_2/y\) has
initial form up to scalar
\[
             w^2+4\beta wy-\mathbf1_{p=3}(18/P)y^2 .             \tag{5}
\]
Its slopes \(w/y\) are distinct, each either nonnegative or at
most \(-4\). Thus there are two simple roots at general small \(y\),
by putting \(w=y r\) and applying implicit inversion at the two
limiting roots. If \(c=0\), one is precisely the exact sign. If
\(c\ne0\), neither coincides with the character zero for general
\(y\), since (4) at \(v=0\) is \(s_0''\ne0\).

### Why a moving root cannot occur

Fix general small nonzero \(y\) and set \(z=\epsilon Z,\ u=\epsilon U\).
The normalized full Hessian \(\mathscr H=((D_i-b_i)(D_j-b_j)f)\)
in directions \(D_x,D_y,D_u,n=b_u D_z-b_zD_u\) has vanishing last
row and column at \(\epsilon=0\). Its upper minor there is
\(b_u^2 K_2\) by removing vertex powers with \(D_u\). The first
\(nn\) term is \(\epsilon g R\), where
\[
                        R=b_u^2 L Z+b_z^2 U .
\]
Thus the coefficient of \(\epsilon\) in its determinant in this
frame is \(b_u^2 g K_2 R\). Each moving root just listed is simple
in \(gK_2\) at the chosen \(y\). If selected by \(\mathcal E\),
it has an analytic continuation in \(z,u\) by the implicit function
theorem. Its Taylor coefficients in \(\epsilon\) must be homogeneous
polynomials in \(Z,U\).

First suppose \(c\ne0\) and consider the character zero \(x_0\).
Near it the normalized full character has the form
\[
 f=V\left[g+z^q E(x,y)+O((z,u)^{q+1})\right],\qquad
 V|_{z=u=0}=1 ,
\]
where \(V\) is a unit and \(E\) is minus the \(A_2\) numerator with
the shifted **center** label increased by \(mq\), divided by the
same face denominator. Indeed the zero-\(z\) numerator separates
off the \(u\) numerator. For the first deficit \(q\) at \(z\)
with \(u=0\), its reflection must act before the center and can
be commuted to the start. No later use of \(z\) is possible.
All denominator changes go into \(V\).

Here \(E(x_0,y)\ne0\). If \(x\) is an endpoint, the modified
numerator at \(x_0\) begins with \(-Pc y^p\). If \(x\) is the
center, it starts with \(1-\zeta^{mq}\) when that is nonzero,
and otherwise with \(-mq c y^p\). These are immediate substitutions
in \(N(P,p)\).

For \(Vg\) the determinant vanishes identically on \(x=x_0\).
The two rows for \(D_u,n\) there are proportional to the same
face gradient with their last two entries zero. Restoring the
perturbation changes the determinant first at order \(q\), by
the nonzero upper minor times \(b_u^2 q^2 E(x_0,y)Z^q\).
Only the \(nn\) cofactor can contribute at that order. Hence
the first root change has order \(q-1\) and is a nonzero multiple
of \(Z^q/R\), which has a pole. This excludes the character zero.

Now consider any moving curvature zero \(x_1\). There \(g\ne0\).
With \(H=D^2\log g\) let
\[
 k_0=D_y-(H_{sy}/H_{ss})\partial_s,\qquad
 d=(b_{xy}-D\log g)(k_0).
\]
This spans the face kernel since \(H_{ss}=-1/v^2+O(1)\).
Also \(k_0=D_y+(s_0'+O(v^2 y))\partial_s\) and \(d=b_y+O(y)\).
Divide the full Hessian by the character. Its zeroth matrix is
the extended log Hessian plus a square and has rank two, with
kernel spanned by \(n\) and \(k_0-(d/b_u)D_u\). The square has
zero first derivative on the kernel. The log layers \(Lz+u\)
give first \(nn\) coefficient \(R\) and first mixed coefficient
\(b_u Z k_0L+(b_z d/b_u)U\). On \(R=0\) the latter becomes
\[
                     b_u Z(k_0L-(d/b_z)L).                     \tag{6}
\]
It is nonzero for general \(Z\).

* If \(L(\zeta,0)\ne0\), the bracket tends to
  \(-(b_y/b_z)L(\zeta,0)\). This includes every tested endpoint.
* At a short center and a primitive cube root,
  \(k_0L=-y+O(y^2)\) and \(L=(-1+\mathbf1_{p=2}12/P)y+O(y^2)\).
  Use the first displacement after (4) and
  \((\zeta+2\zeta^2)(\zeta-1)=3\). Since \(0<b_y/b_z<1\)
  by the rows for positions 4 and 2, cancellation is impossible.
* At a long center and the sign, \(L=w+xy\), so \(k_0 L=-y+O(y^2)\).
  For slope \(\sigma\) in (5), cancellation would require
  \(\sigma=1-b_z/b_y\in(-2,-1)\), by the rows for positions
  3 and 1. Neither slope can do this.

On \(R=0\) the second determinant coefficient is therefore nonzero,
being an invertible complementary minor times minus the square of
(6). Yet the \(x\)-derivative of the first coefficient vanishes there,
because both \(K_2\) and \(R\) vanish. No analytic continuation
can cancel the second coefficient. This excludes each moving
curvature root separately.

### Consequence for the face polynomial

Every selected edge root must now satisfy \(\zeta^P=\zeta^p=1\),
and every copy persists as the exact binomial on the single-bond
face. The \(A_2\) Weyl group exchanges its two simple root
directions, so the two edge polynomials agree, say \(R_0\).
At this point
\[
            \mathcal E_{\{x,y\}}=R_0(x)R_0(y)R_0(xy).            \tag{7}
\]
Indeed all three factors divide by persistence and Weyl symmetry,
including the indicated multiplicities. Their product transforms
as in (1) by reciprocity. The remaining polynomial is invariant
under the longest element \((x,y)\mapsto(1/y,1/x)\), hence constant.
In particular neither short position can carry the sign, since
even shifted labels at both would make it nongenuine.

## 4. A rank-four calculation with one free variable

The following calculation will be used twice. Keep a variable \(t\)
general on a two-node face, and let \(s\) be a log coordinate in
which the selected binomial is \(s=0\). Write \(a,c\) for the
two small variables. The log coordinate change is affine linear,
and the character is
\[
 \Phi=a^{-d_1}c^{-d_2}(s-\sigma)G(s,t,a,c),\qquad d_1,d_2>0 ,
\]
where \(G\) is a unit for general \(t\) and \(\sigma=\sigma(t,a,c)\).
Suppose
\[
 \begin{aligned}
   \sigma&=a^k R(t)+O((a,c)^{k+1}),\qquad
                  R(t)=C t^\nu A(t)/B(t),\qquad k\ge2,\\
   G(0,t,a,c)&=C' t^{\nu'} B(t)
                   (1+D_1(t)a+D_2(t)c+O((a,c)^2)).
 \end{aligned}
\]
Constants \(C,C'\ne0\), and \(A,B\) are Laurent polynomials up
to monomials. Both \(D_i\) are generically nonzero.
Write \(H_B=(t\partial_t)^2\log B\ne0\) generically, and likewise
define \(H_A\), allowing zero. Suppose
\[
           \mathcal E(s,t,0,0)=s^l\psi(t)+O(s^{l+1}),\qquad l>0,
\]
with \(\psi\ne0\) generically. In our coordinates all Taylor
coefficients of \(\mathcal E\) in \(s,a,c\) are Laurent in \(t\).

**Claim.** Necessarily \(l=1\), and at \(a=\epsilon U,\ c=\epsilon V\)
the selected root has
\[
          s=\epsilon^k S\,H_A/H_B+O(\epsilon^{k+1}),
                   \qquad S=U^k R(t).                           \tag{8}
\]
In particular \(\psi R H_A/H_B\) must be Laurent in \(t\).
When \(H_A=0\), the specialization
\(\mathcal E(0,t,a,0)\) is divisible by \(a^{k+1}\).

To prove the claim, use angular derivatives
\(\nabla=(D_t,D_a,D_c)\) at fixed \(s\), and primes for their
Hessian. Put
\[
     v=s-\sigma,\quad g=\nabla\log G-(0,d_1,d_2)^t,\quad
     H=(\log G)'',\quad r=G_s/G.
\]
Divide the character Hessian by \(a^{-d_1}c^{-d_2}G\).
The angular block and its mixed column with \(s\) are exactly
\[
 M=v(H+gg^t)-\sigma''-(\nabla\sigma)g^t-g(\nabla\sigma)^t,
 \qquad C_*=(1+vr)g+v\nabla r-r\nabla\sigma .                   \tag{9}
\]
The \(ss\) entry is regular. Use the two-by-two pivot in \(s\)
and the \(a\) direction, invertible since \(g_a\to-d_1\).
For the remaining directions take a lift of the \(t\) direction
and a pure small-variable direction, both in \(g^\perp\), the
second tending to \(n=(0,d_2,-d_1)\). These vectors are regular
by solving with \(g_a\). On this plane \(M\) restricts exactly
to \(vH-\sigma''\). For the pivot correction, the couplings to
the two pivot directions have sizes
\(O(v,\epsilon^k)\) on the lift and \(O(v\epsilon,\epsilon^k)\)
on the second vector. Indeed each small log derivative of a unit
is \(O(\epsilon)\), and (9) cancels the terms proportional to \(g\).

There are exactly two small determinant roots counted with
multiplicity. With \(s\) free the normalized determinant has a
common \(\epsilon\), and the coefficient after removing it starts
at \(s^2\) with nonzero factor proportional to
\[
                    H_B D,\qquad D=d_2^2 D_1 U+d_1^2 D_2 V .
\]
To see this, use the same coefficient calculation as in (2).
The normalized character on the face is \(s\) times a unit, its log Hessian
has the single double pole in \(ss\), and the retained \(tt\)
curvature at \(s=0\) is \(H_B\). The first relative small layers
there are \(D_1,D_2\) because \(\sigma\) has no linear term.
Use ordinary analytic preparation in \(s\) for general directions.
The roots selected by \(\mathcal E\) must be among these two,
with their multiplicities. Indeed for small nonzero \(\epsilon\)
we have only made invertible log coordinate changes and divided
the determinant by nonvanishing factors. Preparation of
\(\mathcal E\) itself gives exactly \(l\) such roots near zero.

At \(s=\epsilon^{k-1}Z\), the two diagonal leading coefficients
in the restricted matrix are \(Z H_B\) in order \(k-1\) and
\(ZD-k^2d_2^2 S\) in order \(k\). The mixed entry is
\(O(\epsilon^k)\). The pivot corrections above are of higher
order in each tested entry. This gives one simple nonzero root
with coefficient \(k^2 d_2^2 S/D\). It cannot be selected, since
its pole in \(U,V\) would occur in the first coefficient of the
sum of all selected roots. That sum is analytic in \(a,c\) by
preparation of \(\mathcal E\), so each directional coefficient
is polynomial. The other root has higher order.

At \(s=\epsilon^k Z\), use \(e=(1,0,0)^t\) and
\(m_*=(D_t\log R,k,0)^t\). The leading restricted matrix in order
\(k\) is the restriction of
\[
             [Z H_B-S H_A] ee^t-S m_*m_*^t ,
\]
since \(\sigma''/\epsilon^k\) tends to
\(S(m_*m_*^t+(H_A-H_B)ee^t)\). The two covectors are independent
on the limiting plane since \(m_*^t n=k d_2\ne0\). Its determinant
therefore has a unique simple zero, even if that zero is \(Z=0\).
This proves (8) and \(l=1\). Substitution in the implicit equation
for \(\mathcal E\) gives
\[
       \mathcal E(0,t,\epsilon U,\epsilon V)
           =-\epsilon^k \psi(t) S H_A/H_B+O(\epsilon^{k+1}).
\]
Comparing Taylor coefficients for general \(U,V\) proves both
remaining assertions, including the specialization \(V=0\).

### A useful pole count

Suppose \(A\) has at least one torus zero, all its torus zeros
are simple, and every torus zero of \(\psi\) is a zero of \(B\).
For each of \(A,B\) the log curvature has a double pole at each
distinct torus zero of the function and no other poles. This follows
by summing \(-t\zeta/(t-\zeta)^2\) over the roots with multiplicity.
Its number of torus zeros with multiplicity is twice the number
of distinct poles minus its orders at zero and infinity, by the
rational divisor on \(\mathbb P^1\). Thus if \(B\) has more distinct torus
zeros than \(A\) and the endpoint orders of \(H_B\) do not exceed
those of \(H_A\), there is a torus zero of \(H_B\) of multiplicity
exceeding the zero order of \(H_A\) there. At this point \(B,\psi\)
are units. Even if \(A\) vanishes there, \(A H_A\) then has a
pole. Consequently \(\psi R H_A/H_B\) has a pole, impossible
by (8). This argument requires no restrictions on the angles of
the curvature zeros.

## 5. Holding the same-length endpoint free

Now take \(x\) to be a center, \(y\) its same-length endpoint,
\(z\) the other center and \(u\) its endpoint. Keep \(P,p,q,h,m\)
in this order as above. Every selected root at \(x\) satisfies
\(\zeta^P=\zeta^p=1\) by §3.

### Incompatibility at the other center

Suppose \(\zeta^{mq}\ne1\). Apply §4 with \(s=\log(x/\zeta)\),
\(t=y,\ a=z,\ c=u,\ k=q,\ (d_1,d_2)=(b_z,b_u)\). Put
\[
 D(t)=(1-t)(1-\zeta t),\quad
 A(t)=\frac{1-t^p}{D(t)},\quad
 B(t)=\frac{P-(P+p)t^p+p t^{P+p}}{D(t)} .
\]
The \(s\)-derivative of the face numerator is minus the numerator
of \(B\). The \(z^q\) term of the full numerator at \(s=0,u=0\)
is \(-N(P+mq,p)|_{x=\zeta}=(\zeta^{mq}-1)(1-t^p)\).
At zero \(z\)-degree the root persists even with \(u\) present.
Hence \(R=(\zeta^{mq}-1)A/B\) in §4. The layers \(D_1,D_2\)
are \(L(\zeta,t),1\), both nonzero generically by the root list.
In particular a zero at \(t=0\) alone causes no difficulty.

Let \(d=\gcd(P,p)\). Equation (7) puts all torus zeros of
\(\psi\) in \(\mu_d\). The numerator of \(B\) has derivative
\(p(P+p)t^{p-1}(t^P-1)\), so its only multiple zeros are doubles
at \(\mu_d\). Division by \(D\) leaves at least one copy at every
one. The distinct torus zero counts of \(B,A\) are therefore
\(P+p-d\) and \(p-2\), respectively. All zeros of \(A\) are
simple. For \(\zeta\ne-1\) the log curvatures both have order
one at zero and infinity, from the first lower terms of \(1/D\)
and \(P,p\ge3\). For the sign and \(p>2\) the orders are two.
Here \(P,p\) are even, \(D=1-t^2\), and if \(P=2\) the relative
coefficient of \(t^{-2}\) in \(B\) at infinity is \(-2/p\ne0\).
The pole count rules out all these cases.

The sole exception left by this calculation is the long sign
with \(p=2\) and \(q\) odd. Then \(A=1\), while \(B\) still has
zeros, so \(H_B\ne0\) generically. By (8) the edge multiplicity
is one, and \(\mathcal E(-1,y,z,0)\) is divisible by \(z^{q+1}\).
The coefficient vanishing holds for general \(y\), hence also at
\(y=0\) by polynomiality. We will dispose of this possible sign
after recording persistence on the central face.

### Compatibility at the other center

If \(\zeta^{mq}=1\), set \(u=0\) and retain \(x,y,z\).
The numerator there vanishes identically at \(x=\zeta\) by
central reflection. Indeed all relevant coroot pairings on
this subsystem are divisible by the order of \(\zeta\), also
for a short center by the even long coefficients. Thus near
general \(y\), \(z=0\), the face character is \(s G_*(s,y,z)\)
with \(G_*\) a unit. Its derivative at \(s=z=0\) is the same
\(B(y)\) as above up to a nonzero constant. This \(B\) always
has a zero at 1 so its curvature is generically nonzero. The
relative first \(z\)-layer at \(s=0\) is \(L(\zeta,y)\ne0\)
generically.

Apply (2) to the triple. After division by \(z\), the bound
is exactly \(s^2\) times a unit locally. Indeed the sole
double pole of the log Hessian is in \(ss\), whose complementary
minor divided by \(z\) starts at \(H_B L(\zeta,y)\ne0\).
Every determinant term also uses \(z\) since the \(z\)-row
has that factor. Genuineness makes the string a unit here for
general \(y\). Thus all \(l\) copies in (7) persist as exact
binomials on this triple. Polynomiality extends the divisibility
to \(y=0\), giving persistence with full multiplicity on \(x,z\).

### The exceptional sign from the first calculation

For this sign \(x\) is long, \(p=2,\ q\) odd. The \(x\)-degree
is one since all orders divide \(p\), and §4 gave multiplicity
one. All possible \(z\)-roots are compatible across the bond,
since \(z\) is short and the only outstanding incompatible case
is long. Let \(R_z\) be the \(z\)-edge polynomial. Divide
\(\mathcal E_{\{x,z\}}\) by \(R_z(z)R_z(xz)\) using the persistence
just proved and central Weyl symmetry. Both factors are units
at \(x=-1,z=0\). The quotient has edge degrees \((1,0)\)
and obeys (1) with these degrees by reciprocity.

Write \(x=t_0^{-2}, z=t_0/T\). The simple reflections invert
\(t_0\) and exchange \(t_0,T\), respectively. Thus inversion
of \(T\) multiplies the quotient by \(T^2\). Since the quotient
is polynomial in \(z\), its degree there is at most two.
At \(x=-1\) it is divisible by \(z^{q+1}\), forcing it to
vanish identically.

This specialization cannot vanish identically. In (2) on
\(x,z\), omit \(y\) from the layer product. The \(u\)-layer
is one at \(z=0\). The face character \(g\) at \(x=-1\) has
order exactly \(q\) in \(z\), by the first numerator coefficient
\( -(1-x^{P+q})\) since \(q\) is odd. Also \(D_x g\) is a unit.
In \(g^3\det D^2\log g\) the term \(-(D_x g)^2D_z^2 g\)
has order \(q\), all others higher by the two-variable bordered
determinant. The string is a unit. This contradiction eliminates
the incompatible sign.

In summary every remaining center root satisfies
\[
          \zeta^P=\zeta^p=\zeta^{mq}=1,\qquad \zeta^{mh}\ne1      \tag{10}
\]
by genuineness, and every copy is exact on the central face.

## 6. Holding the opposite center free

Fix a root (10) and set \(\delta=2/m\). The subsystem omitting
\(y\) is \(C_3\) for \(\delta=2\), \(B_3\) for \(\delta=1\).
Use vector letters
\[
 x=t_0^{-\delta},\quad z=t_0/T,\quad u=T/t_2,\qquad
 a_0^{-\delta}=\zeta,\quad s=\log(t_0/a_0).
\]
Then \(a_0\ne\pm1\) (the short sign is excluded),
\(a_0^{\delta P}=a_0^{2q}=1\), \(a_0^{2h}\ne1\).
For the edge polynomials \(R_x,R_z\), the central face is
\[
     R_x(t_0^{-\delta})R_x(T^{-\delta})
                 R_z(t_0/T)R_z(1/(t_0T)).                       \tag{11}
\]
Indeed all these binomial factors divide by persistence and
the rank-two Weyl action. As in (7) the product has the required
transformation (1), now by inverting \(t_0\) and exchanging
\(t_0,T\). Its quotient is an ordinary polynomial in \(x,z\)
invariant by simultaneous inversion, hence constant.

### The two signed rows

In §4 take \(t=T,\ a=1/t_2,\ c=y,\ k=h\) and
\((d_1,d_2)=(b_u,b_y)\). Put
\[
 \begin{gathered}
 E_0=\delta P/2,\qquad E_1=E_0+q,\qquad E_2=E_1+h,\qquad M=2E_0,\\
 p_j(t)=t^{E_j}-t^{-E_j},\qquad
 b_*(t)=t^{\delta/2}-t^{-\delta/2},\qquad Y(t)=t+t^{-1},\\
 D_*(T)=b_*(T)(Y(T)-Y(a_0)),\qquad
 A(T)=p_0(T)/D_*(T),\\
 B(T)=\frac{p_1(T)-c_*p_0(T)}{D_*(T)},\qquad
 c_*=(E_1/E_0)a_0^q .
 \end{gathered}                                                  \tag{12}
\]
Half powers can be taken on any consistent local branch. Each of
\(A,B\) is a Laurent polynomial up to a possibly half-integral
monomial. The ratio \(A/B\) and both log curvatures are single-valued
rational functions. The normalized numerator at
\(s=0\) is divisible by \(u^h\), since its zero-\(u\) terms
cancel even with \(y\) free, as in §5. Thus the degree-\(h\)
displacement is computed at \(y=0\). The signed alternant for
the retained three-node character is the determinant of the
\(p_j\) in the three letters divided by the \(b_*\) factors
and the Vandermonde in \(Y\), up to a constant.
Here \(p_0(a_0)=p_1(a_0)=0,\ p_2(a_0)\ne0\).
Differentiating the first row of the leading two-letter minor
gives the numerator of \(B\) up to scalar. For its first
nonzero value at \(s=0\) the largest letter uses \(E_1\)
instead of \(E_2\), leaving \(p_2(a_0)p_0(T)\) up to sign.
This gives \(R=C A/B\) in §4. The relative first \(a,c\)
layers are \(T L_u,L_y\) on the central face at \(t_0=a_0\).
Indeed the displacement starts in degree at least two. The
first layer is nonzero since \(L_u=1\) at \(z=0\).
For the second, \(L_y=1+\zeta\) at \(z=0\), except that at
the long sign we must keep the next term. In this orientation
the full layer is \(1+x+xz+(x+x^2)z^2\), giving \(-z\).
All hypotheses of §4 follow once \(H_B\ne0\), checked next.

### Counting poles without angular inequalities

Let \(S\) consist of \(a_0,a_0^{-1}\) and the \(\delta\)-th
roots of unity. These are distinct points of \(\mu_M\), exactly
the simple zeros of \(D_*\). The zeros of \(A\) are simple at
\(\mu_M\setminus S\). Before division, \(p_1-c_*p_0\) has
\(M+2q\) torus zeros counted with multiplicity, all simple
except for triples at
\[
             Q=\{T\in\mu_M:T^q=a_0^q\}.
\]
Indeed the derivative equation at a multiple zero gives
\(T^{E_1}+T^{-E_1}=a_0^q(T^{E_0}+T^{-E_0})\), with sign
\(a_0^q=\pm1\). Thus \(p_1^2=p_0^2\) there. Since
\(c_*^2\ne1\), both vanish. The derivative then gives the
indicated condition, the second derivative vanishes, and the
third is nonzero since \(E_1>E_0\). Every point of \(S\) is
a numerator zero. In particular \(B\) has double zeros at
\(a_0,a_0^{-1}\), so \(H_B\not\equiv0\). The excess in distinct
torus zeros of \(B\) over \(A\) is
\[
      2(q-|Q|)+|S\cap Q|\ \ge\ 2
\]
since \(|Q|=\gcd(M,q)\).

Crucially **every zero of \(\psi\) is a zero of \(B\)**. In
(11) the coefficient of \(s^l\) is a nonzero constant times
the last three factors at \(t_0=a_0\). If \(T^{-\delta}\)
is an \(x\)-root then \(T^M=T^{2q}=1\) by (10), and
\(T^\delta\ne1\). Both sines vanish. The only possible
denominator zeros there are \(a_0,a_0^{-1}\), already double
zeros of \(B\). If \(a_0/T\) or \(1/(a_0T)\) is a \(z\)-root,
its order divides both \(q\) and \(\delta P\) by the reversed
(10). Hence \(T\in Q\), again a zero after division.

When \(A\) is nonconstant, the orders of \(H_B\) at zero
and infinity do not exceed those of \(H_A\). To check this,
remove the highest monomials at infinity. The two numerators
then read \(1-T^{-M}\) and
\(1-T^{-(M+2q)}-c_* T^{-q}(1-T^{-M})\).
The common denominator becomes
\[
             (1-T^{-\delta})(1-Y(a_0)T^{-1}+T^{-2}).
\]
Unless the linear term vanishes, both first gaps are one.
The exceptions are the long sign and the short cube, giving
\(1-T^{-j}\) for \(j=4,3\), respectively. Here \(j\mid M\).
For nonconstant \(A\) its first gap is \(j\), that of \(B\)
is \(\min(j,q)\), and a tie gives \(1-c_*\ne0\). The first
gap equals the order of log curvature, and inversion gives
the same orders at zero. The pole count of §4 excludes all
nonconstant \(A\).

### Constant \(A\)

The remaining cases have \(\mu_M=S\), namely
\[
  \begin{array}{c|c|c|c}
  x &P&\zeta& h\\ \hline
  \text{long}&2&-1&\text{odd}\\
  \text{short}&3&\text{primitive cube}&3\nmid h
  \end{array}
\]
and \(\gcd(M,h)=1\). There can be no \(z\)-root because
its order divides \(M,h\), and hence no \(u\)-root by (7).
Each of the indicated roots occurs just once by §4, including
the reciprocal root in the short case, so the \(x\)-degree
\(l_x\) satisfies \(\delta l_x=2\).

By (8) with \(H_A=0\), the polynomial
\(\mathcal E_{\{x,z,u\}}(\zeta,z,u)\) is divisible by
\(u^{h+1}\) for general \(z=a_0/T\). Its degree in \(u\)
is at most two. Indeed the two reflections distinct from
\(x\) exchange adjacent vector letters and have degree zero.
Inversion of \(t_2\) therefore multiplies this face polynomial
by \(t_2^{\delta l_x}=t_2^2\), by conjugating the inversion
of \(t_0\). The polynomial uses only nonpositive powers of
\(t_2\). This proves the bound and forces identical vanishing
since \(h\ge2\).

We check nonvanishing directly to finish. By (2) on this
triple it suffices to check the retained character and its
log Hessian determinant at \(t_0=a_0\), since the string is
generically a unit there. Normalize the character to \(g\)
by removing its leading power of \(t_2\) at general \(s\).
Writing \(a=1/t_2\) as before, at \(s=0\) we have
\[
 g=C_1 a^h(1+Y(T)a+O(a^2)),\quad
 g_s=C_2 B(T)(1+O(a)),\quad g_{ss}=O(1)
\]
with nonzero constants. Indeed the two leading terms in the
numerator comparison are those of (12) and \(A\) is constant.
The next numerator loss costs at least two, by \(q,h\ge2\).
The first denominator correction in the reciprocal is
\(Y(T)+Y(a_0)+\mathbf1_{\delta=1}=Y(T)\).

In the log Hessian multiply the \(s\) row and column by
\(g/g_s\). The first entry tends to \(-1\), its mixed vector
to \((D_T\log B,-h)\), and the remaining block in \(T,a\) is
\[
               a\begin{pmatrix}
                  Y(T)&T-T^{-1}\\T-T^{-1}&Y(T)
                \end{pmatrix}+O(a^2).
\]
For general real \(T>0\) the displayed matrix is positive
definite and the limiting vector is real and nonzero, since
\(c_*\) and \(Y(a_0)\) are real. The determinant coefficient
at order one is minus its adjugate quadratic on this vector,
hence nonzero. This contradiction excludes the last possible
root. By (1) the product \(\mathcal E\) is one.

## 7. Why the remaining prime is a branch component

Choose real \(r_i\ne0\) with \(\sum b_i^2/r_i=0\), possible
by choosing the first three positive and solving for the fourth.
The leading vertex equation is smooth here. Thus it lifts
analytically to \(x_i=\epsilon r_i+O(\epsilon^2)\) on \(k=0\).
Along this punctured arc the character is nonzero and
\[
 D\log\Phi=-b+O(\epsilon),\qquad
 D^2\log\Phi=\epsilon\operatorname{diag}(r_i)+O(\epsilon^2).
\]
The latter is invertible. Adding the gradient square gives
corank one, with a kernel vector tending to \((b_i/r_i)\),
by taking \(-\epsilon(D^2\log\Phi)^{-1}D\log\Phi\).
Its log derivative on the leading vertex equation is
\(-(\prod r_i)\sum b_i^3/r_i^2\ne0\).
The kernel is therefore transverse to the critical hypersurface,
giving an ordinary fold and image dimension three. The kernel
vector annihilates the differential image by symmetry. Its pairing
with \(D\log\Phi\) is exactly \(\epsilon\) by the rank-one
determinant identity. These rank and nonvanishing conditions are
open on the irreducible prime. At a general point the image
hypersurface is smooth, so its tangent is the differential image
and excludes the radial direction. This proves nonconicality and the
claimed source statement. Separating distinct folds over the
same target requires a separate argument.

## Reproducible finite checks

Run the [independent Sage check](tools/audit_f4_strict_review.py)
from this directory.

~~~sh
PYTHONPATH=src:tools sage -python tools/audit_f4_strict_review.py
~~~

It builds the 1,152 signed Weyl matrices directly. The run checked
eight spectator expansions, thirteen single-bond cases by exact
polynomial gcd, six full \(4\times4\) Hessians at both scales in
§5 using the quotient rule on Weyl sums, eight signed-row and pole
comparisons in §6, and two nonzero last-face evaluations. The
signed-row comparisons include even \(P\) at the short center,
where the individual functions in (12) can involve half powers.
A rerun of the earlier [central-face tests](tools/check_f4_unrestricted.py)
also passed six signed-letter cases at both scales. These are finite arithmetic
checks. The proof for unbounded labels uses the identities above.
No external verification or priority claim is made.
