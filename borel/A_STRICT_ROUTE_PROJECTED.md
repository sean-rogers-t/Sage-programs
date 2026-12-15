# The projected angular variation at a maximal pin

This is a project deduction for the
[adjusted comparison](A_STRICT_CONTACT_ADJUSTED.md) with
the real trace-normalized strict type A family. Assume
\(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\) and
\[
               p=\rho<C,\quad q>\alpha=C-p,\quad q<1.
\]
Then **there is no such higher-height competitor**.
The last case to exclude has a moving conormal \(v\in U\).
In this case a projected variation at scale \(C\), after
the first purely radial one, is needed.

## 1. Two projected orders

Use \(G=\nabla g\), \(K=\lambda^\perp\) in the sum-zero
space, \(\pi=\operatorname{pr}_K\), \(L=\lambda(X)\) and
\(\beta=p+q>C\). By the [early order bound](A_STRICT_SECOND_EARLY.md)
the first nonconstant gradient variation at \(C\) has
order \(\alpha\). By the [rank test](A_STRICT_ROUTE_RANK.md)
we need only treat a rank-one initial Hessian. We may
assume \(v\in U\) by the
[transverse exclusion](A_STRICT_ROUTE_RANK_ONE.md).
Here \(U\subset K\) is the span of the normalized angular
residues, of codimension one in \(K\).
By the [complex normal test](A_STRICT_ROUTE_CONE.md),
\[
          G(\epsilon^C X)=\lambda+\epsilon^\alpha
                    \tau\lambda L+o(\epsilon^\alpha),\qquad
          \tau\ne0,\qquad
          \lambda(\bar e)=-A/\tau .
\]
The last identity uses the adjusted velocity \(e\).
Write \(b_0\) for a unit vector in \(K\cap U^\perp\).

Use the corrected one-parameter motion of §1 of the
transverse exclusion. This construction only uses
\(\beta>C\) and \(\lambda(\bar e)\ne0\). Its displacement
is \(\epsilon^\beta X_\epsilon\) in the frozen plane
\(U^\perp\), with reduced coordinates \(x,y\) along
\(\lambda/\|\lambda\|,b_0\), respectively. The coordinate
\(x\) has nonzero derivative. The target projection on
the motion is
\[
        P_\epsilon(X_\epsilon)
          =\epsilon(\bar Y'+o(1)),\qquad
        P_\epsilon(X)=\pi G(\epsilon^\beta X)
\]
in all spatial variables. The moving angular target
\(\bar Y'\) has rank one. The normalized angular span
remains the fixed \(U\) on this motion. In fact one may
use the actual radial ratio \(1+\epsilon^q t\) as parameter
by inversion, since its scaled increment has unit derivative.
The angular parameter change at fixed \(t\) is invertible,
starting at the identity. Differentiating the log displacement
in the original angular frame then changes each column by
\(O(\epsilon^\beta)\), strictly above every \(C_i\).
The two normalized spans therefore coincide, as in the
[transport argument](A_STRICT_RADIAL_SHAPE.md).
In particular \(v'\cdot b_0=0\) identically.

Let \(s=\nu P_\epsilon\). Then \(q<s\le1\) by regrading
and the moving output. Its order-\(s\) coefficient is
\[
                        F_0(x)+b_0 Q(x,y),\qquad F_0\in U .
\]
Indeed the normalized angular derivatives give invariance
by \(U\) since \(\beta>C_i\), and the Jacobian on \(K\)
is symmetric. For \(s=1\) the projected target modulo
\(b_0\) is polynomial in the varying \(x\), impossible
by the [bounded chamber argument](A_STRICT_ALTERNATE_FOLD.md),
§3. For \(s<1\), \(F_0=0\) and \(Q(x,y)=0\) on the
motion, with \(Q\) a nonzero polynomial.

We record a strict order bound
\[
                             s<3q.                            \tag{1}
\]
The calculation of §2 of the transverse exclusion applies
without any hypothesis concerning \(v\), since it uses
only the displayed form of the first projected coefficient.
It gives \(s\le3q\). At equality use the maximal pin matrices
\(L_0,B\) and vector \(r\) there, writing \(L_0\) in place
of its \(L\). It gives
\[
       Br=L_0\lambda=\kappa_0\lambda,\quad
       \kappa_0>0,\quad r\cdot\lambda\ne0,\quad BU=0 .
\]
So \(\operatorname{rank}B\le2\). Each maximal pin clique
meeting an active slot \(\lambda_i\ne0\) contributes positive
rank since its image contains the restriction of \(\lambda\).
If one clique contains all active slots, they have common
growth and ratios tending to one. Since \(w\ne0\), there
is exactly one other slot with different growth. The exposed
face is nonsingular at these units, indeed nonzero by the
dimension formula, contradicting the higher-height hypothesis.
Otherwise there must be two active cliques of rank one.
One contains at least three active slots. On it \(B\) is
a multiple of the square of the restricted \(\lambda\), so
\((r_i-r_j)^3\) is a fixed nonzero multiple of
\(1/\lambda_j-1/\lambda_i\) on the active slots by the
off-diagonal entries of \(B\). This contradicts additivity
on three distinct \(r_i\)'s. This proves (1).

A polynomial \(Q\) of the form \(a_0 y+f(x)\) is impossible.
Indeed \(a_0\ne0\) since \(x\) varies. Solve
\(b_0\cdot P_\epsilon=0\) after dividing by \(\epsilon^s\).
The linearization in \(y\) is a nonzero constant, so the
formal solution has polynomial coefficients in \(x\).
It differs at the actual \(x_\epsilon\) from the actual
\(y_\epsilon\) by \(O(\epsilon^{1-s})\). The \(U\)-part
of \(P_\epsilon\) has order strictly above \(s\), hence
changes by \(o(\epsilon)\) under replacement. No lower
coefficient than order one of this substituted part can
survive by the varying \(x\). Again \(\bar Y'\) is polynomial
in \(x\) modulo \(b_0\), contrary to the same chamber argument.

Therefore \(Q\) has a nonlinear term involving \(y\).
In particular the order
\[
 m=\nu\big(\pi G(\epsilon^C X)\big)
\]
satisfies, by regrading some degree at least two,
\[
  \alpha<m\le s-2(q-\alpha)<1,\qquad
     \nu\big(\epsilon^C\pi DG(0)\big)\ge s-(q-\alpha)>m .
                                                               \tag{2}
\]
Here \(DG\) is the full unscaled Jacobian. We will show
that these orders force exactly the excluded form of \(Q\).

## 2. The angular polynomial

Write \(P_C=\pi G(\epsilon^C X)\), with coefficient
\(P_m=\pi\nabla H_m\) at order \(m\). Take \(H_m\) from
the full potential \(\epsilon^{-C}(g(\epsilon^C X)-g(0))\).
With the Weyl drift \(D_W\) and scalar eigenvalue \(\kappa\)
we have
\[
 \Delta_X P_C=\epsilon^{2C}\big(
        \kappa\pi G-\pi(D D_W)G-\pi(DG)D_W\big)
                                          \big|_{\epsilon^C X}.
\]
Repeating the pin drift calculation of §2 of the transverse
exclusion at \(C\) gives
\[
                  m\le3\alpha,\qquad \deg\Delta_X P_m\le1 .
\]
Indeed the last term costs at least \(m+\alpha\). In the
middle term only the radial component of \(G\) matters,
a multiple \(1+O(\epsilon^\alpha)\) of \(\lambda\).
After factoring out \(-\epsilon^{2\alpha}\) the projected
constant coefficient of \(\epsilon^{2p}(D D_W)\lambda\)
has order at least \(m-2\alpha\) by evaluation at zero.
Its linear coefficient at order \(\alpha\) is \(4\pi B X\)
and is nonzero. Thus at \(m=3\alpha\) the linear part of
\(\Delta_X P_m\) is precisely \(-4\pi B X\), while below
that order it vanishes. At \(m=3\alpha\) we also have
\(L_0\lambda=\kappa_0\lambda\) and \(r\cdot\lambda\ne0\)
as in §1, using the nonzero trace of \(\tau\lambda\lambda^t\).

For later use the degree-\(i\) term of the full gradient
has order at least \(\min(i\alpha,m)\) for \(i\ge1\).
In fact the assertion holds after projection to \(K\).
Any earlier term must be the gradient of a multiple of
\(L^{i+1}\), detected by taking its divergence. Use induction
and the scalar equation
\[
  \Delta_X\big(\epsilon^{-C}g(\epsilon^C X)\big)
         =\kappa\epsilon^C g(\epsilon^C X)
              -\epsilon^C D_W(\epsilon^C X)\cdot G(\epsilon^C X).
\]
The drift including the prefactor has degree-\(j\) order
at least \((j+1)\alpha\) by the pin bound. For \(i\ge2\)
the scalar summand in degree \(i-1\) uses the degree-\((i-2)\)
gradient with an extra \(2C\) of order. This proves the
induction from the known linear bound and the bounded
constant gradient. It also shows that every term of \(H_m\)
in degree at least five is harmonic, since \(m\le3\alpha\).

Use the fixed-radial angular family at scale \(C\) with
the common translation line, as in the complex normal test.
It has rank \(n-2\) in \(L=0\) and lies in no affine
hyperplane there, since \(v\in U\). On this family
\[
                       P_m=0,\qquad DP_m=0 .                  \tag{3}
\]
The first identity follows by \(m<1\) and the fixed-radial
output. The second follows from the strict derivative
estimate of (2), valid identically in the angular parameters,
hence also on their shifts. The factors of the scaling
are unchanged on this family.

Suppose \(\ell=\deg H_m\ge5\), with \(F=(H_m)_\ell\).
Then \(F\) is real harmonic and nonzero. If \(L\nmid F\),
the family closes to a hypersurface \(S\) in \(L=0\)
since \(H_m|_{L=0}\) is nonconstant and zero on the family.
Write \(V_0\) for any component in \(L=0\) of the zero set
of the top homogeneous part of its equation. Then
\[
             F,\ \nabla F,\ D^2 F\quad\text{vanish on }V_0 .
                                                               \tag{4}
\]
Indeed, (3) gives the vanishing on \(S\) of all first
and second derivatives with at least one direction tangent
to \(L=0\). Homogeneous top parts vanish on \(V_0\) by
divisibility. Harmonicity supplies the pure second derivative
in the remaining direction, and homogeneity gives the full
gradient and value. The same homogenization shows that \(V_0\)
can be taken invariant in the directions of common translation
and \(w\), provided \(F\) is invariant in those directions.
For \(w\), it suffices that the equation of \(V_0\) divide
\(F|_{L=0}\), since each factor then inherits invariance.
We will rule out both \(L\mid F\) and (4).

## 3. Separating the highest degree

First suppose \(\gamma=\nu g(0)>p\), allowing infinity.
Write \(s_i\) for the order of the degree-\(i\) projected
gradient term at scale \(C\). We have \(s_{\ell-1}=m\)
since a nonzero harmonic polynomial of degree at least two
cannot be a pure power of \(L\). Put
\[
        h_*=\min_{i\ge2}\frac{s_i-\alpha}{i-1}
             \ \le\ \frac{m-\alpha}{\ell-2}<\alpha .
\]
The minimum is attained by the linear order bound of the
finite character sum at large degree. It is positive, and
every attaining \(i\) is at least \(\ell-1\). At scale
\(C-h_*>p\) the first projected variation thus occurs at
order \(\alpha-h_*>0\) with degree at least four. The
full gradient variation has the same order by applying the
scalar divergence induction of §2 at this new scale,
starting with its actual linear term. But §1 of the
[rank test](A_STRICT_ROUTE_RANK.md) gives degree at most
three for the corresponding potential by the quartic
comparison, since \(\gamma>p\). All its inputs remain
valid, namely ratio orders normalized by \(\alpha-h_*\),
denominator entry orders at least one in these units,
and the first gradient error of order at least one in
these units. The top is killed by \(w\) by the same radial
chain rule since \(C-h_*>\alpha-h_*\). This is impossible.

Assume henceforth \(\gamma\le p\). Take a sufficiently small
positive rational \(h\), and put
\[
   b=C-h,\qquad d=b-p,\qquad
   u=m-(\ell-1)h,\qquad t=b-\gamma,\qquad D=t+u .
\]
Thus \(d<u<3d\), \(t\ge d\), and we can avoid \(u=2d\).
After scaling to \(b\) the projected gradient at its first
order \(u\) is precisely \(\pi\nabla F\). Higher spatial
degrees cannot intervene, by the same discreteness and
finite character bound as in the complex normal test.
The entire degree-\((\ell-1)\) gradient term at order \(u\)
is \(\nabla F\). Every lower spatial degree at orders through
\(u\), apart from the constant, is purely radial, of order
at least its degree times \(d\). Indeed apply the scalar
induction at \(b\). In degrees \(i\ge4\) with only radial
terms the divergence bound is strict past \(u\).
The same is true of degree three since \(3d>u\).
Consequently through order \(D\) the nonlinear part of
the scalar log is
\[
 \log\big(g(\epsilon^b X)/g(0)\big)_{\ge2}
       = c_2 L^2+c_3 L^3+
                    \epsilon^D F/\Gamma+o(\epsilon^D),          \tag{5}
\]
where \(\Gamma=\operatorname{res}\epsilon^{-\gamma}g(0)\)
and
\[
    \nu c_2\ge d_2=t+d,\qquad \nu c_3\ge t+2d .
\]
In fact the linear scalar ratio term is
\(\epsilon^t\) times a unit multiple of \(L+O(\epsilon)\),
and \(u<1\). The lower-order products in the logarithm
give exactly the stated pure powers. The coefficients
\(c_i\) may be taken zero if absent, and one may suppose
neither has order exactly \(D\), since the variation of
each degree-\(i\) coefficient with \(h\) has slope \(-i\)
while \(D\) has slope \(-\ell\).
Moreover \(\partial_w F=0\). Apply the radial chain rule
to the degree-\((\ell-2)\) gradient at scale \(b\). It
has order strictly greater than \(u\) since \(\ell-2\ge3\),
so the derivative of the next homogeneous gradient term
along \(\dot{\log s}\) has order greater than \(u\).

If \(\nu c_2>d_2\) then
\[
          \gamma=p,\quad t=d,\quad \tau\Gamma=1,\quad
             p+q\ge1,\quad m<C,\quad D<2b .                   \tag{6}
\]
The first three assertions follow from the actual leading
quadratic scalar \(\epsilon^{t+d}\tau L^2/(2\Gamma)\)
and the square of the linear term in the log. If \(p+q<1\),
use \(D_*\) of the adjusted chart. Differentiation gives
\[
 D_* g(0)=A\epsilon^q g(0)+\epsilon^{p+q} G(0)\cdot e .
\]
At order \(p+q\) the right side has coefficient
\(A\Gamma+\lambda(\bar e)=0\), whereas the left side
has coefficient \(p\Gamma\ne0\) by
[the scalar angular derivative bound](A_STRICT_CONTACT_VELOCITY.md)
\(D_i g(0)=O(\epsilon)\). This proves the fourth assertion.
Then \(m<1-2(q-\alpha)<p+\alpha=C\) by (2), and
\(D=d+u<2b\) for sufficiently small \(h\).

## 4. A leading quadratic discrepancy

First suppose \(\nu c_2=d_2\) and put
\[
             d_3=\min(t+2d,D)>d_2 .
\]
This section proves a cycle support assertion for (5)
despite the lower radial orders. Use the scaled numerator
and reference evaluation matrices \(B_{\rm num},B^0\) of
[the pinned-cycle proof](A_STRICT_PINNED_CYCLES.md)
at scale \(b\). Only in the alternant calculation below,
write \(B_{ij}\) for the entries of \(B_{\rm num}\).
Let \(u_{ij}\ge d\) be the off-diagonal reference orders
in the symmetric gauge. Put \(P_{ij}=B_{ij}B_{ji}\) for
\(i\ne j\) and call the pair low if \(2u_{ij}<d_2\).
Low pairs form disjoint cliques by \(d_2<2b\).
Each cycle cost is the valuation of its product.

Loops differ from the reference at order at least \(t\),
pairs at order at least \(d_2\), and the sums of opposite
triangles at order at least \(d_3\), by (5) and the
mixed log derivatives. Every individual triangle agrees
with its reference modulo order \(d_3\). Here is the
check for these thresholds. A crossing triangle has at
least two pairs of cost at least \(d_2\) and the third
costs at least \(2d\). Hence the product of its two
orientations costs at least \(2d_2+2d\ge2d_3\).
Its reference cost is at least \(d_2+d\ge d_3\).
The sum and product prove the claim on it.
On an internal triangle of reference cost \(a\)
the opposite product changes at order at least
\(2a+d_2-2\max u_{ij}\ge a+d_3\) by the ultrametric.
For \(a\ge d_3\) use the same sum and product estimate.
For \(a<d_3\) the two values thus agree with the
reference modulo order \(d_3\) up to simultaneous
reversal of sign, since the reference orientations
are negatives of each other. The sign is resolved
by the repeated derivative (3) of the pinned proof.
Indeed
\[
     \partial_i P_{ij}
       =(B_{jj}-B_{ii})P_{ij}+\sum_{k\ne i,j}B_{ij}B_{jk}B_{ki}
\]
compares the triangle sum modulo order \(d_3\), since
\(t+2d,\ d+d_2\ge d_3\). For precision, (5) gives the
needed bound on \(\partial_i(P_{ij}-P^0_{ij})\) at zero.
If some internal triangle has reversed sign, take a
shortest edge in the linear ordering of real letters
among all such triangles in its low clique. Their third
vertices lie outside this interval. Near-unit ratios
on the clique give reference products of one sign for
these orientations through the edge, by the denominator
Vandermonde formula. The lowest order differences cannot
cancel. This proves the triangle assertion.

In length at least four each simple cycle agrees with
its reference modulo order \(D\), strictly beyond \(D\)
if there is a low chord. We justify the induction with
the changed thresholds
\[
             d_3+d>D,\qquad d_2+2d>D .
\]
On a low chord of reference order \(v\), split the cycle
into two along the chord and divide the product of the
shorter cycles by the chord pair of exact cost \(2v<d_2\).
Each shorter cycle has reference cost at least \(2v+d\)
and actual cost at least \(\min(2v+d,d_3)\).
The change in their product costs strictly more than
\(D+2v\), since \(d_3+d>D\), and either \(d_3=D\)
or \(d_3=d_2+d>2v+d\). The change in the denominator
incurs relative order at least \(d_2-2v\), against the
full reference cost at least \(2v+2d\). This proves
the strict assertion.

With no low chord, low pairs on this support form a
matching. Every ordering has reference cost at least
\(d_2+2d>D\). Every shorter actual cycle of length at
least three costs at least \(d_3\), and one of length
at least four costs at least \(D\). If a Hamiltonian
of minimum cost \(a\le D\) occurs, it is the unique
ordering of cost at most \(D\). Its reverse is excluded
by summing the pair costs, at least \(2d_2+4d>2D\).
For any other ordering cut out a differing chord and
the return path in the minimum ordering. This shorter
cycle costs at least \(d_3\). The rest has more edges
than a Hamiltonian. If it contains one, the remaining
cost is at least \(a+2d\). Otherwise if a cycle of length
at least three occurs, the residual cost is at least
\(d_3+2d\). Each contradicts total cost at most \(a+D\).
A decomposition solely into pairs is impossible since
the second ordering would have to reverse the entire
remaining path of the first, closing with the chord
before traversing the support. The squarefree log
coefficient compares the signed Hamiltonian sum modulo
order \(D\), so the unique minimum must have cost \(D\).
This proves the induction.

In total length at least four, a closed-walk contribution
decomposing into at least two simple cycles has discrepancy
strictly later than \(D\). When replacing a triangle or
longer cycle, the other cycles have cost at least \(d\).
For a pair the rest costs at least \(2d\), and for
a loop at least \(3d\) or at least \(d_3\) if smaller.
The latter suffices since \(t\ge d\). Thus the
[cycle expansion](A_STRICT_CYCLES.md) gives \(F\) as a
sum of simple length-\(\ell\) cycle forms of actual cost
\(D\), with no low chord. No gap compatibility is needed.

Every chord joining two active slots on such a cycle
must have **actual pair cost strictly above \(d_2\)**.
Indeed the chord can be used for splitting. The two
shorter cycles cost at least \(d_3\) and \(D\), respectively,
as \(\ell\ge5\) and low pairs on this support form a matching.
If the chord product is zero its cost is already infinite.
Otherwise the sum of the split costs is \(D\) plus the
pair cost, proving the assertion. But on an active pair
the log quadratic discrepancy has exact order \(d_2\)
and nonzero coefficient by (5). Hence
\[
           2u_{ij}=d_2\qquad
       \text{on every chord with two active endpoints}.       \tag{7}
\]
In particular the letters on such a chord are pinned.

## 5. When the first quadratic cancels

Suppose \(\nu c_2>d_2\), so (6) holds. First take \(u<2d\).
Then \(D<3d\), and \(\nu c_3>D\). Every actual pair
costs at least \(2d\). The opposite triangle product
therefore costs at least \(6d>2D\), and the sum has
order at least \(D\). Both orientations cost at least
\(D\). Every cycle of length at least four also costs
at least \(D\), with at most one ordering of this cost
on any support. Indeed the same induction without a low
chord in §4 works on every support, with triangle threshold
\(D\), all pair costs at least \(2d\) and reverse test
\(8d>2D\). Reference costs in these lengths exceed \(D\).
Any decomposable contribution in degree at least four has
cost greater than \(D\) by the individual costs, as do
pure products of loops. Thus \(F\) is again a sum over
cost-\(D\) cycles. Every chord has cost at least \(D\)
by splitting, since each piece already costs at least \(D\).

If \(a_2=\nu c_2<D\), this gives (7) with \(a_2\) in
place of \(d_2\). In particular \(a_2<2b\) by (6), so
these letters too are pinned. If instead \(\nu c_2>D\),
the nonlinear scalar log first appears at order \(D\)
with coefficient precisely \(F/\Gamma\). Call a pair
low when \(2u_{ij}<D\). We avoid equality by taking \(h\)
sufficiently small since the two orders have different
slopes in \(h\). These are disjoint cliques since \(D<2b\),
and no contributing cycle has a low chord.

In this last subcase \(L\nmid F\) by
[the pinned cycle-factor theorem](A_STRICT_CONTACT_CYCLE_FACTOR.md).
To check compatibility, crossing pairs have cost at least
\(D\), as do all triangles and longer cycles. Thus both
walks from exchanging paths on a shared crossing pair
cost at least \(D\), with equality requiring simplicity.
No longer crossing cycle can have cost \(D\), by the
squarefree coefficient and uniqueness in each length
since (5) has no higher degree. Equality of the exchanged
lengths follows as in the cycle-factor argument.
We therefore have (4).

The [complex normal test](A_STRICT_ROUTE_CONE.md) now
applies at the generic point of \(V_0\). Here is a
check of its three consequences since \(u>d\) and a
lower-order linear log is present. The first is the
no-low-chord support just established and the single-slot
bound there, which uses \(u<b\) by (6). In detail a pure
degree-\(j\) term of \(F\) at a general translate, with
\(j\ge2\), gives a scalar coefficient of order at most
\(b+u\) in displacement variables scaled by \(b\). An earlier
radial term can only improve this upper bound. Lower terms of
positive degree cost at least \(b\), and the constant is
bounded. At a much smaller positive scale exponent \(a\),
the degree-\(j\) cost is thus at most \(b+u-j(b-a)\),
strictly below each lower cost since \(u<b\). This gives
the required single-slot bound by the same alternant argument.
In a further
scaled translation at \(b\), the order-\(D\) nonlinear log
is the nonlinear part of the translate of \(F/\Gamma\).
This follows directly from (5) by taking the difference
of logs. Thus on a crossing pair the first possible term
of the actual pair product is at \(D\), equal to
\(-F_{,ij}/\Gamma\) there, giving the Cramer identity.
At a generic point of \(V_0\) all pair products agree
strictly past \(D\) with the reference by (4). Reference
entries cost at least \(d\), and actual loops have positive
cost. The orientation argument for the third consequence
therefore applies unchanged. In fact reference triangles
all cost more than \(D\) here. These statements verify
all inputs of the complex normal test, a contradiction.

It remains in this section to take \(u>2d\). Then
\(3d<D<4d\). In (5) the coefficient \(c_3\) has order
**exactly** \(3d\). To see this use the scalar Weyl
equation for the log \(f=\log(g(\epsilon^b X)/g(0))\),
\[
       \Delta f+\nabla f\cdot\nabla f
           +\epsilon^b D_W(\epsilon^b X)\cdot\nabla f
                         =\epsilon^{2b}\kappa .
\]
The linear term at order \(3d\) in the drift pairing
is \(-2(L_0\lambda)\cdot X/\Gamma\), nonzero since
\(\lambda^t L_0\lambda>0\). The constant drift times
the linear change of \(\nabla f\) is later by
\(\nu c_2>2d\), as is the linear term from the square.
Only the cubic of \(f\) can supply the required nonzero
Laplacian.

At the center every active pair has actual cost
\(e_{ij}<3d\). On maximal pins its cost is \(2d\)
by comparison with the reference. On any other active
pair it exceeds \(2d\). As a function of the scaled
translation \(X\), the pair product \(P_{ij}\) satisfies
\[
        P_{ij}\,\partial_i\partial_jP_{ij}
             =(\partial_i P_{ij})(\partial_j P_{ij})+2P_{ij}^3 .
\]
This is the [Cramer identity](A_STRICT_CHANGE_PAIR.md).
Both single derivatives at the center have order exactly
\(3d\) from the cubic of the log. Reference derivatives
there have greater order because the reference pair cost
is greater than \(2d\) and differentiation increases the
order by at least \(d\). The mixed second derivative
has order at least \(D\) since reference contributions
cost more than \(4d\), and (5) has no earlier degree four.
The identity implies \(e_{ij}+D\le6d\) as claimed.

All pairs cost at least \(2d\), hence triangles at least
\(3d\) by the opposite product and sum. The length at least
four argument of §4 again works on every support, with
triangle threshold \(3d\), conversion \(3d+d>D\) and
reverse bound \(8d>2D\). All decomposable contributions
of total length at least four cost at least \(4d>D\).
Thus \(F\) would require a length-\(\ell\) cycle of cost
\(D\). It has a chord between active slots. Splitting
along this chord requires pair cost at least \(3d\) since
one resulting cycle has length at least four. This
contradicts the strict upper bound just proved.

## 6. Splitting over pinned cliques

The only remaining alternatives from §§4–5 have (7) for
some common threshold \(a_2<2b\) and cycle support of
degree \(\ell\ge5\). Make the cliques now by the relation
\(\nu(s_i/s_j-1)\ge b-a_2/2>0\), where \(s_i\) here are
letter values. Every chord with two active endpoints lies
inside a clique. On each cycle the graph of such chords
is connected on the active vertices. It is the complement
of a cycle on at least five vertices, or, after deleting
one omitted vertex, the complement of a path on at least
four vertices. Thus all active vertices of any one
cycle lie in a single clique.

Set the omitted slot equal to zero if present, an injective
restriction on translation-invariant polynomials, and keep
the other slots independent. The resulting polynomial is
\[
                             F=\sum_I F_I(X_I),
\]
where each summand uses only the active slots of a
single clique \(I\), by cycle support. Each summand is
homogeneous of degree \(\ell\) and harmonic in a positive
definite metric. In the presence of the omitted slot
the full Laplacian acts on the restriction as
\(\sum_i\partial_i^2+(\sum_i\partial_i)^2\) in the active
coordinates by translation invariance. Without that
slot it is the usual Laplacian. The summands have disjoint
variables and their Laplacians have positive degree, so
harmonicity holds separately. In particular each nonzero
summand is squarefree even over the algebraic closure,
by [real harmonic squarefreeness](A_STRICT_ALTERNATE.md).
There are at least two cliques of active letters, by
the same exposed-face argument as in §1.

This excludes \(L\mid F\). If only one summand is nonzero,
eliminate a slot from another clique using \(L\).
If two or more are nonzero, fix the value of the
nonzero linear functional \(L_I\) on each active block
\(I\), with total zero. Variation in a single block shows
that \(F_I\) would depend only on \(L_I\), impossible by
squarefreeness and homogeneity.

It also excludes (4). Work on the same section with the
omitted slot zero if present. The common translation line
is in \(V_0\) as a direction of invariance, so the section
has codimension two and remains irreducible. If only one
summand \(F_I\ne0\), use \(L\) to eliminate an active
variable outside \(I\). The projection of \(V_0\) into
block \(I\) then has codimension at most one there.
Yet all first derivatives of \(F_I\) vanish there, impossible
for a squarefree homogeneous form in characteristic zero.
If two or more summands are nonzero, each of their blocks
imposes at least two independent codimensions by this same
first-derivative test. These codimensions add in the
ambient independent variables, an even stronger contradiction.
This finishes the exclusion of \(\ell\ge5\).

## 7. The low degrees force a polynomial motion

Return to \(H_m\) of §2, now of degree at most four.
Its restriction to \(L=0\) is constant. Otherwise the
closure of the angular family is a hypersurface there
and its equation has degree at least two by nonaffinity.
By (3) that equation divides the restriction, after
subtracting the constant value, at least three times.
Likewise \(\partial_x H_m\) restricted to \(L=0\)
is constant, since its derivatives tangent to \(L=0\)
vanish there on the family, and the same equation would
divide its nonconstant difference at least twice.
This last argument applies also if the closure is initially
unknown. A nonconstant vanishing equation and the rank
force a hypersurface, and the function with vanishing
differential is constant on the irreducible family
in characteristic zero.

It follows that \(P_m=x^2 D(X)\) for a vector affine
linear polynomial \(D\), since constant and pure \(x\)
terms of \(H_m\) are killed by projection. In fact
\(D(0)\ne0\). Otherwise the entire second derivative
of \(P_m\) vanishes at zero and hence, by applying the
same identity at the moving angular centers, on the
family. Its \(xx\) derivative shows \(D|_{L=0}=0\)
by nonaffinity. Thus \(P_m=x^3 D_0\) for a constant
nonzero vector \(D_0\). Its Laplacian \(6xD_0\) forces
\(m=3\alpha\) and \(\pi B K=0\) by §2. But for every
\(z\in K\), \(Bz\) is then proportional to \(\lambda\)
and \(r\cdot Bz=z\cdot L_0\lambda=0\).
Since \(r\cdot\lambda\ne0\) this forces \(BK=0\).
This contradicts \(\pi B\ne0\).

The quadratic term \(x^2D(0)\) at order \(m\) therefore
reappears at \(\beta\) at order \(m+2(q-\alpha)\).
By (2), \(s=m+2(q-\alpha)\), and all terms of degree
at least three at \(\beta\) have higher order. Hence
the only nonlinear part of \(Q\) from §1 is a multiple of
\(x^2\). This gives the excluded polynomial motion and
proves the theorem.

## Exact controls

The [finite checker](tools/check_a_strict_route_projected.py)
tests the complex normal calculation and this proof with

    python -B tools/check_a_strict_route_projected.py

It computes the split and degenerate binary Cramer defects
through degree nine, checks 775 threshold inequalities and
32,660 cuts of two Hamiltonians through length eight, and
tests the active chord graph with and without one omission.
It also compares 30 full and restricted Laplacians in
two disjoint variable blocks with one omitted slot. The
graph test fails in degree four as expected. These checks
cover finite cases and algebraic identities only.
