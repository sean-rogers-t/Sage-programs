# An independent audit of joint E6 packet signs

## Result and dependencies

Let \(G\) be the simply connected complex group of type E6. Normalize
roots to squared length two and use Bourbaki numbering. For a finite
list of **distinct** nonzero dominant integral weights \(\lambda\),
use the same ordered Cartan target and trace-normalized torus maps
\[
    F_\lambda=D\chi_\lambda/c_\lambda,\qquad
    c_\lambda=\tfrac12\sum_\mu m_\mu
                          \langle\mu,\alpha^\vee\rangle^2>0.
\]
Here \(D\) is logarithmic differentiation, \(\alpha\) is any root,
\(m_\mu\) counts weight multiplicity, and the metric identifies the
dual Cartan with the Cartan. We count inverses on the torus with
character lattice \(M_\lambda=Q+\mathbb Z\lambda\), where \(Q\)
is the root lattice. These are packets because the differences of
weights include every root by faithfulness on the simple Lie algebra.
Thus the simply connected lifts of each packet form a singleton or
a central triple. A distinct dual pair counts as two entries. The
log derivative at the identity is the identity by the trace form,
so all the maps are generically finite and dominant.

**Audit conclusion.** The packet signs are independent, already
using meridians of nonconical hypersurfaces. In particular they can
be varied with all triple rotation totals zero. I found no missing
case in the [triangular argument](WALL_E6_JOINT.md) with the last
three entries ordered as in [the joint proof](E6_ALL_JOINT.md).
Below are alternative arguments for the passage to a general
meridian, the real edge obstruction and the separation of the three
exceptional entries. In particular the edge argument only needs a
bound of three for the half-integral D5 strings. It also works for
triangle competitors without a separate Chebyshev estimate.

Published inputs include [Kostant–Michor](https://arxiv.org/abs/math/0109066),
[Rogers](https://arxiv.org/abs/1701.01538), the Weyl character formula,
ordinary highest weight theory and the Demazure character formula.
We also use standard characteristic-zero valuation theory, real
algebraic curve selection and the implicit function theorem. The
sign comparison is a project deduction. It gives neither individual
alternating containment nor a count of all complex critical inverses.
The [total rule](GENERAL_ROTATION_FORMULA.md) and the group arguments
of the joint proof remain separate.

## 1. What an odd meridian forces on one chosen local sheet

Here is a valued-field check on [weighted specialization](WEYL_PARITY_AUDIT.md).
Suppose a specified ordinary fold over \(h\) gives a smooth local
hypersurface germ \(B_0\), with normal \(v\) satisfying \(v(h)\ne0\).
It belongs to an irreducible algebraic branch divisor \(B\). This
divisor cannot be conical since otherwise the radial vector would
be tangent on its smooth locus and hence to the chosen germ.
A real or complex curve on this sheet is only used to **choose**
the fold. Specialization must still use every parameter on \(B_0\).

Over a general point of \(B\) the interior fibers are finite since
each preimage of \(B\) has dimension at most five. There is also
no escape to infinity for any map in the list. Indeed a nonzero
vector \(b\) of torus orders in an extension of the divisorial
valuation would give
\(\langle h_{\rm gen},b\rangle=0\) by the residue of
\(d\chi_\lambda=c_\lambda F_\lambda\cdot d\log t\). This confines
the divisor to a linear hyperplane through zero, which is impossible.
For the same reason a meridian there has zero rotation totals. In
the norm description all factors of each effective product of
inverse monomials are units along \(B\). Consequently the inertia
sign exponent counts each generic ramified point with weight \(e-1\),
where \(e\) is its ramification index. This is the sign of a cycle
of length \(e\). Include all components over \(B\) whether or not
they are generically ordinary folds. On each, separability gives
rank five, with the target conormal killing the derivative. Symmetry
of the log Hessian turns this into the kernel equation.

Let a finite commuting family of involutions preserve the chosen
sheet and the maps under comparison, allowing a real structure.
One only needs the selected map and the later entries here.
Use simultaneous eigenparameters
\(x_1,\ldots,x_5\) on that sheet, real for the real structure if one
is present. Such parameters come from invariant tangent projection
or averaging cotangent lifts. Embed the fraction field of its completed
local ring into
\[
             K=\mathbb C((x_5))\cdots((x_2))((x_1)).
\]
The inclusion of \(\mathbb C(B)\) is injective because the germ has
full dimension in \(B\). The weighted generic ramification points
base change to a product of finite field extensions of \(K\), carrying
their weights. Their degree with weights is unchanged. An odd sum
forces an invariant field factor of odd weighted degree, since
nonfixed orbits have even size. Every involution stabilizing a factor
preserves its first valuation by uniqueness for a finite extension
of a complete discretely valued field. Pass to residues and iterate.
The final residue field is \(\mathbb C\).

If any torus orders first become nonzero at a stage, their vector
is an invariant rational cocharacter annihilating \(h\). Indeed,
before that stage the characters are units, so their evaluations
of \(F_\lambda\) specialize inside a torus. At that stage apply
the same residue calculation holding the later parameters fixed,
then take their residues. One can compute in a Puiseux extension
after embedding the coefficient field into its algebraic closure.
Compact conjugation \(t\mapsto1/\bar t\) forces every invariant
order vector to vanish. For ordinary conjugation or no real structure
we will choose \(h\) to annihilate no nonzero invariant rational
cocharacter. It follows that an invariant factor yields a fixed
interior point with value \(h\) and kernel containing \(v\). The
conormal equation follows by taking residues of the equation for
the smooth marked sheet.

There are two more local issues.

* At the specified ordinary fold, five tangent output coordinates
  and the Jacobian determinant give invertible local coordinates.
  Solving them on \(B_0\) gives a single critical section over the
  formal power series ring. It contributes degree one with weight
  one, since a fold has generic index two. No other factor reduces
  there. To see this, lift the residue solution successively back up
  the valuation chain. At each stage the derivative determinant of
  this six-equation system is a unit. Uniqueness in the prescribed
  residue class follows by the invertible linear term, even after
  finite extension. The formal section already provides the solution.
  The same argument applies after deleting this invariant contribution
  and testing parity of the remaining factors.
* If a point from any competing invariant factor is an ordinary fold,
  apply the same six-equation argument there using the five coordinates
  tangent to \(B_0\). Its local critical section must satisfy the sixth
  **output** equation of \(B_0\), since the competing point does over
  the iterated field. Injectivity on formal series forces equality of
  the two analytic image germs. An intersection along just the chosen
  curve would not suffice.

Thus a unique fixed solution of the value and normal equations which
is the specified fold proves oddness. Oddness on any later entry
forces at least one such fixed competitor, and a fold competitor must
give the same ambient image germ.

## 2. Fixed coordinates and the ordinary rows

Let \(J=\{2,3,4,5\}\) be the central D4. Use its even changes of
vector signs. The two end roots restrict up to sign to the two spin
weights on D4. Changing two signs in their orbits realizes every D4
root as a difference. All differences on \(M_\lambda\) are in
\(Q_{D_4}\) by the reflection formula. This lattice is primitive
in the E6 weight lattice. Indeed it is primitive in \(Q\), so its
saturation index divides three, while the D4 discriminant forces
it to divide four. The fixed torus is therefore connected. The
projected end roots \(\beta_1,\beta_2\) give a scaled A2 and their
monomials have a unique real lift by odd index. The D5 longest
elements at the two sides induce both simple reflections of this
A2. The [checker](tools/check_e6_all_sign_audit.py) reconstructs
these actions.

Write the projected highest weight as \(\eta=a\beta_1+b\beta_2\).
The first and last rows of the inverse Cartan matrix are
\((4,3,5,6,4,2)/3\) and \((2,3,4,6,5,4)/3\).
Except on the two end rays the vertex lies in the open chamber,
and we use \(\gamma_i=\beta_i,\ (a_1,a_2)=(a,b)\).
On the \(d\omega_1\) ray the polygon is a triangle. Use
\((\gamma_1,\gamma_2)=(\beta_1,\beta_1+\beta_2)\) and
\(a_1=a_2=2d/3\), interchanging indices for \(d\omega_6\).
Indeed maximizing in a dominant plane direction picks the projected
highest weight and the induced reflections cover the plane. In
these outgoing bases all deficits are nonnegative integral.
Write \(A=a_1+a_2\). Reserve \(27,27^*,650\) as the last rows
in this order and sort the others by decreasing \(A\), breaking
ties arbitrarily. Every ordinary row has \(A\ge2\).

Use ordinary conjugation as well as the D4 sign changes. At the
selected corner write \(x_i=t^{-\gamma_i}\), \(U=t^\eta\). The
plane character is \(C U(1+b_1 x_1+b_2 x_2+\cdots)\), with positive
\(b_i\). A missing hexagon end still has a first layer by lowering
along a path from an active retained node. The triangle first
layers are the two triality modules from the roots of deficit one
at its active end. Take \(v=v_0+\epsilon v_1\) with
\(\eta(v_0)=0,\ \eta(v_1)=1,\ u_i=\gamma_i(v_0)\ne0\).
For \(f=(D_v\chi)/(CU)\), the kernel equations
\(x_i\partial_i f=a_i f\) have linear part
\((I-(a_i)_i{\bf1}^t)\operatorname{diag}(-b_i u_i)\)
in the letters, with the first factor of determinant \(1-A\).
For \(\epsilon>0\) small the unique small real solution satisfies
\[
 x_i=\frac{a_i\epsilon}{(A-1)b_i u_i}+O(\epsilon^2),\qquad
 f=-\epsilon/(A-1)+O(\epsilon^2).
\]
The plane Hessian divided by \(CU\) tends to \(\eta^{\otimes 2}\).
Its kernel cubic starts at
\(-\epsilon\sum_i a_i u_i^2/(A-1)\). The target has pole order
\(A\), its normal pairing pole order \(A-1\), and its direction
moves to order one since \(D_{v_0}\chi/(CU)\) starts at
\(-A\epsilon/(A-1)\). Thus one can avoid all rational lines by
choosing very general small positive \(\epsilon\).

The transverse block is scalar by D4 and has invertible leading
moment for a nontrivial top D4 module. For trivial top, the first
coroot moment is \(4(x_1+x_2)\). In the unbalanced hexagon its
leading term survives since \(x_1/x_2\to-a^2/b^2\).
In the balanced hexagon and the triangle put \(a_i=L\) and
\(x_{1,2}=\pm s+k s^2+O(s^3)\). The shift \(d+1\) at each
active end is at least three for these ordinary entries, so after
cancelling the inactive denominator the jets through degree two
come from the remaining inverse denominator. The two eight-root
layers have symmetric squares of dimension 36 and moment 40.
The mixed layer has dimension 64 and moment 64, augmented by
dimension 8 and moment 4 in the balanced hexagon only. These are
the tensor product and the extra eight roots respectively.
The sum and difference log Hessian entries after stripping \(U\)
begin at \(4L^2,\ 16(1-2L)s,\ (16k+288)s^2\).
Thus \(16k+288=256(1-1/(2L))^2\). The transverse coroot moment
at order \(s^2\) is
\[
       128((1-1/(2L))^2-1)-4{\bf1}_{\rm balanced}<0 .
\]
This verifies that the chosen fold is ambient, including on the walls.
For all sufficiently small positive \(\epsilon\) it lies on a
single irreducible critical component. Indeed the determinant has
a simple zero at each such fold, so the component is locally
constant along the connected arc. Its image therefore selects
one branch divisor throughout the comparison.

## 3. A weaker D5 input suffices

Suppose there are real fixed-plane competitors with the same target
and normal for arbitrarily small parameters. The equations,
including the small implicit solution and a possible inequivalence
condition for a second point of the same entry, are semialgebraic.
Real curve selection gives a Puiseux arc, compactifying the letters
if needed. Use a dominant frame for its exposing valuation. If
\(w_i\ge0\) are the orders of the competing lowering letters in
\(\epsilon\), its monomial pole height
\(\sum a'_i w_i\) is at least \(A\). Primes label the competitor.
At equality the normalized normal pairing has order one.
Stationarity \(x'_i\partial_i f'=a'_i f'\) forces \(w_i\le1\)
because all derivatives on the left before multiplication by
\(x'_i\) remain bounded. If \(A'\le A\), equality requires both
orders one and \(A'=A\).

Strictly greater pole height requires a multiple zero of the exposed
edge character, since its leading radial and angular derivatives
must both vanish. A vertex has nonzero leading gradient.
Take the radial letter \(x=t^{-\beta_1}\) and an angular coordinate
\(u=\log(y/y_0)\) at real \(y_0\ne0\), where \(y=t^{\beta_2}\),
or interchange ends. Denote the competitor character by
\(\Psi=x^{-L}p(x,u)\), with \(p\) analytic in integer powers of
\(x\) after making local choices for monomials. For a hexagon \(L\)
is the corresponding projected coefficient. A triangle \(d\omega_1\)
has just one possible dominant edge, with omitted node 6 and
\(L=2d/3=A'/2\). The dual interchanges the nodes. In every case
for \(A'\le A\),
\[
 r=\operatorname{ord}_x\epsilon,\quad q=\operatorname{ord}_x u,\quad
 d_0=Ar,\quad \alpha=L-d_0>0,\quad
              0<r<L/A\le L/A'<2/3 .
\]
Allow \(q=\infty\). These orders use \(x\) as a valuation scale
regardless of its sign.

### Real zeros and deformation of the edge

The edge is the D5 character obtained by deleting the radial end,
restricted to its vector coordinate, up to nonvanishing factors.
In a triangle it has integral vector coordinates and cannot have
the exceptional pin below. Here is the amount of
[the D5 edge lemma](E6_AXIS_SESSION.md) needed, with its derivation.

Let \(d_i\) be the increasing absolute shifted D5 vector coordinates,
\(X_i=d_i^2,\ c_i=\prod_{j\ne i}(X_i-X_j)^{-1}\).
In the confluent D5 alternant at the four identity coordinates the
cosine rows begin at orders \(0,2,4,6\), the sine rows at \(1,3,5,7\).
Expanding the former gives a numerator
\(\sum c_i(y^{d_i}+y^{-d_i})\) up to scale. The denominator
is proportional to \((y+y^{-1}-2)^4\) by the same expression on
\(0,1,2,3,4\). Positive \(y\) is harmless by positivity.
At \(y=-e^s\) the numerator is proportional to
\(\sum c_i\epsilon_i h_s(X_i)\), where the integral case has
\(\epsilon_i=(-1)^{d_i}\), \(h_s(X)=\cosh(s\sqrt X)\), and
the half-integral case has \(\epsilon_i=(-1)^{d_i-1/2}\),
\(h_s(X)=\sinh(s\sqrt X)\).

At \(s=0\) in the integral case, order at least three gives
\(\sum c_i\epsilon_i=\sum c_i X_i\epsilon_i=0\). The sign data
then interpolate by a quadratic. Indeed these two independent
functionals annihilate all quadratics. The square of that quadratic
agrees with 1 at five points, so all signs are equal. This says
all shifted D5 labels are even. The order is exactly eight by the
fourth divided difference. In the half-integral case the order is
one. With \(b_i=2\epsilon_i d_i\equiv1\bmod4\), vanishing of the
derivative would make the alternant on exponents \(0,1,2,4,6\)
zero. After division by the Vandermonde and multiplication by three
it equals \((\sum b_i)^3-\sum b_i^3\), which is 8 modulo 16.

Away from zero use \(s>0\) by inversion. If the signs \(\epsilon_i\)
have \(j\) changes, the alternating \(c_i\) give \(4-j\) changes
on one half of the Laurent series. The reflected half doubles the
count. The half-integral case adds one central change and uses
one zero at \(s=0\). Descartes' rule thus bounds each of the paired
orders by \(4-j\). When \(j=0\) the integral case reduces to
positive \(y\). In the half-integral case with \(j=0\) a triple
would force \(h_s(X_i)\) to interpolate by a quadratic, using the numerator and
its second derivative. This is impossible since \(h_s'''(X)>0\)
for \(X>0\), by
\((z^2+3)\cosh z-3z\sinh z>0\) at \(z=s\sqrt X>0\).

For integral coordinates also exclude a triple at \(j=1\).
Choose the first \(k\) signs positive. A triple forces the partial
sum on those nodes to equal half the total for **both**
\(c_i h_s(X_i)\) and \(c_i(X_i-X_5) h_s(X_i)\), now without signs.
Both totals are positive divided differences by the positive
Taylor series of \(\cosh(s\sqrt X)\). The first partial sum has
sign \((-1)^{5-k}\) by taking the divided difference on the low
nodes of \(h_s(X)/\prod_{i>k}(X_i-X)\). The second has the opposite
sign by deleting the highest node. This is impossible.

Thus besides doubles, we only allow a **hypothetical** triple in
the half-integral case and the order-eight pin at \(-1\). The
hypothetical triple has \(3L\) odd. For omission at node 1,
\(3L\equiv l_2+l_3\bmod2\), the parity of the two D5 spin labels,
and for omission at node 6 use \(l_2+l_5\).

For the pin put \(h=l_{\rm omitted}+1\), with \(l_i\) denoting
the competitor's Dynkin labels in these edge calculations. All five retained labels
are odd. If \(h\) is even, the full shifted highest weight is twice
a strictly dominant weight. Factor the Weyl denominator quotient
by doubling all torus variables. Exactly eight D5 positive roots
have vector coefficient one, and the remaining normalized character
is nonzero at the squared edge identity. Thus \(p=u^8 V\) with
\(V\) a unit. If \(h\) is odd, group the Weyl numerator by the
D5 cosets. The leading defect is zero, the next \(h\) from the
omitted reflection, and every subsequent one is at least \(h+2\).
Indeed simple lowerings of the omitted fundamental weight start at
that end and must next use the adjacent node whose shifted label
is even. The second coset adds \(h\) to a spin label and therefore
has a simple zero at the pin. The remaining denominator after D5
cancellation is a unit. We get
\[
                  p=u^8 V+x^h u W+O(x^{h+2})
\]
with both \(V,W\) units. The inverse Cartan rows give \(L>h\)
and \(3L\) even. The remainders are analytic divisibilities,
including after angular differentiation.

### The nonparallel possibilities

Put \(s=-\log x\) in derivative notation, so \(\partial_s=-x\partial_x\).
If the leading selected target is not parallel to the edge,
\(\Psi_s\) has order \(-d_0\). Differentiating along the arc,
\(\dot\Psi=-\Psi_s+\dot u\Psi_u\), with dot denoting \(x\,d/dx\),
gives the same order for \(\Psi\). The arc velocity and the
kernel are independent at the limit, so the Hessian entries have
orders at least \(-d_0\) by differentiating the target on the arc.
Thus \(p\) has order \(\alpha\) and \(p_u,p_{uu}\) have order
at least \(\alpha\).

A double has \(p_{uu}\) a unit. A pure eighth power has the
first derivative of smaller order than \(p\), or the whole
gradient zero on the pin. For the deformed pin, \(p_u\) has
smaller order than \(p\) when \(7q\ne h\), and \(p_{uu}\)
does when \(7q=h\).

For a hypothetical triple, \(p=u^3V+O(x)\). If \(q<1\) then
\(p_{uu}\) has order \(q<\min(3q,1)\), impossible. Otherwise
write
\[
         p=C(x)+B(x)u+E(x)u^2+u^3 V,\quad B,C,E=O(x).
\]
From \(p_{uu}=O(x^\alpha)\) solve \(p_{uu}=0\) for an analytic
\(u_0(x)=O(x)\) by the implicit theorem, obtaining
\(u=u_0(x)+O(x^\alpha)\). Recenter the expansion at \(u_0\),
so there is no quadratic term. We have \(\alpha\ge1\).
The angular gradient \(p_u\) differs from its value there by
\(O(x^{2\alpha})\). The scaled radial gradient
\((L-x\partial_x)p\) differs by \(O(x^{\alpha+1})\) because its
\(u\)-derivative is \(O(x)\) on this interval. Both leading
components through orders strictly below \(\alpha+1\) are thus
analytic in **integer** powers of \(x\). The first has order at
least \(\alpha\), the radial one exactly \(\alpha\). Consequently
the target direction varies only at order at least one, contrary
to the required \(r<1\). This argument allows cancellation in the
quadratic coefficient before recentering.

### The parallel possibilities

Here the selected leading direction is parallel to a projected
root. In the dominant frame this requires a balanced hexagon.
The relation \(2(l_1-l_6)+l_3-l_5=0\) then makes the selected
\(A=2(l_1+l_2+2l_4+l_6)+3(l_3+l_5)\) even.
Write \(D=L-x\partial_x\). The target and kernel give
\[
 \operatorname{ord}p_u=\alpha,\quad \operatorname{ord}Dp=\alpha+r,
 \qquad
 \begin{pmatrix}D^2p&Dp_u\\ Dp_u&p_{uu}\end{pmatrix}
                   \binom{1}{\delta}=0,\quad
                  \operatorname{ord}\delta=r.
\]
In particular the mixed and radial orders are respectively \(r\)
and \(2r\) above the angular Hessian order. If \(q>r\) then
\(\operatorname{ord}p=\alpha+r\) and
\(\operatorname{ord}p_{uu}=\alpha-r\), from
\(\dot\Psi=-\Psi_s+\dot u\Psi_u\) and
\(\dot\Psi_u=(\delta+\dot u)\Psi_{uu}\). The derivatives being
measured have nonzero leading terms as \(d_0>r>0\).

For any pure leading term \(V u^m\), with all competing terms
higher in the three Hessian entries, the determinant starts at
\(-mL^2 V(0,0)^2 u^{2m-2}\). This eliminates the pure eighth
power, apart from the pin itself where the gradient vanishes.

**Double.** If \(q>r\), then \(\alpha=r\) by the angular Hessian,
contrary to \(p_u=O(u)+O(x)\). Otherwise \(q\le r<1\) and the
mixed row and angular gradient give \(q=r=\alpha\). To interfere
with the pure quadratic determinant the radial entry needs an
order \(2q\) correction. The only possibility is \(2q=1\), because
\(xu\) and \(x^2\) already have greater order and any lower radial
term must vanish. This forces \(L=(A+1)/2\), impossible since
\(A\) is even and \(3L\) integral.

**Hypothetical half-integral triple.** The following check avoids
the stronger bound of two on this D5 case.

* If \(q>r\), recenter at \(u_0\) solving \(p_{uu}=0\) as above.
  The order \(Q\) of \(u-u_0\) equals \(\alpha-r\) and is greater
  than \(r\). In the recentered expansion \(C+B(u-u_0)+
  (u-u_0)^3V\), the coefficient \(B\) has order
  \(\alpha=Q+r<2Q\) and \(C\) has order
  \(\alpha+r=Q+2r<3Q\). These integer orders cannot differ by \(r\).
* If \(q\le r\), write
  \(p=u^3V+x(b_0+b_1 u+O(u^2))+O(x^2)\).
  The angular Hessian has order \(q\).
  For \(2q<1\) the mixed term and angular gradient give
  \(r=q,\ \alpha=2q\). For \(2q>1\) we have \(L>Ar\ge2q>1\).
  The mixed term must have order \(q+r\ge2q\), so \(b_1=0\)
  and again \(r=q,\ \alpha=2q\). In these two ranges the
  only possible competing radial correction has \(3q=1\),
  since \(xu\) either has greater order or has zero coefficient
  and \(x^2\) has greater order. This would yield
  \(3L=A+2\), contradicting the odd spin parity.
* In the remaining case \(q=1/2\le r\), \(L>Ar\ge1\).
  The required radial order kills \(b_0\). Let \(z\) be the leading value of
  \(xb_1/(u^2V)\). At orders \(3/2,1,1/2\) the radial,
  mixed and angular entries, after stripping \(V\) and the
  corresponding powers of \(u\), have coefficients
  \[
             L^2+(L-1)^2 z,\qquad 3L+(L-1)z,\qquad 6 .
  \]
  For \(r>1/2\) the first two must both vanish, requiring
  \(L=3/2\), impossible since \(3L\) is integral. For \(r=1/2\)
  we have \(\alpha\ge1\), hence \(L=A/2+\alpha\ge2\).
  The determinant coefficient is
  \(9-3L^2-((L-1)z+3)^2<0\) since \(z\) is real. All phases in
  \(p\) from fractional exponents are common and cancel in \(z\).

**Deformed eighth power.** Recall \(h\) odd, \(L>h\), \(3L\)
even.

* If \(7q<h\), the mixed row gives \(q=r\) and the pure power
  leads everywhere since \(8q<h+1\).
* If \(7q>h\), the mixed term and \(p_u\) have order \(h\).
  For \(q\le r\) the required angular order \(h-r\) is less
  than both \(6q\) and \(h\). For \(q>r\), \(p\) would have
  order \(h+r\) although each term has strictly greater order.
* If \(7q=h\), the angular Hessian has order \(h-q\), and
  the mixed term has order at least \(h\). Thus \(q\le r<2/3\),
  so \(h=1\) or 3. Let \(z\) be the leading value of
  \(x^hW/(u^7V)\). The mixed coefficient is \(8L+(L-h)z\)
  after stripping \(u^7 V\). If \(q<r\), this must vanish,
  so \(8+z\ne0\) and \(\alpha=h\). But then \(Dp\) at order
  \(h+q\) must also cancel, requiring \(L+(L-h)z=0\),
  incompatible with the mixed cancellation. Thus \(q=r\).
  If \(8+z=0\) then \(\alpha>h\), again requiring
  \(L+(L-h)z=0\), or \(7L=8h\). This is impossible by
  \(3L\) integral and \(h=1,3\). Therefore \(\alpha=h\),
  and \(7(L-h)=Ah\). Integrality of \(3L\) makes \(L\)
  integral and even, giving opposite parities on the two sides.

This exhausts the strictly greater pole heights for all ordinary
rows and their later competitors of at most the selected height.

## 4. Ties, duals and the 650 out of order

When both letter orders equal one, the target line identifies
the vertex up to sign. In fact in the dominant frame one gets
a wall line for triangles and an interior line for hexagons.
Equal height fixes the scale. At an opposite vertex the two
outgoing directions negate up to permutation and so does
\(\eta(v)\). The implicit first-order solution gives the same
letter signs after that permutation. The two leading monomials
therefore have the same real sign, as seen by cubing. Opposite
vertex gradients cannot agree with positive trace scalars.
This check matters even for a self-dual polygon.

At the oriented vertex the normal equations and real lift are
unique. This proves oddness on the selected row by §1. A triangle
tie identifies the actual weight. For distinct ordinary hexagons
giving the same \(a,b\), a competing odd sign would force equality
of ambient image germs at their own folds for arbitrarily small
parameters by §§1–3. Here is the additional data this recovers.

Use local product coordinates in the orthogonal splitting with
\(z\) in D4 log space. Fractional letter powers in \(U\) use the
chosen lift. Expand
\[
 \chi=U H(z)(1+x_1 V_1(z)+x_2 V_2(z)+\cdots),
\]
where \(H\) is the irreducible top D4 character, and \(HV_i\)
are the actual first layers. They have positive coefficients.
If the two top modules are nontrivial set
\[
   Y=F_1/a,\quad w=F_2/(bY)-1,\quad \xi=F_J/Y,\quad
   X=x_1V_1/a,\quad T=x_2V_2/b .
\]
The coordinates \(F_1,F_2\) use the \(\beta\)-basis. We have
\(Y=(UH/c_\lambda)(1+O(x)),\ w=X-T+O(x^2)\) and
\(\xi=\nabla\log H+O(x)\). The determinant with log-letter
columns and \(dY/Y\) in the first row starts at
\((aT+bX)\det D^2\log H\) up to sign. The covariance Hessian
\(D^2\log H\) is positive definite for real \(z\), since the
nontrivial irreducible weights span affinely. The critical graph
therefore extends across the corner in ordinary letter coordinates
with parameters \(w,\xi\) and first terms \(X=aw/A,\ T=-bw/A\).
Hence \(w^{3A}Y^3\) extends analytically with leading value
a common nonzero factor depending on \(a,b\) times
\[
          \big(H(z)V_1(z)^a V_2(z)^b/c_\lambda\big)^3,
                  \qquad \xi=\nabla\log H(z).
\]
All three exponents \(3a,3b,3A\) are integers. Equality of the
full image germs implies equality of these analytic graphs on
a common connected neighbourhood of the corner by the identity
theorem. Taking positive cube roots gives equality of the functions
in parentheses near \(\xi=0\). Comparing only the plane restrictions
or only the leading scalar at zero would be inadequate.
For example, \(\omega_1+2\omega_5\) and \(2\omega_3+\omega_6\)
have \(a=b=4\) and the same scalar, but their D4 hulls have support
heights 2 and 1 in the fundamental direction at node 5.

The map \(\nabla\log H\) identifies real log space analytically
with the interior of the convex weight hull. Indeed
\(\log H(z)-(\xi,z)\) is strictly convex and coercive for interior
\(\xi\), and the gradient always gives a positive weighted average.
At a relative facet interior \(z\) goes to infinity in the direction
of the facet normal \(v\), since any limiting direction must expose
a face containing the limit of the average. Move \(v\) to the
dominant chamber. There it is proportional to the fundamental
coweight for some D4 node \(j\). All components on deleting \(j\)
have an active top label, by the dimension of the face spanned by
the orbit of the highest weight under the orthogonal simple reflections.

Let \(\nu_i\) be minus the D4 part of the end simple root and
\(j_i\) its D4 attachment. Normalize \(v\) to the fundamental
coweight. If \(h\) is the support height of \(H\) there, the
support of \(HV_i\) has height at least
\(h+(v,\nu_i)-{\bf1}_{j=j_i,\ l_{\rm end}=0}\). Lower at an
active end, or follow the path from an active label in the
attachment component to a missing end avoiding \(j\). When
\(j=j_i\), start at any active retained label and spend one
lowering at \(j\). Each step is legal by the positive simple
coroot pairing at its first use. The exponent of growth for the
function in parentheses is therefore at least
\(h+a(v,\nu_1)+b(v,\nu_2)\) less the indicator costs. This sum
before costs is the \(j\)-th E6 simple-root coefficient. At most
one cost occurs, and in that case the end Cartan equation makes
the coefficient twice the cost. In every case the exponent is
positive, and stays positive near the limiting direction by
continuity of support functions.

The two positive functions agree throughout the common interior
by analytic continuation. If the hulls differed a ray from zero
could be perturbed to hit a relative facet interior of one strictly
inside the other, contradicting divergence. Equal hulls determine
the dominant top weight, and \(a,b\) then determine the end labels.

If just one top is trivial, write \(B\) for the transverse Hessian
scalar of \(\chi/c_\lambda\) and \(C_v=D_v B\) at the fold.
In fixed coordinates the normal second derivative of the image
along a unit D4 tangent is \(C_v/B^2\). D4 symmetry makes transverse
directions tangent to the critical locus. Divide by \(B\) to lift
the target tangent, and the normal kills the acceleration term.
For nontrivial top \(B/U\) has nonzero limit and \(C_v/U=O(\epsilon)\).
For trivial top \(B/U=O(\epsilon)\) but \(C_v/U\) starts at a
nonzero multiple of \(-u_1x_1-u_2x_2\), of exact order one by
the implicit solution. The first second derivative is
\(O(\epsilon^{A+1})\) and the second has magnitude at least a
positive constant times \(\epsilon^{A-1}\), excluding equality.
If both tops are trivial the projected vertex determines both labels.

There remains the 650 as a later competitor of an ordinary row.
For \(A>4\) it is already excluded. At \(A=4\) a match requires
\(a=b=2\). The only possible weights are \(\omega_1+\omega_6\),
\(2\omega_2\), \(\omega_4\) and their values of
\(C b_1^2 b_2^2/c_\lambda\) are respectively
\(1024/75,\ 7168/50625,\ 32768/77175\), distinct by direct
Demazure computation. These are the leading target coefficients
up to the same factor. No transverse test on the 650 is being assumed.

For \(A<4\) the 650 has simple edge zeros, since the edge
polynomial up to a monomial is \(D=y+8+y^{-1}\). Thus no greater
pole height works. Even at equal growth an edge would require
\(DD''-(D')^2=8(y+y^{-1})+4=0\) in log derivatives by the
plane Hessian kernel, impossible for real \(y\ne0\). At a vertex
the limiting normal annihilates the projected vertex and evaluates
nontrivially to first order as the target line must agree. The
implicit solution again forces both orders one and hence \(A=4\).
This finishes the ordinary rows against **all** later entries.

## 5. A single wall value separates the 27, its dual and the 650

This is an alternative to the directional poles in
[the joint proof](E6_ALL_JOINT.md). The test point is on a
rational line and **cannot** itself be used for the boundary
test of §1. We first compare finite plane maps near it and then
move the fold off the rational lines.

Use homogeneous plane letters \(A,B,C\), here unrelated to the
height notation, with \(p=ABC=1\) on the actual cover and root
letters \(A/B,B/C\). They are coordinates for the 27, since its
projected highest monomial \(A^2\) and the root letters generate
the plane weight lattice. They give a degree-three cover for
the 650. The plane characters in homogeneous notation, putting
\(s=A+B+C,\ t=AB+AC+BC\), are
\[
 f=s^2+6t,\qquad g/p^2,\qquad
 g=(s^2+6t)(t^2+6sp)-8stp-7p^2 .
\]
These follow by the minuscule orbit and tensor subtraction or the
direct [Demazure calculation](tools/check_e6_all_sign_audit.py).
Use \(D_1=A\partial_A-C\partial_C,\ D_2=B\partial_B-C\partial_C\),
\(U_f=D_1 f,\ V_f=D_2 f,\ H_f=\det(D_iD_j f)\), and likewise
for \(g\). The second map has outputs \((U_g,V_g)/p^2\) before
trace scaling. The first has three scalar lift choices on any
projective point off the coordinate lines. Its cubed first output
is \(U_f^3/p^2\).

These plane maps are proper. In fact a divergent algebraic torus
arc with bounded output would have to expose a multiple torus zero
of a leading edge, as in §3 but now over \(\mathbb C\). Each side
of the 27 has edge polynomial \(1+8y+y^2\) up to a monomial and
the 650 has \(y+8+y^{-1}\), both with simple roots. A vertex
alone has nonzero leading gradient. Curve selection in the
projective graph excludes any boundary over finite targets.
This also proves properness for the dual. In particular there are
no escaping competitors in a small neighbourhood of any finite
plane value.

For \(D=2s^2-3t\) one has
\[
 U_f=2(A-C)(A+4B+C),\quad V_f=2(B-C)(4A+B+C),\quad
 H_f=16tD .
\]
The transverse coroot moment is \(4t\). Take the projective point
\[
                   (A,B,C)=((-1+3i)/2,1,1)
\]
and any lift with \(p=1\). We have \(D=0,\ t\ne0\).
The derivative of \(D\) in \(A\) is nonzero and the derivative
of \(V_f\) in the \(B-C\) direction is nonzero. Thus the critical
curve is smooth, its map has nonradial nonzero tangent, and the
simple plane determinant together with the transverse moment
gives an ordinary ambient fold. Its cubed first output before trace
scaling equals
\[
                         X=-1458-2916i.
\]
On \(V_f=0,\ H_f=0\) there are only the following possibilities.

* With \(B=C=1\), \(D=0\) gives the chosen point and its conjugate.
  The \(t=0\) solution \(A=-1/2\) is real.
* Otherwise set \(A=1,\ B+C=-4\). Then \(t=0\) requires \(BC=4\)
  and returns the real case. The condition \(D=0\) gives \(BC=10\)
  and \(U_f=-90\), so the cube is real.

Thus exactly one projective point gives \(X\), and just one of
its lifts gives the specified output because the three choices
multiply the first output by distinct cube roots of unity. None
gives \(-X\). The dual map has opposite image under inversion with
identical trace scalar, excluding it.

### The 650 exclusion at this value

Here it suffices to exclude \(V_g=H_g=0\) with
\((U_g/p^2)^3=(c_{650}/c_{27})^3 X\). Both scalars are positive
rationals, in fact \(c_{27}=6,\ c_{650}=300\) by the weight
moments. At \(B=C=1\) the determinant equals
\[
       720(A^4+4A^3+4A+1)(A^4+36A^3+76A^2+36A+1).
\]
Its roots have \(A+1/A\) real, by division by \(A^2\) and the
quadratic formula. Hence
\(U_g/p^2=30(A-1/A)(A+8+1/A)\) is real or purely imaginary,
impossible for the required cube.

Otherwise set \(A=1,\ u=B+C,\ v=BC\ne0\). Define
\(P=V_g/(B-C)\), \(Q=H_g\) as polynomials in \(u,v\).
The symmetric combination
\[
                 U_g-V_g/2=-3(u^2+6v)(v-1)(4u+v+1)
\]
equals \(U_g\) whenever \(V_g=0\). For a list
\([a_0,\ldots,a_d]\) write the reciprocal polynomial in \(v\)
of degree \(2d\) having descending coefficients
\(a_0,\ldots,a_d,a_{d-1},\ldots,a_0\). Direct elimination gives
\[
\begin{split}
 \operatorname{Res}_u(P,Q)&=34398535680\,v^2 f_4 f_6 f_{10},\\
 f_4&=[1,-1144,3186],\\
 f_6&=[1,258,-651,884],\\
 f_{10}&=[17,-17194,-78373,-912752,-5453156,17724916].
\end{split}
\]
This finite polynomial identity and the arithmetic checks below
are reproduced in the checker. The product after removing \(v^2\)
is squarefree. At a nonzero root the common \(u\) must be in
\(\mathbb Q(v)\). Indeed a gcd of degree at least two over that
field would make the Sylvester matrix have nullity at least two,
making the derivative of its determinant zero. The leading
coefficient of \(P\) in \(u\) is 4.

Every resulting field \(\mathbb Q(v)\) admits a real embedding.
The quartic has four real roots by reciprocal symmetry and the
signs \(+,-,+\) at \(0,1/10,1\). The sextic and decic are
irreducible modulo 7 and 13 respectively with degrees preserved,
and each changes sign between \(-1\) and zero. Thus \(U_g/p^2\)
lies in a field admitting a real embedding. Its cube cannot be a
nonzero rational multiple of \(X\), which generates \(\mathbb Q(i)\).

### Moving off the wall

At the selected value all other plane critical competitors have
now been excluded. By properness no sequence of other critical
inverses over approaching plane values can escape. The specified
fold is locally one-to-one on the critical curve, so the exclusion
persists on a small complex arc of that curve. Its output direction
varies by the tangent test. Choose a very general nearby point
off every rational line, retaining the nonzero transverse moment
and nonradial tangent. Apply §1 using only the even sign changes.
Any fixed ambient competitor would have to be plane critical
because the specified normal is planar. This proves oddness on
the 27 and evenness on both later entries. Inversion gives the
dual row, since the self-dual 650 has centrally symmetric critical
image.

## 6. The last row and the conclusion

Adjoin the diagram involution and compact conjugation for the
self-dual 650. In the D4 coordinates of the checker the former
negates just \(e_4\) and commutes with the sign changes. It
interchanges the root letters of the effective plane, so its
fixed set there is a single connected axis. After compact
conjugation use \(A=z,\ B=1,\ C=z^{-1},\ z=e^{i\theta}\).
On the target compact conjugation acts by \(h\mapsto-\bar h\).
With \(x=\cos\theta\) the axial log derivative divided by \(2i\)
before trace scaling is \(\sin\theta\,P(x)\), where
\[
 P=8(x+4)(2x+1)(2x+3),\qquad
 xP-(1-x^2)P'=8(2x^2+8x+5)(8x^2+4x-7).
\]
For \(x\le-1/2\) the absolute amplitude is at most 56, below 96
at \(\theta=\pi/2\). On the remaining interval the unique positive
maximum is at \(x=(-1+\sqrt{15})/4,\ \sin\theta>0\).
It is a simple critical point. The two transverse moments on a
D4 coroot and \(\omega_1-\omega_6\) are
\(8(4x+1)(2x^2+8x+5)\) and \(16(4x+1)(2x^2+3)\), both positive
there. The D4 action and diagram symmetry split off these blocks.
This gives a unique compact fixed inverse over a nonzero axial
fold value. Compact conjugation excludes any fixed boundary
orders in §1. The 650 meridian is odd.

Taking the rows in the stated order now gives a triangular sign
matrix with diagonal one over \(\mathbb F_2\). Deleting absent
entries preserves this property. These are generic meridian
signs, even if the special values used to construct the germs
also carry other nonfixed critical points. Since each nonconical
divisor has a general point away from the root hyperplanes and the
other distinct branch divisors, the meridians may all be taken in
the common ordered base open.

## Reproduction and scope

From the borel directory run the [exact checker](tools/check_e6_all_sign_audit.py).

~~~sh
python -B tools/check_e6_all_sign_audit.py
~~~

It reconstructs the two D5 reflections and the signed D4
differences, checks the D5 pin alternant and the competing leading
forms, computes characters by Demazure operators, and verifies
the wall resultant and the compact transverse derivatives.
The bounded character controls include the triangle and balanced
jets at \(d=2,3\), all balanced height-four ties and one genuine
higher tie. The uniform statements use the proofs above. The
calculation uses no rank cutoff for the sign conclusion. No
literature priority inference or external mathematical review
is part of this audit.

To apply this audit to a full classification, combine the sign
rows with a separate proof of alternating containment on each
effective inverse set. Goursat then gives independent symmetric
packet actions. The central action is determined by the separate
lift and total arguments.
