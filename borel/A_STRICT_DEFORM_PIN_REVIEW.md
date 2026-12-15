# Independent review of the weak and exact angular bounds for pins

These are project deductions in the real strict type A comparison.
I checked [the single-pin proof](A_STRICT_CHANGE_PIN.md), the
[scale estimate](A_STRICT_CHANGE_SCALE.md) and the
[equal-scale proof](A_STRICT_CHANGE_EQUAL.md) independently, including
the use of the [pair identities](A_STRICT_CHANGE_PAIR.md). I find
the conclusions supported in their stated range. For the last
low degree I give a second proof using elementary frequency
and coefficient tests. In particular the proof at \(p=C\)
can end without applying the smooth-quadric exclusion.

Use \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\) in the
[adjusted chart](A_STRICT_CONTACT_ADJUSTED.md). Use independent
letter variables, extending by common translation. Here \(p\)
is the largest pin order, \(C\) the largest angular order at
fixed radial parameter, \(B\) the least displacement exponent
giving bounded gradient, and \(\gamma\) the central scalar order.
The conclusion reviewed is \(p\le C\), with equality impossible
for \(p\ge\rho\). It leaves \(\rho\le p<C\) to other arguments.

## 1. The plane when \(p>C\)

The angular residue space \(U\) has dimension \(n-3\) in
the sum-zero space and is perpendicular to \(\lambda\) by
symmetry of the adjusted Hessian equations. If \(p>C\), the
maximal pin root \(\alpha\) also annihilates \(U\) by taking
angular derivatives of the ratio. These two vectors therefore
span \(U^\perp\). Another independent maximal root would express
\(\lambda\) on four slots, impossible since at least \(n-1\)
are active. The leading Hessian kills \(U\) and the generic
normal \(v\) outside \(U\). Its symmetry and reality give
a nonzero multiple of \(\lambda\lambda^t\) and nonzero trace.
There is only one drift term at order \(-p\), and its root
pairing is nonzero. Thus \(-\nu J=p\).

At \(B\ge p\), the residue of
\(\epsilon^{-B}(g(\epsilon^B X)-g(0))\) has degree \(d\ge2\)
and depends only on \(U^\perp\), since each fixed-radial
angular derivation at order \(C_i\) gains \(B-C_i>0\)
in the spatial derivative of the gradient. If \(B>p\),
the polynomial is harmonic with zero quadratic part.
If \(B=p\), let \(x\) be orthonormal distance from the translated
wall and \(y\) the other coordinate. The equation says \(xF\)
is harmonic. Its top part is odd in \(x\), so \(F_d\) has
a nonzero pure \(y^d\) coefficient. A quadratic \(F\)
would have nonsingular Hessian since the two pure coefficients
satisfy \(3F_{xx}+F_{yy}=0\). Thus \(d\ge3\) in both ranges.

* For \(\gamma\ge B\) the initial numerator has top part
  proportional to \(F_d\) above the pin or \(xF_d\) at it,
  with \(x\) homogeneous in this top term. The
  [row grades](A_STRICT_CONTACT_STATIONARY.md) give at most
  two monomials after fixing all exponents but two. Two active
  nonpin slots project to nonzero multiples of the \(y\)-axis.
  A pure \(y^d\) gives \(d+1\) monomials there, using a pin slot
  once for the factor \(x\) at the pin scale. In the absence of
  \(y^d\) above the pin, harmonicity forces \(xy^{d-1}\),
  giving \(d\) monomials after fixing one pin exponent.
* For \(\gamma<B,\ B>p\), \(E=U^\perp\) is a plane containing
  \(\lambda\) and perpendicular to \(w\). This is precisely the
  zero-variation-order case of [the binary harmonic bound](A_STRICT_CONTACT_BINARY.md)
  and [the binary cubic exclusion](A_STRICT_ALTERNATE_BINARY.md).
  In particular the required strict bound \(B>p+0\) holds.
* For \(\gamma<B=p\), the one-letter bound (5) of the latter
  note supplies two crossing active nonpin slots. Otherwise all
  such slots would lie in one limiting residue class of size
  at least \(n-3\), forcing \(d\le2\). Indeed every one has
  a pure term of degree \(d\). At a sufficiently small positive
  displacement exponent \(b_0\) this term of order
  \((1-d)p+d b_0<0\) precedes all smaller degrees by the
  scale-\(p\) bounds. Now the first or second line of the pair
  test gives \(R R_{yy}=R_y^2\) for \(R=F_{yy}-a\) with
  constant \(a\). The leading coefficient comparison in \(y\)
  is impossible for degree \(d-2>0\).

Thus the four-cycle orientation analysis in the single-pin
proof is optional. I also checked its cost comparison. For a low
other diagonal of cost \(u\) the two triangle costs have sum
strictly greater than \(D+2u\) because one crosses and the other
has two positive incident reference orders, one at least \(u\)
if all-low. With both diagonals crossing, the available low edges
form a matching. All pair costs are positive since the two nonpin
slots do not meet the maximal pin pair and the other diagonal
crosses. The multiset of any two different nonreverse four-cycles
splits into two triangles and a pair. This excludes a second
quadrilateral at or below the threshold. The threshold reference
pair coefficient must be retained, as in equation (4) there.

For the additional scale estimate, \(h=-\nu J>\rho\) forces
rank one since the leading Hessian also kills \(\bar e\)
independent of \(U\). Therefore \(h\le p\) in that case.
If \(B>\max(C,p,\rho)\), the same gain for angular
derivatives gives an ordinary harmonic plane, with \(w\in U\)
because of the positive radial loss. For \(\gamma\ge B\) its
top part again obeys the row grades. On a nonparallel pair
two consecutive coefficients cannot vanish, by the nonreal
ratio in the real part of a complex power. Thus \(d\le4\).
In degree four the only support is \(1,3\), giving perpendicular
lines and equal initial grades. In degree three a slot with a
pure cube would be perpendicular to every other nonzero slot,
contradicting the zero sum. Without a pure cube the nonzero
slots lie on at most three lines, with equal initial grades
by every nonparallel pair. In either degree two parallel
slots and a third nonparallel one exist. Splitting the
exponent \(d-1\) between the two parallel slots gives a
forbidden grade multiset. This verifies the use of \(B=C\)
at \(p=C\ge\rho\).

## 2. The angular hypersurface at \(p=C\)

Here I follow the notation \(F,H,L,K,S,P,R,L'\) of the
[equal-scale proof](A_STRICT_CHANGE_EQUAL.md). The fixed-radial
flows of orders \(C_i\) multiplied by \(\epsilon^{C-C_i}\)
preserve the valuation. Hence their formal displacement at
scale \(C\), with common translation, has rank \(n-2\).
The leading equations \(L=0,\ \nabla F=\lambda\) hold on its
closure \(S\). On any affine pin wall the gradient annihilates
the root, so \(S\) is a proper hypersurface in \(K\). Its
irreducible equation \(P\) restricts to a nonzero constant on
each affine pin wall inside \(K\), by working over the algebraic
closure. Thus \(P_{\rm top}\) is divisible on \(K\) by every
linear wall equation. Each component of \(\nabla F-\lambda\)
vanishes on \(S\), so its restriction to \(K\) is divisible
by \(P\). At the highest degree this gives \(\nabla H=0\)
on \(K\cap\{x_a=x_b\}\), including a component whose highest
degree drops on restriction. Euler's identity gives \(H=0\)
there as well.

The product \(\Omega H\) by the pin Vandermondes is harmonic
by the top radial equation. Along a single pin wall \(H\)
cannot vanish identically, since the harmonic product would
have that real factor twice. Translation invariance then gives
\(R=H|_{x_a=x_b=0}\ne0\) with \((L')^2\mid R\).
If the Hessian rank is at most one at the center, this bound
holds throughout the generic angular family by transport of
the same order bounds on minors. The top Hessian thus has
rank at most one along \(K\cap\{x_a=x_b\}\). At a general
real point of this subspace the other pin terms vanish by
\(\nabla H=0\), and the remaining weighted trace on a nonzero
rank-one real symmetric matrix cannot vanish. This gives
\((L')^3\mid R\) as asserted.

For \(\gamma\ge C\), the derivative in slot \(a\) of \(\Omega H\)
at \(x_a=x_b=0\) is a nonzero product of \(R\) and other
wall factors. A minimal exterior coefficient on two active
remaining slots is divisible by a squared binary sum and
still obeys the two-monomial bound. This is impossible at a
nonzero ratio root. For \(\gamma<C\), differentiation on
a disjoint pin \(ij\) gives
\(\partial_i^2\partial_j^2((x_i-x_j)R)=0\). The binary
coefficient of minimal exterior degree would have at most
four terms, and would be divisible by the squares of the
binary form and of its transposition. These are inherited
from relatively prime full linear forms because another
nonzero coefficient remains. The binary ratios have the same
sign, even if equal. Four roots counted with multiplicity on
one open half-axis require at least five terms. With a zero
letter each exponent would be at least two. Thus disjoint
maximal pins cannot occur.

## 3. Pair and triple checks at \(p=C,\ \gamma<C\)

For the evaluation matrix \(B\) of logarithmic column
derivatives, write \(P_{ij}=B_{ij}B_{ji}\). At generic
independent shifts the numerator of each \(B_{ij}\) in
Cramer's rule is independent of \(x_i\). Thus
\(\partial_{ij}\log P_{ij}=2P_{ij}\) when the product is
nonzero. Equivalently \(P_{ij}P_{ij,ij}-P_{ij,i}P_{ij,j}
=2P_{ij}^3\), including the zero case. At a crossing,
the right side starts strictly later than twice the comparison
order \(\delta=C-\gamma>0\). At a strictly positive low pair,
subtract the denominator identity and take the initial term
of the logarithmic difference. This gives \(H_{iijj}=0\).
For crossings it gives
\(\mathcal M_{ij}(H_{ij})=0\) in degree \(d\ge3\), with
\(\mathcal M_{ij}(Q)=Q Q_{ij}-Q_iQ_j\).
Taking the highest degree removes any threshold constant.

For a triangle \(i,j,k\) with all reference orders positive,
two crossings \(ik,jk\) and \(H_{ijk}\ne0\), the opposite
orientations have product of order strictly above \(2\delta\)
and sum of order exactly \(\delta\). This forces a unique
orientation of order \(\delta\). For a crossing arrow \(v\to w\)
in this orientation, its log derivative in the third slot
is minus the reverse triangle divided by \(P_{vw}\), hence
has positive order. For the reverse arrow the mixed log
derivative in \(w\) and the third slot equals the corresponding
pair product, again of positive order. This proves (7) of
the equal-scale proof. It also proves (7) on **any** such
triple, including one slot of a maximal pin whose partner is
absent, provided no pair of the triple has order zero.

The omitted-letter argument survives specialization. If \(R\)
is divisible by \(x_h^m\) with omitted \(h\), invariance under
\(w\) after subtracting \(w_a\mathbf1\) forces \(w_h=w_a\).
Two other active letters with different growth from \(a\)
exist by \(\lambda(w)=0\). For the resulting triangle, the
coefficient at \(x_h^{2m-2}\) in one of the equations (7)
would give zero mixed logarithmic derivative of
\(\partial_i R_*\) or \(\partial_j R_*\) in the active pair,
where \(R_*\) is the coefficient at \(x_h^m\). Each such
derivative has a pole in its log differential along \(L'=0\)
since \(R_*\) contains \((L')^2\). In particular the mixed
log derivative has a nonzero double pole there.

For the pure-power step, choosing a minimal support before
extracting the binary term ensures **every** surviving term
uses both selected variables. At minimal exterior degree the
low identity permits just the two boundary mixed powers and
the crossing identity at most one mixed power. Hence some
pure power occurs. Connectivity of the crossing graph
propagates all pure powers, since a nonzero binary with one
pure term needs two more terms and at most one can be mixed.
The graph is connected by the same one-letter estimate as
in §1, excluding one large low clique when \(d\ge3\).

For degree \(d\ge4\), reducing to three active slots is now
justified. The common factor \((x+y+z)^2\) forces all mixed
Hessian entries equal on the plane. Without a three-variable
term the two crossing entries must be multiples of \(z^{d-2}\),
impossible for the third entry on that plane. With such a
term, the two log identities on each of two mixed derivatives
fix its distinguished exponent. Up to orientation this leaves
exactly the three terms \(x^a z^{d-a},\ y^{d-c}z^c,\ x^a y^b z^c\)
involving \(z\) and another variable. The plane tests at
\(x=0\) and \(y=0\) force \(a=b=1\). At \(z=0\) a crossing
third pair is impossible since its sole mixed term has nonzero
mixed derivative. For a low pair the two boundary terms give
\(u+(-1)^d v=0\) on the pure coefficients. Differentiating
the two crossing binaries at their double roots instead gives
\(v/u=2(d-1)/(d-2)\), a contradiction.

## 4. A second exclusion for the last cubic

For \(d\le3\) the Hessian rank at the center cannot be at
most one by \((L')^3\mid R\) and the crossing test on a cubic
pure power of \(L'\). Thus it is two, since the angular
space is killed. Then \(v\in U\), and \(S\) cannot be linear.
Otherwise its direction in \(K\) would coincide with that of
an affine pin wall, which would give \(\alpha(v)=0\).
The gradient vanishes tangentially to \(K\) on \(S\), and
\(F|_S=0\) by the family through the origin. Thus
\(P^2\mid F|_K\). Since \(\deg P\ge2\), this implies \(L\mid F\).
A quadratic cannot occur, as then the nonconstant linear
factor of \(F/L\) minus its value one at the origin would
vanish on \(S\). The same conclusion for degree two follows
from the affine reflection of \(L\).

We give a purely cubic argument for \(d=3\). It starts
before the implicit lifts of the equal-scale proof.

### The shape and the graph

The top cubic \(H\) is divisible by \(L\) and is invariant
under the linear reflections at maximal pins. A maximal
three-letter cluster is impossible, since the orbit of \(L\)
would give six distinct linear factors. They are pairwise
nonproportional since an active letter outside that cluster
is fixed. By absence of disjoint pins, \(ab\) is therefore
the only maximal pin. Put
\[
 t=(\lambda_a+\lambda_b)/2,\qquad
 u=(\lambda_a-\lambda_b)/2,\qquad
 Y=t(x_a+x_b)+\sum_{i\ne a,b}\lambda_i x_i .
\]
Factoring the reflected pair gives
\[
          H=(Y^2-u^2(x_a-x_b)^2)M,\qquad M_a=M_b=r,            \tag{8}
\]
where \(M\) is linear and subscripts denote coefficients.
Common translation and growth kill \(M\), since they kill
both \(H\) and the displayed quadratic. The latter uses
\(w_a=w_b,\ \lambda(w)=0\).

For the active remaining slots put \(\theta_i=M_i/\lambda_i\).
All are nonzero by the pure powers. On a crossing pair
\(i,j\), \(H_{iij}H_{ijj}=0\) gives
\[
        \theta_i=-2\theta_j \quad\text{or}\quad
        \theta_j=-2\theta_i .                              \tag{9}
\]
For each \(j\) there is at most one crossing neighbor \(i\)
with \(\theta_i=-2\theta_j\). Indeed for two of them \(i,k\),
\(H_{iij},H_{kkj},H_{ikj}\) are all nonzero, whereas (7)
of the equal-scale proof forces
\(\mathcal M_{ik}(H_{ij})=0\) or
\(\mathcal M_{ik}(H_{kj})=0\). This is impossible on
the two linear polynomials.

There are precisely two low cliques on the active remaining
slots. Three would give three pairwise crossings, impossible
by the sign reversal in (9), and there is at least one
crossing. One clique is a singleton. Otherwise fix \(i\) in
one and choose \(j\) in the other with
\(\theta_i=-2\theta_j\), possible by the neighbor bound.
For any further \(k\) in the clique of \(i\) the same bound
at \(j\) gives \(\theta_k=-\theta_j/2\). A further vertex of
the clique of \(j\) must have value \(\theta_j\) by (9)
against both \(i,k\), contradicting the neighbor bound at \(k\).

Write \(j\) for the singleton and \(I\) for the large clique.
Then \(|I|\ge n-4\). For \(i\in I\) the one-letter estimate
gives \(3\le n-m_i-1\), with \(m_i\) the size of its entire
limiting residue cluster including itself. Thus \(|I|=m_i=n-4\)
and there is an omitted letter \(h\) outside the pin.
In particular every pair between \(I\) and \(a,b\) is
crossing. Also \(|I|\ge3\).

### The sharp one-letter bound

At the small displacement used for that estimate, the initial
numerator in slot \(i\in I\) has degree \(n-2\). Its denominator
has degree \(m_i-1=n-5\) and the initial scalar has degree
three. Write the unshifted numerator in that slot as
\(\sum_\ell A_\ell z^{N_\ell}\), where \(z\) multiplies
letter \(i\), the \(N_\ell\) are the shifted Weyl exponents
made integral by a common translation, and \(A_\ell\) are
the amplitudes at \(s_i\). At least \(n-1\) amplitudes
have minimal order, by the Vandermonde moment bound in the
[one-letter proof](A_STRICT_ALTERNATE_BINARY.md), §3.
Every ratio \(s_k/s_i,\ k\ne i\), is a root by column repetition.

There is a root of nonzero order because growth is nonconstant.
Therefore exactly one amplitude lies above the minimum and
it is at an extreme exponent. It must be nonzero, since
otherwise the remaining equal-order terms would have a
unique lowest term at such a root. At any root of nonzero
order just the suppressed extreme and the adjacent exponent
can tie. Thus all such roots have the same order, and after
scaling to units their initial equation is a binomial with
simple nonzero roots. Two distinct such roots cannot have
ratio tending to one. This last point follows also by
subtracting the two rescaled equations and dividing by the
difference of the arguments. We do **not** need uniqueness
of a nonunit root, which can fail for exponent gaps above one.

In particular both pin slots \(a,b\) have the growth of \(I\),
since their letters are distinct and their ratio tends to one.
Only \(j,h\) remain, so \(\lambda(w)=0\) forces \(j\) to have
that growth as well. The omitted \(h\) alone has different
growth. Since \(M(\mathbf1)=M(w)=0\), this gives \(M_h=0\).

### Final coefficients

Multiply \(H\) by a common nonzero scalar so \(\theta_j=1\).
At least two distinct slots \(i,k\) of \(I\) have
\(\theta_i=\theta_k=-1/2\), by the neighbor bound at \(j\).
By (8),
\[
   H_{iia}=2\lambda_i^2(r-t),\quad
   H_{kka}=2\lambda_k^2(r-t),\quad
   H_{ika}=2\lambda_i\lambda_k(r-t).
\]
Thus \(r=t\), by (7) on \(i,k,a\) as in §3. If an exceptional
slot \(s\in I\) has \(\theta_s=-2\), the crossing pair \(sa\)
requires
\[
       0=H_{saa}H_{ssa}
          =(4u^2\lambda_s)(-6t\lambda_s^2).
\]
Hence \(t=0\). But then the sums of coefficients of \(M\)
and \(Y\) give \(\lambda_s=\lambda_j\), impossible. Thus
all \(i\in I\) have \(\theta_i=-1/2\) and these same sums give
\(\lambda_j=-2t\).

Finally apply \(\Delta+2(\partial_a-\partial_b)/(x_a-x_b)\)
to (8). This gives
\[
     (2\|Y\|^2-12u^2)M+4\langle Y,M\rangle Y=0 .
\]
The linear forms are independent by their ratios on \(j,I\).
Thus \(\langle Y,M\rangle=0\) forces
\(\sum_{i\in I}\lambda_i^2=12t^2\). Substitution into
\(\|Y\|^2=6u^2\) gives \(u^2=3t^2\), impossible for the
rational entries \(t,u\) with \(u\ne0\). This closes the
second proof.

The [independent controls](tools/check_a_strict_deform_review.py)
test the orientation and cubic identities, the small crossing
graphs and the nonunit-root warning. The bounds on valuations,
dimension and orders in this review are mathematical deductions,
not consequences of the finite checks.
