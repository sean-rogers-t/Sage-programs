# Independent review of the adjusted radial and angular tests

Scope. I checked [the strict adjusted chart](A_STRICT_CONTACT_ADJUSTED.md),
[the tied quadric](A_STRICT_CONTACT_QUADRIC.md),
[the stationary-divisor proof](A_STRICT_CONTACT_STATIONARY.md)
and [the binary bound](A_STRICT_CONTACT_BINARY.md) against their
common real marked-family hypotheses. All four are project
deductions. I find the stated strict and tied exclusions and
the binary degree bound valid. The binary degree bound alone
does **not** exclude the competing moving curve.

In particular the hypotheses here include \(n\ge5,\ c>1,\ j=0,\)
\(\lambda(w)=0\), strict leading weight, and \(p<\rho=c-1\).
The distinct letters of \(\lambda\) may include one zero.
The argument needs the actual surviving conormal and the definite
second fundamental form of the first angular target. It is not a
statement about arbitrary polynomial gradients or complex series.
I use the radial Weyl equation and the marked-family and alternant
lemmas cited in the four notes. The review below checks how they
are used, with separate algebraic tests of the decisive exclusions.

## 1. Recovering the orders and the small Hessian

Write \(U=\langle\bar u_i\rangle\) for the residue angular span
in the traceless space \(V\), \(\dim V=n-1\). The full normalized
angular basis satisfies \(D_i\log s=\epsilon^{C_i}u_i\). In the
saturated source image basis \((u_i,e)\) the joint columns are
angular diagonal with last column
\((\epsilon a_i,\epsilon^{1+\rho})^t\).
The inverse thus has angular diagonal \(\epsilon^{-C_i}\)
and last column \((-\epsilon^{-C_i-\rho}a_i,\epsilon^{-1-\rho})^t\).
The angular projection of every maximum-pole residue must
vanish by \(j=0\) and angular injectivity modulo \(\lambda\).
Each of the angular orders \(C_i\) is strictly smaller than
\(1+\rho\), as is \(\rho+q\), where
\(q=\max_i(C_i-\nu a_i)\). Therefore \(c=1+\rho\). Since
\(\rho>0\) and \(w\ne0\), some \(a_i\) is a unit, giving
\(0\le q<1\). Dropping the radial factor \(\epsilon\)
changes only the bottom-right inverse entry. This gives
\(\beta=\max(C,\rho+q)\), \(C=\max_i C_i\).

There is a useful check common to **all three comparisons**
of \(C\) with \(\rho+q\). Let \(J=D^2g(0)\) and \(h=-\nu J\).
The integral derivation
\[
 D_*=\epsilon^q\dot{\ }-\sum_i\epsilon^{q-C_i}a_iD_i
\]
changes the source logarithm by \(\epsilon^{\rho+q}e\).
On the normalized target its explicit scalar derivative is
\(A\epsilon^qG(0)\), whereas it differentiates
\(G(0)=\lambda+\epsilon Y+O(\epsilon^2)\) to order at least
one. Hence
\[
 Je=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
 Ju_i=O(\epsilon^{1-C_i}).
\]
In particular \(h\ge\rho\), \(U\) lies in the kernel of
\(J_*=\operatorname{res}(\epsilon^h J)\) and \(\lambda\perp U\)
by symmetry. The radial equation bounds \(\operatorname{tr}J\)
by order \(-p\) since \(G(0)\) and \(g(0)\) are bounded. Thus
\(J_*\ne0\) is a real symmetric trace-zero matrix with rank
at most two. It has rank exactly two. If \(h>\rho\) it also
kills \(\bar e\notin U\), a contradiction. This proves
\[
 h=\rho,\qquad \ker J_*=U,\qquad v\in U,\qquad
 J_*\bar e=-A\lambda .
\]
In particular the rank-two calculation does not require a
prior bound on any derivative of order three or higher.

## 2. Moving the center without changing the slow span

For a fixed angular displacement scale \(C\) put
\(T=\langle\bar u_i:C_i<C\rangle\), \(E=T^\perp\),
\(W=E\cap K,\ K=\lambda^\perp\), and let \(l\) be the
multiplicity of \(C\). The projection to \(T\) of the normalized
slow columns has a unit maximal minor. Solving to keep the
log point in the fixed affine \(E\) thus adds coefficients
of orders at least \(C-C_i\) on slow columns to each
order-\(C\) velocity. These powers are strictly positive, so
the first angular target differentials retain rank \(l\) on
the fixed-radial motion. Its displacement divided by
\(\epsilon^C\) has the same rank. With \(D_*\) also moving
at scale \(C=\rho+q\), the joint displacement has rank
\(l+1\), because \(\bar e\) is independent modulo \(U\).

For clarity, apply the *initial* slow derivation to the new
log point minus the old one at fixed formal flow parameters.
The result is \(O(\epsilon^C)\). In the basis at the new point,
the transported derivation has integral coordinates, including
on \(D_*\) if used. Indeed if \(r=\epsilon'/\epsilon\) then
\(D_i\log r=O(\epsilon^q)\), also when \(q=0\) since \(r\)
is a unit. This absorbs the division by \((\epsilon')^q\)
in writing its radial part. After subtraction the angular
coordinates are integral by the invertible integral angular
frame. The old velocity has order \(C_i<C\), so independence
of the normalized columns forces its residue after division
by \(\epsilon^{C_i}\) to lie in the new slow span. Equality
follows by dimension. This avoids assuming the moving
orthogonal complements are fixed a priori.

For the fixed-radial angular family, pair the gradient Hessian
in slow and fast directions. The slow target derivatives carry
an extra factor \(\epsilon^{C-C_i}\) after comparison. Thus the
moving projected targets vary in a translate of \(W\) with
rank \(l\). If a fixed \(0\ne b\in W\) were killed by every
normal, then at a general point with \(v'_W\ne0\) this \(b\)
would be a tangent vector to that rank \(l\) image. Differentiating
\(v'\cdot b=0\) in the corresponding tangent direction contradicts
definite curvature. If \(v'_W\) vanished identically, differentiating
it along any nonzero tangent gives the same contradiction.
This also handles a direction initially known only over a complex
field, by taking real and imaginary parts in the real family.

## 3. The leading potential and the two normal equations

At the common fastest scale \(b=\beta\), the preceding
Hessian check bounds the first variation order \(a\le b-\rho<1\).
The proof of harmonicity scales the scalar equation by
\(\epsilon^{b-a}\). The drift is then of order at least
\(b-p-a+\min(0,a)>0\), including negative \(a\).
A slower angular derivative gives the extra positive factor
\(\epsilon^{b-C_i}\), so the potential \(H\), after removal
of constant and linear terms, is independent of those directions.

* If \(C>\rho+q\), differentiation by \(\epsilon^{-q}D_*\)
  loses at most \(q\). In the identity for \(\partial_e G_C\)
  every spatially nonconstant term on the right gains
  \(C-\rho-q>0\) relative to \(a\). An earlier order
  \(a<C-\rho\) would therefore give a harmonic polynomial
  on \(E\cap\bar e^\perp\) with vanishing gradient along a
  rank \(l\) family in dimension \(l+1\).
* If \(C=\rho+q\), the joint motion changes the normalization
  by \(r^{-A}\), whose difference from one has order at least
  \(q\). An earlier order \(a<q\) gives the same contradiction
  in dimension \(l+2\) along a rank \(l+1\) family.
* If \(C<\rho+q\), all angular directions disappear from \(H\),
  and the \(D_*\) motion projects nontrivially to \(U^\perp\).
  An earlier order would force the gradient of a nonconstant
  binary harmonic potential to vanish along a curve.

In each case the gradient-zero family is through the origin,
so its irreducible equation would occur twice in the potential.
Real harmonic squarefreeness excludes this. Thus \(a=b-\rho\).
For the first strict inequality the stronger identity is
\(H''(X)\bar e=-A\lambda\) at every \(X\). If \(\lambda(\bar e)\ne0\),
adding \(A(\lambda X)^2/(2\lambda(\bar e))\) gives a nonzero
potential independent of \(\bar e\), stationary on the projected
family. In degree greater than two its top part is harmonic and
inherits the repeated top factor. In degree two it is a square
up to scale, with nonzero direction in \(E\cap\bar e^\perp\).
The projection to \(W\) of this direction cannot vanish, and
the conormal kills it, contrary to §2. For \(\lambda(\bar e)=0\)
project the rank \(l\) family to \(W\cap\bar e^\perp\), where
it is dominant. Independence along \(\bar e\) on \(K\)
gives \(L=\lambda(X)\mid H\). The two normal coordinates along
\(\lambda,\bar e\) have a constant nonzero mixed Hessian
coefficient and zero second derivative along \(\bar e\).
The two-variable argument of [the fold calculation](A_STRICT_ALTERNATE_FOLD.md)
uses the positive remaining order \(1-(C-\rho)\) and fixed
radial parameter. It never needs \(1-C>0\) after this substitution.
It forces degree at least four, excluded by the alternant tests.

In the tied case with \(\lambda(\bar e)=0\), the joint family
fills \(W\) and has gradient along \(\lambda\) there. Again
\(L\mid H\). The same alternant tests give degree at most three.
Harmonicity and \(H''(0)\bar e=-A\lambda\) then force
\(H=xQ(Z)+b_3 x^3\), \(Q(0)=0,\ dQ(0)\ne0\), with \(x\)
the unit coordinate in direction \(\lambda\). The center
change is important. At another point of the joint motion
the original scaled variation, after subtracting its value
there, becomes
\[
 \bar r^{\,A-q}\big(\nabla H(Z_*+\bar r^C X)-\nabla H(Z_*)\big).
\]
Thus the new quadric is the translated, rescaled level
\(Q(Z_*+\bar r^C Z)=Q(Z_*)\), even for \(q=0\).
The displacement dominates \(W\) and a quadratic has at most
one critical value. The rank of the quadratic part is
unchanged and the level can be taken smooth. This really is a
generic condition on the original algebraic data, as failure
identically would persist under the formal substitution too.

For the angular motion on this level take the polynomial
transversal \(b_0\) with \(dQ b_0=1\), and normal coordinates
\(x,\xi\) as in the quadric proof. The lifted section is found
over the affine level by the constant inverse of
\(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
At a fixed level parameter the actual normal coordinates
differ by \(O(\epsilon^{1-q})\). Both normal derivatives
vanish identically along the reduced section, so their
derivatives along the level vanish there too. This makes
the error in a tangent derivative \(o(\epsilon^{1-q})\).
Any earlier nonzero tangent coefficient would survive the
dominant formal angular family. The resulting polynomial
critical value \(B\) therefore gives
\[
 \bar Y'=\operatorname{pr}_T\bar Y+\nabla B+t\nabla Q,\qquad
 v'_W\in T_ZS,\qquad
 (B''+tQ'')|_{T_ZS}\ v'_W=0.
\]
The last assertion is a kernel of the symmetric bilinear
form restricted in **both** arguments. It follows by differentiating
the target and using both conormal equations. There is no
claim that \((B''+tQ'')v'_W=0\) in the ambient space.

With \(Q=\frac12 Z^t M Z+c_0^tZ\), the bordered determinant's
leading coefficient is
\[
 -2\det(M)Q-c_0^t\operatorname{adj}(M)c_0.
\]
On the smooth level this is a nonzero constant if \(M\)
is invertible or if its kernel has dimension one and is
not killed by \(c_0\). Otherwise a constant translation
direction gives the polynomial fixed-slope chamber argument.
In the nonzero case the degree at most \(l\) of \(t\)
bounds the number of divisors over infinity by \(l\) if
the chosen compactification has one divisor at infinity.
This holds for the solved affine-space model in corank one
and the projective quadric of dimension \(l\ge2\) in full rank.
The marked letters really are in this same extension by
rational normal recovery at the generic marked point.
The fixed product first makes the common translation integral
and then makes each such letter a unit. Their divisor group
modulo constants has rank at most \(l-1\), because a subgroup
of full rank on the boundary support would contain a nonzero
effective principal divisor. This contradicts target rank \(l\).
For a full-rank conic \(l=1\) there are two points at infinity
and the bound does not apply. Here \(t\) is rational and the
[top differential obstruction](A_STRICT_ALTERNATE.md) applies
to the moving rational curve through the generic marked point.

## 4. Tied motion with \(\lambda(\bar e)\ne0\)

Use \(x,Z\) as above. In the plane complementary to \(U\)
the Hessian is a nonzero trace-zero symmetric matrix.
Its inverse is proportional to itself, and it takes \(\bar e\)
to \(-A\lambda\). Thus its \(xx\)-entry is nonzero by the
pairing assumption. In particular \(H_{ZZ}(0)\) has rank one.

The joint image lies in the common zeros of the \(Z\)-partials.
One such partial has nonzero \(Z\)-gradient at the origin,
so the rank \(l+1\) family in dimension \(l+2\) has irreducible
hypersurface closure with equation \(G\) smooth at zero and
\(d_ZG(0)\ne0\). The angular subfamily fills the component
\(G_0\) of \(G(0,Z)\) through zero. It is a double factor of
\(H(0,Z)\ne0\). If \(G_0\) were linear its constant normal
would span the image of \(H_{ZZ}(0,Z)\) along its general point,
contradicting §2 by the actual conormal. Therefore \(d=\deg H\ge4\)
and \(2\le e=\deg G\le d-1\).

For the remaining cycle or highest nilpotent forms \(F=H_d\),
the linear-factor obstruction gives \(L\nmid F\). Then
\(R=G_e\) divides every derivative of \(F\) along \(\ker L\),
and \(L\nmid R\) as otherwise \(F|_{L=0}\) would be identically
zero by homogeneity. In particular \(\deg_ZG=e\). On each
irreducible factor \(U_0\) of \(R\), Euler's identity shows
that the **ambient** differential of \(F/L^d\) vanishes away
from \(L=0\). In characteristic zero the restriction is a
constant \(b\), and the vanishing of the full differential
gives \(U_0^2\mid F-bL^d\). Here \(b\ne0\) since otherwise
a repeated factor together with its conjugate would contradict
real harmonic squarefreeness.

When \(e=2\) or \(d=4\), the prime \(Z\)-degree \(e\in\{2,3\}\)
and primitivity show geometric irreducibility in \(Z\) over
the field in \(x\). Indeed a nontrivial splitting must be into
linear factors by transitivity. Normalizing each at a place
over \(x=0\) by its least coefficient order leaves a product
of nonzero affine linear forms or constants after reduction.
This is incompatible with \(G_0\). Hence there is a single
critical value \(h(x)\) on \(G\), rational in \(x\), and
\(G^2\mid H-h\) over that field. One can even take \(h\)
polynomial. If \(h=N/D\) in lowest terms, Gauss' lemma gives
\(G^2\mid DH-N\) before localization. At any root of \(D\)
the left side has positive \(Z\)-degree because a degree-\(e\)
pure \(Z\)-coefficient of \(G\) is constant nonzero. It cannot
divide a nonzero constant there. Thus \(D\) is constant and
\(\deg h\le d\) by \(x\nmid R\). This proves \(2e\le d\) and
\(R^2\mid F-bL^d\) with one nonzero \(b\) in these cases.

### Cycle support

I checked the use of the pinned gap conditions separately.
On any chosen cycle and exact support of size at least three,
every pair gap is fixed. For a low pair the gap follows
modulo \(d\) by taking the difference of its two crossing
gaps to a third selected letter. Only two-letter supports
on low pairs can reverse. In particular the squarefree
coefficient on an occurring cycle cannot cancel.

In degrees \(d\ge5\), an active pair \(i,j\) with an active
third vertex \(k\) impossible as successor of either on any
cycle has \(F_{z_k}|_{ij}=0\). Differentiating
\(U_0^2\mid F-bL^d\) in this direction shows each \(U_0|_{ij}\)
is a nonzero scalar times a power of \(z_i+z_j\).
Consequently \(R_{ij}\) is a multiple of \((z_i+z_j)^e\).
Taking differences with \(F_{z_k}\) shows both derivatives
of \(F_{ij}\) are divisible by that power. This gives
multiplicity \(e+1\), upgraded to four for \(e=2\) by the
stronger square relation above. The Vandermonde matrix on
at most four distinct exponents is nonsingular at \(-1\).
Thus \(F_{ij}=0\).

Such pairs cover all active pure terms and all active low
pairs. For \(d\ge6\) a nonneighbor of both endpoints can be
chosen active. For \(d=5\) the only delicate cycle is
\(h,1,2,3,4\) with \(h\) omitted. Use \((1,2;4)\) and
\((3,4;1)\). For the middle pair \(2,3\) if low, \(1\to2\)
is crossing, so \(1\) can follow neither \(2\) nor \(3\).
On any remaining crossing pair there is just one possible
mixed term. Its tangent derivative has only one simple
non-axis factor, whereas the divisor \(R_{ij}\) of degree
at least two avoids both axes by the vanished pure terms.
All pair terms disappear. After setting the omitted letter
to zero the restriction is still nonzero by translation
invariance. A minimal active support thus has at least three
vertices. Its single monomial \(M\) cannot have
\(M-bL^d\) with a repeated factor. Neither a coordinate nor
\(L\) divides this difference. Away from them the singular
locus has \(z_i/L=\deg_{z_i}M/d\) for each selected index,
of codimension at least two.

For \(d=4\), normalize to \(F=P^2-L^4\) over the algebraic
closure. Write pure quadratic entries \(a_i\) and cross
entries \(2p_{ij}\) in \(P\). In an active cycle choose two
opposite crossing edges \(1\to2,3\to4\). The opposite pairs
and missing reversed terms force
\[
 a_1=a_3=a,\quad a_2=a_4=b,\quad
 p_{13}=1/a,\quad p_{24}=p_{12}=p_{34}=1/b .
\]
The missing triples doubled at \(2,3\) on \(1,2,3\) and
at \(3\) on \(2,3,4\) give respectively
\(b/a+2p_{23}/b=a/b+2p_{23}/a=a/b+2p_{23}/b=3\).
These imply \(a=b=p_{23}\), and the missing squared pair
on \(2,3\) gives \(a^2=1\). A rotation by two completes
\(P=aL^2\) on that cycle. With a cycle \(h,i,j,k\)
omitting \(h\), the opposite pair gives \(a_i=a_k\ne0\).
The missing squared pairs on \(h,i\) and \(h,k\) and at
least one missing cubic-linear there force
\(a_h=p_{hi}=p_{hk}=0\). The absent \(z_h z_i^2 z_j\)
then forces \(p_{hj}=0\). Either result contradicts the
nonzero squarefree coefficient.

### Top nilpotent determinant

After the auxiliary scaling \(z^{-1}B\), the least-cost
candidate basis consists of \(z^{-h_i}B^{h_i}c_i\),
subsequently multiplied by the integral path weights \(z^{a_i}\).
Write \(p_i=-a_i\) and \(b_i=h_i-a_i\). The new basis
has powers \(z^{-b_i}\), and \(z^{a_j}c_j\) has coefficients
of the form \(\mathrm{const}\cdot z^{b_i-p_j}\) in it.
The scaled generator has entries of the form
\(\mathrm{const}\cdot z^{b_i-b_j-1}\). Integrality therefore
forces initial grade \(p_j\) and a step upward by one at every
nonzero iterate in reduction. All intermediate grades must
occur and every surviving exponent list \(\alpha\) satisfies
\[
                 \{p_i+\alpha_i\}=\{b_i\}
\]
with multiplicities. Fixing all but two exponents leaves
at most two terms. This grading uses the **top** homogeneous
determinant, not the entire inhomogeneous scalar.

Suppose the restriction to an active set \(J\) of size at
least two vanishes. Then \(R_J\) is a nonzero multiple of
\(L_J^e\) by the square relations for its factors. Adjoining
one active letter \(k\), take its least exponent \(a>0\)
if the new restriction is nonzero. The tangent derivative
in \(z_k-z_i\) direction has initial \(z_k\)-coefficient
\(a[z_k^a]F\), necessarily divisible by \(L_J^e\).
Taking the least total degree in all but two \(J\) variables
forces at least one nonzero binary coefficient divisible by
the binary sum squared. Two distinct powers cannot give a
double root at \(-1\). This propagates vanishing to the whole
active restriction, impossible. Thus all active pair restrictions
are nonzero. Every third active derivative on a pair must
also be nonzero by the previous differentiated square argument.

If a pure \(i\) term occurs, no other active slot can have
\(p_j=p_i+d-1\). In that case \(F_{ij}\) has terms at most
\(z_i^d,z_i^{d-1}z_j\), the \(j\)-axis is avoided by \(R_{ij}\),
and its required degree cannot divide the tangent derivative
after removing powers of \(z_i\). For other active slots
\(j,k\) the third derivative requires \(p_k+1\) among
\(p_i+d,p_j,p_k\), forcing \(p_k+1=p_j\). Reversing \(j,k\)
is a contradiction. Therefore pure active terms never occur.

Each pair now requires two strictly mixed terms by the same
tangent-derivative test as for cycles. Both final pair grades
then exceed both initial ones. The negative part of the row
multiset minus the initial multiset is precisely that initial
pair, counted with multiplicity. Since this holds for every
active pair, all active grades equal one \(p_0\). The third
derivative forces added grades \(p_0+1,p_0+d-1\). All
intermediate grades must occur, with at most one slot left
to supply them. Therefore \(d=4\) and the active shape is
only \((3,1)\) in both orientations on every pair.

Here is another short contradiction in that last shape.
In \(F=P^2-L^4\) above choose \(a_i=a_j=\sigma=\pm1\),
possible by the number of active slots and absence of pure
quartics. The missing squared pair and required cubic-linear
give \(p_{ij}=-\sigma\). For a third active \(k\), the two
absent triples doubled at \(i,j\) give
\[
 \sigma(p_{jk}-2p_{ik})=\sigma(p_{ik}-2p_{jk})=3.
\]
Hence \(p_{ik}=p_{jk}=-3\sigma\), contradicting
\(a_i a_k+2p_{ik}^2=3\). This argument also works over the
algebraic closure without choosing square root signs.

## 5. Binary forms and scale inputs

On \(E=U^\perp\) of dimension two, the leading Hessian is
invertible by §1. In an orthonormal frame encode letter
projections as complex numbers \(z_i\). Nonzero leading
harmonic terms have the form \(\operatorname{Re}(B(zX)^d)\).
Two consecutive zero coefficients on a two-letter plane
force the quotient of the two nonzero projections to be real.
In the cycle case each occurring cycle uses only nonzero
projections by the squarefree term. In degree at least five
a crossing pair allows one interior exponent, a low pair
only the two end interior exponents. Either leaves consecutive
zeros and forces parallelism. Even one missing interior
coefficient on a parallel pair makes the restriction zero.
In degree four the crossing adjacent pairs give the same
conclusion and cover the pure terms. On opposite pairs only
the square-square shape remains. An independent pair would
give an invertible binary change of a squarefree harmonic
form, impossible. These parallelisms connect the cycle and
contradict its squarefree term.

In the nilpotent case an independent active pair exists by
the zero sum and dimension two. Two allowed exponents cannot
avoid consecutive zeros for \(d\ge5\). In degree four they
must be \(1,3\). Thus their projections are orthogonal,
and the two grade assignments force equal starting grades.
Any third active projection is parallel to one of these
and has that same grade by comparison with the other.
Expanding the corresponding cubic-linear term then supplies
a nonzero \((2,1,1)\) term, forbidden by the \((3,1,0)\)
multiset. This proves the stated bound without assuming a
parity property of the ramification.

For the alternant choices in §§3–5 I checked the following
normalizations. Put \(\alpha=b-\rho\). For \(\alpha>0\)
use order unit \(\epsilon^\alpha\). The denominator matrix
in its own gauge has entry orders at least
\((b-p)/\alpha>1\), and the initial target error has order
\(1/\alpha>1\). With \(\gamma\le\rho\), \(t=(b-\gamma)/\alpha\ge1\)
gives the [large-scalar crossing-cycle comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md).
With \(\gamma>\rho\), use \(t=(b-\min(b,\gamma))/\alpha<1\).
For \(1/2\le t<1\) the active pair cost \(2t<1+t\)
splits every cycle of length at least four. For \(0<t<1/2\)
the [rank-one estimate](A_STRICT_PINNED_CYCLES.md) applies.
At \(t=0\), recentering if necessary changes the leading
gradient by terms of order at least one in this unit, so
the omitted-coordinate estimate persists. The remaining
[quartic identity](A_STRICT_QUARTIC.md) vanishes either
by \(L\)-divisibility or by \(\partial_w F=0\). In the
stationary and binary applications \(w\) belongs to the
slow span because every unit \(a_i\) has \(C_i\le q<b\).
For \(\alpha=0,\ \gamma<b\), the order-zero crossing proof
uses \(D=b-\gamma>0\) and strictly positive denominator orders.
At \(\gamma\ge b\) the denominator has constant nonzero reduction,
so one takes the common nilpotent determinant and then its
highest homogeneous part. In the stationary case with
\(\gamma>b\), the leading scalar \(L+H\) would itself vanish
on the joint family, impossible on differentiating along
\(\bar e\). No ratio by a zero central value is needed.

## 6. Exact reproducible controls

The [independent standard-library check](tools/check_a_strict_parity_contact_review.py)
tested 16,828 choices of a matching and possible omitted slot on
cycles of lengths five through thirteen. It allowed reversed
successors on every low edge, checking that the vanishing
test covers all pure terms and active low pairs. It checked
83,629 binary supports through degree 24, 3,528 mixed row
lists, 5,625 pure-triple lists and all sixteen quartic sign
patterns. The tests of row lists use four active slots and
allow one missing intermediate grade supplied by an omitted
slot. These are finite controls on the arguments above.

I also reran the existing
[stationary](tools/check_a_strict_contact_stationary.py),
[cycle](tools/check_a_strict_contact_cycle_factor.py) and
[quartic](tools/check_a_strict_quartic.py) checks. They passed,
including the four quartic eliminations, 548 initial terms
of eighteen determinants, six bordered Hessians and the
eighteen cubic and nine quartic determinant comparisons.

The exclusions audited here leave \(C<\rho+q\) with a
quadratic or cubic binary potential to further arguments.
The assumption \(p<\rho\) was used essentially in the
trace and alternant normalizations. No conclusion for
\(p\ge\rho\) or for chamber walls follows from this review.
