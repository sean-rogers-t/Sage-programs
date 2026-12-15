# Independent audit of the rectangular tangent and angular exclusions

**Finding.** The [two-cluster theorem](A_STRICT_PARITY_FOUR.md),
[angular quadric](A_STRICT_ANGULAR_QUADRIC.md),
[rank-one pin proof](A_STRICT_ANGULAR_PINS.md) and
[large cubic proof](A_STRICT_PARITY_ANGULAR.md) check out.
In particular the orientation of the rectangular sum, the
affine reflection signs and the elimination of the polar Hessian
term are consistent. The two ranges for the third derivative cover
the residual rank-one comparison in \(n\ge6\). The
[four-letter end](A_STRICT_END_SMOOTHING.md) supplies the \(n=5\)
conclusion. This review concerns the local inputs to the
[three-odd-label result](A_STRICT_THREE.md).

I use characteristic zero, the effective torus of the competing
strictly dominant \(\mathrm{SL}_n\) representation and its actual
trace-normalized character gradient. The real chart allows common
real nonzero scalar changes on the two sides. I take the earlier
[marked real chart](A_STRICT_PARITY.md),
[cubic and multiplicity exclusions](A_STRICT_CUBIC_REVIEW.md)
and [primary and angular velocity results](A_STRICT_ALTERNATE_REVIEW.md)
as inputs. The checks below include their use in the new arguments.
The passages using the real chamber and projective differential
tests are identified explicitly.

## 1. The sign, determinant order and the rectangular shape

Let the nodes \(M_i\) be distinct increasing integral shifted
exponents and put \(\ell=P+Q\). Write \(A_j=(M_i^j)_i\),
\(B_j=(t^{M_i}M_i^j)_i\), \(t\ne0,1\). The functional
\[
 \mu(f)=\sum_i \frac{t^{M_i}f(M_i)}{\prod_{l\ne i}(M_i-M_l)}
\]
is the interpolation leading coefficient after multiplying the
values by \(t^{M_i}\). Denote the order-\(k\) leading Hankel
minor by \(\tau_k\). The annihilator of \(A_{<\ell-k}\)
is spanned by the \(k\) rows with entries
\(M_i^j/\prod_{l\ne i}(M_i-M_l)\), \(0\le j<k\).
Interpolation gives annihilation and ordinary Vandermonde gives
independence. Hence \(\tau_k\ne0\) is equivalent to invertibility
of \([A_{<\ell-k},B_{<k}]\), also at \(k=0,\ell\).
At \(k=Q\), confluence within the two clusters gives exactly
the test for a nonzero value.

Suppose the consecutive nonzero minors enclosing the missing
index \(Q\) are at \(a,b\), and put \(r=Q-a\), \(s=b-Q\),
\(d=b-a\). Let \(G\) be the monic polynomial of degree \(a\)
orthogonal to lower powers under \(\mu\). For \(a=0\) it
is one. If \(j_0\) is the first \(j\) with
\(\mu(G z^j)\ne0\), the orthogonality implies \(j_0\ge a\)
and full Vandermonde gives \(j_0<\ell\).
For each \(1\le m\le j_0-a+1\), use the last \(m\) monic
basis elements \(G,zG,\ldots,z^{m-1}G\) in \(\tau_{a+m}\).
Their mixed block with the first \(a\) powers vanishes since
\(m-1+a-1<j_0\). In their own block the first possible
nonzero antidiagonal is \(i+j=j_0-a\), with value
\(\mu(Gz^{j_0})\). For smaller \(m\) the first row of
this block vanishes. Hence \(b=j_0+1\). The interpolant \(R\)
of \(t^{M_i}G(M_i)\) has degree \(\ell-b\), since multiplying
by \(z^{\ell-1-\deg R}\) first gives nonzero leading coefficient.

When \(t<0\), remove \(u\) nodes where both \(G,R\) vanish and
divide both polynomials by the corresponding common factors.
The sign of their product at remaining nodes is still exponent
parity. Each removal loses at most two parity changes, while
the total degree drops by two. Thus the number \(T_0\) of
changes satisfies \(T_0-2u\le a+\ell-b-2u\), giving
\(r+s\le\ell-T_0\) even with common nodes.

For the leading determinant, first quotient by
\(A_{<P-s},B_{<Q-r}\). These columns are independent because
they occur in the basis at \(a\). In the quotient,
\(A_{P-s+j}\), \(0\le j<d\), form a basis. The node
identity multiplied by \(z^j\) puts \(B_{Q-r+j}\) on
the same successive flag line, with the same nonzero scalar
for every \(j\). Thus the \(d\) largest adjusted jet indices
of any nonzero determinant are bounded below in sorted order
by \(0,\ldots,d-1\). All other sorted indices are bounded
below by their baseline values, because ordinary indices
increase in each cluster. Equality in total excess
\(\binom d2-\binom r2-\binom s2=rs\) requires exactly the
baseline negative slots and a permutation of \(0,\ldots,d-1\).
The former statement also follows by downward comparison on
each cluster, since moving any negative slot up changes the
negative multiset.

An equality choice puts \(s\) of the final slots in the first
cluster. If their positions are \(j-1+\gamma_{s+1-j}\)
for \(1\le j\le s\), the number of second-cluster positions
preceding each is \(\gamma_{s+1-j}\). The increasing complement
has shape \(\gamma^*=(s-\gamma'_r,\ldots,s-\gamma'_1)\).
In the original grouped order, the flag determinant therefore
changes by \((-1)^{|\gamma|}\) relative to the empty choice.
All negative-slot moves to the front of the determinant give
a common sign. There are always \(r\) chosen last-cluster
columns in the flag quotient, so their leading scalar is also
common. Relative jet factorials give
\((P)_\gamma(Q)_{\gamma^*}\) in the denominator. This proves
the orientation in (1) of the two-cluster theorem after the
two ordinary bialternants are extracted. Remaining denominator
factors are units, including the log confluence factors at
the negative value. Setting \(Y=0\) leaves the full rectangle
in \(X\) with a nonzero coefficient. This verifies noncancellation
and exact multiplicity.

For a block with \(o\) odd labels the parity cap retains \(o+1\)
slots to distribute among the actual equal-letter clusters.
At a real zero both signs occur. The bounds for \(o\le2\)
are then \(0,1,2\) respectively. For \(o=3\) with at least
three clusters one can retain \(2,1,1\) or \(1,1,1,1\),
giving order at most three. With at most three odd labels
in the entire weight and total order at least four, the only
possibility is a single zero block at two values, carrying
all three labels. Now \(r+s\le4,\ rs\ge4\), hence \(r=s=2\).
For the claimed exceptional sizes \(P=3,Q=2\), the node
identity would equate \(t^{M_i}\) to a polynomial of degree
exactly one. Three nodes of one parity contradict strict
convexity or concavity of that exponential on those nodes,
or constancy there at \(t=-1\). The reversed sizes follow
by exchanging the two base values.

## 2. Centered quartic and its restrictions

Use the normalized quartic \(F(\mathbf1,0)=1\), the difference
of means \(z=\bar X-\bar Y\), centered variables \(x,y\),
\(U_i=\sum x_j^i,\ W_i=\sum y_j^i\) and
\(c_P=1/(P(P^2-1))\), similarly \(c_Q\). The two single-alphabet
terms in (1) of the two-cluster theorem are
\(12c_P s_{22}(X)/P\) and \(12c_Qs_{22}(Y)/Q\). The mixed
terms are
\[
 -\frac{12c_P}{Q}s_{21}(X)s_1(Y)
 -\frac{12c_Q}{P}s_1(X)s_{21}(Y)
 +\frac{12s_2(X)s_{11}(Y)}{P(P+1)Q(Q-1)}
 +\frac{12s_{11}(X)s_2(Y)}{P(P-1)Q(Q+1)} .
\]
Translation by \(-\bar Y\) and the ordinary power-sum identities
give the signs \(-4z(c_PU_3-c_QW_3)\) and
\(-6(PQ-1)c_Pc_QU_2W_2\) in (5), as well as the two pure
\(3c_PU_2^2/P,\ 3c_QW_2^2/Q\) terms. At \(z=1,\ x=y=0\)
the Hessian has quadratic form
\[
 12(dz)^2-12c_P\|dx\|^2-12c_Q\|dy\|^2.
\]
It has rank \(P+Q-1\) on the active quotient. The squared
norm of \(dz\) is \(1/P+1/Q\), giving ordinary trace
\(12/(P+1)+12/(Q+1)>0\).

Let \(L=\lambda\cdot X\) for the full marked weight and
\(K=\ker L\) on the sum-zero space \(V\). The two-letter
restriction used for the nonsquare test is valid. With one
variable \(X_i\) and one \(Y_j\), \(F\) vanishes. Its derivative
in a different slot \(X_k\) equals
\[
 -\frac{12c_P}{Q}X_i^2Y_j+
 \frac{12}{P(P-1)Q(Q+1)}X_iY_j^2 .
\]
Choose \(i,j\) with nonzero weight entries and both variables
nonzero on \(L=0\). There are at least two possible ratios by
regularity and \(P,Q\ge2\), so one makes this derivative nonzero.
The \(X_i\) derivative is zero, ruling out proportionality to
\(L\). Common translation carries the test point to \(V\)
without affecting the derivatives. This proves simultaneously
that \(F|_K\ne0\) and that it has a smooth zero, so cannot be
a scalar times a square.

For \(\alpha=e_1-e_2\) in the first cluster,
\(F(\alpha)=12c_P/P\). On its wall,
\[
 \frac{D^2F[\alpha,\alpha]}{-24c_P}
      =(z+x_1)^2-x_1^2-U_2/P+(PQ-1)c_QW_2 .
\]
The \(U_2,U_3\) second variations are \(4,12x_1\), respectively,
and their first variations vanish there. The displayed form
has signature \((Q,P-2)\) on the active quotient of the wall.
In particular its kernel on the whole wall consists just of
directions constant on the active block. It has no real linear
factor, also when \(P=2\), where it is positive definite on
the active quotient of dimension \(Q\ge2\). The \(Q\)-cluster
calculation exchanges the groups and changes the sign of \(z\).

## 3. Order-one radial motion and its affine wall

Here and below \(g(X)=\epsilon^A\Phi(s\exp X)\),
\(G=Dg\), and \(\sigma>0\) denotes the excess height.
All Taylor derivatives have order at least \(-\sigma\),
first attained in degree four at \(\xi F\) up to the
Taylor factorial. The marked gradient has expansion
\(\lambda+\epsilon Y+O(\epsilon^2)\).

In the nonzero radial pairing and positive fastest angular
rank cases the earlier differential tests require a polynomial
gradient profile of degree at least three at \(b>p\), at
variation order one. The leading cubic in the gradient has
order \(3b-\sigma\), with all higher degrees strictly later.
Neither it nor its Laplacian is lost under projection in the
nonzero pairing case, as both take values perpendicular to
the growth \(w\). Thus \(3b-\sigma=1\). The profile has
constant Laplacian. In the full gradient calculation this
follows by scaling the differentiated radial equation by
\(\epsilon^{2b-1}\). The term with the Hessian times the
drift has order at least \(b-p>0\), while the derivative
of the drift paired with \(\lambda\) has exact unscaled
order \(-2p\) by the negative sum of squares at the maximal
pins. Integrality gives \(2(b-p)\ge1\) and only the constant
term can survive. The projected version uses the corresponding
[projected calculation](A_STRICT_ALTERNATE.md). This excludes
the cubic part by the nonzero linear \(D\Delta F\) from §2.

Now assume \(j=0,\ c=1,\ \lambda(w)=0\). Use the
[second angular contact](A_STRICT_ALTERNATE_FOLD.md),
its angular order \(0<C<1\), \(\eta=1-C\), and
\[
 V_\epsilon(X)=\epsilon^{-C}(g(\epsilon^C X)-g(0))-L(X).
\]
If the first nonconstant gradient order \(a\) is \(C\),
the degree bound and divisibility there force the leading
potential to have degree at least four and be divisible by
\(L\). The only possible such top degree is four by the
Taylor orders, contradicting \(F|_K\ne0\).

For \(a<C\) the first estimates in the
[earlier pin argument](A_STRICT_ALTERNATE_PINS.md) precede
its restriction on scalar order and the nonzero entries of
\(\lambda\). They give \(p<C,\ \delta=C-p,\ \delta\le a\le2\delta\).
The first term has the repeated factor \(L^2\) and terms
strictly below \(2\delta\) have constant Laplacian.
If \(a=2\delta\), this already gives (9) of the rectangular
calculation. Otherwise \(V_a=\tau x^2/2\), where
\(x=e\cdot X,\ e=\lambda/\|\lambda\|\) and \(\tau\ne0\).

For the minimum \(M\) in that calculation one has
\(a<M\le a+\eta<1\). Put \(w_\epsilon=-\epsilon\partial_\epsilon
\log s,\ f_\epsilon=\operatorname{pr}_K w_\epsilon\) and
\(\kappa=A\|\lambda\|\). Direct radial differentiation at
fixed \(X\) gives
\[
 \partial_{f_\epsilon} V_\epsilon
 =\epsilon(Y+O(\epsilon))\cdot w_\epsilon
   +\epsilon^C\big(\kappa x+(A-C-\epsilon\partial_\epsilon)
                     V_\epsilon+C X\cdot\nabla V_\epsilon\big)
   -(e\cdot w_\epsilon)\partial_e V_\epsilon .
\]
Here \(C+a>2\delta\), so to order \(M\) the parentheses
reduce to \(\kappa x\). The last correction may contribute
to that order, but \(e\cdot w_\epsilon=o(1)\) and all terms
below \(M\) are pure \(x^2\) multiples. Thus \(\partial_w V_M\)
is a constant multiple of \(x\) even for \(M>C\).

On the fixed-radial angular flows the \(x\)-coordinate is
\(O(\epsilon^\eta)\). Indeed \(D^2g(0)w_\epsilon=A\lambda+
O(\epsilon)\) paired with each unnormalized angular velocity
gives its \(\lambda\)-pairing of order at least one by
symmetry. The earlier \(x^2\) terms have identically zero
\(K\)-gradient. Consequently the \(K\)-gradient of \(V_M\)
vanishes on the reduced angular family. It is invariant
under adding \(w\), and these displacements augmented by
\(w\) fill \(K\) by the angular rank and independence in the
second angular contact. Hence \(V_M|_K=0\). A quartic would
start at \(3C-\sigma\), with no other term of degree at least
four that early. It can occur neither below \(M\) by purity
nor at \(M\) by §2. Thus \(\deg V_M\le3\).

### Implicit solutions and conormal accuracy

Let \(\theta=M-a\le\eta\), and use the fixed-at-the-base
coordinates \(X=Z+xe+yf_\epsilon\) of §4 of the earlier pin
argument. The normal equation \(V_x=0\), divided by
\(\epsilon^a\), has invertible leading linearization \(\tau\).
Its solution is
\[
         x=\epsilon^\theta(u(Z)+v_0 y+o(1)),
                   \qquad\deg u\le2 ,
\]
where the slope \(v_0\) is constant by the radial identity.
No value for the slope is assumed. The actual \(x\) differs
from the lift by \(O(\epsilon^{1-a})\), since its true gradient
error is \(O(\epsilon)\). The mixed \(x\)-Hessian entries
before elimination have order strictly above \(a\), so this
replacement changes the other gradient equations by
\(o(\epsilon)\).

For the true moving conormal first subtract normalized slow
angular vectors to land in the working plane. This correction
is integral by the projected slow minor. In the restricted
Hessian equation each such vector gives
\(O(\epsilon^{1+C-C_i})=o(\epsilon)\) for \(C_i<C\).
The third derivatives have order strictly above \(a\)
since the leading term is quadratic, so replacing the actual
\(x\) by the lift also preserves the \(o(\epsilon)\) bound
in this Hessian equation. The Schur complement uses ratios of
mixed entries to \(V_{xx}\) of positive order. Thus the
lifted Hessian in the remaining coordinates kills the
corrected conormal modulo \(o(\epsilon)\). This is the error
needed in (10) of the earlier pin argument. In the target
coordinates \((\operatorname{pr}_Z Y',w\cdot Y')\) the same
components give the conormal pairing, because its representative
before slow correction differs by a slow vector orthogonal
to the output variations.

On the lift the radial correction involving \(\partial_e V\)
vanishes exactly. In the parentheses the terms other than
\(\kappa x\) have order greater than \(\theta\), also for
the radial derivative taken at fixed \(X\). Below \(M\)
this uses purity in \(x^2\). At and above \(M\) it follows
from \(M=a+\theta\). Hence for the lifted value \(W_0\),
\[
 (W_0)_y=\epsilon(t_0+o(1))+
     \epsilon^{C+\theta}\big(\kappa(u(Z)+v_0 y)+o(1)\big),
                   \qquad t_0=w\cdot Y .
\]

* If \(C+\theta=1\), the scalar output is
  \(t=t_0+\kappa(u+v_0 y)\), and the other output equals
  \(\nabla B+\kappa y\nabla u\) with \(B=[\epsilon]W_0(Z,0)\).
  The conormal kills \((\nabla u,v_0)\). For \(v_0\ne0\)
  substituting for \(y\) gives a gradient pencil with slope
  \(\nabla(u/v_0)\). For \(v_0=0\), \(u\) is nonconstant
  by curvature of the rank-\(l\) output. Along a line through
  a general point the affine gradient of \(u\) has constant
  direction, using a Hessian kernel or the unique critical
  point. Thus the bounded real chamber argument applies.
* If \(C+\theta<1\) and \(v_0\ne0\), solve \((W_0)_y=0\)
  after dividing by \(\epsilon^{C+\theta}\). Its leading
  slope is \(\kappa v_0\ne0\). The difference between the
  actual \(y\) and the solution has first coefficient
  \(t/(\kappa v_0)\) at order \(1-C-\theta\). The other
  output is therefore a polynomial gradient plus
  \(t\nabla(u/v_0)\), and the conormal kills
  \((\nabla(u/v_0),1)\) by the Hessian equation.

In both pencil cases the determinant of the Hessian of the
slope potential is constant, including possibly zero. Thus
§3 of the second angular contact excludes them. Its unit
argument uses a monic equation when this determinant is
nonzero. In the singular case the fixed direction permits the
bounded real sign chamber. These checks use the conormal
in the actual target plane even when \(w\) is not orthogonal
to the slow vectors.

The remaining possibility has \(\theta<\eta,\ v_0=0\).
Then the normal derivative of \(V_M\) vanishes on the angular
family since the earlier \(x^2\) terms have normal derivatives
there of order at least \(a+\eta>M\). It is invariant along
\(w\) because \(\partial_w\partial_e V_M=-\tau v_0=0\).
Hence \(x^2\mid V_M\). For \(M<2\delta\) constant Laplacian
forces the cubic part to vanish, as a harmonic cubic with
a repeated real linear factor is zero. This would contradict
the minimum defining \(M\). Therefore the regrading by
\(-\delta\) in degree two and \(-2\delta\) in degree three
gives precisely the first three degrees
\(L+L^2(h_0+D)\) of (11) at pin scale \(p\), with \(D\)
linear and \(h_0\) scalar.

### Signs of the affine reflection

At \(d_\alpha=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\),
\(\alpha=e_i-e_j\), actual interchange gives
\(X\mapsto s_\alpha X-d_\alpha\alpha\). The exact scaled
shift specializes to this one since higher Taylor orders
tend to infinity. For \(\sigma>3p\), displacement
\(\sigma/3\) in order gives leading potential \(L+\xi F\).
Its Laplacian must vanish by the radial equation since
\(\sigma/3>p\), contrary to §2. For \(\sigma<3p\) the
limit at order \(p\) is \(R=L+L^2(h_0+D)\). Its zero
hyperplane \(L=0\) has constant nonzero gradient there,
impossible at intersection with its distinct nonparallel
affine reflection. For \(\sigma=3p\) the same argument
works at an inactive pin because \(F\) is unchanged there.
At an active pin, \(F(s_\alpha X-d_\alpha\alpha)=F(X+
d_\alpha\alpha)\), giving a **positive** cubic correction
\(d_\alpha\partial_\alpha F\). Comparing cubics puts
\(\partial_\alpha F\) in the ideal generated by \(L^2\)
and \((L\circ s_\alpha)^2\). Differentiating would make
\(D^2F[\alpha,\alpha]\) vanish on \(K\cap\alpha^\perp\),
contradicting the wall signature in §2.

## 4. Angular motion when \(c=1+\rho>1\)

In this section \(J=D^2g(0)\), \(R=D^3g(0)\),
\(h=-\nu J\), \(k=-\nu R\), \(K=\ker L\).
Use the [adjusted motion](A_STRICT_CONTACT_ADJUSTED.md)
with normalized angular vectors \(D_i\log s=\epsilon^{C_i}u_i\)
and span \(U=\langle\bar u_i\rangle\) of dimension
\(\dim V-2\). The radial remainder \(e\) is independent of
these vectors in residue and satisfies
\(Je=\epsilon^{-\rho}(-A\lambda+o(1))\).
Also \(Ju_i=O(\epsilon^{1-C_i})\) with
\(1-C_i>-\rho\). Thus \(h\ge\rho\), symmetry forces
\(U\subset K\), and \(J_*=\operatorname{res}\epsilon^hJ\)
annihilates \(U\). If it has rank two then \(h=\rho\)
and \(v\in U\), where \(v\) is the limiting marked normal.

### Fixed-radial families

When \(C=\max C_i>0\) let \(l\) be its multiplicity,
\(T\) the slower span and \(W=K\cap T^\perp\) of dimension
\(l+1\). To flow in the fastest \(l\) directions while
holding the initial \(T\)-projection fixed, solve the slow
linear system on the normalized columns. Its minor is a unit
and each correction coefficient on an unnormalized slow
derivation is \(O(\epsilon^{C-C_i})\). This leaves the fast
angular parameters independent after reduction, and puts
the reduced displacements in \(W\) with rank \(l\).

The original slow span is fixed along the family. Applying
an original slow derivative to the change of log point gives
order at least \(C\). At the moved point the transported
derivative is an integral combination of the new angular
derivatives. Division by the original \(\epsilon^{C_i}\)
and independence of the normalized columns place its residue
in the moved slow span. The faster residues cannot enter
because their orders are larger. The same dimension proves
equality. Thus the tangent span of the displacements at each
general moved point is \(U'\cap T^\perp\), by its dimension
and containment.

By symmetry, the fast differential of \(Y'\) pairs to zero
with each slow residue. More explicitly, for \(C_i=C>C_j\),
the pairing with \(u_j\) has the factor
\(\epsilon^{C-C_j}\) after interchanging the columns.
Consequently \(\pi Y'\) varies in \(\pi Y+W\) with rank
\(l\), where \(\pi\) projects onto \(K\). If \(v'_W\)
were identically zero the definite angular pairing of
\(dv'\) with \(dY'\) would vanish. More generally no common
nonzero vector of \(W\) is annihilated by all \(v'\). Such
a vector would belong to the tangent span
\(W\cap(v')^\perp\) and be orthogonal to all \(dv'\), again
contradicting definiteness. If \(v'\in U'\) then the source
tangent span contains \(v'_W\), hence the source cannot lie
in any proper affine hyperplane of \(W\). This last implication
uses membership of the normal in \(U'\). The output statement
and the fixed slow span hold without that membership.

### Rank two

I checked the [angular quadric reduction](A_STRICT_ANGULAR_QUADRIC.md)
using these rank facts. When \(C=0\) every angular residue
annihilates \(F\) by differentiating the zero third derivatives
at the leading units. This contradicts the essential dimension
in §2. Otherwise let \(a\le C-h<1\) be the first variation order
at scale \(C\), with potential \(H\) in \(T^\perp\). It has
degree at most four, and degree four requires top form
proportional to \(F\). The angular family is stationary for
\(H\). Under rank two it lies in no affine hyperplane of \(W\).
If \(H|_W\ne0\), the irreducible equation of the source closure
therefore has degree at least two, and stationarity gives a
repeated factor. Degree four would force a square for \(F|_W\)
and thus for \(F|_K\), since \(H\) ignores \(T\).
This contradicts §2.

It follows that \(H=xQ(Z)+x^2 B(x,Z)\) with \(x\) the unit
coordinate along \(\lambda\), \(Z\in W\), \(\deg Q\le2\)
and \(B\) affine. The quartic is excluded by \(F|_K\ne0\).
For \(Q=0\), rank at the base forces \(a<C-h\), so the
scaled Hessian vanishes on the entire family. Thus \(B(0,Z)\)
vanishes on the family and identically by nonplanarity.
The resulting pure cube contradicts weighted harmonicity if
\(a\le0\). For \(a>0\), \(C>p\) follows by the actual wall
displacement. The nonzero cubic trace then gives
\[
                 C+h<2C-a\le\max(2p,h+p)
\]
by the differentiated radial equation. Thus \(p>h\), and
at scale \(p\) the first three degrees are \(L\) plus at
most a multiple of \(L^3\), excluded by §3.

If \(Q\ne0\) it defines an irreducible quadric \(S\) by
nonplanarity. On its smooth locus choose \(b_0\) with
\(dQ\,b_0=1\), using the coordinate \(Z+\zeta b_0(Z)\).
The normal Hessian in \(x,\zeta\) is
\(\left(\begin{smallmatrix}2B(0,Z)&1\\1&0\end{smallmatrix}\right)\).
Its determinant is \(-1\), forcing \(a=C-h\), and rank two
at the initial point now gives \(dQ(0)\ne0\).
The true normal coordinates differ from the two implicit
critical coordinates by \(O(\epsilon^{1-a})\). The error
in value is \(O(\epsilon^{2(1-a)})\), and that in tangent
derivatives is \(o(\epsilon^{1-a})\) by the zero mixed
normal-tangent block of the leading Hessian. Lower coefficients
of the lifted value are constant successively by dominance.
This is why the order-\((1-a)\) coefficient agrees for different
local transversals at the same reduced \(Z\). On a singular
irreducible quadric the exhibited two charts \(u\ne0,v\ne0\)
in \(uv+Q_1(y)=0\) suffice to prove polynomial extension.
Indeed \(v\) is a nonzero divisor modulo \(u\), even if
\(Q_1\) has repeated factors, and cancellation inductively
gives the same property modulo every \(u^j\).

The resulting slope is \(\nabla Q\), killed by the moving
normal by the tangent-span statement above. In the singular
case a real singular point exists by solving the consistent
real linear gradient system. Along a line through it the slope
has constant direction wherever nonzero, giving the fixed
direction chamber contradiction. In the smooth case the
[bordered determinant argument](A_STRICT_CONTACT_QUADRIC.md)
only needs this pencil and conormal, the output rank and
the marked sheet. Without a flat translation direction the
bordered determinant has constant nonzero leading coefficient
on the level. The slope parameter is integral of degree at
most \(l\). The marked letters are then integral units.
Their rank is at most \(l-1\) by the single divisor at
infinity before normalization, except for a full-rank conic
with \(l=1\). In that exception the slope parameter is rational
and the conic is rational, excluded by the primary differential
test. In the flat case use the fixed direction chamber argument
again. This completes the rank-two check. The nonzero trace
of a real rank-one symmetric matrix and boundedness of the
scalar and gradient now give \(h\le p\).

## 5. The rank-one range \(k\le2p\)

For an active pair put \(d=\log(s_i/s_j)\),
\(p_\alpha=\nu d\), \(\alpha=e_i-e_j\) and
\(f(t)=g(t\alpha)\). The reflection has midpoint \(-d/2\).
The vanishing first and third derivatives there give
\[
 \begin{aligned}
 f'''(0)&=\tfrac d2 f^{(4)}(0)+O(\epsilon^{2p_\alpha-\sigma}),\\
 f'(0)&=\tfrac d2 f''(0)-\tfrac{d^2}{8} f'''(0)
                +\tfrac{d^3}{48} f^{(4)}(0)
                +O(\epsilon^{4p_\alpha-\sigma})\\
      &=\tfrac d2 f''(0)-\tfrac{d^3}{24} f^{(4)}(0)
                +O(\epsilon^{4p_\alpha-\sigma}).
 \end{aligned}
\]
In particular the fourth-derivative correction has negative
sign. By §2 the fourth derivative has order exactly
\(-\sigma\). Since \(f'(0)\) is a unit, the quartic correction
cannot precede both it and the second-derivative term. Thus
\[
 \sigma\le\max(3p_\alpha,h+2p_\alpha)\le p+2p_\alpha\le3p,
 \qquad k\ge\sigma-p_\alpha .                                 \tag{1}
\]
Also \(\sigma\le k+C\), since at least one angular residue
acts nontrivially on \(F\) by essential dimension, and
\(D_iR=\epsilon^{C_i}D^4g(0)[u_i,-,-,-]\) cannot lower
order. These estimates precede the split at \(2p\).

For \(k\le2p\), at scale \(p\) after scalar subtraction
and division by \(\epsilon^p\) all degrees are bounded.
The limiting Hessian at zero is \(J_0\), equal to \(J_*\)
if \(h=p\) and zero otherwise. The radial trace gives
\[
  \operatorname{tr}J_0+
            2\sum_{p_\alpha=p}\lambda(\alpha)/d_\alpha=0,     \tag{2}
\]
one term per pair with \(d_\alpha=\operatorname{res}
\epsilon^{-p}\log(s_i/s_j)\). Reversing a pair changes
both numerator and denominator signs. If \(\sigma<3p\),
each maximal pair restricts the limit to a polynomial of
degree at most three even about \(-d_\alpha/2\). It thus
has degree at most two, and
\(2\lambda(\alpha)/d_\alpha=J_0[\alpha,\alpha]\).
Regularity rules out \(J_0=0\), and rank one gives the
same weak sign for these terms and the strict trace sign.
The same single-pair identity holds for any maximal inactive
pin at equality.

When \(\sigma=3p\), (1) gives \(p_\alpha=p\) on every
active pair, \(k=2p\) and \(C\ge p\). Recenter by the
scaled log offsets in the two clusters so that all their
interchanges act linearly. The actual center has distinct
coordinates within each cluster. Lower symmetric terms
of degree at most three cannot contribute to the mixed
centered block since each centered alphabet requires
degree at least two. At the actual center that block is
\[
                     -24\xi(PQ-1)c_Pc_Q\, x y^t .
\]
It is nonzero, so \(h=p\) and the image in the first
centered space is the line of \(x\). But the mixed column
with the mean difference is a multiple of \(x\) plus
\(-12\xi c_P\operatorname{pr}_{\mathbf1^\perp}(x_i^2)_i\).
Indeed the lower terms involving both the mean and that
centered space are multiples of \(z U_2\) in their mixed
derivative. If the vector of centered squares were parallel
to \(x\), all coordinates would solve a common monic
quadratic. Thus \(P=2\), and similarly \(Q=2\).

Alignment with \(\lambda\) follows because otherwise
\(v\in U=\ker J_*\cap K\), also along the angular family.
At the angular scale the first variation has order \(C-p<1\),
with quadratic term of nonzero restriction to \(W\).
For \(C>p\) there is only this quadratic term. For \(C=p\)
the quartic top part is \(\xi F\). The nonplanarity and
stationary hypersurface argument in §4 forbids both cases.
The nonplanarity argument applies under \(v\in U\) with
either possible rank of \(J_*\).

Divide all terms of the limiting potential by \(\xi\).
For centered coordinates \((X,-X),(Y,-Y)\) the two-variable
restriction has quartic \((X^2-Y^2)^2\) with lower corrections
\(b X^2+cY^2+\text{constant}\). Put the two Hessian diagonals
equal to \(r_0X^2,s_0Y^2\), respectively. Direct differentiation
gives off-diagonal \(-8XY\) and gradients
\(\Lambda_X=(r_0-8)X^3,\ \Lambda_Y=(s_0-8)Y^3\).
Rank one gives \(r_0s_0=64\). Taking the determinant of the
gradient and the first Hessian column yields
\[
           -8(r_0-8)X^2Y(X^2-Y^2)=0 .
\]
Regularity and nonzero centers give \(X^2=Y^2\).
In (2) the two scaled terms are therefore
\[
 \Lambda_X/X+\Lambda_Y/Y
        =(r_0+s_0-16)X^2
        =\frac{(r_0-8)^2}{r_0}X^2 .
\]
The factors \(2\) in (2) cancel the pin distances
\(2X,2Y\). This sum has the strict sign of \(r_0\), since
\(r_0=8\) would give a zero gradient entry in the root
direction. The trace has that same sign, as do all other
nonzero contributions by the inactive pair test.
This verifies the contradiction for either sign of \(\xi\).

## 6. The rank-one range \(k>2p\)

Let \(R_*=\operatorname{res}\epsilon^k R\) and
\(B(X)=R_*[X^3]/6\). Differentiating the radial equation
gives trace terms of orders at least \(0,-2p,-h-p\).
Thus \(B\) is a nonzero harmonic cubic, hence squarefree
over the complexification. A repeated real linear factor
would give \(x^2(ax+M)\) with Laplacian \(6ax+2M\) in
orthonormal coordinates. A repeated genuinely complex factor
would have a repeated conjugate as well.

### The strict order comparison

For every active root \(\alpha\), (1) gives
\(p_\alpha-\sigma\ge-2p\). Translation to the exact root
wall therefore preserves \(R_*\), which kills the terms
with odd normal degree by reflection. For tangent \(Z\)
the mixed Hessian on the wall gives
\[
 0=J[\alpha,Z]-\tfrac d2 R[\alpha,\alpha,Z]
                           +O(\epsilon^{2p_\alpha-\sigma}).
\]
Both the first term and the error have order at least
\(-p\), whereas \(p_\alpha-k<-p\). The coefficient with
two normal arguments therefore vanishes in \(R_*\) too.
Thus every active root is inactive in \(B\). Since
\(L(\alpha)\ne0\), restricting to \(K\) deletes an inactive
coordinate, preserving nonvanishing and squarefreeness.

This argument also gives \(k+C>\sigma\) strictly.
Indeed \(\epsilon^k R[\alpha,-,-]\) has positive order.
Differentiating with \(D_i\) preserves positive order and
gives \(\epsilon^{k+C_i}D^4g(0)[u_i,\alpha,-,-]\).
If \(k+C_i\le\sigma\), then
\(\partial_{\bar u_i}\partial_\alpha F=0\). Write
\(\partial_\alpha F=\alpha(X)Q_\alpha(X)\). On the wall,
\(2Q_\alpha=D^2F[\alpha,\alpha]\). Restriction of the
derivative to the wall first gives \(\alpha(\bar u_i)=0\),
then \(\partial_{\bar u_i}Q_\alpha=0\). By §2 this makes
\(\bar u_i\) constant on the active block. If \(k+C\le\sigma\)
all \(U\) would satisfy that constraint of codimension
\(P+Q-1\ge3\), impossible. In particular \(C>0\), and
\(R_*\) is fixed along the angular families of §4 because
all changes to \(\epsilon^k R\) have order at least
\(k+C-\sigma>0\).

### Differentiating the true conormal

Put \(Y_i=\operatorname{res}D_iY\) and
\(v_i=\operatorname{res}D_i v_\epsilon\).
From the target derivative and \(Jv_\epsilon=0\),
\[
 \begin{aligned}
  Ju_i &=\epsilon^{1-C_i}(Y_i+o(1)),\\
  R[v_\epsilon,u_i,u_j]
     &=-\epsilon^{1-C_i-C_j}(v_i\cdot Y_j+o(1)),\\
  R[v_\epsilon,v_\epsilon,u_i]&=0 .
 \end{aligned}                                                 \tag{3}
\]
The minus sign comes from moving \(J D_i v_\epsilon\)
to the other side before pairing with \(u_j\). The matrix
\(v_i\cdot Y_j\) is definite since the angular frame change
has invertible residue and the marked projective curvature
is definite. In particular \(k\ge2C-1\). Differentiating
\(Ju_j\) along \(D_i\) and pairing with \(u_m\) gives
\[
 \nu R[u_i,u_j,u_m]\ge1-C_i-\max(C_j,C_m).
\]
The moving-vector term is controlled by \(J u_m\) by
symmetry, so no derivative of a singular vector is needed.

Suppose \(v\in U\) generally, hence \(v'\in U'\) along
the family. For \(k>2C-1\), the last estimate gives
\(B|_{U'}=0\). These moving hyperplanes in \(K\) must
then be constant because \(B|_K\) is fixed nonzero with
only finitely many linear factors. Their orthogonal line
inside \(K\) lies in \(W\) and is killed by each \(v'\),
contradicting §4. If \(k=2C-1\), the second line of (3)
shows that \(R_*[v',-,-]\) on \(U'\) has radical exactly
\(T\). On the faster columns it gives the definite principal
block up to sign. The third line puts \(v'\) in this radical,
again impossible since \(v'_W\ne0\) generally.
Thus \(U,v\) span \(K\), and \(J_*\) is aligned with
\(\lambda\).

### Eliminating the polar term

For \(n_0=\lambda/\|\lambda\|\) write
\[
 J=d(n_0+b)(n_0+b)^t+S,\quad
 d=J[n_0,n_0],\quad b=d^{-1}\pi Jn_0=o(1),\quad S n_0=0 .
\]
Here \(\nu d=-h\). The exact equality
\(S\pi u=\pi Ju-b(n_0\cdot Ju)\), applied to the integral
basis \(\pi u_i,\pi v_\epsilon\) of \(K\), gives
\(\nu S\ge1-C\). Its residue \(S_0\) after multiplication
by \(\epsilon^{C-1}\) kills \(T\). This estimate permits
\(C>1\).

For \(X,Z\in K\) constant put
\(\hat X=X-(b\cdot X)n_0\) and similarly for \(Z\).
Then \(S[X,Z]=J[\hat X,\hat Z]\), and the differentiated
lifts give no terms since \(J[\hat X,n_0]=J[\hat Z,n_0]=0\)
exactly. Hence
\[
               D_i S[X,Z]=\epsilon^{C_i}R[u_i,\hat X,\hat Z].
\]
It follows that \(R_*[\bar u_i,K,K]=0\) whenever
\(k>C+C_i-1\). If \(k>2C-1\), the nonzero squarefree
\(B|_K\) would descend to the single variable \(K/U\).
Consequently \(k=2C-1,\ C>p+1/2\), and \(R_*[T,K,K]=0\).

At displacement \(\epsilon^C X\), subtract the original
scalar and \(\epsilon^C L\), and divide by
\(\epsilon^{1+C}\). The quadratic polar term is exactly
\[
 \tfrac12\epsilon^{-\eta}(\epsilon^h d)
                          \big((n_0+b)\cdot X\big)^2,
                  \qquad \eta=1+h-C>0 .
\]
The remaining terms are
\(Y\cdot X+\tfrac12 S_0[X,X]+B(X)+o(1)\).
Indeed \(3C-1-\sigma>0\) by \(k+C>\sigma,\ k=2C-1\),
and later Taylor orders tend to infinity. Both the gradient
and the Hessian on the actual normal are bounded at the
moving family, with the latter exactly zero. Their \(n_0\)
rows force \((n_0+b)\cdot X_\epsilon\) and
\((n_0+b)\cdot v'_\epsilon\) to be \(O(\epsilon^\eta)\).
Thus after projection to \(K\) the polar contributions are
\(O(b)=o(1)\), even when \(0<\nu b<\eta\). This step uses
the full moving conormal equation before taking the residue.

The remaining identities are exactly
\[
 \pi Y'=\pi Y+P(X),\qquad DP(X)v'_W=0,\qquad
 P(X)=S_0X+\nabla_W(B|_W)(X).
\]
The symmetric derivative gives the left conormal as well.
Since \(\dim W=l+1\ge2\) and the output rank is \(l\),
the [real support argument](A_STRICT_PARITY_CUBIC.md), §5,
applies directly. The actual conormal annihilates the
derivative on all of \(W\). Thus the moving supporting
covector would give a stationary scalarization of a
quadratic polynomial, whose linear stationary equations
would give a rational support value. The strict reciprocal
section forbids this. This verifies a conclusion independent
of the projective degree calculation. The latter also gives
the required bound, since a nonzero determinant of this
derivative has degree at most \(l+1\) while a moving source
hypersurface requires degree at least \(l+2\). If the
determinant vanishes identically, a general affine \(l\)-plane
in the source maps dominantly to the rank-\(l\) image,
excluded by the same top differential.

## 7. Exact controls

From this directory I ran

    python -B tools/check_a_strict_alternate_angular_review.py
    python -B tools/check_a_strict_parity_four.py
    python -B tools/check_a_strict_angular_pins.py
    python -B tools/check_a_strict_parity_angular.py

The [independent review checker](tools/check_a_strict_alternate_angular_review.py)
passed 207 log derivative tests of the full Weyl numerator
at two opposite clusters. It groups the permutation expansion
by exponential frequency and compares the first nonzero order
and signed value ratios with the rectangular Schur sum. The
inputs use three through six letters and all shifted gaps
in \(\{2,3\}\). The counts by multiplicity are

| Multiplicity | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 9 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Directions tested | 81 | 36 | 42 | 27 | 6 | 6 | 6 | 3 |

It also verified the wall signs, the aligned two-pair
factorization, 42 rank-two mixed-column witnesses with
lower symmetric terms, and an exact differentiated Schur
lift with arbitrary moving tilt.

The [rectangular tests](tools/check_a_strict_parity_four.py)
passed, including 426 quartic jet comparisons, 932 staircase
jet comparisons, 442 synthetic jet comparisons, 60 Jacobi–Trudi
controls, 64 exclusions at sizes \(2,3\), and 32 pin witnesses.
The [pin tests](tools/check_a_strict_angular_pins.py) passed
588 mixed derivatives, 49 mixed Hessians, 42 independent mixed
columns, two saturation identities and the trace control.
The [angular tests](tools/check_a_strict_parity_angular.py)
passed the midpoint, wall rank, Schur derivative and synthetic
curvature and projection controls. These are arithmetic checks
of the proof mechanisms. The moving-family and order arguments
above require real coefficient fields and the full marked
comparison.

**Limit.** The proof uses the four-jet rectangle and its wall
signature. Larger rectangles admit intermediate Taylor terms
and require separate estimates. The growth of the exact
rectangle order \(rs\) already shows why a generalization to
more odd labels needs additional input.
