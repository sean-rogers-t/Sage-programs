# Two real clusters and the four-jet obstruction

These are project deductions for the
[strict type A comparison](A_STRICT_PARITY.md), with real split
leading letters. They use the classical Weyl alternant and
ordinary Schur bialternants. No classification of singular Schur
points is assumed. The moment, flag and Taylor arguments below
are given explicitly.

**Scope.** For a higher-height real competitor with at most
three odd Dynkin labels and \(n\ge5\), the only possible face
multiplicity is four. We determine its entire initial form. It
rules out the nonzero radial pairing, the positive angular rank
case of the joint test and the \(c=1\) purely radial case. In
the notation of [that test](A_STRICT_ALTERNATE_RADIAL.md), the
only case left **by this note** is
\[
                    \lambda(w)=0,\qquad j=0,\qquad c>1.
\]
The last qualification matters because a purely radial fastest
motion need not have order one.

## 1. The exact two-cluster tangent in every multiplicity

Order the distinct integral shifted exponents
\(M_1<\cdots<M_\ell\), allowing a common shift. Consider the
alternant quotient at \(P\) letters \(1\) and \(Q\) letters
\(t\), where \(P+Q=\ell,\ P,Q>0,\ t\ne0,1\). Use independent
log increments \(X_i,Y_j\) from these values. Put
\[
 \mu(f)=\sum_i \frac{t^{M_i} f(M_i)}
                          {\prod_{j\ne i}(M_i-M_j)},\qquad
 \tau_k=\det[\mu(z^{i+j})]_{0\le i,j<k},\qquad \tau_0=1 .
\]
Then \(\tau_\ell\ne0\). The quotient vanishes exactly when
\(\tau_Q=0\). If so, let \(a<Q<b\) be the consecutive
indices of nonzero determinants bracketing \(Q\), and write
\[
             r=Q-a,\qquad s=b-Q,\qquad d=b-a=r+s .
\]

**Rectangular tangent theorem.** The multiplicity is exactly
\(rs\). Up to one nonzero scalar the homogeneous initial term is
\[
 \boxed{\quad
 \sum_{\gamma\subseteq(r^s)}
 \frac{(-1)^{|\gamma|}s_\gamma(X)s_{\gamma^*}(Y)}
                 {(P)_\gamma(Q)_{\gamma^*}},
 \qquad
 \gamma^*=(s-\gamma'_r,\ldots,s-\gamma'_1),\quad
 (P)_\gamma=\prod_{(i,j)\in\gamma}(P+j-i).
 \quad}                                                     \tag{1}
\]
Here \(\gamma'\) is the transpose, and \(s_\gamma\) denotes the
ordinary Schur polynomial. If \(t<0\), and \(T\) counts the
changes of parity in the ordered \(M_i\), then
\[
                             d\le\ell-T.                     \tag{2}
\]
For an actual highest-weight block the right hand side is one
plus the number of odd Dynkin labels in the block.

### Moment and polynomial relations

Denote the columns of values of \(z^i\) and \(t^z z^i\) on
the nodes by \(A_i,B_i\). Write \(A_{<h}\) for the columns
with indices \(0,\ldots,h-1\), and similarly for \(B\).
For any \(0\le k\le\ell\) we have
\[
             [A_{<\ell-k},B_{<k}]\text{ invertible }
                         \iff \tau_k\ne0 .                   \tag{3}
\]
Indeed the rows \(M_i^j/\prod_{u\ne i}(M_i-M_u)\),
\(0\le j<k\), are an independent basis annihilating the
first columns, by leading coefficients in polynomial
interpolation. Pairing them with the last columns gives the
moment matrix. This proves all assertions about vanishing,
by the confluent Vandermonde formula at the two clusters.

Take \(G\) monic of degree \(a\) orthogonal to
\(1,z,\ldots,z^{a-1}\) under \(\mu\). It exists uniquely by
\(\tau_a\ne0\). Let \(j_0\) be the first index with
\(\mu(Gz^{j_0})\ne0\), so \(a\le j_0<\ell\) by
nonsingularity at \(\ell\). In the determinant \(\tau_{a+h}\)
use monic bases ending with \(G,zG,\ldots,z^{h-1}G\).
For \(1\le h\le j_0-a+1\) the two groups of basis vectors
are orthogonal. The bottom block
\([\mu(G^2 z^{i+j})]_{0\le i,j<h}\) is zero for
\(i+j<j_0-a\), with nonzero constant value on that
antidiagonal. Thus the first nonzero determinant after
\(\tau_a\) is at \(b=j_0+1\).

Interpolate the values \(t^{M_i}G(M_i)\) by a polynomial
\(R\) of degree less than \(\ell\). The first nonzero
moment occurs at \(\ell-1-\deg R\), again by interpolation.
We have proved
\[
        t^{M_i}G(M_i)=R(M_i),\qquad
        \deg G=a,\quad\deg R=\ell-b=P-s .                    \tag{4}
\]
When \(t<0\), delete any nodes where \(G\) and \(R\) both
vanish, say \(u\) of them. The remaining parity changes
number at least \(T-2u\). Divide both polynomials by the
product of these \(u\) linear factors. The product of the
resulting polynomials has alternating signs at each remaining
parity change, so
\[
                   T-2u\le a+\ell-b-2u .
\]
This proves (2). The sign argument works over any real closed
field. The deletion is essential. One cannot in general divide
(4) by \(G\) at every node.

### The common flag and the determinant

Use the subspace spanned by
\(A_{<P-s},B_{<Q-r}\), of dimension \(\ell-d\) by (3) at
\(a=Q-r\). Give an \(A_i\) column adjusted index \(i-(P-s)\),
and a \(B_j\) column adjusted index \(j-(Q-r)\). Modulo
this subspace the successive columns \(A_{P-s+h}\),
\(h=0,\ldots,d-1\), give a basis, again by (3).
By multiplying (4) by \(z^h\), the column \(B_{Q-r+h}\)
equals the nonzero leading coefficient of \(R\) times
\(A_{P-s+h}\) modulo all earlier columns. Thus the span of
columns of adjusted index at most \(h\) has dimension
\(\ell-d+1+h\) for \(-1\le h\le d-1\).

In a Taylor determinant select distinct increasing jet indices
within each cluster and group the permutations of those indices.
After removing \(\Delta(X)\Delta(Y)\), the resulting term is
the determinant of the selected \(A_i,B_j\), divided by their
index factorials, times \(s_\gamma(X)s_\eta(Y)\) where
\[
 i_m=m-1+\gamma_{P+1-m},\qquad
 j_l=l-1+\eta_{Q+1-l}.
\]
This follows by expanding each exponential and using the
two Schur bialternants. The rest of the original denominator
is a unit, so the first nonzero degree is unchanged.

Relative to the baseline \(A_{<P},B_{<Q}\), the sum of
increases in the indices is \(|\gamma|+|\eta|\).
For a nonzero determinant the largest \(d\) adjusted indices
in increasing order must be at least \(0,1,\ldots,d-1\) by
the flag dimensions. The baseline largest \(d\) form
\(0,\ldots,s-1\) and \(0,\ldots,r-1\) combined. The other
sorted indices cannot decrease since every original slot
only moves up. Hence the cost is at least
\[
                    \binom d2-\binom s2-\binom r2=rs.
\]
At equality all negative slots are unchanged, as seen
successively from the lowest slot up, and the remaining
indices are precisely \(0,\ldots,d-1\). The \(s\) indices
chosen for the first cluster specify
\(\gamma\subseteq(r^s)\). Their complement specifies the
partition \(\eta=\gamma^*\) above. Indeed the successive
first-cluster indices are \(i-1+\gamma_{s+1-i}\), with
\(\gamma_{s+1-i}\) second-cluster indices before that slot.

Every such determinant is nonzero. By the flag its magnitude
up to sign is common, since there are always \(r\) last-cluster
columns in the quotient. The shuffle sign changes from the
empty \(\gamma\) by \((-1)^{|\gamma|}\). The factorials relative
to the baseline contribute \((P)_\gamma(Q)_{\gamma^*}\).
This proves (1), with noncancellation also clear on setting
\(Y=0\). It proves the order in all spatial variables without
having to infer it from the order along a single curve.

A useful additional check is that the ordinary Laplacian of
(1) is nonzero whenever \(rs\ge2\). Normalize the tangent
to take value one at \(X=\mathbf1,Y=0\). The tangent is
invariant by common translation, by homogeneity of the original
quotient. At this point the first-cluster second derivatives
come from \(s_{(r^s)}(X)/s_{(r^s)}(\mathbf1)\), the other
diagonal second derivatives from
\(s_{(s^r)}(\mathbf1-Y)/s_{(s^r)}(\mathbf1)\).
Each sum of diagonal derivatives is nonnegative by the
nonnegative monomial coefficients, and one is positive since
one rectangle has width at least two and its highest monomial
occurs. Common translation invariance identifies this ordinary
Laplacian with the one on the sum-zero space.

## 2. Three odd labels force the two-by-two rectangle

The [multiplicity-three exclusion](A_STRICT_PARITY_CUBIC.md)
gives \(m\ge4\) for the full real face at a higher-height
competitor. The face character, apart from a monomial, is the
product of the block alternant quotients. Every zero block
needs both signs, by positivity on one sign. For a block
with \(o\) odd labels, formula (8a) of the
[parity bound](A_STRICT_PARITY_MULTIPLICITY.md) allows a
remaining sum \(o+1\) to distribute on its actual clusters,
with capacity the size of each cluster. The resulting bound
is the integer part of half the sum of the squares.
For \(o=0,1,2\) one gets at most \(0,1,2\) respectively,
by using as many clusters as possible and distributing any
extra unit in a cluster with capacity. At \(o=3\) and at least
three clusters the bound is at most three, by distributing
\(2,1,1\) or \(1,1,1,1\). Thus at most three odd labels
in the entire competitor force a unique zero block, carrying
all three, at exactly two values of opposite sign. Scale its
first value to one. By (2) its \(r+s\le4\). Since \(rs\ge4\),
\[
                     r=s=2,\qquad m=4,\qquad P,Q\ge2 .
\]

There is **no** such \(2+3\) quartic at actual real letters.
For \(Q=2,P=3\), (4) would read \(t^{M_i}=R(M_i)\) for
a linear polynomial of degree exactly one. At least three
of these five nodes have one parity. If \(t=-1\), the same
value at three nodes contradicts linearity. Otherwise the finite differences of
\(|t|^m\) at consecutive integer indices strictly increase,
so this exponential or its negative cannot agree with a
linear polynomial at the three indices. For \(P=2\)
interchange the two clusters and invert \(t\).

By contrast \(P=Q=u\ge2,\ t=-1\) can occur in every size.
Take shifted exponents beginning at zero with gaps consisting
of \(u-2\) pairs \((3,3)\), followed by three gaps 2.
Exactly \(u-2\) nodes are odd. For the monic polynomial
\(G\) with roots precisely those odd nodes one has \(R=G\)
in (4). To check the gap independently, on degrees below
\(u-2\) the moment form is the sum over the odd nodes of
their evaluation forms with nonzero weights
\(-2/\prod_{j\ne i}(M_i-M_j)\). Indeed the untwisted
moment vanishes through degree \(2u-2\). Evaluation on
the \(u-2\) nodes is invertible, so \(\tau_{u-2}\ne0\)
and the first nonzero moment of \(G\) is at \(u+1\).
Hence \(a=u-2,\ b=u+2\). This also exhibits the common
node issue in (4). These are actual face zeros, without
any assertion that a competing arc exists through them.

## 3. The quartic in centered coordinates

Put \(z=\bar X-\bar Y\), with bars denoting the two arithmetic
means, \(x_i=X_i-\bar X,\ y_j=Y_j-\bar Y\). Set
\[
          U_k=\sum_i x_i^k,\qquad W_k=\sum_j y_j^k,\qquad
                c_P=\frac1{P(P^2-1)},\quad c_Q=\frac1{Q(Q^2-1)} .
\]
After normalization to \(F(\mathbf1,0)=1\), (1) becomes
\[
\begin{split}
 F={}& z^4-6z^2(c_P U_2+c_Q W_2)-4z(c_P U_3-c_Q W_3)\\
     &+3c_P U_2^2/P+3c_Q W_2^2/Q
                  -6(PQ-1)c_Pc_Q U_2W_2 .                    \tag{5}
\end{split}
\]
For example \(12s_{22}=p_1^4+3p_2^2-4p_1p_3\) and
\(3s_{21}=p_1^3-p_3\) for power sums \(p_i\). Substitute
these in (1) together with \(2s_2=p_1^2+p_2\),
\(2s_{11}=p_1^2-p_2\), and use common translation to
put \(\bar Y=0\). This yields (5) with
\(F(X,0)=12s_{22}(X)/(P^2(P^2-1))\).

Here are the properties used below.

* At \(x=y=0,\ z=1\) the Hessian on the active block modulo
  common translation is nonsingular, positive on the mean
  difference and negative on the two centered spaces.
  Its quadratic form is
  \(12(dz)^2-12c_P\|dx\|^2-12c_Q\|dy\|^2\). Thus \(F\)
  uses all \(P+Q-1\) available variables. In particular
  \[
      \left.\Delta F\right|_{(\mathbf1,0)}
          =12\left(\frac1{P+1}+\frac1{Q+1}\right)>0,
  \]
  since the squared norm of \(dz\) is \(1/P+1/Q\).
* On the full sum-zero space, a regular weight linear form
  \(L(X)=\lambda\cdot X\) cannot divide \(F\).
  Extend both polynomials by common translation to independent
  coordinates. Any nonzero coefficient of \(L\) outside the
  active block suffices by individual degree. Otherwise at least
  one cluster of size three or more gives at least six distinct
  linear factors by permutations, fixing another nonzero
  coefficient in the other cluster. This uses regularity,
  hence at most one zero coefficient. For \(P=Q=2\),
  \(F=\prod_{i,j}(X_i-Y_j)\) by (5). None of these root
  factors is regular for \(n\ge5\). In particular a general
  \(v\in\ker L\) has \(F(v)\ne0\), even if its parameters
  are constrained to a nonempty real open chamber.
* Let \(\alpha=e_1-e_2\) within the \(P\)-cluster. On
  \(\alpha^\perp\) the normal second derivative is
  \[
     \frac{D^2F[\alpha,\alpha]}{-24c_P}
      =(z+x_1)^2-x_1^2-U_2/P+(PQ-1)c_Q W_2 .                 \tag{6}
  \]
  Indeed here \(x_1=x_2\), so the first derivatives of all
  centered sums in direction \(\alpha\) vanish, and the
  second derivatives of \(U_2,U_3\) are \(4,12x_1\).
  After the invertible change \(z\mapsto z+x_1\), the
  positive and negative ranks in (6) are \(Q,P-2\).
  Hence this quadratic has **no real linear factor**.
  For \(P=2\) its active part is positive definite of rank
  at least two. For \(P\ge3\) its rank is at least three.
  The unused directions, including the common translation,
  do not alter this conclusion. The other cluster gives the
  same statement with \(P,Q\) interchanged and \(z\) reversed.

One must distinguish a general normal from an arbitrary
regular vector. For example with \(P=Q=4\), take centered
letters \((1,-1,8,-8)\) and \((4,-4,7,-7)\). The means,
squares and cubes match, so (5) gives \(F=DF=0\) despite
distinct letters. Our argument below uses the wall test (6),
without any claim of a smooth quartic on the regular set.

## 4. Application at a moving contact

Use the scaled character \(g(X)=\epsilon^A\Phi(s\exp X)\),
\(G=Dg\), and the primary order \(\nu\) of the
[joint velocity chart](A_STRICT_ALTERNATE_RADIAL.md).
Let \(\sigma>0\) be the competing monomial height minus
the marked height \(A\). Write \(p\) for the **maximum pin
order**, the maximum of zero and all positive orders of
\(s_i/s_j-1\). We have \(p>0\) by the repeated clusters
above, and \(p<\infty\) by regularity of the output.
The center gradient is \(\lambda+\epsilon Y+O(\epsilon^2)\).
All character Taylor derivatives at the center have orders
at least \(-\sigma\), and
\[
     \operatorname{res}\epsilon^\sigma
                   \frac{D^4g(0)[X^4]}{4!}=\xi F(X),
                        \qquad \xi\ne0 .                     \tag{7}
\]
Indeed the scaled face supplies the coefficient at
\(-\sigma\). Its other block factors and the monomial
are units, so the multiplicity-four term is unchanged up
to a scalar. The letter \(X\) now includes all slots.

### Nonzero radial pairing or positive angular rank

When \(\lambda(w)\ne0\), use the
[projected primary test](A_STRICT_ALTERNATE.md). At its
positive displacement scale \(b>p\), the projected gradient
variation divided by \(\epsilon\) has a polynomial limit
of degree at least three. The Laplacian of this limit is
constant by (6) there and \(p>0\). The projection is
modulo \(\lambda\). In the full joint test with \(j>0\),
the same conclusions hold for the full gradient at \(b=c\).
For the constant Laplacian statement in this latter case,
differentiate the radial equation
\[
           \Delta g=\kappa g-d\cdot G,\qquad
      d(X)=\sum_{\alpha>0}
       \frac{s^\alpha e^{\alpha(X)}+1}{s^\alpha e^{\alpha(X)}-1}
                        \alpha .
\]
At displacement \(\epsilon^b X\), multiply the differentiated
equation by \(\epsilon^{2b-1}\). The only term that can
survive is \(-\epsilon^{2b-1}(Dd)\lambda\), since \(b>p\)
and the nonconstant gradient terms have order at least one.
The order of \((Dd)(0)\lambda\) equals \(-2p\) by the
strict negative sum of squares on pairing with \(\lambda\)
at the maximal pins. Integrality thus forces \(2(b-p)\ge1\).
The term that can survive is constant in \(X\).

In either case the cubic gradient term has order precisely
\(3b-\sigma\) before division, by (7). In the projected test
neither \(DF\) nor \(D\Delta F\) is lost under projection,
as they take values perpendicular to \(w\) since \(w\) is
constant on the active block, and \(\lambda(w)\ne0\).
All higher degrees have strictly larger order. Thus the
profile of degree at least three forces \(3b-\sigma=1\).
Its cubic part would have nonzero Laplacian by (5), a
contradiction.

### The purely radial motion at order one

Assume for the rest of this section that
\(\lambda(w)=0,\ j=0,\ c=1\). Let \(C\in(0,1)\) be the largest
order of the angular velocity columns alone and write
\[
 V(X)=\epsilon^{-C}\big(g(\epsilon^C X)-g(0)\big)-L(X),
 \qquad \eta=1-C,\qquad \delta=C-p .
\]
Denote by \(a_*\) the order of the nonconstant variation
of \(G(\epsilon^C X)\). The radial derivative identity
gives \(a_*\le C\). If \(a_*=C\), the
[second angular contact](A_STRICT_ALTERNATE_FOLD.md)
makes \([\epsilon^C] V\) divisible by \(L\) and of
degree at least four. By (7) its only possible degree
at least four is exactly four, with coefficient \(\xi F\),
since higher terms cost strictly more. Section 3 excludes this.

For \(a_*<C\) we give the reduction to the first three jets
at the pin, spelling out why the estimate also works with
one omitted coordinate and **every** central scalar order.
In particular there is no small-rank exception to this step.
The differential estimates of
[the earlier pin proof](A_STRICT_ALTERNATE_PINS.md), §1
through its (2), give
\[
        p<C,\qquad \delta\le a_*\le2\delta,\qquad
        \Delta\nabla V=-\epsilon^{2C}(Dd)(\epsilon^C X)\lambda
                                     +O(\epsilon^{a_*+\delta}).
                                                               \tag{8}
\]
The first nonzero coefficient of \(V\) is divisible by
\(L^2\), and if \(a_*<2\delta\) it is a nonzero scalar
multiple of \(L^2\). These estimates use the angular
family filling \(\ker L\) after including the slow motions
and \(w\), the weighted harmonic identity and the trace
bound. They precede the central-order hypothesis in that proof
and use only regularity of \(\lambda\). In particular all
\(V\)-coefficients below \(2\delta\) have constant Laplacian.

We use the iteration of the
[chord proof](A_STRICT_ALTERNATE_CHORDS.md), §4, with a
direct replacement for its cycle estimates. Write
\(V_m=[\epsilon^m]V,\ e=\lambda/\|\lambda\|,\ x=e\cdot X\).
We claim
\[
 \begin{gathered}
 V_m\in\langle x^2\rangle\quad(m<2\delta),\qquad
                     x^2\mid V_{2\delta}.
 \end{gathered}                                                \tag{9}
\]
If \(a_*=2\delta\) this follows immediately from (8)
and the first repeated factor. Otherwise write
\(V_{a_*}=\tau x^2/2,\ \tau\ne0\), and let
\[
 M=\min\{2\delta,\ a_*+\eta,\
              \text{first order of a term outside }\langle x^2\rangle\}.
\]
Thus \(a_*<M<1\). The radial identity (7) of the
earlier pin proof, with
\(w_\epsilon=-\epsilon\partial_\epsilon\log s,\
 f_\epsilon=\operatorname{pr}_{\ker L}w_\epsilon\), gives
\[
 \partial_{f_\epsilon} V
      =\epsilon^C A\|\lambda\| x
        -(e\cdot w_\epsilon)\partial_e V
                      \pmod{\text{orders greater than }M} .    \tag{10}
\]
In fact \(C+a_*>2\delta\) and the other displayed errors
there start at order one. Because \(e\cdot w_\epsilon=o(1)\)
and all lower coefficients are pure quadratics, (10)
makes \(\partial_w V_M\) a scalar multiple of \(x\).
On the formal flows of all the angular columns, scaled
to displacement order \(C\), the reduced displacements
together with translation by \(w\) fill \(\ker L\) densely
by the independence in §1 of the second angular contact.
On those flows \(x=O(\epsilon^\eta)\) and the gradient
of \(V\) is \(O(\epsilon)\). The earlier pure quadratics
have zero projected gradient identically. Hence the gradient
along \(\ker L\) of \(V_M\) vanishes on that dense family
by (10). Thus \(V_M|_{\ker L}=0\).

**This already gives \(\deg V_M\le3\).** Indeed by (7)
a fourth-degree term in \(V\) occurs at order \(3C-\sigma\)
and no higher degree can occur that early. If this order
were below \(M\), the corresponding coefficient would fail
to be a pure quadratic. If it were exactly \(M\), the
quartic \(F\) would vanish on \(\ker L\), contrary to §3.
This avoids any requirement on \(g(0)\) in the cycle test.

For clarity we specify the use of the angular reaction in §4
of the earlier pin proof. Put \(\theta=M-a_*\le\eta\).
In the same spatial coordinates \(Z+xe+y f_\epsilon\),
solve \(V_x=0\) after division by \(\epsilon^{a_*}\).
The leading lift is
\[
                    x=\epsilon^\theta(u(Z)+v y+o(1))
\]
where \(\deg u\le2\) by the degree bound just proved, and
\(v\) is constant by (10). No prescribed value or sign of
\(v\) is needed. In (9) of that proof the correction
\(-(e\cdot w_\epsilon)\partial_e V\) vanishes on this lift.
The other errors after the factor \(\epsilon^C\) are of
order greater than \(\theta\), since terms below \(M\)
are pure quadratics in the fixed normal variable and
\(M=a_*+\theta>\theta\). This also covers their radial
derivatives at fixed spatial variables. The Schur complement
estimate (10) there uses only the leading pure quadratic
and the strictly higher order of the third derivatives.
Consequently the two bounded-chamber arguments there
exclude \(\theta=\eta\) for every slope, and exclude
\(\theta<\eta\) when \(v\ne0\). In the latter argument the
slope need only be nonzero, as the second implicit
linearization is \(A\|\lambda\|v\).

Thus \(\theta<\eta,\ v=0\). This last equality means
\(\partial_w\partial_e V_M=0\), because the slope is minus
that constant divided by \(\tau\). The normal derivative
of \(V_M\) vanishes on the same reduced angular family since
earlier normal derivatives have orders at least
\(a_*+\eta>M\) there. It is invariant along \(w\), hence
\(x^2\mid V_M\). If \(M<2\delta\) its Laplacian is constant
by (8), so it is a pure quadratic. Indeed the Laplacian of
a nonzero cubic \(x^2 D(X)\), \(D\) linear, cannot vanish.
This contradicts the definition of \(M\) and proves (9).

Changing the scale of the second and third degrees in (9)
gives the identity **through degree three**
\[
 \epsilon^{-p}\big(g(\epsilon^p X)-g(0)\big)
  = L(X)+L(X)^2\big(h+D(X)\big)+o(1),                         \tag{11}
\]
with \(h\) a scalar and \(D\) linear. The regrading subtracts
\(\delta\) in degree two and \(2\delta\) in degree three.

## 5. The affine pin contradiction

Still in the last case, take any maximal pin
\(\alpha=e_i-e_j\). Set
\(d_\alpha=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\ne0\).
If the potential in (11) has a bounded limit in **all**
degrees, that limit is invariant under the affine reflection
\[
          X\longmapsto s_\alpha X-d_\alpha\alpha,\qquad
              s_\alpha X=X-\alpha(X)\alpha .                 \tag{12}
\]
Indeed at finite scale this is the actual interchange of
the two base letters using the corresponding scaled logarithm.
The Taylor coefficients of degree \(j\ge4\) at scale \(p\)
have orders at least \((j-1)p-\sigma\). This tends to infinity
and allows bounded translations before reduction. The scalar
subtracted at the center is independent of the increment.
A maximal pin belongs either to one of the active clusters
or entirely to an inactive block, since a pin requires equal
orders and equal leading values.

**If \(\sigma>3p\)** put \(b=\sigma/3>p\).
The potential at scale \(b\), with the analogous subtraction
and division by \(\epsilon^b\), tends to \(L+\xi F\) by
(7) and (11). Its Laplacian tends to zero. Indeed the radial
equation gives \(\epsilon^b(\kappa g-d\cdot G)\) at this
displacement. The scalar and gradient are bounded, the
drift has order at least \(-p\), and \(b>p\). This contradicts
\(\Delta F\ne0\).

**If \(\sigma<3p\)** the potential at scale \(p\) tends
exactly to \(R=L+L^2(h+D)\). The hyperplane \(L=0\) lies
in its zero set, with gradient constantly \(\lambda\)
there. Its reflected hyperplane is distinct and intersects
it. Indeed \(\lambda,s_\alpha\lambda\) are independent
since \(\alpha(\lambda)\ne0\) and the regular weight cannot
be proportional to a root. By (12) the polynomial vanishes
on both hyperplanes, hence its gradient vanishes on their
intersection. This is impossible.

**If \(\sigma=3p\)** the full limit is \(R+\xi F\).
When the pin is outside the active block, \(F\) is independent
of the two slots and the previous argument applies to \(R\).
For a pin within either active cluster, \(F\) is invariant by
the *linear* reflection. Comparing the degree-three parts
under (12) and using \(\xi d_\alpha\ne0\) gives
\[
              \partial_\alpha F
                  \in \big(L^2,(L\circ s_\alpha)^2\big).
\]
Indeed the cubic terms from the lower part are \(L^2D\)
and its linear reflection, while the shift of \(F\) gives
\(\xi d_\alpha\partial_\alpha F\). Differentiate once more
in direction \(\alpha\). On \(\alpha^\perp\cap\ker L\),
both linear forms vanish, so \(D^2F[\alpha,\alpha]\) would
vanish there. Its restriction to \(\alpha^\perp\) would
therefore have the real linear factor \(L|_{\alpha^\perp}\),
contrary to (6).

This eliminates all three height comparisons. The last
argument only needs (7), (11) and the real pin and radial
equations. It is usable at any other scale where the same
three-jet conclusion can be proved. The proof here does
not give (11) for \(c>1,\ j=0,\ \lambda(w)=0\), and it
does not treat higher face multiplicities by replacing the
quartic with a higher form. Although (1) controls the top
form at every two-cluster point, Taylor degrees between
three and that higher degree can contribute at a moving pin.

## 6. Independent checks

Run [the checker](tools/check_a_strict_parity_four.py) with
`python -B tools/check_a_strict_parity_four.py` from this directory.

* For twelve actual integral shifted exponent lists with
  \(P=Q=2,3,4,5\) and three odd labels, it verifies 426
  individual jet determinants through degree four. It uses
  ordinary powers \((1+X)^{M_i}\) and binomial coefficients
  instead of the logarithmic jets in the proof. Sixty
  independent Jacobi–Trudi expansions of the actual Schur
  characters recover the centered quartic and its zeros.
* It checks another 932 ordinary jet determinants on
  staircase examples through order nine, including a
  \(2+3\) point of order six with **four** odd labels.
  For the 64 length-five lists with gaps in
  \(\{2,3,4,5\}\) and exactly three odd labels, it excludes
  a triple negative root of the zeroth moment by a polynomial
  gcd and exact real-root counts. Such a triple root would
  be necessary for a quartic.
* Eight further tests with deliberately nongeometric row
  twists give 442 jet comparisons including unequal cluster
  sizes in (4). These verify the determinant argument only.
* It verifies the centered expression, root derivative,
  mean-point Laplacian and \(2+2\) factorization symbolically,
  recovers the regular singular vector in §3 and finds
  32 exact witnesses on the proposed pin hyperplane
  intersections, with and without a zero entry of \(\lambda\).

These tests are finite checks. The all-rank pin contradiction
uses the real rank and signature in (6), the three-jet
identity (11) and the actual affine symmetry (12).
