# The minuscule E6 marking over a general Lie path

## 1. A degree bound using residual intersections

Let \(Y\) be a smooth geometrically integral projective curve
over a number field \(k\), and \(A\) an effective divisor over
\(k\) of degree \(m>0\) with \(|A|\) base-point-free. Take a
general vector of functions in \(H^0(Y,\mathcal O_Y(A))\) with
values in the split E6 Lie algebra. Let \(f:X\to Y\) be the
smooth projective degree-27 marking curve for the orbit of
\(\omega_1\). The dual orbit gives the isomorphic covering,
by taking the opposite weight.

**Theorem (project deduction).** The points \(x\in X\) such that
\[
               k(x)=k(f(x)),\qquad [k(x):k]<20m               \tag{1}
\]
form a finite set. This holds over any fixed finite extension
of \(k\) as well. In particular a specialization of the marking
group fixing a minuscule weight occurs at most finitely often in
this range. No effectiveness or optimality is asserted.

The proof uses the three geometric properties below. They follow
from [the line proof](E6_ALL_SPECTRAL.md), §2, and
[general path transversality](E6_ALL_PATH_REVIEW.md), §2, with
the same meaning of generality. All three properties hold on
one nonempty Zariski open of the given path space.

1. The degree-27 cover is geometrically connected and generated
   by \(q=(\omega_1,h)\), where \(h\) is a Cartan marking.
   In particular \(q\) cannot satisfy an equation of degree
   two over \(k(Y)\). It is a section of \(f^*\mathcal O_Y(A)\)
   when viewed with its allowed poles.
2. There is an isomorphism
   \(f^*\omega_Y(16A)\simeq\omega_X\). Indeed use the pullback
   differential divided by
   \(\prod_{\alpha:\,(\alpha,\omega_1)=1}(\alpha,h)\). These
   16 factors are permuted by the stabilizer of the weight.
   The product has the ramification divisor as its finite zero
   divisor and has poles exactly \(16f^*A\).
3. Over a general geometric \(y\), the 27 values of \(q\)
   in the line \(\mathcal O_Y(A)_y\) are distinct. Over *each*
   \(y\), the sum of the ramification indices of the points
   with any one specified value of \(q\) is at most two. In
   fact three equal values among the 27 labels impose two
   independent linear conditions by equal norm and hence
   noncollinearity of three distinct weights. A general path
   avoids that condition, also along the reflection divisor,
   by the finite quotient and general transverse intersection.
   At an ordinary wall each switched pair counts twice for
   the corresponding ramified point. At poles use the
   regular semisimple leading direction, with all 27 values
   distinct after rescaling.

We will use canonical evaluations as in
[the interpolation proof](E6_ALL_INTERPOLATION.md), §2.
The extra steps are a quadratic recurrence, a second use of
the dependence after removing one prime divisor, and a residual
divisor of strictly smaller degree. This avoids assumptions
about the simple factors of the Jacobian.

## 2. Reduction to finding rational functions through the points

Suppose (1) fails and let \(d<20m\) be the **least** degree
for which infinitely many such points exist. Regard them as
prime divisors \(D\) on \(X\), with \(D'=f_*D\) prime and
reduced of degree \(d\). Keep a sequence with pairwise disjoint
images, avoiding the poles, ramification, and all exceptional
values in §1. We may assume \(d\ge15m\) by the
[marking interpolation bound](E6_ALL_LIE_REVIEW.md), §1,
using properties 1–2 with \(M=16,c=1\).

It suffices to find, for infinitely many \(D\), a function
\(r_D\in k(Y)\) such that
\[
 \begin{split}
        q(x)&=r_D(f(x))\quad(x\in D),\\
        B_D&=\big((r_D)_\infty-A\big)_+,\qquad
                 e_D=\deg B_D\ \le\ (d-15m)/12 .              \tag{2}
 \end{split}
\]
Here the positive part is taken coefficientwise.

Indeed \(q-f^*r_D\) defines a nonzero section of
\(f^*\mathcal O_Y(A+B_D)\). Let its zero divisor be \(D+R_D\).
There is no zero over \(B_D\), since there the pole of \(r_D\)
strictly exceeds the allowance \(A\). Thus
\[
        \deg R_D=27(m+e_D)-d<d,\qquad \deg R_D>7m .            \tag{3}
\]
The strict upper bound follows from
\(27(m+(d-15m)/12)<2d\), equivalent to \(d<27m\).
Outside a fixed finite set, every point of \(R_D\) has the
same residue field as its image, by the distinct values in
property 3. Indeed all geometric conjugates over the image
would have the same specified value. By minimality of \(d\)
the possible supports are finite, so the bounded effective
divisors \(R_D\) take only finitely many values.

Pass to a fixed residual divisor. Infinitely many distinct
functions \(r_D\) must occur, since a fixed graph has a fixed
finite intersection with \(X\). For two distinct functions
\(r_D,r_E\) the common zero divisor of the graph sections has
degree at most
\[
                          2(m+e_D+e_E).
\]
To check this locally, a common zero lies away from \(B_D+B_E\).
At its image \(y\) take the vanishing order of \(r_D-r_E\)
as a section of \(\mathcal O_Y(A+B_D+B_E)\). Upstairs the
minimum of the two vanishing orders is at most this order
times the ramification index. The sum of those indices is
at most two by property 3. Summing gives the bound, which
is less than \(7m\) by (2). This contradicts (3).
It remains to prove (2).

## 3. The canonical dependence

We recall the interpolation step including its field of
definition. For infinitely many primes \(D\) with \(|D|\)
moving, use a canonical evaluation dependence on each \(D\)
alone. Otherwise discard those finitely many, and by the
Mordell–Lang argument in [the interpolation proof](E6_ALL_INTERPOLATION.md),
§2, retain infinitely many primes with \(|D+E|\) moving for
**every** distinct pair. In that proof the image of the degree
\(d\) symmetric product in the Picard variety contains an
abelian translate on which infinitely many of the prime classes
lie. A sum of two such classes has infinitely many effective
decompositions if the translate is positive dimensional.
A fixed class with infinitely many prime divisors would already
move. This is the only arithmetic input beyond §2's lower
threshold.

In either case write \(S=D'\) or \(S=D'+E'\) accordingly.
By Riemann–Roch the canonical evaluations at the corresponding
points of \(X\) are dependent. Take a nonzero dependence **over
\(k\)**, using trivializations at these reduced divisors over
\(k\). Its coefficients are nonzero at every geometric point.
Indeed a zero on one prime forces zero on the full Galois orbit,
and in the two-prime case each of the primes by itself has
independent evaluations. Apply property 2 in local parameters
at \(S\), writing the resulting coefficients on \(Y\) as \(c_y\).
For \(0\le j\le 15\), use canonical sections obtained by
multiplying by \(q^j\) and pulling back differentials with
poles bounded by \((16-j)A\). By duality there are sections
\[
            P_j\in H^0(Y,\mathcal O_Y(S-(16-j)A))              \tag{4}
\]
whose simple-pole coefficients at \(y\in S\) are
\(c_y q(x_y)^j\), where \(x_y\) denotes the selected point above
\(y\). Indeed residues give the annihilator of the differential
evaluations, with equality by Riemann–Roch. The same local
parameters are used for all \(j\). The sections are unique since
\(-(16-j)A\) has negative degree. This also gives descent to
\(k\). In particular \(P_0\) has an actual simple pole at every
point of \(S\).

If \(S=D'\), for \(2\le j\le12\) the double-pole coefficients
cancel in
\[
           P_0P_j-P_1P_{j-1}\in
                   H^0(Y,\mathcal O_Y(S-(32-j)A))=0 ,
\]
since \(d<20m\). Therefore \(r_D=P_1/P_0\) interpolates on
\(D\), and \(P_{12}=r_D^{12}P_0\). The zero divisor of \(P_0\)
as a section in (4) has degree \(d-16m\), so
\(12e_D\le d-16m\). This proves (2) and settles this case.

Henceforth \(S=D'+E'\). We first obtain an interpolating graph
with a weaker pole bound and then improve it.

## 4. A recurrence on two primes

All three-row determinants from the matrix \((P_{i+j})\) with
distinct nonnegative row and column indices of total sum at
most eight vanish. In fact the simple-pole coefficient matrix
at each \(y\in S\) has rank one. Thus the determinant has
at most a **simple** pole there by multilinearity, since two
leading columns are proportional. For row and column sum \(u\)
it belongs to
\[
                   H^0(Y,\mathcal O_Y(S-(48-u)A))=0
\]
because \(2d<40m\). Likewise two-row minors with total index
sum \(u\) belong to \(H^0(Y,\mathcal O_Y(S-(32-u)A))\).
Put
\[
                      K=P_0P_2-P_1^2 .
\]

**Zero minor.** If \(K=0\), put \(r=P_1/P_0\). Then
\(P_j=r^j P_0\) through \(j=4\). Indeed for \(j=3,4\) take
rows \(0,1,2\) and columns \(0,j-2,j-1\) in the preceding
determinant. Assuming the identity through \(j-1\), elimination
using the first row gives \(-P_0(P_j-r^jP_0)^2=0\).
Thus \(r\) interpolates both primes and has pole divisor bounded
by \(A\) plus an effective divisor of degree at most
\((2d-16m)/4<6m\). For fixed \(D\) there can be only finitely
many such \(E\). Two resulting functions would agree on \(D'\)
of degree \(d\ge15m\) and have difference of pole degree below
\(13m\), so all would be the same. Infinitely many such \(E\)
would then give \(q\in k(Y)\).

**Nonzero minor.** For every fixed \(D\) there are consequently
infinitely many \(E\) with \(K\ne0\). Define
\[
       R=\frac{P_0P_3-P_1P_2}{K},\qquad
       L=\frac{P_2^2-P_1P_3}{K}.
\]
The two initial equations and the minors on rows \(0,1,j\)
and columns \(0,1,2\), \(j=2,3,4\), give
\[
                  P_{j+2}=R P_{j+1}+L P_j
                                \quad(0\le j\le4).              \tag{5}
\]
Let \(Z\) be the zero divisor of \(K\) as a section of
\(\mathcal O_Y(S-30A)\), of degree \(2d-30m\).
Two more two-row minors give
\[
 \begin{split}
       (P_4P_6-P_5^2)/K &= L^4,\\
       (P_0P_6-P_1P_5)/K &= R^4+3R^2L+L^2 .
 \end{split}
\]
These follow immediately by (5), or by multiplying the first
minor by \(-L\) at each shift. Their pole divisors are bounded
respectively by \(8A+Z\) and \(4A+Z\).

Set \(B=\lfloor Z/4\rfloor\). We have the simultaneous bounds
\[
          (R)_\infty\le A+B,\qquad (L)_\infty\le 2A+B,\qquad
          \deg B\le e_*=(2d-30m)/4<5m/2 .                      \tag{6}
\]
For clarity at a point of multiplicity \(a\) in \(A\), put
\(x=-\operatorname{ord}R-a,\ y=-\operatorname{ord}L-2a\),
allowing \(-\infty\). The first minor gives \(4y\le\operatorname{ord}Z\).
If \(2x>y\), the leading term of the second quotient is \(R^4\),
so \(4x\le\operatorname{ord}Z\). Otherwise \(x\le y/2\).
This gives (6). The divisor \(B\) is defined over \(k\), so
its degree excludes every point of \(D'\) and \(E'\). Taking
simple-pole coefficients in (5) now shows that
\[
                  Q(T)=T^2-R T-L
\]
has the prescribed \(q\)-values as roots at all points of
\(D'+E'\).

## 5. From two quadratics to one graph

Fix \(D\) and choose two distinct such monic quadratics as
\(E\) varies. This is possible since a single quadratic on
infinitely many \(E\) would annihilate \(q\) in \(k(X)\).
Write the coefficients and bounds with subscripts 1 and 2.
Put \(V=R_1-R_2,\ W=L_1-L_2\). At \(D'\) one has \(Vq+W=0\).
The function \(V\) is nonzero and has no zero on \(D'\).
Indeed both \(V,W\) have pole degree at most \(2m+2e_*<d\),
and any zero of \(V\) on this prime would force both to vanish
there, hence identically. Define \(r_D=-W/V\).

The function
\[
                            W^2+R_1 WV-L_1 V^2
\]
vanishes on \(D'\). Its pole divisor is bounded by
\(4A+3(B_1+B_2)\), of degree at most
\(4m+6e_*=3d-41m<d\). Therefore it vanishes identically and
\(Q_1(r_D)=0\). At any point, the pole order of a root of a
monic quadratic is at most the maximum of the pole order of
the linear coefficient and half that of the constant term.
Thus \(r_D\) agrees with \(q\) above \(D'\) and
\[
                           B_D\le B_1,\qquad e_D\le e_* .
\]
We have obtained this weaker version of (2) for every remaining
\(D\), over \(k\).

## 6. Improving the pole allowance

Pass to infinitely many \(D\) of one common \(e_D=e\) and with
pairwise distinct \(r_D\). This is possible by the finite
intersection of any fixed graph with the curve. Choose any two
of them, \(D,E\). The function \(r_D-r_E\) has no zero at \(D'\),
since its pole degree is at most \(m+2e<d\) and both functions
are defined over \(k\).

Use again the canonical dependence on \(D+E\), now multiplying
by \(q^j(q-f^*r_E)\). The coefficients on \(E\) are zero. The
same duality as in §3 gives
\[
              V_j\in H^0\big(Y,\mathcal O_Y
                    (D'+B_E-(15-j)A)\big)
\]
with simple-pole coefficients
\(c_y (r_D(y)-r_E(y))r_D(y)^j\) on \(D'\).
Indeed the rational multiplier costs at most
\(f^*((j+1)A+B_E)\) in poles. Take \(0\le j\le l\) with
\((15-l)m>2e\). The coefficient of \(V_0\) is nonzero at
every point of \(D'\). For \(1\le j\le l\) subtraction gives
\[
            V_j-r_D V_{j-1}\in
            H^0(Y,\mathcal O_Y(B_E+B_D-(15-j)A))=0 .
\]
Consequently \(V_l=r_D^l V_0\). At each point of \(B_D\)
the excess pole order times \(l\) must be absorbed by the
zero divisor of \(V_0\) as a section. Hence
\[
                       l e\le d+e-15m .                        \tag{7}
\]
First \(e<5m/2\) allows \(l=10\), giving
\(9e\le d-15m<5m\). This makes \(l=13\) admissible and yields
\(12e\le d-15m\), precisely (2). The residual argument in §2
now proves the theorem.

The use of primes over \(k\) in §§4–6 matters. It prevents a
low-degree pole or zero divisor defined over \(k\) from meeting
only part of a chosen orbit. The argument does not require
\(Y\) rational or a single pole.

## 7. The root-line quotient also admits \(d<20m\)

The same-field finiteness in (1) also holds for the degree-36
marking of a root line. Here \(X\) denotes that quotient.
Use the stabilizer \(W(A_5)\times W(A_1)\), the last factor
acting on the root direction \(\alpha\). As in
[the marking computation](E6_ALL_LIE_REVIEW.md), §1, the
complement product gives
\(f^*\omega_Y(20A)\simeq\omega_X\).
The function \(q_2=(\alpha,h)^2\) has poles bounded by \(2f^*A\).
It generates the field on a general path since its 36 values are
distinct generically. We will interpolate all six basic polynomials
on the quotient. Their degrees are
\[
                             2,2,3,4,5,6 .
\]
Indeed use the square \(q_2\) on the root direction and elementary
symmetric polynomials on the sum-zero space with six coordinates
for \(A_5\). They are defined over the split field. Denote one
of them of degree \(j\) by \(b_j\), treating both quadratics
individually.

Suppose infinitely many primes with unchanged residue field
exist of degree \(d<20m\). The two-curve interpolation estimate
with \(M=20,c=2\) gives \(d\ge18m\). Each prime is rigid
because \(d<20m\) and the pullback canonical evaluations on its
image are independent. Keep the infinite set with moving sums
of pairs as in §3. First we show that for each \(D\) there is a
function \(r_D\in k(Y)\) interpolating \(q_2\) above \(D'\), with
\[
            B_D=\big((r_D)_\infty-2A\big)_+,\qquad
               e_D\le e_*=(2d-36m)/6<2m/3 .                   \tag{8}
\]

Here are the changes to §§3–5. Use \(P_i\) for the multiples by
\(q_2^i\), with \(0\le i\le9\) and \(16-i\) replaced by \(20-2i\).
The three-row minors vanish through total index sum 10 since
\(2d<40m\), using the degree \(2d-(60-2u)m\). The two-row
minors lie in \(H^0(Y,\mathcal O_Y(S-(40-2u)A))\). For \(K=0\)
obtain \(P_i=r^iP_0\) through \(i=5\) by the same elimination
with rows \(0,1,2\) and columns \(0,i-2,i-1\). The excess pole
degree is at most \((2d-20m)/5<4m\). Two such functions agreeing
on \(D'\) therefore coincide since \(2m+8m<d\). Only finitely
many \(E\) can arise this way.

For \(K\ne0\) obtain (5) for \(0\le i\le6\).
Now \(Z\) has degree \(2d-36m\) and the sixth shifts give
\[
       (P_6P_8-P_7^2)/K=L^6,\qquad
       (P_0P_8-P_1P_7)/K=R^6+5R^4L+6R^2L^2+L^3 .
\]
The second identity follows from the recurrence with first
terms \(1,R\). The two pole bounds are \(24A+Z\) and \(12A+Z\),
respectively. Thus \(R,L\) have poles bounded by \(2A+B,4A+B\)
where \(B=\lfloor Z/6\rfloor\), by the same order comparison
as in §4. The quadratic comparison in §5 now has pole degree
at most \(8m+6e_*<12m<d\). It yields (8).

Choose \(D,E\) with \(r_D\ne r_E\), possible by the same
nonconstancy as before. Their difference does not vanish on
\(D'\) by (8), rationality, and \(2m+2e_*<d\). Use the
canonical dependence on \(D+E\) multiplied by
\[
                     (q_2-f^*r_E)b_j^l,\qquad 0\le jl\le14 .
\]
This kills the coefficients on \(E\). The corresponding sections
are
\[
             V_{j,l}\in H^0\big(Y,\mathcal O_Y
                        (D'+B_E-(18-jl)A)\big).
\]
In particular \(V_{j,0}=V_0\) is the same for every polynomial,
with nonzero simple-pole coefficients on \(D'\). Its zero divisor
\(Z_0\) as a section has degree
\(d+e_E-18m<8m/3\). The ratio
\(u_j=V_{j,1}/V_0\) interpolates \(b_j\) and has poles bounded
by \(jA+Z_0\). For \(1\le l\le\lfloor14/j\rfloor\),
\[
       V_{j,l}-u_j V_{j,l-1}\in
       H^0(Y,\mathcal O_Y(B_E+Z_0-(18-jl)A))=0
\]
since \(e_E+\deg Z_0<10m/3<4m\). Thus we have the simultaneous
pointwise bounds
\[
                  (u_j)_\infty\le
                          jA+\frac{Z_0}{\lfloor14/j\rfloor}.
\]
For \(2\le j\le6\) we have \(j\lfloor14/j\rfloor\ge10\).

The basic E6 invariants, of degrees \(i=2,5,6,8,9,12\), are
weighted homogeneous polynomials of those degrees in the six
root-line invariants. Substitute the corresponding \(u_j\)'s.
Each resulting rational function has pole divisor bounded by
\(iA+i Z_0/10\). The prescribed E6 invariant on \(Y\) has poles
bounded by \(iA\). The difference vanishes on \(D'\), and
\[
                   12m+\tfrac{12}{10}\deg Z_0<18m\le d .
\]
Therefore all six equations hold identically. This gives a
rational point on the generic fiber of the root-line marking.
Indeed the invariant rings give precisely the finite map
\(V/(W(A_5)\times W(A_1))\to V/W\), evaluated at the prescribed
adjoint quotient. Such a point contradicts the connected
degree-36 cover over \(k(Y)\). This proves the root-line
assertion.

## 8. The normalizer of three orthogonal \(A_2\)'s

The bound \(d<20m\) in (1) holds here as well. Let \(N\) be
the normalizer in the Weyl group of this subsystem. As checked
in [the finite marking calculation](E6_ALL_LIE_REVIEW.md), §1,
the product \(D\) over the 27 positive roots outside the three
components transforms under \(N\) by the sign of the component
permutation. Its reciprocal has at most the permitted simple
ramification poles on the marking of the subsystem, apart
from this sign obstruction to descent.

The sign can be corrected at homogeneous cost **three**.
Write \(L_0\) for the sum of the three root lattices and \(Q\)
for the E6 root lattice. The index is three by determinants.
The discriminant group \(L_0^*/L_0\) is \(\mathbb F_3^3\) with
pairing given by the ordinary dot product up to a common factor.
The subgroup \(Q/L_0\) is an isotropic line for this pairing
since \(Q\) is integral. All three coordinates of a nonzero
element of this line are nonzero. Choose the three generators
so that the line is \(\ell=\langle(1,1,1)\rangle\). Then
\[
       Q^*/Q=\ell^\perp/\ell
                 =\{(x_1,x_2,x_3):\sum x_i=0\}/\ell .
\]
Every element of \(N\) acts on the three discriminant coordinates
by a permutation and signs, which must all be the same because
\(\ell\) is preserved. A permutation alone acts on the displayed
one-dimensional quotient by its sign, as is seen on any
transposition using the difference of the two exchanged basis
vectors. Every Weyl reflection acts trivially on \(Q^*/Q\)
because it changes a weight by a root multiple. Hence the
common coordinate sign equals the sign of the permutation.

For each factor take the cubic \(c_i\) given by the sum of
third powers of pairings with the three shortest weights in
the chosen generator class of its \(A_2\) discriminant group.
These three vectors form the standard triangle, and reversal
of the generator class negates all three. The cubic is nonzero
as is seen by evaluating at a vertex. Thus the nonzero
polynomial \(c_1+c_2+c_3\) transforms by exactly the same
sign as \(D\). The invariant quotient
\[
                         U=(c_1+c_2+c_3)/D
\]
gives the inclusion with \(M=27-3=24\), by the same
ramification and pole calculation as in the cited marking
argument. Use its degree-four polynomial
\(q=\sum_i u_i^2\) with \(u_i\) the sum of squares of the
three positive roots of component \(i\) evaluated on \(h\).
This is invariant under \(N\) but varies on a general Weyl
orbit, as checked there. The two-curve interpolation bound
now gives \(d<(24-4)m\), as claimed.

## 9. All remaining maximal subgroups of the marking

A finite computation gives the following useful summary for the
Weyl marking itself. For a general Lie path, up to finitely
many parameters of degree \(d<20m\), **if the marking subgroup
is proper then it is contained in the even Weyl subgroup**.
With \(d<18m\) even this possibility is excluded up to finitely
many exceptions. These statements concern the Weyl marking
alone.

Indeed the [checker](tools/check_e6_all_marking.py) computes the
maximal subgroups up to conjugacy in the 72-root action by
GAP. There are six classes. Their orders and numbers of
reflections are
\[
       (25920,0),\ (1920,20),\ (1440,16),\ (1296,9),\
       (1296,0),\ (1152,12).
\]
The first is the commutator subgroup and kernel of the Weyl
sign. The four with reflections are precisely the normalizers
from [the finite marking calculation](E6_ALL_LIE_REVIEW.md),
§1. Indeed each maximal subgroup normalizes its reflection
system, and those four types and normalizer orders are checked
there. Apply §§1–8 above, and for the \(D_4\) normalizer use
\(M=24,c=2\) as in the cited calculation, giving \(d<22m\).
As a further check, every nonempty closed reflection system
with at most six lines has its normalizer contained in one
of these four kinds of normalizer. The script verifies this
on all nine such orbits.

For the remaining subgroup \(H\) of order 1296 without reflections,
the dimensions of the invariants and Weyl-sign semi-invariants
for \(H\) on the Cartan in degrees 0 through 6 are respectively
\[
                  (1,0,1,0,1,1,3),\qquad(0,0,0,0,0,1,1).
\]
The script obtains the ordinary trace of \(w\) as
\(\sum_{\alpha\text{ root}}(\alpha,w\alpha)/24\) by the root
second moment. If \(a_i\) is the symmetric power trace in degree
\(i\), use \(a_0=1\) and
\(i a_i=\sum_{j=1}^i\operatorname{tr}(w^j)a_{i-j}\) from the
logarithmic derivative of the generating function. Average these
traces on \(H\), with or without the sign. These dimensions
hold over the split field, by linear algebra. There are only two
Weyl invariants in degree six up to linear dependence, from
the basic degrees. Thus choose an \(H\)-invariant sextic \(q\)
outside the Weyl invariants, and a nonzero relative sign quintic
\(P\). With \(\Phi=\prod_{\alpha>0}\alpha\) on the Cartan,
taking \(U=P/\Phi\) gives \(M=31\) since every reflection
moves the sheet. With \(c=6\) two-curve interpolation gives
\(d<25m\).

For the even subgroup, use the ordinary strict
[Song–Tucker criterion](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Song2.pdf#page=6)
as in [the interpolation argument](E6_ALL_INTERPOLATION.md), §4.
The double cover has \(72m\) simple branch points, giving
\(d<18m\). Finally a point preserving residue fields on any
larger curve has that property on intermediate covers. This
allows the reduction to maximal subgroups.

To reproduce, run from the borel directory with Python and GAP
installed, or append `--wsl` on Windows for GAP in WSL.

~~~sh
python -B tools/check_e6_all_marking.py
~~~

The script also tests the recurrence identities in §§4 and 7
on 540 choices with nonzero initial minor. Those tests are
finite checks of the formulas. The recurrences and divisor
inequalities give the uniform proofs.

## 10. The even Weyl subgroup at the endpoint \(18m\)

Let \(\Delta\) be the degree-72 Lie discriminant, restricting to
\(\prod_{\alpha>0}\alpha^2\) on the Cartan. The quotient by the
even Weyl subgroup is the double cover
\[
               f:X\longrightarrow Y,\qquad w^2=\Delta(x)
\]
with \(w\) in the line bundle \(\mathcal O_Y(36A)\) and the
Lie path \(x\) now viewed as a vector of sections. Constant
twists by a nonzero square class work as well. Its branch
divisor consists of \(72m\) distinct geometric points in
general position as in §1. This section and §11 show that the
same-field conclusion for this double cover includes \(d=18m\)
on **every** base \(Y\) under consideration.

### What infinitely many such primes would force

We have \(\omega_X=f^*\omega_Y(36A)\) by the branch section \(w\).
Let \(d=18m\). As in §3, every degree-\(d\) prime preserving its
residue field and avoiding ramification is rigid by canonical
evaluation on its image. If infinitely many exist, Mordell–Lang
provides a positive-dimensional abelian translate \(T\subset W_d(X)\)
containing a dense set of their classes, using a component of
their Zariski closure. Here \(W_d(X)\) denotes the image of
the degree-\(d\) symmetric product in the Picard variety.
Work now over the algebraic closure and use additive parameters
on \(T\). On an open there are unique effective representatives
\(D_t\), varying algebraically by the Abel map, with distinct
projections and no common point. Indeed a fixed point cannot
belong to infinitely many distinct prime divisors over \(k\).

For general \(t,u\) the projected divisors are disjoint and
\(|D_t+D_u|\) moves. Restrict canonical evaluations again
to pullbacks from \(\omega_Y(36A)\). The dimension of their
dependences is
\[
                     h^0(Y,f_*D_t+f_*D_u-36A)\le1 .
\]
Their degree-zero line bundle must therefore be trivial.
Thus \(f_*D_t\) has fixed class as \(t\) varies, and the sum
linear system is a pencil by Riemann–Roch. It has no base point
since deleting a point of \(D_t+D_u\) leaves independent
canonical evaluations by strict degree.

For general \(a\in T\) the map \(t\mapsto D_t+D_{a-t}\)
into that pencil has finite fibers on its domain, by finiteness
of the effective subdivisors of any one divisor. Thus \(\dim T=1\)
and \(T\) is an elliptic curve after a choice of origin. Properness
extends \(t\mapsto D_t\) everywhere. Its members are pairwise
disjoint. If \(D_t,D_u\) for \(t\ne u\) shared a point, the
unique member through this point of each general sum pencil
would give
\[
                     D_t-D_u=D_{a-u}-D_{a-t}.
\]
The positive part on the left is nonempty and would be fixed
in the general \(D_{a-u}\), impossible. Thus the incidence of
the family gives a degree-\(d\) morphism \(g:X\to T\).
Indeed the general \(D_t\) is reduced, every point in the
image lies in a unique member and the incidence projection
to \(X\) is generically one-to-one. Use characteristic zero
and extend the resulting rational map of smooth curves.

The image \(C\) of \((f,g)\) in \(Y\times T\) is birational
to \(X\), since the general \(D_t\) has distinct projections.
Its line bundle is \(L\boxtimes M\) for \(\deg L=d\),
\(\deg M=2\). In fact its restrictions to \(Y\times\{t\}\)
have fixed class by the preceding computation. After twisting
by the inverse of that class, pushforward and evaluation along
the \(Y\) fibers recover a line bundle from \(T\), by constant
\(h^0=1\) on the now trivial restrictions. Adjunction gives
\[
             p_a(C)=2g(Y)+2d-1=g(X)
\]
by Riemann–Hurwitz, so \(C\) is smooth. A degree-two line
bundle on the elliptic curve has a base-point-free pencil as
its complete system. In a basis \(s_0,s_1\) of those sections
the equation of \(C\) is \(a_0(y)s_0(t)+a_1(y)s_1(t)=0\).
The two sections \(a_i\) of \(L\) have no common zero and are
independent by irreducibility and the positive projection
degrees. Hence \(C\) is the fiber product of a degree-\(d\)
map \(v:Y\to\mathbb P^1\) and a degree-two elliptic covering
of \(\mathbb P^1\). Smoothness forces \(v\) unramified over
its four branch values by the local equation of the fiber
product. In particular the branch divisor of \(f\) must be
the **union of four fibers** of \(v\), each of degree \(18m\).

## 11. Branch motion excludes the four-fiber partition

Write \(\theta:Y\to\mathbb P(H^0(\mathcal O_Y(A))^*)\) for the
morphism of the complete linear system. Use the geometric family
of section vectors \(x\), before fixing a number-field member.
Let \(\mathcal D\) be the geometric generic set of zeros of
\(\Delta(x)\). We use two facts about the action on those zeros.

1. All ordered pairs of distinct points of \(\mathcal D\) with
   **distinct \(\theta\)-images** form a single orbit. Indeed
   the incidence over that open in \(Y^2\) is irreducible.
   Evaluations of the section vector at those two points are
   independently onto. Locally over the pair the condition is
   a product of two copies of the irreducible Lie discriminant
   with an affine space. For the discriminant irreducibility see
   [the polynomial Lie comparison](E6_ALL_AFFINE_REVIEW.md), §3.
   Restrict to the nonempty simple-root open. This proves
   transitivity on the specified pairs, also when \(\theta\)
   has degree greater than one onto its image.
2. There is a monodromy element moving at most \(2m\) points
   and taking one of these pairs to its reverse. Here is a
   rank-one construction. Choose a general Cartan section \(h\)
   so the zeros of the 36 positive roots are simple, disjoint
   for different roots, and away from the finitely many points
   where \(\theta\) has zero differential. Take a simple root
   \(\alpha\), a section \(u\) nonzero at all these zeros,
   and a general Lie section \(z\). With the usual normalized
   root vectors use the family
   \[
          x_t=h+u e_\alpha+t u e_{-\alpha}+t^2 z .
   \]
   At each zero of \(\alpha(h)\), up to a unit the discriminant
   before the \(t^2z\) term is
   \(\alpha(h)^2+4tu^2\). The remaining roots contribute a
   unit. This gives a square-root interchange of two zeros,
   since the added term has order at least two. The two
   nearby zeros have distinct \(\theta\)-images by local
   immersion.

   At a zero of \(\beta(h)\) for another positive root,
   \(\alpha(h)\ne0\). The first three terms can be analytically
   conjugated to a Cartan section locally since the \(\alpha\)
   block is regular semisimple. Its \(\beta\)-coordinate is
   a parameter on \(Y\) after allowing a moving origin in \(t\).
   In a transverse rank-one chart the local discriminant is a
   unit times \(a^2+4bc\), with \(a\) that diagonal coordinate
   before the perturbation and \(b,c\) the off-diagonal
   coordinates. The chart follows by conjugating away the root
   directions outside the rank-one centralizer, where the
   adjoint differential is invertible. The perturbation makes
   \(b,c\) both of order \(t^2\) with nonzero leading
   coefficients at the point, since \(z\) is general and
   evaluation there is onto. Using the perturbed \(a\) as
   parameter, the two roots are therefore analytic, separated
   by order \(t^2\), and no exchange occurs. These are all
   the zeros by total degree. A small loop around \(t=0\)
   produces just the \(m\) indicated swaps.

Suppose the four-fiber condition from §10 held for a general
section vector. We can work over the algebraic closure of the
coefficient field with a partition of \(\mathcal D\) into
four labeled fibers. Normalize the first three values to
\(0,1,\infty\). Any conjugate of the small-support element in
item 2 sends the partition and its function \(v\) to another
solution. The two degree-\(18m\) functions agree at no fewer
than \(54m-2m>36m\) points from the first three original
fibers. Distinct functions cannot do this, by the degree of
the pullback of the diagonal on \(\mathbb P^1\times\mathbb P^1\).
They coincide, so this permutation preserves every part of the
partition. By item 1, conjugates exchange any two points with
distinct \(\theta\)-images. Such pairs connect the whole set
because there is more than one image. This is a contradiction.

The four-fiber condition is constructible. For example on
the finite cover labeling the roots, each partition gives
four effective divisors. Require equality of their classes,
then that their four section lines in the common linear system
span a pencil, a rank condition after stratifying by \(h^0\).
This criterion suffices since the divisors are disjoint.
Absence at the geometric generic point therefore excludes
the condition on a nonempty Zariski open. This proves finiteness
at \(18m\), without assuming that the given complete linear
system separates all pairs of points.

## 12. Sharp threshold for the sign curve on a rational base

When \(Y=\mathbb P^1\), write \(N=72m\) and \(g=N/2-1=36m-1\).
On a general path, the sign double cover has just finitely
many points preserving their residue field in **every** degree
\(d<g\). After a fixed finite extension of constants it has
infinitely many in degree **exactly \(g\)**. These thresholds
concern this quadratic quotient.

### A single collision and the Jacobian

The monodromy on branch labels is doubly transitive by §11
because the complete degree-\(m\) system separates points.
We need a local degeneration with just one double zero and
all other zeros simple, in order to use the corresponding
single twist on homology. Start with \(h,u,\alpha\) as in
§11 and now use
\[
                   x_{\tau,a}=h+u e_\alpha+
                                    \tau u e_{-\alpha}+a z
\]
with \(z\) general. At \(\tau=a=0\) each zero of \(\alpha(h)\)
is an ordinary double zero of the discriminant section,
with nonzero transverse derivative in \(\tau\). Choose one of
them. Its persistence as a double zero, allowing the position
to move, determines \(\tau=\tau(a)\) holomorphically by the
implicit function theorem on the equation and its first
derivative. At every other zero of \(\alpha(h)\) the first
smoothing coefficient along this path is nonzero for general
\(z\), since \(\tau'(0)\) uses just its value at the selected
point and evaluations at two distinct points are independent.
Thus each such double zero splits. At a zero of \(\beta(h)\)
with \(\beta\ne\alpha\) positive, first diagonalize the
\(\alpha\) block for varying \(\tau\) as in §11.
The term \(az\) gives both off-diagonal \(\beta\)-entries
nonzero to first order in \(a\) at the point. Hence these pairs
split too. This gives the claimed single collision for small
nonzero \(a\), still transverse to variation of \(\tau\).
The construction includes \(m=1\).

A small transverse loop now acts on first homology by a twist
in the lifted arc between the two colliding branch points.
For clarity the local double cover has the node model
\(uv=t\). The annulus on a nearby fiber is glued to the two
outer boundary circles by the \(u\) and \(v\) coordinates.
As \(t\) winds once, their relative winding changes by one.
Each transverse crossing of the annulus therefore adds a core
circle with the crossing sign. On homology this is
\(x\mapsto x\pm(x,c)c\), where \(c\) is the lifted arc, the
core circle, and \((\, ,\, )\) is intersection. Outside the
collision the family is smooth across the disk and contributes
no further monodromy.

By conjugation we have such a transvection for a lifted arc
joining any two branch labels. Take \(N-2\) of them with one
common endpoint and all other endpoints distinct. Their
intersection matrix modulo two has zero diagonal and all other
entries one. Indeed interior crossings of two arcs give two
crossings of their lifts, while a shared endpoint gives one
by the local square-root coordinate. The matrix is invertible
since \(N-2\) is even. These classes thus span all \(2g=N-2\)
dimensions over \(\mathbb Q\), and pairwise have nonzero
intersection. Every subgroup of finite index in the monodromy
contains positive powers of each of the selected transvections.
A nonzero invariant rational subspace pairs nontrivially with
some selected class and hence contains it. It then contains
all of them. This proves irreducibility even after any
finite-index restriction.

The geometric generic Jacobian is consequently simple. Otherwise
a positive-dimensional proper abelian subvariety would spread
over a finite cover of a dense open of the coefficient space,
yielding a nonzero proper rational homology subsystem for a group
of finite index. Here the starting monodromy on curve homology
is also the monodromy of the Jacobian. Shrinking the smooth
base further surjects on fundamental groups by perturbing loops.

For each \(d<g\), the proper image \(W_d(X)\) in the geometric
generic Picard variety cannot contain a positive-dimensional
abelian translate. The [closed incidence argument](E6_ALL_LIE_REVIEW.md),
§2, spreads this exclusion to a nonempty open. This uses openness
of the exclusion of translates in the specified degree range,
without assuming that simplicity itself holds on an open.
Mordell–Lang now gives finitely many rational effective classes
in these degrees. Every prime divisor preserving its residue
field away from the branch set has distinct projections.
Its canonical evaluations are independent since
\(\omega_X=f^*\mathcal O(g-1)\) and \(d\le g\).
Thus each effective class of this kind has a unique divisor,
giving the stated finiteness over any fixed number field of
definition.

### Infinitude at the genus after extending constants

After a fixed finite extension there are Zariski-dense rational
points on \(\operatorname{Pic}^g(X)\). Here are details that do
not assume simplicity of the specialized Jacobian. First take
a field with a point of \(X\) and identify the torsor with its
Jacobian. On any positive-dimensional abelian variety over
a number field there is a nontorsion point over some finite
extension. Indeed cut out a curve and use a finite map of
that curve to the projective line to produce infinitely many
points of bounded degree. The torsion points of bounded degree
are finite. For instance at each of two good reduction places
of distinct residue characteristics the prime-to-residue
part of the torsion injects after reduction, by the étale
torsion scheme and properness. The residue degrees are bounded,
so the two reductions together bound the entire torsion order.
Now choose points inductively. If the identity component of
the Zariski closure of the subgroup already generated is proper,
take a nontorsion point on the quotient and lift it, extending
the field finitely as needed. The dimension of the closure
increases. This ends after finitely many steps and gives the
asserted density.

The degree-\(g\) Abel map is surjective by Riemann–Roch and
generically one-to-one. A general \(g\)-tuple has distinct
projections, avoids ramification, and imposes independent
canonical conditions by the preceding calculation. Its effective
divisor is therefore unique in its class. The open of such
classes contains infinitely many rational points over the
chosen extension. Their unique effective divisors are rational.
Every prime component preserves its residue field by the
distinct projections. If infinitely many of these divisors
were reducible, the finiteness below \(g\) would be contradicted.
Thus there are infinitely many prime divisors of degree \(g\)
preserving their residue fields.
