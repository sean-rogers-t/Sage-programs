# A minuscule line in the E7 Weyl marking

**Theorem (project deduction).** On a general Lie path over a
number field as in [the specialization theorem](E7_ALL_SPECIALIZATION.md),
take the smooth complete curve \(f:X\to Y\) of the 28
minuscule lines of E7. There are only finitely many
\(x\in X\) with \(k(x)=k(f(x))\) and degree \(d<30m\).
This is needed when the arithmetic Weyl marking is to be
retained as well as the actual inverses.

The principal obstruction in the proof is the degree-18
invariant. Just estimating the poles of two arbitrary
interpolants independently does not reach the stated bound.
We keep the **odd** polynomial multipliers of the marking
differential, and use the zeros forced on every interpolant
by the same graph. This avoids a rank-one lifting assumption
on the quadratic relations between odd generators.

## 1. The differential and the coordinates

Let \(\ell=(\omega_7,h)\), \(q=\ell^2\), and let \(P\) be
the product of the 27 roots pairing positively with the
minuscule weight, evaluated at a Cartan marking \(h\).
The weight stabilizer is \(W(E_6)\). Its product with the
central negation is the line stabilizer \(J\). The curve is
connected by full geometric marking monodromy, and \(q\)
generates its field over \(k(Y)\), since its 28 values are
distinct at a general parameter. We can discard finitely many
parameters so these values are distinct and nonzero.

For every odd homogeneous \(W(E_6)\)-invariant polynomial
\(\psi\) of degree \(a\), multiplication by \(\psi/P\) after
pullback takes
\[
               f^*\omega_Y((27-a)A)\longrightarrow\omega_X .
\]
Indeed \(P\) is fixed by the vector stabilizer and negated
by central negation. Simple poles over finite parameters on
the full marking cover are allowed, since each ramification
index there is two and inertia is a root reflection. The
order bound descends because a differential with a pole
stays singular on pullback. At infinity the general rescaled
Cartan direction gives the claimed twist. These assertions
use the general-position conditions in the path theorem.
For \(\psi=\ell\) this is a nonzero inclusion with twist 26.
The function \(q\) has poles bounded by \(2f^*A\). Thus
[the two-divisor argument](E7_ALL_SPECIALIZATION.md), §3,
already proves finiteness for \(d<24m\).

On the Cartan use basic invariants
\[
             \ell,\quad b_2,b_5,b_6,b_8,b_9,b_{12}
\]
for \(W(E_6)\) acting trivially in the first direction.
Subscripts are degrees. The E7 invariant degrees are
\(2,6,8,10,12,14,18\). This is the polynomial invariant
theorem and degree table in [Steinberg, Theorem 24](https://sites.math.washington.edu/~billey/classes/Hopf.algebra/bulletins/SpringerYaleNotes.pdf#page=137).
Generators may be taken over the split field by taking
homogeneous bases modulo products of lower degrees.
After inverting \(q\) the invariant ring for \(J\) is a
Laurent polynomial algebra in \(q\), polynomial in
\[
        b_2,\ b_6,\ b_8,\ b_{12},\ b_5/\ell,\ b_9/\ell .
\]
Its map to the E7 quotient is given by the seven basic E7
polynomials. It suffices to construct over \(k(Y)\) a point
in these coordinates with those prescribed values: it would
give a rational point on the generic fiber of the connected
degree-28 cover.

## 2. One graph through each of infinitely many primes

Suppose infinitely many primes \(D\) as in the theorem exist
with \(24m\le d<30m\). Write \(D'=f_*D\). Arrange that their
projections are pairwise disjoint and avoid all bad values.
If some \(|D|\) moves, take a canonical dependence on \(D\)
over \(k\). Its coefficients are all nonzero by conjugacy.
This case goes directly to §3. Otherwise use Mordell–Lang
as in [the specialization theorem](E7_ALL_SPECIALIZATION.md),
§2, and retain infinitely many rigid primes with moving sums
of each pair \(D+E\). A canonical dependence for each such
pair over \(k\) has full support, since each prime separately
has independent evaluations.

In the latter case we first produce \(r_D\in k(Y)\) through
the \(q\)-values on every retained \(D\), with
\[
 B_D=((r_D)_\infty-2A)_+,\qquad
 e_D=\deg B_D\le (2d-48m)/5<12m/5 .                       \tag{1}
\]
Here is the calculation following [the E6 quadratic interpolation](E6_ALL_MARKING.md),
§§3–5. On \(S=D'+E'\) use the multipliers \(\ell q^j/P\).
By residue duality the dependence gives
\[
   P_j\in H^0(Y,\mathcal O(S-(26-2j)A)),\qquad 0\le j\le12,
\]
with simple pole coefficients \(c_yq(x_y)^j\), \(c_y\ne0\),
for the chosen \(x_y\) over \(y\). The trivializations can
be taken over \(k\), and uniqueness follows from \(26-2j>0\).
Indeed the allowed residues annihilate the pullback tests by
the residue theorem and the dimensions agree by Riemann–Roch.

For the Hankel matrix \(P_{i+j}\), a three-row minor with
sum \(u\) of the row and column indices has at most simple
poles on \(S\), since the residue matrix has rank one. It
vanishes for \(u\le9\), by \(2d<(78-2u)m\). Two-row minors
belong to \(H^0(Y,\mathcal O(S-(52-2u)A))\). Set
\(K=P_0P_2-P_1^2\).

If \(K=0\), take \(r=P_1/P_0\). The three-row minors with
rows \(0,1,2\) and columns \(0,j-2,j-1\) successively give
\(P_j=P_0r^j\) for \(j=3,4\): the determinant reduces to
\(-P_0(P_j-P_0r^j)^2\). Thus \(r\) interpolates both primes
with pole excess over \(2A\) of degree at most
\((2d-26m)/4<8.5m\). For fixed \(D\), two such functions
agree at \(d\ge24m\) points and their difference has pole
degree less than \(19m\). Hence only finitely many \(E\) can
arise this way, since \(q\) is outside \(k(Y)\).

Otherwise put
\[
    R=(P_0P_3-P_1P_2)/K,\qquad L=(P_2^2-P_1P_3)/K .
\]
The three-row minors on \(0,1,j\) and \(0,1,2\) give
\(P_{j+2}=RP_{j+1}+LP_j\) through \(j=5\), including the
two initial equations by definition. The recurrence gives
\[
 (P_5P_7-P_6^2)/K=(-L)^5,\qquad
 (P_0P_7-P_1P_6)/K=R^5+4R^3L+3RL^2 .
\]
For the zero divisor \(Z_K\) of \(K\) as a section of
\(\mathcal O(S-48A)\), their pole bounds are respectively
\(20A+Z_K\) and \(10A+Z_K\). Thus \(R,L\) have poles
bounded respectively by \(2A+B,4A+B\) with
\(B=\lfloor Z_K/5\rfloor\). In fact for pole excesses
\(x,y\) above these two frames the first bound gives
\(5y\le\operatorname{ord}Z_K\). When \(2x>y\), the leading
term of the second is \(R^5\), and otherwise \(x\le y/2\).
Since \(B\) is rational of degree less than \(d\), it misses
both primes. Taking residues gives \(q^2-Rq-L=0\) at the
selected points.

For fixed \(D\) choose two distinct quadratics of this kind
as \(E\) varies. A fixed quadratic cannot hold on infinitely
many such primes since \(q\) has degree 28. Write
\(V=R_1-R_2,\ W=L_1-L_2\). Then \(Vq+W=0\) on \(D\).
Here \(V\) does not vanish on \(D'\), as a zero there would
force both differences to vanish identically by conjugacy and
their pole bounds. Moreover \(W^2+R_1WV-L_1V^2\) vanishes
on \(D'\) and has poles bounded by \(8A+3(B_1+B_2)\) of
degree less than \(22.4m<d\). Thus \(r_D=-W/V\) is an actual
root of the first quadratic, and the local root bound gives
\(B_D\le B_1\). This proves (1).

## 3. Zeros shared by all the interpolants

In the two-prime case keep infinitely many with a common
\(e_D=e\) and distinct \(r_D\), possible since a fixed
graph meets \(q\) in only finitely many points. Choose
\(D,E\) among them. Their graph functions differ everywhere
on \(D'\) by conjugacy and \(2m+2e<d\). Apply the dependence
on \(D+E\) with the differential multiplier
\[
                     \frac{\psi}{P}(q-f^*r_E).
\]
It kills the evaluations at \(E\). For every odd polynomial
\(\psi\) as in §1 of degree \(1+h\) use the same residue
duality to obtain
\[
     V_\psi\in H^0(Y,\mathcal O(D'+B_E-(24-h)A)).
\]
For the construction use \(h\le18\), with
\((24-h)m>e\). The coefficients on \(D'\) are a common
nonzero multiple at each point of the values of \(\psi/\ell\).
In the one-prime case omit \(q-f^*r_E\), use \(B_E=0\)
and replace 24 by 26. Denote the common twist by \(M\)
and the zero divisor of \(V_\ell\) as a section by \(Z\).
Thus
\[
             \deg Z=d+\deg B_E-Mm .
\]
It is disjoint from \(D'\), and \(V_\psi/V_\ell\) interpolates
\(\psi/\ell\) on \(D'\) with poles bounded by \(hA+Z\).

Use the following seven elementary ratios, corresponding to
\(\psi=\ell^3,\ell b_2,\ell b_6,\ell b_8,\ell b_{12},b_5,b_9\).
They have \(h\le12\). For each, in the two-prime case,
\[
             V_{\psi q^i}=r_D^i V_\psi\qquad(0\le i\le3).
\]
Indeed subtract \(r_D V_{\psi q^{i-1}}\) successively.
The difference has zero residue at \(D'\) and belongs to
\[
      H^0(Y,\mathcal O(B_D+B_E-(24-h-2i)A))=0
\]
since \(2e<4.8m<6m\). This also works for \(\psi=\ell\).
Consequently the zero divisors of both \(V_\psi\) and
\(V_\ell\) **as sections** contain \(3B_D\), by taking
orders in the last identity. Thus the excess poles of every
elementary ratio are bounded by the same effective divisor
\[
                     Z'=Z-3B_D .
\]
In the one-prime case put \(Z'=Z\). In both cases
\[
                    \deg Z'+\deg B_E<(M-18)m .                \tag{2}
\]
For two primes the left side is \(d-24m-e\), and for
one prime it is \(d-26m\). This is the strict estimate
that separate pole bounds would miss near \(d=30m\).

## 4. Lifting the coordinates without choosing a square root

For a monomial \(F\) of even total degree \(h\le18\) in the
basic weight-stabilizer variables, evaluate \(V_{\ell F}/V_\ell\).
It equals the result of substituting the seven elementary
ratios in the expression for \(F\) on \(q\ne0\).
Indeed first replace all occurrences of \(b_5,b_9\) by
\(\ell\), so that the initial monomial uses \(q\) and even
generators only. Build it by successive multiplications, then
replace the appropriate \(\ell\)'s one at a time by \(b_5,b_9\)
using the two ratios. At each intermediate step \(\ell F\)
is a polynomial, its relative degree never exceeds 18, and
the substitution is an identity: subtract the elementary ratio
times the previous \(V\) from the next \(V\). The difference
has zero simple-pole coefficients at \(D'\) and lies in
\[
            H^0(Y,\mathcal O(B_E+Z'-(M-h)A))=0
\]
by (2). This argument uses the common coefficients at the
chosen prime, so also gives linearity on homogeneous sums.
The interpolant for \(q\) is nonzero by its values on \(D'\).

For each E7 invariant of degree \(h\) the same construction
equals its prescribed value on \(Y\) times \(V_\ell\) before
division, by subtraction with pole bound \(hA\).
We obtain exactly the lift in §1, a contradiction. This
concludes the argument. It requires neither a generic square
root in \(k(Y)\) nor the assertion that the marking curve has
no points at all in the indicated degree range.
