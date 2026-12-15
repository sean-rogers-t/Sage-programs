# A fifth-order invariant in the E8 edge with E6 angles

This note proves the missing angular test on support \(78\),
pointed at 8. It is a deduction from the Weyl character formula
and the [E6 invariant degrees](https://arxiv.org/pdf/1808.01966#page=8).
In particular the vanishing of the cubic invariant does not
prevent a local irreducibility argument.

## 1. Statement and initial polynomial

On the E6 weight torus put \(\omega=\omega_6\),
\(P=\chi_\omega\), and take
\[
 Q=\chi_{n\omega}\quad(n\ge2),\qquad\text{or}\qquad
 Q=\chi_{(n+1)\omega-\alpha_6}\quad(n\ge3).
\]
**Proposition.** No divisor of positive spectral degree of
\(\det(zD^2P-D^2Q)\) is monic over the Laurent ring, even
on a connected finite torus cover and after inverting \(P\).
Rescaling the two Hessians by nonzero constants is harmless.

Use log variables \(x\) in the basis of simple coroots,
Cartan matrix \(C\), and \(q=x^tCx\). Let \(\mathcal W\)
be the 27 minuscule weights written as label columns. Define
\[
 T(x)=\sum_{\eta\in\mathcal W}(\eta^t x)^3\eta\eta^t .
\]
At identity \(D^2P=6C\). The constant Hessian of \(Q\) is
proportional to this one, say with factor \(z_0\).
The homogeneous invariant polynomials of degrees 3, 4, 5 are
respectively zero, multiples of \(q^2\), and multiples of
\(\sum_{\eta\in\mathcal W}(\eta^tx)^5\). The last polynomial
is nonzero by the moments below. Both the degree-four and
degree-five terms of \(Q-z_0P\) are nonzero, by §3.

Consequently, after a change \(z=z_0+cq+c'u\) with \(c'\ne0\),
the matrix of the pencil up to a constant scalar is
\[
       a(Cx)(Cx)^t+uC-T(x)+\text{terms of weight at least four},
                 \qquad a\ne0 .
\]
Here \(x\) has weight one, \(u\) weight three. Indeed
\(D^2q^2=4qC+8(Cx)(Cx)^t\), and the \(qC\) term has been
canceled. The correction \(cq(D^2P-6C)\) starts at weight four.
The first matrix term has rank one. The determinant initial
therefore has weight \(2+5\cdot3=17\) and is proportional to
\[
             B(u,x)=
          \det\begin{pmatrix}uC-T(x)&Cx\\x^t C&0\end{pmatrix}.
\]
Its leading coefficient in \(u\) is \(-\det(C)q\), so it is
nonzero. The weighted order eighteen term from taking six
degree-three columns is immaterial. In particular the fact
that the initial has spectral degree **five**, while the
pencil has degree **six**, does not give an extra local factor.

## 2. Absolute irreducibility

The following characteristic-29 certificate applies to the
integer polynomial \(B\).

* At \(x=(-4,-9,7,-6,9,2)\) one has \(q=0\) but the coefficient
  of \(u^4\) is 5. Thus the leading coefficient and the other
  coefficients have no common factor, since \(q\) has rank six.
* At \(x=(6,-11,10,5,-2,-4)\) the polynomial is
  \(14u^5+14u^4-9u^3-11u^2+12u-7\), irreducible over
  \(\mathbb F_{29}\). Since the degree is preserved and the
  polynomial primitive, this proves irreducibility over the
  prime field in all variables.
* At \(x=(5,12,12,-12,-13,8),\ u=14\), the equation holds
  with nonzero \(u\)-derivative. An irreducible polynomial over
  a finite field having such a point is absolutely irreducible.
  Otherwise every conjugate factor would vanish at that same
  rational point, contradicting smoothness.

This lifts to absolute irreducibility in characteristic zero.
For example use a number field of definition of a putative
factorization and a place over 29, rescaling the factors to
have unit Gauss norm. Each factor is homogeneous for the
positive weights, so neither nonconstant factor can reduce to
a constant. This proves the claim without a total-degree
specialization assumption. A second prime and a different
matrix check are in §4.

The completed local determinant is now irreducible, since
both nonunits in a factorization would have nonconstant
initials. At \(x=0\) the determinant specializes to a nonzero
constant times \((z-z_0)^6\). Thus any positive-degree monic
divisor takes all six roots. Indeed both it and a complementary
factor of positive spectral degree would vanish at that
point, because the leading coefficient of the pencil is a
unit there. Analytic logs are also local coordinates after a
finite isogeny. This handles both the completion and the
passage back to the Laurent polynomial question.

## 3. Uniform jet and pole tests

Along \(v=3\omega_6^\vee\), the frequencies of \(P\) are
\((-2,10),(1,16),(4,1)\), with multiplicities second.
The second, fourth and fifth moments are \(72,432,720\).
For \(M_j=D_v^jQ(1)\) the two required tests are
\[
                      M_4-6M_2>0,\qquad M_5-10M_2>0 .
\]
Along \(w=\omega_2^\vee\), the highest root, write \(s\)
for the parameter. The character is \(P=15+6(s+s^{-1})\).
Both Hessians split off the radial line by the Weyl group
of its perpendicular A5. There is therefore a rational root
\(D_w^2 Q/D_w^2 P\) on the line wherever the leading form is
invertible, in particular close to identity. At \(s=i\)
we have \(P=15,\ D_w^2 P=0\) and
\[
                              D_w^2 Q<0 .
\]
A monic equation for all roots, regular there, is impossible.
The rational identity continues along the line from identity,
and a power substitution on a finite cover preserves the pole.

Here are the degree bounds for these computations. Cancel the
perpendicular alternant along either line as in the
[half-spin proof](E7_ALL_BRANCH_SPIN.md), §4.
For \(a=v,w\) the sum runs over \(u\in W a\). Its terms are
\[
 (-1)^{\#\{\beta>0:(\beta,u)<0\}}
 s^{(u,X)}\prod_{\beta>0,\ (\beta,u)=0}(\beta,X)
\]
with shifted weight \(X\). This uses the shortest Weyl
representative moving \(u\) to \(a\), which preserves the
positive perpendicular roots. Divide by the corresponding
sum at \(\rho\). For \(v\), the perpendicular count is 20,
so the denominator has order 16 at one. The \(j\)th moment
has degree at most \(36+j\) in \(n\) by Taylor division.
For \(w\) the count is 15 and all nonzero absolute root
pairings are one or two. The denominator is nonzero at \(i\).
On each residue modulo four the second derivative has degree
at most 17 since the frequencies are integral affine functions
of \(n\).

The tests take 42 consecutive values for the first line and
18 per residue class for the second. All forward differences
from the first allowed argument are nonnegative for the two
jet differences and the **negative** of the pole numerator,
with positive first values. Thus Newton interpolation proves
the strict inequalities in the entire ranges. The jet degrees
are 20 and 21. Their initial values are \(18144,11520\) for
the first family and \(17363808,4276800\) for the second.
All eight residue polynomials have degree eight.

## 4. Independent reconstruction

~~~sh
python -B tools/check_e8_all_minuscule.py
python -B tools/check_e8_all_minuscule_review.py
~~~

The [first calculation](tools/check_e8_all_minuscule.py)
implements the short orbit sums and the bordered determinant.
The [second](tools/check_e8_all_minuscule_review.py) uses all
51,840 signed Weyl words represented by the distinct images
of the regular vector \(\rho^\vee\). It differentiates in
this regular direction to order 20 or 15 before taking the
line jets, so the two implementations need no common coset
or sign formula. On the root line it uses \(i\exp(iu)\),
which reverses the sign of the second derivative. It also
checks absolute irreducibility modulo 31 by *restricting*
\(T\) directly to \(x^\perp\) for the metric \(C\). At
\(q\ne0\) the characteristic polynomial there is the monic
normalization of \(B\), by a basis adapted to \(x\).
The prime-field quintic test uses Frobenius powers. For
primitivity, at a nonzero isotropic vector the \(u^4\)
coefficient is up to a nonzero factor \(x^tT x\), by the
first two terms of the inverse at \(u=\infty\).
The check finds this value nonzero.

The proposition supplies the exceptional terminal pencil.
No assertion about general E6 characters or general pencils
of invariant Hessians is needed.
