# Reciprocal critical values with harmonic coefficients

This is a project deduction for [type A](A_STRICT_SESSION.md)
and an independent proof of the obstruction in
[the pole argument](A_STRICT_CONTACT_POLES.md). It addresses a
possible anisotropic scale. The [ordinary reciprocal cone lemma](A_STRICT_HARMONIC_CONE.md)
uses harmonicity, up to constants, in **all** variables. Here only
the coefficient polynomials in the transverse variables need be
harmonic. The conclusion is a precise exceptional shape.

## Statement

Let \(X=(X_1,\ldots,X_d)\) be real variables, \(d\ge1\).
Let \(P_i(X)\) be nonzero harmonic polynomials, at least one
nonconstant. Choose positive rational \(b_i\) and \(c\ne0\).
On a chamber of nonzero values put
\[
                h(P)=c\prod_i |P_i|^{-b_i}.
\]
Consider \(Q(X,t)\in\mathbb R[X,t]\) of degree \(m\ge1\)
in \(t\), with \(\Delta_X Q=0\). Suppose that, for general
\(X\) in a real open subset of the chamber, some complex
stationary argument in \(t\) gives \(h(P)\):
\[
                    Q_t(X,t)=0,\qquad Q(X,t)=h(P(X)).
 \tag{1}
\]
Write \(\Sigma(X)\) for a nonzero real multiple of the squarefree
part of \(\prod_i P_i(X)\).

**Theorem.** There are \(1\le N<m\), \(\beta=(m-N)/N\),
a polynomial \(T(t)\) of degree \(N\), and nonzero constants
\(a,C\), such that

* every prime \(D\mid\Sigma\) has
  \(\sum_{i:D\mid P_i}b_i=\beta\);
* \(\Sigma\) itself is harmonic;
* \(T^\beta\) is polynomial and, up to choices of nonzero scalars,
\[
      Q(X,t)= C T(t)^\beta
                 \left(1+\beta+\frac{\beta}{a}\Sigma(X)T(t)\right).
 \tag{2}
\]
The primitive irreducible stationary factor giving (1) can be
written \(\Sigma(X)T(t)+a\). The factor and \(T\) may initially
be taken over \(\mathbb C\).

In particular the conditions on the exponents persist for repeated
coordinates among the \(P_i\): the **sum** over each prime is what
is determined. They do not require the individual \(b_i\) to agree.
No harmonicity in \(t\) is assumed.

## Finite poles

Work over \(\mathbb C(X)\). Clear the powers in (1) by a common
positive integer. A resultant identity gives a common irreducible
factor, which we take primitive as
\(R=\sum_{j=0}^N R_j(X)t^j\), \(R_N\ne0\).
Here \(R\mid Q_t\), \(1\le N\le m-1\), and the cleared power
identity holds at every generic root. Every nonzero real harmonic
polynomial is squarefree over \(\mathbb C\), since this is true
of its top form by [harmonic orthogonality](A_STRICT_HARMONIC_CONE.md).
This applies to \(Q_m\), the top coefficient in \(t\), and to
each \(P_i\).

Fix a prime \(D\mid\Sigma\), and use the discrete valuation at
\(D\). Every root of \(R\) has a pole, since its stationary value
has pole order \(b_D=\sum_{i:D\mid P_i}b_i>0\). Thus \(D\mid R_N\).
By Gauss's lemma \(R\mid Q_t\) in the polynomial ring. Hence
\(D\mid Q_m\) and both top coefficients have exactly order one.
If the root pole orders are \(p_1,\ldots,p_N>0\), the constant
coefficient gives \(\sum p_i\le1\). In fact it is one, since
\(R_0\ne0\) and its order is a nonnegative integer less than one.
Every \(R_j,\ j\ge1\), has positive order by the elementary
symmetric functions of the roots. Comparing the constant and
remaining terms at each root now forces \(p_i=1/N\): for a
larger pole the top term is uniquely lowest, and for a smaller
one the constant is.

Write \(Q_t=R S\), with \(\deg_t S=m-1-N\) and top coefficient
a unit at \(D\). Reducing gives
\(\deg_t Q\bmod D=m-N\). At a root of \(R\), the terms of
\(Q\) of indices \(m\) and \(m-N\) have order
\(-(m-N)/N\). All intermediate terms have higher order by
the reduction, as do all terms of smaller degree. The two leading
terms cannot cancel, since their index-weighted sum must cancel
by \(tQ_t=0\). Thus \(b_D=(m-N)/N\).

There is no additional prime dividing \(R_N\). Otherwise primitivity
gives a root with pole at that prime. The leading coefficient
\(Q_m\) again has order one there. Since \(Q_t\) vanishes at
the root, the first term below degree \(m\) whose coefficient is
a unit must have positive index \(j\). If none did, the top
term of \(tQ_t\) would uniquely dominate. The same two-term
comparison then forces a pole of \(Q\), contradicting (1).
Consequently \(R_N\) equals \(\Sigma\) after constant scaling,
and \(\Sigma\mid R_j\) for every \(j\ge1\).

## The two uses of infinity

Set \(s=\deg\Sigma>0\). For a general real direction \(x\)
the absolute order of the stationary value at \(X=rx\), as
\(r\to+\infty\), is \(r^{-s\beta}\) up to a nonzero scalar.
This follows from the finite-pole identities, even on rays
outside the original chamber, by using the cleared powers.

We record a weighted observation. At any **real or complex**
constant \(t_0\), suppose a Puiseux branch has
\(t-t_0\sim c_0 r^\gamma\), \(c_0\ne0\), with \(\gamma\ne0\).
Give \(X\) weight one and \(u=t-t_0\) weight \(\gamma\).
For \(\gamma>0\) we use \(t_0=0\), and for \(\gamma<0\)
we will justify real centers or a replacement for them below.
If the weighted leading polynomial is squarefree away from
\(u=0\), its weight cannot be greater than \(-s\beta\).
Indeed if greater, that leading polynomial and its \(u\)-derivative
vanish at \((x,c_0)\) by (1), impossible for general \(x\).
It cannot be less by the known value order. It is enough to
use general \(x\) since there are only finitely many slopes of
the relevant univariate Newton polygons along general rays.

For a real center the required squarefreeness follows at once.
The leading polynomial is harmonic in \(X\), so setting \(u=1\)
gives a real harmonic polynomial. It is nonzero since terms with
different \(u\)-powers have different \(X\)-degrees. Any repeated
factor involving \(u\), other than \(u\) itself, would give a
repeated nonconstant factor after this specialization. Indeed
the factors are weighted homogeneous, also for negative rational
weights: multiplying highest and lowest forms in the integral
domain proves this after clearing the weights. A weighted
homogeneous factor specializing to a nonzero constant must be
a pure power of \(u\), by the distinct degrees just used.
The argument applies equally to a repeated factor over
\(\mathbb C(X)\) by Gauss's lemma.

For \(\gamma>0\) the top weight is at least \(m\gamma>0\).
Thus no generic root of \(R\) grows. Vieta's formulas show that
\(R_j/\Sigma\) is constant for \(j\ge1\), since these are
polynomials bounded on general rays. Likewise \(\deg R_0\le s\).
Thus
\[
                        R=\Sigma T(t)+a(X)
 \tag{3}
\]
for \(T\) monic of degree \(N\) with constant coefficients.
If \(\deg a=s\), its top form is a constant multiple of
\(\Sigma_s\). To see this, take the top form in \(X\) of \(Q\)
with \(t\) unweighted. Its degree is positive since
\(\Sigma\mid Q_m\). Any limiting root of \(R\) must give a
repeated zero of this top form in \(t\) at general \(x\).
Every repeated factor in \(t\) is independent of \(X\), as
specializing at a general real \(t\) gives a nonzero real
harmonic polynomial and hence a squarefree one. Thus the finite
limits belong to a fixed finite set, which proves the assertion
from (3). Absorb this constant into \(T\), so \(\deg a<s\).
Here \(a\ne0\) by primitivity.

### Nonreal limiting roots

One has to be more careful at a nonreal center. A complex
harmonic polynomial need not be squarefree. First \(R\) is real
in the chosen normalization. Otherwise \(R\) and \(\overline R\)
would be distinct irreducible factors of the real polynomial
\(Q_t\), giving \(\Sigma^2\mid Q_m\), impossible. Thus \(T\)
and \(a\) in (3) are real.

Let \(t_0\) be any root of \(T\) of multiplicity \(l\), and
write \(s'=\deg a\), \(c_*=(T^{(l)}(t_0)/l!)\ne0\).
Exactly \(l\) roots approach \(t_0\) at rate
\(\gamma=-(s-s')/l\). At general \(x\) their distinct leading
constants are **all** roots of
\[
                   c_*\Sigma_s(x)u^l+a_{s'}(x).
 \tag{4}
\]
This follows by scaling (3) and the simple roots of (4).
If the weighted top of \(Q(X,t_0+u)\) had weight above
\(-s\beta\), then (4) would divide it **twice** over
\(\mathbb C(X)\), by testing (1) on all those roots.
Cancel the content in (4). By Gauss's lemma the square of
this primitive polynomial divides the weighted top in
\(\mathbb C[X,u]\). Its leading coefficient in \(u\), up to
a nonzero constant, is
\[
              \frac{\Sigma_s}{\gcd(\Sigma_s,a_{s'})}.
\]
This is real up to scalar and nonconstant because \(s>s'\).
Its square would divide the nonzero leading coefficient of
the weighted top of \(Q\) in \(u\). That coefficient is
harmonic in \(X\), possibly complex. At least one of its real
and imaginary parts would be a nonzero **real** harmonic
polynomial divisible by the same real square, a contradiction.
This proves the weight equality for negative slopes without
assuming that all centers are real.

## Reconstructing the polynomial

Let \(e_{t_0}\) be the order of \(Q\) as a polynomial at the
constant root \(t_0\), over \(\mathbb C(X)\). The coefficient
at \(u^{e_{t_0}}\) has nonnegative degree in \(X\), so the weight
bound gives
\[
            e_{t_0}\ \ge\ \frac{s\beta l}{s-s'}.
\]
Summing over the distinct roots gives at least
\(s(m-N)/(s-s')\). On the other hand their total order is at
most \(m-N\): reduce the polynomial modulo any prime of
\(\Sigma\), where the surviving degree is exactly \(m-N\).
Thus \(s'=0\) and each \(e_{t_0}=\beta l\). It follows that
\(a\) is constant and \(Q=T^\beta B\) with \(T^\beta\)
polynomial and \(\deg_t B=N\).

At a root of \(R\), \(T=-a/\Sigma\). The cleared equality
of powers in (1) makes a positive integral power of \(B\)
a nonzero constant in the field \(\mathbb C(X)[t]/(R)\).
Since \(\mathbb C\) is algebraically closed, \(B=C\bmod R\)
for some nonzero constant \(C\). Thus \(B=C+L(X)R\).
At such a root \(T'\ne0\), since \(T\) there takes a
nonconstant value. Differentiating gives
\[
           0=\beta C+\Sigma T L=\beta C-aL .
\]
This gives (2). In particular the top coefficient of \(Q\)
is a nonzero constant multiple of \(\Sigma\), so \(\Sigma\)
is harmonic.

## A surviving model and the limitation

For \(P=(y,x)\) and \(h(P)=1/(xy)\) take
\[
                 Q=2(1+t)-(1+t)^2 xy .
\]
The stationary argument is \(t=1/(xy)-1\) on the positive
orthant. Here \(N=1,m=2,\beta=1\). The coefficients are
harmonic in \(x,y\), while the full Laplacian is \(-2xy\).
At \(t=0\) the [vertical example](A_STRICT_HARMONIC_CONE.md)
is recovered. Thus a change of scale that loses harmonicity
in one variable really can allow (1).

Applying this theorem requires the stationary-value identity on
an open set. It does not follow merely from a repeated factor
supported over a proper subset of the \(X\)-space. It also does
not settle the balanced scale where the \(P_i\) themselves
vary with \(t\).
