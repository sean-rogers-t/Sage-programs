# Growth gaps and the omitted entry in strict type A

This project deduction uses the Weyl character formula and the
[marked chart](A_STRICT_PARITY.md). Its inputs are the actual scalar
and its gradient at one displacement scale. It allows arbitrary
cancellations and collisions inside either group of letters.

**Conclusion for early angular motion.** Mark at height
\(A=A_\lambda\ge A_\mu\), where \(\mu\) is the competing strictly
dominant weight. In the situation of the
[pin-scale test](A_STRICT_ALTERNATE_CHORDS.md), §4,
the case \(c=1,\ j=0,\ \lambda\cdot w=0,\ a<C,\ 0<q_0\le p\)
is impossible, including when one entry of \(\lambda\) is zero.
This uses the [weighted second derivatives](A_STRICT_DEFORM_PIN.md).
The proof below excludes the last isolated growth pattern directly,
without any further assumptions on the jet at the pin scale.

## 1. Exchange across a growth gap

Use letters \(s_a\) of orders \(-w_a\). At a positive scale \(b\)
introduce independent variables \(X_a\) and replace \(s_a\)
by \(s_a\exp(\epsilon^b X_a)\). Use a common valued Puiseux
extension of residue characteristic zero allowing all powers.
The centered exponents in the Weyl numerator and denominator are
\[
 M_i=\mu_i+\rho_i,\qquad \rho_i=(n+1)/2-i.
\]
Common translation of all logarithmic coordinates is immaterial.
Write \(D_a\) for the logarithmic derivative in letter \(a\)
**before** the displacement is made. Valuations of series in
the independent variables use the least coefficient order.
There are only finitely many terms at any bounded order.
In particular initial polynomials multiply.

Suppose \(S\) consists of \(m\) letters of strictly higher growth
than its nonempty complement, and set
\[
 \alpha=\min_{a\in S} w_a-\max_{a\notin S} w_a,\qquad
 \Delta_m=M_m-M_{m+1}=1+d_m^\mu .
\]
We claim that if
\[
                       \Delta_m\alpha>(n-2)b,                 \tag{1}
\]
the logarithmic derivative of the displaced character satisfies
\[
     \frac{\sum_{a\in S}D_a\chi_\mu}{\chi_\mu}
                  =\sum_{i\le m}\mu_i+o(1).                  \tag{2}
\]
The right side is understood as a leading ratio at **generic**
\(X\). No assertion about the order of \(\chi_\mu(s)\) is
needed for this claim.

For a row set \(I\) of size \(m\), let \(d(I,S)\) be the
order of its minor on the columns \(S\) in the displaced
numerator. Equivalently, take the least determinant order
among the columns
\[
     v_{a,k_a}=\epsilon^{b k_a}
        (s_a^{M_i}M_i^{k_a}/k_a!)_{i\in I},\qquad a\in S .
\]
The distinct choices of \(k_a\ge0\) give distinct monomials
because the variables are independent. Each column slot
spans the row space by Vandermonde interpolation in degrees
\(0,\ldots,m-1\), so the minimum is finite and attained.

Replace a row \(j\in I\) by \(i\notin I\) to obtain \(I'\).
Expand a minimizing determinant along row \(j\). In a term
using slot \(a\), its entry has order
\(-w_a M_j+b k_a\). Up to sign the retained minor is the
determinant on \(I'\) with column \(a\) replaced by the
coordinate vector \(e_i\). Interpolate that vector from the
columns of slot \(a\) on \(I'\), in degrees \(0,\ldots,m-1\).
Indeed choose a degree-\((m-1)\) interpolant taking value
one at \(M_i\) and zero at the other exponents in \(I'\).
Multiply by \(s_a^{-M_i}\) and compensate the Taylor
scales and factorials. Thus all coefficients have order
at least \(w_a M_i-(m-1)b\). This proves
\[
  d(I,S)\ \ge\ d(I',S)
      +\min_{a\in S} w_a(M_i-M_j)-(m-1)b.                    \tag{3}
\]

If \(I\ne\{1,\ldots,m\}\), choose \(i\le m<j\) in the
above exchange. Apply (3) also to the opposite exchange
on the complementary minor. The original **product** of
minors has higher order than the exchanged product by
at least
\[
                 \alpha(M_i-M_j)-(n-2)b>0 .
\]
Only the ordered split can minimize among terms in the
Laplace expansion of the numerator. The derivative
\(\sum_{a\in S}D_a\) multiplies each product by the sum
of the exponents assigned to \(S\). Its leading ratio on
the numerator is therefore \(\sum_{i\le m}M_i\).

For the denominator the same exchange bound with unit
exponent gaps need not suffice. Use instead the centered
Vandermonde product. Its logarithmic derivative in this
direction has constant contribution
\(\binom m2-m(n-1)/2\) from internal factors and centering.
Each cross factor adds \(s_a/(s_a-s_{a'})\to1\) at the
displaced letters, \(a\in S,\ a'\notin S\). The limit is
\(m(n-m)/2=\sum_{i\le m}\rho_i\). Subtraction proves (2).

## 2. When the ratio gives a contradiction at the center

Write
\[
     g(X)=\epsilon^A\Phi_\mu(s\exp X),\qquad G=\nabla g ,
\]
with \(\Phi_\mu\) the competing character times a fixed
nonzero constant. Suppose that
\[
 G(0)=\lambda+O(\epsilon),\qquad
 g(\epsilon^b X)=\epsilon^{q_0}(\Gamma+o(1)),\qquad
       0<q_0<1,\quad \Gamma\ne0
\]
where \(\Gamma\) is **constant in \(X\)**. The scalar
hypothesis holds, for example, when \(\nu g(0)=q_0<b\)
and \(G(\epsilon^bX)\) is bounded. This follows by
integrating the displaced gradient, which acquires a
factor \(\epsilon^b\).

Then no growth gap can satisfy (1). Indeed (2) identifies
the initial polynomial of the actual scaled gradient sum
as the nonzero constant \(\Gamma\sum_{i\le m}\mu_i\) at
order \(q_0\). The prefix sum is strictly positive by
dominance and centering. Evaluating this polynomial at
\(X=0\) gives an order strictly between zero and one.
The prescribed gradient sum at zero has order zero or
at least one. This contradiction uses the scalar initial
polynomial, avoiding any specialization of a ratio at a
possible common zero.

## 3. Application to the isolated growth pattern

Under the hypotheses in the conclusion, the
[earlier pin estimate](A_STRICT_ALTERNATE_PINS.md), §1,
and its [extension](A_STRICT_ALTERNATE_CHORDS.md)
give \(0<p<C<1,\ a>0\). Thus \(b=C\) satisfies §2 since
\(q_0\le p\). By the [weighted argument](A_STRICT_DEFORM_PIN.md)
the only remaining possibility is a single omitted letter
with growth different from the common growth of all other
letters. There is just one gap \(\alpha>0\), with
\(m=1\) or \(n-1\).

The largest pole order \(H\) of an individual character
monomial must be at least \(A\) by the nonzero leading
gradient. The weight polytope, or the highest-weight
inequality after sorting the letters, gives
\[
 H=\alpha\sum_{i\le m}\mu_i,\qquad
 \sum_{i\le m}\mu_i\in\{\mu_1,-\mu_n\}.
\]
Both possible prefix sums are bounded by \(2A_\mu/n\).
Indeed
\[
 \mu_1=\frac1n\sum_i(n-i)d_i^\mu,\quad
 -\mu_n=\frac1n\sum_i i d_i^\mu,\quad
 2A_\mu=\sum_i i(n-i)d_i^\mu .
\]
Marking at greater or equal height therefore forces
\(\alpha\ge n/2\). Strictness gives \(\Delta_m\ge2\).
Condition (1) follows since \(C<1\), contradicting §2.

This argument needs no relation between the scalar
coefficient and the normal Hessian coefficient. For
**several** growth gaps it gives separate inequalities
\(\Delta_m\alpha_m\le(n-2)b\) under §2. These alone
need not violate the total height bound.

The [exact controls](tools/check_a_strict_deform_height.py)
compare independently computed minor orders, including
both isolated orientations, an interior cut and a tie
where the extreme derivative need not control the ratio.
The proof of the inequalities is the interpolation
argument above.
