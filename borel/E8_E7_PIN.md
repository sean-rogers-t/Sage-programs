# The E7 character on the negative root half-turn and the E8 edge

## A parity formula for every E7 character

Use simply connected E7, roots of square length two and the highest root \(\theta=\omega_1\) in Bourbaki order. Write \(X=\lambda+\rho\) for any irreducible highest weight shifted by the Weyl vector. On the cocharacter \(\theta\) write \(y\) for the multiplicative parameter. At \(y=-1\), the order of the restricted character depends only on the Weyl orbit of \(q=X\bmod 2P(E_7)\). In the table \(R_q\) consists of the roots pairing evenly with \(q\).

| Representative for \(q\) | Number of classes in orbit | Positive roots in \(R_q\) | Order at \(-1\) |
|---|---:|---:|---:|
| \(0\) | 1 | 63 | 32 |
| \(\omega_7\) | 28 | 36 | 6 |
| \(\omega_6\) | 63 | 31 | 0 |
| \(\omega_5\) | 36 | 28 | 0 |

This is a deduction from the Weyl formula with small finite root computations. It places no upper bound on the labels.

### The moment as an alternating polynomial

By Weyl conjugation work with the indicated representative for the parity. Changing the shifted weight by a Weyl element changes at most the sign of the numerator. The positive roots perpendicular to \(\theta\) form D6. On the axis, cancel its denominator as in [the E7 moments](E7_AXIS_MOMENTS.md). Among positive roots pairing nontrivially there are 32 with pairing one and just \(\theta\) with pairing two. Hence the remaining denominator has a simple zero at the pin. Put \(y=-\exp u\). Up to one common nonzero constant, the odd derivatives of the remaining numerator at zero are the evaluations of the polynomials
\[
 M_{q,j}(X)=
 \sum_{\beta>0}
 (-1)^{\#\{\gamma>0:(\gamma,\beta)<0\}+\langle q,\beta\rangle}
 (\beta,X)^j
 \prod_{\gamma>0,\ (\beta,\gamma)=0}(\gamma,X)
\]
for \(j\) odd. Even derivatives vanish by the opposite root terms (or by evenness of the character and oddness of the denominator). Keep the parity signs **fixed** when viewing these expressions as polynomials.

The polynomial is alternating in \(X\) under the Weyl group of \(R_q\). Indeed in the full Weyl sum the sign insertion is the parity of the pairing with the transported \(\theta\). Right transport by a reflection of \(R_q\) leaves all these parity factors unchanged, while changing the determinant sign. Taking the transverse leading coefficient in the denominator cancellation preserves that alternation. The same argument works for variable \(X\), using the fixed sign insertion. Consequently \(M_{q,j}\) is divisible by the positive root product of \(R_q\), with invariant quotient. That product never vanishes at our regular \(X\).

The [exact root calculation](tools/check_e8_e7_pin.py) enumerates the 128 parity classes by simple reflections. For the four representatives in table order it verifies nonzero evaluations of \(M_{q,j}\) at the test vector \(\rho\) for \(j=33,7,1,1\), respectively. The test vector need not match the chosen parity. Only nonidentity as a polynomial is being tested. Since the degree is \(30+j\), all earlier odd derivatives are zero by degree in the first two rows. It remains to exclude cancellation of the indicated polynomials at **every** allowed \(X\).

* In rows one and three the quotient has degree zero.
* In row two \(R_q\) is the standard E6 on omitting node seven. The invariant linear quotient is a nonzero multiple of \((X,\omega_7)\). This is a strict half-integer because \(X\equiv\omega_7\bmod 2P\), \(2\omega_7\in Q\) and \((\omega_7,\omega_7)=3/2\).
* In row four \(R_q\) is full-rank A7, as checked by its simple chain. In the usual eight sum-zero coordinates the invariant cubic quotient is a nonzero multiple of \(\sum X_i^3\), by symmetric polynomials. The other roots have four entries \(1/2\) and four entries \(-1/2\). Indeed the E7 lattice extends the A7 root lattice with index two by determinants, hence by the unique order-two class in the A7 weight quotient. These are precisely its additional vectors of squared length two. Since differences of the \(X_i\) are even, write \(X_i=2t_i-T/4\) with \(t_i\in\mathbb Z\) and \(T=\sum t_i\). Pairing with any additional root gives an odd sum of four entries, so \(T\) is odd. Now
  \[
        \sum_i(4X_i)^3
          =512\sum t_i^3-192T\sum t_i^2+16T^3
          \equiv16\pmod {32}.
  \]
  The cubic cannot vanish.

Subtracting one for the denominator proves the table.

## Application to the E8 plane

Take the D6 plane obtained by omitting nodes 1 and 8. Here we treat its E7 edge at growth in the \(\omega_8\) direction for **strictly dominant E8**. In the E7 Levi the angular cocharacter is precisely its highest root \(\theta\). It gives value one on the first simple root and zero on the other six E7 simple roots. Work in orthogonal coordinates with inverse growth parameter \(t\to0\) and \(y=-\exp u\). A fixed radial multiplier is harmless. In these coordinates the restricted character is \(t^{-b}p(t,u)\) for \(b=(\lambda,\omega_8)\). The numerator \(p\) is analytic and even in \(u\), since the angular powers are integral and reflection in \(\theta\) preserves the radial coordinate.

Assume the nonparallel comparison hypotheses of the [D6 pin argument](E7_D6_PIN.md). In particular \(p\to0\), \(0<s=\operatorname{ord}_t p<b\), \(p_u/p\) tends to a nonzero constant and \(p_{uu}=O(p)\). The required first variation of
\[
                          p_u/(bp-tp_t)
\]
has order strictly between zero and \(1/2\). For the projected vertex comparison this follows because the exponent in the \(\omega_8\) direction is less than half the two-end sum (compare inverse Cartan rows), and the radial pole order is strictly smaller still. Both components in the orthogonal frame are nonzero on the regular projected vertex line. Under these hypotheses **the competing angular point cannot be the pin**.

Indeed grouping by left E7 cosets gives at the edge a unit times the top restricted character, with corrections starting at \(t^h\), \(h=l_8+1\ge2\). This follows from the first lowering in the orbit of the highest E8 root \(\omega_8\), necessarily at node eight. Thus order zero is ruled out and order six is excluded directly by the even-function lemma in the D6 pin argument.

For order 32 all retained shifted labels are even. If \(h\) too is even, factor by doubled arguments. The residual doubled character is nonzero at the squared angular identity after monomial removal. Exactly 32 positive roots in the Levi pair oddly with \(\theta\), so \(p=u^{32}\) times a unit, impossible under the derivative bound.

Suppose \(h\) is odd. Now \(X=\lambda+\rho\equiv\omega_8\bmod 2P(E_8)\). All nonleading cosets \(w\) of defect \((\omega_8-w^{-1}\omega_8,X)<2h\) have coefficient one at node eight in \(\omega_8-w^{-1}\omega_8\), hence also in \(\omega_8-w\omega_8\). Thus \(w\omega_8\) is a root of level one at that node. All 56 such roots project to the parity orbit of \(\omega_7\) in E7, as checked by the same script. Thus the associated shifted Levi weights, moved into the dominant chamber, all have pin order six. The first such coset, represented by \(s_8\), is unique at defect \(h\). Cancel the angular Weyl denominator in each coset before restriction. The non-Levi denominator after monomial removal is a unit. Hence
\[
        p=u^{32}V(t,u)+t^h u^6 W(t,u)+O(t^{2h}),
                  \qquad V(0,0)W(0,0)\ne0 .
\]
All errors are analytically divisible as displayed.

Let \(q=\operatorname{ord}_t u>0\). It is finite since \(p_u/p\) has nonzero limit. For \(26q<h\), the first angular derivative has order strictly smaller than \(p\). At equality the first two derivatives would both have to cancel at leading order. The equations are incompatible since the exponents 32 and 6 differ (divide each second derivative coefficient by its corresponding first derivative coefficient). For \(26q>h\), if \(4q<h\), the second derivative has order \(h+4q\), strictly less than the order of \(p\). Thus
\[
                         q\ge h/4\ge3/4 .
\]

Center at a nearest Puiseux root \(v\) of \(p_{uu}\) as in the [even-function lemma](E7_D6_PIN.md). There are exactly four roots, with multiplicities, of order strictly above \(h/26\). Indeed the Weierstrass degree is 30. Under \(u=t^{h/26}z\) the first scaled equation is
\[
           32\cdot31 V(0,0)z^{30}+6\cdot5 W(0,0)z^4=0 .
\]
It has 26 nonzero simple roots and a root of multiplicity four at zero. The inequality of orders excludes any root of smaller order. Each closer root has order at least \(h/4\) by comparing the second derivative terms again. The nearest choice is among these four, so \(v-u=O(t^{3/4})\). The four roots are stable under negation and Puiseux conjugation. Therefore \(v^2\) has degree at most two over \(\mathbb C((t))\). The proof of the even-function lemma now applies verbatim, preserving the values of \(p,p_u,tp_t\) to error \(O(t^{s+1/2})\) and excluding the conjugate \(-v\) by the nonzero limit of the odd ratio. This contradicts the required slow variation.

This pin calculation by itself leaves negative angular points **away** from the pin to be treated separately.

## A separate exclusion away from the pin, without rational scales

The [scaling proof](E8_SCALE_SESSION.md) for the remaining negative letters needs a nonzero derivative of the residual drift. Here is a direct arithmetic check that works even when the target homothety is an arbitrary positive real number. For \(y=-\exp v<0\), \(y\ne-1\), the derivative, up to nonzero scale, is
\[
               8\operatorname{sech}^2(v/2)-\operatorname{csch}^2 v.
\]
Its only possible zeros have \(y+y^{-1}=-17/8\). **No irreducible E7 character vanishes there** on the highest-root axis.

Indeed work above 11 with valuation normalized by \(v_{11}(11)=1\). Both roots are units, and
\[
                    (y-1)^2/y=-33/8
\]
gives \(v_{11}(y-1)=1/2\). Put \(z=\log y\) in the 11-adic field. We have \(v_{11}(z)=1/2,\ \exp z=y\), since \(1/2>1/(11-1)\). This time use the expansion at the identity, hence **no parity signs** in the Weyl sum. The coefficients of the canceled numerator, up to a common nonzero constant, are \(M_{0,j}(X)/j!\) at the odd powers \(z^j\), using the polynomials defined above. The first term is at \(j=33\).

Write \(\Delta(X)=\prod_{\alpha>0}(\alpha,X)\). Each polynomial \(M_{0,j}/\Delta\) has **integral** coefficients in Dynkin labels. In fact its numerator is integral and alternating, and the product of the primitive integral root linear forms is primitive by Gauss's lemma. In degree 33 the quotient is the constant
\[
                          70715340,
\]
computed simply by evaluating numerator and denominator at \(\rho\) in the [root verifier](tools/check_e8_e7_pin.py). It is an 11-adic unit. After dividing the entire series by \(\Delta(X)z^{33}/33!\), every subsequent term at \(j=33+2k\) has valuation at least
\[
        k-v_{11}\big((33+2k)!/33!\big)
        \ \ge\ k-\big((33+2k)/10-3\big)>0
                 \qquad(k\ge1).
\]
The bound tends to infinity. Here we used the elementary factorial valuation estimate and \(v_{11}(33!)=3\). Thus the initial unit survives **uniformly in \(X\)**, including when \(\Delta(X)\) is itself highly divisible. The same applies to the denominator by taking \(X=\rho\). This rules out a zero at either algebraic argument in characteristic zero.

The argument is useful more generally on rational root-system axes. After canceling the perpendicular alternant, divide the homogeneous alternating Taylor numerators by the full primitive root product. If the first nonzero quotient is a constant unit at a prime and the exponential factorials cost strictly less valuation than each additional power of the logarithm supplies, the entire family is nonvanishing there. The prime and radius must be checked for the chosen axis. For the trace-normalized joint E8 application there is also the independent [odd-degree residue argument](E8_HARMONIC_BOUNDARY.md).

