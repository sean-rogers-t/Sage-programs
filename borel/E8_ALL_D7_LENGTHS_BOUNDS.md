# Pin obstructions and smaller local ranks on the E8 root ray

This note sharpens two parts of the [D7 degree rule](E8_ALL_D7_LENGTHS.md)
using the [second and third coefficients](E8_ALL_D7_LENGTHS_JETS.md).
The results are project deductions. The uniform arithmetic
inequalities use elementary polynomial calculations over the
rationals with an exact [checker](tools/check_e8_all_d7_lengths_bounds.py).

Let \(T_N=BQ+R\), \(N=m+6\), at a singular zero of the
D7 face character. A pin is an **occupied** trace equal to
\(2\) or \(-2\). The contact order \(h_u\) at an occupied
trace \(u\) is the multiplicity of \(u\) as a root of
\(T_N-R\), so \(h_u=s_u+r_u\) in the earlier notation.
Let \(h\) be the sum of the contact orders at the pins,
zero if none.

**Theorem.**

* We have \(h\le5\). If \(h=5\), each free trace occurs
  once with \(h_u=2\), and \(C_2\ne0\). With just one pin
  and \(h=5\) there are at most three distinct free traces.
* If one pin has contact order at least four and there
  is no other pin, the two polar tests \(C_2,C_3\) cannot
  both vanish.
* The local rank \(\mu\) is at most **108** for every
  \(m\). When both tests vanish, it is at most **81**.
  Thus 81 suffices as the rank bound in every instance
  actually needing local norms. Neither number is asserted
  to be attained.

The proof uses the arithmetic of the orthogonal character,
including the exponent \(N\) being an integer. Formal
interpolation with arbitrary complex exponents would not give
the integrality argument.

## 1. Reducing the claims to polynomials of bounded degree

We may take \(N\ge8\). At \(N=7\) there is no singular zero
since the seven vector signs cannot balance. Use simultaneous
negation if needed to take the larger of the two prescribed
contact orders at \(+2\). This changes the trace remainder to
\((-1)^N R(-X)\) and does not affect the orders of polar
values. In particular the condition that both tests vanish
is unaffected. Let
\[
  D_0=(X-2)^p(X+2)^q,\quad p\ge q,\quad k=p+q,\qquad
  T_N=D_0 P+U,\quad \deg U<k .
\]
Here \(p,q\) are prescribed lower bounds on the orders;
write zero for an endpoint with no conditions. Then \(P\)
is monic integral, and \(U\) is integral. For fixed parity
of \(N\) its coefficients are polynomials over \(\mathbb Q\)
in \(N\). Indeed at \(2\) the Taylor coefficients of order
\(j\) are
\[
            c_j=\frac{2}{(2j)!}\prod_{i=0}^{j-1}(N^2-i^2).
\]
At \(-2\) they are \((-1)^{N+j}c_j\). The formula follows
from the Chebyshev differential equation. Interpolate to the
prescribed orders. The following four tests concern a
hypothetical **free** contact \(u\), therefore of order at
least two.

Write
\[
 \mathcal L=(X^2-4)\partial_X^2+X\partial_X-N^2,\qquad
 E_h(V)=(X^2-4)(V')^2-N^2(V^2-4h^2)
\]
for the operator and first integral, with scalar subscript
in \(E_h\) unrelated to contact order. Whenever \(R=V/b\)
with \(b\) a nonzero scalar, \(E_b(V)(u)=0\).

1. **Six endpoint conditions.** If \(h\ge6\), impose six
   of these conditions, \(k=6\). Necessarily \(R=U\).
   Take \(F=E_1(U)/D_0\) with its coefficient content in
   \(\mathbb Q[N]\) removed. The indicated divisibility
   follows from endpoint agreement with \(T_N\). Every
   possible free contact must satisfy \(F(u)=0\). Also
   an additional order at an endpoint would make \(F\)
   vanish there, including an additional occupied endpoint
   where no condition was prescribed.
2. **Five endpoint conditions and a triple free contact.**
   With \(k=5\), \(R=U+aD_0\). Then \(P'(u)=P''(u)=0\)
   at a contact of order at least three. Put
   \(J_0=\mathcal L U,\ J_1=\mathcal L D_0\).
   At \(u\), \(J_0+aJ_1=0\), so form
   \[
   (X^2-4)(J_1 U'-J_0D_0')^2
            -N^2\left((J_1 U-J_0D_0)^2-4J_1^2\right).
   \]
   Remove all polynomial factors \(X\pm2\), then the
   coefficient content. Call the result \(F\). Necessarily
   \(F(u)=0\), even if both \(J_i\) vanish at \(u\).
3. **Five endpoint conditions and zero quadratic test.**
   Take \(k=5\) and let \(\ell\) be the linear functional
   \(2N^2 C_2\) on remainders. Then
   \(b=\ell(D_0),\ V=bU-\ell(U)D_0\).
   If \(b\ne0\), we must have \(R=V/b\). Take
   \(F=E_b(V)/D_0\) with its coefficient content removed.
4. **A single pin of contact four and both tests zero.**
   Take \(p=4,q=0\). Here \(D=0,\ A\ne0\) in the
   spin notation of the cubic test. Thus \(24N^3 C_3/A\)
   is a linear functional \(\ell'\) on remainders. Solve
   \(\ell(R)=\ell'(R)=0\) for \(R=U+(a+dX)D_0\).
   Write \(b\) for the determinant using columns
   \(D_0,XD_0\) and put \(V=bR\) from Cramer's rule.
   If \(b\ne0\) use \(F=E_b(V)/D_0\) with content removed.

The finite range \(8\le N<250\) is checked over \(\mathbb Q\)
directly. In the first case \(P\) is squarefree and nonzero
at both endpoints. This excludes a free contact or an
additional endpoint order, so the seven slots cannot be
filled. In the second \(P'\) is squarefree. In the third,
either \(b=0\) with \(\ell(U)\ne0\) or \(P+\ell(U)/b\)
is squarefree. In the last \(b\ne0\) and \(P-a-dX\) is
squarefree. These tests need only univariate polynomial gcds.

## 2. A uniform arithmetic test for large labels

From now on \(N\ge250\). In every row of §1 the content
removed and the leading coefficient of \(F\) are nonzero,
and all required determinants \(b\) are nonzero. The precise
inequalities below are certified by coefficients after shifting
\(N\) by 250, as described at the end of this section.

Let \(g\) be the primitive integral minimal polynomial of
an alleged contact \(u\), with positive leading coefficient
\(b_0\) and degree \(d\le\deg F\le6\). In the first case
\(b_0=1\) since \(P(u)=0\). In the second, \(g^2\) divides
\(P'\) over \(\mathbb Z\) by Gauss's lemma. The top two
coefficients of \(P'\) are \(N-5,2(p-q)(N-6)\), so \(b_0\)
divides both. In particular \(b_0\le2(p-q)\) since \(p+q=5\).

In the last two cases \(b_0=1\) again. Here are details.
At these integer labels \(b\) is integral and \(V\) has
integral coefficients since \(U,D_0\) are integral.
We have \(|b|\le N^5\) and \(\|V\|_1\le N^{16}\).
The resultant of \(g(X)\) with \(Y-T_N(X)\) in the
variable \(X\) is primitive in \(\mathbb Z[Y]\). For
every prime, reduction gives up to sign the resultant for
the reduced polynomials, since the second polynomial has
unit leading coefficient in \(X\), even if the first drops
degree. The reduced \(g\) is nonzero and \(Y\) is independent,
so this resultant cannot vanish identically. Its leading
coefficient in \(Y\) has absolute value \(b_0^N\).
The resultant with \(bY-V(X)\) is proportional to the first
one over \(\mathbb Q\), since at every root \(v\) of \(g\)
we have \(T_N(v)=V(v)/b\). Its leading coefficient has
absolute value \(b_0^{\deg_X V}|b|^d\). By primitivity,
\[
                b_0^{N-5}\le |b|^d\le N^{30}<2^{N-5},
\]
so \(b_0=1\). Also every conjugate \(v=t+t^{-1}\)
with \(|t|\ge1\) satisfies
\[
  |t|^{N-5}\le 1+32 N^{16}<2^{N-5}
\]
by the same identity. Hence \(|v|<3\).

To finish, use the following polynomial \(w\) and form
\(H(Y)=\operatorname{Res}_X(F(X),Y-w(X))\).
Every conjugate \(v\) of \(u\) gives a root \(w(v)\)
of \(H\). The last column gives a forbidden range of
absolute values of **all** its roots.

| Case | \(w\) | Dominant index \(i\) of \(H\) | Forbidden range |
|---|---|---:|---|
| Six | \(X(X^2-4)\) | \(\deg H\) | \([1,\infty)\) |
| Triple | \(X^2-4\) | \(\deg H\) | \([1/(2(p-q))^2,\infty)\) |
| Quadratic | \(X^2-4\) | 3 | \([1,13]\) |
| Cubic | \((X-2)(3X-2)\) | 4 | \([1,55]\) |

In the last two rows \(|v|<3\) gives the required upper
cutoffs. Thus in all rows
\[
              b_0^{\deg w}\prod_{g(v)=0}|w(v)|<1 .
\]
This is the absolute value of an integer resultant, so
\(w(u)=0\). The value zero in the first row is excluded
by \(F(0)\ne0\), and \(F(\pm2)\ne0\) there also excludes
an additional pin order. The root \(2/3\) of the last
\(w\) is excluded by integrality. Only pins remain, contrary
to the assumed free contact. In the last three rows all
seven slots cannot be pins because the first row has
already ruled out six endpoint conditions.

**Verification of the inequalities.** The checker runs both
endpoint parities at every \(p,q\) with \(p\ge q>0\), and
the positive-endpoint formula alone when \(q=0\). Put
\(N=250+t\). The nonzero polynomials asserted above have
nonzero constant term and all coefficients of the same weak
sign. For \(H=\sum H_jY^j\), the forbidden interval
\([1/B_*,M]\) follows from
\[
 |H_i|>
       \sum_{j<i}|H_j|B_*^{i-j}
                  +\sum_{j>i}|H_j| M^{j-i}.
\]
The second sum is empty when \(M=\infty\). The checker
requires the leading side to have one weak coefficient sign
and checks the inequality coefficientwise in \(t\) using
absolute values of coefficients, strict at the constant
term. The bounds on \(\|V\|_1\) and \(|b|\) use the same
test against powers of \(N\). The exponential inequalities
hold at 250 and persist by comparing ratios of consecutive
terms. Thus the upper range is covered by finitely many
rational identities and inequalities, without an assumption
on heights of algebraic numbers varying with \(m\).

## 3. Four distinct free contacts cannot accompany a single pin of order five

By reflection put the pin at 2 and write \(z=X-2\).
The only configuration to exclude here already has four
distinct free contacts, each of order two. Thus \(N\ge13\).
Write \(K=N^2\), \(\rho=150/K\),
\[
 R(2+z)=\sum_{j=0}^4 c_j z^j+a c_5 z^5,\qquad a\ne1,
 \qquad P(2+z)=\sum_{j=5}^N c_j z^{j-5}.
\]
The exclusion \(a=1\) uses the six-condition result.
Each free contact is a zero of \(P'\).

**Disk estimate.** This derivative has no zero for
\(|z|\le\rho\). Indeed in the variable \(Z=z/\rho\) its
normalization \(P'(2+\rho Z)/c_6\) is
\[
    L_N(Z)=\sum_{j=0}^{N-6}
      d_j\prod_{i=6}^{j+5}(1-i^2/K)\,Z^j,\qquad
            d_j=\frac{(j+1)150^j\,12!}{(2j+12)!}.
\]
For \(13\le N<250\), let \(M\) be the inverse of \(L_N\)
through degree three. The checker finds
\(\|ML_N-1\|_1<1/3\). For larger \(N\) take
\(L_*=\sum_{j<12}d_jZ^j\) and use \(M=L_*^{-1}\bmod Z^4\).
This time
\[
 \|L_N-L_*\|_1\le
     \sum_{j<12}d_j \sum_{i=6}^{j+5}i^2/250^2+8d_{12}/7
\]
by positivity and \(d_{j+1}/d_j<1/8\) for \(j\ge12\).
The checker verifies \(\|ML_*-1\|_1\) plus \(\|M\|_1\)
times this bound is less than \(1/3\). This proves the
disk estimate.

On the other hand the first integral cannot have four
free zeros outside this disk. To see this, put
\[
 b_j=\frac{(j+1)c_{j+1}\rho^j}{c_1}\quad(0\le j\le4),
 \qquad t=\frac{(K-25)\rho}{90},\qquad A_*=\frac{at}{a-1}.
\]
Write \(B_0,\ldots,B_4=b_0,\ldots,b_3,a b_4\) respectively
and zero outside this range. Here \(b_0=1\), unrelated to
the minimal polynomial notation. We have
\[
 \mathcal L R=90 c_5(a-1) z^4(1-A_*Z)
\]
by Taylor cancellation. As \(E_1(R)'=2R'\mathcal L R\),
integration shows \(E_1(R)(2+\rho Z)/Z^5\) is a nonzero
scalar times \(G(Z)=\sum_{j=0}^5 g_j Z^j\), where
\[
                  g_j=\frac{B_j-A_* B_{j-1}}{5+j}.
\]
If four zeros have modulus greater than one, factor
\(G=(g_0+d Z)\prod_{i=1}^4(1-u_i Z)\) with \(|u_i|<1\),
allowing \(d=0\). Then
\[
 |d|\le |g_1|+4|g_0|,\quad
 |g_3|\le 6|g_1|+28|g_0|,\quad
 |g_5|\le |g_1|+4|g_0|.
\]
But the formulas give \(0<t<5/3,\ b_1\le25\),
\(175\le b_2\le188,\ 600\le b_3\le670,\ b_4\ge1100\)
by monotonicity from \(N=13\) to infinity. The third
coefficient bound implies
\[
     |b_3-A_* b_2| \le 8(25+|A_*|+28/5)<245+8|A_*|,
\]
so \(1.8<|A_*|<6\). Now
\(|aA_*|\ge |A_*|^2/(|A_*|+5/3)>0.9\). This gives
\(|g_5|>99\), while \(|g_1|+4|g_0|<6\), a contradiction.

## 4. Rank bounds

Use the [local rank product](E8_ALL_D7_LENGTHS.md) and the
earlier bounds on its exponents. For \(g\) distinct occupied
traces and \(p\) pins, order the pins first. Write
\(s_i\ge1,\ \sum s_i=7\) and \(\delta_i=r_i\) on pins,
\(\delta_i=r_i-1\) otherwise. We have
\(\sum\delta_i\le\min(g-2,3)\) for a nonconstant remainder.
The rank is
\[
    \prod_{i\le p}(1+2\delta_i)^{s_i}
              \prod_{i>p}(1+\delta_i)^{s_i}.
\]
Discard \(h=\sum_{i\le p}(s_i+\delta_i)>5\).
If \(h=5\), retain only singleton free entries with
\(\delta_i=0\), discarding \(p=1,\ g\ge5\) by §3.
The maximum of the remaining product is 108. For \(C_2=C_3=0\)
also discard \(h=5\) and \(p=1,\ h=4\), giving 81.
This is an integer maximization with at most seven positions,
included in the checker. Constant remainders have rank one.
No claim is made that each retained integer pattern is realized
by an angular point.

~~~sh
sage -python tools/check_e8_all_d7_lengths_bounds.py
~~~

### Arithmetic audit

An [independent checker](tools/check_e8_all_d7_lengths_bounds_review.py)
rebuilds the four obstructions at integer exponents from
Chebyshev division. It obtains the test functionals by Laurent
expansion after \(X=t+t^{-1}\). It takes 25 consecutive
exponents of each needed parity and interpolates separately,
using the unnormalized polynomials before removal of coefficient
content. Degree at most 22 in \(N\) suffices. Indeed \(U\)
has degree at most \(2(k-1)\) in \(N\), \(\mathcal L\)
adds at most two, and each jet functional adds at most two.
In the triple-contact test the two products in the eliminated
polynomial each have degree at most ten before squaring.
Division by the fixed endpoint factors does not change these
bounds. In that test the second checker divides by
\((X-2)^{p+1}\) and, if \(q>0\), also \((X+2)^{q+1}\).
The exact divisions at 25 samples already imply the
corresponding identities.

Instead of a resultant it takes the determinant of multiplication
by the resulting \(F\) in the quotient by \(w(X)-Y\), dividing
the modulus by its constant leading coefficient. The leading
power of \(N\) in the specified dominant coefficient alone
outweighs the sum of **all** other weighted monomials, each
taken in absolute value. The second checker verifies at
\(N=250\) that the competing terms total less than nine
tenths of the leading term. Their relative sizes are
nonincreasing thereafter. Large-label height bounds are
checked in the same monomial basis. Below 250 the checker
uses squarefreeness over finite fields with degree retained,
sufficient in characteristic zero.

For the disk estimate take the first twelve coefficients as
polynomials in \(169/N^2\) on the unit interval and let
the cubic inverse vary with that parameter. For integer \(N\)
the formally added terms past the degree of \(L_N\) are
zero. Bounding the coefficients of the product error by
their Bernstein coefficients on this interval and adding
the tail gives an upper bound less than \(0.278\). Finally
the second maximization uses partitions of the free slots
and distributes each available excess among the blocks.
The two enumerations agree on both rank bounds.

~~~sh
sage -python tools/check_e8_all_d7_lengths_bounds_review.py
~~~
