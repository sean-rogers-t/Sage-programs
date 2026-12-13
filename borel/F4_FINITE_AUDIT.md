# Independent finite check for the F4 width argument

**Scope.** The [width proof](F4_MIXED_EDGES.md) gives edge bounds
for the complement \(A\) of the distinguished Jacobian factor \(K\).
This note independently verifies the remaining finite exclusion.
It assumes the analytic edge bounds, the [vertex result](F4_MIXED_VERTEX.md)
and the forced factors from [the binomial argument, §1](WALL_F4_BINOMIAL_EXACT.md).
Under these hypotheses, in every case failing both end width tests,
\(A\) is exactly the forced factor up to a unit. Its critical
components therefore map into root lines.

The [independent replay](tools/check_f4_mixed_finite_independent.py)
uses the classical Freudenthal multiplicity formula and Weyl dimension
formula, integer weight moments and finite-field Frobenius gcds.
It uses no output of the [first computation](tools/check_f4_mixed_finite.py).
The reduction and the exclusion are project deductions.

## Finite range

Use ordinary labels \(d=(u,v,0,w)\) for \(h=1\), or the reversal of
that vector for \(h=2\), where \(u,v\ge1,\ w\ge0\). Write \(a(d)\) for
the simple coordinates, obtained by multiplying by the inverse Cartan
matrix in the width proof. In the same orientation, let the labels of
the centered orbit hull of \(A\) be \((p,i,0,0)\), denoted in ordinary
node order by \(b\). The edge bounds are
\[
 \begin{array}{c|cc}
 &p\le&i\le\\ \hline
 w=0&2+2[u\ \mathrm{odd}]&
      (h+1)[v\ \mathrm{even}]+2(h-1)[v\ \mathrm{odd}]\\
 w>0&2[u\ \mathrm{odd}]&
      [v\ \mathrm{even}]+h[v\ \mathrm{odd}].
 \end{array}
\]
If both end tests fail, \(a_j(b)>a_j(d)\) for \(j=1,4\).
At the end adjacent to the second active position this implies
\[
                 2u+3v+hw < 2p+3i \le 17 .
\]
Thus \(u\le6,\ v\le4,\ w\le11\). The checker enumerates this
box, tests both strict inequalities and imposes the forced lower
bounds below.

In simple lowering variables \(x\), if \(d_3,d_4\) are both odd put
\[
 F=\prod_{\beta>0\ {\rm short}}(1+x^\beta)^2,\qquad f=(0,0,2,2).
\]
Otherwise put \(F=1,\ f=0\). The forced factors divide the Jacobian
and have multiplicity at least two there. The simple prime \(K\)
cannot be among them. The product \(F\), centered by its highest
monomial, has orbit hull of labels \(f\). Indeed the sum of positive
short roots is \(a(f)\), and on each chamber the signs determine the
maximizing vertex of the product. By Minkowski addition the quotient
\(A/F\) has an orbit hull with dominant labels \(b-f\).
To see this, take the difference of the two support functions on the
dominant chamber and use Weyl invariance. Thus \(b\ge f\) entrywise.
If \(b=f\), the quotient has point hull and the conclusion follows.
The remaining candidates have \(b-f\ne0\).

## Why the specialization is conclusive

Write \(a=a(d)\). In the simple-root basis the normalized Hessian
determinant is the integer polynomial
\[
  J_0=\det\left(\sum_\mu m_\mu\,\mu\mu^t x^{a-\mu}\right)
\]
where the sum uses root coordinates and the full weight multiplicities.
Normalize \(A/F\) at its dominant monomial so that it is an ordinary
polynomial with constant one. This is possible because both normalized
factors have constant one and the quotient is a Laurent polynomial.
It has rational coefficients by the vertex argument. Clear
denominators to obtain a primitive integer polynomial \(R\) with
constant \(k>0\). By Gauss's lemma \(R\) divides \(J_0/F\) over
the integers, since the complementary factor after normalization has
no negative powers. The coefficient at \(2a(b-f)\) is also \(k\)
by the action of minus identity.

For generic positive costs \(J_0\) has a unique initial monomial
of coefficient \(a_j^2\) for some \(j\), by the
[shortest-path argument](WALL_DET_NEWTON.md). In the basis used
here the path change has determinant of absolute value one and all
participating weights have multiplicity one. Thus there is no unknown
scale factor. As the initial of \(R\) is the constant \(k\), we get
\(k\mid a_j^2\).

For a prime \(l>\max a_j\), let \(x_i=c_i t^{s_i}\) with
\(c_i\) nonzero modulo \(l\) and positive integer costs \(s_i\).
The unique extreme terms of \(R\) survive. Its reduction has nonzero
constant and degree exactly \(2s^ta(b-f)\). Hence after removing
powers of \(t\), the nonzero specialization of \(J_0/F\) must have
a divisor of that degree. Failure of **one** such test rules out
the candidate over characteristic zero. The argument uses no
assumption on preservation of irreducibility under specialization.

## Independent computation

Enumerate dominant weights \(\mu\le a\) by adding fundamental
weights as long as all simple coordinates are at most those of
\(a\). The fundamental weights have positive coordinates. Starting
with \(m_a=1\), use decreasing simple height and
\[
 (\|a+\rho\|^2-\|\mu+\rho\|^2)m_\mu
 =2\sum_{\beta>0}\sum_{j\ge1}
         (\mu+j\beta,\beta)\,m_{\mu+j\beta}.
\]
A summand whose dominant representative exceeds \(a\) in any
coordinate vanishes. Otherwise that representative has already
been visited, since reflecting across a negative simple pairing
increases height. The implementation checks exact division,
positivity, the orbit expansion and equality of the total
multiplicity with the Weyl dimension.

For each line the integer determinant is computed directly and
the specialized \(F\) divided out exactly. Over the prime field
the checker removes powers of \(t\). At step \(j\), repeated gcds
with \(t^{l^j}-t\) recover the number of degree-\(j\) factors
with multiplicities, since lower degrees have already been removed.
The remainder is irreducible if nonconstant of degree below \(2j\).
Subset sums of the recovered degrees test the necessary condition.
One may stop at the largest relevant divisor degree.

| \(l\) | \(s\) | \(c\) |
|---:|---|---|
| 211 | 2,1,1,1 | 3,−2,7,5 |
| 223 | 1,1,2,1 | 5,−7,−3,2 |
| 227 | 1,2,1,1 | −2,5,3,7 |
| 229 | 1,1,1,2 | 7,3,−5,−2 |

## Replay and results

~~~sh
sage -python tools/check_f4_mixed_finite_independent.py
~~~

The last column counts extra vectors remaining after successive
lines, stopping at zero. Weight counts include zero.

| \(d\) | Distinct weights | Dimension | Extra vectors | Remaining |
|---|---:|---:|---:|---|
| 0011 | 601 | 4096 | 2 | 2,1,1,0 |
| 0012 | 1657 | 34749 | 2 | 0 |
| 0013 | 3697 | 212992 | 2 | 0 |
| 0015 | 12745 | 4313088 | 1 | 0 |
| 0021 | 3505 | 205751 | 9 | 0 |
| 0022 | 7009 | 1341522 | 2 | 1,0 |
| 0023 | 12553 | 6680856 | 4 | 0 |
| 0025 | 32545 | 99243144 | 1 | 0 |
| 0031 | 11905 | 5218304 | 1 | 1,0 |
| 0041 | 30361 | 82766880 | 1 | 0 |
| 1011 | 2569 | 106496 | 0 | — |
| 1100 | 1801 | 29172 | 1 | 0 |
| 1200 | 11881 | 3195192 | 4 | 0 |
| 3200 | 43993 | 156149760 | 1 | 0 |

All 31 extra vectors are excluded. The row \(1011\) is resolved
by the forced lower bound alone. The argument gives the precise
dichotomy needed for the geometric proof. It does not determine
every factor in cases already passing an end test.
