# Any prescribed subgroup of an odd cyclic kernel

**Realization theorem.** Let \(C\) be a cyclic group of odd order
\(t\), and prescribe **any** subgroup \(d C\), where \(d\mid t\).
There is a simple simply connected complex group \(SL_N\) and a
strictly dominant irreducible representation with kernel \(C\)
whose original Springer–Cayley map has geometric monodromy on
its actual generic inverse points given by
\[
 \boxed{\displaystyle
 \{(c_1,\ldots,c_m,\sigma)\in C^m\rtimes S_m:
                               \textstyle\sum_i c_i\in d C\}.}
\]
Here \(m\) is the number of effective sheets. The group displayed
has index **exactly \(d\)** in the full wreath product. The assertion
holds with the Cartan marking, without it, and on the Lie algebra.
The representation can be taken in infinitely many ways, keeping
\(N\) fixed for each prescribed kernel and subgroup.

Thus all odd cyclic orders occur with their full wreath product,
with total zero, and with every intermediate total subgroup. We
do not prescribe the number \(m\) or the smallest possible rank.
For even kernels see the [two-primary theorem](TWO_PRIMARY_TOTAL.md).
The nonmiddle stretched columns used here always have **even**
total if their kernel is even.

These are project deductions. The geometric inputs are the
[degree and inertia formula](TRANSVERSE_STRETCH_DEGREES.md) and
[the full group rule and its references](UNBOUNDED_CENTRAL_TOTAL.md).
See also the [alternative orientation derivation](CYCLIC_ORIENTATION_AUDIT.md).
The [integer formula for stretched columns](FULL_CYCLIC_WREATH.md)
allows a purely arithmetic proof of realization. The latter note
keeps a smaller-rank construction for full odd prime powers.

## 1. Two special walls

Take \(t>1\). We use one nonmiddle column and one stretch,
\[
                 \lambda=s(\rho+\omega_t)-\rho,\qquad s\ge2.
\]
Subscripts of \(\omega\) here refer to fundamental weights of
\(SL_N\). Choose
\[
                   N=(K+1)t
\]
with \(K\) a positive even integer satisfying, for **every** prime
\(p\mid t\),
\[
          p-1\mid K,\qquad p^{v_p(Kt)}>t .                           \tag{1}
\]
For instance one can take the least common multiple of the
\(p-1\)'s and
\(p^{\lfloor\log_p t\rfloor+1-v_p(t)}\)'s.
The class of \(\rho\) modulo roots is zero since \(N\) is odd.
We will impose \(s=1\bmod K+1\). Thus the central kernel has order
\(\gcd(N,st)=t\). By (1), \(K+1\) is coprime to every prime of
\(t\).

On these representations the geometric group has precisely the
form in the theorem, with the subgroup generated modulo \(t\) by
\[
                         i(T_i-T_{N-i}),\qquad 1\le i<N,               \tag{2}
\]
where \(T_i\) are the [integer orientation counts](FULL_CYCLIC_WREATH.md).
Every difference is a polynomial in \(s\) with integer coefficients
and zero constant term. Indeed the zero-dimensional terms agree
under block exchange, and every \(j>0\) term contains \(s^j\)
by the [flat calculation](UNBOUNDED_CENTRAL_TOTAL.md).

We only need the wall \(i=t-1\), except at three when a unit is
wanted. There we use \(i=t-4\) for \(t\ge9\). At either wall put
\(i=t-b\). The passive block has size \(l=t-b\) and the active
block size \(M=Kt+b\). In the two orientations the active subset
sizes are respectively \(b\) and \(t\).

For convenience recall the integer formula. For the formal variable
\(x\) set \([F]_u=u![x^u]F\), and let
\[
 H=1+s(e^{-x}-1),\quad
 A=-\log(H)/s,\qquad
 B=\frac{(s-1)x^2 e^{-2x}}{2H^2},\qquad
 Q_r(h)=[e^{-x}H^{-h-1}]_{r-1}.
\]
Write \(A_j=[A]_j,\ B_j=[B]_j\).
These exponential coefficients are integral polynomials in \(s\),
and those with integer power parameter are integral polynomials
in that parameter as well, by the Stirling expansion in the linked
proof. In particular \(Q_r(0)=A_r\). For subset size \(a=b\)
or \(a=t\), the orientation count, apart from the same term
\(-A_M A_l\), is
\[
 \sum_{0\le u<a}\binom M u\left(
  B_l Q_r(h)[H^h]_u
   + A_l([BH^{-h}]_r[H^h]_u-[H^{-h}]_r[BH^h]_u)\right),
           \qquad r=M-u,\quad h=a-u .                               \tag{3}
\]
Modulo \(p\) we can replace \(\binom M u\) throughout (3) by
\(\binom b u\), by Frobenius and (1). This is the main reason
for the rank choice.

## 2. All prescribed positive valuations

Use \(b=1\), so only \(u=0,1\) survive in (3). Terms marked in
the active block, involving \(A_l\), disappear modulo \(p\) as
polynomials in \(s\). Each coefficient \([BH^v]_j\) contains
\(\binom j2\), and the relevant indices are all zero or one
modulo \(p\). Therefore with \(i=t-1\),
\[
       T_i-T_{N-i}
          \equiv B_l\big(Q_M(1)-Q_M(0)+s\big)\pmod p.               \tag{4}
\]
In fact the \(u=1\) term of the opposite orientation uses
\(Q_{M-1}(-1)[H^{-1}]_1=-s\), since \(M\) is odd.

The linear coefficient of (4) is a unit at **every** prime \(p\mid t\).
The two \(Q\)'s have the same constant coefficient. Expanding
\(e^{-x}H^{-h-1}\) once in \(s\), the linear coefficient of the
parenthesis is \(2-2^{M-1}=1\bmod p\) by (1). The remaining factor
at \(s=0\) is
\[
                         B_l(0)=-\binom l2(-2)^{l-2},
\]
a unit since \(l=t-1\). Also \(i\) is a unit.

Consequently, if \(e=v_p(d)>0\), prescribe
\[
                            s=p^e\bmod p^{e+1}.                      \tag{5}
\]
Every generator (2) is divisible by \(p^e\), and the indicated
one has exactly this valuation. Here it matters that the difference
has zero constant term **over the integers**. This proves the
required local subgroup at such primes, including the case
\(e=v_p(t)\).

## 3. Units at primes at least five

Suppose \(p\ge5,\ p\mid t,\ p\nmid d\). Choose \(s\ne0,1\bmod p\),
keeping \(b=1\). Now
\[
                            Q_M(1)=1,\qquad Q_M(0)=0
                                      \quad\bmod p.                  \tag{6}
\]
Indeed positive exponential degrees of rational functions of
\(z=e^{-x}\), regular at \(z=1\) modulo \(p\), repeat with period
dividing \(p-1\), as in the integer proof. Apply this in degree
\(M\equiv1\bmod p-1\) to
\(Q_M(1)=[H^{-1}]_M/s\).
For \(Q_M(0)\) reduce the positive degree \(M-1\) of \(z/H\)
to \(p-1\), giving \(Q_p(0)=A_p\).
The Stirling expansion of the logarithm gives
\[
        A_p=\sum_{j=1}^p(-s)^{j-1}(j-1)!{p\brace j}=1-s^{p-1}
                                              \quad\bmod p.
\]
For example all intermediate Stirling numbers vanish modulo \(p\)
by cyclic rotation of the underlying set of prime size. This proves
(6). We need \(B_l\ne0\bmod p\) at some \(s\ne0,1,-1\).

Here \(l=t-1\) is even and \(l-2>0\). Let \(v\) be the residue
of \(l-2\) modulo \(p-1\) in \(1,\ldots,p-1\). Up to the nonzero
factor \((s-1)\binom l2\), we must arrange
\[
                       [(z/H)^2]_v\ne0\bmod p.
\]
If \(v<p-1\), this is a polynomial of degree at most \(v\le p-3\).
It is nonzero at \(s=0\) and zero at \(s=1\).
Thus at least one of the \(p-3\) allowed residues works.

If \(v=p-1\), write \(L=z\partial_z\), \(J=z/H\), so that
\(LJ=J-sJ^2\). In characteristic \(p\) one has \(L^p=L\) on
rational functions by the derivation rule. By (6),
\((L^{p-1}J)(1)=0\). Applying \(L^{p-1}\) to the displayed
identity and evaluating at one now gives
\[
                         [J^2]_{p-1}=(s-1)/s\ne0\bmod p .
\]
Thus in either case (4) is a unit for a suitable residue.
This supplies the full local subgroup when \(p\nmid d\).

## 4. A unit at three

Suppose \(3\mid t,\ 3\nmid d\) and \(t\ge9\). Choose \(s=2\bmod3\)
and take \(b=4\). Now \(i=l=t-4\) is a unit and odd, \(l\ge5\).
We have \(A_l=0,\ B_l=2\bmod3\). For \(A_l\) this follows
as in (6), using just \(l\) odd. For \(B_l\) use
\(\binom l2=1\bmod3\) and reduce the positive odd derivative
degree \(l-2\) of \(J^2\) to one, giving \(2(s-1)=2\bmod3\).

In (3) only \(u=0,1,3,4\) can contribute by the binomial rule.
Their binomial coefficients are all one modulo three.
For positive \(u\) in this list, \(M-u>2\), and direct
differentiation reducing the degrees by parity gives
\[
 \begin{array}{c|cc}
      & [H^h]_u & Q_{M-u}(h)\\ \hline
 u\text{ odd}  &h&h^2\\
 u\text{ even} &h(h+1)&1-h
 \end{array}
 \qquad\bmod3 .
\]
At \(u=0\) replace the first entry by one, retaining \(1-h\)
for the second. Subtract the \(a=4\) sum from that for \(a=t\).
For \(u=4\) the omitted \(a=4\) term would be zero anyway since
\([H^0]_4=0\). Substituting \(h=-u\) and \(h=1-u\bmod3\) gives
differences \(1,-1,-1,0\) respectively before the common factor
\(B_l=2\). This proves that (2) includes a unit at three.

For \(t=3,\ d=1\), simply use the \(SL_{15}\) example of the
[odd prime power proof](FULL_CYCLIC_WREATH.md), with column length
three. Keep \(s=2\bmod15\), so all integers in (2) are unchanged
modulo three and the central kernel still has order three.

## 5. Conclusion

All conditions on \(s\) are compatible by the Chinese remainder
theorem. Each prime of the kernel now has exactly its prescribed
subgroup. Cyclicity gives \(d C\) itself. Taking arbitrarily large
positive representatives gives infinitely many strictly dominant
irreducibles. For \(t=1\) one can simply use \(SL_5\), column length
one and stretches \(s=1\bmod5\) with \(s>1\). The same group rule
then gives the full symmetric group.

The sheet formula in the transverse note computes the degree for
the chosen representation.

## 6. Independent modular audit

Run [the checker](tools/check_odd_cyclic_realization.py) with
ordinary Python. It evaluates both full angular sums at the relevant
walls. It uses integer binomial coefficients and finite differences
of powers modulo prime powers, bypassing the Lucas shortcut, derivative
periods and reduced wall expressions in the proof. In detail
\[
 [e^{-a x} H^v]_n=(-1)^n\sum_{j=0}^n
       \binom vj s^j\Delta^j(X^n)(a)
\]
with the ordinary forward difference. Each difference is divisible
by \(j!\), so the calculation is short even in the large ranks here.
An additional comparison uses exact integer orientation counts from
the separate Stirling implementation.

The default checks cover every subgroup through odd order 79 and
further composite cases. Passing two arguments, the desired order
\(t\) and index \(d\), constructs one representation and checks its
decisive valuations. For example \(t=15\) gives \(SL_{2715}\),
column length 15, and possible stretches

| Index \(d\) | Stretch \(s\) | Allowed total order |
|---:|---:|---:|
| 1 | 182 | 15 |
| 3 | 1992 | 5 |
| 5 | 6155 | 3 |
| 15 | 37830 | 1 |

The group argument uses all wall orders for the containment, via
their common stretch divisor. Testing just the indicated walls
proves the reverse inclusion.
