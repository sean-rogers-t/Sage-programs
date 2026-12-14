# Closed contributions of the one-frequency D7 remainders

Use the [E8 degree rule](E8_ALL_D7_LENGTHS.md) and its
[cubic polar test](E8_ALL_D7_LENGTHS_JETS.md), in characteristic
zero. We give a closed count and all local lengths on the
highest-root ray \(m\theta\) for every nonconstant remainder
with just one nonconstant Chebyshev frequency. This is a
project deduction. We do not assume all remainders have
this property.

**Theorem.** Write \(N=m+6\). A profile
\(R=aT_k+b,\ a\ne0\) can occur only for \(k=4,5\) and
\(k\mid N\). Each such divisor occurs. Put
\[
  \ell=N/k,\qquad h_+=\lfloor(\ell-1)/2\rfloor,\qquad
  h_-=\lfloor\ell/2\rfloor,\qquad
  A_\ell=h_- -1,\quad
  B_\ell=\binom{\ell-2}{2}-\binom{h_+}{2}-\binom{h_-}{2}.
\]
Here \(\ell\ge2\). The total contribution to the loss
**per D7 facet** of these profiles, omitting the term for
each missing divisor, is \(L_4(N/4)+L_5(N/5)\) with
\[
\begin{split}
 L_4(\ell)&=3360+322560 A_\ell+967680(\ell-2)+7741440 B_\ell,\\
 L_5(\ell)&=161280+5806080 A_\ell+16128000(\ell-2)+77414400 B_\ell.
\end{split}                                                     \tag{1}
\]
All polar values have order two for \(k=5\). They have
order three for \(k=4\) without pins and four for \(k=4\)
with pins. Thus, among these families, the only finiteness
obstruction occurs for \(m=2\). Together with the separate
constant-remainder formula these contributions account for
all losses through \(m=7\), by the independent profile checks
in the [review](E8_ALL_D7_LENGTHS_REVIEW.md). For general
\(m\) any remaining losses come from remainders with at
least two nonconstant frequencies.

## 1. Why the frequency must divide \(N\)

By (4) of the degree rule \(k=4\) or \(5\), and the seven
trace entries counted with multiplicity occupy roots of
\[
 E=(X^2-4)(R')^2-N^2(R^2-4)
    = k^2 a^2(T_k^2-4)-N^2((aT_k+b)^2-4).
\]
In particular \(E\) is a quadratic in \(T_k\) of exact
degree two. For \(x=t+t^{-1}\) at any occupied trace,
\[
           2t^N= R(x)+(t-t^{-1})R'(x)/N .                     \tag{2}
\]
At a pin both terms involving derivatives vanish. At other
traces (2) follows from agreement of \(T_N\) and \(R\)
to first order. The right side depends only on \(t^k\).

If a root \(y\) of the quadratic is different from \(\pm2\),
its inverse image by \(T_k\) consists of \(k\) distinct traces.
Its multiplicity in the quadratic is one or two. The total
unused multiplicity in \(E\) is \(2k-7\). For \(k=4\) this
leaves at least three of the four inverse traces occupied,
so one can choose two with lifts related by a primitive fourth
root. For \(k=5\) it leaves at least two of five occupied,
and a primitive fifth root again relates suitable lifts.
Indeed take lifts \(t\) with the same \(t^k\) by individual
inversion if needed. Equation (2) gives \(k\mid N\).

If all the roots are endpoints, for \(k=5\) the two pins
alone have total capacity at most two, since \(T_5(2)\) and
\(T_5(-2)\) are distinct and unramified. An occupied free
trace with \(t^5=\pm1\) therefore has \(t^N=\pm1\) by (2),
which forces \(5\mid N\). For \(k=4\), if \(-2\) occurs
in the quadratic, at least one of the free traces
\(\pm\sqrt2\) is occupied. A lift has order eight so (2)
forces \(4\mid N\). Otherwise \(E\) is proportional to
\((T_4-2)^2\). The available multiplicities at \(0,2,-2\)
are \(4,2,2\), so all three occur. Applying (2) at lifts
\(\mathrm i,1\) gives \(4\mid N\).

## 2. The tangent-line problem

We may now write \(T_N-R=P(T_k)\), where
\(P(Y)=T_\ell(Y)-aY-b\). For a root \(y\) let \(d_y\)
be its multiplicity. The first integral at this level gives
\[
 W=\sum_{y=\pm2}d_y+
             \sum_{y\ne\pm2}(d_y-1)\ \le 2,
\]
counting only roots. Indeed
\((Y^2-4)a^2-\ell^2((aY+b)^2-4)\) is a nonzero quadratic
vanishing to at least the indicated orders. A trace of
multiplicity \(d\) in \(P(T_k)\) can be used at most \(d\)
times if pinned or \(d-1\) otherwise. Every choice of seven
entries within these capacities works, by (1) of the degree
rule.

At an interior root, meaning any \(y\ne\pm2\) over the
complex numbers, there are \(k\) free traces of capacity
\(d_y-1\). At an endpoint the total capacity is \(kd_y\)
minus the number of free traces over that endpoint. Indeed
each such trace occurs with ramification index two, and
the pins have index one. For \(T_4\) the numbers subtracted
over \(2,-2\) are \(1,2\), respectively. For \(T_5\)
both are two. Thus \(W=2\) is necessary, and neither
two distinct endpoints nor the negative endpoint of \(T_4\)
can occur. The four possibilities left are the following.

1. A double endpoint, one tangent line per allowed endpoint.
   Here \(T_\ell'(\pm2)\ne0\) and \(T_\ell''(\pm2)\ne0\).
2. A simple endpoint and one interior double root, giving
   \(A_\ell\) lines per allowed endpoint.
3. One interior triple root, giving \(\ell-2\) lines.
4. Two different interior double roots, giving \(B_\ell\)
   lines.

To count the second row, take the endpoint \(2\); the other
one follows by reflection. The desired slopes are the nonzero
critical values of
\[
               C(Y)=\frac{T_\ell(Y)-2}{Y-2}.
\]
The roots of \(C\) are the interior double roots of the
numerator and the simple root \(-2\) if \(\ell\) is even.
There are \(h_-\) distinct roots. Rolle's theorem counts
one simple critical point between each consecutive pair,
and the remaining critical points are exactly the double
roots. Every retained contact \(u\) lies in \((-2,2)\).
Two such contacts cannot define the same line by \(W\le2\).
For the third row, the \(\ell-1\) roots of \(T_\ell'\)
are distinct and real in the open interval. The \(\ell-2\)
zeros of \(T_\ell''\) are therefore distinct, in that
interval, with \(T_\ell'\ne0\). The bound on \(W\) again
ensures distinct lines.

For the fourth row use the two polynomials
\[
  \frac{T_\ell'(u)-T_\ell'(v)}{u-v},\qquad
  \frac{(T_\ell(u)-T_\ell(v))/(u-v)
                     -(T_\ell'(u)+T_\ell'(v))/2}{(u-v)^2}.
\]
For \(\ell\ge4\) their degrees are \(\ell-2,\ell-3\).
They have no common zero at infinity. There the first
requires \(u/v\) a nontrivial \((\ell-1)\)-st root of
unity. With \(v=1\), the numerator of the second leading
form then gives \(1-\ell\). The diagonal would require
\(T_\ell''=T_\ell'''=0\), impossible. At each affine
solution the two contact equations can equivalently be
written as equality of slopes and of tangent intercepts.
Their Jacobian determinant is, up to sign,
\((u-v)T_\ell''(u)T_\ell''(v)\), nonzero. Indeed a
horizontal tangent is at a simple critical point, and a
nonhorizontal triple contact precludes any other double
contact by \(W\le2\). The same bound excludes a double
contact at an endpoint in a nonhorizontal pair. Bézout
therefore gives \(\binom{\ell-2}{2}\) unordered pairs.
Remove the horizontal pairs at the two levels \(2,-2\),
which have \(h_+,h_-\) simple critical points respectively.
This gives \(B_\ell\). For \(\ell=2,3\) there are no
pairs, also as claimed.

## 3. Polar orders without pin motion

For \(k=5\), \(2N^2 C_2=-(N^2-25)a\ne0\), giving order
two for every profile. For \(k=4\), \(C_2=0\), and
\[
            C_3=-\frac{2a(N^2-16)}{3N^3}(A+D).
\]
If there are no pins the capacity is eight. The monic
degree-eight polynomial of the capacity multiset is even
and nonzero at both pins. The actual \(B\) drops just
one free trace \(u\), so \((2-u)B(2)=(-2-u)B(-2)\ne0\).
In particular \(B(2)\ne B(-2)\), hence \(A+D\ne0\).
Every polar branch has order three, including the two
branches counted with multiplicities at a triple contact.

The two pinned rows for \(k=4\) use full capacity and have
\(\mu=1\). We calculate the fourth order in the D7 numerator
\(F\) of the degree rule. To that order the only new rows
of doubled frequencies after the cubic test are
\[
 (2N+4,14,12,8,6,4,2),\qquad (2N+4,14,12,10,4,2,0)
\]
both with sign plus. These are the two continuations of the
three-step path at the first fork of the E8 diagram. The
shorter representatives all have smaller cost, and each
inversion costs at least one. At a singular profile with
pins, \(AD=0\), and the top cosine column is
\[
     T_{N+2}\bmod B
           =\tfrac12(T_2 R+X(X^2-4)R'/N).
\]
Here \(R=2+a(T_4-2)\), so this lies in the span of
\(T_2,T_6\), both present in each row. Thus \(F_4(P)=0\).

### A double endpoint

Both pins occur twice and the trace zero three times.
Here \(a=\ell^2\), and with
\(c_*=\ell^2(\ell^2-1)/12\) we have
\(Q'(0)=c_*\), by expansion of \(T_\ell\) at \(2\)
using \(T_4-2=X^2(X^2-4)\).
Keep the pins fixed and set all free traces equal to \(z\).
Pin and permutation symmetry give the full critical
section on this slice. Concretely the two equal pins of
each sign make \(A,D\) and their first derivatives zero,
and the ordinary traces have zero pin derivatives.
All the odd coefficients on the slice vanish. The quadratic
part of \(f\) on the slice is \(6c_*z^2\). The linear
part of \(F_2\) is \(24c_*z/N\). Indeed the quotient for
\(T_{N+1}\) at zero is \(-8c_*/N\), by differentiating
\(T_N=BQ+R\) in the formula for \(T_{N+1}\). Each of the
three trace derivatives multiplies it by
\([T_2]\,(B/X)=-1\). Stationarity gives the leading value
\[
                        -\frac{\ell^2-1}{8}s^4.
\]

### A simple endpoint with an interior double contact

Here all seven traces are distinct. Put \(u\) for the
interior contact, \(w=2-u\), and write
\[
     B=X(X^2-4)(T_4-u),\quad
     q=Q(2)=-Q(-2)=\frac{N^2-16a}{8w},\quad
     d=\frac{2w}{N^2}.
\]
The five free traces form the set \(L\) of zero and the four
roots of \(T_4-u\). In local pin coordinates \(p_+,p_-\)
write \(x_+=2+p_+^2,\ x_-=-2+p_-^2\). Choose their signs so
\(D=\sqrt{8w}\,p_++\cdots,\ A=\sqrt{8w}\,p_-+\cdots\).
The linear motion of both pin coordinates on the stationary
section is \(-\sqrt{8w}\,s/(2N)\) by (8) of the degree rule.
That of the free traces is zero. The pin coordinates are odd
in \(s\) and the free traces even, by uniqueness and the
symmetry simultaneously reversing \(s,p_+,p_-\). Thus to
compute the fourth stationary coefficient use the linear pin
motion and write each free trace \(x\) as \(x+s^2 z_x\).
The omitted cubic correction to the pin motion cannot affect
the fourth coefficient since the first-order gradient is
already zero.

Here is the resulting polynomial in the five displacements.
Write \(J=(X^2-4)R''+XR'-N^2R\),
\(H_x=-J(x)/((x^2-4)B'(x))\),
\(L_x=T_4(x)-u-1\). Then
\[
\begin{split}
 [s^4]F={}&
 d^2\left(-6Q'(2)-q-8q\Big(\tfrac14+\tfrac8w\Big)\right)
         +2d q(1+2/N)(w-1)\\
 &+\sum_{x\in L}H_x
    \left(\tfrac12 z_x^2-
            \Big(2d-\tfrac{x^2-4}{2N}L_x\Big)z_x\right).
\end{split}                                                     \tag{3}
\]
For verification, the trace displacement vector \(\delta\)
has both pin entries \(d\) and free entries \(z_x\). In
\(F_1\), set \(\eta=-2Nd\). The products \(A,D\) have
common linear term \(\eta s\) and respective cubic coefficients
\[
  \eta\left(\tfrac d8+\tfrac12\sum_{x\in L}\frac{z_x}{x+2}\right),
 \qquad
  \eta\left(-\tfrac d8+\tfrac12\sum_{x\in L}\frac{z_x}{x-2}\right).
\]
Using \(F_1=Vf+cf\), the combined fourth coefficient of
\(f+sF_1\) is
\[
 \tfrac12\delta^t M\delta-2d\,\mathbf1^t M\delta
               +d^2 q/2-4dq\sum_{x\in L}z_x/(x^2-4),
\]
where \(M\) is the ordinary **trace** Hessian of \(f\).
On the free entries its submatrix is diagonal with entries
\(H_x\). The two pin diagonal entries are \(2Q'(2)\),
the pin cross entry is \(q/2\), and the pin entries in
each free column sum to \(4q/(4-x^2)\). Since
\(\sum_{x\in L}1/(4-x^2)=1/4+8/w\), this gives the first
term of (3) and the quadratic and \(-2d\) parts of the sum.

For \(F_2\), each trace derivative is the quotient of
\(T_{N+1}\) at the trace times
\([T_2]\,(B/(X-x))=L_x\).
That quotient is \(q(1+2/N)\) at either pin and
\(H_x(x^2-4)/(2N)\) at a free trace, by (3) of the cubic
test or direct division. This gives the rest of (3).
Finally \(F_3\) contributes zero at the required first order.
In calculating its two half-integer determinants remove the
linear factors \(A,D\). The \(R,R'\) part of each remaining
coefficient in (6) of the cubic test vanishes. The extra
terms with \(T_N'-R'\) are multiples of
\([U_3^\sigma]\,(B/(X+2\sigma))=0\) for \(\sigma=\pm1\).
These terms must be checked because the derivatives of
\(A,D\) need not vanish here.

All \(H_x\ne0\). Substitution of the stationary displacements
\(z_x=2d-(x^2-4)L_x/(2N)\) in (3) gives
\[
             \boxed{\displaystyle
             \frac{a(N^2-16)(32w-N^2)}{8N^4}.}                \tag{4}
\]
For the simplification use
\[
 Q'(2)=\frac{N^2(N^2-1)/6-40a-(12w+256)q}{16w}.
\]
The four nonzero free traces have squared values \(2\pm g\),
twice each, \(g^2=4-w\). The checker makes the reduction
symbolically. This case requires \(\ell\ge4\) and
\(0<w<4\) by the real-root count above, so (4) is nonzero.

## 4. The count

The table records the loss **per line**, after pairing the
two reflected endpoint types for \(k=5\). Permute the seven
traces in \(7!/\prod s_x!\) ways at each occupancy, multiply
by two per free slot, then divide by two for simultaneous
negation. In a reflected family the last division is performed
on the aggregate. A free root of multiplicity \(d\) in
\(P(T_k)\) used \(s_x>0\) times contributes the factor
\((d-s_x)^{s_x}\) to \(\mu\). A pin instead contributes
\((2(d-s_x)+1)^{s_x}\).

| Contact type | Number of lines or reflected pairs | \(k=4\) loss | \(k=5\) loss |
|---|---:|---:|---:|
| Double endpoint | \(1\) | 3,360 | 161,280 |
| Endpoint and tangent | \(A_\ell\) | 322,560 | 5,806,080 |
| Triple contact | \(\ell-2\) | 967,680 | 16,128,000 |
| Two tangencies | \(B_\ell\) | 7,741,440 | 77,414,400 |

For instance a triple contact for \(k=5\) gives five free
traces, each usable twice. The positive occupancies
\((2,2,2,1)\) and \((2,2,1,1,1)\) have Milnor numbers
two and eight respectively. The first can be assigned to
the five traces in twenty ways and the second in ten.
Each gives 806,400 angular tuples after the division.
The polar order two gives the total displayed in the table.
All other rows follow in the same way; the checker uses
the capacities directly.

The [checker](tools/check_e8_all_d7_lengths_families.py)
verifies the identities used in the fourth-order reduction,
tests it on direct E8 root sums, and enumerates the
multiplicities independently. The formulas count these
families without imposing any reality condition on the
other contacts or on the remaining singular points.

~~~sh
sage -python tools/check_e8_all_d7_lengths_families.py
~~~
