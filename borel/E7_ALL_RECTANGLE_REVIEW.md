# Flat rectangular log Hessians, interpolation and three-point covers

This note independently checks the Hessian and moment obstruction
in [the rectangle theorem](E7_ALL_RECTANGLE.md) and proves a further
finiteness statement. Use \(D_i=x_i\partial_{x_i}\), \(n\ge2\),
\(1\le k<n\), \(r=n-k\), \(d\ge1\), and work with nonzero complex
letters \(x_1,\ldots,x_n\) on the open \(H=s_{(d^k)}(x)\ne0\).
Call a tuple flat if the whole matrix \(D_iD_j\log H\) vanishes.
Letters may repeat.

**Theorem (deduction here).** For each \(n,k,d\) the flat tuples
form a finite set up to common scaling. They can be recognized
by the two projective evaluations and collision test in §1.
Each tuple supplies a rational map branched only over
\(0,1,\infty\), of degree \(n+d\) or \(n+d-t\), where \(t\)
is its number of distinct letters. In particular, with
distinct letters flatness requires \(d\ge n\).

Thus rectangular angular coordinates in the equal-height,
nontangent situation of [the contact analysis](E7_ALL_LOCAL.md),
§8, are constant up to scaling on an irreducible parameter
space. Their ratios cannot supply varying angular directions.
A **real** logarithmic moment alone does not exclude flatness.
An exact counterexample appears in §5. Its moment is irrational,
so it does not itself produce a competing critical inverse.

The inputs are Schur's alternant formula, polynomial interpolation,
and the elementary description of finite covers of a punctured
sphere by monodromy. The three-point reduction and applications
here are project deductions without a priority claim.

## 1. A pointwise formula, including collisions

Set \(L=r+d,\ g=r-1,\ l=n+d-1\),
\(P(X)=\prod_i(X-x_i)\) and
\(\mathcal E=\{0,\ldots,g,L,\ldots,l\}\).
The monomials with exponents in \(\mathcal E\) form a basis
modulo \(P\), by the nonzero alternant quotient \(H\), also
at collisions by polynomial continuity. Let \(M\) be multiplication
by \(X\) in that basis. Split two polynomial relations into
low and high blocks as follows.
\[
 \begin{aligned}
 X^r-\sum_{a\in\mathcal E}M_{ag}X^a
       &=A_0+X^L B_0=P U_0,\\
 X^{n+d}-\sum_{a\in\mathcal E}M_{al}X^a
       &=A_1+X^L B_1=P U_1 .
 \end{aligned}
\]
Here \(\deg A_0=r,\ \deg A_1<r,\ \deg B_0<k,\ \deg B_1=k\),
with \(A_0,B_1\) monic. We have
\[
          A_0 B_1-A_1 B_0=P,\qquad U_0 B_1-U_1 B_0=1 .       \tag{1}
\]
Indeed the first determinant is monic of degree \(n\) and
divisible by \(P\) by the displayed relations. In particular
both maps
\[
                      F=[U_0:U_1],\qquad G=[B_0:B_1]
\]
are defined at every finite argument. Neither \(A_1\) nor
\(B_0\) vanishes identically. Otherwise \(P=A_0B_1\) and one
of \(P\mid X^L B_1\), \(P\mid A_0\) is impossible by the
degrees and \(P(0)\ne0\).

For an ordered polynomial pair \(W=(W_0,W_1)\) put
\[
 \Delta_W(s,t)=\frac{W_0(s)W_1(t)-W_1(s)W_0(t)}{t-s},
 \qquad
 \Delta_W(s,s)=W_0(s)W_1'(s)-W_1(s)W_0'(s).
\]
Then, with \(i\ne j\) in the second formula,
\[
 \begin{split}
 \tau_i:=D_i\log H
     &=x_i(U_0' B_1-U_1' B_0)(x_i),\\
 D_iD_j\log H
     &=-x_ix_j\,\Delta_U(x_i,x_j)\Delta_B(x_i,x_j).          \tag{2}
 \end{split}
\]
For distinct letters, the Lagrange polynomial at \(s=x_j\)
for the basis \(\mathcal E\) is
\[
  \frac{P(X)}{(X-s)P'(s)}
                    \big(U_0(X)B_1(s)-U_1(X)B_0(s)\big).
\]
It has the right evaluations by (1). It lies in the claimed
span because its low and high numerator blocks separately
vanish at \(s\), so each can be divided by \(X-s\).

For the evaluation determinant, the logarithmic derivative
at row \(i\) is \(x_i\) times the derivative there of its
Lagrange polynomial. A mixed logarithmic derivative is minus
the product of the two off-diagonal derivative entries,
by differentiating the inverse evaluation matrix. Subtract
the corresponding ordinary Vandermonde terms. This gives
the first line of (2). For the second, put
\(W_{ij}=U_0(x_i)B_1(x_j)-U_1(x_i)B_0(x_j)\).
The difference is
\(x_ix_j(W_{ij}W_{ji}-1)/(x_i-x_j)^2\), giving (2) by
the two-by-two determinant formula. The right sides of
(2) are regular at collisions where \(H\ne0\), since
the divided determinants are polynomial in their arguments
and the coefficients of the polynomial pairs are regular.
This proves (2) for arbitrary multiplicities.

Write \(m_s\) for the multiplicity of a distinct letter \(s\).
The exact flatness test is the conjunction of the following
conditions.

* On the set of distinct letters, either \(F\) is constant
  or \(G\) is constant.
* For every \(s\) with \(m_s\ge2\), either \(F'(s)=0\) or
  \(G'(s)=0\), meaning the differential of the indicated
  **projective** map vanishes.

Indeed if \(F\) distinguishes a pair, \(G\) must identify
that pair and every other letter with it by comparison to
one of the two. On a repeated letter the divided determinant
tests precisely the indicated projective derivative, even
at a pole of a chosen affine ratio. The diagonal follows from
the zero row sums by homogeneity. A condition on two polynomial
values being individually equal or on a single polynomial
derivative would have different content.

## 2. A rational map with three possible branch values

For either constant map on the distinct letters, choose a
nonzero coefficient pair \((p,q)\) killing its displayed
polynomial representatives at these letters. Use
\[
  A=p A_0+q A_1,\quad B=p B_0+q B_1,\quad U=p U_0+q U_1,
  \qquad A+X^L B=P U.
\]
Neither \(A\) nor \(B\) is identically zero by §1 and
the unequal degrees. Form
\[
                    W=X(A'B-AB')-L AB .                         \tag{3}
\]
It has degree at most \(n\) and cannot vanish identically,
since \(A/(X^L B)\) is nonconstant by \(\deg A<L\).
We claim \(W=\kappa P\), \(\kappa\ne0\).

**First case, \(U(s)=0\) for all distinct letters.**
By (1), \(B(s)\ne0\), and \(A(s)=-s^L B(s)\ne0\).
The order of \(K=A+X^L B\) at \(s\) is at least \(m_s+1\).
Since (3) equals \(X(K'B-KB')-LKB\), its order is exactly
one less than that of \(K\). This proves the claim by
degree, and all zeros of \(U\) at the marked letters are
simple. In particular \(F'(s)\ne0\) there.

**Second case, \(B(s)=0\) for all distinct letters.**
Now \(U(s)\ne0\) by (1). The identity
\[
  W/P=X U'B-XUB'-LUB+(XP'/P)UB                              \tag{4}
\]
shows the quotient is polynomial. Thus again \(W=\kappa P\).
If \(\operatorname{ord}_s B=j\ge1\), terms of least possible
order \(j-1\) on the right of (4) have coefficient
\(s U(s)(m_s-j)\) times the leading coefficient of \(B\)
at \(s\). The nonzero constant on the left forces
\(j=1,\ m_s\ge2\). Consequently \(A\) also vanishes simply
there and \(G'(s)\ne0\). In a flat tuple this case requires
every letter to repeat and \(F'(s)=0\) at all of them.

In both cases (3) has full degree, so
\(\deg A=r,\ \deg B=k\), and \(p q\ne0\). This justifies
the use of finite nonzero values when passing to affine
ratios below. Also \(A(0)B(0)\ne0\). Any common root of
\(A,B\) has to be a root of \(P\) by (3). Thus we remove
no common divisor in the first case and precisely
\(S=\operatorname{rad}(P)\) in the second. Call the reduced
polynomials \(A_*,B_*\).

Take
\[
                         \varphi=-X^L B_*/A_*.
\]
Its degree is \(n+d\) in the first case, \(n+d-t\) in
the second. It has unique higher-index points above zero
and infinity at \(X=0,\infty\), with respective indices
\(r+d,k+d\). Elsewhere all zeros and poles are simple by
(3), since the reduced version of (3) is \(\kappa P\)
or \(\kappa P/S^2\) and its remaining zeros have neither
\(A_*\) nor \(B_*\) zero. Every other ramification point
lies over 1. The marked letters themselves lie over 1 and
have local indices \(m_s+1\) in the first case,
\(m_s-1\) in the second, by the order of \(K\) after the
common cancellation. Some marked letters in the second
case can therefore be **unramified**. In the first case
\(\deg U=d\), giving \(t\le d\).

For a fixed degree there are finitely many such connected
maps up to source isomorphism. Restriction to the sphere
minus \(0,1,\infty\) gives a covering specified by two
permutations on the sheets, the monodromies of free
generators. A covering isomorphism over that punctured
sphere is holomorphic in the local projection coordinates,
and it extends over the punctures by the local power-map
models. Thus on the complete source it is a Möbius map.
The two uniquely distinguished points force it to be a
scaling. There are only finitely many choices of marked
letters among the preimages of 1. This proves finiteness
up to scaling, including colliding letters.

One can use this argument as a candidate test in either
direction. For a map with the stated profile and marked
preimages normalize the distinguished points to \(0,\infty\).
Its numerator and denominator give \(B_*,A_*\) as above.
In the second case restore \(S\) to each polynomial.
The relation \(P\mid A+X^L B\) then holds by the marked
indices. When \(H\ne0\) these low-high relations form
exactly the two-dimensional span from §1, by reduction of
the \(n+2\) monomials modulo the basis. Thus the specified
constant-map test follows. The additional derivative test
at repetitions must still be applied.

## 3. The two collision tests as logarithmic curvatures

Scale \((p,q)\) to \((-\lambda,1)\), justified by (3).
Then \(A_0 B-A B_0=P\) and \(U_0 B-U B_0=1\).
At a marked letter (2) becomes
\[
       \tau_s=-s B'(s)/B(s)\quad\text{in the first case},
       \qquad
       \tau_s=s U'(s)/U(s)\quad\text{in the second}.
\]
For the first equality differentiate the second determinant
identity before evaluating at \(U(s)=0\). The second equality
follows directly from (2) at \(B(s)=0\).

Write \(D=X\partial_X\). In the first case
\[
                          \kappa B_0=DB-kB .
\]
Indeed subtract \(\kappa(A_0 B-A B_0)\) from
\((DA-(L+k)A)B-A(DB-kB)=W\). Coprimality forces
\(B\mid DB-kB-\kappa B_0\), and its degree is below \(k\).
Thus \(G'(s)=0\) at a repeated letter exactly when
\(D^2\log B(s)=0\). In particular a defining rectangle
\(k=1\) permits no repetition in this case since the root
of its linear \(B\) is nonzero.

In the second case
\[
                       \kappa U_0=DU-dU .                          \tag{5}
\]
To check the extra common factors, set
\[
 \widehat B=DB+(r-DP/P)B,\qquad
 \widehat A=DA-(d+DP/P)A .
\]
These are polynomials since \(S\) divides \(A,B\), and
\(\deg\widehat B<k\). We have
\(\widehat A B-A\widehat B=W=\kappa P\). Hence \(B/S\)
divides \(\widehat B-\kappa B_0\). At each marked \(s\),
(4) gives \(\kappa=s U(s)(m_s-1)B'(s)\), and
\(B_0(s)=-1/U(s)\). Consequently
\(\widehat B(s)=s(1-m_s)B'(s)=\kappa B_0(s)\).
As \(B\) has simple zeros at these \(s\), the difference
is divisible by \(B\), hence zero. It follows that
\(\widehat A=\kappa A_0\) as well. Combining the equations
using \(A+X^L B=PU\) proves (5). Thus \(F'(s)=0\) here
exactly when \(D^2\log U(s)=0\).

For instance the second case cannot be flat with every
\(m_s=2\). Then \(n=2t\) and \(r,k\ge t\) imply \(r=k=t\).
The polynomials \(A_*,B_*\) are constants. The \(t\) marked
letters and the \(d\) roots of \(U\) together give the
\(L=t+d\) distinct roots of \(A_*+X^L B_*\). At any marked
\(s\),
\[
                     D^2\log U(s)=
                      \sum_{U(z)=0}\frac{-s z}{(s-z)^2}>0
\]
because every ratio \(z/s\) has modulus one and differs
from one. This violates the second-case derivative test.

## 4. Recovering the nonvanishing and the vertex obstruction

We record independent checks on the original rectangle argument.
At distinct letters the derivative of the coefficient \(M_{ag}\)
or \(M_{al}\) with respect to \(\log x_i\) is obtained by
differentiating the vanishing interpolation relation at \(x_i\)
and applying the inverse evaluation matrix. In the Lagrange
polynomial at \(s=x_i\) the coefficients of \(X^g,X^l\)
are respectively \(B_1(s)/P'(s),-B_0(s)/P'(s)\).
The derivative of the polynomial relation with coefficients
fixed is \(sP'(s)U_j(s)\) for column \(j=0,1\).
Consequently the four derivatives in endpoint order are
\[
       D_i M_{\{g,l\},\{g,l\}}
        =s\begin{pmatrix}B_1(s)\\-B_0(s)\end{pmatrix}
                   \begin{pmatrix}U_0(s)&U_1(s)\end{pmatrix}.
                                                                    \tag{6}
\]
Again this extends to collisions by regularity. If an entry
vanishes identically over the letters, then one coordinate
of \(F\) or \(G\) vanishes at every letter. Indeed one of
the two projective maps is constant on the letters by flatness.
But a vanishing coordinate would give one of the alternatives
of §2 with \(p q=0\), which (3) excluded. This proves
nonvanishing of the full differential of all four entries
without a recurrence. In particular the first entry is
\(s_{(d^k,1)}/H\) by replacing exponent \(g\) by \(r\).
For a stationary zero on the determinant-one torus the Euler
derivative vanishes too by homogeneity, so this also rules
out that possibility.

For the separate vertex test, the row operators \(E_{ij}\)
in the [rectangle proof](E7_ALL_RECTANGLE.md), §3, give
\(\sum_j E_{ij}E_{ji}=(n+d-k)E_{ii}\). The contraction term
from differentiating matrix entries is \(n E_{ii}\).
Moving the column action past the final derivative contributes
\((d-k)E_{ii}\) because the right action on the maximal-minor
module is by the determinant to power \(d\). In the trace the
off-diagonal term has limit
\(D_i^2\log H-D_iD_j\log H\) when \(x_i=x_j\), so it vanishes
at a flat tuple. If the entries of the moment are \(d\) on
\(I\) of size \(k\) and zero on its complement \(J\), the
following two polynomials must vanish respectively at all
letters of \(I\) and all letters of \(J\).
\[
 \sum_{s\in J'}m_s s\prod_{u\in J'\setminus\{s\}}(X-u),
 \qquad
 \sum_{s\in I'}m_s\prod_{u\in I'\setminus\{s\}}(X-u).
\]
Here primes denote sets of distinct letters. This is the
traced identity after clearing the distinct poles. The two
sets are disjoint by symmetry. Each polynomial is nonzero
by evaluating at any one of its poles before cancellation
of denominators, or directly at a letter in its own indexing
set. Thus \(|I'|\le |J'|-1\) and \(|J'|\le |I'|-1\),
a contradiction. This check uses the same Lie identity as
the main proof.

## 5. Two exact controls and limits

Take \(n=4,\ k=2,\ d=4,\ P=X^4+2X^2-2\). The four roots are
distinct and nonzero. The remainders of \(X^6,X^7\) modulo
\(P\) are \(6X^2-4,6X^3-4X\), so \(H=36\). Now
\[
                    P^2=X^6(X^2+4)-8X^2+4 .
\]
This is a low-high relation with quotient \(P\). The first
projective map is therefore constant on the marked letters.
There is no collision, so the log Hessian vanishes.
But the moment at each letter is
\[
               -2s^2/(s^2+4)=2\pm4\sqrt{3}/3 .
\]
Both values are real. In particular a real-moment obstruction
such as that for complete functions cannot extend to arbitrary
rectangles.

For a collision control take \(n=4,\ k=2,\ d=2\),
\(P=(X^2-1)^2\), so \(H=4\). We get
\[
 U_0=-1/2,\qquad U_1=X^2+1/2,\qquad
 B_0=-1/2,\qquad B_1=X^2-3/2 .
\]
Both projective maps are constant on the **set** of letters.
At either repeated sign \(s=\pm1\) both divided determinants
equal \(-s\), giving mixed log Hessian entry \(-1\) by (2).
A test only at distinct arguments would falsely report flatness.

Here is a direct check of both examples by a different calculation.
Use \(H=h_d^2-h_{d-1}h_{d+1}\) and the generating series of the
complete functions \(h_j\). In the first example \(h_2=-2\),
\(h_4=6\), and all odd \(h_j\) vanish. At a letter \(s=x_i\)
the values \(D_i h_4,D_i h_3,D_i h_5\) are
\(u_s=2-4s^2,\ v_s=s(s^2-2),\ -4v_s\), respectively, by
\(D_i h_j=\sum_{a=1}^j s^a h_{j-a}\). Thus \(\tau_i=u_s/3\).
For another letter \(t=x_j\), the same generating series gives
\[
  36D_iD_j\log H
   =12st(s^2+st+t^2-2)-2u_s u_t+8v_s v_t .
\]
When \(t=-s\) this reduces to
\(-8s^6-12s^4+24s^2-8=0\) modulo \(P(s)\).
Otherwise \(s^2+t^2=s^2t^2=-2\), so the three terms are
\(-24-48st,\ 24,\ 48st\). In the collision example
\(h_2=2\), the derivatives of \(h_1,h_2,h_3\) are \(s,1,3s\),
and \(D_iD_j h_2=st\). Hence for \(i\ne j\) one gets
\(D_iD_j\log H=-(1+st)/2\), as claimed, without dividing by
any differences of letters.

The remaining question of **rational** log moments at flat
rectangular points is separate. Finiteness for fixed labels
does not decide that arithmetic question uniformly in \(d\).
Neither this proof nor the real counterexample establishes
or disproves an extra local ramification packet for E7.
