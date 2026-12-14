# Independent checks on the three end supports in E8

Use the notation of [the end comparison](E8_ALL_ENDS.md).
The two calculations are [Demazure and differential checks](tools/check_e8_all_ends.py)
and [Euclidean and arithmetic checks](tools/check_e8_all_ends_review.py).
They do not import one another. The first uses SymPy, the
second only integer and rational arithmetic in standard Python.
This note separates finite root and character computations
from the geometric deductions.

## 1. Lattice and leading layers

In twice the usual Euclidean coordinates E8 has 112 two-sign
roots and 128 parity half-roots. Restriction to the last two
coordinates sends the simple roots, in the orthogonal basis
\(\eta=(e_8+e_7)/2,\ \beta=(e_8-e_7)/2\), to
\((0,1)\) at 1, \((1,-1)\) at 8 and zero elsewhere.
Differences under sign changes of two of the first six
coordinates already give the 60 D6 roots on the half-roots.
All differences lie in D6 since the E8 lattice meets the
first six-coordinate space in the integral even-sum lattice.
Thus the full fixed torus in the parity calculation is
connected. The reflections in \(2\beta\) and \(2\eta\)
belong to E8, fixing the D6 space pointwise. In particular
the mixed real structure has exactly \(X\) real and
\(|Y|=1\) on the fixed plane.

For an independent check of the character expansions, use
the Weyl group word obtained by reflecting \(\rho\) successively
at positive simple pairings until reaching \(-\rho\). Its
120 letters give a reduced word for the longest element.
The first verifier applies the simple Demazure operators
to the full highest weight monomial without truncation.
For a term of simple pairing \(l\), use the sum over
lowering deficits \(0,\ldots,l\) when \(l\ge0\), zero at
\(-1\) and the negative sum over raising deficits
\(1,\ldots,-l-1\) when \(l<-1\). Each final multiplicity
is positive on its support, and the result has the Weyl
dimension.

| \((p,q)\) | Dimension | Distinct weights |
|---|---:|---:|
| \(1,1\) | 779247 | 56881 |
| \(1,0\) | 3875 | 2401 |
| \(2,0\) | 4881384 | 188641 |
| \(0,1\) | 248 | 241 |
| \(0,2\) | 27000 | 9361 |

Second moments there are half the sum of squares of the
pairing with the simple coroot at 2, i.e. the moment on
a unit vector. The second calculation instead uses the
Euclidean coordinate at 1 inside D6. It gives the same first
layers and also explains the extension from these checks to
arbitrary labels.

* For both ends active the two first layers are the 32
  half-roots with the specified last two signs and the 12
  vector letters. Neither omitted label contributes to the
  shifted numerator at loss one.
* On \(p\omega_1\) the first layer has the 64 half-roots
  with positive eighth coordinate. The second roots are
  the 14 vectors with eighth coordinate one and just one
  other nonzero coordinate. Add to them the unordered
  pairs with repetition in the first layer. On either
  extreme seventh coordinate the mass is \(528+1\)
  and the moment is 272. At the middle they are \(1024+12\)
  and \(512+2\). This is complete for \(p\ge2\).
  At \(p=1\) the Cartan square removed by the Weyl numerator
  is one of the two halves of \(\bigwedge^7\mathbb C^{14}\).
  Indeed the sums with one choice from each opposite pair
  include the two doubled spin highest weights, each
  generating a module of Weyl dimension
  \(1716=\binom{14}{7}/2\). Reflection exchanges them.
  Enumerating seven-element subsets and dividing by two
  gives removed masses \(462,792,462\) and moments
  \(252,420,252\). This recovers the table in §2.
* On \(d\omega_8\) the 56 roots of pairing one with
  \(2\eta\) have multiplicities \(12,32,12\) at
  \(-1,0,1\) on \(2\beta\), with moments \(2,8,2\).
  At \(d=1\) the E7 roots and zero weights give the
  second correction with coefficient 32 at angular
  exponent one. At \(d\ge2\) unordered pairs of 56
  roots plus the single grade-two root give coefficient
  \(12\cdot32=384\) there. In both one-ended calculations
  the first possible omitted numerator contribution is
  at label plus one, by the first omitted step in any
  reduced word.

## 2. The two edge exclusions

For E7, the primary verifier reflects the E7 diagram roots
and uses the signed product over the 30 perpendicular positive
roots. The second starts with \(\theta=2\beta\) and transports
the list of D6 positive roots along one reflection word for
each image \(r\) of \(\theta\). The sign of the word times
the signs of the transported roots is
\((-1)^{\operatorname{ht}(r)-1}\) for each positive \(r\).
This is the Weyl numerator sign after the D6 alternant is
removed, since transport of its product changes sign once
per negative transported root. The shifted exponents are
\(j=\operatorname{ht}(r)+p(r,\theta)\). Incorporating the
negative letter gives the three bands of §3. The small
overlap cases give at most two changes among positive
exponents in both calculations.

Here is an additional pin check independent of the E7 parity
classification. With the common sign in the main proof, half
the first log derivative of the substituted numerator at 1 is
\[
 M(p)=\sum_{r>0}(-1)^{p(r,\theta)}j
                  \prod_{\delta>0,\ (\delta,r)=0}(\delta,\rho+p\theta).
\]
On each parity class the number of varying factors makes
its degree at most 18, checked directly on all perpendicular
lists. At fixed parity \(\sigma\) its formula is
\[
       M(p)=283115520(2p+a_\sigma)
                         \prod_{j\in J_\sigma}(p+j)
\]
where \(a_0=21,\ a_1=13\) and the multisets are
\[
\begin{aligned}
 J_0&=(2,4,4,6,6,6,8,8,8,10,10,10,12,12,14,16),\\
 J_1&=(1,3,5,5,7,7,7,9,9,9,11,11,11,13,13,15).
\end{aligned}
\]
The first verifier evaluates the two fixed-sign polynomials
at 19 arguments each. The second verifies positivity by
nonnegative forward differences at zero, with positive
constant, in \(p=2l+\sigma\). Consequently the denominator's
simple pin zero cancels exactly once. The numerator root at
1 removes one of the at most five positive roots in the
Descartes argument, and inversion pairs all remaining ones.
In particular no higher-growth E7 edge can supply the required
three vanishing derivatives of orders zero, one and two.

For D7 write \(C_j=[y^j]f_d\), \(T_j=[y^j]T_d\). Direct
power expansion of the two generating functions gives
\[
       C_j=\binom{d-|j|+11}{11},\qquad
       T_j=2\binom{d-|j|+12}{13}
\]
on \(|j|\le d\), with zero outside. For example in the
first series the two geometric denominators contribute
\(t^{|j|}/(1-t^2)\). Multiplication of the radial equation
by \(y-1\) gives at \(y^j\)
\[
 \begin{aligned}
 0={}&((j-1)^2+12(j-1)-d(d+12)) C_{j-1}+66T_{j-1}\\
     &+(-j^2+12j+d(d+12)) C_j-66T_j .
 \end{aligned}
\]
For \(1\le j\le d+1\) this is polynomial in \(j,k=d-j+1\)
of degree at most 13 in each. The second calculation checks
the full 14 by 14 interpolation grid, with inversion giving
the other coefficients. The first differentiates the
generating function itself, including the second derivative
in a transverse vector coordinate. Both formulas show the
extreme coefficients of \(T_d/2\) are one, also at \(d=1\).
At \(y=-1\) the two series become
\((1-t)^{-10}(1-t^2)^{-1}\) and
\(2t(1-t)^{-12}(1-t^2)^{-1}\), positive in all required
degrees.

## 3. Independent checks on the fold comparisons

**Diagonal square.** Use the ordinary two log directions
instead of sum and difference. In Cauchy–Binet at
\(y=-x+u x^2\), a pair of weights contributes the square
of its two by two determinant times the product of its
masses and monomials. Put \(P=2p\) here. Terms through
order two give
\[
            (32u+8Q_{20})P^2-32^2(2P-1)^2 .
\]
The central \(xy\) coefficient has zero pairing determinant
with the top. Multiplication by four recovers the sum and
difference calculation for \(A=2P\). Substitution in the
transverse moment gives the nonvanishing coefficients in §2.
The first verifier differentiates the two-variable expansion
symbolically before displacement. The transverse derivative
is taken with the normal held fixed, so it has order one
after stripping, even though the scalar itself has order two.

**Equal growth at an edge.** For an inner selected weight the
pulled back equation with radial parameter frozen has limiting
form \((D_{\rm ang}-r)H\) because the normal derivative of the
radial monomial contributes a constant times \(H\). The
coefficient of \(D_{\rm ang}\) and \(r\) are nonzero. The
opposite endpoint paths in the proof are tested directly
on the 14 D7 vector vertices and 126 E7 root vertices. Every
neighboring pair differs before scaling by a D6 root and is
exposed by its sum. Thus the angular derivative vanishes
on those edges and the remaining multiple of their full
string is squarefree. This proof uses only those edge
polynomials, leaving vertices elsewhere free to disappear.
The leading Laurent polynomial is squarefree in the full
seven directions. Restricting the pullback just to the
angular axis could lose this property, which is why the
transverse variables are kept.

For a selected end corner and a competing highest-root edge,
the derivative in (2) of the main proof is spatial at fixed
normal. Both competing moments there are bounded after
scaling by \(\epsilon^A\). If the scaled transverse scalar
had nonzero limit, the right side of the scaled equation
would grow as \(\epsilon^{-1}\) or \(\epsilon^{-3}\),
respectively. Hence its limit vanishes and the D7 radial
equation applies. The stationarity identity comes from
the limiting two by two plane Hessian. With nonzero radial
exponent \(L\) its determinant is proportional to
\(L^2(fD_y^2 f-(D_y f)^2)\). The prescribed leading
plane line has rational coordinates in that frame, making
\(R=D_y f/f\) rational without any assumption on \(c\).
If the radial component were zero then \(f=0\), and the
simplicity argument would already contradict the determinant.

**Last ray.** The fixed torus used at the last step has one
real letter and one circle letter. The latter keeps all
analytic orders uniform as the former tends to zero. At the
two limiting roots \(P''=0\) the absolute value of \(P'\)
is 24. At the same first output, the negative real choice
and opposite imaginary limit could agree to leading order.
The ratio of the next coefficient to \(P'\) is
\[
              \frac83-8\quad(d=1),\qquad
              32(2r-1)/r^2\quad(d\ge2).
\]
Both are nonzero. The direct symbolic check allows an arbitrary
linear angular displacement before comparing coefficients.
Thus the second-order exclusion uses no assumed angular
derivative of the implicit branch.

The sign argument uses weighted specialization over the smooth
chosen germ. It is insensitive to other critical points outside
the joint fixed locus, which contribute evenly. The calculations
above do not prove uniqueness of all critical inverses. They do
not compare two inner weights.

## Reproduction

~~~sh
python -B tools/check_e8_all_ends.py
python -B tools/check_e8_all_ends_review.py
~~~
