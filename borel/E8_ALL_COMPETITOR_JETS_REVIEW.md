# Independent check of the restricted jets and the quadratic test

The [restricted-operator note](E8_ALL_COMPETITOR_JETS.md)
obtains necessary equations from the full E8 numerator. This
audit starts from those equations and proves a slightly stronger
finite statement. For the operator estimates, including the
moving radii, see the [scale audit](E8_ALL_VERTICAL_REVIEW.md).
The deductions here are internal mathematical checks.

## Statement

Use the D6 invariants and degrees in increasing order
\[
 (a,b,c,h,d,e)=(e_1,e_2,e_3,\prod Z_i,e_4,e_5),
       \qquad (2,4,6,6,8,10),
\]
where the \(e_i\) are elementary in the six squares. Write
\(\pi=\prod_{i<j}(Z_i^2-Z_j^2)\) and
\[
 P_m^0(Z)=\sum_{\alpha\in E8}(\alpha,(Z,0,0))^m,\qquad
 m\in\{2,8,12,14,18,20,24,30\}.
\]
Let \(V_n\) consist of degree-\(n\) homogeneous invariants \(H\)
satisfying \(P_m^0(\partial)(\pi H)=0\) for all eight \(m\).

**Claim.** In characteristic zero \(V_n=0\) for \(n>38\),
and the upper bounds for smaller degrees agree with the
dimensions in the operator note. For \(4\le l\le38\), take
\(0\ne H\in V_l\), \(Q\in V_{2l-2}\) and \(c_0\ne0\). Over
\(\mathbb C\),
\[
                    F=Q-c_0\sum_i(\partial_i H)^2
\]
is nonzero and contains no square of a nonconstant D6-invariant
polynomial. A complex bilinear form is meant.

Thus a repeated formal factor with **invariant initial form**
is already impossible in the quadratic case at the principal
radius. Indeed an earlier nonzero term of the vertical \(Q\)
would be harmonic, hence squarefree by
[the real harmonic argument](E8_ALL_COMPETITOR.md), §2. With
all such terms absent the displayed \(F\) is the initial
form, even with arbitrary higher terms in the corner germ.
The harmonic argument here concerns the real precursor. The
finite assertion about \(F\) also holds for complex \(H,Q\).
No sign hypothesis on the divisor is needed in this test.

## A second linear construction

The [checker](tools/check_e8_all_competitor_jets_review.py)
works in \(\mathbb F_{1009}\) and uses no bases from the
first calculation. D6 sign changes force all six exponents
of an invariant or alternant to have the same parity
\(\varepsilon\in\{0,1\}\). The alternants in degree \(n+30\)
have a basis obtained by antisymmetrizing
\[
          \prod_i Z_i^{2L_i+\varepsilon}/(2L_i+\varepsilon)!,
 \qquad L=\lambda+(5,4,3,2,1,0),
\]
where \(\lambda\) runs over the partitions of \(n/2-3\varepsilon\)
of length at most six. We check up to \(n=48\), so all
factorials are units. Every alternant is divisible by \(\pi\)
by vanishing on the D6 mirrors, with invariant quotient.

For \(m=2j\) and \(|s|=j\), the coefficient of \(Z^{2s}\)
in \(P_m^0\) is
\[
    \frac{m!}{\prod_i(2s_i)!}
       \left(2^{7-m}+
       \begin{cases}
         28 & |\operatorname{supp}s|=1,\\
          4 & |\operatorname{supp}s|=2,\\
          0 & \text{otherwise}.
       \end{cases}\right)
\]
The first six signs on the 128 half-roots are uniform. The
other roots have two nonzero entries, with seven choices
for the partner of a fixed index. This proves the formula
and excludes odd exponents. For each input alternant,
subtract \(s\) from \(L\), discard negative entries or
repetitions, and sort with sign. Divided powers account for
all differentiation coefficients, and \(P_m^0(\partial)\)
commutes with antisymmetrization. Stacking the eight actions
gives the common kernel.

Conversion to elementary generators is independent of
these derivatives. Multiplying an ordinary alternant by
\(e_j\) increments a subset of \(j\) entries of \(L\).
A collision gives zero and no strict inversion is possible.
Multiplication by \(h\) changes parity and increments every
entry of \(L\) if the old parity was odd. The checker starts
at \(\pi\), applies these rules and multiplies by the
factorials to move to the divided powers. Every conversion
used is checked for invertibility.

The modular kernel dimensions in degrees \(0,2,\ldots,48\) are
\[
  1,0,1,2,1,3,3,2,5,3,3,5,2,3,3,1,2,1,0,1,
  \quad 0,0,0,0,0.
\]
Their sum is 42. A nonzero minor modulo 1009 is nonzero
over \(\mathbb Q\), giving upper bounds in characteristic
zero. The [first computation](E8_ALL_COMPETITOR_JETS.md)
gives equality. The sequel needs only the bounds.

To stop at 48, argue in characteristic zero by induction.
For \(n\ge50\), each of the six invariant-generator derivatives
applied to \(\pi H\) is alternating, solves all eight equations
and lowers the degree by 2 to 10. It must vanish by induction.
Since \(\overline H\) has no constant term in the generators,
\((\pi\overline H)(\partial)(\pi H)|_0=0\). This positive
Hermitian Fischer norm forces \(H=0\). Odd degrees were
excluded by \(-I\in W(D6)\).

## The polynomial family and reduction of the entire identity

Over an algebraic closure absorb \(-c_0\) into \(H\) by a
square root. For the modular family take coefficients \(t_i\)
of the computed kernel in degree \(l\) and \(s_j\) of the
kernel in degree \(2l-2\). Above degree 38 the latter block
is absent by the characteristic-zero bound. The polynomials
multiplying \(s_j\) and \(t_i t_k\) for \(i\le k\) are
independent over the prime field, checked by column rank in
each degree with \(V_l\ne0\). In a single-column test the
polynomial is checked directly for nonvanishing.

For clarity, the metric used for the gradient product follows
from \(E(u)=\prod_i(1+u Z_i^2)\) and
\[
 \nabla E(u)\cdot\nabla E(v)
   =4uv\frac{uE'(u)E(v)-vE'(v)E(u)}{u-v}.
\]
For \(i\le j\) this gives
\[
 \nabla e_i\cdot\nabla e_j=
  4\sum_{k=0}^{i-1}(i+j-1-2k)e_k e_{i+j-1-k}.
\]
Use \(e_0=1,e_6=h^2\), and zero for later indices.
Direct differentiation gives
\(\nabla e_i\cdot\nabla h=2(7-i)e_{i-1}h\) and
\(\nabla h\cdot\nabla h=e_5\).

Suppose \(F=D^2R\) with nonconstant invariant \(D\).
One can take weighted homogeneous factors, since the
highest and lowest degrees both add in products. The quotient
is invariant by cancellation. A complex solution gives one
over a number field by the Nullstellensatz, using the
original equations with rational coefficients and a nonzero
coordinate in every required nonzero vector. This argument
also applies separately to a proposed vanishing \(F=0\).

At a place over 1009 rescale \(H\) by \(u\) and \(Q\) by
\(u^2\), extending the number field if needed. Choose the
valuation of \(u\) so their elementary-generator coefficient
vectors become integral, with at least one unit between them.
They still satisfy the restricted equations and reduce to
members of the modular kernels. Column independence now ensures
that \(F\) reduces to a nonzero polynomial. This also proves
nonvanishing over characteristic zero. Separately normalize
the vectors of \(D,R\) to be primitive. Both reduced sides are
nonzero, so their proportionality scalar is a unit. The reduced
\(D\) still has positive weighted degree. It is sufficient to
rule out this identity over the algebraic closure of the
residue field.

## Row-span witnesses

Give \(s_j\) weight two and \(t_i\) weight one. Coefficients
of \(F\) in the six invariants then all have weight two.
Use the last generator \(v\) actually occurring in the reduced
\(D\). The coefficient of every monomial in the later
generators is a multiple of \(D^2\), so terms of remaining
weight below \(2\deg v\) must vanish. Row reduction of these
linear conditions in \(s_j,t_i t_k\) gives equations \(E\)
and the surviving coefficient forms \(L\) modulo \(E\).
The underlying parameters throughout are \(s_j,t_i\), so
the rank-one constraint on products is automatic. A residual
degree at most one in \(v\) immediately excludes the divisor.

For degree bound \(d\ge2\) the binary degree-\(d\) discriminant
of \(F\) in \(v\) must vanish identically. Indeed homogenizing
in \(v\) retains the squared nonconstant factor over the
function field of the remaining variables. This also works
when the actual degree drops. Substituting any constants for
the remaining variables gives necessary equations. The checker
uses a fixed seed for reproducibility and ignores specializations
with identically absent top coefficient in the polynomial
parameter ring.

To show a list of weight-two forms vanishes, take a specified
power \(r\). Form the matrix whose rows are all monomial
multiples of \(E\) and the chosen discriminants of total
weight \(2r\). Adjoin the \(r\)-th powers of the test forms.
Unchanged rank proves ideal membership, hence vanishing over
the algebraic closure. Normally the test forms span the
surviving coefficients of \(v^i\) for \(i\ge2\). Thus no
polynomial of degree at least two in \(v\) survives. Each
positive result is an exact ideal-membership witness.
There is no probabilistic inference from substitutions.

Some informative cases of the replay are below. The two
ranks before and after adjoining the test powers coincide.

| \(l\) | \(v\) | \(d\) | \(r\) | substitutions | matrix rows × columns | rank |
|---:|:---:|---:|---:|---:|---:|---:|
| 12 | \(h\) | 3 | 4 | 64 | 1432 × 690 | 676 |
| 16 | \(e\) | 3 | 5 | 192 | 3072 × 1792 | 1776 |
| 18 | \(e\) | 3 | 5 | 96 | 672 × 161 | 157 |
| 22 | \(h\) | 6 | 12 | 12 | 60 × 25 | 25 |
| 22 | \(e\) | 4 | 7 | 240 | 3600 × 3060 | 3060 |
| 26, 28 | \(e\) | 5 | 10 | 24 | 360 × 231 | 228 |
| 26, 28 | \(e\) | 3 | 6 | 24 | 690 × 91 | 91 |
| 32 | \(e\) | 6 | 12 | 40 | 200 × 25 | 25 |

The higher-degree reductions use four extra steps.

* At \(l=22,v=h\) the linear equations contain the squares
  of \(t_0,t_1,t_2+122t_3+366t_4\) in the computed basis.
  Thus two free parameters suffice. The checker confirms
  degree at most six before using the displayed sextic test.
* At \(l=26,28,v=e\) use the quintic discriminant first to
  kill only powers four and five. Augment the linear conditions
  by those coefficients, then use the cubic discriminant.
* At \(l=24,26,28,v=d\) the surviving coefficient matrix
  has rank one. Its polynomial generator has gcd one with
  its \(d\)-derivative.
* At \(l=30,34,38\) the family is already a line. The gcd of
  its generator and its two derivatives in \(a,e\) is one.

All gcd tests survive passage to the algebraic closure.
A common factor after extension would give a common factor over
the prime field by taking the product of the distinct conjugates
of a monic irreducible factor. The checker exhausts all degrees
and all six choices of last generator.

~~~sh
sage -python tools/check_e8_all_competitor_jets_review.py
~~~

This exclusion concerns invariant square factors in the stated
homogeneous family. It does not establish general squarefreeness
of every complex polynomial involved. A vanishing corner quadratic
requires the separate [quartic analysis](E8_ALL_QUARTIC.md).
