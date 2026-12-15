# A fixed-plane sign test for paired spin weights

## The theorem and its tests

Use type \(B_n,\ n\ge4\), or \(D_n,\ n\ge6\) even. Let \(\lambda\)
be **strictly dominant with half-integral vector coordinates**.
Let \(E_j=|(\lambda+\rho)_j|\) in descending order. Put \(m=n-1\).
All tests below use only \(E_2,\ldots,E_n\).
For functions \(a(j),b(j)\), say the row test passes if for each
\(p+q=m,\ p,q\ge0\), the following \(m\) rows on \(j=2,\ldots,n\)
are independent.
\[
 \{a(j)E_j^{2i}:0\le i<p\}
          \ \cup\
 \{b(j)E_j^{2i}:0\le i<q\}.
\]

* In B test \(a(j)=1,\ b(j)=(-1)^{E_j}\).
* In D test \(a(j)=1,\ b(j)=(-1)^{E_j-1/2} E_j\).
  Swapping \(p,q\) already includes the complementary test.

**Theorem.** If the test passes, a nonconical branch of the
Springer–Cayley map has odd generic critical degree **on the pairs**.
Its meridian is odd on pairs, including without the determinant
hypothesis. In D the group on pairs is symmetric. In B this last assertion holds
under the one-divisor determinant hypothesis, including the
[double-bond gcd condition](BC_EDGE_GCD_DETERMINANT.md).

These tests are sufficient. For example they hold

* in B if the parities of the descending \(E_2,\ldots,E_n\)
  alternate, including all weights whose shifted gaps along this
  list are odd.
* in D if all these \(E_j\) agree modulo two.

For B, order the columns by \(E_j^2\). In a Laplace expansion
select a subset for the signed rows. The alternating signs of their
weights cancel the subset-dependent permutation sign, and all
Vandermonde minors have the same orientation in each size. For D,
after row signs the matrix is a generalized Vandermonde on distinct
positive arguments with distinct exponents. An alternating count
or Descartes proves nonsingularity (a combination of fewer than
\(m+1\) monomials cannot have \(m\) distinct positive roots).

This is a research deduction. The argument uses the
[fixed-plane proof](SIGNED_PLANE_PARITY.md), the
[specialization argument](WEYL_PARITY_AUDIT.md) and the
[general deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).
The new point is exclusion of **twisted** fixed orbits, including at
the toric boundary. No count on the individual sheets before pairing
would prove the stated sign.

## The ordinary fixed plane

Use \(F=D\Phi\) as in the fixed-plane proof. The effective lattice is
\(Q+\mathbb Z\lambda\), the full weight lattice in B and a half-spin
intermediate lattice in D. There is a central minus sign \(z\)
acting trivially on roots and by minus one on the half-integral
characters. The effective involution is \(j(t)=z/t\).
Use the quotient torus variety by this involution when counting
critical inverses.

Keep \(x,y\) free and let \(S\) consist of all tail sign changes
in B, the even ones in D. It has fixed plane spanned by the first
two coordinate axes. In B the fixed torus has tail vector letters
equal to \(1\), by testing the individual flips on spin characters.
In D it has all tail letters equal to \(1\) after common negation.
Indeed the pair flips have differences \(\pm e_i\pm e_j\) on
half-integral characters, so the tail letters must be equal signs.
One can use all these differences in the chosen half-spin lattice
by compensating parity outside the pair. The root coordinates in
D specify vector letters modulo common negation. Over these fixed
vector choices one also specifies the half-integral coordinate,
a square root of their product up to Laurent unit. The equations
just described suffice. There are the two central choices of lift.

Use a real planar vertex fold with \(x,y\) both negative, as in
the half-integral D proof. It has a real lift, varies on a
nonlinear planar target arc and supplies a simple ambient fold
with nonconical branch. The same first-lowering argument applies
in B. The involution \(j\) is free here and the quotient identifies
the two folds with this limiting pair.

Any real invariant interior pair lifts to real points, since
\(\bar t=j(t)\) is impossible on evaluating a spin character
of square norm \(-1\) in that equation. First suppose \(S\)
also fixes the individual points. Then the higher-height competitor
is excluded by the fixed-plane proof.

Here are the details needed to use that proof in the present types.

* In D the cosine restriction and Casimir calculation are unchanged
  from the odd-rank half-integral proof. The tail has at least four
  letters, so the transverse scalar argument still applies.
* In B the character restricted to the tail identity is obtained
  from \(p_j(t)=t^{E_j}-t^{-E_j}\) by the two-row procedure there.
  Use the B denominator, so in its notation
  \(B(y)=(Y-2)^k(y^{1/2}-y^{-1/2})\) with \(k=n-2\),
  \(Y=y+y^{-1}\). The confluent rows divide by the half-power
  difference before expansion at \(Y=2\). They give the same
  degree list in \(E_j^2\) times \(E_j\). Equation (3) follows
  by imposing the same one extra row. The denominator only requires
  a local square root, and \(L(-1)=0\) by the integral sine
  numerator. Hence \(y_0=-1\) is excluded by (5). Here the
  diagonal edge is again an \(A_1\) string times the tail dimension.
  Since the tail admits all sign changes and permutations, its Hessian
  block is scalar even when \(k=2\). The radial identity (7) holds
  with \(M=k(2k+1)\), \(\rho_1=k+3/2,\rho_2=k+1/2\) and
  \[
       R=(k+\tfrac12)\tanh(s/2),\qquad y_0=-\exp s .
  \]
  Each additional short root contributes its first-order drift
  \((t+1)/(t-1)\), giving precisely the indicated logarithmic
  denominator derivative. The right side of (8) is positive.
  In the D estimate replace \(k\) in the two linear weight
  coefficients and in the bound for \(|R|\) by \(k+1/2\).
  The remaining Casimir terms are nonnegative. Thus the transverse
  curvature comparison gives (10), impossible by the same estimate
  with \(k+1/2\) since
  \((e+R)^2+R'\le (|e|+k+1/2)^2<E_1^2\).

At equal height, the unique small solution and target scalars leave
only the original point and its central twisted inverse, which are
one letter here. This proves the needed ordinary fixed-plane test.
The row hypotheses have not yet been used.

## Interior pairs fixed only up to inversion

Avoid the finite set of images of inversion-fixed points.
An individually nonfixed invariant pair then specifies a nontrivial
character \(\eta:S\to\{\pm1\}\) describing the exchanges.
The corresponding action fixing one representative uses \(s\)
or \(js\) according to \(\eta(s)\). Its linear fixed space is the
\(\eta\)-space on cocharacters. Unless \(\eta\) is the sign on
one of the tail positions \(l\), this space is zero. Then there
are at most finitely many such points, since fixed loci of translated
monomial actions are empty or cosets of fixed subgroups. The tail
sign characters are distinct, including in D since \(k\ge4\).

In the remaining case, the untwisted subgroup forces every tail
letter except \(t_l\) equal to \(1\), using common negation in D
if necessary. This uses the even flips on at least three remaining
positions in D. A twisted element flips \(l\) alone in B or \(l\)
and one of the other tails in D. Its equation forces the first
two vector letters to be signs. There is no projective sign
ambiguity in D since a pinned tail letter is unchanged. Testing
on a spin character gives \(xy=-1\). For example choose the
all-halves exponent or change one sign at a pinned tail letter
not flipped, to meet the lattice condition. The twisted equation
says that the square of its value is \(-t_l\), whereas that
square is \(xy t_l\).

Now the B cosine-type half-spin dependence in each vector letter
forces the character to vanish at the negative pin, with gradient
supported on that coordinate alone. Explicitly each Weyl numerator
column \(t^{E_i}-t^{-E_i}\) divided by the short-root denominator
contains \(t^{1/2}+t^{-1/2}\). Division by the remaining Vandermonde
is polynomial in all \(t_j+t_j^{-1}\), preserving these factors.
In D the cosine term has the same vanishing factor by half-integrality.
Its sine term has vanishing factors at each positive pin by the same
division, hence zero gradient. This contradicts the two nonzero
first target coordinates. No twisted interior pair contributes.

## Twisted boundary points and the pin determinants

Take a complete invariant fan refining the coordinate orthants
and include the individual signed axis rays. Such a rational fan
works on the effective lattice, since multiplying a rational ray
by a lattice denominator does not change it. Form the proper quotient
by \(j\). An invariant boundary pair lifts to a point and its mate
in opposite nonzero cones, so again determines a character \(\eta\)
of the exchanges. On the cone of the chosen point average the
order vector of a general approaching arc under the corresponding
translated action. The average remains in the relative interior
and is nonzero. It pairs to zero with the limiting target, by the
log derivative residue argument of the specialization proof.
An untwisted average is excluded by the general choice on the
nonlinear target arc. Thus the average is along a single tail axis
\(l\), as above. Its cone is exactly that ray. After changing
chamber, write \(t_l\to\infty\) and all other vector letters finite
nonzero, using local finite lifts as necessary.

The angular coordinates are the remaining vector letters,
up to common sign in D. This follows by intersecting the effective
lattice with the perpendicular coordinate hyperplane, which removes
all half-integral characters. Hence \(z\) acts trivially there.
The untwisted fixing equations force all remaining tail letters
to be signs. In D an even flip avoiding \(l\) has no projective
ambiguity because it preserves the first vector letter. The twisted
flip including \(l\) then forces the first two letters to be signs.
For D use one other flipped tail letter. Its angular coordinate is
unchanged by the composition with inversion and therefore rules
out common negation. These equations on the boundary need not
impose the stronger spin fixing conditions of the interior. We
allow **all** angular signs.

Write \(u_i\) for centered log displacement of each angular letter,
and \(N,P\) for the sets of negative and positive pins. Put
\(\tau=1/t_l\) and \(a=\lambda_1>0\). The point of the tests is
the following exact local form,
\[
 \Phi=t_l^a \left(A(\tau,u)\prod_{i\in N}u_i
              + B(\tau,u)\prod_{i\in P}u_i\right),             \tag{1}
\]
with \(A,B\) analytic **units**, and with the whole second summand
omitted in B. Units on a finite cover suffice.

To prove it, extract the pin factors from the B determinant or the
two D determinants just as in the interior. The remaining quotients
are polynomials in the angular letter sums with a regular expansion
at \(\tau=0\) after removing \(t_l^a\). Their leading values come
from the highest exponent in position \(l\), leaving exactly the
rank \(m\) alternants on \(E_2,\ldots,E_n\) with the corresponding
denominators and extracted pins. In D, changing the sign of a shifted
coordinate in the sine determinant only changes an overall sign.

For B, at a positive pin take the odd Taylor series of
\(t^{E_j}-t^{-E_j}\) at \(t=\exp u\), dividing out the short-root
zero. At a negative pin take that series at \(t=-\exp u\) and
divide out the extracted pin zero. Its coefficients differ from
the positive ones by \((-1)^{E_j}\) before units. In each cluster
the variable \(t+t^{-1}\) differs from its center by a unit times
\(u^2\). Division by the intra-cluster Vandermondes therefore
takes precisely consecutive coefficient rows, up to invertible
triangular row changes. Distinct clusters have nonzero cross
Vandermonde. Removing \(E_j\) from each column gives the B test.

For D cosine, positive pins supply even powers of \(E_j\). At
negative pins the local cosine becomes a nonzero constant times
\((-1)^{E_j-1/2}\) times the odd series. Removing the pin zero
and taking confluent rows gives the other row family in the test.
For D sine the roles of odd and even are exchanged. Multiplying
columns by \((-1)^{E_j-1/2}\) gives exactly the complementary
test. Thus (1) holds **in the full chart**, including lower layers.

Finally a bounded target approaching such a point forces every
individual term of (1), and every one of its angular first
derivatives, to be bounded. Here is an argument avoiding any
division by possibly identically vanishing \(u_i\).
If one product is empty it is the only nonvanishing term inside
the parentheses at the center, making the radial target unbounded.
Otherwise let \(L\) be the maximum absolute value of \(t_l^a\)
times any displayed product with one angular factor omitted,
and let \(r=\max |u_i|\to0\). The complete scaled products are
\(O(rL)\). Each omitted product occurs by itself with unit
coefficient in the derivative for its omitted coordinate.
All derivatives of units contribute \(O(rL)\). Since the target
is bounded, \(L=O(1)+O(rL)\) is bounded. This also covers the
one-product case.

In each entry of \(F\), differentiation once more in log \(t_l\)
therefore differs from multiplication by \(a\) by \(o(1)\).
Indeed all additional derivatives of units contain \(\tau\).
Consequently
\[
                       D_l F\ \longrightarrow\ a h
\]
at a limiting target \(h\). But the limiting conormal \(v\) kills
that column, whereas \(v\cdot h\ne0\) at the chosen nonconical
fold. This excludes every twisted boundary point.

Apply the specialization count now to the quotient. It is proper
on the compactified graph, the involution is free near the chosen
limiting pair, and that ordinary fold contributes one there.
All other contributions come in even total by the two-group action.
Repeating with ramification weights \(e-1\) as in the
[plane sign proof](SIGNED_PLANE_PARITY.md) leaves the same single
fixed fold and gives odd meridian sign. This proves the theorem.
Failure of a row test can make a coefficient
in (1) vanish. The estimate on omitted products then needs a new
argument. Test failure is no evidence of an even branch sign.

## Removing the D row tests in whole ranks

There is a sufficient **rank-only** inequality. It gives the D theorem
for **all regular half-integral weights** in each rank
\[
 n=6,8,10,12,14,\quad 20,22,24,26,28,30,\quad
 36,38,40,42,44,46,
\]
among others. In particular combining the integer and half-integral
theorems gives a symmetric action on the deck orbits of **every
strictly dominant weight in D6 and D10**.

With \(m=n-1\), require that every finite interval \(I\) of positive
integers containing \(m\) satisfy
\[
                       v_2\left(\prod_{i\in I}i\right)<2|I|.   \tag{2}
\]
This is a finite test. Indeed an interval of length \(d\) starting
at \(a+1\), \(0\le a<m\), has valuation
\(d+s_2(a)-s_2(a+d)\) by Legendre's factorial formula, with \(s_2\)
the binary digit sum. It suffices, for example, to test lengths
through the bit length of \(m\).

Set \(t_j=(-1)^{E_j-1/2}\,2E_j\) on the columns, all distinct
integers congruent to one modulo four. The two row groups in the D
test are powers \(t_j^{b_i}\) up to nonzero row factors, with distinct
nonnegative integral exponents \(b_i\). We prove nonsingularity for
**any** such exponents.

Write \(t_j=1+4z_j\) and use determinant multilinearity, or
Cauchy–Binet, on the binomial expansions. Index the resulting terms
by increasing column degrees \(0\le l_0<\cdots<l_{m-1}\).
Each term is
\[
     4^{\sum l_j}
     \det\left(\binom{b_i}{l_j}\right)
     \det(z_i^{l_j}) .
\]
The term at \(l_j=j\) is nonzero since the first determinant there
is the Vandermonde on the \(b_i\) divided by \(\prod j!\).
In general multiplying the first determinant by \(\prod l_j!\)
gives an alternating polynomial with integer coefficients, divisible
over the integers by that Vandermonde. Similarly the second determinant
is an integral multiple of the ordinary Vandermonde on the \(z_i\).
Thus the ratio to the leading term has valuation at least
\[
                 2\sum_j (l_j-j) -
                         v_2\left(\prod_j l_j!/j!\right).
\]
Regard \((l_j-j)\) in reverse order as a partition. The factorial
product is the product of \(m+c-r\) over boxes in row \(r\),
column \(c\). Split its diagram into hooks based at the diagonal
boxes, using the arms to the right and legs below. Each such hook
contributes exactly one interval product containing \(m\).
By (2) the displayed valuation is strictly positive for every
nonempty diagram. Therefore the leading term cannot cancel.
This proves the rank-only assertion.

If (2) fails one can still test the actual row matrices. No necessity
of the interval inequality, or even of the row conditions, is asserted.

## Independent checks

[The exact Sage audit](tools/audit_spin_plane_pins.py) computes the
confluent pin coefficients directly from quotient Chebyshev polynomials
and compares their vanishing with the row tests. In its bounded lists
150 of 220 B4 profiles, 120 of 252 B6 profiles and all 252 D6
profiles pass the tests. In every profile the independent computations
agree, including both D terms. It also checks the two automatic
families in further ranks and verifies the displayed D ranks by
direct factorial valuations. The sample counts refer to the script's
chosen exponent ranges. The rank proof does not extrapolate from them.

In D4 triality already gives the unrestricted result by the integer
case of the fixed-plane theorem. The interval test above concerns
the higher paired D ranks.
