# Overlap of the radial endpoint supports

These are deductions for the remaining real line at \(q=0\)
of [the radial calculation](A_STRICT_CONTACT_RADIAL_LINE.md).
We work over the algebraic closure of the angular coefficient
field, with the letters and the two shifts \(u,h\) of
[the logarithmic calculation](A_STRICT_CONTACT_RADIAL_METRIC.md).
The coefficient vector \(P(t)\) lies in the fixed complement
of the shifts. Thus no nonzero vector coefficient of \(P\)
lies in the span of the constant vector and the slope \(b\)
in letter coordinates. We write \(D=\deg P\ge2\).

**Theorem.** No nonzero constant linear combination of the two
shifts can be rational in \(t\). In particular **no individual
letter** \(Z_i\) can be a monomial or even a rational function.
Here constant means independent of \(t\), allowing dependence
on the original angular parameters. This theorem uses the general
initial normal. An arbitrarily chosen stationary solution of
the product identity would not suffice.

## Distribution at the endpoints

Write \(a(S)=\sum_{i\in S}a_i\). The following refinement of
the first two moments is useful. For each \(j=0,\ldots,D\),
the weights of the sets of indices with exponent \(j\)
agree at **all** places above zero and infinity. Call them \(A_j\).
With \(P_i(t)=\sum p_{ij}t^j\) one has
\[
     \sum_i a_i p_{ij}/Z_i=A_j t^{-j}.
 \tag{1}
\]
Indeed for any \(l\ge0\), summing
\((t\partial_t)^l Z_i/Z_i\) with weights \(a_i\) kills
both shifts. The result is regular off the endpoints, and
bounded at the endpoints with value the \(l\)-th moment of
the exponents, by the local parameter calculation in the
logarithmic note. It is therefore constant. The bounds
\(0\le k_i,d_i\le D\) and integrality there give the claim
and (1) by the Vandermonde matrix for \(l=0,\ldots,D\).
This is also a proof of the two-parameter identity
\[
          \sum_i a_i Z_i(t')/Z_i(t)
                    =\sum_{j=0}^D A_j(t'/t)^j
 \tag{2}
\]
for independent points of the curve.

Some infinity exponent reaches \(D\) at every place,
since otherwise \(p_{\bullet D}\) would be in the shift span.
Thus \(A_D>0\), and
\[
           A_0=1+\sum_{j\ge2}(j-1)A_j>A_D .
 \tag{3}
\]
In particular \(0<A_D<A\).

## Leading shifts and their lines

At any place over infinity write \(T=(u_D,h_D)\) for the
coefficients of \(t^D\) in \(u,h\). There are no higher poles
relative to \(t\), by the letter bounds and two distinct slopes.
Let \(\mathcal T\) be the finite set of different \(T\).
Define the lines
\[
                H_i:\quad U+b_i H+p_{iD}=0 .
\]
At that place \(d_i<D\) if and only if \(T\in H_i\). In
particular the incidence weight at each \(T\) is \(A-A_D\).
A letter having \(d_i=D\) at every place over infinity is
necessarily \(c_i t^D\) for a nonzero constant \(c_i\).
Indeed its only zeros are over zero, where each exponent is
at most \(D\). Equality of the degrees of zeros and poles
forces \(k_i=D\) at every such place, so \(Z_i/t^D\) has
zero divisor. Similarly a letter with \(k_i=0\) at all places
over zero is constant, since it has no other zeros and its
infinity exponents are nonnegative.

It follows that \(\mathcal T\) has at least two points.
Otherwise the fixed set of letters with \(d_i=D\) exhausts
the weight \(A_D\) also at every place above zero. The leading
\(t^{-D}\) coefficient in the first stationary equation at zero
would give a vanishing proper reciprocal subsum at \(t=1\),
contrary to the general initial normal. This argument uses
that the **entire** highest group is fixed.

Suppose there is a nonzero rational shift combination.
It is polynomial, since the shifts have no finite poles.
If the combination is \(h\) up to scale then any two different
points of \(\mathcal T\) have no common incidence. This is
impossible since \(A-2A_D>0\) by (3). Thus the combination
can be written \(s=u+b_* h\), and the points of \(\mathcal T\)
are collinear with \(u_D+b_* h_D\) fixed. All \(h_D\) on these
distinct points are different.

## Reduction to four nonempty sets

Let \(B=\{i:b_i=b_*\}\), \(O=\{1,\ldots,r\}\setminus B\).
Every letter in \(B\) is polynomial and hence a monomial,
as its zeros can occur only at zero. For \(i\in O\), put
\[
       r_i=b_i-b_*,\qquad Q_i=(P_i+s)/r_i,\qquad
                          Z_i=r_i(h+Q_i).
\]
None of these letters is rational. Otherwise \(h\) would be
rational as well and \(\mathcal T\) a singleton.
In particular each \(H_i\) for \(i\in O\) meets \(\mathcal T\)
in exactly one point. These incidences partition \(O\)
into \(m=|\mathcal T|\) sets, all of the same positive weight
\(W\) because the total incidence weight is fixed and each
line from \(B\) contains either all or none of \(\mathcal T\).

The weight of exponent zero among letters of \(O\) over infinity
is at most \(W\), since only the incident set qualifies. At
every place over zero the weight of \(k_i=0\) in \(O\) is the
same, by the distribution and the monomials from \(B\).
Thus each place over zero has a set of vanishing outside
letters of weight at least \((m-1)W\). Those sets are specified
by \(h(0)=-Q_i(0)\). For distinct values of \(h(0)\)
they are disjoint. They cover \(O\), since a letter never
vanishing at zero would be constant. There must be at least
two such values. If the vanishing set were all of \(O\),
then the weight of exponent zero in \(O\) would be zero at
both ends. At infinity the leading order-zero reciprocal
sum would then come entirely from the fixed constant letters
in \(B\) of weight \(A_0>0\). This would again be a proper
vanishing subsum.

Consequently there are exactly two values of \(h(0)\),
\(m=2\), and the outside exponent-zero weight at both ends
is \(W\). At each infinity place all letters of the outside
incident set therefore have \(d_i=0\) and the other set has
\(d_i=D\). By the distribution the only outside exponents at
zero are \(0,D\) as well. The sets at the two ends with outside
exponent \(D\) meet in all four combinations. Indeed in (2)
take \(t\) to zero and \(t'\) to infinity, after multiplication
by \((t/t')^D\). The contribution from \(B\) is the weight
of its degree-\(D\) monomials, leaving the nonzero difference
\(W\) to come from that intersection in \(O\).

## The two stationary equations contradict genericity

Classify each letter of \(O\) by the degree-\(D\) and constant
coefficients of \(Q_i\), with two choices each. These are the
four nonempty sets just found, up to interchanging the two labels
at each endpoint. Their row and column weights are all \(W\).
Within a row, the coefficients of \(Q_i\) of degrees \(1,\ldots,D-1\)
are identical, since at the corresponding infinity place
the \(Z_i\) are bounded. They are also identical within
a column, since at the corresponding zero place they vanish
to order \(D\) relative to \(t\). Hence all these coefficients
are common. Transfer the common polynomial and the means of
the end coefficients to \(h\), writing the result as \(H\).
With \(x=t^D\), we obtain for \(i\) in cell \(\sigma,\tau\)
\[
       Z_i=r_i(H+\sigma p x+\tau c),\qquad \sigma,\tau\in\{+1,-1\},
                    \quad pc\ne0 .
\]
The diagonal cell weights are \(a,a\), the off-diagonal ones
\(b,b\), with \(a+b=W\). The symbols \(p,c,a,b\) are local
to this calculation.

Subtract \(b_*\) times the first stationary equation from the
second. Then
\[
    \frac{2aH}{H^2-(px+c)^2}
       +\frac{2bH}{H^2-(px-c)^2}=0 .
\]
Since \(H\) is not rational this gives
\[
       H^2=p^2x^2+c^2+\eta pc x,\qquad
                         \eta=2(b-a)/(a+b).
 \tag{4}
\]
In particular \(\eta\ne\pm2\). Put \(C_{\sigma\tau}=
\sum_{i\in(\sigma,\tau)}a_i/r_i\) and
\(V_{\sigma\tau}=\sum_{i\in(\sigma,\tau)}a_i/Z_i(1)\).
Let \(V_{B,D}\) be the same reciprocal sum at the initial
point over the degree-\(D\) monomials in \(B\), zero if
there are none. In the first stationary equation multiply
by \(x\) and use
\[
       \frac{x}{H+\sigma p x+\tau c}
            =\frac{H-\sigma p x-\tau c}{(\eta-2\sigma\tau)pc}.
\]
The coefficients of \(H\) and of \(t^0\) must vanish separately.
Substitute \(C_{\sigma\tau}
=V_{\sigma\tau}(H(1)+\sigma p+\tau c)\) and apply (4) at
\(t=1\). The two equations become
\[
 \sum_{\sigma,\tau}\frac{V_{\sigma\tau}}
                        {H(1)-\sigma p-\tau c}=0,\qquad
 \sum_{\sigma,\tau}\frac{\tau c\, V_{\sigma\tau}}
                        {H(1)-\sigma p-\tau c}=V_{B,D}.
 \tag{5}
\]

These are impossible for the initial normal. In fact the four
cell sums are projectively independent parameters in the sense
that their projective point is general in \(\mathbb P^3\).
If \(V_{B,D}\) is present, it is a fifth general coordinate.
Indeed \(A_0>W\) by (3), so \(B\) has at least one constant
letter outside these sets. The initial vector \((a_i/Z_i(1))\)
is projectively general in the hyperplane of sum zero by the
marked reciprocal formula. Projection onto disjoint nonempty
subset sums omitting at least one slot is a surjective linear
map from this hyperplane.

On the other hand \([H(1):p:c]\) belongs to the fixed conic
(4) at \(x=1\). For each point of this conic with the required
nonzero denominators, (5) consists of two independent linear
conditions on the four or five coordinates. Independence already
holds on the four cells since \(c\ne0\) and both signs occur.
The union over this one-dimensional parameter therefore lies
in a proper closed subset after taking closure. This contradiction
proves the theorem.

## Remaining configurations

In particular \(H_i\) must meet \(\mathcal T\) for every \(i\), since
otherwise its letter would be a monomial of degree \(D\).
For any two distinct points the common incidence weight is at
least
\[
       A-2A_D=1+\sum_{1\le j<D} j A_j+(D-2)A_D .
\]
The slopes on every such common set are equal. For \(D\ge3\)
any three points have positive common incidence weight by
\(A>3A_D\), so all the points are collinear. In the collinear
case with \(m\ge2\) points, the common lines have one slope
\(b_*\). The remaining slots are split into \(m\) sets of
equal weight \(W=A_D/(m-1)\), each incident with just one
point. At a place over infinity, the slots with \(d_i=0\)
among the common lines have weight at least
\(A_0-W>0\), because at most one outside set contributes.
If there were only one common line index, its letter would
be bounded at all infinity places and hence constant, excluded
above. In fact the common slots realizing \(d_i=0\) must
vary, since a slot present for every place would equally
be constant.

The proof does not by itself exclude these multiple varying
common slots or the noncollinear case at \(D=2\).

## More restrictions when the leading shifts are noncollinear

Assume now that \(\mathcal T\) is noncollinear. Then \(D=2\).
Set \(B_1=A-2A_2=A_1+1\). No four points of \(\mathcal T\)
are in general position. Otherwise every line would contain
at most two of them, giving total incidence weight at most
\(2A\). The prescribed weight \(4(A-A_2)\) exceeds this.
Consequently all but one of the points are collinear. Indeed
choose a line containing three points if there are at least
four points. Two further points outside it would yield four
in general position by choosing two of the three initial
points off the line joining the two others.

For a triangle of exactly three points let \(x_i\) be the
weight of the lines meeting just point \(i\) and \(y_{jk}\)
the weight meeting \(j,k\). Then
\[
        y_{jk}=B_1+x_i,\qquad A_2=B_1+\sum_i x_i.
\]
The first identity follows from inclusion-exclusion on two
incidence sets and the second by summing the line weights.
If the set has more than three points, choose the exceptional
point and call the others the main line points. Every side
joining the exceptional point to a main line point has
weight at least \(B_1\), as does the main line itself.
At each main line point the nonincident total is \(A_2\).
It contains all the other sides, so
\[
                   (|\mathcal T|-2) B_1\le A_2 .
\]

For each pair of points, at each infinity place realizing
one of those two points, some slot on their common line has
\(d_i=0\), since the entire \(d_i=1\) weight is \(A_1<B_1\).
For a fixed common line, the slots with \(d_i=0\) at an
incident place consist of exactly one class of equal
\(p_{i1}\). Thus the leading and linear coefficients of
the shifts there belong to a finite prescribed list. Use
the incidence point and two distinct incident lines through
it, choosing the coefficient class from each. If a common
line has weight above \(2A_1\), this class is fixed at
every incident place. In fact two distinct possible classes
would be disjoint and each would have weight at least
the line weight minus \(A_1\).

At an infinity place the subset of exponent zero therefore
has at least two distinct slopes. Write down the two stationary
sums using only those slots, with their fixed constant polynomial
terms and the unknown constant terms of \(u,h\). The limiting
pair is a real solution. The same Jacobian as in the metric
note is negative definite for these two equations. With
the leading and linear coefficients of the shifts fixed,
one thus obtains at most one formal branch **for each
constant pair**. There can be different chambers unless
ruled out. For example, when the exponent-zero support
has just three slots, the pair is unique. The reciprocal
vector on those three slots belongs to the one-dimensional
kernel of the two sums. Its scale is fixed by pairing with
the constant polynomial coefficients, since the resulting
sum equals the positive weight of the three slots. Thus the
three letters and then both shifts at constant order are
determined.

### Distinct endpoint data

The ordered lists of exponents at all endpoint places
determine each letter up to scale. Indeed their ratios
for identical lists have trivial divisor. No two letters
can have identical lists, since proportionality would force
a rational shift combination unless the proportionality
factor is one and both slopes agree, whereas identical
initial letters contradict genericity. Also
\[
                   \min_{\infty} d_i<\max_0 k_i
\]
for every \(i\). The endpoint averages, with local
multiplicities, agree by the degree of the divisor. The
reverse weak inequality would therefore make all exponents
the same for this letter, implying a monomial.

In particular every polynomial coefficient \(p_{ij}\)
is determined by a slope \(b_i\) and some shift data at an
endpoint. For \(j>\min_\infty d_i\), cancel the terms
of degree \(j\) in the expansion at an infinity place
realizing the minimum. For \(j\le\min_\infty d_i\), cancel
them at a zero place realizing the larger maximum of \(k_i\).
There is no free middle coefficient left. These are necessary
constraints on the noncollinear alternative, not a proof
that it is impossible.

## Independent algebraic control

Run the [conic control](tools/check_a_strict_contact_radial.py)
with

    python -B tools/check_a_strict_contact_radial.py

In the exceptional one-shift model, take \(D=3\), the four
cell weights \(2,3,3,2\) and a single constant letter of
weight six. The checker works modulo
\(H^2=t^6+4t^3/5+4\). It verifies both stationary equations,
the exponent \(A-1=15\) of the product, logarithmic speed
squared \(45\), and the kernel \(11+5(t'/t)^3\).
The initial point has no proper zero reciprocal subsum
among the thirty choices, yet it satisfies the two independent
equations (5) and is nongeneric. This is an abstract check
of the shift algebra, with no asserted realization by a
strict highest weight or an actual competing branch.
It shows why projective genericity in the last step of the
proof cannot simply be replaced by the no-subsum condition.

## A degree-three bound

Here is a further result if \(\delta=[L(t,u,h):L(t)]=3\)
and \(\mathcal T\) is noncollinear. In this subsection
\(L\) is the algebraic closure of the angular coefficient field.
There are then exactly three places over infinity, all simple,
and the points of \(\mathcal T\) form a triangle. The total
weight of its three side groups is \(3(A_1+1)+\sum x_i\).
The total weight of exponent one over the three infinity
places, counted with multiplicities of slots, is only \(3A_1\).
Thus there is a side slot of exponents \((2,0,0)\), up to
permutation. Indeed the weight of all such slots is at least
\(3+\sum x_i\). In particular this \(Z_i\) has degree two,
with one double pole \(P\).

Write \(\mathcal C\) for the smooth projective model. The map
\((t,Z_i)\) is birational to its image in the product of two
projective lines because the two degrees are coprime. The
bidegree \((2,3)\) gives arithmetic genus two by adjunction.
Thus the genus of \(\mathcal C\) is at most two.

This yields the rank bound \(r\le9\) by a parameter count,
which we include explicitly. All places above \(0,\infty\)
of the map \(t\) are simple. In fact every branch over a
real nonzero value has real letters, and hence both shifts
are real, by the metric note. The stationary Jacobian there
is invertible, so these points are real smooth branches,
after generic specialization of the coefficient data as in
that note. Ramification of order \(e>1\) over a real value
would give a nonreal nearby point over a real nonzero value.
In a real analytic local coordinate the map centered at that
value, using \(1/t\) at infinity, has the form \(\pm x^e\).
For a nonreal point itself, use disjoint neighborhoods of
it and its conjugate. This proves the assertion at both
endpoints. It can equally be seen by local expansions over
the real field.

Given the curve and \(t\), the functions \(Z_j/Z_j(1)\)
belong to a finite list, allowing a choice of initial point
above \(1\). Indeed their prescribed degree bounds at the
finitely many endpoint places leave finitely many divisors,
and scale is fixed. Subtract the vectors of these normalized
functions on two pairs of sheets, with the same value of
\(t\) within each pair. The resulting vectors span the
constant plane generated by
\((1/Z_j(1))_j\) and \((b_j/Z_j(1))_j\).
For independence take the leading differences at infinity
on the triangle. Thus the projective initial reciprocal
vector depends on at most **one** further parameter.
It has dimension \(r-2\). This count concerns algebraic
parameters. On a family of curves the functions with an
assigned divisor and one fixed nonzero value are determined
by linear equations in a Riemann–Roch space. Equivalently
over an algebraically closed field of definition of the
marked data, the normalized functions descend by uniqueness.

The curve with its map \(t\) uses at most six parameters.
Here are elementary bounds via the double cover \(Z_i\)
in the three genus cases. Its branch set consists of \(2g+2\)
distinct points by Riemann–Hurwitz and determines the double
cover up to isomorphism, by extracting a square root of a
rational function with the given odd valuations. Modulo
coordinate changes on the line this uses at most three
parameters for \(g=2\), one for \(g=1\), and none for
\(g=0\). The pole \(P\) is a ramification point of this
double cover. In the positive-genus cases, mark the two
other poles of \(t\) at cost at most two parameters.
The zero fiber of \(Z_i\), supported over zero of \(t\),
is either a single ramification point counted twice or a
pair exchanged by the double-cover involution. Specifying
it costs at most one parameter. Once a point over \(t=0\)
and the three simple poles are fixed, the function \(t\)
belongs to the subspace of the corresponding Riemann–Roch
space vanishing at that point. Its dimension is two for
\(g=1\) and one for \(g=2\), since the pole divisor has
degree three and constant functions evaluate surjectively.
This already gives at most six parameters for \(g=1\).

For \(g=2\) the paired zero alternative cannot occur.
If \(Z_i\) had two distinct zeros over zero of \(t\), the
degree-three pole divisor for \(1/t\) would admit three
independent sections \(1,1/t,1/Z_i\), contrary to
Riemann–Roch. Thus specifying the zero fiber of \(Z_i\)
uses no parameter. The bound is \(3+2+1=6\) here as well.
For genus zero an arbitrary degree-three rational function
uses at most four parameters modulo projective changes on
its source, by fixing the three poles. Combining these
bounds gives \(r-2\le6+1\), as claimed.

This applies only to degree three and noncollinear leading
shifts. It does not bound the degree of the radial extension
in the general comparison.

### Refining the parameter count to \(r\le8\)

For genus one, choose one slot from each side group so
that \(d_i=0\) at one of its incident places, possible by
the weight argument. The three vectors of pole orders
over infinity have a two in their respective opposite
positions, with off-diagonal entries of sum at most one
in each row. Thus they form an invertible matrix. The three
corresponding principal divisor relations on the elliptic
curve determine the three poles up to finite choices from
the three zero places of \(t\), since multiplication by a nonzero
integer on an elliptic curve has finite kernel, and we can
use the adjugate matrix of orders. Take one zero place as
origin. There are only two other zero places to choose, in
addition to the elliptic modulus and the scalar of \(t\)
given its divisor. This gives at most four parameters and
\(r\le7\).

For genus two, write the poles as \(P_1,P_2,P_3\) and
zero places as \(Q_1,Q_2,Q_3\), with \(P_1,Q_1\)
the fixed distinct ramification points just obtained.
We claim that \(P_2,P_3\) have at most one independent
parameter for fixed curve and fixed \(P_1,Q_1\). Embed the
curve in its Jacobian by subtracting a fixed point, using
the same symbols for the images. There is a nonzero
constant \(\Delta=P_1-Q_1\) with
\[
                    Q_2+Q_3=P_2+P_3+\Delta
\]
by the divisor of \(t\). Here \(\Delta\ne0\) by injectivity
of the Abel map. Choose any slot with unequal pole orders
\(d_2,d_3\) at \(P_2,P_3\). The invertible order matrix
of the preceding paragraph gives such a slot. Its divisor
implies
\[
              k_2 Q_2+k_3 Q_3=d_2 P_2+d_3 P_3+\Delta'
\]
with constant \(\Delta'\).

Suppose \(P_2,P_3\) independently general. If \(k_2=k_3\),
elimination gives a nontrivial constant integral combination
of independent points, impossible. Otherwise solve the two
equations for \((k_2-k_3)Q_j\), \(j=2,3\). Each expression
must use at most one of \(P_2,P_3\) with nonzero coefficient.
Indeed a sum of two nonzero integer multiples of independent
curve points has dimension two in the Jacobian because its differential
has two independent tangent lines at a general pair, since
the tangent directions of the Abel map are the nonconstant
canonical map, as follows by evaluation of regular differentials.
A single multiple of a curve point has dimension at most one.
The sum equation now forces, after possibly exchanging the
zero places, \(Q_2=P_2+\delta_2,\ Q_3=P_3+\delta_3\)
for fixed translations, using finiteness of integer-multiplication
fibers. A translation preserving this curve must be zero.
Indeed it would act trivially on the regular differentials
of the curve, which are restrictions of translation-invariant
differentials of its Jacobian. It would therefore act over
the canonical double cover. The nontrivial deck involution
acts by minus one on the differentials since it negates the
Abel map up to translation. This leaves the identity, contrary
to \(\delta_2+\delta_3=\Delta\ne0\).

Thus one parameter is saved for genus two, leaving at most
five for the marked map \(t\) and giving \(r\le8\), as
asserted. These improvements still concern only the
noncollinear, degree-three case.

There is a useful subcase in genus two. If every side group
has a slot bounded at both incident places, all three poles
of \(t\) are Weierstrass points, as each is the sole double
pole of a degree-two function. The double cover of a genus-two
curve is unique up to coordinate changes on the line, since
two genuinely distinct degree-two maps would give a birational
map onto a curve of bidegree \((2,2)\) and genus at most one.
With \(\iota\) its involution, \(t+t\circ\iota\) is constant,
since the simple poles cancel at the three fixed points.
It vanishes at the fixed zero \(Q_1\), so \(t\circ\iota=-t\).
The other two zero places may at first be permuted. In fact
they too are fixed. The divisor of zeros is linearly equivalent
to the three fixed poles, and if the two other zeros were
exchanged they would give a double-cover fiber inside the
degree-three zero divisor. This is impossible by the same
Riemann–Roch argument as above. Hence all six places are
Weierstrass points. Every letter has invariant divisor, so
the involution acts on each by a constant sign. Each has at
least one double pole by noncollinearity of the leading points,
so that sign is positive. It follows that all exponents are
even and \(A_1=0\). The curve and \(t\) now use at most four
parameters, yielding \(r\le7\) in this subcase.
