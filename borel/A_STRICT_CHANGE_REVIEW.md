# Audit of the changing incidence argument

**15 December 2026.** The object is the trace-normalized
Springer–Cayley gradient of a strictly dominant character of
\(\mathrm{SL}_n(\mathbb C)\), \(n\ge7\), on its effective torus
with character lattice \(Q+\mathbb Z\lambda\). This is a local
proof in the real comparison of the [strict type A program](A_STRICT_GUIDE.md).
All statements below concerning the radial obstruction are project
deductions. No assertion of external review or priority is intended.

## Conclusion and inputs

The noncollinear quadratic case with \(A_1>0\) is impossible.
In particular a split common incidence line with varying bounded
classes does not escape the argument. The real-fiber test below
also works for a fixed bounded class. The earlier rational-cubic
test for that special case can be omitted.

This review starts at the [quadratic radial line](A_STRICT_CONTACT_RADIAL_LINE.md)
and uses the following earlier results.

1. The [metric calculation](A_STRICT_CONTACT_RADIAL_METRIC.md)
   gives a smooth projective model with field \(L(t,u,h)\), where
   \(L\) is the algebraic closure of the angular coefficient field.
   The real letters \(Z_i=P_i(t)+u+b_i h\) are units away from
   \(0,\infty\). The two stationary sums vanish. Every endpoint
   exponent is in \(\{0,1,2\}\).
2. The [endpoint argument](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
   gives fixed weights \(A_j\) for the three exponent classes at
   each endpoint, \(A_0=A_2+1\), no rational letter, and
   \(\sum_i a_i p_{ij}/Z_i=A_j t^{-j}\), where \(p_{ij}=[t^j]P_i\).
   The initial projective vector \([1/Z_i(1)]\) is general in
   the hyperplane \(\sum_i a_i X_i=0\), with \(r=n-1\) and
   \(\lambda=\sum_i a_i\alpha_i\).
3. The [spanning argument](A_STRICT_RADIAL_GENUS.md) gives
   \(H^0(K_C-E)=0\) for \(E=t^*(\infty)\) on this curve \(C\).
   In fact the reciprocal vectors evaluated on the conjugate sheets
   have full row rank by the symmetric pencil with distinct simple
   roots in the [curvature calculation](A_STRICT_RADIAL_SHAPE.md).
   Thus the functions \(t^2/Z_i\) in \(\mathcal L(2E)\) attain
   rank \(N=\deg t\) at a general fiber \(E'\sim E\).
   The kernel is \(\mathcal L(2E-E')\). Riemann–Roch gives
   \(h^0(K_C-E)=h^0(K_C-E-E')\). The latter space is contained in
   the former, so any differential vanishing on \(E\) vanishes also
   on every general \(E'\). It must be zero.

The proof below rechecks the use of these hypotheses. It does not
derive the existence of the radial model from the original jets.
The [even-exponent case](A_STRICT_PARITY_ENDPOINT.md) is separate.

## A sign identity on a real covering

Let \(t:C\to\mathbb P^1\) be unramified above the real line including
infinity, with all points over the real line real. Let \(X,Y\) be
real meromorphic functions with zeros only over zero and poles only
over infinity. Assume \(X/Y>0\) on a whole fiber over some finite
nonzero real number. At zero write \(k_X,k_Y\) for the two orders,
and at infinity \(d_X,d_Y\) for the pole orders, all nonnegative.
Then
\[
 \sum_{P\mid 0}\left\lceil\frac{k_X(P)+k_Y(P)}2\right\rceil
  =
 \sum_{P\mid\infty}\left\lceil\frac{d_X(P)+d_Y(P)}2\right\rceil .
 \tag{1}
\]

Indeed the number of real sheets where the ratio is negative
is constant on each open half-axis by the real covering property
and the unit condition. One count is zero by hypothesis. At
each endpoint the local parameter \(t\) or \(1/t\) changes sign
from one half-axis to the other. Consequently the count on the
other half-axis is the number of points at that endpoint with
odd order of the product \(XY\). This uses the equality of
ratio and product signs. There is no requirement to identify
the sheets of the two half-axes globally. The degree of the
zero divisor of the product equals that of its pole divisor.
Adding the two parity counts to these respective degrees and
dividing by two proves (1).

To check the covering hypothesis in the present application,
specialize at a general real angular point preserving the
finite divisor data, as in the metric calculation. At a real
finite nonzero value of \(t\), the imaginary parts of the two
stationary equations combined with the imaginary parts of
the shifts give \(\sum a_i(\operatorname{Im} Z_i)^2/|Z_i|^2=0\).
Thus all letters are real, and two distinct slopes recover both
real shifts. The stationary Jacobian in the shifts is negative
definite because all weights are positive and the two slope
columns are independent. Hence the stationary branches there
are analytic and unramified. No additional point can appear
with the same two coordinates and a different germ, by local
uniqueness and generation by \(t,u,h\). At either endpoint a
place with ramification index \(e\) admits the expansions in
the parameter \(t^{1/e}\) or \(t^{-1/e}\). Reality on the two
rays of arguments \(0,\pi/e\) forces all nonzero Laurent
coefficients to have exponents divisible by \(e\).
The generating functions would all have integral orders in
the base parameter, forcing \(e=1\). This argument also gives
real endpoint germs.

For a common line the leading equations
\(p_{i2}+(1,b_i)T=0\) coincide. Hence two slots \(i,j\) there
with both \(p_{i1}\ne p_{j1}\) and \(p_{i0}\ne p_{j0}\)
give \(X=Z_i,Y=Z_j\) with \(X-Y\) affine of nonzero slope
and nonzero intercept. Its root provides the real fiber with
ratio one. At zero the supports of \(X,Y\) are disjoint.
Their orders are at most two, so the left hand side of (1)
is at most \(N\). At infinity over the line the orders
are \((1,0),(0,1)\) or \((1,1)\), since the difference
has a pole of order one. Off that line both orders are
two. Thus the right hand side is \(N+p\), where \(p>0\)
counts the places off the line, positive by noncollinearity.
This is impossible. No assumption that a particular slot
ever becomes bounded was needed.

If a common line splits, meaning it has at least two different
linear coefficients, this test forces all its constant
coefficients to coincide. For slots with identical linear
coefficient compare them with a slot of a different coefficient.
It follows that all linear coefficients within a split line
are distinct as well, since otherwise two initial letters
would coincide. We will call such a split line pure.

## A regular differential

Here is a direct construction verifying the test in
[the zero-count note](A_STRICT_RADIAL_ZEROS.md).
Put \(m=r-2\), take angular variables \(z_1,\ldots,z_m\),
and for distinct omitted and reference slots \(i,k\) use
\[
 \Theta=t^{-1}Z_i\bigwedge_{j\ne i,k} d\log(Z_j/Z_k).
\]
These are absolute differentials relative to the original
constant field. Changing the reference changes the wedge
by a sign, via the ratios along a new spanning tree on
the nonomitted slots. Changing the omitted slot rescales
by a nonzero constant independent of the angle and of \(t\).
For example divide \(\sum a_j/Z_j=0\) by \(1/Z_k\)
and differentiate to replace one log-ratio row. The
transition factor, aside from sign, is a weight ratio
times the inverse change in the prefactor \(Z_i\).

The projective image of \((1/Z_j)\) has differential of rank
\(m\) by marked genericity. Its \(t\) derivative is nonzero
at the generic point. Otherwise all ratios belong to \(L\),
so the product identity would make each letter have order
\((A-1)/A\) above zero, contrary to integrality. Thus some
\(\Theta\wedge dz_s\) is nonzero. Dividing out the base
volume gives a nonzero relative differential \(\omega\).
It is regular away from the endpoints by the unit hypothesis.
Over infinity omit a slot with \(d_i=0\), over zero one with
\(k_i=2\). In both cases the prefactor has order one, exactly
offsetting the possible simple pole in the logarithmic frame.
To see this in absolute coordinates, let \(x=1/t\) or \(x=t\)
at the endpoint. Laurent expansion coefficients are algebraic
over the angles. Differentiating in the frame \(dx/x,dz_j\)
preserves lower bounds on order, including for the angular
components. In particular a ratio \(1+O(x)\) among nonomitted
slots gives one additional zero of \(\omega\), by choosing
that ratio as a row of the wedge. Disjoint such pairs supply
their zeros additively. This proves both regularity and the
extra vanishing needed below. In particular the curve cannot
be rational.

## If no common line splits

I checked the [pencil argument](A_STRICT_RADIAL_PENCIL.md)
using only the positive genus just proved. Write the shifts
as \(t^2 T+tU+O(1)\) at infinity. Every pair of leading
points lies on a common incidence line by overlap weight
at least \(A-2A_2=A_1+1\). Hence on an unsplit common
line all incident slots have exponent zero. Any exponent
one would force that for every slot on the line, exceeding
\(A_1\). At each \(T\), two independent such lines fix \(U\).
Differences of \(U\) between two points are parallel to
differences of \(T\). Comparison on a noncollinear triple
and then on each further point gives \(U=cT+d\) with a
single scalar and vector.

Exponent one at \(T\) is therefore carried by a fixed set
\(J_T\) of slots incident only at that point, of weight
\(A_1>0\). For \(i\in J_T\) the poles of \(V_i=t^2/Z_i\)
are precisely the places with leading point \(T\), all
simple. At any other leading point \(S\), \(V_i\) has a
single finite value on all places over \(S\). Comparing
the sizes of these two sets of places, then reversing the
roles, shows that all sizes agree. Thus each set is a
complete reduced fiber of each \(V_i\) in these groups.
Two such functions are fractional linear transforms of
one another. Indeed use the same two disjoint fibers for
both and send their values to zero and infinity. The
resulting functions have the same divisor.

Set \(x\) equal to one such \(V_i\). The constants
\(\delta_i=p_{i1}-cp_{i2}+(1,b_i)d\) vanish outside
the union of the \(J_T\), because every slot meets some
leading point and \(\delta_i\) is its linear coefficient
at each incident point. The two stationarity relations
and the moments imply
\(\sum_i a_i\delta_i V_i=A_1t-cA_2\).
Hence \(t\in L(x)\) and the degree of \(t\) on the
\(x\)-line is the number of distinct leading points,
at least three. If two of the slots had distinct slopes,
their letters would recover both shifts over \(L(x)\),
contradicting positive genus. With a common slope,
\(1/V_i-1/V_j\) is rational in \(t\) and has degree
at most two in \(x\), so must be constant. Within one
\(J_T\) the quadratic coefficients coincide. Thus this
constant vanishes, excluding more than one slot there.
There would be at least three equal weights \(A_1\),
impossible by strict concavity of \(a_i\) for strictly
positive Dynkin labels.

## Two pure lines

For a pure split line with \(l\) slots, \(Z_i/t\) are the
translates of a single function \(f\) by distinct constants.
Every endpoint is in the pole fiber or a designated finite
fiber where one of these translates vanishes. Indeed at
infinity off the line they all have simple poles. On the
line some slot must have exponent zero because its weight
group exceeds \(A_1\), and only one can have it. At zero
all slots either are nonvanishing or have positive order
since their constant coefficients agree. In the latter
case at least one order is two because they cannot all be
one. Only one can be two. The resulting fibers are reduced
and none contains a point away from the endpoints. Thus
each of the \(l+1\) fibers has size \(2N/(l+1)\).

Every slot in this line contributes exponent one at the
\(l-1\) designated fibers different from its own. Hence
the mean contribution of this line to exponent-one weight
over both endpoints is \((l-1)/(l+1)\) times its weight.
That weight exceeds \(A_1\), so at most two split lines
are possible. Also, any leading point outside all split
lines has only exclusive exponent-one slots. Their total
weight \(A_1\) would be missed by the incidence union of
two points on any split line. The split line would then
have weight at least \(2A_1+1\). This is impossible, since
each of its \(l\) slots has weight at least the line weight
minus \(A_1\) by its designated fiber. This gives an upper
bound \(l A_1/(l-1)\le2A_1\) for the line weight.
Noncollinearity requires at least two split lines. Thus
there are exactly two, one with two slots and the other
with \(l\in\{2,3,4\}\) by the mean bound.

Take labels of the finite and pole fibers of these two
functions as rows and columns. A pair of occupied
finite-finite cells with distinct rows and distinct columns
would cost at least the sum of the two line weights in
exponent-one mass over the two places, exceeding \(2A_1\).
Hence all finite-finite cells lie in one row or one column.
There is at least one by the fiber sizes. With only one
finite row used, the other row must fit in the pole column,
giving \(2N/3\le2N/(l+1)\). With only one finite column used,
\((l-1)2N/(l+1)\le2N/3\). Either gives \(l=2\). Exchanging
the groups if needed leaves possible pairs
\[
 (2,\infty),\quad(1,1),\ (1,2),\quad
                       (\infty,1),\ (\infty,2).
\]

Let \(f,g\) be the two functions. A relation among
\(1,f,g,fg\) would give a fractional linear transformation
between them, since both are nonconstant. This identifies
the two triples of labels. Normalize each triple by taking
the ratio of its two slot quotients. The triples become
\(0,1,\infty\), so the two initial ratios would be related
by a fixed permutation of these three values. This is
impossible. There are at least five slots, so the four
coordinates of the marked reciprocal vector are
projectively general, and the two ratios of disjoint pairs
are algebraically independent.

At poles of either function the corresponding two slots
have ratio \(1+O(x)\) with \(x\) the endpoint parameter.
Neither slot is the omitted one for the regularity proof.
Thus \(\omega,f\omega,g\omega,fg\omega\) are regular,
and they are independent by the preceding paragraph. By
\(H^0(K_C-E)=0\) their evaluations over infinity have rank
four. At finite labels the evaluation vector is proportional
to \((1,f)\otimes(1,g)\), possibly zero. At a pole its factor
is interpreted as \((0,1)\), by multiplying that pair by
\(x\) before evaluating. Consequently at least four of the
five cells occur **over infinity**. In particular a column
\(j\) occurs in both the first and the pole row there.

Write \(x_1,x_2\) for the row weights, \(B=x_1+x_2\),
and \(y_j\) for the column weights of total \(C'\).
Let \(O,Y\) be leading points with labels \((1,j)\) and
\((\infty,j)\). Choose \(X\) on the first line only, possible
since that line is common. Its label is \((2,\infty)\) so
\(x_1\le A_1\). At \(O\), \(x_2+C'-y_j\le A_1\).
Hence at least \(x_2\) of exponent-one weight at \(Y\) is
outside its split line. Such slots are exclusive to \(Y\),
since the other split line misses \(Y\) and other common
lines there are unsplit. But the slots missing both \(O,X\)
have weight \(B-A_1-1\le x_2-1\) by inclusion-exclusion.
This contradiction completes the independent audit.

## Checks and limits

Run [the exact checker](tools/check_a_strict_change.py) with

    python -B tools/check_a_strict_change.py

It enumerates unordered pairs of endpoint profiles through
degree 14. Of the degree-compatible pairs, 5,180 with a
simultaneous double pole fail parity and 1,547 without
one pass parity. A degree-two rational example
\(t=x-1/x,\ X=x-1,\ Y=1/x+1\) is totally real and shows
why the strict excess at infinity matters. A degree-three
example
\[
 t=\frac{x(x^2-1)}{x^2-x-1},\qquad
 X=x^2,\qquad Y=\frac{(x^2-1)^2}{x^2-x-1}
\]
has real simple endpoint fibers and \(Y-X=t-1\).
It has the mixed endpoint pattern but fails full reality.
At \(t=1\) its cubic has discriminant \(-23\). Thus testing
only real endpoint fibers would be insufficient.

The same checker examines 3,861 small integral label tables
with prescribed marginals, of which twelve pass the
finite-pair test. It checks the ranks of all 31 nonempty
subsets of the five possible tensor rows. These finite
controls do not replace the all-degree proof. In particular
the transfer from the monodromy comparison still uses
the prior metric, overlap, genericity and spanning results.
