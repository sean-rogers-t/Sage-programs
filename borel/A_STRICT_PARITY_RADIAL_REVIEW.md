# Audit of the degree bound and collinear exclusions

This is a separate review of the
[degree proof](A_STRICT_RADIAL_DEGREE.md),
[degree-three exclusion](A_STRICT_RADIAL_CUBIC.md),
[at least three collinear points](A_STRICT_CONTACT_RADIAL_COLLINEAR.md)
and [two leading points](A_STRICT_CONTACT_RADIAL_TWO.md).
I find the stated deductions valid for \(n\ge7\) in the
real residual chart. The
[endpoint and conic note](A_STRICT_PARITY_RADIAL.md)
contains my own derivation of the two-end conic, its
exclusion in the remaining two-point setting and separate
checks on the metric and overlap inputs.

## 1. Degree and cardinality

In the degree proof the incidence totals give
\(l(x-1)\le y\le p_0x/(p_0-1)\). The first inequality counts
disjoint groups with bounded common slots. In the second
each common slot is nonvanishing over exactly \(p_0-1\)
values at zero, though it may have several branches over
the remaining value. The extremal derivative lemma and
the complementary counts in the endpoint review force
\(l=p_0=2\) for \(x>2\). The alternating relation for any
cycle of bounded common letters already contradicts
projective genericity on this proper subset. Thus the graph
is a forest and one of the slope groups has a single slot.

For the normalized inverse Cartan columns, the \(i\)-th
entry of column \(k\) divided by its column sum is
\(2\min(i/k,(n-i)/(n-k))/n\). This proves the bound
\(a_i/A\le2/n\) and, at \(n=7\), at least \(3/7\) for
any four slots. For degree \(D\ge3,\ m\ge3\), the single
slot has weight fraction at least \((x-1)/(2x+m)\),
strictly above \((2m-3)/(5m-4)\). This exceeds \(2/7\)
for \(m\ge4\) and \(2/8\) for \(m=3\). In the remaining
\(n=7,m=3\) case, the outside sets weigh less than \(1/3\)
of the total and have at least four letters since three
equal singleton values violate strict concavity. This
contradicts the four-slot bound. At \(m=2\) the two-point
identity forces both sets to meet every highest-exponent
group over zero. A singleton outside set would itself
have that exponent at every place over zero, giving a
monomial. Thus the same four-slot test applies at
\(D=4,n=7\), where the outside weight is below \(1/3\).
The single-slot lower bound already excludes \(D\ge5\)
and \(D=4,n\ge8\).

## 2. Elimination of the cubic

For \(D=3,m=2\), the conic lists from the endpoint proof
give at most three common slots, with exponents at zero
bounded by two. The degree-two case for the full function
field is excluded by the trace argument. I checked also
the independent count in the cubic note. A normalized
unit on the conic with fixed divisor is unique up to
the chosen normalization. With finitely many possible
endpoint divisors, the normalized differences under the
involution depend on at most the two projective conic
parameters. Their span after rescaling by the actual
initial coordinates has dimension two by the exclusion
of rational shift combinations. It contains the all-ones
vector, hence before rescaling contains the initial
reciprocal vector. A projective line varying with two
parameters cannot supply a projectively generic point
in dimension \(n-3\ge4\).

Thus the full degree is at least four. The curvature
bound requires at least six slopes since the unit vector
with that fixed equality pattern varies in dimension at
most the number of distinct values minus two. Five
outside slots would all have distinct slopes. The highest
exponent sets over zero have at least three slots by the
two stationary sums and therefore intersect pairwise.
Over the same conic point an intersection fixes the
constant, linear and quadratic coefficients of the
remaining shift, hence the whole set. There are two base
points, so some slot belongs to all highest groups. The
resulting monomial is impossible.

With six or more outside slots \(n\ge9\). The common
weight exceeds half the total since both bounded common
groups exceed \(W\). Two slots would give at most \(4/n\),
so there are three common slots and \(n\ge10\).
Now \(W/A\ge(1-6/n)/2\ge2/n\), impossible for the single
bounded slot with weight strictly greater than \(W\).

## 3. At least three collinear points

At \(D=2,\ m\ge3\), \(x>2\) again gives the conic. If
no tangent slot occurs, any two exponent-two groups
over zero intersect, since their weight is \((m-1)W\)
in total outside weight \(mW\). A shared slot fixes the
constant and linear coefficients over either specified
conic point, contradicting the absence of a monomial
as before. Thus each infinity sign has one nontangent
slot and there is precisely one tangent slot. The latter
has weight at most \(W\), since there must be two distinct
intercepts of the nontangent slots by the bound \(A_0>2W\).
The singleton nontangent at each sign forces at least two
bounded outside slots by the two stationary equations.
Consequently \(n\ge2m+4\).

For the two largest slots \(X_1,X_2\), each strictly
larger than \((m-2)W\), strict concavity forces adjacency.
The two endpoint-to-peak linear interpolations give
the lower bound \((n-3)(m-2)W/2\) on the other weights
combined, while they total at most \((m+1)W\). This
leaves just \(m=3,n=10\). In each two-slot outside row
the two distinct slopes determine the sign of \(s/t\)
and the first-order coefficient of \(h\). The remaining
stationary equation after canceling the common slope has
only two bounded fractions with distinct slopes relative
to \(B\). Clearing them gives a nonzero linear equation
in the constant coefficient of \(h\). Its simple root
gives a unique expansion. Hence there are exactly three
unramified infinity places, impossible over the conic.

## 4. Two leading points

For \(D=m=2\) the case with two distinct intercepts at the
extremal slopes is the conic exclusion in §5 of the endpoint
review. I reconstructed the shared-intercept proof separately.
Let \(N-M\) be the number of full-curve places at zero with
that common intercept \(\beta\). Then each extreme slope has
exactly \(M\) places at infinity. The other shift has fixed
value for each fixed intercept, since two different values
would give disjoint vanishing outside groups of weight
\(W-1+x\), where \(x\) is the nonvanishing common weight.
This either exceeds \(W\) or leaves weight two after taking
two groups, impossible by \(a_i\ge3\).

If every common slot vanishes at \(\beta\), the nonvanishing
outside set there has weight \(W+1\), hence meets both rows.
Any such slot has at most \(2M\) zeros by degree and at least
twice the number of places belonging to the opposite row
as poles. This forces exactly \(M\) places in each row,
then the whole nonvanishing set has exponent two at any
other place over zero, exceeding the available weight \(W\).

Otherwise a slot of another intercept has zeros of degree at
most \(2M\), poles of degree at least \(2M\) from the two
extremes, and therefore equality. The other intercept is
unique, and the slot must be bounded at all nonextreme
infinities. Unless the already excluded conic arises,
there is a third infinity slope. The product of the two
extreme letters and this slot has pole order two at every
infinity and zero order two at every zero, hence equals
a constant times \(t^2\). This gives a cubic subfield with
rational parameter \(v=(s-\beta)/t\) and exactly three
unramified places over each endpoint. Write \(q=N/3\).
The regular differential excludes \(q=1\). Three free
parameters after simultaneous affine normalization give
at most four projectively general common letters, since
all their intercepts come from the two endpoint values
and any non-infinity slope must arise by tangent contact
on at least one branch.

At the two cubic points \(P,Q\) above \(\beta\) the derivatives
of \(s\) are distinct. One can choose \(P\) free of common
tangent letters. There is an outside row \(J\) with at most
\(q\) places at infinity, by counting the poles of a slot
nonvanishing over \(\beta\). The exponent-two outside sets
at \(P\) have weight \(W\) in a fixed subset of weight
at most \(2W-1\), so they intersect and determine the same
first jet. The two row equations of §5 of the endpoint
review apply directly to the \(q\) branches above \(P\),
forcing at least \(q\) exponent-two slots in row \(J\).
At most one can vanish over the point of the other
intercept. The rest have pole degree at least \(4q\)
and zero degree at most \(4q\) over \(P,Q\) together.
Thus each has exponent two also over every point above
\(Q\), fixing the first jet there. Since the two derivatives
of \(s\) differ, at most one such slot is possible.
It follows that \(q\le2\).

To verify the opposite bound, trace the nonzero regular
differential \(\omega\) to the rational cubic field, where
the trace vanishes. The trace of \(h\omega\) can have at
most six poles counted with multiplicity since the three
infinities are unramified and the pole orders at most two.
Locally subtract the fixed affine jets of \(h\) at \(P,Q\)
and its fixed value at the other point above zero before
taking this trace. This gives at least five zeros. The
degree of a canonical divisor on the rational curve is
\(-2\), so the trace vanishes. If \(q=2\), then \(1,h\)
span the extension, impossible by nondegeneracy of trace.
This completes my check of the collinear exclusion.

## 5. A restriction in the noncollinear case

Write \(W=A_2\), \(H=A-2W=A_1+1>0\). Every leading
point over infinity is incident with total weight
\(A-W>A/2\) of slot lines. If there are at least four
distinct points, some three must be collinear. Otherwise
the weighted number of incidences would be at most \(2A\).
Let \(\ell\) contain three, and denote the weight of slot
lines equal to \(\ell\) by \(b\). If there were two points
outside \(\ell\), the sets of nonincident slots there
would have common weight at least \(b\). Consequently the
line joining those two points would have weight at least
\(A-2W+b=H+b\). At least two of the three original points
avoid that line. Applying the same argument to them would
give \(b\ge2H+b\), a contradiction.

Thus all remaining noncollinear configurations have one
point off a line through the others. This description
includes a triangle. It does not itself exclude any such
configuration.

## 6. Finishing the case with no split common line

The [rational pencil argument](A_STRICT_RADIAL_PENCIL.md)
in fact gives an exclusion by strict concavity. I checked the
hypotheses as follows. With \(A_1>0\), no splitting on common
lines forces the first shift jets to be homothetic to the
leading points by the same argument as in §1 of
[the zero-middle-weight calculation](A_STRICT_PARITY_ENDPOINT.md).
For each leading point \(T\) the exponent-one set \(J_T\)
is therefore fixed at every place above that point and consists
only of indices incident to \(T\) alone. For each \(i\in J_T\)
the function \(V_i=t^2/Z_i\) has simple pole fiber \(E_T\).
At every \(E_{T'}\) with \(T'\ne T\) it has constant nonzero
value. The two degree comparisons in opposite directions give
equal sizes of all these fibers. Thus all these functions are
linear fractional in any one, say \(x\), since matching one
zero and one pole fiber determines a function up to scale.
The moment identity with \(A_1>0\) expresses \(t\) in this
field \(L(x)\), with degree \(m=|\mathcal T|\ge3\).

Two different slopes in the union of these sets would recover
the two shifts over \(L(x)\), impossible by positive genus.
Consequently each difference \(1/V_i-1/V_j\) in the union
is rational in \(t\). Its degree in \(x\) is at most two,
so it is constant since \([L(x):L(t)]\ge3\).
Now for \(i,j\) in the **same** \(J_T\), their \(p_{i2}\)
are equal by incidence and the common slope. Thus
\(Z_i-Z_j\) has degree at most one in \(t\), but is a
constant times \(t^2\). Hence \(Z_i=Z_j\), impossible for
distinct slots by projective genericity. Each nonempty
\(J_T\) is therefore a singleton. This gives \(m\ge3\)
distinct slots of the same weight \(A_1\), impossible for
the strictly concave sequence of simple-root coefficients.
Thus at least one common line must split.
