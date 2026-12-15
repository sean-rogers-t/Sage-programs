# Two leading pairs on the residual radial line

These are project deductions under the real strictly dominant
comparison of [the degree proof](A_STRICT_RADIAL_DEGREE.md),
\(n\ge7\). Use the notation of
[the independent endpoint proof](A_STRICT_PARITY_RADIAL.md),
§§1–3, with \(D=2\) and \(m=2\). We treat here the case
where the two extreme slopes have the same intercept and the
shift need not a priori give a conic. Together with
[the conic exclusion](A_STRICT_PARITY_RADIAL.md), §5, this
excludes **all** configurations with two leading pairs.

Write \(B\) for the common slope slots, \(O\) for the others,
and take the centered shift \(s\) in place of \(u+b_*h\).
Then
\[
 \begin{array}{ll}
        Z_i=s-\alpha_i t-\beta_i & i\in B,\\
        Z_i=s+R_i(t)+r_i h,\quad r_i=b_i-b_*\ne0,\quad
                          \deg R_i\le2 & i\in O .
 \end{array}
\]
Common slots have this affine form since every common
infinity exponent is at most one. The two outside incidence
groups are called rows. Each has weight \(W\). At infinity
an outside slot has exponent two precisely at places of
the other row. The endpoint totals are \(A_2=W,\ A_0=W+1\).
Write \(F=L(t,s,h)\), \(N=[F:L(t)]\), and work on the
smooth projective model over the algebraic closure \(L\)
of the angular coefficient field. All endpoint places are
unramified.

## The extremal edges

There is a common slot bounded at each extreme slope of
\(s/t\) over infinity. If different intercepts can be chosen,
the conic follows from the two complementary counts as in
[the endpoint proof](A_STRICT_PARITY_RADIAL.md), §§3–4.
Otherwise let \(\beta\) be the common intercept of the two
extreme edges, and denote the extreme slopes by
\(\alpha_-,\alpha_+\). The corresponding two letters
\[
                     X_\pm=s-\beta-\alpha_\pm t
\]
have simple zeros at all places over \(t=0,\ s=\beta\)
by the extremal derivative lemma. There is another value of
\(s\) at zero by the endpoint proof. Write \(N-M\) for
the number of places above zero with value \(\beta\).
Each extreme slope occurs \(M\) times above infinity by
the divisor count of \(X_\pm\). Thus \(0<2M\le N\).

At any prescribed value \(s(0)=c\), the value of \(h(0)\)
is fixed. Indeed let \(x\) be the weight of the \(B\) slots
not vanishing there. The set of vanishing outside slots
has weight
\[
                    2W-(W+1-x)=W-1+x .
\]
Two different \(h(0)\) give disjoint sets of this weight.
If \(x>0\), it is at least three by strict dominance,
making that impossible. For \(x=0\) the two sets leave
weight two, also impossible since each weight is at least
three. We use here \(W>1\).

### All common slots have intercept \(\beta\)

At the \(N-M\) places above this value the nonvanishing
outside set \(I\) is fixed by \(h(0)\), and has weight
\(W+1\). It meets both rows. For \(i\in I\) the total
zero degree is at most \(2M\), and the pole degree is at
least twice the number of infinity places of the opposite
row. Thus each row has at most \(M\) such places. This
forces \(N=2M\), with \(M\) places per row. All inequalities
for each letter of \(I\) are now equalities. Consequently
all those letters have exponent two at every other place
over zero, impossible since \(W+1>A_2\).

### A common slot with another intercept

Suppose \(Y=s-\beta'-\gamma t\) is such a slot.
It has zeros over at most \(M\) places above zero,
each of order at most two, and simple poles over the
\(2M\) places at the extreme slopes. Therefore there
is equality. The \(M\) places all have \(s(0)=\beta'\)
with derivative \(\gamma\), and all nonextreme infinity
slopes, if any, equal \(\gamma\). If \(N=2M\) there are
two slopes and two intercepts, the conic case already
excluded. Hence \(N>2M\).

## The cubic subfield

All three infinity slopes now occur. The product
\[
                           X_+ X_- Y=C t^2                       \tag{1}
\]
has the indicated form with \(C\ne0\). Indeed at every
infinity place exactly two factors have a simple pole
and the third has nonzero finite value. The sum of the
zero orders at each place over zero is two. All factors
are units elsewhere. This gives a monic cubic equation
for \(s\), irreducible since there are three distinct
slopes. The field \(F_0=L(t,s)\) is rational. On setting
\(v=(s-\beta)/t\), equation (1) becomes
\[
            (v-\alpha_+)(v-\alpha_-)
                     (\beta-\beta'+(v-\gamma)t)=C,
\]
so \(F_0=L(v)\). The three slopes ensure \(v\) is not
constant. The base \(F_0\) has three points over zero
and three over infinity. Each has \(q=N/3\) points
above it on the full curve, by unramifiedness. In
particular \(M=q\). At zero there is one base point
over \(\beta'\) and two over \(\beta\). These last
two have distinct derivatives of \(s\), since \(v\)
is their coordinate. Also \(q\ge2\), since
[the regular differential](A_STRICT_ALTERNATE_RADIAL_TRACE.md)
on the full curve precludes a rational function field.

We have \(|B|\le4\). To see this, replace \(s\) by
\((s-\beta-\gamma t)/(\beta'-\beta)\). All common
letters are scaled by the same nonzero number after
changing their affine parts accordingly. Equation (1)
now has only three parameters, the two shifted and scaled
extreme slopes and the new constant. Each common letter
is determined up to finitely many choices for fixed data.
Its intercept is an endpoint value of the new shift, and
its slope is either an infinity slope or its zero is
double somewhere, fixing the slope by differentiation.
In fact for a slope not occurring at infinity the pole
degree on \(F_0\) is three and there are at most two
points of that intercept. The initial common slots are
projectively general, so their number is at most four.

The three indicated common letters \(X_+,X_-,Y\)
have no double zero over the two base points with value
\(\beta\). Any fourth letter can have a double zero
at at most one of these points since the derivatives
there differ. Choose one point, denoted \(P\), with
no such double zero in \(B\). Call the other one \(Q\)
and the point over \(\beta'\) by \(R\).

## A smaller infinity row

At \(R\) the slot \(Y\) has exponent two and is the only
common slot with this intercept, since any other one with
intercept \(\beta'\) would have the very same slope by
the zero count. Thus \(z=a(Y)\le W\). Over the two
points \(P,Q\) of value \(\beta\) the nonvanishing
outside set \(I\) has weight \(W+1-z>0\). Each element
of \(I\) has zeros only above \(R\), hence total zero
degree at most \(2q\). Its opposite row at infinity
therefore has at most \(q\) places. Choose one such
row \(J\). Every slot in \(J\) has pole degree at least
\(2(N-q)=4q\) from the other row alone.

All points above \(P\) have fixed \(h_0=h(0)\) by
the initial observation. The outside exponent-two set
has weight \(W\), is contained in the fixed vanishing
outside subset of weight \(W-1+z<2W\), and any two
such exponent-two sets therefore intersect. A shared
slot fixes \(h_1=[t]h\) since \(s\) has fixed expansion
at \(P\). Thus the entire set \(S\) of outside slots
of exponent two is fixed above \(P\).

## Counting the second coefficients

Use the row argument of
[the conic exclusion](A_STRICT_PARITY_RADIAL.md), §5.
The only required input at \(P\) is the fixed pair
\(h_0,h_1\) and absence of double zeros from common slots.
Let \(\delta_1,\delta_2\) be the distinct leading
coefficients of \(h/t^2\) at infinity, indexed by the
two rows. For \(i\) in row \(j\) of \(S\), the formula is
\[
 Z_i=s-\beta-s'_P t+r_i(h-h_0-h_1 t-\delta_jt^2).
\]
Write \(c_2=[t^2]s\) at \(P\), and
\[
 D_j(X)=\sum_{i\in S\text{ in row }j}
            \frac{a_i r_i}{c_2+r_i(X-\delta_j)} .
\]
For each \(h_2=[t^2]h\) above \(P\), the leading
stationary sums give
\[
          D_1(h_2)+D_2(h_2)=0,\qquad
          -\delta_1 D_1(h_2)-\delta_2 D_2(h_2)=W.
\]
The second identity uses the sum of the denominators
times their weighted reciprocals, with the unshifted
stationary sum zero. Thus both \(D_j\) take fixed nonzero
values. There are \(q\) distinct such \(h_2\). Indeed
substitute \(h=h_0+h_1t+t^2X\) into
\(t^2\sum_{i\in O}a_i r_i/Z_i=0\). Its derivative at
the leading root equals
\[
               -\sum_{i\in S}\frac{a_i r_i^2}
                          {(c_2+r_i(h_2-\delta_j))^2}<0,
\]
where \(j\) is the row of \(i\). Thus each value gives
a unique series lift, and \(t,s,h\) generate \(F\).
Clearing denominators in the equation for \(D_j\) now
requires at least \(q\) members of \(S\) in *each* row.

At most one of the members of \(S\) in row \(J\) can
vanish above \(R\). Indeed \(h(0)\) there is fixed and
the equation
\[
                 \beta'-\beta+r_i(h(0)|_R-h_0)=0
\]
fixes the slope \(r_i\), if possible. Two such slots
would give identical letters by the displayed formula
for \(Z_i\), contrary to the general initial normal.
The other members in this row, numbering at least
\(q-1\ge1\), have zero degree at most \(4q\), entirely
over \(P,Q\). The pole bound for \(J\) forces equality.
Each therefore has exponent two above **every** point
over \(Q\) as well. In particular \(h_1\) at \(Q\)
is fixed. In fact there can be at most one such slot.
Subtracting the equations of first-order cancellation
at \(P,Q\) gives
\[
                  s'_Q-s'_P+r_i(h_1|_Q-h_1|_P)=0 .
\]
The derivatives of \(s\) differ, so again the slope is
unique and two such slots would coincide.

## Why the relative degree must exceed two

Let \(\omega\ne0\) be the regular relative differential
on the full curve as in the trace proof. Its trace to
\(F_0\) is zero, since \(F_0\) is rational. The trace
of \(h\omega\) to \(F_0\) has pole degree at most six,
two at each infinity point, and is regular elsewhere,
since \(h\) has no finite poles and regular differentials
have regular trace. The trace has zeros of order at
least two at \(P,Q\) by subtracting the fixed affine
terms of \(h\) before tracing, and at least one at \(R\)
by subtracting its fixed value there. These subtractions
do not change the trace since \(\operatorname{Tr}\omega=0\), and
the endpoint places are unramified. The divisor degree
would be at least \(5-6=-1\), impossible for a nonzero
differential on a rational curve. Thus
\(\operatorname{Tr}_{F/F_0}(h\omega)=0\) too.

If \(q=2\), the elements \(1,h\) form a basis over
\(F_0\), so the two zero traces contradict nondegeneracy
of the trace pairing applied to \(\omega/dt\). Hence
\(q\ge3\). But the preceding paragraph permits at most
one slot in a set of size at least \(q-1\), a contradiction.

This completes the exclusion for \(D=m=2\). Together with
[the collinear result](A_STRICT_CONTACT_RADIAL_COLLINEAR.md)
and the cubic and degree bounds, only noncollinear
leading pairs can survive these arguments on the residual
radial line. This is a local conclusion under the hypotheses
of the radial comparison.

## Exact local controls

The [radial checker](tools/check_a_strict_contact_radial.py)
includes a second test of the row and endpoint formulas.

    python -B tools/check_a_strict_contact_radial.py

It uses \(t=(v^2-3)/(v(v^2-4)),\ s=vt\), for which
\((s-2t)(s+2t)(s-1)=t^2\). In particular the cubic
parametrization has three real poles, all with positive
residue. The checker computes the orders at both endpoints
for these letters and for an extra tangent at just one of
\(P,Q\). It also uses the conic \(s^2-t^2=1\), for a
total of 42 exact orders. A separate symbolic substitution
checks the nonzero row values and the derivative in the
implicit step. These are controls on the intermediate
identities, not examples satisfying all the hypotheses.
