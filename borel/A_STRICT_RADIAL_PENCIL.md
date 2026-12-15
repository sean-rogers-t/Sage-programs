# A pencil forced by unsplit incidence lines

This is a project deduction for the noncollinear residual
curve with \(D=2,\ A_1>0\), using
[the endpoint notation](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
and [the genus bound](A_STRICT_RADIAL_GENUS.md). Use
\(N\) for the degree of \(t\), \(\mathcal T\) for the
set of its leading shift pairs over infinity, \(m=|\mathcal T|\ge3\).
A line \(H_i\) shared by at least two points of \(\mathcal T\)
will be called common as in [the maximal genus test](A_STRICT_CONTACT_RADIAL_MAXIMAL.md).

**Theorem.** Suppose no common line has two slots with
different linear coefficients \(p_{i1}\). Then no such curve exists.
We first derive a pencil of degree \(m\) and a common
slope on the exponent-one slots. The contradiction
uses strict dominance at the last step.

## The simple poles

Write the expansions of the shift pair \((u,h)\) as
\(Tt^2+U t+O(1)\). Each common line has weight at least
\(A_1+1\), so whenever \(T\) is incident to it, all its
slots must have \(d_i=0\). Otherwise all would have
\(d_i=1\). Hence for \(T,T'\) distinct the difference
\(U-U'\) is parallel to \(T-T'\). Every \(T\) lies
on at least two such lines of distinct slopes. Thus
\(U\) is determined by \(T\), and in fact
\(U=cT+d\) for a fixed scalar and pair. To see this use
a noncollinear triple to obtain the same proportionality
on all three edges. Every remaining point belongs to a
noncollinear triangle with two of these points.

For each \(T\) let \(J_T\) consist of the slots with
exponent one there. They have total weight \(A_1>0\)
and each is incident only to \(T\). Let \(E_T\) denote
the reduced divisor of all infinity places over that \(T\).
For \(i\in J_T\), \(V_i\) has simple poles precisely at
\(E_T\) and no other poles, by the endpoint bounds.
At every other \(E_{T'}\) it takes a single nonzero
value, the inverse of the quadratic coefficient of
\(Z_i\) at \(T'\). So
\[
                     \deg E_{T'}\le\deg V_i=\deg E_T .
\]
By symmetry all degrees agree and each \(E_{T'}\)
is a full fiber of each such \(V_i\).

Set \(x=V_i\) for any one such slot. All the others
are linear fractional in \(x\), by matching two of
these distinct fibers as the zero and pole fibers and
using uniqueness up to scale for a given divisor.

## Recovering the base parameter

At a slot incident to \(T\) write
\[
        \Delta_i=p_{i1}+(1,b_i)d-cp_{i2}.
\]
This is its linear coefficient since \(U=cT+d\).
Thus \(\Delta_i\) vanishes outside the union of the
\(J_T\), and is nonzero on this union. The two moment
equations and stationarity give
\[
                 \sum_i a_i\Delta_i V_i=A_1 t-cA_2 .
\]
Consequently \(t\) belongs to \(L(x)\) and has degree
\(m\) on that rational curve since \(x\) has degree
\(N/m\) on the full curve. If two slots in the union
had different slopes, their two \(Z_i=t^2/V_i\)
would recover the shifts over \(L(x)\). The full field
would then be rational, impossible by the genus bound.
The covering over \(x\) likewise cannot have degree one.


In fact the \(1/V_i\) in this union differ pairwise
by constants. Their differences are rational in \(t\)
because the slope is common. On the \(x\)-line each
difference has degree at most two and any nonconstant
function of \(t\) has degree at least \(m\). This forces
the stated constancy. For any two slots of the same \(J_T\),
their shared slope and incidence at \(T\) give equal
quadratic coefficients \(p_{i2}\). So the constant
\((Z_i-Z_j)/t^2\) is zero, which is impossible for two
distinct slots by genericity of the initial marked normal.
Consequently every \(J_T\) is a singleton of weight \(A_1\).
There are at least three different such slots. This
contradicts strict concavity
\(2a_i-a_{i-1}-a_{i+1}=d_i^{\rm Dynkin}>0\)
with \(a_0=a_n=0\). See the
[independent endpoint review](A_STRICT_PARITY_RADIAL_REVIEW.md).
