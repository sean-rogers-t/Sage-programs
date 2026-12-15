# A real sign obstruction and a two-pencil proof for the radial curve

This is a project deduction for the effective-torus comparison
of trace-normalized Springer–Cayley gradients in strictly
dominant type \(A_{n-1}\) over \(\mathbb C\). It concerns the
[unscaled radial line](A_STRICT_CONTACT_RADIAL_LINE.md)
with \(q=0,\ p<\rho,\ C<\rho\).
It gives an independent route through the noncollinear,
positive middle-weight case. No estimate on the genus,
projective differential, or bound on the degree of the
curve is used here.

## Hypotheses and conclusion

Use the smooth projective curve of \(L(t,u,h)\), where
\(L\) is the algebraic closure of the angular parameter
field. The following inputs are proved in the
[logarithmic calculation](A_STRICT_CONTACT_RADIAL_METRIC.md)
and [overlap calculation](A_STRICT_CONTACT_RADIAL_OVERLAP.md).

* The letters are
  \[
     Z_i=p_{i0}+p_{i1}t+p_{i2}t^2+u+b_i h,\qquad 1\le i\le r=n-1 .
  \]
  They are units off \(0,\infty\) of \(t\). At each place
  over zero their zero orders \(k_i\) belong to \(\{0,1,2\}\).
  At each place over infinity their pole orders \(d_i\)
  belong to that same set. After generic real specialization
  the entire fiber of \(t\) over every real value, including
  the endpoints, consists of \(N=\deg(t)\) distinct real
  points, and all coefficients and the \(Z_i\) are real.
* The strictly concave positive weights \(a_i\) are the
  simple-root coefficients of the strict highest weight.
  The total weight of slots of exponent \(j\) at either
  endpoint is \(A_j\) independent of the place. Write
  \(A=\sum a_i\). We assume
  \[
                     A_0=A_2+1,\qquad A_2,A_1>0 .
  \]
  The reciprocal sums give
  \[
      \sum_i a_i/Z_i=\sum_i a_i b_i/Z_i=0,\qquad
      \sum_i a_i p_{ij}/Z_i=A_j t^{-j}.
  \]
  At a marked point above \(1\), denoted by \(*\), the
  vector \([1/Z_i(*)]_i\) is projectively general in the
  hyperplane of weighted sum zero.
* At infinity write \((u,h)=Tt^2+Ut+O(1)\). Assume the
  set \(\mathcal T\) of distinct \(T\) is noncollinear.

**Theorem.** Such data cannot exist.

The sign argument below may be made over the general real
specialization from the metric calculation. Equalities or
inequalities between the finitely many coefficient data used
to describe incidence are preserved by taking algebraically
independent real parameters in the indicated open patch.
All remaining arguments can be taken over \(L\).

## 1. A pair of letters with affine difference

Suppose \(Z_i-Z_j=\Delta t+d\) with \(\Delta d\ne0\).
The ratio \(Z_i/Z_j\) is positive on the whole inverse
image of the real open half-axis containing \(-d/\Delta\).
Indeed at that value it is one on every sheet, and over
the half-axis the covering is unramified with no zero or
pole of the ratio. The number of negative ratios on the
opposite open half-axis is therefore both
\[
      \#\{P\mid 0:k_i-k_j\text{ odd at }P\}
      \quad\text{and}\quad
      \#\{P\mid\infty:d_i-d_j\text{ odd at }P\}.
\]
This compares **counts**. There is no chosen global matching
of the two endpoint fibers. In the real local parameters
\(t\) and \(1/t\), crossing the endpoint changes a sign
exactly at odd order.

At infinity the pairs are
\((2,2),(1,1),(1,0),(0,1)\). Write \(p\) for the count
of the first kind and \(s\) for the combined count of
the last two. The pole degree of \(Z_iZ_j\) is
\(2N+2p-s\). At zero at most one letter vanishes at a
place, and exactly \(s\) places have order one.
Consequently the number of places where either letter
vanishes is
\[
                 \frac{(2N+2p-s)+s}{2}=N+p .
\]
Thus \(p=0\). This proof works for any two such real
units on a totally real cover, independently of the
stationary equations.

Define \(H_i\) by \(p_{i2}+(1,b_i)T=0\). A line through
at least two leading points is called common. It is called
split if its slots have at least two different \(p_{i1}\).
For any pair on the same line with different \(p_{i1}\),
some leading point is off the line by noncollinearity, so
\(p>0\). The pair lemma forces equal constant coefficients.
Comparing across the distinct linear coefficient classes
shows that **every split line has a single constant
coefficient**. All linear coefficients there are then
distinct, since identical letters contradict generality.

## 2. Existence of a split common line

At each \(T\) the total weight incident there is \(A-A_2\),
since exactly the nonincident slots have exponent two.
Every two distinct points therefore share a line of weight
at least \(A-2A_2=A_1+1\). Every slot is incident somewhere.
Indeed otherwise that letter has \(d_i=2\) everywhere, so
the degree comparison forces all its \(k_i=2\), making it
a multiple of \(t^2\). Then \(u+b_i h\) is polynomial,
contrary to noncollinearity of the leading shifts.

Suppose every common line were unsplit. Its slots are
all bounded at each incident place, since their linear
coefficients in \(Z_i\) agree and the line's weight is
strictly greater than \(A_1\). As in the
[pencil proof](A_STRICT_RADIAL_PENCIL.md), the first shift
jet \(U\) is determined by \(T\) using two such lines
through \(T\). On each pair the difference of jets is
parallel to the difference of the leading points.
Noncollinear triangles now give \(U=cT+d\) for a fixed
scalar \(c\) and pair \(d\). On a triangle the three edge
multipliers must agree, and any further point lies on a
nondegenerate triangle with two of its vertices.

Let \(E_T\) be the reduced fiber of places giving \(T\),
and \(J_T\) the fixed set of slots with exponent one
there. Its weight is \(A_1\), and all these slots are
incident only with \(T\). For \(i\in J_T\) the function
\(V_i=t^2/Z_i\) has simple pole divisor \(E_T\) and
constant nonzero value on each \(E_{T'}\) with \(T'\ne T\).
Comparing degrees in both directions, all \(E_T\) have
equal size and constitute full fibers of every such
function. Thus all \(V_i\) in this union are linear
fractional in any one, say \(x\), by matching two fibers
and using equality of divisors. Put \(m=|\mathcal T|\).
The moments give
\[
    \sum_i a_i\big(p_{i1}+(1,b_i)d-cp_{i2}\big)V_i=A_1t-cA_2 .
\]
Only the \(J_T\) slots contribute, by incidence and the
formula for \(U\). Hence \(t\in L(x)\) and its degree on
the \(x\)-line is \(m\ge3\).

If all slopes in the union of the \(J_T\) agree, then
\(1/V_i-1/V_j\) in that union is rational in \(t\)
and has degree at most two in \(x\), so it is constant.
In the same \(J_T\) it must be zero since \(p_{i2}=p_{j2}\),
contrary to distinctness if \(i\ne j\). Thus all \(J_T\)
would be singletons of equal weight, impossible since a
strictly concave sequence takes any value at most twice.

If two slopes in the union differ, the corresponding two
letters recover \(u,h\) over \(L(x)\). Thus the whole
curve is rational. Here is an elementary parameter count
in place of a positive-genus theorem. A degree-\(m\)
function \(t(x)\) uses at most \(2m-2\) parameters up to
changes of source coordinate, by putting three distinct
poles at \(0,1,\infty\) and removing the common scalar in
the pair of degree-\(m\) binary forms. The marked point
and all endpoints are then algebraic over those parameters.
Each \(W_i=Z_i/Z_i(*)\) is determined over their algebraic
closure by its endpoint divisor, from a finite list, and
its value one at \(*\). For each of the poles of \(t\),
form the vector of limiting values of \(W_i/t^2\).
The differences of these vectors span exactly the plane
generated by
\[
                     (1/Z_i(*))_i,\quad (b_i/Z_i(*))_i
\]
by noncollinearity and existence of two slopes. This
recovers the plane over the same algebraic closure. The
initial projective point in the plane uses at most one
additional parameter. Hence \(r-2\le2m-1\).

There are at least \(m\) distinct common lines. Indeed
there cannot be four leading points with no three collinear,
since their combined incidence weight \(4(A-A_2)\)
exceeds \(2A\). For \(m>3\), a line carrying three points
has at most one point outside it. Otherwise two outside
points and two points on the line avoiding their join
contradict this bound. Count this line and the \(m-1\)
joins to the outside point. At \(m=3\) count the three
sides. Also there are at least \(2m-2\) exclusive slots
in the \(J_T\), since at most two sets are singletons.
Thus \(3m-2\le r\le2m+1\), forcing \(m=3,r=7\).
Each of the three common lines then has one slot, and
each point has exclusive weight exactly \(A_1\). For
each pair of points their common line therefore has weight
\(A-2A_2+A_1=2A_1+1\). Three such equal singleton
weights are impossible. This proves existence in both cases.

## 3. Two maps and their fibers

Let a split common line have \(l\ge2\) slots of total
weight \(B>A_1\). By §1 the slot quotients \(Z_i/t\)
are translates by different constants of one function
\(f\). The pole fiber and the \(l\) finite fibers where
a slot quotient is zero partition **all** \(2N\)
endpoint places, and all are simple. To verify this,
at infinity off the line all quotients have simple poles.
On the line some slot must be bounded since otherwise
the exponent-one weight exceeds \(A_1\). Precisely this
quotient has a simple zero. At zero the \(Z_i\) on the
line have the same constant term, so either all quotients
have simple poles or some slot has order two by the
same weight comparison. Again the vanishing quotient
is unique and has a simple zero. No other zeros or poles
are possible, and \(f\) has a pole by noncollinearity.

Hence each fiber has size \(2N/(l+1)\). At a finite
fiber for slot \(i\) every other slot on the line has
exponent one, so \(B-a_i\le A_1\) for every \(i\).
In particular \(B\le2A_1\). Averaging over the two
endpoints shows that the line contributes
\((l-1)B/(l+1)\) to the exponent-one budget. As the
slots of distinct lines are disjoint, there are at most
two split common lines.

Every leading point lies on some split common line.
Otherwise the slots of exponent one there are all
exclusive, of total weight \(A_1\). Two points on any
split common line miss them both, so their shared line
has weight at least \(A-2A_2+A_1=2A_1+1\), impossible.
Noncollinearity now gives exactly two lines. Each has
a point off the other, and they share a leading point
\(O\). Otherwise choosing two points from each gives
four with no three collinear. By the strict average bound
at least one line has only two slots.

Write \(f,g\) for the two maps with respectively \(2,l\)
finite labels. Denote line weights by \(B,C\) and slot
weights by \(x_i,y_j\). At a finite pair of labels
\[
                    B-x_i+C-y_j\le A_1 .
\]
Two occupied finite pairs with different rows and
different columns are impossible, since their combined
cost is at least \(B+C>2A_1\). Thus the finite pairs
lie in one row or one column. At least one occurs since
there is a leading point \(O\). In the row case the
other finite row lies in the pole column, giving
\(2N/3\le2N/(l+1)\). In the column case \(l-1\)
columns lie in the pole row, giving
\((l-1)2N/(l+1)\le2N/3\). In either case \(l=2\).
Exchanging the lines and relabeling as necessary, the
only possible pairs are
\[
     (2,\infty),\quad(1,1),(1,2),\quad(\infty,1),(\infty,2).
\]
Indeed the row labeled \(2\) exhausts the pole column
since their fiber sizes now agree.

## 4. The budget can be used at the opposite endpoint

Both \((1,1)\) and \((1,2)\) occur among the \(2N\)
places. Otherwise row \(1\) coincides with one full
column, so the three reduced row fibers agree with the
three reduced column fibers up to permutation. Taking
ratios of slot quotients on each line sends the three
labels of its pencil to \(0,1,\infty\). Composing one
ratio with a permutation of that triple makes the zeros
and poles of the two ratios identical. Their quotient
is constant and equals one by the third fiber.
At the marked point the two disjoint slot ratios would
therefore satisfy a fixed linear fractional relation.
This contradicts their algebraic independence by projective
generality. Indeed the two ratios can be prescribed
generically in the weighted hyperplane by solving its
one equation for the relative scales of the two pairs.

Choose a leading point \(X\) on the first line only and
\(Y\) on the second only. At \(X\) the label is
\((2,\infty)\), so \(x_1\le A_1\). At a place above
\(Y\) let the label be \((\infty,j)\). The pair
\((1,j)\) occurs **at one endpoint or the other**, which
already gives \(x_2+C-y_j\le A_1\). We need no such
label at \(O\) itself. Consequently the weight of slots
of exponent one at the chosen place above \(Y\) outside
the second line is at least \(x_2\). All are exclusive
to \(Y\), since a common unsplit line through \(Y\)
has all its slots bounded there.

But the weight of slots missing both \(O\) and \(X\)
is exactly
\[
                 B-A_1-1=x_1+x_2-A_1-1\le x_2-1 .
\]
This contradicts the exclusive weight just found. The
argument proves the theorem without needing the two
finite labels to occur in a prescribed half of the
endpoint set.

## Checks and limits

Run [the separate algebraic controls](tools/check_a_strict_deform_grid.py)
with

    python -B tools/check_a_strict_deform_grid.py

They reconstruct the signed count by a polynomial identity,
test its scope by actual functions on covers, and check
the grid and count reductions. In particular the cubic
control has real simple endpoint fibers, all the required
letter orders and a nonconstant affine difference with
nonzero constant term. Yet the count \(p\) is one. Its
fiber above \(t=1\) has two nonreal points. Thus reality
of the endpoints alone cannot replace the full real
covering hypothesis. The real specialization,
divisor arguments and projective parameter count are proved
in the text. The result concerns \(A_1>0\) and noncollinear
leading shifts. Other radial configurations and other contact
regimes require their own arguments.
