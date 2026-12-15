# The logarithmic differential excludes both endpoint genera

Work on the residual curve in the noncollinear quadratic case,
with \(A_1>0\) and \(n\ge7\). Use
[the shift notation](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
and the [projective differential](A_STRICT_ALTERNATE_RADIAL_TRACE.md).
Write \(N\) for the degree of \(t\) and \(g\) for the genus.
These are local deductions for this comparison.

**Theorem.** Every surviving curve satisfies
\[
                     2\le g\le N-2,\qquad N\ge4 .
\]
The argument is independent of the small-degree classification
of the individual genus cases. It uses the angular family and
the full genericity of the marked point. The upper bound does
not assume a prior lower bound of four on \(N\).

## Zeros from equal leading coefficients

Work over the algebraic closure \(L\) of the angular coefficient
field, retaining absolute differentials over the original
constant field in this paragraph. Write \(r=n-1\) and let
\(z_1,\ldots,z_{r-2}\) be angular parameters. Up to a nonzero
constant, the projective differential is
\[
 \Theta=t^{-1}Z_i\bigwedge_{j\ne i,k}d\log(Z_j/Z_k).
\]
For some \(s\), the top form \(\Theta\wedge dz_s\) gives a
nonzero relative differential \(\omega\) after removing
the base volume. The choice of \(s\) stays fixed. The
omitted label \(i\) and reference \(k\) may be changed
freely, by the sum relation on the reciprocal coordinates.
The trace proof gives regularity. We count additional zeros.

At infinity omit a slot of pole order zero, and at zero
omit one of zero order two. These exist by the endpoint
distributions. At either end the prefactor vanishes to
order one since the endpoints are unramified. With \(x=1/t\)
or \(t\) the local parameter, the logarithmic differentials
have integral coefficients in the frame \(dx/x,dz_j\).
The Laurent coefficients are algebraic over the angular
parameters. A ratio of two remaining letters with
expansion \(1+O(x^a)\), \(a>0\), gives coefficients
divisible by \(x^a\) in this frame, including in the
angular components. Such a contrast can be used as a row
of the wedge by an invertible constant row change. Disjoint
groups of equal leading letters permit all the independent
differences within each group simultaneously, by choosing
a tree of ratios on the nonomitted labels. The prefactor
cancels the single possible pole from \(dx/x\). Thus these
extra orders contribute additively to \(\operatorname{ord}\omega\).

At least one common line splits, by the
[pencil exclusion](A_STRICT_RADIAL_PENCIL.md). Two of its
slots have equal \(b_i,p_{i2}\) and different \(p_{i1}\).
At any infinity point off the line they have pole order two
and identical leading coefficient. Such a point exists by
noncollinearity. We have found a zero of a nonzero regular
differential. Therefore \(2g-2>0\).

## Suppose now \(g=N-1\)

Let \(E=t^*(\infty)\). By the [genus calculation](A_STRICT_RADIAL_GENUS.md),
\(\ell(E)=2\) and \(H^0(K_C-E)=0\). Use the
[maximal genus incidence theorem](A_STRICT_CONTACT_RADIAL_MAXIMAL.md).
There are exactly two split common lines, carrying respectively
\(2\) and \(l\ge2\) slots. On each line the functions \(Z_i/t\)
are translates of one function by distinct constants in \(L\).

Call the two functions \(f,h'\), to distinguish the second
from the original shift \(h\). Each endpoint has a row
label for \(f\) and a column label for \(h'\). The labels
are the pole label \(\infty\) and one finite label per slot,
at which just that slot's quotient vanishes. For each map
the designated fibers partition **all** \(2N\) endpoint
places, and all fibers in that partition are reduced.
Their sizes are \(2N/3\) for a row and \(2N/(l+1)\) for
a column. At a finite label every other slot in that group
has exponent one. The proof uses both endpoints here.

Let the two line weights be \(B,C>A_1\) and individual
weights \(x_i,y_j\) respectively. A finite pair satisfies
\[
                    (B-x_i)+(C-y_j)\le A_1 .
\]
Two such pairs with different rows and different columns
are impossible, since their combined cost is at least
\(B+C>2A_1\). All finite pairs therefore lie in one row
or one column. At least one pair occurs by counting.
In the row case the other row lies entirely in the pole
column, so \(2N/3\le 2N/(l+1)\). In the column case
\((l-1)2N/(l+1)\le 2N/3\). Either way \(l=2\).
After exchanging the groups if needed, row 2 is exactly
the pole column and row 1 holds all finite pairs. There
are five possible labels
\[
 (2,\infty),\quad(1,1),(1,2),\quad(\infty,1),(\infty,2).
\]
Each corresponds to a specified pair of values in the
product of projective lines.

## At least four labels occur over infinity alone

The functions \(1,f,h',fh'\) are independent over \(L\).
Otherwise \(h'\) would be a linear fractional function of
\(f\), identifying their endpoint triples, since all
three fibers in each partition are nonempty.
After taking the ratio of the two slot quotients on each
line, both triples become \(0,\infty,1\). Thus at the
marked \(t=1\) the two ratios of disjoint pairs of letters
would be related by one of six fixed linear fractional maps.
They are algebraically independent by generality of the
projective reciprocal vector in the hyperplane of one
weighted sum zero. Indeed the four entries are projectively
general since at least one other slot remains.

At every pole of either function the two corresponding
letters have ratio \(1+O(x)\), since their difference
is a constant times \(t\) and at that endpoint they
have pole order two over infinity or order zero above zero.
They are available in the wedge. By the initial zero count
\[
                   \omega,\ f\omega,\ h'\omega,\ fh'\omega
\]
are independent regular differentials. Their restrictions
to \(E\) are independent since \(H^0(K_C-E)=0\). At
each place of \(E\) the evaluation row is zero or
proportional to the tensor of the two homogeneous label
vectors \((1,f)\) and \((1,h')\), interpreted as \((0,1)\)
at a pole. Thus at least four different labels are needed.
In particular some column \(j\) occurs at both
\((1,j)\) and \((\infty,j)\) over infinity.

## The missing weight

The places above infinity of label \((1,j)\) give the
intersection \(O\) of the two common lines. A place of
label \((\infty,j)\) gives a leading point \(Y\) on
the second line only. A leading point \(X\) on the first
line only exists since it is a common line and the lines
are distinct. Its label must be \((2,\infty)\).
At \(X\) the slot of weight \(x_1\) has exponent one,
so \(x_1\le A_1\).

At \(O\) the exponent-one budget gives
\(x_2+C-y_j\le A_1\). Consequently at \(Y\) the
weight of exponent-one slots **outside** the second line
is \(A_1-(C-y_j)\ge x_2\).
These slots are incident to \(Y\) only. Indeed the first
line misses \(Y\), and all other common lines there are
unsplit. Each unsplit common line has weight exceeding
\(A_1\), so its incident slots are all of order zero.

But the slots missing both \(O\) and \(X\) have total
weight exactly
\[
 A-2(A-A_2)+B=B-A_1-1=x_1+x_2-A_1-1\le x_2-1 .
\]
Here each incidence set has weight \(A-A_2\), their
intersection is the first line and \(A_0=A_2+1\).
The exclusive slots at \(Y\) cannot fit. This contradiction
excludes maximal genus, proving the theorem.

## Scope

The upper exclusion in fact works whenever there are exactly
two split common lines with a shared constant coefficient
within each line. In this case the two fiber partitions
follow directly from the slot argument in the incidence
theorem. If their sizes in slots are initially unknown,
the average exponent-one bound there forces one to have
size two. The argument uses \(H^0(K_C-E)=0\), which holds
in every genus here. Maximal genus guaranteed the hypotheses
on the coefficients and the number of lines. We have not
proved that they persist in smaller genus.

## A second obstruction from the real cubic

**Proposition.** Every split common line has weight at most
\(2A_1\). These lines cover all leading points. At least
two split, and on at least one of them the constant coefficients
\(p_{i0}\) are not all equal.

For a split line \(H\) of weight \(B\), at each incident
place the bounded slots form one class of equal linear
coefficient of weight at least \(B-A_1>0\).
If two different such classes occur then \(B\le2A_1\)
by disjointness. Suppose instead that the bounded class
is fixed. Call it \(J\), and choose \(i\in J,\ j\in H\setminus J\).
Then
\[
        Z_j=Z_i+\Delta t+d,\qquad\Delta\ne0 .
\]
We claim \(d=0\). Suppose otherwise. Write \(p>0\)
for the number of infinity places off \(H\). The function
\[
                    W=t-\Delta t^2/Z_j
\]
has precisely those \(p\) poles, all simple. At incident
places \(Z_j=\Delta t+O(1)\), so the principal parts
cancel. There are no finite poles by the endpoint bounds.
Meanwhile \(Z_i\) has exactly those poles with multiplicity
two. Its \(2p\) zeros counted with multiplicities lie above
zero with orders at most two. At each such zero \(Z_j=d\),
so \(W\) vanishes simply. The degree of \(W\) forces
exactly \(p\) distinct such points and all zeros of \(Z_i\)
are double. Thus \(Z_i=CW^2\) for a nonzero constant \(C\).
Solving the displayed identity gives
\[
 t=\frac{W(CW^2+d)}{CW^2-\Delta W+d}
   =W+\frac{\Delta W^2}{CW^2-\Delta W+d}.
\]

Use general real parameters as in the
[endpoint proof](A_STRICT_CONTACT_RADIAL_METRIC.md).
The coefficients are real, including \(C\) by evaluation.
Over every real value all points of the original curve
are real and unramified for \(t\), including the endpoints
by the local-coordinate argument in the
[overlap note](A_STRICT_CONTACT_RADIAL_OVERLAP.md).
The same holds for this rational map from the \(W\)-line
by surjectivity and multiplicativity of ramification indices.
Its denominator must therefore have two distinct real roots,
both nonzero. At them the residues
\(\Delta W_i^2/(2CW_i-\Delta)\) have opposite signs.
The derivative is negative close to the pole with positive
residue and positive near infinity. On the unbounded
interval from that pole away from the other pole this forces
a real critical point, impossible.

This proves \(d=0\) for every such pair. Thus all slots on
\(H\) have the same constant term. The letter \(Z_j\) has
pole order at least one everywhere at infinity and two
somewhere, hence zero order two somewhere over zero.
All of \(J\) then have zero order one there, so the weight
of \(J\) is at most \(A_1\). This gives \(B\le2A_1\).

If some leading point lay on no split common line, its
exponent-one slots would all be exclusive to that point,
of total weight \(A_1\). For any split common line, choose
two incident leading points. Their incidence union misses
these exclusive slots, so the intersection weight is at
least \(A-2A_2+A_1=2A_1+1\), impossible.
Noncollinearity now requires at least two split lines.
If all had constant coefficients equal within each line,
the average exponent-one calculation would allow at most
two, already excluded above. This proves the proposition.

Two disjoint pairs of slots with equal slopes now give
\(k\ge2\) in the [variation bound](A_STRICT_RADIAL_VARIATION.md),
so \(n\ge N+6\). The argument works even if the two
lines have the same slope. In particular there is a
third independent relation among the reciprocals over \(L\).

The [exact controls](tools/check_a_strict_radial_zeros.py)
test the finite support argument, homogeneous grid evaluation
including poles, the rational substitution and the opposite
residues. The regularity of the differential, multiplicities
of divisors and passage to a real subcover require the prose
arguments. The tensor evaluation proof uses independence
of all four differentials. Simply counting an empty rectangle
of labels does not individually force both column labels
in the first row.
