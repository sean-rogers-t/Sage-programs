# Endpoint incidence and a cubic bound for the residual line

Use the [line calculation](A_STRICT_CONTACT_RADIAL_LINE.md)
in its remaining case \(q=0,\ C<\rho,\ p<\rho\).
We work in \(n\ge7\), since the packet problems for
\(n=5,6\) already have [separate](A_STRICT_THREE.md)
[solutions](A_STRICT_CONTACT.md). All results here are
project deductions. The proof uses the initial normal's
generality and the actual angular motions.

**Theorem.** In the notation of the
[endpoint overlap proof](A_STRICT_CONTACT_RADIAL_OVERLAP.md),
the polynomial degree \(D\) can only be two or three.
For three there are exactly two distinct leading shift
pairs at infinity. Each of their two outside incidence
sets has at least two letters. The theorem is a necessary
condition, not an exclusion of all residual lines.

## The second shift has order one

Recall \(a_i>0,\ A=\sum_i a_i\), and let \(A_j\) denote
the weight of letters of exponent \(j\) on any sheet over
either endpoint. By the [logarithmic identities](A_STRICT_CONTACT_RADIAL_METRIC.md)
and the overlap proof,
\[
    \sum_j j A_j=A-1,\qquad
    A_0=1+\sum_{j\ge2}(j-1)A_j,\qquad D\ge2.
\]
Over the algebraic closure of the angular coefficient field
consider the projective curve of \(t,u,h\). All expansions at
the endpoints have integer powers of \(t\). Indeed after a
general real specialization as in the logarithmic proof, the
two stationary sums force **all** branches real for both signs
of nonzero real \(t\). For example at zero write \(t=x^e\)
in a local parameter. Real values of each Laurent series on
the rays \(x>0\) and \(x=e^{\pi\mathrm i/e} y,\ y>0\),
imply coefficientwise
that the exponents in \(x\) are multiples of \(e\). Use
\(1/t\) at infinity. Since \(t,u,h\) generate the field,
there is no endpoint ramification.

Suppose the \(m\ge2\) distinct leading shift pairs at
infinity are collinear, automatic for \(D\ge3\). Write
\(B\) for the common slots of slope \(b_*\), \(O\) for
the outside slots. As in the overlap proof \(O\) is
partitioned into \(m\) sets of weight \(W=A_D/(m-1)\).
At each place above infinity, all but one of the sets
have exponent \(D\). Write
\[
        x=A_0/W,\qquad y=a(B)/W,\qquad
         A=(y+m)W,\qquad x>(D-1)(m-1).
\]
Subtract a polynomial in \(t\) from \(u+b_*h\) to leave
a function \(s\) whose highest pole order \(d\) at infinity
has at least two different leading coefficients, counting
a zero coefficient on lower branches. This is possible
since the function has no finite poles and is not rational
by the overlap theorem. Take two places with different
leading coefficients. The sum of the two exponents of
any letter of \(B\) is at least \(d\), as each is
\(s\) plus a polynomial and both exponents are nonnegative.
Consequently
\[
   d\,a(B)\ \le\ 2(A-1-D(m-1)W)\ <\ 2a(B),
\]
where \(D(m-1)\ge m\). Hence \(d=1\).

Let \(l\) denote the number of different limits of \(s/t\)
at infinity and \(p_0\) the number of values of \(s\) at
zero. Here \(l\ge2\). At each infinity value \(\alpha\)
there is weight at least \(A_0-W>0\) of slots of \(B\)
of exponent zero. Each has the form
\[
                          Z_i=s-\alpha t-\beta              \tag{1}
\]
for a value \(\beta\) of \(s\) over zero, since every
letter vanishes at some such place. If \(p_0=1\) the
letter would vanish everywhere above zero but have
exponents only zero or one above infinity, with at least
one zero. The degrees of zeros and poles disagree. Thus
\(p_0\ge2\).

The bipartite graph with one edge for every (1) between
\(\alpha\) and \(\beta\) is a forest. A cycle, including
parallel edges, would give a nontrivial alternating linear
relation on the \(Z_i(1)\). This is impossible since
\([a_i/Z_i(1)]\) is general in the hyperplane of sum zero.
Indeed even a linear relation among the reciprocals of
those hyperplane coordinates would have a private pole
on the vanishing divisor of any coordinate occurring.

In particular, counting the incidence weights at the two
ends gives
\[
          l(x-1)\le y\le p_0 x/(p_0-1).                     \tag{2}
\]
For the upper bound, every letter in \(B\) vanishes
at exactly one **value** of \(s\) at zero, since it is
\(s\) plus a polynomial. Summing the weights of the
nonvanishing common letters over those values gives
\((p_0-1)a(B)\le p_0 A_0\).

## Two endpoint values in degree at least three

Here \(x>2\). The following elementary real argument
sharpens (2). Take the two extreme values of \(\alpha\).
For every branch of \(s\) over zero its derivative there
is strictly between these two extremes.

To see this, take the irreducible monic equation \(F(t,s)\)
of degree \(M\) in \(s\). Its total degree is \(M\)
since the coefficient of \(s^{M-i}\) is a polynomial
of degree at most \(i\) by the pole bounds on all roots.
For a real number \(a\) above the maximum slope, the
\(M\) ordered real roots of \(F\) minus \(at\) are
continuous and go from positive infinity to negative
infinity. For a general real \(c\) they cross \(c\) at
distinct points, avoiding the finitely many discriminant
values. Hence \(F(t,at+c)\) is real-rooted. Passing to
limits gives the same at the extreme, allowing roots at
infinity. The same proof applies at the minimum. A
branch with derivative equal to the extreme at zero
would have contact order at least two with the
corresponding line. A nearby real translate in a suitable
direction would then give a nonreal root by local inversion
of an analytic function of order at least two. No branch
is a line by nonrationality. This proves strictness.

Choose one edge at each extreme. At a place over its
\(\beta\) the corresponding letter has a simple zero.
Thus the number of places over that value of \(s\) at
zero equals the number of infinity places **outside**
the edge's slope group, by equality of zeros and poles.
In particular all edges at a given extreme have the
same number of places over their respective \(\beta\)'s.
If a common value \(\beta\) occurs at both extremes,
the counts force both slope groups to have the same size.
There must be two edges, one at each extreme, with
distinct values of \(\beta\). Otherwise at any other
value of \(s\) at zero there would be at least
\(2(A_0-W)>A_0\) nonvanishing weight from those two
slope groups. For the chosen edges, the two groups
over zero are disjoint, and their sizes sum to at
least the total number of places above zero by the
complementary counts. This gives \(p_0=l=2\).

## Bounding the degree

The forest now has at most three edges. One infinity
value has just one incident edge, giving a single
weight at least \(A_0-W\). In particular
\[
      \frac{2}{n}\ge\max_i\frac{a_i}{A}
                 \ge\frac{x-1}{y+m}
                 \ge \frac{x-1}{2x+m}.                       \tag{3}
\]
Indeed the normalized coefficients are convex combinations
of normalized inverse Cartan columns. Column \(k\)
has entries \((2/n)i/k\) for \(i\le k\), and
\((2/n)(n-i)/(n-k)\) for \(i\ge k\).
In particular for \(n=7\) **any four** slots have
weight at least \(3A/7\), by discarding two.

If \(D\ge3,\ m\ge3\), then \(x>2(m-1)\) makes
the last ratio strictly greater than \((2m-3)/(5m-4)\).
For \(m\ge4\) this exceeds \(2/7\). For \(m=3\)
it forces \(n=7\). The outside weight is then
\(3W/A=3/(y+3)<1/3\) in normalized units, by (2).
The three nonempty outside sets cannot all be singletons
of equal weight, since the \(a_i\) form a strictly concave
sequence. Thus there are at least four outside letters,
a contradiction.

It remains to take \(m=2\). Each outside set has at
least two slots. In fact, take (2) of the overlap proof,
multiply by \((t/t')^D\) and let \(t'\) go to any place
over infinity and \(t\) to any place over zero. The result
is \(A_D\ne0\). So the slots of exponent \(D\) above
infinity must intersect the slots of exponent \(D\) at
**each** place above zero. At infinity these are exactly
one outside set. If it were a singleton, its slot
would have exponent \(D\) at every place over zero,
and so at every place over infinity by the degrees
of zeros and poles. This contradicts incidence.

Now \(x>D-1\), so the last ratio of (3) exceeds
\((D-2)/(2D)\). For \(D\ge5\) this exceeds \(2/7\).
For \(D=4\) it forces \(n=7\). But then the four or
more outside slots have normalized weight
\(2/(y+2)\le 1/x<1/3\), again impossible.
This proves the theorem.
