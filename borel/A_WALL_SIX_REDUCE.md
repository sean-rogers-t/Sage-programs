# Four consecutive odd labels in six letters

This is a project reduction in the real moving comparison
of [the rank proof](A_WALL_RANK_TWO.md). Let \(n=6\);
the marking is strict or has four consecutive positive
Dynkin labels and one zero. The competing irreducible
has four consecutive **odd** labels and one zero.
Assume \(H>A\), the actual gradient equation and the
actual Hessian kernel equation. Use the higher normalization
\(\epsilon^H\Phi\), and write \(v\) for the limiting
conormal. The marked \(\lambda\) has at most one repeated
pair of coordinates and at most one zero. The projectively
general \(v\in\ker\lambda\) avoids every root wall.

**Result.** The only possible leading face has a five-letter
growth block at two opposite values with multiplicities
two and three. The sixth letter, after the orientation
below, tends to zero relative to that block. Its relative
order must equal the sum of the four smallest of the six
cross-pair contact orders. The [sextic proof](A_WALL_SIX.md) handles that equality.

## 1. Exponents and the multiplicity cutoff

Replace the competing character by its negative dual at the
inverse letters if necessary. This preserves the gradient
and kernel equations and arranges the zero at the last
Dynkin node. The shifted Weyl exponents in increasing
order, after a common shift, are
\[
              0,\ 1,\ b_2,\ b_3,\ b_4,\ b_5 ,
                 \qquad b_i\ \text{odd}.
\]
There is a single even exponent. Growth blocks use
consecutive intervals of the list, with the smallest
exponents at the smallest growth. The leading face is
proper since \(H>0\).

We use [the rank proof](A_WALL_RANK_TWO.md) to exclude
multiplicities through two. For a threefold zero the
[cubic theorem](A_WALL_CUBIC.md), §§1–5, applies without
a parity hypothesis and forces the restriction of the
cubic to \(\ker\lambda\) to be zero or a cube up to scalar.
The following three possibilities contradict that conclusion.

* Three independent root factors have nonzero restrictions
  spanning at least two directions. This also works for
  three independent smooth vanishing factors in separate
  blocks since no single supported gradient can be parallel
  to \(\lambda\).
* A double and a smooth block are excluded by §6 of the
  cubic proof. The real Hessian on the double block has
  rank at least two and restriction retains this rank.
* A single two-cluster cubic with at most three internal
  odd labels is excluded by §3 of
  [the cubic review](A_WALL_CUBIC_REVIEW.md). The pure
  restriction of one cluster is \(e_3\) up to scalar,
  which cannot give a cube even after the possible
  one linear constraint with all coefficients nonzero.

Only the first five sections of the cubic proof are
applied to the full competitor irrespective of parity.
The block multiplicity bounds below count internal gaps
and do not charge an odd label at a cut.

## 2. All proper block sizes

The intervals not containing zero have only odd row
exponents. Their Schur polynomials are, up to a monomial,
products of all pair sums times a Schur polynomial on
the squares. The latter is positive on nonzero real
letters. Thus the order is the number of opposite pairs,
adding over groups with common absolute value. In log
increments the corresponding initial is a product of
root differences. Any three of these roots are independent,
since the graph is bipartite and three edges cannot
contain a cycle. This handles a cubic product also when
all three factors occur inside one block.

* If every block has at most three slots, a two-letter
  block has order at most one and a three-letter block
  at most two. In a \(3+3\) split the block containing
  zero has at most one odd internal label and hence
  order at most one by §6 of the rank proof. The
  patterns \(3+2+1,\ 2+2+2\) and their refinements
  have order at most three as well. For a total
  of three, all contributions are smooth factors
  in separate blocks or a double and a smooth block.
* In \(4+2\) or \(4+1+1\), a four-letter interval
  containing zero has at most two odd internal labels
  and order at most two. A separate two-letter block
  adds at most one, giving only cases already excluded.
  For an all-odd four-letter interval the block off it
  in the \(4+2\) split uses \(0,1\) and has no zero.
  Thus even a triple zero on these four letters cannot
  acquire a fourth order from an exterior factor.
  The only remaining configuration has all four
  letters of one absolute value and two of each sign.
* In \(5+1\), an interval containing zero has three
  odd internal labels. By §7 of the rank proof a
  triple or higher zero has just two clusters.
  The cubic was excluded above. A quartic is impossible
  by [the rectangular theorem](A_STRICT_PARITY_FOUR.md),
  §§1–2. The \(2\times2\) tangent would need sizes
  \(2,3\), and after interchanging them the power
  \(t^m\) for \(t<0\) would agree with a genuine
  linear polynomial at five exponent nodes including
  three of one parity. This contradicts strict convexity
  of the exponential on that parity or constancy for
  \(t=-1\). No transfer across the even gap outside
  this block is needed.

  The other five-letter interval has only odd
  exponents. If its absolute-value groups split,
  the maximum order is three for \(3+2\) and four
  for \(4+1\). A \(4+1\) absolute-value partition
  at order four consists of two opposite pairs
  on four letters and an extra unmatched letter
  **inside the same growth block**. This case is
  treated separately below. If the absolute value
  is common to all five, the remaining sign counts
  are \(4+1\) and \(3+2\).

## 3. Four tied letters split two and two

Let \(I\) denote the four-letter growth block. Every
assignment in the full Weyl numerator **not moving
zero into** \(I\) has only odd row exponents on \(I\).
Thus all such terms retain the very same four vanishing
pair sums. Their sum after within-block Vandermonde
division and height normalization equals this product
times a unit. Indeed only the ordered assignment has
zero height loss and its other factors are nonzero.
This grouping is needed because an adjacent odd
exponent can replace an odd exponent with small cost.

Let \(D\) be the least height loss of an assignment
moving zero into \(I\). There is a unique minimizing
assignment of row sets to blocks. Fix zero in \(I\),
then sort the remaining exponents among the remaining
positions by growth. Every inversion across growth
blocks would strictly increase the loss. Thus the
least exponent in \(I\) is replaced by zero. This
also handles the nonadjacent move when \(0,1\) are
in two separate lower singleton blocks. No other
assignment tied at the minimum can interfere.

Let \(T\) be the sum of the two smallest orders among
the four opposite contacts as in
[the product proof](A_WALL_PRODUCTS.md), §1. The
unchanged product portion has Hessian order \(T\)
and its coefficient cannot kill \(v\). Its gradient
has strictly higher order, since one derivative can
remove only one factor. Thus \(D>T\) is impossible.

For \(D\le T\) the changed active minor has exponents
zero and three odd numbers, and has a simple zero
with derivative on the line \(N\) of the cluster
mean difference. Indeed §1 of
[the exterior calculation](A_WALL_EXTERIOR.md)
only needs an entering exponent of opposite parity
below all four original nodes. The same conclusion
follows by confluent expansion with the changed
constant row. The two exterior letters are singletons
or share a block.

If the changed exterior product is nonzero, the gradient
at order \(D\) is a nonzero multiple of \(N\), impossible
for \(\lambda\). If it vanishes, the only possibility is
the original exterior block \(0,1\) changing to
\(1,b_2\), with a simple zero at the opposite ratio.
Then the mixed Hessian at \(D\) is a nonzero multiple
of \(N\) times the exterior root and the pure exterior
block vanishes. Here exterior means the orthogonal
complement in the sum-zero space of the internal
sum-zero space of \(I\). Even at \(D=T\) the original
product contributes only to the internal block.
Consequently the exterior rows of the kernel equation
give \(N(v)=0\), impossible for general \(v\) since
\(N\not\parallel\lambda\).

## 4. Five all-odd letters

Write \(\gamma\) for the positive order of the exterior
ratio. The first changed minor has cost \(\gamma\)
and list \(0,b_2,b_3,b_4,b_5\). All other corrections
have higher cost. This follows immediately by expanding
the numerator in the exterior column as in §3 of the
exterior calculation. Use \(T\) again for the cost of
the original product Hessian, dropping the two largest
opposite contact orders. Hence \(\gamma>T\) is impossible.

At leading letters \(1,1,-1,-1,c\) with \(c^2\ne1\),
the first changed minor has a simple zero. Here is a
direct confluent check. Use log derivatives at the
clusters. For the constant row and four odd powers the
two value columns at \(1,-1\) span the pure constant
row direction and the odd-power value at one. The
first log derivatives there are negatives of each other.
Replacing one of those two derivative columns by the
second derivative makes the determinant nonzero. After
isolating the constant coordinate, the four odd rows
use the value, first and second derivatives at one and
the value at \(c\). They are independent by the
confluent Vandermonde on squares and Schur positivity.
The column replacement is the linear variation after
dividing out the within-cluster Vandermonde. Varying
\(c\) alone keeps the determinant zero. Hence the
gradient is on the relative mean line of the two
pairs, by symmetry and homogeneity. For
\(\gamma\le T\) it gives the leading gradient, which
cannot equal the marked direction.

At four like signs and one opposite, the changed minor
is nonzero. In the same argument its four odd rows
now have four consecutive derivative columns starting
at order zero, independent by Vandermonde. The whole
correction including its prefactor has nonzero gradient
in the exterior direction. In fact the highest power
of the inverse exterior ratio is
\[
        H/\gamma=\tfrac16\sum_{i=1}^4 i d_i\ge 10/6,
\]
by the centered highest partition with labels \(d_i\)
and \(d_5=0\). The changed term shifts this power by
one, so its exterior derivative cannot vanish.
For \(\gamma\le T\) this is again the leading gradient,
and its four equal entries contradict the marking.

## 5. The remaining two and three split

Put the two letters at \(1\), the three at \(-1\).
The original product has six factors, giving
\[
        T=p_{(3)}+p_{(4)}+p_{(5)}+p_{(6)}
\]
in descending order of the opposite contact orders.
The first changed minor has a nondegenerate quadratic
initial on the internal four-dimensional space.
Indeed, use the moments of §1 of
[the rectangular theorem](A_STRICT_PARITY_FOUR.md)
on its five exponents \(0,b_2,b_3,b_4,b_5\) with
\(t=-1\). The zeroth moment is twice the nonzero
interpolation weight at zero. The monic orthogonal
linear polynomial is the node variable \(u\).
Its moments against \(1,u,u^2\) vanish, and the
moment against \(u^3\) is \(-1\), by polynomial
interpolation since the row at zero drops out.
Hence the nonzero determinants bracketing index three
are at one and four. The rectangle is \(r=2,s=1\).

For active log increments \(X_1,X_2\) and \(Y_1,Y_2,Y_3\)
put \(a=(X_1-X_2)/2,\ t_j=(X_1+X_2)/2-Y_j\).
Up to separate nonzero scalars the two leading forms
are therefore
\[
      F=\prod_{j=1}^3(t_j^2-a^2),\qquad
      Q=a^2+\sum_{i<j}t_i t_j .
\]
For the second formula the pure restrictions are
\(s_2(X)\) and \(e_2(Y)\), respectively. Translation
invariance and separate symmetry determine the mixed
term, and the displayed formula has both restrictions.
The quadratic is nonsingular. Thus \(\gamma<T\)
would force all internal projections of \(v\) to vanish
by the order-\(\gamma\) kernel equation. Consequently
\(\gamma=T\) is necessary.

At this tie the product Hessian coefficient and the
changed quadratic can contribute at the same order.
Use their actual relative scalar in the
[sextic proof](A_WALL_SIX.md). Its convention interchanges
the clusters and subtracts the mean of the two-letter
cluster, so the first three difference variables change
sign. Both polynomials are unaffected.


## Exact control

For an independent six-letter check use the partition \((4,3,2,1,0,0)\)
and sum interlacing weights with last weight one. This
computes the first exterior coefficient without using
the confluent determinant. At \((1,1,-1,-1,c)\) the
value is zero and the five-slot log gradient is
\((d,d,-d,-d,0)\), with \(d=12\) for \(c=2\) and
\(d=72\) for \(c=3\). On \((1,1,1,1,-1)\) the value
is eight. On \((1,1,-1,-1,-1)\) both the value and
gradient vanish and the log Hessian has rank four.
These computations use the uncentered Schur polynomial.
Centering shifts the powers but keeps the indicated
vanishing and first nonzero ranks.
