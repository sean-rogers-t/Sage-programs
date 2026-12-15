# Independent width reconstruction for E8

The [width theorem](E8_ALL_SIEVE.md) assumes the active edge
restriction to \(-1\). This calculation assumes the same restriction.
It derives all individual caps without ordering the arrivals, selects
supports via tangent rays, computes character moments differently,
and tests the entire right side of (1) of that theorem at once.

## 1. Closed single-edge estimates for trees

Take any simply laced Dynkin tree of rank \(n\) with at least two
active nodes. Suppose the complementary polynomial satisfies the
hypotheses of the width theorem. Use the Cauchy–Binet path
coefficients of §§2–3 there. The following formulas give the best
bounds from the single-letter path orders used in that argument.
They are project deductions.

Fix any position \(i\). For each neighbor \(j\), consider the branch
rooted at \(j\) after deleting \(i\). Put
\[
 h_j=1+\sum_B |B|,
\]
where \(B\) runs over the subbranches at \(j\) away from \(i\)
containing no active vertex. Thus \(h_j\) counts \(j\) and the
positions on its side whose paths necessarily pass through \(j\)
to reach any active vertex, except that \(j\) itself is always
included. Let \(u_j=0\) for active \(j\). For inactive \(j\) let
\(u_j\) count the connected inactive component of \(j\) in its branch.
Write \(P\) for the set of **active neighbors** of \(i\) and
\(H=\sum_{j\in P} h_j\).

For active \(i\) the cap is
\[
 b_i=
 \begin{cases}
 \sum_{j\sim i} h_j-1 & d_i\text{ even},\\[2mm]
 n-2 + H-\sum_{j\sim i} u_j-\mathbf 1_{P\ne\varnothing}
   & d_i\text{ odd}.
 \end{cases}                                                        \tag{1}
\]
For inactive \(i\) it is
\[
 b_i=
 \begin{cases}
 \max(0,H-2) & P\ne\varnothing,\\[1mm]
 \max(0,\min_j h_j-2) & P=\varnothing ,
 \end{cases}                                                        \tag{2}
\]
where the minimum uses only branches containing an active vertex.

**Proof of (1).** Before dropping the last arrival, each of the
\(n-1\) paid positions has a layer of type \(f\), \(fL_i\)
or \(fL_i-f_i^+\). Their charges at \(-1\) are \(0,1,1\) for
an even label. Exactly the positions counted by \(h_j\) are
forced to incur the unit charge in branch \(j\). Indeed the
arrival at \(j\) is always directly from the retained letter or
is an active start. For all other positions one can let every
subbranch at \(j\) having an active start arrive from its own
starts before \(j\). The resulting paths are unattached. Order
each such subbranch from its active nodes outwards and then admit
\(j\) and its forced descendants. One of the unit charges is last.

For an odd label the three charges are \(1,2,0\). Start from one
per position. Each branch at active \(j\) has at least \(h_j\)
increases by one, attained by ordering as above. Each branch at
inactive \(j\) admits at most \(u_j\) decreases by one. They are
all attained by admitting its entire connected inactive component
from \(i\) before the active vertices beyond. The branches may
be ordered independently. If \(P\ne\varnothing\) put a charged
terminal of an active-neighbor branch last, dropping two.
Otherwise put an unattached path last, dropping one. There is
such a path by the second active start. This proves (1).

**Proof of (2).** The first neighbor \(k\) to arrive is tied with
the free position \(i\). It must lie on a side containing an active
node. A charge occurs only when a remaining path uses exactly one
neighbor of \(i\). In particular all paths forced through an active
neighbor \(j\) and its \(h_j\) positions are charged except for the
tied pair and the omitted terminal. When \(P\ne\varnothing\) choose
\(k\in P\). In each active-neighbor branch let all subbranches
with their own active starts arrive from within before \(j\).
Admit \(k,i\) then route each inactive-neighbor component through
\(i\) before admitting its farther active starts. Paths in such
a component use two neighbors, \(k\) and its own root, and farther
paths use neither. This achieves exactly \(H-1\) charges before
omitting a terminal.

If \(P=\varnothing\) choose \(k\) minimizing \(h_j\) over eligible
branches. Admit all subbranches at \(k\) with active starts from
within first, then \(k,i\). Other branches can be reached through
\(i\) up to their active starts, just as above. The unavoidable
charges before omitting a terminal are exactly the \(h_k-1\)
descendants in subbranches at \(k\) without starts. In either case,
if any charges remain, an endpoint among them can be last. Use
a leaf of a forced subbranch, or an active neighbor distinct from
\(k\) having no forced descendants. If there are none and \(k,i\)
would be last, delay a terminal in a tree from another active start.
Increasing its cost does not change any other selected path.
It is omitted, so this change introduces no charge. This proves (2).

These caps recover all 1800 position records of the primary E8
calculation, including separate odd and even caps at the 903
active positions. They bound the *complementary factor* by
divisibility, not the full degree of the critical polynomial.

## 2. Independent calculation of the supplying polynomials

The [second checker](tools/check_e8_all_sieve_review.py) generates
the translates of active simple roots by the inactive reflections.
These are the tangent rays up to sign at the dominant vertex,
by the Weyl chambers through that vertex. There are 225 supports
of size at least two with more than eight rays. From (1)–(2),
use the smallest label in each parity and every allowed edge
length. For each position increase its positive label by two
until a row fails the strict inequalities of the primary proof
even at the maximum gains elsewhere. All inverse Cartan rows used
in the comparison are computed from the graph.

Use the same connected A and D diagrams of sizes two through
six, with letters now ordered by increasing global node number.
Assign every permutation of distinct powers of three as the
costs outside the diagram. For each endpoint minimize directly
over all active starts. The sum of powers distinguishes distinct
sets of paid letters. An optimal route enters no retained diagram
from outside it, since it could instead start inside at zero cost.
Dropping the largest distance gives the layers in (1)–(2) of the
primary proof. This uses no arrival-order recursion.

Specialize \(x_i=c_i t\) using the first \(s\) entries of
\((179,307,419,562,811,1013)\) in \(\mathbb F_{65521}\).
Each retained longest element is obtained by descending from
\(\rho_T\) to \(-\rho_T\). A positive simple pairing at the next
step means the inverse image of that simple root under the
current word is positive. Thus the word is reduced. The crossed
roots are the positive roots, each once.

For low weights compute the entire character from Demazure's
string formula. At pairing \(k\) add deficits \(0,\ldots,k\)
if \(k\ge0\), subtract \(k+1,\ldots,-1\) if \(k<-1\), and use
the empty sum for \(k=-1\). The pairing at deficit \(a\) and
node \(i\) is \(d_i-2a_i+\sum_{j\sim i}a_j\) in the retained
diagram. If \(m_a\) is the resulting multiplicity, compute
\[
          G=\det\sum_a m_a c^a t^{|a|}(1,a)^t(1,a)
\]
directly. This applies to every rank-two input, to total labels
at most 13 in rank three, five in rank four and two in ranks
five and six.

For larger weights compute the shifted orbit by all descending
simple reflections in the same deficit coordinates, recording
each orbit term only once and checking the parity when encountered
again. The strictly dominant start guarantees a full orbit.
Let \(N\) be the signed numerator, \(D_0=\prod_{\beta>0}(1-x^\beta)\)
and \(f=N/D_0\), with highest monomials removed. Write \(D\) for log
derivatives in the retained variables. Form the polynomial matrix
\[
 B=
 \frac{N D^2 N-(DN)(DN)^t+
       \sum_{\beta>0}\beta\beta^t x^\beta
                   (N/(1-x^\beta))^2}{D_0^2}.
\]
Indeed \(B=f^2D^2\log f\), since
\(D^2\log(1-x^\beta)=-\beta\beta^t x^\beta/(1-x^\beta)^2\).
The Schur complement of the scalar \(f\) in the affine moment
matrix gives
\[
                     G=\det B/f^{s-1}.
\]
All divisions on the specialized line are exact checked operations.
Both character methods are compared on two fundamental inputs in
each shape A2–A6 and D4–D6. This reconstruction uses no
signed-permutation alternant code from the primary run.

## 3. Whole-product exclusion

For each path choice multiply \(G\) by the **entire** list of
layers on the specialized line. Take the gcd of these products
and strip powers of \(t\). Zero products impose no condition.
The required divisor \(A_T\) is integral after normalization by
the minimum-coefficient and Gauss argument of the main proof,
which also applies to the whole product. No assignment of a
divisor to individual layers is needed. If \(v\) is its edge
length vector, star the retained opposition and
\(e=C_T^{-1}(v+v^*)\), its required four entries are
\[
  \deg=\sum_i e_i,\qquad
  \mathrm{lc}=c^e,\qquad
  [t]=\sum_i c_i v_i,\qquad
  [t^{\deg-1}]/\mathrm{lc}=\sum_i v_i^*/c_i.
\]
The last identity follows by reflecting the simple terms over
the longest element. A nonconstant divisor retains its full
degree even after reduction.

Split the irreducible powers of the gcd between two sets. In each,
form the four entries of all subproducts respecting multiplicity
and normalized to constant one. Only the leading coefficient
multiplies, the other three entries add. Search one set for the
required complement to each tuple in the other. Skip a test
permissively when all specializations vanish or a set exceeds
30000 distinct tuples. The checker assigns the inactive nodes
first and then active nodes near the chosen set. Test each
face when the last of its positions has been assigned.

~~~sh
sage -python tools/check_e8_all_sieve_review.py
~~~

| Assigned positions | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Surviving prefixes | 218 | 245 | 575 | 3141 | 10494 | 24585 | 17677 | 2184 | 0 |

At ranks two through six the run rejects \(568117,151322,9660,1173,133\)
extensions respectively. Seven of the 225 supports had empty
ranges before any face test. Every proposed violation of the
width inequality is excluded. Thus the calculation verifies the
conditional width implication independently of the arithmetic
in the primary sieve. Both calculations use the face divisibility
argument and require the geometric edge hypothesis.
