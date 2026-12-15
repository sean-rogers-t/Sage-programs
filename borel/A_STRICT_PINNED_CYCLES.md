# Pinned cycles and the degree of a primary transverse contact

In the [primary differential test](A_STRICT_ALTERNATE.md) and
the [full velocity test](A_STRICT_ALTERNATE_RADIAL.md) when
the fastest angular rank is positive, the polynomial transverse
map satisfies the uniform bound
\[
                            \deg P\le n-2
                \qquad (G=\mathrm{SL}_n,\ n\ge5).
\]
This project deduction uses the actual Weyl denominator.
It extends the degree bound of the [fast cycle argument](A_STRICT_CYCLES.md)
to moving pins and small scalar values, without assuming
that all surviving Taylor terms have the fast cycle form.
It does not include a fastest motion with only radial image
in the full velocity test unless the scale hypotheses below
are established separately.

Two features are important. A signed triangle of evaluation
coefficients is detected by a **repeated** log derivative,
even though the squarefree log coefficient only gives the
sum over both orientations. When the scalar almost vanishes,
a different argument uses a perturbation of a rank-one
nilpotent matrix. We give the details for an ordered real
Puiseux field. Complexification for diagonal changes of basis
does not affect the valuation comparisons.

## 1. Scale hypotheses

Use \(g(X)=\epsilon^A\Phi(s\exp X),\ G=Dg\), absorbing the
target normalization into the competing character. Work with
centered weights, so \(X\) can have \(n\) independent entries.
All gradients and potentials extend by common translation.
We have \(G(0)=\lambda+O(\epsilon)\) with pairwise distinct
entries of \(\lambda\), and \(g(0)\) bounded. Let \(p\) be
the maximum positive order of \(s_i/s_j-1\), or zero.
The letter ratios are real and nonzero. We need either of
the following scale hypotheses, with \(c>0\).

1. The full variation of \(G(\epsilon^c X)\) has order
   at least one, \(c\ge1\), and \(c>p\).
2. The scalar \(g(0)\) is a unit and the transverse variation
   of \(G(\epsilon^c X)\), projected modulo \(\lambda\),
   has order at least one. Here \(c\ge1/3\), \(c>p\), and
   the primary radial velocity
   \(w=-\operatorname{res}\dot{\log s}\) has
   \(\lambda(w)\ne0\), where the dot means
   \(\epsilon\partial_\epsilon\). The coefficients arise
   from a varying family as in the primary differential test.

In either setting,
\[
                  p>0\quad\Longrightarrow\quad c-p\ge1/2.
 \tag{1}
\]
Indeed differentiate the radial Weyl equation
\(\Delta g+d\cdot G=\kappa g\) with drift \(d\) as in
[the transverse scale bound](A_STRICT_TRANSVERSE_SCALE.md)
and project modulo \(\lambda\). The terms other than
\(\pi(Dd)G\) have orders at least \(1-2c\) at zero.
For the term with a Hessian times \(d\) use \(1-c-p>1-2c\).
The coefficient of \(\epsilon^{-2p}\) in \((Dd)\lambda\)
is nonzero by pairing with \(\lambda\). The terms are negative
multiples of the squares of nonzero root pairings divided by
squares of real leading pin distances. This vector is orthogonal
to \(w\), since only tied letters contribute, so projection
does not kill it under hypothesis 2. Under hypothesis 1 use
the same differentiated equation **without** projection.

For the second hypothesis the homogeneous coefficient \(G_j\)
of degree \(j>0\) in \(G(\epsilon^c X)\) has order at least
\(\min(1,jc)\). Indeed its derivative along \(-\dot{\log s}\)
is \(\epsilon^c\) times a valuation-preserving differential
operator applied to \(G_{j-1}\), by the chain rule (including
the rescaling of \(X\)). Induct on \(j\). A lower coefficient
would be parallel to \(\lambda\), hence by gradient symmetry
depend only on \(\lambda(X)\), contradicting the derivative
bound since \(\lambda(w)\ne0\).

We will show that the nonlinear terms of \(g(\epsilon^c X)\)
of degree at least \(n\) have order strictly greater than
\(1+c\). Differentiation then gives the claimed bound.

## 2. Matrix notation

Let \(a=\min(\nu g(0),c)\), \(t=c-a\), \(D=1+t\).
If necessary translate \(X\) by a fixed generic constant
to make \(\nu g(0)=a\). This is needed only under hypothesis
1 when the scalar has order at least \(c\). The translated
expansion has the same first gradient, the same scale bounds
and the same \(p\). Polynomial degree at order \(1+c\) is
unchanged by translation. Write \(L\) for the formal log of
the scalar divided by its value at the center. Its degree-\(j\)
coefficient satisfies
\[
                     \nu L_j\ge\min(jt,D),\quad j\ge1.
 \tag{2}
\]
Under hypothesis 1 the scalar ratio itself has all nonlinear
terms of order at least \(D\), and linear term of order \(t\).
Under hypothesis 2 integrate the preceding gradient bounds,
so the ratio already satisfies (2) since \(t=c\).

For the Weyl numerator let \(M\) be the vector of shifted
frequencies and set
\[
 E_{ij}=s_j^{M_i},\quad B=\epsilon^c E^{-1}\operatorname{diag}(M_i) E,
 \qquad
 W_B(X)=\det[\exp(X_j B)e_j]_j .
\]
Use \(B^0\) for the denominator matrix of frequencies \(\rho\).
These matrices exist since both determinants are nonzero.
Then \(L=\log W_B-\log W_{B^0}\).
For a directed cycle let its product be the product of the
entries \(B_{ij}\) along its arrows. The cost is the order of
that product, with a zero product given infinite cost.

Up to a diagonal change of basis the off-diagonal entries of
\(B^0\) are
\[
            \epsilon^c\frac{\sqrt{s_i s_j}}{s_j-s_i}
\]
where the numerator means a product of fixed square roots.
Indeed use Lagrange interpolation of monomials of degrees
\(0,\ldots,n-1\), differentiating at \(s_j\) and factoring
out the column powers and barycentric weights. Its diagonal
has orders at least \(c-p\) by the root product. Let
\(u_{ij}\) be the off-diagonal orders in this frame. At
unequal growth they are \(c+\tfrac12|\nu s_i-\nu s_j|\).
Otherwise they are \(c-\nu(s_i/s_j-1)\). In particular they
are positive and obey the strict triangle inequality.
Indeed on equal-growth clusters they are ultrametric, and
for unequal growth use the triangle inequality on the orders,
with a positive extra contribution in a path of length two.
For any threshold at most \(c\), edges strictly below that
threshold therefore form disjoint cliques, by the ultrametric
statement within tied clusters.

In a log determinant, the squarefree coefficient on a given
set is the signed sum of its directed Hamiltonian products:
take the ordinary log series and retain one column derivative
per variable. The sign for length \(j\) is \((-1)^{j-1}\).
At degrees with repeated variables the closed walks from
[the cycle proof](A_STRICT_CYCLES.md) still apply, to either
matrix. Non-simple closed walks decompose into simple cycles,
including loops. Terms from the further expansion of the log
are products of the same kind.

## 3. A scalar unit with small \(c\)

If \(c<1/2\), we have \(t=c\ge1/3,\ p=0\) by §1.
Every simple cycle in \(B\) of length \(j\) has cost at
least \(\min(jc,D)\).
Here and later we use the following elementary argument.
Induct on length, knowing the bound on the signed sum over
each support by (2) and the same bound for \(B^0\).
Two different cycles of lowest cost \(b<\min(jc,D)\) on
one support could be repartitioned into shorter cycles with
at most one Hamiltonian, by following a differing arrow back
along the first cycle. The shorter cycles covering at least
\(j\) edges would cost at least \(\min(jc,D)\), and in the
absence of a Hamiltonian those covering \(2j\) edges cost
at least twice that amount. Use concavity of \(x\mapsto
\min(xc,D)\) on \([0,j]\). Thus the lowest term would be
unique, contradicting the signed sum. The same argument
shows uniqueness up to cyclic rotation for cost \(D\)
when \(jc>D\). Indeed each proper partition of the \(j\)
edges costs strictly more than \(D\).

Since \(nc>D\), terms of degree at least \(n\) in either
log have order greater than \(D\), except possibly a
Hamiltonian cycle through all \(n\) vertices. Its uniqueness
in \(B\) excludes it since the signed sum in degree \(n\)
is also detected by \(\operatorname{tr} B^n\), of order
at least \(nc\). Exponentiating \(L\) cannot add a term
of degree at least \(n\) at order \(D\) by (2).

## 4. Comparing individual triangles

Take \(t\ge1/2\), so \(c\ge1/2\) and \(c-p\ge1/2\).
Write \(l_i=B_{ii}\), \(p_{ij}=B_{ij}B_{ji}\),
\(T_{ijk}=B_{ij}B_{jk}B_{ki}\) for distinct indices.
Use superscript zero for the reference quantities from \(B^0\).
Equation (2) gives
\[
 \nu(l_i-l_i^0)\ge t,\qquad
 \nu(p_{ij}-p_{ij}^0)\ge d_2=\min(2t,D),\qquad
 \nu(T_{ijk}+T_{ikj})\ge D .
\]
The last uses \(T^0_{ijk}+T^0_{ikj}=0\).
In particular loops cost at least \(1/2\), pairs at least
one. The product of the two opposite triangles equals the
product of the three pair products. Hence any triangle product
of order below \(D\) has a reverse of the same order.

Here is the precise comparison: for each triple, both
orientations agree with the reference modulo order \(D\)
or both agree with its negative modulo order \(D\).

First suppose some edge has \(2u_{ij}\ge d_2\).
There can be at most one edge with \(2u_{ij}<d_2\)
since the low edges form cliques. Thus the three pair
orders sum to at least \(2d_2+1\ge2D\), so both actual
triangle products have order at least \(D\), as do the
reference products.

Otherwise put \(m=u_{ij}+u_{jk}+u_{ki}\). The actual and
reference pair products have the same orders and each
triangle has order at least \(\min(m,D)\). For \(m<D\)
compare squares. The difference of the two oriented products'
product from its reference has order at least
\(2m+d_2-2\max u_{ij}\), where the maximum is over the three
edges. Also \(m-2\max u_{ij}\ge1/2\) by the ultrametric
and \(d_2+1/2\ge D\). Using the bound on the sum of the two
orientations gives the claimed order \(D\) agreement up to sign.

To resolve the sign, move column \(i\) by its log parameter
\(X_i\), with generator scaled by \(\epsilon^c\).
For the changing evaluation basis one has
\[
 \partial_k B_{ij}=(B^2)_{ik}\delta_{kj}-B_{ik}B_{kj},\qquad
 \partial_i p_{ij}=(l_j-l_i)p_{ij}
                        +\sum_{k\ne i,j} T_{ijk}.              \tag{3}
\]
These follow by differentiating the inverse matrix too.
The difference of the left side from its reference is
of order at least \(D\) since it is a third log derivative
with a repeated index. The first term on the right has the
same error bound because \(t+1\ge D,\ d_2+1/2\ge D\).
Thus the sum of discrepancies of the oriented triangles
through any directed edge has order at least \(D\).

Order the letters in any one low-edge cluster on the real
line. These letters all have ratios tending to one.
If any triangles with cost below \(D\) had the reversed
sign, choose an edge \(i,j\) of one of them of shortest
index distance among all such edges in that cluster.
All participating third vertices \(k\) lie outside the
interval from \(i\) to \(j\).
 But the reference products
\[
 T^0_{ijk}=\epsilon^{3c}
       \frac{s_i s_j s_k}{(s_j-s_i)(s_k-s_j)(s_i-s_k)}
\]
then all have the same sign, using real representatives.
The lowest order discrepancies \(-2T^0_{ijk}\) cannot
cancel. This contradicts (3), and proves individual
agreement modulo order \(D\).

## 5. Higher cycles

Call an edge low if \(2u_{ij}<d_2\), with the rule ignoring
orientation. For any cycle \(C\) of length \(j\ge4\) its
product and reference product agree modulo order \(D\).
If the cycle admits no low chord, its reference cost exceeds
\(D\) and there is at most one directed cycle of cost
\(\le D\) on this vertex set. A chord here joins two
nonconsecutive vertices. We prove this by induction.

If a low chord exists, split along it into cycles \(C_1,C_2\).
Their products multiply to that of \(C\) times \(p_{il}\),
where \(i,l\) are the chord endpoints. Put \(u=u_{il}\).
Each shorter product has order strictly greater than \(2u\),
by the reference strict triangle inequality and \(2u<D\).
Thus the numerator in this division formula agrees with
its reference modulo order **strictly greater** than \(D+2u\).
Division by \(p_{il}\) has order cost \(2u\). Its change
relative to \(p^0_{il}\) costs at least \(d_2-2u\).
For the remaining error use
\[
          \text{reference cost of }C-2u\ge1 .
\]
Indeed each return path between the chord endpoints has at
least two edges, one of order at least \(u\) and one at
least \(1/2\). The former assertion follows from the clique
threshold rule or directly from the ultrametric. As
\(d_2+1>D\), the comparison in this case holds even
modulo order strictly greater than \(D\).

Suppose now that a cyclic order has no low chord. The
low graph on its vertices is a matching, since its cliques
can have size at most two. Thus any cyclic order of length
at least four on a subset here has reference cost at least
\(d_2+1>D\). A triangle has reference cost at least
\(d_2+1/2\ge D\). All shorter actual cycles of length
at least three therefore cost at least \(D\). A two-cycle
off the matching costs at least \(d_2\).

If a Hamiltonian on this set has cost at most \(D\), take
one of minimum cost \(b\). Its reverse cannot also have
cost at most \(D\), since the sum of their costs is at least
\(2d_2+2>2D\) by the matching. Any other different
Hamiltonian uses a chord. Remove that arrow together with
the corresponding return path in the first Hamiltonian.
This costs at least \(D\), since the resulting cycle has
length between three and \(j-1\). Decompose the remainder
into cycles. If there is a Hamiltonian, the remainder costs
strictly more than \(b\) since there are further edges.
Otherwise if any cycle has length at least three, the
remainder costs strictly more than \(D\), since its total
length exceeds \(j\). For a remainder consisting solely
of two-cycles we check the same bound directly. The portion
of the original Hamiltonian left is a directed path between
the chord endpoints of length at least two. In order to
decompose into pairs the other Hamiltonian must supply
the reversed arrows of the entire path. The other arrows
of the second Hamiltonian, apart from the removed chord,
would have to pair among themselves. This is impossible
unless the second Hamiltonian consists entirely of the
chord and that reversed path, again impossible by its
length. Thus every nonidentical second Hamiltonian costs
strictly more than \(D\).

It follows from the signed sum and (2) that \(b\ge D\).
This proves the inductive claim.

For a closed walk or product decomposing into at least two
simple cycles, of total length at least five, the difference
from the corresponding reference product has order strictly
greater than \(D\). Here are details in the presence of loops.
When replacing a triangle or longer cycle, the other cycles
have positive cost. When replacing a two-cycle the error
costs at least \(d_2\) and the remaining length at least
three costs at least \(3/2\). When replacing a loop the error
costs at least \(t\) and the remaining length at least
four costs at least \(\min(D,2)>1\). These estimates use
that a simple cycle of length \(i\ge3\) costs at least
\(\min(D,i/2)\).

The possible order \(D\) discrepancy in degree \(n\ge5\)
can now only be a single Hamiltonian, and it would be unique.
But the trace difference
\(\operatorname{tr}(B^n-(B^0)^n)\) has order at least
\(nc>D\) by its eigenvalues. Each directed Hamiltonian
contributes \(n\) times and the non-simple terms have
higher discrepancy order. So there is no such discrepancy.
The closed-walk formula for both log determinants now gives
\(\nu L_j>D\) for every \(j\ge n\).
Since \(nt>D\) and \(t>0\), exponentiating and using (2)
proves the assertion for the scalar.

## 6. A small scalar and a rank-one matrix

It remains that \(c\ge1\), hypothesis 1 holds, and
\(0\le t<1/2\). Write the normalized scalar as
\[
              1+\epsilon^t l\cdot X+O(\epsilon^{1+t}),
\]
where the error has degree at least two, \(\sum l_i=0\)
and the residue vector \(l\) is proportional to \(\lambda\)
with nonzero proportionality. Thus at most one \(l_i\) is
a nonunit, in which case it has order at least one by the
full target expansion. In a diagonal gauge we have
\[
           B=R+J,\quad R^2=0,\quad \operatorname{rank}R=1,\quad
                         \nu J\ge1/2.                         \tag{4}
\]
Indeed \(B^0\) has entry orders at least \(1/2\) in its
own gauge. Use the first three log derivatives at distinct
indices. They give
\[
   B_{ii}=\epsilon^t l_i+O(\epsilon^{1/2}),\quad

    p_{ij}=\epsilon^{2t}l_i l_j+O(\epsilon),\qquad
 T_{ijk}+T_{ikj}=2\epsilon^{3t}l_i l_j l_k+
                                      O(\epsilon^{1+t}).
\]
When all three entries are units, the product of the opposite
triangles, after division by \(\epsilon^{6t}\), agrees with
\((l_i l_j l_k)^2\) to order at least \(1-2t\). The quadratic
equation for these two normalized roots therefore gives
\[
            T_{ijk}=\epsilon^{3t}
               (l_i l_j l_k+O(\epsilon^{1/2-t})).
\]
Choose one unit index and use a diagonal gauge to make the
entries from this index to other unit indices exactly
\(\epsilon^t l_j\). The pair and triangle estimates then
give \(B_{ij}=\epsilon^t l_j+O(\epsilon^{1/2})\) throughout
this submatrix.

If an index \(h\) is left over, then all the two-cycle
products with it have order at least one, and all the
triangles through it have order at least \(1+t\), by the
sum and product estimates. Hence
\(\nu B_{hj}+\nu B_{ih}\ge1\) for any two unit indices
\(i,j\), including equal ones. Diagonally scale this last
index to give both row and column orders at least \(1/2\).
Take \(R_{ij}=\epsilon^t l_j\) on the unit submatrix and
zero elsewhere, correcting one \(l_j\) by \(O(\epsilon)\)
if needed to make their sum zero. This proves (4).

Now \(\operatorname{tr}(RJ)\) has order at least one by
expanding \(\operatorname{tr} B^2\) and using the eigenvalue
orders. Thus

\[
                  RJR=\operatorname{tr}(RJ)\,R .
\]
In the column expansion of \(W_B\), any word containing
\(RR\) is zero. Two selected columns starting on the left
with \(R\) also give zero. With at least three \(J\)'s
the order is at least \(3/2>D\). With at most two \(J\)'s
and total degree at least five there must be at least
three \(R\)'s. Before the first \(R\) of each column except
possibly one, and between successive \(R\)'s in a column,
there must be a \(J\). This consumes at least two.
For \(t>0\) the cost \(1+3t\) already exceeds \(D\).
For \(t=0\), if two \(R\)'s are in one column there must
be an \(RJR\), giving an extra \(1/2\) or more by the
trace identity. If the three \(R\)'s lie in three columns
the two columns starting with \(JR\) are proportional.
Thus all terms of degree at least five have order greater
than \(D\). The same conclusion holds in degree four when
\(t>0\): with two \(J\)'s the cost is at least \(1+2t>D\),
and one \(J\) cannot accommodate three \(R\)'s.

Dividing out \(W_{B^0}\) preserves the degree bound through
order \(D\). Indeed its degree-\(j\) terms have order at
least \(j/2\). Use the original ratio, constant plus linear
through orders below \(D\), in the product identity. This
completes the proof. Under these small-scalar hypotheses
we actually have \(\deg P\le3\) and even \(\deg P\le2\)
if \(t>0\).

If all entries of \(\lambda\) are nonzero and all orders of
the scaled data lie in the rationals with odd denominator,
(4) can be made strict at \(1/2\) on the error. Compute the
entry and cycle orders before any diagonal change from real
ratio letters and integral shifted frequency differences,
removing harmless column powers. The active gauge is determined
by cycles and \(l_i\)'s, so the bounds on its errors are strict.
Thus terms with two \(J\)'s have order greater than one,
and \(\deg P\le2\) even at \(t=0\). We do not claim the
last strict estimate at an omitted index: the product through
that index can have order exactly one in the estimates above.

## Consequences

In the two indicated angular-motion tests the moving
differential requires degree at least three. Thus the
rank-one regime with \(0<t<1/2\) is excluded, as is \(t=0\)
under the extra hypotheses of the preceding paragraph.
In the notation of the [arithmetic obstruction](A_STRICT_CONTACT_ARITHMETIC.md)
one can take \(d\le n-2\) when applying the degree and unit
argument in these two settings.

The proof compares cycles at one primary scale. In particular
it does not identify a fast spatial direction at the next
scale, rule out all higher-degree residue polynomials, or
prove that any abstract pattern of costs is realized by the
alternant.
