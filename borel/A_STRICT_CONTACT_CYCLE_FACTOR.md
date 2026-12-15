# Dense linear factors in the type A cycle polynomial

This project deduction concerns the [cycle polynomials](A_STRICT_CYCLES.md).
It does not require a trace condition, harmonicity, distinct
nonzero coordinates of the linear form, or a choice of signs.

## Statement and compatibility

Let \(\mathcal C\) be a collection of simple directed cycles, all of
length \(d\ge4\). Suppose that for every ordered pair of distinct
vertices \(i,j\) on at least one cycle the number \(\ell_{ij}\)
of arrows from \(i\) to \(j\) is independent of the cycle containing
them. In characteristic zero put
\[
 H=\sum_{C\in\mathcal C} c_C Z_C,\qquad
 Z_C=\sum_{\varnothing\ne J\subseteq C}
      (-1)^{|J|-1}\prod_{j\in J}\frac{X_j^{\ell_j(J)}}{\ell_j(J)!},
\]
where \(\ell_j(J)\) is the gap from the preceding selected vertex
to \(j\), with value \(d\) for a singleton. Assume \(H\ne0\).
Then **no linear form \(\Lambda=\sum \lambda_i X_i\) with at most
one zero coefficient divides \(H\)**. This applies in particular
to a strictly dominant type A weight expressed in sum-zero
coordinates. The computation in independent coordinates suffices
for such a weight on the traceless hyperplane, since the polynomials
and the weight are invariant by common translation.

For the maximal length among the minimum-cost nonloop cycles
of a directed graph with positive minimum \(D\), the hypothesis
holds automatically. Swap paths \(i\to j\) on two such cycles.
The resulting two closed walks have total cost \(2D\).
Every nonempty closed walk without loops costs at least \(D\),
with equality forcing simplicity. Both new cycles have cost \(D\)
and length at most \(d\), hence length exactly \(d\) since their
lengths sum to \(2d\). Thus the swapped paths have the same length.
This is the [path interchange](A_STRICT_PARITY_CYCLES.md) with the
length comparison included. For a subcollection of exceptional
cycles in the presence of cheaper background cycles, one must
justify the gap property separately.

## Proof

On any prescribed nonempty exact monomial support there is at
most one exponent vector in \(H\). Indeed for any two or more
selected vertices the common pair gaps determine both their
cyclic order and the gaps of the selected letters. Write
\[
 c_i=\sum_{C\ni i}c_C,\qquad
 c_{ij}=\sum_{C\ni i,j} c_C .
\]
A missing pair has aggregate zero. In particular the pure
coefficient is \(c_i/d!\), and the pair coefficient, when present,
is \(-c_{ij}/((d-\ell_{ij})!\ell_{ij}!)\).
For \(1\le l<d\) one has
\[
                 \sum_{j\,:\,\ell_{ij}=l} c_{ij}=c_i.       \tag{1}
\]
Every cycle through \(i\) contributes exactly once.

Assume divisibility. Call a vertex active when \(\lambda_i\ne0\)
and put \(C_i=c_i/(d!\lambda_i^d)\) for active vertices.
For three active vertices \(i,j,k\) in this cyclic order in
one cycle, let \(a=\ell_{ij}, b=\ell_{jk}, c=\ell_{ki}\).
Set all other variables to zero and use \(x=\lambda_i X_i\),
\(y=\lambda_j X_j\), \(z=\lambda_k X_k\). The restriction is
\[
 C_i x^d+C_j y^d+C_k z^d
 +B_{ij} x^{d-a}y^a+B_{jk}y^{d-b}z^b+B_{ki}z^{d-c}x^c
 +B_{ijk}x^c y^a z^b.
\]
Some \(B\)'s may vanish. At \(x=1,y=-1-z\) the expression
vanishes identically. Thus
\[
 C_i+(-1)^d C_j(1+z)^d+(-1)^a B_{ij}(1+z)^a=0\pmod{z^b}.
\]
For \(b\ge3\), the first three Taylor coefficients force
\(C_i=C_j=0\), by the Vandermonde determinant at \(0,d,a\).
For \(b\ge2\) the first two give
\[
                  (d-a)(-1)^d C_j=a C_i.                  \tag{2}
\]

On a cycle with all vertices active, choose \(i,j\) consecutive
and \(k\) immediately preceding \(i\). Then \(a=c=1,b=d-2\).
For \(d\ge5\) all pure coefficients on the cycle vanish.
For \(d=4\) equation (2) would repeatedly divide \(C_i\) by
three around the cycle, also forcing vanishing.

Suppose \(h\) is the one omitted vertex. Its pure coefficient
vanishes by the restriction to the \(h\)-axis. If an active
\(i\) has \(c_i\ne0\), every cycle containing it must contain
\(h\), by the preceding paragraph. Hence \(c_{ih}=c_i\ne0\).
Let \(l=\ell_{ih}\). If \(l\ge2\), choose \(j\) strictly between
\(i\) and \(h\) in one such cycle. Restrict to \(i,j,h\).
The coefficient of \(X_h^l\) is a nonzero multiple of
\(X_i^{d-l}\), since the terms with both \(j,h\) have
\(h\)-exponent \(\ell_{jh}<l\). This coefficient must be
divisible by \(\lambda_i X_i+\lambda_j X_j\), impossible.
Thus every active vertex with nonzero pure coefficient must
immediately precede \(h\). Choose \(j\) preceding \(i\) and
\(k\) following \(h\). These are distinct active vertices as
\(d\ge4\). We have \(C_j=0\) because \(\ell_{jh}=2\).
Use (2) on the triple \(j,i,k\) with \(a=1,b=2\) to obtain
\(C_i=0\), again a contradiction.

All pure coefficients now vanish. On any active pair the
restriction is at most a single monomial, so \(c_{ij}=0\).
Equation (1) forces \(c_{ih}=0\) too when an omitted vertex
exists. Take a minimal nonempty monomial support of \(H\).
It has size at least three and thus at least two active vertices.
The restriction is a single nonzero monomial, impossible for
a polynomial divisible by the restricted linear form.
This proves the assertion.

## Limits

The hypothesis \(d\ge4\) matters for arbitrary real forms.
With \(x=X_1-X_3\), \(y=X_2-X_3\) one has
\(6Z_{(1,2,3)}=x^3+y^3-3x^2y\). A real root \(t\) of
\(1+t^3-3t=0\) gives the factor \(y-tx\), whose three
coefficients are nonzero. This example does not give a
rational weight.

## Extension to pinned pairs that can reverse

A stronger combinatorial statement is useful in the presence of
the actual Weyl denominator. Partition the vertices into cliques,
calling pairs in a common clique low and others crossing.
Now assume only the following.

* No cycle in the collection has a low chord. Thus any low
  pair on a cycle is adjacent, and the low edges on a cycle
  form a matching.
* The gap \(\ell_{ij}\) is independent of the cycle whenever
  \(i,j\) are crossing.

Then the **same nondivisibility theorem holds** for \(d\ge4\).
There can now be two monomials on a low pair, with exponents
\((1,d-1)\) and \((d-1,1)\). All supports of size at least
three still have at most one exponent vector. In fact, on
a low pair \(i,j\) in such a support, use any third selected
vertex \(k\), in a different clique. Then
\(\ell_{ij}=\ell_{ik}+\ell_{kj}\pmod d\) is determined.
In particular the full squarefree support determines the
directed cycle. Combine duplicate cycles and discard zero
coefficients. Every remaining cycle contributes a nonzero
coefficient on its full support.

Suppose \(\Lambda\mid H\). In this proof write \(x_i=\lambda_i X_i\)
for active vertices and keep the omitted letter \(X_h\), if
present, unchanged. Restrict to any one cycle by setting all
external letters to zero. The remaining monomials are the
monomials of its own \(Z_C\) with arbitrary coefficients,
together with possible reverse exponents on the low pairs.
Indeed every monomial in the restriction is contributed by
a cycle containing all its selected vertices, so this follows
from the gap conditions.

### Removing the omitted letter

Suppose \(C=(h,i_1,\ldots,i_m)\) occurs, \(m=d-1\), and
write \(x_j\) for the rescaled letter at \(i_j\) here.
Every coefficient of \(X_h^l\) in the restriction must be
divisible by \(x_1+\cdots+x_m\). For \(2\le l<d\) it uses
only \(x_1,\ldots,x_{d-l}\) except for the possible additional
\(x_m\) when \(l=d-1\) from reversing a pair. Hence at least
one active variable is absent, and the coefficient is zero.
The pure \(h\) term vanishes as well.

Write \(R\) for the coefficient of \(X_h\) on this support.
Every term contains \(x_m\) except possibly a reverse pair
giving \(x_1^m\). Setting \(x_m=0\) shows that the latter
must vanish by divisibility since \(m\ge3\).
If \(m\ge4\), restrict further to \(u=x_{m-2}\),
\(y=x_{m-1}, z=x_m\). The only possible terms are
\[
                  A z^m+B y^{m-1}z
                    +C u^{m-2} z^2+D u^{m-2} yz .
\]
At \(z=1,\ y=-1-u\), vanishing modulo \(u^2\) forces first
\(B=0\) and then \(A=0\). The original \(R\) on the cycle
then has no pure term, and every exact support of size at
least two has at most one monomial, since \(h\) is selected.
A minimal nonzero support contradicts divisibility. But the
squarefree monomial on the whole cycle is nonzero.

For \(m=3\) write the cycle as \((h,i,j,k)\) and the active
variables as \(x,y,z\) in this order. The coefficient is
\(z(A z^2+B y^2+C x z+D xy)\). Divisibility by \(x+y+z\)
forces
\[
                R=A z(z-y)(x+y+z),\qquad A\ne0 ,              \tag{3}
\]
since the squarefree coefficient is nonzero.
Consider all cycles containing \(h\). Their first, middle
and last active letters form disjoint sets \(I,J,K\).
Indeed, last letters have a nonzero pure cube coefficient
in the global coefficient of \(X_h\), while the others do
not. A middle letter has gap two from \(h\) and so cannot
be a first letter even allowing reversal of low pairs.

Every last letter \(k\) must occur together with every
\(i\in I\) in some cycle through \(h\). Otherwise on the
two active variables the coefficient of \(X_h\) would be
only \(A_k z^3\), contradicting divisibility. Likewise every
\(j\in J\) occurs with \(k\). Thus (3) gives the coefficients
on all these pairs. Two last letters have equal \(A_k\),
by the two-variable restriction of their pure cubes, since
no cycle through \(h\) contains both. But for two such
letters \(z,z'\) and one first letter \(x\), the coefficient
on those three variables divided by the common \(A_k\) is
\[
                z^3+(z')^3+x(z^2+(z')^2),
\]
which is not divisible by \(x+z+z'\). Therefore \(K\) is
a singleton. Similarly two middle letters \(y,y'\) together
with \(z\) would give \(z^3-z(y^2+(y')^2)\), impossible.
Thus \(J\) is a singleton too. Every first letter \(i\)
occurs in just one cycle through \(h\), so the coefficient
of \(X_h^3 x_i\) is nonzero. This contradicts its vanishing
above and finishes the removal of \(h\).

### Length at least five

All cycles are now on active variables. For \(d\ge6\), on
each crossing edge \(i\to j\) choose \(k\) two positions
before \(i\). The three gaps are \(1,d-3,2\), and all
pairs are crossing. The Taylor computation in the original
proof gives \(C_i=C_j=0\). Every vertex on a cycle belongs
to a crossing edge, since the low edges form a matching.

For \(d=5\), label one cycle \(0,1,2,3,4\), taking
\(0\to1\to2\) to be two consecutive crossing edges. These
exist since a matching on a pentagon has size at most two.
The triple \(1,2,0\) has all pairs crossing and gaps
\(1,3,1\), forcing \(C_1=C_2=0\). For the all-crossing
triples \(0,1,3\) and \(1,2,4\) of gaps \(1,2,2\),
equation (2) applies to the first pair and, by rotation,
the second. Thus all five pure coefficients vanish.

Every crossing pair now has zero coefficient by restriction.
For each low adjacent pair \(i\to j\) again take \(k\)
two positions before \(i\). In the three-variable restriction
every term with \(z\) has \(z\)-order at least two since
both other pairs are crossing with gaps \(d-3,2\).
At \(x=1,\ y=-1-z\) the two possible pair terms are therefore
a combination of \((1+z)\) and \((1+z)^{d-1}\) vanishing
modulo \(z^2\). Both coefficients are zero. The same
minimal-support argument as before gives a contradiction.

### The quartic contraction

Take any occurring cycle in order with rescaled variables
\(a,b,c,d'\), writing \(d'\) for the fourth variable to
distinguish it from the degree. In the next display only,
denote this variable by \(d\). If \(a,b\) is a low pair
then the only possible reversals are \(ab^3,cd^3\).
For \(F\) the restriction of the rescaled polynomial to these
four letters, divisibility by \(a+b+c+d\) implies
\[
                 20[a^3 b]F+7[a b^3]F+3[c d^3]F=0 .           \tag{4}
\]
Here is a direct certificate. Substitute \(a=-b-c-d\);
apply the following linear combination of coefficient
extractions in \(b,c,d\):
\[
 \begin{split}
 -7[b^3d]+[b^2c^2]+[bc^3]-3[bc^2d]+3[bcd^2]
                       -3[bd^3]+3[c^2d^2]+3[cd^3].
 \end{split}
\]
On the four fourth powers, the four forward adjacent terms,
the two opposite pairs, the four selected triples and the
full squarefree term this kills everything except \(a^3b\),
where it gives \(20\). On the possible reverse pairs it
gives \(7,3\). This proves (4).

Take the greatest absolute value of any rescaled coefficient
on an oriented low pair. If positive, choose a cycle contributing
to this monomial and label it so this monomial is \(a^3 b\).
By (4) the maximum is at most \((7+3)/20\) times itself,
impossible. For a general characteristic-zero field one may
embed the finitely generated coefficient subfield into \(\mathbb C\).
Now every low-pair coefficient is zero. The triple argument
on consecutive active letters of the original proof applies
on every cycle, as no reversed terms survive. It gives
vanishing of every pure coefficient, and then of every
crossing pair. Minimal support finishes the proof.

## Application with a large central scalar

Suppose at a displacement scale \(\epsilon^C\) one has
\[
 G(\epsilon^C X)=\lambda+\epsilon^\alpha\nabla H(X)
                                      +o(\epsilon^\alpha),
 \qquad 0<\alpha\le C,\qquad
 \gamma=\nu g(0)\ge0,\qquad C-\gamma\ge\alpha,\qquad
 C-p\ge\alpha/2 ,
\]
where \(g,G,p\) are as in the [pinned cycle proof](A_STRICT_PINNED_CYCLES.md).
The expansion is coefficientwise and a correction independent
of \(X\) at order \(\alpha\) is harmless.
Then **if \(\deg H=d\ge4\), its top form is not divisible
by \(\lambda(X)\)** for a strict weight.

Indeed work with \(\tau=\epsilon^\alpha\),
\(c=C/\alpha,\ t=(C-\gamma)/\alpha\ge1,\ D=1+t\).
The scalar ratio has linear terms of order at least \(t\)
and higher terms of order at least \(D\). Its log has the
same estimates, since \(2t\ge D\). The denominator in its
own gauge has entries of order at least \(1/2\).
Apply §§4–5 of the pinned comparison with \(d_2=D\).
For total degree at least four, differences of products
of two or more simple cycles cost strictly more than \(D\).
In fact replacing a loop incurs order at least \(t\)
and the remaining length at least three costs at least
\(3/2\). Replacing any other cycle incurs order at least
\(D\), and the remaining factors have positive cost.
Similarly passing between log and ratio does not change
terms of those degrees at order \(D\).

Use the cliques \(2u_{ij}<D\) of the reference matrix,
where \(u_{ij}\) is its off-diagonal order. A simple cycle
crossing between cliques has at least two crossing edges.
It has reference cost at least \(D\), strictly greater
in length at least three. Its actual cost is at least \(D\)
by the comparison of pairs, triangles and longer cycles.
Every simple cycle with a low chord agrees with the reference
strictly past order \(D\). Hence only actual simple cycles
of cost \(D\) with no low chord contribute to order \(D\)
in degrees at least four. Their terms are the cycle forms
with their nonzero product residues, up to a common nonzero
scalar. By support uniqueness in the pinned comparison the
longest contributing cycles have length exactly \(d\).

For a crossing pair on two such longest cycles swap the
paths between them. Both closed walks traverse cliques,
so each costs at least \(D\) and equality forces simplicity.
Indeed the decomposition of any such walk has at least one
crossing simple cycle and every further cycle has positive
cost. The new cycles have length at most \(d\), since
a longer crossing cycle of cost \(D\) would have no low
chord and would contribute in that degree. The total length
is \(2d\), proving gap compatibility on crossing pairs.
The pinned extension above proves the assertion.

## Exact checks

Run [the coefficient checker](tools/check_a_strict_contact_cycle_factor.py)
with Python and SymPy. It independently obtains (4) from the full
kernel of restriction to \(a+b+c+d=0\), checks the possible
omitted-letter restrictions through length six, and tests the
one-negative-letter Laplacian in the
[sign audit](A_STRICT_SIGN_CYCLES_REVIEW.md). These finite
controls are separate from the arbitrary-length arguments.

## Variant when the gradient itself varies at order zero

The same application holds with \(\alpha=0,\ C>\gamma,\ C>p\),
assuming the full scaled gradient is bounded and has a
nonconstant reduction. In this case put \(D=C-\gamma>0\)
in the original order variable. The scalar log ratio has
order at least \(D\) in **every** positive degree. To
explain the comparison in this variant we spell out why
the lower denominator bound need only be strictly positive.

Write \(u_{ij}\) for the reference orders at displacement
scale \(C\). They are bounded below by \(b=C-p>0\).
Use \(t=d_2=D\) in the comparisons of §§4–5 of the
[pinned proof](A_STRICT_PINNED_CYCLES.md), and call
\(2u_{ij}<D\) low. The estimates for loops and pairs
now compare each product to its reference modulo order
\(D\). All those products have strictly positive cost.
For triangles the signed sum is zero modulo order \(D\).
With at least one crossing edge, at least two edges cross,
and their two pairs have total cost at least \(2D\),
with a further strictly positive pair cost. Thus both
orientations have cost at least \(D\). Within a low clique,
for a reference triangle of cost \(m<D\) the product of
the two orientations agrees with its reference modulo order
at least \(2m+D-2\max u_{ij}>m+D\), by the ultrametric
inequality \(m-2\max u_{ij}\ge b\). Comparing the squares
gives the same individual agreement up to simultaneous sign.
If \(m\ge D\), both actual orders are at least \(D\) by
the sum and product. The repeated derivative (3) in that
proof now compares the first term on its right strictly
past order \(D\), since both loop and pair discrepancies
cost at least \(D\). The identical shortest-interval
real sign argument resolves the simultaneous sign.

On splitting at a low chord of reference cost \(u\),
the shorter products have costs strictly greater than
\(2u\) and the full reference cost exceeds \(2u\).
The latter follows from strict triangle inequalities
on both return paths. Thus the changed denominator costs
at least \(D-2u\) in relative error and the comparison
is strict past order \(D\). Without a low chord the
low graph is a matching. On such vertices every shorter
cycle of length at least three costs at least \(D\);
every pair off the matching costs at least \(D\).
The reverse of a Hamiltonian of cost at most \(D\)
costs strictly more, since the sum of both costs is at
least \(2D\) plus a positive contribution. The differing
chord argument in §5 uses only strict positivity for
any further cycles. Thus uniqueness holds at cost at
most \(D\), and the log bound gives cost at least \(D\).
This proves the comparison inductively. Every product
of multiple cycles has discrepancy strictly above \(D\),
since replacing any one cycle costs at least \(D\) and
all others have positive cost. The crossing path interchange
and the pinned combinatorial theorem now apply unchanged.

There is another useful case at order zero. If
\(\gamma\ge C>p\), the initial scalar at order \(C\)
is \(\Gamma+\lambda(X)+H(X)\), where \(\Gamma\) is allowed
to be zero. This is a common-nilpotent determinant by
[the alternant lattice proof](A_STRICT_ALTERNATE_ALTERNANT.md),
since the initial denominator is a nonzero constant.
Its **highest homogeneous piece is itself such a determinant**.
Indeed substitute \(X\mapsto z^{-1}X\) in that determinant
and apply the same lattice argument over a new Laurent
parameter \(z\). The common generator \(z^{-1}B\)
is still nilpotent, so its eigenvalues all have infinite
order as required. A top piece of degree at least two
therefore cannot have a strict linear factor, by the
affine-factor theorem in that proof. This argument allows
\(\Gamma\ne0\) without assuming that the whole determinant
vanishes on any hyperplane.
