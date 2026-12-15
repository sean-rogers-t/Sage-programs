# Removing the real edge root on the even walls of type A

Let \(n\ge5,\ r=n-1\), and take an irreducible
\(\mathrm{SL}_n\) representation of highest weight \(\lambda\)
whose positive Dynkin labels form a single interval of length
at least two. Suppose all those labels are even, and at least
one label is zero. Put \(J=\det D^2\chi_\lambda\), in logarithmic
coordinates, in the usual trace-projection inverse problem.
All results below are project deductions.

**Theorem.** \(J\) is reduced irreducible up to units, even on
connected finite torus covers. In particular the ordered
packet monodromy is doubly transitive.

We use the [complex edge proof](A_WALL_COMPLEX.md) for the
nonreal exclusions and the preliminary Newton argument.
Use the integral lowering letters of
[the simple vertex argument](SIMPLE_VERTEX_SINGLE_FOLD.md).
At each active node they consist of its ordinary simple
letter and its extensions into its inactive tail. The
coefficient of \(\lambda\) in this basis is positive on
each letter and is constant within each position.
Write \(f=t^{-\lambda}\chi_\lambda\). The distinguished
simple factor of \(J\) carries the reciprocal sum at this
vertex. The product \(A\) of any other factors, expressed
in lowering letters, has constant one. Its centered polytope
is the orbit hull with dominant labels given by its edge
degrees \(\ell_i\) at active nodes and zero elsewhere.
By the complex edge proof the restriction of \(A\) on
each simple active edge is
\[
                        (1+x)^{\ell_i}.
\]
Our task here is to prove that all \(\ell_i\) vanish.

## 1. A common matrix for the vanishing first layers

Fix an active position \(i\) of label \(2a\). Take one of
its letters \(x\) as free and work at \(x=-1\).
Here \(S=1+x+\cdots+x^{2a}=1\), and \(D_x^2\log S=H=a(a+1)\).
There are two kinds of letters where the first derivative
in the ordinary transverse variable vanishes.

* Siblings are the other letters at \(i\). Their first
  ratios are \(S_{2a-1}/S\), where
  \(S_j=\sum_{l=0}^j x^l\). Their slopes in \(x+1\) are
  \(\kappa=a\).
* Each neighboring active node contributes its entire
  group of letters, with first ratio \(1+x\) and slope
  \(\kappa=1\).

The letters in this list have at most two groups, since
the diagram is a path and a position with siblings meets
only one active neighbor. Denote their number by \(m\)
and their height vector by \(b\). All heights are positive
and constant on a group. All other transverse letters
have nonzero first ratio and can be removed below.

Let \(Q\) be the ordinary second derivative matrix of
\(\log f\) on these \(m\) letters at \(x=-1\), transverse
letters zero. Its diagonal is two. Its off-diagonal
entries are as follows.

| Two slots | Entry |
| --- | ---: |
| Both siblings | \(1\) |
| Sibling and neighbor | \(1\) |
| Same neighbor group | \(0\) |
| Opposite neighbor groups | \(-1\) |

For the sibling block use the complete function
\(h_{2a}(1,x,\text{siblings})\). In degrees at most two
in any neighboring group we get the inverse Weyl
denominator factors using roots meeting that group.
Indeed the first use of any active neighboring reflection
in the shifted numerator costs at least its shifted
label, hence at least three in the total of its letters.
The factors internal to the inactive chains cancel,
as seen by summing the parabolic alternant on the face
with zero neighbor deficits.
In detail the roots using a given neighbor letter are
intervals. After other variables are set to zero they
supply that letter alone and its products with each
letter of the center position separately. No interval
uses two letters of the same position. With two neighbors
there is also their product times \(x\). Taking logarithms
gives the table, including the pure neighbor second
derivative \(1+x^2=2\).

Write \(x=-1+\epsilon h\) and scale the listed letters by
\(\epsilon\) with directions \(p_j\). Define
\[
 \begin{split}
 B(h,p)={}&\operatorname{diag}\big(p_j(\kappa_jh+(Qp)_j)\big)\\
           &+\operatorname{diag}(p)
                    (Q-\kappa\kappa^t/H)\operatorname{diag}(p),\\
 R(h,p)={}&b^t\operatorname{adj}(B(h,p))b.
 \end{split}                                                     \tag{1}
\]
If \(\ell_i>0\), then \(R\) has a factor monic in \(h\),
homogeneous of degree \(\ell_i\). In particular
\(1\le\ell_i\le m-1\).

Here are details of the order assertion. Scale the remaining
transverse letters also by \(\epsilon\), initially with
independent directions. Use
\(D^2\chi/\chi=D^2\log f+(D\log\chi)(D\log\chi)^t\).
Border the first matrix with the log gradient column and
corner \(-1\). Eliminate the unit \(x\) pivot. The ordinary
nonvanishing layers give an invertible order-one diagonal
to first order. Their elimination leaves an order-two
block on the listed letters. The bottom corner is of order
at worst \(-1\), and the last column there tends to \(-b\).
Thus the bottom corner multiplying the block determinant
contributes later than the bordered minor. The block at
order two is polynomial in all directions.
Indeed the coupling to the ordinary layers has order
at least two before their elimination. The coupling to
the \(x\) pivot at order one is \(-\kappa_jp_j\).
Consequently, after extracting the product of ordinary
directions and then setting those directions to zero,
the initial is (1) up to a nonzero scalar. It has
\(h\)-degree exactly \(m-1\). Its leading coefficient is
\[
                  E=\sum_j b_j^2\prod_{k\ne j}\kappa_k p_k .
\]

The total degree of this initial before extraction is
\(r-1-m+2(m-1)\). The lowest transverse order away
from \(-1\) is \(r-2\) by the edge formula. Some
coefficient there vanishes at \(-1\) to exactly \(m-1\)
by omitting a listed letter. Since \(A\) has nonzero
edge restriction, its complement accounts for that
transverse order and has corresponding coefficient
vanishing to \(m-1-\ell_i\). Thus the total initial
degrees of \(A\) and its complement are bounded above
by \(\ell_i,\ r-2+m-1-\ell_i\), with sum exactly the
known degree. Both are equalities. The initial of \(A\)
is monic in \(h\), hence cannot absorb any ordinary
direction factor. It stays monic on setting those
directions to zero, proving the assertion.

## 2. Deleting one direction

Set \(p_l=0\) for a listed letter. The remaining
determinant in (1) is now **unrestricted**, up to
the nonzero constant \(b_l^2\). Removing the product
of its \(\kappa_jp_j\) leaves the characteristic
polynomial
\[
 \det\left(hI+
       \operatorname{diag}\left(\frac{(Qp)_j}{\kappa_j}\right)
       +\operatorname{diag}(1/\kappa_j)
           (Q-\kappa\kappa^t/H)\operatorname{diag}(p)\right),
                                                               \tag{2}
\]
using the shortened list throughout. A monic factor
in (1) remains a monic divisor here, of unchanged degree.

**Lemma.** On any nonempty sublist, (2) is irreducible
except possibly for a single group of \(4H\) neighbor
letters.

For a single group take \(q\) to be its constant
off-diagonal entry, either one or zero. Write
\(w=h+q\sum p_j/\kappa\).
The determinant is
\[
       \det(w I+c\operatorname{diag}p+e\mathbf1 p^t),
       \qquad c=(4-2q)/\kappa,\quad e=q/\kappa-\kappa/H.
\]
It is multiaffine in the \(p_j\), with \(e\ne0\).
At \(w=1\) its constant is one, its singleton coefficients
\(c+e\) and its two-slot coefficients \(c(c+2e)\).
The latter differ from \((c+e)^2\), so it cannot factor
on disjoint nonempty sets of variables. Any factorization
would have to be disjoint by multiaffinity. Homogenization
loses only possible powers of \(w\), and the top
coefficient in size \(l\) is \(c^{l-1}(c+le)\).
For siblings \(e>0\). For neighbors this gives exactly
the possible exception stated.

For mixed groups, at a single nonzero direction \(p_j\)
there is a distinguished simple root with negative slope
\[
              -A_j=-4/\kappa_j+\kappa_j/H .
\]
All other slopes are \(-Q_{ij}/\kappa_i\), \(i\ne j\).
These differ from the distinguished slope. For a sibling
against a neighbor, the only possible coincidence
\(4/a-1/(a+1)=1\) has no integral solution.

Specializing to two nonzero directions in different
groups gives linear factors from the other slots and
an irreducible quadratic. Indeed the quadratic discriminant
is the square of the diagonal difference plus
\(4(Q_{ij}-\kappa_i\kappa_j/H)^2 p_i p_j/(\kappa_i\kappa_j)\).
The second summand has nonzero coefficient. To be a
square requires
\[
 (A_i-Q_{ji}/\kappa_j)(A_j-Q_{ij}/\kappa_i)
                =(Q_{ij}-\kappa_i\kappa_j/H)^2/(\kappa_i\kappa_j).
\]
For opposite neighbors the left is \((5-1/H)^2\),
strictly greater than \((1+1/H)^2\). For sibling and
neighbor the left is
\((4/a-1/(a+1)-1)(4-1/H-1/a)\), strictly above
\(a/(a+1)^2\) for \(a=1,2,3\) and negative thereafter.
Thus the two distinguished axis roots belong to one
factor. Every such root belongs to that factor by
connecting across the groups.

Induct on the size of the mixed list, starting with the
quadratic. Suppose a positive-degree monic factor misses
all the distinguished axis roots. On setting any one
variable \(p_l\) to zero while keeping both groups
nonempty, the shortened mixed determinant is irreducible
and contains the remaining distinguished roots. Thus
our factor has degree one and specializes to
\[
                     h+\sum_{j\ne l} Q_{lj}p_j/\kappa_l .
\]
If both groups have size at least two, this is impossible.
Delete a letter of either group, retaining a common
neighbor letter. The coefficient of that letter is zero
on one deletion and nonzero on the other.

Suppose the repeated group has size \(l\ge2\), the
other group size one. All coefficients of the proposed
linear factor are fixed by deleting each repeated-group
letter in turn.
Let \(q,\kappa,c,e\) be as in the single-group
calculation on the repeated part. Use subscript \(*\)
for the last slot and \(t=Q_{j*}\). Test
\(h=-q\sum_{j\ne *}p_j/\kappa-tp_*/\kappa\).
If \(c+le\ne0\), setting \(p_*=0\) gives a nonzero
determinant unless \(t/\kappa_*=q/\kappa\).
The latter case can only be repeated siblings with
\(a=1\). Then all off-diagonal entries are one and
all \(\kappa_j=1\), already handled by the single
group calculation. If \(c+le=0\), set all repeated
directions to one and \(p_*=1\). At the tested \(h\)
the repeated block is \(cI+e\mathbf1\mathbf1^t\)
with kernel \(\mathbb C\mathbf1\). Both cross blocks
couple nontrivially to that kernel since
\(t-\kappa\kappa_*/H\ne0\). The bordered matrix
is invertible. This proves the lemma.

## 3. The pole in the restricted trace

Consider first two nonempty groups. There is always
a deletion with irreducible (2). When \(m\ge3\)
delete from a group of size at least two, and when
\(m=2\) either deletion gives degree one. Thus if
\(\ell_i>0\), we must have \(\ell_i=m-1\), so
\(R/E\) must have polynomial coefficients.

Put \(D=\operatorname{diag}(\kappa_j p_j)\).
The next coefficient after the leading one in \(R/E\)
is the trace of \(D^{-1}B(0,p)\) minus
\[
 \frac{N}{\sum b_j^2/(\kappa_jp_j)},\qquad
 N=\sum_j \frac{b_j^2(Qp)_j}{\kappa_j^2p_j}
      +(b/\kappa)^t(Q-\kappa\kappa^t/H)(b/\kappa).
\]
This follows by expanding
\(\det(B)b^tB^{-1}b\) at \(h=\infty\). The trace
is already polynomial. We show \(N\) does not vanish
identically on the zero of the denominator with nonzero
directions.

For groups \(X,Y\), write \(c_{AB}=Q_{ij}/\kappa_i\)
for distinct slots \(i\in A,j\in B\). For a singleton
define its same-group constant using the same rule
as a larger group of its kind. On the zero locus put
\(s=\sum_X b_i^2/(\kappa_i p_i)=-\sum_Y b_i^2/(\kappa_i p_i)\).
Apart from a constant \(N\) is
\[
     s\left((c_{XX}-c_{YX})\sum_X p_i+
             (c_{XY}-c_{YY})\sum_Y p_i\right).
\]
At fixed nonzero \(s\) the sum of the directions of
any nonsingleton group can vary, since we may vary
two reciprocals preserving their sum. The coefficient
for a nonsingleton neighbor group is nonzero. That
for a nonsingleton sibling group is nonzero unless
\(a=1\). In this last case with only one neighbor
letter, all off-diagonal entries are one, \(\kappa=1\)
and \(Q-\kappa\kappa^t/H=I+\mathbf1\mathbf1^t/2\).
The first sum in \(N\) reduces to \(\sum b_j^2\)
on the pole, so again \(N\ne0\).

When both groups are singletons with heights \(b,c\),
two opposite neighbors give
\(N=6(b^2+c^2)-(1+1/H)(b+c)^2>0\).
For a sibling of height \(b\) and neighbor of height
\(c\), substitution gives
\[
 N=(4/a^2-1/H-1/a)b^2+
    (4-1/H-1/a)c^2+2(1/a-1/H)bc .
\]
The first coefficient is greater than \(-3/2\)
and the second at least \(5/2\). Here \(c>b\)
by the Cartan equation at the neighbor. Its simple
coefficient is \(c\) and that at the center is \(2b\).
Thus \(N>0\) as well. This contradiction proves
\(\ell_i=0\) at every position with two groups.

## 4. Only one group

The active interval has length at least two. Therefore
a position with just one group is an endpoint of the
diagram with no siblings. If its neighbor has only
one letter, \(m=1\) settles it. Otherwise that neighbor
has siblings and hence two groups, so its edge degree
is already zero.

Suppose the endpoint degree \(l=\ell_i\) is positive.
On the two-node face of this endpoint and its neighbor,
using their ordinary simple letters \(x,y\), the orbit
hull of \(A\) in deficits has vertices
\((0,0),(l,0),(l,l)\). The last coefficient is one by
Weyl symmetry. Indeed the normalized polynomial
transforms by monomials with constant multiplier one,
since the identity does not annihilate \(J\).
At \(x=-1\) the coefficient of \(y^l\) is consequently
\((-1)^l\). Setting just the direction of \(y\) to one
and all other directions to zero, the monic initial of
\(A\) in §1 has nonzero constant term \((-1)^l\).
But first deleting one other letter in the group and
then using this specialization in (2), the only
nonzero slope is \(-(4-1/H)\), of multiplicity one.
This would require \(l=1\) and slope \(+1\).
The contradiction covers even the exceptional size
in the lemma. Thus \(A=1\).

## 5. From the determinant to ordered pairs

Use §§1–4 of [the orbital proof](DOUBLE_TRANSITIVITY_THEOREM.md)
with the simple-vertex substitutions recorded in
[the effective proof](WALL_EFFECTIVE.md), §1. Here are
the hypotheses to check in A. The lowering letters form
a basis of the root lattice with positive heights.
The normalized character is polynomial and starts with
one plus their sum. Their height sum exceeds one. Indeed
it is the sum of simple coefficients over the active
positions and for any active \(j\) the simple coefficient
is at least \(2j(n-j)/n>1\).
Every parabolic face is a product of smaller characters
up to a unit. Its edges are geometric strings with simple
nonzero roots. A repeated Laurent factor would give a
repeated edge factor by exposing one of its edges in the
Minkowski sum. Thus the reduced-face requirement holds.
The same degree of log forms as in the orbital proof
applies, including degree \(r-1\) for inverted packets,
since the weight configuration of a nonzero irreducible
is connected by the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md).
One must use the actual central order of the weight here.

This gives an edge in the graph of transpositions preserving
all orbitals, exchanged at an actual fold on the vertex
component. This component is the whole critical divisor
by §§1–4. Hence §5 of the orbital proof applies verbatim,
giving double transitivity. The
[genus obstruction](A_WALL_ADJUNCTION.md) gives another
connectivity proof. At the first coordinate and its
opposite, the exposed face of the weight hull has dimension
\(r-1\) since there is still an active label on deleting
either end. Thus the Jacobian has the full width of
\(rP\) there, contradicting the strict adjunction bound
for an intermediate field from disconnected components
as in §1 of the effective proof.
