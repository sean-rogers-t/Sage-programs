# Separating the even-label walls from every strictly dominant input

This is a project deduction about real critical inverses at
a marked vertex. Work over the complex numbers with the
same trace normalization and notation as the
[strict theorem](A_STRICT_SECOND_GUIDE.md). In this note
\(n\ge5\). The new issue is the **opposite height ordering**.
When marking the strict input against an even wall, one cannot
assume the height of the marked weight is at least as large.

## Statement

Include any of the following irreducibles of \(\mathrm{SL}_n\).

* Every strictly dominant highest weight.
* Any nonzero weight whose positive Dynkin labels form an
  interval of length at least two, with every label even.

After identifying repetitions and duals of even central
order, the nonconical divisors of all these inverses are
pairwise distinct. Every meridian there is odd on the
corresponding packets and has trivial deck totals.
Here and below a meridian means one at a general point,
for the listed maps on the common ordered Cartan. In
particular the packet signs can be realized independently.
This is distinct from proving an exact count of the
geometric critical packets.

We use [the determinant proof](A_WALL_EVEN_DETERMINANT.md)
for even walls and the determinant and escape inputs of
the strict theorem for the others. Thus in each input there
is a unique nonconical branch, covered generically by simple
folds. In each case the simple-vertex lowering letters form
a basis of the root lattice, the normalized character starts
with one plus their sum, and the root coefficients in this
basis are positive. Write \(A\) for the sum of the latter
coefficients, which exceeds one.

## 1. Real faces and the easy height ordering

In type A all weights of a parabolic face give, after
a monomial shift, a product of ordinary Schur polynomials
on independent blocks of letters. If all Dynkin labels
are even, this remains true with even successive differences
in each block, including zero differences.

For an even block of size \(l\) strip its smallest exponent.
The \(l\) exponents of its Weyl numerator are then strictly
increasing with successive differences odd. A nonzero
linear combination of these monomials has at most \(l-1\)
real nonzero roots counted with multiplicities. Indeed
apply Descartes to positive and negative arguments. Across
a gap of \(j\) positions in the list of exponents the two
variation counts sum to one if \(j\) is odd, and at most
two otherwise, in either case at most \(j\).
This proves nonvanishing of the alternant divided by
the Vandermonde, including at coincident real nonzero
letters by confluent evaluation. The quotient is positive.
For example, to replace one letter by another, move it
along the real line. At zero the last exponent normalized
to zero gives the smaller alternant with nonzero letters,
so the sign cannot change. Here one may strip an even
common power after deleting the zero letter. The value
on positive letters is positive. All these sign tests
hold over real closed coefficient fields as well.

For clarity, the nonvanishing at one zero follows by
expansion on that column. The remaining exponents, after
subtracting one for the Vandermonde, have the same parity
pattern. Distinctness of ordinary letters is unnecessary.
On an effective real torus, ratios within each block
are real. One may choose real representative letters up
to a common scalar, and the nonzero scalar and monomial
shifts do not change the nonvanishing assertion.

Use the marked real vertex of §2 of the strict guide, with
lowering roots in place of simple roots. All its local
calculations use just a basis, the linear terms, positive
heights, the power relation and \(A>1\). In particular
the angular differential and conormal assertions persist.
The target is regular on a dense open even when the
leading \(\lambda\) has repeated entries. Indeed a root
annihilating \(\lambda\) does not annihilate every
transverse first target \(dR(v)\), by the varying
normal and full angular rank.

Mark an even input against itself, or the one of larger
or equal \(A\) among two even inputs. If the marked
packet count were even, removing that packet gives a
real competitor. Once oddness is proved, a common branch
gives a real competitor from the other input. Both
inferences are just conjugation on the finite critical
packet set, as in the strict guide. A self-dual all-even
weight has central order one, by pairing its Dynkin
labels, so in this comparison there is no twisted pairing.

The competitor's monomial height \(H\) is at least \(A\).
If larger, the leading gradient vanishes, and pairing
with its exposing direction forces the leading face
itself to vanish, impossible by the preceding argument.
At equality the normal equation on every lowering letter
bounds its order by one, as in the strict guide. The
sum of the positive heights on that side is at most
\(A\), so every order is one. This gives just the
marked vertex or its opposite, with scale fixed since
the height on a weight ray scales linearly and is
unchanged by opposition. The vertex implicit solution
is unique in root letters and the target fixes its
effective lift. The negative vertex requires the central
minus for a dual identification. This proves the
assertion for even lists.

## 2. A deduction for a rational logarithmic gradient

Mark now a strictly dominant \(\lambda\) against an even
weight \(\mu\) on a genuine wall. The marked weight
has pairwise distinct entries. If their branches agree,
oddness just proved supplies a real competitor from \(\mu\).
Again \(H=A\) since the competitor is even, but the
height sum of \(\mu\) may exceed \(A\).

Use the notation of the [primary angular argument](A_STRICT_ALTERNATE.md).
Put \(w=-\operatorname{res}\dot{\log s}\) and
\(g(X)=\epsilon^A c_\mu^{-1}\chi_\mu(s\exp X)\).
All spatial derivatives are integral in the valuation ring.
Let \(g_0(X)\) denote its reduction and \(G=\nabla g\).
We have
\[
    g_0(0)=\lambda(w)/A\ne0,\qquad
         \nabla\log g_0(0)=\lambda/g_0(0).
\]
The first assertion is Euler's identity on the face.
In particular the log gradient is rational, since
\(w\) is a rational order vector. Within every equal
growth block the leading letters are distinct by
symmetry of the face and the distinct \(\lambda_i\).
Thus the pin order \(p\) of that argument is zero.

Let \(l\) be the dimension of the exposed face. For
\(l=0\) the leading gradient lies on the line of a
wall weight, impossible. In the \(l\) face variables
we need the logarithmic gradient of its Laurent polynomial
\(f\) to be a prescribed rational vector \(u\), after
removing a monomial. Use a basis in the span of
differences, allowing a finite power cover. These are
independent characters and the Newton polytope of \(f\)
is full dimensional there.

**Claim.** For \(l\ge2\) and \(u\) not a vertex, the fiber
\(D\log f=u\) on \(f\ne0\) has codimension at least two.
Being a vertex is impossible here, since it would put
\(\lambda\) on the line of a Weyl conjugate of \(\mu\).

If the fiber contained a divisor, pass to a power cover
making \(u\) integral. Then \(f t^{-u}\) would be
constant \(c\ne0\) on a component above that divisor,
by vanishing differential in characteristic zero.
Consequently \(f-ct^u\) has a repeated factor there.
On the new Newton polytope every edge not containing
\(u\) is an unchanged edge with a reduced geometric
string, also after taking powers. Thus on every such
edge a repeated Minkowski summand must give a point.
In detail, expose that edge by a general supporting
covector. A positive length contribution from a repeated
factor would give a repeated nonunit edge factor.

Label each vertex by its vertex in the repeated summand,
using an interior normal of the vertex. These labels
agree on unchanged edges. If \(u\) is not a vertex of
the new polytope at most one edge is affected. Deleting
an edge keeps the graph connected, by going around a
two-face. If \(u\) is a new vertex, deleting that
vertex also leaves a connected graph. For example,
choose a generic linear functional maximized at \(u\)
and descend from every other vertex to its unique
minimum. Thus all other vertices have one common label.
The label at \(u\) differs from this one by a vector
parallel to every incident edge, hence is the same as
well. The summand would be a point, impossible. This
argument deliberately allows extra monomials on the
new edges. No vertex coefficient has been canceled.

For \(l=1\) the face is a geometric string of even
degree \(d\). Its log-gradient fiber is finite. Moreover
it cannot be critical at a rational log-gradient value.
The kernel condition \(D^2g_0(0)v=0\) demands exactly
such criticality. Indeed \(\lambda(v)=0\), so it kills
the log Hessian as well. The edge direction does not
annihilate a general \(v\in\lambda^\perp\).
For the arithmetic check put \(N=d+1,\ S=1+\cdots+x^d\).
The point \(x=1\) has positive log Hessian. At a
critical point off it, differentiating \(D\log S\)
gives \(S^2=N^2 x^d\). With \(z=S/N\) one finds
\[
         x=\frac{1-Nz}{z^2-Nz},\qquad
                     D\log S=\frac{Nz-1}{z+1}.
\]
Indeed \(xz^2=1+(x-1)Nz\), with \(z\ne0\) and
\(z^2\ne1\) here. Thus a rational value forces \(x\)
rational. But \(S^2-N^2x^d\) is monic integral with
constant one. Neither \(-1\) nor \(1\) gives criticality.

For \(l\ge2\) the claim gives at least two conditions
on the angular leading letters. The nonzero value
\(g_0(0)=\lambda(w)/A\) imposes one more, independently,
because scaling along \(w\) fixes the ratios on the
face and changes the value with nonzero weight \(A\).
Thus the leading units vary in dimension at most \(r-3\).

## 3. The first nonzero angular derivative

The [primary comparison](A_STRICT_ALTERNATE.md) now
implies
\[
      c=\max_{j\ge1}\frac{1-\nu D^j(\pi G)(0)}{j}>0,
 \qquad \deg\operatorname{res}
          \epsilon^{-1}\pi G(\epsilon^c X)\ge3 ,
\]
where \(\pi\) projects onto \(\lambda^\perp\).
For precision on the hypotheses, in the cited proof
the use of strict height inequality is to bound the
dimension of the leading units in the section on the
positive-dimensional family. Replace that estimate by
§2. The order-zero velocities still have rank at most
\(r-3\), so the largest elementary order is strictly
positive. The remaining flow, divergence and degree
arguments use the same strict marked target, normal,
\(\lambda(w)\ne0\) and the two-alternant radial equation
of the competitor. The latter holds also on walls.
Its drift coefficients are even bounded here, as there
are no pins. No odd-denominator condition is used.

All derivatives are integral, so \(c\le1/3\). Consequently
\(\pi D^2g_0(0)=\pi D^3g_0(0)=0\), with projection
on the output slot. By symmetry these two tensors are
pure powers of \(\lambda\) up to scalars. Contracting
with \(w\) gives the scalars by the common face height,
so
\[
             D^2\log g_0(0)=D^3\log g_0(0)=0.                 \tag{1}
\]
Log derivatives here are formal quotients, allowing
a negative scalar. A common central direction added to
a block changes its logarithm only linearly. Thus (1)
holds also on individual blocks with unrestricted
diagonal coordinates.

## 4. Replacing an evaluation column

On any nonconstant block write its character, after
a monomial shift, as \(f=\det M/\det M^0\), where
\(M_{aj}=s_j^{l_a}\) for the leading real nonzero
letters and the strictly increasing exponents. Use
\(0,1,\dots\) instead for \(M^0\). In this section
\(D_j\) denotes log differentiation in the \(j\)-th
ordinary letter. Put \(B=M^{-1}\operatorname{diag}(l_a)M\)
and use \(B^0\) for the corresponding denominator matrix.

For \(i\ne j\), Cramer's rule gives
\[
      \frac{B_{ij}}{B^0_{ij}}
                =\frac{f(s_1,\ldots,s_{i-1},s_j,s_{i+1},\ldots)}
                       {f(s_1,\ldots,s_l)}>0,                  \tag{2}
\]
where in this formula \(l\) denotes the number of
letters in the block. Indeed replace column \(i\)
by evaluation at \(t\), then take \(t=s_j\) after
applying \(t\partial_t\). The two evaluation columns
agree before differentiating, so only the derivative
of the Vandermonde matters on the denominator side.
It is nonzero since the original letters are distinct.
Strict positivity is the confluent sign calculation of §1.

Let \(P_{ij}=B_{ij}B_{ji}\) and
\(V_{ijk}=B_{ij}B_{jk}B_{ki}\). The identity
\(D_iB=B^2 E_{ii}-B E_{ii} B\) gives
\[
 D_iD_j\log\det M=-P_{ij},\qquad
 D_kP_{ij}=-V_{ijk}-V_{ikj}
                   \quad(i,j,k\text{ distinct}).
\]
The two reference triangles sum to zero by the
Vandermonde factorization. By (1), the pairs agree
and the triangles have the same sum and product
as their reference. Their signs are fixed by (2),
so each orientation agrees individually.
Finally
\[
        D_iP_{ij}=(B_{jj}-B_{ii})P_{ij}
                             +\sum_{k\ne i,j}V_{ijk}.
\]
By (1) this agrees with the denominator expression.
The pairs are nonzero, so \(B_{jj}-B^0_{jj}=B_{ii}-B^0_{ii}\).
This says the first logarithmic derivatives are equal
throughout that block. Monomial shifts common to the block
preserve equality. The target entries \(\lambda_i\) are
distinct, a contradiction.

Thus no nonvertex even competitor can occur against
the strict marking, in either height order. This finishes
the mixed comparison. The assertion for two strict
inputs is in the strict theorem.

The proof uses all-even labels on the competing wall
in two separate places. They prevent a higher-height
real face zero, and they keep the signs in (2) when
one column is replaced by another. It would be
insufficient merely to know that the particular face
value is nonzero. The arguments with a rational log
gradient in §2 are independent of this sign condition.
