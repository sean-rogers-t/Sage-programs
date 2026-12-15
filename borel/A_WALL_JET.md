# An interpolation obstruction to flat logarithmic jets

All assertions are project deductions. This note concerns
real Schur evaluations in the angular block arguments for
the trace-normalized Springer–Cayley map on \(\mathrm{SL}_n\).
It is independent of the effective central lattice and the
trace scalar. It addresses the jet condition itself. Deriving
that condition from a proposed competing critical inverse is
a separate step.

## 1. Distinct letters and arbitrary parity

Let \(f=s_\mu\) in \(l\ge2\) letters for a partition
\(\mu_1\ge\cdots\ge\mu_l=0\) with \(\mu_1>0\).
One can always remove a common monomial power since it
only adds a linear term to a formal log. Assume the
\(t_i\) are distinct nonzero elements of a real closed
field and \(f(t)\ne0\). Write \(D_i=t_i\partial_i\)
and use formal logarithmic derivatives, also at negative
values.

**Proposition.** It is impossible that
\[
                    D^2\log f=D^3\log f=0.                     \tag{1}
\]
There are no parity assumptions on the Dynkin labels
\(\mu_i-\mu_{i+1}\), nor any distinctness assumption on
the entries \(u_i=D_i\log f\).

Let \(0=p_1<\cdots<p_l\) be the increasing alternant
exponents, the numbers \(\mu_i+l-i\). Denote by \(z\)
the number of zero labels and by \(o\) the number of
odd labels. Use
\[
     V=\operatorname{span}\{X^{p_a}\},\qquad
     \Delta(X)=\prod_i(X-t_i),\qquad
     W=\{Q:\ Q\Delta\in V+X V,\ Q\text{ polynomial}\}.
\]
The exponent set of \(V+XV\) has \(2l-z\) elements,
with exactly \(l-1-z-o\) even gaps. Indeed a gap in
the original list is one plus a label. A zero label
makes one overlap, and a positive label produces a
gap equal to that label. By Descartes on both signs
every nonzero member of \(V+XV\) has at most
\[
                     3l-2z-2-o                               \tag{2}
\]
nonzero real roots with multiplicities. To see the
bound even with missing coefficients, insert arbitrary
signs at those exponents before counting variations.
This cannot decrease the count on either half-line.
Each odd gap contributes one in total, each even gap
at most two. The root count holds over a real closed
field, for instance by transfer in these fixed degrees.

The evaluation matrix \(M_{ai}=t_i^{p_a}\) is invertible
by the alternant quotient. Hence \(W\) has dimension
\(l-z\). For the interpolation basis \(\ell_i\) in \(V\)
satisfying \(\ell_i(t_j)=\delta_{ij}\), the polynomials
\((X-t_i)\ell_i(X)\) span \(\Delta W\). Indeed if
\(Xg-h\) vanishes at all nodes, \(g,h\in V\), then
\(h\) interpolates the values \(t_i g(t_i)\).
Use superscript \(0\) throughout for the ordinary
Vandermonde exponents \(0,\ldots,l-1\). By Cramer's rule
\[
   \ell_i(X)=\ell_i^0(X) R_i(X),\qquad
   R_i(X)=\frac{f(t_1,\ldots,t_{i-1},X,t_{i+1},\ldots,t_l)}{f(t)} .
\]
Since \((X-t_i)\ell_i^0(X)=\Delta(X)/\Delta'(t_i)\),
the polynomials \(R_i\) span \(W\).

**Common derivatives.** Under (1), every \(Q\in W\)
satisfies
\[
                 (X\partial_X Q)(t_j)=u_j Q(t_j)
                               \quad\text{for every }j .       \tag{3}
\]
For a proof use the column replacement calculation of
[the sign comparison](A_WALL_EVEN_SIGNS.md), §4.
To give it directly put \(B=M^{-1}\operatorname{diag}(p_a)M\),
and let \(P_{ij}=B_{ij}B_{ji}\) for \(i\ne j\).
Then \(D_i\log\det M=B_{ii}\) and
\(D_j B=B^2 E_{jj}-B E_{jj} B\), with \(E_{jj}\)
the coordinate projector. In particular
\[
 \begin{split}
 D_iD_j\log\det M&=-P_{ij},\\
 D_j\log P_{ij}&=(B^2)_{ij}/B_{ij}-2B_{jj}
                              \qquad(P_{ij}\ne0).
 \end{split}
\]
By (1), \(P_{ij}=P^0_{ij}=-t_i t_j/(t_i-t_j)^2\ne0\),
and \(D_jP_{ij}=D_jP^0_{ij}\). Now
\(B_{ij}=(X\partial_X\ell_i)(t_j)\) and
\((B^2)_{ij}=((X\partial_X)^2\ell_i)(t_j)\).
Using \(\ell_i^0(t_j)=0\) at \(i\ne j\) and
\(R_i(t_j)=B_{ij}/B^0_{ij}\ne0\), we get
\[
      2\frac{(X\partial_X R_i)(t_j)}{R_i(t_j)}
        =\frac{(B^2)_{ij}}{B_{ij}}-
                    \frac{((B^0)^2)_{ij}}{B^0_{ij}}
        =2(B_{jj}-B^0_{jj})=2u_j .
\]
For \(i=j\) the assertion follows from the definition
of \(R_i\). This proves (3).

If \(o>0\), choose a nonzero \(Q\) in \(W\) vanishing
at any \(l-z-1\) of the nodes. Each of these is a double
root at least by (3), so \(Q\Delta\) has at least
\[
              l+2(l-z-1)=3l-2z-2
\]
nonzero real roots. This exceeds (2).

If \(o=0\), every \(R_i\) is strictly positive on the
real line. In fact all original gaps are odd and
\(\ell_i\) already has \(l-1\) prescribed nonzero roots,
the maximum. Its constant coefficient cannot vanish
since the list without exponent zero allows only \(l-2\).
Thus \(R_i\) has no real zero and \(R_i(t_i)=1\).
Writing \(R_{ij}=R_i(t_j)\), we have \(R_{ij}R_{ji}=1\)
for distinct indices by the pair calculation. For distinct
\(i,j,k\), the identity
\[
 D_kP_{ij}=-B_{ij}B_{jk}B_{ki}-B_{ik}B_{kj}B_{ji}
\]
and (1) give \(R_{ij}R_{jk}R_{ki}=1\). Indeed the two
reference terms are nonzero and opposite, their sum
being zero by the Vandermonde formula. Their ratios to
the actual terms are reciprocal and positive. It follows
that the row value matrix has rank one, also for \(l=2\)
by the pair relation alone. But evaluation on \(W\)
is injective by (3), since a kernel element would make
\(Q\Delta\) have \(3l\) roots, exceeding (2). Thus
\(l-z=1\), contrary to the nonconstant partition.
This proves the proposition.

## 2. Coincident letters

Keep (1) but allow repeated letters. Let
\(x_1<\cdots<x_h\) be their distinct values, with
multiplicities \(m_i\), and put \(e=l-h\).
Indices for \(R_i,u_i\) below refer to distinct letters,
using any one copy. The polynomial \(\Delta\) still
uses all copies.

The following restrictions are useful at a wall.

* For any multiplicities, \(h\ge4,\ o\ge2\) are necessary.
* Also \(o\le2e\) is necessary. Equality with \(e>0\)
  requires \(z=0\). Thus with a single repetition the
  only remaining case has **two odd labels and no zero
  labels** within the block.

We first give the upper bound and its equality case.
Evaluation of \(V\) on the \(l\) entries now means
Hermite evaluation, the first \(m_i\) Taylor coefficients
at \(x_i\). It is still invertible by taking divided
differences within each coalescing cluster in the
nonzero alternant quotient. The polynomials
\[
             L_i(X)=\frac{\Delta(X)}{X-x_i}R_i(X)
\]
belong to \(V\) by the distinct-letter identity and passage
to the limit. They are independent by their orders at
the nodes, since \(R_i(x_i)=1\).

Let \(U\) be the span of the \(h\) polynomials \(R_i\).
We have \(U\subset W\) and \(\dim U\ge h-z\). Indeed
a relation among the \(R_i\), after multiplying by
\(\Delta\), says that the corresponding combination
of the \(L_i\) lies in the kernel \(V_-\) of multiplication
by \(X\) from \(V\) to the ambient space modulo \(V\).
That kernel has dimension \(z\).

For every \(Q\in U\) the common derivative assertion
(3) holds on the \(h\) nodes. Perturb the letters by
distinct general additive slopes times a parameter
\(\epsilon\), distinguishing all copies. The second
log derivatives are \(O(\epsilon^2)\) and the third are
\(O(\epsilon)\) by (1). For indices \(i,j\) drawn from
distinct original values, \(P_{ij}^0\) is a unit, so
\(P_{ij}/P_{ij}^0\) tends to one and
\(D_j\log(P_{ij}/P_{ij}^0)\) tends to zero. The quotient
calculation in §1 therefore passes to (3) for all such
pairs. At equal values it holds by definition. The
ratios \(R_{ij}=R_i(x_j)\) are nonzero and satisfy
\(R_{ij}R_{ji}=1\).

Write \(d=\dim U\) and choose a nonzero member
of \(U\) vanishing on \(d-1\) nodes. Its product
with \(\Delta\) has at least \(l+2(d-1)\) nonzero
real roots. Comparison with (2) gives
\[
                       o\le 2(l-z-d)\le 2e .                  \tag{4}
\]
When the zero labels form a single consecutive interval,
we obtain the sharper bound \(o\le 2\max(e-z,0)\).
Indeed the \(L_i\) span exactly the elements of \(V\)
divisible by \(\prod(X-x_i)^{m_i-1}\), by the Hermite
conditions. Every combination in \(V_-\) gives a
relation among the \(R_i\), since the corresponding
sum of \((X-x_i)L_i\) is then in \(V\) and divisible
by \(\Delta\). For consecutive zero labels, \(V_-\)
is a monomial times all polynomials of degree below \(z\).
Its intersection with the span of the \(L_i\) has
dimension \(\max(z-e,0)\), proving the improvement.

In the equality case \(o=2e>0\), (4) forces
\(d=h-z\) and \(d\ge2\) by \(o\le l-1-z\).
A nonzero member of \(U\) vanishing on \(d-1\) nodes
attains the full root bound after multiplication
by \(\Delta\). It has precisely double roots at
these nodes and all its other node values have the
same sign. Indeed omitting the constant term in
\(V+XV\) loses at least one from (2), as the first
gap is one, so even a root at zero is impossible.
Also evaluation on any \(d\) nodes is invertible on \(U\).

If \(z>0\), choose \(d+1\) nodes. Their evaluation
functionals have a dependence with all coefficients
nonzero. For any two of those nodes choose a nonzero
polynomial in \(U\) vanishing at all the others in
the list. Its two retained values have the same sign.
The corresponding two coefficients must have opposite
signs, impossible for every pair in a list of at least
three. This proves \(z=0\) in the equality case.
These arguments use \(U\) because the distinct-letter
proof does not establish (3) for higher confluent
interpolation rows.

## 3. The weighted sign and trace identities

For distinct nodes put
\[
 r_{ij}=\frac{x_i+x_j}{x_i-x_j},\qquad
             \sigma_{ijk}=R_{ij}R_{jk}R_{ki}\in\{1,-1\}.
\]
The triangle identity follows by the same limiting
argument applied to \(D_kP_{ij}\), since the
Vandermonde triangle product is a unit for three
different nodes. This sign does not depend on the
ordering of the triple.

The weighted version of (2) in the
[one-sign argument](A_WALL_ONE_SIGN.md) is
\[
             u_j-u_i=\sum_{\sigma_{ijk}=-1}
                        m_k(r_{ik}-r_{jk}).                    \tag{5}
\]
To see this at coalescing letters, work at first on
the perturbed tuple. Ordinary interpolation gives
\[
 \frac{B^0_{jk}B^0_{ki}}{B^0_{ji}}=\tfrac12(r_{ik}-r_{jk})
\]
with the perturbed letters in \(r\). The identities
of §1 give
\[
 D_i\log P_{ij}= B_{jj}-B_{ii}
                    +\sum_{k\ne i,j} B_{jk}B_{ki}/B_{ji}.
\]
Subtract the reference formula and use \(i,j\) from
different original nodes. On terms with \(k\) tending
to a third node one can take limits directly.
If \(k\) tends to \(i\)'s or \(j\)'s node, the displayed
reference ratio has a simple pole. The oriented triple
of \(R\)'s tends to one. More precisely, the two
orientations differ by \(O(\epsilon^2)\), since their
difference times the reference triangle product is
up to sign \(D_k(P_{ij}-P^0_{ij})=O(\epsilon)\), and
the reference triangle has a simple pole. Their product
is \(1+O(\epsilon^2)\) by the three pair estimates,
including the pair within a cluster whose \(P^0\)
has a pole. Thus each orientation is
\(1+O(\epsilon^2)\). The same estimate holds for
\(R_{jk}R_{ki}/R_{ji}\), so these terms contribute
nothing to the difference in the limit. This proves (5).

Subtract the centered squared Vandermonde exponents from
the centered squared exponents of \(M\), using the sum in
both cases. The difference is strictly positive since
at least one gap increased and variance equals the sum
of squares of pairwise differences divided by the list
length. With \(\bar u=\sum m_i u_i/l\), the trace of
the matrix square therefore gives
\[
 \begin{split}
 0<&\sum_i m_i(u_i-\bar u)^2+
                 \sum_{i<j}m_i m_j (u_i-u_j)r_{ij}\\
   =&\sum_i m_i(u_i-\bar u)^2-
        2\sum_{\substack{i<j<k\\\sigma_{ijk}=-1}}m_i m_j m_k .
                                                               \tag{6}
 \end{split}
\]
Indeed at the perturbed tuple, \(P-P^0\) tends to zero
on every pair, and the centered reference diagonal is
half the row sum of \(r\). Two copies of one letter
have perturbed \(u_i-u_j=O(\epsilon^2)\) by (1),
so the within-cluster simple poles disappear here too.
For the second line use (5). For a cyclic triangle
with \(a=r_{12},\,b=r_{23},\,c=r_{31}\) the contribution
after removing multiplicities is
\(2(ab+bc+ca)=-2\), by direct substitution.

There must be a negative triangle, since otherwise
(5) makes \(u\) constant. If \(h=3\), take the cyclic
notation just used and set \(S=a+b+c\).
Then \(u_2-u_1=m_3(a-S)\) and cyclically. Thus
\(\sum_{\rm cyc}m_3(a-S)=0\), and
\[
 \frac{\sum m_i(u_i-\bar u)^2}{m_1m_2m_3}
    =\frac{\sum_{\rm cyc}m_3(a-S)^2}{l}
    =\frac{\sum_{\rm cyc}m_3 a^2}{l}-S^2
    < a^2+b^2+c^2-S^2=2.
\]
This contradicts (6), completing the proof that \(h\ge4\).

## 4. One odd label with arbitrary multiplicities

With no odd labels every \(R_i\) is positive by the
root count in §1 applied to \(L_i\) of §2, with the
\(l-1\) prescribed roots counted with multiplicity.
This gives no negative triangles. With just one odd
label the same count gives at most \(l\) nonzero
roots for \(L_i\), and at most \(l-1\) if its constant
term vanishes. Hence \(R_i\) has at most one real
root as a set, allowing zero. Each sign row
\((\operatorname{sgn} R_{ij})_j\) changes sign at most
once, with positive diagonal. The sign matrix is
symmetric.

Group equal or opposite sign rows together. A pair
from one class is in no negative triangle, by inspecting
the sign at the two diagonal positions. Thus \(u_i\)
is constant on each class by (5). The triangle signs
on three distinct classes are independent of the
representatives by symmetry.

Here are details of the order of the classes. A negative
entry above the diagonal forces all entries weakly
above and to its right to be negative by the row rule
and symmetry. Thus the first rows have nonempty suffixes
of negatives, the middle rows none, and the last rows
nonempty prefixes. Equal rows occur consecutively.
Opposite rows must be a suffix row and a prefix row
covering all indices by their disjoint negative sets,
so only the two extreme groups can be opposite.
The classes therefore occupy consecutive intervals in
the **cyclic** order. On keeping one representative
per class in order, no two of the shortened rows
are equal or opposite, because all other columns are
copies up to sign. The shortened matrix still has
the row rule.

Consequently each outer segment in the shortened list
has size at most that of the other by the distinct
lengths of the negative sets. Their common size is
\(m\ge1\) since a negative triangle exists. The middle
has exactly one row, since two middle rows would be
equal and an empty middle gives opposite extreme rows.
Thus the \(2m+1\) representatives have a negative
entry exactly at ordinary distance at least \(m+1\).
The negative triangle rule is cyclic, as moving the
last representative to first toggles precisely its
incident signs. For the classes at cyclic positions
\(i,i+d\), with \(1\le d\le m\), the third positions
giving negative triangles are
\(i+m+1,\ldots,i+m+d\).

For \(m\ge2\), choose letters at indices \(a,b,c\)
in three successive classes starting at position \(i\).
Write \(C_j\) for the class at position \(j\), and
\(k=i+m+1\). Subtract the two adjacent instances of
(5) from the distance-two instance to obtain
\[
    0=\sum_{s\in C_k}m_s(r_{bs}-r_{cs})
              +\sum_{s\in C_{k+1}}m_s(r_{as}-r_{bs}).
\]
Each summand has the sign of \(x_s\). For example
\(r_{bs}-r_{cs}=2x_s(x_c-x_b)/((x_b-x_s)(x_c-x_s))\).
The point \(s\) lies outside the forward cyclic interval
from \(b\) to \(c\), so even across the wrap the sign
test holds. Hence the union of any two adjacent classes
must contain both letter signs. There are at most two
sign changes in the original cyclic list, each in at
most two such unions, contradicting \(2m+1\ge5\).

If \(m=1\) and a class has two distinct letters, take
two consecutive ones there. Subtract their instances
of (5) against a fixed letter of a second class. The
left side is zero because \(u\) agrees in the first
class. The remaining sum over the third class again
has summands of the corresponding letter signs.
Thus the third class has both signs, and likewise the
second. Repeating with the second class shows that
all three have internal sign changes, impossible.
With singleton classes there are only three distinct
letters, already excluded in §3. This completes the
proof that \(o\ge2\).

## 5. Excluding one repetition

**Proposition.** In §2, (1) is also impossible when
\(e=1\). Thus any real flat jet of a nonconstant block
as in this note would require at least four distinct
letters and at least two excess copies.

It remains to treat the case of one repeated letter
with \(o=2,\ z=0,\ h\ge4\) by §§2–4. Call the repeated
node \(x\), using its value also as an index. Multiply
all letters by \(-1\) if necessary so \(x>0\).
Call the other nodes simple. The \(h\) polynomials
\(R_i\) are a basis of \(U\) by §2. Let \(Q_k\)
be its cardinal basis at the nodes. By the equality
case of §2 each \(Q_k\) is nonnegative on the whole
real line and has a root of order exactly two at
each other node. In particular, writing \(D=X\partial_X\),
\[
                (D^2 Q_k)(x_j)>0\quad (j\ne k).
\]

### Second derivatives of replacements

For \(i\) simple and \(j\) a different node, we claim
\[
 (m_j+2)(D^2\log R_i)(x_j)
            =-4\sum_{\sigma_{ijk}=-1}m_k P^0_{jk},
 \qquad P^0_{jk}=-\frac{x_jx_k}{(x_j-x_k)^2}.                \tag{7}
\]
Here \(m_j\) can be two. We give details of the limiting
terms because direct substitution in the unscaled
matrix at a repeated letter is invalid.

Use the perturbation of §2. In the next calculation
work on individual indices, taking \(j\) to be one
chosen copy, and define
\[
  L_{ij}=(B^2)_{ij}/B_{ij},\quad b_j=B_{jj},\quad
  A_{ij}=(D\log R_i)(t_j),\quad H_{ij}=(D^2\log R_i)(t_j),
  \quad C_k=B_{ik}B_{kj}/B_{ij}.
\]
All nonzero pair products used here are units or have
poles with nonzero initial. At the perturbed tuple
\(L_{ij}=L^0_{ij}+2A_{ij}\), and
\[
 \begin{split}
 \frac{(B^3)_{ij}}{B_{ij}}
   -\frac{((B^0)^3)_{ij}}{B^0_{ij}}
       &=3 A_{ij}L^0_{ij}+3(H_{ij}+A_{ij}^2),\\
 \frac{(B^3)_{ij}}{B_{ij}}
       &=(B^2)_{jj}+L_{ij}(L_{ij}-b_j)
                       +\sum_{k\ne i,j} C_k(L_{kj}-L_{ij}).
 \end{split}
\]
The first follows by taking three derivatives of
\(\ell_i^0 R_i\). The second follows by multiplying
\(B\) with \(B^2\) and using \(\sum C_k=L_{ij}-b_i-b_j\).

Put \(a=A_{ij}-u_j=O(\epsilon)\), taking \(u_j\)
also at the perturbed tuple. After subtraction, the
terms outside the sum on the right, less
\(3A_{ij}L^0_{ij}+3A_{ij}^2\), are exactly
\[
    a(L^0_{ij}-2b_j^0)+a^2+
                     \sum_{k\ne j}(P_{jk}-P^0_{jk}).
\]
They tend to zero since \(L^0_{ij}-2b_j^0=-r_{ji}\)
is bounded. For the summands use
\[
  C_k^0=\frac{t_k(t_j-t_i)}{(t_k-t_i)(t_j-t_k)},\qquad
   C_k^0(L^0_{kj}-L^0_{ij})=2P^0_{jk}.
\]
At a third distinct node the difference of summands
therefore tends to \(2(\sigma_{ijk}-1)P^0_{jk}\).

If \(k\) tends to the same node as \(j\), set
\(\delta=\log(t_k/t_j)\) using the formal series
near one. This has order one in \(\epsilon\).
We have \(A_{kj}-u_j=O(\delta^3)\) since twice this
difference is \(D_j\log(P_{kj}/P^0_{kj})\) and
\(1/P^0_{kj}\) has order two. Also
\[
       \frac{C_k}{C_k^0}
       =\frac{R_i(t_k)R_k(t_j)}{R_i(t_j)}
       =1+\delta a+\tfrac12\delta^2 H_{ij}+O(\delta^3).
\]
Indeed in the logarithmic expansion the \(R_i\) terms
give \(\delta A_{ij}+\delta^2 H_{ij}/2\).
The \(R_k\) term gives \(-\delta u_k+O(\delta^3)\)
by (1) at the limit, and \(u_k-u_j=O(\delta^2)\).
Now the difference of summands is
\[
  2P^0_{jk}(C_k/C_k^0-1)+2 C_k(A_{kj}-A_{ij}).
\]
Here \(P^0_{jk}\sim-1/\delta^2,\ C_k\sim-1/\delta\).
Thus the two terms involving \(a/\delta\) cancel,
leaving the limit of \(-H_{ij}\). There is no copy
tending to \(i\) since \(i\) is simple. Moving the
extra term, if present, to the left gives (7).

### Two implications for a sign graph

Write \(S=(\operatorname{sgn}R_{ij})\) on the \(h\)
nodes. It is symmetric with diagonal one. It is
invertible since the \(R_i\) give invertible evaluation
on \(U\), and \(R_{ij}\) differs from \(S_{ij}\)
by a diagonal conjugation, by the absolute pair and
triangle products.

Expand \(R_i\) in the basis \(Q_k\). By (3) its log
derivative at node \(j\) is \(u_j\), independently of
\(i\), and the second log derivative of \(R_j\) there
is zero by (1). Hence
\[
           (D^2\log R_i)(x_j)=
               -2\sum_{\sigma_{ijk}=-1}R_{jk}(D^2 Q_k)(x_j).
\]
Indeed \(R_{ik}/R_{ij}=\sigma_{ijk} R_{jk}\) for
three distinct indices, and on \(k=i,j\) the ratio
agrees with the \(j\)-row. In particular the vector
\[
         z_k^{(j)}=R_{jk}(D^2 Q_k)(x_j)
                         -\frac{2m_k}{m_j+2}P^0_{jk},
                           \qquad k\ne j,
\]
is annihilated by every row \(i\ne j\) with \(i\)
simple of the matrix \(G_j\) on the other nodes,
whose diagonal is zero and whose \(ik\)-entry is
one if \(\sigma_{ijk}=-1\) and zero otherwise.

Each \(G_j\) is invertible. Indeed switch \(S\) by
conjugating by signs to make row \(j\) positive.
The Schur complement on the other nodes is
\(-2G_j\). For \(j=x\) all other rows are simple, so
the vector vanishes. By the positivity of the cardinal
second derivatives this implies
\[
                      S_{xk}=-\operatorname{sgn} x_k .         \tag{8}
\]

Put \(G=G_x\) on the simple indices, \(b=G^{-1}\mathbf1\)
and \(s_i=\operatorname{sgn}x_i\) for those indices.
Use the graph on the simple nodes in which distinct
\(i,k\) are neighbors exactly when \(G_{ik}=0\).
For each vertex \(j\) its neighbors' numbers
\[
                              s_k b_k                         \tag{9}
\]
are nonzero and all have the same sign. Here and below
a condition on an empty neighborhood is vacuous.

To check this, \(z^{(j)}\) for a simple \(j\) is a
multiple of column \(x\) of \(G_j^{-1}\). After switching
row \(x\) of \(S\) positive, its principal block on the
simple indices is \(\mathbf1\mathbf1^t-2G\), and column
\(x\) of the inverse on the simple indices is \(b/2\).
Switching row \(j\) positive and using the Schur complement
again, we see that \(z_k^{(j)}\) on simple \(k\ne j\)
is a common multiple of \((1-2G_{jk})b_k\).
When \(G_{jk}=0\) we have \(S_{jk}=s_j s_k\) by (8).
Thus both terms in the definition of \(z_k^{(j)}\),
including the minus sign on the second, have sign
\(s_j s_k\). This proves (9).

Use the order of simple letters obtained by starting
just after \(x\) in the cyclically increasing list.
Their signs are a positive run, then a negative run,
then a positive run, allowing empty runs. Let \(N\)
be the negative set. For any simple index \(i\)
let \(D_i\) here denote its closed neighborhood,
including itself. The sets \(D_i\) are distinct by
invertibility of \(G\). We claim that
\[
                 I_i=N\mathbin{\triangle}D_i
                    \text{ is an interval},\qquad
                 \sum_{k\in D_i} b_k=\sum_k b_k-1.             \tag{10}
\]
The interval may be empty. Indeed the sign rows have
at most two changes on the original ordered list,
by the root bound for \(L_i\) with two odd labels.
If the constant term vanishes, at most one other real
root is allowed for \(R_i\). Hence there are at most two
cyclic changes as well. Multiply row \(i\) of \(S\) by
\(s_i\). Its entry at \(x\) is negative, and its positive
entries on the remaining letters are exactly \(I_i\)
by (8). The last equality follows from \(Gb=\mathbf1\).

### Classifying these intervals

Consider a connected component with at least two
vertices. Restrict (10) to that component in induced
order. The closed neighborhoods are unchanged and
\(N\) is restricted as well. Within the component
the signs of (9) agree along every path of even
length. Hence either all agree or the component is
bipartite with opposite signs on its two parts.

If all agree, the \(I_i\) form an antichain. Indeed
\(\sum_{I_i} s_k b_k=\sum_{D_i} b_k-\sum_N b_k\)
is constant with all summands of the same strict
sign. An antichain of as many intervals as there are
vertices must consist of the singletons. In fact all
intervals are nonempty and have different left ends
and different right ends, in the same order. If \(i\)
is positive, \(I_i=\{i\}\). It is then adjacent to
all negative vertices and no positive ones. But for
a negative neighbor \(j\) this would force
\(I_j=\{i\}\) as well. Thus no vertex is positive
in a component of this kind. With all negative,
\(I_i\) consists of a unique different vertex and
the adjacency matrix of \(G\) inside the component
is a perfect matching. The component has at least
four vertices by connectivity in the complementary
graph. There cannot be any negative vertex outside
it. Such a vertex would lie in every original \(I_i\)
for this component. On one of its two sides there
would be at least two vertices of the component,
contradicting the interval rule for the \(I_i\)
whose unique member in the component is the farther
one.

Next suppose the signs in (9) are opposite across a
bipartition. For any edge \(ij\) of the component,
\(D_i\mathbin{\triangle}D_j\) contains both positive and
negative letters. Indeed the sums of \(b\) over
\(D_i\setminus D_j\) and \(D_j\setminus D_i\)
are equal by (10). The two sets lie in opposite parts
of the bipartition and at least one is nonempty.
A common letter sign would therefore be impossible.

Within each part \(T\), the interval for \(i\in T\)
restricts to \((N\cap T)\mathbin{\triangle}\{i\}\).
It follows that there are at most two negatives in
the part, by testing a middle negative. Both parts
must contain a negative. Otherwise take a negative
\(j\) and an adjacent positive \(i\) in the other
part. The preceding edge test forces \(i\) to be
adjacent to another negative \(k\) in \(j\)'s part.
But \(I_j,I_k\) each include \(i\) and the other
negative while excluding their own index. The positive
\(i\) lies on one side of both negatives, so this is
impossible. In each part there is now at most one
positive before the negatives and at most one after,
again by the restriction to \(T\).

For completeness here is the entire remaining finite
test. It enumerates the two outer run lengths through
two and the negative length two through four, all
bipartitions up to exchange, and all interval choices.
Every vertex of a nontrivial component has a neighbor.
Choices are filtered only by that condition, the
bipartition, distinctness and symmetry, the edge test
and connectivity. No such component occurs.

```python
def possible(left, middle, right):
    n = left + middle + right
    N = set(range(left, left + middle))
    vertices = set(range(n))
    choices = [N ^ set(range(i, j))
               for i in range(n + 1) for j in range(i, n + 1)]
    for mask in range(1, 1 << (n - 1)):
        X = {i for i in vertices if mask >> i & 1}
        Y = vertices - X
        if not (1 <= len(X & N) <= 2 and 1 <= len(Y & N) <= 2):
            continue
        rows = [[D for D in choices if len(D) > 1 and
                 D & (X if i in X else Y) == {i}] for i in range(n)]

        def extend(D):
            i = len(D)
            if i == n:
                reached = {0}
                for _ in vertices:
                    reached |= set().union(*(D[j] for j in reached))
                return len(reached) == n
            for U in rows[i]:
                if U in D or any((i in V) != (j in U) for j, V in enumerate(D)):
                    continue
                if any((U ^ D[j]) <= N or (U ^ D[j]) <= vertices - N
                       for j in U if j < i):
                    continue
                if extend(D + [U]):
                    return True
            return False

        if extend([]):
            return True
    return False

assert not any(possible(a, b, c) for a in range(3)
               for b in range(2, 5) for c in range(3))
```

### Excluding the two resulting shapes

If every vertex in the graph of (9) is isolated, all
entries of \(G\) off the diagonal are one. Every
triangle is negative, including those of simple nodes
since their sign is the product of the three through
\(x\). Put \(T_i=\sum_{k\ne i}m_k r_{ik}\). Equation
(5) gives
\[
 u_j-u_i=T_i-T_j-(m_i+m_j)r_{ij}.
\]
Sum around the repeated node and two simple ones.
With \(y_i=r_{xi}\) this yields
\(2r_{ij}=3(y_j-y_i)\) for every pair of simple
nodes. But \(r_{ij}=(y_i y_j-1)/(y_i-y_j)\), so
\[
                  3y_i^2-4y_i y_j+3y_j^2=2 .
\]
For three distinct values this would give
\(3(y_j+y_k)=4y_i\) and cyclically by subtraction,
an impossibility. There are at least three simple
nodes and their \(y\)'s are distinct.

Otherwise every negative letter belongs to a single
nontrivial component, and the negative letters are
in at least two matched pairs for \(G\). All simple
positive letters are universal vertices of \(G\).
For two different matched pairs \(i,i'\) and \(j,j'\),
the negative triangles on \(i,j\) have third vertices
exactly \(i',j'\). Thus
\[
          u_j-u_i=r_{ii'}-r_{ji'}+r_{ij'}-r_{jj'} .
\]
Taking the rectangular difference on the two pairs
gives \(r_{ij}-r_{i'j}=r_{ij'}-r_{i'j'}\).
Substituting the letter values and canceling the
nonzero differences gives \(x_i x_{i'}=x_j x_{j'}\).
Thus the negative letter of largest absolute value
is paired with the one of smallest absolute value.
Call them \(i,i'\), in this order.

The pair \(i,i'\) has all possible third nodes in
negative triangles. The pair \(x,i\) has \(i'\) and
the simple positive nodes, and similarly for \(x,i'\).
Comparing the three versions of (5) gives
\[
    3(r_{xi}-r_{xi'})+2r_{ii'}
             =\sum_{k\in N\setminus\{i,i'\}}(r_{ik}-r_{i'k}).
\]
Here \(r_{xi}<r_{xi'}\) since \(x>0\).
Every intermediate negative letter has
\(r_{ik}>r_{ii'}>1\) and \(-r_{i'k}>r_{ii'}\).
The equality is impossible. This excludes the last
case and proves the proposition.

## 6. Four distinct nodes and the size of a marked face

There is also no solution of (1) with exactly four
distinct nodes, whatever their multiplicities. The
four triangle signs have positive product, since each
edge sign occurs twice. By (6) some triangle is negative.
If just two are negative, denote them \(123,124\).
Then (5) gives \(u_3=u_4\) since \(34\) has no
negative triangle. Comparing the two pairs \(13\)
and \(14\) now gives \(r_{32}=r_{42}\), impossible.

If all are negative, use the \(T_i\) from §5. Then
\[
       w_i-w_j=(m_i+m_j)r_{ij},\qquad w_i=u_i+T_i .
\]
For two node letters of the same sign this gives disjoint
open intervals with centers \(w_i,w_j\) and radii
\(m_i,m_j\), since \(|r_{ij}|>1\). For opposite signs
it gives intersecting intervals by the strict reverse
inequality. There cannot be two nodes of each sign.
Two disjoint intervals cannot both meet each of a
second disjoint pair. Thus three nodes have one sign.
Order them \(i,j,k\) in decreasing absolute value.
Then \(1<r_{ik}<\min(r_{ij},r_{jk})\), contradicting
the displayed differences by addition along \(i,j,k\).

In particular a nonconstant face block satisfying the
jet hypotheses would need **at least seven letters**.
It would require at least two excess copies, and any
equal-letter copies give equal first log derivatives.
Thus the same obstruction applies regardless of size
if the prescribed first derivative vector has at most
one repetition. In comparisons where that vector is a
common shift and rescaling of a simple-vertex marking,
this covers a strict marking and a marking with a single
pair of tied slots. A proper type A parabolic face has
block sizes at most \(n-1\), so the size conclusion
covers every marked weight for \(n\le7\) once the
nonconstant block with (1) and nonzero value has
been obtained.

## 7. Five distinct nodes

**Proposition.** Equations (5) and (6) are incompatible
for \(h=5\) with arbitrary positive multiplicities. Thus
(1) requires at least eight letters in the block, extending
the last size conclusion of §6 to \(n\le8\).

Number the nodes \(0,\ldots,4\), dropping the order
requirement for this section. List a triple by its digits.
Up to renumbering, the possible negative triangle sets
are the following.

* Empty or full.
* All triples selecting one from each of three classes
  of sizes \(3,1,1\) or \(2,2,1\).
* All triples except those containing a fixed pair.
* The five triples \(\{i,i+1,i+3\}\) modulo five.
* All triples avoiding \(0\), together with \(013,024\).

For a short exhaustive check, switch signs to make every
edge through \(0\) positive. The six remaining edge signs
give all possibilities.

```python
from itertools import combinations, permutations, product
V = range(5)
T = set(combinations(V, 3))
def ordered(a):
    return tuple(sorted(a))

cases = [set(), T, set(product((0,), (1,), (2,3,4))),
         set(product((0,), (1,2), (3,4))),
         {e for e in T if not {0,1} <= set(e)},
         {ordered((i,(i+1)%5,(i+3)%5)) for i in V},
         {e for e in T if 0 not in e} | {(0,1,3),(0,2,4)}]
covered = {frozenset(ordered(p[i] for i in e) for e in case)
           for case in cases for p in permutations(V)}
for mask in range(64):
    neg = {e for i, e in enumerate(combinations(range(1,5), 2))
           if mask >> i & 1}
    assert frozenset(e for e in T if len(neg & set(combinations(e,2))) % 2) in covered
```

The empty case violates (6) by (5), and the argument
for the full case in §6 works on any four nodes.
In the three-class cases take two nodes \(i,i'\)
in one class, a node \(j\) in a second and leave a
singleton class \(k\). Then \(u_i=u_{i'}\) by (5),
so comparison against \(j\) gives \(r_{ik}=r_{i'k}\),
impossible. If the exceptions are all triples containing
a fixed pair \(i,i'\), again \(u_i=u_{i'}\). Comparing
against each of the other three nodes gives vanishing
of every two-term sum among
\(m_k(r_{ik}-r_{i'k})\), \(k\notin\{i,i'\}\), also
impossible.

In the five-triple case compare chords of length two
against consecutive edges as in §4, now without any
ordering hypothesis on the node letters. This gives
\[
  m_{i+3}(r_{i+1,i+3}-r_{i+2,i+3})=
        -m_{i+4}(r_{i,i+4}-r_{i+1,i+4})
\]
for every \(i\). Take the product over the five positions.
The products agree without the minus signs. Indeed in
\[
  r_{ik}-r_{jk}=\frac{2x_k(x_j-x_i)}
                              {(x_i-x_k)(x_j-x_k)}
\]
the numerators give the same products, and the two
sets of denominators use all cyclic distances one and
two, reversed in the second product. This contradicts
nonvanishing.

### The two pairs through the distinguished node

In the last case write \(A=\{1,3\}, B=\{2,4\}\),
with \(i'\) denoting the partner of \(i\). For \(i\ne0\)
put
\[
 z_i=\frac{x_i}{x_0-x_i},\qquad M_i=m_i z_i(1+z_i).
\]
Use \(r_{0i}=1+2z_i\) and
\(r_{ji}=1+2z_i+2z_i(1+z_i)/(z_j-z_i)\) for distinct
nonzero indices. The pair \(0,i\) gives
\[
                   u_i-u_0=\frac{2M_{i'}}{z_{i'}-z_i}.       \tag{11}
\]
For \(i\in A,\ j\in B\), the negative thirds are \(i',j'\).
Using (11) in (5) gives
\[
           \frac{M_{i'}}{z_j-z_{i'}}=
                          \frac{M_{j'}}{z_i-z_{j'}} .
\]
Thus for a common nonzero \(c\),
\[
 M_i=c(z_i-z_j)(z_i-z_{j'}),\qquad
 M_j=-c(z_j-z_i)(z_j-z_{i'}).
\]
Indeed the four equations identify each normalized
value on the first pair with each on the second.
Interchange pairs to make \(c>0\), and divide all
multiplicities and \(u\)'s by \(c\), which preserves
(5) and (6). We henceforth use \(c=1\).

Set \(r=m_0\). Comparing (11) on partners using (5),
with all other nodes as negative thirds, yields
\[
  M_i+M_{i'}=(2-r)(z_i-z_{i'})^2,\qquad
  M_j+M_{j'}=(-2-r)(z_j-z_{j'})^2 .
\]
For instance in \(u_i-u_{i'}\) node \(0\) contributes
\(2r(z_i-z_{i'})\), and each of \(j,j'\) contributes
\(-2(z_i-z_{i'})\). Denote the half lengths of the two
\(z\)-intervals by \(a,b>0\) respectively and the distance
of centers by \(D\). The preceding equations say
\[
       D^2=(3-2r)a^2+b^2=a^2+(3+2r)b^2,
\]
so
\[
 r=\frac{a^2-b^2}{a^2+b^2},\qquad
 D^2=a^2+b^2+\frac{4a^2 b^2}{a^2+b^2}.
\]
Hence \(a>b,\ a<D<a+b\). By simultaneous inversion
of all letters, negating the \(u\)'s if necessary,
take the \(A\)-center first. Indeed inversion sends
\(z_i\) to \(-1-z_i\), leaving \(M_i\) unchanged.
The endpoints interlace. Relabel within the pairs
to have \(z_1<z_2<z_3<z_4\), and write \(X,Y,Z\)
for the three successive positive gaps, \(E=X+Y+Z\).
Then \(2a=X+Y,\ 2b=Y+Z,\ 2D=X+Z\), and
\[
     (M_1,M_2,M_3,M_4)=(XE,XY,-YZ,-ZE).
\]

Because \(m_i>0\) we obtain \(z_1,z_2<-1\) and
\(-1<z_3,z_4<0\). Also
\[
  XZ-YE=\frac{2(X+Y)^2(Y+Z)^2}{(X+Y)^2+(Y+Z)^2}>(Y+Z)^2,
\]
using the formula for \(D^2\) and \(X>Z\). Rearranging
gives \(X(Z-Y)>(Z-Y)(Z+4Y)+6Y^2\), with the right
side \(Z^2+3ZY+2Y^2>0\). In particular
\(Z>Y,\ X>Z+4Y\).

### A positive trace margin

Put \(U_i=u_i-u_0\). Equation (11) gives the two
values of \(U\) on each pair, respectively,
\[
    -(X+Z)\pm(X+Y)(2-r),\qquad
    -(X+Z)\pm(Y+Z)(2+r).
\]
For example \(U_1=-2YZ/(X+Y)\),
\(U_3=-2XE/(X+Y)\), and \(XE-YZ=(2-r)(X+Y)^2\).
Write \(S_A,P_A\) for sum and product of the two
multiplicities in \(A\), similarly for \(B\).
Centering at \(-(X+Z)\) instead of the weighted
mean gives the upper bound
\[
 V=r(X+Z)^2+S_A(X+Y)^2(2-r)^2+S_B(Y+Z)^2(2+r)^2
\]
on weighted variance in (6). Twice the negative
triangle sum is
\[
              T=2(P_A(r+S_B)+P_B(r+S_A)).
\]
We show \(T>V\).

Set \(s=-1-z_2,\ v=1+z_3,\ d=-z_4,\ y=Z-Y,\ x=X-Z-4Y\).
These are five strictly positive numbers with
\(Y=s+v,\ H=v+Z+d=1\).
Write \(w_i=|z_i(1+z_i)|\). Then
\[
 (w_1,w_2,w_3,w_4)=
       ((X+s)(E+d),\ s(Y+Z+d),\ v(Z+d),\ (v+Z)d).
\]
For an exact coefficient test put
\[
 \begin{aligned}
  R&=(X+Y)^2-(Y+Z)^2,& L&=(X+Y)^2+(Y+Z)^2,\\
  Q_A&=w_1w_3,& Q_B&=w_2w_4,\\
  J_A&=w_1YZ+w_3XE,& J_B&=w_2ZE+w_4XY .
 \end{aligned}
\]
Thus \(r=R/L,\ S_A=J_A/Q_A,\ P_A=K/Q_A\)
with \(K=XYZE\), and similarly for \(B\).
The polynomial \(L^2 Q_A Q_B(H^2 T-V)\) is
\[
 \begin{aligned}
 &2KLH^2(R(Q_A+Q_B)+L(J_A+J_B))\\
 &\quad -LR(X+Z)^2 Q_AQ_B
       - J_A Q_B(X+Y)^2(2L-R)^2
       - J_B Q_A(Y+Z)^2(2L+R)^2.
 \end{aligned}
\]

Expanding in \(s,v,x,y,d\) gives 2075 nonzero
terms, every coefficient strictly positive. This
finite calculation is included in
[the exact checker](tools/check_a_wall_jet.py).
Run `sage -python tools/check_a_wall_jet.py` or use
ordinary Python 3.8 or later. The checker also replays
the interval test in §5, the triangle classification
above, and 32 exact evaluation checks of the expansion.
Since \(H=1\), the coefficient test proves \(T>V\).
This contradicts (6) and completes the five-node proof.

## 8. A uniform weighted identity

**Theorem.** For every number of distinct nodes and
arbitrary positive multiplicities, the sign equations
(5) contradict the strict trace inequality (6). In
particular (1) is impossible at every nonzero real
Schur evaluation as in §§1–2, allowing any repetitions.
This argument uses only §3 and the input equations
proved there. The preceding size and parity arguments
give separate checks.

For distinct nodes write \(i j k\) negative when
\(\sigma_{ijk}=-1\). Every set of four nodes has
zero, two or four negative triples, since the signs
are products of symmetric edge signs. Give each set
of nodes weight the product of its multiplicities.
Write \(N_2,N_4\) for the total weights of four-element
sets with two and four negative triples respectively,
and \(T\) for twice the total weight of negative triples.
Thus
\[
                        lT\ge 4N_2+8N_4                       \tag{12}
\]
by counting the terms with four distinct indices.

Use \(r_{ii}=0\) throughout this section only, and put
\[
 \begin{aligned}
 R_i&=\sum_j m_j r_{ij},&
 v_{ij}&=\sum_{k:\ i j k\ \mathrm{negative}}m_k r_{ik},
     &v_{ii}&=0,\\
 V&=\sum_i m_i(u_i-\bar u)^2,&
 Q&=\sum_{i,j}m_i m_j v_{ij}^2,&
 D&=\sum_{i,j,k:\ i j k\ \mathrm{negative}}
                       m_i m_j m_k^2 r_{ik}^2 .
 \end{aligned}
\]
Here \(R_i\) is a scalar unrelated to the replacement
polynomial of §1, and \(D\) uses ordered triples.

Each column of \(v\) has weighted sum zero, by
antisymmetry in \(i,k\). Equation (5) gives
\(v_{ij}-v_{ji}=u_j-u_i\), so
\[
       \sum_j m_j v_{ij}=l(\bar u-u_i),\qquad
       Q\ge lV                                                 \tag{13}
\]
by Cauchy–Schwarz on rows.

We claim the following identity under (5).
\[
                  l(T-V)=\tfrac12(Q+D)+2N_2-4N_4 .             \tag{14}
\]
Consequently \(l(T-V)\ge l(V-T)/2\) by (12) and (13),
so \(V\le T\), contradicting (6).

### Proof of (14)

Write \(d_{ij,k}=r_{ik}-r_{jk}\). For a fixed pair
\(i,j\) denote by \(A_{ij}\) the sum of \(m_kd_{ij,k}\)
over negative thirds \(k\), by \(B_{ij}\) the sum
over all remaining \(k\), **including \(i,j\)**.
Thus
\[
  A_{ij}=u_j-u_i,\qquad B_{ij}=(u_i+R_i)-(u_j+R_j).
\]
As in (6), \(\sum_i m_i(u_i-\bar u)R_i=-T\).
Taking weighted pair differences yields
\[
                l(T-V)=\sum_{i<j}m_i m_j A_{ij}B_{ij}.        \tag{15}
\]

For each negative triple \(i,j,k\) in any cyclic order,
put \(a=r_{ij},\, b=r_{jk},\, c=r_{ki}\) so that
\(ab+bc+ca=-1\), and \(S_{ijk}=a+b+c\).
Add to the right side of (15) the zero term
\[
           -m_i m_j m_k S_{ijk}(A_{ij}+A_{jk}+A_{ki})
\]
once for each such triple. Expand both the original
and added terms according to their defining sums over
third nodes.

**Three different indices.** Only negative triples
occur. Remove the common factor \(m_i m_j m_k\).
In (15), \(d_{ij,i}=d_{ij,j}=a\) and
\(d_{ij,k}=-(b+c)\), so the coefficient of \(m_k\)
from the original terms is
\[
                -b(c+a)-c(a+b)=1-bc .
\]
The added term contributes
\(S_{ijk}(b+c)=b^2+c^2+bc-1\). The combined coefficient
is \(b^2+c^2\), giving exactly \(D\) by cyclic summation.

**Four different indices.** Again divide out the
common product of multiplicities. If no triple is
negative there is no contribution. If all are negative,
there is no contribution from (15), and the added
terms vanish individually on this fourth node \(h\)
because \(d_{ij,h}+d_{jk,h}+d_{ki,h}=0\).

If exactly two triples are negative, call them
\(123,124\) by renumbering. The combined contribution
is
\[
 \begin{aligned}
 &d_{13,2}d_{13,4}+d_{14,2}d_{14,3}
    +d_{23,1}d_{23,4}+d_{24,1}d_{24,3}\\
 &\qquad - S_{123}d_{12,4}-S_{124}d_{12,3}\\
 &\quad =
 \sum_{i=1,2}\big(2r_{i3}r_{i4}-(r_{i3}-r_{i4})r_{34}\big)
    =2+r_{13}r_{14}+r_{23}r_{24}.
 \end{aligned}
\]
The first equality is expansion and cancellation.
The second uses the cyclic identity on \(i34\).

Finally expand \(Q\). Its diagonal terms from the
squares contribute \(D\). The cross terms in \(Q/2\)
require two negative triples with a shared pair.
For exactly two negative triples on four nodes they
contribute \(r_{13}r_{14}+r_{23}r_{24}\) with the
same labeling and weights removed. With all four
triples negative they contribute \(4\). Indeed, for
each choice of \(j\), the other three nodes \(i,k,h\)
give
\[
           r_{ik}r_{ih}+r_{ki}r_{kh}+r_{hi}r_{hk}=1
\]
by the cyclic identity. Comparing the expanded
expressions gives (14), proving the theorem.

For an independent finite check of the algebra in (14),
[the interpolation checker](tools/check_a_wall_jet_identity.py)
keeps \(r\) arbitrary skew and writes
\(C_{ijk}=-(ab+bc+ca)\) with the cyclic notation above.
On a four-node set the correction \(2\) when two triples
are negative is replaced by the sum of \(C\) over its
two positive triples, and \(-4\) when all are negative
by minus the sum over all four triples. The resulting
polynomial identity after the zero-term subtraction
holds before imposing (5) or \(C=1\). Each term involves
at most four nodes. Checking all eight sign patterns
on four nodes therefore suffices by grouping terms by
their exact support. The checker uses exact polynomial
interpolation of bidegree \((4,2)\) in \(m,r\), taking
35 and 21 evaluation points respectively.
