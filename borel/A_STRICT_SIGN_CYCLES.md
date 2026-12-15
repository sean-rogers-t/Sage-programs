# A sign partition for the pinned angular cycles

This project deduction completes the [quartic argument](A_STRICT_QUARTIC.md)
when the scalar is larger than its displacement scale in absolute
value but no larger in order than a root pin. The proof allows
opposite orientations on different supports when the cost of
a two-cycle is low. This is a condition on the leading
gradient, not a sign assumption on the competing letters.

**Theorem.** Use \(c=1,\ j=0,\ \lambda\cdot w=0\) in the
[second angular contact](A_STRICT_ALTERNATE_FOLD.md), \(n\ge5\).
If the nonconstant variation of \(G(\epsilon^C X)\)
has order \(C\), there is no such real competitor.

It remains to prove this for \(q_0=\nu g(0)\le p\).
In particular \(0<q_0\le p\le C/2\), and in the
[quartic notation](A_STRICT_QUARTIC.md) we have
\[
           \tau=\epsilon^C,\quad 1/2\le t=1-q_0/C<1,\quad
                       D=1+t<2 .
\]
Let \(F=H_d\) be the top part of \(H\), of degree \(d\ge4\).
We know
\[
                  \lambda(X)\mid F,\qquad \Delta F=0.
 \tag{1}
\]
For harmonicity differentiate the radial Weyl equation at this
scale. The scaled Laplacian of the gradient has at most a
constant residue arising from the derivative of the drift
when \(2p=C\). Indeed the derivative of the drift is of order
at least \(-2p\), all higher displacement terms of it improve
by at least \(C-p>0\), and the Hessian before rescaling is
bounded. Thus all terms of \(H\) of degrees at least four
are harmonic.

## 1. Chords and their signs

On the active indices \(l_i\ne0\) of the scaled linear term,
write \(P,N\) for the two signs. Up to a common scalar
\(l_i=\lambda_i\), so both sets occur. Write \(h\) for the
omitted index if one occurs. On the slice \(X_h=0\) in this
case, put
\[
              L=\sum_{i\in P}\lambda_iX_i,\qquad
              K=\sum_{j\in N}\lambda_jX_j .
\]
Here \(K\) denotes a linear form. We may change all signs so
that \(P\) is the larger set and its coefficients are positive.
In these variables the full Laplace operator when \(h\)
occurs is \(\Delta_{\rm act}+\partial_{\bf1}^2\), by
translation invariance. With no \(h\) keep all variables
and use the ordinary Laplace operator.

By §§4–5 of the [pinned calculation](A_STRICT_PINNED_CYCLES.md)
the form \(F\) is a linear combination with nonzero coefficients
of the [cycle forms](A_STRICT_CYCLES.md) \(Z_B\) for cycles
of length \(d\) and cost \(D\). At most one occurs per
support. Indeed in the new valuation the scale and variation
are both one, with \(c-p\) in that argument at least \(1/2\).
Every loop costs at least \(1/2\), every two-cycle at least
one and every triangle at least \(3/2\). Every longer cycle
costs at least \(D\), with the reference cycles of length at
least four costing at least two. Thus products with multiple
cycles of total length at least four cost more than \(D\).
Also \(4t>D\), so the log correction does not affect these
degrees. Only simple cycles of cost \(D\) can contribute.

**No chord joins opposite signs.** Let \(u_{ik}\) be
the gauge order of the reference off-diagonal entry.
A chord with \(u_{ik}<t\) is excluded by the strict
comparison in §5 there. Otherwise the actual pair product is
\[
              p_{ik}=p^0_{ik}+\tau^{2t}l_i l_k+o(\tau^{2t})
\]
by the second log derivative. Here \(l\) means residue
in the normalization of the scalar ratio. If \(u_{ik}=t<1\),
the reference term is strictly negative at that order,
since the letters have ratio tending to one and the pair
product is \(-\tau^2 s_i s_k/(s_i-s_k)^2\).
Thus for opposite signs the actual pair has cost \(2t<D\).
But splitting the cycle on this chord gives two shorter
cycles each of cost at least \(D\). For a triangle through
the chord the reference cost is at least \(2t+1/2\ge D\)
by the clique rule, and actual triangles agree with reference
modulo order \(D\). The two costs sum to \(D+2t<2D\),
a contradiction.

For \(d\ge5\) the chord graph on the active vertices of a
cycle is connected. With one vertex removed this is the
complement of a path on at least four vertices, otherwise
the complement of a cycle of length at least five.
Thus all active vertices have one sign. The polynomial is
a sum on disjoint variable sets \(F_P+F_N\). Divisibility
by \(L+K\) forces these summands to be proportional to
\(L^d, K^d\) respectively, by holding the other variables
fixed on \(L+K=0\). Harmonicity forces both to vanish:
the Laplacian of each power is a nonzero scalar times its
power of degree \(d-2\), and these are independent.
Thus \(d=4\).

## 2. The mixed terms of a quartic

In a four-cycle on active letters alone, both opposite pairs
have like signs. Thus a mixed cycle alternates signs.
Its component of bidegree \((2,2)\) is just the squarefree
monomial with coefficient \(-1\), directly from \(Z_B\).
In a mixed cycle involving \(h\) the order must be
\(h,i,j,k\), the endpoints \(i,k\) of the same sign,
opposite to \(j\). On \(X_h=0\) its form is
\[
 \frac{X_i^4+X_j^4+X_k^4}{24}
 -\frac{X_i^3X_j+X_j^3 X_k}{6}
 -\frac{X_i^2 X_k^2}{4}
 +\frac{X_i^2 X_j X_k}{2}.                         \tag{2}
\]
In particular there is no \((2,2)\) contribution.

On \(L=K=0\), all bidegrees vanish separately by (1).
The \((2,2)\) part must then vanish identically.
Indeed a squarefree quadratic on either set cannot be
divisible by the respective linear form since every
coefficient of the latter is nonzero. Apply this first in
one set, then the other. By support uniqueness there are
**no mixed cycles without \(h\)**. If \(h\) does not occur
among the indices this proves the result as for \(d\ge5\).
Suppose it does occur.

Write \(\sigma_{ik,j}\) for the coefficient of (2), zero when
the cycle does not occur. Two restrictions follow by grouping
arrows, using \(D<2\).

* With a fixed middle vertex \(j\), an endpoint cannot both
  start and end such paths. Indeed for \((h,i,j,k)\) and
  \((h,l,j,i)\) the arrows of both cycles would instead form
  the two pairs \(h,i\) and \(i,j\), and the walk
  \((h,l,j,k)\). Its cost is at least \(D\) if simple,
  at least two otherwise. This costs more than \(2D\).
* For any fixed endpoints \(i,k\) there is at most one
  orientation among all middle vertices of the opposite sign.
  For \((h,i,j,k),(h,k,j',i)\) remove the two pairs
  \(h,i\) and \(h,k\). The remaining walk \((i,j,k,j')\)
  gives the same contradiction.

For \(n=5\) we can finish directly. On the proper exposed
face over the growth vector, the multiplicity \(m_*\)
of the vanishing initial character satisfies \(m_*\ge4\).
Indeed if the height gap is \(\delta>0\), all Taylor
coefficients of \(g\) have order at least \(-\delta\)
and one in degree \(m_*\) attains it. The order-\(2C\)
estimate in the quartic argument gives
\(4C\le 2C+\delta\le m_* C\).
A proper face has blocks of size at most four. A block
of length two contributes at most one, and of length
three at most two by the real root-factor formula for
all odd labels or [the parity estimate](A_STRICT_PARITY_MULTIPLICITY.md),
(8a), if there is any even label. A block of four with
an even label contributes at most two: if a zero occurs
both signs must be present, and in (8a) one retains at
most three entries, with at most two in any one cluster.
The only possibility is four letters in an all-odd block.
Its character is a product of pairwise sums of letters
times a real unit, by halving all shifted gaps and using
the positive squared letters. Multiplicity at most four
follows by counting pairs across the two signs. At equality
\(F\) is exactly proportional to the product of four linear
root forms, by equality in the order bound. This contradicts
(1) since the regular weight is not parallel to a root.
We may now take \(|P|\ge3\).

## 3. The two sign sets each have at least two letters

The vanishing \((2,2)\) term in \(F=(L+K)Q\) implies
\[
             Q=U_P+U_N+(L-K)B ,
\]
where \(U_P,U_N\) are cubics in their own variables and
\(B\) is bilinear. Indeed \(LQ_{12}+KQ_{21}=0\)
and the two linear forms are relatively prime.
In particular
\[
          F_{31}=K U_P+L^2B,\qquad
          F_{13}=L U_N-K^2 B.                        \tag{3}
\]

**First \(B\) is proportional to \(LK\).** For \(j\in N\)
let \(b_j\) be the coefficient of \(X_j\) in \(B\),
divided by \(\lambda_j\). For distinct \(i,k\in P\) the
coefficient of either \(X_i^2 X_k\) or \(X_k^2 X_i\) is
zero in every \(U_P+L^2 b_j\), by (2) and the common
orientation rule. Hence in \(b_j-b_{j'}=\sum_i\lambda_i
d_i X_i\) we have for each pair
\[
                    2d_i+d_k=0\quad\text{or}\quad
                    d_i+2d_k=0 .
\]
Any zero forces all to vanish. Otherwise all pairs have
opposite signs, impossible on at least three indices.
Thus \(B=bK\) with a single linear form \(b\) in the
positive variables. Apply the orientation rule to a pair
in \(N\) in \(F_{13}=L U_N-K^3b\). One of its two
repeated coefficients is zero for every positive middle
letter. Both such coefficients in \(K^3\) are nonzero,
so \(b\) is a scalar multiple of \(L\) as claimed.

Now write \(B=b_*LK\) and
\[
 R_P=U_P+b_*L^3,\quad R_N=U_N-b_* K^3,\qquad
 F=(L+K)(R_P+R_N)-b_*L^4+b_*K^4 .
\]
By (2) both \(R\)'s have no squarefree triples. For each
one, form the directed graph with arrow \(i\to k\) if
its third derivative \(R_{iik}\ne0,\ i\ne k\).
The sets of sources and of receivers are disjoint, by
using one fixed opposite middle letter in \(F_{31}=K R_P\)
or \(F_{13}=L R_N\) and the first arrow restriction.

Write \(\mathcal D=\Delta_{\rm act}+\partial_{\bf1}^2\).
The cross terms in \(\mathcal D F=0\) give
\[
          \mathcal D R_P=aL,\qquad \mathcal D R_N=-aK
\]
for some scalar \(a\). Here \(\partial_{\bf1}(L+K)=0\).
The pure positive terms give
\[
  2\partial_{\lambda_P}R_P=(12 b_* T_P-a)L^2,\qquad
        T_P=\|\lambda_P\|^2+\Big(\sum_{i\in P}\lambda_i\Big)^2 .
\]
Among at least three positive letters some pair has no
arrow in either direction, because the graph is bipartite.
Its mixed coefficient is zero on the left by the absence
of squarefree triples. Hence the right side vanishes.
All mixed coefficients now force the absence of every
arrow since only one orientation can be present. The
remaining pure cubes must also vanish as each
\(\lambda_i\ne0\). Thus \(R_P=0\), giving \(a=b_*=0\).
On the negative side this yields \(\partial_{\lambda_N}R_N=0\)
and the identical arrow and pure-cube conclusion. This
contradicts \(F\ne0\).

## 4. One negative letter

Let \(X\) denote that letter variable, let its coefficient be
\(l=-S,\ S=\sum_{i\in P}\lambda_i>0\), and write
\[
  B=b\,l X,\quad U_N=uX^3,\quad R=U_P+L^2 b,
       \quad b=\sum_{i\in P}\lambda_i d_i X_i .
\]
Then (3) gives
\[
 F=LR-L^3 b+l XR+X^3(uL-l^3b)+l u X^4 .
 \tag{4}
\]
Again \(R\) has no squarefree triples and its arrow graph
is directed from sources to disjoint receivers. For brevity
write \(\sigma_{ik}\) for the coefficients in (2) with the
negative middle letter. The only mixed cycles are those
with that letter in the middle, as there must be two active
letters of like sign in (2). Reading (2) and (4) gives
\[
 l R_{iik}=\sigma_{ik},\qquad
 R_{iii}=-\sum_{k\ne i} R_{iik},\qquad
 J_i:=\sum_{k\ne i}R_{kki}
                 =6 S^2\lambda_i(d_i-d_*),\qquad d_*=u/l^3 .
\]
The second and third identities use \(X_i^3X\) and
\(X_iX^3\) respectively. Therefore the coefficient of
\(X_i\) in \(\mathcal D R\) is \(2J_i\). Indeed in the
trace part it is \(R_{iii}+J_i\), and in the common
derivative it is \(R_{iii}+J_i+2\sum_{k\ne i}R_{iik}\).

Put \(T=\|\lambda_P\|^2+S^2,\ \beta=2S^2-T>0\).
The pure positive terms of \(\mathcal D F=0\) give
\[
  2\partial_{\lambda_P}R+L\mathcal D R
       =6 T L b+6 B_0 L^2,\qquad
   B_0=\lambda_P\cdot\nabla b+S\partial_{\bf1}b .
\]
Indeed the common derivative kills \(L+lX\).
Set \(D_i=d_i-d_*\), \(r_{ik}=R_{iik}/\lambda_k\)
for distinct letters, \(r_{ii}=0\). Comparing \(X_i X_k\)
for \(i\ne k\) and using the incoming sums gives
\[
     r_{ik}+r_{ki}=B_1-3\beta(D_i+D_k),\qquad
                    \sum_i r_{ik}=6 S^2 D_k ,
 \tag{5}
\]
where \(B_1=6 T d_*+6 B_0\). In fact the mixed coefficient
on the left before division by \(2\lambda_i\lambda_k\)
is \(2(\lambda_i R_{iik}+\lambda_k R_{ikk})
+2(\lambda_i J_k+\lambda_k J_i)\).

A vertex receiving no arrows has \(D_i=0\).
If two such vertices exist, (5) gives \(B_1=0\).
For any receiver \(k\) its incoming entries from the
nonreceivers all equal \(-3\beta D_k\), as receivers
have no outgoing arrows. The sum condition forces \(D_k=0\)
and hence all those entries zero, a contradiction.
If there is just one nonreceiver, every receiver satisfies
\((6S^2+3\beta)D_k=B_1\). There are at least two receivers
with this same value. Applying (5) to two of them yields
\(B_1=6\beta D_k\), impossible for nonzero \(D_k\)
since \(0<\beta<S^2\).
There is always at least one nonreceiver by disjointness
of sources and receivers. Thus there can be no arrows.
This removes all mixed cycles. Once more the disjoint
summands contradict (1), completing the proof.

This argument needs \(\lambda\mid F\) and the cost and
sign constraints at the stated scale. It does not rule
out an earlier pinned variation or a positive angular
rank profile without the linear factor.
