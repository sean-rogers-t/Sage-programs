# Excluding a binary harmonic cubic with a larger scalar

This is a local exclusion for the [strict type A comparison](A_STRICT_SESSION.md).
It uses the [order-zero cycle comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md)
and the two-letter harmonic test of the [binary calculation](A_STRICT_CONTACT_BINARY.md).
The case of one omitted letter uses a bound on an actual moving
alternant in one letter. No face multiplicity estimate is needed.

## Statement

Use \(n\ge5\), \(V=\mathbf1^\perp\), and a strictly dominant real
weight \(\lambda\) in letter coordinates, in any Weyl frame.
Its entries are pairwise distinct. Let
\[
 g(X)=\epsilon^A\Phi(s\exp X)
\]
for a nonzero real scalar multiple of a strictly dominant
\(\mathrm{SL}_n\) character. This includes the inverse trace scalar.
Use real split ratios of letters in a Puiseux field, with the
effective character lattice of the competing weight. The log
variables extend to all \(n\) coordinates by common translation
invariance. The ratios are distinct from one. Write \(w\in V\)
for the nonzero growth vector, so
\(\nu(s_i/s_j)=w_j-w_i\), and put
\[
 p=\max\big(0,\max_{i\ne j}\nu(s_i/s_j-1)\big),\qquad
 \gamma=\nu g(0).
\]

**Theorem.** Suppose \(q\ge0\), \(b>p+q\) and
\(0\le\gamma<b\) with \(b-\gamma\ge q\).
The coefficientwise reduction
\[
 \epsilon^{-b}\big(g(\epsilon^b X)-g(0)\big)
  =l_\epsilon\cdot X+\epsilon^q(Q(X)+F(X))+o(\epsilon^q)
                                                              \tag{1}
\]
with \(l_\epsilon=\lambda+o(1)\) and \(Q\) any homogeneous
quadratic, including zero, is impossible when \(F\) is a
nonzero homogeneous harmonic cubic on a real plane \(E\subset V\) containing \(\lambda\)
and perpendicular to \(w\). Here \(F\) depends only on the
orthogonal projection to \(E\). This includes \(q=0\) and
allows an entry of \(\lambda\) to be zero. In the notation of the
[binary calculation](A_STRICT_CONTACT_BINARY.md), put
\(b=\beta=\rho+q\). The hypotheses on the orders then amount
to \(p<\rho\), \(\gamma\le\rho\) and strict inequality
\(\gamma<\rho\) if \(q=0\).

## 1. A constraint on the orientations across a cut

Put \(t=b-\gamma>0,\ D=t+q\). For the numerator and denominator matrices
\(B,B^0\) of the [pinned calculation](A_STRICT_PINNED_CYCLES.md)
at scale \(b\), write \(p_{ij}=B_{ij}B_{ji}\),
\(T_{ijk}=B_{ij}B_{jk}B_{ki}\), and use a superscript zero
for reference values. Let \(u_{ij}\) be the reference off-diagonal
order in its symmetric gauge. Call \(i,j\) low if \(2u_{ij}<D\).
Equivalently
\[
                  \nu(s_i/s_j-1)>(b+\gamma-q)/2 .
\]
These pairs form disjoint cliques, including singleton classes.
All other pairs are called crossing.

Let \(\Gamma=\operatorname{res}(\epsilon^{-\gamma}g(0))\ne0\).
The log of the scalar ratio in (1) has linear part of order
at least \(t\), quadratic part of order at least \(D\), and
cubic part
\[
       \epsilon^D\Gamma^{-1}F(X)+o(\epsilon^D).
\]
Every higher part has order strictly greater than \(D\),
since \(2t\ge D\) and \(3t>D\). This log is the difference
of the two log determinants. The mixed derivative gives
\(\nu(p_{ij}-p^0_{ij})\ge D\), strictly above \(D\) when
\(q=0\) and \(Q=0\). In particular crossing pairs have cost at
least \(D\) in either matrix and all pair costs are positive.

Here are the cycle consequences we need. They use the
[large-scalar comparison and its order-zero variant](A_STRICT_CONTACT_CYCLE_FACTOR.md)
with \(C=b,\alpha=q\). For \(q>0\) a spatially constant change
in the gradient does not affect those comparisons. More explicitly,
after using \(\epsilon^q\) as order unit we have \(t/q\ge1\)
and \((b-p)/q>1\), so the loop and pair bounds, triangle
sums and repeated derivatives meet §§4–5 of the pinned proof.
The same estimates in the original order variable are those
of the order-zero variant when \(q=0\).
Each directed triangle agrees with its reference modulo order
\(D\). On a triple meeting different cliques the reference
triangle costs strictly more than \(D\), since at least two
edges cross and the other has strictly positive reference
order. Each actual orientation costs at least \(D\) and at
most one attains it. Indeed the product of opposite triangles
is the product of the three pairs, of cost strictly above
\(2D\).

Every actual four-cycle meeting different cliques costs
strictly more than \(D\). Its reference does by the same
crossing count. With a low chord the individual comparison
is strict. Without a low chord there is at most one such
cycle of cost at most \(D\) on that support, and all have
cost at least \(D\). Its squarefree term at order \(D\)
would contradict the missing quartic in (1).

It follows that a crossing pair \(i,j\) occurs in only one
orientation among the triangles of cost \(D\), if it occurs
at all. In fact triangles \(i\to j\to k\to i\) and
\(j\to i\to l\to j\) with \(k=l\) are opposite triangles.
For \(k\ne l\), remove the pair \(i,j\). What remains is a
crossing four-cycle of cost at most \(D\), again impossible.

Write \(C_{ijk}=\partial_i\partial_j\partial_k F\).
For crossing \(i,j\), the cubic log derivatives give
\[
 \begin{split}
 \Gamma^{-1} C_{iij}
    &=-\sum_{k\ne i,j}\operatorname{res}(\epsilon^{-D}T_{ijk}),\\
 \Gamma^{-1} C_{ijj}
    &=-\sum_{k\ne i,j}\operatorname{res}(\epsilon^{-D}T_{jik}),\\
 \Gamma^{-1} C_{ijk}
    &=\operatorname{res}(\epsilon^{-D}(T_{ijk}+T_{ikj}))
                       \quad(k\ne i,j).
 \end{split}                                                   \tag{2}
\]
The repeated formulas follow by differentiating the mixed
log derivative \(-p_{ij}\) and using (3) of the pinned
calculation. The loop terms times a crossing pair have order
strictly above \(D\). Equivalently the coefficient of
\(X_i^2 X_j\) in the directed polynomial \(Z_{(i,j,k)}\)
is \(-1/2\), and the reverse coefficient is zero.

Consequently at least one of \(C_{iij}, C_{ijj}\) vanishes.
When \(C_{iij}\ne0\) we mark the direction \(i\to j\).
Every nonzero \(C_{ijk}\) on three distinct vertices meeting
different cliques requires an oriented triangle respecting
all such directions on its crossing pairs. In particular
two arrows both entering or both leaving a vertex are
forbidden on such a triple. This uses no orientation rule
for pairs within a clique.

## 2. Projected directions in the plane

Choose a real orthonormal basis \(u,v\) of \(E\). Harmonicity
in two dimensions lets us write
\[
 z_i=\eta(u_i+\mathrm i v_i),\qquad
 C_{ijk}=\operatorname{Im}(z_i z_j z_k)
\]
for a common nonzero complex scalar \(\eta\), absorbing the
cubic normalization into a cube root. This follows directly
by writing the two harmonic cubics as the real and imaginary
parts of a complex cube. Put \(S=\{i:z_i\ne0\}\).
Since \(\lambda\in E\) has distinct entries, \(|S|\ge n-1\).
The \(z_i\) span a real plane and
\[
              \sum_i z_i=0,\qquad \sum_i w_i z_i=0 .          \tag{3}
\]

For \(i\in S\), write \(\theta_i\) for the real line of \(z_i\)
in additive angle notation modulo \(\pi\). Over a real closed
coefficient field this denotes the class in the multiplicative
group of nonzero complex numbers modulo nonzero real scalars,
written additively. All operations below are group identities.
In particular \(C_{ijk}=0\) on \(S\) precisely when
\(\theta_i+\theta_j+\theta_k=0\). Set \(f(x)=-2x\).
Call \(x\) fixed when \(f(x)=x\), equivalently \(3x=0\).
A nonfixed direction has \(C_{iii}\ne0\).

On a crossing pair with different directions exactly one
of the two mixed derivatives in (2) vanishes. They cannot
both vanish since their angle conditions differ by
\(\theta_i-\theta_j\). Hence
\[
                   i\to j
         \quad\Longleftrightarrow\quad \theta_i=f(\theta_j)
              \quad(\theta_i\ne\theta_j).                     \tag{4}
\]
A crossing pair with equal directions requires that common
direction to be fixed, by the missing mixed derivative.

Two useful constraints hold for every \(j\in S\), considering
only arrows that cross the clique of \(j\).

* There is at most one incoming vertex. For two incoming
  vertices the angle sum of the three is \(-3\theta_j\),
  nonzero since an incoming arrow requires \(\theta_j\)
  nonfixed. This contradicts (2).
* All outgoing vertices have one common direction. For
  \(j\to k,j\to l\) the angle sum is
  \(\theta_l-\theta_k\), so different directions again
  contradict (2).

We show that if \(S\) meets more than one clique then it
meets exactly two, and their sizes **inside \(S\)** are
\(1,|S|-1\) or \(2,2\). Their growth orders must agree.

Choose a crossing pair of different directions, possible
since otherwise all directions in \(S\) are equal.
Write \(i\to j\), with cliques \(I,J\) respectively, and put
\[
       x=\theta_i,\quad y=\theta_j,\quad x=f(y),\quad x\ne y.
\]
Thus \(y\) is nonfixed. Every other vertex outside \(J\)
is an outgoing neighbor of \(j\), of one direction \(z\)
with \(f(z)=y\). If present, \(z\) is distinct from \(x,y\)
since \(f^2(y)=y\) would imply \(3y=0\).
Outside \(I\) the only possibilities are direction \(y\)
and direction \(\tau=f(x)\). When \(x\) is nonfixed, at most
one vertex of direction \(\tau\) occurs outside \(I\).
For fixed \(x\), \(\tau=x\) accounts for possible parallel
crossing pairs. In both cases \(\tau\ne y\).

A vertex \(k\) outside \(I\cup J\) would require \(z=\tau\),
with \(x\) nonfixed. It is unique by the incoming bound at
\(i\). There can be no more vertices in \(I\), since they
would be parallel to \(k\) across a cut in nonfixed direction
\(z\). In \(J\) no further vertex of direction \(\tau\) is
possible for the same reason, and every vertex of direction
\(y\) would enter \(k\). This gives only three vertices
in \(S\), impossible.

Thus \(S\cap I\) consists of \(i\) and possibly vertices
of direction \(z\), while \(S\cap J\) consists of vertices
of directions \(y,\tau\), including \(j\). If \(I\) has a
second vertex on \(S\), every vertex of direction \(y\)
in \(J\) enters it. Hence \(j\) is the only such vertex.
If \(J\) also has a second vertex on \(S\), its direction
must be \(\tau\). The case \(\tau=x\) is impossible since a
fixed direction \(x\) can only cross a different direction
that maps to \(x\), whereas \(f(z)=y\ne x\).
Thus \(x\) is nonfixed and this second vertex is unique.
Across the cut \(z\) and \(\tau\) cannot agree since \(z\) is
nonfixed. The arrow must go from \(z\) to \(\tau\) because
\(f(z)\ne\tau\). The incoming bound then leaves just one
vertex of direction \(z\), proving the size assertion.

In particular the sum of \(z_i\) over \(S\cap I\) is
nonzero. It has one contribution of direction \(x\) and
all other contributions, if any, have direction \(z\ne x\).
The growth is constant on each clique, so (3) forces the
two growth values to coincide. Since \(w\in V\) is nonzero,
there is now exactly one index \(h\notin S\), and its growth
differs from the common growth on \(S\). In particular
\(\lambda_h=0\).

In the singleton case the large clique has \(n-2\) vertices.
It contains a nonfixed direction, either \(y\) when \(I\)
is the singleton or \(z\) when \(J\) is. In the \(2,2\)
case \(n=5\) and the clique of \(j\) contains the nonfixed
direction \(y\). We will exclude both by the same coefficient
bound.

## 3. A bound from a single moving letter

For any letter \(i\) put
\[
 m_i=\#\{j:\nu(s_j/s_i-1)>0\},
\]
including \(j=i\) with order \(+\infty\). Choose \(d>0\)
strictly below every finite positive pin order and below
\((2b-q)/3\). At displacement \(\epsilon^d X e_i\), normalize
each univariate series by **its own** smallest coefficient
order and take its residue. For the scalar \(g\), denote
the resulting polynomial by \(P_i\).

**Lemma.** One has \(\deg P_i\le n-m_i\). If some letter
has growth different from \(i\), then
\[
                       \deg P_i\le n-m_i-1.                  \tag{5}
\]

To prove this, a finite nonzero sum of exponentials
\(\sum a_j\exp(\epsilon^d M_j X)\) on distinct constant
frequencies has a polynomial residue after this normalization.
In fact let \(M_*\) be the minimum order among the amplitudes
and \(l\) the number attaining it. By Vandermonde, some moment
of order \(k\le l-1\) has order \(M_*\). Its Taylor coefficient
has order \(M_*+kd\), strictly below all later coefficients.
Thus the residue has degree at most \(l-1\). This gives existence
for \(g\) by finiteness of the character after combining equal
frequencies.

Apply the same observation to the Weyl numerator in letter \(i\).
Its \(n\) amplitudes are the cofactor multiples of \(s_i^{M_j}\)
with shifted exponents \(M_j\). Use integral exponents by a
common shift, taking out any resulting monomial. If some other
letter \(h\) has different growth, column repetition gives
\[
                      \sum_j a_j(s_h/s_i)^{M_j}=0.
\]
For \(\nu(s_h/s_i)>0\) the amplitude on the smallest exponent
cannot have minimum order, since its term would then have
strictly smallest order. For negative order the same holds on
the largest exponent. Thus the numerator residue has degree at
most \(n-2\) in this case and at most \(n-1\) in general.

The denominator residue has degree exactly \(m_i-1\).
Each other letter in the same limiting cluster contributes
one linear factor via \(s_i\exp(\epsilon^d X)-s_j\), as
the mutual pin order exceeds \(d\). Every other factor
has constant nonzero leading term after normalization.
Any monomial removed from the numerator or denominator
also has constant residue. Minimum orders add under products
because the nonzero initial polynomials multiply. The actual
character identity now gives (5) and the first bound.

If \(C_{iii}\ne0\), (1) forces the univariate coefficient
orders at this smaller scale to satisfy
\[
\begin{array}{c|cccc}
 \text{degree}&0&1&2&3\\\hline
 \text{order}&\gamma&\ge d&\ge 2d-b+q&3d-2b+q .
\end{array}
\]
The cubic precedes all three lower terms because \(d<(2b-q)/3\).
Even if a higher term occurs earlier, \(\deg P_i\ge3\).
In the singleton case of §2 take a nonfixed vertex in the
large clique. Then \(m_i\ge n-2\), impossible already by the
first bound. In the case \(2,2\) use the nonfixed
vertex \(j\) of §2. Here \(n=5\), \(m_j\ge2\)
and the outside \(h\) has different growth, so (5) gives
\(\deg P_j\le2\), again impossible.

It remains to treat \(S\) contained in one clique. All
vertices there have the same growth and unit ratios tending
to one. Since \(w\ne0\), necessarily \(S\) consists of
\(n-1\) vertices and the single omitted vertex has different
growth. The initial face character is a monomial times a
character on the \(n-1\) equal letters, nonzero by the
dimension formula. Hence its value realizes the minimum
order among the character's weight terms, and every log
Taylor coefficient of \(g\) has order at least \(\gamma\).
This contradicts order \(q-2b\) of a nonzero cubic coefficient
in the original coordinates, as required by (1). This completes
the proof.

## Exact controls and scope

Run the [independent checks](tools/check_a_strict_alternate_binary.py)
with

    python -B tools/check_a_strict_alternate_binary.py

The checker expands a directed triangle determinant through degree
three to verify the repeated derivatives in (2). For projective
angles in multiples of \(\pi/180\) it enumerates the mixed
derivative and triangle rules directly, fixing the initial
nonparallel crossing arrow. Six assignments admit a third
clique on three slots and none admits a fourth slot with it.
Twelve admit the pattern \(2,2\) on two cliques and none
extends that pattern with a fifth slot.

It separately computes 64 moving alternants and denominators
with a fifth, sixth or seventh letter at an extreme. There
are 52 constant, ten linear and two quadratic scalar residues.
The quadratic bound in (5) for the \(2,2\) case is attained
by the staircase. This verifies the need to exclude a **cubic**
in that use. These controls are finite. The cut argument and
the one-letter estimate above prove the uniform exclusion.

The theorem leaves open the smaller scalar ranges
\(\gamma\ge b\) or \(b-\gamma<q\), as well as a general
harmonic cubic on a projection space of dimension above two.
Its use requires the full scalar comparison (1).
