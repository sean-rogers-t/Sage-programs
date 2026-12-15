# The isolated omitted coordinate and a translated Euler identity

These are local project deductions after the
[weighted derivative theorem](A_STRICT_DEFORM_PIN.md).
Work with a strictly dominant type \(A_{n-1}\) marked
weight \(\lambda\), \(n\ge7\), in the real effective-torus
comparison of trace-normalized gradients. Keep all hypotheses
of that theorem. Suppose \(\lambda_o=0\) and the other
entries \(\lambda_i\), called active, have one growth
\(w_i=w_A\), different from \(w_o\). Write \(A\) for the
marked height. The letter \(o\) is in a singleton pin cluster.

**Theorem.** If \(q_0=p\) and
\(\Gamma=\overline{\epsilon^{-p}g(0)}\), the quadratic
coefficient \(h\) of the [pin jet](A_STRICT_ALTERNATE_CHORDS.md)
cannot satisfy
\[
                      h\Gamma=\frac A{A-p}.                    \tag{1}
\]
In particular the equality alternative at \(C\le2(C-p)\)
with \(q_0=p\) is excluded. Indeed its scalar
\(\tau\) is \(h\|\lambda\|^2\) at order \(a=C-p\).
Neither \(q_0<p\) nor \(C>2(C-p)\) without (1)
is excluded by this theorem.

## 1. Pin coordinates on the active letters

Use \(u=1/\Gamma\), \(k=u-h\), and put
\[
          v=-(A-p)/p<0,\qquad k=u/v,\quad c=uk=u^2/v<0
\]
by (1). There are at least two distinct maximal pin
clusters among the active entries. If there were only one,
their leading ratios would all be one. The exposed face
consists of an isolated letter and an active block. Its
leading character is nonzero by the dimension of the
active block representation. The leading gradient, also
nonzero since its pairing with the growth vector is the
positive exposing height times this value, is parallel to
\(w\) by invariance under every active permutation. This
cannot give \(\lambda\).

Call a singleton maximal pin cluster among the active letters
an active outsider. There are at most two active outsiders.
Here we use §§1–4 of the
[triangle test](A_STRICT_ALTERNATE_TRIANGLES.md) on active
vertices. To check that the omission causes no change,
write \(\mathcal B\) for the full numerator matrix at scale
\(p\), and \(\mathcal B^0\) for the denominator as in the
[weighted calculation](A_STRICT_DEFORM_PIN.md).
The log jet of their determinant ratio is, through degree three,
\[
         uL-\frac{u k}{2}L^2+\frac u2 L^2 m\cdot X,\qquad
         L=\lambda\cdot X ,
\]
in residue, with \(m_o=0\). Indeed the scalar cubic vector
\(b\) is a linear combination of \(\lambda,D_0\lambda\) by
(5) there, and both vanish at \(o\).
All loops, pair products and oriented triangle products
are integral. For triangles this follows from their sums
and products, by the log jet and the identity equating
the product of both orientations to the three pairs.
A pair meeting \(o\) has zero residue, and both orientations
of a triangle through \(o\) have zero residue by the same
sum and product argument. Thus on active slots the
normalized triangle and pair equations apply unchanged,
with the same exceptional entries and with \(u k\ne0\).
The repeated-derivative sums lose only the term through
\(o\), of zero residue, and the active \(\lambda_i\)
sum to zero. This proves the asserted extension.

Write \(W_\epsilon=-\operatorname{diag}(\dot{\log s_i})\),
with entries \(w_{\epsilon,i}\), taking sum-zero logarithmic
derivatives. We now prove that
\[
            w_{\epsilon,i}=w_A+O(\epsilon^p)
                       \quad\text{on all active slots}       \tag{2}
\]
after subtracting a common higher-order shift, allowed
since only differences matter. Suppose \(0<r<p\) is
the first order at which active entries differ, after
subtracting their common earlier coefficients. Write
\(U_i\) for their order-\(r\) coefficients. The scalar
identity
\[
            G(0)\cdot w_\epsilon=(A-\dot{\ })g(0)
\]
gives \(\sum\lambda_i U_i=0\), since the target error has
order at least one and \(p<1\).

Apply (1)–(5) of the weighted calculation with the matrix
\[
    \epsilon^{-r}(W_\epsilon-w_{\epsilon,o}I)
                         (W_\epsilon-w_A I),
\]
where the earlier common coefficients are included in the
second shift, or equivalently taken out of \(W_\epsilon\).
The derivative estimate still has positive order \(p-r\)
because this is a scalar linear combination of \(I,W_\epsilon,
W_\epsilon^2\) divided by \(\epsilon^r\), and \(u\) is a unit.
The residue entries are proportional to \(U_i\) on active
slots and vanish at \(o\). They are constant per pin cluster
because \(r<p\). Thus (6) and the cluster sign argument
there force \(U_i\) to equal its \(\lambda^2\)-weighted mean
on each nonsingleton pin cluster. Indeed that cluster has
\(D_0\lambda\ne0\) on at least one index. Subtract this mean.
The remaining vector is supported on at most two active
outsiders and is perpendicular to both \((\lambda_i)\)
and \((\lambda_i^2)\). Distinct nonzero entries make
these two equations independent on two slots. This proves
(2).

On active entries choose the common shift \(\kappa_\epsilon\)
in (2) and set
\[
  Z=\operatorname{diag}(z_{\epsilon,i}),\quad
  z_{\epsilon,i}=-(w_{\epsilon,i}-\kappa_\epsilon)/(p\epsilon^p),
            \qquad z_i=\overline{z_{\epsilon,i}} .
\]
Within a pin cluster \(z_i-z_j\) is the leading coefficient
of \(\epsilon^{-p}\log(s_i/s_j)\) and is nonzero for
\(i\ne j\). Thus \(D_{0,ij}=1/(z_i-z_j)^2\) there.
The scalar radial identity gives
\[
                       \lambda\cdot z=v/u.                  \tag{3}
\]

## 2. A rank-one correction to homogeneity

Let \(B\) be the active principal submatrix of \(\mathcal B\).
No boundedness of \(B\) is assumed, only the cycle products
through length three. Put \(Q=B Z\). Taking the active
block in the radial identity
\(\mathcal B^2W_\epsilon-\mathcal B W_\epsilon\mathcal B
=\epsilon^p(p\mathcal B-\dot{\mathcal B})\) gives exactly
\[
    [Q,B]=B-\dot B/p+M,\qquad
    M_{ij}=\frac{w_{\epsilon,o}-w_{\epsilon,j}}{p\epsilon^p}
                       \mathcal B_{io}\mathcal B_{oj}.
    \tag{4}
\]
The matrix \(M\) has rank at most one.
Its diagonal is integral by (4), since diagonal entries
of \([Q,B]\) use only pairs. Every \(M_{ij}B_{ji}\)
is integral as well, by multiplying that identity by
\(B_{ji}\). Indeed commutator terms use at most triangles,
and \((\dot B_{ij})B_{ji}\) has order at least that of
\(B_{ij}B_{ji}\).

Write \(C_{ij}=\overline{M_{ij}B_{ji}}\). We have
\[
                           \sum_i C_{ij}=0 .                \tag{5}
\]
In fact the \(j,o\) entry of the full radial identity is
\[
   \sum_i B_{ji}\mathcal B_{io}(w_{\epsilon,o}-w_{\epsilon,i})
       =\epsilon^p(p\mathcal B_{jo}-\dot{\mathcal B}_{jo})
\]
where the sum is over active slots. Multiply by
\(\mathcal B_{oj}/(p\epsilon^p)\). The right side has
positive order by the pair estimate through \(o\).
Changing \(w_{\epsilon,i}\) to \(w_{\epsilon,j}\)
on the left makes no difference in residue by (2)
and integrality of the individual products after division.

For \(F(X)=\det[\exp(X_i B)e_i]_i\) in the active variables
and \(\mathcal E=\sum_i(z_{\epsilon,i}+X_i)\partial_i\)
we compare \(\mathcal E\log F\) through degree two.
Set \(N=-\dot B/p+M\), \(X=\operatorname{diag}(X_i)\)
in matrix products. Acting by \(Q\) on every column and
using (4) gives
\[
 \operatorname{tr} Q-\mathcal E\log F
     =\sum_i X_i N_{ii}+
       \tfrac12\sum_i X_i^2 (NB+BN)_{ii}
                   -\sum_{i,j}X_i X_j B_{ij}N_{ji}
                        +O(\deg_X\ge3).
    \tag{6}
\]
Indeed \(Qe_i=z_{\epsilon,i} B e_i\), and
\([Q,\exp(X_iB)]\) equals
\(X_i B\exp(X_iB)+X_i N+X_i^2(NB+BN)/2+\cdots\).
The inverse column matrix begins with \(I-BX\).
This gives (6) by taking the trace.

All \(\dot B\) contributions on the right disappear in
residue. The quantities being differentiated are diagonal
entries, diagonals of \(B^2\), or pair products after the
two orientations are added. Each is integral so its radial
derivative has positive order. The first three log jets
of \(F\) in residue are exactly those of the full numerator
ratio at \(X_o=0\). Indeed the discrepancy from restricting
the generator occurs only in closed walks through \(o\),
of length at most three, with costs strictly positive
by §1. The same observations apply to the reference.
For it the reduced ratio on active slots is
\[
              \prod_{i<j\ \mathrm{in\ one\ pin\ cluster}}
                          \frac{z_i+X_i-z_j-X_j}{z_i-z_j}
\]
by the Vandermonde formula. Its logarithmic Euler
derivative is constant. Therefore nonconstant terms of the
left side of (6) in residue are just the negatives of
those of \(\overline{\mathcal E}\log S_0\), with
\[
           S_0=1+uL+\tfrac12 u h L^2+
                         \tfrac12 u L^2 (b\cdot X)
                                \quad\text{through degree three}
\]
the reduced scalar jet.

By (3) and \(k=u/v\), the gradient at zero of
\(\overline{\mathcal E}\log S_0\) is
\(u(1-k\lambda\cdot z)\lambda=0\). Its Hessian there has
form \(H=\lambda t^t+t\lambda^t\) for a vector \(t\),
since the quadratic and cubic terms of the log jet are
multiples of \(L^2\). Comparing (6), using (5), gives
\[
     \overline{M_{ii}}=C_{ii}=0,\qquad
       H_{ij}=C_{ij}+C_{ji}\ (i\ne j),\qquad
       H_{ii}=-\sum_j C_{ij}.
    \tag{7}
\]

## 3. The directed graph forces \(H=0\)

Draw an arrow \(i\to j\) when \(C_{ij}\ne0\).
There is no opposite pair and no directed triangle.
Indeed in their products replace the two or three
\(M\) entries by the product of the corresponding diagonal
entries, using rank one. The remaining factor is an integral
pair or triangle. Thus the residue product is zero.
Furthermore
\[
    i\to j\to k\quad\Longrightarrow\quad
                     \overline{B_{ik}B_{ki}}=0.              \tag{8}
\]
Multiply the product for the two arrows by \(B_{ik}B_{ki}\).
It becomes
\(M_{jj}(M_{ik}B_{ki})B_{ji}B_{kj}B_{ik}\), of positive
order. The pair formula from the log jet is
\[
                  \overline{B_{ik}B_{ki}}
                         =c\lambda_i\lambda_k-D_{0,ik}.
\]
Since \(c<0\), the endpoints of every directed two-step
path are in one pin cluster with opposite signs of
\(\lambda\), and
\[
          |z_i-z_k|=1/\sqrt{|c\lambda_i\lambda_k|}.         \tag{9}
\]

Put \(t_i=\lambda_i t'_i\) on the active letters.
By (5) and (7) we have the following rules.

* Vertices \(i\ne j\) are adjacent precisely when
  \(t'_i+t'_j\ne0\). For \(i\to j\) the arrow weight is
  \(C_{ij}=\lambda_i\lambda_j(t'_i+t'_j)\).
* A vertex without successors has \(t'_i=0\).
  A vertex with predecessors has at least two, by (5).
* At a vertex with both predecessors and successors
  all its neighbors are in one cluster. Its predecessors
  all have one sign of \(\lambda\) and its successors
  the other, by (8).

First the graph is acyclic. In a shortest cycle the
clusters alternate between \(I,J\), possibly equal,
by (8). If equal, choose a vertex outside that cluster,
which exists by §1. It is nonadjacent to every vertex
of the cycle. Thus their \(t'_i\) are identical, so
they must form a complete oriented graph since some
edge is present. Such a graph admitting a cycle has
a directed triangle by shortcutting a shortest cycle.
If \(I\ne J\), at least one cycle vertex has nonzero
\(t'_i\), say in \(I\). It and any other cycle vertex
in \(I\) have no neighbors in \(I\). As the cycle
has length at least four, there is such a second
vertex, necessarily of opposite nonzero \(t'\).
No third vertex in \(I\) could be nonadjacent to both.
But a cycle vertex in \(J\) needs at least two
predecessors and a different successor in \(I\).
This proves acyclicity.

Suppose now some \(t'_i\ne0\). A vertex with maximum
\(|t'_i|\) is a source, meaning it has no predecessors.
Indeed it has a successor, and if predecessors existed
their \(\lambda_j\)'s would have the same sign. The
equation \(\sum_{j\to i}\lambda_j(t'_i+t'_j)=0\)
would be impossible since every second factor has
the same strict sign as \(t'_i\).
All sources are nonadjacent and therefore there are
at most two, with opposite nonzero \(t'\) if two.
There are exactly two, since the first nonsource in
a topological ordering needs at least two predecessors.
Call them \(a,b\). Every other vertex has strictly
smaller \(|t'|\) by the maximum argument. Thus both
sources point to it.

If \(j\) has any successor, and is not a source,
each successor \(k\) must be in the cluster of \(a,b\)
and satisfy (9) relative to both. Over the whole graph
there are at most two such possible \(k\)'s, since
\[
        |z_k-z_a|/|z_k-z_b|=\sqrt{|\lambda_b/\lambda_a|}
\]
has at most two real solutions and the cluster coordinates
are distinct. Every vertex \(j\) outside these possibilities
and the two sources receives arrows just from \(a,b\).
Its column equation gives
\[
      (\lambda_a+\lambda_b)t'_j
                      =-(\lambda_a-\lambda_b)t'_a .
\]
The right side is nonzero. Thus all such \(j\) have the
same nonzero \(t'\), and there is at most one of them
since they cannot be adjacent. This accounts for at most
five vertices, contradicting \(n-1\ge6\). Hence \(H=0\).

## 4. A height contradiction

The first two derivatives at zero of
\(\overline{\mathcal E}\log S_0\) now vanish.
Its constant term is \(v\) by (3).
Consequently the second derivative of
\((\overline{\mathcal E}-v)S_0\) is zero. Explicitly
\[
  \big((2-v)h+b\cdot z\big)\lambda\lambda^t
             +(\lambda\cdot z)(\lambda b^t+b\lambda^t)=0.
\]
Thus \(b=\beta\lambda\) for
\(3\beta=(v-1)(v-2)u^2/v^2\). This includes the omitted
coordinate since \(b_o=0\).
Put \(S=\|\lambda\|^2,\ V=-\lambda^tD_0\lambda>0\) and
write \(d\) for the log gradient of the reduced denominator.
The ordinary radial Weyl equation at the pin scale gives
\[
                hS=-2d\cdot\lambda,\qquad
                      3\beta=h^2+2V/S^2.
\]
Indeed apply the unweighted Laplacian to both alternants
and divide by their values, giving a difference of constant
eigenvalues of order at least \(2p\). The constant and
linear terms of the scalar ratio equation give exactly these
identities. Hence \(V/S^2=(1-v)u^2/(2v^2)\).

Let \(M_*\) count all unordered pairs in maximal pin clusters.
The ratio product in §2 and Cauchy–Schwarz give
\[
   M_*\ \ge\ \frac{(d\cdot\lambda)^2}{V}
           =\frac{1-v}{2}=\frac A{2p}.
\]
The left side is at most \((n-2)(n-3)/2\) since the
omitted letter is isolated and at least two active clusters
occur. But \(p<1\) and strict dominance gives
\(A\ge n(n^2-1)/12>(n-2)(n-3)\) for \(n\ge7\).
This contradiction proves the theorem.

[Independent algebraic controls](tools/check_a_strict_deform_omitted.py)
can be run with

    python -B tools/check_a_strict_deform_omitted.py

The controls check the trace expansion, product and path
identities and height bounds. A bounded **diagonal gauge**
of the whole active matrix was initially tempting, but
the available low-cycle estimates alone need not bound a
four-cycle with two vanishing chord pairs. The proof
uses only loops, pairs and triangles, including when
an off-diagonal entry has a pole.
