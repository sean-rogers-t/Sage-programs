# Three outsider letters at the pin scale

This project deduction uses the three Taylor degrees of
the [earlier pin test](A_STRICT_ALTERNATE_CHORDS.md), §4.
Work in that real chart with \(a<C,\ 0<q_0\le p\),
\(c=1,\ j=0,\ \lambda\cdot w=0\). In this note all
entries \(\lambda_i\) are **nonzero**, hence pairwise
distinct by strictness. An outsider is a letter in a
singleton maximal pin cluster. Thus its ratio to every
other letter differs from one to order strictly less
than \(p\).

Let \(\Gamma=\operatorname{res}\epsilon^{-q_0}g(0)\ne0\)
and \(h\) be the quadratic coefficient in (3) of that test.

**Theorem.** Suppose \(q_0=p,\ h\Gamma\ne1\).
Then there are at most **two** outsider letters.

The equality \(q_0=p\) allows the constant and linear
terms of the scalar to have the same order at the pin.
We use the real orientation products of the actual
alternant. Terminal tests below also apply when \(q_0<p\).

## 1. The three jets and the drift

Write \(L=\lambda\cdot X,\ S=\lambda\cdot\lambda\).
Let \(d\) and \(D\) be the gradient and Hessian at zero
of the log of the reduced denominator ratio at scale \(p\).
In particular \(d_i=0\) on outsiders, and \(D_{ij}>0\)
for distinct letters in one maximal pin cluster,
zero for letters in different clusters, with row sums zero.
Put \(c_0=d\cdot\lambda,\ V_0=-\lambda^tD\lambda>0\).
The order statement of the earlier test gives
\[
  \epsilon^{-p}\big(g(\epsilon^p X)-g(0)\big)
     =L+\tfrac12 h L^2+\tfrac12 L^2(b\cdot X)+o(1)
                                 \quad\text{through degree three}.
\]
At scale \(p\), the value and first derivative at zero of
the radial Weyl equation give
\[
       h=-2c_0/S,\qquad
       S b+2(\lambda\cdot b)\lambda=-2D\lambda-2h c_0\lambda,
\]
since the drift has the factor two relative to \(d\)
and the scalar eigenvalue disappears in both orders.
Thus
\[
       b=-2D\lambda/S+\beta_0\lambda,\qquad
                  \beta_0=\frac{4(c_0^2-V_0)}{3S^2}.
                \tag{1}
\]
No assumption on higher Taylor degrees is needed here.

Put \(u=\epsilon^p/g(0),\ u_0=\operatorname{res}u\),
\(k=u_0-h\). The log of the scalar ratio, divided by \(u\),
has linear, quadratic and cubic terms reducing to
\[
        L,\qquad -\tfrac12 k L^2,\qquad
                   \tfrac12 L^2\sum_i m_i\lambda_i X_i ,
       \quad m_i=\beta-\frac{2(D\lambda)_i}{S\lambda_i},
       \quad \beta=\beta_0-u_0 h+\tfrac23 u_0^2 .
               \tag{2}
\]
On outsiders \(m_i=\beta\). Call any index with
\(m_i\ne\beta\) exceptional just in this note.
At least one such index exists by \(V_0>0\).

## 2. Triangles and a real cubic root

Use the centered numerator matrix \(B\) at scale \(p\)
of the [pinned calculation](A_STRICT_PINNED_CYCLES.md)
and its denominator counterpart \(B^0\).
Write \(P_{ij}=B_{ij}B_{ji}\) and
\(T_{ijk}=B_{ij}B_{jk}B_{ki}\) for distinct indices.
Use superscript zero on their reference versions.
By the first three squarefree log coefficients,
\[
 \begin{split}
    B_{ii}-B^0_{ii}&=u(\lambda_i+o(1)),\\
    P_{ij}-P^0_{ij}&=u\lambda_i\lambda_j(k+o(1)),\\
    T_{ijk}+T_{ikj}&=u\lambda_i\lambda_j\lambda_k
                                     (m_i+m_j+m_k+o(1)).
 \end{split}                                                \tag{3}
\]
The reference opposite triangle sum is zero.

Assume the hypotheses of the theorem, so \(u_0 k\ne0\).
For each pair in different pin clusters,
\(P_{ij}\) reduces to \(u_0 k\lambda_i\lambda_j\).
On a triple in three distinct clusters the two oriented
products are units, by (3) and their product.
For such triples write
\[
                 y_{ijk}=\operatorname{res}
                         T_{ijk}/(u\lambda_i\lambda_j\lambda_k).
\]
Then
\[
     y_{ijk}+y_{ikj}=m_i+m_j+m_k,\qquad
                   y_{ijk}y_{ikj}=R:=u_0 k^3\ne0 .
\]
On four vertices in four different clusters there is also
the multiplicative identity
\[
                   y_{aij} y_{ajk} y_{aki}=R y_{ijk}.        \tag{4}
\]
This follows simply by pairing the opposite arrows incident
to \(a\) in the three triangle products. The calculations
are real since fractional column powers cancel around each
cycle, leaving integer frequency differences.

Suppose \(i,j,k\) are three outsiders and \(a\) is exceptional.
In (4) each factor on the left is a root of the same
quadratic with sum \(m_a+2\beta\) and product \(R\).
They must all be identical. Otherwise two factors multiply
to \(R\), and the third equals \(y_{ijk}\), whose
corresponding root sum is \(3\beta\), impossible.
Writing \(Y=y_{ijk}\), each of these three factors
therefore equals the unique real cube root \(x\) of
\(RY\), the same for every exceptional \(a\).
In particular \(m_a\) is the same on all exceptional
indices. Moreover
\[
                    x/Y\ne1,-1 .
\]
Indeed \(x=Y\) would give identical root sums. If \(x=-Y\),
then \(R=-Y^2\), so both sums would be zero, also impossible.

## 3. No further index with \(m_b=\beta\)

Suppose \(b\notin\{i,j,k\}\) has \(m_b=\beta\).
The three roots \(y_{bij},y_{bjk},y_{bki}\) are each
\(Y\) or \(R/Y\), with product \(RY\) by (4).
We have \(Y^2\ne R\), since otherwise \(x=Y\), and
\(Y^2\ne-R\) since otherwise \(x=-Y\). Consequently two
of these roots equal \(Y\) and one equals \(R/Y\).
For clarity, if the number equal to \(Y\) is \(s\),
the equation is \((Y^2/R)^{s-2}=1\); the exclusions
and reality leave \(s=2\).

Fix an exceptional \(a\). For \(l=i,j,k\) put
\(r_l=B_{al}/B_{bl}\). No zero denominator occurs by
the cross-cluster pair products. The ratios
\(r_i/r_j,r_j/r_k,r_k/r_i\) are units whose residues
are respectively
\[
                       x/y_{bij},\quad x/y_{bjk},\quad x/y_{bki}.
\]
This follows by taking the corresponding ratios of
triangle products and cancelling the reverse entries
with \(P_{al}/P_{bl}\). Thus all three \(r_l\) have the
same order and distinct leading coefficients. Indeed two
successive ratios have residue \(x/Y\ne1,-1\), and their
product is not one. Gauge the rows and columns at \(a,b\)
diagonally to make the \(r_l\) units.

The pair \(a,b\) need not be in different clusters.
Still, the sum \(T_{abl}+T_{bal}\) is bounded for each
\(l=i,j,k\), and
\[
            T_{abl}+T_{bal}
               = B_{ab}P_{al}/r_l+B_{ba}P_{bl} r_l .
\]
Two of these equations have a unit determinant, by
distinctness of the three real residues and hence the
existence of two distinct squares. Thus \(B_{ab},B_{ba}\)
are integral in this gauge. Dividing by
\(u\lambda_a\lambda_b\lambda_l\) and taking residues gives
\[
             m_a+2\beta =
              \frac{k\,\overline B_{ab}}{\lambda_b\overline r_l}
               +\frac{k\,\overline B_{ba}}{\lambda_a}\overline r_l .
\]
The three distinct values of \(\overline r_l\) force this
quadratic identity to be identically zero, including
\(m_a+2\beta=0\). But \(x+R/x=0\) would give \(x=-Y\)
by \(x^3=RY\). This contradiction leaves only exceptional
indices outside \(i,j,k\).

## 4. Repeated derivatives on the three outsiders

The repeated derivative identity (3) of the pinned
calculation is
\[
             \partial_i P_{ij}
                  =(B_{jj}-B_{ii})P_{ij}
                           +\sum_{l\ne i,j}T_{ijl}.
\]
For two outsiders the analogous reference derivative
has zero residue by the root-product formula.
The actual derivative divided by \(u\lambda_i\lambda_j\)
reduces to \(-3\beta\lambda_i\) by (2).
Therefore
\[
       -3\beta\lambda_i=
            u_0 k(\lambda_j-\lambda_i)
               +Y\lambda_k+x\!\!\sum_{a\notin\{i,j,k\}}\lambda_a .
\]
The two cyclic rotations hold as well. Hence the linear
combination of \((\lambda_i,\lambda_j,\lambda_k)\) with
coefficients \(3\beta-u_0 k,\ u_0 k,\ Y\) is unchanged
by cyclic rotation. These three coefficients must agree.
Indeed the rotations of the nonconstant real triple after
subtracting its mean span the real plane of sum zero.
This gives \(3\beta=2Y\), whence \(Y^2=R\) by its
quadratic equation, already excluded. This proves the theorem.

## 5. A scalar of order strictly below the pin order

**Theorem.** Suppose \(q_0<p,\ h\ne0\) and every pair
meeting an outsider satisfies
\[
                         \nu(s_i/s_j-1)<(p+q_0)/2 .
                 \tag{5}
\]
Then there are at most two outsiders. In particular a
single maximal pin pair in rank at least four requires
a further pair of pin order at least \((p+q_0)/2\).

Put \(r_0=p-q_0=\nu u>0\). For pairs meeting an outsider
the reference pair and its single spatial derivative at
scale \(p\) are both \(o(u)\) by (5) and the root-product
formula. Thus \(P_{ij}=u\lambda_i\lambda_j(k+o(1))\) on
these pairs, where \(k=-h\ne0\).
For every triple with at least two outsiders keep the full
series
\[
               Y_{ijk}=T_{ijk}/(u\lambda_i\lambda_j\lambda_k).
\]
The two orientations have sum \(m_i+m_j+m_k+o(1)\)
and product \(\mathcal R(1+o(1))\) with
\(\mathcal R=u k^3\) of order \(r_0\).
The multiplicative formula (4) holds for \(Y\) with
right hand side \(\mathcal R(1+o(1))Y_{ijk}\)
whenever \(i,j,k\) are outsiders and \(a\) any other letter.
In particular every such normalized triple term is integral.

Take three outsiders \(i,j,k\) and an exceptional \(a\).
If \(m_a+2\beta\ne0\), every term on the left of the
multiplicative formula has order either zero or \(r_0\),
according as its leading term is \(m_a+2\beta\) or
\(\mathcal R/(m_a+2\beta)\). Then
\(\nu Y_{ijk}\) is a multiple of \(r_0\), hence zero or
\(r_0\). This already requires \(3\beta\ne0\), so choose
the orientation with \(Y_{ijk}\) a unit. Exactly one factor
on the left has order \(r_0\). Taking leading terms gives
\(3\beta=m_a+2\beta\), a contradiction. Thus **every**
exceptional index has \(m_a=-2\beta\), and \(\beta\ne0\)
since exceptional indices exist. For every outsider pair
each \(Y_{aij}\) with \(a\) exceptional has order strictly
between zero and \(r_0\).

No index \(b\) inside a nonsingleton pin cluster can have
\(m_b=\beta\). Indeed that cluster contains an exceptional
\(a\), since the pin Laplacian \(D\) cannot kill the vector
of distinct entries on a nonsingleton cluster. For each
outsider \(l\) take \(r_l=B_{al}/B_{bl}\).
As in §3,
\[
             r_i/r_j=(1+o(1))Y_{aij}/Y_{bij}
\]
for every outsider pair. The denominator has order zero
or \(r_0\), so the \(r_l\) have pairwise different orders.
On the other hand the triangle sum for \(a,b,l\) gives
\[
             B_{ab}\frac{P_{al}}{u r_l}
               +B_{ba}\frac{P_{bl}r_l}{u}=O(1).
\]
The two terms have product of order zero, since \(P_{ab}\)
is a unit by the maximal pin. Hence both have order zero,
requiring \(\nu r_l=\nu B_{ab}\) for every \(l\), impossible.

Thus every non-outsider is exceptional. Fix an outsider
\(i\) and order the others by the rule \(j\prec k\)
if \(Y_{ijk}\) is a unit. This is a tournament, and
transitive. Indeed \(j\prec k\prec l\) together with
\(l\prec j\) would contradict (4) in orders, since the
three factors would be units. Choose \(j\) last in this
order. Then every triple \(Y_{ijl}\) has positive order,
whether \(l\) is exceptional or an outsider. The repeated
derivative equation of §4, divided by \(u\lambda_i\lambda_j\),
now gives \(-3\beta\lambda_i=0\). Here the diagonal
difference reduces to zero on outsiders, and the reference
derivative is \(o(u)\). This contradiction proves the theorem.

For the single-pair assertion the two endpoints are distinct
in \(\lambda\), so the formula for \(h\) makes it nonzero.
Every other pair meets an outsider and there are \(n-2\ge3\)
outsiders, proving the assertion.
