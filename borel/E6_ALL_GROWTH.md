# How the number of Springer–Cayley inverses grows

## 1. A uniform estimate in every simple type

Fix a simple complex root system of rank \(r\), with weight lattice
\(P\), root lattice \(Q\) and Weyl group \(W\). For a nonzero
dominant integral \(\lambda\) write
\[
       n=\sum_i (1+\langle\lambda,\alpha_i^\vee\rangle),
       \qquad T=\operatorname{Hom}(P,\mathbb C^*).
\]
Let \(D\) denote logarithmic differentiation. Put
\[
        F_\lambda=D\chi_\lambda,\qquad
        G_\lambda=D\log\chi_\lambda
                         =D\chi_\lambda/\chi_\lambda.
\]
The first map uses a linear target change from the trace
normalization of the [Springer–Cayley construction](E6_ALL_CLASSIFICATION.md).
The second is a rational angular map, useful on faces. Both maps
are generically finite on \(T\). At the identity use the positive
second moment, vanishing mean and nonzero dimension.

**Theorem (project deduction).** There are positive constants \(c,C\)
depending only on the root system with
\[
        c n^r\ \le\ \deg F_\lambda,\ \deg G_\lambda\ \le\ C n^r.
                                                        \tag{1}
\]
In particular the constants are uniform up to and along every wall,
including sequences in which some labels stay fixed while the others
grow at different rates. The estimate holds on any intermediate torus
through which the map factors, with adjusted constants. All these
isogeny indices are bounded by \([P:Q]\). For the first map the
actual group and the simultaneous Weyl quotient have the same degree
as on the original torus.

The upper bound is immediate. The weights lie in a box of side
\(O(n)\) in a lattice basis, by the orbit polytope bound. Clearing
the monomial denominators in either fiber problem and applying
ordinary Bézout to the isolated points gives \(O(n^r)\). The issue
is the lower bound. This proof does not assume that a system with
character coefficients attains the Newton volume. It produces many
simple inverse points close to the compact torus.

## 2. A Fourier estimate for the Jacobians

Use fundamental-weight coordinates, so all differentiation
multipliers are integers. Put \(L=\lambda+\rho\),
\(\nu=L/n\), \(\delta=1/n\), and
\[
       N=\sum_{w\in W}\det(w)t^{wL},\quad
       \Delta=\sum_{w\in W}\det(w)t^{w\rho},\quad f=N/\Delta .
\]
Then \(f=\chi_\lambda\) by the
[Weyl character formula, Etingof §27.10](https://math.mit.edu/~etingof/lnlg.pdf#page=124).
Form the Laurent polynomial
\[
   R=\Delta N\det M\det M',\quad
   M=\Delta^3\delta^2 D^2 f,\qquad
   M'=\Delta^3\begin{pmatrix}
       f & \delta Df^t\\
       \delta Df & \delta^2 D^2 f
   \end{pmatrix}.
\]
Each block entry expands by the quotient rule with no remaining
denominator. The determinants control both scaled Jacobians,
since the bordered determinant before multiplication by
\(\Delta^3\) equals
\(f^{r+1}\det(\delta^2 D^2\log f)\).
On the compact torus \(S=(S^1)^r\) every factor is bounded
by a constant of the root system.

We claim that at least one Laurent coefficient of \(R\) has
modulus bounded below by a uniform positive constant as \(n\)
grows. Expand **before** combining like powers. There is a
fixed finite list of terms with frequency \(A_i L+b_i\)
and coefficient \(c_i(\nu,\delta)\) polynomial in the parameters.
Suppose the claim fails. Along a sequence with \(n\to\infty\)
keep fixed the partition of that list into equal frequencies,
and let \(\nu\to\nu_0\) in the closed unit simplex. Within
each part the coefficient sum at \((\nu_0,0)\) must vanish.
Also \(A_i\nu_0\) is constant within each part.

Pick one strictly dominant \(L_*\) from the sequence. Evaluate
the limiting coefficients with formal characters
\[
             t^{A_iL_*+b_i}\exp\langle A_i\nu_0,X\rangle .
\]
The sum would be identically zero. This evaluation respects
products. Equivalently in the limit every Weyl numerator term
gains the exponential with vector \(w\nu_0\) and a scaled
derivative multiplies by this vector. A scaled derivative on
a denominator term gives zero. Thus putting
\[
 B_v(t)=\sum_{w\nu_0=v}\det(w)t^{wL_*},\qquad
 U(X)=\sum_{v\in W\nu_0} B_v(t)e^{\langle v,X\rangle},
\]
the evaluated expression is a power of \(\Delta\) times
\[
 U(X)\,
 \det\!\left(\sum_v B_v(t)e^{\langle v,X\rangle}vv^t\right)
 \det\!\left(\sum_v B_v(t)e^{\langle v,X\rangle}
                  (1,v)(1,v)^t\right),                          \tag{2}
\]
where \((1,v)\) is a column. Every \(B_v\) is nonzero because
\(L_*\) is regular and the Laurent monomials are distinct.
Choose \(t\) avoiding all their zeros and the zeros of \(\Delta\).

The orbit \(W\nu_0\) spans and affinely spans the real weight
space, by irreducibility and the zero orbit average. Both
determinants in (2) are nonzero exponential polynomials.
Indeed take a linear functional giving distinct scores to
the orbit points, and restrict \(X\) to its ray. In each
Cauchy–Binet expansion the term of greatest exponential rate
is unique. Select the vectors in decreasing score order,
keeping a vector precisely when it raises the rank. The
position of each selected vector is at most the corresponding
position in every other basis listed in the same order, by
the ranks of prefixes. Another basis has strictly lower total
score. The coefficient of the chosen basis is a nonzero square
of a minor times a product of nonzero \(B_v\)'s. The largest
term of \(U\) is also unique. This contradicts the vanishing
of (2), proving the claim.

There is also a finite way to choose a coefficient bound in
this step, without estimating the rate of convergence of any
sequence. Enumerate the possible equality partitions. Use the
linear equalities and strict inequalities specifying a partition
in \(L\), splitting a vector inequality into coordinate sign
choices. Require \(L_i\ge1\). Discard empty cells. In the
\((\nu,\delta)\)-coordinates take the compact closure of each
remaining cell, with \(\sum\nu_i=1\), \(\nu_i\ge\delta\)
and \(\delta\ge0\). On its slice at \(\delta=0\) the squared
coefficient sums, summed over the parts, have no common zero
by the preceding proof. One can take any strictly dominant
rational \(L_*\) in the cell for that proof, clearing a common
denominator of its formal exponents. By compactness, sufficiently
small positive rational bounds on \(\delta\) and on the desired
sum of squares work simultaneously. These can be found, for
example, by subdivision of rational boxes, rejecting boxes
disjoint from the linear constraints and certifying the strict
polynomial inequality by interval bounds. Compactness guarantees
termination with sufficiently fine mesh and sufficiently small
trial bounds. This gives effectivity rather than a practical
numerical value.

## 3. From Fourier mass to separate inverse points

By orthogonality of Laurent monomials on \(S\), the normalized
integral of \(|R|^2\) is bounded below by a positive constant.
The uniform upper bounds from §2 now give a subset of \(S\)
of measure at least \(c_0>0\) where **all** four factors
\(\Delta,N,\det M,\det M'\) have modulus bounded below by
\(c_1>0\). Use such a point \(t\) as the center of the chart
\[
                  X\longmapsto t\exp(X/n).
\]
On a fixed sufficiently small complex ball in \(X\) the
numerator and denominator stay away from zero. Indeed their
exponents divided by \(n\) are uniformly bounded, there are
a bounded number of summands and their central coefficients
have modulus one. The two maps \(F_\lambda/n,G_\lambda/n\)
in these charts have bounded derivatives through order two.
Their Jacobian determinants at zero are uniformly separated
from zero by the definition of \(M,M'\).

Thus there are constants \(b,\epsilon>0\) independent of the
center and weight such that each map on \(\|X\|<\epsilon\)
has a regular inverse above the ball of radius \(b\) around
its central value. To see uniformity, multiply by the inverse
linearization at zero, whose norm is uniformly bounded by
the cofactor formula. On a sufficiently small fixed ball
the new derivative differs from the identity by less than
one half. Contraction for each sufficiently close target
gives a unique local solution there.

Take a maximal collection of good centers at mutual compact
torus distances at least \(3\epsilon/n\), using the flat log
metric. The covering balls of that radius have measure
\(O(n^{-r})\), so there are at least \(c_2 n^r\) centers.
Their complex source charts are disjoint. For either map the
central images lie in a fixed bounded ball. Cover this ball
by a fixed finite number of balls of radius \(b/3\).
One contains a positive fraction of the central images. Every
general value in it has the corresponding distinct inverses.
This proves (1) for large \(n\). The finitely many smaller
weights have positive degree. The proof works for different
output balls for the two maps.

There is an [independent proof](E6_ALL_GROWTH_REVIEW.md)
using the area integral and a different Fourier estimate.
For exact minima in E6 see [the face bound](E6_ALL_MINIMUM.md).

## 4. A consequence for the E6 monodromy groups

In E6 denote by \(p_\lambda\) the effective degree. Dividing by
the central kernel of order one or three preserves the order
of growth in (1). By the [classification](E6_ALL_CLASSIFICATION.md)
the actual geometric permutation group \(\mathcal G_\lambda\)
has order
\[
 p_\lambda!\,3^{b_\lambda},\qquad
 b_\lambda\in\{0,p_\lambda-1,p_\lambda\}.
\]
In particular
\[
   \log|\mathcal G_\lambda|
       =6p_\lambda\log n+O(p_\lambda)
       =\Theta(n^6\log n).
\]
The same relative estimate on replacing the log order by a sum
holds for any list of distinct weights. Indeed the joint order
is the product of the factorials times
\(3^{\sum_{i\in J}(p_i-1)+\dim B}\) in the notation of the
classification. No independence of the total rotations is
assumed here.

The [Weyl formula](https://math.mit.edu/~etingof/lnlg.pdf#page=124)
and the [torus formula](https://arxiv.org/pdf/1701.01538)
are published inputs. The quantitative comparison and its use
here are project deductions. This is an order of growth, with
no claim that the degree divided by \(n^r\) has a common limit.
