# No covering lines in the normalized dual of a leading E7 branch

## 1. The two hypersurfaces

Use one of the 103 mixed supports of [the E7 theorem](E7_ALL_BRANCH.md).
Let \(\Gamma\) be the positive roots with total active coefficient
one, \(\ell\) the active indicator and \(H=\ell(\lambda)\). On
the root torus put
\[
 U=\sum_{\gamma\in\Gamma}x^\gamma,\quad W=DU,\quad M=D^2U .
\]
Take the selected leading critical locus for \(W\bmod\lambda\)
on a nonzero radial level \(x^\nu=\eta\), with \(\nu\) primitive
and proportional to \(\lambda\). Denote its affine branch image
in the quotient by \(\mathcal Y\). Work throughout with general
points of the selected component. Its normalized dual is
\[
 \mathcal Z=\overline{\{v=M^{-1}\lambda:\ \lambda(v)=0\}}
                  \subset\lambda^\perp
\]
on that level. Indeed \(v\) is a normal to \(\mathcal Y\)
and \(W(v)=H\) since \(M\ell=W\). The normal direction varies
dominantly, by [the variation argument](E7_ALL_LOCAL.md), §1.
The normalization \(W(v)=H\) matters when speaking of a line.
We take affine closures throughout.

**Theorem (project deduction).** Through a general point of
\(\mathcal Z\) there is no affine line contained in \(\mathcal Z\).
This complements the [primal result](E7_ALL_LOCAL_LINES.md).
It does not assert that there are no special lines. Neither
statement is required by the inverse group proof.

We work before fixing the radial level. Scaling every monomial
of \(\Gamma\) by the same constant scales \(v\) inversely and
scales \(x^\nu\) by a fixed positive power. Each component of
the selected prime on a nonzero radial level sweeps a dense
subset of the full prime by this scaling, since restricting
the scale at fixed level gives only finitely many choices.
Thus a covering family of lines on any such component supplies
one at general points before the level is fixed.

## 2. A criterion for a configuration of exponents

Take any basis \(\gamma_1,\ldots,\gamma_r\) from a spanning
configuration on \(\ell=1\), allowing a finite torus cover if
needed. Write
\[
 \lambda=\sum A_i\gamma_i,\qquad
 \gamma=\sum m_i(\gamma)\gamma_i .
\]
Choose costs \(b_i\) on this basis, with maximum attained
on \(T\) of size at least two. Use the following tests.

1. Each \(A_i\ne0\). Every nonempty subset of indices whose
   \(A_i\) sum to zero meets \(T\) in a nonempty proper subset.
   Two such zero subsets cannot be disjoint.
2. For every nonbasis \(\gamma\),
   \[
           \sum m_i(\gamma)b_i >
                    \max\{b_i:m_i(\gamma)\ne0\}.
                                                        \tag{1}
   \]

Under the same single-prime hypothesis on the leading
nonconical folds as in [the branch proof](E7_ALL_BRANCH.md),
these conditions suffice for the no-line assertion.
No restriction on the signs of the \(A_i\) is made.

Put \(x^{\gamma_i}=\epsilon^{b_i}X_i\),
\(\gamma_i(v)=\epsilon^{-b_i}L_i\).
We may take rational costs and a common root of the parameter.
The equation \(Mv=\lambda\) at \(\epsilon=0\) becomes
\(X_i L_i=A_i\), by (1). Use general nonzero \(L_i\) subject
to \(\sum_{i\in T} A_i L_i=0\), varying one of them by smaller
terms to give \(\lambda(v)=0\) exactly. This limiting inverse is
simple, so the solution for \(X\) is analytic in the scaled \(L\)
in a neighborhood independent of small \(\epsilon\).
The derivative with respect to \(L\) of the system for fixed
\(X\) is invertible too, which proves \(M\) invertible for
small nonzero \(\epsilon\).

These are ordinary folds. In fact the kernel on the radial
slice is precisely \(v\), and the derivative along it of
\(\lambda^tM^{-1}\lambda\) is
\(-\sum x^\gamma\gamma(v)^3\). After multiplying the sum
by \(\epsilon^{2\max b_i}\) its limit is \(\sum_T A_i L_i^2\),
generically nonzero. For a pair this uses \(A_i+A_j\ne0\).
For at least three indices a nondegenerate diagonal form does
not vanish identically on a hyperplane. Since \(W(v)=H\)
the image is nonconical. This identifies the selected leading
prime by [the vertex theorem](E7_ALL_VERTEX.md).
The implicit solution varies over a full open in that prime,
as \(L\) varies subject to the one equation. In particular one
can approach the chosen limit through general points.

For clarity, a hypothetical affine line in the normalized
dual gives an identity on the implicit solution just used.
At a general point the map \(x\mapsto M^{-1}\lambda\) is locally
invertible on the unrestricted torus by the two derivative
tests. Its restriction to the critical locus and fixed radial
level parametrizes a germ at a smooth point of the corresponding
dual. Hence a line there lifts **as a germ** with \(x^\nu\)
constant. This argument requires neither global injectivity nor
a rational lift of the line.

Take such germs at general points tending to the limit.
Normalize their slopes in scaled coordinates by writing
\(L_i(z)=L_i(1+z\delta_i)\), \(\max|\delta_i|=1\).
Pass to a convergent subsequence. The uniform implicit inverse
lets the constant radial identity pass to the limit on a small
disk. Equivalently one can take the limit of each Taylor
coefficient. Using local logarithms gives
\[
                 \sum_i A_i\,\frac{\delta_i}{1+z\delta_i}=0.
\]
Each nonzero limiting slope thus has a zero-sum block, by
partial fractions. Since distinct blocks are disjoint there
is exactly one. But the linear relation on the direction also
gives \(\sum_T A_iL_i\delta_i=0\). At the general chosen
\(L\), no proper nonempty subsum of \(\sum_T A_iL_i\) vanishes.
This contradicts test 1. With three or more ties one cannot
deduce that all tied slopes coincide from the linear relation
alone. The disjointness test is essential to this proof.

## 3. Applying the tests in E7

The [checker](tools/check_e7_all_dual.py) supplies 101 integer
cost vectors in simple coordinates, with entries from zero
through five. For each vector one takes a basis greedily
in increasing order of cost. The checker verifies (1) for
**every** remaining root, together with unimodularity of the
basis. The coefficient rows tested are twice the \(A_i\) as
linear forms in the positive Dynkin labels. A sum with a
nonzero weak sign cannot vanish. Treat all other sums as
potential zeros, even when their simultaneous vanishing is
impossible. This stronger test gives the following results.

| Number of top costs | No potential zero | Potential zero, disjointness test passes |
|---:|---:|---:|
| 2 | 60 | 34 |
| 3 | 0 | 7 |

The two other supports are \(16\) and \(13\). In these
the disjointness condition can fail for a minimum cost basis.
Adding more labels to a search would not address this issue.

### A partially tied binary component at \(16\)

Number positions here from 0 through 6. Use the following
basis of simple-root strings and costs.
\[
\begin{array}{c|ccccccc}
 &0&1&2&3&4&5&6\\ \hline
 \gamma_i&0000010&0000011&0000110&0001110&0101110&0011110&1000000\\
 b_i&0&0&2&3&4&4&4
\end{array}
\]
In (1) the only extra survivors are
\(\gamma_j+\gamma_1-\gamma_0\) for \(2\le j\le5\), with
dominant covector term \(L_j\). Put \(\theta=X_1/X_0\),
\(k=L_1/L_0\). Writing \(a=[\alpha_1]\lambda\),
\(b=[\alpha_6]\lambda\), the seven coefficients are
\[
  (-(a+b)/2,\ b/2,\ -a/2,\ -a/2,\ (a+b)/2,\ a+b/2,\ a).
\]
In particular \(a<b<2a\). Put \(\rho=A_0+A_1=-a/2\),
\(D=\sum_{j=2}^5 A_j=a/2+b,\ B=A_1=b/2\). The limiting
system becomes
\[
 X_0L_0(1+k\theta)=\rho,\quad X_6L_6=A_6,\quad
 X_jL_j(1+\theta)=A_j\ (2\le j\le5),\qquad
 \rho\frac{k\theta}{1+k\theta}+D\frac{\theta}{1+\theta}=B.
\]
The last equation solves for \(k\) as a rational function
of \(\theta\) of degree two,
\[
 k=\frac{B+(B-D)\theta}
        {\theta(\rho-B+(\rho-B+D)\theta)} .
\]
Indeed \(\rho-B+D=b/2\) and \(\rho D\ne0\).
It has general simple inverses with all denominators nonzero.
This proves invertibility for the limiting \(X\) system.
For fixed \(X\) the rows \(2,\ldots,6\) determine the
corresponding \(L_j\) diagonally, then rows 0 and 1 determine
\(L_0,L_1\). The fold test in §2 still has leading cubic
coefficient \(\sum_T A_i L_i^2\) by grouping the extra survivors
at \(j=4,5\). Thus the same line argument applies up to the
limiting constant radial equation.

On substituting for \(X\), the logarithm of the radial
expression up to a constant and a nonzero factor is
\[
 -\rho\log L_0-\sum_{j=2}^6 A_j\log L_j+B\log\theta
           -\rho\log(1+k\theta)-D\log(1+\theta).
\]
Its partial derivative in \(\theta\) vanishes. Along the
limiting line a nonconstant \(k\) would be fractional linear.
Differentiation in \(z\) would then express
\(\theta/(1+k\theta)\), hence \(\theta\), rationally in \(k\).
A rational right inverse to the displayed degree-two map is
impossible by degrees. Thus \(\delta_0=\delta_1\),
\(\theta\) is constant and the radial identity reduces to §2
with coefficients \((\rho,A_2,\ldots,A_6)\). The first three
are \(-a/2\), and the next two satisfy
\(a<(a+b)/2<3a/2\) and \(a+b/2>3a/2\).
The only zero subsets consist of \(A_6\) and two negative
entries. They all meet the top tie \(4,5,6\) properly and
cannot be disjoint. This finishes \(16\).

### The exterior square at \(13\)

The leading function is \(p_1+p_3 P\) in centered letters,
with \(P\) the exterior square in six letters of product one.
Write \(a_1,a_3\) for the active root coefficients.
Use angular logarithms \(w\in\{\sum w_j=0\}\) and angular
covector \(\xi\) in the same hyperplane. Let \(L_i\) be the
two active covector coordinates. Put
\(f=L_3P(w)+D_\xi P(w)\). The system is
\[
 p_1L_1=a_1,\quad p_3f=a_3,\quad D_w f=0,\qquad
                  a_1L_1+a_3L_3=0.
\]
At \(w=\xi=0,\ L_3=1\) this is a simple angular solution
because the covariance is \(4/15\) times the identity.
The two derivatives and the fold test hold here directly as
in §2, or by [the uniform-angle argument](E7_ALL_BRANCH.md), §2.
If general dual points had a line, the same limiting argument
gives a nonzero slope at this point preserving
\(L_1^{a_1} f^{a_3}\) locally. The linear equation makes the
two active relative slopes equal. The first derivative of
the radial function then forces both to vanish, since the
angular first moments are zero. It remains to rule out
a nonzero angular slope \(u\).

Write \(h(z)=\log(f/15)\) at the stationary solution
\(w(z)\), with \(\xi=zu,\ L_3=1\).
The coefficient of \(z^j\) is a symmetric homogeneous
polynomial of degree \(j\) in \(u\), by uniqueness.
For \(2\le j\le6\) modulo the ideal of the earlier power
sums \(p_2(u),\ldots,p_{j-1}(u)\) it equals \(p_j(u)\)
times the indicated coefficient,
\[
\begin{array}{c|rrrrr}
j&2&3&4&5&6\\\hline
 &-2/15&2/45&1/120&-1/30&91/2880 .
\end{array}
\]
Here \(p_j(u)=\sum u_i^j\) denotes a power sum, distinct
from the active coordinates. For the finite verification
use the 15 centered weights \(\mu=e_i+e_j-\mathbf1/3\).
Starting with zero constant logarithms expand
\(\sum_\mu(1+z\,\mu\cdot u)\exp(\mu\cdot w)\).
At order \(j\) set the new coefficient of \(w\) provisionally
to zero, take the log gradient coefficient and multiply by
\(-15/4\) for the required correction. This correction does
not change the stationary value through that order. The
checker interpolates in products of power sums excluding
parts one and verifies full column rank exactly over \(\mathbb Q\).
That basis is complete by the elementary symmetric function
theorem and Newton identities, so this is a polynomial identity
check. If \(h\) is constant the table forces every power sum
through six to vanish. Hence \(u=0\), the last contradiction.

## Reproduction

~~~sh
python -B tools/check_e7_all_dual.py
~~~

The general geometric deduction is separate from the finite
cost and Taylor checks. An exclusion of a *dual* line applies
to a competing limiting system only after proving that its
normalized normals fill such a line. No such implication from
affine containment alone is used here.
