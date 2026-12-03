# Projective degree of the orthogonal adjoint branch

Let \(\Delta\) be the reduced branch hypersurface over the labeled Cartan of the normalization in the function field of the *effective* adjoint torus. For \(B_n\), \(n\ge2\), and \(D_n\), \(n\ge4\), respectively, its ordinary total degree is
\[
 \boxed{\deg\Delta_B=n\,2^n(2^n-n)},\qquad
 \boxed{\deg\Delta_D=n\big[\,2^{n-1}(2^n-n)-2b_n\,\big]},
 \qquad
 b_n=\begin{cases}\binom{n-1}{(n-1)/2}&n\ {\rm odd},\\0&n\ {\rm even}.\end{cases}
\]
This is also the number of its intersections with a general translated affine line, each transverse. The two ingredients are the generic size of the logarithmic Jacobian on a large target ray and, in odd type \(D\), its pole order above each finite coordinate hyperplane.

## The effective Jacobian norm

Work first on the matrix torus with \(z_i\in\mathbb C^\times,\ x_i=z_i+z_i^{-1},\ w_i=z_i-z_i^{-1}\), and write
\[
 c_i=w_i\Big(A+\sum_{j\ne i}x_j\Big),
 \qquad A=1\text{ in type }B,\quad A=0\text{ in type }D.
\]
The matrix torus is effective in type \(B\); in type \(D\) one divides by the free simultaneous negation of the \(z_i\). The logarithmic Jacobian \(J=\det(\partial c_i/\partial\log z_j)\) descends to the effective torus. Put \(m=\deg(T_{\mathrm{ad}}\to\mathfrak t)\) and \(N=\operatorname{Norm}(J)\), a rational function on \(\mathfrak t\). The previous degree and simple-branch theorems give
\[
 m_B=2^n(2^n-n),\qquad m_D=2^{n-1}(2^n-n)-n b_n .
\]
At the generic point of each ordinary branch the unique effective ramification point has index two, so \(J\) has a simple zero there and its norm has order one on the target. Away from this branch and the nonproper loci it is a unit in codimension one. These statements use the actual normalizations and residue degrees. [Orthogonal monodromy](BD_ADJOINT_MONODROMY.md) · [Type B degrees](BC_MIXTURE_DEGREES.md) · [Type D degrees and nonproper loci](D_ADJOINT_TORUS_DEGENERATION.md)

## All limiting sheets on a general ray

Take \(c_i=R a_i\) with a general constant vector \(a\) and \(R\to\infty\). Two different scales account for every generic matrix sheet. Define \(g_i(\xi)=\xi_i\sum_{j\ne i}\xi_j\).

**All coordinates of square-root size.** Put \(x_i=\sqrt R\,\xi_i\). At infinity \(w_i/\sqrt R\) tends to \(\epsilon_i\xi_i\), \(\epsilon_i=\pm1\), so the leading equations are \(g_i(\xi)=\epsilon_i a_i\). For each choice of signs there are \(2^n-2n\) simple affine roots. For \(n\ge3\) the map \(g\) is dominant and generically étale: its ordinary derivative at the all-ones vector is \((n-2)I+\mathbf1\mathbf1^T\). For \(n=2\) its two coordinates are identical and there are no affine roots at a general target. In the homogenized equations \(g_i(\xi)=b_i s^2\), \(b_i=\epsilon_i a_i\), the only projective solutions at infinity are the \(n\) coordinate axes: each nonzero \(\xi_i\) would have to equal their sum. Around the \(i\)-th axis use \(\xi_i=1\); the other equations solve uniquely for \(\xi_j=b_j s^2+O(s^4)\) because their linear part in the \(\xi_j\) is the identity. The missing equation begins with \((\sum_{j\ne i} b_j-b_i)s^2\), whose coefficient is generically nonzero. Thus each axis has local intersection length two. Bézout gives the stated affine root count, including zero when \(n=2\).

The affine roots have all coordinates nonzero, and lift by the implicit function theorem in \(R^{-1/2}\), with the \(w_i\)-sign choices fixed. They give \(2^n(2^n-2n)\) matrix sheets. At every such sheet \(J\) has leading order \(R^n\) with nonzero coefficient. Indeed, the Jacobian of the rescaled target in the \(\xi\)-variables tends to the invertible matrix \(\operatorname{diag}(\epsilon_i)Dg(\xi)\), while the diagonal derivatives \(\partial(x_i/\sqrt R)/\partial\log z_i=w_i/\sqrt R\) have nonzero limits.

**One coordinate of linear size.** Choose an index \(i\), take \(x_i=R t\) and \(w_i/R\to\epsilon t\), and keep the \(z_j\) for \(j\ne i\) finite. The limiting equations are
\[
 a_j=t w_j\quad(j\ne i),\qquad
 \epsilon a_i=A t+\sum_{j\ne i}\beta_j,\qquad
 \beta_j=t x_j,\quad \beta_j^2=4t^2+a_j^2 .
\]
Fix general \(a_j\) for \(j\ne i\). These square classes define a connected multiquadratic cover of the \(t\)-line of degree \(2^{n-1}\), since their simple branch places \(t=\pm i a_j/2\) are all distinct. The cover is unramified at infinity, where the \(2^{n-1}\) points are labeled by \(\beta_j/t\to2\sigma_j\), \(\sigma_j=\pm1\). The function \(A t+\sum\beta_j\) has simple poles precisely when \(A+2\sum\sigma_j\ne0\), and has no finite poles. Its degree is therefore \(2^{n-1}\) in type \(B\) and \(2^{n-1}-b_n\) in type \(D\). For a general level \(\epsilon a_i\) every inverse point is simple, is finite, and has \(t\ne0\), all \(\beta_j\ne0\). These give unique finite \(z_j=(\beta_j+a_j)/(2t)\).

In these variables the limiting map \((t,(z_j)_{j\ne i})\mapsto a\) is consequently generically finite and separable. Its invertible derivative lifts these sheets as \(R^{-1}\) tends to zero. The derivative of \(t=x_i/R\) in the \(i\)-th logarithmic coordinate tends to \(\epsilon t\ne0\); the other coordinates themselves remain units. After division by \(R\) all target rows have finite nonsingular limiting derivative. Therefore \(J\) again has leading order \(R^n\) with nonzero coefficient on each sheet.

There are \(2n\) choices of \(i,\epsilon\). Adding these linear-scale sheets to the square-root-scale sheets gives exactly \(2^n(2^n-n)\) in type \(B\), and \(2^n(2^n-n)-2n b_n\) on the type \(D\) *matrix* torus. These match the independently established generic degrees, so no third scale or additional sheets have been omitted. Taking the effective quotient simply pairs the type \(D\) solutions. On the general ray we have proved \(N(Ra)\sim C(a)R^{nm}\) with \(C(a)\ne0\).

## The finite coordinate walls in odd type D

In type \(B\) and even type \(D\) the torus map is finite, and the norm's divisor is exactly the reduced affine branch. The ray order \(nm\) is its polynomial degree. In odd type \(D\) the normalizations have additional places above \(c_i=0\), even though the effective map is unramified there. They affect the divisor of the *function* \(J\).

Near a generic point of this wall the [boundary equations](D_ADJOINT_TORUS_DEGENERATION.md) give a chart with \(z_i=s^{\pm1}\), other coordinates near signs \(\sigma_j=\pm1\) with \(\sum_{j\ne i}\sigma_j=0\), and
\[
 w_j=s c_j+O(s^2),\qquad x_j=2\sigma_j+O(s^2),\qquad
 c_i=\kappa(c_{j\ne i})s+O(s^2),\quad \kappa\ne0
\]
at the general point. Use local coordinates \((s,c_{j\ne i})\). The form \(\bigwedge_i dc_i\) has order zero. The source form \(\bigwedge_i d\log z_i\) has order \(n-2\): its normal factor is \(\pm ds/s\), and the other \(n-1\) factors give \(s\) times a unit each in the transverse determinant, by \(d\log z_j=dw_j/x_j\). Since \(J\) is the ratio of the target to source volume forms, its order here is \(-(n-2)\). There are \(2b_n\) matrix charts at a fixed wall; simultaneous negation pairs them without ramification, giving \(b_n\) effective places, each of residue degree one. The finite torus points over the generic wall contribute order zero. It follows that, up to a nonzero scalar and with \(\Delta_D(c)\) a reduced defining polynomial,
\[
 N(c)=\frac{\Delta_D(c)}{\prod_{i=1}^n c_i^{(n-2)b_n}}.
\]
Comparison with the ray order \(nm_D\) gives \(nm_D+n(n-2)b_n\) for the numerator degree. Substituting \(m_D\) proves the displayed formula. As independent low-rank consistency checks, \(B_2=C_2\) gives degree \(16\) from both classical constructions; the same argument on the \(D_3=A_3\) torus gives degree \(48\), agreeing with the independent type A curve calculation. The lattices are the effective ones in both comparisons. [Symplectic branch degree](SP_ADJOINT_BRANCH_GEOMETRY.md) · [Type A branch degree](SL_ADJOINT_BRANCH_DEGREE.md)

An independent calculation of the leading determinant on a linear-scale sheet gives the same order. With limiting nonzero \(x_j\) for \(j\ne i\), the factor \(1+\sum w_k^2/h_k\) has leading term \(-(A+4\sum_{j\ne i}1/x_j)/(Rt)\). Its numerator, up to sign, is the derivative of the generic level function \(At+\sum\beta_j\). Each other diagonal scale can then be read off directly. This checks the nonsingularity argument without using the change of logarithmic volume coordinates.
