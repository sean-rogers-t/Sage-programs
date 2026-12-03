# Geometric monodromy of the symplectic adjoint Springer–Cayley map

Let \(G=Sp_{2n}(\mathbb C)\), \(T=(\mathbb C^\times)^n\), and let \(T_{\mathrm{ad}}=T/\{\pm1\}\) be the torus modulo simultaneous negation. Write \(d=4^n/2\). For **every \(n\ge1\)**, the geometric monodromy of the adjoint Springer–Cayley map over the labeled Cartan is
\[
 \begin{array}{c|c|c}
  \text{source}&\text{degree}&\text{monodromy on the generic inverse points}\\ \hline
  T_{\mathrm{ad}}&d&S_d\\
  T&2d&(\mathbb Z/2)^{d-1}\rtimes S_d=G(2,2,d).
 \end{array}
\]
The translation subgroup in the last line consists of vectors with even coordinate sum and acts on the two central lifts of each block. Each generic divisorial inertia of the effective map is a single transposition. The structural proof below covers \(n\ge4\) using the fixed adjoint character coefficients, a symmetric Jacobian and a three-parameter comparison of quartics. The [branch-geometry proof](SP_ADJOINT_BRANCH_GEOMETRY.md) covers the three lower ranks. It also determines the branch degree \(n4^n/2\) and proves irreducibility for every \(n\ge2\).

## A globally finite torus map

Write \(x_i=z_i+z_i^{-1}\), \(w_i=z_i-z_i^{-1}\), and \(\tau=\sum_i x_i\). Up to a fixed nonzero target scaling the equations are
\[
 c_i=w_i(\tau+x_i),\qquad
 c_i^2=X_\tau(x_i),\qquad X_\tau(U)=(U^2-4)(U+\tau)^2 .
\]
These are the defining-matrix equations of the adjoint representation; the trace projection itself is the generalized Cayley map. [Classical matrix formula](CLASSICAL_ADJOINT_FIBERS.md) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)

The polynomial map in the \(x\)-variables to \((c_i^2)\) is finite of degree \(4^n\). Its degree-four leading equations have no common projective zero: every nonzero \(x_i\) would equal \(-\tau\), and then \(\tau=-k\tau\), with \(k\) the number of such entries. Homogenization therefore gives a finite map of projective spaces (a morphism with ample pullback of \(\mathcal O(1)\)), of degree \(4^n\). The independent maps \(z_i\mapsto x_i\) and \(c_i\mapsto c_i^2\) each have degree \(2^n\); comparison gives the same degree \(4^n\) for \(z\mapsto c\). Integrality of the torus ring over \(\mathbb C[c_1^2,\ldots,c_n^2]\) implies finiteness over \(\mathbb C[c_1,\ldots,c_n]\). A finite dominant map from these smooth equidimensional varieties is flat. Simultaneous negation acts freely and preserves the targets, so the effective quotient is smooth, finite and of half the degree. In particular the torus already supplies the finite normal source; there is no boundary inertia to add.

## The generic ramification scheme

In logarithmic torus coordinates the Jacobian is symmetric:
\[
 J=\operatorname{diag}(h_1,\ldots,h_n)+w w^{T},
 \quad h_i=2x_i^2+\tau x_i-4 .
\]
Where all diagonal entries are nonzero, the critical equation and its null covector are
\[
 1+\sum_i R_\tau(x_i)=0,\qquad
 R_\tau(U)=\frac{U^2-4}{2U^2+\tau U-4},\qquad
 s_i=\frac{w_i}{h_i}.                                                  \tag{1}
\]
Indeed the determinant is \((\prod h_i)(1+\sum R_\tau(x_i))\), and at such a zero \(J\) has corank one. The rational function \(R_\tau\) is nonaffine for *every* fixed \(\tau\): it tends to \(1/2\) at infinity but cannot be identically \(1/2\), by its constant coefficient. Consequently \(R'_\tau\) is nonconstant.

No component of the ramification divisor lies in a discarded chart. With one \(h_i=0\) and all other \(h_j\ne0\), expansion of the determinant gives \(w_i^2\prod_{j\ne i}h_j\). The simultaneous conditions \(w_i=h_i=0\) prescribe both \(x_i=\pm2\) and \(\tau=\mp2\), hence have codimension at least two. With two specified \(h_i,h_j\) zero, both coordinates have only finitely many choices over \(\tau\); the others have prescribed sum. The dimension is at most \(n-2\). These dimensions can be computed in the affine \(x\)-space, because the torus maps finitely to it.

On any component of the divisor in the chart \(\prod h_i\ne0\), the pair \((\tau,x_i)\) is dominant in the affine plane for each \(i\). To see this, fix \(\tau,x_i\). The remaining \(n-1\ge3\) coordinates have prescribed sum. The sum of their \(R_\tau\)-values is nonconstant on this affine hyperplane: if it were constant, differentiation in two independent coordinates would imply the vanishing of \(R''_\tau\) at the free dependent coordinate, contrary to nonaffinity. Hence (1) cuts each such slice to dimension at most \(n-3\). A component of dimension \(n-1\) cannot lie over a subvariety of dimension at most one in the \((\tau,x_i)\)-plane. Thus at a generic ramification point all \(w_i,c_i,\tau+x_i\) are nonzero, \(\tau\notin\{0,2,-2\}\), and no \(x_i\) is algebraic over \(\mathbb C(\tau)\). The same holds for every generic point ramified above the same branch.

A multiple component of (1) would have zero differential there. On the open where the \(x_i\) are local coordinates, restricting to \(\sum dx_i=0\) would give \(R'_\tau(x_i)=\ell\) for every \(i\). Each \(x_i\) has only finitely many choices over \((\tau,\ell)\) by nonconstancy of \(R'_\tau\); this locus has dimension at most two. Since \(n-1\ge3\), no component is multiple. The Jacobian therefore has order one along every ramification divisor. At a smooth generic point over a smooth branch its characteristic-zero order is \(e-1\), by the tame different formula, so \(e=2\). The span of \(s\) gives the normal line to the branch there: the ramification divisor maps generically separably to the branch, and the image of the full differential has codimension one.

## Uniqueness of the ramified effective inverse point

Suppose two ramified points over the same general branch value have parameters \(\tau,\sigma\), coordinates \(u_i=x_i,\ v_i=x'_i\), and normals \(s'_i=b s_i\), \(b\ne0\). On our open,
\[
 c_i s_i=\frac{2X_\tau(u_i)}{X'_\tau(u_i)} .
\]
Thus for each \(i\) the pair \((u_i,v_i)\) satisfies
\[
 X_\tau(u_i)=X_\sigma(v_i),\qquad X'_\tau(u_i)=b X'_\sigma(v_i).        \tag{2}
\]
Consider these two plane equations at fixed \((\tau,\sigma,b)\).

**If a common curve occurs**, both its coordinate projections are nonconstant. Differentiating there gives \(dv=b\,du\); in characteristic zero \(v=bu+\beta\). Matching roots in the polynomial identity \(X_\tau(U)=X_\sigma(bU+\beta)\) identifies the two simple roots \(\{2,-2\}\) and the distinguished double root. Hence \(b=\pm1,\ \beta=0,\ \sigma=b\tau\). For these parameters this same argument shows that the line \(v=bu\) is the only common curve. Any point of (2) away from it is therefore algebraic over \(\mathbb C(\tau)\), since it belongs to a finite residual intersection over that field. The dominance of \((\tau,x_i)\) just proved excludes every such coordinate at a general ramification point. Thus \(v_i=b u_i\) for all \(i\), and the fixed \(c_i\) force \(w'_i=bw_i\). The inverses differ by simultaneous negation at most. They give the same effective point.

**If there is no common curve**, the solutions of (2) form a finite set over each parameter triple. All possible \(n\)-tuples have dimension at most three even before imposing the trace. This suffices for \(n\ge5\). The following independent trace check lowers the bound to two, covering \(n=4\) as well. If a three-dimensional family existed it would dominate the three independent parameters. Keep \(\tau,\sigma\) generic and take a place over \(b=\infty\) in its finite function-field extension over \(\mathbb C(\tau,\sigma,b)\). No pair \((u_i,v_i)\) can have a pole: either pole would force both, and the ratio of their leading terms would be a fourth root of unity by the monic quartics. The ratio \(X'_\tau(u_i)/X'_\sigma(v_i)\) would then be finite and nonzero, contradicting the pole of \(b\). Reducing (2) at the place now forces \(X'_\sigma(\bar v_i)=0\), so
\[
 \bar v_i\in\left\{-\sigma,\frac{-\sigma+\sqrt{\sigma^2+32}}4,
                                \frac{-\sigma-\sqrt{\sigma^2+32}}4\right\}.
\]
Since \(\sum \bar v_i=\sigma\), the irrational square root forces the last two multiplicities to agree. If the first multiplicity is \(l\) and the other multiplicities are \(m,m\), the equality then says \(-l-m/2=1\), impossible. Thus the no-common-curve family with the trace condition has dimension at most two, strictly below \(n-1\). It contributes no generic branch. This rules out coincidences by a parameter-dimension estimate rather than counting how many distinct coordinates occur at individual points.

There is consequently just one ramified effective point, of index two, above a general point of every branch divisor. No irreducibility claim for the critical hypersurface is required.

## Monodromy and central lifts

The branch complement in \(\mathbb A^n\) has fundamental group normally generated by meridians at general smooth points of the branch. Contract a loop in the ambient affine space and move the spanning disk transversely to the divisors away from complex codimension two. Every effective meridian acts by one transposition. Transitivity follows from the irreducible source. The graph of swapped pairs is therefore connected, proving \(S_d\).

Each full meridian lifts to a swap of two effective blocks with opposite central phases and fixes every other individual lift, since \(T\to T_{\mathrm{ad}}\) is étale over the entire source. This puts the full group in the even-sum subgroup of the wreath product. The permutations of the meridians contain the edges of a spanning tree. Rechoose the two labels in each block along this tree to make those swaps pure, which gives a copy of \(S_d\) inside the full group. Each other meridian differs from its pure transposition by either zero or a vector nonzero in just its two swapped blocks. If all differences were zero, the two global phase labels would be separate orbits; the original torus is irreducible, so this is impossible. Conjugating a nonzero difference by the pure permutations gives all pairs, which generate the entire even-sum subgroup. This proves the determinant-free central-lift statement above.

The [independent exact root-character calculation](tools/check_classical_adjoint_branch_jacobian.py) checks the symplectic gradient, Hessian, quartic and normal identity directly over \(\mathbb Q\) from the roots in ranks two through eight. The positive-dimensional comparison in (2) and the \(b=\infty\) trace test give separate checks on the possible shared branch normal. In rank three a branch divisor already has dimension two, so the same dimension bound permits coincidences there. Whole critical-fiber certificates establish generic uniqueness in ranks two and three, and the rank-one formula is explicit. [Branch geometry and low-rank certificates](SP_ADJOINT_BRANCH_GEOMETRY.md)
