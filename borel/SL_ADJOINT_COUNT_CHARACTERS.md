# Counting the regular classes for the adjoint Cayley map of \(SL_N\) by Levi characters

## Statement

Let \(h\) be a generic point of the center of the Lie algebra of a proper Levi \(K\), with \(Z_G(h)=K\). Write \(s\) for the number of singleton blocks and \(d\) for the number of double blocks. If these are all the blocks and \(s\geq 1\), so \(N=s+2d\geq2\), the number of regular \(K\)-conjugacy classes above \(h\) is
\[
 \begin{cases}
 N\,2^s & d>0,\\
 N(2^N-2) & d=0.
 \end{cases}
\]
The earlier [classical theorem](CLASSICAL_ADJOINT_FIBERS.md) gives zero for the remaining block patterns. The second line gives the generic degree of this particular adjoint generalized Cayley map. This calculation uses the character on the Levi quotient and a complete intersection of monic quadrics. The construction of the map and its equality of group and quotient generic degrees are published inputs. For the torus, Coss, Hauenstein, Hong and Molzahn obtained the complex rank-one Kuramoto count \(2^N-2\) modulo diagonal shift. The unit-coupling adjoint equations recover this integer, and the determinant-one lift contributes \(N\). The repeated-target strata require a separate argument. [Kostant–Michor, Corollary 3.3](https://arxiv.org/abs/math/0109066) · [Coss–Hauenstein–Hong–Molzahn, Corollary 4.4](https://arxiv.org/abs/1705.06568)

## The character equations on the actual Levi quotient

Use singleton coordinates \(t_j\in\mathbb C^*\), and the trace and determinant coordinates \(x_i,\delta_i\) of each two-dimensional block. The equation \(\prod_j t_j\prod_i\delta_i=1\) defines the Levi quotient inside the ambient product, with each \(x_i\) free. Put
\[
 A=\sum_jt_j+\sum_i x_i,\qquad
 B=\sum_jt_j^{-1}+\sum_i x_i/\delta_i.
\]
The full restricted adjoint character is \(AB-1\), since \(\mathrm{End}(\mathbb C^N)=\mathbf 1\oplus\mathfrak{sl}_N\). Write \(\nu_j,\lambda_i\) for the respective target block eigenvalues, satisfying \(\sum_j\nu_j+2\sum_i\lambda_i=0\). The defining trace pairing gives on the regular quotient the equality of differentials
\[
 d(AB)=2N\Big(\sum_j\nu_j\,d\log t_j+\sum_i\lambda_i\,d\log\delta_i\Big).
\]
Indeed the right side pulls back to \(2N\operatorname{tr}(h g^{-1}dg)\) on the Levi. Both forms annihilate the conjugacy directions. The regular quotient map is smooth and surjective. On the Levi the Cayley map takes values in the Levi algebra by equivariance for its center, and the trace pairing restricts nondegenerately there. Thus this equality on the quotient expresses the full fiber equations on the regular Levi. Each quotient point has exactly one regular Levi class, represented by a cyclic companion matrix for every double block. Conjugating in the product of the block general linear groups gives the same classes as conjugating in its determinant-one subgroup, since a scalar can adjust the determinant of a conjugator. A solution at a centralizer-exact target satisfies \(Z_G(g)\subset K\), so a regular Levi lift is regular in \(G\).

Differentiating in \(x_i\) gives \(B+A/\delta_i=0\). The log-coefficients in the remaining directions agree up to a single common constant from the determinant restriction. Their weighted sum, using weights 1 on the singleton coefficients and 2 on the double coefficients, is zero on both sides. On the character side this follows by scalar dilation of all matrices, under which \(AB\) is invariant, together with the \(x_i\)-equations. Since the weights sum to \(N\), the common constant vanishes. The remaining equations are
\[
 B t_j-A/t_j=2N\nu_j,\qquad -A x_i/\delta_i=2N\lambda_i .
\]
For \(d>0\) either zero trace forces both zero, which gives target zero. For \(d=0\) the locus \(AB=0\) is a proper closed subset of the \((N-1)\)-dimensional source torus, so its image misses an open dense subset of the \((N-1)\)-dimensional target. We may thus invert \(AB\).

## Eliminate the traces and count the cover

Take \(w^2=-A/B\), one étale quadratic choice. Each \(\delta_i=w^2\). Set \(v_j=t_j/w\), \(b_i=x_i/w\), and \(H=-A/(2Nw)\). Then \(B=2NH/w\). The preceding equations and the definitions of the traces become
\[
 \lambda_i=H b_i,\qquad \nu_j=H(v_j+v_j^{-1}),\qquad
 \sum_j(v_j-v_j^{-1})=-4NH,\qquad
 w^N\prod_jv_j=1.
\]
These equations are equivalent on the stated open. In the reverse direction the target trace relation gives \(2\sum_i b_i+\sum_j(v_j+v_j^{-1})=0\). Combining this with the difference equation recovers both \(A=-2NwH\) and \(B=2NH/w\). This also works when \(d=0\).

Put \(u=4H^2\) and \(y_j=H(v_j-v_j^{-1})\). The remaining equations in a single variable and its square roots are
\[
 y_j^2=\nu_j^2-u,\qquad Nu+\sum_jy_j=0,\qquad u\ne0.             \tag{1}
\]
For any solution, either square root \(H\) of \(u/4\) gives \(v_j=(\nu_j+y_j)/(2H)\), with reciprocal \((\nu_j-y_j)/(2H)\). Each such choice admits exactly \(N\) values of \(w\) by the determinant equation. Opposite signs of \(w,H,v_j,b_i\) give precisely the two lifts of the same actual quotient point. Conversely \(A,B,t_j,x_i,\delta_i\) determine \(w\) up to this sign. Hence every point of (1) gives exactly \(N\) conjugacy classes. The reconstruction and inverses are algebraic after adjoining the indicated roots of units, so the finite covers used here are étale on \(u\ne0\).

## A complete intersection of monic quadrics

Eliminate \(u=-\sum_jy_j/N\) from (1), retaining the two traces' open condition \(\sum_j y_j\ne0\). The full finite scheme before this restriction is
\[
 y_i^2-\frac1N\sum_j y_j-\nu_i^2=0\quad(1\le i\le s).
\]
For every degree-compatible monomial order the leading monomials \(y_i^2\) are pairwise relatively prime. Buchberger's product criterion makes these quadrics a Gröbner basis. Its squarefree standard monomials give length exactly \(2^s\) for **every** specialization of the \(\nu_i\). Equivalently the highest-degree forms \(y_i^2\) have no common projective zero at infinity. The count requires neither a choice of signs for a square root nor the assumption that distinct solutions have distinct values of \(u\).

It remains to count the points deleted by \(\sum_j y_j=0\), with their lengths. At any such point \(y_j=\pm\nu_j\). For \(d>0\) the singleton targets range independently since a double target absorbs the trace condition. Generically none of their signed sums is zero. For \(d=0\) the generic nonzero singleton targets have just the relation \(\sum_j\nu_j=0\) among signed sums, up to overall sign. Indeed every additional sign vector gives another hyperplane unless it is proportional to the all-ones vector. Thus exactly \(y=\nu\) and \(y=-\nu\) must be deleted. At either point the quadratic Jacobian is \(\operatorname{diag}(2y_j)-\mathbf1\mathbf1^t/N\), with determinant
\[
 \left(\prod_j 2y_j\right)\left(1-\frac1{2N}\sum_j1/y_j\right).
\]
It is generically nonzero for both signs, since scaling \(\nu\) multiplies its reciprocal sum by the inverse scalar. Both removed points have length one. This includes \(N=2\), when \(\nu_1^2=\nu_2^2\) identically on the trace-zero target.

Thus the residual length on \(u\ne0\) is \(2^s\) or \(2^N-2\), respectively. On a common dense target open this length counts distinct points. One may use the previous [scheme-theoretic generic smoothness and occupancy proof](QUADRATIC_BRANCHING_FIBERS.md) on the actual regular quotient, and then descend reducedness along the finite étale reconstruction. Alternatively, for \(d>0\) the total incidence on the \(w\)-cover, with the target allowed to vary, has coordinates \(v_j,b_i,w\). Here \(H\) is prescribed by their difference sum, \(\sum_i b_i=-\tfrac12\sum_j(v_j+v_j^{-1})\), and the last equation determines \(w\) étale-locally. This is smooth after eliminating one \(b_i\). For \(d=0\) the original total incidence is the graph over the smooth determinant-one torus. Generic smoothness in characteristic zero and the finite positive lengths just computed give the same reduced generic count. All equations used genuine trace and determinant coordinates, so a cyclic double block with a repeated eigenvalue is included throughout.

## Independent count of all classes for arbitrary multiplicities

Fix a proper Levi with block sizes \((m_1,\ldots,m_k)\) and distinct generic target values \(\nu_1,\ldots,\nu_k\) satisfying \(\sum_i m_i\nu_i=0\). Put \(g_0=\gcd_i m_i\). Counting **all** regular and nonregular \(K\)-conjugacy classes gives
\[
 N\left(\prod_{i=1}^k(m_i+1)-(g_0+1)\right).
\]
Every class in this count is semisimple. Here the independent method is to count permutation-fixed labeled configurations and apply Burnside's lemma.

To justify the diagonal description, take the multiplicity-\(m_i\) block of a solution \(M\). The defining differential on \(\mathfrak{sl}_N\) gives \(BM^2-2N\nu_i M-AI=0\). For generic \(h\) all \(\nu_i\) are nonzero. If \(A=0\), \(B\ne0\), then the whole source matrix equals \(2Nh/B\), and the definition of \(B\) requires \(\operatorname{tr}(h^{-1})=2N\). If \(B=0\), \(A\ne0\), the inverse source matrix equals \(-2Nh/A\) and \(\operatorname{tr}(h^{-1})=-2N\). Both conditions miss a generic scalar multiple of each target direction. Both zero would give \(h=0\). On \(AB\ne0\) each eigenvalue of every source block gives the same character equations (1), now with \(N\) labeled slots and the target \(\nu_i\) repeated \(m_i\) times. Indeed the traces of a matrix and its inverse are the sums of its eigenvalues and their reciprocals with their algebraic multiplicities. The two quadratic roots for any block coincide only when \(u=\nu_i^2\).

Fix a generic target direction \(\eta\) in the weighted trace hyperplane, and write \(\nu=t\eta,\ u=t^2\xi,\ y=tY\), with \(t\ne0\). At \(\xi=\eta_i^2\) there are only finitely many tuples of the \(Y\)'s, while \(Nt\xi=-\sum Y\) prescribes \(t\) for each tuple. Thus a generic \(t\) excludes every block with a repeated quadratic root. Consequently all source matrices are diagonalizable. Within each block their \(K\)-class is exactly their unordered multiset of eigenvalues. This excludes nilpotent Jordan parts specifically at a generic point of the stratum.

Let \(\Gamma=\prod_i S_{m_i}\) act on the labeled slots. For a permutation \(\sigma\in\Gamma\), write \(c\) for its cycles, \(\ell_c\) for their lengths, \(k_\sigma\) for their number and \(i(c)\) for their target block. On its fixed locus the residual equations become
\[
 y_c^2=\nu_{i(c)}^2-u,\qquad Nu=-\sum_c\ell_c y_c .
\]
After eliminating \(u\), the quadrics still have relatively prime leading monomials \(y_c^2\). Thus the full fixed scheme has length \(2^{k_\sigma}\). The allowed part with \(u\ne0\) is reduced for generic \(h\), including when different blocks have identically equal squared targets on the weighted trace hyperplane. To see this on \(h=t\eta\), remove the finitely many values \(\xi=0,\eta_i^2\) of the curve \(Y_c^2=\eta_{i(c)}^2-\xi\). The curve is étale over that open line, even for repeated radicands. On each component the regular function
\[
 t=-\frac{\sum_c\ell_cY_c}{N\xi}
\]
is constant or is separable in characteristic zero. A generic \(t\) therefore has a reduced or empty fiber on every component. The finitely many discarded nonzero \(\xi\)'s miss generic \(t\) as shown above. These generic conditions hold on an open dense subset of the target hyperplane: one can apply the argument over the algebraic closure of its generic projective direction field, with \(t\) transcendental, then shrink the base of the finite monic-quadrics family. There are only finitely many permutations.

At \(u=0\) the signs on each labeled slot give \(y=\pm\nu_i\). Every sign tuple fixed by \(\sigma\) which satisfies \(\sum_c\ell_c y_c=0\) contributes length one. Indeed the same determinant lemma gives the factor \(1-\sum_c\ell_c/(2Ny_c)\), generically a unit by scaling. For generic \(\nu\) the only linear relations among its entries with the finitely many candidate integer coefficient vectors are those whose coefficient vectors are proportional to \(m\). Thus a sign tuple is excluded precisely when the number \(a_i\) of plus signs in block \(i\) satisfies
\[
 (2a_i-m_i)/m_i=\text{the same constant for every }i .
\]
In other words \(a_i/m_i=j/g_0\) with \(0\le j\le g_0\), by Bézout's identity for the integers \(m_i\). The middle value \(j=g_0/2\) occurs exactly when \(g_0\) is even.

Now \(2^{k_\sigma}\) is also the number of *all* sign assignments fixed by \(\sigma\). Hence Burnside's lemma for the nonzero-\(u\) residual points subtracts the number of orbits of excluded sign assignments from the number of orbits of arbitrary sign assignments. A sign orbit is determined by \(0\le a_i\le m_i\), and exactly \(g_0+1\) of these have the excluded common fraction. Finally each residual permutation orbit admits exactly \(N\) determinant-one source classes. Permuting the eigenvalues leaves the determinant equation and the chosen \(w\) unchanged. The central \(N\)-th roots permute the lifts freely because scalar multiplication changes their nonzero trace. This proves the claimed count.

### Counts for each centralizer profile

For each target block prescribe \(a_i\) with \(0\le a_i\le\lfloor m_i/2\rfloor\). Ask that its two quadratic eigenvalues have unordered multiplicities \(\{a_i,m_i-a_i\}\), allowing one to be zero. Define \(c_i=m_i-2a_i\) and \(q=\#\{i:c_i>0\}\). For generic \(h\) the exact count for this profile is
\[
 N(2^q-b),\qquad
 b=
 \begin{cases}
 1& q=0,\\
 2& c_i/m_i\text{ is the same strictly positive number for every }i,\\
 0&\text{otherwise}.
 \end{cases}
\]
Indeed, when \(c_i>0\) choose \(y_i\) for the eigenvalue of greater multiplicity. When \(c_i=0\) both eigenvalues have the same multiplicity and their unordered pair is already fixed by \(u,\nu_i\). Thus the profile equations reduce to \(y_i^2=\nu_i^2-u\) for the \(q\) retained indices, together with \(Nu+\sum c_i y_i=0\). These monic quadrics have length \(2^q\). For \(q=0\) the only solution is \(u=0\). Otherwise a point at \(u=0\) requires the vector \((\pm c_i)\), with zeros on balanced blocks, to be proportional to \(m\). This gives the two signs of a common positive ratio or no point. The same Jacobian and radial separability arguments above establish the stated generic count. Each residual profile point gives precisely \(N\) conjugacy classes after determinant normalization. One can see this without ordering the balanced eigenpairs: if \(H^2=u/4\), their two normalized eigenvalues are reciprocals, so their product contribution to the determinant is one. The two choices of \(H\) are identified by the same simultaneous sign involution.

The \(K\)-orbit dimension in this profile is \(2\sum_i a_i(m_i-a_i)\), by the dimensions of the two eigenspaces in each block. The regular count selects the profiles whose nonzero eigenspaces are all one-dimensional. Summing over all profiles recovers the Burnside formula. The sum of all \(2^q\) is \(\prod_i(m_i+1)\), since an unbalanced multiplicity split has two orientations. Each common plus fraction \(j/g_0\) contributes once to the total subtraction.

### The actual group fiber

The preceding description also gives the fiber scheme over a generic fixed target. The matrix \(\theta(M)\) commutes with \(M\) as a polynomial identity, so imposing \(\theta(M)=h\) forces block diagonality scheme-theoretically at a centralizer-exact \(h\). On the open target just constructed, \(A,B\) and every quadratic discriminant are units on the fiber: their vanishing loci have no complex points on this finite-type scheme. Adjoin \(w\) and an ordering of the quadratic roots \(r_{i,+},r_{i,-}\) by finite étale covers. With their difference a unit, the matrix equation is equivalent over every base algebra to
\[
 M_i=r_{i,-}I+(r_{i,+}-r_{i,-})P_i,\qquad P_i^2=P_i .
\]
On an open-and-closed rank stratum the image and kernel of \(P_i\) are complementary direct summands. Their parameter space is \(GL_{m_i}/(GL_{a_i}\times GL_{m_i-a_i})\), smooth also for \(a_i=0\). The trace, inverse trace and determinant then depend solely on ranks and scalar roots. Their constraints are exactly the reduced finite residual equations and the finite étale choices already counted, with additional orderings for balanced pairs also étale. Consequently the actual group fiber is smooth, and is a finite disjoint union of the stated semisimple conjugacy orbits. Each is closed by semisimplicity and open because there are only finitely many. Different profiles can have different dimensions.
