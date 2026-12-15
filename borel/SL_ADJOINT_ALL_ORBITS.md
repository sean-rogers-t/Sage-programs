# Counting all conjugacy classes in a generic type A adjoint fiber

Let \(G=SL_N(\mathbb C)\), \(N\ge2\), and let \(K=S(\prod_{j=1}^{\ell}GL_{m_j})\) be a proper Levi, so \(\ell\ge2\). Write \(\theta\) for the generalized Cayley map of the adjoint representation, using the Killing form. Choose \(h\) generically in the center of \(\operatorname{Lie}K\) with \(Z_G(h)=K\). The following theorem concerns geometric conjugacy classes over \(\mathbb C\).

**Theorem.** Every point of the entire fiber \(\theta^{-1}(h)\) is semisimple. Its number of \(K\)-conjugacy classes, counting regular and nonregular elements together, is
\[
 N\left(\prod_{j=1}^{\ell}(m_j+1)-\gcd(m_1,\ldots,m_\ell)-1\right).
\]
The number of regular classes is zero if any \(m_j>2\) or if every \(m_j=2\). With \(s\ge1\) singletons and \(d\) double blocks, the regular count is \(N2^s\) for \(d>0\), and \(N(2^N-2)\) for \(d=0\). For instance, blocks \((2,1)\) give twelve classes, six regular. Blocks \((2,2)\) give twenty-four classes, all nonregular.

## Reducing the matrix fiber to spectral multiplicities

Set \(A=\operatorname{tr}g,\ B=\operatorname{tr}g^{-1}\). Differentiating \(\operatorname{tr}(\mathrm{Ad}(g))=AB-1\) with the Killing form \(2N\operatorname{tr}(XY)\) gives \(2N\theta(g)=Bg-Ag^{-1}\). Write \(c_j\) for the eigenvalues of \(2Nh\), with \(\sum m_jc_j=0\). We restrict to distinct nonzero \(c_j\). A solution commutes with \(h\), hence preserves all its labeled eigenspaces. If \(A=B=0\), the target is zero. If exactly one trace vanishes, each block of \(g\) is a scalar and \(\sum m_j/c_j=1\) or \(-1\), by the definition of the nonzero trace. A generic scaling of any admissible direction avoids both values.

We can therefore put \(D=AB\ne0\). The matrix \(X_j=Bg_j\) in block \(j\) satisfies
\[
 X_j^2-c_jX_j-D=0.                                             \tag{1}
\]
Write its two candidate eigenvalues as \((c_j+w_j)/2,(c_j-w_j)/2\), with \(w_j^2=c_j^2+4D\). We first account for the possibility that they coincide. Choose \(0\le p_j\le\lfloor m_j/2\rfloor\) and put \(k_j=m_j-2p_j\). When the eigenvalues differ, their unordered multiplicities are \(m_j-p_j,p_j\). When \(k_j>0\), orient \(w_j\) toward the eigenvalue of larger multiplicity. When \(k_j=0\), either orientation gives the same data. Even if a quadratic has a repeated root and Jordan blocks, this prescription for its trace still holds with \(w_j=0\) and any permitted \(p_j\). Let \(J=\{j:k_j>0\}\). The trace condition \(\sum\operatorname{tr}X_j=D\) becomes
\[
 w_j^2=c_j^2+4D\quad(j\in J),\qquad \sum_{j\in J}k_jw_j=2D.    \tag{2}
\]
The inverse-trace condition follows by summing \(X_j-DX_j^{-1}=c_jI\). In particular \(\sum\operatorname{tr}(X_j^{-1})=1\).

For a solution of (2) at which all block discriminants are nonzero and \(D\ne0\), fill each block with the prescribed eigenvalues and multiplicities. For \(k_j=0\) fill it with the two roots of (1) in equal multiplicities. Then \(B^N=\prod_j\det X_j\) has exactly \(N\) nonzero roots. Each gives \(g_j=X_j/B\), with the correct determinant and both actual traces. Each assembled spectrum gives one \(K\)-class. Indeed a block conjugator in \(\prod GL_{m_j}\) can be multiplied by a common central scalar to give determinant one. Distinct values of \(B\) give distinct inverse traces. This counts the simply connected group itself.

## Why no Jordan classes or hidden multiplicities remain generically

Fix a generic projective direction \((a_j)\) on the hyperplane \(\sum m_ja_j=0\), and write \(c_j=\tau a_j\) with \(\tau\ne0\). For \(D\ne0\), put \(D=\tau^2 u,\ w_j=\tau v_j\). For a fixed multiplicity choice the incidence (2) becomes
\[
 v_j^2=a_j^2+4u\quad(j\in J),\qquad
 \tau=\frac{\sum_{j\in J}k_jv_j}{2u}.                           \tag{3}
\]
If \(J=\varnothing\), there are no solutions on this open. Otherwise the first equations give a finite cover of the \(u\)-line. At any \(u=-a_i^2/4\ne0\), including \(i\notin J\), finitely many vectors \(v\) occur and each determines a single \(\tau\). Remove these finitely many \(\tau\)'s. Consequently (1) splits with two distinct roots for every block of every solution. This also excludes potential nontrivial Jordan classes: their trace equations would give (3) at exactly one of the removed values of \(u\).

Off these discriminants and \(u=0\), the curve of square roots is finite étale over an open of the line. It can be disconnected. On each nonconstant component the rational function giving \(\tau\) is separable in characteristic zero, so its generic fibers are reduced. Each constant component is avoided by removing its single value. Apply the argument to all finitely many multiplicity patterns. Working over the function field of projective directions gives the assertion at the generic point of the target hyperplane, and spreading out gives one dense Zariski open. In particular the argument includes the forced equality \(a_1^2=a_2^2\) for two equal-sized target blocks. It requires no independence of the square roots.

## Counting the sheets and the trace-zero correction

For each fixed \(J\) the square-root algebra \(R=\mathbb C[D,w_j:j\in J]/(w_j^2-c_j^2-4D)\) is free of rank \(2^{|J|}\) over \(\mathbb C[D]\). Multiplication by \(2D-\sum k_jw_j\) has determinant equal to the product over the \(2^{|J|}\) independent sign choices, including repeated factors when appropriate. The product is a polynomial of degree exactly \(2^{|J|}\). Each factor has leading term \(2D\) at infinity because each radical grows as \(D^{1/2}\). The elementary divisor theorem over \(\mathbb C[D]\) identifies the degree of the determinant with the total length of the quotient by this multiplication. Thus there is no uncounted contribution at infinity.

At \(D=0\), the choices of \(w_j\) are \(\epsilon_jc_j\) for \(j\in J\). Since \(\sum m_jc_j=0\) is the single linear relation at a generic target, a branch contributes at zero precisely when its signed coefficient vector, extended by zeros outside \(J\), is proportional to \((m_j)_j\). If \(J\ne\varnothing\), this requires \(J\) to contain every block, the ratios \(k_j/m_j\) to be equal, and all signs to agree. There are exactly two such branches for each eligible type. Their zeros are simple: the derivative of \(2D-\sum k_jw_j\) is \(2-2\sum k_j/w_j\), and at zero the second summand scales inversely with \(\tau\). If all \(k_j=0\), the nominal degree one comes entirely from \(2D=0\) and must be removed. The discriminant argument proves that every surviving root counted with its own sign data gives a distinct reduced point of (2) on the specified generic open.

Summing the nominal degrees over all \(p_j\) gives \(\prod(m_j+1)\): each block contributes two signs for an unbalanced choice, and one choice in the balanced case. Write \(b=\gcd(m_1,\dots,m_\ell)\). A common positive imbalance ratio is equivalent to \(p_j/m_j=a/b\) for an integer \(0\le a<b/2\). There are \(\lceil b/2\rceil\) such choices. The all-balanced choice exists precisely when \(b\) is even. The total correction is
\[
 2\lceil b/2\rceil+\mathbf 1_{2\mid b}=b+1.
\]
The remaining solutions have exactly \(N\) determinant-one lifts each. This proves the formula for all classes.

For regularity, the eigenvalues in different target blocks are disjoint, since \(c=x-D/x\) has one value for a given nonzero \(x\). A generic solution is regular exactly when every used eigenvalue has multiplicity one. Thus \(m_j\le2\), all doubles must be balanced and every singleton has \(k_j=1\). If there is a double and a singleton, the trace-zero correction cannot occur because the signed coefficient vector vanishes on that double. If all blocks are doubles, all \(k_j=0\) and no regular solution survives. If all are singletons, the two signed zero branches are removed. This proves the regular counts.

## Relation to the complex Kuramoto equations

With labeled torus coordinates \(t_i\) the defining equation is \(c_i=\sum_j(t_i/t_j-t_j/t_i)\). Setting \(t_i=e^{\mathrm i\theta_i}\) identifies it up to scale with the algebraic complexification of the uniformly coupled complete-graph Kuramoto equilibrium equations. Common multiplication of all \(t_i\) is the complexified common phase shift. Imposing determinant one contributes the \(N\) lifts above. For repeated frequencies our count also takes permutations within each group of equal frequencies into account.

The same argument gives a direct check in the oscillator convention, keeping all \(N\) coordinates labeled and dividing by common scalar. Introduce one square root for each coordinate, including distinct labels of the same frequency. The sign norm has degree \(2^N\). A signed sheet contributes at zero exactly when the numbers of minus signs in the frequency groups are \(a m_j/b\) simultaneously for some \(0\le a\le b\). Those sheets have simple zeros by the same scaling argument. Thus the labeled count is
\[
 2^N-\sum_{a=0}^{b}\prod_j {m_j\choose a m_j/b}.
\]
For two equal groups of size \(m\), Vandermonde's identity gives \(2^{2m}-{2m\choose m}\). Corollary 4.9 of Coss and collaborators obtains this very number as the maximum of physically real equilibria on an explicit interval of uniform coupling and opposite frequencies. For \(m=2\), there are ten labeled classes modulo common phase; the group-theoretic count for \(SL_4\) is twenty-four after quotienting within the two blocks and imposing determinant one. The permutation action has stabilizers, so its quotient cannot be computed by uniform division by \(m!^2\). [Coss–Hauenstein–Hong–Molzahn, §4.3](https://arxiv.org/pdf/1705.06568)

Coss, Hauenstein, Hong and Molzahn derive scalar radical equations in Theorem 2.2 for real centered nonzero frequencies and positive rank-one coupling. Proposition 4.1 proves degree \(2^N\) for their sign product and exhibits the factor \(R^2\). Corollary 4.4 gives \(2^N-2\) generic complex solutions of their polynomial system modulo common phase shift in their parameter family. Our proof verifies the specialization to fixed uniform coupling. Their Theorems 4.6 and 4.12 count real equilibria in particular symmetric frequency configurations. The block correction \(b+1\), regularity test and conjugacy quotient here use the generic frequency stratum with prescribed arbitrary multiplicities. Ha and Kang also treat repeated frequencies for two groups and prove convergence to specified real two-cluster configurations. We found no statement of the general multiplicity-orbit formula in these sources. Literature priority is unverified. [Coss–Hauenstein–Hong–Molzahn, §§2 and 4](https://arxiv.org/pdf/1705.06568) · [Ha–Kang](https://doi.org/10.1090/S0033-569X-2013-01302-0) · [Kostant–Michor](https://arxiv.org/abs/math/0109066)
