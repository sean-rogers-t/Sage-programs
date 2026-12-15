# Regular conjugacy classes over a generic adjoint Springer–Cayley target in type A

Fix \(G=SL_N(\mathbb C)\), \(N\ge2\), with its adjoint generalized Cayley map. A semisimple target \(h\) with distinct eigenvalues on prescribed blocks has centralizer \(K=S(\prod GL_{m_i})\). Generic means on a dense open of the center of this Levi with precisely this centralizer. Count regular elements of the actual group fiber up to \(K\)-conjugacy.

**Theorem.** If there are \(s\ge1\) singleton blocks and \(d\) double blocks, with \(N=s+2d\), the number of classes is
\[
 N_{\mathrm{reg}}(s,d)=
 \begin{cases}N\,2^s&d>0,\\ N(2^N-2)&d=0.\end{cases}
\]
For all remaining proper type A Levis it is zero. In particular the generic degree of the adjoint generalized Cayley map on \(SL_N\) is \(N(2^N-2)\). The generic finite quotients here are reduced. The formula for a fixed target counts its distinct labeled target eigenspaces; conjugation within its centralizer cannot exchange two blocks with different target eigenvalues. [Earlier occupancy theorem](QUADRATIC_BRANCHING_FIBERS.md) · [Independent character proof](SL_ADJOINT_COUNT_CHARACTERS.md)

## Derivation from the defining matrices

Write \(A=\operatorname{tr} g,\ B=\operatorname{tr}g^{-1}\). The trace of the adjoint action paired with \(\operatorname{ad}X\), computed on \(\mathrm{End}(\mathbb C^N)\), gives
\[
 2N\theta(g)=Bg-Ag^{-1}.
\]
The scalar summand contributes zero and the right side is traceless. Denote by \(c_j\) and \(b_i\) the eigenvalues of \(2Nh\) on the singletons and doubles. Thus \(\sum_j c_j+2\sum_i b_i=0\). A solution commutes with \(h\), hence preserves every block.

For a generic target \(P=AB\) is nonzero on every solution. If both traces vanish the target is zero. If only \(A\) vanishes, \(g=(2Nh)/B\), which forces \(\operatorname{tr}((2Nh)^{-1})=1\). If only \(B\) vanishes the analogous value is \(-1\). Generic targets are invertible and avoid both equalities by rescaling along their central stratum. This excludes the exceptional loci before choosing a normalization.

On a block with target \(c\), the scaled matrix \(X=Bg\) satisfies \(X^2-cX-P=0\). A regular double block is cyclic and must have precisely this characteristic polynomial. There is one such conjugacy class, including the cyclic Jordan representative at a repeated root. A larger regular block is impossible. On singleton \(j\) write the eigenvalue \(x_j=(c_j+y_j)/2\). The entire trace equation becomes
\[
  y_j^2=c_j^2+4P,\qquad \sum_j y_j=2P. \tag{1}
\]
Indeed \(\operatorname{tr}X=\sum_i b_i+\sum_j x_j=P\). With only double blocks this forces \(P=0\), excluding that pattern. Distinct blocks cannot share an eigenvalue of \(X\), since \(x-P/x\) recovers the target eigenvalue.

Conversely assemble the singleton values and cyclic double companions into \(X\). It is invertible, \(\operatorname{tr}X=P\), and from \(X-PX^{-1}=2Nh\) one obtains \(\operatorname{tr}X^{-1}=1\). The determinant-one condition reads
\[
 B^N=\det X=(-P)^d\prod_j x_j .
\]
Its \(N\) distinct solutions give \(g=X/B\) with both traces correct. Distinct choices of \(B\) give distinct classes, since \(B=\operatorname{tr}g^{-1}\). Product-block conjugacy agrees with determinant-one Levi conjugacy, by adjusting a conjugator with a scalar. This proves both directions and explains the factor \(N\).

## Degree and boundary of the scalar equation

The algebra before imposing the sum in (1) is free over \(\mathbb C[P]\) of rank \(2^s\), with basis the squarefree monomials in the \(y_j\). The determinant of multiplication by \(2P-\sum_jy_j\) is
\[
 \prod_{\epsilon\in\{\pm1\}^s}
 \left(2P-\sum_j \epsilon_j\sqrt{c_j^2+4P}\right).
\]
It lies in \(\mathbb C[P]\) and has degree \(2^s\), since the square roots grow only as \(P^{1/2}\) at infinity. This product remains the determinant when some radicands coincide. Smith normal form over \(\mathbb C[P]\) identifies its degree with the total length of the affine solution scheme. Distinct sign choices need not give distinct values of \(P\).

At \(P=0\) the possible points have \(y_j=\epsilon_j c_j\). When \(d>0\), the singletons range independently, so a generic target has no vanishing signed sum. For \(d=0\), their sum is zero. Precisely the two uniform sign choices vanish generically, since every other sign vector cuts out a further hyperplane in the trace-zero space. At either of these two points the square-root equations solve locally for \(y_j\). The derivative of the sum equation there is \(2-2\sum_j1/y_j\), nonzero after generic scaling. Hence the two removed points each have length one. The same argument works for \(N=2\) even though the two radicands are identical. Removing the boundary before multiplying by \(N\) gives the stated formula.

For a direct reducedness check, write all scaled targets on a generic ray as \(c_j=t a_j,\ b_i=t e_i\). With \(P=t^2u,\ y_j=t v_j\), the equations at \(u\ne0\) give
\[
 v_j^2=a_j^2+4u,\qquad t=\frac{\sum v_j}{2u}.
\]
Outside the finitely many singleton discriminants the curve of square roots is finite étale over the open \(u\)-line, even if disconnected. Each nonconstant component maps separably to the \(t\)-line. Constant components contribute at most finitely many \(t\). The finitely many excluded \(u\ne0\), including all double discriminants \(b_i^2+4P=0\) in scaled form, give finitely many further \(t\) to remove. Apply this over the algebraic closure of the function field of the projective space of target directions. This proves geometric reducedness and simple block roots at the generic target, hence on a dense open. No assumption of semisimplicity entered the calculation.

## Counts including nonregular elements

For arbitrary proper target multiplicities \(m_1,\ldots,m_\ell\), the same calculation gives the number of **all** \(K\)-classes in the generic fiber:
\[
 N\left(\prod_i(m_i+1)-\gcd(m_1,\ldots,m_\ell)-1\right).
\]
One proof sums over the two possible spectral multiplicities in each block. An independent Burnside count instead labels all eigenvalue slots and takes the quotient by permutations within each block. There are \(\prod_i(m_i+1)\) sign orbits. At the discarded trace product \(P=0\), every block must have the same fraction of plus signs. Exactly \(\gcd(m_1,\ldots,m_\ell)+1\) fractions occur, including zero and one. After generic scaling each removed solution has length one. All surviving quadratic discriminants are units, so every solution is semisimple. In the actual fiber the two spectral projectors in a block are complementary idempotents. With ranks fixed they parametrize a smooth homogeneous space. The note also gives the numbers by centralizer profile and the resulting orbit dimensions. For block sizes \((2,1),(2,2),(3,1)\), an exact check of the permutation-fixed original torus equations gives respectively \(12,24,24\) total classes. [Multiplicity proof](SL_ADJOINT_ALL_ORBITS.md) · [Burnside and scheme-theoretic proofs](SL_ADJOINT_COUNT_CHARACTERS.md) · [Exact checks](tools/check_sl_adjoint_orbit_counts.py)

## Independent verification and published inputs

The second derivation works directly on the Levi quotient, with singleton coordinates and a trace and determinant for each double block. It differentiates \(\chi_{\mathrm{Ad}}=AB-1\). Its remaining equations form a Gröbner basis with leading terms \(y_1^2,\ldots,y_s^2\). The squarefree standard monomials give length \(2^s\); the determinant of the quadratic Jacobian verifies the two subtracted lengths on the torus. The sample checker computes the quotient lengths over \(\mathbb Q\) from the original trace and determinant equations, before either reduction. It returns \(4,18,56\) on the \(SL_2,SL_3,SL_4\) tori and \(6,16,10,40\) for \((s,d)=(1,1),(2,1),(1,2),(3,1)\). These are arithmetic controls for the two arbitrary-rank proofs. [Character proof](SL_ADJOINT_COUNT_CHARACTERS.md) · [Sage checker](tools/check_sl_adjoint_orbit_counts.py)

Kostant–Michor construct the generalized Cayley map and identify its group and adjoint-quotient generic degrees. There is also a prior enumerative result for the torus equations. On eigenvalues \(t_i\) the target is proportional to \(\sum_j(t_i/t_j-t_j/t_i)\). Modulo common scaling these are the complexified all-to-all Kuramoto equilibrium equations at uniform coupling. Coss, Hauenstein, Hong and Molzahn give the signed polynomial and a generic complex count \(2^N-2\) modulo shifts for rank-one couplings (Proposition 4.1 and Corollary 4.4). The proof above verifies the fixed uniform coupling and the \(N\) determinant-one lifts, and treats repeated target eigenvalues and regularity in their blocks. No priority claim is made for the mixed-block formula. [Kostant–Michor](https://arxiv.org/abs/math/0109066) · [Coss–Hauenstein–Hong–Molzahn](https://arxiv.org/abs/1705.06568)
