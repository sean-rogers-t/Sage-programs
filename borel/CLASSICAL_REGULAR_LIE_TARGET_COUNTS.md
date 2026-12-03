# Counting points above regular Lie targets with prescribed eigenvalue multiplicities

Let \(G\) be a simple, simply connected classical group over \(\mathbb C\). Keep the adjoint generalized Cayley map. Write \(H=h+e\), where \(h\) is semisimple and \(e\) is principal nilpotent in each simple factor of its Lie centralizer. This is exactly the condition that \(H\) be **regular in the Lie algebra**. Fix the eigenvalue multiplicities of \(h\), and vary its distinct eigenvalues generically within that stratum. The actual fiber over \(H\) is a finite reduced set. The formulas below give its number of individual group points, so they also count the conjugacy classes under the target centralizer.

Kostant and Michor prove compatibility of semisimple parts, the isomorphism on the unipotent cone under their differential hypothesis, and the cardinality \(|Z(G)|\) above a principal nilpotent target for irreducible representations. The endpoint \(h=0\) here is their published Corollary 4.7. The formulas address the intermediate strata with nonzero semisimple part. [Kostant–Michor, §§4.6–4.13](https://arxiv.org/pdf/math/0109066)

## Formulas

* In \(SL_N\), suppose \(h\) has \(\ell\ge2\) distinct eigenvalues of multiplicities \(b_i\). Then the number is \(N(2^\ell-2)\). On a fixed primary eigenspace the nilpotent part of \(H\) has one Jordan block of size \(b_i\). The answer depends on the number of distinct eigenvalues, independently of the positive sizes \(b_i\).
* For B, C and D let \(\ell\) be the number of nonzero opposite pairs of eigenvalues, with positive-block dimensions \(b_1,\ldots,b_\ell\), and \(s=\#\{i:b_i=1\}\). Write the dimension of the zero-target primary space of \(H\) as \(2m+1\) in B, \(2m\) in C or D. Use the following formulas for \(h\ne0\), so \(\ell>0\).
* In \(Sp_{2n}\), the count is \(4^\ell\) if \(m=0\), and \(2\cdot4^\ell\) if \(m>0\).
* In \(\operatorname{Spin}_{2n+1}\), it is \(2(4^\ell-s\,2^\ell)\).
* In \(\operatorname{Spin}_{2n}\), \(n\ge4\), define \(E_i(t)=\#\{(\epsilon_j)_{j\ne i}\in\{\pm1\}^{\ell-1}:\sum_{j\ne i}\epsilon_j b_j=t\}\). For \(m=0\) the count is
\[
 2\left(4^\ell-s\,2^\ell-2\sum_{i:b_i=1}E_i(0)\right).
\]
For \(m\ge2\) it is
\[
 4\left(4^\ell-s\,2^\ell-2\sum_{i:b_i=1} E_i(m)\right).
\]
The generic Levi-center convention in D absorbs \(SO_2\) into the nonzero singleton blocks. If a semisimple target is prescribed to have a two-dimensional zero space, that is a further specialization inside such a Levi center; it is outside this generic-Levi formulation.
* For \(h=0\) and \(H\) principal nilpotent the published counts are \(N,2,2,4\) in A, B, C, D respectively. The same formal inverse argument below verifies the endpoint directly in the defining matrices.

### A forced two-dimensional zero primary space in even type

One can prescribe the additional slice \(m=1\) in D explicitly. The residual \(SO_2\) is a torus and its Lie nilpotent part is zero. In an ordered split torus its group coordinate \(v\) can be \(+1,-1\), or either of the distinct roots of \(v+v^{-1}=\tau\). These alternatives do not meet at the generic target. Put \(E(t)=\#\{\epsilon\in\{\pm1\}^\ell:\sum_i\epsilon_i b_i=t\}\). The total number of actual Spin points on this slice is
\[
 4\left(4^\ell-s2^\ell-2\sum_{i:b_i=1}E_i(1)\right)
 +4\left(4^\ell-2^\ell-2E(0)\right).
\]
The first summand counts \(v=\pm1\) by the same fixed-sign formula. For each moving root the residual trace is \(\tau\), so the trace equation is \(\sum b_i x_i=0\). A branch with some large or small root has nonzero slope; the \(2^\ell\) branches with only sign roots have no pole. Of these, exactly \(E(0)\) have zero constant term. Their next nonzero term has order two by independence of the nonzero \(L_i\). The count per moving residual orientation is \(4^\ell-2^\ell-2E(0)\). There are two orientations in the fixed \(SO_2\) torus and two Spin lifts. For \(D_5\) with four generic nonzero singleton eigenvalue pairs and one zero pair this gives 1584 actual points, as compared with the generic degree 1608. The difference of 24 agrees with the independent [toric boundary calculation](D_ADJOINT_TORUS_DEGENERATION.md).

## Why a spectral choice gives just one actual group point

In the defining matrices the Cayley map is a Laurent polynomial in \(g\) with scalar trace coefficients. In particular \(g\) commutes with \(H\) before evaluation at any point, and preserves every generalized primary summand scheme-theoretically. Every preimage is regular, since \(Z_G(g)\subseteq Z_G(H)\) and the latter has dimension the rank.

On an eigenspace of \(H\) with nonzero eigenvalue and one Jordan block, its endomorphism centralizer is \(\mathbb C[J]/(J^{b_i})\), \(J\) the single nilpotent Jordan block. Any solution has just one eigenvalue \(u\) on this summand. Holding the global scalar trace fixed, the scalar map there is a Laurent function \(f(u)\). If \(f'(u)\ne0\), there is a unique solution to \(f(g)=h_i I+J\) above that eigenvalue, obtained by the truncated Taylor series of the local inverse of \(f\). Its trace and inverse trace are exactly those of the scalar solution of multiplicity \(b_i\); only the constant Taylor coefficient contributes to those traces. The complementary opposite primary summand in the form-preserving groups is the inverse transpose. Thus the semisimple eigenvalue packet used here assigns the entire \(b_i\)-dimensional block to **one** spectral root. This differs from selecting \(b_i\) distinct roots for a regular source above a *semisimple* target.

In B and C the residual principal nilpotent has a single Jordan block (plus the trivial zero-space case). Thus a commuting residual group element has just one eigenvalue \(\eta\). The form forces \(\eta=\pm1\); odd orthogonal determinant one forces \(+1\). In D the residual principal nilpotent partition is \((2m-1,1)\). Its two Jordan sizes are distinct when \(m\ge2\). Any nonsign eigenpair of a commuting semisimple matrix would give dual generalized spaces on which \(H\) has identical Jordan sizes, impossible here. Splitting the two odd Jordan sizes between \(+1,-1\) would give negative determinant, so its semisimple part is again one sign. These arguments determine the alternatives even when the centralizer of the residual matrix has more entries than polynomials in \(H\).

Write the orthogonal/symplectic scalar map in the scaled form \(f_\tau(u)=(\tau-u-u^{-1})(u-u^{-1})\). Its value on a nonzero target block is \(L_i\), and its value at each sign is zero. The [spectral discriminant lemma](SPIN_ADJOINT_BLOCK_COUNTS.md) applies to the eigenvalue packet with one root used \(b_i\) times and a scalar residual sign: for generic \(L_i\) no quartic has a repeated root at a solution. Also \(\tau=\pm2\) cannot occur. At any nonzero fixed \(\tau\), holding the other \(L_j\) fixed while varying \(L_i\) would force a single chosen \(u+u^{-1}\) in that block to be constant, which is impossible. Thus \(f_\tau'(\eta)\ne0\). The same unique Taylor inverse works on the entire residual space, including the case of two Jordan sizes in D. The adjoint of the resulting matrix is its inverse, since \(f_\tau(u^{-1})=-f_\tau(u)\) and \(H\) is skew-adjoint. Its trace is \(\eta\) times its dimension.

The scalar equations are reduced by the [all-profile trace-divisor proof](SPIN_ADJOINT_BLOCK_COUNTS.md) and [symplectic proof](SP_ADJOINT_BLOCK_COUNTS.md). The Taylor inverses also prove the assertion about the original schemes: over a local Artin base the chosen roots lift étale-locally, and expansion around each invertible derivative is unique. The trace of the inverse polynomial applied to a fixed Jordan matrix is still its constant term times the dimension. Consequently no extra infinitesimal group directions appear beyond the already reduced scalar packet. In Spin each matrix point has exactly two distinct lifts; there is no conjugacy identification of these for this target. Indeed the matrix centralizer of \(H\) acts on the residual space with only one signed generalized eigenspace of \(g\), so the determinant character responsible for interchanging Spin lifts in the semisimple-target calculation is trivial. Every point is fixed under the target centralizer.

## Counting the scalar packets

In \(SL_N\) the two traces can be normalized exactly as in the [type A matrix proof](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md). The exceptional one-zero-trace choices require \(\sum b_i/c_i=\pm1\), generically excluded, where \(c_i=2Nh_i\). In the normalization \(P=\operatorname{tr}g\operatorname{tr}(g^{-1})\), the unknowns obey \(y_i^2=c_i^2+4P,\ \sum b_i y_i=2P\). The norm has degree \(2^\ell\) irrespective of the weights \(b_i\). At \(P=0\) only the two uniform signs are present generically by \(\sum b_i c_i=0\), both of length one by generic scaling. The scaled one-dimensional square-root argument excludes double scalar roots and leaves reduced finite spectra even with coincident squared target values. The determinant has \(N\) distinct roots. This gives \(N(2^\ell-2)\). When \(h=0\), \(g\) has one central eigenvalue \(\zeta^N=1\). The two traces are \(N\zeta,N/\zeta\), the derivative is nonzero at \(\zeta\), and the truncated inverse gives its one lift.

In B/C/D there are four choices of root **per block**. For a regular Lie target the \(b_i\) now weight those roots in the trace sum. In C every one of the \(4^\ell\) branches has a pole of order one at infinity, and the residual signs give the stated factor. In B/D there is a leading-order cancellation only when exactly one root near infinity or zero contributes with weight one; thus this block must be a singleton, and every other root must be near a sign. This removes \(s2^\ell\) poles. The next coefficient is the residual trace plus \(2\sum_{j\ne i} \epsilon_j b_j\). It is always odd in B. In D it is zero in \(2\sum_{i:b_i=1}E_i(-\eta m)\) choices: the factor two is the large versus small root on the chosen singleton. Each has a simple zero at infinity; the coefficient of \(1/\tau\) there is the nonzero target \(L_i\) up to sign. Subtract these zeros and use \(E_i(-m)=E_i(m)\). The Spin factor is two in both types and the two nonempty residual signs in D give the second factor of two.

For an independent infinite-family check take one nonzero block of arbitrary size \(b\). If the residual trace is \(R\), one has \(\tau=\epsilon(bx+R)\), \(\epsilon=+1\) in B/D and \(-1\) in C. The original target equation is
\[
 L=(\epsilon b-1)(u^2-u^{-2})+\epsilon R(u-u^{-1}).
\]
On \(\mathbb G_m\) its degree is four whenever \(\epsilon b\ne1\), and degree two for \(\epsilon b=1,\ R\ne0\). The latter occurs for an orthogonal singleton with nonzero residual trace. Determinant and residual sign choices then give precisely the formulas above. This check uses the defining matrix directly and never constructs a quartic subset-sum norm. At the principal nilpotent endpoint the only residual traces are \(\eta\dim V\) and \(\tau=\epsilon\eta\dim V\) makes the inverse derivative nonzero in all simple ranks in question. [Published principal nilpotent endpoint](https://arxiv.org/pdf/math/0109066#page=15)

Sixteen exact nilpotent matrix inversions in the two sign conventions, through Jordan block size eight, recover the full defining-matrix equations and the global scalar trace. [Sage verification](tools/audit_classical_translated_orders.py)
