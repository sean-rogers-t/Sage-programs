# Exact local nilpotency at every Jordan orbit of a classical adjoint collision

Work in the transverse scheme of the [residual collision theorem](CLASSICAL_ADJOINT_RESIDUAL_COLLISION.md),
\[
 X\in\mathfrak{so}(V)\ \text{or}\ \mathfrak{sp}(V),\qquad X^3=zX,\qquad
 \operatorname{tr}(X^2)=\kappa z,
\]
where \(\kappa\) is a negative even integer. Let \(3^a2^b1^c\) be the Jordan partition at a geometric point \(X_0\). The nilpotency index of \(z\) in its local ring is exactly
\[
 \boxed{1+\lfloor b/2\rfloor+\lfloor c/2\rfloor.}
\]
The statement includes index one, meaning \(z=0\). The [test families and smoothness argument](CLASSICAL_RESIDUAL_JORDAN_SMOOTHNESS.md) show that the points of index one are smooth and compute the matching lower bound for every partition. We prove the upper bound directly in the actual completed local ring. Completion is faithfully flat and preserves the order of the element in its local ring. The program's étale and smooth factors and the finite étale spin isogeny likewise preserve this index.

## Remove the free three-chains

Choose primitive vectors for all \(a\) three-chains, so their chains span a nondegenerate subspace over the residue field, as permitted by the compatible Jordan decomposition. Lift the vectors and take their spans together with their \(X,X^2\) images. Nakayama and the lifted Gram determinant give a free nondegenerate direct summand. The equation \(X^3=zX\) makes it invariant. In this chain basis its squared trace is \(2az\) and its trace is zero. The orthogonal complement is invariant and free. Thus we may work on the rank \(2b+c\) complement with
\[
 X^3=zX,\qquad \operatorname{tr}X=0,\qquad
 \operatorname{tr}X^2=(\kappa-2a)z .
\]

## An exact matrix chart and a determinant identity

Lift primitive vectors \(U\) for the \(b\) remaining two-chains. The columns \(U,XU\) extend to a basis by appending \(c\) further columns \(E\). If the \(XU\)-component of \(XE\) is \(G\), replace \(E\) by \(E-UG\). This does not change the \(XU\)-coefficient of a vector on converting its coordinates to the new basis; the \(X\)-image of the new final columns has zero \(XU\)-component. In this basis
\[
 X=\begin{pmatrix}0&A&D\\ I&B&0\\0&C&F\end{pmatrix}.
\]
The form matrix need not be constant in this chart. The following derivation uses only matrix identities and the trace. Applying \(X^3=zX\) to the first and final columns gives
\[
 A=zI-B^2,\qquad DC=B^3-zB,\qquad CD=zF-F^3,\qquad CB=-FC,\qquad BD=-DF.
\]
Take \(S_j=\operatorname{tr}F^j-(-1)^j\operatorname{tr}B^j\). Cyclically tracing \(B^{j-1}DC\) and moving \(C\) past the powers of \(B\) gives \(S_{j+2}=zS_j\) for \(j\ge1\). Also \(S_1=0,\ S_2=(\kappa-2a-2b)z\), since \(\operatorname{tr}X^2=2\operatorname{tr}A+\operatorname{tr}B^2+\operatorname{tr}F^2\). The determinant–trace identity over the characteristic-zero completed local ring therefore yields the formal identity
\[
 \frac{\det(I-tF)}{\det(I+tB)}
   =\exp\left(-\sum_{j\ge1}\frac{S_j}{j}t^j\right)
   =(1-zt^2)^{\kappa/2-a-b}.
\]
Set \(H=a+b-\kappa/2\), a positive integer at least \(b+1\). Rearrangement gives an exact polynomial identity. Taking its even-in-\(t\) part and setting \(u=t^2\) gives
\[
 Q(u)=P(u)(1-zu)^H,\qquad Q(0)=P(0)=1,\quad
 \deg Q\le j=\lfloor b/2\rfloor,\quad \deg P\le k=\lfloor c/2\rfloor .
\]
No parity assumption about the two auxiliary matrices \(B,F\) is required.

## Vanishing from a binomial determinant

Write \(P=\sum_{\ell=0}^k p_\ell u^\ell\). For \(i=j+1,\dots,j+k+1\), multiply the vanishing coefficient of \(u^i\) on the right by \(z^{j+k+1-i}\). This gives a homogeneous linear system on the \(k+1\) elements \(p_\ell z^{j+k+1-\ell}\), with coefficient matrix, up to invertible row and column signs,
\[
 \left({H\choose j+1+r-\ell}\right)_{0\le r,\ell\le k}.
\]
Coefficients with indices outside \([0,H]\) are zero. This integer matrix has positive determinant. Represent its entries as the numbers of paths from \((0,\ell)\) to \((H,j+1+r)\) with steps \((1,0),(1,1)\). Expanding the determinant, intersecting path families cancel by interchanging tails at the first intersection. A disjoint family must preserve vertical order, and at least one such family exists: move all paths upward for the first \(j+1\) steps and then horizontally, using \(H\ge j+1\). Consequently \(p_0 z^{j+k+1}=0\), as claimed. This proof includes zero-size blocks and \(b=0\) or \(c=0\).

The [independent lower-bound construction](CLASSICAL_RESIDUAL_JORDAN_SMOOTHNESS.md) gives \(z^{j+k}\ne0\) on a test family specializing to the given point. Its sign-invariant square algebra is free over \(\mathbb C[z]\) before imposing the linear trace, and its permutation-invariant quotient is \(\mathbb C[z]/z^{j+k+1}\). This witnesses the precise upper bound. The form-parity assumptions there are the usual Jordan rules. The upper-bound computation itself applies to any trace-zero representation satisfying the displayed cubic, with the compatible lifted triples and the indicated negative integral trace exponent.

## Generic multiplicity of each collision component

The result also detects whether the nonreduced structure survives at the generic point of the collision component. For the alternating form, write \(\dim V=2k,\ k=3q+r,\ 0\le r<3\). The maximal partition is \(3^{2q}2^r\). For the symmetric form write \(\dim V=3a+r,\ 0\le r<3\); the maximal partition is \(3^a1^r\). In each case these are the unique partitions dominating all partitions allowed by the parity conditions and upper part size three. By the classical dominance order on orbit closures the indicated orbit is dense. In orthogonal type it contains odd parts whenever the active space is nonzero, so is a single connected-group orbit. The local scheme at a general point of its closure has transverse length **one if \(r=0,1\)** and **three if \(r=2\)**. This gives the multiplicity of the component of the actual fiber. Even when the generic point is reduced, lower-dimensional Jordan orbits can carry the nilpotents above. [Kraft–Procesi, *On the geometry of conjugacy classes in classical groups*](https://www.math.utah.edu/~ptrapa/math-library/kraft-procesi/kraft-procesi.pdf)

For the length assertion, splitting the nondegenerate length-three summands can be done smoothly in families. On a fixed nondegenerate three-chain space take \(J(z)\) to be the fixed skew three-chain deformation of the [lower-bound construction](CLASSICAL_RESIDUAL_JORDAN_SMOOTHNESS.md). Conjugate \(J(z)\oplus Y\) by the isometry group as \(Y\) varies over the residual complement with trace coefficient \(\kappa'=\kappa-2a_3\), where \(a_3\) is the number of removed chains. This map is formally smooth over the chosen Jordan point. Indeed for a small Artin extension, lift primitive vectors of the chains that had been selected modulo the extension ideal. Their generated span is invariant, nondegenerate and free. The map from the fixed reference chains to these lifted chains in companion bases intertwines \(J(z)\) and the lifted \(X\). Its Gram correction \(P^*P\) reduces to the identity, commutes with \(J(z)\), and admits the finite binomial inverse square root. This gives a lifting isometry on the chain space. Lift the complementary isometry using its nondegenerate form and the same Gram correction. The transported complementary operator is a lift of \(Y\) and has the required trace. This proves the lifting property, also for the special orthogonal group at the identity component. Thus the local comparison is up to smooth variables and preserves generic length.

For \(r=0,1\), smoothness follows from the earlier formal argument for \(d=0\). If the remainder in symmetric type is two one-chains, the complement is a skew two-dimensional matrix. It is determined by one parameter \(w\) with \(Y^2=-w^2I\). The equations \(Y^3=zY,\ \operatorname{tr}Y^2=\kappa'z\) give exactly \(w^3=0\), since \(\kappa'<0\).

For two symplectic two-chains one remains in \(Sp_4\) with Jordan point \(X_0=\left(\begin{smallmatrix}0&0\\I&0\end{smallmatrix}\right)\). Take the affine transverse slice
\[
 X=\begin{pmatrix}B/2&A\\I&B/2\end{pmatrix},
 \qquad B^t=-B,\qquad A^t=A
\]
in the standard symplectic basis. Its tangent space complements the orbit directions: commutators with \(X_0\) have diagonal blocks \(S,-S\) with \(S\) symmetric, and arbitrary symmetric lower-left block. Conjugation of the slice therefore gives a smooth chart after base change to the actual equations, including \(z\). The lower-left block of \(X^3=zX\) eliminates \(A=zI-3B^2/4\). The remaining matrix equation is \(B^3=zB\), since the eliminated \(X\) satisfies \(X^2-BX+(B^2-zI)=0\) with \(B\) acting on both slots. The trace equation gives \(B^2=(2-\kappa'/2)zI\), using that \(B\in\mathfrak{so}_2\) has scalar square. Expressing \(B\) by its single parameter \(w\) again gives exactly \(\mathbb C[[w]]/(w^3)\). In both length-three cases \(z\) has order two, illustrating the difference between the local nilpotency of this trace coordinate and the multiplicity of the full scheme. In particular, the nilradical is \( (w)\) whereas \(z\) generates \( (w^2)\); killing the trace parameter alone leaves a double component. Four computations from the original slice equations and 180 small binomial determinants corroborate the argument. [Exact slice checks](tools/check_jordan_local_order.py)

## Which moving spectral configurations can limit to this Jordan point?

The same local computation gives a sharp deformation criterion for the transverse model with an arbitrary complex coefficient \(\kappa\). Keep \(X^3=zX\) and \(\operatorname{tr}X^2=\kappa z\), and fix the geometric point \(3^a2^b1^c\) at \(z=0\). There is a one-parameter arc through the point with \(z\ne0\) generically if and only if
\[
 \kappa/2\in\{a+\lceil b/2\rceil,\ldots,a+b+\lfloor c/2\rfloor\}.
\]
For every other \(\kappa\), the local nilpotency index remains \(1+\lfloor b/2\rfloor+\lfloor c/2\rfloor\). The moving points are semisimple, since their cubic has three distinct roots. This criterion concerns the exact residual model; the present adjoint Springer–Cayley maps supply the specific negative coefficients above.

For the proof let \(j=\lfloor b/2\rfloor,\ k=\lfloor c/2\rfloor,\ s=j+1\). The formal power series identity \(Q=P(1-zu)^H\) still holds for \(H=a+b-\kappa/2\). Its binomial determinant is
\[
 \det\left({H\choose s+i-l}\right)_{0\le i,l\le k}
 =\prod_{i=0}^{k}\frac{\binom{H+i}{s}}{\binom{s+i}{s}}.
\]
Negative lower indices on the left mean zero. To verify it, first take a sufficiently large integer \(H\) and factor \(H!/[(s+i)!(H+k-s-i)!]\) out of row \(i\). The remaining column polynomials are \(x^{\underline l}(H+k-x)^{\underline{k-l}}\), evaluated at \(x=s+i\); the underline denotes falling powers. Their determinant is unchanged by shifting this consecutive evaluation set to \(0,\ldots,k\), since the determinant is a constant times the Vandermonde. The shifted matrix is triangular with diagonal \(i!(H+k-i)!/H!\). Restoring the row factors gives the formula, which extends to every complex \(H\) by polynomial identity. Its zeros are precisely \(H=-k,\ldots,j\). Outside this range the upper-bound calculation applies unchanged.

In the lower-bound test family let \(\gamma=\kappa/2-a-b+j\). Its permutation-invariant trace equation has coefficient \(\prod_{i=0}^{j+k}(\gamma-i)\) at \(z^{j+k+1}\). If \(\gamma\notin\{0,\ldots,j+k\}\), the test ring is supported at the origin and \(z^{j+k}\ne0\). If \(\gamma\) is an integer in this range, set \(z=t^2\) and prescribe exactly \(\gamma\) of the normalized square variables to be \(z\), the others to be zero. Undo the replacement of the double-chain squares \(y\mapsto z-y\), take the resulting \(\pm t\) or zero Cartan entries, and use the explicit triple, double and single matrices of the test family. This gives a polynomial arc with closed point \(X_0\) and \(z\ne0\) for \(t\ne0\). Thus each integer in the criterion occurs. At every other coefficient the proved local nilpotency excludes even a formal arc of the indicated kind.
