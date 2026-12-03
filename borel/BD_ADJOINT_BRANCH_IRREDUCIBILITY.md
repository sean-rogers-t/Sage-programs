# The effective orthogonal adjoint branch hypersurface is irreducible

For every simple type \(B_n\) with \(n\ge2\) and \(D_n\) with \(n\ge4\), the normalized effective adjoint torus cover of the labeled Cartan has **one irreducible branch divisor**. The generic inertia is a single transposition by the [orthogonal monodromy theorem](BD_ADJOINT_MONODROMY.md). In odd type \(D\) some inverse points leave the torus over the coordinate hyperplanes, but their effective ramification index is one; these hyperplanes do not add a branch divisor. [Boundary calculation](D_ADJOINT_TORUS_DEGENERATION.md)

## A uniform argument in rank at least seven

Set \(a=1\) in type \(B\) and \(a=0\) in type \(D\). The matrix torus coordinates satisfy \(x_i=z_i+z_i^{-1}\), \(w_i=z_i-z_i^{-1}\), \(\tau=a+\sum x_i\), \(c_i=w_i(\tau-x_i)\). The Hessian is \(\operatorname{diag}(h_i)+ww^{T}\), where \(h_i=-2x_i^2+\tau x_i+4\). On the ordinary chart its critical condition is \(1+\sum_iR_\tau(x_i)=0\) for \(R_\tau(U)=(U^2-4)/(-2U^2+\tau U+4)\). The [dimension calculation](BD_ADJOINT_MONODROMY.md) proves that every ramification divisor has nonconstant trace, and its generic point has all \(h_i,w_i,c_i\ne0\).

Order the two poles \(\alpha,\beta\) of \(R_\tau\). They satisfy \(\alpha\beta=-2,\ \tau=2(\alpha+\beta)\), so the ordered-pole parameter line is irreducible. Exclude coincident poles and poles equal to \(\pm2\); only finitely many traces are lost. Write \(R_\tau=-1/2+r_\alpha/(U-\alpha)+r_\beta/(U-\beta)\), \(f(X)=\prod_i(X-x_i)\), \(q=f(\alpha)/f(\beta)\ne0\), \(A=1-n/2\). Then the trace and critical equation are
\[
 [X^{n-1}]f=a-\tau,\qquad
 f(\alpha)-q f(\beta)=0,\qquad
 r_\alpha f'(\alpha)+q r_\beta f'(\beta)-A f(\alpha)=0.
\]
The last two functionals are independent on polynomials of degree at most \(n-2\) by first-jet interpolation at \(\alpha,\beta\). For all admissible \(\alpha,q\) their monic solutions are an affine-space bundle; removing \(f(\alpha)f(\beta)=0\) is an open restriction. This explicitly controls special parameter intersections.

For fixed \(\alpha,q\), the corresponding projective linear system includes the sections
\[
 H=(X-\alpha)^2(X-\beta)^2,\qquad XH,
\]
because \(5\le n-2\). Away from the two poles and infinity, the ratio of these sections is exactly \(X\). At \(\alpha,\beta\), the jet interpolation permits a section with nonzero prescribed values in the ratio \(q\). A monic solution supplies a degree-\(n\) section nonvanishing at infinity. Hence the system is basepoint-free on \(\mathbf P^1\) and birational onto its image, a nondegenerate irreducible curve of degree \(n\) in projective dimension at least two. The known characteristic-zero hyperplane-section theorem shows that ordering its \(n\) general roots has monodromy \(S_n\). The same holds on the full coefficient family. [Kadets, *Sectional monodromy groups of projective curves*](https://arxiv.org/abs/1809.07293)

On that ordered family, the \(n\) torus square classes \(x_i^2-4\) are independent. Indeed the morphism associated to the projective linear system takes \(2\) to a point with unique preimage \(2\): elsewhere the ratio \(XH/H\) gives back \(X\), while the two pole images and the infinity image have both sections zero. The ratio also detects a nonzero derivative at 2. General hyperplanes through its image therefore give a single simple root there and all other roots simple, away from \(\pm2\). After removal of the simple basepoint this is a basepoint-free nonconstant system on the root line in characteristic zero. The evaluation \(f(2)\) is a nontrivial linear coordinate on the coefficient fiber. At the simple-root ordering, a divisor with \(x_i=2\) therefore has valuation one on \(x_i^2-4\) and zero on every other square class. Permuting the ordered roots supplies such a valuation for each \(i\). Adjoining \(w_i^2=x_i^2-4\) now gives a single field extension of degree \(2^n\). Both ordering and quadratic adjunctions are finite free, so components cannot be supported over the exceptional simple-root or sign loci alone. Forgetting the ordering of the poles maps this irreducible variety onto the generic ordinary critical locus on the matrix torus. Its image in the effective torus, and then in the Cartan, has irreducible closure. This argument also works verbatim for the two-pole symplectic Hessian in ranks \(n\ge7\). [Symplectic branch geometry](SP_ADJOINT_BRANCH_GEOMETRY.md)

## The bounded initial ranks

For the matrix torus write \(M=\prod_i z_i\). Every logarithmic Jacobian matrix entry has Laurent exponent at least \(-1\) in each coordinate: the diagonal entries are \(x_i(a+\sum_{j\ne i}x_j)\), and the off-diagonal entries are \(w_iw_j\). Every term of the determinant has total Laurent degree at most \(2n\). Thus \(M^n\det J\) is a polynomial of total degree at most \(n(n+2)\). In \(B_2\) the simplifying expression \(\det J=x_1x_2(1+x_1+x_2)+4(x_1^2+x_2^2)-16\) improves the bound to seven.

One exact arithmetic certificate covers all the remaining initial ranks. On a fixed plane in the matrix coordinates over \(\mathbb F_{101}\), compute the determinant both by matrix multiplication and by the diagonal-plus-rank-one formula. The computed plane sections retain their maximum possible total degrees, factor irreducibly over the prime field, and have smooth rational zeros:

| Type | Retained degree | Smooth \(\mathbb F_{101}\) zero |
|---|---:|---|
| \(B_2\) | 7 | \((1,6)\) |
| \(B_3\) | 15 | \((0,37)\) |
| \(B_4\) | 24 | \((1,11)\) |
| \(B_5\) | 35 | \((0,25)\) |
| \(B_6\) | 48 | \((1,41)\) |
| \(D_4\) | 24 | \((0,8)\) |
| \(D_5\) | 35 | \((0,23)\) |
| \(D_6\) | 48 | \((0,74)\) |

Run the [Sage checker](tools/check_sp_critical_irreducibility.py) with the option \(\texttt{--orthogonal}\). Smooth rational zeros imply absolute irreducibility over the finite field, since otherwise all Frobenius-conjugate geometric components would meet at that zero. Closedness of positive-degree homogeneous factorization and preservation of the full total degree on the plane prove absolute irreducibility of the original polynomial over \(\mathbb C\). The torus ramification support and its ordinary branch image are therefore irreducible in these ranks as well. The theorem concerns the effective branch; extra divisorial inertia on a central cover of an odd orthogonal torus is described in the monodromy note.
