# Signed exterior tensors. Separating a fold even when competing sheets escape

**Later results.** For broader totals and return see the [uniform rules](UNIFORM_MONODROMY_TRANSFER.md).

Let \(n\ge3\), and let \(2\le k\le n\) in type B or C, \(2\le k\le n-1\) in type D. Take the irreducible with highest weight \(\epsilon_1+\cdots+\epsilon_k\) in vector coordinates. This is the exterior power of the orthogonal vector or the primitive exterior power in C. Use the simply connected form and the trace Springer–Cayley map in characteristic zero. The last column in B has weight \(2\omega_n\), and in D the column of length \(n-1\) has weight \(\omega_{n-1}+\omega_n\). This note does not combine the two different irreducibles of the middle exterior power in D.

## Statement and dependencies

The following holds throughout the indicated range. The terminal columns use a separate [critical-divisor proof](SIGNED_END_COLUMN_CRITICAL.md). Put \(N\) for the vector-torus degree, \(m=N/2\) for even \(k\) in C,D and \(m=N\) otherwise. Use \(E(D,p)\) for all permutations of \(p\) regular \(D\)-torsors together with all sum-zero shifts in the finite abelian group \(D\).

* In B, or for even \(k\), the effective geometric group is \(S_m\). On the full simply connected torus the group is \(E(C,m)\), where \(C\) is the spin kernel in B and the full center in C,D.
* For odd \(k\) in C,D, the effective group is \(E(C_2,N/2)\) on the pairs interchanged by \(J(t)=-1/t\). This already gives the simply connected result in C. In D the group upstairs is \(E(C_2^2,N/2)\), using the spin translation and a central lift of \(J\).

These conclusions include the ordered, unmarked and Lie bases. The full degree is \(N\) in C and \(2N\) on Spin. An exact finite-algebra prescription for \(N\) is in the [signed theorem](SIGNED_STABLE_SCHUR_MONODROMY.md), using the character below. The Euler method in the [degree note](SIGNED_STABLE_DEGREE_LIFTS.md) is another option. Neither degree method requires the stable inequality.

The critical divisor is irreducible, including in the terminal column range. It maps to a nonconical branch hypersurface with one orbit of folds generically. Escape can contribute further ramification. The argument here does not assert that all branch divisors, including escape, have one orbit of folds.

The weight formula is [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) for the [Kostant–Michor construction](https://arxiv.org/abs/math/0109066). The character description and elementary representation identifications are standard inputs. The collision argument and monodromy conclusions are project deductions.

## The special Hessian identity

Put \(x_i=t_i+t_i^{-1}, y_i=t_i-t_i^{-1}\). The character is
\[
 \Phi(x)=[z^k]B(z)\prod_i(1+x_i z+z^2),
\]
where \(B(z)=1+z,1-z^2,1\) in B,C,D. This polynomial is symmetric and of degree at most one in each coordinate. Write \(\Phi_i,\Phi_{ij}\) for partial derivatives. Up to an invertible target change, the map and its symmetric logarithmic Hessian are
\[
 F_i=y_i\Phi_i,\qquad H_{ii}=x_i\Phi_i,\qquad H_{ij}=y_i y_j\Phi_{ij}.
\]
A crucial additional identity is
\[
 \Phi_i-\Phi_j=(x_j-x_i)\Phi_{ij},\qquad
 H_{ij}=\frac{y_j F_i-y_i F_j}{x_j-x_i}\quad (x_i\ne x_j).             \tag{1}
\]
It holds for any symmetric multiaffine polynomial. Ignoring it and comparing only the first face polynomial at large targets leaves open the possibility of competing folds through singular boundary faces.

## A separation lemma independent of the root system

For any \(m\ge2\) and general complex numbers \(b_1,\ldots,b_m\), there do not exist pairwise distinct complex positions \(z_j\) for which all the numbers
\[
                L_j=\sum_{\ell\ne j}
                 \frac{b_\ell(b_j-b_\ell)}{z_j-z_\ell}
                                                               \tag{2}
\]
are equal. Zero as common value is included.

For two letters this follows directly. Induct and take \(b_1,\ldots,b_{m-1}\) general for every subset of size at least two. If the bad constructible set were dense it would contain an open set, so there would be solutions as \(b_m\to0\) with those first letters fixed, after choosing them generally enough. Normalize the smallest pairwise distance among the first \(m-1\) positions to one by a common scaling. If \(z_m\) approaches an old position \(z_j\), the \(j\)-term of \(L_m\) diverges with leading numerator \(-b_j^2\), while the corresponding term of \(L_j\) has vanishing numerator and all its other terms stay bounded. This is impossible. Otherwise pass to a subsequence on which \(z_m\) stays a positive distance from the others. All its contributions to the old equations disappear. Translate one of the closest old positions to zero and pass to limits in the projective line, retaining a closest pair. The old positions staying bounded form a subset of size at least two with distinct limits. Contributions from divergent old positions vanish on this subset, violating the induction hypothesis. This proves the lemma. The general letters may simultaneously be chosen good for all subsets and all sign changes.

## An axial fold

Fix \(i\). Take \(t_i=\sqrt{-1}\), all other \(t_j=1\). The output is \(h^0\), with just one nonzero entry \(a=2\sqrt{-1}\,\Phi_i\). Here and in the following paragraph all derivatives without arguments are evaluated at this source point. For \(j\ne i\), the common values \(\Phi_i,\Phi_j,\Phi_{ij}\) of the respective kinds are strictly positive. In fact they are the coefficients of orders \(k-1,k-1,k-2\) in
\[
 B(z)(1+z)^{2n-2},\qquad
 B(z)(1+z^2)(1+z)^{2n-4},\qquad
 B(z)(1+z)^{2n-4}.
\]
In C the middle expression is \((1-z^4)(1+z)^{2n-4}\). The differences of binomial coefficients are strictly positive through the indicated indices for \(n\ge3\). The other two C expressions use \(1-z^2\) and the same comparison.

The Hessian has kernel the \(i\)-th axis and complementary diagonal \(2\Phi_j\). The second derivative of \(F_i\) along the axis is \(a\ne0\). This is an ordinary fold with smooth local branch graphed over the other outputs. It is nonconical since the normal \(e_i\) does not annihilate \(h^0\). Approach along this patch with
\[
 F_j=\epsilon b_j\ (j\ne i),\qquad F_i=a+O(\epsilon^2).
\]
The normalized target normal satisfies
\[
 v_i=1,\qquad v_j=\epsilon c b_j+O(\epsilon^2)\ (j\ne i),\qquad
 c=-\frac{2\sqrt{-1}\,\Phi_{ij}}{2\Phi_j^2}\ne0.
\]
Indeed \(v\) is also the kernel by symmetry, and the \(j,i\) entry to first order is \(2\sqrt{-1}\,\Phi_{ij} F_j/\Phi_j\).

Any competing critical point over the same general branch value has exactly this kernel line, by generic separability on its source divisor. We can take \(b\) general, and use Puiseux arcs to test all possible competitors. More explicitly take the independent \(b_j\) general for (2) and for the generic branch conditions. The full local graph is swept by these rays, so a proper closed bad subset of the branch cannot contain a general ray germ. The map is finite near a general value of the nonconical branch by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Over a chosen generic punctured arc the finitely many competing points admit Laurent–Puiseux coordinates after finite base change. No finiteness at \(h^0\) is being assumed.

### No competitor can go to infinity

Let \(u_j\) be the orders of the torus coordinates of any competing inverse arc. The identity
\[
                 d\Phi=\sum_j F_j\,d\log t_j
\]
has zero residue, so \(a u_i=0\). Thus \(t_i\) stays finite and nonzero, though it need not yet have the prescribed limit. Invert individual escaping coordinates if needed so all become poles. This flips the corresponding entries of \(F,v,b\) together and leaves the equations in force, also in type D because the character has the larger signed symmetry on the vector torus.

For any escaping \(j\), (1) now gives \(H_{ji}\to a\), since \(y_j/x_j\to1\). Also \(H_{jj}=O(\epsilon)\). Each \(H_{j\ell}\) with \(\ell\ne i,j\) is \(O(\epsilon)\) unless \(\ell\) also escapes and \(x_\ell/x_j\to1\). For all small nonzero parameters the \(x_j\) for \(j\ne i\) are distinct, since equal \(x\)'s give equal or opposite outputs. Therefore the kernel equation in row \(j\) is impossible unless there is a cluster of escaping coordinates. More precisely, the smallest relative separation
\[
              \delta=\min_{j\ne\ell\ \mathrm{escaping}}
                         |x_\ell/x_j-1|
\]
must be \(O(|\epsilon|^2)\), since each other kernel entry is \(O(\epsilon)\).

Choose a subsequence, a minimizing index \(j_0\), and the subset of escaping indices with bounded
\[
                    z_j=(x_j/x_{j_0}-1)/\delta .
\]
Pass to limits, retaining the minimizing pair. The limiting positions in this subset are distinct by minimality, and the other relative distances divided by \(\delta\) go to infinity. Divide each kernel row on this subset by \(\epsilon^2/\delta\). Contributions outside the subset and different from \(i\) tend to zero. The \(i\)-term tends to the same number in each row after passing to a subsequence with \(\delta/\epsilon^2\) convergent. Inside, (1) and the normal expansion give exactly \(c L_j\) in the limit, with \(L_j\) from (2). This would make all \(L_j\) equal, a contradiction. The argument also covers relative separations much smaller than \(|\epsilon|^2\), for which the common value would be zero.

### Interior uniqueness at the limit

Every competitor therefore has a torus limit with \(F=h^0\) and kernel containing \(e_i\). The diagonal equation and \(F_i\ne0\) give \(x_i=0\). For another index, \(y_j\ne0\) would force both \(\Phi_j=0\) and \(\Phi_{ij}=0\), contradicting (1). Hence every other \(t_j=\pm1\).

Now \(\Phi_i\) is the character of the residual column of length \(k-1\) on the remaining vector variables (with the same contraction correction in C). Its absolute value at signs is equal to its dimension only if the residual action is scalar, by equality in the triangle inequality. The residual vector group has faithful differential in that representation, so a scalar action forces centrality by conjugating its Lie algebra action. This includes the defining representation of \(D_2\) in the small D case. Thus all signs are positive in B, and all are equal in C,D. The sign of \(t_i=\pm\sqrt{-1}\) is then determined by \(F_i=a\). This gives just the displayed fold and its deck translates. A simple fold has only its own single critical sheet over the nearby branch. Consequently the whole generic critical fiber over this branch consists of one free orbit.

This argument works over all the stated columns, even before irreducibility of the affine determinant is checked. Its use of both \(F\) and the normal is essential. An arbitrary inverse arc approaching the axial target has no reason to satisfy the kernel estimates.

## Irreducibility for \(2\le k\le n-2\)

The signed determinant is a polynomial in \(x\), since each off-diagonal factor of \(y_j\) occurs with even total exponent in a determinant term. Homogenize in \(X_j=s x_j\) to degree \(nk\), writing \(Y_j=s y_j\) and \(f=s^k\Phi(X/s)\). The matrix has diagonal \(X_j f_j\), and off-diagonal entries \(Y_j Y_l f_{jl}\). Its leading determinant at \(s=0\) is
\[
                      (\prod X_j)\,W_{n,k},
\]
where \(W_{n,k}\) is the logarithmic Hessian determinant of the elementary polynomial \(e_k\) divided by the product of the variables. Here \(e_k\) denotes an elementary symmetric function. The [exterior determinant theorem](A_EXTERIOR_GLOBAL.md) proves that \(W_{n,k}\) is irreducible, with no coordinate factor in this range. The product is squarefree.

We show that every coordinate factor joins this same angular factor. Near \(X_i=0\) use the remaining \(q=n-1>k\) variables and put
\[
 h=e_{k-1},\quad U=e_{k-2},\quad
 H=(D_j D_l e_k),\quad C=(D_j h),\qquad D_j=X_j\partial_{X_j}.
\]
Choose a general torus point on \(h=0\). Here \(H\) is invertible and \(U\ne0\). Indeed the elementary polynomials are irreducible in the interior range, and the determinant lemma gives coprimality for \(2\le k\le q-2\) by degree and irreducibility. For \(k=q-1\) the exponent columns of \(e_k\) form an invertible square matrix, so \(H\) is invertible everywhere on that torus. Direct differentiation gives
\[
 H(1/X_j)_j=(q-k)C+h\mathbf1,\qquad
 C^tH^{-1}C=\frac{q-k+2}{q-k}U\quad\text{on }h=0.
\]
Eliminate the invertible remaining block of the homogenized matrix. Its scalar Schur complement is
\[
 X_i f_i-(X_i^2-4s^2)B,\qquad B|_{s=X_i=0}=C^t H^{-1}C ,
\]
using a consistent local choice of \(Y_j=X_j\) at \(s=0\) in the other positions. The initial quadratic has rank at least three from \(X_i\,dh\) and the nonzero \(s^2\) coefficient. Thus the germ is irreducible. On \(s=0\) the two meeting factors are \(X_i\) and \(W_{n,k}\), since \(f_i=h\) there. Every nonconstant global factor must restrict to positive degree at infinity. This proves irreducibility in the polynomial \(x\) coordinates.

To restore the signs, keep \(x_i\) finite and rescale the other coordinates by \(s^{-1}\) near this same point. Substitute \(X_i=s x_i\) in the scalar equation and divide by \(s\). At \(s=0\) the leading equation is \(x_i h=0\). Since \(dh\ne0\), it can be solved near either prescribed nonzero endpoint \(x_i=\pm2\), with \(x_i\) varying freely. Thus each endpoint is reached transversely at a smooth point of the affine determinant off all other endpoints. A circuit there flips that \(y_i\). These circuits generate all independent flips. On Spin a lift is specified by a square root of \(\prod(x_i+2)\). The negative endpoint loop changes its sign and the positive one does not. Together they also exchange the Spin lifts. Hence the actual torus determinant is irreducible and generically reduced. The finite coordinate covers are flat, so no additional divisorial component is lost.

For the terminal columns the [endpoint determinant argument](SIGNED_END_COLUMN_CRITICAL.md) proves irreducibility separately by examining the determinant near a repeated root on a coordinate slice. One cannot extrapolate the preceding leading determinant to \(k=n\), since then the top polynomial is a single monomial.

## Group implications and totals

Once the stated irreducibility holds, every nonconical branch is accounted for by the axial argument. Apply the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) with the translations and, when applicable, the lift of central inversion. It gives every permutation of the torsors and every sum-zero rotation. Inversion symmetry makes the ordinary translation total zero in unpaired cases, and effective flips in the paired cases have even total by the same theorem. These arguments already prove all effective ordered claims.

For clarity, the remaining lift calculations use only the **column** portions of the [signed degree and lift proof](SIGNED_STABLE_DEGREE_LIFTS.md), not its stable rank theorem. We detail the dependencies.

* In B the only possible unmarked extra spin sign is controlled by the product of effective coordinates. The B norm proof there pairs interior factors on a reflection wall using odd transverse length and even degree of every dominant inversion-symmetric restricted gradient in positive dimension. For escape on that wall the residual character is exactly the signed B column of length \(k-1\) in \(n-1\) variables, including at the last column. An odd orbit under the remaining signed permutations would force a singular residual zero on an inversion-stable irreducible center. Pin the constant coordinates \(\pm1\), leaving generically distinct free coordinates up to inversion. Multiaffinity gives an affine linear polynomial in the free elementary coordinates, hence identical vanishing. The Krawtchouk parity argument in the cited proof rules this out. The product is therefore one. Choosing origins with product one keeps every return total zero.
* In C,D with even \(k\), inversion makes the product constant and Weyl invariance makes it the identity in the effective torus. Indeed the differences of each simple reflection on the root lattice generate the full root lattice here by the Cartan column gcds. The translation lifts of the identity are all Weyl fixed.
* For odd \(k\) in D, the additional ordered spin total is zero. Choose a purely imaginary generic transverse disk on any real escape wall and orient the escaping valuations in each \(J\)-pair. Negative complex conjugation preserves these oriented cycles as a set, taking conjugate disk parameter. Equal spin parities cancel on exchanged cycles. A fixed cycle would have all its finite nonzero vector limits purely imaginary. But the exposed face must have a singular torus zero. If the number of divergent coordinates is at least \(k\), the exposed term is a monomial times an ordinary elementary function with no singular torus zero. Otherwise it is a monomial times a residual signed exterior coefficient of positive degree \(j\) in the finite coordinates. At imaginary limits substitute \(z=-\sqrt{-1}\,w\) in its series. Each remaining factor is \(1+u w-w^2\) with \(u\) real. A singular zero forces the coefficient of order \(j-1\) to vanish after removing any one factor, since the \(x\)-coordinates are étale there. Vanishing of the full coefficient then equates the remaining coefficients of orders \(j,j-2\), impossible for a real-rooted product with constant one. Indeed at a missing interior coefficient the adjacent coefficients have strictly opposite signs by interlacing or the strict logarithmic derivative inequality, and a first-order test uses the nonzero constant. Thus no cycle is fixed.
* Forgetting the marking preserves the odd-column answers by the [Weyl transfer argument](SIGNED_TRANSFER_AND_ESCAPE.md). The reflection argument uses rank at least three, the signed coordinate actions, and the lift by the square root of the product of vector coordinates in D. For D one may also use the imaginary argument on the untouched coordinates as in the hook proof. The Lie base follows by regular semisimple conjugation and geometric integrality of the generic orbit.

This proof separates nonproperness from ordinary critical coincidences. We have not deduced a general formula for every exceptional highest weight or a description of all exceptional special fibers.
