# Checks on the single nonconical branch theorem

This is an internal mathematical audit of the [irreducibility argument](SIGNED_IRREDUCIBLE_BRANCH.md). I find no gap under the bounds of the three theorems cited there. I use their existence of folds, vertical exclusion and single-orbit statements. This check concerns the additional irreducibility claim and the passage through the finite choices of signs. It does not assert irreducibility of every critical locus. All the arguments below are deductions within the project.

## Descent of the determinant

After interpolation one may use the pairs \(L(r),z_r=L'(r)/L(r)\) on the open of nonzero values. Use the unused coefficients of the multiple of \(T^2\) (with the extra endpoint factors, when required) as remaining parameters. This chart is equivariant under permutations of the roots, by uniqueness of interpolation of bounded degree. The reduced small determinant is independent of these unused coefficients and of the \(L(r)\). Accordingly irreducibility over the moment field concerns the action of its absolute Galois group on the factors in the independent ratios. Each factor uses a nonempty set, disjoint from those for the other factors. A factor over the base uses a union of full orbits. This reasoning does not require absolute irreducibility of the determinant in the ratios. Nor does it create a new factor on restoring the excluded values, by the basis-minor denominator checks in the earlier proofs.

One bookkeeping point matters in B spin. There one may first prescribe the square root \(P\), hence the value of \(L(-2)\), although the earlier vertical exclusion worked first over the tensor moments \(c\) alone. Over general \(c\) the determinant is independent of this extra coordinate in the interpolation chart. The small matrix uses sums of polynomials of fixed degree at most \(d\) and simple fractions at \(T=0\). There is no pole at \(-2\). Consequently no component vertical just in \(P\) has escaped the argument. For the two-variable D spin polynomial the proposed coprime-coefficient test works even for the one-box partition. With the leading \(s_\lambda\) coefficients normalized, the contrast in the \(X^2\) terms of weight \(k-1\) is \(2\partial_{c_1}s_\lambda\), nonzero. A factor of the full polynomial depending just on the moments and products would be a unit after passing to their field.

## Why the staircase root zero does not separate

Here is a way to check the obstruction without choosing coordinates on the small determinant. A factor using just the ratio at zero would at general points force all residues of the kernel polynomial at the other roots to vanish in the sense \(A(r)=0\). Indeed the determinant varies simply in the zero variable, so the matrix has corank one. Each other derivative is a nonzero scalar times the square of evaluation of its kernel polynomial, by the rank-one formula. The resulting polynomial \(A\) is a nonzero multiple of \(T/X\), by the degree bound. This would give a kernel proportional to \(v_i=y_i/x_i\), since \(L\) avoids the roots of \(T\).

Use the notation of the [tensor proof](SIGNED_STABLE_SCHUR_MONODROMY.md). Write \(\chi_i,\chi_{ij}\) for ordinary partial derivatives in the independent \(x\)'s. At the sample points the obstruction to that kernel is
\[
 B_i=\chi_i+\sum_j \chi_{ij}\frac{x_j^2-4}{x_j}.
\]
This is the \(i\)-th logarithmic Hessian coordinate on \(v\), divided by \(y_i\). As a polynomial in the sample \(X=x_i\) it is
\[
 B(X)=T(X)/X+\sum_{h=1}^d \dot c_h Q_{c_h}(X),
 \qquad
 \dot c_h=\sum_j (x_j^2-4)x_j^{h-2}.
\]
The evenness of \(Q\) makes \(T/X\) polynomial. The only scalar beyond the fixed moments is the reciprocal sum in \(\dot c_1\). Thus an isolated zero-root factor would force \(B(X)\) proportional to \(C(X)=Q_{c_1}(X)\) identically, even at arbitrary tuples away from zero. Indeed if one value of the reciprocal sum kills \(B\) at all \(n>d\) samples then it kills the polynomial, and every other value adds only a scalar multiple of \(C\). Such an identity at general moments clears to a polynomial identity.

For a symbolic check in every rank, formally set \(c_j=0\) for \(j>1\), \(c_1=u\), and take the reciprocal sum to be zero in \(B\). This tests the putative identity in the moment polynomial ring. For \(j=1,d\) the coefficient \(q_j\) of \(X^{j-1}\) in \(Q\) restricts to \(b_j u^{k-j}\) plus lower degrees, with \(b_j\ne0\) by the top and inner diagrams. The coefficient of \(X^{j-1}\) in \(B\) then has leading term \(k b_j u^{k-j}\). Indeed \(T/X\) contributes \(j b_j u^{k-j}\), variation of \(c_1\) contributes \((k-j)b_j u^{k-j}\), and the other terms have smaller weight. In \(C\) the corresponding coefficient starts with \((k-j)b_j u^{k-j-1}\). Proportionality would give equal leading ratios \(ku/(k-1)=ku/(k-d)\). Both denominators are positive for the nonhook staircase, and they are distinct.

### Independent characteristic-zero test

The [direct Weyl test](tools/audit_signed_branch.py), run with Sage's Python, avoids all moment expansions. At \(x_i=i+2\), starting at \(i=1\), it differentiates numerator and denominator alternants by row replacement. It computes \(B_i\) above divided by the nonzero character value. For fixed \(i\), each off-diagonal \(\chi_{ij}\) evaluates a polynomial of degree \(<d\) at \(x_j\), namely
\[
 \sum_{a,b}\chi_{c_a c_b} x_i^{a-1}X^{b-1}.
\]
Interpolation at zero gives \(C(x_i)\) with the same normalization. The two-by-two minor on rows one and two is nonzero over \(\mathbb Q\) for the staircases of heights three, four and five, in each of B,C,D at ranks \(21,29,37\) respectively. This tests the obstruction even without assuming the selected tuples lie on the critical locus. It is a finite control of the symbolic proof.

## The sign and Spin choices

The two-parameter pencil preserves the first \(d\) coefficients after the leading one. In the three cases tensor, B spin and D spin the largest degree of an added term is respectively \(2d+1,2d+4,2d+7\), each strictly less than \(n-d\). For any general starting polynomial the pencil lies in the irreducible determinant variety. Smoothness on a nonempty open suffices to transport a geometric orbit in one such pencil to the full open. Removing further proper closed sets does not break a connected finite étale cover of a smooth irreducible base.

Independently, write \(H=-L_0/M\). Its graph has a unique tangent point over a general tangent in the dual plane, since
\[
 d(H-XH')=-X\,dH',\qquad dH'\ne0.
\]
The pencil has a fixed leading coefficient, no base roots and no roots over poles of \(H\). Thus this really gives simple two-root inertia. Arbitrary ordered pairs of distinct nonpole roots determine the line. The ordered pair incidence is irreducible, hence the root permutations are doubly transitive and contain a transposition, giving \(S_n\).

* With no prescribed endpoint, the two endpoint root divisors are different affine lines, each different from the tangent curve. At a general point of either, ordering is unramified and precisely one square root \(y_i\) changes sign. The character \(P_+\) on the Spin lift has square \((-1)^n L(-2)\), so it changes exactly on the minus endpoint line. This sign is a homomorphism independent of the root ordering. After conjugation to give both operations the same index, their product exchanges the two lifts and fixes all vector data. This checks the possible extra sign in tensor B and D.
* In B spin the same operation at the free plus endpoint gives every individual \(y\)-flip. The prescribed \(P_+\) already separates the lifts.
* In D spin the base records both \(P_\pm\). Their product fixes \(\prod_i y_i\). There is no further condition on choosing the signs. For any signed pair of distinct indices the marked pair incidence over the pencil is a nonempty open of the product of two conics \(y^2=x^2-4\), by solving for the line. The remaining \(n-2\) signs can always realize the prescribed product, and \(P_+\) then determines the Spin lift and forces the correct \(P_-\). Thus monodromy reaches each signed pair. A small loop about general tangency fixes every other signed index, since the simple sheets avoid endpoints. Conjugating that loop gives the two matching transpositions on a given pair. Their product changes both signs and no others. This proves transitivity on all choices with the prescribed product, even when \(n\) is even.

Consequently the full ordered critical open over a general downstairs point has one orbit. Since the earlier work guarantees at least one contributing component and rules out the omitted loci for a nonconical branch, the irreducible closure indeed maps with generic degree the stated deck orbit size. No claim about a possible additional *global monodromy total* on spinor lifts follows from this critical-divisor connectedness.
