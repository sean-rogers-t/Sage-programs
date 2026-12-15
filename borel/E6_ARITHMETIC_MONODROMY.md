# Adjoint E6 from three residue fibers

**Theorem.** Over the complex ordered Cartan the effective inverse group is \(S_{918}\). The critical divisor is irreducible and maps birationally onto an irreducible branch hypersurface of degree \(8748\). A general branch value has a single ordinary double inverse on the adjoint torus. The simply connected inverse group on 2754 points is
\[
 \ker\big((\mathbb Z/3)^{918}\xrightarrow{\sum}\mathbb Z/3\big)\rtimes S_{918}.
\]
Both groups persist on passing to the simultaneous Weyl quotient and to the full Lie algebra.

These are deductions in this project. The first two residue fibers alone give the effective group. The third proves uniqueness of the generic fold and supplies another group proof. A [separate degeneration argument](EXCEPTIONAL_DEGENERATION_WORK.md) works directly with families of roots at infinity. See also its [independent audit](EXCEPTIONAL_DEGENERATION_AUDIT.md) and the [six-equation arithmetic replay](E6_ARITHMETIC_AUDIT.md).

## Which equations are checked?

In Bourbaki order let \(C\) be the E6 Cartan matrix. Use fundamental-weight monomials on the simply connected torus and simple-coroot coordinates for the Lie target. The adjoint map is
\[
 h(t)=(24C)^{-1}\sum_{\alpha\in\Phi}\alpha t^\alpha
\]
with roots written as weight columns. This is the trace normalization of [Kostant–Michor](https://arxiv.org/abs/math/0109066) by [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538). Write \(x_i=\chi_{\omega_i}\). The [exact E6 quotient formulas](E6_GEOMETRY.md) express the power sums \(p_d(h(t))=\sum_{\mu\in27}\mu(h(t))^d\) in these characters for \(d=2,5,6,8,9,12\), using \(p_2/12\) in degree two. Equate them to the invariants of an **ordered** target. The quadratic coordinate eliminates \(x_4\) by a unit. The remaining variables, renumbered consecutively by the checker, are \(x_1,x_2,x_3,x_5,x_6\).

In characteristic zero the fundamental characters identify the simply connected torus quotient with affine space and the displayed invariants generate the target invariant ring. Over a regular target each source orbit has exactly one representative mapping to that marking. Indeed its image orbit is free, which also forces the source stabilizer to be trivial. Both quotient maps are then étale. Equivalently the ordered inverse scheme is recovered by base change from the simultaneous quotient. This identification is defined over the field of the marking.

The [stored witnesses](tools/exceptional_inverse_witnesses/) use \(p=32003\). The [checker](tools/check_e6_inverse_monodromy.py) and [point verifier](tools/exceptional_inverse_witness.py) directly substitute each univariate list in the five equations, check distinctness via a recovered parameter, and test the determinant modulo the list polynomial by gcd. They check regularity and avoidance of all 27 minuscule escape hyperplanes. No assertion that a modular Gröbner basis lifts is required.

| Ordered residue | Verified simple points before dividing by the center | Effective cycles or extra datum |
|---|---:|---|
| 4402, 18651, 27768, 26288, 25027, 2067 | 2754 | 402, 516 |
| 7797, 19419, 17833, 4273, 12122, 30013 | 2754 | 14, 313, 591 |
| 10041, 27794, 14904, 15211, 23892, 23516 | 2748 | one independently constructed effective fold |

## From cycles to geometric permutations

Embed the rational ordered target function field into \(\mathbb Q_p\) by choosing an algebraically independent lift in the indicated residue ball. Such lifts exist by successive avoidance of countable algebraic closures. Every verified smooth quotient point lifts uniquely over the unramified extension with its residue field. The characteristic-zero marking argument now identifies actual ordered solutions, equivariantly for local Galois. The [independent degree theorem](EXCEPTIONAL_DEGREES.md), also checked by [large targets](EXCEPTIONAL_LARGE_TARGET_AUDIT.md), bounds the entire generic simply connected fiber by 2754 and the first two lists attain it. Thus local Frobenius gives the indicated permutations in the arithmetic generic group. This uses the complete set of lifts, with no assumption about unrecorded components in characteristic \(p\).

In these two lists the separating variable is \(\chi_3\), with nontrivial central character. It has nonzero distinct residues and its eliminant is \(g(T^3)\), with \(g\) squarefree of degree 918. Thus cubing identifies exactly the triples, since the center multiplies this character by the cube roots of unity and specialization preserves their distinctness. Factoring \(g\) computes the effective cycles, even when Frobenius acts nontrivially on the center.

The arithmetic action is transitive by integrality. A power of the second permutation is a single prime 313-cycle. In any nontrivial block system this prime cycle cannot move blocks, since moving at least 313 blocks of size at least two would exceed its support. Thus some block contains 313 points. The only proper divisor of 918 at least 313 is 459. But the second permutation cannot exchange two blocks because it has odd cycles, and cannot preserve each since its 591-cycle is too long. The action is primitive. [Jordan's theorem as stated by Jones, Theorem 1.1](https://arxiv.org/abs/1209.5169) gives the alternating group. The second permutation is odd, hence the arithmetic group is symmetric.

Geometric monodromy is a transitive normal subgroup by geometric integrality and base change to algebraically closed constants. If it were alternating, the sign quadratic extension would come from constants. In both embeddings at the same prime all solutions lift in unramified fields. A constant sign extension would give identical Frobenius parity there. The first permutation is even and the second odd. This proves the geometric assertion.

## An independent local transposition and its multiplicity

Use the torus residue
\[
 t=(6189,25333,19220,14454,7863,84).
\]
Its target is the third row. The logarithmic Hessian \(H=\sum\alpha\alpha^t t^\alpha\) has rank five and kernel spanned by \(v=(1,5594,11063,21915,31355,8014)\). The cubic \(\sum(\alpha^tv)^3t^\alpha\) is \(31785\bmod p\). The derivative of \(\det H\) along the logarithmic kernel is nonzero by the adjugate formula. Lift the **source** on that smooth determinant hypersurface and use its actual image as the lifted target. One may fix five unit coordinates and lift a simple root in the sixth, giving algebraic numbers. The resulting germ is an ordinary fold since the kernel is transverse to the determinant zero set. Central translation gives three such germs.

At this very target the 2748 separately verified simple quotient points lift. They cannot meet any of the folds because their Jacobians are units. In characteristic zero all lifts give actual ordered inverses as above. The target avoids the [nonproper hyperplanes](E6_ADJOINT_NONPROPER_VALUES.md), so the torus map is finite flat locally by smoothness and equal dimension. The lengths \(2748+3\cdot2=2754\) exhaust the degree. This argument uses none of the singular entries returned by elimination. On dividing by the center there is a single fold and all other points are étale. On a small open of its branch germ there remains exactly one fold. The [irreducible Jacobian theorem](EXCEPTIONAL_GAUSS_WORK.md) therefore gives critical mapping degree one globally. The ramification pushforward degree \(6\cdot918+27\cdot20\cdot6=8748\) from the [norm computation](EXCEPTIONAL_DEGENERATION_WORK.md) is the reduced branch degree.

This proof also removes the need for parity and Jordan in the group argument. Conjugate this geometric transposition by the primitive arithmetic group. Normality keeps all its conjugates geometric. Their edge graph has invariant connected components, hence is connected. Its swaps generate the symmetric group.

## Lifts and change of base

A small meridian about a generic minuscule escape hyperplane fixes all effective labels. Twenty escaping places acquire central inertia of order three and the other 898 are unramified even upstairs. In the central kernel subtract a conjugate exchanging one nonzero position and one zero position. This yields a generating pair difference, and permutations give all pair differences. The [sheet-product identity](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md) gives the opposite inclusion on both marked and unmarked targets. Equality of orders gives the semidirect product. The [central residue test](LOW_RANK_CENTRAL_LIFT_AUDIT.md) is independent. Over regular semisimple Lie targets equivariance puts each inverse in the target centralizer. The quotient inverse problem pulls back along the Lie quotient there, with geometrically integral generic orbit, preserving the group.

## Reproduction

From this directory run the following with SageMath and assertions enabled.

~~~sh
PYTHONPATH=src sage -python tools/check_e6_inverse_monodromy.py
~~~

For fresh generation pass --regenerate and specify the msolve executable in the environment variable MS. The stored lists are sufficient for verification without msolve. The proofs depend on the cited exact character and degree results, ordinary Hensel lifting, and the stated group arguments. No priority claim is made.
