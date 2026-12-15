# When does a generic adjoint Springer–Cayley fiber contain a family of regular conjugacy classes?

**Resolution, 1 December 2026.** The [closed all-type classification](ADJOINT_GENERIC_EXCESS_CLASSIFICATION.md) gives the full list, its branching explanation and the independent checks. The original goal and stopping condition follow.

Exactly three pairs have a positive-dimensional family of regular conjugacy classes over a generic centralizer-exact target. For the \(A_5\) Levi of \(E_6\) the parameter space is one affine plane. For the \(A_5\) Levi of \(E_7\) with perpendicular root system \(A_2\) it is two disjoint affine lines. For the \(A_5+A_1\) Levi of \(E_7\) it is one affine line. The same descriptions hold at every centralizer-exact target in these three cases. All other proper Levis have either an empty generic regular fiber or finitely many regular conjugacy classes over a generic target. The linked theorem gives the criterion for deciding between them in every rank.

## The goal

Let \(G\) be a simple, simply connected complex algebraic group. Use its adjoint generalized Cayley map defined by
\[
B(\theta_{\mathrm{Ad}}(g),X)=\operatorname{tr}(\operatorname{Ad}(g)\operatorname{ad}X),
\]
where \(B\) is the Killing form. Fix a proper Levi subgroup \(K\). Choose \(h\) generically in the center of its Lie algebra, subject to \(Z_G(h)=K\), and put \(F_h=\theta_{\mathrm{Ad}}^{-1}(h)\cap G_{\rm reg}\). Here a regular group element has centralizer of dimension \(\operatorname{rk}G\). Equivariance places every solution in \(K\), and each solution's \(K\)-conjugacy orbit has dimension \(\dim K-\operatorname{rk}G\). For an irreducible component \(C\) of \(F_h\), define its excess by
\[
e(C)=\dim C-(\dim K-\operatorname{rk}G).
\]

**Prove a structural classification of the pairs \((G,K)\) for which a generic \(h\) is reached by regular group elements, and give a representation-theoretic formula for the set of excesses.** In particular, characterize precisely when a generic target has a positive-dimensional family of distinct regular conjugacy classes above it. Interpret the integers in the formula in terms of the decomposition of the ambient adjoint representation under the derived Levi and its connected center.

Kostant and Michor construct the map for representations and study its generic degree and regular orbits. The target here can lie on a root hyperplane: a generic point *of its centralizer stratum* can behave differently from a generic point of the whole Lie algebra. The structural classification is our proposed question. [Kostant–Michor](https://arxiv.org/abs/math/0109066)

## What the first resolution established

The [finite branching-coefficient rule](ADJOINT_FIBER_BRANCHING_RULE.md) already decides emptiness and the set of excess dimensions in every type, using the project's generic-smoothness theorem. Its general bound comes from an effective Nullstellensatz. The bound can be enormous. The smaller [single-factor calculation](SINGLE_A_LEVI_BRANCHING.md) gives the kind of explanation to seek. For a single \(A_5\) derived factor in exceptional type, three fundamental-character coordinates survive the paired-coordinate equations. At an admissible central source point the independent central equations fix one combination in \(E_6\), two in the nonempty \(E_7\) embedding, and all three in \(E_8\). The excesses are two, one and zero. In the other \(E_7\) embeddings, one required coefficient is a unit and the regular fiber is empty. The full-character distinction matters: a \(B_5\) and a \(C_5\) Levi have identical central weights with multiplicities and opposite nonemptiness. [Branching calculations and the counterexample](SINGLE_A_LEVI_BRANCHING.md)

## The first theorem to attempt

Treat every simply laced \(G\) for which \([K,K]\) has type \(A_2^t\), with \(t\ge2\). Then test whether the criterion extends to products \(\prod A_{p_i}\) with every \(p_i\ge2\). The central character spaces can carry tensor products of two nontrivial modules. This is where the single-factor explanation first needs an interaction between factors.

There is a specific starting reduction. Normalize roots to square length two. An ambient root outside the Levi has nonzero projection to the center, so its squared length on the derived Levi is strictly less than two. Each nonzero projected highest weight on an \(A_2\) factor has square length at least \(2/3\), and the only ones of length squared less than two are the two fundamental weights. Thus an external constituent involves at most two factors. In fundamental characters \(x\), the full restricted character has the form
\[
\Phi(x,z)=\tfrac12 x^t H(z)x+L(z)^t x+Q(z),
\]
with central Laurent coefficients read from the roots. The same quadratic bound for products without \(A_1\) is already in the program. The next theorem must decide **which** solutions of \(H(z)x+L(z)=0\) reach generic central targets under the logarithmic central derivative of the *full* character. Where \(H\) loses rank, compatibility and the central derivative can either remove a free variable or allow a family. [Branching norm argument](BRANCHING_NORM_FIBERS.md) · [Existing dimension formula and its dominance hypothesis](QUADRATIC_BRANCHING_FIBERS.md)

## Resolution criteria

1. Give a test stated directly in terms of the adjoint branching for the specified family. For every allowed embedding, it must output the empty set or all excesses on a common dense open of centralizer-exact targets. A general elimination algorithm already supplies a check. The new formula must say which features of the branching force emptiness or leave free conjugacy parameters.
2. Prove both directions. Realize every predicted dimension, and prove that every generic component is accounted for, including components supported where a central coefficient vanishes or a quadratic block loses rank. Work with the actual fiber scheme and include regular nonsemisimple representatives.
3. Independently reconstruct the decisive character identities from roots and audit the passage from the quotient back to the group. Check the all-rank classical zero-excess theorem, the exceptional \(A_5\) series and the equal-central-character counterexample. Mark which steps use published results and which use earlier project proofs.
4. Count the all-type goal as resolved only after the classification holds for every proper Levi of every simple type. A complete \(A_2^t\) theorem resolves the first milestone. If an invariant fails, give a pair of actual Levi restrictions it cannot distinguish, identify the missing coefficient or relation, and use it to revise the criterion.

For an overnight run, work until the next 7:00 a.m. America/Chicago after activation or until the all-type resolution passes the independent audit. If the deadline arrives first, save the strongest family theorem, the failed implications and the first implication for which the proof is missing.

## Counting goal — Count the regular conjugacy classes above each centralizer stratum

The subsequent [classical program](CLASSICAL_ADJOINT_FIBER_PROGRAM.md) gives explicit formulas in the B, C and D families, as well as A, and treats the entire generic fiber scheme and its specializations.

**Resolution, 2 December 2026.** The [type A matrix theorem](SL_ADJOINT_REGULAR_ORBIT_COUNTS.md) and [independent character proof](SL_ADJOINT_COUNT_CHARACTERS.md) settle the first milestone in all ranks. The [all-type counting recurrence](ADJOINT_ORBIT_COUNT_RECURRENCE.md) gives the requested general answer at the level of an exact algorithm, with a second calculation on the exact Weyl-stabilizer strata. It includes characteristic-zero checks in \(G_2\), the finite central identifications, and the known torus-degree controls. Efficient closed block counts for the remaining classical groups are a further problem.

Fix the same adjoint map and the same simply connected group. For every proper Levi \(K\) of every simple type with generic excess zero, determine the exact number \(N(G,K)\) of regular \(K\)-conjugacy classes in \(F_h\) for generic \(h\in Z_K^\circ\). Give a formula or a proved recurrence from the embedded root datum. Define the count to be zero for the empty cases. Record the three positive-dimensional parameter varieties separately. For \(K=T\), the centralizer of a regular semisimple target is the torus itself, so each orbit in the fiber is a point. Here the count specializes to the generic degree of the adjoint generalized Cayley map. This makes the lower-dimensional centralizer strata an extension of the generic-degree question posed by the construction. [Kostant–Michor, Corollary 3.3](https://arxiv.org/abs/math/0109066)

**First milestone.** Give a single formula for \(SL_N\) in every rank. The occupied cases have \(s\ge 1\) singleton blocks and \(d\ge 0\) double blocks, with \(N=s+2d\). Derive \(N(SL_N,K)\) in terms of \(s,d\). Cross-check the count from the defining-matrix equations and, independently, from the degree of the restricted character equations. The trace-zero target and determinant-one source must be imposed in both derivations. [Classical block theorem](CLASSICAL_ADJOINT_FIBERS.md)

**Count the full goal as resolved when** the rule gives an integer for every zero-excess pair, and a proof identifies that integer with the number of geometric points of the actual regular-orbit quotient over a dense open in each stratum. Prove occurrence and exhaustiveness, keep regular nonsemisimple solutions, and account for the finite central identifications in the simply connected form. A compactified intersection count requires an explicit accounting for any contributions at infinity. Audit the proof using a second derivation on an infinite family, recover the available torus degrees in their original group lattices, and distinguish an all-type proof from computations in selected ranks. If the proposed recurrence fails, identify the first term it overcounts or misses and the geometric reason.
