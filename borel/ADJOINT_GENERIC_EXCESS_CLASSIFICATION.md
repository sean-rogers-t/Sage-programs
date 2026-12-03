# Which adjoint Springer–Cayley fibers contain families of regular conjugacy classes?

## The theorem

Let \(G\) be a simple, simply connected complex algebraic group of rank \(r\). Its adjoint generalized Cayley map is defined by
\[
 B(\theta_{\rm Ad}(g),X)=\operatorname{tr}(\operatorname{Ad}(g)\operatorname{ad}X),
\]
where \(B\) is the Killing form. For a proper Levi subgroup \(K\), write \(Z_K^\circ=\{h\in\mathfrak z(\mathfrak k):Z_G(h)=K\}\). There is a dense Zariski open \(U_K\subset Z_K^\circ\) such that for every \(h\in U_K\), the actual scheme
\[
 F_h=\theta_{\rm Ad}^{-1}(h)\cap G_{\rm reg}
\]
is either empty or smooth and pure of dimension \(\dim K-r+e\). The following rules determine which alternative holds and give \(e\). Purity means there is only one excess dimension on an occupied stratum. Distinct components or orbits can have that same dimension.

**There are exactly three pairs up to conjugacy with positive excess.**

| Ambient group | Derived root system of \(K\) | \(e\) | \(\dim F_h\) | Free conjugacy parameters |
|---|---|---:|---:|---|
| \(E_6\) | \(A_5\) | 2 | 32 | \(x_2,x_4\) |
| \(E_7\) | \(A_5\) with perpendicular root system \(A_2\) | 1 | 31 | \(x_3\) |
| \(E_7\) | \(A_5+A_1\) | 1 | 33 | \(x_3\) |

Here \(x_i=\chi_{\wedge^i\mathbb C^6}\) on the \(SL_6\) factor, on a finite central cover. In Bourbaki numbering the positive \(E_7\) rows have retained nodes \(24567\) and \(124567\). The other two standard single \(A_5\)'s in \(E_7\) have only two perpendicular roots. The distinguished one has six. On the three positive rows the conclusions hold for every centralizer-exact target.

**Classical groups.** Use \(SL_N\) for \(N\ge2\), \(B_n,C_n\) for \(n\ge2\), and \(D_n\) for \(n\ge4\). Handle low-rank isomorphisms in their simple type, in particular \(D_3=A_3\). In type \(A\) use the defining blocks of \(SL_N\). The fiber is nonempty exactly when all blocks have size at most two and at least one block is a singleton. In \(B_n,C_n,D_n\), write the matrix image of \(K\) with defining blocks \(\prod_i GL_{b_i}\) and residual orthogonal or symplectic factor of rank \(m\). Thus \(\sum b_i+m=n\). Absorb \(SO_2\) into the singleton blocks in type \(D\). Nonemptiness is equivalent to
\[
 \max_i b_i\le4,\qquad
 m\le 2\ (B),\quad m\le1\ (C),\quad m\le3\ (D).
\]
Every occupied classical case has \(e=0\). These are the earlier all-rank conclusions, with the finite central covers for the spin groups. [Block theorem](CLASSICAL_ADJOINT_FIBERS.md) · [Independent all-rank argument](ADJOINT_COEFFICIENT_CONTROLS.md)

**Exceptional groups.** The following table gives precisely the cases of nonempty fiber with \(e=0\). Add the three positive rows above. Every other case is empty for a generic exact target. The torus Levi satisfies all the vacuous component conditions.

| Ambient group | Necessary and sufficient condition for excess zero and nonemptiness |
|---|---|
| \(G_2\) | Every proper Levi |
| \(F_4\) | Every proper Levi except the maximal \(B_3\) and \(C_3\) |
| \(E_6\) | Every simple factor of \([K,K]\) is \(A_j\) with \(j\le2\) |
| \(E_7\) | Every simple factor of \([K,K]\) is \(A_j\) with \(j\le3\) |
| \(E_8\) | Every simple factor of \([K,K]\) is \(A_j\) with \(j\le5\) |

The three \(E\)-type cutoffs have an intrinsic formulation. If \(M\) is the largest simple-root coefficient of the highest root of the ambient system, the zero-excess condition is that all factors are type \(A\) and the Coxeter number of each factor is at most \(M\). The values of \(M\) are \(3,4,6\). This compact equivalence follows from the family proofs below. The proof uses branching and geometry specific to those families.

## What forces the exceptions?

On the regular quotient of the Levi let \(z\) be the connected-center coordinates and \(x\) the derived fundamental characters. Write the full restricted adjoint character as \(\Phi=\sum_a z^aP_a(x)\). The quotient fiber equations are \(\partial_x\Phi=0\) and \(D_z\Phi=c\), where \(D_z\) denotes logarithmic derivatives and \(c\) is the Killing pairing with \(h\). General root data give three tests. On a flat central stratum of codimension \(d\), a vertical stationary branch of dimension \(t\) must be generically smooth for the original equations. Its differential \(\sum z^a a\otimes dP_a\) must span the \(d\) normal directions. Finally the graph of its scalar critical value must have finite horizontal torus stabilizer. Each branch passing all three contributes \(t-d\). The proof checks both occurrence and exhaustion, including branches above singular complementary coefficient loci. [General proof and formulas](BRANCHING_CRITICAL_VALUE_NORMALS.md) · [Independent proof and counterexample tests](ADJOINT_NORMAL_PACKET_AUDIT.md)

For an \(SL_6\) factor, the two endpoint characters \(x_1,x_5\) pair with unit coefficient. Eliminating them leaves three candidate free coordinates \(x_2,x_3,x_4\). In the \(E_6\) contact Levi the coefficient of \(x_3\) is an \(SL_2\) trace with simple zeros. Its normal derivative fixes \(x_3\), while \(x_2,x_4\) do not occur in any \(P_a\). In the occupied \(E_7/A_5\) case the defining and dual \(SL_3\) traces fix \(x_2,x_4\), leaving \(x_3\) absent. Retaining a complementary \(A_1\) replaces one of these central equations by a derived equation and leaves the same free coordinate. In \(E_8\) all three complementary traces occur with independent derivatives, leaving no freedom. A unit interior coefficient accounts for the two empty \(E_7/A_5\) embeddings. [Single-factor proof](SINGLE_A_LEVI_BRANCHING.md) · [Complementary-factor argument](ADJOINT_LEVI_FACTOR_TRANSFERS.md)

These explanations also give the geometry after conjugation. In the three positive cases the actual geometric quotient by regular \(K\)-orbits is a finite disjoint union of affine spaces \(\mathbb A^e\). On the isogeny cover each affine space has one fixed central coordinate and fixed active coordinates. The finite kernel acts by translation freely on the connected-center coordinate, so no nontrivial element stabilizes an individual affine component. Its quotient identifies whole copies without changing their affine-space structure. There are two ordered central sheets on the cover for the first row and six for each of the two \(E_7\) rows. The kernel orders are \(2,3,6\), respectively. Indeed the full-rank product cover degrees for \(A_5+A_1\) in \(E_6\) and \(A_5+A_2\) in \(E_7\) are the indices of their coroot lattices, \(\sqrt{6\cdot2/3}=2\) and \(\sqrt{6\cdot3/2}=3\). The complementary \(SL_2\times\mathbb G_m\) cover of the \(SL_3\) Levi adds a factor of two in the mixed case. Consequently the three parameter varieties are exactly **one affine plane, two disjoint affine lines, and one affine line**, in table order. In every other occupied case the quotient is a finite nonempty reduced set for \(h\in U_K\). [Independent descent and sheet count](ADJOINT_NORMAL_PACKET_AUDIT.md)

**Trace consequence.** For the central weight spaces \(\mathfrak g_a\) of \(\mathfrak g\), *every* individual function \(g\mapsto\operatorname{tr}(\operatorname{Ad}(g)|_{\mathfrak g_a})\) is constant along each irreducible component of a generic regular fiber. In a zero-excess component this follows from conjugation invariance. In each positive case the displayed free variables are absent from every graded character. All other coordinates and the central lift are fixed. Thus even the functions \(v\mapsto\chi_{\rm Ad}(vg)\) for every \(v\in Z(K)^\circ\) cannot distinguish the continuously varying conjugacy classes within such a component. The general tangent exact sequence shows why this is stronger than constancy of their sum and first moments. [Partial traces and higher central derivatives](ADJOINT_PARTIAL_TRACES_AND_EXCESS.md)

## Why the list is exhaustive

1. **Classical series and unequal root lengths.** The block theorem in arbitrary classical rank bounds the allowed block sizes by the spectral equation and excludes a free scalar trace on every dominating component. In \(G_2\) the two rank-one characters and their complete quotient curves give zero excess. The torus case follows from the Killing Hessian. In \(F_4\) a unit derived partial excludes \(B_3,C_3\). The middle \(B_2\) case survives entirely over a multiplier zero curve with varying normal direction. The other cases use paired-coordinate elimination, independent nonsingular Hessian witnesses and complete rank-boundary dimension estimates. The \(B_5\) and \(C_5\) Levis with identical central adjoint characters give opposite answers because the \(Sp_4\) derived fundamental coordinate in the latter has unit partial. [\(G_2\) proof](G2_ADJOINT_FIBERS.md) · [\(F_4\) proof](F4_ADJOINT_FIBER_DIMENSIONS.md) · [Weight-space comparison](SINGLE_A_LEVI_BRANCHING.md)
2. **Types of derived factors in the exceptional simply laced groups.** A \(D\) or \(E\) factor has a fundamental adjoint coordinate with derivative one. An exterior root has projected squared norm strictly less than two and cannot contribute that coordinate. For a Levi of type \(A\) on every component the internal endpoint product survives, and the external tensors are built from fundamentals of distinct factors. Single-factor root packets give the stated outcomes for every chain. Separate proofs handle every singular multiplier locus in the occupied chains and the scalar symmetries in the excluded chains. [Root-length obstruction](EXCEPTIONAL_ADJOINT_CONTACT_FIBERS.md) · [Single-chain classification](SINGLE_A_EXCEPTIONAL_EXCESS.md)
3. **Interacting factors.** For factors of rank at most two, common full-rank subsystem characters supply generic dominance with independent estimates on every remaining component. In particular all \(A_2^t,\ t\ge2\), have empty fibers in type \(A\) and nonempty fibers of dimension \(6t\) in type \(D\) and in the exceptional simply laced types where they occur. In the exceptional \(A_2^2\) case the entire locus where the derived quadratic block loses rank misses a generic target. [All small factors](SMALL_FACTOR_ADJOINT_FIBERS.md) · [Complete \(A_2^t\) boundary proof](A2_PAIR_BOUNDARY_AUDIT.md) · [Independent full-root calculation](A2_PRODUCT_EXCEPTIONAL_BRANCHES.md)
4. **Larger interacting factors.** In \(E_6,E_7\) the paired endpoints reduce the two-factor problem to multipliers and their residual scalar. A varying scalar or a varying normal supplies dominance in the occupied models. For the excluded models the full central moment loses a direction even on the rank-drop locus. In \(E_8\), two \(SL_5\) factors yield a nonsingular quadratic Hessian at the ordered fifth roots of unity. This proves dominance for their refinements. Separate bounds on the kernel dimension over every rank stratum exclude any larger component. A complementary \(SL_3\times SL_2\) solves \(A_5+A_1\). An inherited unit excludes \(A_6+A_1\). The same \(SL_5\) witness plus prior full-boundary proofs complete all patterns with three or more factors. [Two-factor \(E_6,E_7\) proof](E6_E7_TWO_FACTOR_EXCESS.md) · [Two-block \(E_8\) proof](E8_TWO_BLOCK_REFINEMENTS.md) · [Remaining transfers and three-factor proof](ADJOINT_LEVI_FACTOR_TRANSFERS.md)

At every exact target equivariance puts the actual fiber in \(K\) scheme-theoretically. A regular representative above each Levi quotient point exists even on a reflection wall. Its centralizer in \(G\) lies in \(Z_G(h)=K\). Thus the smooth surjective regular Levi quotient lifts the accepted components to the group with relative dimension \(\dim K-r\). The prior generic-smoothness theorem applies to the actual schemes. None of the upper bounds uses a nonsemisimple-source deletion or a reduced replacement for an unverified original fiber. [Group-fiber reduction](GENERAL_CAYLEY_FIBER_CRITICAL.md) · [Earlier all-type generic-smoothness proof](ADJOINT_GENERIC_FIBER_THEOREM.md)

## Checks, attribution and scope

The coverage audit compares the closed rule to the results of the family proofs for every proper standard exceptional subset. The counts are indexed by standard subsets, so Weyl-conjugate entries can occur more than once. The separate root calculations verify the embeddings used for transfers.

| Type | Empty | Excess zero | Excess one | Excess two |
|---|---:|---:|---:|---:|
| \(G_2\) | 0 | 3 | 0 | 0 |
| \(F_4\) | 2 | 13 | 0 | 0 |
| \(E_6\) | 18 | 44 | 0 | 1 |
| \(E_7\) | 21 | 104 | 2 | 0 |
| \(E_8\) | 20 | 235 | 0 | 0 |

Taken together these are 463 proper standard subsets. The historical smoothness certificate is one input. Two independently written character calculations checked the \(A_2^t\) milestone. Further independent reviews checked the common subgroup witnesses, their all-component upper bounds, the central-stratum criterion, and the remaining two-factor calculations. The full-mode replay of the last \(E_8\) certificate checked the 69-file manifest and reran all 59 selected ideal-membership checks at each of the primes 32003 and 32009 with the pinned engine. Both runs and the subsequent native and coverage audits passed. This replay addresses that certificate. The characteristic-zero deductions and the passage to group fibers rely on the written geometric arguments. [Coverage checker](tools/audit_adjoint_excess_coverage.py) · [Small-factor and two-block cross-audit](TWO_BLOCK_SMALL_FACTOR_CROSS_AUDIT.md) · [Second two-factor and \(F_4\) cross-audit](EXCEPTIONAL_TWO_FACTOR_CROSS_AUDIT.md) · [Review package](review/adjoint-generic-fibers/README.md)

Kostant and Michor supply the generalized Cayley map and its equivariance and centralizer properties. Kostant's Levi branching work identifies the nonzero central weight spaces as irreducible Levi modules. Steinberg's regular quotient gives the group lift. Garibaldi, Guralnick and Rains study invariant derivatives and critical points of the adjoint trace. The existing project's generic-smoothness proof, classical classification and special controls are additional inputs. The closed all-type occupancy and excess classification above is a deduction in this program with internal independent audits. Literature priority and external review are unverified. Generic degrees, counts of the finite regular conjugacy classes, and the behavior of fibers at all special central targets are further questions. [Kostant–Michor](https://arxiv.org/abs/math/0109066) · [Kostant on Levi weight spaces](https://arxiv.org/abs/0711.2809) · [Garibaldi–Guralnick–Rains](https://arxiv.org/abs/2312.03101)
