# What rational information can be shared by several inverse maps?

## A consequence that does not require settling the signs

Take any list covered by the [simultaneous alternating and lift theorem](REGULAR_LIFT_AND_SIGN.md). In particular this includes *arbitrary* finite lists of strictly dominant weights of one fixed simply laced group of rank at least four, even incomparable weights and even when the permutation sign is unknown. Use the same trace-normalized target and remove duplicate and equivalent problems as specified there. Take one generic inverse point for each remaining representation. Let \(K\) be the rational function field of the base and \(E_i\) the field obtained by adjoining the \(i\)-th point. Use the actual simply connected inverses first. Write \(D_i\) for their deck groups.

**Theorem.**

1. These inverse fields are linearly disjoint as a family. Every tuple of independent choices occurs under one continuation. This can hold even when their splitting fields have quadratic or other abelian correlations.
2. Every intermediate field in \(K\subseteq E_1\cdots E_l\) is obtained by retaining some subset \(J\) of the inverse points and then taking invariants under **any subgroup**
\[
                       H\ \le\ D_J=\prod_{i\in J}D_i .
\]
   Both \(J\) and \(H\) are unique for the actual embedded intermediate field, once the points and deck actions are fixed. Its degree is \(\prod_{i\in J}[E_i:K]/|H|\). The empty set gives \(K\).
3. A rational map over the target from the data \((J,H)\) to \((J',H')\) exists precisely when \(J'\subseteq J\) and some \(d\in D_{J'}\) satisfies
\[
                       d\,\mathrm{pr}_{J'}(H)\,d^{-1}\subseteq H'.
\]
   All such maps are projections followed by deck changes and the indicated quotient. In particular the automorphism group over \(K\) is \(N_{D_J}(H)/H\). The full compositum has exactly the product deck group.

These conclusions apply over the ordered, simultaneous quotient and Lie bases. At intermediate central levels one can work upstairs and require the corresponding translation subgroup to act trivially on retained data. These are project deductions from the group theorem. They classify rational factorizations at the generic point. Extending such maps to particular compactifications is a separate problem.

For example two distinct regular E7 weights always admit independent choices of individual inverse points. On the joint problem one can quotient by the **diagonal** involution on the two sets of pairs. This forgets which simultaneous choice of origins was made but retains a relative bit. Quotienting the two factors independently would lose it. The theorem specifies every such possibility, including for an arbitrary list of weights.

## Proof by invariant equivalences

Use the finite set \(X_i\) of inverse sheets, a disjoint union of \(p_i\ge7\) free \(D_i\)-orbits. Call the orbit of a sheet its position. The simultaneous group \(\Gamma\) commutes with every deck action and contains the direct product of
\[
            P_i=\ker(D_i^{p_i}\to (D_i)_{\rm ab})\rtimes A_{p_i}.
\]
These assertions are the substantial geometric inputs. For all three bases this lower group acts on the same labeled sheets. It is transitive on the full product \(X\), proving the first assertion by the field and orbit correspondence in a common normal closure. In particular the degree of the compositum is the product, for any choices in the closure.

A point stabilizer in \(P_i\) is transitive on **all** sheets outside its position. The alternating group moves the other positions transitively and a shift can be balanced at a spare position. Consider a \(\Gamma\)-invariant equivalence relation on \(X\). If equivalent \(x,y\) differ in position at index \(i\), use just this point stabilizer for \(x_i\) in factor \(i\). All the resulting tuples equivalent to \(y\) agree off \(i\) and run over every sheet outside the position of \(x_i\). In the slice with these other coordinates fixed, translating this relation by \(P_i\) identifies the complement of *each* position to one class. The complements intersect, so that entire slice is identified. Transitivity on the other factors does the same in every slice. Thus coordinate \(i\) is forgotten.

Forget all coordinates of this kind. Equivalent remaining tuples agree in position in every coordinate. They therefore differ by a unique deck element. For a tuple \(x\) the set of \(h\) with \(hx\sim x\) is independent of \(x\), by transitivity and commutation with the deck actions. It is a subgroup by transitivity of the equivalence relation and finiteness. This proves the second assertion by Galois correspondence, including uniqueness because a retained index still distinguishes positions.

Finally compose any map of the indicated quotients with the map from \(X\). Evaluate at a fixed tuple \(x\). The result, an \(H'\)-orbit of tuples, must be fixed by the stabilizer of \(x\) in \(\Gamma\). At any target index \(i\) the only position fixed by the indicated alternating point stabilizer is the position of \(x_i\). Therefore the output is the orbit of \(d\,\mathrm{pr}_{J'}x\) for some \(d\in D_{J'}\). Equivariance forces this formula on all tuples. Factorization through the source quotient gives exactly the two stated conditions. For automorphisms left multiplication by \(d\) on the finite set gives the normalizer quotient (use inverses on functions). This proves the theorem.

## Independent check

One can verify the forgetting step directly in stabilizer groups. In the Galois correspondence a block through \(x\) is the orbit of an overgroup \(L\) of \(\Gamma_x\). If \(l\in L\) changes position in factor \(i\), \(L\) contains two copies of individual sheet stabilizers in \(P_i\), one conjugated by \(l\) in that same normal factor. They generate a subgroup transitive on \(X_i\), since each is transitive outside its own position and those complements overlap and cover. Thus \(Lx\) contains every variation at index \(i\). This recovers the only step that could have allowed a shared sign to force an extra intermediate field.

The [finite check](tools/audit_joint_intermediate.py) independently enumerates invariant equivalence relations as unions of orbitals in two small models. The first compares independent factors with a common odd permutation bit added. The second tests a nonabelian deck group. These are controls on the group argument. Their small degrees are chosen for exhaustive enumeration.
