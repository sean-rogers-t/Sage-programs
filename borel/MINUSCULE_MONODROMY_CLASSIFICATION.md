# Inverse monodromy for minuscule and quasi-minuscule representations

## What is classified

Take a nontrivial irreducible representation of a complex simple simply connected group. For every minuscule and quasi-minuscule highest weight, the tables below give the actual geometric permutation group of the generic inverse of its Springer–Cayley map. All degree and group formulas refer to this fixed representation. They do not compute the minimum degree among equivariant rational maps.

The **effective points** identify translations by the representation kernel. The **full points** restore those lifts, so their number is the effective degree times the kernel order. The **ordered** target is the Cartan. The **unmarked** target is its Weyl quotient, with simultaneous Weyl return on inverse points. The group over the full Lie algebra is the unmarked group on full points. Unless explicitly stated, forgetting the marking leaves the group unchanged. All actions below are specified up to relabeling.

For a finite group \(D\) and \(p\) regular \(D\)-torsors define
\[
 E(D,p)=\ker(D^p\longrightarrow D_{\rm ab})\rtimes S_p,\qquad
 W(D,p)=D^p\rtimes S_p .
\]
Each acts by shifts inside torsors and permutations of torsors. The arrow multiplies in the abelianization. For \(D=C_2\) these mean all pair permutations with respectively even or arbitrary total flips. Write \(C_j\) for the cyclic group of order \(j\).

## Minuscule table

In type A use \(SL_N\), \(d=\gcd(N,k)\), and
\(m=(N/d)\left\langle{N-1\atop k-1}\right\rangle\), using the Eulerian number counting permutations with \(k-1\) descents. In the middle row let \(D(k)=C_k\rtimes C_2\) with inversion action. In the half-spin rows put
\(h=2^{n-1}(n^2-3n-2)+4n\).

| Weight | Effective degree | Effective ordered group | Full ordered group |
|---|---:|---|---|
| \(A_{N-1},\omega_k,\ 2k\ne N\) | \(m\) | \(S_m\) | \(E(C_d,m)\) |
| \(A_{2k-1},\omega_k,\ k\ge3\) | \(m\) | \(E(C_2,m/2)\) | \(E(D(k),m/2)\) |
| \(A_1,\omega_1\) | 2 | \(S_2\) | \(S_2\) |
| \(A_3,\omega_2\) | 8 | vector D of rank 3 | vector D of rank 3 |
| \(B_n,\omega_n,\ n\ge2\) | \(2n\) | \(E(C_2,n)\) | same |
| \(C_n,\omega_1,\ n\ge2\) | \(2^n\) | vector C | vector C |
| \(D_n,\omega_1,\ n\ge4\) | \(2^n\) | vector D | vector D |
| \(D_4,\omega_3,\omega_4\) | 16 | vector D | vector D |
| \(D_n,\omega_{n-1}\) or \(\omega_n\), odd \(n\ge5\) | \(h\) | \(S_h\) | \(S_h\) |
| Same weights, even \(n\ge6\) | \(h/2\) | \(E(C_2,h/4)\) | \(E(C_2^2,h/4)\) |
| \(E_6,\omega_1,\omega_6\) | 1080 | \(S_{1080}\) | same |
| \(E_7,\omega_7\) | 7272 | \(E(C_2,3636)\) | same |

In the spin row of B **both unmarked groups** are \(W(C_2,n)\). The vector rows also have an unmarked change, given below. The two descriptions in rank two agree under \(B_2=C_2\).

### Vector convention in both tables

Use \(V=C_2^n\). The effective ordered group is \(V\) acting regularly, and the unmarked one is \(V\rtimes S_n\) acting affinely by coordinate permutations. In C these also give the full groups. In B and D use \(H=V\oplus C_2 b\) for the full ordered regular group. The full unmarked group is
\[
 H\rtimes (U\rtimes S_n),\qquad
 U=V\text{ in B},\quad U=\ker(\textstyle\sum:V\to C_2)\text{ in D}.
\]
The linear action fixes \(b\), permutes the basis vectors \(s_i\) of \(V\) and acts by \(s_i\mapsto s_i+u_i b\) for \(u\in U\). The extra spin coordinate matters even though it is invisible on effective sheets.

## Quasi-minuscule table with a zero weight

Put \(b_n=\binom{n-1}{(n-1)/2}\) for odd \(n\) and zero otherwise. Write \(M_n=2^{n-1}(2^n-n)-n b_n\). In the simply laced rows \(Z\) is the simply connected center.

| Highest weight | Effective degree \(m\) | Effective ordered group | Full ordered group |
|---|---:|---|---|
| Highest root of \(A_{N-1}\) | \(2^N-2\) | \(S_m\) | \(E(Z,m)\) |
| Highest root of \(D_n\) | \(M_n\) | \(S_m\) | \(E(Z,m)\) |
| Highest root of \(E_6,E_7,E_8\) | 918, 16832, 328320 respectively | \(S_m\) | \(E(Z,m)\) |
| \(B_n,\omega_1\) | \(2^n\) | vector B | vector B |
| \(C_2,\omega_2\) | 4 | vector B of rank 2 | vector B of rank 2 |
| \(C_n,\omega_2,\ n\ge3\) | \(M_n\) | \(S_m\) | \(E(C_2,m)\) |
| \(F_4,\omega_4\) | 96 | \(S_{96}\) | same |
| \(G_2,\omega_1\) | 6 | \(S_6\) | same |

Apart from the vector convention, the only change on forgetting the marking is the full \(A_1\) adjoint group, which becomes \(W(C_2,2)\).

## Why these tables exhaust the question

The representation-theoretic list is classical. For minuscule weights the pairing against each positive coroot is at most one. Necessity follows from the intermediate points of a longer root string, and sufficiency by lowering from each extremal weight, whose possible single steps then stay extremal. Reading the nodes of coefficient one in the highest coroot gives the first table, as in [Perrin, Table 1](https://doi.org/10.1112/S0010437X07002734). If all nonzero weights are one orbit and zero occurs, a root operator must connect the zero space to a root weight by irreducibility. Hence the dominant weight is the dominant root of one length. In a system with two lengths the highest long root gives the adjoint with both lengths. The highest short root works since all weights are in the root lattice and in the orbit hull, and the shortest nonzero vectors of that lattice are the short roots. Zero occurs by a root string. This gives the second table. Bourbaki numbering is used, with diagram conjugates included.

The trace map and the reduction of **degree** are published inputs from [Kostant–Michor](https://arxiv.org/abs/math/0109066). The explicit coefficient formula is [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538). Neither degree equality nor the coefficient formula by itself identifies a permutation group. The table assembles the following project deductions. The proofs and their independent checks are internal, with no priority assertion.

* [All exterior powers](A_EXTERIOR_GLOBAL.md), with an independent [angular contact proof](EXTERIOR_ANGULAR_PROOF.md) and [exact checks](EXTERIOR_ANGULAR_AUDIT.md), give type A. The middle kernel and the projective inversion together produce a dihedral torsor on full points.
* [Vector and short-root calculations](VECTOR_AND_SHORT_ROOT_MONODROMY.md) give the affine actions explicitly and reduce the short C character to the D adjoint by deleting zero weights. Triality and the low-rank identifications transport the actions. For an independent check of the shear in the vector lift, lift coordinate logarithms \(u_i\) to the lattice with even coordinate sum of periods, using \(t_i=\exp(2\pi i u_i)\). The flips are \(u_i\mapsto1/2-u_i\). Changing the sign of \(u_i\) conjugates this flip to one differing by an odd period, exactly \(b\). The degree bound is saturated by the commute-and-square relations.
* [Spin and half-spin](SPIN_MINUSCULE_MONODROMY.md) and the [independent audit](SPIN_MINUSCULE_AUDIT.md) distinguish the single half-spin maps from the direct sum of the two. The known full-spin calculation in Kostant–Michor supplies context.
* [Exceptional small representations](EXCEPTIONAL_MINIMAL_MONODROMY.md) with [independent checks](EXCEPTIONAL_MINIMAL_AUDIT.md) handle the remaining nonadjoint rows.
* [All adjoints](EXCEPTIONAL_ADJOINT_MONODROMY.md) and the [classical proof](CLASSICAL_ADJOINT_INVERSE_BRANCH_THEOREM.md) supply the simply laced zero-weight rows. The former also explains why pulling back from the unmarked target to the regular semisimple Lie locus leaves the permutation group unchanged, using geometrically integral generic conjugacy orbits.

These are statements about the generic inverse cover. They imply no global finiteness or assertion that every special fiber is reduced. The [conical inertia argument](CONICAL_INERTIA_THEOREM.md) explains why even some nonfinite examples have very large groups. Higher arbitrary weights remain a separate problem.
