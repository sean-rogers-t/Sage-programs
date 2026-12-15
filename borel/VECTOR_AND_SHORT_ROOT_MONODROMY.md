# Vector and short-root characters in the classical families

Here geometric groups are over \(\mathbb C\). Use a nonzero scalar normalization of the trace projection on a marked torus, with the usual orthogonal \(e_i\) coordinates. Write \(V=(\mathbb Z/2)^n\), with the coordinate basis labeled by the \(n\) axes. A group acting regularly on a fiber means it acts freely and transitively. All calculations below are deductions from the weight equations, root data and the earlier adjoint theorem. They also handle diagram transports such as triality.

## Vector cases

For the defining symplectic or orthogonal module (pulled back to Spin where appropriate), the nonzero weights are \(\pm e_i\). There is one additional zero weight in type B. Thus the effective torus has coordinates \(t_i\) and the inverse problem is
\[
 c_i=t_i-t_i^{-1}.
\]
The trace identification is invertible and Weyl equivariant. On the effective torus the degree is \(2^n\) and the ordered group is the regular \(V\). Indeed the \(n\) commuting replacements \(s_i:t_i\mapsto-1/t_i\) generate that many deck transformations, saturating the upper bound from the quadratics. A general meridian of \(c_i=\pm2\sqrt{-1}\) gives \(2^{n-1}\) simultaneous swaps. On forgetting the marking the group is \(V\rtimes S_n\), acting by affine permutations on \(V\).

For \(Sp_{2n}\) this is already the full answer. For \(\operatorname{Spin}_{2n+1}\) or \(\operatorname{Spin}_{2n}\) one must lift to the weight lattice. Adjoin
\[
 w^2=\prod_i t_i .
\]
The parity difference between the two choices of half-spin generator in D is immaterial here, since they differ up to sign by an integral weight. The degree on the simply connected torus is \(2^{n+1}\). Take the extra deck involution \(b:w\mapsto-w\) and extend each \(s_i\) by \(w\mapsto \sqrt{-1}\,w/t_i\). The replacements still commute and square to the identity, as direct substitution shows. They give all \(2^{n+1}\) deck transformations. Hence the full ordered group is the regular elementary abelian group
\[
 H=V\oplus\langle b\rangle.
\]
Here a Galois covering has monodromy the regular action commuting with the deck action. In the abelian case these two actions agree as permutation groups.

Write \(U=V\) in B, and \(U=\{u\in V:\sum u_i=0\}\) in D. The full unmarked group is
\[
 H\rtimes(U\rtimes S_n),
\]
in its affine action on \(H\). A coordinate permutation permutes the \(s_i\) and fixes \(b\). Inverting coordinates in \(I\) acts on \(w\) by dividing by \(\prod_{i\in I}t_i\). Conjugation therefore sends \(s_i\) to \(b^{[i\in I]}s_i\), fixing \(b\). This gives the faithful indicated linear action. On the effective torus the shear by \(b\) disappears. To see that the affine groups are exact, restrict to a free regular Weyl open where the inverse family is étale. A loop lifts to a path between markings and acts on a chosen fiber torsor by a translation followed by the corresponding Weyl automorphism. All translations are already present over the ordered base, and all Weyl returns occur by connectedness. This proves both unmarked formulas.

The \(SL_2\) vector specializations agree with the [rank-one calculation](A1_IRREDUCIBLE_MONODROMY.md) when interpreted through \(B_1\) or \(C_1\). For \(A_3,\Lambda^2\) use the \(D_3\) formula. For \(D_4\) the diagram automorphisms carry the vector result to both half-spin representations, with their corresponding translation kernels.

## The remaining classical short-root character

For \(C_n,\ n\ge3\), the nonzero weights of \(V_{\omega_2}\) are the short roots \(\pm e_i\pm e_j\), each once. This follows by removing the invariant line from the exterior square of the defining representation. The zero weights do not affect the torus gradient. The effective torus has the even-sum lattice, hence exactly the effective \(D_n\) adjoint problem. The simply connected \(C_n\) torus has the full coordinate lattice, an index-two enlargement, corresponding to the matrix torus in D.

Put \(b_n=\binom{n-1}{(n-1)/2}\) for odd \(n\), zero otherwise, and \(m=2^{n-1}(2^n-n)-n b_n\). The [adjoint classification](CLASSICAL_ADJOINT_INVERSE_BRANCH_THEOREM.md) gives \(S_m\) on the effective inverses and all even flips with \(S_m\) on the \(2m\) individual inverses over the ordered base. This includes \(n=3\) by \(D_3=A_3\), giving \(m=14\). Enlarging the Weyl group from D to C cannot increase either group. Indeed the effective product equals the identity by the adjoint product theorem, and we may choose all origins with product the identity upstairs. Every signed coordinate permutation preserves this product and fixes the diagonal order-two kernel. Thus no odd total flip can be introduced. For \(n=2\) the short-root case transports to the \(B_2\) vector problem instead.

In type B the short-root representation is the vector case above. The simply laced quasi-minuscule representations are adjoint. For \(F_4,G_2\) see the [exceptional calculation](EXCEPTIONAL_MINIMAL_MONODROMY.md). For every actual group representation here the Lie algebra target has the unmarked group, by simultaneous conjugation and the geometrically integral generic orbit as explained in the [all-type adjoint proof](EXCEPTIONAL_ADJOINT_MONODROMY.md).

The torus equations are instances of [Rogers, Theorem 1](https://arxiv.org/abs/1701.01538) and the underlying trace construction is [Kostant–Michor](https://arxiv.org/abs/math/0109066). No novelty claim is made.
