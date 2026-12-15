# Diagram descent for the E6 inverse problem

The [split arithmetic theorem](STRICT_ARITHMETIC_MONODROMY.md) extends to lists permuted by an outer form. This resolves an ambiguity in asking for arithmetic monodromy of a non-self-dual label over such a field. An individual label need not be defined. One can descend the **tagged union** of its conjugate inverse sets. The tags remain part of the object, even if a point on a special fiber were to occur more than once.

## Statement

Let \(G/k\) be a simply connected form of E6 in characteristic zero, with diagram sign \(\delta\) on the absolute Galois group. Write \(\epsilon\) for the action on the cube roots of unity, also a sign. Work over the generic Lie target and take a finite list without repetitions of strictly dominant geometric weights, stable under the diagram action. Use their absolute trace-normalized maps. The maps descend in this sense by equivariance and independence of the choice of module within an isomorphism class. No descent of individual vector spaces is required.

Let \(H\) be the [geometric group](STRICT_EXCEPTIONAL_MONODROMY.md) on the tagged set. In suitable packet coordinates the full arithmetic group is
\[
                              H\rtimes A .
\]
Here \(A\) is the **image** of the following two actions taken together.

1. Move the labels by opposition if \(\delta=-1\). Use the same numbering of packets for dual entries under this abstract permutation.
2. In **all** triple entries, multiply the position inside each triple by \(\epsilon\delta\). Omit this action if there are no triples.

In particular the constants of the joint splitting field are precisely the compositum of the fields detected by the two actions. Either action may be absent, and they may detect just one common quadratic field. The second is the true action on the center. Multiplication of positions here means in additive coordinates modulo three. The packet numberings are arbitrary, and give no rational identification between distinct covers.

For example twist a split E6 over \(\mathbb Q\) by the quadratic diagram action of \(\mathbb Q(\mu_3)\). For a list of self-dual strict labels the entire geometric group now occurs **regularly over the rationals** on the Lie target. There is no extra constant extension. Each entry has the sum-zero triple group. By the general translated [line theorem](STRICT_LINE_MONODROMY.md) on a Cartan and descent one can already obtain regular one-parameter realizations for this quasi-split example, as explained below.

## Proof by simultaneous choices of products

At a geometric generic target all inverses lie in its centralizing torus. Mark this torus. Identify coweights with covectors by the normalized root metric. A Galois element acts in this marking on lattices as \(g=\delta w\), \(w\in W\), since the nonidentity diagram automorphism is \(-w_0\). Here lattice action already accounts for changing the marking. Constants are acted on separately.

In the triple entries, on the adjoint torus take \(p_\lambda\) equal to the product of all effective inverses. Use common oriented normals \(v_J\) on all contributing hyperplanes, transported by the Weyl group. This is possible since if a stabilizer reversed a normal then every order there would vanish. With \(\ell_J\) the corresponding linear form, the arithmetic product calculation gives
\[
             p_\lambda=\prod_J n_{\lambda,J}(\ell_J),\qquad
             \sum_J n_{\lambda,J}=0 .
\]
Here \(n_{\lambda,J}\) is a cocharacter evaluated on the indicated scalar. The sum vanishes by Weyl invariance. Negating the target therefore preserves the product, and dualizing inverts it. Thus \(n_{\lambda^*,J}=-n_{\lambda,J}\).

Choose once for all a cube root \(u_J\) of every \(\ell_J\) evaluated at the moving target. Choose the origins in all triples of entry \(\lambda\) so their product equals the lift
\[
                    R_\lambda=\prod_J(3n_{\lambda,J})(u_J)
\]
in the simply connected torus. This is possible since its image is \(p_\lambda\), and changing a single origin adjusts by any central element.

For a Galois element \(\sigma\) carrying \(\lambda\) to \(\lambda'\) one has
\[
 \sigma(\ell_J)=\delta\ell_{wJ},\quad
 \sigma(u_J)=\delta\zeta^{b_J}u_{wJ},\quad
          g n_{\lambda,J}= n_{\lambda',wJ},
\]
for some exponents \(b_J\) and a chosen primitive cube root \(\zeta\). The form identity uses rationality of the target as a point of the generic twisted Lie algebra. A scalar sign is its own cube root. The extra signs in the product cancel by the zero sum of cocharacters. Hence \(\sigma(R_\lambda)/R_{\lambda'}\) is a central product whose exponents are the geometric wall column entries with common coefficients \(b_J\), indexed after Weyl transport. This ratio measures exactly the sum of the affine displacements for that entry in the chosen coordinates. The linear part in every triple is \(\epsilon\delta\), since the lattice sign inverts the center while Weyl transport fixes it.

It follows that the displacement vector, in destination order, belongs to the allowed geometric total space. Compose with a geometric element to remove **all** displacements and packet permutations, including the entire internal action in singleton entries. What remains is just the pair of permutations defining \(A\). The geometric group is normal and has trivial intersection with these pure actions. Every constant Galois action occurs since the Lie target is a vector space. This proves the formula and the assertion on constants. An inner twisting cocycle contributes no additional action. After diagonalization the remaining torus conjugations act trivially.

## One variable in the example

For the quasi-split twist just used choose the maximal torus in its rational pinned pair, stable under descent. Its Lie algebra is a rational affine space over the ground field. Over an algebraic closure this recovers the usual ordered problem. The preceding proof applies directly with the rational target on this Lie subspace, and gives the same arithmetic bound. Choose a rational general translated line in this space. Such choices exist by Zariski density and the line theorem over algebraic constants. For self-dual entries all totals vanish and the center is rational. The upper bound on the line also follows immediately by multiplying chosen origins. Their product is central by the product identity on the good open, so its displacement is trivial. Consequently the splitting cover is geometrically connected over the rational function field of one variable with the indicated group and action. Hilbert irreducibility also gives rational specializations. These statements are about permutation groups on general inverse sets. They give no bound on small specialization parameters.

