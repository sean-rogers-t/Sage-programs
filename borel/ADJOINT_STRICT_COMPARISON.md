# Mixing the adjoint and strictly dominant inverse problems

**Additional deduction.** In E8 the original adjoint inverse permutation group is independent of the entire simultaneous group of any finite strictly dominant list. In E6 the same conclusion holds if all strict entries are non-self-dual. Use the split geometrical problem over complex constants with the usual trace normalization. Independence means the direct product on actual inverses, both on the ordered base and on the quotient and Lie bases. The [adjoint theorem](EXCEPTIONAL_ADJOINT_MONODROMY.md) and the [strict theorem](STRICT_EXCEPTIONAL_MONODROMY.md) are inputs.

## E8 via the projective limiting Hessian

It suffices to show that a distinguished strict branch cannot be the adjoint branch. Each strict branch then gives odd inertia exclusive even after adjoining the adjoint cover. Its normal closure supplies its whole symmetric group independently. The joint projection on the adjoint factor is surjective, giving the result.

Fix a strict highest weight \(\lambda\). At target infinity in projective direction \([\lambda]\), the limiting **affine normal directions** to the strict branch contain a projective space of dimension \(r-2\), \(r=8\). Indeed the [prescribed-normal vertex calculation](INVARIANT_LINE_MONODROMY.md) allows every general limiting normal annihilating \(\lambda\), approaching infinity in exactly this direction. The trace scalar does not change this conclusion. One works at smooth points or approaches the chosen fold germs by smooth points.

In contrast, take any sequence of smooth general adjoint branch points tending to the same point at infinity. Lift to critical inverses, so the normal is killed by the symmetric logarithmic Hessian. Such lifts exist generically by the adjoint proof. Use the [finite projective root-polytope map](EXCEPTIONAL_GAUSS_WORK.md). After passing to a subsequence the lift limits to one of **finitely many** points there. The homogenized Hessian has limit, up to choice of local frame,
\[
                    H_x=\sum_{\alpha}\alpha\alpha^{t}x_\alpha
\]
in root monomial coordinates. The limiting normal is in its kernel. The nonzero coordinates are precisely the roots of a proper face. For a simplex face they are linearly independent, since the face lies at nonzero height. The rank equals the number of vertices by the matrix product with a full-column-rank matrix, an invertible diagonal and the transpose. A singleton would give a root direction, impossible since a root lies on reflection walls and \(\lambda\) is regular.

The only remaining possibility is a whole crosspolytope facet. In its coordinates the root vectors are \(e_8\pm e_i\) for \(1\le i\le7\). Write \(a_i,b_i\) for the two nonzero monomial values. The angular block is diagonal with entries \(a_i+b_i\), and the mixed entries are \(a_i-b_i\). If all diagonal entries are nonzero the rank is already at least seven. Otherwise the corresponding principal two-by-two determinant is \(-(a_i-b_i)^2\ne0\). Thus in every case the rank is at least two.

The possible normals at this direction lie in a **finite union** of projective spaces of dimension at most \(r-3\). This excludes equality. The finiteness and base-point-free hypotheses here are important. Compactness by itself would give a union of unknown dimension, and normalizing all monomials could otherwise erase the leading target direction.

## E6 via opposition

The adjoint branch is invariant under target negation, by inversion on the torus and self-duality. Negation takes the strict branch to the branch of the dual. For a non-self-dual input these are distinct by the [E6 branch comparison](E6_JOINT_BRANCH.md). Hence each of the specified strict meridians still gives its independent zero-total group with trivial adjoint action. After dividing them out, the only remaining strict quotient is the abelian ternary space of totals. The adjoint group has no nontrivial abelian ternary quotient. Its shift differences are commutators (permute a difference fixing one endpoint), and its packet group is symmetric. The subdirect product lemma now gives the direct product.

In both cases the unmarked and Lie actions contain the ordered action and have no larger marginal actions. This finishes the proof. The same split arithmetic comparison works after adjoining the forced constants. Over smaller fields the orientation reversal, when present, is shared in E6. This last clause follows from the individual arithmetic upper bounds, geometric independence and the action on the common center.

**Limits.** This argument leaves self-dual E6 and E7 mixed lists open. It makes no assertion for arbitrary weights on walls, or that every numerical specialization of the mixed problem has full group. A plausible route would bound limiting normal directions over the base points of the adjoint scalar system after resolving them. The E8 rank argument would need a bound on the entire union over those exceptional fibers.

