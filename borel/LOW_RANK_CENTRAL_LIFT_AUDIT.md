# Three rational inverse points detect the complete central lift group

Let \(T'\to T\) be a connected torus isogeny of degree two, and \(T\to\mathbb A^n\) a dominant generically finite map defined over \(\mathbb Q\) of degree \(m\ge3\). Assume the geometric generic monodromy on its inverse points over the ordered target is \(S_m\), and that on the central lifts the sum of all flips vanishes. In the classical adjoint applications the latter is the [sheet-product theorem](SELF_DUAL_SPRINGER_SHEET_PRODUCT.md). At any odd prime of good definition, the following certificate suffices for the entire geometric lift group to be \(G(2,2,m)\).

**Criterion.** At a single rational target modulo \(p\), exhibit three distinct smooth rational effective inverse points at which the torus map has nonzero Jacobian. Suppose one of their central lifts splits over \(\mathbb F_p\) and one is nonsplit. Then the geometric kernel contains every even flip vector. There are no conditions on the residue degrees or ramification of the other points in this specialized fiber.

**Proof.** Choose a rational integral lift of the target with the indicated reductions and away from the generic branch complement's closed exceptional locus. Such lifts are Zariski dense in the target. The rational specialization group embeds, up to labeling, into the arithmetic generic permutation group on the finite étale cover. For example this follows from the action of its étale fundamental group at the rational point. The three smooth residue points lift uniquely to rational \(p\)-adic effective sheets by Hensel's lemma. The central isogeny is étale at odd \(p\); Frobenius on their two lifts agrees with their indicated split or nonsplit residue behavior. For a twisted rational representative, apply uniqueness after passing to the unramified quadratic extension, then descend the effective point. Even if other special sheets ramify at \(p\), choose any lift of residue Frobenius in the decomposition group. It fixes these three effective labels with the stated flip parities.

Let \(\sigma\) be the arithmetic element so obtained. Choose fixed labels \(i,j\) of opposite flip parity and a third fixed label \(l\). Geometric effective monodromy supplies a geometric element \(\tau\) inducing \((ij)\), with arbitrary central phases. The geometric group is normal in the arithmetic group. Since \(\sigma\) fixes \(i,j\), the commutator \(\sigma\tau\sigma^{-1}\tau^{-1}\) is a pure geometric translation. On the pair \(i,j\), the flip in each position is the sum of the two opposite parities; the shifts of \(\tau\) cancel. On \(l\) it is zero since both permutations fix that position and \(\mathbb Z/2\) is abelian. Thus the kernel contains a nonconstant vector. Subtract its conjugate by a lift of a transposition interchanging a zero and a one. This produces the vector supported on precisely those two positions. Conjugation by the geometric symmetric quotient produces all pairs, which generate every even vector. The assumed upper bound gives the whole semidirect product by equality of subgroup orders. This proof does not require knowledge of the inertia at the remaining target divisors or any global choice of pure permutation lifts.

## Adjoint applications in ranks two and three

In \(B_n\) the effective torus is the diagonal torus of \(SO_{2n+1}\). Set \(x_i=z_i+z_i^{-1}, w_i=z_i-z_i^{-1}\); the scaled map is
\[
 c_i=w_i(1+\textstyle\sum_{j\ne i}x_j).
\]
The two Spin lifts adjoin \(\sqrt{\prod z_i}\), so the quadratic residue symbol of this product tests the splitting. The logarithmic derivative matrix has off-diagonal entries \(w_iw_j\) and diagonal entries \(x_i(1+\sum_{j\ne i}x_j)\).

In \(C_n\) the effective torus is the quotient of the diagonal \(Sp_{2n}\) torus by simultaneous negation. The scaled map is \(c_i=w_i(\sum_j x_j+x_i)\). The logarithmic derivative has the same off-diagonal entries, and diagonal entries \(x_i(\sum_j x_j+x_i)+2w_i^2\). At \(z_i=\sqrt\delta\,u_i\) with \(u_i\in\mathbb F_p^\times\) and \(\delta\) nonsquare, Frobenius changes every sign: the effective point is rational and its two central lifts are conjugate. Only the class of each displayed tuple modulo simultaneous negation matters.

| Type | \(p\) | Ordered target | Three inverse representatives | Jacobians modulo \(p\) | Lifts split? |
|---|---:|---|---|---|---|
| \(B_2\) | 23 | \((2,16)\) | \((5,21),(8,18),(12,17)\) | \(18,17,8\) | yes, yes, no |
| \(B_3\) | 23 | \((3,6,2)\) | \((10,2,11),(2,19,8),(5,9,6)\) | \(14,11,19\) | yes, no, no |
| \(C_3\) | 17 | \((9,5,3)\) | \((3,14,12),\sqrt3(1,12,15),\sqrt3(3,4,5)\) | \(6,10,3\) | yes, no, no |

[The exact Python check](tools/check_low_rank_central_monodromy.py) searches residue-field tori, evaluates the maps and logarithmic determinants, and checks the indicated central characters. Every target has nonzero coordinates with pairwise distinct squares. Thus under the effective symmetric-group conclusions these three certificates prove the full ordered geometric central groups \(G(2,2,8)\), \(G(2,2,40)\), \(G(2,2,32)\), respectively. Type \(C_2\) is the same simply connected group as \(B_2\) with the other root coordinates. The finite-field calculation addresses the central kernels; the effective symmetric-group proof is a separate requirement.
## An independent effective proof in \(B_2=C_2\)

On the ordered line \(c_1=1\), use \(z=z_1,\ q=z-z^{-1},\ x=z+z^{-1}\). The first torus equation recovers \(x_2=q^{-1}-1\). With \(t=c_2^2\) the second becomes the rational function
\[
 t=\frac{(1-2q-3q^2)(x+1)^2}{q^2}=\frac{A(z)}{B(z)},\qquad
 A=\bigl(z^2-2z(z^2-1)-3(z^2-1)^2\bigr)(z^2+z+1)^2,\quad B=z^2(z^2-1)^2.
\]
This defines a connected degree-eight cover of the \(t\)-line. The [characteristic-zero resultant check](tools/check_b2_adjoint_monodromy_line.py) verifies that \(\operatorname{disc}_z(A-tB)\) is a nonzero scalar times \(t^2Q(t)\) with \(Q\) squarefree of degree eight and \(Q(0)\ne0\). The polynomial in \(z\) has constant nonzero leading coefficient. Each nonzero finite branch value therefore gives a single simple transposition. Over zero there are two double points and four simple points, directly from the numerator.

Take the graph of swaps obtained by conjugating the nonzero branch transpositions. Its connected components are permuted transitively by the full line monodromy. The quotient action is generated by the meridian around zero, since all other finite generators have become trivial on graph components. This meridian fixes a simple point, hence fixes a component. A cyclic transitive action with a fixed component has just one component. The graph is connected and the group is \(S_8\). Adjoining \(c_2=\sqrt{t}\) preserves \(S_8\), because its only quadratic quotient is sign and that quotient is ramified at a nonzero simple branch. Over \(c_2\) the missing torus coordinate is reconstructed from \(w_2=c_2/(x+1)\) and \(z_2=(x_2+w_2)/2\). Thus this one line already has effective geometric group \(S_8\), proving the same for the entire ordered target. The isomorphism of the rank-two root systems transports the simply connected conclusion between \(\operatorname{Spin}_5\) and \(Sp_4\).
## Other finite centers

For a finite abelian center \(C\), choose good primes at which Frobenius acts trivially on \(C\), for instance primes congruent to 1 modulo its exponent for split multiplicative centers. At a rational effective residue point the torsor of lifts has a well-defined displacement in \(C\), independently of its chosen origin. Repeat the three-point test with displacement difference \(\gamma\) between fixed labels \(i,j\). The geometric commutator has coordinates \(\gamma,-\gamma,0\) on the three distinguished positions, up to simultaneous sign. Subtract its conjugate by a geometric lift of \((il)\) to get precisely \(\gamma(e_i-e_l)\). If the differences obtained at finitely many targets or primes generate \(C\), conjugation and addition give all of \(\ker(C^m\longrightarrow C)\). Under the product upper bound and geometric \(S_m\), this proves the full semidirect product for arbitrary finite abelian \(C\). The three witnesses above instantiate the binary case; the general criterion does not claim such residue points for other groups.
## Exceptional adjoint centers conditional on effective monodromy

**Subsequent resolution.** The [exceptional theorem](EXCEPTIONAL_ADJOINT_MONODROMY.md) now proves both effective hypotheses independently. The argument below isolates exactly what the central calculation contributes.

The general test supplies unconditional residue witnesses for the adjoint representations of \(E_6\) and \(E_7\). Number the simple roots in Bourbaki order, with chain \(1,3,4,5,\ldots,n\) and node 2 attached to 4. At a split prime write the simple-root torus characters as \(z^{\alpha_i}=\gamma^{v_i}\) for a primitive residue-field root \(\gamma\). If \(A\) is the Cartan matrix and the center has prime order \(\ell\mid p-1\), the image of the simply connected torus has exponent vectors \(A(\mathbb Z/(p-1))^n\). Since the integral Smith factors of these Cartan matrices are \(1,\ldots,1,\ell\), the quotient of rational effective torus points by that image is the one-dimensional \(\mathbb F_\ell\) measured by a nonzero row \(\lambda A=0\bmod\ell\). Up to one common choice of generator this is the Frobenius displacement on the torsor of lifts. Indeed the connecting map to \(H^1(\mathbb F_p,\mu_\ell)\) is an injection on the quotient and both groups have order \(\ell\). Relative differences of these residues suffice for the criterion.

Writing \(\beta\) for a root in simple-root coordinates, the ordered target and logarithmic Jacobian are evaluated exactly by
\[
 h=\sum_{\beta\in\Phi}\beta\,\gamma^{\beta\cdot v},\qquad
 J=\sum_{\beta\in\Phi}\beta\beta^T\,\gamma^{\beta\cdot v}.
\]
The semisimple Lie target of a residue-field witness may be on a root wall. The nonsingular source Jacobian is what permits a lift to any sufficiently general characteristic-zero target with the same residue.

| Type, \(p,\gamma\) | Target and central linear functional | Source exponent vectors \(v\) | Central residues | \(\det J\bmod p\) |
|---|---|---|---|---|
| \(E_6,\ 7,\ 3\) | \(h=(0,0,0,0,0,1)\), \(\lambda=(1,0,2,0,1,2)\) | \((0,0,0,0,1,2),(0,0,0,0,1,4),(0,0,0,0,2,1)\) | \(2,0,1\) mod 3 | \(4,3,2\) |
| \(E_7,\ 5,\ 2\) | \(h=0\), \(\lambda=(0,1,0,0,1,0,1)\) | \(0,(0,0,0,0,1,0,2),(0,0,0,0,0,0,2)\) | \(0,1,0\) mod 2 | \(3,3,3\) |

[The reproducible search](tools/check_exceptional_central_lifts.py) constructs all 72 or 126 roots by the simple reflections and calculates each determinant by elementary elimination in the given prime field. The displacement differences generate the whole center in each case. Thus on the ordered Cartan **if** the adjoint-form map has effective monodromy \(S_m\), its simply connected counterpart has the full sum-zero subgroup over the center, extended by \(S_m\). This proves the conditional central statement in both exceptional types. The calculations here do not establish their effective symmetric-group hypotheses.
