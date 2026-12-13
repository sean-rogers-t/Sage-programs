# When do different irreducibles give the same inverse cover?

## Main results

Fix a complex simple simply connected group of rank \(r\ge3\). Put **all maps on the same ordered Lie target with the trace normalization** \(d\theta_1=1\). Use effective torus inverses. Exclude the independent vector quadratics and their low-rank identifications. For each highest weight let \(X_\lambda\) mean its effective inverse cover modulo its deck group. This is either the effective cover itself or the quotient by a central twisted inversion, by the [deck theorem](UNIVERSAL_TORUS_DECK_THEOREM.md). Use function fields throughout, so this definition does not depend on the choice of étale open.

**Rigidity.** A dominant rational map \(X_\lambda\dashrightarrow X_\mu\) over the target exists precisely in the following cases. In each case the covers are isomorphic.

1. The highest weights coincide.
2. They are contragredient and their central character has even order.

This requires **no hypothesis** on the unknown monodromy groups, properness or folding. In particular contragredients of odd central order, if distinct, give genuinely different covers with this target identification. Allowing target negation would change this conclusion. The theorem does not exclude an arbitrary common subfield of two normal closures.

**Joint monodromy.** Now take any finite selection from the cases where the project has proved the following group and branch statements, or impose them as hypotheses.

* The ordered group for each full inverse contains \(\ker(D^p\to D_{\rm ab})\rtimes S_p\) in the group \(D^p\rtimes S_p\) commuting with the deck action. Here \(D\) is the full deck group, abelian translations or their extension by twisted inversion, and \(p\) is the number of sheets of \(X_\lambda\). One may use effective or simply connected inverses, or a central intermediate lift, individually.
* \(p\ge5\). In degree six assume that at every nonconical branch of \(X_\lambda\) a meridian is a single transposition and that there is such a branch.

Keep just one representative of each equivalence above. The joint ordered monodromy, acting by simultaneous continuation in the **same** target, contains the direct product of the groups
\[
       P(D,p)=\ker(D^p\to D_{\rm ab})\rtimes A_p .
\]
Consequently the only possible dependence is abelian, through the permutation signs and total shifts. The same lower bound and description hold over the simultaneous Weyl quotient and Lie algebra, since the central operations commute with Weyl return and ordered loops are still available. On quotient sheets with \(D=1\) all alternating actions occur independently, even when individual degrees agree.

This is a deduction for the specific [trace construction](https://arxiv.org/abs/math/0109066) using the [torus formula](https://arxiv.org/abs/1701.01538). Standard inputs include tame valuation theory, classification of connected finite étale covers of a complex torus by sublattices, simplicity of alternating groups, and the normal subgroup structure of symmetric groups. The argument below gives the comparison explicitly. We make no priority claim.

## Lifting through an inversion quotient

Let \(T\) be a torus of dimension \(r\ge3\), \(F=D\Phi\) dominant with zero interior to its polytope and all proper face polynomials reduced. Suppose \(j(t)=z/t\) preserves \(F\). Write \(\bar F\) on \(T/\langle j\rangle\). Suppose \(S\) is another torus of the same dimension and \(\sigma:S\dashrightarrow T/\langle j\rangle\) is dominant with \(\bar F\sigma\) regular on \(S\). Then \(\sigma\) lifts rationally to \(T\). Each lift is a translation times an isogeny.

Indeed pull back the quadratic torus cover. If it splits we can immediately use the [log-volume theorem](UNIVERSAL_TORUS_DECK_THEOREM.md). Suppose it gives a quadratic field \(L/\mathbb C(S)\). For invariant volume forms \(\omega_T,\omega_S\) consider
\[
                      f=(\omega_T/\omega_S)^{\otimes2}.
\]
In this notation take the ratio after pullback to \(L\) and square the scalar. It descends to a nonzero rational function on \(S\) since inversion acts on volume by a sign.

At any divisor of \(S\) choose an extension of the valuation of ramification index \(e\) and write \(\operatorname{ord}\) upstairs. The order of the pulled-back \(\omega_S\) is \(e-1\). Every entry of \(F\) is integral there. There are two cases.

* For \(e=1\), \(\omega_T\) is regular. If all characters are units this is immediate. Otherwise its order is at least one by the reduced-face [volume estimate](UNIVERSAL_TORUS_DECK_THEOREM.md).
* For \(e=2\), inertia acts as \(j\) and cannot negate a nonzero character valuation vector while preserving the valuation. Hence all characters are units. Their residues must give a fixed point of \(j\), one of finitely many constant points. Thus \(\operatorname{ord}\omega_T\ge r-1\). Indeed each tangential differential of a unit with constant residue vanishes modulo the uniformizer and only one transverse differential can occur. This is **strictly greater** than \(e-1=1\).

Thus \(f\) is regular on \(S\) and would vanish at every ramified prime. At a coordinate boundary of the product compactification of \(S\), however, the pulled-back \(\omega_S\) has order exactly \(-1\), including after any ramification. Every logarithmic wedge has order at least \(-1\). Therefore \(f\) has no poles on the whole product and is constant. There is no ramified prime of \(S\).

Concretely a quadratic extension with even orders at every torus prime is obtained by adjoining a square root of a Laurent unit, by unique factorization. Thus \(L\) is the field of a connected isogeny \(S'\to S\). The induced rational map \(S'\dashrightarrow T\) has regular \(F\)-composition, hence is a translated isogeny by the same volume theorem. But the nontrivial deck translation on \(S'\) would have to induce inversion followed by translation on \(T\). A dominant translated homomorphism cannot do so. This contradiction proves lifting.

The argument uses rank three precisely in the strict order inequality at an inversion-fixed limit. It makes no assertion about quotient lifting in rank two.

## Comparing weights

Pull the hypothesized rational map back to the effective torus for \(\lambda\). By the preceding argument, or directly by volume rigidity when the receiving cover has no pairing, it lifts to a translated isogeny with injective lattice map \(A:M_\mu\to M_\lambda\) and phase \(c\). Compare the normalized torus formulas. The vector support is exactly the nonzero weights, so \(A\) maps the nonzero weight sets bijectively. They generate their respective lattices. Hence \(A\) is an isomorphism.

Identify weights as real column vectors using a fixed invariant Euclidean metric, and write \(k_\lambda I=\sum m_\lambda(\beta)\beta\beta^t\). The scalar \(k_\lambda>0\) comes from irreducibility of the reflection action. The coefficient equalities are
\[
       k_\lambda^{-1}m_\lambda(A\beta)A\beta
       = k_\mu^{-1}m_\mu(\beta)c^\beta\beta.
\]
Thus every nonzero weight is an eigenvector. By [connectedness of their vector matroid](IRREDUCIBLE_DECK_THEOREM.md), \(A=aI\) for a real \(a\ne0\). The extremal weights occur once. On their Weyl orbit \(c^\beta\) is one common real value of sign \(\operatorname{sgn}a\), of absolute value one since the orbit sum is zero. These weights span. Thus \(|c^\beta|=1\) everywhere and the coefficient formula implies equality of the corresponding nonzero multiplicities and \(k_\lambda=|a|k_\mu\). But the trace matrices give \(k_\lambda=a^2 k_\mu\). Therefore \(a=1\) or \(-1\).

The first option forces the same highest weight. The second forces opposite weight hulls, hence duality, and requires \(c^\beta=-1\) for every nonzero weight. This happens precisely at even central order. Indeed the phase is unique and Weyl fixed, so it is central except possibly in type B, by the Cartan-column test. The B noncentral exception is excluded by the same two-weight string argument as in the [deck proof](IRREDUCIBLE_DECK_THEOREM.md). Conversely a central element acting by minus one exists at even order. Its translation followed by torus inversion then identifies the two normalized covers, including their deck quotients and their simply connected lifts. These identifications commute with Weyl action. This proves rigidity.

## Why the nonabelian parts act independently

Work over a common étale open. First project joint monodromy to the groups \(S_{p_i}\) of the quotient covers. For any two, Goursat's lemma says a subdirect product relates isomorphic quotients. For degrees at least five the only common nonabelian possibility is a graph identifying equal symmetric groups. Such an identification preserves transpositions. For degrees other than six this follows from their conjugacy class sizes among involutions, \(p!/(2^k k!(p-2k)!)\) for \(k\) disjoint swaps. Equating with \(\binom p2\) gives equality beyond \(k=1\) only for \(p=6,k=3\). In degree six the stated meridian condition forces a nonconical transposition to go to a transposition in the other factor. A transposition-preserving automorphism is inner. The maximal families of pairwise noncommuting transpositions of size \(p-1>3\) are precisely the stars, so the automorphism permutes their \(p\) centers. An inner graph identifies the permutation covers, contradicting rigidity.

Thus every pair projection contains both alternating factors independently. Take the commutator of the projected joint group. It lies in the product of alternating groups and surjects onto the full product in each pair. It is the whole product. Indeed induct on the number of factors and apply Goursat to the last simple factor against the preceding product. A simple quotient of that product factors through a single factor because the images of the factors commute and are normal. An identification would contradict pairwise surjectivity.

It remains to lift this independence through the rotations. Fix a coordinate \(i\). In the joint group take the normal subgroup whose projections to all other **symmetric** groups are trivial. It still maps onto a group containing \(A_{p_i}\) in the chosen symmetric coordinate. Its images in the other full groups are solvable since the deck groups are abelian or generalized dihedral. Take sufficiently many derived subgroups. This kills all other coordinates while retaining at least \(A_{p_i}\), which is perfect. What remains in the chosen coordinate is normal under its full individual monodromy group.

Any such normal subgroup \(N\) contains \(P(D,p)\). Here are details to handle nonabelian deck groups. For any \(d\in D\) take a pure opposite shift on positions \(a,b\) with entries \(d,d^{-1}\). It is available in the full individual group. Conjugate it by an element of \(N\) sending \(a\) to a third position \(c\) and fixing \(b\) in its block permutation, and divide by the original shift. The result lies in \(N\), is supported in \(a,b,c\), and takes the prescribed inverse value at \(a\). Commuting with an arbitrary opposite shift on \(a\) and a fourth position gives every single-coordinate commutator in \(N\). Thus \([D,D]^p\subset N\). Modulo these commutators conjugation permutes abelian shift entries, so the same difference construction gives all opposite pairs in \(D_{\rm ab}\). This proves \(\ker(D^p\to D_{\rm ab})\subset N\). By the derived subgroup construction all retained elements have trivial total, so removing shifts supplies the pure alternating group. This proves the joint assertion.

## How to determine the exact residual relations

In each factor record the sign of the permutation of deck orbits and the abelian total. The joint group is the full inverse image, in the product of the individual groups, of the simultaneous image in these finite abelian coordinates. A relation is trivial exactly when the corresponding product of abelian characters is one on every common meridian. This gives an exact test on the ordered base since affine space is simply connected. One can compute the sign character as the square class of the discriminant of a primitive polynomial of the orbit field (independent of the generator). A generator can for example be found by linear combinations in a finite separable algebra. Translation totals come from the [norm formula](GENERAL_ROTATION_FORMULA.md), or in the paired case from orientation counts modulo \(2C\) since nonzero valuations are negated and interior inversion has no divisorial fixed points. Include reflection returns on the unmarked base. One must test relations on the same target coordinates, with trace normalization restored.

For example, among inequivalent cases with trivial deck and a **different irreducible simple nonconical branch** in each, the ordered joint group is the full product of symmetric groups. Each such meridian contributes just its own sign, provided the indicated hypersurface is the only nonconical branch for that factor. For the four [F4 fundamental representations](F4_FUNDAMENTAL_MONODROMY.md) the [adjoint degree](EXCEPTIONAL_ADJOINT_MONODROMY.md), the two middle calculations there, and the [minimal degree](EXCEPTIONAL_MINIMAL_MONODROMY.md) give irreducible branch degrees \(1536,21696,4872,384\). These are pairwise distinct. Hence the simultaneous inverse group of **all four F4 fundamental maps**, in Bourbaki order, is exactly
\[
                  S_{384}\times S_{4992}\times S_{1128}\times S_{96}
\]
on each of the three bases. A coincident degree alone would not prove any identification.

Joint independence is conditional only on the individual large-group hypotheses in its statement. The preceding rational comparison theorem is unconditional in the indicated rank. Neither asserts that all irreducibles satisfy the large-group hypotheses.

## Another consequence. No smaller torus inverse problem obtained by linear projection

Suppose a simple-group irreducible has connected nonzero weight support as a vector matroid. Project its target by any surjective linear map \(L\) to a space of dimension \(0<k<r\). The projected map **cannot** be written rationally as \(F'\circ\sigma\) where \(F'\) is another generically finite torus logarithmic gradient in \(k\) variables with zero interior and reduced proper faces, and \(\sigma\) is a rational map to its torus. This includes every smaller irreducible of a simple group. If \(k\ge3\) one may even use its inversion quotient with the same conclusion.

First allow a dominant rational map from a larger torus \(S\) to the receiving \(k\)-torus or indicated quotient, assuming regular composition. Call a coordinate active if the differential column of the map is nonzero at the generic point. Inactive coordinates may be discarded since a rational function with zero derivative in that variable is independent of it in characteristic zero. Every active coordinate occurs in an invertible \(k\)-column minor. Freeze the remaining variables to general nonzero constants. The restriction is dominant. By the equal-rank theorem it is a translated isogeny, or lifts to one in the quotient case.

For the quotient case the quadratic class of the pullback is therefore trivial. Indeed any nonunit odd factor in the Laurent rational square class involving an active variable persists on a general slice retaining that variable. To see this, treat the factor as a univariate polynomial over the field of the other variables. It is separable and coprime to the remaining different factors of positive degree there. Nonvanishing leading and trailing coefficients, discriminant and resultants persist after general freezing. A residual unit is a constant times a monomial, and odd exponents are again detected by the corresponding slices. This proves lifting. After lifting, or with ordinary tori to begin with, repeat the slice argument for each pulled-back character. Any nonunit zero or pole would likewise persist on some general slice. Hence every pulled-back character is a Laurent unit. The map is a translated torus homomorphism.

Apply this to \(L F=F'\circ\sigma\). Dominance is automatic. All surviving source exponents lie in the rank-\(k\) span of the monomial pullback. All killed weights lie in an \((r-k)\)-plane, the kernel of the target projection in weight coordinates. Together they span rank \(r\), so both subspaces are full of their stated dimensions and complementary. This splits the weight matroid, a contradiction. Restricting the **source** to a subgroup, which can merge monomials, is a different operation and is not ruled out.
