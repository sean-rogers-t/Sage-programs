# Comparing a large vertex branch with irreducibles of unrestricted height

## What the comparison gives

Fix E6, E7 or E8. Work on the common Cartan target with the additive gradients of irreducible characters, allowing constant target homotheties. Use one of the indicated vertex branches for each weight in the [all-support single-fold theorem](ALL_SUPPORT_SINGLE_FOLD.md). For all but finitely many nonzero dominant weights \(\lambda\) the following statements hold.

1. If \(\lambda\) is **not parallel to a root**, no other nontrivial irreducible can have that selected divisor as a branch, with the exceptions specified below. The other weight \(\mu\) can be arbitrarily large, on any support.
2. If \(\lambda\) **is** root-parallel, the same conclusion holds against every \(\mu\) supported at a single node, in particular all root-parallel competitors. Against more general \(\mu\) there is a precise possible obstruction in Section 2.
3. In an arbitrary finite list, the **packet signs** of all sufficiently large weights can be varied independently, with all other packet signs unchanged, subject only to the obvious identifications below. The loops doing this have zero total deck displacement in every factor in the sense specified in Section 6. For sufficiently large non-root-parallel weights there is the stronger conclusion of an isolated transposition acting trivially on all other factors.

Here “sufficiently large” means outside a fixed finite set in that root system. There is no proposed numerical bound. We identify duplicates and the actual even-central-order dual copies when using a common positive normalization. More precisely, for unnormalized gradients the unavoidable exceptions to branch separation under multiplication of the competing output by \(d\in\mathbb C^*\) are \(\mu=\lambda\) with \(d\) a \(q\)-th root of unity and \(\mu=\lambda^*\) with \(-d\) a \(q\)-th root of unity, where \(q\) is the central order of \(\lambda\) modulo the root lattice. These are actual map identifications by central translation and possibly inversion. In particular for positive \(d\) we have \(d=1\), and for a distinct dual even \(q\) is required. For trace-normalized maps absorb the trace scalars into \(d\). They agree on duals. The joint statement uses the usual common trace normalization for a list.

The comparison is a project deduction, using the [all-support proof](ALL_SUPPORT_SINGLE_FOLD.md) and its dependencies. Its main new step treats monomial vertices that are only proportional and have different growth orders. The same argument for a chosen weight with at least three active nodes also works in **every irreducible crystallographic type**, by the [multi-active proof](MULTI_ACTIVE_SINGLE_FOLD.md). Such a weight cannot be root-parallel. This last extension concerns branch comparison, with actual changes of variables allowed exactly as specified above.

## 1. Uniform comparison with varying competitors

We argue by contradiction along an unbounded sequence of \(\lambda\)'s with fixed support \(J\). The competitor \(\mu\) and the nonzero homothety may vary. Set \(a_i\) equal to the simple-root coefficients of \(\lambda\), \(A=\sum_{j\in J}a_j\), and use height one on \(J\), zero at the remaining nodes. We take the first-layer support and scaled target
\[
                              (R,-R\bar W)
\]
from the indicated proof for \(\lambda\). The radial coordinate uses \(\lambda\) as unit direction, and the bar projects modulo \(\lambda\). The first and second factors correspond to pole orders \(A,A-1\), respectively. Write \(v=M^{-1}\lambda\) on the support. We use dominance of \(\bar W\), the span of \(v\) equal to \(\ker\lambda\), and the scaled normal \(((A-1)/R,v/R)\), with nonzero pairing against this target. In particular \(W(v)=A\).

By the [nonproperness result](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) the generic competitor has an actual critical inverse over the moving branch. Its differential is killed by the common moving normal by tangency. As in the supporting proofs take Puiseux expansions, with fixed growth vector on the selected piece. Denote the top monomial growth height of the competing character by \(h\). Necessarily \(h\ge A\).

We again use the exclusion of **dimension loss**, a locus of dimension at most \(r-2\) in the translated leading competitor letters on the selected special graph. More precisely an unbounded sequence with such dimension loss is impossible by the bounded-curve, discrepancy and unit argument in the corresponding support proof. This import works uniformly with arbitrary competing weights, for the same reason as in [the strict comparison](FINITE_EXCEPTION_MONODROMY.md). On the competing side the proof uses boundedly many Weyl terms, uniform bounds in shrinking charts of relative units, a nonzero determinant polynomial, a genuine branch component and the dimension bound. Exponents can vary and the root constants, chart sizes and scalar homothety are parameters. The determinant polynomial is nonzero by the positive definite Hessian at the identity. The successive truncations, lifted degree test, full Newton dimensions, limiting spans and propagation apply to the chosen \(\lambda\) side alone. No hypothesis on the normal span or individual folds of \(\mu\) is used here.

If \(h>A\), the full initial face has vanishing gradient, giving dimension loss by homogeneity and reducedness exactly as before. Hence consider \(h=A\).

## 2. Nonmonomial faces and the root-parallel caveat

Write \(f\) for the top face polynomial of the competitor and \(b\) for its exposing growth vector. The condition is \(Df=R'\lambda\ne0\) at leading order. If \(b(\lambda)\ne0\), the [nonmonomial argument](ONE_WALL_SINGLE_FOLD.md) applies unchanged. For dimension at least two it uses the simple edge strings, and the first-step cut if a vertex cancels. The height for that cut is taken at the competing vertex using **its own** active simples. Every incident primitive direction has height one there, as in the [adjacent-active proof](ADJACENT_ACTIVE_SINGLE_FOLD.md). For a single edge the rational log slope is incompatible with the required zero curvature. Indeed the root direction of that edge is killed by \(b\), so is not parallel to \(\lambda\). A general \(v\) has nonzero evaluation on it.

If \(b(\lambda)=0\), then \(f=0\). To avoid dimension loss the gradient alignment must hold along a hypersurface of this zero set. Differentiating along its tangent forces the character in direction \(\lambda\) to be constant, giving a binomial factor parallel to \(\lambda\). This requires a segment summand of the face in that direction, hence a parallel edge. In particular \(\lambda\) must be root-parallel.

For an edge alone the remaining case is impossible by [first-layer transfer](FIRST_LAYER_TRANSFER.md). Indeed for edge direction parallel to \(\lambda\), \(D^2 f\,v=\eta(v)Df\) with \(\eta\) an endpoint, and \(\eta(v)\ne0\) generically since \(b(\eta)=A\). This contradicts the Hessian equation. For dimension at least two a segment summand requires a nontriangular two-face containing a parallel edge. But in a simply laced orbit hull of a weight supported on one node every two-face is triangular, as explained in the same reference. This completes the promised exclusion when \(\mu\) has one active node.

**Remaining possible obstruction for more general competitors.** A root-parallel \(\lambda\) could see a competitor with a top face of dimension at least two at equal growth, \(b(\lambda)=0\), having a binomial factor in the parallel direction. One would still need actual critical comparison along that component. Nothing here establishes existence of such a shared branch. Nor does the one-active triangle test exclude this configuration for all \(\mu\).

## 3. Monomial vertices proportional to the chosen one

For a monomial face at equality the competing vertex is parallel to \(\lambda\). Orient by inversion if necessary, replacing the competitor by its dual with negated output, so its vertex is \(c\lambda,\ c>0\). Taking the dominant member shows its oriented highest weight is \(c\lambda\). In particular the active nodes agree. Use the stabilizer to write the competing growth vector in its closed chamber, so all simple orders \(b_i\ge0\), strictly positive on \(J\). This is a choice of simple frame for the analysis. Once all active orders are one and inactive orders zero the vector is independent of this choice and the comparison returns to the original frame.

Each \(b_i\le1\). Indeed pair the competitor with the ordinarily normalized moving functional limiting to \(v\) and divide by its vertex monomial. As in the adjacent-active note this gives a polynomial \(L\) in lowering letters of order **exactly one** along the arc, by the nonzero scaled pairing on the prescribed target. The coefficients stay bounded. Criticality for that functional held fixed gives
\[
                    x_i\partial_i L=c a_i L ,
\]
and every \(a_i>0\).

Suppose the least active order \(p<1\). The first lowered terms come precisely from the active-height-one roots using a node of order \(p\), retaining only those using no inactive coordinate of positive order. They have unit coefficient by the first character layer calculation. In particular this holds on arbitrary walls of the competitor since only its active support matters in this layer. Write \(Q_0\) for their Laurent sum in leading letters. Projection of its gradient modulo \(\lambda\) must vanish because the first prescribed transverse order relative to the leading monomial is one.

If at least one coordinate is omitted by this sum, the whole gradient must vanish, using positivity of the simple coefficients in the chosen chamber frame. This gives dimension loss exactly as in the adjacent-active proof. Its short argument is that active degree one makes a repeated factor independent of active letters up to a unit, and every coefficient has simple root strings on its orbit-hull edges, so is reduced. The same argument works for any subset of retained inactive nodes. Homogeneity forces the vanishing gradient locus into the singular locus.

There remains the case **all active orders equal \(p<1\), all inactive orders zero**. It cannot be discarded by a same-weight height argument since \(c>1\) is possible at this stage. We give a different exclusion.

## 4. No hypersurface of critical points in the shifted first layer

Write \(U=\sum_\Gamma z^\gamma\) for the whole first-layer sum. If its gradient is parallel to \(\lambda\), contracting with the active height gives
\[
                  D U=U\lambda/A .
\]
Thus \(P=z^{-\lambda/A}U\) is critical, on a finite power cover clearing the shift. This equation cannot hold on a hypersurface.

Indeed the Newton polytope of \(U\) has dimension \(r-1\ge2\). Differences within families generate all inactive directions, and the family projections are the active simplex. Moreover \(\lambda/A\) is in the relative interior, being a strictly positive average of all first-layer exponents by the means calculation. Every edge of \(U\) is simple. An edge between two families carries only its two endpoints, by active coordinates. Within a family, its hull is the orbit hull of the corresponding active simple under the inactive Weyl group. This follows by maximizing in a chamber for the inactive nodes as in the adjacent-active proof. Edges have root direction and carry the complete strings by the root string property and invariance of active coefficients. All coefficients are one. Finite power covers preserve simplicity of nonzero roots on each edge.

If a hypersurface is critical for \(P\), the function is constant there by characteristic zero, so \(P-h_0\) has a repeated factor for some constant \(h_0\), possibly zero. But changing the interior constant leaves the hull and all edge polynomials unchanged. No polynomial with these simple edges can have a repeated nonunit factor. For such a factor its exposed vertex in the Minkowski decomposition would have to stay the same across every edge. Otherwise its square contributes a repeated nonunit edge factor. Connectivity of the polytope graph forces the factor to have a point hull. This proves the claim, hence dimension loss also in this last early-order case.

## 5. A missing inactive coordinate at order one is impossible

All active orders must now be one. If any inactive order is positive, the first correction \(W'\) still uses only terms omitting that inactive coordinate. Denote its moment derivative by \(M'\). In a common root frame, with \(R'\) absorbing the homothety, the competing limiting map is
\[
          (cR',-R'\bar W'),\qquad D\log R'=-c\lambda.
\]
This limit and its derivatives use relative units in all competing letters, so terms of higher order contribute nothing. Equality gives \(cR'=R,\ \bar W'=c\bar W\), and \(W'(v)=c A\). Annihilation of its differential by \(((A-1)/R,v/R)\) now gives the **unprojected** identity
\[
                           M'v=c^2\lambda .
\]
Indeed the radial derivative contributes \(-c(A-1)\lambda\) and the monomial derivative in the transverse part contributes \(cA\lambda\), leaving \(-M'v/c\). The left side omits that same inactive coordinate in the chamber frame, impossible by strict positivity on the right. Thus all inactive orders vanish. Height equality becomes \(cA=A\), so \(c=1\).

We are back to the same-weight, equal-order comparisons, with the sole change that the radial lift ratio can be a fixed scalar depending on the weight and homothety. Here are checks that the existing arguments still determine the letters.

* At adjacent nodes the products over the independent blocks have fixed nonzero ratio, which still forces each individual ratio constant. The weighted separation lemma was proved for arbitrary constant ratio.
* With a common-end chain the product identity in Section 4 of [that proof](ONE_CHAIN_SINGLE_FOLD.md) picks up a constant nonzero multiplier. This does not affect its specialization, order or derivative uses. In the single active case the finite list of negative comparisons uses the remaining log derivative independently of that multiplier. Pair the second layer after dividing by the common oriented leading radial value.
* In the leaf [first-layer transfer](FIRST_LAYER_TRANSFER.md) the ratio of the centered powers is still constant. The proof obtains a finite list of possible ratios from the nonconical residual branch itself, since the projected moment equality is unchanged. The later implicit comparisons again divide by the common radial scalar.
* In [formal phase transfer](FORMAL_PHASE_TRANSFER.md), used for the multi-active and remaining pair proofs, the radial power ratio is used only through its zero divisor orders, while formal outputs use the common oriented radial value. The monomial and matching conclusions survive unchanged. Their rigidity arguments allow arbitrary constants and recover equality of all letters.
* In the elementary simple-vertex chart, when used, first-layer letters form a basis and \(M'v=\lambda=Mv\) determines each uniquely on the reciprocal support, by the diagonal formula.

In particular for sufficiently large selected weights the lowering letters agree. The scalar now must be absorbed by a central lift, giving exactly the homotheties asserted in Section 1, with the extra minus sign if inversion was used. Local uniqueness follows from ordinary folding. This proves the branch comparisons.

## 6. Joint signs even across the remaining comparison gap

Work with a finite list on the common ordered Cartan base, dropping identified copies for the argument. By packet sign we mean the sign of the permutation of free deck orbits of a generic fiber. Take a point on the indicated nonconical divisor outside all other divisors except those containing it, and a meridian based off the discriminant.

For a sufficiently large non-root-parallel entry, Sections 1–5 isolate a transposition on its packets acting trivially on all other entries. In every entry the total deck displacement of a meridian about **any nonconical divisor** is trivial. Here is a direct justification in this setting. Near the general point all inverses stay in the torus by the nonproperness theorem. On the normalization of the base in the covering field this gives actual torus limits over the divisor (the coordinates are units by absence of escape). Generic limits vary over the divisor, hence avoid any fixed points of nontrivial deck operations, which here form at most a finite set. Indeed translations are free and twisted inversion has only finitely many fixed points. In a meridian cycle on packets, take a lift and follow it until the packet returns. The endpoint differs by a deck element preserving the same limiting torus point, since the whole local cycle on inverses specializes there. That element must be trivial. Thus the product of the shifts in the deck abelianization is trivial, independently of the packet origins. This proof includes the simply connected translates.

For the root-parallel entries we also need to exclude a fixed finite set of small competing representations. This follows directly by weighted degrees. Given a fixed branch equation of degree \(D\), take radial and transverse coordinates in the frame for \(\lambda\). If \(A>D\), the pole weights
\[
                        Ai+(A-1)j,\qquad i+j\le D
\]
of different bidegrees (radial \(i\), total transverse \(j\)) are distinct. Vanishing along the moving branch would require the highest block to vanish at \((R,-R\bar W)\). Since \(R\ne0\) and \(\bar W\) is dominant, no nonzero bihomogeneous polynomial does this. Scalar rescalings do not change the degree argument. Conical divisors are already excluded. There are finitely many branch equations for any fixed finite set of competitors.

Apply this observation to the bounded exceptions in the non-root-parallel comparison and increase the selected root-parallel threshold accordingly. A root-parallel meridian now isolates its packet transposition among root-parallel entries by Section 2. Any undesired signs on the other entries occur only in non-root-parallel factors with their own isolated transpositions. Cancel them one at a time. This proves independence of the indicated large signs, even keeping all small signs and all abelianized totals fixed. Additional permutations on non-root-parallel factors during the root-parallel construction are **not** claimed trivial.

The same sign lower bound passes to a simultaneous quotient or to the regular Lie base whenever the usual ordered-base loops are available there. The argument gives no assertion of transitivity of the transposition subgroup or exact classification of the small-weight signs. The open comparison in Section 2 matters for isolating actual permutations, even though it is unnecessary for these parity statements.

## 7. Further restrictions in the open comparison

Even when the selected large \(\lambda\) is root-parallel in type E, **a strictly dominant competitor is impossible**. For sufficiently large strictly dominant \(\mu\), the comparison already proved with \(\mu\) selected rules out \(\lambda\) at its indicated branch. But \(\mu\) has only one nonconical branch by [the regular determinant theorem](ADE_REGULAR_DETERMINANT.md), so the proposed shared divisor would have been that very branch. The remaining bounded set of strict competitors is excluded for large \(\lambda\) by Section 6. This reversal uses a uniqueness theorem available on the strict chamber. We do not assume it on other supports.

There is a useful additional restriction on the remaining wall competitor in Section 2. Choose its simple frame so the exposing vector \(b\) is dominant and write \(H\) for the nodes where \(b_i=0\). In this frame the parallel root must lie in one connected component \(H_1\) of \(H\), since \(b(\lambda)=0\). Then **all shifted Dynkin labels of \(\mu\) on \(H_1\) are divisible by a common integer \(d>1\)**. In particular every one of these labels before shifting is positive.

Indeed the face vanishes identically when the parallel root letter equals some \(\zeta\ne0\). To see this without a primitivity assumption on the character lattice, translate the vertex to zero and work in the root letters. The face then descends to the root torus, where the root is primitive, and the hypothesized hypersurface still dominates a whole root-letter level by finite descent. The value one is impossible by positivity. The face before translation is invariant under the Weyl subgroup on \(H\). By simple lacing that on \(H_1\) is transitive on its roots, so the face vanishes also on the \(\zeta\)-level for each simple root in \(H_1\), up to inverting the letter. In the polynomial of lowering letters set every other letter to zero. The vanished face identity remains valid there by polynomial continuation. The terms left are precisely the simple string at that node \(i\). They cannot vanish if its label is zero, and otherwise require \(\zeta^{1+\langle\mu,\alpha_i^\vee\rangle}=1\). Take \(d\) equal to the order of \(\zeta\).

Thus among unrestricted comparisons in these types it remains to address only a many-active **proper wall** competitor with this divisibility, face and exact-height configuration. These are necessary conditions only. Even a binomial factor in a top face does not establish a shared branch.

