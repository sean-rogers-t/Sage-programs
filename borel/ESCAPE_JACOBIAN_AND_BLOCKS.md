# Jacobian poles, ramification budgets and a primitivity criterion

## Scope

These are deductions for a dominant logarithmic gradient \(F=D\Phi\) on a complex torus of dimension \(r\), with the origin interior to its Newton polytope and all proper faces reduced (monomial factors allowed). Put \(J=\det D^2\Phi\), \(m=\deg F\). They apply to every nontrivial irreducible [Springer–Cayley map](https://arxiv.org/abs/math/0109066) in [torus coordinates](https://arxiv.org/abs/1701.01538), and to any of its torus isogeny lifts. Indeed edge strings are squarefree, which implies reducedness of the proper faces by the [Newton argument](UNIVERSAL_TORUS_DECK_THEOREM.md). These statements concern the ordered linear target. A fixed invertible linear normalization leaves the orders unchanged.

We prove three conclusions.

1. At **every escaping divisorial inverse** over the affine target the source Jacobian has a pole. The pole order in transverse *target* units is at least one and can be bounded more sharply from angular dimension. This remains true with arbitrarily long inertia cycles.
2. The degree of the interior branch counted with ramification multiplicity is at least \(rm\) plus the total number of escaping sheets over all walls. There is an exact equality test and a stronger bound below.
3. Suppose the **whole torus Jacobian divisor** is reduced and irreducible. In rank at least two for an irreducible character with connected weight matroid, every proper invariant partition is a partition into orbits of a subgroup of the deck group. In particular on the effective torus, after identifying deck mates, the group is primitive if the resulting degree is greater than one. This requires **neither** affine finiteness **nor** a calculation of how many folds share a branch value. The hypothesis on the whole divisor matters, including contracted components.

## The differential at an escaping inverse

Use a geometric generic transverse parameter \(x\) at a wall. Equivalently pass to Puiseux series over an algebraic closure of the tangential function field. Normalize orders by \(\operatorname{ord}x=1\). A place of ramification index \(e\) gives \(e\) sheets per residue embedding. The wall is rational linear by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Choose torus coordinates so the target is \((x,b)\), the wall is \(x=0\) and the inverse coordinates have expansions
\[
   t_1=x^a A(b)(1+O(x^{1/e})),\qquad
   w=(t_2,\ldots,t_r)=w_0(b)(1+O(x^{1/e})),\quad a\ne0.
\]
Here \(A,w_0\) are algebraic units over the generic point. An integral change of log coordinates on the source is accompanied by the dual change of target. Write \(d\) for the transcendence degree over \(\mathbb C\) of the entries of \(w_0\). Then \(d\le r-3\). In fact the limiting exposed face and its angular derivatives all vanish, by multiplying the bounded gradient by the radial monomial of positive order and reducing. The radial derivative gives the function itself up to a nonzero height. The singular locus of this reduced hypersurface has codimension at least two on the angular torus.

The new point is the gap in the angular expansion. Set \(g=\partial_b\log A\), using log derivatives as ratios without a choice of logarithm. Since the inverse log differential is the **symmetric** matrix \((D^2\Phi)^{-1}\),
\[
       \partial_x\log w=\partial_b\log t_1=g+O(x^{1/e}),
       \qquad w=w_0(1+xg+O(x^{1+1/e})).
 \tag{1}
\]
Tangential differentiation here fixes \(x\), commutes with Puiseux expansion and extends uniquely on algebraic coefficients. As an independent derivation take the exterior derivative of \(d\Phi=x\,d\log t_1+b^t d\log w\). Its mixed components give (1) coefficient by coefficient. In particular a term in log \(t_1\) of positive order \(\delta\) contributes its tangential derivative divided by \(1+\delta\) to log \(w\) at order \(1+\delta\).

Write \(R=\partial_b\log w_0\), symmetric of rank \(d\) by separability. Eliminate the upper left entry \(a/x+O(x^{-1+1/e})\) of the inverse log differential. The Schur complement is
\[
 R+xK+O(x^{1+1/e}),\qquad
 K=\partial_b g-gg^t/a .
\]
Taking determinants gives
\[
                   -\operatorname{ord}J\ \ge\ r-2-d\ \ge 1.
 \tag{2}
\]
Equality in the first inequality holds exactly when \(K\) is nonsingular as a bilinear form **restricted to** \(\ker R\). This follows by constant congruence over the coefficient field putting \(R\) into invertible and zero blocks. On a normalization disk multiply (2) by \(e\). A rank count of the residues alone would give a bound in source units, insufficient for (2).

There is also a useful test for ramification itself. The full ramification index equals the least common denominator of the exponents of the **one radial series** \(t_1\). Indeed its leading exponent and its positive logarithmic corrections determine all positive angular logarithmic terms by (1). The coefficients are over an algebraically closed residue field, and the torus coordinates generate the inverse field. More explicitly, a transverse inertia power fixing the radial series fixes the angular constants and their entire expansions, hence the sheet. This does not say that the leading radial exponent alone always suffices.

## Counting interior ramification

On a general affine line let \(R_{\rm int}\) be the number of ramification points **in the torus**, weighted by their ramification orders \(e-1\). This is the projective degree of the sum of affine branch divisors with their generic torus ramification weights. Critical components contracted to codimension at least two do not contribute. On the smooth complete inverse curves take the divisor of \(J\). Over finite points an interior place has order \(e-1\), by separability in tangential variables and the local transverse parameter formula. An escaping one has strictly negative order by (2). Every pole and zero over the affine line has thus been accounted for, even when their images coincide.

At infinity every sheet has pole order of \(J\) at least \(r\) in inverse-radius units. To see this set \(h=R u\) for general independent direction coordinates \(u\), and take Puiseux expansions in \(R^{-1}\). Every entry of \(\partial_h\log t=R^{-1}\partial_u\log t\) is \(O(R^{-1})\), since the rational orders of \(R\) are constant. This computes the orders at a general point of the target infinity divisor. A general line has the same orders. One can pass to the finite normalization over projective target and a general smooth point of each divisor over infinity. There the radial parameter is an \(e\)-th power times a unit, and the leading coefficients of the finitely many tested rational functions are units after extracting their orders. The local orders persist under transverse line section.

Let \(S_H\) be the escaping sheets above the general point of wall \(H\), counting the whole cycle with each residue embedding. Balancing the divisor of \(J\) gives
\[
 R_{\rm int}\ \ge\ rm+\sum_H\sum_{s\in S_H}(r-2-d_s)
                    \ \ge\ rm+\sum_H |S_H|.
 \tag{3}
\]
Equality on the left requires and suffices that every wall term passes the restricted \(K\)-test and every sheet at infinity has invertible leading matrix \(\partial_u\log t_{\rm lead}\). Equality throughout also needs \(d_s=r-3\). A reduced branch of degree \(D\) with \(f\) generic folds and no other interior divisorial ramification contributes \(fD\), even if other sheets escape. Formula (3) concerns this weighted count. It does not imply the simple fold geometry.

Here is another infinity test. The angular leading residues must have rank \(r-1\) for equality there, since one other radial row can supply at most one rank. In that case the exposed polynomial cannot vanish and the leading gradient is the face gradient. The face must be a facet to supply a general target direction. Conversely over each facet with angular polynomial \(f\) and integral height \(h>0\), choose a lattice splitting and solve \(D\log f\) equal to the corresponding general angular direction (multiply the angular-to-normal ratio by \(h\)). Each solution is simple by generic separability. For the positive characters here this map is dominant by the positive covariance Hessian. Each gives \(h\) sheets by radial extraction and implicit lifting, all with the required invertible leading matrix. This last assertion follows as the angular equations are locally invertible and the radial lead is a nonzero \(h\)-th root scaling with the target magnitude. Thus infinity equality is equivalent to
\[
      m=\sum_{\text{facets}} h\,\deg(D\log f)
\]
with nondominant terms interpreted as zero. Each angular degree is also the signed Euler characteristic of \(f\ne0\), by applying [Huh, Theorem 1](https://arxiv.org/abs/1207.0553) to its graph with one extra invertible coordinate \(f\). This use of the published theorem counts a **logarithmic** angular derivative. The pole estimates and their applications are deductions.

## A criterion excluding larger blocks

A block always means one part of a partition invariant as a system. Work first on the chosen torus and suppose its entire Jacobian divisor is reduced irreducible. The [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) applies since the irreducible character has an étale inverse at zero. For any nontrivial degree it forces an interior nonconical branch. Consequently the sole critical divisor maps onto that branch and has index two at the generic point. No torus divisor is contracted, since contraction would require criticality. The number of folds there is still unknown.

Consider a proper invariant partition, so there is more than one block. Its inertia on blocks must be nontrivial at this branch by the same conical theorem. At one ramified point the ramification therefore crosses blocks. In fact it does so at **every** generic ramified point. The partition gives an intermediate field. Above the generic branch, moving a block is precisely ramification of the corresponding intermediate place. All ramified sheets on the torus arise from the same prime valuation and its geometric residue embeddings. Restriction to the intermediate field has the same ramification index for all those embeddings. This proves the assertion. Thus if a torus point is unramified above a generic finite divisor, no torus mate in its block can be ramified there. Over the sole ramification divisor all sheets in a moving block are moved, necessarily by simple exchanges. The generic branch has no escaping inverses since it is nonconical.

Mark one generic sheet \(t\) and consider every \(s\) in its block. Set
\[
                         A_s=J(t)/J(s).
\]
The elementary symmetric functions in these ratios lie in the field of \(t\), by invariance under its stabilizer. They are regular at every torus prime of \(t\). Indeed it maps onto a target divisor. Compare on any common field and use orders in target units. Where \(J(t)\) vanishes, all mates have the same order \(1/2\). Elsewhere interior mates have order zero and escaping ones have strictly negative order by (2). Hence the symmetric functions are Laurent polynomials.

At any toric coordinate valuation in \(t\), every \(A_s\) has nonnegative order. It is the ratio of the pulled-back log volumes \(\bigwedge d\log s_i\) and \(\bigwedge d\log t_i\). The former has at worst a simple pole, and the latter still has an exact simple pole on the common extension by characteristic-zero residue separability and positive ramification index. Taking both signs of each coordinate valuation shows the Laurent polynomials are constants. Therefore **each \(A_s\) is a nonzero constant**. In particular no mate can escape above a prime of the marked torus.

The field adjoining all the mates to the marked torus field is now unramified over every torus prime. At a general finite target divisor both chosen sheets have equal indices, one or two. Over a geometric transverse disk the only possible ramified parameter is the same square root, already present on a ramified marked sheet. This proves the claim by tame base change, also for the compositum. Purity on the smooth torus gives a connected finite étale cover there after choosing the field. Such a cover is a torus isogeny, by the finite-index sublattices of its fundamental group. On that covering torus every coordinate of \(s\) is a rational unit at all divisors by the no-escape assertion, hence a monomial times a constant.

For clarity this implies that each mate is a **deck transformation on the marked torus itself** under the following lattice condition. Let \(M\) be the span of the support, as an integral lattice. Comparing the supports of \(F(s)=F(t)\) identifies the two pullbacks of \(M\) and gives a translated lattice automorphism of the effective torus. For an irreducible with connected nonzero weight matroid the [deck list](UNIVERSAL_TORUS_DECK_THEOREM.md) gives just identity or twisted inversion. These exponent maps \(I,-I\) preserve every over-lattice. They lift, and any two lifts differ by a constant translation in the isogeny kernel. Thus \(s\) is given by a deck operation on the original marked torus. The operations carrying \(t\) to its block form a subgroup. Indeed the equivalence \(s\sim t\) is a relation of conjugate field embeddings agreeing on the intermediate field, so such a deck operation fixes that field pointwise. All parts are the corresponding orbits.

The same proof allows a reduced divisor with components permuted transitively by deck transformations **if the partition is preserved by those transformations**, for instance a partition pulled back after dividing out the entire deck group. It does not allow arbitrary extra critical components. In particular a contracted torus prime need not map to a general point of a target wall. Invoking (2) there would leave a gap. Primitivity on the deck quotient also leaves the problem of proving symmetric monodromy or separating the individual folds.

## Independent controls

For a local check with arbitrary ramification index, take \(l\ge2\) angular variables \(w_i\) and
\[
 \Phi=u^{-h}\sum_{i=1}^l(w_i+w_i^{-1}-2)+u^k,\qquad h,k>0 .
\]
The origin is interior to the pyramid and its edges are squarefree binomials. The gradient is dominant, also seen in the local calculation below. This Laurent test need not be an irreducible character. Follow the angular inverse near all \(w_i=1\) by solving \(w_i-w_i^{-1}=u^h b_i\) exactly. Then
\[
    x=k u^k-\tfrac h4 u^h\sum b_i^2+O(u^{3h}).
\]
Thus \(e=\min(k,h)\) at general \(b\), the angular residue rank is zero, and the angular displacement starts at order \(h/e\) in the transverse target. Directly compute the source Jacobian by eliminating the invertible angular block. Its determinant is the product of \(u^{-h}(w_i+w_i^{-1})\) times the log radial derivative of the displayed \(x\) at **fixed \(b\)**. The pole in target units is \(lh/e-1\). This equals \(r-2\) for \(k\ge h\), and is strictly larger for every \(k<h\). The bound scales with the actual inertia length as required. Adding separate one-variable terms \(z+z^{-1}\) gives the same pole with nonzero angular residue ranks and verifies the \(d\) correction. For internal representation checks, the [arrangement calculation](RHO_ESCAPE_AND_DEGREE.md) independently gives \(r-2\) per escaping sheet, full angular rank at target infinity, and total \((2r-2)m\) since its escaping sheet count is \(m\). The [odd orthogonal adjoint norm calculation](BD_ADJOINT_BRANCH_DEGREE.md) also sees the \(r-2\) pole in odd type D.

For a second check of the block argument in the finite case, omit the volume comparison entirely. Equal interior ramification indices already make the extension adjoining all mates unramified over torus primes. Every mate is integral there by finiteness and its inverse coordinates are integral too. Purity and the same Laurent unit argument finish. The extra work in the nonfinite proof is what excludes poles along those ordinary primes where a mate could leave the torus. Neither version infers irreducibility of a given determinant.
