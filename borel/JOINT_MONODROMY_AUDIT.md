# Joint inverse covers. Audit and exact simultaneous groups

## What the comparison gives

Take one fixed complex simple simply connected group of rank at least three. Work on the **same ordered Cartan target** with trace normalization. There is a direct way to separate the nonconical branch hypersurfaces of large families of inequivalent representations. It determines even the abelian dependence in [joint rigidity](JOINT_MONODROMY_RIGIDITY.md) for the following collections.

Choose any finite list, combining the applicable rows for the given group. Remove repetitions and identify contragredients of **even** central order. Distinct dual weights of odd central order stay in the list.

* In every rank under consideration, use all positive [multiples of the Weyl vector](RHO_MULTIPLE_MONODROMY.md) and all [regular dual-scaled products](BINOMIAL_CHARACTER_CLASSIFICATION.md).
* In type A one may also use all [symmetric powers](A_SYMMETRIC_POWER_MONODROMY.md) of the defining representation and their duals.
* In rank three use **every strictly dominant weight** by the [rank-three theorem](RANK_THREE_REGULAR_MONODROMY.md). In type A3 include also the [two adjacent positive labels](A3_ADJACENT_MONODROMY.md) with the remaining label zero.

Use any combination of effective, intermediate and simply connected inverses. In a factor write \(D\) for its deck group and \(p\) for the number of deck orbits. The individual group lies in \(D^p\rtimes S_p\), with total shift the product of the \(D\)-entries in \(D_{\rm ab}\).

**Joint theorem.** All the permutations, including their signs, are independently available. The joint group contains the product of the full kernels of total shift, namely
\[
             \prod_\lambda
             \left(\ker(D^p\longrightarrow D_{\rm ab})\rtimes S_p\right)_\lambda .
\]
In the product of the actual individual groups impose just one rule. If several factors have nontrivial total shifts, these are bits and must be **the same bit**. This gives the exact joint group. Use the following list on simply connected lifts, projecting to the chosen intermediate levels and dropping coordinates killed by projection.

1. In A3 take the nonzero translation totals in the [closed degree formula](A3_REGULAR_DEGREES.md). Explicitly, if the central order is one, test \(E_3-E_1=2\bmod 4\) in its notation. If the order is two, the bit occurs for a self-dual weight with all labels odd. No other A3 totals occur.
2. In \(A_{N-1}\) with \(4\mid N\), \(N>4\), and \(D_n\) with \(n=3\bmod4\), \(n\ge7\), the bit is the translation total for **odd** multiples of the Weyl vector.
3. On the **unmarked and Lie bases only**, in B, the bit is the total inversion sign for the paired weights, those of nontrivial central character.

All other cases have zero total. In particular on the ordered effective level the joint group is simply the full product of the known individual groups. The same holds on that level for the other bases outside the simultaneous B flip exception.

This is a project deduction. We use the individual branch and monodromy theorems cited above. The extra step is detecting a branch of each that is absent from **every** other inverse. We also check joint Weyl return where separate knowledge of the groups would not suffice. There is no assertion that arbitrary irreducibles meet these hypotheses.

## Why the nonconical branches are distinct

Here are the needed features of the individual results. There is exactly one nonconical branch hypersurface on the ordered target. A generic meridian swaps two deck orbits by a matching and fixes all other points. On the chosen torus its group contains the indicated kernel of total shift. There are at least three orbits. Each of these facts is in the cited arguments. All divisorial escape has conical image by the [logarithmic residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). For the symmetric powers, finiteness is also proved there in their separate treatment.

Use a root basis \(\beta_1,\ldots,\beta_r\) of **edge directions** oriented as deficits at a highest vertex \(\lambda\). Its cone is simplicial here and all weight deficits are nonnegative integral combinations. Each \(\lambda-\beta_i\) occurs with coefficient one. Transport the basis with the vertex. For regular weights use simple roots. For the A3 adjacent cases use the basis of the adjacent proof. For \(k\omega_1\) in \(SL_N\) use \(e_1-e_j\), \(j>1\), with all weight coefficients \(k/N\). Negate or transport for duals. In each case
\[
      \lambda=\sum_i a_i\beta_i,\qquad a_i>0,\qquad
      H(\lambda)=\sum_i a_i\ne1 .
\]
For the standard representation the sum is *less* than one, which is allowed. These \(\lambda\) are real and none is parallel to a root.

Choose general \(v_0\in\lambda^\perp\) in the dual Cartan frame, avoiding all root kernels, and \(v=v_0+\epsilon v_1\), \(\lambda(v_1)=1\). Put \(x_i=t^{-\beta_i}, u=t^\lambda\). The character \(\Phi\) starts \(u(1+\sum x_i+\cdots)\). Write \(F=D\Phi\), omitting the fixed nonzero normalization scalar in local expansions. The equation for \(v\) to be in the log Hessian kernel reads
\[
        x_i\partial_i f=a_i f,\qquad
        f=v\cdot F/u=\epsilon-\sum_i\beta_i(v_0)x_i+\cdots .
\]
The invertible linear system gives the unique small solution with
\[
        x_i\sim a_i\epsilon/((H(\lambda)-1)\beta_i(v_0)).
\]
For clarity, it is a genuine fold. After division by \(\Phi\), the Hessian is an invertible log-character Hessian \(\operatorname{diag}(x_i)+O(\epsilon^2)\) plus a rank-one term, so has kernel exactly a line. The cubic in that line divided by \(u\) starts with
\(-\epsilon\sum_i a_i\beta_i(v_0)^2/(H(\lambda)-1)\), nonzero for general \(v_0\), as seen on real normals. Thus locally the map folds along a smooth hypersurface with image normal \(v\). These normals vary over a dense set. The branch is nonconical since \(v\cdot F\ne0\). Along the degeneration, even when the height is below one,
\[
   [F]\to[\lambda],\qquad
   \operatorname{ord} F=-H(\lambda),\qquad
   \operatorname{ord}(v\cdot F)=1-H(\lambda).
\]

Suppose two branches coincide. Of the two weights choose \(\lambda\) of **larger or equal** height. Over its generic fold target the competing map for \(\mu\) has a critical point with the same normal \(v\), by symmetry of the Hessian and generic separability on its fold locus. This can be followed after Puiseux extension along the displayed generic degeneration. Move its valuation into a vertex cone. Write \(w_i\ge0\) for the orders of that chart's edge variables and \(b_i>0\) for its weight coefficients. Put \(h=\sum b_i w_i\). The competitor's gradient divided by its vertex monomial is polynomial, hence \(h\ge H(\lambda)\).

**If equality holds**, the competitor's analog of \(f\) has order exactly one. Its critical equations imply \(w_i\le1\) for every \(i\). Consequently
\[
 h\le H(\mu)\le H(\lambda)=h .
\]
All \(w_i=1\). The competing vertex itself is parallel to \(\lambda\). Moving to the dominant chamber, heights are homogeneous on each positive ray and the negative orbit has the dual height, which is identical. Thus the competitor is the same weight or its dual.

In the dual case invert the competing point. This takes its gradient to **minus** the gradient of \(\lambda\), since the trace normalizations agree, and returns to the same vertex chart for \(\lambda\). The implicit solution there was unique in root coordinates. The monomial lifts can multiply the gradient only by scalars in the central character image. A negative return therefore forces even central order. These coincidences were exactly the ones removed.

**If the inequality is strict**, the leading face gradient vanishes and so does the face character, by contraction with the valuation of positive height. We explain why the separate singular-face arguments exclude this even for two *different* highest weights.

* A symmetric power has smooth proper face zero sets by the complete-symmetric derivative identity in its proof.
* For a product character the [dominant angular terms](RHO_MULTIPLE_MONODROMY.md) give \(\sum_{\beta}\gamma_\beta/\gamma_\beta(z)\) parallel to the prescribed direction \(\lambda\). Here \(\gamma_\beta\) are real roots from the fastest vanishing string factors and \(z\) is the common leading angular logarithm at their scale. The sum is nonzero by contraction with \(z\). No string vanishes identically along the arc, as this would give at most a root direction. Scale \(z\) to make the sum real. Pairing imaginary parts gives a sum of nonpositive squares, forcing all \(\gamma_\beta(z)\) real. The leading Hessian equation then forces \(v_0\) to annihilate all these roots. In detail the rank-one log-gradient square term already kills \(v_0\) and the log-Hessian sum with coefficients \(-1/\gamma_\beta(z)^2\) is semidefinite. This contradicts generality. Only reality and avoidance of root directions were used.
* In A3 the [singular facet analysis](A3_REGULAR_MONODROMY.md) needs those same properties of \(\lambda\). Nodes force a prescribed normal line. At a triple the cubic Hessian excludes any general nonisotropic angular projection of \(v_0\), unless a linear perturbation gives a leading target parallel to a root or not projectively real. Each exclusion holds here. Indeed a real plane of candidate normals projects nontrivially onto each angular plane, so a general complex choice has nonisotropic projection. The description of the singularities and perturbations needs only positivity of **shifted** gaps, including for adjacent competitors.
* For B3 and C3 the only cases outside products under consideration have strictly dominant labels. In the [signed comparison](BC3_REGULAR_SEPARATION.md) the intended direction needs three nonzero coordinates of distinct absolute values, and a general normal in its annihilator. This remains true for either choice of the first weight. In particular the angular projection on an axis facet is general, and the nonzero radial perturbation test uses only strict dominance of the **competing** weight. The [angular order audit](BC3_REGULAR_DEGREES.md) checks these exclusions even at the delayed quartic values.

Thus strict inequality is impossible. This proves pairwise distinctness without any comparison of discriminant degrees.

## Separating the full kernels, including signs

Use a common étale open. A small meridian of each nonconical branch is now supported only on its own factor. In that factor it is a matching transposition. Its normal closure in the joint image projects there onto a subgroup normal under the entire individual group, because restricting further to the common open does not decrease monodromy.

That normal closure contains **all** matchings over **all** pairs of indices. Indeed conjugation moves a pair arbitrarily. An opposite shift on one index and a third unused index can adjust its matching label arbitrarily and is available in the individual group. Thus in particular all pure transpositions occur in this single factor. Products of two matchings with the same support yield all opposite shifts. Commuting two such shifts meeting at just one index yields the single-index commutators. After these are included the remaining zero-total condition is abelian, generated by the opposite shifts. This gives the asserted individual kernel supported entirely in this factor, hence their product.

This proof works even for three or four orbits. It avoids the degree-six automorphism issue. It uses neither simplicity of alternating groups nor the general rational lifting theorem.

## Matching the ordered total characters

An abelian total is determined on affine meridians. The individual results give the list of possible nontrivial totals in the statement. For joint monodromy we need their **supports**.

* In A3 every active bit is supported at precisely the same end walls. Indeed there is just one Weyl orbit of these unoriented walls. The middle orientation pair contributes trivially, including in the paired case. See the lift arithmetic in the [degree proof](A3_REGULAR_DEGREES.md).
* In higher A and in odd D the active bits occur for the odd multiples \(d\rho\). By the [arrangement transfer formula](RHO_TRANSFER.md) the supported meridians are independent of odd \(d\). To see this directly, at a facet where the oriented normal is unchanged on the effective lattice, the two angular lifts cancel modulo two. Otherwise the effective angular lattice equals the Levi root lattice. Inversion pairs all angular vertices except binary ones. At a binary point every vanishing factor is exactly the root string of a root taking value minus one, with a simple zero since \(d+1\) is even. Hence the tests for essential intersection, the number of vanishing strings, and the central arrangement multiplicity are all independent of \(d\). The translation class of the effective normal is independent as well. This proves identity of the characters. Nontriviality follows from the parity computation in the transfer proof, using an end in A or a spin end in D.

One incident meridian thus realizes the common nonzero bit whenever any survives. Projection to intermediate forms commutes with this comparison. For instance killing the order-two subgroup of a cyclic kernel can erase an order-two total in an unpaired case. In a paired case one projects the **abelianized** translation class.

## Joint Weyl return

Ordered loops still act. Two equal ordered bits could conceivably differ after forgetting the marking by a Weyl character. So test reflection returns, using a small half-turn at a general point of the corresponding wall. It suffices to check **one common choice** of such a return for each reflection.

For A there is no escape on a general reflection wall. The normal of such a wall has three coordinate levels and a fundamental coweight has only two. Interior contributions vanish by the coroot and inversion fixed-point tests of the [A3 return argument](A3_REGULAR_MONODROMY.md), valid unchanged in higher A. Indeed a translation induced at a limit point by the reflection belongs to its coroot torus, whose intersection with the center is trivial because the root lattice evaluates surjectively there. An inversion, possibly composed with that reflection, has fixed locus of dimension at most one. Thus every active bit is zero on these returns.

For B every active unmarked bit vanishes on the ordered group, hence factors through \(W\). The short reflection gives the nonzero value by the spin return proof. The long reflection gives zero by the surjective coroot test, or directly by the paired return proof in [arrangement transfer](RHO_TRANSFER.md). All signed rank-three weights also have zero inversion return at a long reflection by the [signed transfer argument](SIGNED_TRANSFER_AND_ESCAPE.md). Hence they all give the same homomorphism.

There is a detail in D worth giving explicitly. Take \(n=3\bmod4,\ n\ge7,\ d\) odd and the reflection of root \(e_1+e_2\). The simply connected center is cyclic of order four. A central lift \(z'\) for inversion has **order four**. The translation total in the order-two kernel \(C\) is already unrestricted individually, so the separate theorem need not have determined it on this half-turn.

Interior contributions are zero as in A. Choose escaping representatives with one orientation. Angular characters are the effective weights killing the coroot. On these a half-return, corrected by twisted inversion to retain the orientation, takes the angular limit \(\eta\) to \(z'/\eta\). On lifted angular limits it has the same involutive formula, since the reflection fixes all angular characters. All translations are detected there. Indeed the effective lattice is \(\mathbb Z^n\), surjecting on the coroot, so the quotient of angular lattices recovers the entire character quotient for the central cover. Choose one angular lift for all sheets with the same \(\eta\). Two-element orbits give cancelling translations.

At a fixed vertex \(\eta^2=z'\) in effective angular coordinates. These coordinates are
\[
                    e_1-e_2,\quad e_3,\ldots,e_n.
\]
The first must take value minus one, since the \(A_1\) angular factor must vanish for an essential escape vertex and the square there is one. Each remaining coordinate takes either \(i\) or \(-i\). All sign patterns have the same number of escaping sheets. Indeed for each pair of indices of \(D_{n-2}\) exactly one sum or difference gives a vanishing string. The resulting arrangements are sign changes of one another, so all multiplicities in the [escape formula](RHO_ESCAPE_AND_DEGREE.md) agree.

For any lifted angular point \(a\) over a fixed vertex, the detected translation is \(z'/a^2\in C\). Its partner at \(z'\eta\) has lift \(z'a\), giving the opposite bit because \((z')^2\) generates \(C\). There are \(2^{n-3}\) partner pairs, even, with equal sheet counts. Their combined translation vanishes. Thus all active D bits too agree on the chosen returns, in fact with value zero.

This completes the unmarked comparison. The regular semisimple Lie base is a pullback from the unmarked base with geometrically integral generic orbit. It preserves the simultaneous group just as for one cover.

## Review of the more general rigidity argument

I separately checked [joint rigidity](JOINT_MONODROMY_RIGIDITY.md), including its treatment of unequal degrees, degree six and projected targets. I find no additional hypothesis needed. The following are useful points in testing that proof.

* The local differential comparison is made **on the extension field**. In characteristic zero a divisorial valuation downstairs has divisorial prolongations with separable residue extension. At a ramified torus prime the invariant volume downstairs has order one after pullback. Inversion fixes the residues of all upstairs characters, which are units by invariance of the valuation under negation. Their differential wedge has order at least \(r-1\), strictly larger. At an unramified prime where some character acquires a valuation, the reduced-face estimate applies since the gradient is regular there. At the coordinate boundary the order of the downstairs logarithmic volume stays exactly minus one after ramification, by its nonzero logarithmic residue and residue separability. Squaring the **ratio** is therefore enough to descend a regular function on the whole product compactification. Its constancy rules out all ramified torus primes. The strict inequality is lost at \(r=2\).
* Laurent unique factorization leaves just a unit square class. A nonsplit unit cover would be another torus with deck translation. On it log-volume rigidity gives a translated isogeny, which cannot intertwine a translation with inversion, as is seen already on differentials. This proves the claimed rational lift. For the projection variant, once inactive variables are removed each variable belongs to a dominant slice by the column basis extension property. Differing reduced Laurent factors involving that variable stay mutually coprime and separable in it on general slices, by nonvanishing of their discriminants, resultants and endpoint coefficients. Thus any odd order would be detected on one such slice. A monomial square class is tested by the same slices. After lifting the identical argument with all nonzero orders proves the monomial assertion.
* Comparing vector supports after lifting really gives a lattice bijection, since we use the **effective** lattices generated by the supports. The zero multiplicity is invisible but irrelevant to the trace matrix. Every nonzero weight is an eigenvector of the resulting linear map. The connected matroid condition is precisely what precludes independent rescalings on disjoint blocks. After the extremal coefficient comparison all phases have modulus one. Thus the linear scalar has absolute value one by comparison with the quadratic trace scaling. Without the common normalization this step would require a separate argument.
* A graph identification in equal degree six must preserve the conjugacy class of transpositions by the stated meridian hypothesis. Indeed the meridian is nontrivial in the other factor if there is a graph, so the same nonconical hypersurface branches there. The permitted transposition test refers to the quotient cover here. Higher joint dependence among simple alternating factors is ruled out by induction since distinct commuting nontrivial normal images in a simple nonabelian group are impossible.
* In the final lifting argument a conjugated opposite shift need not keep its labels. Taking its commutator against a shift supported on the desired position and a **fourth** position avoids this issue. After obtaining all single-position commutators the conjugation ambiguity disappears in the abelianization. Passing far enough down the derived series kills both the other solvable coordinates and the chosen total while retaining the perfect alternating image. This verifies the claimed independence even when the deck group is nonabelian.

The general result restricts possible common quotients. The stronger equality above additionally uses common-target asymptotics and returns. Neither step invokes a literature classification of joint monodromy.
