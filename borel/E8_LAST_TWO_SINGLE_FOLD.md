# The two active nodes 5 and 8 in E8

**Result.** All but finitely many dominant integral weights supported precisely at Bourbaki nodes \(5,8\) of E8 have a nonconical vertex branch with a single general effective critical point, an ordinary fold. E8 has trivial center, so no lift or twisted pairing remains here.

Together with [the multi-active theorem](MULTI_ACTIVE_SINGLE_FOLD.md), [the two leaves](E_TWO_LEAVES_SINGLE_FOLD.md) and the results collected in [first-layer transfer](FIRST_LAYER_TRANSFER.md), this covers **all nonempty supports in E6, E7 and E8**, still allowing finitely many exceptional weights in each type and using the usual effective deck convention. The statement concerns one branch and its inertia. It does not alone identify the entire permutation group or provide a bound on the finite exceptional sets.

## 1. Two inactive chains

Use exactly the two-leaf notation, with \(1,2\) locally indexing the two active nodes \(5,8\), and \(a,b\) the corresponding simple-root coefficients of \(\lambda\). Here \(5/2\le a/b\le4\), from the principal two-by-two block \(\left(\begin{smallmatrix}20&5\\5&2\end{smallmatrix}\right)\) in inverse Cartan. The inactive components are the left A4 chain \(1,3,4,2\) and right A2 chain \(6,7\).

The first centered character \(P_1=P_L P_R\) consists of an exterior square (or its dual) on the left and the standard representation (or its dual) on the right. The second \(P_2=Q_R\) is the opposite standard orbit on the right alone. Indeed each set is the orbit of the corresponding active simple under the inactive group. This follows in simply laced type by the first-layer argument in the earlier notes, or by the [root check](tools/check_two_leaves_single_fold.py). Thus all centered derivatives split along the chains. The inactive differences from the first family generate the entire inactive lattice, those from the second generate the right lattice. Write \(t=(t_L,t_R)\) for the inactive letters.

At uniform letters the two masses \(U_1,U_2\) satisfy \(H=0\) at \(u=U_1/U_2=-a^2/b^2\). There is no resonance. Indeed on the left the matrix \(C_U\) is \(U_1\) times a positive definite covariance, on the right it is \(U_1+U_2\) times the common positive definite scalar covariance. Thus \(M\) is invertible. The same holds in every normalized limit of the weights.

Take the unique irreducible support through this smooth point as in the nonresonant part of the two-leaf proof. That argument applies to give ordinary folding, a dominant projected moment map, a nonconical actual branch and the normal span. For clarity about the last statement, at uniform letters the active functional is nonzero, with zero inactive projection. Under variation of the inactive tuple, every \(\dot v_I\) is possible by formula (3) of the multi-active proof, also valid here. This gives the entire kernel span.

The support is invariant under the inactive Weyl group and common active scaling. It has Newton dimension \(r-1\). Indeed no extra pure active velocity stabilizes the hypersurface at the uniform point. Any inactive stabilizer projection supplies all directions in one of the two irreducible inactive spaces, fixing centered active powers. The quadratic variation test of Section 2 of the multi-active theorem works at the actual uniform point for **two** active nodes as well. Take \(k=2\) there, giving \(U_1=a,\ U_2=-b^2/a\) and the required ratio. The denominator is nonzero as just checked, and the strict positivity argument is unchanged. This excludes both inactive stabilizers. All these tests apply also to normalized limits, with approximation by implicit solution through the uniform point.

Next,
\[
         u\text{ is not rational in }t\text{ on any finite torus cover}.
\]
Use the axial quadratic on the right A2 with the left letters held at one. The two probabilities in Section 2 of the two-leaf proof are \(1/3,2/3\), up to interchange. Although they sum to one, the quantity called \(L\) there is \(2(c'_1)^2(a-b)^2>0\). The same proof therefore gives nonsquare discriminant on all power covers. At general axis points the left covariance block stays invertible since \(u\ne0\), and the right denominators are excluded exactly as in that proof. The axial curve goes through the indicated uniform point and hence lies on our component. The normality and integrality proof of (4) there applies with both chains included, since \(\det C_1\) is nonzero at general axis points. In particular the left letters are free to vary on the full support and are fixed at one only in this specialization.

## 2. The potentially smaller matched orbit

Apply the growth reduction, dimension-loss exclusion and formal phase transfer exactly as in Section 4 of the two-leaf proof. All hypotheses were checked above. Each of the tested roots has a nontrivial inactive orbit, so is not parallel to the normalized limiting weight. The case of equal growing labels is identical to that proof, including linear independence over constants of the two families using the irrationality of \(u\).

If only the node \(5\) family is matched, its differences already generate the entire inactive lattice. The single-family argument there works word for word, ending with equality of the inactive tuple, then both masses determining the active letters.

It remains to allow just the node \(8\) family to be matched. The monomial correspondence from formal phase transfer preserves its exponent set on pullback, since our support is on no monomial level. Hence it preserves the right span and fixes the mean \(\beta_2\). Since it fixes \(\lambda\), it fixes \(\beta_1\) too. In particular \(t'_R\) is monomial in \(t_R\) up to constants, and \(f=U'_2/U_2\) is rational in that tuple on a finite torus cover. All rational powers below can be interpreted on a fixed irreducible lift, as usual. Projected equality gives
\[
                       U'_1=U_1+(a/b)(f-1)U_2 .
\]
No competing character factor is identically zero in these formulas. For the right factor of the first family use that \(t'_R\) is generic, since the exponent transformation is invertible on the right span. For the remaining left factor use irrationality of \(u\), so \(U'_1\ne0\).

Write \(p=D\log P_R,\ h=D\log Q_R\). Projected equality in centered right coordinates says
\[
  u(p(t'_R)-p(t_R))
      +(a/b)(f-1)p(t'_R)+f h(t'_R)-h(t_R)=0 .
\]
By irrationality the coefficient of \(u\) vanishes. The log moment of a standard A2 sum determines all its term ratios, since the three centered exponents are affinely independent. This recovers the right letters from their generating differences, also for the dual. Thus \(t'_R=t_R\). The remaining equation gives
\[
               (f-1)\big((a/b)p(t_R)+h(t_R)\big)=0 .
\]
The vector is generically nonzero by its positive definite log derivative at one. Hence \(f=1\).

This proves both masses agree, and therefore \(W'=W\). On the left we obtain
\[
       D\log P_L(t'_L)=D\log P_L(t_L),\qquad
       P_L(t'_L)=c\,P_L(t_L)
\]
for a nonzero constant \(c\). The second equality uses that the centered active power with exponent \(\beta_1\) is fixed up to a constant, and the now equal right letters give equal centered right factors up to the constant power choices. The first equality already makes \(t'_L\) algebraic over the generic \(t_L\), by the invertible moment differential at one. Apply the [single-product separation argument](ADJACENT_ACTIVE_SINGLE_FOLD.md) to an integral power \(P_L^N\) clearing the centered shifts. Its hypotheses hold by positivity, centering and generation by support differences. This gives \(t'_L=t_L\) on the original inactive lattice.

As both masses and all inactive letters agree, both active letters agree. Uniqueness of the ordinary critical continuation finishes the exclusion of persistent additional points. This proves the assertion.
