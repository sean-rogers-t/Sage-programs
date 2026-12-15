# Symmetric monodromy on both F4 end rays

**Theorem.** On the ordered Cartan, simultaneous quotient and Lie algebra bases, the geometric group on the actual inverse points of the Springer–Cayley map is the full symmetric group for every \(d\omega_1,d\omega_4\) of F4, \(d\ge1\). There are no central identifications.

This is a project deduction. The published inputs include the [trace construction](https://arxiv.org/abs/math/0109066), [weight formula](https://arxiv.org/abs/1701.01538), highest weight theory and the classification of doubly transitive actions cited in [the alternating argument](REGULAR_ALTERNATING_THEOREM.md). We use the [end determinant](WALL_FOLD_F4_END.md), [oddness](WALL_FOLD_F4_PARITY.md), [rank-three monodromy](RANK_THREE_ALL_MONODROMY.md) and the method of [the E end proof](WALL_DET_END_ALTERNATING.md). The two fundamental cases already had [separate proofs](F4_FUNDAMENTAL_MONODROMY.md).

## 1. The selected inverse points

Write \(A=2d\), and use the radial variable and angular torus of §1 in [the end determinant](WALL_FOLD_F4_END.md), taking this time the **weight** torus of the inactive C3 or B3. In the latter case use its actual spin monomials, with individual half powers only on a further cover. At either end the grading by active deficit gives
\[
 \Phi=\chi_\lambda=s^{-A}(1+sP+s^2Q+\cdots).
\]
Here \(s=t^{-\lambda/A}\). The separated radial and angular torus covers the original torus with degree two. Indeed the inactive root lattice has index two in that weight lattice, and the last ambient generator \(\alpha_i\) has radial coefficient one with angular projection in the nontrivial coset. Thus the kernel simultaneously negates \(s\) and translates by the central minus sign \(z\). In particular \(P\) has odd central character, \(Q\) even.

| Active end | Inactive representation for \(P\) | \(Q\), \(d=1\) | \(Q\), \(d\ge2\) |
|---|---|---|---|
| 1 | C3 primitive third exterior power | \(1+\chi_{\mathrm{Ad},C3}\) | \(1+\operatorname{Sym}^2P\) |
| 4 | B3 spin | \(1+\chi_{\mathrm{vec},B3}\) | \(\chi_{\mathrm{vec},B3}+\operatorname{Sym}^2P\) |

The second row is computed in the determinant proof. For the first, the roots of grade two consist of the highest root alone. For \(d=1\) read the zero layer directly in the ambient adjoint. For \(d\ge2\) the first nontrivial shifted Weyl numerator cost is too large to affect grade two.

Use \(F=D\Phi\), suppressing fixed trace normalization. Prescribe
\[
              F=\epsilon^{-A}(\lambda+\epsilon Y),
\]
with \(Y\) angular. Consider the chart \(s=O(\epsilon)\) with limiting angular units and \(s/\epsilon\) a unit. Include also the opposite chart by first applying inversion, which negates \(F\). Denote the resulting target sign by \(\delta=1\) or \(-1\). The radial equation is
\[
       s^{-A}(1+c sP+O(s^2))=\delta\epsilon^{-A},
       \qquad c=1-1/A .
\]
Solve for \(s/\epsilon\) near a root \(u^A=\delta\), and divide the angular output by the radial coefficient. This gives
\[
     Y=u\,DP+\epsilon u^2\left(DQ-c^2P DP\right)+O(\epsilon^2).
     \tag{1}
\]
Indeed \(s/\epsilon=u(1+\epsilon c u P/A+O(\epsilon^2))\). All higher coefficients are analytic locally at any angular point. Each \(u\) taken modulo simultaneous central sign gives one copy on the actual torus, for a total of \(2d\) copies including both signs.

By [the last-node theorem](BC3_LAST_NODE.md) each leading map \(DP\) has \(m=48\) actual sheets in C3 and \(m=6\) in B3. It has a unique nonconical branch. Its general point has two ordinary folds interchanged by \(j(w)=z/w\). Its monodromy permutes the \(m/2\) pairs arbitrarily with all even-total internal flips.

## 2. Different scales and paired folds separate

We first show that a root of unity preserving the leading nonconical branch must be \(1\) or \(-1\). Thus all \(2d\) copies have distinct leading branches.

* In B3 on generic output use coordinates \(y_l\) from gradients in individual half logs. Then \(y_l=P(z_l-1)/(z_l+1)\), where \(z_l\) are the vector torus letters. The scalar \(q=P^2\) satisfies
  \[
                 \prod_l(q-y_l^2)=64q^2.
  \]
  Conversely off the coordinate planes any root is nonzero, differs from every \(y_l^2\), and reconstructs \(w\) up to \(j\) by choosing \(P\) and recovering \(z_l\). Indeed the spin torus has exactly the two central choices over these vector coordinates, distinguished by \(P\). The reconstruction is algebraic there since \(P\) is an angular spin monomial times \(\prod(1+z_l^{-1})\). Hence repeated roots there describe precisely the nonconical branch. There are no coordinate-plane components of the cubic discriminant by setting one \(y_l=0\) and keeping the others general. A preserving scalar must take the discriminant to a multiple of itself, even if one uses its full power. For \(e_j=e_j(y_1^2,y_2^2,y_3^2)\), the first two nonzero homogeneous terms are
  \[
               -4\cdot64^3 e_3,\qquad 64^2(e_2^2-12 e_1 e_3).
  \]
  Their degrees differ by two, as needed.
* In C3 apply exactly the conormal degeneration of §“Separating the full critical fiber”, case C, in [the last-node theorem](BC3_LAST_NODE.md) for \(k=1\). A preserved branch transports a general critical value to the scaled one **with unchanged conormal**. For clarity, the exhaustion there is unchanged under this scaling. The kernel equations use the common conormal only. They bound each escaping coordinate order by one via the nonzero order-one normalized directional value of the selected expansion. More explicitly for a candidate of the same height, the normalized directional value has order one because the output is multiplied by a fixed nonzero scalar and the normal is unchanged. Greater height is excluded by smooth proper faces. Two escaping coordinates would give a double stationary point on the edge, impossible. Thus all three escape at order \(1/2\), after a possible simultaneous inversion, by the principal-minor test there. The four possible projective leading triples then come from its equation (5), allowing both signs of the lift. Their normalized products have distinct absolute values for conormals near the witness \((1,2i,-1-2i)\) in the limiting plane. This follows from the squarefree matrix-product certificate in that proof and continuity. We may use a general choice there in the ordinary complex topology, with a general transverse perturbation. The products determine the leading diagonal output by reciprocation. Hence a scalar of modulus one can only relate equal projective solutions, leaving at most a sign. This uses the paired critical-fiber argument, including its comparison of limiting orders. Merely knowing there is one pair over the *same* general point would not exclude a scalar.

Within one copy take a general leading fold with log kernel \(n\), a normal to its branch. The perturbation term in (1) changes sign under \(j\). Its pairing with \(n\) is nonzero generically. Here is a direct verification on the irreducible critical component carrying the ordinary general folds. For C3 this is the whole determinant by the mod 11 check. For B3 it is the factor \(X_1+X_2+X_3-2\) of the determinant proof, pulled back to the spin torus. The residual theorem gives irreducibility on that torus. Alternatively any components there are transitively permuted by central translation, and the test is invariant under that translation up to sign. The three other factors map into coordinate lines, so the displayed factor does carry the folds.

Take equal vector coordinates with \(X_l=z_l+z_l^{-1}=X\). Use \(X=\sqrt{7/3}\) in C3 and \(X=2/3\) in B3. In both cases the Hessian has rank two with diagonal kernel. Indeed the C3 row sum is \(X(3X^2-7)\), with diagonal minus off-diagonal \(5X\), and in B3 this follows from the diagonal plus rank-one form. Thus the normal test amounts to comparing \(c^2\) with \(Q'(X)/(P(X)P'(X))\), differentiating on this diagonal where the denominator is nonzero. The values are
\[
 \begin{array}{c|cc}
       &d=1&d\ge2\\ \hline
 C3&9/40&17/16\\
 B3&9/32&43/32 .
 \end{array}
\]
For instance \(P=X^3+3X\) in C3, \(P^2=(X+2)^3\) in B3. None agrees with \(1/4\) in the first column or with any \(c^2<1\) in the second. Since motion of a critical point has derivative tangent to the image at a fold, the different first normal velocities give distinct actual branch germs.

## 3. The orbital argument

The [determinant theorem](WALL_FOLD_F4_END.md) gives primitivity. We explain the use of [the E end proof](WALL_DET_END_ALTERNATING.md), §§2–4, despite the changes of diagram and first layer. Take top log forms of degree four. For each orbital incidence matrix on actual sheets their inverse pullback column is an eigenvector with constant eigenvalue by [the log-form argument](DOUBLE_TRANSITIVITY_THEOREM.md), §1. This uses only the one-dimensional space of invariant top forms and reducedness of proper faces. Proper faces are reduced because every edge is a shifted geometric sum with simple nonzero roots. Any repeated nonunit would be visible on an edge parallel to one of the edges of its own hull, by selecting a general edge normal there. Take the \(d\epsilon/\epsilon\) residue, which retains the eigenvector identities.

Only the selected copies can contribute a nonzero residue here.

1. Write a competing generic sheet as \(t=\epsilon^{-v}(w+\cdots)\). To contribute, its leading unit modulo \(v\)-scaling needs transcendence degree three, by contraction with \(v\). If the maximum weight height at \(v\) exceeds \(A\), the exposed gradient must vanish. This puts the units on the singular locus of a reduced proper face by homogeneity, of codimension at least two before dividing out scaling. A smaller height cannot supply the target pole.
2. At equal height on any positive-dimensional face with sum \(f\), the leading equations require \(Df(w)=\lambda\). If the class of \(w\) modulo scaling had full transcendence degree, \(Df\) would lie on the fixed line \(\mathbb C\lambda\) identically. Indeed this condition is closed and invariant under scaling, by homogeneity of \(f\). But then every exponent lies on this line by independence of monomials. The line has at most one point at the given positive height. This simple exclusion uses **top** logarithmic forms.
3. At equal height on a vertex, invert if necessary to move it to \(\lambda\). By inactive symmetry make \(v\) dominant. Its cost at \(i\) is at most one by positivity of all simple coordinates of \(\lambda\), equality requiring precisely the selected chart. At a smaller cost the projected first nonzero layer below the vertex must cancel modulo \(\lambda\), since the prescribed transverse correction starts at order one. This layer omits any inactive letter of positive cost and hence its full log gradient must vanish. Its exponents are the minimizing face of the grade-one roots. This face is reduced. Indeed the centered polytope is a cube in both cases, with reduced two-term edge polynomials, as read from \(P\). Vanishing of the gradient therefore again costs at least two dimensions before dividing by scaling, by homogeneity in active grade.

Now fix one leading fold in a selected copy. At a general point of its leading branch, the copies have only ordinary folds and regular inverse germs, with no escape. Indeed escape can occur only along linear loci by the [residue identity](CONICAL_INERTIA_THEOREM.md), and the selected branch is irreducible and nonconical. The leading and first normal comparisons above allow an actual meridian exchanging just the two sheets of the chosen fold **among all selected copies**. The entries of the top residue column differ on this pair. In the selected copies they are proportional to the inverse pullback of an angular log volume form, with the usual opposite nonzero leading coefficients at a simple fold. All other entries are fixed by the meridian or zero. This uses the labeling at a common generic base point and small nonzero parameter, justified in §3 of [the E end proof](WALL_DET_END_ALTERNATING.md) by analytic expansions and compact path lifting. It does not require preserving any orders along paths through the branch.

Subtracting the permuted residue column produces a multiple of one pair difference. Thus the transposition of these two sheets commutes with every orbital matrix, by the same eigenvector assertion for each transpose. All its conjugates preserve all orbitals, and their graph is connected by primitivity. This proves double transitivity.

Furthermore on the union of the \(2d\) disjoint \(m\)-point subsets, their preserving subgroup induces all of \(S_m^{2d}\) independently. The leading permutations on each lift over any finite choice of generating paths, for one common small parameter as in the E end proof. Each isolated exchange joins two distinct leading pairs, since \(j\) has only finitely many fixed points and the limiting fold is general. Its conjugates by the lifted leading permutations join any two sheets from distinct pairs. There are at least three pairs in either representation, so a third pair balances a reversal if needed. The resulting connected graph generates each full symmetric group independently on these subsets. Other sheets remain unrestricted throughout.

## 4. The six-point configuration and the degree comparison

Apply the [finite classification argument](REGULAR_ALTERNATING_THEOREM.md). The unitary, Suzuki and Ree alternatives have solvable point stabilizers, impossible even at \(m=6\) since a selected point stabilizer induces \(S_{m-1}\). The isolated small actions cannot supply \(S_{48}\), or, in the six-point case with \(d\ge2\), an order divisible by \(5^4\), as checked from the same list there, including HS and \(\mathrm{Co}_3\). We may take \(d\ge2\) since the two fundamental results are already known.

For affine and symplectic alternatives use homogeneous coordinates over a prime field. A single \(m\)-point set admitting the full \(S_m\) projectively requires vector dimension at least \(m-1\). Indeed its span is uniform. In dimensions from two through \(m-3\), a transposition can fix a projective frame, impossible. Dimension \(m-2\) is excluded by the same test on the two-dimensional Gale dual. The dimensions add for independent sets, by fixing earlier points and projecting modulo their span as in the cited argument. Explicitly, the lifts on the earlier span act diagonally on a basis of earlier points. All new points lie outside it by transitivity and nonsolvability. They stay distinct after projection by double transitivity, since collapsing to one projected point gives only a solvable action on the enlarged span. Thus the affine and symplectic alternatives require at least \(2d(m-1)\) homogeneous dimensions. Their degrees would be at least \(7\cdot 2^{2d(m-1)-5}\).

For a projective alternative one may have to remove field automorphisms. This leaves at least \(A_m^{2d}\). At \(m=48\) the cited configuration argument still gives \(2d(m-1)\) vector dimensions. At \(m=6\) we use only **three** dimensions per set, since a three-cycle fixing a frame rules out two, and \(A_6\) remains nonsolvable and doubly transitive for the successive projections. Thus even the six-point case requires projective action degree at least \(2^{6d}-1\).

On the other hand the inverse degree is bounded above by the normalized weight volume, \(96 d^4\) at the short end and \(384 d^4\) at the long end. For example the short hull at \(d=1\) has Euclidean volume \(16\cdot4\int_0^1\min(x,1-x)^3\,dx=2\) from its facet inequalities \(|x_i|+|x_j|\le1\) for all \(i\ne j\), and the lattice has covolume \(1/2\). The long hull is scaled by \(\sqrt2\). Every corresponding exponential lower bound already exceeds its upper bound at \(d=2\), and gains thereafter since \((1+1/d)^4<2^6\). This proves alternating containment. [Oddness](WALL_FOLD_F4_PARITY.md) gives the symmetric group. Passing to the simultaneous quotient and Lie bases preserves the result by the usual regular semisimple marking comparison.

Run `sage -python tools/check_wall_fold_f4_end.py` for [exact checks](tools/check_wall_fold_f4_end.py) of the diagonal kernel and normal velocities, first cubic discriminant terms, hull volumes and degree comparisons.

This proof leaves open the exact number of critical inverse points over the general nonconical branch point in the full ambient family. Its permutation conclusion does not require that number.
