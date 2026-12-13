# All E weights with bounded third largest label

## Theorem

Fix \(E_6,E_7\) or \(E_8\), the simply connected group, and a nonnegative integer \(B\). Among **all** dominant weights for which the third largest ordinary Dynkin label is at most \(B\), only finitely many can fail symmetric ordered packet monodromy of the Springer inverse. Outside a finite exceptional set, every finite list of such weights has the [full predicted joint answer](PRIMITIVITY_SUFFICES_E.md). In particular the original sheets have the following geometric groups.

* E8 has all permutations.
* E7 has every permutation of pairs with all even-total reversals. For root-lattice weights use central pairs, and otherwise use twisted inversion pairs.
* E6 off the root lattice has all permutations. On the root lattice there are central triples. All permutations of triples and rotations occur subject exactly to the total rotation lying in the norm subgroup. For lists apply that test jointly.

These conclusions hold also on the simultaneous quotient and Lie bases by the cited joint result. The individual and joint assertions outside the finite set require no restriction on the ratio of the two largest labels or on how their difference varies. The theorem is ineffective. It does not locate any finite exceptions or settle sequences where at least three labels grow without bound together.

This is a project deduction. The proof uses [Kostant and Michor](https://arxiv.org/abs/math/0109066), the [torus formula of Rogers](https://arxiv.org/abs/1701.01538), the Weyl formula and the mathematical inputs identified in the linked internal proofs. The new step here is the remaining proportional case with nonadjacent growing labels.

## Proof map

There are finitely many choices of two nodes \(i,j\) allowed to exceed \(B\), and finitely many backgrounds at the other nodes.

1. The [two-label theorem](WALL_FIELD_TWO.md) uses a triangle of independent phases to confine any infinite failure set to finitely many rational lines.
2. If one label is fixed on the line, apply [the shifted ray theorem](WALL_SHIFTED_RAYS.md). If both grow, take the primitive positive direction \(a,b\) along the line. Up to finitely many terms we have
   \(\lambda=m\mu+\delta,\quad \mu=a\omega_i+b\omega_j\)
   with \(m\) a growing integer and fixed dominant \(\delta\).
3. For adjacent nodes [the hexagon argument](WALL_FIELD_ADJACENT.md) settles this case by moving to the pole of an inactive neighboring root. A long edge in the new phase polygon detects every nonconstant factor. Its pencil is irreducible even after all power substitutions.
4. For nonadjacent nodes we now use the highest root of the connecting path as the pole. A different edge appears, with the same irreducibility mechanism and an extra test at two points.

This proves finiteness on each of the possible lines, hence finiteness overall. The [large-weight implication](PRIMITIVITY_SUFFICES_E.md) then supplies the joint assertion. The proof of step 4 follows.

## The phase face for a longer path

Retain all notation for the one-phase equation
\[
 \Psi(x,U)=\sum_{v\in W\mu} U^v f_v(x),\qquad
      \partial=D_x+mD_U,\qquad H=\partial^2\Psi
\]
from the adjacent proof. Here the power substitution is \(U=x^m\). Work over its characteristic-zero ultraproduct scalar field \(k\). The coefficient tests at individual vertices from the beginning of that proof work for these pairs as well. Thus \(\det H\) has Newton polytope \(r\Delta\) in \(U\), where \(\Delta=\operatorname{conv}W\mu\). Every normalized vertex Hessian is invertible and the normalized inverse-gradient vectors \(C_v^{-1}G_v\) are nonzero and not all proportional, by the two-label rank tests.

Write \(n-1\) for the number of simple nodes on the path from \(i\) to \(j\), including both ends. Here \(n\ge4\). Expose the face of \(\Delta\) given by that type A parabolic. Up to translation it has vertices
\[
                V_{uv}=a e_u-b e_v,\qquad 1\le u\ne v\le n .
\]
The original vertex is \(V_{1n}\). We use functionals on this plane induced from the displayed coordinate space, so a common shift in scores is immaterial.

**Every nonpoint Minkowski summand of this face has positive width for the functional \(d=e_1^*+e_n^*\).** Indeed fixing a row \(u\) gives a simplex face by taking that score high and all others equally low. The analogous column simplices are obtained by taking one low score. In a summand the fraction of every row edge displacement used is constant along the row, by closing triangles. The same holds along each column. For any two rows choose two columns disjoint from them, possible since \(n\ge4\). They give a rectangle face, by making these two rows highest, these columns lowest, and all remaining scores intermediate. Opposite edge displacements in a summand agree, so the row fraction is the same for every row. Similarly there is a common column fraction. If both fractions vanish, all vertex displacements vanish by connectivity through rows and columns. Otherwise some row or column with nonzero fraction varies in the \(d\)-direction. This proves the width assertion, equally for the multiple \(r\) of the face.

### The new edge at the root pole

Take \(\alpha\) the sum of simple roots along the path, corresponding to \(e_1-e_n\). Work at \(x^\alpha=1\). The vertex coefficient has a simple pole precisely when \(u\) or \(v\) belongs to \(\{1,n\}\). Indeed this is exactly nonzero pairing of \(V_{uv}\) with \(\alpha\). There is no cancellation by the Levi numerator since its value at the identity is nonzero. The sign of the denominator root does not matter.

Apply the pole scaling of the adjacent proof. In a normal coordinate \(h=\log x^\alpha\) multiply the exposed Hessian by \(h\) and scale its normal row and column by \(h\). On setting \(h=0\), exactly the pole vertices survive. Their normalized matrices \(M_v\) are invertible by the same positive homogeneous limit on the mirror as before. Thus the new determinant polytope is \(r\) times the hull of the surviving vertices.

Its \(d\)-width is unchanged because
\[
                      P=V_{1,2},\qquad Q=V_{n-1,n}
\]
survive and attain the two original extrema \(a,-b\). Moreover they are joined by a new edge. Indeed the scores highest at \(1,n-1\), lowest at \(2,n\), and intermediate elsewhere now expose the triangle on \(P,Q,V_{1n}\). The fourth corner \(V_{n-1,2}\) of the original rectangle disappeared.

Factor the determinant over \(k(x)\) and take initial forms at the path face. Each nonpoint summand there contributes positive \(d\)-width. Next reduce each initial factor at the mirror, dividing out the scalar order first. This operation cannot increase widths. The total width is preserved because the matrix scaling affects the determinant only by a scalar and the two extreme vertices survive. Thus every factor contributing to the path face with positive width still contributes positive width at the mirror. It must therefore contribute positive length on the edge joining \(rP,rQ\). Indeed each endpoint decomposes into its unique summand vertices and the two endpoints realize the full width, so the endpoint displacements realize each summand's width.

We verify below that this edge determinant is irreducible in the primitive Laurent coordinate. Consequently exactly one factor, once, receives all the edges of the path face. The same holds on all its Weyl translates. As in the adjacent proof this ties the two ordinary simple edges at the original vertex. Their translates by inactive reflections are tied as well, by fixing either simple edge or moving it through an ordinary rank-two triangle. These give all incident edges and the argument applies at every vertex. Thus the full determinant is irreducible over \(k(x)\) in the phase variables.

## Irreducibility of the new edge, and the fold test

Write \(V_P,V_Q\) here for the full orbit weights at the two displayed positions, retaining any central part dropped in the path projection. Let \(l_P,l_Q\) denote their path permutations, obtained from the original \(1,n\) by moving \(n\) to \(2\), respectively \(1\) to \(n-1\), by successive adjacent swaps. If \(d_0\ge1\) is the divisibility of their difference in the weight lattice, the edge equation, up to units, is
\[
                      \det(M_P+(A_Q/A_P) z^{d_0} M_Q),
\]
where \(A_P,A_Q\) are the pole coefficients and \(z\) is a primitive Laurent coordinate.

We invoke the [mirror pencil proof](WALL_FIELD_ADJACENT.md) and specify all the changes needed. For the two listed vertices, form their projected root lists \(B_P,B_Q\) on the mirror after deleting the pole root. For those lists use the same symbols \(g,L\) and normalized third derivatives as in that proof, denoted here by \(Q_P(p),Q_Q(p)\). The sign chosen for each projected root is immaterial. For convenience the data of the exact tests are as follows.

* \(\det(L_P+uL_Q)\) has group \(S_{r-1}\) over \(k(y)\). At a general pencil root and kernel \(p\) the combination \(Q_P(p)+u Q_Q(p)\) is nonzero.
* There is a simple zero of \(\det L_P\) with kernel \(p\) where \(L_Q\) is invertible, \(p^tL_Qp\ne0\) and \(Q_P(p)\ne0\).
* There are **two** zeros of \(\det(L_P-L_Q)\) with both endpoints invertible and corank one at the difference. At each take a kernel \(p\). Then \(p^t L_Q p\ne0\), \(Q_P(p)-Q_Q(p)\ne0\). Form the following two functionals, one per zero, on the original two-dimensional weight plane.
  \[
      t\ \longmapsto\
        \big((l_P-l_Q)t\big)|_{\alpha=0}
                   \big(p+g_P(p)y\big).                            \tag{1}
  \]
  They are independent.

Here is the implication to record why these tests suffice with arbitrary \(a,b\) and offsets. On passing tangentially to \(x'=\exp(\epsilon y)\), the shifted pole term again has linear correction \((l\tau)|_{\alpha=0}\), where \(\tau=m\mu+\tau_0\ne0\) is in the two-dimensional plane. The normalized leading matrix has the common direction \((1,-y/N)\) and tangential block \(L\), with \(N\) the full root count before deleting the pole. Thus the unpowered determinant reduces to the product of the simple linear factor at \(u=-1\) and the irreducible tangential pencil. By (1) at least one of the two crossings couples these factors at first order for this very \(\tau\). Indeed the mixed entry between the exceptional direction and the tangential kernel at \(u=-1\) has coefficient \(-1/N\) times (1) at \(t=\tau\), exactly as in the adjacent calculation. Only the formula for \(t_P-t_Q\) changes there. Both other derivative tests are nonzero, so the two-dimensional kernel block gives the same nonsingular quadratic initial in the spectral, transverse and \(\epsilon\) parameters. A rational linear factor is impossible. This proves unpowered irreducibility.

The simple zero test at \(u=0\) then supplies the order-one valuation in the root field at which the pole coefficient ratio is a unit. By the Eisenstein argument the equation stays irreducible for every power \(d_0\). Finally the cubic test on the residual tangential pencil gives a simple point with nonvanishing scaled cubic on its kernel. Lift back from the tangential limit through the power extraction, the polygonal edge, the mirror and the exposed path face by the same transverse argument. Only the dimension of the surrounding face changes. The edge coordinate remains one variable with simple derivative. Thus \(\partial_n^3\Psi\) is generically nonzero along the unrestricted phase determinant, for a vector \(n\) spanning the kernel.

## Conclusion and exact reproduction

We have established exactly the two inputs to the last geometric argument in [the adjacent proof](WALL_FIELD_ADJACENT.md). The full phase equation is irreducible over \(k(x)\), and the generic kernel cubic is nonzero. The conclusions there use neither adjacency nor the length of the particular edge. For clarity, adjugate divisibility and the vertex inverse-gradient test give conormal independence and nonconicality. The log tangent lemma forces paired actual ramification to come from a translated monomial graph. On finite covers the components above the full phase equation have homothetic Newton polytopes. Comparing edge orders gives equality of the phase polytopes and forces preservation of the root lattice by the graph. The full determinant has too much phase width to divide a nonzero difference of targets, hence the target identity gives a deck operation. The only omitted actual determinant factors have bounded total width and the [adjunction theorem](WALL_ADJUNCTION.md) gives symmetric ordered packet monodromy. This proves step 4.

Run the [longer path checker](tools/check_wall_field_path.py) via

~~~sh
python tools/check_wall_field_path.py
~~~

It uses the common [exact pencil tests](tools/check_wall_field_chord.py) at the prime 257 on all 46 nonadjacent pairs. To project to the mirror it subtracts the coefficient at node \(i\) times the path root and drops that now-zero coordinate. This implements restriction to the mirror for roots and for both columns of \((l_P-l_Q)\) on \(\omega_i,\omega_j\). The two crossing rows must be independent over the prime field. Each modular zero lifts at a smooth point since the checked third derivatives give nonzero determinant derivatives. Taking the lifts with the indicated reductions preserves independence of the two rows, using a common valuation over the prime. The arithmetic-to-geometric pencil group and the simple-root cubic test follow exactly as in [the chord verification](WALL_FIELD_ADJACENT.md). In particular these are tests of finitely many fixed root lists. The power extraction, all offsets, arbitrary slopes and joint-group implications are handled in the proof.


### Independent replay on the mirror

The [second implementation](tools/check_wall_field_chord_sage.py)
checks all 18 adjacent and 46 longer paths at the different prime 173.
It uses Sage's Weyl action on fundamental weights, selects positive roots
by pairing with corresponding coroots and projects onto an echelon basis
of the kernel of the pole root. It computes the full homogeneous matrix
pencil and divides out the common Euler factor. It evaluates the cubic
by multiplying truncated one-variable reciprocal series. It tests smooth
lifting by differentiating the actual normalized tangential matrices
and computes the coupling from the full first-order mixed block.
Both implementations succeed.

~~~sh
sage -python tools/check_wall_field_chord_sage.py
~~~

The short replay uses saved witness trial numbers. Pass
\(\texttt{--discover}\) to redo the search, including if a different
Sage random generator produces different trial points.

