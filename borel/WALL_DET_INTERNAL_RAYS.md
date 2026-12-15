# One critical divisor on the internal fundamental rays of E6, E7 and E8

**Project theorem.** Fix an internal node \(i\) of one of the E diagrams, \(d\ge1\), \(\lambda=d\omega_i\), \(\Phi=\chi_\lambda\). Write \(D\) for logarithmic derivatives on the torus. Then \(J=\det D^2\Phi\) is reduced irreducible on the effective torus with character lattice \(Q+\mathbb Z\lambda\), where \(Q\) is the root lattice.

Combined with [the end-ray proof](WALL_DET_END_RAYS.md), this gives one critical divisor and [packet primitivity](ESCAPE_JACOBIAN_AND_BLOCKS.md) for **all fundamental rays** of E6, E7 and E8 in the [Springer–Cayley problem](https://arxiv.org/abs/1701.01538). This statement alone does not identify the group or give the number of general folds. Its inputs include the project's minuscule determinants and a finite calculation at \(d=1\). The same [checker](tools/check_wall_det_internal.py) supplies that calculation and the small diagram and rational identities below.

The first layer at the top vertex has a common irreducible factor depending on all the inactive diagrams. It can also have factors supported on individual diagrams. We first isolate the common factor and propagate it to all Weyl chambers. Any additional product must have an orbit hull, with possible nonzero Dynkin labels only at \(i\) or its neighbors. The [edge proof](WALL_DET_INTERNAL_EDGE.md) removes the label at \(i\). The neighboring labels are excluded by A2 faces for \(d\ge2\) and by matrix pencils for \(d=1\).

## 1. The inactive representations

Work first on the root torus after removing \(t^{r\lambda}\) from \(J\), \(r\) the rank. Write \(x=t^{-\alpha_i}\). Removing \(i\) leaves \(h=2\) or \(3\) connected arms. Index them by their attachment node \(j\), a neighbor of \(i\). Write \(n_j\) for the arm rank. Up to duality the minuscule representations \(P_j\) with highest weight at \(j\) in its arm are as follows. We use the same symbols for characters.

* At \(i=4\) there are three defining representations in A, of sizes \(3,2,r-3\).
* At any other internal node there are two arms. One gives a defining representation in A, of size 2, 3 or 4. The other gives the second exterior power in size 5, 6 or 7, half-spin in D5, or the 27 in E6.

Put \(A=\langle\lambda,\omega_i^\vee\rangle\). Orthogonally split \(\alpha_i=\beta-\nu\), with \(\nu\) the sum of these inactive fundamental weights, so \(\lambda=A\beta\). Write \(s=t^{-\beta}\) on a finite monomial cover, and \(P=\prod_j P_j\). Then
\[
                       \Phi=s^{-A}(1+sP+O(s^2)).
\]
Indeed the coefficient at grade one consists of the roots using \(i\) once, and their centered lowerings are the orbit of \(\nu\). This follows as in [first-layer transfer](FIRST_LAYER_TRANSFER.md) using the simply laced norm argument. By the [Newton lemma](WALL_DET_NEWTON.md), or by eliminating the radial derivative, the determinant initial at this grading is \(\det D^2P\) up to monomials and a scalar. The derivatives on \(P\) are in the inactive directions.

## 2. A common irreducible factor

For each arm put
\[
 B_j=\det D^2P_j,\qquad L_j=P_j^{n_j+1}\det D^2\log P_j,\qquad
 R_j=P_j B_j/L_j.
\]
Both determinants \(B_j,L_j\) are Laurent polynomials, the latter by bordering the Hessian with \(DP_j\) and \(P_j\). They descend to the arm root torus after individual monomial shifts, since each character lies in one root-lattice coset. The ratios \(R_j\) descend without a shift. The rank-one determinant formula gives
\[
 \det D^2P=
 \left(\prod_j P_j^{r-2-n_j}\right)K_0,\qquad
 K_0=\left(\prod_j L_j\right)
                  \left(1-h+\sum_j R_j\right).                   \tag{1}
\]
Indeed \(R_j=1+(D\log P_j)^t(D^2\log P_j)^{-1}D\log P_j\), and the log Hessian of \(P\) is block diagonal. These ratios are nonconstant by their values at and near the identity, where the log Hessian is positive definite and the log gradient has a simple zero.

### Coprimality on one arm

On a defining arm in size \(m\), let \(y_l\) be the vector letters. Then \(L_j\) is a unit and
\[
                   R_j=(\sum y_l)(\sum y_l^{-1})/m^2.
\]
Indeed the Hessian is the restriction of the diagonal matrix of the letters to the sum-zero hyperplane. Border by the sum condition to compute its determinant. For \(L_j\) use the same diagonal matrix in a basis extending that hyperplane by the all-ones direction. The root torus uses the independent ratios with the last letter.

Each normalized \(P_j\) is irreducible on its root torus. In rank one this is \(1+y\). In higher rank all two-faces of its orbit polytope are triangular. Indeed exposing in a dominant chamber gives the orbit under the vanishing simple reflections. Only the connected component containing the active node moves the weight, and its rank equals the face dimension. In a Minkowski decomposition into lattice summands every edge is assigned to just one summand since the root step is primitive. On a triangle all three edges must have the same assignment, and around each vertex the vertex figure connects incident edges by two-faces. Thus the whole polytope is indecomposable.

On a nondefining arm \(B_j\) is reduced irreducible by the project results for [A exterior powers](A_EXTERIOR_GLOBAL.md), [half-spin](SPIN_MINUSCULE_MONODROMY.md) and [exceptional minuscule](EXCEPTIONAL_MINIMAL_MONODROMY.md), descending to the root torus up to a monomial. It differs from \(P_j\). Indeed in a simple coroot direction \(P_j\) has width two and \(B_j\) has width at least four. The positive-pairing weights include two independent weights and the nonnegative-pairing ones span. See the rank checks in the verifier. Apply positive Cauchy–Binet and reflection. Also \(B_j\) does not divide \(L_j\), since the latter at an ordinary fold is nonzero precisely when the Hessian kernel pairs nontrivially with the gradient. The cited results supply such a fold on a nonconical branch.

Finally \(P_j\) does not divide \(L_j\). At a smooth zero the bordered determinant detects full rank of the logarithmic Gauss map, by restricting the Hessian to the tangent hyperplane. On a full-dimensional irreducible Laurent equation that map is generically finite. Its normals span, since a fixed log derivative annihilating the hypersurface would have polynomial divisible by its equation, hence a constant multiple by Newton containment. Comparing coefficients contradicts full dimension. If a general Gauss fiber contained a curve, take one over the algebraically closed generic residue field, with normal \(v\). On this curve \(v\cdot d\log t=0\). A pole or zero of a nonconstant coordinate on the complete normalized curve supplies a nonzero integral relation on \(v\) by residues, contrary to spanning and genericity. Monomial shifts of the equation do not affect this test. Consequently \(L_j\) and \(P_jB_j\) are coprime.

### Irreducibility of \(K_0\)

Choose a defining arm, of size \(m\ge3\) when there are three arms. Over the Laurent ring of the other arms the polynomial \(K_0\) is primitive up to units. Indeed the variable term \(R_j\) has nonconstant letter monomials with constant coefficients and any content would have to divide a spectator \(L_l\). That is impossible by the coprimality just proved and disjoint variables. Work over the field of the other arms, solving \(R_j=b\) with \(b=h-1-\sum_{l\ne j}R_l\), nonconstant.

For \(m\ge3\) scale the last letter to one and use \(y\) for another free letter. Write \(U,V\) for the sum and reciprocal sum of the remaining letters including one. Then
\[
                  V y^2+(UV+1-m^2 b)y+U=0.
\]
This equation is primitive in the remaining free letters since \(1-m^2 b\ne0\). Its discriminant has two disjoint simple zero loci at \(UV=(1\pm m\sqrt b)^2\), over the algebraic closure of the spectator field. Indeed \(UV\) is nonconstant, and both levels are generic over the constant field, so the fibers are nonempty and reduced by generic smoothness. This proves irreducibility. If \(m=2\) there is one spectator, a nondefining arm, with \(b=1-R_l\). The discriminant is \(16b(b-1)\) and has odd valuation at \(P_l\) by the coprimality statements. This finishes the proof of irreducibility.


## 3. Propagation and possible extra labels

The mixed factor \(K_0\) depends on every arm, and is distinct from each individual \(P_j\). Let \(K\) be the unique simple factor of the full determinant receiving \(K_0\) in the initial. The inactive Weyl group preserves it up to monomials, by (1). All further factors have a common maximizing vertex throughout the open dominant chamber. Indeed every such exposed polynomial of the full determinant is a further initial of (1) by the Newton lemma, and each pure arm factor has a single maximizing vertex throughout. Translate the maximizing vertex of the product \(H_*\) of all further factors to zero and normalize its coefficient to one. It is a polynomial in the simple lowering letters, and along \(x=0\) it equals
\[
             H_*(0,z)=\prod_j p_j(z)^{e_j},\qquad
             0\le e_j\le r-2-n_j,                              \tag{2}
\]
where \(p_j\) is \(P_j\) divided by its highest monomial and \(z\) denotes all inactive lowering letters.

Propagation across the active wall uses exactly (1) of [the end-ray proof](WALL_DET_END_RAYS.md). Give \(i\) cost zero and all other nodes positive costs, with two leaves tied for farthest. The coefficient along a shortest path outside \(i\) is still \(T=x+\cdots+x^d\), since \(i\) is an end of **each path diagram** even when internal in the ambient diagram. The wall initial is therefore a product of monomials, the two edge polynomials \(W,T\) of that proof to their stated powers, and one simple Laurent binomial in distinct path variables. Perturbing into the open chamber retains the binomial up to units, so it belongs to \(K\). Reflection in \(i\) fixes the binomial factor up to units by uniqueness of the non-edge factor. This proves propagation.

Thus \(H_*\) has a Weyl orbit hull with dominant vertex \(\kappa\) after centering, as in §2 of the end-ray proof. The polynomial \(t^\kappa H_*\) is Weyl invariant since it is nonzero at one. Its Dynkin labels other than the active label are determined by (2). They are exactly \(e_j\) on the neighboring nodes, zero elsewhere.

**The active label vanishes.** The [internal edge proof](WALL_DET_INTERNAL_EDGE.md) excludes both kinds of active edge roots, with no restrictions on the \(e_j\). It uses only what we have proved through this point.

## 4. Removing the neighboring labels when \(d\ge2\)

Retain the active variable \(x\) and one neighboring letter \(y\) at \(j\). In this A2 face the highest weight character is normalized to \(h_d(1,x,xy)\), with \(h_l\) the complete homogeneous function. Give all other simple roots generic positive costs, with both retained positions of cost zero. Then the initial of \(H_*\) is its A2 restriction, and it divides the determinant initial. Write \(e_l'\) for the elementary functions of the three letters \(1,x,xy\). Up to monomials that determinant initial is a product of
\[
 \begin{split}
 G&=h_d^3\det D^2\log h_d,\\
 M&=xy\,h_{d-1},\\
 N&=e'_1 h_d-h_{d+1}=e'_2 h_{d-1}-e'_3 h_{d-2}
 \end{split}                                                     \tag{3}
\]
to nonnegative powers, with \(G\) occurring once.

Indeed take three affinely independent weights of the face and one shortest-path term in each of the remaining transverse positions except the unique farthest. This exhausts equality in the Newton lemma exactly as on the active edge, using the path basis with both retained positions omitted. The squared determinant splits as the squared affine area determinant on the face times a nonzero constant (including the omitted leaf height squared). The sum on the face gives \(G\) by bordering with the height or Cauchy–Binet. Every transverse path continuing beyond \(j\) gives \(M\) by the symmetric power on that longer path.

For a path on a different arm, the retained diagram together with the path is a chain, ordered from that arm through \(i\) to \(j\). Its type A partition is a rectangle of width \(d\), of height equal to the position of \(i\) in this ordering. All letters strictly before \(i\) have content \(d\) except the first with content \(d-1\), by the deficit of one at each transverse node. Successive interlacing removes a full row at each content \(d\), leaving a two-row rectangle. Removing content \(d-1\) then leaves shape \((d,1)\). This is \(N\) on the three retained letters, with the transverse path monomial removed. Reorder the other letters as needed by symmetry. This proves (3).

At \(x=0\) the first \(x\)-terms of \(G,M,N\) are respectively proportional to \(x^2 y, xy, x(1+y)\), using \(h_d=1+x(1+y)+O(x^2)\). If \(e_j>0\), the restriction of \(H_*\) has a root at \(y=-1\) there. It must share a Laurent factor with \(N\) specializing nontrivially on that edge. Indeed near \((0,-1)\) the normalized first two polynomials are units after monomial removal.

Take the whole gcd of that restriction and \(N\). Up to units it is stable under the A2 Weyl group. Its hull is an orbit hull by the same common-vertex argument, since it divides the restriction. The degree on the \(y\) edge is one by the first \(x\)-term of \(N\). On the \(x\) edge the degree is zero since the active label has already vanished. Centering makes the gcd genuinely invariant. A scalar character under reflections is impossible since \(N\) does not vanish at one. Its highest weight is therefore the minuscule weight at \(j\), so the normalized gcd must be \(1+y+xy=e'_2/x\). But (3) precludes divisibility by \(e'_2\) when \(d\ge2\). Indeed \(h_{d-2}\) is nonzero modulo \(e'_2\), as seen from its generating series \(1/(1-e'_1 t-e'_3 t^3)\) there. One may homogenize the three letters before this test, since \(e'_2\) has no coordinate factor and on the symmetric polynomial ring divisibility by it is tested in the elementary generators. This proves \(e_j=0\).


## 5. Removing the neighboring labels at \(d=1\)

At \(d=1\) the last A2 test fails exactly because \(N=e'_2\). We use the next active layer instead. In normalized coordinates write
\[
             t^{-\lambda}\Phi=1+x p(z)+x^2 v(z)+O(x^3),
               \qquad p=\prod_j p_j .
\]
Put \(T=t^\nu\), so \(x=sT\) and \(Tp=P\). In the inactive log coordinates set
\[
 M_1=T^{-1}D^2(Tp),\quad g=T^{-1}D(Tp),\quad
 M_2=T^{-2}D^2(T^2v).
\]
After eliminating the radial entry the inactive block of \(t^{-\lambda}D^2\Phi\) is
\[
       x M_1+x^2(M_2-\gamma gg^t)+O(x^3),\qquad
              \gamma=(A-1)^2/A^2 .
\]
This is obtained in the independent radial and inactive coordinates \(s,z\), with the radial pivot tending to \(A^2\).

Fix an arm \(j\) such that \(m=r-2-n_j>0\). Work at a general smooth zero of \(p_j\), keeping the other \(p_l\)'s nonzero. Denote the other variables by the subscript \(o\), their product character by \(P_o=T_o p_o\). At this zero \(M_1\) has kernel of dimension \(m\), exactly the subspace
\[
                      K_o=\ker D_oP_o
\]
in the other directions. Here a gradient used as a covector acts by pairing. In fact the block on the other directions vanishes and the mixed term is the outer product of the two gradients. The bordered Hessian on \(j\) is invertible by the Gauss test above. The vector \(g\) pairs to zero with this kernel. In a local parameter \(p_j=x h\) the first variation restricted to the kernel thus has determinant
\[
 C(h)=\det_{K_o}\left(h\,T_o^{-1}D_o^2P_o+M_{2,oo}\right).      \tag{4}
\]
The basis of the kernel does not matter. This follows directly from the other block of \(M_1\), which is \(p_j T_o^{-1}D_o^2 P_o\). After removing \(x^{r-1}\) from the normalized full determinant, the initial at total order \(m\) in \(x,p_j\) gives this pencil times a nonzero scalar over the function field. Indeed the remaining block is invertible and the off-block Schur correction on the kernel begins at order two. The polynomial (4) has degree exactly \(m\) generically, by (1) or the direct check below.

If \(e_j>0\), the determinant factor \(H_*\) gives a monic factor of (4) of positive degree over the complex parameter field, with all its roots integral on a suitable open. Precisely, use the torus parameters on the rational chart of \(p_j=0\) solving linearly for one letter as below, with every \(p_l,\ l\ne j\), inverted. Apply order additivity as in the end-ray edge argument. The total order \(m\) agrees with the order at \(x=0\). By (2) the order of \(H_*\) must then equal \(e_j\), and its homogeneous factor has leading coefficient exactly \(\prod_{l\ne j}p_l^{e_l}\), a unit there. Computing the rest of that factor by substitution and Taylor expansion only needs the denominators of the chosen local solve. This integral-root condition does not require (4) to have constant leading coefficient.

### The finite obstruction to an integral root

For every possible arm (4) is irreducible over its **rational** parameter field, and its monic normalization has a pole on the stated open. This suffices even though the original determinant may be factored over the complex numbers. If one root is integral over the indicated complex Laurent localization, all its conjugates over the rational parameter field are too. Indeed automorphisms of the algebraic closure of the rational parameter field fixing that field extend over the transcendence basis of the complex constants by fixing that basis, then to the algebraic closure of the complex parameter field. Such extensions preserve the complex constants as a field, since these constants are precisely the elements algebraic over that chosen basis and the rationals. They preserve our localization since it is defined over the rationals. Thus every coefficient of the full monic normalization would be regular there by integral closedness, a contradiction.

Here are exact verification instructions. Run `python -B tools/check_wall_det_internal.py` from this directory with SymPy. The table WITNESS specifies two tuples modulo 101 per arm. Indices in the program start at zero. Node 5 in E6 follows from node 3 by diagram symmetry. Arms with \(m=0\) need no test, leaving twenty rows. The verifier checks coverage.

* It reconstructs \(p_j\) by the minuscule orbit. The second layer is given before monomial normalization by
  \[
        T^2 v=\operatorname{Sym}^2 P
              +\sum_{\alpha\text{ of grade two}}t^{-\operatorname{proj}\alpha}
              -\chi_{2\nu},
  \]
  where projection here is onto all inactive directions. Indeed the denominator contributes the first two terms, and the only nonidentity minimal Levi coset representative through shifted deficit grade two is \(s_i\), contributing the negative Cartan square. Use ordinary Freudenthal recursion. An optional `--ambient` pass verifies the whole layer directly by Freudenthal in the full E module.
* The first letter in arm \(j\) of degree one in \(p_j\) provides the rational chart. The checker verifies degree one, solves linearly, and tests that both the numerator and denominator of the solution are units at the supplied points. The irreducibility of \(p_j\) makes this a dense chart. Both tuples have every required unit and the indicated rank. All rational centering shifts have denominator prime to 101.
* At the first tuple the full-degree pencil is irreducible modulo 101. This proves irreducibility over the rational function field. Normalize to monic at that local ring of the rational chart over the 101-local integers. It is a localization of a polynomial ring there and hence integrally closed. Any monic factorization over its fraction field would specialize to one of the same degrees.
* At the second tuple the leading coefficient vanishes simply in an other-arm direction, and the coefficient of degree \(m-1\) is a unit. Simplicity is tested on the equivalent bordered determinant, adjoining \(T_o^{-1}D_oP_o\) and a zero corner to the full other block. On a nonzero-gradient chart its multiplier is a unit by ordinary elimination. Lift this simple zero in the one variable over the 101-adics, keeping the remaining free coordinates integral with the required residues. The next coefficient and every indicated unit stay nonzero. Thus in characteristic zero the monic coefficient has a pole there. Equivalently the pole locus on this rational open is nonempty over an extension of \(\mathbb Q\), hence over \(\overline{\mathbb Q}\). The verifier computes both specialized pencils a second way by bordering before taking a symbolic determinant.

These calculations rule out every \(e_j>0\) when \(d=1\).

## 6. Completion and lifting

All labels of \(\kappa\) vanish, so \(H_*\) is a unit and the normalized determinant is reduced irreducible on the root torus. As for the end rays, the denominator of \(\langle\omega_i,\omega_i^\vee\rangle\) equals the order modulo \(Q\) by the inverse Cartan check. The inactive root lattice therefore stays primitive on the effective torus. The first-layer initial still has the single simple mixed irreducible factor \(K_0\), and it is the only factor involving different arms. The pullback divisors form a single orbit under isogeny translations. Those translations fix every inactive root letter, hence preserve the mixed initial factor up to units. Thus every pullback factor would receive that simple initial, forcing just one. This proves the theorem.

