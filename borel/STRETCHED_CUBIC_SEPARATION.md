# A cubic face test for the stretched Springer–Cayley branch

## Statement

Use the [stretched vertex setup](STRETCHED_VERTEX_SEPARATION.md) and the decomposition \(\Phi=BR\) of the [face Hessian argument](STRETCHED_HESSIAN_SEPARATION.md). In a competitor of strictly greater height, suppose the limiting powered face is one of the following.

* The \(B_3\) spin character at three negative pins.
* A \(D_6\) half-spin character at three pins of each sign.

A pin is a powered vector coordinate equal to \(+1\) or \(-1\). Allow ordinary or dual stretch as appropriate. Suppose for now that this active face has codimension one, and that its radial direction pairs nontrivially with the limiting regular target direction \(\lambda\) in the competing frame.

**Claim.** These points cannot supply a second critical inverse over the general vertex branch. In particular this handles the vanishing face Hessians on the relevant proper faces in \(F_4,E_7\). We will prove the claim for all stretches at once. The proof uses a fixed small polynomial calculation in three variables with one parameter, specified below. It is a project deduction.

## The limiting equations at triple pins

Take general normal arcs as in the vertex proof. We use \(D_v F=0\) for the prescribed normal \(v\) tending to general \(v_0\in\lambda^\perp\). Its angular projection onto the entire face span is general because the radial direction does not kill \(\lambda\).

First,
\[
                   g=F/\Phi\longrightarrow c\lambda
                 \quad\text{with } c\ne0\text{ real}.                 \tag{1}
\]
Indeed along the Puiseux arc, logarithmic differentiation in its parameter pairs \(F=D\Phi\) with the log velocity of the source. The latter tends to the signed growth vector, a nonzero real multiple of the radial direction. By nonorthogonality the result retains the leading pole. Therefore \(\Phi\) itself has exactly that pole order and division gives (1). The constant is a ratio of that signed order to the pairing with \(\lambda\), so has only countably many possibilities. Equivalently take a generic algebraic family of competitors, whose orders are fixed generically. We may avoid countably many proper closed conditions on \(v_0\), since domination of the branch would give competitors on a Zariski open set.

Write
\[
 U=D R,\qquad T=D\log B,\qquad
 Y=U+R T=R g,\qquad
       U'v+U T^t v+T Y^t v+R T'v=0 .                              \tag{2}
\]
All derivatives are in orthogonal vector log coordinates with one extra radial coordinate, using the same scale within all pin blocks. Normalize \(R\) by a radial monomial only. There is one triple block in B, and two separate triple blocks in D. At a negative B pin the short root has value \(-1\). At opposite D pins a root joining them has value \(-1\). Thus **every** vanishing string has direction
\(e_i\pm e_j\)
within one triple. This also holds in a dual stretch because it is the powered root value in the input system that must equal one. No string can vanish identically on the competitor. Its zero would force the entire target onto a root line.

Use angular log displacements \(x=(x_1,x_2,x_3)\to0\) in a triple. Every coefficient of \(R\), viewed as a radial series, is invariant under the even signed permutations \(W(D_3)\) of this block about its center. Indeed those root reflections fix the powered point also on the simply connected torus, and preserve the radial direction. Thus with coefficients analytic in all other parameters,
\[
       R=c_0+\frac{a}{2}\sum x_i^2+b\,C(x)+O(\|x\|^4),
                      \qquad C(x)=x_1x_2x_3 .                       \tag{3}
\]
We have \(a\to0,\ b\to b_*\ne0\) in each block. In B the spin product has three simple coordinate zeros. In D the two half-spin product terms are proportional to the product of the plus factors and the product of the minus factors. Each has its three zeros in just one block.

Each angular log derivative of \(B\) has a purely imaginary limit if no string vanishes. Indeed all finite torus positions here have modulus one. Write the stretch factor by the symmetric Weyl product, pairing opposite roots. Nonvanishing finite factors are centered strings with imaginary logarithmic derivative there, since on the compact torus each has real values up to a constant phase. Each growing string contributes its leading exponent. The sum of these exponents is invariant under the face Weyl group by permutation of the positively growing roots with preservation of lengths. It is radial. Additional normalizing monomials are radial too. These limiting angular derivatives have finitely many choices, including the possible power lifts.

For each block put \(h=\max(|a|,\|x\|)\). When \(h\ne0\), normalize limits as
\[
 \kappa=\lim a/(b_* h),\qquad X=\lim x/h,\qquad
 P=\kappa X+\nabla C(X),\qquad B_0=\kappa I+\nabla^2 C(X).
\]
Taking a positive Puiseux parameter gives such limits and \((\kappa,X)\ne0\). In the block \(U/(b_*h^2)\to P,\ U'/(b_*h)\to B_0\). In the latter statement include all other columns by extending \(B_0\) by zero there. Indeed radial log derivatives of \(a\) tend to zero. So do the derivatives of \(a\) in another block by that block's own even signed symmetry. All projected derivatives used here retain these estimates if the displacement in the block is varied by \(o(h)\).

## No vanishing strings

In this case \(T,T'\) are bounded. By (1) the block of \(U/R\) tends to a fixed nonzero vector \(d\), up to the choices just discussed. Its real part is nonzero by regularity of \(\lambda\), since it pairs nontrivially with each root. Thus \(h\ne0\), \(R=O(h^2)\), and (2) gives
\[
                 P\in\mathbb C d,\qquad B_0 v_{0,\rm block}=0.
\]
This is impossible for a general projected normal. Indeed in the projective variables \([\kappa:X]\), the determinant
\(\kappa^3-\kappa\sum X_i^2+2X_1X_2X_3\)
is an irreducible cubic over \(\mathbb C\). A linear factor besides \(\kappa\) would restrict at \(\kappa=0\) to a coordinate, and substitution excludes it. The nontrivial quadratic constraint from \(P\) therefore leaves dimension at most one. At rank two the projective kernel is just one point, while the rank-one locus of \(B_0\) itself is finite by the two-by-two minors (all diagonal entries agree). Rank zero is impossible. These kernels cannot fill the projective plane.

## Vanishing strings, with all possible ties retained

Take the deepest set of strings on the entire arc, with scale \(\delta\to0\), real positive. Use the arrangement notation
\[
 \delta T\to L=\sum_\gamma\frac{\gamma}{\gamma(y)},\qquad
 \delta^2 T'\to L'=-\sum_\gamma\frac{\gamma\gamma^t}{\gamma(y)^2}.
\]
The denominators are the leading centered log equations at that scale. The sums run over all deepest roots. On each participating block the corresponding \(L_j\) is nonzero since its pairing with \(y_j\) counts the roots there. Here subscripts \(j\) label entire participating blocks.

For such a block \(h\gtrsim\delta\). We claim
\[
                             |R|=O(h\delta^2).                      \tag{4}
\]
Indeed along a deepest root direction the relevant component of \(U\) is \(O(h\delta)\). The corresponding derivative vanishes on the centered wall by reflection, and one integrates a transverse second derivative of size \(O(h)\) by (3). Now project \(U=R(g-T)\) onto the span of this block's deepest roots and use (1) and the nonzero limit of \(\delta T\) there.

If \(R=o(h\delta^2)\) for any participating block, \(U=o(h\delta)\) globally and (2) gives \(P=0,\ B_0 v_{0,\rm block}=0\). But \(P=0\) gives only finitely many projective \([\kappa:X]\). Either \(X=0\), or \(\kappa=0\) and \(X\) is on an axis, or all absolute signed coordinates agree up to signs by the product equations. Again \(B_0\ne0\), impossible for a general block projection.

Consequently all participating blocks have comparable \(h\), since \(|R|\asymp h\delta^2\) for each. There are just two cases.

### Tighter walls, \(\delta=o(h)\)

In each participating block \(P=0\) by (2) and (4), so \(B_0\) has finitely many possibilities up to scale. Within a block let \(E_j\) be the span of its deepest roots. As the limiting \(X\) lies on all those walls, \(B_0\) preserves \(E_j\) and is scalar on each nonorthogonality component, by reflection symmetry of (3).

Put \(H_j=\lim h\delta^2 b_* B_0/R\), restricted to \(E_j\). The reflection estimate used for (4) gives more precisely \(U_{E_j}=(h b_*\delta) B_0 y_j+o(h\delta)\), taking \(y_j\) projected onto \(E_j\). This follows by integrating as above since displacement by \(O(\delta)\) is now \(o(h)\). Hence
\[
                H_j y_j+L_j=0.
\]
Each scalar of \(H_j\) is nonzero by the root counts. Project (2) on \(E_j\) and divide by \(R/\delta^2\). For \(V_j=v_{0,E_j}\), \(T_0=L^t v_0\), we obtain
\[
                  (H_j+L'_j)V_j=L_j T_0 .
\]
Pair with \(y_j\) and sum over \(j\). Since \(L'_j y_j=-L_j\), this gives \(-2 T_0=p T_0\) with \(p>0\) the total number of deepest roots. Thus \(T_0=0\). But \(H_j+L'_j\) is invertible by the zero-right-hand-side arrangement lemma in [the node proof](STRETCHED_COLUMN_NODES.md), impossible for general \(V_j\).

### Comparable walls, \(\delta\asymp h\)

In each participating block every vanishing string is now deepest. Choose a common cube root \(r=R^{1/3}\) along the arc and a fixed cube root of each limiting coefficient \(b_{*,j}\). Use scale \(s_j=r/b_{*,j}^{1/3}\) in place of \(h\) in the definitions of \(X,\kappa,P,B_0\) in block \(j\). Put
\[
 \mathcal P(X)=\prod_{\gamma\ {\rm in\ this\ block}}\gamma(X),
 \qquad l=\nabla\log\mathcal P,\qquad l'=\nabla^2\log\mathcal P,
 \qquad A=B_0+l'.
\]
All denominators are nonzero. In block \(j\), equations (1)–(2) give
\[
       P+l=0,\qquad
       A v_j=l\, b_{*,j}^{-1/3}\sum_i b_{*,i}^{1/3} l_i^t v_i,      \tag{5}
\]
where \(v_i\) now refers to the entire corresponding projection of \(v_0\). To verify this divide the block of \(U+RT=Y\) by \(b_{*,j}s_j^2\) and the kernel equation by \(b_{*,j}s_j\). The \(T Y^t v\) term disappears since \(Y=O(R)\). The cross term uses all participating blocks, including ties.

We need the following exact bounds in the four affine variables \(X,\kappa\) on the open set \(\mathcal P\ne0\), for each nonempty subset of the six positive \(D_3\) root lines.

* \(P+l=0\) has dimension at most one.
* There the locus where \(A\) followed by projection modulo \(l\) has rank at most one has dimension at most zero.
* There is no point of \(P+l=0\) with \(A-l l^t=0\).

For clarity, the following rational Gröbner calculation proves all three finite tests. Write \(D=\nabla\mathcal P,\ H=\nabla^2\mathcal P\). Use the ideal
\[
 I=(\mathcal P P+D,\ q\mathcal P-1)
                  \subset\mathbb Q[X_1,X_2,X_3,\kappa,q].
\]
Modulo \(I\), the matrix of \(\mathcal P A\) is
\(J=\mathcal P B_0+H+D P^t\).
For the second test add all two-by-two minors of the matrix with rows \(D_i J_{j,*}-D_j J_{i,*}\) for \(i<j\). For the last add instead every entry of \(J+D P^t\). The three ideal dimensions meet the respective bounds \(1,0,-1\) in all ten signed symmetry orbits. Run the script below to reproduce the entire calculation over \(\mathbb Q\). These dimensions persist over \(\mathbb C\). Signed permutations preserve the tests. If they change the sign of \(C\), also negate \(X\) after applying the permutation, giving a signed permutation preserving \(C\) and the same root lines as the intended transformation. Only lines matter to the logarithmic derivatives.

Apply projection modulo \(l\) to (5). When the projected rank is at least two, the allowed projective \(v_j\) form at most a curve as \((X,\kappa)\) vary. When rank is one they lie in a finite union of proper subspaces. Hence for general \(v_j\) there are only finitely many remaining block data, all at projected rank zero. A single participating block is now impossible by the third test. With two participating blocks the cross term in (5) has nonzero off-block coefficient, since \(l_i\ne0\) by Euler and both cubic coefficients are nonzero. These coefficients have only finitely many choices at the pinned centers, with the normalization chosen above. This contradicts generality of the joint projection of \(v_0\).

This completes the claimed exclusion.

## Reproduction and scope

~~~sh
sage -python tools/check_stretched_cubic.py
~~~

Run with assertions enabled. The tests passed, including a second comparison using the original denominators and a direct single-block rank-one bound. The proof uses codimension one only via generality of the projected normal and the nonzero real leading ratio (1). It also uses the specified angular blocks, their symmetry, the compact limiting positions and the complete list of possible root lines. Vanishing Hessian alone does not imply this cubic model.
