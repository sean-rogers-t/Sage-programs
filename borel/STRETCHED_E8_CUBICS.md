# More \(E_8\) stretches by local cubic terms on \(E_7\) faces

## Statement

The [stretched exceptional theorem](STRETCHED_EXCEPTIONAL_SEPARATION.md) holds also at nodes **4 and 6** of \(E_8\), for every \(m\ge2\). We prove the necessary separation here. The same proof excludes the whole \(E_7\) face at node 2. The latter is only one of the proper faces for that mark.

For nodes 4 and 6 all other proper faces were covered by the subdiagram tests in the linked note. In particular they do not mark a \(D_7\) spin node or the exceptional fourth **column** in \(D_7\), which corresponds to node 5 of \(E_8\). They give only ordinary-node column inputs or the already treated \(D_5\) case. The theorem concerns the rank-eight logarithmic gradient of the **stretched** irreducible. The unstretched exceptional characters enter as faces by the Weyl product. The arguments and calculations below are project deductions.

## A stronger rank test when the target has a radial projection

Use the frame and limiting equations of the [face Hessian argument](STRETCHED_HESSIAN_SEPARATION.md). Suppose \(\lambda\) does not belong to the active face span \(V\). On a \(d\)-dimensional stratum of singular zeros in the active torus it is enough to have
\[
                          \operatorname{rank} H>d
\]
for the full face Hessian, allowing it to vary arbitrarily.

Indeed \(H v_0=0\) is then impossible for general \(v_0\in\lambda^\perp\), since its projection onto \(V\) is general. In the remaining equation (4) there, \(b\ne0\), even without finite projective Hessians. The deepest span \(E\) is in \(V\), since all its root components have nonzero \(H\)-scalar. Projection onto \(V^\perp\) forces \(L^t v_0=0\). Thus on every nonorthogonality component \(i\),
\[
           h_i y_i+L_i=b\lambda_i,\qquad
                      (h_i I+L'_i)v_{0,i}=0.
\]
Scale that individual component so \(h_i=1\), absorbing the square root into \(y_i\) and rescaling \(b\) there. The finite exceptional set lemma for the **first matrix** of the [arrangement proof](STRETCHED_COLUMN_NODES.md) now leaves only finitely many normalized possibilities, regardless of the original variation of \(H\). Generality forces the whole matrix to vanish. Applying it to \(y_i\) before rescaling gives \(h_i y_i=L_i\), hence \(L=b\lambda_E/2\). But \(\lambda_E\ne0\), and this contradicts \(L^t v_0=0\) since the projection onto \(E\) is general.

## A derivative test for rank at least two

Use \(G,J_i,I_i\) from the [fundamental Gram argument](STRETCHED_EXCEPTIONAL_SEPARATION.md). At a singular zero where \(J_i\) is **not nilpotent**, \(H\) has rank at least two.

To verify this, if \(H\) has rank one its image is a line on which every stabilizing root reflection acts. None can act by minus one, since the line would then be a real root line and the weighted trace identity in the Hessian proof would fail. Therefore all such roots are orthogonal to the line, and the positive matrix in that trace identity acts there as the identity. Hence \(\operatorname{tr} H=0\) and \(H\) is nilpotent also in rank one.

A nilpotent linearization of the gradient vector field upstairs gives a nilpotent linearization downstairs. Indeed on the first jet quotient downstairs use the averaging and finite-module argument of the Gram proof to pass through a sufficiently high finite jet at the orbit upstairs. A derivation vanishing at the orbit preserves the order filtration, and on each homogeneous piece acts through the linearization by the Leibniz rule. A nilpotent linearization acts nilpotently there in every fixed degree, by triangularization. Thus the derivation is nilpotent on that entire finite jet and likewise on the resulting downstairs jet. This proves the test.

## Rational certificates for the remaining points

On the \(E_7\) facet the radial direction is the root \(\omega_8\), so the regular weight \(\lambda\) is outside its span as needed. The [exceptional Gram calculation](STRETCHED_EXCEPTIONAL_SEPARATION.md) gives singular quotient dimension one for each \(i=2,4,6\). In each case add \(\operatorname{tr} J_i,\operatorname{tr}(J_i^2)\) to \(I_i\). The resulting ideal has dimension zero. Thus the preceding rank test deals with the whole complement. At points of the finite set where \(J_i G\ne0\), the Hessian is nonzero, so the finite Hessian argument suffices.

The following table describes **all** points left after adjoining every entry of \(J_i G\). In the table \(t=\exp(2\pi i\,\omega_j^\vee/d)\) is a representative. Take all its Galois and central translates up to Weyl. The third column is the rational quotient algebra length, equal to the count of distinct such points. Stabilizing root systems are given at the representative.

| \(i\) | \((j,d)\) | length | stabilizing roots | first inward coefficient there |
|---|---|---:|---|---|
| 2 | \((2,2)\) | 1 | \(A_7\) | \(-15\) |
| 4 | \((4,5)\) | 4 | \(A_2+A_1+A_3\) | \(4\) |
| 6 | \((3,3)\) | 2 | \(A_2+A_5\) | \(12\) |

The inward coefficient, in the powered radial coordinate \(u\), is computed from
\(X_i X_7-\chi_{\omega_i+\omega_7}\)
on \(E_7\), by exactly the shifted-layer argument in the [node-seven proof](STRETCHED_E8_SEVEN.md). All displayed nonvanishings are preserved under the indicated translates since all terms have the same central character.

At each point the angular Hessian vanishes. The leading angular term \(C\) is cubic. Write each \(A_{s-1}\) block as a trace-zero space of size \(s\), with its differences as roots. At \(i=2,6\), \(C\) is the sum of nonzero multiples of \(\sum x_a^3/3\) in the separate blocks. At \(i=4\) there is also a one-dimensional orthogonal complement with coordinate \(z\). Here
\[
          C=\sum_B c_B\sum_{a\in B}x_a^3/3+
                         z\sum_B d_B\|x_B\|^2+f z^3 .
\]
The norm square in this formula is bilinear. All \(d_B,f\) are nonzero, and \(c_B\ne0\) except for the size-two block where that polynomial vanishes.

Here is an exact certificate procedure, provided as code below. Generate \(G\) by the earlier Gram algorithm and compute the above ideal dimensions and lengths by rational Gröbner reduction. Evaluate all seven characters at the specified torus points by their weight lists, then take Galois conjugates and central translates. Test the equations and count distinct tuples to exhaust the lengths. For the angular jets sum
\[
               \sum_\mu m_\mu\,t^\mu
                       \prod_{a=1}^l \mu(v_a)
\]
with \(l=1,2,3\). Stabilizing difference systems use these ordered lists of simple roots, writing zero for the negative highest root.
\[
 \begin{array}{c|c}
 2&(0,1,3,4,5,6,7)\\
 4&(1,3),\ (2),\ (5,6,7)\\
 6&(0,1),\ (2,4,5,6,7).
 \end{array}
\]
Enumerating the roots with value one gives exactly these systems. Invariance under the resulting block permutations implies the displayed invariant-polynomial forms. The checks take a repeated root direction for quadratic vanishing, a repeated root and a neighboring one for each nonzero internal cubic, and in the middle case also the central line \(2\omega_4^\vee\) for its vanishing lower jets and its nonzero pure and mixed cubics. This supplies the jet claims without assuming any generic coefficients.

## Cubic exclusion

Use equations (1)–(2) in the [cubic face proof](STRETCHED_CUBIC_SEPARATION.md). In particular \(F/\Phi=g\) tends to a nonzero real multiple of regular \(\lambda\), whose normal \(v_0\) projects generally to the **whole** angular space. Write \(v_*\) for that projection. Invariant real metrics, common changes of scale and the powering are absorbed into the coefficients. All angular displacements collectively are \(x\) (including \(z\) when present), of size \(h\). We have
\[
 \begin{aligned}
 R&=a u+C(x)+O(h^4+|u|h+|u|^2),\qquad a\ne0,\\
 U'_{\rm ang,ang}&=\nabla^2 C(x)+O(h^2+|u|),\qquad
 U'_{\rm ang,rad}=O(|u|).
 \end{aligned}
\]
The matrix \(\nabla^2 C(v_*)\) is generically invertible. At node 4 take just the central direction, giving an invertible diagonal block matrix. In the pure cubic cases each block contributes a diagonal form on the trace-zero space at a generic trace-zero vector. A kernel would require the sum of its reciprocal entries to vanish. All pure blocks here have size at least three.

If no string vanishes, project \(U=R(g-T)\) on a stabilizing root direction, where \(T=D\log B\) as before. The first derivatives of the radial corrections there are \(O(|u| h)\) by reflection symmetry. The right-hand coefficient has nonzero real part by regularity and compactness of the limiting point, as in the node-seven proof. Thus \(|R|=O(h^2+|u|h)\) and \(u=O(h^2)\). Equation (2) in that argument, divided by \(h\) in angular rows, gives
\(\nabla^2 C(X) v_*=0\)
for \(X=\lim x/h\ne0\). This is impossible since by cubic symmetry it means \(\nabla^2 C(v_*)X=0\).

With deepest strings at scale \(\delta\lesssim h\), the reflection derivative bound as in the node-seven proof gives
\[
          |R|=O((h+|u|)\delta^2),\qquad u=O(h^3).
\]
If \(R=o(h\delta^2)\), again \(U=o(h\delta)\) and the same invertible cubic contraction excludes the normal. In the comparable case \(|R|\asymp h\delta^2\) with \(\delta=o(h)\), use exactly the tighter-wall proof there. The nonzero limits \(X\) lie on all deepest root walls. Thus \(\nabla^2 C(X)\) preserves their lines, reflection integration gives the scalar-component equation \(H_E y+L=0\), and projection and pairing give \(L^t v_*=0\), followed by the same invertibility contradiction. All derivative error terms still vanish after division by \(h\), as required for that argument.

It remains that \(\delta\asymp h,\ R\asymp h^3\) in size. All vanishing strings are then deepest. In each stabilizing system they form a complete multipartite graph, possibly empty. Use scale \(R^{1/3}\) and write \(X\) for the rescaled limit of the angular variables. Exactly as for equation (1) of the node-seven proof we get
\[
        \nabla C(X)+L=0,\qquad
        M v_*=0,\qquad
        M=\nabla^2 C(X)+L'-LL^t ,
\]
where \(L\) is the log gradient of the product of all edge differences. If there are \(p>0\) edges, \(M X=-(p+3)L\ne0\).

### Pure blocks

In every block carrying an edge the stationary solutions are finite by the [complete multipartite lemma](STRETCHED_E8_SEVEN.md), rescaling by a cube root of its cubic coefficient. The equations in such blocks for \(M v_*=0\) depend only on those finitely many choices, regardless of any edge-free blocks. Their matrix on the participating blocks is nonzero by the same computation on \(X\). This is a proper condition on \(v_*\).

### One extra central variable

Here \(M\) has rank at least two at every solution. Indeed its central row is nonzero since the Hessian at a central vector is invertible and \(X\ne0\). If \(M\) had rank one, symmetry and \(M X=-(p+3)L\) would make it proportional to \(LL^t\), with zero central row.

It suffices to prove the stationary locus has dimension at most one, since even its union of kernels will then be proper. Fix the central value \(z\ne0\). A block of size two gives only finitely many solutions, directly from its nonzero linear derivative in the angular variable and the possible reciprocal. Each larger block satisfies, after scaling,
\[
       X_i^2+\kappa X_i-\operatorname{mean}(X_j^2)
                 +\sum_{j\sim i}\frac1{X_i-X_j}=0,
 \qquad \sum X_i=0,\qquad \kappa\ne0 .
\]
The proof of finiteness by escape in the multipartite lemma works also with the linear term, even without edges. Indeed bounded collisions are still excluded. Divergence still requires two opposite groups of equal size by the highest square. Write \(X_i=\sigma_i a+Z_i\) with separate zero displacement sums as there. Sum the equations on one entire sign. This gives
\[
 O(|\kappa|\,|a|)\ \text{with nonzero leading coefficient}
      \ =\ O\!\left(\max |Z_i|^2+1/|a|\right),
\]
since the linear term in the squares cancels and cross reciprocals are small. In particular \(d=\max |Z_i|\) must diverge. Now group by sign and equal limiting \(Z_i/d\) and divide by \(ad\) as there. Even the new linear terms vanish after division, so all these limits are zero, a contradiction.

At \(z=0\) the size-two block must be edge-free. Its variable is then unrestricted until we impose the central derivative. The larger blocks carrying edges have finite solutions by the original lemma. A larger edge-free block can have a nonzero stationary vector only at even size, on finitely many lines with balanced opposite entries by equality of squares. Among sizes three and four this allows at most one further parameter. The central derivative imposes a nonzero square coefficient on the size-two variable, so this entire fiber has dimension at most one. This finishes the stationary argument and the proof.

## Reproduction

~~~sh
PYTHONPATH=src:tools sage -python tools/check_stretched_e8_cubics.py
~~~

Run here with assertions enabled. This rebuilds the Gram data in characteristic zero and performs the certificate checks. In the cubic argument the nonzero first inward term, full-rank derivative of the generic cubic contraction and the particular block structures all matter. No claim for arbitrary higher-order face singularities follows from Hessian vanishing itself.
