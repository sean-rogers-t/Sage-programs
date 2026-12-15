# Strictly dominant highest weights of SL4

## Result and precise dependencies

Let the three Dynkin labels \(a,b,c\) be **arbitrary positive integers**. On the effective torus use \(F=D\Phi\) for the irreducible character, up to the trace normalization of [Kostant–Michor](https://arxiv.org/abs/math/0109066) and [Rogers](https://arxiv.org/abs/1701.01538). Use \(Q\subset M=Q+\mathbb Z\lambda\subset P\) and \(C=\operatorname{Hom}(P/M,\mathbb C^\times)\) as usual. The center character has exponent \(a+2b+3c\bmod 4\). Compute the effective degree \(m\) from the [isolated facet formula](ISOLATED_FACET_POLAR_FORMULA.md), including all singular base points. The following result uses the [residual determinant proof](A3_REGULAR_DETERMINANT.md). The fold separation below is independent of its irreducibility assertion.

* Unless \(a=c\) and \(b\) is odd, the effective group is \(S_m\). On the simply connected torus take \(D=C,\ p=m\).
* In that exception there are \(p=m/2\) effective pairs under \(t\mapsto z/t\) for the unique effective central minus sign. The effective group is all permutations of the pairs and all even total flips. On the simply connected torus take \(D=C\times\langle j\rangle\simeq C_2^2\), where \(j(t)=z'/t\) uses a central lift of \(z\).

In both cases the simply connected answer is
\[
             \{(d,\sigma)\in D^p\rtimes S_p:\textstyle\sum_i d_i\in B\}.
\]
Here the action is on \(p\) free \(D\)-orbits. To compute \(B\), take one generator for each wall from the facets of the weight hull. For a facet of primitive outward normal \(\nu\), put
\[
                   u_\nu=-\nu\sum_{P_0} e_{P_0}
\]
using the high-root count at its singular face zeros in the [polar formula](ISOLATED_FACET_POLAR_FORMULA.md). Without pairing take the image in \(C\) of \(u_\nu+u_{-\nu}\). With pairing take the image in \(C\subset D\) of \(u_\nu\) alone. The cocharacter quotient here is by the simply connected cocharacter lattice. No inversion total occurs. One may use just representatives of Weyl orbits. This specifies the group by finite operations on the highest weight, even where no simplified expression for a local number is used.

All answers are unchanged on forgetting the marking and on the Lie base. The proof is a project deduction. Standard inputs are highest-weight and Weyl character theory, generic separability and Puiseux specialization. The main issue here is to exclude competing critical inverses far from the vertex giving the original fold.

## The vertex problem

The vertex construction in the [multiple-of-\(\rho\) proof](RHO_MULTIPLE_MONODROMY.md) only uses the first simple-root steps, of coefficient one. We recall the argument to specify exactly which competing limits must be tested.

Write \(\lambda=\sum a_i\alpha_i,\ A_*=\sum a_i>1,\ x_i=t^{-\alpha_i},\ u=t^\lambda\). Choose a general normal \(v_0\) annihilating \(\lambda\) and put \(v=v_0+\epsilon v_1\) with \(\lambda(v_1)=1\). All \(b_i=\alpha_i(v_0)\) are nonzero since a strictly dominant A3 weight is not parallel to a root. The critical condition for \(v\cdot F=u f\) is the Hessian-kernel condition \(H v=0\), equivalently
\[
             x_i\partial_{x_i} f=a_i f,\qquad
             f=\epsilon-\sum b_i x_i+O((x,\epsilon)^2).
\]
There is a unique analytic small solution in the \(x_i\), with \(x_i\sim a_i\epsilon/((A_*-1)b_i)\), by the invertible linearization. Each monomial lift yields an ordinary fold. The log Hessian of the unit part \(1+\sum x_i+\cdots\), meaning the Hessian of its logarithm, is \(\operatorname{diag}(x_i)+O(x^2)\), invertible here. Passing to \(H/\Phi\) adds a rank-one matrix, hence drops rank by at most one. Also
\[
      D_v^3\Phi/u=-\frac{\epsilon}{A_*-1}\sum_i a_i b_i^2+O(\epsilon^2)
\]
is nonzero for general \(v_0\). Thus the kernel is simple and transverse. The branch is nonconical since \(v\cdot F\ne0\). Varying \(v\) fills a dense open in projective normal space locally, so this family is dense on its critical component. In particular it furnishes true generic meridians once all competitors have been excluded.

The target has leading direction \(\lambda\), pole order \(A_*\), and \(v\cdot F\) has order \(1-A_*\). Over a general value of this branch any other critical inverse has the same kernel by symmetry and separability. Conical escape is impossible at its general point by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Along the displayed degeneration such a competing inverse may nevertheless escape. Move its valuation into a chamber and denote the orders of the corresponding \(x_i\) by \(w_i\ge0\). The maximal weight height \(H_*=\sum a_i w_i\) satisfies \(H_*\ge A_*\). If equality holds then the competitor's \(f\) has order one. Since \(f\) is polynomial in the chamber variables, the critical equations imply \(w_i\le1\), hence all equal one. This can only be the original vertex or its opposite by the leading target direction. The original has exactly one compatible monomial lift, as the lifts multiply \(F\) by distinct scalars. The opposite is possible precisely in the paired case. Indeed the opposite vertex belongs to this orbit only under self-duality. Invert back then, using that \(F\) changes sign and the kernel is unchanged. Negating the scaling is possible exactly when the central character has even order. This gives the stated mate.

If \(H_*>A_*\), the leading face gradient vanishes. A supporting normal of nonzero height gives vanishing of the face character too. Thus the limit must be one of the finitely many singular zeros of open facet characters. We now rule out **all** these limits.

## Nodes

A singularity with nonsingular two-variable face Hessian is impossible. After removal of the radial monomial the limiting ambient logarithmic Hessian has exactly that angular block and zero radial row and column, since the value and all first angular derivatives vanish. Its kernel line cannot contain general \(v_0\in\lambda^\perp\). There are only finitely many possible lines. This argument applies to the middle-node facets, whose characters are products of two simple strings, and to all nodes on either end facet.

## The complete list on an A2 face

On the end facet introduce three angular variables \(z_1,z_2,z_3\) up to common scaling, taking local lifts as needed. Write \(A=a+1,B=b+1,E=c+1,\ M'=B+E,\ g=\gcd(B,E)\). The face alternant has columns \(z^{M'},z^E,1\), divided by the Vandermonde, up to a monomial. Reverse the labels for the other end. Factor the quotient as
\[
     \prod_{i<j}\frac{z_i^g-z_j^g}{z_i-z_j}
     \ \cdot\ \Psi(z_1^g,z_2^g,z_3^g).
\]
The reduced-frequency A2 character \(\Psi\) has smooth zero set by the [coprime alternant argument](FACE_NONDEGENERACY_CLASSIFICATION.md). The first factors are reduced unions of translated root hyperplanes. A single such factor meets the last zero set transversely. Indeed on identifying two powered parameters the confluent alternant tests the tangent at the repeated point of the parametrized curve \((t^{E/g},t^{M'/g})\) against the third point. At a zero, varying the latter parameter gives nonzero derivative since a trinomial of these coprime frequencies cannot have two distinct double roots in the torus. When all powered parameters coincide the reduced character is a nonzero multiple of its dimension. Two or more root factors can vanish only there. Exactly two give a node, three give an ordinary triple at distinct \(z_i\). This proves the list, including points on reflection subtori.

## Triple points

Use centered angular logarithms \(Z_i\) with \(\sum Z_i=0\) at one such point, with phases \(\xi_i\) after common scaling so \(\xi_i^g=1\). Write \(P(Z)=\prod_{i<j}(Z_i-Z_j)\). It is a nonzero harmonic cubic in the real Euclidean two-plane. In orthonormal coordinates it is a scalar times \(X^3-3XY^2\) after rotation. In particular its Hessian pencil evaluated on a nonzero complex vector can have a kernel only on two isotropic directions, and that kernel is itself isotropic. Equivalently, contraction of the cubic tensor with any real nonzero angular vector gives an invertible matrix. General \(v_0\) has nonisotropic angular projection at each of these finitely many limits. This follows already by choosing general real \(v_0\) in its plane.

For the full character remove the radial monomial and use a radial root coordinate \(s\) comparing a tail entry with the isolated large entry. Unit angular changes of the radial parameter can be chosen monomial locally, so use a fixed log-linear frame. Expansion of the four-by-four Weyl numerator along the isolated row gives, up to a nonvanishing analytic unit, the indicated face alternant and three more alternants at orders
\[
                         A,\quad A+B,\quad A+B+E .
\]
They arise by omitting successively one exponent among \(A+B+E,B+E,E,0\). All four alternants have zero constant term at the triple, since at least two of the columns left there are constant vectors. If the three phases \(\xi_i^A\) agree, each alternant has a Vandermonde factor in the local logarithms, and the first has leading nonzero cubic \(P\). Thus the full scaled character is \(P\) times a unit. Otherwise the term of order \(A\) has nonzero linear part proportional to
\[
               \ell(Z)=\det\big((\xi_i^A)_i,(Z_i)_i,\mathbf 1\big).
\]
When two of those phases agree its direction is a root. When all three differ it is not projectively real, since three distinct points of a circle are not collinear. Neither can be the regular real direction \(\lambda\) in the full target. This description is unaffected by multiplying by the angular units or by the nonzero radial monomial, because the constant term in the angular displacement vanishes identically.

Let \(p\) be the smallest positive order among angular displacements along the competing arc, with \(p=\infty\) if they vanish identically. When \(\ell\) occurs and \(p\ge A\operatorname{ord}s\), the scaled full gradient has precisely direction \(\ell\) to leading order, impossible. Otherwise \(p<A\operatorname{ord}s\), or the character is \(P\) times a unit. In the latter case identical zero displacements would give zero target, so take \(p<\infty\). In both situations the leading order-\(p\) part of the scaled full Hessian has only the angular block, the Hessian of \(P\) evaluated on the nonzero leading displacement, times a nonzero constant. Terms involving derivatives of the radial monomial are of higher order. This matrix cannot kill \(v_0\), by the cubic tensor test above. This excludes every competing singular-face limit.

## Monodromy and transfer

By the [determinant proof](A3_REGULAR_DETERMINANT.md) all other critical factors are binomial components on which the character vanishes. The gradient there is confined to a root line, hence they are contracted. The residual factor is reduced irreducible on the actual torus. Thus the general branch has just the fold orbit found above. The [conical inertia theorem](CONICAL_INERTIA_THEOREM.md) now gives all permutations of the deck orbits and all shifts of trivial total. There are more than two deck orbits. For instance the local angular equations for \([F]=[\lambda]\) give \(x_i=a_i t+O(t^2)\) along a smooth curve, as in the vertex lower bound in the [product proof](RHO_MULTIPLE_MONODROMY.md). The effective degree is at least \([M:Q]A_*\), with \(A_*\ge5\). The polar formula supplies the remaining totals, proving the displayed answer.

No reflection wall is a possible escape hyperplane. All normals are fundamental coweight directions, whereas a coroot of A3 has three distinct coordinate levels. On a half-return at a general reflection wall, follow an orbit of deck blocks. A nonidentity accumulation with inversion would require an interior point fixed by a translated inversion or its composition with that reflection. These fixed sets have dimension at most one. A nontrivial translation alone would have to agree with the effect of that reflection, hence belong to the intersection of its coroot torus with the center, trivial because evaluation of \(Q\) on the coroot is surjective. This proves no extra total, even if the reflection wall has ramification. Central transformations commute with Weyl return. The Lie-base comparison is the usual regular semisimple pullback.

This theorem concerns strictly positive labels. Singular dominant weights require a different vertex argument.
