# The two pure \(A_2\) Levi families in \(F_4\)

Let \(G\) be the complex group of type \(F_4\), and \(K\) a Levi whose derived root system is \(A_2\). For the adjoint Springer–Cayley map and a generic central target with centralizer \(K\), the regular-source fiber is **nonempty, smooth, and pure of dimension six**. Thus both the long and short \(A_2\) families have excess zero. The previous [all-Levi \(F_4\) proof](F4_ADJOINT_FIBERS.md) put the two cases in its quadratic smoothness result, which allowed emptiness and positive excess. This calculation decides those alternatives directly.

## The full branching data

In the Euclidean description the \(F_4\) roots are \(\pm e_i\pm e_j\), \(\pm e_i\), and all \((\pm e_1\pm e_2\pm e_3\pm e_4)/2\). Use simple roots \(e_2-e_3,e_3-e_4\) for a long \(A_2\), with complementary short \(A_2\) having simple roots \(e_1,(-e_1+e_2+e_3+e_4)/2\). Their tori span the full torus up to finite isogeny. Roots in the two systems are orthogonal and cannot sum to an \(F_4\) root. The long pair is the Bourbaki pair 12. The short pair is conjugate to the Bourbaki pair 34 by the signed permutation sending \(e_1,e_2,e_3,e_4\) to \(e_4,e_1,-e_2,-e_3\). These exhaust the standard \(A_2\) subdiagrams.

As a module of long \(A_2\) times short \(A_2\), the full adjoint restriction is, after choosing which standard module to dualize,
\[
   (8,1)+(1,8)+(3,6)+(\bar 3,\bar 6).
\]
Here \(8\) is the adjoint of \(SL_3\), \(3\) its defining module and \(6=\mathrm{Sym}^2(3)\). To see the branching directly, write \(v=2\alpha\) in the displayed roots. The four Dynkin labels of \(\alpha\) are
\[
  \left((v_2-v_3)/2,(v_3-v_4)/2,\ v_1,(-v_1+v_2+v_3+v_4)/2\right).
\]
The \((8,1)\) and \((1,8)\) account for the roots in the two \(A_2\)'s and four zero weights. The other weights are the products of the three standard weights \((1,0),(-1,1),(0,-1)\) of the long system and the six pairwise sums with repetition of the three standard weights (or their negatives) of the short system, and the dual products. This exhaustive identity can also be checked by the [exact 52-weight comparison](tools/audit_f4_a2_excess.py). Thus neither a generic polynomial nor a virtual substitute enters.

In the two calculations \(x,y\) denote the internal \(SL_3\) defining and dual characters. Write \(a,b\) for the character traces of the complementary torus \(T\) in its standard and dual three-dimensional modules. On this finite torus cover,
\[
             a=z_1+z_2+z_3,\qquad b=z_1^{-1}+z_2^{-1}+z_3^{-1},
             \qquad z_1z_2z_3=1 .
\]
The map \(T\to\mathbb A^2\) given by \(a,b\) is finite, by the cubic with roots \(z_i\). We differentiate the residual value on \(T\), including at its ramification points. We use finiteness, never étaleness, when bounding a preimage under \((a,b)\).

## Long \(A_2\)

For the long derived subgroup the character is
\[
       \Phi=xy+ab-2+x(a^2-b)+y(b^2-a).
\]
The exact relative critical ideal sets \(x=-(b^2-a)\) and \(y=-(a^2-b)\). The remaining equations are the logarithmic central gradients of
\[
                      \psi=ab-2-(a^2-b)(b^2-a).
\]
There is no missing singular block. At \(1\in T\) one has \(a=b=3\), \(da=db=0\), and \(\psi_a=\psi_b=-27\). In logarithms \(z_i=\exp v_i\) with \(\sum v_i=0\), both \(a,b\) have Hessian \(\sum v_i^2\) on that plane. The logarithmic Hessian of \(\psi\) is therefore nonsingular. The central gradient from this two-dimensional graph is dominant and generically finite separable. The nonsingular witness itself need not have centralizer-exact target; dominance gives nonempty smooth zero-dimensional transverse fibers over a dense open, which intersects the exact-centralizer open.

## Short \(A_2\)

Here the quadratic block depends on the external torus. The full expression is
\[
       \Phi=xy+ab-2+a(x^2-y)+b(y^2-x),\qquad
       H=\begin{pmatrix}2a&1\\1&2b\end{pmatrix}.
\]
The relative critical scheme has equations \(2ax+y=b,\ x+2by=a\). If \(4ab\ne1\), the coefficient matrix is invertible and defines a graph over the corresponding torus open; all eliminations are identities of schemes after inverting the displayed determinant. At \(z=1\), the solution is \(x=y=3/7\). The two partial derivatives of the eliminated value in \(a,b\) are \(\Phi_a=\Phi_b=135/49\), by the critical equations. The logarithmic torus Hessian is nonsingular by the preceding \(da=db=0\) argument. This graph consequently gives a generically finite dominant central map.

On \(4ab=1\) the rank is exactly one. Consistency forces \(b=2a^2\), hence \(8a^3=1\). Only finitely many central torus points have these \(a,b\). Their compatible fibers in \(x,y\) are affine lines. This entire determinant-zero locus has support of dimension at most one, so its image does not dominate the two-dimensional central target. This accounts also for possible scheme structure on that locus: above the complement of the closure of its image the locus has no points at all. For the full central map on the graph, the closed Hessian-degenerate locus has dimension at most one, and its image may likewise be avoided. Thus all components that survive over generic targets have excess zero, and the point \(a=b=3\) serves only to prove dominance.

## Transfer and checks

On both torus covers the global gradient gives the prescribed two central coordinates up to the invertible linear Killing pairing. A dominant morphism of equal-dimensional irreducible varieties has a dense open of the target with nonempty zero-dimensional fibers; characteristic zero gives generic separability. No conclusion about degree or orbit count is used. The finite central isogeny is étale and does not change the set of dimensions. The [full quotient-to-group proof](GENERAL_CAYLEY_FIBER_CRITICAL.md) applies to each surviving parameter, including those with regular nonsemisimple representative. Each parameter has regular representatives and the relative orbit dimension is \(\dim K-\operatorname{rk}G=6\), the number of roots of \(A_2\). All regular-source components therefore have the asserted dimension.

The role of the complementary modules can be seen directly: for the long Levi the two internal characters pair with a constant invertible block, whereas for the short Levi the symmetric-square terms deform that block. Only the consistency calculation \(8a^3=1\) justifies dropping its singular part over a generic central target. These formulas concern the representation-induced trace projection of [Kostant–Michor](https://arxiv.org/abs/math/0109066); the case computation is a deduction from the actual adjoint roots and the earlier group-fiber reduction.

## Which branching coefficients decide dominance?

For comparison let \(G'=SL_5\) and take its pure \(A_2\) Levi of block sizes \((3,1,1)\). On the central cover the defining module restricts as \(zE_3\oplus u\oplus v\), where \(z^3uv=1\). Thus its adjoint character is
\[
 \Phi'=(zx+u+v)(z^{-1}y+u^{-1}+v^{-1})-1.
\]
The relative critical equations set both displayed factors equal to zero. The residual value is identically \(-1\) and its central gradient vanishes. Hence its generic centralizer-exact fiber is empty. The long \(A_2\) Levi in \(F_4\) has the same ambient rank four, derived rank two, central rank two and the identical constant relative Hessian \(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\). Its residual gradient is dominant. The difference lies in the relation between the external constant term and the product of the two linear coefficients, which the relative Hessian omits.
