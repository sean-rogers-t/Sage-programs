# Separating vertex folds by a scaled character and a root arrangement

## Scope

Let \(G\) be simple, complex, simply connected of rank at least three. Write \(\rho\) for its Weyl vector, \(P\) for the weight lattice, \(Q\) for the root lattice. Work with the [Springer–Cayley torus formula](https://arxiv.org/abs/1701.01538) up to the common trace scalar, so \(F=D\Phi\) for an irreducible character \(\Phi\), with \(D\) the logarithmic gradient. Use the effective lattice \(Q+\mathbb Z\lambda\) for highest weight \(\lambda\). Write \(q\) for the order of \(\lambda\) in \(P/Q\).

**Theorem.** Fix \(m\ge2\). Start with a dominant weight \(\nu\) such that every proper exposed face of \(\chi_\nu\) has smooth zero set on its torus. Allow \(\nu=0\), in which case the factor is constant. Put
\[
                \lambda=(m-1)\rho+m\nu.
\]
Then the vertex critical component for \(\lambda\) gives an ordinary nonconical branch with the following property. Over a general point of this branch the **whole** effective critical fiber consists of one fold, except that there are two folds when \(\lambda\) is self-dual and \(q\) is even. In that exception the mate is \(z/t\), where \(z\) is the effective central element acting by minus one. On the simply connected torus restore the translation kernel. Thus inertia at this branch is a single transposition on the relevant effective blocks.

There is also a dual version for two root lengths. Write \(l\) for the long to short squared length ratio. Use \(\nu\) on the **dual** root system with the same face hypothesis and take Dynkin labels
\[
    \lambda_i=m_i(\nu_i+1)-1,\qquad
    m_i=m\text{ at long roots},\qquad m_i=lm\text{ at short roots}.
\]
The same conclusion holds.

This is a project deduction. It allows singular faces of the resulting \(\lambda\) and compares with all competing critical inverses, regardless of which component they occupy. The theorem proves separation at the vertex branch. To conclude global monodromy by the [conical argument](CONICAL_INERTIA_THEOREM.md) one also needs control of other divisorial branches. In particular irreducibility after contracted factors is a separate determinant problem.

Examples include arbitrary \(m\) and \(\nu=d\omega_1\) in classical vector coordinates, \(d\ge1\), and any \(\nu=\omega_j\) in A. Dual weights in type A work too. The proper faces are monomials times ordinary complete or elementary symmetric polynomials on the appropriate tied coordinates. For the signed row use the complete symmetric series and observe that lower trace terms have smaller exposed weight. In type A the common scalar coordinate is redundant. Smoothness follows from the ordinary derivative argument on the torus (for complete functions see the [signed degree note](SIGNED_STABLE_DEGREE_LIFTS.md)). Further examples are the B and C terminal columns as inputs \(\nu\), by the [Jacobi face theorem](SIGNED_COLUMN_DEGREES.md). The [full-volume criterion](FACE_NONDEGENERACY_CLASSIFICATION.md) gives tests at other inputs. For \(\nu=0\) the previously established [Weyl-vector proof](RHO_MULTIPLE_MONODROMY.md) and [two-length variant](BINOMIAL_CHARACTER_CLASSIFICATION.md) already handle separation and critical components.

## A more general local hypothesis

Later extensions include the [face Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md), the [cubic test](STRETCHED_CUBIC_SEPARATION.md) and the [exceptional fundamental theorem](STRETCHED_EXCEPTIONAL_SEPARATION.md). The [audit](STRETCHED_SEPARATION_AUDIT.md) checks both ordinary and dual stretch conventions on full Laurent characters.

In each chamber chart write \(x_i=t^{-\alpha_i}\) in simple roots, factoring out the vertex monomial. At any limiting point of a proper face chart, some coordinates vanish, others stay finite nonzero. It suffices that locally the remaining factor have the following form.

* A unit times a product of linear forms on angular log displacements, each with a real root as differential, possibly times **one** extra smooth factor.
* If that extra factor vanishes, its limiting log differential \(c\) in the original torus frame is nonzero and perpendicular to every one of the vanishing root directions for a real Weyl-invariant inner product.

Here the angular frame uses only nonvanishing chamber coordinates. A regular function of the full chart has zero limiting log derivative in the vanishing coordinates. Orthogonality is with complex linear extension. A smooth equation whose entire differential disappears in the log frame is excluded by the condition.

To check the hypothesis in the theorem, the Weyl formula gives exactly
\[
 \chi_\lambda(t)=t^{(m-1)\rho}\prod_{\beta>0}
 S_{m-1}(t^{-\beta})\,\chi_\nu(t^m),\qquad S_a(y)=1+y+\cdots+y^a .
\]
For the dual variant the roots of the transformed system are \(m_\beta\beta\), with \(m_\beta\) as for the simples. Indeed this root system is homothetic to the coroot system and has the same reflections. Replace \((m-1)\rho\) by the difference of the new and old Weyl vectors, use \(S_{m_\beta-1}\), and interpret the character on the torus with the transformed weights. The transformed fundamental weights in the old Euclidean space are \(m_i\omega_i\) by coroot pairing. This proves the factorization there too.

A vanishing string is supported on a root involving only nonvanishing chart coordinates. It is a linear form in the centered angular logarithms times a unit. Remove the transformed highest monomial from the last character. Its restriction in the limit is a face character up to monomial, pulled back by a torus isogeny in the angular variables. For nonzero \(\nu\) the exposed face is proper since the nonzero Weyl orbit spans the ambient space. Hence if this last factor vanishes, its limiting log differential is nonzero. For a vanishing string root \(\beta\), the corresponding reflection preserves the exposed face since \(\beta\) pairs to zero with the exposing valuation. The transformed root \(m_\beta\beta\) takes value one at the angular point. Thus the reflection fixes the point on the transformed angular torus. On removing a monomial the reflection equation may change by a monomial multiplier. That multiplier has value one there, since its exponent is an integral multiple of \(m_\beta\beta\). Differentiating at the zero now gives \(s_\beta c=c\). This is the required orthogonality. It is essential to use the point on the **transformed** torus here.

## Vertex and its competitors

We include the vertex comparison to specify which part of the earlier argument changes. Write \(\lambda=\sum a_i\alpha_i,\ A=\sum a_i>1,\ u=t^\lambda\). In fact \(\lambda\ge\rho\) in Dynkin labels, so all \(a_i>0\) and the inequality for \(A\) follows already in rank three. Choose general \(v_0\in\lambda^\perp\), annihilating no root, and \(v=v_0+\epsilon v_1\) with \(\lambda(v_1)=1\). This is possible since no root is regular in rank at least three, as observed in the Weyl-vector proof. In this frame let \(f=(v\cdot F)/u\). It is polynomial in the chamber coordinates. Every first lowering has coefficient one, so
\[
 f=\epsilon-\sum_i b_i x_i+O((x,\epsilon)^2),\qquad b_i=\alpha_i(v_0).
\]
The kernel condition \(D^2\Phi\,v=0\) is \(x_i\partial_i f=a_i f\) for all \(i\). The linearization is invertible because \(A\ne1\) and all \(b_i\ne0\). The unique small solution satisfies
\[
 x_i=\frac{a_i\epsilon}{(A-1)b_i}+O(\epsilon^2),\qquad
 f=-\frac{\epsilon}{A-1}+O(\epsilon^2).
\]
The log Hessian of \(\log\Phi\) starts with \(\operatorname{diag}(x_i)\), so adding the rank-one gradient square leaves corank at most one. The kernel is simple, and
\[
                   D_v^3\Phi/u=-\frac{\epsilon}{A-1}
                            \sum_i a_i b_i^2+O(\epsilon^2)
\]
is nonzero for general \(v_0\) by the positive real test. This gives a transverse fold. Its branch is nonconical since \(v\cdot F\ne0\). Varying the projective normal gives a dense family on the critical component. Use the [Weyl-vector vertex argument](RHO_MULTIPLE_MONODROMY.md) also for the shared component across chambers, which here only needs the first lowerings and the independent-column determinant expansion. On the effective cover the local lifts are connected by winding around the vertex component as there. For the separation argument one can equally work on an individual lift.

Any other critical point over a general value of this branch has the same kernel by symmetry, generic separability and dimension. At a general such value the map is finite in a neighborhood by the [escape hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). We may follow competitors in Puiseux series on approaching the vertex, allowing them to escape in this limit. Choose \(v_0,v_1\) generally so the punctured arc meets the generic branch conditions. In the original frame \(F\) has pole order \(A\) and leading direction \(\lambda\), while \(v\cdot F\) has pole order \(A-1\).

Move a competing growth vector to a chamber. Write \(w_i\ge0\) for the orders of its simple-root coordinates and \(H=\sum_i a_iw_i\). Necessarily \(H\ge A\) since dividing by the new vertex monomial makes each target coordinate regular. If \(H=A\) the competing \(f\) has order one. Since \(x_i\partial_i f=a_i f\), every \(w_i\le1\), forcing all to equal one. Thus this is a vertex chart with leading direction \(\lambda\), hence the original or its opposite by equality of Weyl lengths. The local kernel equations give the unique small solution at the original vertex, and the \(q\) lifts differ by distinct target scalars, so only one works. The opposite is possible only for self-duality. Inverting then preserves the kernel and negates \(F\), giving exactly the stated test and mate.

If \(H>A\) the limiting face gradient vanishes. Pairing with the exposing vector of positive height shows the normalized character vanishes as well. Under our local hypothesis at least one arrangement factor must vanish, since a lone smooth zero with nonzero log differential could not give a zero face gradient.

### The mixed angular comparison

A vanishing root factor cannot stay identically zero along the competing arc, as it gives only targets on its root line. If the extra smooth factor stays identically zero, \(F\) has limiting direction its nonzero differential \(c\), perpendicular to a root and therefore incompatible with regular \(\lambda\). Hence take log derivatives away from the zeros. Put
\[
           g=F/\Phi,\qquad M=D^2\log\Phi .
\]
Let \(p>0\) be the largest vanishing order among the root forms and the possible smooth factor. Write \(S\) for the root forms of that order, with real root differentials \(\gamma\). Their leading coefficients are \(\gamma(Z)\ne0\) for a single vector \(Z\), by taking the coefficient of order \(p\) in the centered angular log displacements. If the smooth factor attains order \(p\) put \(d=c/h\), where \(h\ne0\) is its leading coefficient. Otherwise put \(d=0\).

Writing \(u\) for the parameter, the limits of \(u^p g\) and \(u^{2p}M\) are
\[
   G=\sum_{\gamma\in S}\frac{\gamma}{\gamma(Z)}+d,\qquad
   M_0=-\sum_{\gamma\in S}\frac{\gamma\gamma^t}{\gamma(Z)^2}-dd^t.
\]
All log derivatives of chart units are bounded. For the smooth factor its second derivative divided by its value has pole order at most \(p\), so only the squared first derivative enters this limit.

If \(S\) is empty then \(G=d\ne0\) lies on a root wall, impossible. Otherwise the sum over \(S\) pairs with \(Z\) to its cardinality. It is perpendicular to \(d\), so \(G\ne0\) and \(G\) is proportional to \(\lambda\). Orthogonally project onto the complex span of the real roots in \(S\). The projected sum is consequently proportional to a nonzero **real** vector. Rescale \(Z\) to make the sum real. For this rescaled vector
\[
 0=\operatorname{Im}\left(\sum_{\gamma\in S}
                \frac{\gamma}{\gamma(Z)}\right)(\operatorname{Im}Z)
     =-\sum_{\gamma\in S}
                \frac{\gamma(\operatorname{Im}Z)^2}{|\gamma(Z)|^2}.
\]
Thus all the rescaled denominators are real. This uses a complex realization of the leading data, with the root frame kept real. One may work from the outset on a general complex arc of normals.

The actual kernel equation \((M+g g^t)v=0\) gives \(M_0 v_0=0\), since \(G\) kills \(v_0\). Project once more onto the root span. Rescaling only multiplies the root matrix by a common nonzero scalar. Hence \(v_0\) lies in the complex kernel of a positive semidefinite real sum of root squares, which forces every root of \(S\) to kill it. This contradiction excludes the entire higher-height case. It proves the theorem including simultaneous vanishing of both kinds of factors.

A face smoothness test on the **starting** weight \(\nu\) is sufficient for this proof. If its face zeros are themselves singular, the extra limiting differential used above may be zero and the second-log-derivative limit need not be a single negative square. This argument alone makes no assertion in that generality.
