# Counting sheets, escape and ramification from arrangements

## Main result

Consider a complex torus of rank \(r\ge3\) with actual character lattice \(M\). Let
\[
 \Phi=c\,t^\kappa\prod_b(1-\zeta_b t^{\beta_b}),\qquad
 |\zeta_b|=1,\quad c\ne0,\quad \beta_b\ne0,
 \qquad F=D\Phi
\]
where \(D\) means logarithmic derivatives. Allow repeated factors. Assume zero is interior to the Newton polytope. This is a zonotope up to translation. The formula below uses its facets **with orientation**, including opposite facets separately. Each has a primitive outward normal \(\nu\) on \(M\), positive integral height \(h\), and angular character lattice \(M_0=M\cap\ker\nu\). The factors parallel to the facet give equations
\(\zeta_b t^{\beta_b}=1\) on the compact angular torus \(\operatorname{Hom}(M_0,S^1)\). Write

* \(a_\nu\) for the number of connected chambers of their complement,
* \(\eta\) for an intersection where the vanishing factors span rank \(l=r-1\),
* \(b_\eta\) for the number of vanishing factors there, counting multiplicities,
* \(\mu_\eta\) for the absolute constant coefficient of the characteristic polynomial of the **central** arrangement of their tangent hyperplanes, ignoring repetitions.

All sums below use each geometric vertex once, in the actual angular lattice. We prove

\[
 a_\nu=\sum_\eta\mu_\eta,\qquad
 \boxed{m=\deg F=\sum_\nu h\,a_\nu}.
\]

At target infinity in a general direction precisely \(h a_\nu\) sheets approach the facet, in \(a_\nu\) cycles of length \(h\). The divisorial nonproper values of \(F\) in affine space are exactly the hyperplanes \(\nu^\perp\). Along a general point of that wall the sector escaping in this orientation has, for each vertex,
\[
 g_\eta=\gcd(h,b_\eta-1),\qquad
 \mu_\eta g_\eta\ \text{cycles of length }h/g_\eta,\qquad
 \operatorname{ord}(t)=-((b_\eta-1)/g_\eta)\nu
\]
on each cycle in its own normalization parameter. Add the opposite sector at the same wall. In particular the **total number of escaping sheets summed over distinct affine walls is also \(m\)**. Count unramified escaping sheets too.

On a general affine line the total ramification at actual torus points, counted with multiplicity, is
\[
                    \boxed{(2r-2)m}.
\]
Thus when each general interior branch value carries just \(q\) simple folds and every interior branch divisor is accounted for this way, the reduced affine branch degree is \((2r-2)m/q\). No simple-branch assumption is needed for the preceding formulas. The degree and escape counts apply to nonprimitive exponents, isogenies and nonuniform string lengths.

The intended application is the [monodromy theorem for highest weight \(d\rho\)](RHO_MULTIPLE_MONODROMY.md). On the effective torus \(M=Q+\mathbb Z d\rho\), the Weyl denominator formula gives strings of length \(d+1\) along all positive roots. The facet arrangements therefore delete precisely \(t^\beta\in\mu_{d+1}\setminus\{1\}\) for the positive Levi roots. Use one facet per deleted simple node with orbit multiplier \(|W|/|W_I|\), since the highest weight is regular. Here \(q=[M:Q]\) is also the fold multiplicity in the last assertion by the linked proof. The group and simultaneous quotient have the same **sheet degree** by [Kostant–Michor](https://arxiv.org/abs/math/0109066) and the [torus formula](https://arxiv.org/abs/1701.01538). Branch degree here always refers to the ordered vector target. For the full lift totals see [transfer](RHO_TRANSFER.md).

## Arrangement counts used in the proof

On the real universal cover of the compact angular torus each chamber is a bounded open convex polytope, since the normals span and every family repeats periodically. It maps injectively to the torus, since any lattice translate meeting it coincides with it and its stabilizer is trivial. Hence the compactly supported Euler characteristic of the complement is \((-1)^l a_\nu\). Inclusion-exclusion on the closed walls leaves only full-rank intersections, since every positive-dimensional compact torus has Euler characteristic zero. At each vertex the contribution is the alternating sum over subsets of full rank in the local arrangement. This is the constant coefficient of its characteristic polynomial, of sign \((-1)^l\). This proves the first formula. One can use the same calculation with ordinary Euler characteristic of the complex arrangement complement, since its positive-dimensional intersections also have zero Euler characteristic.

Let \(P(z)\) be the product of the \(b=b_\eta\) linear forms at a vertex, retaining multiplicities, and put \(L(z)=dP/P\) off its zero set. The map \(L\) to the dual vector space has generic degree \(\mu_\eta>0\), with distinct simple solutions. Here is a real proof addressing the fixed multiplicities. Choose a general real right side \(v\). Every complex solution is real, since pairing imaginary parts gives
\[
 0=-\sum_\beta\beta(\operatorname{Im}z)^2/|\beta(z)|^2 .
\]
The linear forms span. On the slice \(v(z)=b\), solutions are the stationary points of \(\log|P|\), by homogeneity. Each bounded chamber on the slice has exactly one by strict concavity and divergence to minus infinity at its boundary. Unbounded chambers have none, since along a nonzero recession ray at least one factor grows in absolute value and none decrease. The full derivative of \(L\) is invertible by negative definiteness. The [bounded-region theorem of Zaslavsky](https://people.math.binghamton.edu/zaslav/Tpapers/index.html) gives exactly \(\mu_\eta\) bounded chambers. Indeed a general slice meets all positive-dimensional flats transversely and misses the origin, so the slice characteristic polynomial at one is minus the central constant term. The arrangement on the slice is essential. Positivity also follows by slicing one pointed chamber with a strictly positive functional. General real choices are Zariski dense. This argument agrees with the polar-degree interpretation of the arrangement coefficients in [Huh](https://arxiv.org/abs/1008.4749). It proves the assertion for the specific product, including multiplicities.

## Why escaping solutions have no other leading patterns

Use Puiseux branches with a general right side on a transverse curve. All applications use characteristic zero. A nonzero valuation vector on characters singles out a proper face by maximization against its **negative**. One can split off its primitive radial coordinate \(s\) and use unit angular coordinates \(t_0\). In this chart write
\[
  \Phi=s^{-h} U(s,t_0)\prod_{\beta\ {\rm vanishing}}\ell_\beta,
  \qquad \ell_\beta=\beta(\log(t_0/\eta)),\qquad U(0,\eta)\ne0 ,
\]
where \(\eta\) temporarily denotes the angular limit. This expression is analytic or formal locally. Each vanishing binomial is a linear logarithm times a unit and is angular, since the other factors have nonzero radial order before extracting their leading monomials. The radial log derivative of \(\log\Phi\) is \(-h+O(s)\). The angular ones equal a regular vector plus \(\sum\beta/\ell_\beta\). We use only branches on which \(\Phi\ne0\). For a dominant generically finite map a proper subvariety cannot contain a sheet over a general target. Dominance is also proved directly below.

If any factors vanish, let \(k>0\) be the largest order of their linear logarithms. For the factors of this order the leading coefficients have the form \(\beta(z)\) for one common angular vector, taken at that order. The sum of the corresponding \(\beta/\beta(z)\) cannot cancel, since it evaluates on \(z\) to their positive count. Thus the leading direction of \(F\) lies in the span of these factors, tangent to the face. If none vanish, its leading direction lies in the linear span of the actual face exponents, by the radial leading term. These observations avoid any nondegeneracy assumption about intersections of many walls.

## General direction at infinity

Take \(F=R v\) for a generic fixed vector \(v\), \(R\to\infty\), or allow an additional bounded offset. Some character must have nonzero order. No angular factors can vanish, since \(v\) belongs to none of the proper subspaces spanned by subsets of the finitely many directions. The face must be a facet since its exponents must span all \(r\) dimensions. Write \(f\) for its angular Laurent polynomial after removing the radial monomial. Dividing the equations by the radial one gives in the limit
\[
                  D_0 f/f=-h v_0/v_s .
\]
Here \(v_s\) denotes the radial component in the chosen coordinate convention. This is a general angular target.

This angular map has degree exactly \(a_\nu\). Subtract the center of the angular zonotope and prescribe a generic purely imaginary target for the difference. Every solution lies on the compact torus. Indeed for each binomial let \(w=\zeta t^\beta\). Its contribution to the real part of the centered derivative is
\[
              \beta\frac{|w|^2-1}{2|w-1|^2}.
\]
Pair with \(\log|t|\). All terms are nonnegative and equality forces every \(\beta(\log|t|)=0\). The exponents span. In angular coordinates the remaining equations are the stationary equations of a real sum of logarithms of absolute sines plus a linear functional on the lifted chamber. Its Hessian is strictly negative definite and it tends to minus infinity at the walls. Thus there is exactly one solution per chamber, nonsingular also over \(\mathbb C\). Again these targets are Zariski dense. An independent count follows from [Huh's very affine theorem](https://arxiv.org/abs/1207.0553) for the smooth closed graph \(t\mapsto(t,f(t))\) in a torus on \(f\ne0\). A general master function there has log derivative a general constant plus a nonzero multiple of \(D_0 f/f\), and the signed Euler count was just computed.

Now \(s^h\sim -h f/(R v_s)\) at each solution. The angular Jacobian and the nonzero leading radial root give the implicit function theorem after \(s=R^{-1/h}\) times a unit. All \(h\) choices exist and are simple, cyclically permuted. This constructs solutions for a dense set of targets, proving dominance, and the preceding necessity counts every sheet. The radial infinity argument also determines the top form of the [primitive character polynomial](CHARACTER_PRIMITIVE_ELEMENT.md) when the character is effective. Its linear slope from a facet is \(\nu/h\) with multiplicity \(h a_\nu\).

## General point of an affine wall

Any divisorial nonproper value has a nonzero valuation vector normal to that hyperplane by the [residue theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md). Conversely it suffices to find escaping sheets over a general point. Without any vanishing factor the radial section diverges. With vanishing factors the maximal-order subset must span rank at least \(r-1\) to contain the general limiting target. Thus the exposed face is a facet, this subset spans its tangent space, and the limit is a vertex of that arrangement. All angular displacements have order at least the common maximal order, since these linear forms span. Consequently **all** vanishing factors have exactly this order.

Use the target radial component \(y\) as transverse parameter and denote the angular target by \(v\). The radial equation gives \(\Phi\sim-y/h\). The leading angular derivative has a nonzero finite limit, so the common displacement order is exactly that of \(y\). With \(b=b_\eta\ge r-1\ge2\) put
\[
        \log(t_0/\eta)=y z,\qquad s=y^{(b-1)/h} u .
\]
After dividing the radial equation by \(y\) and taking the limit the equations become
\[
     L(z)=-h v,\qquad u^h=-h U(0,\eta)P(z).
\]
The triangular limiting equations are simple for a general wall point. The scaled equations are regular after adjoining a root of \(y\), since all leading linear forms are nonzero on these solutions. The implicit function theorem therefore gives precisely \(\mu_\eta h\) branches there. Their cycles and valuation vectors are the ones stated above by rotation of \(y^{(b-1)/h}\), which also gives an upper bound on the denominators by the same implicit construction. This proves sufficiency and the complete escape formula. In rank two a vertex with \(b=1\) would have no such escape, explaining the rank restriction on the combined theorem.

## An exact interior ramification count

Take the normalization of the inverse of a general affine line, completed over the projective line. Count divisors on every component with its covering multiplicity, or equivalently use the field norm of the logarithmic Jacobian \(J=\det DF\) in the general finite extension. At ordinary torus limits over general points of target divisors, the morphism is locally finite and generically separable along those divisors. Contracted loci and abnormal intersections have images of codimension at least two. In local coordinates the Jacobian order is the ramification index minus one. Hence the zeros there count exactly the claimed interior ramification.

At general infinity every sheet contributes a pole of order \(r\), in units of target order. Indeed each entry of \(DF\) scales at most like \(R\), and after division by \(R\) the radial column is a nonzero multiple of the limiting target direction while the angular columns modulo it give the invertible derivative of the angular log equations. Thus the norm pole is \(rm\).

At an affine escape use the inverse differential in the full target coordinates \((y,v)\). In the expansions above, \(z=z(v)\) has invertible derivative \(Z\), and
\[
 \log s=\tfrac{b-1}h\log y+\log u(v)+o(1),
 \qquad \log(t_0/\eta)=y(z(v)+o(1)).
\]
The errors have positive Puiseux order with coefficients analytic in general \(v\), so differentiation is justified. The leading determinant of the inverse logarithmic derivative is
\[
 y^{l-1}\det Z
 \left(\frac{b-1}h-(\partial_v\log u) Z^{-1}z\right).
\]
Since \(u^h\) is proportional to the degree-\(b\) polynomial \(P(z)\), the parenthesis is \(-1/h\). Thus \(J\) has a pole of order \(r-2\) per escaping sheet in target units. Equivalently multiply by the cycle length on its normalization disk. Interior zeros may lie over the same value for general products, so these are contributions before cancellation in the norm. There are exactly \(m\) escaping sheets summed over all walls. Balancing poles and zeros gives \((r+r-2)m\), as asserted.

For example in type A3 with \(d=1\) the two A2 facet orbits have four facets each, height three and three chambers each. The A1 by A1 orbit has six facets, height two and **two** chambers on the effective angular double cover. Thus \(m=96\) and the reduced interior branch degree is 192. This illustrates why replacing the angular lattice by a Levi root lattice without an index check can change the answer.

The arrangement and Euler theorems cited above are published inputs. The sheet counts, ramification calculation and application to this family are deductions here. A projective degree of a branch hypersurface alone would not determine its meridians. The separate critical-divisor and fold argument is necessary.
