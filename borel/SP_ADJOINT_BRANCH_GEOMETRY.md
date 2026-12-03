# The symplectic adjoint branch divisor

For \(Sp_{2n}\) over \(\mathbb C\), let \(\Delta_C\) be the reduced branch hypersurface over the **labeled Cartan** of its adjoint Springer–Cayley map on the torus modulo its scalar center. Then for every \(n\ge2\),
\[
 \Delta_C\text{ is irreducible},\qquad
 \deg\Delta_C=\frac{n\,4^n}{2}.
\]
At a general branch value exactly one effective inverse point is ramified, to index two. Consequently the effective monodromy is \(S_{4^n/2}\) and the full torus monodromy is \(G(2,2,4^n/2)\) in **every rank**, with the usual rank-one interpretation. When \(n=1\) the branch consists of two distinct points. The proof below handles irreducibility uniformly from rank five. For ranks two and three it also closes the low-dimensional coincidence gap in the [quartic monodromy proof](CLASSICAL_ADJOINT_MONODROMY.md).

## Irreducibility from the two poles

Write \(x_i=z_i+z_i^{-1}\), \(w_i=z_i-z_i^{-1}\), \(\tau=\sum x_i\), \(h_i=2x_i^2+\tau x_i-4\). The logarithmic Jacobian determinant is
\[
 J=\prod_i h_i+\sum_i(x_i^2-4)\prod_{j\ne i}h_j .
\]
On the ordinary chart all \(h_i\ne0\). The preceding [dimension estimates](CLASSICAL_ADJOINT_MONODROMY.md) show that every ramification component in ranks \(n\ge4\) is generically on this chart, with \(\tau\) nonconstant and with each \(x_i\) transcendental over \(\mathbb C(\tau)\). Thus we may discard finitely many trace values in proving irreducibility of the full ramification support.

Pass to the ordered-pole double cover of the trace line by writing
\[
 2U^2+\tau U-4=2(U-\alpha)(U-\beta),\qquad
 \beta=-2/\alpha,\quad \tau=-2(\alpha+\beta).
\]
Exclude repeated poles and poles equal to \(2,-2\). Set
\[
 R_\tau(U)=\frac{U^2-4}{2U^2+\tau U-4}
    =\tfrac12+\frac{r_\alpha}{U-\alpha}+\frac{r_\beta}{U-\beta},
 \qquad r_\alpha=\frac{\alpha^2-4}{2(\alpha-\beta)}
\]
with the analogous formula for \(r_\beta\). For \(f(X)=\prod_i(X-x_i)\), \(q=f(\alpha)/f(\beta)\), and \(A=1+n/2\), the trace and critical equations are equivalent to
\[
 [X^{n-1}]f=-\tau,\qquad
 f(\alpha)-q f(\beta)=0,\qquad
 r_\alpha f'(\alpha)+q r_\beta f'(\beta)-A f(\alpha)=0.            \tag{1}
\]
We use monic polynomials with \(f(\alpha)f(\beta)\ne0\). For \(n\ge5\), variations of degree at most \(n-2\) interpolate arbitrary first jets at the two poles. Thus the two latter equations have constant full rank for all allowed \((\alpha,q)\). The unordered coefficient model is an open in an affine-space bundle of relative dimension \(n-3\) over the irreducible two-parameter base. This rules out extra components at special values of \(q\).

**Ordering the \(x_i\).** In one coefficient fiber set \(\alpha=\sqrt2,\ \beta=-\sqrt2\), so \(\tau=0,\ 2r_\alpha=-1/\sqrt2\). For \(n\ge6\) take \(q=-1\); the even part of \(f\) is divisible by \(X^2-2\), and its odd part \(g\) satisfies \(2r_\alpha g'(\alpha)=A g(\alpha)\). As always the \(X^{n-1}\) term vanishes here. The linear system obtained by allowing any leading coefficient contains
\[
 E=X^2-2,\quad X^2 E,\quad
 g=-(6+4A)X+(1+2A)X^3.
\]
The odd section \(g\) is nonzero at \(\pm\sqrt2\) and \(2\). There is a top-degree section: for even \(n\) use \(X^{n-2}E\); for odd \(n\) add a multiple of \(X\) to \(X^n\) to meet the odd-part relation. For \(n=5\), instead take \(q=1\). Now the odd part is divisible by \(X(X^2-2)\), and the even part satisfies the same first-order condition. The system contains the three sections
\[
 X(X^2-2),\quad X^3(X^2-2),\quad X^2-2-2/A.
\]
In both constructions the sections have no common zero on the projective root line. Their ratios generate \(\mathbb C(X)\), because they include \(X^2\) and a nonzero odd rational function. Accordingly their image is a nondegenerate irreducible curve of degree \(n\), birationally parametrized in projective dimension at least two. Its hyperplane-section monodromy in characteristic zero is \(S_n\) on the \(n\) intersection points. These are the roots of \(f\). Restricting to the monic, simple-root, allowed open retains the connected ordering cover. The full coefficient family's geometric monodromy contains this fiber monodromy, so ordering all \(x_i\) preserves irreducibility. Multiple-root loci do not introduce extra components: the full ordering map is finite free, by the successive adjunction of roots of monic factors, so every component dominates the coefficient space. [Kadets, *Sectional monodromy groups of projective curves*](https://arxiv.org/abs/1809.07293)

**Recovering the torus signs.** Over the ordered critical field the \(n\) classes \(x_i^2-4\) are independent modulo squares. At the chosen fiber, write \(\phi\) for its projective root-line morphism. The fiber of \(\phi(2)\) consists just of \(2\): the displayed \(X^2\)-ratio bounds the possible finite alternatives by \(\pm2\), and the odd-to-even ratio takes distinct values there. The numerator and denominator used to compute \(X^2\) are nonzero at 2. The point at infinity is distinguished by the lower-degree sections vanishing there but not at 2. The derivative of the \(X^2\)-ratio is nonzero at 2. Thus a general section through \(\phi(2)\) has a simple root at 2, with every other root simple and away from \(2,-2\). Indeed after removing that simple basepoint the residual linear system on the root line is basepoint-free and nonconstant, so its general member is reduced in characteristic zero. We may also avoid the finitely many disallowed pole and infinity images.

In the coefficient bundle the equation \(f(2)=0\) is transverse at a general such member, since it is a nontrivial linear evaluation on this fiber. The simple-root ordering cover is étale there. Hence at a divisor with \(x_i=2\) the class \(x_i^2-4\) has valuation one, and all \(x_j^2-4\) with \(j\ne i\) are units. All \(i\) are available by ordering. Adjoining the square roots \(w_i\) therefore gives a field of degree \(2^n\). This is exactly the torus reconstruction \(z_i=(x_i+w_i)/2\). Finite freeness of these monic quadratic adjunctions again prevents components supported only over boundary values. On forgetting the pole order, the irreducible variety thus constructed maps onto the generic ordinary critical locus of the torus. Every ramification component has its generic point there, proving irreducibility of the ramification support and its branch image for \(n\ge5\).

## Low-rank certificates for irreducibility and simple branch

For \(n=2,3,4\), clear the Laurent determinant \(J\) by \((\prod z_i)^{n+1}\). This is a polynomial of total degree at most \(n(n+3)\): a coordinate can have negative exponent of magnitude at most \(n+1\) in \(J\) (at most two in its own diagonal factor and one in each other), and every term has total Laurent degree at most \(2n\). The following single plane over \(\mathbb F_{101}\) retains that whole degree, using its first \(n\) functions as the \(z_i\):
\[
 X+3Y+4,\quad 3X+7Y+11,\quad5X+19Y+23,\quad13X+17Y+31 .
\]
The [exact section certificate](tools/check_sp_critical_irreducibility.py) computes the polynomial both from the diagonal-plus-rank-one expansion and the direct determinant, factors over \(\mathbb F_{101}\), and checks a smooth point.

| \(n\) | Plane-section degree | Factorization over \(\mathbb F_{101}\) | Smooth rational zero |
|---|---:|---|---|
| 2 | 10 | One factor, multiplicity one | \((0,80)\) |
| 3 | 18 | One factor, multiplicity one | \((0,56)\) |
| 4 | 28 | One factor, multiplicity one | \((0,11)\) |

An irreducible polynomial over a finite field with a smooth rational zero is absolutely irreducible: a Frobenius-fixed zero of multiple conjugate components would be singular. Since the plane retains the total degree, absolute irreducibility specializes backwards to the original characteristic-zero polynomial. Indeed positive-degree factorization of a homogeneous degree-\(D\) form is a closed condition over \(\mathbb Z\) by projective multiplication of pairs of forms, and restricting a factorization to this plane would retain both positive degrees. Thus the full torus Jacobian is reduced and irreducible also in these ranks.

The analytic degree argument with two quartics in the [monodromy proof](CLASSICAL_ADJOINT_MONODROMY.md) already proves uniqueness of the ramified effective point for \(n\ge4\). For \(n=2,3\) use the independent [whole critical-fiber certificate](tools/check_sp_isolated_fold.py). In the \(x\)-variables let \(Y_i=(x_i^2-4)(\tau+x_i)^2\). At each of the following \(x^*\) a derivative of \(J\) is nonzero modulo 101. An exact Gröbner calculation over \(\mathbb F_{101}\) gives the dimension of the indicated quotient as a vector space, including all multiplicities over the algebraic closure.

| \(n\) | \(x^*\) | \(Y(x^*)\) | Length of \(\mathbb F_{101}[x]/(J,Y_i-Y_i(x^*))\) |
|---|---|---|---:|
| 2 | \((1,40)\) | \((61,80)\) | 2 |
| 3 | \((1,4,39)\) | \((86,75,42)\) | 2 |

To transfer this bound, fix integer lifts of all coordinates except one where \(\partial J\) is a unit. Hensel's lemma produces an algebraic \(101\)-adic lift of the remaining coordinate with \(J=0\). Use its actual \(Y\)-values in characteristic zero. The map \(x\mapsto Y\) is finite over \(\mathbb Z_{(101)}\) in these ranks: the projective leading equations have no common zero in either characteristic because \(1+k\ne0\) for \(1\le k\le n\). The family of critical fibers at the lifted values is therefore finite over \(\mathbb Z_{101}\). Its generic vector-space dimension is at most its special dimension two by Nakayama. The two distinct solutions \(x,-x\) lift, so the characteristic-zero critical fiber has exactly length two. On the open where all \(Y_i\ne0\), choosing square roots \(c_i\) of those target values identifies this fiber with the *full torus critical fiber* scheme-theoretically: \(\tau+x_i\) is a unit, \(w_i=c_i/(\tau+x_i)\) and \(z_i=(x_i+w_i)/2\). The two inverse points differ by the scalar center. All coefficients of this lift are algebraic over \(\mathbb Q\), so the statement transfers to \(\mathbb C\).

For a finite map of an integral ramification divisor onto its branch, every fiber length is at least the generic degree there: the finite module of generic rank \(r\) needs at least \(r\) local generators. The preceding fiber thus bounds the degree of the full ramification divisor over the branch by two. The free central action forces at least two, so the effective ramification divisor has degree one over its image. The reduced Jacobian gives generic ramification index two. The connected transposition and central-lift arguments of the companion note now apply, proving the monodromy assertion in these two ranks. For \(n=1\) the map is \(2(z^2-z^{-2})\), which gives the assertion directly.

## Degree by the norm of the actual Jacobian

The determinant \(J\) is invariant under simultaneous negation and regular on the effective torus. Since the cover is finite over the smooth affine target, its norm is a polynomial in \(c\). The generic ramification index is two, the divisor of \(J\) has order one there, and there is exactly one generic effective critical point per branch value. Thus the norm has divisor precisely the reduced branch. This conclusion uses residue degree one as well as simple ramification.

Now take \(c=R a\) with \(a\) a general constant vector and write \(x_i=\sqrt R\,\xi_i\). The leading system has equations \((\xi_i(\sum\xi+\xi_i))^2=a_i^2\). The homogeneous quadratic map \(g_i(\xi)=\xi_i(\sum\xi+\xi_i)\) is finite of degree \(2^n\) by the same absence of projective zeros. It is separable, and for general \(a\) the leading system has \(4^n\) separate simple solutions with nonzero \(\xi_i\). All lift uniquely formally in \(1/R\), accounting for all inverse points. At each lift \(J\) grows as \(R^n\) times a nonzero constant. Indeed its leading matrix is diagonal with entries \(\xi_i(2\xi_i+\sum\xi)\) plus the rank-one product of the signed \(\xi_i\); conjugating by the diagonal signs gives \(Dg(\xi)\operatorname{diag}(\xi_i)\), with nonzero determinant. Hence the norm over the \(4^n/2\) effective sheets has leading order \(n4^n/2\), proving the degree formula.

These results leave the finer singular strata of the symplectic branch, its multiplicity at the origin and its tangent cone open.
