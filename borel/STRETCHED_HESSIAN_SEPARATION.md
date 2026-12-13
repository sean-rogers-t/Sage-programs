# A face Hessian criterion for stretched Springer–Cayley monodromy

## Result

Use the conventions, either stretch and the vertex branch in [stretched vertex separation](STRETCHED_VERTEX_SEPARATION.md). Thus \(G\) is simple complex of rank at least three and the Springer–Cayley map on its torus is, up to a constant scalar, \(F=D\chi_\lambda\) with log derivative \(D\). The ordinary stretch is \(\lambda=(m-1)\rho+m\nu\), \(m\ge2\), with \(\nu\) dominant. For the dual stretch take \(\nu\) dominant in the dual system, and stretch its shifted labels by \(m\) on original long nodes and by \(m\) times the lacing number on original short nodes.

**Theorem.** Consider all proper exposed face characters of the input \(\nu\), working up to a monomial and up to finite torus covers. At every singular zero let \(H\) be the log Hessian in the fixed real weight frame. Assume

1. \(H\ne0\) at every such point.
2. The possible projective matrices \([H]\) form a finite set.

Then the vertex branch is separated. Over a general point it has just one critical inverse on the effective torus, an ordinary fold, together with its central twisted inverse if \(\lambda\) is self-dual of even central order. This conclusion compares **all** critical inverses over that branch. In families with the [single residual determinant](STRETCHED_ADE_DETERMINANT.md), this gives the full effective group by the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md), symmetric except for that pairing, where every permutation of the pairs and every even-total flip is allowed.

In particular the two hypotheses hold for arbitrary ordinary nodes after dropping unused torus factors. They also allow Hessian kernels, singular loci of positive dimension and intersections with arbitrarily many root divisors. There is no hypothesis on the terms following the face. We give two further variants below.

The proof is a project deduction. The [explicit Springer torus formula](https://arxiv.org/abs/1701.01538), Weyl character formula and its radial eigenvalue identity are inputs. We supply the weighted trace identity from that formula and detail the local argument.

## A weighted trace that survives on the boundary

At any singular zero of a face character,
\[
                    \operatorname{tr}(P H)=0                       \tag{1}
\]
for some **real positive definite** matrix \(P\). Indeed the face, up to a nonvanishing monomial, is an irreducible Levi character by highest-weight theory. Use its invariant Euclidean metric and its positive roots. Multiplication by its Weyl denominator \(\Delta\) gives an alternant, an eigenfunction of the constant log Laplacian. The denominator itself is another eigenfunction. Therefore the character \(\psi\) satisfies
\[
             \Delta_{\log}\psi +2D\log\Delta\cdot D\psi
                       = c\psi
\]
off the root walls. At the point in question take general linear log displacement \(u\) tending to zero along a line. For each positive root \(\alpha\) evaluating to one there, the reflection fixes the torus point and \(H\alpha=h_\alpha\alpha\) by reflection invariance. Its denominator contribution \(2\alpha\cdot H u/\alpha(u)\) is \(2h_\alpha\). Other roots give zero in the limit. Thus use
\[
                    P=I+2\sum_\alpha
                          \frac{\alpha\alpha^t}{\|\alpha\|^2}.
\]
This remains positive definite after inclusion of unused directions. Changes of real linear frame, powering, or multiplying the character by a unit preserve the existence of (1), by congruence and the scalar transformation of \(H\) at a singular zero.

## The first limiting equations

Follow a competitor over the vertex branch in Puiseux series as in the [vertex proof](STRETCHED_VERTEX_SEPARATION.md). The prescribed normal \(v\) tends to a general \(v_0\in\lambda^\perp\). Here and throughout, orthogonality uses the complex bilinear extension of the real Euclidean invariant metric. The target leads in the real regular direction \(\lambda\). The linked proof treats equal or smaller chamber height and all smooth residual zeros, so take strictly greater height and a singular zero of the residual input character.

In this chart write \(\Phi=\chi_\lambda=B R\). Here \(R\) is the powered input normalized by an invertible torus monomial to be regular in the closed chart. Choose the normalizing exponent perpendicular to the full Levi root span, using a finite cover if necessary. Indeed one can project the leading vertex exponent off this span, which changes only powers of the finite nonzero chamber coordinates. Consequently \(R\) retains the local reflection invariances of that Levi on the powered torus. Put
\[
  U=D R,\qquad T=D\log B,\qquad
  Y=F/B=U+RT,\qquad
  0=U'v+U T^t v+T Y^t v+R T'v .                                    \tag{2}
\]
Primes are log Jacobians. The last equation is the log Hessian kernel condition. We have \(R,U\to0\), \(U'\to H\) where \(H\) is the face Hessian in the original frame after powering. There is no obligation that \(R\) stay nonzero.

The factor \(B\) is a monomial times units and the vanishing Weyl strings. None of the latter vanish identically on the arc since they would give a root-line target. Each vanishing string locally contributes a centered linear log root equation \(\ell_\gamma\), with real differential \(\gamma\). It comes from finite nonzero coordinates, and the corresponding root has value one in the powered system. In the dual version roots are rescaled along the same lines. In particular
\[
             H\gamma=h_\gamma\gamma,\qquad
             \gamma^t U=(h_\gamma+o(1))\ell_\gamma.                 \tag{3}
\]
For the latter, the normal derivative vanishes identically on the wall by the local reflection symmetry of \(R\), including for all nearby boundary parameters. Integrate its transverse derivative. Equivalently work on a local cover and reflect about the centered affine wall. These facts follow on the powered simply connected torus and hold unchanged if an additional monomial normalization in spectator variables was made as above.

If no strings vanish, (2) gives \(H v_0=0\). This cannot hold for general \(v_0\). By the finite hypothesis such a matrix would annihilate \(\lambda^\perp\), hence be proportional to \(\lambda\lambda^t\) by symmetry. This contradicts (1).

Otherwise take the deepest vanishing strings, with common size scale \(\delta\to0\) along the real positive Puiseux parameter. Write \(E\) for their real span, complexified in linear equations. Their leading log equations divided by \(\delta\) are \(\gamma(y)\ne0\) for one \(y\in E_{\mathbb C}\), obtained by taking the corresponding coefficient of the centered log displacements. Put
\[
 L(y)=\sum_{\gamma}\frac{\gamma}{\gamma(y)},\qquad
 L'(y)=-\sum_\gamma\frac{\gamma\gamma^t}{\gamma(y)^2},\qquad
                       p=L^t y=\#\{\gamma\}>0.
\]
These use only the deepest set. Thus \(\delta T\to L,\ \delta^2 T'\to L'\), and \(U_E=\delta H_E y+o(\delta)\) by (3). The subscript denotes orthogonal projection or restriction. On each component of the deepest roots under nonorthogonality \(H_E\) acts by a scalar, possibly zero, by symmetry of \(H\). The vector \(L\) has a nonzero projection on each component by the same count as \(p\). We use two facts proved in the [real arrangement argument](STRETCHED_COLUMN_NODES.md).

* If \(L\) is proportional to a real vector, \(L'\) is invertible on \(E\). After a scalar rescaling all the root denominators are real by the imaginary-part sum of squares.
* If \(H_E\) is invertible and fixed, the equations \(H_E y+L=b\lambda_E\) have only finitely many solutions \((y,b)\) at which
\[
                   H_E+L'+(H_E y)L^t
\]
is singular. At \(b=0\) this matrix is always invertible. The proof uses finiteness over the \(b\)-line by excluding escape and real definiteness after componentwise rescaling at \(b=0\).

Let \(K=\|Y\|\) in any norm. Since \(Y\) leads along \(\lambda\), the projection to **any** nonempty component has size comparable with \(K\), and \(Y^t v=o(K)\).

1. If \(|R|/\delta^2\to\infty\), \(Y_E\) leads with \(R L/\delta\), so \(L\) is proportional to the real \(\lambda_E\). In (2) project onto \(E\) and divide by \(R/\delta^2\). Only \(L'v_0\) survives. Its vanishing is impossible by the first fact and generality.
2. If \(R=o(\delta^2)\), then \(Y_E/\delta\to H_E y\). With both zero and nonzero scalar components this is impossible by the common comparison to \(K\). If all are zero, \(K=o(\delta)\) and \(U=o(\delta)\), so (2) again gives \(H v_0=0\). If all are nonzero, the projected equation limits to \(H_E(I+yL^t)v_{0,E}=0\), impossible since \(1+p\ne0\).
3. In the remaining case absorb a nonzero constant into \(\delta\) so \(R/\delta^2\to1\). Now \(K=O(|\delta|)\) and
\[
        Y/\delta\to b\lambda,\qquad
        H_E y+L=b\lambda_E,\qquad
        M v_0=0,\quad M=H+L'+(b\lambda-L)L^t.                      \tag{4}
\]
An entire component of zero scalar would require \(L\) there to be a nonzero multiple of a real vector. The corresponding rows of \(M\) are just those of \(L'\), impossible by the first fact. Thus \(H_E\) is invertible. Project to \(E\) and apply the second fact. We must have \(b\ne0\). Up to scaling there are only finitely many possible matrices \(M\), since replacing \(H\) by \(a^2 H\) just sends \((y,b,M)\) to \((y/a,ab,a^2M)\). Consequently it remains to rule out \(M|_{\lambda^\perp}=0\).

This reduction did not bound displacements or gradients by the first nonzero coefficient in the escaping directions. Equation (3) and regularity of the limiting target supplied the needed bounds on \(Y\), even at highly degenerate singularities.

## Algebraic exclusion using the weighted trace

Assume \(M\) kills \(\lambda^\perp\).

**Case \(\lambda\notin E\).** Projection of \(\lambda^\perp\) onto \(E\) is surjective, so
\(H_E+L'+(H_E y)L^t=0\).
Off-diagonal blocks between distinct components could not vanish by the nonzero projections of \(H_E y,L\). Thus \(H_E=hI\). Applying this zero matrix to \(y\) gives
\[
               L=(p+1)h y,\qquad b\lambda_E=\frac{p+2}{p+1}L .
\]
Pairing with \(y\) gives \(h/b^2>0\) real, since \(\lambda_E\ne0\) is real and \(L^t y=p\). On \(A=E^\perp\) we need
\[
              H_A v_A+b\lambda_A L^t v_E=0
              \qquad(\lambda_A^t v_A=-\lambda_E^t v_E).
\]
Hence \(H_A=b^2(p+1)\lambda_A\lambda_A^t/(p+2)\). This makes \(H/b^2\) real positive semidefinite and nonzero, contradicting (1).

**Case \(\lambda\in E\).** Here \(H=0\) on \(E^\perp\), so one component alone already contradicts (1), as \(H_E\) would be a nonzero scalar. Index the several components by \(i\). Use subscripts for projections, \(h_i\) for the scalar, and \(p_i\) for the number of roots in each. Each \(p_i\ge1\).

Since \(M=\mu\lambda^t\), its \(ij\) block for \(j\ne i\) gives
\[
        \mu_i\lambda_j^t=h_i y_i L_j^t .
\]
Both sides are nonzero. Consequently
\[
      L_i=l_i\lambda_i,\qquad y_i=z_i\lambda_i,\qquad
       b=l_i+h_i z_i,\qquad l_i z_i\|\lambda_i\|^2=p_i .
\]
If there are at least three components, all \(l_i\) coincide by comparison in any row. Then \(H_E+L'=0\). Applying it to \(y\) gives \(h_i z_i=l_i=b/2\), so every \(h_i/b^2\) is positive real, again impossible.

There are now exactly two components. Comparing diagonal blocks with the off-block values gives
\[
      h_i I+L'_i+h_i z_i(l_i-l_j)\lambda_i\lambda_i^t=0\qquad(i\ne j).
\]
Applying to \(y_i\) gives
\[
          h_i z_i[1+p_i-p_i l_j/l_i]=l_i.
\]
If \(p_i>1\), the component has dimension at least two, as roots are taken once per positive root line. Restrict the matrix to \(\lambda_i^\perp\) in it. The real matrix \(-z_i^2 L'_i\) is positive definite by the formula with denominators evaluated at the real \(\lambda_i\). Hence \(h_i z_i^2>0\), so \(h_i z_i/l_i>0\), forcing \(l_j/l_i\) real.

Set \(a=l_2/l_1,\ d=p_1,\ e=p_2\). Computing \(b/l_1\) in both components gives
\[
          1+\frac1{1+d-da}
                  =a\left(1+\frac1{1+e-e/a}\right).
\]
After clearing denominators we obtain \(a=1\) or
\[
           d(e+2)a^2-(2de+d+e+2)a+e(d+2)=0.
\]
Its discriminant is \(-(d+e+2)(4de-d-e-2)\), strictly negative unless \(d=e=1\), when the only root is one. The preceding reality argument therefore forces \(a=1\) in every case. We are back to common \(l_i\), which contradicted (1).

This proves the theorem. In particular an ordinary-node hypothesis in full active rank suffices without checking any of the subsequent radial coefficients. Isolated non-Morse points with nonzero quadratic term are equally admissible.

## Two variants with moving Hessians

The next observations give additional tests at nonisolated singular zeros. One may partition each singular locus into finitely many pieces and use a different test on each. Assume \(H\ne0\) throughout. Keep (1), which always holds.

**A complement test.** Suppose, for every possible span \(E\) of vanishing strings (including zero), one can choose a fixed subspace \(A\subseteq E^\perp\), invariant under \(H\), on which \(H\) is invertible and fixed up to scalar. Assume
\[
     \dim\operatorname{proj}_A(\lambda^\perp)\ge2.
\]
Then separation holds there. Indeed (4) would imply \(H_A v_{0,A}\) belongs to the fixed line or zero space spanned by \(\lambda_A\), impossible. The same reasoning excludes \(H v_0=0\), the only earlier place requiring finiteness. In applying this test it suffices to take a subspace orthogonal to **all** root lines on which the powered torus point evaluates to one in the Levi.

**Four orthogonal lines.** Suppose \(H\) has rank four and is supported diagonally on four fixed mutually orthogonal real root lines, with nonzero entries there. Assume the family of \([H]\) has dimension at most one, and a vanishing root with nonzero \(H\)-eigenvalue must be on one of those lines. Then separation holds.

Indeed \(H v_0\ne0\) is automatic. In (4) the space \(E\) uses just some of the four lines by exclusion of zero-scalar components. In orthonormal coordinates on each line let \(h_i,\lambda_i,v_i\) be the diagonal, weight and limiting normal entries. All \(\lambda_i,v_i\) are nonzero by regularity and generality. For \(i\in E\) write \(L_i=b r_i\lambda_i\). Since \(L_i=1/y_i\), (4) gives
\[
  h_i=b^2\lambda_i^2 r_i(1-r_i),\qquad
   b^2\lambda_i^2 r_i(1-2r_i) v_i+
           b\lambda_i(1-r_i) T_0=0,\qquad T_0=L^t v_0.
\]
Outside \(E\) on the support the equation is
\(h_i v_i+b\lambda_i T_0=0\).
If \(T_0=0\), all four lines must belong to \(E\) and every \(r_i=1/2\), impossible by (1). Otherwise the four projected \(v_i\) are determined projectively by \((H,y,b)\), invariant under the common scaling following (4). For fixed \([H]\) there are only finitely many possibilities by the second arrangement fact, which still applies since projection of (4) onto \(E\) gives a singular matrix there. Hence the possible projective four-coordinate projections have dimension at most one, by the dimension theorem for these algebraic equations. Those of a general \(v_0\in\lambda^\perp\) fill at least a plane. This is the required contradiction.

## A rank test for singular loci of any dimension

A useful further variant applies when the regular weight \(\lambda\) in the competing frame lies **outside** the span \(V\) of the active face roots. Here \(H\) is supported on \(V\), and any root with nonzero \(H\)-eigenvalue belongs to \(V\). This test is sufficient on any locally closed stratum of singular zeros, of dimension \(d\) in the active torus.

Let \(C\) be the orthogonal complement in \(V\) to all active roots taking value one at the powered point. Suppose
\[
                      \operatorname{rank} H|_C>d.                  \tag{5}
\]
The space \(C\) is invariant by (3) and has just finitely many possibilities. In (4), all the deepest roots must have nonzero \(H\)-eigenvalue. Projecting \(M v_0=0\) onto \(V^\perp\) gives \(L^t v_0=0\). Projection onto \(C\) now gives \(H|_C\,v_{0,C}=0\), which also follows in the other outstanding case \(H v_0=0\). But \(\lambda^\perp\) projects onto \(C\). The union of these kernels cannot contain a general projection, by (5) and the dimension theorem. This proves separation on the stratum.

The complement test can similarly allow a projective family of \(H_A\) of dimension \(d\), if the projection dimension in that test is at least \(d+2\). Indeed for each \([H_A]\) the allowed projections have dimension at most one.

See the [exceptional application](STRETCHED_EXCEPTIONAL_SEPARATION.md) for rank checks using the fundamental-character Gram matrix, explicit family conclusions and remaining higher-multiplicity obstacles.
