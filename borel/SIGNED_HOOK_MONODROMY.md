# Stable monodromy for every hook in the signed classical groups

Let \(G\) be complex simply connected of type \(B_n,C_n,D_n\). Let
\(\lambda=(a,1^b)\) be a hook in vector coordinates, of size \(k=a+b\ge2\), and set
\[
 l=\max(a-1,b),\qquad n\ \ge\ \max(2k+l,4l+1).
\]
The ordered **effective** monodromy of the trace Springer–Cayley inverse is

* the full symmetric group on the effective points for type B, and for C and D with even \(k\),
* all permutations of the inversion pairs, with all even total flips, for C and D with odd \(k\).

In the first case restoring the simply connected torus adds every sum-zero translation by the central kernel and nothing further over the ordered base. In the second the vector torus already is effective. In C it is simply connected in the group-isogeny sense. In D there is a further spin lift. All nonconical branch components have one free orbit of folds modulo the indicated symmetries and translations. No assertion about conical folds is needed.

Here effective means quotient by the translation kernel. In B that kernel is the spin double cover kernel. In C and D it is the full center for even \(k\), while for odd \(k\) the effective character lattice is \(\mathbb Z^n\). These follow from the central character and the presence of all root differences. A pair on the vector torus is \(\{t,-1/t\}\). All ranks and weights are quantified in this sufficient stable range. No claim of sharpness is made. For a single row or column the [earlier signed calculation](SIGNED_STABLE_MONODROMY.md) already gives the result. In the proof below take \(a\ge2,b\ge1\), so \(l\le k-2\). The new difficulties are a constrained gradient polynomial and loss of rank of its coefficient map.

## Character input and a derivative factorization

Write \(x_i=t_i+t_i^{-1}, y_i=t_i-t_i^{-1}\), \(\chi=\chi_\lambda\). Use the [trace construction](https://arxiv.org/abs/math/0109066) in [weight coordinates](https://arxiv.org/abs/1701.01538). Up to a linear target change the map is \(F_i=y_i\partial_{x_i}\chi\). Put \(H(z),E(w)\) for the ordinary symmetric and exterior series of the defining vector representation, including the eigenvalue one in B. Let
\[
 H_*(z)=\begin{cases}(1-z^2)H(z)&B,D,\\H(z)&C,\end{cases}
 \qquad
 E_*(w)=\begin{cases}E(w)&B,D,\\ (1-w^2)E(w)&C.\end{cases}
\]
Then
\[
 \partial_{x_i}\chi=Q(x_i),\quad
 Q(X)=
 \left([z^{a-1}]\frac{H_*(z)}{1-Xz+z^2}\right)
 \left([w^b]\frac{E_*(w)}{1+Xw+w^2}\right).                 \tag{1}
\]

Here is a derivation. The GL hook series with coefficients indexed by \(z^{a-1}w^b\) is \(K=(H(z)E(w)-1)/(z+w)\) by Pieri. Use the stable Littlewood restriction rule ([Howe–Tan–Willenbring, §§2.4.1–2.4.2](https://arxiv.org/pdf/math/0311159)). In the orthogonal case the removed even-row partition inside a hook can only be a row of length \(2r\). For \(r>0\) removing a horizontal strip from a hook leaves a smaller hook, removing either zero or one box below its first row, or the empty shape when the original hook is just that row. Thus the irreducible orthogonal hook series \(K_O\) satisfies
\[
 (1-z^2)K=(1+zw)K_O+z.
\]
In the symplectic case transpose strips, obtaining \((1-w^2)K=(1+zw)K_{Sp}+w\). All series statements are through the stable degrees being used. Orthogonal restriction to the connected group causes no splitting here. Finally
\[
 \partial_{x_i}(HE)=HE\,
 \frac{(z+w)(1+zw)}
 {(1-x_i z+z^2)(1+x_i w+w^2)} .
\]
Cancellation proves (1). In particular the derivative of the irreducible character involves both corrected series.

## The coefficient map

Write \(c_j=\sum_i x_i^j/j\) for moment coordinates. Since \(n>k\) these are algebraically independent through degree \(k\). The character is a polynomial of weighted degree at most \(k\) in them (assign weight \(j\)). Consequently
\[
 Q(X)=\sum_{j=1}^k \frac{\partial\chi}{\partial c_j} X^{j-1}.
\]
Indeed evaluation at all the \(x_i\) suffices. By (1), \(Q\) has degree \(k-1\) with leading coefficient \((-1)^b\), and only depends on \(c_1,\ldots,c_l\). By symmetry of mixed derivatives every coefficient of degree at least \(l\) is constant. In particular the degree \(k-2\) coefficient is zero. This also follows by multiplying (1), since the two next-to-leading ratios are \([z]H_*\) and \(-[w]E_*\), which cancel.

The coefficient map from these \(l\) moments to the \(l\) lower coefficients of \(Q\) has **finite fibers**. Factor \(Q\) into two polynomials with the specified degrees and leading coefficients. There are only finitely many ways. Either longer factor determines all the first \(l\) coefficients of its series successively, by the triangular expansion of its denominator. Taking logarithms then gives \(c_1,\dots,c_l\) triangularly, the new coefficient of each moment being nonzero. Thus the map is dominant and generically étale, and inverse images of loci of dimension at most \(d\) have dimension at most \(d\). Equivalently, the moment Hessian
\(S=(\partial^2\chi/\partial c_i\partial c_j)_{1\le i,j\le l}\)
is generically invertible. It need not be invertible everywhere.

## Excluding divisorial components with constrained moments

Remove the conical hyperplanes \(F_i=0,F_i=\pm F_j\). The \(x_i\) are distinct and avoid \(\pm2\). Put
\[
 T=XQ+(X^2-4)Q',\quad D=\operatorname{diag}(T(x_i)),\quad
 u(X)=(1,X,\ldots,X^{l-1})^t,\quad V_{ij}=y_i x_i^{j-1}.
\]
The logarithmic derivative of \(F\), a symmetric matrix, is
\(D+V S V^t\). The moment projection is smooth here by Vandermonde. A critical divisor failing to dominate moment space must therefore fill an open subset of fibers above a hypersurface of moments. We exclude this possibility without dividing by \(\det S\).

Fix a general moment tuple on that hypersurface. The monic polynomial \(f=\prod_i(X-x_i)\) has exactly its first \(l\) coefficients after the leading one prescribed. Its remaining coefficients vary freely. At a general point \(D\) is invertible since no root of \(T\) is forced. Write the fixed symmetric matrix \(S=B_0 S_0 B_0^t\) with \(B_0\) of full column rank and \(S_0\) invertible. Rank zero cannot give a singular derivative. By the determinant lemma singularity is equivalent to singularity of
\[
 K=S_0^{-1}+B_0^t
 \left(\sum_i\frac{x_i^2-4}{T(x_i)}u(x_i)u(x_i)^t\right) B_0 .
\]
Suppose \(K\) is generically singular in the free coefficients. Choose a nonzero rational kernel vector \(v\). Differentiating \(v^t K v\) in those coefficients kills the derivatives of \(v\). Thus holding the nonzero polynomial \(A=u^t B_0 v\) fixed at a general point, the differential of
\[
 \sum_i \frac{(x_i^2-4)A(x_i)^2}{T(x_i)}
\]
vanishes under all these variations.

The polynomial part of the summand as a function of \(X\) has degree at most \(2l-k\le l\), so its sum is fixed by the moments. The sum of its proper fraction part is minus the sum of residues of that fraction times \(f'/f\,dX\) at roots of \(T\). At each root of multiplicity \(m\) the \(m\)-jet coefficients through order \(m-1\) of \(f'/f\) vary independently. Indeed prescribe the value of \(f\) nonzero and its next \(m\) coefficients. All these prescriptions cost at most \(2k\) coefficients and \(n-l\ge2k\). Therefore stationarity forces
\[
                        T\mid (X^2-4) A^2.                  \tag{2}
\]

This costs at least two conditions on the \(l\) moments. For clarity, let \(d\) count the distinct roots of \(T\) away from \(\pm2\). Each must be a root of \(A\), hence \(d\le l-1\). Fix the multiplicity pattern, including endpoint multiplicities. The coefficient of \(X^{k-1}\) in \(T\) vanishes, so when \(d>0\) there is one nontrivial linear relation on the \(d\) root positions. These polynomials have dimension at most \(l-2\). When \(d=0\) there are finitely many possibilities, sufficient for \(l\ge2\). For \(l=1\) the only genuine hook is \((2,1)\), so \(k=3\) and three roots at the endpoints cannot sum to zero. The map from \(Q\) to \(T\) is injective by the leading term on every degree. Apply the finite-fiber result and the claimed codimension follows. This contradicts the hypersurface assumption, excluding every such critical divisor.

## General moments and the fold calculation

It remains to work over general moments. Here \(S\) is invertible and \(Q\) is general with the indicated fixed upper coefficients. Both \(Q,T\) are squarefree and avoid the endpoints, and they have no common root. Indeed \(Q\) has a free constant. For \(l\ge2\) the varying part of \(T\) contains \(X\) and \(2X^2-4\), without a common zero, giving generic simplicity in characteristic zero by Bertini on the affine line. For \(l=1\) use \(Q=-X^2+c\) with \(c\) general. Common roots are excluded by the derivative formula.

For a projective kernel direction \([v]\), define \(A(X)=-u(X)^t S V^t v\). Then
\[
 v_i T(x_i)=y_i A(x_i).
\]
We give the dimension details since \(l\) differs from the number used for a single row or column.

* If \(A=0\), the vector is supported on \(h\) of the roots of \(T\) and satisfies \(l\) independent vanishing moments there if nonzero (in particular \(h>l\)). Fixing the moments, the \(h\) coordinates are fixed up to finite choices. The other root polynomial has its first \(l\) coefficients prescribed. Including the projective vector gives dimension at most \(n-h-l+h-l-1=n-2l-1\), too small after restoring \(l\) moment parameters.
* Otherwise use \([A]\) as \(l-1\) parameters and fix a scale. Let \(j=\deg\gcd(A,T)\le l-1\). This costs \(j\) conditions since \(T\) is simple. If \(h\le j\) coordinates are on those roots, temporarily fix their corresponding vector entries. On the remaining coordinates \(v_i y_i=(x_i^2-4)A(x_i)/T(x_i)\). The equation specifying \(A\) prescribes all \(l\) moments \(V^t v\). For the complementary root polynomial these impose \(\min(l,k-j)\) independent equations if consistent. Indeed polynomial parts of the rational summands have degree at most \(2l-k\), hence known sums. Residues give independent jet coordinates at the \(k-j\) remaining poles, paired with the evaluations of \(1,X,\ldots,X^{l-1}\). Evaluation has the stated Vandermonde rank. The complementary polynomial has \(n-h-l\ge2(k-j)\) free coefficients. Including all parameters and restoring the \(h\) entries, the dimension bound is
\[
 l+(l-1-j)+(n-h-l)+h-\min(l,k-j)
 = n-1-\min(j,k-l).
\]

Thus on every divisorial kernel component \(j=0\), \([A]\) is general over the moments, and the projective kernel is generically a point. The incidence is smooth there by the independent jet equations in étale coordinates (including the coordinate ordering and the signs of the \(y_i\)). Eliminating with a nonzero minor of corank one identifies it locally with the determinant scheme. In particular that scheme is generically reduced. Each \(x_i\) is transcendental over the moment and projective \(A\) parameters. When \(n-l>2k\), \(f+cT^2\) preserves the needed leading coefficients and jets and moves every root.

At equality \(n-l=2k\) that particular variation would change a fixed coefficient. Instead fix the ratios \(h_r=f'(r)/f(r)\) at the simple roots of \(T\). For each such root define
\[
 g_r(X)=\left(1+\left(h_r-2\sum_{s\ne r}\frac1{r-s}\right)(X-r)\right)
          \prod_{s\ne r}(X-s)^2 .
\]
Then \(f+c g_r\) has the right leading coefficients and preserves every ratio. All the required moment equations use only these ratios and the fixed leading coefficients. At a common zero \(x\) of the variations outside \(T=0\), every \(h_r\) would be forced to equal \(2\sum_{s\ne r}(r-s)^{-1}-(x-r)^{-1}\). These tuples have dimension at most one. At fixed general parameters the compatible ratios vary in an affine space of dimension \(k-l\ge2\), by the rank calculation above and free interpolation. General points on every divisorial component avoid the smaller locus, by the same dimension count. Thus some allowed variation moves each root, as needed.

Now take a general point of any nonconical branch divisor. The [escape hyperplane argument](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md) gives finiteness in a neighborhood of this general point. Generic separability on the critical divisor and the simple determinant give ordinary folds, all with the same projective kernel as it is the target normal. Compare any two critical inverses with this normal as in the [signed moment argument](SIGNED_STABLE_MONODROMY.md). The coordinate pairs \((F_i^2,v_i/F_i)\) give the same samples of the two curves parametrized by
\[
 \left((X^2-4)Q(X)^2,\ \frac{A(X)}{T(X)Q(X)}\right).
\]
Distinct curves would have finite intersection over the combined parameter field with a relative normal scale. This would bound the target dimension by \(2(l+l-1)+1=4l-1<n-1\). Each curve parametrization is birational by the coprime degrees \(2k,2k-1\). A reparametrization fixes infinity and preserves the two odd-multiplicity zeros \(2,-2\) of the first function. Thus it is \(X\mapsto\eta X,\ \eta=\pm1\). No sample coordinate can be exceptional for the parametrization since it varies over its parameter field. Comparing the leading coefficient of \(Q\) and the \(F_i\) gives
\[
 \tilde x_i=\eta x_i,\qquad \tilde y_i=\eta^{k-1}y_i .
\]
In C and D these possibilities give precisely the symmetries already listed.

In B the negative sign is impossible at general moments. Indeed as polynomials of the \(x_i\), \(\chi\) has nonconstant homogeneous terms of both degrees \(k\) and \(k-1\). To see the latter, first take the GL hook character on the vector eigenvalues. At \(t_1=\cdots=t_n=R\) the coefficients of \(R^k\) and \(R^{k-1}\) are strictly positive by tableaux on the \(n\) positive-weight letters, respectively including the additional weight-zero letter once. Correction terms in the restriction remove at least two boxes, so cannot alter them. Since \(x_i=R+R^{-1}\) this detects both homogeneous components. An identity \(Q_{-x}(-X)=(-1)^{k-1}Q_x(X)\) at general moments, where subscripts denote the tuples defining coefficients, would contradict this by differentiation. Negation transforms the moment tuple by \(c_j\mapsto(-1)^j c_j\), so the argument really does exclude coincidence along a general point of each relevant divisor.

We have a single orbit of folds at each general nonconical branch. Apply the [conical inertia theorem](CONICAL_INERTIA_THEOREM.md). As in the single-row case this proves the stated ordered groups. The exact degree algebra in the [signed note](SIGNED_STABLE_MONODROMY.md) carries over by using (1) for \(Q\). The separate treatment of central totals on lifts is essential. The result here does not infer them from A-type behavior.

## Why hooks matter

The coefficient map is generically invertible on tangent spaces but can lose rank on special moment loci. Simply dividing the kernel equations by its determinant would discard entire candidate critical divisors. Equation (2) is a way to control them using the full moment Hessian, including its singular specializations. The argument works more generally for signed moment gradients having a finite-fiber lower coefficient map, a constant nonzero top, the root constraints used in (2), and the generic simplicity hypotheses. An arbitrary nonhook has no full-cycle term in its leading Schur character, so one cannot silently set the degree of \(Q\) to the tensor size minus one. The highest **varying** coefficient and its vanishing locus become a new issue.
