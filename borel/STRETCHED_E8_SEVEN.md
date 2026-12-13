# The \(E_8\) stretch at node seven and a complete multipartite root calculation

The [exceptional separation result](STRETCHED_EXCEPTIONAL_SEPARATION.md) at \(\lambda=(m-1)\rho+m\omega_7\) in \(E_8\), \(m\ge2\), requires treating the \(E_7\) minuscule character as a proper face. We do so here. This is a project deduction using the two linked general separation arguments and standard root and character theory.

## The entire singular curve and its one vanishing-Hessian orbit

Write \(X_i\) for the basic \(E_7\) characters. With the notation of the [Gram test](STRETCHED_EXCEPTIONAL_SEPARATION.md), rational Gröbner reduction gives the following ideal for \(X_7=0,\ D X_7=0\) on the Weyl quotient:
\[
 I_7=\left(X_2,X_5,X_7,\
 X_1+(X_6+15)/6,\ X_3+5X_6/3-10,\
 X_4-5(X_6^2+6X_6-51)/12\right).
\]
Thus \(X_1\) already parametrizes the entire singular curve. Here and below assertions in quotient coordinates describe all torus orbits since the quotient is finite by the Weyl group.

Use the \(A_7\) torus with entries \(t_1,\ldots,t_8\) of product one. It covers the \(E_7\) torus. We have
\[
 X_7=e_2(t)+e_2(t^{-1}),\qquad
 X_1=(\sum t_i)(\sum t_i^{-1})-1+e_4(t).
\]
For example take \(E_7\) perpendicular to the half-sum root in the usual \(E_8\) coordinate model. Its roots are differences and the centered four-subset vectors. The \(E_8\) roots pairing to one with that root project to the two-subset vectors and their negatives after centering. These give the minuscule orbit (equivalently project the roots starting at the neighbor of the deleted node). This proves both restrictions from the adjoint and minuscule weight descriptions.

Take four copies of \(a\) and four of \(b\), with \(ab=i\). Then \(X_7=0\) since inversion permutes the two blocks up to multiplication by \(-i\). Its log gradient vanishes. It vanishes on the two internal trace-zero spaces by permutation symmetry, and in the remaining direction by varying \(a\). With \(d=(a^2+b^2)/(ab)\) one gets
\[
                               X_1=-d^2-3 .
\]
This runs through the affine line, so these are representatives for all needed orbits.

The log Hessian vanishes in the varying direction since the gradient stays zero. It is scalar on each internal space and the two scalars are opposite. Indeed along \((1,-1,0,0)\) in the first block the second derivative is
\(2a(2a+4b)-2b(2b+4a)=4(a^2-b^2)\).
This gives a fixed projective matrix except at \(X_1=-7\), so the [Hessian criterion](STRETCHED_HESSIAN_SEPARATION.md) treats the entire complement. At the exception take all entries equal to \(\zeta\), \(\zeta^2=i\). In log displacements \(x_i\), \(\sum x_i=0\), the character becomes
\[
         i\sum_{i<j}(e^{x_i+x_j}-e^{-x_i-x_j}).
\]
Its cubic term is a nonzero multiple of
\(C(x)=\sum x_i^3/3\),
since \(\sum_{i<j}(x_i+x_j)^3=4\sum x_i^3\). Its powered stabilizing root lines are exactly the 28 differences. A four-subset root has value \(\zeta^4=-1\).

## The first term inward

Take the powered radial coordinate \(u\) at the \(E_7\) facet, normalized so that lowering by simple root eight costs one radial power. Work on a finite covering chart and remove a radial monomial as in the general proofs. The normalized input \(E_8\) fundamental then has expansion
\[
     R=X_7+u\left(X_7^2-\chi^{E_7}_{2\omega_7}\right)+O(u^2).
\]
Indeed the coefficient-one roots outside the Levi have the minuscule weights just described, supplying the Weyl denominator term. For the numerator alternated by the Levi, the only additional shifted extremal weight at radial loss one is represented by the omitted reflection. It adds the neighbor label, giving \(2\omega_7\) with minus sign. To see uniqueness, use a reduced word beginning from the shifted highest weight. Each inversion crossed costs a positive integer along a positive root, in the expansion by simple-root deficits. Equivalently use left Levi coset representatives. In the shifted orbit, level one can only use one outside positive inversion of cost one, and the inversion set outside the Levi of a minimal left representative has cardinality its length.

At the scalar position this coefficient is \(21\ne0\). Indeed
\(\operatorname{Sym}^2(V_{\omega_7})=V_{2\omega_7}\oplus V_{\omega_1}\)
by the usual highest-weight tensor calculation (also checked below). The symmetric square character there is \((0-56)/2=-28\) by evaluating the basic character at the square. Subtract \(X_1=-7\).

## Scaling the normal equations

Use the [cubic face proof](STRETCHED_CUBIC_SEPARATION.md), including equations (1) and (2) there, with the single angular space \(\sum x_i=0\). The radial line of this facet is the root \(\omega_8\). Thus its nonorthogonality hypothesis holds and the projection \(v_*\) of the general limiting normal is general in this angular space. The angular limiting derivatives of the string factor are purely imaginary when there are no vanishing strings, by the same compactness argument. A common powering or rescaling of the angular frame only changes fixed constants. In the following use \(C\) exactly as written and write \(b\ne0\) for its coefficient, absorbing all common changes of scale there.

By permutation symmetry the first angular derivatives of every radial coefficient vanish at the center. With \(h=\max |x_i|\), we have
\[
 \begin{aligned}
 R&=21u+b C(x)+O(h^4+|u|h^2+|u|^2),\\
 U_{\rm ang}&=b\nabla C(x)+O(h^3+|u|h),\\
 U'_{\rm ang,ang}&=b\nabla^2 C(x)+O(h^2+|u|),\qquad
 U'_{\rm ang,rad}=O(|u| h).
 \end{aligned}
\]
The no-string case requires \(|R|=O(h^2+|u|h)\), since \(U_{\rm ang}/R\) must tend to a nonzero vector by the real regular projection. Thus \(u=O(h^2)\). With vanishing strings at deepest scale \(\delta\lesssim h\), reflection projection as in (4) of the cubic proof gives
\[
                      |R|=O((h+|u|)\delta^2).
\]
Now \(u=O(h^3)\) and \(|R|=O(h\delta^2)\). These bounds also exclude \(h=0\) identically.

Put \(X=\lim x/h\). In the no-string case the kernel equation divided by \(h\) forces
\(\nabla^2 C(X)v_*=0\).
This means \(X_i v_{*,i}\) is independent of \(i\). Since \(\sum X_i=0,\ X\ne0\), this is impossible for a general trace-zero vector (its entries and the sum of their reciprocals are nonzero).

The same contradiction excludes \(|R|=o(h\delta^2)\) with strings by the same estimates as in the cubic proof. For \(|R|\asymp h\delta^2\) and \(\delta=o(h)\) the tighter-wall argument applies unchanged. Indeed \(U/(bh^2)\) tends to zero in angular rows, so \(\nabla C(X)=0\), and \(B_0=\nabla^2 C(X)\) is symmetric, preserving each deepest root line since the corresponding two entries of \(X\) agree. The integrated reflection identity and the projection of the kernel equation give \(H_E y+L=0,\ (H_E+L')v_{*,E}=L L^t v_*\) on the deepest span, with \(H_E\) the correspondingly rescaled restriction of \(B_0\). Pairing with \(y\) gives \(L^t v_*=0\), and the zero-right-hand-side arrangement lemma gives invertibility exactly as there. Here one does not need the entire angular Hessian to be invertible.

It remains to treat \(\delta\asymp h\). All vanishing strings are then deepest. Choose common scale \(s=(R/b)^{1/3}\), and redefine \(X=\lim x/s\). The vanishing roots form a nonempty **complete multipartite graph** on the eight positions. Indeed the powered difference roots all have value one. Two positions lie in the same color if the unpowered difference takes value one, an equivalence relation since differences add. Exactly the other differences give vanishing strings. Write \(L=\nabla\log\prod_{i\sim j}(X_i-X_j)\) with each edge once. The denominators are nonzero. As in (5) of the cubic proof we obtain
\[
 \nabla C(X)+L=0,\qquad
 \left(\nabla^2 C(X)+L'-LL^t\right)v_*=0.                          \tag{1}
\]
The matrix in parentheses sends \(X\) to \(-(3+p)L\ne0\), with \(p\) the edge count. Thus it suffices to prove the first system has only finitely many solutions. This has an arbitrary-size proof.

## Finite cubic stationary systems

**Lemma.** For any nonempty complete multipartite graph on \(N\) positions, the system
\[
 X_i^2-\frac1N\sum X_j^2+\sum_{j\sim i}\frac1{X_i-X_j}=0,
 \qquad \sum X_i=0,
\]
has only finitely many solutions off its edge diagonals.

Use the affine variety where the product of edge differences is inverted. If it is positive-dimensional it has a Puiseux escape, by compactification and curve selection. With all \(X_i\) bounded, approaching a forbidden edge diagonal is impossible. The deepest inverse differences cannot cancel together, since their pairing with the common log-free displacement coefficient at that order counts the deepest edges.

Suppose now some \(X_i\) diverge. Divide by a common divergent scale to get a nonzero limiting vector. Sum the equations over groups with the same limiting entry. Internal reciprocals cancel, external ones tend to zero. Dividing by the square of the scale shows all limiting squares agree. Trace zero forces equally many of two opposite values, denoted by the two signs. Take \(a\) the exact mean in the positive group, so \(a\) diverges and the other mean is \(-a\). Write
\[
             X_i=\sigma_i a+Z_i,\qquad
             \sum_{\sigma_i=\pm1}Z_i=0\ \text{separately},\qquad
             Z_i=o(a).
\]
Then \(Z_i=O(|a|^{-1/2})\). Otherwise take a largest displacement scale \(d\) with \(|a|\,|d|^2\to\infty\). Group within each sign by equal limits of \(Z_i/d\). Sum and divide by \(ad\). Internal reciprocals cancel again and external ones are \(O(1/|d|)\) before division. Quadratic remainders are negligible, including the correction to the global mean since the two internal sums are zero. The surviving linear terms would make every \(Z_i/d\) tend to zero.

Multiply the individual equations by \(Z_i\) and sum within each sign. Internal edge terms count the internal edges \(p_\sigma\), and the other reciprocal contributions are negligible. Hence
\[
                  2\sigma a\sum_{\sigma_i=\sigma} Z_i^2
                        =-p_\sigma+o(1).
\]
Now sum the **original** equations on one sign and subtract the other sum. Only the difference of the two squared displacement sums and the crossing reciprocals remain. Multiplying by \(a\) gives
\[
                           p_++p_-=2 p_{\rm cross}.
\]
This is impossible. If color \(j\) has sign counts \(a_j,b_j\), elementary counting and equal total sizes give
\[
        p_{\rm cross}-(p_++p_-)=\tfrac12\sum_j(a_j-b_j)^2\ge0.
\]
Together the two relations would force no edges. This proves finiteness.

The lemma and (1) exclude general projected normals, finishing the last singular orbit and hence the stretched node-seven proof.

## Verification

The [exceptional checker](tools/check_stretched_exceptional.py) with its full option computes the singular-curve ideal. The [node-seven checker](tools/check_stretched_e8_seven.py) recomputes the \(E_7\) root restriction from \(E_8\), checks the symmetric-square subtraction and the pinned expansions, and verifies the graph identity independently by enumerating all eight-position color counts. The degree and number of stationary points are not used.
