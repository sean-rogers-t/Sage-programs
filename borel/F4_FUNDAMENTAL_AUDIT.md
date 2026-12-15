# Independent review of the middle fundamental weights of \(F_4\)

I recover both degrees and both reduced affine branch degrees in the [fundamental-weight proof](F4_FUNDAMENTAL_MONODROMY.md). Here the intersection computation stays on the original toric variety, using the residual curve in a complete intersection. This gives a check independent of weighted exceptional-divisor arithmetic. I also checked finiteness, geometric irreducibility of the critical locus, and separation by the limiting normal. This is an internal proof and reproducible audit. For the trace construction and convention see the sources in the main note.

| Bourbaki node | normalized volume | finite degree | distinct places at infinity on the general inverse line | affine branch degree |
|---|---:|---:|---:|---:|
| 2 | 5568 | 4992 | 1536 | 21696 |
| 3 | 1392 | 1128 | 528 | 4872 |

## Character and face checks

The [independent script](tools/audit_f4_fundamental.py) runs with Sage's Python and builds the weight tables by exterior squares. The two identities are
\[
 V_2=\bigwedge^2 V_1-V_1,\qquad
 V_3=\bigwedge^2 V_4-V_1
\]
in the representation group. Indeed the adjoint occurs by the bracket in the first, and by the faithful Lie action preserving an orthogonal form in the second. The asserted highest weight occurs in each exterior square by wedging highest and adjacent extremal vectors for the marked simple root. It is distinct from the adjoint. Weyl dimensions \(1274,273\) leave no further summand. The script uses the 48 roots plus four zeroes for \(V_1\), and 24 short roots plus two zeroes for \(V_4\).

For precision one may establish orthogonal type directly. A nondegenerate invariant bilinear form exists by self-duality. For the longest Weyl element \(-1\), take its usual representative in the normalizer given by the simple-root representatives along a reduced word. Its square is the product of positive coroots evaluated at \(-1\), hence central and here the identity. This representative interchanges the two opposite highest-weight lines. They pair nontrivially by torus invariance and nondegeneracy, so the form is symmetric.

Use the simple root order in the main note. For its three \(C_3\) vectors \(\beta_i\) one has
\[
 \alpha_4=\beta_1-\beta_2,\quad \alpha_3=\beta_2-\beta_3,\quad
 \alpha_2=2\beta_3 .
\]
This checks both the frame and the even-sum lattice index. The two \(C_3\) leading characters verified directly on that étale cover are \(E_3+E_1\) and \(E_2+2\). The pinning check in the main proof is complete. Direct polytope enumeration confirms the facet heights, normalized volumes, 96 triangular and 144 quadrilateral ridges, and saturation for every pair of normals at a ridge. Thus the needed open subset of the toric fourfold \(X\), through codimension two in the orbit stratification, is smooth. The edges and triangular faces carry simplex sums. Each quadrilateral is shared by the two different facet types. Its character is a translated vector pentanomial with middle coefficient one (node 2) or a product of two binomials (node 3). The latter has just the ordinary crossing on the actual two-dimensional orbit, as seen in the cube coordinates below.

Write \(D\) for the ample toric divisor, \(B,C\) for the sums of the 24 facets of each type (\(B_3,C_3\), respectively), so \(K_X=-B-C\) as a Weil class. In particular
\[
 D^4=(5568,1392),\qquad K_X D^3=(-1536,-624)
\]
in order of the two nodes. These follow by summing height times normalized facet volume and minus normalized facet volume, respectively.

## Actual lattice coordinates at the base

Use \(x,y,w\) with characters \(e_2,e_3,e_4\), and \(z\) with character \(-\alpha_4\). This is an integral basis. At a \(B\) facet write
\[
 z^h(xyw)^{i-4}\chi=f+z g+z^2 j+\cdots=Q,\qquad
             h=6-i,\quad i=2,3.
\]
The four gradient sections in this trivialization may be taken as
\[
         h Q-zQ_z,\qquad (4-i)Q+x Q_x
\]
and the analogues for \(y,w\). All use the *original* gradient. The constant section has divisor \((6-i)B+(5-i)C\).

For node 2 the twelve bases per \(B\) facet are represented up to permutation by
\[
 x=-1,\qquad y+y^{-1}=w+w^{-1}=1 .
\]
Here \(f=E_2+E_1+3\) in the ordinary reciprocal sums. Its Hessian in \(x,y,w\) is nonsingular, with \(f_{xx}=-6\) and \(f_{xy}=f_{xw}=0\). The exterior-square calculation gives \(g=g_y=g_w=0\) and
\[
          g_x^2/6+2j=-1/(2yw)\ne0 .
\]
Indeed solve the three angular gradient sections for displaced angular coordinates as functions of \(z\). The \(x\) displacement starts \(g_x z/6\), the others have zero linear term. Substitution into \(4Q-zQ_z\) gives exactly this displayed coefficient at order two. Thus the ideal consists of three regular parameters and \(z^2\).

For node 3 we get
\[
 f=(1+x)(1+y)(1+w),\qquad g=E_2+2E_1+5 .
\]
On the line \(x=y=-1\), \(g=1-2(w+w^{-1})\). Apart from the triple \(w=-1\), taking transverse derivatives in \(x,y\) gives both corresponding angular directions in the four-dimensional gradient space. Modulo those, the derivative in \(z\) is the pair
\[
           \big(2g,\ g+w g_w\big)
              =\big(2-4(w+w^{-1}),\ 1-4w\big).
\]
It defines a degree-two map on the line with no simultaneous zero, including both endpoints after the appropriate trivialization. At \(w=\infty\) use the second parameter \(1/w\) and multiply the scaled sections by \(1/w\). At \(w=0\) use parameters \(w,z/w\). These are the primitive smooth charts, since the adjacent \(C\)-normals measure respectively the \(w\)-exponent and the \(B\)-height minus that exponent before trivializing. In each chart the two angular directions persist. The resulting base ideal along the smooth part is the reduced ideal of the line.

At the triple use \(a=x+1,b=y+1,c=w+1\). The ideal is
\[
                     (ab,ac,bc,z).
\]
In fact the radial section has coefficient ten at \(z\), while the three angular sections recover the three products after taking out that column. Nakayama gives the identity. Thus the entire base is reduced for node 3, a union \(Z\) of 24 disjoint triples of lines. Each \(B\) facet is the projective cube and the lines have degree one there.

These ideals already check affine properness. At a boundary point the constant section belongs to the maximal ideal times the gradient ideal. This holds also at endpoints because it contains the third power of the local \(B\)-parameter there. Away from the base the assertion is immediate. Every arc from the torus to the boundary therefore has at least one unbounded affine gradient coordinate, by comparing orders. Properness follows by the graph closure in the projective compactification. The affine map is finite and dominant (its derivative at the identity is nonsingular).

## A general inverse line without weighted blowups

Take three general hyperplanes cutting a line in the projective target. Their common pullback \(V\) on \(X\) contains the fixed base. The moving part \(R\) is the inverse line closure from the torus. No extra curve appears at infinity. Indeed away from base the general target direction avoids images of all orbits of dimension at most two. On open facets the angular map is dominant and generically étale. For instance its affine chart is the vector of tangential logarithmic derivatives divided by the positive face sum, up to constant coordinate changes. Its derivative on the positive torus is a positive definite covariance matrix, since the face weights affinely span. Consequently there are only transverse points on those open facets away from base.

Bertini gives smoothness of the moving part away from base, and all relevant intersections lie in the smooth locus of \(X\). In particular \(V\) is a proper complete intersection there. We check its remaining local structure next. Write \(g_a\) for arithmetic genus, allowing disconnected curves. Adjunction gives
\[
             2g_a(V)-2=(K_X+3D)D^3=
                \begin{cases}15168&i=2,\\3552&i=3.\end{cases}
\]

### The 288 isolated double base ideals

Three general sections solve the three regular parameters in terms of \(z\) at each such point. Thus \(V=R\) is smooth even here, and meets the boundary once transversely. On \(R\) the sections have common vanishing order two by the ideal description. Therefore the finite map to the line has degree \(D^4-288\cdot2=4992\). The number of distinct places at infinity is
\((B+C)D^3=1536\), including those through the base.

### The 72 lines

Off the triples the general target direction belongs to the span of the three normal derivatives exactly at the two simple solutions of the degree-two ratio above on each line. They avoid endpoints and triples for a general direction. Here is a local justification of the resulting contact. The three pulled-back hyperplanes, modulo the square of the line ideal, form a matrix on three normal parameters. Off its determinant zero they cut the line alone. At a simple zero the matrix has rank two. Eliminate two variables, leaving the last equation equal to the last transverse variable times a factor with nonzero derivative along the line. Thus the residual curve is smooth and meets the line in length one. Its \(B\)-parameter has order one because the kernel direction uses the radial derivative column with nonzero coefficient. Indeed the general target direction is outside the two angular directions.

At each triple use weight two for \(z\) temporarily just to read leading terms. The four leading sections are an invertible linear recombination of \(z,ab,ac,bc\). Three general hyperplanes first eliminate \(z\), leaving two quadrics to lowest ordinary order in \(a,b,c\). They are two independent general combinations of \(ab,ac,bc\). Their plane intersection consists of four reduced points, the three coordinate directions and one further direction with all coordinates nonzero, as one sees by taking ratios of the three products. In particular the leading forms are a regular sequence. The ordinary point blowup in the three angular variables gives exactly four smooth branches with these directions by the implicit function theorem on its charts. Three branches are the axes already present. On the residual one \(z\) has order two since the general kernel of the original three-by-four matrix has all entries nonzero. The local intersection \(R\cap Z\) has length two, by restricting the base ideal to that branch. This also explains why counting one per branch contact at the triple would give an incorrect degree.

This proves \(V=R\cup Z\) scheme-theoretically. Equivalently the complete intersection is generically reduced with no embedded points. The total fixed length on \(R\) is
\[
               l=72\cdot2+24\cdot2=192.
\]
An independent check uses linkage inside this Gorenstein curve. The ideal of \(R\) in \(V\) identifies with the ideal of \(R\cap Z\) in \(Z\), and also with the annihilator of the ideal of \(Z\). Thus duality gives \(\omega_Z\) as this ideal tensored with \(\omega_V|_Z\). We have \(\chi(\mathcal O_Z)=72-2\cdot24=24\) because a tuple on each triple of axes need only agree at the origin. On each line \(C\) has degree two from the endpoints, and \(B\) degree \(-1\) since \(D=3B+2C\) has degree one. Therefore
\[
 l=(K_X+3D)Z+2\chi(\mathcal O_Z)=144+48 .
\]

Now the degree of \(R\) over the target line is
\[
                D^4-DZ-l=1392-72-192=1128 .
\]
The Euler characteristic sequence for the union gives
\[
                2g_a(R)-2=3552+48-2l=3216 .
\]
The intersection numbers \(BR=144+72=216,\ CR=480-144=336\) count all points at infinity with the respective boundary multiplicities. No point is common to both counts. Every contact has order one except the 24 triples of order two. Hence there are \(216+336-24=528\) distinct places.

### Hurwitz

For a smooth general inverse line of degree \(m\) with \(s\) distinct places over infinity, total ramification over infinity is \(m-s\). Subtracting in Riemann–Hurwitz gives
\[
          2g_a(R)-2+m+s=21696,\quad 4872
\]
in the two cases. This is the degree of the reduced affine branch provided that a general affine branch value has one simple ramification point, checked below.

As a convention check on the other computation, the weights \((2,2,2,1)\) are primitive but fail well-formedness. On the coarse exceptional space, isomorphic to ordinary projective three-space by the second Veronese, the weighted hyperplane class used in rational intersection theory is half the ordinary hyperplane class. Thus its cube really is \(1/8\), and the numerical count in that method survives this distinction.

## Independent critical and normal checks

The script uses prime \(503\), the other facet orbit, and exterior-square weights. Vary the first half-coordinate multiplicatively, which on the actual torus means the primitive cocharacter \(2e_1\). For the determinant it attains irreducible full widths \(32,24\), respectively. A second specialization gives a smooth rational zero in each reduction. This suffices for geometric irreducibility by the [full-width argument](EXCEPTIONAL_GAUSS_WORK.md). To see the mechanism, at most one irreducible factor over the prime field can have positive width along any orbit direction. The specialized total width is maximal, so no degree loss of any factor is possible. For two nonunit factors with respective nonzero exponent differences \(v,w\), the quadratic \((u\cdot v)(u\cdot w)\) would then vanish on the entire orbit. Orbit squares span the symmetric square, so such a splitting is impossible. Here differences are taken over the rational exponent lattice. A smooth rational point prevents a nontrivial geometric splitting by Frobenius transitivity. Finally any characteristic-zero splitting specializes without width loss in the same directions by the determinant bounds, after separate primitive scaling of the factors in a valuation ring. This checks reducedness too.

For the normal test use the axial notation of the main proof. Its half-coordinate cover has degree eight, with deck group the even sign changes. Normalizing pinned tail coordinates using that group does not change the target or its kernel direction. For three free tail entries instead of ordinary elementary coordinates the script uses
\[
 u^2+v^2+w^2,\qquad u^2v^2+v^2w^2+w^2u^2,\qquad uvw .
\]
The character is polynomial in these coordinates and \(x\), since exponent parities agree and tail permutations preserve the weight set. The three-coordinate Jacobian is, up to sign, four times the Vandermonde in the squares. It is invertible even when one letter is zero if the squares are distinct. For a coincidence of squares, two entries can be made equal using a sign change compensated by the axial sign as necessary. A single merged chart \(u,u,v\) covers all such coincidences, including a triple. Vanishing of free derivatives implies vanishing of merged derivatives, which suffices for exclusion.

The exact ideals of necessary conditions \(j=0\) and vanishing free derivatives of \(f,f_x\) on the one-free and distinct-square charts are unit. On the two-free and merged charts the independent coordinates both vanish and the following univariate restrictions remain, up to scalar.

| node | two free | merged, all free |
|---|---|---|
| 2 | \(12x^4-47x^2+22\) | \(36x^4-185x^2+154\) |
| 3 | \(x^2-2\) | \(x^2-2\) |

In each case the squared output is excluded by substitution into the axial special value's minimal polynomial. On the fully pinned chart the axial squared value has degree equal to the degree of the separable irreducible axial Hessian entry. It therefore separates its roots. The nonsquared output then selects the actual point after sign normalization. The transverse nonvanishing tests and axial simple root in the script give the claimed ordinary fold (the mixed Hessian entries vanish on this chart, and the transverse diagonal entries are nonzero).

Finally uniqueness here needs only separation among critical points with the specified normal. If a general branch value had another critical preimage, approach the special fold along its smooth local image in the dense general locus. Finiteness gives a limiting competitor. Shared normals by symmetry of the logarithmic Hessian force the limiting kernel to contain the axial direction even at a worse critical point. The competitor cannot converge to the chosen point because the critical germ of a fold is locally embedded in the target. This contradicts the elimination. Thus the Hurwitz counts above give the reduced affine degrees. Normal generation by meridians, transitivity and regular semisimple comparison give the symmetric groups on all three bases as asserted in the main proof.
