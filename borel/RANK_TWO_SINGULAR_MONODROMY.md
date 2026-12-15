# Rank-two vertices whose edge roots fail to generate the root lattice

## Result

This completes the singular polygon cases omitted by the [root-basis vertex argument](RANK_TWO_VERTEX_MONODROMY.md). Use the complex geometric inverse group of the Springer–Cayley map, with its torus restriction written as the logarithmic gradient of the character. Target rescalings below are invertible. The effective lattice equals the root lattice \(Q\) in both families.

* In type \(B_2\), take highest weight \(d\omega_1=d e_1\) with \(d\ge2\), a multiple of the five-dimensional vector weight. On the effective torus the degree is \(N=4d^2\) and the group is \(S_N\). On Spin the degree is \(2N\). The group on the \(N\) translation pairs is all permutations, and on individuals it includes precisely the even sets of flips, giving \(\ker(C_2^N\to C_2)\rtimes S_N\), with the arrow denoting sum. The case \(d=1\) has independent quadratic inversions and is covered by the [vector calculation](VECTOR_AND_SHORT_ROOT_MONODROMY.md).
* In type \(G_2\), take highest weight \(d\omega_2=d\theta\), \(d\ge1\), with \(\theta\) the highest long root. The degree is \(N=18d^2\) and the group is \(S_N\). The first member is the adjoint character.

The groups in both assertions hold over the marked Cartan, its Weyl quotient, and the Lie algebra. These are project deductions, with no priority claim. We use standard extremal weight strings, the Weyl character formula, the elementary toric compactification and the [explicit torus formula](https://arxiv.org/abs/1701.01538). The new step needed for these polygons is the separation of coincident vertex exchanges by the second character layer.

## Reduction to exchanges near a vertex

The weight polygon is a square or regular hexagon. The incident root steps at a vertex have index two or three in \(Q\), respectively. They are individually primitive. Every edge has length \(d\) in \(Q\). Its positive height in the primitive normal lattice is \(d\) in type B and \(3d\) in type G, as follows by taking the determinant of adjacent vertices in a root lattice basis and dividing by \(d\). Summing length times height gives the stated normalized area.

As in the root-basis argument, the vertices are nonzero and every edge character is a monomial times \(S_d(x)=1+x+\cdots+x^d\) in its primitive coordinate. This gives a finite toric compactification of the map to \(\mathbb P^2\), of degree the normalized area. The angular map on an open edge is projectively equivalent to
\[
 p_d(x)=xS_d'(x)/S_d(x).
\]
For clarity we recall how to use the radial criterion from that argument.

1. Mark inverse points above a generic direction very near infinity. Joining labels by all actual isolated transpositions gives a graph whose components are permuted by continuation. A radial meridian cycles through the radial lifts over each angular inverse. After contracting its cycles it suffices to join the two angular endpoint labels at every vertex. Indeed the simultaneous angular continuations of those links connect *all* labels by angular separation and the connected polygon boundary.
2. Therefore the radial meridian is transitive on the components of the original swap graph. Every radial cycle meets every such component. For every direction there exists an unramified angular inverse in some open edge torus, by the length argument in the radial criterion. In brief, for \(d\ge3\) one ordinary double inverse always leaves simple inverses, and an endpoint direction also has simple interior inverses. For \(d=2\) the two exceptional directions in each edge frame are real irrational, and their Weyl orbit cannot fit into two directions. For \(d=1\) here we have a hexagon and can avoid endpoint vertices. Over a disk of directions about this étale angular inverse, all its radial lifts remain étale at small nonzero inverse radius.
3. Every affine branch curve meets infinity upon closure. Transporting such a radial cycle to a nearby general transverse disk shows its inertia fixes one point in *each* component. Affine meridians normally generate, so transitivity of the whole cover forces the swap graph to be connected. This proves symmetry. This argument only needs the isolated vertex swaps supplied below and does not assume simple generic ramification on every affine branch.

Here is an independent check of angular separation for these polygons. For \(d\ge2\) put
\[
 \Delta(p)=\operatorname{Disc}_X(XS_d'-p S_d).
\]
The Riccati identity for \(p_d\) in the root-basis proof gives \(2d-2\) distinct simple branch values, none at \(0,d,\infty\). Hence these are all the zeros of this discriminant, which has degree at most \(2d-2\). In fact
\[
 \Delta'(0)/\Delta(0)=d+1+6/d.
\]
To verify it, put \(f_p=XS_d'-p S_d\). Logarithmically differentiating the Vandermonde gives \(-(2d-2)/d\) from the leading coefficient and \(\sum x' f_0''(x)/f_0'(x)\) from the roots at zero parameter. The root \(x=0\) contributes four. At a root of \(S_d'\), successive differentiations of \((X-1)S_d=X^{d+1}-1\) give
\[
 x'=(x-1)/d,\qquad
 f_0''(x)/f_0'(x)=(d+1)/x-3/(x-1).
\]
Summing uses \(\sum 1/x=-2\) over these \(d-1\) roots. Thus the mean reciprocal branch value is negative. In the neighboring frame based at the same vertex the direction coordinate changes by \(v=b p/(p-a)\), with \(a,b>0\) the vertex coefficients in its incident root basis. This would turn the mean reciprocal positive. Consequently the two branch sets differ. Their degrees are equal and each angular group is \(S_d\), since individual simple swaps generate transitively on the connected rational cover. An isolated meridian on one edge and its conjugates thus generate that entire symmetric factor independently, and likewise for the other edge. This proves the required connectivity after angular continuation. For \(d=1\) there is only one label per edge after contracting radial cycles.

## The first two layers from roots

At the highest vertex choose nonzero torus variables \(u,a\). We now reuse \(a\) for the tangential variable. In type B put \(t^{e_1}=u^{-1},\ t^{e_2}=a\). In type G write \(\alpha,\beta\) for short and long simple roots with \(\theta=3\alpha+2\beta\), and put
\[
 t^\alpha=a^{-2},\qquad t^\beta=u^{-1}a^3.
\]
In the second presentation identify \((u,a)\sim(-u,-a)\). The index-two relation is exact since the displayed exponents span the parity sublattice. Put \(s=1,m=d\) in B and \(s=3,m=2d\) in G. The two incident inward monomials are \(x=u a^s,\ y=u a^{-s}\). Approaching the vertex means \(x,y\to0\). Indeed the normal toric chart is generated by the lattice monomials in the cone between these rays. Every such nonconstant monomial tends to zero with \(x,y\).

Write
\[
 \chi=u^{-m}(1+uH(a)+u^2K(a)+\cdots),\qquad D=a\partial_a.
\]
The layers are
\[
\begin{array}{c|c|c}
 &H& K\\ \hline
 B,\ d\ge2&1+a+a^{-1}&\operatorname{Sym}^2 H\\
 G,\ d\ge2&a^3+a+a^{-1}+a^{-3}&\operatorname{Sym}^2 H+1\\
 G,\ d=1&a^3+a+a^{-1}+a^{-3}&(a+a^{-1})^2
\end{array}
\]
with \(\operatorname{Sym}^2 H=(H(a)^2+H(a^2))/2\).

Here is one derivation. Grade each root by its coefficient of the simple root at the nonzero Dynkin label, namely \(e_1-e_2\) in B or \(\beta\) in G. In the Weyl character numerator after extracting the highest monomial, all terms outside the grade-zero Levi Weyl group begin at grade at least \(d+1\). Along a reduced word the difference from the shifted highest weight is a sum of positive prefix roots weighted by the corresponding simple Dynkin labels of \(\lambda+\rho\). The first occurrence of the distinguished reflection contributes its label \(d+1\) times a root of grade one. The grade-zero numerator cancels exactly the Levi denominator, since the highest weight is trivial on that coroot. Thus through grade two for \(d\ge2\) we just expand the reciprocal remaining root factors. Roots of grade one have precisely the indicated tangential exponents. Only G has an extra root of grade two, with tangential exponent zero. For \(d=1\) in G use the roots and two zero weights of the adjoint module directly.

## The local exchanges

Use radial output \(F_R=-u\partial_u\chi\) and tangential output \(F_T=D\chi\). Fix \(F_R=m\epsilon^{-m}\) and let \(\eta=mF_T/F_R\). For bounded nonzero \(a\) away from the poles choose a phase \(r=\zeta\epsilon,\ \zeta^m=1\), i.e. the solution with \(u/r\to1\). In type G use just one phase from each pair of opposite signs, consistently with the lattice identification. Inversion transports the opposite vertex by negating both outputs, so it uses \(r^m=-\epsilon^m\) with the same angular ratio. Implicit expansion gives
\[
 u=r+\frac{m-1}{m^2}Hr^2+O(r^3),\qquad
 \eta=r h(a)+r^2 k(a)+O(r^3),
\]
\[
 h=DH,\qquad k=DK-(1-1/m)^2 Hh .
\]
At a simple critical point \(a_0\) of \(h\) on \(\mathbb C^*\), the nearby critical value has precisely these two terms evaluated at \(a_0\), since the first derivative already vanishes.

For bounded \(v=\eta/\epsilon\) this description exhausts all inverses approaching the vertex. The normalized radial unit is \(1+O(M)\) for \(M=\max(|x|,|y|)\), so \(|u|\sim|\epsilon|\). Every term in relative grade \(j\) is \(O(M^j)\), since its exponent lies between the two bounding rays. If \(|a|\to\infty\), then \(\eta\sim s x\), contradicting bounded \(v\). If \(|a|\to0\), then \(\eta\sim -s y\), likewise impossible. Thus one may use compact annuli in \(a\).

**Type B.** The limit function \(h=a-a^{-1}\) has the two simple stationary points \(a=\pm i\), with values \(\pm2i\). Here \(H=1,\ DK=h\), so \(k=(1-(1-1/m)^2)h\ne0\). Equality of leading critical displacements at distinct germs forces opposite phases and opposite \(h\). This can occur at the same vertex for even \(d\), or at the opposite vertex for odd \(d\). In either case the second terms are opposite and nonzero. All exchanges separate. In the omitted vector case the actual \(K=1\) makes this correction vanish. Replacing that small representation by the unrestricted root product would give a false answer.

**Type G.** Write \(c=a+a^{-1},\ w=a-a^{-1}\). Here
\[
 H=c^3-2c,\qquad h=(3c^2-2)w,\qquad Dh=c(9c^2-26).
\]
All six stationary points are simple. At \(c=0\) the values \(\pm4i\) occur once each. At \(c^2=26/9\) the values \(\pm20\sqrt{10}\,i/9\) occur twice each. The two absolute values differ. Since \(m\) is even, opposite vertices cannot give equal leading displacements. Within one vertex, opposite phases already describe the same chart after negating \(a\). For a fixed phase the only genuine collisions are \(a\) and \(-1/a\) at the double values. There the second coefficient is
\[
 k=c w\begin{cases}
 14/27,& d=1,\\
 10/27+(1-(1-1/m)^2)160/27,& d\ge2 .
 \end{cases}
\]
Indeed \(Hh=(160/27)c w\) there, and \(D(H(a^2))/2=(10/27)c w\). This coefficient is nonzero and reverses sign between the two points. Again every critical value separates.

No other centers can contribute ramification to these particular exchanges. Other vertices have different directions by equal length, except the opposite vertex already checked. At open edge points above the vertex direction the coordinate \(p_d\) is \(0,d\) on incident edges and their opposites, or \(\infty\) on the two remaining hexagon edges parallel to the direction. All those inverses are étale angularly. The radial map is locally a power times a unit, so these sheets are unramified at nearby nonzero inverse radius. Finiteness exhausts the centers.

For each chosen phase the limiting map \(a\mapsto (r/\epsilon)h(a)\) is connected and finite over the affine \(v\)-line, with poles at \(0,\infty\) of order \(s\). Its monodromy is transitive on \(2s\) points. At the limit a meridian can act by several disjoint swaps. Take disjoint disks in \(v\) about the finitely many limiting values across both vertices and paths to a common regular base. The simple ramified germs persist for small nonzero \(\epsilon\), and we have just proved that each resulting small meridian is an actual individual transposition on the entire effective fiber. Their products on the disk boundaries give the original limiting permutations on each phase by continuity along compact loops avoiding ramification. Consequently the graph of actual swaps connects all \(2s\) labels of each phase. This uses the second coefficient for individual swaps even when the limiting permutation alone would have even sign.

## Matching these labels to the edges

For sufficiently large fixed regular \(v\), each phase has \(s\) labels near each pole of \(h\). They continue to the two adjacent edge endpoint germs as one passes to a small fixed nonzero \(\eta\). We justify this passage to ensure that genuine edge labels are connected.

The finite compactification separates the vertex neighborhood from all other centers over the limiting direction. In that neighborhood the inverse relation stays unramified in the overlap \(C|\epsilon|\le|\eta|\le\delta\) for sufficiently large \(C\), small \(\delta\) and sufficiently small nonzero \(\epsilon\). For a sequence tending to \((\epsilon,\eta)=(0,0)\), bounded scaled ratio outside a large disk is handled by the compact annulus argument and the finite list of limiting stationary values. For unbounded scaled ratio, \(a\) tends to a pole along a subsequence. Differentiation in \(\log a\) at fixed radial target gives \(D\log u=O(M)\), by the radial unit equation and the same finite Laurent bounds on its derivatives. Consequently \(D\log\eta\) tends to \(s\) or \(-s\) in the two regimes. This excludes ramification. At fixed small nonzero limiting \(\eta\) the vertex neighborhood instead meets the open edges, where the angular germs near their endpoints are unramified and the radial charts apply. These arguments give the asserted overlap by shrinking the neighborhoods, or by contradiction along such sequences.

On \(|a|=1\) the ratio \(|\eta/\epsilon|\) stays uniformly bounded. Increasing \(C\) therefore keeps the two groups separate throughout the continuation. At fixed small nonzero \(\eta\), \(|a|>1\) approaches the edge with \(x\) nonzero and \(|a|<1\) the edge with \(y\) nonzero. Their open angular centers are exactly the two inverse germs tending to the endpoints. Since every phase connects labels of both kinds, contracting the radial cycles supplies the required endpoint link. The count agrees with the primitive edge charts. Each side receives \(d\) labels in B, and \(d\) phases of three labels each in G. Weyl transport supplies the links around the polygon. This completes the ordered effective proof by the radial criterion.

## Lifts and checks

Only B has a central lift to consider. The [central lift argument](RANK_TWO_VERTEX_MONODROMY.md) applies because we found isolated swaps, the torus map is finite, and every general affine branch has at least one étale inverse. For a direct check on forgetting the marking write \(z_i=t^{e_i}\). The product over effective inverse points is a constant torus point since the norm of a Laurent unit is an affine unit. Compute its \(i\)-th coordinate on the wall \(F_i=0\). Flatness by finiteness and smoothness permits counting local lengths. Inverting \(z_i\) pairs nonfixed points with equal lengths. On \(z_i=-1\), the remaining output has extremes \(\pm d\) with nonzero coefficients, hence \(2d\) general simple inverses. The normal derivative there is generically nonzero since its highest remaining exponent \(d-1\) has coefficient \(-2\) from the two neighboring weights. Tangential and normal derivatives decouple by reflection. Thus the product is \((-1)^{2d}=1\) in each coordinate. Its Spin lifts are central and Weyl-fixed. The total shift stays zero on the quotient. The actual Lie algebra cover has the same group by the regular semisimple conjugation argument in the linked proof.

Run the [independent exact tests](tools/check_rank_two_singular.py) with assertions enabled.

~~~sh
sage -python tools/check_rank_two_singular.py
~~~

I checked the two displacement coefficients independently against full Weyl weight multiplicities through \(d=8\), and the angular discriminant identity by direct resultants through \(d=12\). I also obtained a single ordinary fold by direct critical-fiber ideals for \(B_2,\ d=2\) and \(G_2,\ d=1\). In the script's lattice coordinates, fix the first torus coordinate to two and take the second to be a root of the numerator of the full logarithmic Hessian determinant. In each test this gives a degree-six number field. A nonzero kernel cubic verifies the fold. At that point's actual target the full inverse ideal with its Jacobian adjoined has quotient dimension one over the number field. Thus there is no other ramified point there, even after extending scalars. These tests are independent of the vertex deformation and only check the asserted ingredients. The all-\(d\) conclusion uses the proofs above.
