# Rank two by connecting the inverses at neighboring edges

Throughout, the group is complex simple simply connected, the representation is irreducible of highest weight \(\lambda\ne0\), and monodromy is geometric. We use the logarithmic gradient \(F=D\chi_\lambda\). Trace normalization is an invertible linear target change. The effective character lattice is \(M=Q+\mathbb Z\lambda\) for the root lattice \(Q\). Write \(q=[M:Q]\), let \(P\) be the weight lattice and let \(C=(P/M)^\vee\) be the central translation kernel. Use the [vector formulas](VECTOR_AND_SHORT_ROOT_MONODROMY.md) separately for the four- and five-dimensional vector models in rank two.

## Theorem for vertices smooth in the root lattice

Assume the two inward edge steps at the highest weight, written \(-\alpha,-\beta\) with primitive roots, are a basis of \(Q\). This includes every strictly dominant weight of \(A_2,B_2=C_2,G_2\), every nonzero weight on a dominant wall of \(A_2\), multiples of the defining \(C_2\) weight and multiples of the short dominant root of \(G_2\). Exclude the vector models above. Let
\[
 m=2\,{\rm area}_M(\operatorname{conv}W\lambda),
\]
with a fundamental parallelogram of \(M\) of area one. Equivalently sum \(l_E d_E a_E\) over edges, with \(l_E d_E\) their length in primitive effective steps and \(a_E\) their positive height above zero in primitive effective lattice units.

* If \(q\ne2\), the ordered effective group is \(S_m\). On the simply connected torus it is
  \(\ker(C^m\xrightarrow{\sum}C)\rtimes S_m\).
  Both groups persist on the simultaneous Weyl quotient and the Lie algebra.
* If \(q=2\), we are in \(C_2\) and \(M=P\). Write \(p=m/2\). Inversion followed by multiplication by the nontrivial center \(z\) pairs the points. Over the ordered Cartan the group is the even total flips of these pairs together with \(S_p\). On the Weyl quotient and the Lie algebra all flips occur.

These are deductions for the fixed character in the [Kostant–Michor construction](https://arxiv.org/abs/math/0109066) using the [explicit torus formula](https://arxiv.org/abs/1701.01538). The proof uses standard highest-weight strings, the elementary toric polytope construction and covering theory. It requires no classification of the irreducible factors of the affine Jacobian. For the singular vertices outside the hypothesis see the separate analysis. The statement concerns the generic inverse cover.

## The compactification and angular covers

Put \(\Delta=\operatorname{conv}W\lambda\). The sections \([1:F]\) of its ample polytope line bundle on the normal toric surface in lattice \(M\) have no common zero. At a vertex the moment vector is nonzero. On an edge from \(\lambda\) with step \(-\alpha\) and length \(d\) the entire character there, by the extremal root string, is
\(t^\lambda S_d(x)\), \(x=t^{-\alpha}\), \(S_d=1+x+\dots+x^d\).
For a wall weight the edge is Weyl conjugate to such a simple string. Roots here are primitive in \(Q\), but need not be primitive in \(P\). They are primitive **along these edges in \(M\)** when the intersection \(M\cap\mathbb Q\alpha\) equals \(\mathbb Z\alpha\). The possible exception needs care and is treated below. In the primitive case the angular map on the edge is
\[
 x\longmapsto [\lambda-p_d(x)\alpha],\qquad
 p_d=xS_d'/S_d .
\]
At the simple zeros of \(S_d\) the vector is still nonzero and the projective formula extends. The same base-point argument applies after an angular power substitution. Ampleness makes the map finite, and the inverse image of the affine plane is precisely the torus since zero is interior. Its degree is the normalized area. In the area sum above one must use length in the **effective** lattice, with the adjustment specified below if applicable.

### Angular separation in root coordinates

The degree \(d\) map \(p_d\) has individual simple branch values, hence group \(S_d\). Indeed the endpoints are unramified and all poles are simple. At \(1\) its logarithmic derivative is the positive variance of the uniform string. Elsewhere off the poles put \(u=x/(x-1)\), \(D=x\partial_x\). Direct differentiation gives
\[
 Dp_d=-p_d^2+(d+1)p_d+(d-2p_d)u.
\]
At a critical point \(p_d\ne d/2\) by substitution. Thus its value determines \(u\), and \(D^2p_d=(d-2p_d)Du\ne0\). Connectedness and generation by transpositions prove the claim.

We need a slightly different assertion for two neighboring edges. Label the inverse of the vertex direction \([\lambda]\) at \(x=0\) on each edge, and transport the two labels together to a general nearby direction. Under simultaneous angular continuation join the translates of these two labels in the bipartite graph on the two fibers. This graph is connected. To see this, components partition each fiber transitively, and the partitions are invariant. By primitivity either the graph is connected or it is an equivariant matching with equal degrees \(d\ge2\). A matching would give an isomorphism of the two rational covers, by continuation and normalization, carrying the first zero endpoint to the second. Write \(\lambda=a\alpha+b\beta\) with \(a,b>0\). In the two value coordinates \(u,v\) based at the vertex the direction change is
\[
 v=b u/(u-a).
\]
For \(d=2\) the two branch values have reciprocals of mean \(-3\), by the discriminant \(1+6u-3u^2\). Under this change their mean would be \((1+3a)/b>0\).

For \(d\ge3\) the proposed source Möbius map fixes zero and permutes the same \(2d-2\) critical points. It has finite order. Its derivative there is \(-b/a\) since both \(p_d'(0)=1\). It must be \(-1\), so in the reciprocal source coordinate it would reflect the critical set about its mean. This is impossible. In that coordinate the monic critical polynomial of degree \(N=2d-2\) has first four coefficients \(1,4,10,20\) for \(d\ge4\), and \(1,4,10,4\) for \(d=3\). Expand \(S_d^2Dp_d/x\) at zero using
\(Dp_d=x/(1-x)^2-(d+1)^2x^{d+1}/(1-x^{d+1})^2\).
After translating the variable by \(-4/N\) its third subleading coefficient is \(4(N+4)(N+8)/(3N^2)\) for \(d\ge4\), and \(-8\) for \(d=3\). This contradicts reflection symmetry. This argument works with any extra finite set of directions avoided during continuation.

### Radial labels and the nonprimitive adjustment

Let \(l_E=[M\cap\mathbb Q\alpha:\mathbb Z\alpha]\). The effective length is \(l_E d_E\). In a root basis \((\alpha,\beta)\) at a vertex write
\[
 A=qa,\qquad B=qb.
\]
Then \(\gcd(q,A,B)=1\), \(l_E=\gcd(q,B)\) and \(a_E=B/l_E\) on the edge along \(-\alpha\), by projecting \(M\) modulo the \(\alpha\)-line. In particular its contribution to the effective degree is \(d_E B\). The symmetric formulas hold on the other side. From the Cartan matrices the only \(l_E>1\) here occurs on long \(C_2\) edges when \(q=2\), giving \(l_E=2\).

Near the interior torus of each edge the normal surface is smooth with a primitive transverse parameter. Over a general angular direction the inverse labels approaching this edge consist of the \(d_E\) root-coordinate angular points, their \(l_E\) angular lifts, and \(a_E\) radial lifts of each. Indeed in a target chart with inverse radius \(s\) the radial equation is a unit times the transverse parameter to power \(a_E\), since the leading vector never vanishes. The angular equation is locally invertible there. A small circuit \(R\) in \(s\) acts transitively on each set of radial lifts. Continuing the general direction along a compact collection of paths while staying sufficiently near infinity induces ordinary angular continuation on these labels, by the same charts. One may work in an affine chart of the direction line and avoid its omitted point. These are genuine permutations in the affine monodromy.

For \(q=2\) write \(\iota(t)=zt^{-1}\). The weights are inversion-symmetric and \(z^\mu=-1\) on them all, so \(F\iota=F\). Pass provisionally to the cover of **pairs**. At infinity \(\iota\) identifies opposite edges and leaves a full set of labels on either chosen representative. It identifies opposite vertices too. In all other cases use the effective points themselves. Denote the resulting set by \(\mathcal S\).

## An exchange at a vertex

Choose target coordinates near \([\lambda]\) with the radial functional taking value one on \(\lambda\), and take the angular coordinate to be the ratio with numerator \(\det(\lambda,F)\) in the ordered root basis. Put \(x=t^{-\alpha}, y=t^{-\beta}\). All weight differences from the vertex have nonnegative integral coordinates in this basis. The first two steps have coefficient one. Consequently
\[
 s^q=x^A y^B(1+O(x,y)),\qquad
 \delta=b x-a y+O((x,y)^2).
\]
These equations describe the actual local inverse on the torus. Indeed \(t^{-\lambda}\) is recovered from \(s\) and the radial unit, and its \(q\)-th power is \(x^A y^B\). Conversely any solution supplies a point of \(T\) since this is the sole relation among those three characters.

Fix \(s\) small and choose \(\epsilon\) with \(\epsilon^{A+B}=s^q\). Write \(x=\epsilon X,\ y=\epsilon Y,\ \delta=\epsilon v\). The limiting problem is
\[
 X^A Y^B=1,\qquad v=bX-aY.
\]
It gives all local labels for bounded \(v\). If \(\max(|x|,|y|)\) were much larger than \(|\epsilon|\), the angular equation would force comparable \(|x|,|y|\), contradicting the first equation. Their scaled limits are nonzero. The limiting curve has \(g=\gcd(A,B)\) components \(X^{A/g}Y^{B/g}=\xi\), \(\xi^g=1\). Each is a connected one-dimensional torus finite of degree \((A+B)/g\) over the affine \(v\)-line, as seen by parametrizing with coprime powers of opposite signs. All its finite critical points are simple. Logarithmic differentiation gives \(B b X+A aY=0\), transverse to the monomial level. Across **all** components these \(A+B\) critical values are distinct and nonzero since \(v\) determines \(X,Y\) on that line. The branch meridians therefore connect each component's labels by single swaps.

The finite list of swaps persists in the nearby problem by the implicit function theorem at simple roots and folds, using disjoint small disks around the limiting branch values joined to a common regular base. We verify isolation from the rest of the polygon.

* The only possible second vertex on the same direction is the opposite, since all vertices have equal norm. When present it acts by inversion with \(F\mapsto-F\), by highest-weight duality. Thus \(s\) changes to \(-s\) with \(\delta\) unchanged. For odd \(q\) the limiting critical values have opposite \((A+B)\)-th powers, hence are disjoint. For even \(q\) we have already identified the two germs by \(\iota\).
* At an interior edge point mapping to this direction the angular map is either étale or simply branched, as its power substitution is étale there. In a transverse parameter \(u\) the angular equation differs from its boundary value by \(O(u^{q/l_E})\), since all successive layers differ by elements of \(Q\), whose projected step has that size. This remains true after taking a local \(a_E\)-th root of the radial unit so that \(s=u^{a_E}\). If a critical point occurs there, differentiating at fixed \(u\) shows its angular displacement from the limiting critical value is \(O(|s|^{q/(l_E a_E)})\). The denominator \(l_E a_E\) is either \(A\) or \(B\), since all edges are translates under \(W\) of one of the two incident edges. This is \(o(|\epsilon|)\). Such a point cannot account for any of our nonzero scaled critical values.

Properness exhausts the possibilities. Thus each specified loop on \(\mathcal S\) is an individual transposition. At the level before quotienting it is an ordinary fold, or two disjoint ordinary folds for pairs, with the remaining points étale nearby.

### Which edge labels are joined?

Use large fixed regular \(v\) in the scaling problem. On each component there are \(B/g\) solutions with \(X\) large, \(Y\) small, and \(A/g\) with \(Y\) large, \(X\) small. As one moves out to a small fixed nonzero \(\delta\), these are precisely lifts of the angular endpoint germs on the two adjacent edges. Here are details to control the passage between scales. For \(|\epsilon|\ll|\delta|\ll1\), divide \(x,y\) by \(\delta\). The product equation has small right side and the limiting line has two distinct nonzero axis intercepts. Near either intercept solve the angular equation for the large coordinate. The remaining equation is a power times a unit equal to \(s^q/\delta^{A+B}\). Taking a local root of the unit gives separated simple solutions uniformly when this ratio and \(\delta\) are small. This overlaps the large fixed \(v\) description and the edge description at fixed \(\delta\). Continue on a path avoiding all other branch values. A local holomorphic choice of root of the radial unit makes the component label discrete, given by the \(g\)-th root of unity in the product equation.

In particular, after contracting radial cycles, swaps link the two angular endpoint labels by a chain. If \(l_E>1\), each component reaches **both** of the angular lifts on that side. Indeed the \(B\) small-coordinate roots on that side are cyclically indexed. Component labels record the index modulo \(g\), and angular lifts record it modulo \(l_E\), up to choices of origins and units. For the latter assertion continue \(s\) once, adding \(q\) to the index. The orbits are exactly its residue classes modulo \(\gcd(B,q)=l_E\) and coincide with the radial cycles at the edge. Since \(\gcd(g,q)=1\), both lifts occur. The other incident edge is primitive. This establishes the required link for every lift of each endpoint label.

## A connectivity criterion using the radial meridian

We spell out the group argument because it also applies to other polygons and higher-dimensional targets. Join two labels in \(\mathcal S\) when their transposition belongs to the monodromy group. Connected components of this graph are permuted by the group, and all permutations inside each component occur. Suppose

1. adding the cycles of \(R\) as extra edges makes the graph connected, and
2. at a general point of each affine branch divisor, after transport from the near-infinity description, some **whole radial cycle** consists of sheets extending separately and unramified over a transverse disk.

Then the group is symmetric. Indeed condition 1 says \(R\) is transitive on the graph components. Hence **every** radial cycle meets **every** component. By condition 2 an inertia generator fixes a point in each, so cannot permute components. Its conjugates likewise fix all components setwise. Meridians normally generate over affine space by transversality and simple connectivity. Transitivity of the full cover forces a single component.

For condition 1, contract radial cycles. At each vertex the endpoint links above persist under simultaneous continuation. The bipartite connectivity proof shows that all root-coordinate labels on both adjacent edges are joined. If necessary both lifts of every link on the nonprimitive edge occur. The polygon boundary is connected, and stays connected on identifying opposite edges in the paired case. The graph with radial cycles added is therefore connected.

For condition 2, every direction on the line at infinity admits an étale angular point in an open edge torus. Here is the verification.

* On a length \(d\ge3\) edge, a nonendpoint direction has an unramified preimage even if it is a branch value. An endpoint direction is unramified everywhere on that fiber and has a nonendpoint preimage for \(d\ge2\). Indeed the zeros of \(S_d'\) are simple and nonzero (differentiate the geometric series numerator for the derivative), and reverse the string for the other endpoint.
* With a length-two edge, the only obstruction on it consists of two directions with irrational projective coordinate, by the quadratic discriminant above. No such direction is exceptional on every Weyl translate. Its real projective orbit has size at least three. For \(A_2,G_2\) this follows from rotation by projective order three. For \(B_2\) an orbit of size at most two is fixed by a projectively nontrivial reflection, whose eigenlines are rational.
* If every edge has length one, choose an edge with neither endpoint on the prescribed direction. In the polygons here other than the excluded squares, this is possible. At most two vertices lie on that line, incident to at most four edges, and in a triangle only one vertex can lie on it.

Now take any point at infinity on the closure of the affine branch curve under consideration. Near the specified étale angular inverse all radial lifts remain étale for small nonzero inverse radius, uniformly in a disk of directions. This follows from the local radial power times unit chart. Transport to a general affine point of that branch close to infinity, taking the transverse base point in the complement. This transports a whole radial cycle. More explicitly one first approaches a regular direction in the disk along a compact angular path missing the finitely many bad directions, taking inverse radius sufficiently small. Within the punctured radial neighborhood over the disk continue along a path off the discriminant. The chosen set persists, even if individual members turn around each other. Each extends over the final small transverse disk. Thus condition 2 holds. All affine branch curves meet infinity. This proves symmetric monodromy on \(\mathcal S\).

## Central lifts and the action of forgetting the marking

If there is no pairing, the [total rotation argument](GENERAL_ROTATION_FORMULA.md) applies. Finiteness makes the total zero. Our isolated transposition and the étale inverse at general points of each affine branch were both proved above. Thus the full sum-zero formula holds. Forgetting the Weyl marking adds no total for \(A_2\) because an abelian quotient of the Weyl group generated by reflections has exponent two whereas \(|C|\) divides three. In \(G_2\) there is no translation kernel.

In \(C_2\) with \(q=1\) the effective product is the identity. In fact for any finite inversion-symmetric gradient in rank at least two, the product is constant by the norm argument. Evaluate it at zero with local lengths. Finiteness between smooth varieties of equal dimension gives flatness, so these lengths really are the numbers of nearby inverse points counted in small neighborhoods. Inverse pairs cancel. Every two-torsion point maps to zero, with odd local length since in exponential coordinates there the map is odd with an isolated zero. Its local degree is the degree of an antipodal map of spheres, odd by mod-two projective cohomology. The product of all two-torsion points is the identity. One can therefore choose lifts with product one, and Weyl return preserves this condition and acts trivially on \(C\). The same proof applies in the nonsmooth polygon cases once isolation and connectivity are supplied there.

Suppose \(q=2\). Consider the group on individual sheets above the pairs. A meridian at a general affine branch has zero total flip, equivalently even sign on individuals. The involution \(\iota\) has only finitely many fixed points. Near every support point in such a special fiber, local permutations are therefore repeated in a disjoint neighborhood by \(\iota\). Thus only even shifts occur. To prove the reverse inclusion, the isolated pair swap lifts with two opposite phases and fixes all uninvolved sheets. Conjugate by the group projecting onto \(S_p\) and choose pair origins along a tree to get pure swaps. For every generating conjugate meridian there is at least one pair fixed pointwise, by the étale radial argument. Remove the permutation using the pure copy of \(S_p\). The resulting flip vector has a zero entry. Some such vector is nonzero by transitivity on individuals. Subtract its conjugate exchanging a zero and a one entry to get a pair difference. These generate all even shifts under permutations.

### The extra sign in type \(C_2\)

Take weights \((u,v)\), \(u\ge v\ge0\), \(u+v\) odd, in standard symplectic coordinates. Let \(w\) interchange the two coordinates. An unmarked loop lifting near the reflection wall to a path from \(h\) to \(wh\), followed by Weyl return, has odd sign on individuals. To prove this, center the path close to a general point \(h_0\) of the wall and use disjoint neighborhoods of the special inverse support, permuted by \(w,\iota\). Such nearby paths exist on the common free étale open. These neighborhoods are taken on the actual torus, by finiteness. The signs of the return can be computed by choosing origins of the pairs locally, using the points in one of the two \(\iota\)-related neighborhoods. Two different neighborhood pairs exchanged by \(w\) give even total by equality of the two counts. A preserved pair contributes its local length modulo two precisely when \(w\) takes one neighborhood to its \(\iota\)-mate. Thus count once per \(\iota\)-orbit of points fixed by \(w\iota\), with local length modulo two.

At such a point that length has the same parity as the length on the fixed locus of \(w\iota\), with target restricted to the \(w\)-wall. Indeed in linearized analytic coordinates \((X,Y)\) with \(Y\) negated, the two fiber equations are \(g(X,Y^2)=0,\ Y h(X,Y^2)=0\). Additivity of intersection multiplicity splits off the \(Y=0\) intersection. The remaining intersection has even length by the free rank-two substitution \(Y^2\). One may omit a unit factor. The fiber is isolated throughout by finiteness.

The fixed curve consists of \((t,-1/t)\), and maps into the wall by \(F_1=F_2\). This Laurent polynomial has exact extremes \(\pm(u+v)\). At the positive end the contributing weights run from \((u,-v)\) to \((v,-u)\) along the edge, each once. The alternating sum of their first coordinates is nonzero because \(u-v\) is odd. Inversion gives the other end. The restricted degree is \(2(u+v)\). A general value avoids the finitely many fixed points of \(\iota\). Taking one of each pair gives odd parity \(u+v\). This proves the full signed group on the quotient even if the entire wall happened to be a branch curve.

Finally the full Lie group of inverse permutations agrees with the unmarked answer by the geometrically integral regular semisimple orbit argument in the [adjoint note](EXCEPTIONAL_ADJOINT_MONODROMY.md). The phrase means monodromy over the Lie algebra, with points in the simply connected group. Conjugation equivariance identifies the generic inverse there with pullback of the unmarked inverses because every group inverse centralizes its image.

## Scope of the mechanism

The radial criterion needs neither a factorization of the branch equation nor single ramification along every component. Its two independent tasks are to connect the angular labels with genuine exchanges and to find one intact radial cycle over each possible escape direction of the affine discriminant. The local vertex calculation uses the root-basis hypothesis twice, for the first two terms and for the exact covering index. Applying it unchanged to a singular cone could lose interior terms of the same radial order. Likewise discarding angular lifts on nonprimitive edges would invalidate connectivity. The separate singular-vertex calculation addresses the former issue. Higher rank needs control over positive-dimensional faces where a Laurent face character can have singular zeros, and a replacement for the isolated corner exchange. Neither follows from this proof.
