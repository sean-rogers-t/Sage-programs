# A degree bound from the moving tangent hyperplanes of a branch

Here is a second geometric proof for the [ordered specialization theorem](ORDERED_CARTAN_SPECIALIZATION.md). It gives much more than genus two, with no group hypothesis in the geometric step. It uses a branch already recognized in the inverse problem. A separate argument by logarithmic forms can give even stronger numerical bounds. The proof here only concerns the ordinary projective compactification of the **target**.

## A projective criterion

Let \(X\) be integral normal complex projective, finite of degree \(n\) over \(\mathbb P^r,\ r\ge3\). Suppose some branch hypersurface has tangent hyperplanes moving in a family of dimension at least two. Let \(g\) be the genus of the inverse of a general line (smooth connected by Bertini and normality). Then
\[
                              n\le 4g+5 .                           \tag{1}
\]
The constants suffice for our application. This is a convenient consequence of classical surface and sectional genus methods, with the tangent condition allowing us to eliminate the ruled case. We make no priority claim.

Assume \(n>4g+5\). Use \(Y,L,S,C,q\) as in the [projective argument](ORDERED_CARTAN_SPECIALIZATION.md). Thus \(Y\) resolves \(X\), \(L\) is the pulled-back hyperplane bundle, \(S\) comes from a smooth general plane cut, contracting any exceptional curves of the first kind over the plane, and \(C\) is the last curve cut. Vanishing gives \(q(Y)=q(S)=q\le g\) and an injection
\(\operatorname{Pic}^0(Y)\to\operatorname{Pic}^0(C)\)
including on torsion. The intersections on the relatively minimal surface are
\[
           L^2=n,\qquad K_S L=2g-2-n<0.
\]
Thus \(p_g(S)=0\) and Noether's formula gives \(K_S^2\le9\).

**If \(q<g\)**, adjunction lifts at least \(g-q\) independent canonical sections from \(C\), so \(D=K_S+L\) is effective. It is nef. Indeed \(DE<0\) for an irreducible curve would place \(E\) in the effective representative with \(E^2<0\). Adjunction then gives \(K_S E\ge-1\), with equality possible only for a smooth rational exceptional curve of the first kind. Negativity forces equality and \(LE=0\), already excluded by the contractions. Hence
\[
                      0\le D^2=K_S^2+4g-4-n ,
\]
contradiction.

**If \(q=g>0\)**, the Albanese image is a curve. Indeed every wedge of two global one-forms vanishes on every general smooth plane cut, by geometric genus zero and birational invariance. Such tangent planes are dense in the bundle of two-planes on the open where the map is étale, since one can cut by general planes in the target. Thus every such wedge vanishes on \(Y\), proving the claim by the differential of the Albanese map. Let \(B\) be the smooth projective Stein base of this map. Its genus is exactly \(g\). It is at least \(q\) since its image generates the Albanese, and at most \(q\) by pullback. The map \(C\to B\) is nonconstant by the Picard injection. It has degree one by Riemann–Hurwitz if \(g\ge2\), and by that same injection on elliptic Picard varieties if \(g=1\).

Thus a general fiber over \(b\in B\) maps birationally to a hyperplane \(A(b)\) in \(\mathbb P^r\), by intersecting with \(r-1\) hyperplane cuts and using the degree just proved. The hyperplanes vary and their parameters extend over all of \(B\) by projectivity of the dual space. The map to the pair consisting of base point and target point identifies the covering birationally over the target with the incidence
\[
                      Z=\{(b,y):A(b)y=0\}.
\]

**If \(g=q=0\)**, the minimal degree argument in the ordered proof applies equally for \(n>5\). The scroll ruling, allowing a cone, again gives this incidence description over the target. Each ruling space projects linearly and isomorphically to a hyperplane. We keep the ruling parameter even if two of the projected hyperplanes coincide.

In either incidence case \(Z\) is smooth and the projection is finite off the common intersection of the varying hyperplanes, of codimension at least two. On this open it is the normalization. At a general ramification point above a branch divisor the tangent image contains the hyperplane tangent directions obtained with \(b\) fixed. It contains the branch tangent space by generic separability on the ramification divisor. As the differential drops rank, the two coincide. Thus all projective tangent hyperplanes of that branch vary in at most one dimension, the last contradiction. This proves (1), including for a non-Galois cover.

## Application to the actual inverse groups

Take the joint geometric inverse group \(G_*\) on an ordered Cartan line of the strict exceptional theorem. For \(H<G_*\), \(n=[G_*:H]\), let \(g\) be the genus of the corresponding coset field for a general line.

If the coset action sees any of the exclusive odd branches, (1) applies. Indeed at the [vertex folds](INVARIANT_LINE_MONODROMY.md), Section 2, the affine normal directions contain in their closure the projective hyperplane perpendicular to the highest weight. This follows by prescribing a general limiting normal \(v\) in that hyperplane and perturbing transversely. There are only finitely many components of the branch. At least one therefore has normal directions of dimension at least \(r-2\). The branches over the same quotient equation are Weyl translates because the quotient is by a finite group. Projecting the projective tangent hyperplane onto its affine normal cannot increase dimension. This verifies the hypothesis for the normalization whenever a meridian there acts nontrivially on the cosets.

If **none** acts, normal closure of those meridians contains the entire independent product of zero-total groups by the [joint proof](STRICT_EXCEPTIONAL_MONODROMY.md). Consequently the coset action factors through the ternary total space, possible only in E6.

For explicit bounds use the node-four facet alone in the [facet argument](LOW_GENUS_INVERSE_THEOREM.md). Its orbit size is the Weyl order divided by \(6\cdot2\cdot(r-3)!\), using the deletion diagram. Its height is at least the fourth simple-root coordinate of \(\rho\). The product bounds effective inverses below. Divide by two only for twisted E7 pairs, since the height already counts on the effective torus. This gives the uniform bounds

| Type | Orbit | Height at least | Packets at least \(P\) |
|---|---:|---:|---:|
| E6 | 720 | 21 | 15120 |
| E7 | 10080 | 48 | 241920 |
| E8 | 483840 | 135 | 65318400 |

If \(n<P\), the coset action factors through signs and totals as in the [small-index proof](GENERAL_LIE_LINE_AUDIT.md), Section 6. Thus **every intermediate curve with \(4g+5<P\)** factors through the abelianization. Indeed if \(n\ge P\), (1) excludes all exclusive meridians, leaving only totals. Restricting to any curve of that small genus can therefore lose only abelian information by field intersection.

In particular if the pure minuscule cubic character is available in E6, it gives the **unique field of minimum genus**, apart from the base. That genus is **25**. On a general ordered line the determinant has 27 separate simple zeros, and infinity is unramified in its cubic extension. Every other cubic character up to scalar involves a larger orbit. Indeed an orbit of size 27 for an oriented normal can only come from a minuscule ray by the parabolic stabilizer orders, and the two end choices give the same unoriented hyperplanes. Any quadratic sign character has at least \(78h\) distinct ramified values as in the ordered proof. Every nontrivial abelian subfield contains a prime degree subfield. Riemann–Hurwitz excludes any further extension at genus 25. This illustrates the difference from the highest Kostant line, where precisely this cubic has genus **zero**.

The argument gives sufficient bounds on a general ordered line. It does not compute every sectional genus or assert optimality of (1). See the [independent review](ORDERED_LINE_AUDIT.md).

