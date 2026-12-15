# Irreducibility of the effective adjoint branch hypersurface in type A

Let \(G=SL_n(\mathbb C)\), of rank \(n-1\). On its labeled diagonal Cartan \(C=\{\sum c_i=0\}\), let \(\Delta\) be the reduced branch divisor of the effective adjoint Springer–Cayley function-field cover. Then **\(\Delta\) is irreducible for every \(n\ge3\)**. It has degree \(n(2^n-4)\). For \(n=2\) it consists of two distinct points. The image of \(\Delta\) in the Weyl quotient \(C/S_n\) is rational for every \(n\ge4\), and its smooth projective model is elliptic for \(n=3\).

The structural proof applies to every \(n\ge6\), including rank five. It reduces the ordered critical-root problem to the known characteristic-zero monodromy theorem for hyperplane sections of an irreducible projective curve. The three smaller values \(n=3,4,5\) use a common finite-field certificate for a plane section of the actual Jacobian. The [simple-branch proof](SL_ADJOINT_EFFECTIVE_MONODROMY.md) establishes that every divisorial branch is attained in the chart used here and has a unique simply ramified geometric inverse point generically. The [degree proof](SL_ADJOINT_BRANCH_DEGREE.md) computes the degree and the multiplicity at zero. [Kadets, *Sectional monodromy groups of projective curves*](https://arxiv.org/abs/1809.07293)

## The critical equations and the unordered coefficient space

The finite model satisfies \(y_i^2=c_i^2+4P,\ \sum y_i=2P\). All divisorial branch components are met on the smooth ordinary chart \(P\prod y_i\ne0\), where criticality means \(\sum 1/y_i=1\). Choose \(s=\sqrt P\) and put \(z_i=(y_i+c_i)/(2s)\). Then
\[
 c_i=s(z_i-z_i^{-1}),\qquad y_i=s(z_i+z_i^{-1}),\qquad
 \sum z_i=\sum z_i^{-1}=\sum\frac{z_i}{1+z_i^2}=s.                \tag{1}
\]
The converse follows directly. Thus \(s\ne0\) and each \(z_i\notin\{0,i,-i\}\). Changing the square root simultaneously negates the \(z_i\).

Write \(f(X)=\prod_i(X-z_i)\) and \(q=f(i)/f(-i)\ne0\). Equation (1) amounts to the following four affine linear conditions on monic degree-\(n\) polynomials for fixed \(s,q\):
\[
 [X^{n-1}]f=-s,\qquad f'(0)+sf(0)=0,\qquad
 f(i)-qf(-i)=0,\qquad
 f'(i)+q f'(-i)+2s f(i)=0.                                    \tag{2}
\]
The last one follows from \(\sum z_i/(1+z_i^2)=-\tfrac12(f'(i)/f(i)+f'(-i)/f(-i))\). Conversely (2) recovers (1) whenever \(f(0)f(i)f(-i)\ne0\). This coefficient model accounts for intersections between parameter strata.

For \(n\ge7\), variations of degree at most \(n-2\) realize arbitrary values and first derivatives at \(0,i,-i\), by interpolation modulo \(X^2(X^2+1)^2\). The last three functionals in (2) are independent on these variations at every \(s\) and every \(q\ne0\). For \(n=6\) the variations have degree at most four, so their six jets have one dependence. It is the residue relation for \(g(X)\,dX/[X^2(X^2+1)^2]\): the residue at infinity vanishes and the six-jet map has rank five by injectivity. At zero the residue equals \(g'(0)\), with no \(g(0)\) term. When \(s\ne0\), this dependence cannot lie in the span of the last three constraints, since only the first of them involves the zero jet, in the combination \(g'(0)+s g(0)\). The same independence holds at \((s,q)=(0,-1)\): the derivative coefficients at \(i,-i\) in the residue relation are both \(1/4\), whereas in (2) their ratio is \(-1\).

Consequently over \(s q\ne0\), including every special value in this open, (2) defines an affine-space bundle of relative dimension \(n-4\) over a two-dimensional irreducible base. Constant rank gives the local affine trivializations after choosing an invertible minor. We can enlarge the base to the open rank locus containing \((0,-1)\). Removing polynomials with one of \(0,i,-i\) as a root, or with a repeated root, gives open subsets of the same irreducible coefficient variety. No extra component can occur just because a matrix of constraints degenerates at an allowed parameter.

## Why ordering the roots preserves irreducibility

It suffices to exhibit one fiber inside the enlarged coefficient space whose generic monic polynomial already has geometric monodromy \(S_n\) on its \(n\) roots. At \(s=0,q=-1\), projectivize the polynomials in (2), allowing any leading coefficient. Their \(X^{n-1}\) coefficient vanishes. The even part is divisible by \((X^2+1)^2\); the odd part is divisible by \(X^3\). This describes the entire linear system.

This linear system embeds the function field of the parameter line of roots into the function field of its image with degree one. In detail, the sections \((X^2+1)^2\) and \(X^3\) have no common finite zero. For even \(n\) the section \(X^{n-4}(X^2+1)^2\) has degree \(n\); for odd \(n\) the section \(X^n\) does. Hence the system is basepoint-free on \(\mathbf P^1\). The ratios of sections include \(X^2\): use \(X^5/X^3\) for \(n\ge7\), and \(X^2(X^2+1)^2/(X^2+1)^2\) for \(n=6\). They also include the odd function \(X^3/(X^2+1)^2\). Together these generate \(\mathbb C(X)\), since the extension of \(\mathbb C(X^2)\) has degree two and the odd function is not invariant under \(X\mapsto-X\). Thus the image is a birationally parametrized irreducible projective curve of degree \(n\), spanning a projective space of dimension at least two.

The characteristic-zero hyperplane-section theorem gives the full symmetric group \(S_n\) on the \(n\) intersection points of a general hyperplane with this curve. These points correspond to the \(n\) distinct roots. Restricting to polynomials of degree \(n\), scaling them to monic and excluding roots at \(0,\pm i\) retains this monodromy: the connected finite étale ordering cover stays irreducible after restriction to a nonempty open. Hence the monodromy of the enlarged coefficient variety on those same roots contains \(S_n\). Its finite étale ordering cover is connected and irreducible. In particular its restriction to \(s\ne0\) is irreducible, even though the convenient slice that proved connectivity had \(s=0\).

One can include repeated-root polynomials as well. The unrestricted ordering morphism from tuples of roots to monic coefficients is finite free: adjoin a first root of the monic polynomial, divide by its linear factor, and successively adjoin a root of the monic quotient. Its pullback to the coefficient bundle is flat. Thus every component dominates the base, by going down, and the already irreducible simple-root open is dense in the whole ordered space. Alternatively, for the branch theorem alone the generic branch coordinates have pairwise distinct \(c_i^2\), which already excludes repeated \(z_i\).

It follows from (1) that the image of the ordered critical variety in \(C\) has irreducible closure. Every divisorial branch has its generic point in this image, and the positive [branch degree](SL_ADJOINT_BRANCH_DEGREE.md) guarantees that a divisor is present. This proves irreducibility for \(n\ge6\).

## The three base cases

Set the final effective torus coordinate \(u_n=1\). In logarithmic coordinates the Jacobian of \(c_i=\sum_j(u_i/u_j-u_j/u_i)\), \(i<n\), is the principal cofactor of the complete-graph Laplacian with weights \(u_i/u_j+u_j/u_i\). Multiplication by \(\prod_{i<n}u_i^{n-1}\) clears its Laurent denominators. The resulting polynomial \(J_n\) has total degree \(n(n-1)\). Indeed each spanning tree gives the product of its \(n-1\) edge weights. Edges away from the vertex \(n\) have total Laurent degree zero, and an edge incident to \(n\) contributes at most one. The star at \(n\) attains the upper bound, and the unique top term has coefficient one.

One fixed plane in the variables \(u_1,\ldots,u_{n-1}\), using the first \(n-1\) forms in the following list, suffices over \(\mathbb F_{101}\):
\[
 X+3Y+4,\qquad 3X+7Y+11,\qquad 5X+19Y+23,\qquad 13X+17Y+31.
\]
The [Sage certificate](tools/check_sl_critical_irreducibility.py) computes the plane restriction in two ways, by its direct Jacobian determinant and independently by enumerating directed terms over all labeled trees. It factors the resulting bivariate polynomial over \(\mathbb F_{101}\) and separately checks the gradient at a rational zero.

| \(n\) | Degree retained | Number of distinct factors, each to power one | Smooth \(\mathbb F_{101}\) zero |
|---|---:|---:|---|
| 3 | 6 | 1 | \((3,41)\) |
| 4 | 12 | 1 | \((1,5)\) |
| 5 | 20 | 1 | \((0,26)\) |

An irreducible polynomial over a finite field with a smooth rational zero is absolutely irreducible: otherwise Frobenius permutes its distinct geometric factors transitively, so a rational zero lies on more than one and is singular. Absolute irreducibility of this plane section, with its entire total degree retained, implies absolute irreducibility of \(J_n\) in characteristic zero. To see this, homogenize in the total degree. The locus of degree-\(D\) forms that factor in positive degrees is a finite union of closed images of projective multiplication maps over \(\mathbb Z\). An absolute factorization in characteristic zero would therefore specialize to one modulo 101. Restriction to the displayed plane would keep both factor degrees positive because the full degree is retained. This contradicts the certificate. It follows that the ordinary critical locus lies on a single irreducible Jacobian hypersurface in the torus, and its nonempty divisorial image has irreducible closure.

## The Weyl image

For \(n\ge6\), forgetting the root ordering in (1) gives the coefficient bundle (2). Over the general point of \(\Delta\) there is one ramified effective point. Thus, after also forgetting the ordering of the \(c_i\), the only remaining ambiguity in \(f\) is the choice of \(s=\sqrt P\). Its involution sends \(f(X)\) to \((-1)^n f(-X)\) and \((s,q)\) to \((-s,1/q)\). The function field of the Weyl image of \(\Delta\) is the invariant field of this involution on the bundle. This follows generically from the unique ramified inverse point and separability in characteristic zero.

The invariant base field is \(\mathbb C(s^2,(q-1)/(s(q+1)))\). The generic fiber over \(\mathbb C(s,q)\) is an affine space on which the involution acts semilinearly on its translation space. The midpoint of a rational section and its transform gives an invariant affine origin. Ordinary quadratic field descent then gives a basis of the translation space over the invariant base: explicitly, for any vector \(v\), the vectors \((v+\sigma v)/2\) and \((v-\sigma v)/(2s)\) are invariant and express \(v\) in their span after extension. Thus the invariant function field is a purely transcendental extension of the invariant base.

For \(n=5\) it suffices here to prove generic constant rank, because irreducibility of the branch was established by the Jacobian certificate. At \(s=q=1\) the linear constraints give exactly the affine line
\[
 f=X^5-X^4+(1-d)X^3+(1+3d)X^2-dX+d .
\]
At \(d=1\), its discriminant is \(118016\), its resultant with \(X^2+1\) is \(16\), and its constant term is \(1\). Thus on a nonempty parameter open the coefficient model gives a line bundle with affine fibers containing admissible polynomials. Its dimension is three, the full dimension of the branch. Mapping from these unordered polynomials to unordered targets is quasi-finite: there are finitely many orderings, inverse points in the finite model, and square-root choices. Consequently this main coefficient component dominates the irreducible Weyl image. It is preserved by the sign involution since it is the unique component over a general parameter pair. The same field descent therefore proves rationality.

For \(n=4\) put \(f=X^4-sX^3+bX^2-sdX+d\). Clearing \(f(i)f(-i)\) in the logarithmic derivative relation and dividing by the unit \(s\) gives
\[
 (d-1)^2 s^2=-b^2+3b(d+1)-8d .
\]
The locus with \(d=1\) permits just \(b=2\) or \(4\) and cannot dominate the two-dimensional branch. In the main open the two choices of \(s\) for general \(b,d\) are interchanged by the sign involution, which fixes \(b,d\). This gives the field \(\mathbb C(b,d)\): the admissible parameters form a nonempty open (for instance with \(b=0,\ d=2,\ s=4i\)), and generic uniqueness of the ramified inverse point again supplies the inverse birationally.

For \(n=3\) use \(f=X^3-sX^2-sdX+d\). The logarithmic derivative relation gives \(d^2s^3+5ds^2-3d+s^3=0\). Here the involution negates \(s,d\) simultaneously. The invariants \(u=s^2,\ v=sd\) determine the orbit of the pair with \(s\ne0\) and satisfy
\[
 uv^2+(5u-3)v+u^2=0 .
\]
Completing the square, \(w=2uv+5u-3\) gives \(w^2=(5u-3)^2-4u^3=-(u-1)(4u^2-21u+9)\). Its three finite roots are distinct. The double cover of the \(u\)-line is also branched at infinity, so the smooth projective model has genus one, with a rational point at infinity. The irreducible Weyl branch has dimension one and is birational to this curve by the unique ramified inverse point. For \(n=2\), permutation of the two coordinates exchanges the two labeled branch values and their image is one point. These classifications concern the image of \(\Delta\); the unordered target may also have branching over eigenvalue collisions.

The arguments determine the number of branch components and the degree. The rationality of the labeled branch divisor and the full tangent cone at its high-multiplicity origin remain open here.
