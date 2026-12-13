# One actual fold on the four fundamental F4 rays

## Statement and proof plan

Work on the original complex torus in type F4, whose weight lattice
is the root lattice. Number the nodes from the long end. Take
\(\lambda=d\omega_i\), \(d\ge1\) integral, with \(1\le i\le 4\).
Write \(\Phi=\chi_\lambda\), \(F=D\Phi\) with logarithmic derivative
and \(J=\det D^2\Phi\). This is the torus
[Kostant–Michor map](https://arxiv.org/abs/math/0109066) up to
the constant target identification in
[Rogers's formula](https://arxiv.org/abs/1701.01538).

**Theorem.** The morphism of the critical divisor \(J=0\) to the
closure of its image has degree one. Over the general point of that
nonconical hypersurface there is exactly one ramified inverse. It is
an ordinary fold, so the local permutation is a single transposition.
These are actual inverse labels. The theorem is a project deduction.

The [end](WALL_FOLD_F4_END.md) and [inner](WALL_FOLD_F4_INNER.md)
determinants are reduced irreducible. We start with the outer rays
in §§1–6 and treat the inner rays in §§7–12.
The [geometric comparison](F4_GEOMETRIC_AUDIT.md), §4, gives
separation within and between the two outer vertex charts,
including first displacement of the leading pairs. The inner
separation is the [line and conic calculation](F4_RAY_REVIEW.md),
§3, through the distinct-slope test. These comparisons still
allow additional critical points outside the charts. We exclude
such competitors. The key local tests are a line-contact argument
for the signed face character and a radial derivative identity
for the first angular correction. Section 13 derives the full
symmetric group directly and specifies which earlier geometric
facts enter. No finite-group classification is needed.

## 1. The branch with varying normal

Put \(A=2d\), \(S=\ker\lambda\). We identify dual spaces using the
Euclidean form. At the highest vertex write \(s=t^{-\lambda/A}\)
and use the angular weight torus of the inactive root system, as
in the angular proof. This separated cover has order two. The
simultaneous sign on its radial and angular coordinates must be
removed. The first layer after multiplication by \(s^A\) is
\(1+sP+O(s^2)\). At nodes 1,4 the inactive polynomials are
respectively
\[
     P=XYZ+X+Y+Z,\qquad
     P=\prod_{j=1}^3(x_j^{1/2}+x_j^{-1/2}),\qquad
     X=x_1+x_1^{-1},\ Y=x_2+x_2^{-1},\ Z=x_3+x_3^{-1}.
\]
Use the spin character on its actual weight torus in the latter
case. Choose the leading radial scale \(s/\epsilon=1+O(\epsilon)\).
On a smooth local branch of critical values write
\[
        F=\epsilon^{-A}(\lambda+\epsilon Y_\epsilon),
        \qquad Y_\epsilon\perp\lambda,\qquad
        Y_\epsilon=Y_0+O(\epsilon),\qquad Y_0=DP .
        \tag{1}
\]
Here \(DP\) is evaluated at a leading angular fold, with two free
parameters on its critical surface. The normal in the source
log frame has the form \(v=v_0+O(\epsilon)\) where \(v_0\in S\)
is the angular normal. This follows by solving the radial equation
at a simple root and continuing the angular fold by the implicit
function theorem. In the normalization (1) differentiation in
\(\epsilon\) also gives
\[
                  v\cdot\lambda
             =-\frac{A-1}{A}\epsilon\, v_0\cdot Y_0
                       +O(\epsilon^2).                              \tag{2}
\]
The conormal of a smooth branch is the Hessian kernel since the
derivative is symmetric.

We need two additional facts about the angular normals.

1. They fill a projective open of \(\mathbb P(S)\).
2. With any common normalization of the normal, \(v_0\cdot Y_0\)
   does **not** agree on an open with \(v_0\cdot C\) for a fixed
   vector \(C\). In particular we may take \(v_0\cdot Y_0\ne0\).

For the first fact take equal letters with \(X=\sqrt{7/3}\) on
the first row, \(X=2/3\) on the second. Both are folds of the
angular map with diagonal kernel \(e=(1,1,1)\). The tangent
space of the critical surface is the plane of sum zero by
permutation symmetry and transversality. If \(B=D^2P\) and \(z\)
is in this plane, differentiating \(Bv_0=0\) projects the
derivative of the kernel line to
\(-B^{-1}(D_e B)z\) there, by symmetry of third derivatives.
At equal letters the eigenvalue on this plane is \(5X\) in
the first row. Its derivative under common log scaling is
\(5(x_1-x_1^{-1})\ne0\). In the second it is
\(P(1-r^2)/4\), \(r=(x_1-1)/(x_1+1)\), with nonzero log rate
\(r/2\). Thus the normal map has rank two. If equality held in
the second fact, differentiating in the two parameters and
using \(v_0\cdot dY_0=0\) would force \(Y_0-C\) to annihilate
the entire space \(S\). This would make \(Y_0\) constant,
contrary to rank two of the angular critical image.

Allowing \(\epsilon\ne0\) as well gives a dense family on the
unique branch since the radial target is independent of the two
angular parameters. If an additional critical inverse existed
generically, take Puiseux coordinates for it along (1) with the
angular parameters general, allowing a finite base change. Such
coordinates exist by algebraic continuation of the local inverse
equations and the generic finite fiber. Indeed the branch is
nonconical by (1)–(2), and divisorial escape at a finite value
is confined to [homogeneous hyperplanes](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
The additional point has the same normal, by generic separability
of the map from the critical divisor. All generality conditions
below refer to the fixed input \(d\), so finitely many angular
tests may be imposed simultaneously.

## 2. Face and height tests

Write the competitor as \(t=\epsilon^{-w}z(\epsilon)\), with
\(z(\epsilon)\) a tuple of units, and put
\[
 h=\max_{\mu\text{ a weight}}\mu(w),\qquad
 \sigma=\{\mu:\mu(w)=h\},\qquad
 \phi=\sum_{\mu\in\sigma}m_\mu z^\mu .
\]
Then \(h\ge A\). At its limiting units \(z_0\) we have
\[
 \begin{array}{rll}
 h>A &: D\phi=0,\ \phi=0,\quad &D^2\phi\, v_0=0,\\
 h=A &: D\phi=\lambda,\quad &D^2\phi\, v_0=0 .
 \end{array}                                                      \tag{3}
\]
Pairing the vanishing first gradient with \(w\) gives the value
equation since \(h>0\). All comparisons are in the original
frame, even if we transform \(w\) to the dominant chamber for
a face calculation. Thus the prescribed target direction can
be any Weyl translate of the original highest weight.

Here is a useful extra condition at \(h=A\). Write
\(F_r(z)\) for the contribution to \(D\Phi\) at gap
\(r=A-\mu(w)\). Pair the gradient derivative with the common
normal, keeping \(v\) fixed when differentiating. The equation
\(D^2\Phi\,v=0\) gives
\[
   A\,v\cdot(\lambda+\epsilon Y_\epsilon)
             =\sum_{r>0} r\epsilon^r\,v\cdot F_r(z(\epsilon)).
\]
The left side is \(\epsilon\,v_0\cdot Y_0+O(\epsilon^2)\)
by (2). Consequently the positive gaps cannot all exceed one. If the
smallest positive gap is one, we require
\[
                            v_0\cdot Y_0=v_0\cdot F_1(z_0).
                            \tag{4}
\]
In particular a full-dimensional facet with this gap is
excluded whenever \(D\phi=\lambda\) has only finitely many
solutions. A full-dimensional facet here means affine dimension
three in the rank-four polytope. For the argument with a general
normal there are finitely many such facet directions and the
normalization of \(w\) is fixed by \(h=A\).

Both end polytopes at \(d=1\) have 24 vertices on a common
sphere, the long roots for node 1 and the short roots for node 4.
Their facets are octahedra and their two-faces triangles. One
way to see the list is to take the long roots \(\pm e_i\pm e_j\).
An extreme set for a nonzero linear functional is determined by
its largest two absolute entries. Fixing the strictly largest
and tying the next gives a simplex, except when all the latter
are zero, giving the six vertices \(e_1\pm e_j,\ j>1\) after
signed permutation. Tying all four entries at the same nonzero
magnitude gives a further octahedron, Weyl conjugate by the
half-root reflection. Tying just three for the largest gives
a triangle. The short orbit is the scaled rotation of this
model interchanging lengths. The face characters are those
of the corresponding Levi subgroups by highest-weight theory.
Thus on an edge or triangle the polynomial is the complete
symmetric function \(h_d\) in the two or three vertex letters.
On a facet it is the radial monomial times a signed row of
type B3 (node 1) or C3 (node 4), with highest weight \(d\)
times the first vector weight.

In the long case take the dominant facet normal \(2e_1\),
which gives the omitted gap one at node 4. Its maximal height
is \(2d\), so it already has \(h=A\). In the short case take
the dominant facet normal \(e_1+e_2\), giving omitted gap one
at node 1. Its maximal height is \(d\), so it must be doubled
for \(h=A\). Thus (4) is needed only in the long case.

## 3. Lower faces of positive dimension

A simplex face has \(k=2\) or 3 independent vertex letters
\(X_j=t^{\beta_j}\). Here the \(\beta_j\) are the vertices for
\(d=1\). Its polynomial is \(h_d(X_1,\ldots,X_k)\). The
ordinary partials satisfy
\[
 \sum_i\partial_i h_d=(d+k-1)h_{d-1},\qquad
 \partial_i h_d=h_{d-1}+X_i\partial_i h_{d-1}.
\]
Consequently the logarithmic gradient has no common zero away
from the origin, even on affine space. Restrict to the nonzero
letters and apply both identities recursively to see this.
The corresponding homogeneous map of affine \(k\)-space is
finite since there are no solutions at infinity after prescribing
a target. Thus \(h>A\) is excluded. At \(h=A\) the vertex letters
are confined to a finite set by (3). So the Hessian must kill
all of \(S\) at one of these finitely many tuples, by generality
of the normal. Its image is contained in the line of \(\lambda\).

Put \(\beta=\lambda/d\), now in the span of the \(\beta_j\),
and write \(\beta=\sum c_j\beta_j\). Then \(\sum c_j\ne0\).
Indeed pairing a vector evaluating every \(\beta_j\) to one
into the Hessian gives \(d\lambda\) by homogeneity. If \(\beta\)
were not a signed vertex, the integers
\(q_j=2(\beta,\beta_j)/\|\beta_j\|^2\) would all be \(0,\pm1\).
The off-diagonal inner products are half the squared length.
This gives \(q_j=c_j+\sum c_i\) and
\[
        2=\sum q_j^2-(\sum q_j)^2/(k+1).
\]
At most two nonzero entries would force sum zero. Three require
the square of their sum to be four, impossible by parity. Thus
\(\beta=\pm\beta_i\) for some \(i\). Now \(\partial_i h_d\ne0\)
while \(\partial_j h_d=\partial_i\partial_j h_d=0\) for \(j\ne i\).
This contradicts
\[
     (X_i-X_j)\partial_i\partial_j h_d
                         =\partial_i h_d-\partial_j h_d,
\]
which follows from the complete symmetric generating series.

## 4. Facets above target height

Factor out the common radial monomial of a facet. In the remaining
three vector letters \(x_i\), set \(X_i=x_i+x_i^{-1}\).
The signed row for node 1 or 4 is
\[
 f=[t^d]\,\frac{b(t)}{\prod_{i=1}^3(1-X_i t+t^2)}
          =p[X_1,X_2,X_3],\qquad \ell=d+2,
 \quad
 \begin{array}{c|cc}
     & b(t)&p\\ \hline
     B3&1+t& U_\ell+U_{\ell-1}\\
     C3&1& U_\ell .
 \end{array}
\]
Here \(U_j(2\cos\theta)=\sin((j+1)\theta)/\sin\theta\).
The row formulas also follow from symmetric powers of the vector
representation, removing the traces in B3. Brackets denote divided
differences, including confluent differences. The series for
\(U_j\) gives the bracket formula immediately. Differentiation
in \(X_i\) adds one copy of the node \(X_i\) to the brackets.

The roots of \(p\) are simple in \((-2,2)\), by the sine formula,
which becomes \(\sin((2\ell+1)\theta/2)/\sin(\theta/2)\) in B3.
Its nonconstant derivatives have simple roots in that interval
as well. Direct differentiation gives
\[
      (4-X^2)p''+c(X)p'+N p=0,
      \qquad (c,N)=
      \begin{cases}
        (-2(X+1),\ell(\ell+1)) & B3,\\
        (-3X,\ell(\ell+2)) & C3 .
      \end{cases}
\]

At \(h>A\) we need \(f=Df=0\). Call a letter pinned when
\(X_i=\pm2\). The condition \(f=0\) means that there is an
affine function \(L=aX+b\) such that \(p-L\) vanishes at each
node to at least its multiplicity in the triple. This is ordinary
Hermite interpolation. Vanishing of the logarithmic partials
requires one additional order at each distinct unpinned node
since \(D_iX_i=x_i-x_i^{-1}\). The angular tuples form a finite set.

* A triple node would have \(p''=0\), hence be unpinned, and
  then would need \(p'''=0\) as well.
* A double unpinned node requires \(p''=0\). A double pin is
  already fixed. Either determines \(L\) by tangency once chosen.
* For distinct nodes, two pins fix \(L\), and a tangent through
  one fixed pin can occur at only finitely many unpinned nodes,
  by the tangent equation for a nonlinear polynomial. With no
  pins, two distinct tangencies already impose finiteness.
  On any curve of such data the equations
  \(p(X_i)=aX_i+b,\ p'(X_i)=a\) give \(X_i\,da+db=0\)
  for distinct \(X_i\). Thus \(da=db=0\), making \(L\) and
  all nodes constant in characteristic zero.

At these zeros the Hessian of the full face is a nonzero multiple
of the angular Hessian, extended by zero in the radial direction.
By (3) and finiteness, its image would have to lie in the line
of \(\lambda\). We show why this is impossible.

For a double unpinned node \(u\) and third node \(v\), the
double-node block of the log Hessian is
\[
     \frac{(u^2-4)p'''(u)}{6(u-v)}
     \begin{pmatrix}2&\pm1\\\pm1&2\end{pmatrix}.
\]
This follows by subtracting \(L\) in the confluent fourth
differences, with the factor two for a repeated partial. It has
rank two. For a double pin the block is diagonal with both
entries \(u p''(u)/(2(u-v))\ne0\).

At three distinct nodes the matrix is diagonal. For mixed
entries either a factor \(D_iX_i\) vanishes, or both arguments
have the additional vanishing order. At an unpinned node \(u\)
with the other two \(v,w\), the diagonal entry is
\[
             (u^2-4)p''(u)/((u-v)(u-w)).
\]
If at least two unpinned entries vanish, the affine polynomial
\(c(X)a+N(aX+b)\) vanishes at two points by the differential
equation. This forces \(a=b=0\), impossible by simplicity of the
roots of \(p\). In the two-pin case, the pin \(2\) has nonzero
diagonal entry since \(p'(2)>(p(2)-p(-2))/4\). Indeed for C3
the endpoint values are \(\ell+1,(-1)^\ell(\ell+1)\) and
\(p'(2)=\ell(\ell+1)(\ell+2)/6\). For B3 they are
\(2\ell+1,(-1)^\ell\) and \(p'(2)=\ell(\ell+1)(2\ell+1)/6\).

A nonzero diagonal image contains a vector axis. Yet no translate
of our \(\lambda\) is on a single angular axis. At the long
facet the angular axes are \(e_2,e_3,e_4\), and at the short facet
they are \((e_1-e_2)/2,(e_3+e_4)/2,(e_3-e_4)/2\).
In either case the orbit elements with zero radial component
use **two** angular axes. This completes the higher-pole exclusion.

## 5. Facets at target height

The C3 face is already impossible by the gap test. For B3
the face in the dominant chamber is \(t^{d e_1}f\). We show
that its prescribed logarithmic gradient leaves only finitely
many possibilities for the units, as required in (4).

If the radial target coordinate is nonzero, \(f\ne0\) and
the angular equation is \(D\log f=\alpha\), for a fixed
vector \(\alpha\) of the form \(\pm d e_j,\ j=2,3,4\).
Thus \(D(x^{-\alpha}f)=0\). On any nonconstant angular curve of
solutions some monomial of \(x^{-\alpha}f\) is nonconstant
since exponent differences span. Take a pole of that monomial
on a complete model of the curve. The exposed gradient then
vanishes at its leading units, and the exposed polynomial itself
vanishes by positive height. This is impossible by §3, since
every proper face of the octahedron is a monomial or a simplex
row up to a monomial. Thus there are only finitely many angular
solutions. The radial monomial is determined by the radial
equation, giving finiteness on the original torus.

If the radial coordinate of the target is zero, we have
\(f=0\) and \(Df\) a nonzero multiple of the difference of
two vector weights, after signed permutation. Any curve of
solutions then has constant ratio of the two corresponding
letters, by differentiation of \(f\). Write the three letters as
\(x,y,cy\) with \(c\ne0\) constant. A putative curve satisfies
\[
     g(x,y)=f(x,y,cy)=D_xg=D_yg=0 .
\]
Here \(y\) cannot be constant since the pure \(x^d\) term has
coefficient one. Take a pole of \(y\) and write \(k\) for the
pole order of \(x\) relative to \(y\), inverting \(x\) if
necessary so \(k\ge0\). The pure \(x^d\) term rules out \(k>1\).

Write \(S_j(z)=1+z+\cdots+z^j\). For \(0\le k<1\) we have
\[
     g=y^d S_d(c)+(x+x^{-1}+1)y^{d-1}S_{d-1}(c)+\cdots .
\]
The omitted orders are at most \(d-2+2k\) by the signed row
support, using the height of a term in the two \(y\) letters.
Thus \(S_d(c)=0\) and \(S_{d-1}(c)\ne0\). Positive \(k\) is
impossible, and at \(k=0\) the leading unit of \(x\) would have
to be a multiple root of \(x+x^{-1}+1\) by \(D_x g=0\).

For \(k=1\) write \(U=x/y\) with limit \(U_0\ne0\). The
first two layers are
\[
     y^d h_d(U,1,c)+y^{d-1}h_{d-1}(U,1,c).
\]
Hence \(h_d=\partial_U h_d=0\) at \(U_0\). Applying
\(d-y\partial_y\) at fixed \(U\) also gives \(h_{d-1}=0\)
there. Since \(h_d=S_d(c)+U h_{d-1}\), we get \(S_d(c)=0\).
But then
\[
     h_d(U,1,c)=\frac{S_{d+1}(U)-S_{d+1}(c)}{U-c}
               =\frac{U S_d(U)}{U-c}
\]
has only simple roots. This excludes curves. Again the radial
monomial is fixed for each possible angular tuple, now by the
nonzero angular gradient. Thus (4) excludes the B3 facet.

## 6. Vertices and the surviving charts

At a vertex (3) forces the selected or opposite vertex. Invert
in the second case, accounting for the target sign since the
character is self-dual. Move the order to the dominant chamber
by inactive symmetry. Its active simple cost \(s_0\) is positive
and at most one by \(\lambda(w)=2d\), with equality only for
zero inactive costs. At smaller cost the first angular layer
below the vertex has gap \(s_0\). Indeed a weight below the
vertex must use the active lowering at least once, and the
simple lowering occurs. The layer is a monomial in the radial
letter times the exposed proper face of \(P\) for the remaining
angular order. Its angular gradient must vanish at the limiting
units since the required angular correction has order one.
The face itself vanishes as well, by positive angular height
since the angular hull contains zero in its interior. The angular
Hessian must kill \(v_0\) by the first angular rows of the
full kernel equation, the vertex contributing zero to these rows.

At node 1 all proper faces of \(P\) are smooth at their zeros.
Its square faces are, up to a monomial, \(XY+1\), whose gradient
can vanish on the zero set only if both letters are pinned, an
impossibility. Edges are binomials with simple roots. At node 4
the only singular possibility is a square face where both free
vector letters equal \(-1\). The angular Hessian is then nonzero
only on the off-diagonal of this two-coordinate block, and cannot
kill a general \(v_0\). Thus \(s_0=1\) and only the original
angular charts with limiting units remain.

For clarity the final local comparison uses the following precise
inputs of the [geometric comparison](F4_GEOMETRIC_AUDIT.md),
§4, or the direct checks in §13 below.
After the possible inversion and removal of the simultaneous
central sign, the leading scales \(u\) have \(u^{2d}=\pm1\)
and are taken modulo sign. Their leading branch surfaces are
distinct. Only the chosen scale can have a critical inverse over
a general \(Y_0\) of our branch. There are exactly two limiting
folds there, interchanged by angular inversion followed by the
nontrivial central sign. Writing \(Q\) for the second layer,
their normal velocities differ by twice the pairing of \(v_0\)
with \(DQ-(1-1/(2d))^2 P DP\). Nonvanishing was checked there
by the diagonal ratios \(9/40,17/16\) at node 1 and \(9/32,43/32\)
at node 4, the first value for \(d=1\) and the second for
\(d\ge2\). Neither equals the corresponding square. Therefore
only one germ can coincide with our actual branch. Near that
fold the map of its critical locus to the branch is locally
one-to-one by the fold normal form. This proves the theorem.

## Audit for the outer rays

Run `python tools/audit_f4_single_rays.py` with SymPy. The
[checker](tools/audit_f4_single_rays.py) enumerates supporting
hyperplanes from vectors of squared lengths four and eight in
the doubled lattice, recomputes the angular kernel and third
derivatives before the equal-letter substitution, and verifies
the signed-row ODE, divided differences and leading-layer tests
as rational series for arbitrary \(d\). The Puiseux comparison
and the dimension arguments are mathematical deductions.

## 7. The inner rays and their angular normals

Now let \(i=2,3\), \(A=6d\) and \(S=\ker\lambda\) as before.
Again use (1)–(4). The [ray review](F4_RAY_REVIEW.md), §§1,3,
establishes the required angular input on the actual torus. Namely
\[
   P=(w+w^{-1})h_k(X,Y,Z),\quad XYZ=1,\qquad
   k=2\text{ at node 2},\quad k=1\text{ at node 3}.
\]
Here the simultaneous angular and radial identification has order
six, leaving \(2d\) scales after including inversion. Over a
general point of the leading nonconical angular branch there is
exactly one critical inverse across all these scales, an ordinary
fold. For precision, one follows a general angular direction in
the line or conic computation there. The simple critical arguments
have distinct critical values even after any fixed finite list of
nonidentity scale changes, for a general direction. The angular
determinant factor \(w+w^{-1}\) has smaller-dimensional image.
The other factor is irreducible on the inactive root torus, so its
components on the weight cover are permuted transitively by
central translation. Thus the usable folds are dense there.

The additional normal rank test can be made before any angular
elimination. Write \(B=D^2P,\ M=D_v B\), using independent log
coordinates \(w,X,Y\) and \(Z=(XY)^{-1}\). Here are exact checks
modulo 29.

| \(k\) | \((w,X,Y)\) | \(v\) with \(Bv=0\) | \(\det M\) | \(v^t Mv\) | \(v\cdot DP\) |
|---|---|---|---:|---:|---:|
| 1 | \(2,3,6\) | \(25,25,5\) | 8 | 4 | 1 |
| 2 | \(2,3,7\) | \(28,4,14\) | 26 | 9 | 8 |

In each row \(B\) has rank two and \(w+w^{-1}\ne0\).
The nonzero middle test means the kernel is transverse to
\(\det B=0\), so the point lifts to characteristic zero by a
simple root. Invertibility of \(M\) gives rank two of the
projective normal on this critical surface. Indeed a tangent
\(z\) with stationary kernel line would satisfy
\((D_z B)v=Mz=0\). The tests are invariant under translation
by the center up to units. This proves both normal facts of §1
for the leading inner folds and justifies the same Puiseux test.

The vertex exclusion of §6 applies. Proper angular faces of \(P\)
have first factor a monomial or the full binomial. The other
factor is a monomial, an edge row or the full simplex row.
Each factor has smooth zeros by §3 and homogeneity. A singular
zero therefore needs both factors zero, giving a nonzero mixed
Hessian with one direction in the \(w\) coordinate. Its kernel
requires zero \(w\) component, impossible for a general angular
normal. Consequently only the scales in the preceding comparison
remain on vertex faces.

For the remaining arguments label a face by the connected
component of zero-cost nodes containing the active node.
This gives all positive-dimensional faces by the Levi
character formula. Other zero-cost nodes act on a trivial factor.
The possibilities in dimensions one and two are an edge at \(i\),
an A2 triangle on \(1,2\) or \(3,4\), and the signed square on
\(2,3\). In dimension three we have B3 on \(1,2,3\) or C3 on
\(2,3,4\). Their heights in omitted simple gap one are
\[
 \begin{array}{c|cc}
       & B3 & C3\\\hline
 i=2 &4d &3d\\
 i=3 &3d &2d .
 \end{array}
\]
In particular for \(h=A\) on a facet every positive gap
exceeds one, excluded by §2. We only need singular zeros on
the facets.

Here are the finite root-data tests used below. Write
\(\beta=\lambda/d\) in the competitor chamber. In doubled
coordinates its possible values are all signed permutations of
\((4,2,2,0)\) for node 2, or of \((3,1,1,1),(2,2,2,0)\) for
node 3. These lists follow by reflection in the four simple
roots. On lower faces at equal target height \(\beta\) must
belong to the linear span of the vertices by (3).

* In the span of an edge or triangle write \(\beta=\sum b_j\beta_j\)
  in terms of the vertices at \(d=1\). If \(\sum b_j\ne0\), then
  the normalized tuple \(c_j=b_j/\sum b_j\) is a unit vector
  or a permutation of \((-3,1,3)\) in the triangular case.
* For the signed square only signed vertices lie in this span.
  The angular part uses axes \(e_3,e_4\) at node 2 and
  \((e_3+e_4)/2,(e_3-e_4)/2\) at node 3.
* On either facet use the same vector frames as §4.
  With zero radial component, the absolute angular components of
  \(\beta\) are proportional to \((2,1,1)\) up to permutation
  for the middle angular weight (node 2 on B3, node 3 on C3).
  For the other angular weight they are all equal and nonzero.
  At node 3 on B3 even with nonzero radial component there are
  at least two nonzero angular entries.

The lower-face tests are elementary linear algebra on these
lists. Project onto the indicated simple-root span. The radial
part is the orthogonal complement of this projection. Vertices
of the face are exactly those orbit points with radial part
equal to that of the dominant highest weight.

## 8. Inner lower faces

The no-zero and finiteness tests of §3 apply verbatim to the
simplex faces. If the Hessian image were contained in the
target line, \(\sum b_j\ne0\) by the homogeneity argument there.
Then \(h_d\ne0\) and
\[
 D_jh_d=dc_j h_d,\quad D_iD_jh_d=d^2 c_i c_j h_d .
\]
For \(i\ne j\) the mixed partial identity gives
\[
      c_j(1+dc_i) X_i=c_i(1+dc_j) X_j .
\]
A zero coefficient is impossible. For the other tuple the
letters are proportional to \(c_i/(1+dc_i)\), all strictly
positive after common scaling. Thus \(D_i h_d/h_d\) cannot
have a negative entry either.

For the square use the signed rows of §4 with two letters, so
\(f=p[X,Y]\), now \(\ell=d+1\), with the B row at node 2 and
the C row at node 3. A singular zero with \(X=Y\) would require
\(p'=p''=0\), since \(p'\) cannot vanish at a pin. For distinct
nodes each is pinned or a zero of \(p'\), a finite list.
Each diagonal entry of the angular log Hessian is nonzero,
using \(p'\) at pins and \(p''\) elsewhere, and the mixed entry
vanishes. Thus \(h>A\) is impossible.

At \(h=A\) consider the target line. Choose the face vertex on
that line and move it to the first vector axis by angular symmetry. The angular condition is
stationarity of \(x^{-d} f\) with \(f\ne0\). Its solutions are
finite by the pole argument of §5 using the smooth edges.
The radial factor is determined. Thus by (3) the face Hessian
would have image on the target line. Homogeneity gives
\[
 D_x f=d f,\qquad D_y f=0,\qquad
 D_x^2 f=d^2 f,\qquad D_x D_y f=D_y^2 f=0 .
\]
Indeed for a log vector taking value one on the common radial
exponent, the Hessian maps it to the gradient. If the image is a
line the matrix is therefore the outer square of that gradient
divided by the face value.

The first letter cannot be pinned. If the second were unpinned,
then \(f_Y=f_{XY}=0\), contradicting
\((X-Y) f_{XY}= f_X-f_Y\). Hence \(Y=\pm2\), and \(D_y^2 f=0\)
still gives \(f_Y=0\), that is \(f=p'(Y)\). Write \(s=x-x^{-1}\)
and \(c(X)=-mX-b\) in the row ODE, so \((m,b)=(2,2)\) or \((3,0)\).
From \(p(X)=p(Y)+(X-Y)f\) and the equations above we obtain
\[
 \frac{p'(X)}f=1+(X-Y)d/s,\qquad
 \frac{s^2p''(X)}f=2ds+(X-Y)(d^2-Xd/s).
\]
Apply the ODE at \(X\) and \(Y\). Since \(N=(d+1)(d+m)\),
subtraction gives \(2s=(X-Y)(m+1+(X+c(X))/s)\), hence
\[
                  2(m+1)/x=-2Y-b .
\]
For the B row with \(Y=2\) this gives the forbidden pin \(x=-1\).
The remaining values of \(X\) are \(10/3\) or \(\pm5/2\).
At a reduced rational input of denominator \(q>1\) the monic
integral polynomial \(p\) has value of denominator \(q^{d+1}\).
But \(p(Y)+(X-Y)p'(Y)\) has denominator dividing \(q\).
This excludes the signed square.

## 9. Three-letter identities and a cubic test

All higher-pole angular facets use the adjacent polynomials
\[
    P_j=U_j+\eta U_{j-1},\qquad U_{-1}=0,\quad
    \eta\in\{0,1\},\qquad J_0(X)=4-X^2 .
\]
For \(p=P_\ell,\ q=P_{\ell-1}\) put \(b=\ell+1-\eta\).
The sine formula gives
\[
 \begin{split}
   p^2+q^2-Xpq&=1+\eta X+\eta^2,\\
   J_0 p'&=(\eta-\ell X)p+(2\ell+2-\eta)q,\\
   J_0 q'&=-(2\ell-\eta)p+(\eta+bX)q .                  \tag{5}
 \end{split}
\]
Consecutive polynomials have no common zero by recurrence.
The matrix in (5) has determinant \(\ell b J_0\), so
\[
 \ell b p=(\eta+bX)p'-(2\ell+2-\eta)q',\qquad
 \ell b q=(2\ell-\eta)p'+(\eta-\ell X)q'.
\]
In particular \(p',q'\) have no common zero. If \(\ell\ge2\),
every nonzero combination \(R=a p'+c q'\) satisfies
\[
   \sum_{X\ne\pm2}(\operatorname{ord}_X R-1)_+
     +\sum_{X=\pm2}\operatorname{ord}_X R\ \le\ 1               \tag{6}
\]
at finite arguments. To see this, differentiate (5) and substitute
the inverse formulas. Then \(J_0(p'',q'')^t\) is an affine matrix
times \((p',q')^t\), with diagonal slopes \(1-\ell,b+1\) and
nonzero constant off-diagonals
\((2\ell+2-\eta)(1+1/b),-(2\ell-\eta)(1-1/\ell)\).
In the basis \(R,T\) for any independent \(T\), the coefficient
of \(T\) in \(J_0R'\) is a nonzero affine polynomial. Otherwise
the row of \(R\) would be a common eigenline of the slope and
the constant matrices. At zeros of \(R\), the indicated vanishing
orders are required of that coefficient since \(T\) is a unit.
This proves (6).

We also record the local test used at the few triple zeros.
It is the simple implicit-function and last gap argument of
the [cubic polar lemma](F4_CUBIC_POLAR.md). Write a competitor
near a fixed angular limit as \(u^{-e}t_*\exp Z\) with
\(Z\perp e\), \(e\) of omitted gap one, \(u\) of positive order
\(p_0\) in \(\epsilon\), and facet height \(a\) on \(e\).
Here \(p_0>A/a>1\). Set \(\phi=u^a\Phi\),
\(G=\partial_Z\phi,\ R=(a-u\partial_u)\phi\).
These are the angular and radial components of \(u^a F\).
For a fixed log vector \(v=w+s e\), \(w\perp e\), put
\(L=w\cdot G+sR\). Suppose \(\phi(0,Z)\) starts with a
cubic whose Hessian at the general projected normal is invertible.
Then the angular equation \(\partial_Z L=0\) uniquely solves
\(Z=O(u)\) as an analytic series in \(u\), with coefficients
regular near that general normal, by symmetry of the cubic tensor.

In this series suppose \(G,R\) start at integer order \(j\)
and their joint coefficient at \(j\) is nonzero at the general
limiting normal. Along the arc this forces
\(j=a-A/p_0<a\). At fixed \(v\) the radial kernel equation
gives \((a-u\partial_u)L=0\) after substitution of the moving
normal. The angular chain term vanishes by stationarity. Hence
\((a-j)L\) has order at least \(j+1\) in \(u\), impossible since
(1)–(2) give exact order \(j+1/p_0\). This excludes the arc.
The cited cubic lemma proves the necessary noncancellation in
generality for characters. For independent verification we
compute \(j\) directly for each cubic here.

## 10. Terminal angular weight on a facet

This is the C3 facet for \(i=2\) and the B3 facet for \(i=3\).
Write \(Q=P_m,\ P=P_{m-1}\), \(g=P/Q\), where
\[
 \begin{array}{c|cc}
          & m &\eta\\ \hline
 C3 & d+1 &0\\
 B3,\ d=2r &r+1&1\\
 B3,\ d=2r+1 &r+1&0 .
 \end{array}
\]
Up to a nonzero constant the face after division by its
radial monomial is
\[
  H=\prod_i Q(X_i)\,g[X_1,X_2,X_3]
\]
in the first two rows. In the third it is \(E H\) with
\(E=\prod_i(x_i^{1/2}+x_i^{-1/2})\). Indeed the Weyl determinant
has three consecutive columns \(P_{m+1},P_m,P_{m-1}\) over
the ordinary Vandermonde after removal of the single-letter
sine factors. The recurrence replaces the first by \(X P_m\).
In the odd B3 case the numerator has integral frequencies and
the denominator has half integral ones, giving the extra \(E\).
A choice of individual square roots is local and the sign can
be absorbed into the radial choice.

Suppose first that no node is a pole of \(g\). By (5),
\[
 J_0 g'=-(2m-\eta)+(2m+1-\eta)Xg-(2m+2-\eta)g^2 .
\]
If \(H=DH=0\), subtract an affine function \(L\) from \(g\)
as in §4. Its contact orders at the nodes are at least the
multiplicities, plus one at each distinct unpinned node. Substitution
of \(L\) into the differential equation gives an error polynomial
of degree at most two. By contact it has at least three zeros
with multiplicity, because the derivative can lose one order
only at unpinned nodes. So \(L\) solves the equation identically.
A single unpinned contact then forces \(g=L\) by local uniqueness,
impossible since \(g\) has poles.

For all pins and for the pole cases use partial fractions
\[
        H=\sum_{Q(a)=0} c_a\prod_i \frac{Q(X_i)}{X_i-a},
           \qquad c_a=P(a)/Q'(a)>0 .
\]
Positivity follows immediately from (5) at the simple zeros
of \(Q\) in \((-2,2)\). At all pins the summands have the
same sign. At just one distinct pole the corresponding summand
is the sole survivor and nonzero. With two distinct poles the
partial at a singly occurring pole is nonzero by the other
summand. At three distinct poles the Hessian has zero diagonal
and nonzero off-diagonal entries, since each mixed term comes
from the third summand. These tuples are finite and excluded
by (3). This exhausts \(H\) itself.

In the odd B3 case consider now the zeros of \(E\). With one
letter at \(-1\), a singular zero needs \(H=0\). By the preceding
test \(DH\ne0\), and its component in that letter is zero by
inversion. The Hessian of \(EH\) then forces a zero component
of the normal in that letter, impossible by the orbit test of
§7. With two such letters and \(H\ne0\), the Hessian forces
the same condition. With two such letters and \(H=0\), the third
letter is unpinned and the zero of \(H\) in it is simple. There
are finitely many choices since \(H(-2,-2,2)\ne0\). With three
such letters \(H\ne0\). In both remaining cases we have a fixed
limit and the leading angular term is a nonzero multiple of
\(Z_1 Z_2 Z_3\) in angular logs. The Hessian of this cubic is
invertible when no coordinate vanishes. A general projected
normal satisfies this by §7.

Here the test of §9 has \(j=1\). To check it directly, in the
shifted Weyl numerator the first omitted step is \(s_4\).
It changes the B3 label \(d\) to \(d+1\), with a minus sign.
The omitted denominator factors after removal of the highest
monomial are units with constant limit one. The coefficient at
\(u\) in \(\phi\) is therefore the negative even-row character
plus an analytic multiple of the original face. Indeed a shifted
Weyl term of omitted deficit one must use the omitted reflection
first on the shifted highest weight, up to the retained left
Weyl action. Equivalently, simple-root deficits on the shifted
highest weight are sums of positive roots in the inversion
expansion with positive integral coefficients. On the minimal
left representative all inversion roots involve the omitted node,
so the length is at most one.

At three \(-1\) letters this new even row is nonzero by the
all-pin test. At two such letters it or its derivative in the
third letter is nonzero by the no-singular-zero test there.
Since \(a=3d>1\), the coefficient of \(u\) in \((G,R)\)
at \(Z=O(u)\) is thus nonzero. The old face, cubic at zero,
does not affect it. This proves the exclusion.

## 11. Middle angular weight on a facet

Here \(i=2\) on B3 or \(i=3\) on C3. Take \(p,q\) from (5)
with \(\ell=d+2\) and \(\eta=1,0\) respectively. The Weyl
formula after removal of the radial monomial is, up to sign,
\[
       f=\frac{\det(r(X_1),r(X_2),r(X_3))}
                    {\prod_{i<j}(X_j-X_i)},\qquad r(X)=(1,p(X),q(X)),
                                                               \tag{7}
\]
using rows in the numerator. We classify the possible singular
zeros including confluent nodes.

By (5), equal images at two **different** nodes force
\(pq=-\eta\). This gives \((p,q)=(\pm1,0),(0,\pm1)\) in C3
and \((\sigma,-\sigma)\), \(\sigma=\pm1\), in B3. All such
nodes are therefore confined to a finite list. In C3 they are
unpinned. The tangent directions at any two different nodes
of the same image there are distinct by (5). Indeed the ratio
\(p'/q'=X/2\) at \(q=0\), and \(q'/p'=X/2\) at \(p=0\).
In B3 the tangent at any **unpinned** preimage of a repeated
image is \(p-q=2\sigma\), again by (5). More precisely
\[
             p(2\cos\theta)-q(2\cos\theta)=2\cos(\ell\theta).
\]
Hence this line has contact exactly two there. The only possible
pinned preimage is \(-2\), where the contact is one in \(X\),
thus two in angular logs.

First suppose the three nodes and their images are pairwise
distinct. Equation (7) gives a line \(L=A p+B q+C=0\)
through the three images. At each unpinned node singularity
requires \(L'=0\). There are only finitely many tuples of
this kind. On a curve of such tuples, differentiating the
three incidence conditions shows that the differential of
the line coefficients annihilates all three rows, since any
pinned argument is constant. As the rows span the line the
projective line is constant. Then the nodes are constant as
well. At a singular zero all mixed Hessian entries vanish by
tangency or pinning. A diagonal entry vanishes only at added
contact, meaning \(L''=0\) at an unpinned node or \(L'=0\)
at a pin. By (6) for \(R=L'\) there can be at most one such
node. Thus the Hessian has rank at least two.

Next take distinct nodes with just two equal images. The line
through the two images must be tangent at each unpinned preimage
of the double image, by differentiating the corresponding
row. This is impossible in C3. In B3 at least one of the two
preimages is unpinned. The line is fixed by the preceding
tangent calculation and thus the third node also lies in a
finite list. Both double-image diagonal entries are nonzero by
the exact angular contacts just computed. Their mixed entry
vanishes since both first derivatives belong to that line or
are zero. Again we have rank at least two.

For a double node \(x\) and another node \(y\ne x\), the rows
become \(r(x),r'(x),r(y)\). The first two are independent.
Let \(L\) now be the tangent line at \(x\). It contains \(r(y)\).
Write \(D_{ij}=\det(r^{(i)}(x),r^{(j)}(x),r(y))\). Perturbing
the first two nodes to \(x+u,x+v\), the numerator divided by
\(v-u\) through degree two is
\[
   D_{01}+\frac{u+v}{2}D_{02}
      +\frac{u^2+uv+v^2}{6}D_{03}+\frac{uv}{2}D_{12}.
\]

* If \(r(y)\ne r(x)\) and \(x\) is unpinned, singularity forces
  \(L''(x)=0\). This makes \(D_{12}=0\). Then \(L'''(x)\ne0\)
  by (6), so \(D_{03}\ne0\), giving a rank-two block. The
  choices are finite since an inflection requires
  \(p'q''-p''q'=0\), a nonzero polynomial by the different
  degrees. If \(x\) is pinned, \(L''(x)\ne0\) by (6), and
  \(D_{02}\ne0\) gives a rank-two diagonal block. In both cases
  the possible \(y\)'s are finite once \(x\) is fixed.
* If \(r(y)=r(x)\), then either \(y\) is pinned or \(L\) must
  also be tangent there. This rules out C3 and rules out
  \(x=-2\) in B3, since the unpinned tangent at \(y\) would
  have contact one at \(-2\). Thus \(x\) is unpinned in B3.
  Now \(D_{0j}=0\) for all \(j\), and \(D_{12}\ne0\) by exact
  second-order contact. This also gives a rank-two block.

At a triple node \(x\), vanishing requires \(L''(x)=0\) for
the same tangent line, impossible at a pin. Otherwise (6) gives
\(L'''(x)\ne0\), and the derivative on the diagonal of
\(\det(r,r',r'')\) is nonzero. Thus this is not a singular zero.

Finally consider three distinct nodes with **all** images equal.
In C3 two independent angular tangent directions give a nonzero
mixed entry with both corresponding diagonal entries zero by
the other equal rows. This gives rank at least two. All the
finite rank-two cases above are excluded by (3), since the
angular Hessian could only have image in the prescribed target
line. The remaining B3 triples require their third derivatives.

## 12. The B3 triple and its deformation

The remaining tuples have \(X_i=2\cos\theta_i\) distinct,
\(0<\theta_i\le\pi\), and \(\cos(\ell\theta_i)=\sigma\)
for one common sign. We may invert individual letters to
choose these phases. Write the displaced phases as
\(\theta_i+y_i\), where all three \(y_i\) are the angular log
displacements times the same nonzero scalar. Put
\[
  r_i=\cot(\theta_i/2),\quad t_i=\sigma\ell r_i y_i,\qquad
  E_i=2\cos(\theta_i/2),\quad E=E_1E_2E_3 .
\]
The \(r_i^2\) are distinct, with at most one zero. For column
vectors write \([f,g]=\det(\mathbf1,f,g)\), with products and
powers of entries taken componentwise. The initial angular
cubic from (7), up to a constant unit, is
\[
                   -\sigma\ell^2 [y^2,t].
\]
Indeed \(p=V+T,\ q=-V+T\) with
\(V=\cos(\ell(\theta+y)),\ T=\sin(\ell(\theta+y))\cot((\theta+y)/2)\).
Thus \([p,q]=2[V,T]\) with \(V=\sigma(1-\ell^2 y^2/2)+O(y^4)\)
and \(T=t+O(y^2)\).

### The Hessian at a general projected normal

The cubic is proportional to
\[
        C(y)=\sum_{\rm cyclic}r_i y_i(y_j^2-y_k^2).
\]
It is real harmonic and projectively smooth over \(\mathbb C\).
If all \(r_i\ne0\), use \(z_i=r_i y_i,\ b_i=r_i^{-2}\).
Then \(C\) is, up to sign, \([b z^2,z]\). At distinct
\(z_i\) a singular point would give a common tangent to the
three parabolas through the points \((z_i,b_i z_i^2)\).
Indeed each differentiated row must be in the same line.
The tangent with slope \(m\) has intercept \(-m^2/(4b_i)\),
so the three cannot agree unless all \(z_i=0\). If just two
\(z_i\) coincide, the determinant vanishes only if that pair
is zero and the partials in the pair do not vanish. If all
coincide at a nonzero value, expansion in the last column gives
a nonzero differential by distinctness of the \(b_i\). When
\(r_3=0\), the restriction to \(y_3=0\) is a squarefree binary
cubic. For \(y_3\ne0\) the third derivative equation gives
\(r_1 y_1=r_2 y_2\). By the equation \(C=0\) and distinct
squares this forces both sides zero, and the first two partials
then do not vanish.

For use also in other angular tests, the Hessian of **any**
real harmonic projectively smooth ternary cubic is invertible
at a general point of every real-defined plane. Here is a
short proof. Otherwise choose independent real \(u,v\) spanning
the plane \(W\) and write \(A=C''(u), B=C''(v)\). Every nonzero
real combination of the matrices is nonzero by smoothness, and
has rank two by zero trace and the assumed singularity. By an
orthogonal change of basis and scaling take
\(A=\operatorname{diag}(1,-1,0)\). Then
\(\det(A+tB)=0\) implies \(B_{33}=0,\ B_{13}^2=B_{23}^2\).
If the latter two entries vanish, the common real kernel vector
\(n\) gives \(C''(n)\) killing \(W\) by cubic symmetry. A real
symmetric trace-zero matrix of rank at most one is zero, impossible.
Otherwise \(B_{23}=\delta B_{13}\), \(\delta=\pm1\), and
\(\det B=0\) with zero trace gives \(B_{12}=0\).
Consequently both forms vanish on the plane
\(U=\langle e_3,e_1-\delta e_2\rangle\). The cubic tensor
vanishes on \(W\times U\times U\). If \(W\ne U\), a nonzero
vector in the intersection has gradient orthogonal to both
planes, impossible. If \(W=U\), the gradient on the plane
takes values in a fixed line and hence vanishes at some
nonzero complex vector by the binary quadratic equation.
This too contradicts smoothness.

The projection of \(S\) onto the facet angular space is a
real-defined plane or the whole space. The preceding result
therefore gives the required invertible Hessian at the general
projected normal. This suffices already by the
[cubic polar lemma](F4_CUBIC_POLAR.md).

### Direct computation of the first surviving order

For a second check we exhibit the leading deformation and apply
the elementary test in §9. Take the radial variable \(u\) of
omitted simple gap one at node 4. In the shifted Weyl formula
the terms through deficit two in the numerator come from
\(1,s_4,s_4s_3\). Indeed every inversion root of a minimal
left representative uses node 4, and a reduced word of length
two beginning with 4 must next use node 3, since the other
nodes commute with 4. The label calculation gives B3 weights
\(d\omega_2,d\omega_2+\omega_3,(d+1)\omega_2\) in B3 numbering.
Thus up to multiplication by a unit, in the indicated order,
the terms are
\[
        [p,q]-u E(y)[U_\ell,U_{\ell-1}]
                        +u^2[P_{\ell+1},P_\ell] .
\]
Here \(E(y)=\prod_i 2\cos((\theta_i+y_i)/2)\) and \(\eta=1\)
in \(P\). The Vandermonde is a unit at these distinct arguments,
as are the omitted denominator factors. Changing a lift can
replace \(u\) by a constant multiple and has no effect on the
test. All terms have total degree at least three in \(u,y\),
so the extra unit only contributes its constant at degree three.

Assume first all letters are unpinned. Modulo a pure \(u^3\)
term the degree-three part is
\[
       -\sigma[b t^2,t]+\frac{uE}{2}[b t,t]
                         +\sigma u^2 [X,t].
\]
For the middle term use \(U_\ell+U_{\ell-1}=p\),
\(U_{\ell-1}=2T/(X(y)+2)\), \(b_i=4/(X_i+2)-1\).
The last term follows from \(P_{\ell+1}=X(y)p-q\).
Set \(\tau=t-\sigma uE\mathbf1/4\). The expression becomes
\[
             -\sigma[b\tau^2,\tau]+\sigma u^2[D,\tau],
      \qquad D_i=X_i+\frac{E^2 b_i}{16}.
\]
For distinct indices \(i,j,k\) we have
\[
               D_i-D_j=(X_i-X_j)(2-X_k)/4\ne0 .
\]
Thus the residual linear form is nonzero.

If \(\theta_3=\pi\), the same computation directly in \(y\)
gives the first term \(-\sigma\ell^2[y^2,t]\) with \(t_3=0\),
and the middle term is
\[
            \sigma\ell u E_1E_2 y_3 [e_3,t].
\]
Indeed \(E(y)=-E_1E_2 y_3+O(y^2)\) and
\(U_{\ell-1}(-2)=-\sigma\ell\). Shift \(y_3\) to
\(y_3-u E_1E_2/(2\ell)\) in the cubic. The residual linear
term is again \(\sigma u^2[D,t]\), now with
\(D=X+(E_1E_2)^2 e_3/4\). The same difference formula holds,
so the linear form on \(t_1,t_2\) is nonzero.

In the translated coordinates the stationary angular displacement
from §9 is \(O(u^2)\). Indeed at order one only the invertible
polar of the translated cubic acts on the displacement coefficient.
The radial component in the angular equation has gradient of
order at least two on any \(O(u)\) displacement. Hence the
coefficient of \(u^2\) in the angular gradient is precisely the
nonzero residual linear form up to units, and the radial component
has order at least three. This gives \(j=2\), excluding the last
case by §9. Together with the angular separation of §7 the
proof on the inner rays is complete.

## Audit for the inner rays

Run `python tools/audit_f4_single_rays_inner.py` with SymPy.
The [checker](tools/audit_f4_single_rays_inner.py) starts with
the simple reflections, reconstructs all 1152 Weyl elements,
and checks the angular normal figures, orbit restrictions and
all low shifted numerator terms with symbolic \(d\). It verifies
(5) by generating functions and recurrence, the differentiated
system for (6), and the degree-three translations at both signs
with and without a pin.

For an algebraic check independent of the tangent proof of
smoothness in §12, put \(a=r_1,b=r_2,c=r_3\). Multiply the three
quadratic partials of \(C\) by the six monomials of degree
two. In degree four the resulting \(15\times18\) matrix has a
minor
\[
     1728 b^3 (a^2-b^2)^2(a^2-c^2)^2(b^2-c^2)^2 .
\]
The script computes this polynomial exactly. Permuting indices
so \(b\ne0\), the partials consequently generate every quartic,
which rules out a projective singularity. These checks are
identities or finite root and simple-root-lifting certificates,
with no highest-weight cutoff.

The conclusion concerns generic ramification on the nonconical
branch. It does not determine the behavior over arbitrary special
values. The proof above covers supports of size one.


## 13. A direct route from the geometric inputs to the symmetric group

**Corollary.** In each of the four families \(d\omega_i\)
the monodromy on actual inverses is \(S_N\) over the ordered
Cartan, the simultaneous Weyl quotient and the Lie algebra,
where \(N\) is the generic degree. This proof uses the
single fold established above. It requires no primitivity,
orbital, parity, stabilizer or permutation classification input.

### Which geometric inputs enter

The [end determinant](WALL_FOLD_F4_END.md) and
[inner determinant](WALL_FOLD_F4_INNER.md) supply irreducibility
and reducedness of \(J\). Only the determinant assertions enter.
The centered orbit hull and width tests there concern the **Weyl
group acting on exponents**. For \(d=1\) at the inner nodes use
the independent full-width sections of
[the ray review](F4_RAY_REVIEW.md), §1. This route avoids using
any previous inverse monodromy calculation even for these two
smallest labels.

Here is an independent reproduction of those sections.
The [outer checker](tools/audit_f4_single_rays.py) uses
Freudenthal's weight recursion in the simple-root lattice
and copies multiplicities by the four reflections. For dominant
\(\mu\) the recursion only needs higher weights and their Weyl
translates. If \(\mu+j\alpha\) for positive \(\alpha\) and
\(j>0\) is a weight, its dominant translate has still greater
height than \(\mu\), by successively reflecting negative labels.
The dominant search box is \(0\le\mu_i\le\lambda_i\) in
simple roots. The resulting dimensions are \(1274,273\).
The checker forms the log Hessian from its monomials, independently
of the exterior-square calculation in that review. It obtains
widths \(24,16\) and smooth zeros modulo 29 in the indicated
sections, and width 10 with a smooth zero for the angular
C3 determinant. These are the maximum possible widths by
the bounds in that review. The irreducible section test, Weyl
transport, and the smooth-zero test therefore apply as stated
there. In particular the reference to the fundamental cases
in the inner determinant theorem introduces no permutation
hypothesis.

For separation, the central angular translations have orders
two on the ends and six in the interior, acting faithfully on
the radial choices. Indeed the active root projects to a generator
of the inactive weight modulo root lattice in each case, of
order two at an end and of orders two and three on the two
factors in the interior. Thus one takes one radial representative
per orbit, retaining **every** angular point at that representative.
The opposite vertex contributes the sign-reversed radial equation,
disjoint from the first. This is a lattice calculation.

On the outer rays it suffices to test angular inverses along
the family through the chosen equal-letter fold of §1.
Suppose the same critical image occurs up to a fixed scalar of
modulus one. The angular kernel line is the same on both germs,
by differentiating their common image at a general point.
Specialize to the diagonal fold. For C3 there is no escape
by the proper-face check in §6. Equal gradient entries and the
diagonal kernel at the limiting competitor give, with vector
letters \(x,y,z\),
\[
    xyz(D_x-D_y)P=(x-y)
                [\,2x+2y+z+2z^2(x+y)+xyz\,].
\]
If \(x\ne y\), the bracket and its common log derivative
vanish. The linear and cubic parts therefore vanish separately.
All distinct letters contradict the three resulting linear
equations. Two equal letters \(x=y\ne z\) give both
\(3x+2z=0\) and \(2x+3z=0\) from the pair \(x,z\).
Thus the letters are equal. The diagonal kernel requires
\(X(3X^2-7)=0\). At \(X=0\) each output has modulus 2,
different from the selected one. The other two choices of
\(X\), with their vector lifts, give just two points per
output sign.

For B3 let \(y_i=2D_iP\) and \(Q_*=P^2\). Then
\[
          \prod_i(Q_*-y_i^2)=64Q_*^2,\qquad
          x_i=\frac{P+y_i}{P-y_i}.
\]
At the chosen specialization each \(y_i\) stays nonzero.
This monic equation has unit constant term there, so \(Q_*\)
is a unit and every \(Q_*-y_i^2\) stays a unit as well.
All letters have finite nonzero limits, necessarily equal.
The diagonal kernel gives \(r^2=-1/2\) as in §1. The two
vector choices and two spin lifts again give just two points
per output sign. In both calculations the local critical map
is injective at each of the resulting folds. Thus a third
generic branch point cannot specialize to either fold.
For the first correction in §6 the checker independently
evaluates the four ratios by
\(\operatorname{Sym}^2P=(P(t)^2+P(t^2))/2\) on the diagonal,
using the [two-layer coefficients](WALL_FOLD_F4_END_SYMMETRIC.md),
§1. This needs no monodromy input for either angular system.

On the inner rays the only further separation input is
[the line calculation](F4_RAY_REVIEW.md), §3, through the
critical-value slopes. Here is an independent test at
\((a,c)=(11,4)\) over \(\mathbb F_{1009}\), with the same
notation \(p,g,h,x,y,z,R\) for homogeneous coordinates.
Use \((x,y,z)=(t,1+c(t-1),1)\) when \(k=1\). For \(k=2\)
put \(A_0=2t^2+(1-c)t-2c,\ B_0=5(t-c)\) and use
\((A_0-B_0,A_0-tB_0,A_0)\). The
[inner checker](tools/audit_f4_single_rays_inner.py) verifies
\(h=cg\) and independence of the three quadratic coefficients
in the latter parametrization. Put
\[
       D=pg(p-ag)(p+ag)xyz,\qquad C=D R'/R.
\]
The degrees of \(D,C\) are \(6,5\) and \(21,20\), respectively.
They are coprime and squarefree. The single additional simple
zero of the homogeneous \(D\) at infinity is \(z=0\) in the
first case and \(g=0\) in the second. Thus these counts
exhaust the nonzero finite branch arguments, just as in the
line calculation. For \(n=\deg C\), take coefficient rows
in ascending order modulo \(C\) of
\[
          g^{2j}p^{2(n-1-j)},\qquad 0\le j<n .
\]
Their determinants are \(960,644\bmod 1009\), respectively.
As \(p\) is invertible modulo \(C\), the powers of
\((g/p)^2\) span the reduced algebra. Hence its values at the
\(n\) geometric roots are distinct. The degree and nonvanishing
checks lift to characteristic zero. Differentiating critical
values of \(R\) in \(a\) now gives distinct log derivatives
\(6a(g/p)^2/(1-a^2(g/p)^2)\). This excludes coincidences
with every prescribed finite list of ratios on a general line.
Only these local collisions and the actual-label reconstruction
are needed in §7.

### One transposition and the conical divisors

Let \(V\) be the ordered target. The exact identity
\(d\Phi=\langle F,d\log t\rangle\) confines every exceptional
divisor of nonproperness to a linear hyperplane through zero.
Indeed in the finite normalization of \(V\) in \(\mathbb C(T)\)
the basis characters and their inverses are regular off the
divisors where their order vector \(v\) is nonzero. There
they identify the normalization with the torus over that
target open. At a general point of each excluded divisor
the displayed exact differential has at most a log pole,
hence has zero residue, giving \(\langle F,v\rangle=0\).
See the [hyperplane theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Thus at the general point of our nonconical branch \(B\)
the inverse problem is finite. The critical divisor is
irreducible and maps dominantly onto \(B\). By §§1–12 there
is one ordinary fold over the general point, and all other
points are étale. The local meridian really is **one**
transposition on the entire \(N\)-point set.

Delete \(B\) and the hyperplanes from \(V\), obtaining a finite
étale inverse problem on a connected open with connected
total space since the latter is open in the torus. Let \(H\)
be the transitive monodromy and \(H_0\) the normal subgroup
generated by meridians of \(B\). On the \(H_0\)-orbits the
action factors through the complement of just the hyperplanes.
Indeed a null homotopy there can be perturbed to meet \(B\)
in finitely many transverse points in its smooth locus,
so the kernel is normally generated by the meridians.
Base near zero, where \(F(1)=0\) and \(D F(1)\) is invertible
by positivity of the weight second moment. Every loop in
the hyperplane complement is represented in this small
neighborhood by radial contraction and a change of base path.
It can be perturbed there off \(B\), and the local inverse
through 1 fixes its sheet. Its \(H_0\)-orbit is consequently
fixed by all of \(H\). Transitivity gives a single orbit.
This is the [conical inertia argument](CONICAL_INERTIA_THEOREM.md).
A transitive group generated by transpositions is symmetric,
since its edges form a connected graph. Hence \(H_0=H=S_N\).

Finally restrict further to regular semisimple Cartan targets,
which does not shrink the permutations by path perturbation.
The centralizer of such a target is \(T\), and every group
inverse centralizes its target by equivariance. The ordered
family therefore gives the same inverse labels on the group.
Ordering also recovers all the quotient inverse labels because
the Weyl group acts freely on these targets. Both larger bases
contain the ordered permutations, proving the corollary.
