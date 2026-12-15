# Exclusion of real competitors through face multiplicity three

Use the [real marked chart](A_STRICT_PARITY.md) (1)–(2) with
\(G=\mathrm{SL}_n,\ n\ge5\), \(r=n-1\). For this argument no
assumption on Puiseux denominators is needed. All derivatives
except the indicated parameter derivatives are in log coordinates.
The varying real competitor has equal gradient and common conormal,
with a strictly dominant highest weight that may differ from
the marked weight. These are project deductions. The inputs are
the vertex construction, the type A root strings, the Weyl radial
equation, and ordinary calculus and convexity.

**Theorem.** If the competing height \(h\) exceeds the marked
height \(A\), then the initial face character of the competitor
has a zero of multiplicity **at least four** at the leading
units. This is a necessary condition, not a sufficiency assertion.
The [alternant bound](A_STRICT_PARITY_MULTIPLICITY.md) may
be applied before making any height comparison.

## 1. Contact with the tangent cone

Write \(s=\epsilon^{-w}(u+o(1))\) for the competing point.
Its exposed face character \(\psi\), including the scalar and
monomial, vanishes at \(u\) together with its log gradient, by
the leading gradient equations and pairing with \(w\).
Let \(m\ge2\) be its multiplicity there on a general angular
patch, and put
\[
      C_m(X)=\frac1{m!}D^m\psi(u)[X^m].
\]
Use \(z\) for the \(r-2\) angular parameters and
\(T=\operatorname{im}d_z\log u\), \(t=\dim T\).
Write \(K=\lambda^\perp\), \(\pi\) for orthogonal projection
onto \(K\). In the notation of (1) of the marked chart the
angular contacts satisfy
\[
 T\subset K,\qquad \sum_j dY_j\wedge d\log u_j=0,\qquad
 d_\xi Y\cdot v=0,\qquad
 d_\xi Y\cdot d_\xi v\ne0\quad(\xi\ne0).
 \tag{1}
\]
These are the [exactness and variance calculations](A_STRICT_PARITY_MULTIPLICITY.md)
at (10). The third identity is homogeneity of the
degree-one support function there. In particular \(dY\)
modulo \(\lambda\) maps the angular tangent space isomorphically
onto \(K\cap v^\perp\). Differentiating the vanishing
\((m-1)\)-st derivatives of \(\psi\) shows that \(C_m\)
is invariant under translations by \(T\).

**Lemma.** For \(m\ge3\) one has
\[
                         D C_m(v)\ne0 .
 \tag{2}
\]
First \(C_m\) is squarefree. With \(J\) the product of
roots in the equal-letter subsystem, the [weighted radial
identity](REGULAR_REAL_ODDNESS.md) gives
\(\operatorname{div}(J^2\nabla C_m)=0\).
The polynomial is invariant under the equal-letter reflections
because the face character is. For a homogeneous invariant
polynomial \(R\) of degree \(p<m\), the operator
\(\mathcal L=\Delta+2\nabla\log J\cdot\nabla\) sends \(R\)
to an invariant polynomial of degree \(p-2\), or zero, by
reflection symmetry. Integration by parts on the unit ball yields
\[
 (p-m)\int_{\mathbb S}J^2 C_m R
                =\int_{\mathbb B}J^2 C_m\mathcal L R .
\]
Induction on \(p\), using homogeneity, gives zero. By averaging
\(R\) this holds also for arbitrary homogeneous polynomials of
degree \(p<m\). A nonconstant repeated real factor would give
\(C_m=D^2 R\), making the integral with \(R\) strictly positive.
A repeated nonreal prime gives a repeated real factor on
including its conjugate. This proves squarefreeness.

Suppose \(D C_m(v)=0\) generally and \(v\notin T\). Along a
local fiber of the map \(z\mapsto u\), both \(C_m\) and \(T\)
are fixed, using constant rank on the chosen patch. The map
to the projectivization of \(V/T\) given by \(v\bmod T\)
is immersive on this fiber. Indeed \(d_\xi\log u=0\)
implies \(d_\xi Y\perp T\) by (1); hence
\(d_\xi v\in T+\mathbb Rv\) would force \(\xi=0\).
The projective singular locus of the squarefree polynomial
on \(V/T\) has dimension at most \(r-t-3\), whereas the
fiber has dimension \(r-2-t\). This is impossible.

If instead \(v\in T\) generally, then \(d_\xi v\in T\)
along that same fiber and (1) makes the fiber zero-dimensional.
Thus \(t=r-2\). The leading units lie in a fixed translate of
the codimension-one torus with tangent \(K\), since
\(\lambda\cdot d\log u=0\). In root coordinates use a primitive
integral exponent proportional to \(\lambda\), and remove any
monomial from the face. The restricted face character would
have a factor of multiplicity at least \(m\): the image of
\(u\) already has dimension \(r-2\) in the \((r-1)\)-dimensional
torus and all derivatives through order \(m-1\) vanish there.
Equivalently take the algebraic locus of these vanishings;
it contains a local immersed patch of that dimension.

To exclude this, project the face polytope along the regular
vector \(\lambda\). Every vertex of the projection is retained,
since an edge over a vertex would be parallel to \(\lambda\),
impossible for a root edge in rank at least four. A projected
edge comes from an edge or a two-face. In the first case the
restricted edge polynomial is a root string, with only simple
nonzero zeros even after a power substitution. In the second
case \(\lambda\) lies in the direction space of the two-face.
A hexagon uses only three letter slots, impossible for regular
\(\lambda\) when \(n\ge5\). A parallelogram carries a product
of two root strings by the two commuting lowerings. Both
strings still project nontrivially. Thus every projected edge
has nonzero root multiplicities at most two. No nonmonomial
Laurent factor can occur cubed. Indeed expose an edge of its
Newton polytope as an edge of the sum by a generic functional
in its relative normal cone. All summands exposed there are
vertices or parallel edges, so the cube would remain on that
edge. This also proves that no component vanished identically
under the projection. We have excluded \(v\in T\), proving (2).

The same proof excludes \(m=2\) outright for \(n\ge6\):
the limiting Hessian kills \(v\), while a regular \(\lambda\)
uses at least five slots and hence even a projected
parallelogram is impossible. Thus all projected edges would
be simple. For \(n=5\) a proper face has blocks of length at
most four. Two simple blocks are already excluded by the
[contact test](A_STRICT_PARITY_MULTIPLICITY.md). A single
double block with at most two odd labels has only finitely
many possible kernels of codimension at least two by (8a)
there. A block with three odd labels has length four and is
all odd. The [Weyl factorization](REGULAR_REAL_ODDNESS.md)
gives a product of root factors times a real unit, so at a
double zero its kernel is likewise from a finite list of
codimension two. No such list can contain a general normal
in \(\lambda^\perp\). This disposes of multiplicity two.

There is a stronger consequence of the immersion argument.
For \(m\ge3\) the image of each general fixed-\(u\) fiber is
open in \(\mathbb P(K/T)\) locally, by equality of dimensions.
In particular
\[
       C_m(v)=0\ \hbox{generally}
                   \quad\Longrightarrow\quad C_m|_K=0 .
 \tag{3}
\]
All the dimension statements use real open patches of the
algebraic parameter family. Equivalently one can use formal
local coordinates at a general real point: only finitely many
coefficients and derivatives enter the rank tests.

## 2. A cubic alternant tangent cannot have a regular linear factor

**Lemma.** At a real triple zero of a proper type A face
character in the stated ranks, \(C_3\) is not divisible by
the linear form \(\lambda\). Consequently
\[
                         C_3(v)\ne0
 \tag{4}
\]
at general parameters by (3).

The face character is a monomial times a product of Schur
characters on disjoint blocks. Each tangent factor uses only
the directions of its own block and is invariant under common
translation within it by homogeneity. Thus if the regular
linear form \(\lambda\) divides their product it must occur
in a single block. All letters outside that block must have
zero \(\lambda\)-coordinate. A proper face has at least two
blocks, and a regular weight has at most one zero coordinate.
Thus the block has length \(l=n-1\), all \(\lambda_i\) on it
are distinct and nonzero, and we may work in its independent
\(l\) letter logs. We use \(\lambda\) also for the restricted
sum-zero vector. When \(l=4\), (8a) of the
[alternant bound](A_STRICT_PARITY_MULTIPLICITY.md) forces all
three labels odd at a triple zero. The real tangent factors
are then roots by the [Weyl factorization](REGULAR_REAL_ODDNESS.md),
which proves the lemma in that case. Take \(l\ge5\).

### Equal letters

An equal-letter permutation sends any linear factor to another.
If three letters coincide, the orbit of \(\lambda\) contributes
six distinct lines. If two disjoint pairs coincide, it contributes
at least four. In each case at least one other nonzero coordinate
is fixed, preventing identifications by proportionality. Thus
there can be just one equal pair. Write \(X,Y\) for its log
increments, \(Z\) for the others, \(a,b\) for its two nonzero
\(\lambda\)-entries, and \(L=L(Z)\) for the remaining linear
form. The numerator determinant has leading term of degree four
of the form
\[
 (X-Y)(aX+bY+L)(bX+aY+L)\big(c(X+Y)+M(Z)\big),
 \tag{5}
\]
since the character tangent is symmetric under the interchange.
A nonzero scalar is absorbed into the last factor.

If \(c\ne0\), both the \(X^4\) and \(X^3Y\) coefficients
are nonzero, proportional to \(abc\) and \(c(a^2+b^2)\).
Keep the other columns fixed. In the two-dimensional quotient
by the other columns use \(V_j\) for the order \(j\) Taylor
column of the equal letter. The \(X^4\) term guarantees this
quotient and \(V_0\ne0\). The lower terms \(X,X^2,X^3\)
force \(V_1,V_2,V_3\) proportional to \(V_0\), impossible
for the \(X^3Y\) term. If \(c=0\), take a term \(Z_i\)
of \(M\) with nonzero coefficient. Both \(X^3 Z_i\) and
\(X^2Y Z_i\) have nonzero coefficients by \(ab\ne0\) and
\(a^2+b^2-ab>0\). Hold the other columns fixed, taking
column \(i\) at its first derivative. The lower terms
\(XZ_i,X^2 Z_i\) now force \(V_1,V_2\) proportional to
\(V_0\ne0\), again impossible. This argument uses the
actual determinant rather than its eigenvalue equations.

### Distinct letters

At distinct letters the character and numerator have the
same leading term up to a scalar. Write \(A_i\) for column
\(i\), \(A_i^{(j)}\) for its log Taylor columns,
\(W=\langle A_i\rangle\), and \(d=\operatorname{codim} W\).
The determinant is nonzero as a function, and \(1\le d\le3\).
If \(d=3\) the leading cubic is multiaffine, since three
columns have to change. A linear factor involving every
variable would force the other factor to be constant by
additivity of individual degrees.

Suppose \(d=2\), and write the proposed cubic as
\[
               \lambda(X) Q(X),\qquad Q(X)=X^t D X
\]
with \(D\) symmetric. Varying one column cannot repair rank,
so \(D_{ii}=0\). Translation invariance gives \(D\mathbf1=0\),
and the ordinary harmonic equation at distinct letters gives
\(D\lambda=0\) since \(\operatorname{tr}D=0\).
For each \(i\), let \(L_i\) denote the coordinate functional
on the two-dimensional column relation space, and call \(i\)
active when \(L_i\ne0\).

If \(D_{ij}\ne0\), the terms \(X_i^2X_j,X_iX_j^2\) are
both nonzero. Deleting \(i,j\) must leave independent columns,
equivalently \(L_i,L_j\) are independent. Both first Taylor
columns have nonzero image modulo \(W\), and the vanishing
quadratic term \(X_iX_j\) says their images are proportional.
Every other active \(k\) has \(L_k\) independent from at
least one of \(L_i,L_j\). Applying the same quadratic test to
that pair, all active first Taylor columns project into a
single line modulo \(W\). Thus every mixed triple coefficient
on distinct active indices vanishes, since replacing three
columns by such first derivatives cannot span the quotient.
Equivalently, with \(R_{ij}=D_{ij}/(\lambda_i\lambda_j)\)
for \(i\ne j\),
\[
              R_{ij}+R_{ik}+R_{jk}=0
                    \quad(i,j,k\text{ distinct active}).
\]
With at least five active indices, subtract the equations
for two choices \(k,l\). The differences
\(R_{ik}-R_{il}\) sum to zero in all pairs of the at least
three remaining indices, hence are zero. All edge values
are then equal and zero. With four active indices the
triangle equations imply that each row sum is zero by
adding all triangles and subtracting the opposite one.
The other two row equations have weights \(\lambda_j\)
and \(\lambda_j^2\) by \(D\mathbf1=D\lambda=0\). These
three equations force each row zero by Vandermonde. With
fewer indices just the latter two equations suffice. This
contradicts \(D_{ij}\ne0\) in every case.

For \(d=1\) define active indices by the unique column
relation up to scale. There are at least two, and if there
are only two the corresponding columns are proportional.
Distinct nonzero real letters then have ratio \(-1\) and
all exponent gaps are even. This is the all-odd case already
excluded. Let \(f\) be a nonzero functional annihilating
\(W\). For active \(i\), deletion leaves a basis of \(W\),
so the vanishing linear and quadratic terms give
\(f(A_i^{(1)})=f(A_i^{(2)})=0\).
Restrict to the at least three active variables. The cubic
there is a sum of pure cubes. It cannot be divisible by
the restriction of \(\lambda\) unless identically zero:
solve the hyperplane equation for one variable and compare
the mixed terms in its cube. On the inactive variables the
determinant vanishes identically, since the active columns
remain dependent. Thus \(Q\) can have only cross terms.

Suppose \(D_{ik}\ne0\) for active \(i\) and inactive \(k\).
The term \(X_i X_k^2\) is nonzero. This means the columns
other than \(i,k\), together with \(A_i^{(1)}\), are a basis
of \(W\). The absent term \(X_i X_k\) then forces
\(A_k^{(1)}\in W\). But \(A_i^{(2)}\in W\) as well, so
the required \(X_i^2 X_k\) term is zero. This last
contradiction proves the lemma.

## 3. Removing faster Hessian directions at a triple zero

Assume now \(m=3\). Write \(C_3\) as above and put
\[
 \delta=h-A>0,\quad b=(1+\delta)/2,\qquad
 g(X)=\epsilon^A\Phi(s\exp X),\quad G=Dg,\quad H=D^2g(0).
\]
Every Taylor derivative of \(g\) has order at least
\(-\delta=1-2b\), with
\(\operatorname{res}\epsilon^\delta D^3g(0)=D^3\psi(u)\).
Here and below \(\nu\) is minimum coefficient order. Let
\[
 U=[-\epsilon\dot{\log s},\partial_z\log s],\qquad
 H U=\epsilon L,\qquad
             \operatorname{res}L=[A\lambda,\partial_zY],
 \tag{6}
\]
where a dot means \(\epsilon\partial_\epsilon\).
All columns are integral. The last matrix has rank \(r-1\)
by (1), so \(H\) has corank one with kernel \(v_\epsilon\).
Its image has integral basis \(L\) in the sense that any
integral vector orthogonal to \(v_\epsilon\) has integral
coefficients in those columns. For a bounded coefficient
vector \(\xi\) write \(\mathcal E\) for the corresponding
combination of \(-\epsilon\dot{\ }\) and \(\partial_z\).
Differentiating the common conormal equation gives
\[
        H\,\mathcal E v_\epsilon+
                   D^3g(0)[U\xi,v_\epsilon,-]=0 .
 \tag{7}
\]
The derivative of the scalar normalization multiplies
\(H v_\epsilon=0\). The residue of \(\mathcal E v_\epsilon\)
is the angular derivative \(\dot v_\xi\) for the residue
angular coefficients. In particular if
\(\operatorname{res}L\xi\) is not parallel to \(\lambda\)
then
\[
           \dot v_\xi\cdot\operatorname{res}(L\xi)\ne0
 \tag{8}
\]
by (1). The notation \(\dot v_\xi\) in (8) denotes this
angular derivative only.

Call an eigenvalue of \(H\) fast if its order is less than
\(1-b\). Work in a real Puiseux extension with an orthonormal
eigenbasis, using the spectral theorem over real closed fields.
Such basis vectors have bounded entries and independent
residues. We prove that there is at most **one** fast
eigenvalue. When it occurs its unit vector tends to the
\(\lambda\)-line, and \(C_3|_K\) is a nonzero squarefree cubic.

### Any faster direction tends to the radial line

Let \(e_\epsilon\) be a fast unit eigenvector with eigenvalue
\(\sigma\). Since \(e_\epsilon\perp v_\epsilon\), solve
\(L\xi=e_\epsilon\) with \(\xi\) integral. Then
\[
         U\xi=(\epsilon/\sigma)e_\epsilon+\gamma v_\epsilon .
\]
Pairing (7) with \(v_\epsilon\) gives
\(D^3g(0)[U\xi,v_\epsilon,v_\epsilon]=0\).
By (4) the third derivative on \(v_\epsilon^3\) has order
exactly \(-\delta\). All third derivatives have at least
that order, so \(\nu\gamma\ge1-\nu\sigma>b\).
Thus \(\nu(U\xi)>b\). Pairing (7) instead with \(U\xi\)
gives
\[
        \epsilon e_\epsilon\cdot\mathcal E v_\epsilon
               =-D^3g(0)[U\xi,U\xi,v_\epsilon]=o(\epsilon)
\]
since \(2b-\delta=1\). By (8) this forces
\(\operatorname{res}e_\epsilon\) parallel to \(\lambda\).
Orthonormality therefore allows at most one fast direction.

### The cubic after removal of a faster radial direction

Assume there is one fast direction and write
\(\nu H=-p'\). The radial column in (6) gives \(p'\ge0\),
and the preceding step gives
\[
              \operatorname{res}\epsilon^{p'}H
                         =c\lambda\lambda^t,\qquad c\ne0 .
\]
If \(p'=0\), that column gives \(\lambda(w)\ne0\).
The cubic is invariant by translation along \(w\) since
\(\psi\) is the weight-\(h\) component for \(w\) and all
lower derivatives vanish at \(u\). Restricting to \(K\)
then preserves squarefreeness, since the restriction simply
deletes an inactive direction.

If \(p'>0\), the radial equation gives the same conclusion
using an equal-letter direction. Write
\[
 \Delta g=\kappa g-d\cdot G,\qquad
 d(X)=\sum_{\alpha>0}
  \frac{s^\alpha e^{\alpha(X)}+1}{s^\alpha e^{\alpha(X)}-1}
  \,\alpha .
\]
The scalar \(g(0)\) is bounded by the radial derivative
argument in the [contact calculation](A_STRICT_PARITY_MULTIPLICITY.md).
No \(s^\alpha\) is identically one by regularity of the
target. Let \(p\) be the maximum of the positive orders
of \(s^\alpha-1\) and zero. Taking traces gives
\(p\ge p'>0\).

Suppose the cubic depends on a direction \(\alpha\) where
\(p_\alpha=\nu(s^\alpha-1)>0\).
It is invariant by the corresponding reflection. Thus for
some \(\eta\perp\alpha\) its coefficient on
\(\alpha,\alpha,\eta\) is nonzero: the only possible
normal power in a reflection-invariant cubic is two.
Evaluate the mixed Hessian on the exact root wall at
\(X=-\log(s^\alpha)\alpha/\|\alpha\|^2\). It vanishes by
reflection symmetry. Taylor expansion from zero gives
\[
                    \nu H[\alpha,\eta]=p_\alpha-\delta
\]
since the cubic term controls the change and each further
order costs at least another \(p_\alpha\).
Consequently \(\delta\le p_\alpha+p'\le p+p'\).
If \(p>p'\), differentiate the radial equation and pair
with \(\lambda\) at zero. The term involving \(Dd\) has
exact order \(-2p\) by the real sum
\[
       -2\sum_{p_\gamma=p}
            \frac{\gamma(\lambda)^2}{c_\gamma^2},\qquad
       c_\gamma=\operatorname{res}
                    \epsilon^{-p}\log(s^\gamma)\ne0 .
\]
The term \(H d\) has order at least \(-p-p'>-2p\), so
\(\delta\ge2p\), impossible. Hence \(p=p'\) and
\(\delta\le2p\).

On each maximal wall \(\gamma\) now evaluate the normal
component of the gradient at the same exact wall displacement.
It vanishes. The quadratic gradient term in this component
has zero residue even if \(\delta=2p\), since the cubic on
three copies of \(\gamma\) is zero by reflection. Higher
terms vanish in the residue by the uniform derivative bound.
The constant and linear terms therefore require
\[
           1=c\,c_\gamma\,\gamma(\lambda)/\|\gamma\|^2 .
\]
But the radial trace equation at leading order gives
\[
             c\|\lambda\|^2+
                   2\sum_{p_\gamma=p}\gamma(\lambda)/c_\gamma=0 ,
\]
whose terms all have the same strict sign. This contradiction
shows that the cubic is independent of every equal-letter
direction. At least one exists, and each is transverse to
\(K\) since \(\lambda\) is regular. Restriction to \(K\)
again deletes an inactive variable and preserves squarefreeness.

## 4. The surviving polynomial and its critical sheet

Use the following unified notation.

* With no fast direction take \(W_\epsilon=W=V\), all
  columns \(U\) in (6), and \(C=C_3\).
* With one fast direction take \(W_\epsilon=e_\epsilon^\perp\),
  \(W=K\), the angular columns \(\partial_z\log s\) of (6),
  and \(C=C_3|_K\).

Write \(d=\dim W\) and identify \(W_\epsilon\) with \(W\)
by an orthogonal frame with constant residue. Let \(H_\epsilon^W\)
be the matrix of \(H\) on this subspace. Thus
\[
     B(X)=H^W_0 X + DC(X),\qquad
     H^W_0=\operatorname{res}\epsilon^{b-1}H_\epsilon^W
\]
is a polynomial gradient on \(W\), and \(C\) is a squarefree
cubic. The projected variation of \(G\) at a displacement
\(\epsilon^b X\) in this frame, divided by \(\epsilon\),
has precisely this residue. Indeed all higher terms have order
at least \(3b-\delta>1\). This variation formula still holds
for a displacement with an additional \(o(\epsilon^b)\)
component along a fast direction, since \(H\) preserves the
orthogonal splitting.

Use integral invertible column operations on the
\(d-1\) chosen columns to give independent leading vectors
after writing the resulting columns as
\(\epsilon^{\beta_i} u_i\), \(\nu u_i=0\).
This is ordinary valuation-ring elimination. The columns
are taken in the full source. In the one-fast case the
component along the fast direction has order strictly greater
than \(b\) by (6), since its eigenvalue has order below
\(1-b\). The projected right sides of (6), divided by
\(\epsilon\), have independent residues in \(W\). Therefore
\(\beta_i\le b\) and every \(\bar u_i=\operatorname{res}u_i\)
lies in \(W\). Let \(k\) count equalities. The residue
vectors with \(\beta_i<b\) belong to the kernel of \(H^W_0\).
They annihilate \(C\) by directional differentiation as well.
To verify this, use the same column combinations of the
corresponding parameter derivations. Apply one to the entries
of \(H_\epsilon^W\), of order at least \(1-b\).
Differentiating a moving orthonormal frame preserves this
bound, because \(H\) acts on each frame vector with that
bound and all parameter derivations preserve integral
coefficients. Explicit differentiation of the normalizing
scalar also preserves the bound. Hence the contraction
of \(D^3g(0)\) with the chosen column and two frame vectors
has order at least \(1-b\). Dividing by \(\epsilon^{\beta_i}\)
gives order strictly greater than \(1-2b=-\delta\)
when \(\beta_i<b\), as claimed.

Put
\[
             E=W\cap\langle\bar u_i:\beta_i<b\rangle^\perp ,
             \qquad \dim E=k+1.
\]
Thus \(B\) is a polynomial gradient on \(E\), with values in
\(E\). In particular \(k\ge1\), since a nonzero squarefree
cubic cannot use only one variable.

The \(k\) remaining columns give a formal family of points
\(X(t)\in E\) through zero such that

1. \(B(X(t))\) has differential of rank \(k\),
2. \(\pi Y+\pi B(X(t))\) belongs to the marked reciprocal
   sheet \(\{\pi Y(v)\}\) and
3. its varying normal kills the entire spatial derivative
   \(\pi DB(X(t))\) on \(E\).

Here is a verification that keeps the actual conormal. Apply
successive formal Taylor flows of the combined derivations
for \(\beta_i=b\), with \(k\) independent parameters.
No commutativity is required. Their log displacements of the
source have order at least \(b\), coefficientwise, since the
first velocities do and these derivations preserve valuation
bounds. In the one-fast case the leading displacements still
lie in \(K\), since the first velocities after rescaling
have residues there, and \(K\) is constant. The logarithm of
the ratio of the radial parameters changes by \(O(\epsilon)\)
because only \(-\epsilon\dot{\ }\) can change it.
Using the initial normalization \(\epsilon^A\) on the
displaced character therefore changes the first target
coefficient only by an additional multiple of \(\lambda\).
The residue variation on \(W\) is \(B\) as above; project
the displacement to \(E\) since all discarded variables are
inactive. Its rank is \(k\) by (6) and the independent right
sides. Modulo \(\lambda\) we see the prescribed varying
reciprocal target. For the conormal claim, differentiate the
actual spatial map in a **fixed** frame vector of \(W_\epsilon\)
at the displaced point, scaling the derivative by
\(\epsilon^{b-1}\). It is bounded even in the full target,
by the eigenvalue bound on \(W_\epsilon\) and the uniform
Taylor bounds. The varying normal has leading term in \(K\),
so taking residues gives precisely the third assertion.

Set \(J=\pi E\subset K\). The image of this family in
\(\pi Y+J\) has differential of rank at least
\(\dim J-1\), by the rank statement and
\(\dim E=k+1\). Indeed projection loses a dimension only
if \(\lambda\in E\). We next rule out this behavior for any
section of dimension at least two.

## 5. A strictly convex reciprocal section has no such quadratic map

This obstruction is elementary and uses real convexity.
Modulo an invertible linear rescaling, identify the transverse
target with \(\mathbb R^r/\mathbb R\mathbf1\) by writing a
representative as \(\sum_i a_i x_i\alpha_i\). The marked
first output is represented by
\(x_i=P(v)/\alpha_i(v)\), with
\(P(v)=\prod|\alpha_i(v)|^{a_i/A}\).
A sign chamber fixes \(s_i=\operatorname{sign}\alpha_i(v)\)
with both signs present. Consider the closed convex set
\[
 \mathcal D=\left\{[x]:
      \exists\,u,\quad s_i(x_i+u)>0,\quad
                        \prod_i|x_i+u|^{a_i}\ge1\right\}.
\]
Indeed \(u\) is bounded when \(x\) stays bounded, since there
are both signs. The product bound keeps all entries away from
zero on bounded sets. Convexity follows from concavity of the
sum of logarithms. Its boundary is exactly the reciprocal
sheet in this chamber. For each admissible point the strictly
concave function
\(\sum_i a_i\log|x_i+u|\) of \(u\) has a unique maximum
in the sign interval, determined by
\(\sum_i a_i/(x_i+u)=0\). At boundary points take the
maximizing shift; then the product is one, so that the
reciprocals are the values \(\alpha_i(v)\) for a normal
in \(K\). Conversely the prescribed marked values meet
these equations. The maximized function is analytic and has
negative definite Hessian on the quotient: its second
variation is
\(-\sum_i a_i(\dot x_i+\dot u)^2/(x_i+u)^2\),
strictly negative except in the discarded direction.
Its first differential is nonzero, since the entries
\(a_i/(x_i+u)\) are nonzero and sum to zero.

Intersect with the affine section \(\pi Y+J\) from §4,
of dimension \(j\ge2\). A tangent section has no nonzero
formal boundary velocity there, by this definite second
variation. Hence the section is transverse and the family
covers the boundary locally in formal parameters, since its
rank is at least \(j-1\). The normalized inward normal of
the section then varies with full rank \(j-1\) by the same
strict second variation.

Translate the section to a vector space and write \(D\)
for the resulting closed convex subset. For any inward
covector \(a\) in the resulting open family of normals,
including independent positive rescaling, put
\[
                        p(a)=\inf_{y\in D} a\cdot y .
\]
The function \(p\) would have to agree locally with a
homogeneous rational function of degree one. Indeed, write
\(B'(X)\) for the projected quadratic map including the affine
shift. The conormal equation in §4 says that
\(a\cdot B'(X)\) is stationary at the lifted point.
The stationarity equations are **linear** in \(X\) with
coefficients linear in \(a\). Their consistency at the
formal family implies consistency for generic \(a\), since
the moving normals are formally dominant. Gaussian elimination
gives a rational solution homogeneous of degree zero. Every
solution gives the same value of the quadratic, as one sees by
translation by a vector in the Hessian kernel. Its value at
the rational solution must thus agree with the support value.
For a purely formal family, clear the denominator. The identity
of Taylor series of the support value follows by formal
inversion on the independent normal parameters, hence it
holds analytically nearby.

Here is why rationality is impossible. The section is contained
in a polyhedron with the **same** recession cone. Indeed in
the original quotient the polyhedron is
\[
                    x_i\ge x_l\quad(s_i=1,\ s_l=-1).
\]
It is pointed modulo the discarded line. Every such direction
can be shifted to weakly meet the sign conditions, and adding
it to an admissible representative preserves admissibility.
This proves equality of recession cones also after intersection
with the affine section. Denote their common cone by \(R\).

At every covector strictly positive on \(R\setminus\{0\}\),
excluding zero, the minimum is achieved and unique. The
linear functional is coercive on the section, by taking
subsequential limits of normalized unbounded sequences.
Strict convexity gives uniqueness, and the nonsingular
curvature gives analytic dependence by the implicit function
theorem. This domain of covectors is connected for \(j\ge2\).
The normals above belong to it: if a supporting covector
were zero on a nonzero recession direction, an entire ray
from the contact point would lie on the supporting plane.
Thus the cleared rational identity continues throughout this
domain.

If \(R=0\), the domain is all nonzero covectors, so rational
homogeneity gives \(p(-a)=-p(a)\) for generic \(a\). This
would make the width of a set with interior zero. Otherwise
choose a nonzero boundary covector \(a_0\) of the dual cone
and a generic interior covector \(a_1\). On
\(a(t)=(1-t)a_0+t a_1\), \(0<t\le1\), the support values
are bounded as \(t\downarrow0\). Above, test a fixed point;
below, minimize over the containing polyhedron, which has
only finitely many vertices and the same pointed recession
cone. The minimizers \(y(t)\) must tend to infinity. A
bounded subsequence would yield a contact point for \(a_0\)
and a whole ray in its supporting plane. But then
\[
      \frac{d}{dt}p(a(t))=(a_1-a_0)\cdot y(t)
                      =\frac{a_1\cdot y(t)-p(a(t))}{1-t}
                                \longrightarrow+\infty
\]
by coercivity of \(a_1\). A bounded rational function of one
variable has bounded derivative at a removable endpoint.
This proves the obstruction.

## 6. The possible radial line of motion

The only remaining case is \(\dim J=1\), since \(k\ge1\).
Then \(k=1\), \(E\) is a plane containing \(\lambda\),
and there is no discarded fast direction. Write \(e\)
for a unit vector in \(E\cap K\). Since \(C_3\) depends
only on \(E\), (4) implies \(v\cdot e\ne0\).
Thus the reciprocal sheet meets the affine line
\(\pi Y+J\) transversely. The family in §4 stays at the
same projected output, and in particular has
\[
                    D(e\cdot B)(X(t))=0
\]
because its varying normal pairs nontrivially with \(e\).
But \(C_3\) on \(E\) is a real binary cubic with three
distinct real linear factors. Repetitions were excluded
above, and one real factor times a definite quadratic
would contradict the weighted orthogonality in §1 by
testing against that linear factor. Every nonzero directional
derivative of such a cubic has nonsingular Hessian. For
example an invertible linear change takes it up to scalar
to \(xy(x-y)\), and the resulting quadratic derivative in
direction \((a,b)\ne0\) has discriminant
\(4(a^2-ab+b^2)>0\). The affine stationary equations for
\(e\cdot B\) therefore have a unique solution, contrary
to rank one of the moving image. This proves the theorem.

The argument uses the cubic order twice. The regular-factor
lemma analyzes jets through degree three. The final support
test needs quadratic scalarizations. For higher multiplicities
(2) and (3) still hold, but the same Gaussian elimination
does not apply to a nonlinear stationary equation.


## Further consequence and checks

For arbitrary multiplicity \(m\ge3\), the independent
[common-generator determinant lemma](A_STRICT_ALTERNATE_ALTERNANT.md)
actually implies \(C_m(v)\ne0\) directly by (3).
Indeed apply the lemma with the direct sum of the block
generators \(t\operatorname{diag}(M_i)\), with independent
increments \(tX_j\) at the fixed angular units in each block.
The first numerator is a nonzero scalar times \(J C_m\),
where \(J\) is the equal-letter Vandermonde. This is a
homogeneous polynomial of degree at least three. The lemma
forbids a regular linear factor; thus (3) forbids \(C_m(v)=0\).
Section 2 verifies that conclusion at multiplicity three
by a separate argument. For \(m>3\) this does not give
control of the *third* derivative at the moving point, so the
eigenvalue and support argument has not been extended by
this observation alone.

Run [the exact checker](tools/check_a_strict_parity_cubic.py)
from this directory with
`python tools/check_a_strict_parity_cubic.py`.
It verifies 430 Jacobi–Trudi configurations in ordinary
letter increments, including staircase orders through nine.
It checks the equal-pair quartic coefficients, the
corank-two triangle rank tests through ten active letters,
the four-slot Vandermonde condition, the binary derivative
discriminant and support-function controls. These are finite
checks of the proof mechanisms.
