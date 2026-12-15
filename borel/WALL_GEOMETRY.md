# Binomial exclusions for exceptional critical determinants

## Statement

Let \(T\) be a maximal complex torus, \(\lambda\ne0\) dominant integral,
\(\Phi=\chi_\lambda\), \(D\) logarithmic differentiation and
\(J=\det D^2\Phi\). We use Bourbaki numbering. An active node means a
positive ordinary Dynkin label. These are deductions from the weight
formula, the Weyl character formula and the [greedy support lemma](WALL_DET_NEWTON.md).

* In E6, E7 and E8, **for every weight on a chamber wall**, \(J=0\)
  contains no translate of a codimension-one subtorus. This includes
  all positive multiples of all fundamental weights.
* In F4 and E, even for strictly dominant weights, such a translate
  must have root normal. In F4, the fan test below leaves a short
  list of possible supports for each root length. It does not certify
  any of those as factors.

The assertions are invariant under finite torus isogenies. A subtorus
coset of codimension one maps to one under a finite surjective
homomorphism, and its inverse image is a finite union of such cosets.
They apply to the full determinant, even for components contracted by
the gradient. The issue is that on an irreducible critical hypersurface,
any constant monomial relation forces the entire hypersurface to be
such a coset. This is particularly useful in arguments that let the
weight grow.

## Fan test

Write \(\alpha_i\) for the simple roots, \(S\) for the active nodes
and \(p_{ij}\) for the sum of roots on the path from \(i\) to \(j\),
including both ends. The support function of \(J\) in the dominant
chamber \(c_j=c(\alpha_j)\ge0\) is
\[
 h(c)=r c(\lambda)-\sum_j d_j+\max_j d_j,\qquad
 d_j=\min_{i\in S} c(p_{ij}).
\]
Use Weyl invariance elsewhere. In particular the entire fan test
depends on the support once one restricts chamber-wall tests to
inactive reflecting nodes. A binomial factor with exponent difference
\(u\) adds a segment to the Newton polytope by Minkowski addition.
Consequently \(h\) must be nondifferentiable at **every** point of
\(u^\perp\). This is true also for every Weyl translate of \(u\).

Here are the finite details. The [integer check](tools/check_wall_geometry.py)
uses no characters of bounded weight as substitutes for a family.
It exhausts the following tests on the four fixed diagrams.

1. Unless \(u\) is parallel to a root, its hyperplane meets the
   interior of some chamber. In simple coordinates in that chamber
   it has mixed signs. Linearity domains above show that its normal
   must be proportional to a difference of two path sums. Such a
   mixed difference is primitive in the root lattice. Normalize there.
   Every mixed Weyl translate must again be on the list.
2. Enumerating these path differences gives respectively \(3,2,2,2\)
   dominant representatives in F4, E6, E7, E8. The condition on every
   translate leaves only \((2,4,6,3)\) in F4 and
   \((2,2,3,4,3,2)\) in E6. For each nonempty \(S\) the script finds
   a translate \(\alpha_i-\alpha_j\) and strictly positive costs with
   \(c_i=c_j=1\), with all minima defining the \(d_l\) unique and
   their maximum unique. It tries distinct powers of two on the other
   positions, in diagram order with at most one position moved to the
   top. This supplies a point of differentiability, excluding both.
3. For a root normal try every **inactive** node \(i\) of that length.
   Simply laced E has one root orbit. In F4 the long nodes are 1,2.
   On \(c_i=0\) use distinct powers of two elsewhere, in diagram order
   with at most one moved to each extreme. Set \(c_i=\epsilon>0\)
   infinitesimally. If \(\beta_j\) minimizes the path cost to \(j\)
   on this side, and \(l\) is farthest, the exposed point is
   \(v=r\lambda-\sum_{j\ne l}\beta_j\). These choices are unique.
   Using 1 for the infinitesimal in the script works since other
   costs are distinct powers at least 2. The only equalities at the
   wall between distinct path sums are between sums differing at \(i\)
   alone. Thus the adjacent two linearity regions fill a neighborhood
   of this cost vector, separated only by the wall. Their gradients
   agree if \(\sum_{j\ne l}\langle\beta_j,\alpha_i^\vee\rangle=0\),
   since they are reflections of one another and \(i\) is inactive.
   Again this suffices to exclude the normal.

Only full support and full support minus node 4 survive this last
test in each E type. The F4 lists in node notation are
\(2,12,13,123,124,1234\) for long roots and
\(1,3,4,24,34,134,234,1234\) for short ones. These searches require
a witness only when they claim an exclusion. The surviving cases
need their own arguments.

## Eliminating the last E wall

Assume only node 4 is inactive. By Weyl symmetry it suffices to rule
out \(x=t^{-\alpha_4}=c\) for **any** \(c\ne0\), after passage to
the root torus for \(t^{-r\lambda}J\). Retain \(x,y=t^{-\alpha_2}\).
Write \(z_j=t^{-\alpha_j}\) for the other nodes and fix one of them
\(l\) to omit. Extract the coefficient with each \(z_j\) once except
\(z_l\) absent. Equivalently work at the A2 face \(I=\{2,4\}\).

The character divided by \(t^\lambda\) has constant face term
\[
 f=\sum_{k=0}^{a}y^k(1+x+\cdots+x^k),\qquad
 a=\langle\lambda,\alpha_2^\vee\rangle>0,
\]
by the symmetric power of the three-dimensional representation.
The coefficient at the lone letter \(z_j\) is \(f g_j\).
Indeed in the normalized Weyl numerator any term reaching \(j\)
has deficit there at least its shifted label, at least two. This
follows at the first occurrence in a reduced word, with deficits
nondecreasing. In the inverse denominator a new letter comes from
one root supported on \(I\cup\{j\}\) using \(j\) once. Thus
\(g_j=1+x+xy\) when \(j=3,5\), and \(g_j=1\) otherwise.

Up to a nonzero constant, the selected coefficient of the determinant
is
\[
             f^3 \det(D_I^2\log f)\prod_{j\notin I,\ j\ne l} f g_j .
\]
Here and below log derivatives are rational identities. To see the
formula, use the basis \(\lambda,\alpha_2,\alpha_4,\alpha_j\)
with \(j\notin I\cup\{l\}\), independent because \(\lambda\)
has positive simple coefficient at \(l\). In Cauchy–Binet a nonzero
squared determinant at this multidegree needs a separate weight
for each new letter to span its direction. Each occurs once.
Expanding in these directions leaves three face weights. Their
moment determinant has entries \(f,D_I f,D_I^2 f\), with the first
coordinate constantly one. A Schur complement gives the formula.

For fixed \(x=c\) the matrix in \((y,x)\) logarithmic order starts
with
\[
             y\begin{pmatrix}1+c&c\\ c&c\end{pmatrix}+O(y^2).
\]
Its determinant starts with \(cy^2\). No \(g_j(c,y)\) vanishes
identically, even at \(c=-1\). So this coefficient rules out every
root binomial. Independently the same leading determinant term
comes directly from the three face deficits \(0,\alpha_2,
\alpha_2+\alpha_4\), the sole independent triple at total \(y\)
degree two. Their multiplicities and squared determinant are one.
This completes the E wall assertion.
