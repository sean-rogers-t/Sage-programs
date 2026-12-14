# Polynomial changes of the full E6 Lie target

## 1. Result and scope

Use the simply connected complex group \(G\) of type E6,
the trace-normalized Springer–Cayley maps of nonzero irreducible
highest weights, and the packet convention of the
[classification](E6_ALL_CLASSIFICATION.md). The ordered Cartan
is \(V\), the actual torus has character lattice \(P\) and an
effective torus has \(M_\lambda=Q+\mathbb Z\lambda\), where \(Q\)
is the root lattice. Write
\[
 q:\mathfrak g\to V/W,\qquad
 \Delta|_V=\prod_{\alpha>0}\alpha^2
\]
for the adjoint quotient and Lie reflection discriminant. All
splitting fields below are compared inside the same algebraic
closure of the target function field.

**Polynomial Lie theorem (project deduction).** For a polynomial
automorphism \(L\) of \(\mathfrak g\), the two packet problems
\(\theta_\lambda(g)=x\) and \(\theta_\mu(g')=L(x)\) have equal
splitting fields exactly when, for some scalar \(c\ne0\),
\[
 \begin{split}
           q(Lx)&=q(cx),\\
        (c,\mu)&=(\zeta,\lambda)\quad\text{or}\quad
                       (-\zeta,\lambda^*),\qquad
                   \zeta^{[M_\lambda:Q]}=1 .
 \end{split}                                                    \tag{1}
\]
Equivalently the splitting fields on **actual inverses** agree.
This extends [the affine comparison](E6_ALL_AFFINE.md) and its
list test to arbitrary polynomial Lie frames. In (1) the
alternative involving the dual permits opposition on the
quotient. Equality of the quotient coordinates is enough to
match the inverse sets on a dense open. We make no assertion
of an isomorphism of all special fibers for nonlinear \(L\).

The key geometric input is that **every** Lie packet cover has
a two-cycle in a meridian of \(\Delta=0\), allowing other cycles.
This concerns the meridian on an ordinary Lie target, where the
marking changes by a reflection. It does not assert a single
transposition on an ordered Cartan branch.

## 2. A regular inverse off the fixed torus over a root wall

Identify weights and target vectors using the Weyl metric, roots
of norm squared two. The trace gradient \(F\) differs from the
logarithmic gradient \(D\chi_\lambda\) by a nonzero scalar. For
a root \(\alpha\), put \(H_\alpha=\alpha^\perp\). We prove that
a general \(h\in H_\alpha\) has a regular effective torus inverse
\(t\) with \(t^\alpha\ne1\). By root transitivity we need only
produce this for one root. The fixed torus of \(s_\alpha\) is
exactly \(t^\alpha=1\) because coroot pairings have gcd one.

### Choosing an edge

Write the Dynkin labels as \(d_j\). Except for the 27 and its
dual, choose an active node \(i\), put \(d=d_i\), and choose
a positive root \(\alpha\) such that
\[
      (\alpha,\alpha_i)=1,\qquad q_0=(\lambda,\alpha)
                            \ge \max(d,2).
\]
Here and below labels use the edges \(13,34,45,56,24\).

* If some \(d_i\ge2\), use the sum of \(\alpha_i\) and a neighbor.
* For two or more active nodes of label one, use the sum on a
  simple path joining two of them, with \(i\) at one end.
* For a single unit label at 2, 4, or one of 3 and 5, use,
  respectively, the highest root \(\theta\), \(\theta-\alpha_2\)
  or \(\theta-\alpha_2-\alpha_4\). These roots follow by simple
  reflections from \(\theta=(1,2,2,3,2,1)\) in simple coordinates.

Use lowering letters with \(x=t^{-\alpha_i}\), and remove the
monomial \(t^\lambda\) in the scalar, gradient and Hessian
**after** taking the log derivatives. At the edge the scaled
wall equation is, up to scalar,
\[
  A(x)=q_0 S_d(x)-xS'_d(x),\qquad S_d=1+x+\cdots+x^d .
\]
It has positive degree and its nonzero coefficient list is
strictly decreasing and positive. Its zeros are strictly
outside the unit circle. Indeed in \((1-x)A\) the constant
coefficient equals the sum of the absolute values of all other
coefficients, which are negative in consecutive positive degrees.
A zero in the closed disk would have to be 1, where \(A(1)>0\).

All zeros of \(A\) are simple. With \(u=q_0-d\ge0\) write
\[
        (1-x)^2 A=P_0+x^{d+1}P_1,\quad
        P_0=q_0-(q_0+1)x,\quad P_1=1-u+ux .
\]
The identity \(P_0 P'_1-P'_0 P_1=d+1\) shows by eliminating
\(x^{d+1}\) that a multiple root must satisfy
\(P_0P_1+x=0\). Its roots are 1 and, when \(u>0\),
\(q_0(u-1)/((q_0+1)u)\), both excluded.

Fix such a zero \(\xi\) of \(A\). In the two-dimensional space
\(E=\langle\lambda,\alpha_i\rangle\), the edge second moment
is nonsingular at \(\xi\). Its determinant up to a nonzero
constant is
\[
       S_d\partial^2 S_d-(\partial S_d)^2
            =-S_d\,\partial A\quad\text{at }\xi,\qquad
                              \partial=x\,d/dx ,
\]
and \(S_d(\xi)\ne0\). The space is two-dimensional since every
simple-root coefficient of \(\lambda\) is positive.

### Recovering the four transverse directions

Let \(B\) consist of the other active nodes and all neighbors
of \(i\), and \(R\) the remaining nodes outside \(B\cup\{i\}\).
Give the letters of \(B\) values \(\varepsilon c_j\) with
\(c_j\ne0\), and the letters of \(R\) value 1. Thus the
grade-zero diagram is the disjoint union of \(i\) and \(R\).
For the first layer using \(j\in B\), a weight has the form
\[
           \lambda-\alpha_j-k\alpha_i-\gamma
\]
with \(\gamma\) a nonnegative sum of simple roots in \(R\).
Its generating series of multiplicities in \(x\), at fixed
\(j,\gamma\), is \(m_{j,\gamma}P_j(x)\), where
\(m_{j,\gamma}\) belongs to the \(R\)-module of highest weight
\(-\alpha_j|_R\) in Dynkin labels and
\[
 P_j=\begin{cases}
 S_d&j\not\sim i,\\
 (1+x)S_d&j\sim i,\ d_j>0,\\
 x S_{d-1}&j\sim i,\ d_j=0.
 \end{cases}                                                   \tag{2}
\]

Here is a direct verification independent of any support cutoff
in the [edge calculation](E6_ALL_EDGES.md). By the triangular
decomposition the layer is the image of the tensor product of
the grade-zero module with the negative root spaces having
grade one at \(j\) and zero at the other nodes of \(B\).
These root spaces are one irreducible module for the semisimple
grade-zero Levi. They are generated by the negative simple vector
\(f_j\) under the grade-zero lowering operators by the Jacobi
identity, and \(f_j\) is a highest vector. The representation on
the \(i\)-factor has highest label \(\mathbf1_{j\sim i}\).
Tensoring with the grade-zero string of label \(d\), the highest
summand survives exactly when \(f_j v_\lambda\ne0\), that is
\(d_j>0\). For adjacent \(j\) the second summand always survives.
Its highest vector in the image is
\[
        f_j f_i v_\lambda-\frac d{d+1} f_i f_j v_\lambda .
\]
The raising operator \(e_i\) kills it, as do the \(R\) raising
operators, and \(e_j\) takes it to
\((d+d_j+1)f_i v_\lambda/(d+1)\ne0\).
This gives exactly (2), including the shift by \(x\) for the
lower summand.

All \(P_j(\xi)\ne0\) since \(|\xi|>1\). The projected Hessian
on \(E^\perp\) has coefficient of \(\varepsilon\) equal to
\[
   \sum_{j\in B} c_j P_j(\xi)\sum_\gamma m_{j,\gamma}\,
                 v_{j,\gamma}v_{j,\gamma}^{\,t},\qquad
   v_{j,\gamma}=\operatorname{pr}_{E^\perp}(\alpha_j+\gamma).
\]
Take \(c_j=P_j(\xi)^{-1}\). This is positive definite.
Indeed the zero deficits give the simple roots of \(B\) after
projection. Every component of \(R\) touches some \(j\in B\)
and is then active in its module. The differences of the weights
of that module span the component by Weyl irreducibility. Thus
the displayed vectors span \(E^\perp\).

Solve the scaled wall equation by \(x=\xi+O(\varepsilon)\)
using the simple derivative. The determinant now starts in
order four with nonzero coefficient by the two diagonal blocks.
The off-diagonal blocks have positive order, and variation of
\(x\) in the edge term only affects \(E\). The root \(\alpha\)
contains a neighbor of \(i\) in its support in every construction
above. Thus \(t^\alpha\) has a pole as \(\varepsilon\to0\).
All assigned simple-root coordinates lift to the effective torus
through the finite isogeny. At small nonzero \(\varepsilon\)
the inverse is regular and off the fixed torus. Étaleness gives
a dense open of such values on the wall.

### The two minuscule entries

Their effective maps are [finite on the torus](E6_FULL_VOLUME.md).
All nonzero root pairings in the minuscule orbit are \(\pm1\),
so up to scalar
\[
             \alpha(F)=(1-t^{-\alpha})
                  \sum_{(v,\alpha)=1}t^v .
\]
The sum contains more than one monomial. Indeed the sum of squared
projections of the 27 weights on the unit normal is
\(27\|\lambda\|^2/6=6\), giving six weights on each side.
All six exponents have the same norm, so each edge of their hull
carries a binomial and the sum is reduced by the
[edge squarefreeness argument](UNIVERSAL_TORUS_DECK_THEOREM.md).
Its terms remain distinct modulo \(\mathbb Z\alpha\), hence
there is no shared component with the irreducible fixed torus.
Finiteness makes any component of its zeros dominate the wall.
At a general point the restriction to the wall is étale and the
wall equation has multiplicity one, giving a regular inverse.

### From a pair to the Lie meridian

Over the ordered transverse disc the two distinct regular
inverses \(t,s_\alpha t\) extend as separate holomorphic sheets.
A downstairs turn lifts to a half-turn followed by the reflection
identification. Thus the two sheets form a two-cycle, regardless
of the other sheets at the same value. The Lie meridian is the
same one since the adjoint quotient is a submersion over a
general point of the Lie discriminant. One may also use the
transverse rank-one matrix
\(\left(\begin{smallmatrix}0&1\\z&0\end{smallmatrix}\right)\)
in the centralizer of the wall point. Its eigenvalues are
\(\pm\sqrt z\). This proves the claimed nontrivial inertia.

## 3. Detecting the adjoint quotient with one divisor

**Discriminant criterion.** For any polynomial automorphism \(L\)
of this Lie algebra, if \(\Delta\circ L\) is invariant under the
adjoint group then
\[
                 q(Lx)=q(cx),\qquad \Delta(Lx)=c^{72}\Delta(x)   \tag{3}
\]
for one \(c\ne0\). Conversely the first identity implies the
second and invariance.

First, the discriminant is reduced and irreducible on the Lie
algebra. In the invariant ring this follows by transitivity on
root lines and the even order of an invariant along each reflecting
hyperplane. In the full polynomial ring, connectedness preserves
each irreducible component, so each factor is invariant up to a
character, necessarily trivial. Thus any factorization would
already occur in the invariant ring.

Let \(u(t)\) be a root subgroup. For a general \(x\) the polynomial
curve \(L(\operatorname{Ad}(u(t))x)\) stays entirely off the
discriminant by the assumed invariance. Its Cartan marking is
finite étale over \(\mathbb A^1\), hence splits, for example by
Riemann–Hurwitz. This gives a polynomial Cartan lift \(h(t)\).
Every root value is a polynomial unit since their squared product
is a nonzero constant. Roots span the dual Cartan, so \(h(t)\)
is constant. Consequently \(q\circ L\) is invariant under every
root subgroup and therefore under the adjoint group. Write
\(q\circ L=M\circ q\) by Chevalley restriction. The polynomial
map \(M:V/W\to V/W\) has a polynomial right inverse given by
composing a [Kostant section](https://arxiv.org/abs/math/0209053)
with \(L^{-1}\) and then \(q\). This right inverse is dominant by
dimension, hence also a left inverse.

The critical values of \(q\) are precisely the reflection
discriminant downstairs. Outside it all elements are regular
semisimple, where \(q\) is submersive. Over each point of it
choose a semisimple representative on a root wall. The invariant
differentials there annihilate the root spaces by torus symmetry
and a Cartan direction by the corresponding reflection. Thus
\(M\) preserves this discriminant.

**Lifting \(M\).** The finite étale Weyl cover
\(V_{\rm rs}\to (V/W)_{\rm rs}\) is preserved by that automorphism.
Indeed its subgroup of the fundamental group downstairs is the
normal closure of the squares of the reflecting meridians.
The squares lift by generic ramification of order two. Conversely,
the hyperplane complement upstairs has fundamental group normally
generated by its own meridians, since one can fill a loop in the
vector space and perturb the filling disc transverse to the walls
and away from their intersections. Each such meridian projects
to a conjugate of a square. This characterization gives a lift
of \(M\) on the open, algebraic since its graph is a connected
component of the corresponding finite étale fiber product. By
normalization it extends to a polynomial automorphism of \(V\).

The lift permutes the reflecting hyperplanes, so pulls back each
root to a nonzero constant times a root by irreducibility in the
polynomial ring. The lift is linear. Normalize by one common scalar.
For adjacent simple roots their images and the image of their sum
lie on three root lines in an A2 plane. In equal-length root representatives
the two coefficients of the third line have ratio \(\pm1\).
Hence all simple-root scale factors agree up to sign by
connectedness. The normalized map preserves the inner products
of simple roots, since adjacent ones sum to a root and
nonadjacent pairs span a plane with just two root lines. It is
a root automorphism. In E6 these are \(\{\pm1\}W\), since
opposition is the nontrivial diagram involution. This proves (3).
The scalar in (3) is unique, for example by the degrees two
and five of basic invariants.

### Why the criterion applies

The affine branch support of a packet splitting field on
\(\mathfrak g\) is invariant by conjugation, by equivariance of
the inverse map. Each irreducible component is preserved by the
connected group. By §2 the discriminant is one such component
for the receiving field. If the splitting fields agree over \(L\),
the irreducible \(\Delta\circ L\) defines a component for the
sending field. It is therefore invariant, since the group has no
nontrivial character. The criterion applies to the full branch
support even when the reflection meridian is even as a permutation.

There is also a direct check using general unipotent curves.
The total map
\[
             (x,t)\longmapsto (L(\operatorname{Ad}(u(t))x),t)
\]
is a polynomial automorphism. Pulling back any fixed subset of
codimension at least two in the Lie algebra times the parameter
line and projecting to \(x\) misses a dense open by dimension.
Thus a general \(x\) avoids all chosen codimension-two exceptions
at **every finite** \(t\). For a reduced divisor its pulled-back
equation is reduced on the total space, hence has simple zeros
over a general \(x\) if it meets the general parameter line,
by separability in characteristic zero. On the sending side
the inverse sets along \(\operatorname{Ad}(u(t))x\) are identified
by conjugation with a fixed set. Equality of the splitting fields
gives the same trivial monodromy on a common open for the receiving
side. A simple intersection with its reflection discriminant would
contradict §2. Therefore \(\Delta(L(\operatorname{Ad}(u(t))x))\)
is a polynomial with no finite zero and hence constant. This
recovers the invariance directly.

## 4. Passing from the quotient to the packets

Over a generic regular semisimple \(x\), all inverses centralize
\(x\). Sending them to their conjugacy classes identifies the
inverse set with the pullback via \(q\) of the corresponding
\(T/W\to V/W\) inverse set, and likewise for \(T_M/W\) on packets.
Indeed in a Cartan frame each Weyl class has precisely one
representative mapping to the specified marked target because
that target has trivial Weyl stabilizer. The identification is
algebraic on a dense open, by étale descent from the marking.

If the packet fields agree then (3) reduces the comparison to
\(x\) and \(cx\). On the common marking this is the comparison
of \(h\) and \(ch\) with the same independent factor \(G/T\).
That factor is geometrically integral, so agreement of the
splitting fields persists on removing it, by linear disjointness
from the compositum of the two finite fields. The
[ordered polynomial criterion](E6_ALL_AFFINE.md), §2, now
gives exactly (1), since a scalar root automorphism is
\(\pm1\). Conversely the central translation with scalar
\(\zeta\) and, for the minus sign, inversion identify the two
ordered problems. These operations commute with the Weyl action
and work on actual torus points. The quotient description
transfers this identification via \(q(Lx)=q(cx)\).
Equality of actual splitting fields also implies packet equality
by quotienting by the solvable radical, proving the equivalence.

In particular for an arbitrary finite list of polynomial Lie
frames \(L_i\), apply (1) to \(L_jL_i^{-1}\). Once identified
entries are removed, the independent alternating groups, the
independent sum-zero shifts and the two column tests in
[the joint frame argument](E6_ALL_AFFINE.md), §4, work unchanged.
Polynomial substitution is an automorphism of the common field,
so each individual group is unchanged. A diagonal in the
derived packet group would force the two packet kernels to agree
by centralizing the opposite alternating group. To isolate
opposite shifts, commute a lift of one such shift with a lift of
a pure three-cycle supported there. The result has no packet
permutation and has a pair difference in this entry. A second
commutator discards all other shifts. The remaining abelian
characters are the packet signs and totals, computed from
the discriminants and cubic norms in the given frames.

Polynomial examples extend beyond affine ones. For a nonzero
root vector \(e\) and the Killing form \(B\), put
\(L(x)=\exp(B(x,e)\operatorname{ad}e)x\).
The exponent is nilpotent and \(B(x,e)\) is unchanged, so this
is polynomial with polynomial inverse given by negating the
exponent. It preserves \(q\) pointwise.

## 5. Independent checks of the original rigidity steps

I found no gap in the [affine and Cartan comparison](E6_ALL_AFFINE.md).
Here are two ways to remove the full Weyl character calculation
from its proof.

**Ordered Cartan.** The birational correspondence of point fields
follows from the transposition classes and their stars since
\(p\ge27\). Its composition with the receiving gradient is
regular, so the [log volume argument](UNIVERSAL_TORUS_DECK_THEOREM.md)
gives a monomial isomorphism with translation. In the chain rule
the ordinary determinant of the polynomial target automorphism
and the log determinant of the monomial pullback are both constant.
Consequently the two Jacobian Newton polytopes match exactly
under the exponent pullback \(S\). They are full-dimensional
because at a facet the leading second moment has nonzero
determinant and the Weyl orbit spans. A Weyl-invariant vertex
second moment is scalar. Comparing gives a similarity whose
squared ratio is rational and whose absolute determinant is
the cube of this squared ratio. Thus the two lattices cannot
differ by index three. The common lattice has just the roots at
norm squared two, so \(S\) is a root automorphism. Even after
this identification, two of the three end deletions always
give facets for each weight. A common facet normal detects both
the Jacobian height and the degree of the polynomial substitution
because its face gradient is dominant. This forces degree one,
and comparison of the constant terms kills the translation in
the target.

The coefficient comparison now makes each highest-orbit weight
an eigenvector of \(S L\). For every root \(\alpha\) choose an
orbit weight \(v\) neither perpendicular nor parallel to
\(\alpha\). Such a weight exists by spanning, since if a
parallel weight occurs the orbit already contains the direction
of a neighboring root. Then \(v,s_\alpha v\) are eigenvectors,
so \(S L\alpha\in\langle\alpha,v\rangle\). Vary \(v\) under the
perpendicular Weyl subgroup A5, irreducible on \(\alpha^\perp\).
The intersection of those planes is \(\mathbb C\alpha\).
Thus all roots are eigenvectors. Sums of adjacent simple roots
force one scalar. Along a highest edge two successive nonzero
weights differ by a root and have the same translation multiplier,
so the translation kills \(Q\) by Weyl transitivity. This
recovers the scalar condition without a decomposition of the
symmetric square.

**Original affine stabilizer argument.** For the Cartan sign
divisor there, let \(\mathfrak a\) be the Lie algebra of its
affine stabilizer. It is Weyl stable, with no pure translation
by irreducibility and no scalar by nonconicality. For
\((A,b)\in\mathfrak a\), subtract its conjugate by \(s_\alpha\).
The new linear part has just the two off-diagonal blocks for
\(\mathbb C\alpha\oplus\alpha^\perp\). Averaging over the
perpendicular A5 kills those blocks and leaves the translation
along \(\alpha\), which must vanish. Hence \(b=0\).

A nonscalar \(A\) fails to commute with some reflection. Its
nonzero off-diagonal difference generates under A5 a submodule
of two copies of the irreducible \(\alpha^\perp\). By Schur's
lemma this contains
\(a\alpha\otimes v+b'v\otimes\alpha\) for every \(v\perp\alpha\),
with fixed coefficients not both zero, using the metric to
identify vectors and covectors. Choose \(v\) a perpendicular root.
One can interchange these roots by the Weyl group since it is
transitive on ordered orthogonal root pairs, again by A5.
Subtracting the interchange gives a nonzero skew tensor if
\(a\ne b'\). If \(a=b'\), take a bracket of two such tensors
using two orthogonal roots of A5. This again yields a nonzero
skew tensor on perpendicular roots. The Weyl translates span
\(\bigwedge^2 V\) because the roots perpendicular to any one
root span its orthogonal complement. The resulting special
orthogonal invariance contradicts the
[quadratic dominance of a sign component](E6_ALL_SIGN_DEGREE_REVIEW.md).
This confirms the vanishing of \(\mathfrak a\) used in the
affine proof. Projecting to all Cartans and applying the
[Cartan-pair calculation](F4_LIE_RIGIDITY.md), §2, then gives
the affine conclusion independently of the polynomial Lie
argument.

## 6. Checks and limits

Run the [integer and rational checks](tools/check_e6_all_affine_review.py)
from the borel directory.

~~~sh
python -B tools/check_e6_all_affine_review.py
~~~

They recover the 72 roots, the rank and transitivity of the
perpendicular root systems and the two minuscule orbit counts.
For all 726 nonzero nonminuscule choices with labels at most two
the selected positive root passes the required tests. Across
all 192 supports with a distinguished active node the checker
recovers the 640 grade-one root spaces grouped by node, compares
them with the angular orbits and verifies the transverse spanning.
It also checks 127 pairs \(d,q_0\) by polynomial gcd over
\(\mathbb Q\). The finite bounds apply only to those controls.
The proof uses the uniform edge and representation argument in
§2, standard invariant theory and the previously established
packet classification. It does not classify arbitrary birational
changes of target or general polynomial maps without polynomial
inverse.
