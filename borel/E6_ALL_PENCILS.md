# A pencil on a general ordered E6 line would have to extend

## 1. The geometric bound

Use the simply connected E6 group, a nontrivial irreducible
\(V_\lambda\), the trace-normalized torus map and packets on
the torus of lattice \(M=Q+\mathbb Z\lambda\).
Write \(V\) for the six-dimensional Cartan and \(p\) for the
packet count. Fix \(1\le k<p\). Over a general target consider
the cover whose points are the **unordered \(k\)-subsets** of
the packets. Write \(N=\binom pk\). Work geometrically in
characteristic zero and take smooth projective models of curves.

**Theorem (project deduction).** On the inverse subset curve \(C\)
of a general ordered affine line the gonality is at least 27.
There is also no map of degree at most thirteen from \(C\) to a smooth
curve of genus one. In particular there is no rational map of
the ambient subset cover to an elliptic curve inducing such a
nonconstant map on general line sections.

Here and below the covering of a line includes the points of
the normalized projective curve above infinity and over finite
escape values. Use the ordinary projective compactification
\(\mathbb P(\mathbb C\oplus V)=\mathbb P^6\), with homogenizing
coordinate \(x_0\). Let \(Z\) denote its finite normalization
in the subset field, and \(\widetilde Z\) a smooth projective
resolution, unchanged over the regular locus. Denote pullbacks
of the hyperplane class by \(H\). For general linear subspaces
the inverse sections on the resolution are smooth, by Bertini.
They are irreducible by the full symmetric monodromy on a general
line, or by successive Bertini irreducibility for the moving
system with image dimension at least two. No component of a
general section can lie entirely in the exceptional locus by
dimension. In particular a general plane gives a smooth surface
\(S\), with \(H^2=N\ge p\ge918\) there, by the
[minimum theorem](E6_ALL_MINIMUM.md).

## 2. Canonical sections and separation

Write \(F_i\) for a local inverse packet, \(J_i\) for the
log Jacobian evaluated there and \(q_i=\chi_\lambda(F_i)\).
Use a common linear frame making the forward map \(D\chi_\lambda\).
On the sheet labelled by \(I\) use
\[
                  U=\sum_{i\in I} J_i^{-1},\qquad
                  q=\sum_{i\in I} q_i.
\]
These functions satisfy
\[
 q\in H^0(Z,\mathcal O_Z(H)),\qquad
 K_{\widetilde Z}+H\ \text{is effective},\qquad
 K_S-3H\ \text{is effective}.                                  \tag{1}
\]
The first uses the convention of writing sections as functions
with poles bounded by the hyperplane at infinity.
The \(q\)'s of the distinct subsets separate a general fiber.
These facts use the log-volume calculation of the
[interpolation argument](E6_ALL_INTERPOLATION.md)
and [adjunction audit](E6_ALL_ENDPOINT_AUDIT.md), §5.
We include details since the exceptional divisors matter.

Pass locally to a finite extension splitting the inverse packets.
For any divisorial valuation the identity
\[
                          d q_i = h\cdot d\log F_i
\]
gives no finite pole and pole order at most that of the target
at infinity. Use the derivative in a transversal uniformizer.
These bounds descend. In particular \(q\) gives a section on
\(Z\) by normality. Each \(J_i^{-1}\,dh_1\wedge\cdots\wedge dh_6\)
is an invariant log volume pulled back from the torus, up to
a common constant. Thus it has at most one log pole on any
divisor. Over finite targets it is regular. Indeed if all
characters are units there is no pole. Otherwise the residue
is proportional, in a lattice basis adapted to the order
vector, to the wedge of log differentials of the five angular
residues. The leading face gradient vanishes since the output
is bounded and the weight polytope contains zero in its interior.
This imposes a nonzero polynomial equation on the angular
residues. Their wedge vanishes. For top forms the order under
index \(e\) changes from \(a\) to \(ea+e-1\), so regularity or
at worst a log pole descends. The resulting sum is nonzero:
the \(J_i^{-1}\) are not all equal by a fold on the simple
prime \(K\) and the nonzero inverse-volume comparison of
[the packet proof](E6_ALL_BRANCH.md). Alternatively their
full trace is regular at finite targets and decays at infinity,
hence zero, whereas each summand is nonzero. Full symmetric
monodromy now gives a nonzero subset sum. The same permutation
argument separates the \(q\)'s, since \(\chi_\lambda\) is a
[primitive element](CHARACTER_PRIMITIVE_ELEMENT.md) on packets.
Concretely the differences of incidence vectors span the
standard irreducible subrepresentation of the permutation
module. Finally restrict the nonzero section of \(K_{\widetilde Z}+H\)
and use adjunction four times to get (1).

**Low maps separate the labels.** Let \(f:C\to\mathbb P^1\)
be projection to the line. If \(g:C\to T\) has degree at most
26 and \(T\) is rational, then \((f,g)\) is
birational onto its image. The packet action on the line is
\(S_p\) by [line monodromy](E6_ALL_RESTRICTIONS.md).
The subset stabilizer \(S_k\times S_{p-k}\) has no proper
overgroup below \(S_p\), except for the partition stabilizer
when \(2k=p\). Indeed a conjugate partition crossing either
part gives a transposition between the two parts, hence the
whole group. The base field is excluded by \(N>26\).

In the balanced case the only extra field is the curve \(C'\)
of unordered two-part partitions, of degree \(N'=N/2\)
over the line. Every nonidentity permutation moves at least
\(1/5\) of these partitions. If it fixes a letter, a preserved
partition cannot swap the parts and a moved letter is separated
from its image with probability greater than one half. Otherwise
choose two disjoint directed edges of the permutation. Such edges
exist for \(p\ge918\). Given the ends of the first edge are
in the same part, the probability of separation for the other
edge is \(2(k-2)k/((2k-2)(2k-3))\). Multiplication by
\((k-1)/(2k-1)\) gives more than \(1/5\). On this event
the partition is moved. There are at least 6480 distinct values
with nontrivial packet inertia by the
[sign bound](E6_ALL_SHARP_AUDIT.md). Each contributes at least
\(N'/10\) to ramification. Thus \(g(C')\ge1+323N'\).
If \(g\) descended to this curve, its degree there would be
at most thirteen. A further descent to the line is impossible.
So the two maps on \(C'\) would give a birational image in
\(\mathbb P^1\times T\), of arithmetic genus
\(N'g(\mathbb P^1)+b g(T)+(N'-1)(b-1)\) with \(b\le13\),
by adjunction. This is too small. This proves separation
including the case of complementary subsets.

## 3. Extending small pencils to a plane

We give the argument for **every** map \(C\to\mathbb P^1\)
of degree \(d\le26\), for a general line in a general plane.
Apply the rank-two bundle construction for a base-point-free
pencil \(L\) on \(C\in |H|\) on the surface \(S\).
With \(j:C\hookrightarrow S\), let \(E\) be the dual of
the kernel of \(\mathcal O_S^2\to j_*L\). It is locally
free since one generator of \(L\) is a unit locally along
\(C\). One has
\[
 0\longrightarrow\mathcal O_S^2\longrightarrow E
 \longrightarrow j_*(\mathcal O_C(H)\otimes L^{-1})
 \longrightarrow0,\qquad c_1(E)=H,\quad c_2(E)=d .
\]
Indeed the determinant is the local equation of \(C\),
and each nonzero constant section has zero scheme one fiber
of the pencil there. In a local frame with pencil \((1,u)\)
and \(C=(z=0)\), the two dual sections have columns
\((z,-u),(0,1)\), which also gives these assertions.

Since \(N>4d\), [Bogomolov instability, Lazarsfeld,
Theorem 4.2](https://arxiv.org/pdf/alg-geom/9408011#page=21)
gives
\[
   0\to\mathcal O_S(H-D)\to E\to\mathcal I_Z(D)\to0
\]
with \(Z\) finite and \(H-2D\) in the positive cone.
Here \(H\) is big and nef, which suffices to pair positively
with every positive-cone class. The two constant sections
remain independent in the quotient. Otherwise a nonzero one
factors through \(\mathcal O(H-D)\), whose \(H\)-degree exceeds
\(N/2\), forcing divisorial zeros. Thus \(x=H\cdot D\ge0\).
Chern classes and the Hodge index theorem give
\[
             x<N/2,\qquad x-x^2/N\le x-D^2\le d .
\]
Since \(N\ge918\), the increasing function on the left
has value \(\sqrt N-1>26\) at \(\sqrt N\), so \(x^2/N<1\).
It follows that \(D^2\le0\) and \(x\le d\).

The images of the two sections cannot both vanish along \(C\),
since \(x<N\). Their ratio on \(C\) is the original pencil up
to a projective transformation, by the displayed local columns.
Remove fixed divisors of their span to obtain a moving class
\(D'\). Then \(H\cdot D'\ge d\) by restriction and
\(H\cdot D'\le x\). Equality holds. Further
\(0\le (D')^2\le d^2/N<1\). The two remaining divisors
have no common components, and intersection zero leaves no
base point. We have extended the pencil to a morphism on the
surface. Any two such extensions, even for different pencils
or different general lines in this plane, have fiber classes
with intersection at most one. Indeed apply Hodge index to
their sum, using \(52^2<3N\). Intersection one would make
the product map birational onto \(\mathbb P^1\times\mathbb P^1\).
That is impossible since (1) gives a nonzero canonical form
on \(S\). Hence the intersection is zero and all these maps
have the same connected fibers after Stein factorization.
Otherwise their product would dominate a surface.

For the extension the projection to the plane together with
the pencil is generically one-to-one. On the original line
these functions already separate the general fiber by §2.
Over the open where the plane covering is étale, separation
is an open condition. Hence a general connected fiber of
the Stein factor maps birationally to an integral plane
curve. If \(b\) is its \(H\)-degree, (1) and adjunction give
\[
                 1+3b/2\le g\le(b-1)(b-2)/2 .                   \tag{3}
\]
Indeed a general connected fiber is smooth, has self-intersection
zero and is not a component of the fixed effective divisor.
Thus \(b\ge6\). In particular the common Stein factor
\(\psi:S\to T_*\) has degree \(b\ge6\) on a general
line section, measured by a connected fiber's \(H\)-degree.

## 4. A canonical curve obtained from all small pencils

Suppose a map of degree at most 26 to the projective line
exists on the geometric generic line section. The low-gonality
condition is constructible in the smooth family, for example
by the relative Picard scheme and the closed condition of
having two sections. Excluding this possibility at the geometric
generic point proves the assertion on a nonempty Zariski open.
All comparisons below can use algebraically closed extensions
of the constants and general nested flags of linear spaces.

On a line section \(C\) take the subfield generated by **all**
the rational functions of positive degree at most 26. Denote
the resulting morphism to a smooth projective curve by
\(g_C:C\to T_C\). Its degree \(b'\) is at most 26. It
separates the \(N\) labels over a general base point by §2.
The construction is unique up to isomorphism of the target,
even if the pencils themselves vary. As with any bounded
linear series construction on a curve, it commutes with
algebraically closed extensions. To see the only issue, use
the bounded family of graphs of maps of each degree. The
condition of factoring through \(T_C\) is equality of the
two evaluations on the fiber square over \(T_C\), tested
on the dense étale open. Failure would hold on a constructible
locus with a point already over the original algebraically
closed field.

For a general plane take \(\psi\) from §3. For every general
line of this plane all its low pencils extend to \(S\), and
factor through \(\psi\). Conversely every function on \(T_*\)
of degree at most \(\lfloor26/b\rfloor\) gives a low pencil
on every general line by composition. Thus the field generated
on \(T_*\) by functions of these degrees gives a single map
on \(S\) inducing the canonical map on general line sections.
It has degree \(b'\ge b\) on each. It is unique up to isomorphism
of its target. Indeed, for any other rational map on \(S\)
inducing the same canonical line maps, compose with one of
the generating pencils on its target. On resolving base points
this gives a second fibration with line degree at most 26.
The same Hodge and genus argument, unchanged under blowup,
makes it factor through \(\psi\). So the map itself factors
through \(\psi\). On \(T_*\) its field is then determined by
restriction to one general line, since pullback to that line is
injective.

Moreover \(g(T_C)\le9\). Its field is generated by rational
functions of degrees at most four since \(b'\ge6\).
A single generator gives genus zero. Otherwise choose two
whose fields together properly enlarge that of a generator
of minimum degree. If they generate, use the genus bound
\((4-1)^2\) in \(\mathbb P^1\times\mathbb P^1\). If they
do not, the subfield has index two and has genus at most
one by the bidegree bound \((2,2)\). One further generator
outside this field suffices. Apply adjunction in the product
of that curve and \(\mathbb P^1\) to get genus at most
\(2+3=5\).

## 5. Compatibility gives one map on the ambient cover

We give the induction from dimension \(j-1\) to dimension \(j\)
for \(3\le j\le6\). In a general \(j\)-space fix a general
hyperplane \(P_0\) and its map to a curve \(T_0\). For another
general hyperplane \(P\), compare the two maps over
\(P\cap P_0\). By uniqueness in dimension \(j-2\) they differ
by a unique isomorphism of the target curves. For \(j=3\) the
needed line uniqueness follows from the intrinsic field in §4. Normalize the map on \(P\) by this
isomorphism. Its restriction to the common section agrees with
the fixed map.

Take a second variable hyperplane \(P'\). Over \(P\cap P'\)
the two normalized maps differ by an automorphism of \(T_0\).
It fixes the values on the inverse of \(P\cap P'\cap P_0\).
At a general point of this last intersection the \(N\)
values are distinct. Indeed on \(P_0\) separation is generic
by the line test of §2. All maps are defined there: for each
of the three hyperplanes fixed, the other two cut a general
codimension-two subspace of it, so a general point avoids
the images of indeterminacy. This applies also when the triple
intersection is a point. Thus the automorphism is the identity.
For genus zero three fixed points suffice. On an elliptic
curve a nonidentity automorphism has at most four fixed points,
by translating one fixed point to zero and using the complex
torus description of endomorphisms. In genus \(2\le g\le9\),
a nonidentity automorphism has at most \(2g+2\) fixed
points by Riemann–Hurwitz for the cyclic quotient.

These comparisons descend to rational maps. More explicitly
take \(P\) at the generic point of the dual space with constants
enlarged to contain \(P_0\) and the fixed map. The normalized
map over its algebraic closure is unique, so descends to the
generic hyperplane by Galois descent. This is a rational map on
the incidence space of a point upstairs and a hyperplane through
its projection. The comparison of \(P,P'\) says its two pullbacks
to the double incidence agree. Over a general point upstairs
the hyperplanes through its image form projective space. A
function of such a hyperplane agreeing on two independent choices
is a function of the point alone. This gives a rational map
in dimension \(j\) with the required restrictions. For uniqueness
compare two such maps on \(P_0\), normalize one by that fixed
isomorphism and repeat the comparison on \(P\). The generic
hyperplane restrictions coincide, hence so do the maps.

At the end there is one rational map
\(g:\widetilde Z\dashrightarrow T\) of the indicated type,
unique up to isomorphism. This construction only requires a
map after extending algebraically closed constants. We can
work over \(\mathbb C\), for instance by taking a countable
algebraically closed field of definition and embedding the
finitely generated extensions used in the comparisons into
\(\mathbb C\).

## 6. The Weyl action and the divisors over infinity

Weyl equivariance acts on \(Z\). By uniqueness the map \(g\)
is equivariant for a homomorphism \(W\to\operatorname{Aut}(T)\).
This homomorphism kills the even Weyl subgroup \(W^+\).
To see this take the D5 parabolic. Its subgroup of even sign
changes is elementary abelian of rank four and is irreducible
as an \(\mathbb F_2[S_5]\)-module. Indeed any nonzero vector
has both signs, so its difference with a permutation can be
taken to have weight two. Such vectors span. In genus zero or one this subgroup
cannot inject into \(\operatorname{Aut}(T)\). In
\(\operatorname{PGL}_2\) commuting involutions have rank at
most two, as seen by centralizing \(z\mapsto-z\). In genus one
translations give rank at most two, and the quotient by them
has cyclic finite order. In genera two through nine use
the [Hurwitz bound](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CB888C43428AEA7EA337BDA9401F6FA8/S2040618500034365a.pdf):
the automorphism group has order at most \(84(9-1)=672\),
smaller than the D5 order \(16\cdot120\). A nontrivial
kernel on D5 intersects its sign subgroup nontrivially.
Otherwise it would centralize the sign subgroup, whose
centralizer is the sign subgroup itself by the faithful
permutation action. Thus in every case the whole sign subgroup
is killed. In particular a product of two perpendicular root
reflections is killed. Such ordered root pairs are conjugate
in E6 by the highest-root stabilizer of type A5.
The graph of nonadjacent pairs of simple nodes is connected.
Consequently all simple reflections have the same image.

Resolve the graph of \(g\) and still denote the pulled-back
hyperplane by \(H\). We can use the normalization of the
graph itself and intersection with Cartier divisors. The
morphism to \(T\) has
\[
                         H^5\cdot g^*(t)= b'\le26              \tag{4}
\]
for any point \(t\) by the general line degree. The even
Weyl action lifts to this graph over \(Z\) and fixes \(T\)
pointwise.

Choose a valuation of a splitting field over the generic
point of the hyperplane at infinity and use a local
uniformizer \(s\). Write
\(h=s^{-e}h_*+\cdots\) and \(F_i=s^{v_i}u_i\), with
\(e>0\) and \(u_i\) a torus unit in each coordinate.
The identity for \(d q_i\) in §2 gives
\[
               [s^{-e}]q=-\frac1e\sum_{i\in I} v_i(h_*).
\]
Each \(v_i\) is nonzero, since a torus point with all
coordinates units would have bounded gradient. Some \(k\)-subset
has nonzero sum: if all sums were zero, single exchanges
would make every \(v_i\) equal and then zero. Use that
embedding of the subset field and restrict the valuation.
It gives a prime divisor \(E\) on \(Z\) dominating the
hyperplane at infinity. On \(E\) the generic value of the
section \(q\) is the pullback of a **nonzero linear form**
on that hyperplane, by the displayed formula. Indeed the
leading direction is generic, and ratios to a nonvanishing
homogeneous coordinate are independent of the choice of
uniformizer. This argument needs a pole of full order,
which is why we choose the subset before restricting the
valuation.

The section \(q\) is Weyl invariant. Thus the orbit of \(E\)
under \(W^+\) has at least as many members as the orbit
of its nonzero real linear form. Every such orbit has
at least 27 members. Indeed move a vector to the closed
dominant chamber. Its stabilizer is a proper parabolic
Weyl group. The largest has order 1920. If the stabilizer
is nontrivial it contains a reflection, so the orbit size
does not drop on passing to \(W^+\). If it is trivial
the even orbit has size 25920.

Take strict transforms on the graph. They exist as divisors
since a rational map to a proper curve is defined at the
generic point of every prime divisor of the normal variety
\(Z\). There are two possibilities.

* If one lies over a point \(t\) of \(T\), they all lie
  over that same point and occur in the effective divisor
  \(g^*(t)\). Each contributes at least one to its intersection
  with \(H^5\), since it dominates the hyperplane at infinity.
* If one dominates \(T\), all do. Intersect the pullback of
  the hyperplane at infinity with \(g^*(t)\) for general \(t\)
  and then with \(H^4\). Each of the indicated components
  contributes at least one. Indeed its general fiber meets
  the open where the projection to the hyperplane is quasi-finite,
  so a four-dimensional component maps to a four-dimensional
  image. All other contributions are nonnegative.

Either count contradicts (4). This proves gonality at least
27. Composing a degree at most thirteen map to a genus-one
curve with a degree-two function contradicts this bound too.

## 7. Scope of the argument

These are geometric statements, using the published surface
instability theorem, ordinary intersection theory, the E6
packet action and the project bounds cited above. The number
27 is a lower bound. Equality is not asserted. The [trace refinement](E6_ALL_PENCILS_REVIEW.md) raises
the bound to 46. The extension
of pencils to a surface alone would leave arbitrary variation
between planes. The intrinsic subfield in §4 and comparison
on triple intersections in §5 are needed to bring the full
Weyl action to bear. The last contradiction uses the inverse
character itself. It does not require an explicit equation
for its discriminant or any single-fold conjecture.
