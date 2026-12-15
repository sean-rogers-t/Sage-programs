# E6 joint monodromy from individual alternating containment

## Scope

Work over \(\mathbb C\) with the simply connected group of type E6,
Bourbaki indices and squared root length two. Take a finite list of
nonzero dominant integral weights, keeping one copy of each distinct
weight. In particular retain **both** members of a distinct dual pair.
Use the trace-normalized [Kostant–Michor map](https://arxiv.org/abs/math/0109066).
With the invariant identification of the ordered Cartan target \(V\)
the torus map is \(F_i=D\chi_i/c_i\) for logarithmic differentiation
and the positive trace scalar \(c_i\), by
[Rogers's formula](https://arxiv.org/abs/1701.01538).
Write \(P,Q\) for weight and root lattices.

A packet is one effective inverse. On the simply connected torus
its lifts form a triple if \(\lambda_i\in Q\) and a singleton otherwise.
Indeed the weights generate \(Q+\mathbb Z\lambda_i\), since all
roots occur as differences by injectivity on the Lie algebra.
Let \(p_i\) count the packets and \(J\) index the triple entries.

**Reduction without size exceptions.** Assume the ordered action of
each map on its packets contains \(A_{p_i}\). The joint geometric
monodromy, on actual points, consists of

* arbitrary independent permutations of the packets in each entry,
* arbitrary rotations in the triples subject only to their vector
  of totals belonging to \(B\subseteq\mathbb F_3^J\) below.

The same action holds on the simultaneous Weyl quotient and the Lie
algebra. The conclusion follows already from the repository's
[all-weight signs](WALL_E6_JOINT.md) and [lifts](WALL_LIFTS.md).
This note gives a separate algebraic lift proof, a one-character test
for \(B\), and an independent route through the exceptional signs.
It leaves the individual alternating hypothesis to the determinant
and permutation arguments. These are project deductions, with no
priority claim.

## 1. Pure permutations and independent differences

There are at least 27 packets in each entry. For the
[facet bound](WALL_E_REVIEW.md), scale a general target to infinity
in each facet chart. The face exponents span linearly since the facet
has nonzero height, so their positive second moment at the identity
is nonsingular. Thus each facet gradient has an étale inverse at a
general target. This inverse lifts in the chart by the implicit
function theorem. Distinct facets give distinct orders, and every
facet orbit has at least 27 members by the E6 parabolic indices.

By [independent signs](WALL_E6_JOINT.md), audited further in §§4–6,
each packet projection is symmetric and their joint image is the full
product. Indeed apply Goursat inductively. A nontrivial quotient of
\(S_p\) for \(p\ge5\) is \(S_p\) or \(C_2\) and admits the sign
quotient. This would tie its sign to a product of earlier signs.

Fix a common central generator \(z\) of order three. The full action
commutes with \(z\) on each triple entry, hence lies in the product
of the indicated wreath groups. Choose an origin in one packet per
entry. For each other packet lift the transposition exchanging it
with that reference packet, with identity packet permutations in all
other entries. **Cube the lift.** Each fixed packet now has trivial
action, and the exchange has order two since the original square
was a vector of rotations. Choose the new packet's origin as the
image of the reference origin under this cubed lift. These choices
work simultaneously because each exchange fixes everything else.
The star transpositions generate the pure product of symmetric groups.

Remove permutations from the monodromy using this product. If in a
triple entry some remaining rotation vector is nonconstant, subtract
its conjugate under a pure swap of positions with different entries.
This gives a nonzero pair difference supported solely in that entry.
Conjugation and addition give that entire sum-zero space. It remains
to exclude an entry in which **all** shifts after removal are constant.

## 2. A cubic subfield obstruction on the zero fiber

Suppose all such shifts in one triple entry are constant. Its
individual image is then \(S_p\times C_3\), since transitivity on
the actual points requires the common rotation. Transitivity follows
from the irreducibility of the source, also after shrinking to a
common open for the whole list.

Put \(K=\mathbb C(V)\) and \(L=\mathbb C(T_{\rm sc})\), with inclusion
via \(F\) for this entry. There is a **unique cyclic cubic subfield**
\(M/K\) inside \(L\). In the normal closure, the only kernel of a
surjection \(S_p\times C_3\to C_3\) is \(S_p\). It contains the
stabilizer \(S_{p-1}\times 1\) of an actual point. The element rotating
every packet by one acts on \(L\) by central translation and acts
faithfully on \(M\).

Consequently \(M=K(u)\) with \(u(zt)=\zeta u(t)\) for a primitive
cube root \(\zeta\), and \(u^3=f(F(t))\) for \(f\in K^\times\).
This follows by diagonalizing the central action on the cubic field.
Each Weyl transformation acts on \(L\) preserving \(K\) as a field
by equivariance. Uniqueness gives stability of \(M\). Commutation
with the center now gives
\[
                         u(wt)/u(t)=b_w(F(t)),\qquad b_w\in K^\times .
\]

Every affine prime through \(0\) occurs in \(f\) with order divisible
by three. In fact \(F\) is étale at \(1\) over zero by the trace form.
Any component through \(1\) of the pullback of such a prime maps
densely onto that prime, by quasi-finiteness near \(1\) and dimension.
The pullback has order one generically there by étaleness. Its
valuation in \(f\circ F=u^3\) is therefore the original order.

By factoriality multiply \(u\) by a base rational function to make
\(f\) a unit at zero. Thus \(u\) is a regular unit at **every** point
over zero by normality, applied both to \(u\) and its inverse.
Likewise \(b_w^3=(f\circ w)/f\) is a unit at zero, so \(b_w\) is
one there, with value \(1\) by evaluating at the identity.

For a Coxeter element \(w\) the map \(t\mapsto w(t)/t\) is an
isogeny, since \(\det(1-w)=3\). Take \(t\) with \(w(t)=zt\).
Then \(wF(t)=F(t)\), hence \(F(t)=0\). At this point the ratio
\(u(wt)/u(t)\) equals \(\zeta\), contrary to \(b_w(0)=1\).
This proves the independent sum-zero actions. In particular the
argument does not divide by \(p\) modulo three or require that a
branch have a single ramified packet.

## 3. A scalar test for the joint total

Choose \(z\) so \(z^{\omega_1}=\exp(2\pi i/3)\), possible since
\(\omega_1\) generates \(P/Q\). In each triple entry \(i\in J\)
form the rational function on the **same ordered target**
\[
 R_i(h)=
 \operatorname{Norm}_{\mathbb C(T_{\rm eff})/K}
                    (t^{3\omega_1}),\qquad
 3\omega_1=4\alpha_1+3\alpha_2+5\alpha_3+
                   6\alpha_4+4\alpha_5+2\alpha_6 .
\]
This is just a multiplication determinant over the generic effective
inverse algebra. The following equivalent descriptions determine \(B\).

1. For each irreducible affine divisor \(H\) occurring in a numerator
   or denominator take the column
   \((\operatorname{ord}_H R_i\bmod 3)_{i\in J}\), with zeros for
   absent factors. Take the span of these columns.
2. Take the orthogonal complement over \(\mathbb F_3\) of the vectors
   \(a\) for which \(\prod R_i^{a_i}\) is a cube in \(K\).

Indeed multiply the values of \(t^{\omega_1}\) at one actual lift per
packet. This cube root of \(R_i\) changes by the cube root of unity
corresponding to the total rotation. Thus a character \(a\) kills
the totals exactly when the corresponding product of cube roots
belongs to \(K\), equivalently when the rational product is a cube.
Factoriality and algebraic closure of the constants prove equivalence.
By §§1–2 the kernel of the total is already present, so the test
gives the entire group.

The norm is an exact decision procedure. No bound on its
computational cost is claimed. By the
[residue argument](GENERAL_ROTATION_FORMULA.md) all contributing
divisors are linear hyperplanes through zero. A dual pair has
\(R_{i^*}(h)=R_i(-h)^{-1}\) by source inversion, so its totals are
opposite. A self-dual entry has zero total. Both possible individual
answers occur, as shown by the [nonzero family](E6_TOTAL_SESSION.md).

Forgetting the marking cannot enlarge the totals. Modulo \(B\)
any added value factors through the Weyl group, which is generated
by involutions. The target of that homomorphism has exponent three.
All actions still commute with the center. The
[transfer argument](UNIFORM_MONODROMY_TRANSFER.md) gives the Lie
base as well. Every inverse of a regular semisimple element
centralizes it by equivariance, and the geometric generic orbit over
the adjoint quotient is integral.

## 4. Scope of the sign check

The global input is the triangular sign comparison in
[the E6 joint proof](WALL_E6_JOINT.md), §§1–5. For its ordinary
entries retain that proof, including the real edge bound of
[the D5 lemma](E6_AXIS_SESSION.md). We give extra checks here and
replace its **last three rows** by a direct alternative below.
Their new order is \(27,27^*,650\). The earlier rows are even in
all three positions and so are unaffected by this reordering.

Recall the [weighted specialization](WEYL_PARITY_AUDIT.md).
At a symmetry-fixed ordinary fold with nonconical local image take
the generic ramification cycle over the specified image germ,
weighting each geometric ramified inverse by \(e-1\). Its degree
modulo two is the packet sign exponent since there is no divisorial
escape over a nonconical branch. Specializing successively over
invariant coordinate primes in a complete smooth germ preserves
the degree with multiplicities by properness and normalization
over discrete valuation rings. Commuting involutions then leave
only common fixed points to count modulo two. An ordinary fold
giving the germ contributes one by local invertibility of the
critical section. Every competing interior limit kills the same
conormal by differentiating on the ramification graph. These
properties apply to the same branch in **other** entries as well.
A nonzero invariant rational cocharacter orthogonal to the
specialized target would be necessary for a fixed boundary point,
by taking residues and summing orders within a strongly convex cone.
Compact conjugation also excludes boundary points since inversion
negates the cone.

Use the even sign changes on the vector space of the central D4
on nodes \(2,3,4,5\). Their entire fixed torus is connected on both
lattices. The [checker](tools/check_e6_all_joint.py) uses the D4
simple roots
\[
 e_1-e_2,\quad e_3-e_4,\quad e_2-e_3,\quad e_3+e_4
\]
in this order. On the E6 root lattice the differences span the D4
root lattice by maximal minors. They cannot enlarge on \(P\)
since they still belong to the same D4 root lattice by reflection.
The minors in \(P\) show this sublattice is primitive there.
The projections \(\beta_1,\beta_2\) of the outside simples have
Gram matrix of A2 divided by two. On all ordinary rows one uses
also real conjugation. In §5 below we use the **complex** plane
with the sign changes alone.

Here are checks on points where the ordinary comparison is sensitive
to zero labels. Use the notation of the joint proof.

* At a balanced leading direction the selected height \(A=a+b\)
  is even, since \(2(l_1-l_6)+l_3-l_5=0\). For the greater-height
  hexagon competitor the relative order \(r\) of the parameter
  is \(<2/3\). At a parallel double zero of the edge the angular
  displacement order \(q\) must be \(r\). If \(q>r\), the angular
  row applied to the moving arc gives \(L=(A+1)r\), requiring
  a scaled first derivative of order \(r\) though it is
  \(O(u)+O(x)\). Otherwise \(q<1\) and the mixed Hessian row gives
  \(q=r\) directly. The leading quadratic determinant is nonzero
  unless a radial term of order one competes at \(2r=1\).
  This would give \(L=(A+1)/2\), inconsistent with \(3L\) integral.
* At the deformed eightfold pin with \(7q=h\), the angular Hessian
  has scaled order \(h-q\), and the mixed row has order at least
  \(h\). This gives \(q\le r\) **before** using a radial expansion
  requiring \(q<1\). The rest of the resonance exclusion in §3 of
  the joint proof uses \(h\) odd, \(3L\) even and \(7(L-h)=Ah\).
  Indeed \(3L\) even follows directly from the inverse Cartan row
  when the omitted label is even and all retained labels odd.
  The equality forces \(L\) integral and hence even, a contradiction.
* For a tie of nontrivial top modules the recovery argument requires
  divergence only on relative facet interiors. A ray can be perturbed
  to hit such a point of one polytope inside the other if they differ.
  In the exceptional attachment where the endpoint is missing the
  inner simple coefficient equals twice the adjacent end coefficient,
  so losing one copy of that end coefficient still gives positive
  growth.
* At \(a=b=2\) the three dimension-normalized constants of the joint
  proof can be checked from dimensions alone. For the top D4 module
  of highest weight \(\mu\) and dimension \(C\), the first layer at
  end \(j\) has dimension \(8C\) minus \(\dim V_{\mu+\nu_j}\)
  exactly when the end label vanishes. Here \(\nu_j\) is the D4
  attachment weight. This follows by grouping the Weyl numerator
  over D4. Only the identity coset and, at a missing end, its simple
  reflection contribute through that first letter, with opposite
  signs. Dividing by \(C\) gives the two first coefficients.
  The trace scalar is \(\dim V_\lambda\,(\lambda,\lambda+2\rho)/78\)
  by the Casimir. The checker recovers the three distinct constants
  independently of the weight recursion.

These are targeted checks. The analytic continuation and real edge
arguments of the earlier proof are still inputs.

## 5. An independent separation of the 27 and its dual

Write the plane coordinates as \(A,B,C\) with \(p=ABC=1\),
\(A/B=t_{\rm tor}^{\beta_1}\), \(B/C=t_{\rm tor}^{\beta_2}\).
These are actual coordinates for the 27. Indeed its projected
highest weight gives \(A^2\) and the letters and this monomial
generate the plane weight lattice. For the 650 these coordinates
give a threefold cover. Put \(s=A+B+C,\ t=AB+AC+BC\) in this
section. The respective plane characters are
\[
 f=s^2+6t,\qquad
 g/p^2,\quad g=(s^2+6t)(t^2+6sp)-8stp-7p^2 .
\]
The minuscule orbit gives \(A^2+B^2+C^2+8t\).
For the second formula use \(27\otimes27^*=1+78+650\).
Indeed the tensor contains the identity, the image of the Lie
algebra and the highest summand, exhausting the dimension by the
Weyl formula. The adjoint character restricts to \(6+8st/p\)
by the root list. We keep homogeneous expressions to study
projective directions.

Use the two differential operators
\(D_1=A\partial_A-C\partial_C,\ D_2=B\partial_B-C\partial_C\).
For \(f\) the unnormalized output and its plane Hessian determinant
are
\[
 \begin{split}
 U&=2(A-C)(A+4B+C),\qquad V=2(B-C)(4A+B+C),\\
 \det(D_iD_jf)&=16tD,\qquad D=2s^2-3t .
 \end{split}
\]
The ambient transverse Hessian is scalar by D4 symmetry. On a D4
simple coroot its value is \(4t\) by the minuscule orbit. Thus on
the nonsingular projective conic \(D=0\) this block is generically
invertible.

To study this conic use two functions of its projective point,
\[
                      R=V/U,\qquad X=U^3/p^2 .
\]
These record the output modulo the scalar cube roots of unity.
The poles of \(X\) lie at the coordinate lines. At \(B=1,C=0\)
they are the two roots of \(Q=2A^2+A+2\). Neither kills \(U\).
Their \(R\)-values are the conjugate roots of \(4r^2-7r+4\).
Moreover with \(\partial=D_A\partial_C-D_C\partial_A\), subscripts
here meaning ordinary partial derivatives, one obtains
\[
              U\partial V-V\partial U=180(A-2)\pmod Q
                          \quad(B=1,\ C=0).
\]
Thus \(R\) is a local coordinate at each point. Permuting \(A,B,C\)
acts on \(R\) by the group generated by \(r\mapsto1/r\) and
\(r\mapsto r/(r-1)\). The full six directions are distinct. In
particular each indicated pole is alone over its pair \((R,\infty)\).

It follows that the map from the conic to its image under \((R,X)\)
is birational. Pass to the normalization of the image and use the
fiber over the image of one such pole. There is one point and its
ramification index is one since \(R\) is a local coordinate. The
image cannot be invariant under \((R,X)\mapsto(R,-X)\). That
symmetry would induce an automorphism of the smooth conic fixing the
pole and preserving its local coordinate, hence the identity.
For \(p=1\) the three lifts of a projective point multiply \(U,V\)
by the three distinct cube roots. Therefore a general actual output
of the conic has exactly one conic inverse. Source inversion for the
dual negates the outputs, with the same trace scalar. The second
plane factor \(t=0\) has only real limiting directions at infinity,
since its coordinate-line intersections are the three coordinate
vertices with nonzero real projective gradient. This excludes that
factor for both maps at a general selected target.

We also exclude the 650. At a pole of its plane gradient follow
a projective arc. Permute coordinates and use inversion if needed.
When all three magnitudes are asymptotically separated the leading
weight is a single vertex, so the output direction is real.
Otherwise one can take \(B=1,C\to0\) and \(A\) tending to a nonzero
finite limit. On this line
\[
 \begin{split}
 (D_1g,D_2g)&=2A^2(2A^2+12A+1,\ A^2+12A+2),\\
 \det(D_iD_jg)&=144 A^5 Q .
 \end{split}
\]
The two outputs do not vanish together there. Consequently on a
plane critical arc the limiting slope is a root of
\(34r^2-67r+34\), up to the same six transformations.
These six directions are disjoint from the six for the 27.
The [exact check](tools/check_e6_all_joint.py) verifies degree
twelve and squarefreeness of the product of the two quadratics and
their transforms under \(r\mapsto1-r,\ r\mapsto r/(r-1)\).
In particular no 650 plane critical image can contain the selected
curve. This argument uses just directions and is independent of
nonzero trace scalars.

At a general selected 27 point the plane determinant vanishes
simply and the restriction of the gradient to \(D=0\) has nonzero
derivative by nonconstancy. Its one-dimensional kernel is transverse
to that curve. The invertible transverse block therefore gives an
ordinary ambient fold with conormal in the plane. Variation of
\(R\) gives a nonradial tangent, so the germ is nonconical. Take
a very general point, avoiding the countably many rational lines.
By §4 every fixed competing limit is interior and must be critical
**on the plane**, because its Hessian kills the specified planar
normal. The selected point contributes one and all other fixed
competitors have been excluded. This proves oddness on the 27
and evenness on both later entries. Negating the construction
gives the row for the dual as well.

## 6. The 650 row on a compact circle

Adjoin the diagram involution to the sign changes. It commutes with
them since on the D4 coordinates of §4 it just negates \(e_4\).
On the effective plane for the 650 it interchanges the two root
letters. The entire fixed torus is therefore the connected axis
of \(a=\omega_1+\omega_6\). Adjoin compact conjugation on the
source and its induced negative conjugation on the target, allowed
by self-duality. The fixed points are now the circle
\(\exp(i\theta a)\).

The multiplicities at frequencies \(0,1,2,3,4\) are
\(180,144,74,16,1\), with the same multiplicities at the negative
frequencies. They follow by the tensor subtraction above. For
\(x=\cos\theta\) the axial gradient divided by \(2i\) before trace
scaling is \(\sin\theta\,P(x)\), with
\[
 \begin{split}
 P(x)&=8(x+4)(2x+1)(2x+3),\\
 xP-(1-x^2)P'&=8(2x^2+8x+5)(8x^2+4x-7).
 \end{split}
\]
For \(x\le-1/2\) the absolute amplitude is at most 56, below
the value 96 at \(\theta=\pi/2\). Elsewhere \(P\ge0\) and the
unique positive maximum occurs at
\(x=(-1+\sqrt{15})/4,\ \sin\theta>0\). It is simple as a
critical point. The transverse second moments along a D4 coroot
and \(\omega_1-\omega_6\), respectively, are
\[
       8(4x+1)(2x^2+8x+5),\qquad 16(4x+1)(2x^2+3).
\]
Both are positive there. These test the whole transverse block
since the D4 representation is irreducible and diagram symmetry
separates the two plane lines. The axial maximum gives a full
ordinary fold with nonzero normal pairing. The compact fixed
point above that target is unique, so §4 gives the odd sign on
the last entry. This completes the alternative three rows.

## Checks and limits

Run the [independent checker](tools/check_e6_all_joint.py) with
Python and SymPy from the borel directory.

~~~sh
python -B tools/check_e6_all_joint.py
~~~

It verifies the central detector, Coxeter solution, sign lattice,
equal-height constants, both plane expressions, conic derivative,
disjoint slopes, circle and transverse formulas, and the cube of
each lift in a small test with three dividing a packet count.
It builds the characters here from Weyl orbits and tensor
subtraction. These are controls for the identities in the proofs.
They do not establish generic monodromy by numerical sampling.
The indispensable remaining input for applying §1 to any entry
is **individual alternating containment**. Neither the mod-two
specialization nor the lift argument asserts that a general
ambient branch has just one ramified inverse.
