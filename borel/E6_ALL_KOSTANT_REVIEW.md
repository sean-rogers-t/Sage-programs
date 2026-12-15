# Review of the E6 invariant-line argument and a larger genus range

Use the notation and hypotheses of
[the coordinate-line theorem](E6_ALL_KOSTANT.md).
In particular the maps are the trace-normalized irreducible maps
for distinct nonzero dominant integral weights of simply connected
E6 in characteristic zero. Packets are taken on the character
lattice \(Q+\mathbb Z\lambda\), all their lifts on \(P\), with
one common Weyl marking. The highest invariant \(s=p_{12}\)
varies with the other homogeneous basic invariants fixed generally.

**Review result.** The proof of the group and the packet-genus
comparison passes the checks below. One can increase the numerical
bounds on the highest line. Every nonempty product of distinct
packet signs has at least **172** finite ramification values away
from marking and total ramification. Every one-packet field
has genus at least **87**. Consequently every intermediate
field of genus **less than 85** lies in the marking and total
field. These are sufficient bounds.

## 1. Horizontal sign divisors

For the projection onto a root wall used in §2 of the
coordinate-line theorem the degree after clearing the
Jacobian is \(37-d<36\) for a moving degree-\(d\) invariant.
Consequently the anti-equivariant polynomial field cannot
vanish identically on one wall, since transitivity would put all
36 mirrors in its common zero divisor. On the highest-root
wall the scalar coefficient has the 25 mandatory distinct
linear divisors of [the earlier audit](INVARIANT_LINE_AUDIT.md),
§2. This leaves at most ten further linear factors.
The two positive supports \(13,15\) project to the six
sum-zero coordinates with multiplicities \(1,1,4\) and
\(1,3,2\), in decreasing order. Their permutations give
respectively 30 and 60 distinct lines, since in both cases
the ordered multiplicities are asymmetric. Neither pattern
is a root or centered triple. This proves the obstruction
even for a normal with trivial class modulo the root lattice.
For the mirror product squared one uses the separate
discriminant argument in the coordinate-line theorem.

The first two rows of the sign table there still supply
at least 180 and 450 simple intersections on the highest
line. The stabilizers of their normals have types \(A_4\)
and \(A_3+A_1\), so the rational Coxeter-plane test in
[the marking proof](WEYL_LINE_GENUS.md), §4, excludes
vanishing of every factor at a primitive twelfth eigenvector.
That test for the annihilator uses rationality alone.
The third row contributes at least \(96a\ge192\).
The adjoint needs the extra count below.

The horizontal equations of the distinguished invariant
primes have distinct simple roots on a general line by
separability and pairwise resultants over the field of the
other coordinates. The ramification vectors need only form
a triangular matrix over \(\mathbb F_2\). A nonempty sign
product is odd at every general intersection of the branch
selected by its first constituent. The ordered nonconical
meridians remain unmarked meridians with no Weyl or total
part, since the marking is locally étale there and totals
are supported on hyperplanes. Thus one can use their normal
closure and the packet commutators without an assumption
of a single transposition. The possible disappearance of
one column in moving degrees 2 or 6 is governed by the
earlier audit as stated in the coordinate-line theorem.

## 2. Twelve adjoint graphs on each mirror

For the adjoint, the 50 distinct graphs at a minuscule
hyperplane in the [corner calculation](EXCEPTIONAL_DEGENERATION_WORK.md)
contribute \(\Delta_{27}^{100}\) to the top homogeneous
branch term. Indeed their 50 nonzero leading constants are
pairwise different in the same normal coordinate. Restricting
the homogenized equation to inverse radius zero gives the
sum of their orders by divisibility by the 50 graph equations.
This contributes degree 100 in \(s\).

We now give **twelve** distinct graphs over the root mirror
in place of one. Use the \(A_5+A_1\) model
\[
       \{(c;\delta):\ \sum_{i=1}^6 c_i=0\},\qquad
       \|(c;\delta)\|^2=\sum c_i^2+\delta^2/2 ,
       \qquad \alpha=(0;2).
\]
The other roots are \(e_j-e_i\) and
\((\sum_{j\in I}\bar e_j;\pm1)\) for triples \(I\),
where \(\bar e_j\) are the centered letters. Use homogeneous
target coordinates \((c;\delta)/\tau\), fixing an affine
chart of general \(c\) on the mirror.

For each \(i\) expose the simplex of five roots \(e_j-e_i\),
\(j\ne i\), by \((-2\bar e_i;0)\). Take a lowering letter
\(x\), five letters \(t_j\) of product one on that simplex,
and \(z\) for \(\alpha/2\), allowing a finite monomial
cover. The five monomials are \(x^{-2}t_j\). The triples
avoiding \(i\) give the next layer, since
\[
  \sum_{j\in I}\bar e_j
   =\sum_{j\in I}(e_j-e_i)-\tfrac12\sum_{j\ne i}(e_j-e_i) .
\]
Thus the adjoint character begins as
\[
       x^{-2}\{H+xK(z+z^{-1})+O(x^2)\},
                 \qquad H=e_1(t),\quad K=e_3(t).
\]
This is the simple critical graph at \(z=\sqrt{-1}+O(x)\)
of [the angular proof](E6_ALL_SIGN_ORBITS_REVIEW.md), §3.
The radial component \(Y=-D_x\chi/2\) equals \(-c_i/\tau\)
and \(w=D_z\chi/Y=\delta/(-c_i)\). The limiting projective
letters are \(G_j=t_j/H=c_j/(-c_i)\). The derivative of
this angular map is invertible since normalization by the
sum is a projective chart. Substitution into formula (3)
of that proof gives
\[
             \tau=-\frac{\delta^2}{4}
                 \frac{\prod_{j\ne i}c_j}
                      {e_3(c_{\hat i})^2}+O(\delta^3).
\]
Torus inversion negates the adjoint gradient, giving the
opposite simplex and the opposite coefficient.
These twelve rational functions are pairwise different.
For distinct \(i,k\), along \(c_k=0\) the \(i\)-th vanishes
and the \(k\)-th is a unit at a general point. The denominators
are generically nonzero there since \(e_3\) is nonzero even
on four letters summing to zero. Opposite signs differ since
the functions are nonzero.

All graphs lie on the same irreducible adjoint branch by the
[adjoint theorem](E6_ARITHMETIC_MONODROMY.md). They therefore
supply multiplicity at least 24 on the mirror, and Weyl
symmetry gives the twelfth power of the reflection discriminant.
This adds \(12\cdot6=72\) in \(s\) to the minuscule contribution.
The two invariant factors are relatively prime. Weighted
homogeneity prevents cancellation by lower ordinary terms
in passing to the degree in the highest basic variable.

## 3. Why the residue degrees add

In the scaling of §4 of the coordinate-line theorem work
over the algebraic closure \(K\) of the Laurent field with
algebraically closed residue field, in characteristic zero.
For the extension of the Gauss valuation to the Galois
cover let \(D\) denote the decomposition group. The
following details also apply to other scaled path families.

1. In a finite extension the value group stays \(\mathbb Q\)
   since it has finite index over a divisible ordered group.
   If a nonidentity element of inertia existed, choose a
   nontrivial eigenvalue for its action on the splitting
   field over its own fixed field. Such an eigenvalue exists
   because finite order implies diagonalizability and the
   constants contain all roots of unity. Scale the eigenvector
   by a constant to make it a unit. Its nonzero residue is
   multiplied by a nontrivial root of unity, impossible.
   Thus \(D\) acts faithfully on the residue field. Its degree
   there is at least \(|D|\) and at most \(|D|\) by summing
   the valuation inequality over the conjugate valuations.
   In particular the residue extension is Galois.
2. For a subgroup \(J\), an invariant residue under \(D\cap J\)
   lifts into the \(J\)-fixed field. Lift first with residue
   zero at the other valuations in the \(J\)-orbit by weak
   approximation, then sum over \(J\) and divide by
   \(|D\cap J|\). The reverse inclusion follows from
   invariance of a lift. Applying this also to every conjugate
   yields the residue degrees \(N=[D:D\cap J]\) on the
   respective packet orbits. Different \(D\)-orbits give
   different valuations on the packet field, by transitivity
   of extensions of one valuation in a Galois extension.
3. The marking already has full degree in residue by the
   homogeneous scaling, so \(D\) projects onto \(W\).
   A subgroup fixing a packet fixes its oriented order vector
   in this residue action. Such a vector cannot be zero,
   since otherwise the target gradient would be bounded.
   Therefore the residue contains the marking subfield for
   that vector. For a packet orbit of size \(N\), if that
   marking curve has degree \(b_v\) and genus \(g_v\), the
   residue genus is at least \(1+N(g_v-1)/b_v\).
4. For simultaneous use of the residues over a finite Laurent
   extension, descend the curve, one finite generating set
   for each residue field lifted to units, and elements
   distinguishing the valuation rings pairwise. These involve
   only finitely many algebraic constants. The restricted
   valuations still have the same residues and remain distinct
   after the further finite extension used for semistable
   reduction. Resolve the map to the parameter line on a
   regular model. The centers are generic points of distinct
   components since the residue of the line parameter is
   transcendental. The extra blowups introduce only rational
   components. The original semistable special fiber has
   arithmetic genus equal to the sum of its normalization
   genera plus the first Betti number of the dual graph,
   proving the required additive inequality.

In the marking genus formula, minuscule vectors give ratio
\((g_v-1)/b_v=1/9\), and roots give \(1/3\). Every other
nonzero vector has at most 30 perpendicular roots and
Coxeter cycles of length at least three, so the formula
bounds its ratio below by
\((2-30/24-1/3)/2=5/24\). Here the use of **oriented**
vectors is necessary. In particular the packet genus is
at least \(p/9\) plus one for each decomposition orbit,
with an additional \(2/9\) for every packet with root
order direction.

## 4. A larger packet bound

Let \(a_i=(\lambda,\omega_i)\), using roots of squared
length two and labels \(d_i\) at nodes \(i\). The fundamental
normal at 2 is a root and primitive in either possible
cocharacter lattice. If \(\lambda\) is off the adjoint ray,
the retained \(A_5\) at that facet is active. For each
regular inverse of its projective face gradient at a general
direction we obtain at least \(a_2\) packets per oriented
root, by solving the primitive radial equation and lifting.
The projective face gradient is the angular log derivative
of the retained character, up to a fixed affine change.
Using simple-root letters on the retained Levi gives a
lower bound on the angular count, since changing to the
full angular lattice can only give further lifts.

For \(a_2\ge4\) the 72 root directions alone contribute
at least \(72a_2/3\ge96\) to the genus. For \(a_2=3\)
the weights \(3\omega_1,3\omega_6\) have the large packet
counts of the [volume theorem](E6_FULL_VOLUME.md). Otherwise
both long-end facets exist too. Their total primitive height
is at least
\[
      a_1+a_6=2d_1+2d_2+3d_3+4d_4+3d_5+2d_6\ \ge4 .
\]
Indeed \(a_2=d_1+2d_2+2d_3+3d_4+2d_5+d_6=3\).
These add at least \(27\cdot4/9=12\). The three distinct
oriented direction orbits contribute three further units
in §3, giving \(72+12+3=87\).

If \(a_2=2\) off the adjoint ray, the \(A_5\) angular
map already has at least two regular inverses generically.

* At \(2\omega_1\) or its dual one obtains \(h_2\), up to
  reversing letters. The map with projective coordinates
  \(x_i\partial_i h_2\) on \(\mathbb P^5\) has no base point, as one sees by
  restricting to the nonzero coordinates and using Euler and
  smoothness of \(h_2=0\) there. Thus it is finite of
  degree \(2^5\) by the ample pullback. Its general fiber
  lies on the torus and is reduced.
* At \(\omega_3,\omega_5\) use \(e_2\), up to inversion of
  all six letters. The two tuples
  \((1,1,1,1,1,1)\), \((-3,-3,1,1,1,1)\) give the common
  normalized moment \(G_i=x_i(\sum x_j-x_i)/e_2=1/3\).
  At the first point covariance is invertible modulo
  simultaneous scaling. At the second, on each equal-letter
  block the zero-sum variations have nonzero multiplier
  since \(\sum x_j-2x_i\ne0\). The remaining relative block
  direction is detected by the difference of the two moments,
  proportional at \((t,t,1,1,1,1)\) to \((t-1)(t+3)\)
  divided by \(e_2\), with simple zero at \(t=-3\).
* At \(\omega_1+\omega_6\) the \(A_5\) character is
  \((\sum x_i)(\sum x_i^{-1})-1\). At all plus signs and
  at exactly one minus sign the log gradient vanishes,
  and the character is nonzero. The character log-coordinate
  Hessian there is \(2((\sum x_i)\operatorname{diag}x-xx^t)\)
  of rank five. Both points are regular for the normalized
  map in projective letters.

Thus \(a_2=2\) in these cases again gives at least 288
packets of root direction and genus at least 96.
The two \(a_2=1\) cases have \(p=1080\).

**The adjoint ray.** The first two multiples have packet
degrees 918 and 179712. For \(d\omega_2\) with \(d\ge3\),
use a long-end facet, say deleting 6, of height \(d\) on
the effective root lattice. We give a lower bound of
\(d^2\) for the angular count. In the retained \(D_5\)
keep the chain \(2,4\) with lowering letters \(x,y\).
Give nodes 3 and 5 letters \(\epsilon b,\epsilon c\),
and node 1 letter \(z\). Up to a monomial, the character
is
\[
  H(x,y)+\epsilon\big(b(1+z)P(x,y)+cQ(x,y)\big)
         +O(\epsilon^2),\qquad H=h_d(1,x,xy).
\]
Both coefficients \(P,Q\) are nonzero by lowering along
the chains \(2,4,3\) and \(2,4,5\). With one use of 3,
the pairing at 1 without lowering there is one, so by
reflection the coefficients at powers zero and one in
\(z\) agree and no others occur. Without a use of 3
there is no lowering at 1.

The projective map of \(h_d\) on \(\mathbb P^2\) by log
partials is base-point-free by the same test on all coordinate
subsets, using the smoothness proof in the volume theorem.
It has degree \(d^2\). Choose a generic first two angular
outputs so these inverses are regular and avoid the zeros
of \(H,P,Q\). The three remaining angular outputs, in
the order \(b,c,z\), divided by \(\epsilon\) tend to
\[
                \left(\frac{b(1+z)P}{H},\
                       \frac{cQ}{H},\ \frac{bzP}{H}\right).
\]
At \(b=H/P,\ c=H/Q,\ z=1\) this gives \((2,1,1)\)
with invertible derivative in these letters. The triangular
system lifts all \(d^2\) solutions at the same nearby
target. The two long-end direction orbits therefore supply
at least \(54d^3\) packets, sufficient by §3.
This proves the uniform packet estimate.

## 5. Coset comparison and cutoff

For an independent alternating group with its sum-zero
shifts missing from the subgroup, the
[coset comparison](E6_ALL_COSET_REVIEW.md), §§5–6, is
unchanged by a direct Weyl factor. Indeed the auxiliary
conjugations there can be supported on the tested packet
coordinate, with Weyl value one. If \(g\) is its packet
genus and \(n,g_H\) are the coset degree and genus, the
index inequality gives
\[
       g_H-1\ \ge\ \frac np
          \left(g-1-\frac{g-1+p}{p-1}\right).
\]
For \(n\ge2p\) this exceeds \(g-1\) since
\((g-1)(p-3)>2p\). The index dichotomy leaves exactly the
full packet point stabilizer otherwise. Hence the minimizing
statement of the coordinate-line theorem also passes this
check.

If all these independent groups are present but the pure
packet sign group is not, there is a nonzero sign character
annihilating its intersection with the subgroup. At the
172 distinct finite values of §§1–2 its inertia is a
central pure sign of order two outside the subgroup.
It has no fixed coset. Thus
\[
                2g_H-2\ge (172/2-2)n\ge168,
                      \qquad g_H\ge85.
\]
Consequently every intermediate field of genus below 85
lies in the marking and total field. The classification
through genus four then follows from the direct-product
case of [the second marking theorem](WEYL_SECOND_GENUS.md),
§5. In particular the cutoff here does not force absence
of a rational cubic. It leaves the same minuscule Kummer
test and the same arithmetic constant twist as in the
coordinate-line theorem. No optimality claim is made.
