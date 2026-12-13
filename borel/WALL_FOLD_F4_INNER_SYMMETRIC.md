# Symmetric monodromy on the two internal F4 rays

**Theorem.** For \(\lambda=d\omega_i\), \(i=2,3\) in Bourbaki
type F4 and \(d\ge1\), the geometric group of the Springer–Cayley map
on its actual generic inverse points is symmetric over each of the
ordered Cartan, simultaneous Weyl quotient and Lie algebra bases.
There is no central cover to restore. Together with the
[end proof](WALL_FOLD_F4_END_SYMMETRIC.md) this covers **every**
positive multiple of a fundamental weight of F4.

This is a project deduction from the [trace map](https://arxiv.org/abs/math/0109066)
and [weight formula](https://arxiv.org/abs/1701.01538), the project
[internal determinant theorem](WALL_FOLD_F4_INNER.md), [oddness](WALL_FOLD_F4_PARITY.md),
and the orbital and finite-group arguments used on the ends. The new
point is a uniform calculation of the first-layer inverse on a line or
conic. These two computations have no dependence on \(d\). The
[fundamental cases](F4_FUNDAMENTAL_MONODROMY.md) had separate proofs,
so we take \(d\ge2\).

## 1. First-layer covers

As in the determinant proof work with the unnormalized log gradient
\(F=D\chi_\lambda\). Write \(b=6d\), and
\(k=2\) for \(i=2\) and \(k=1\) for \(i=3\). Separate the radial
variable \(s=t^{-\lambda/b}\) and the weight torus of the inactive
A1 and A2. Then
\[
 \chi_\lambda=s^{-b}(1+sP+\cdots),\quad
 P=(w+w^{-1})B,\quad B=h_k(X,Y,Z),\quad XYZ=1
\]
where \(h_k\) denotes the complete homogeneous symmetric function.
The separated torus covers the F4 torus with degree six. Indeed the
inactive root lattice has index six in that weight lattice. The only
other required original generator is the active root, of radial
grade one, whose inactive projection has order six by the two factors
of \(P\). Thus the kernel couples \(s\) to central angular translations
under which \(P\) transforms by all sixth roots of unity.

Use target \(\epsilon^{-b}(\lambda+\epsilon V)\) with \(V\) angular.
In the positive vertex chart take \(s/\epsilon\) a unit with limit
\(\rho\), and take the angular coordinates units. Also include the
opposite chart via inversion, which negates \(F\) by self-duality.
The leading radial equation is \(\rho^b=1\) or \(-1\), respectively.
The leading angular equation in either case is
\[
                         V=\rho\,DP .
\]
Indeed after inversion both prescribed components change sign, so
this follows just by dividing by the radial value. Simple angular
solutions lift implicitly since the radial equation has nonzero
derivative. Counting the \(\rho\)'s modulo sixth roots gives \(2d\)
distinct copies in the original torus, each with all its angular
solutions retained. There is no other kernel at fixed \(\rho\).

## 2. A line in the angular target

Take the angular target of \(DP\) on a general line
\((a u,u,c u)\) in the logs of \(w,X,Y\). Put \(x=X/Z,\ y=Y/Z\).
In these variables set
\[
 p=h_k(x,y,1),\quad
 g=(2D_x+D_y-k)p,\quad h=(D_x+2D_y-k)p .
\]
Indeed \(B=Z^k p,\ D_XB=Z^k g,\ D_YB=Z^k h\) where \(Z^3=1/(xy)\).
Then the inverse problem on the line is
\[
       h=cg,\qquad
       u^6=R(x,y)=
       \frac{64(pg)^6}{(xy)^{2k}(p^2-a^2g^2)^3}.               \tag{1}
\]
There is exactly one original angular inverse per solution on the
open where \(u\) is finite nonzero and the displayed factors are
nonzero. In fact put \(w+w^{-1}=u/(Z^kg)\) and
\(w-w^{-1}=au/(Z^kp)\). Their squared difference must be four.
Cubing this condition eliminates \(Z\) to give (1). Of the three
choices of \(Z\), exactly one satisfies the squared condition since
\(k\) is prime to three. Then \(w\) is unique. This is also a local
analytic equivalence there, with only unit extractions, preserving
simple ramification. For \(a,u\ne0\), an actual inverse cannot have
\(pg=0\) or any of the other excluded factors zero.

The projective completion of \(h=cg\) is a line or smooth conic. In
homogeneous coordinates \(x,y,z\), with \(p,g\) homogenized to degree
\(k\), the denominator of (1) uses \((xyz)^{2k}\). Numerator and
denominator both have degree \(12k\). The following claims hold
on a nonempty Zariski open of directions.

* The map \(R\) has degree \(m=12k^2\), without common zero of
  its two homogeneous sections. It has \(2k^2\) zeros of order
  six, \(3k\) poles of order \(2k\), and \(2k^2\) poles of order
  three, all distinct.
* There are \(4k^2+3k-2\) other critical points. Each is simple.
  Their values are distinct, finite and nonzero, with nonzero sum.
  In particular no scalar except one permutes them.

Here are reproducible exact instructions. Test \(a=7,c=3\) over
the rationals. For \(k=1\) parametrize by \(x=t\), solving for \(y\).
For \(k=2\) intersect with \(y=1+t(x-1)\), removing the known
point \((1,1)\). The verification of degree 48 in this parametrization
itself ensures a nondegenerate conic, since mapping to a single line
component could give degree at most 24. Explicitly the rational inverse
\(t=(y-1)/(x-1)\) holds off the base point and the image is nonconstant.
Write \(R=U/V\) in lowest terms. The pairs of degrees are
\((12,10),(42,48)\), respectively, giving the maximum possible
degree in both cases. Compute
\[
 D=U'V-UV',\qquad C=D/\gcd(D,UV).
\]
In the two cases \(C\) has degrees 5 and 20. It is coprime to \(UV\).
The characteristic polynomial of multiplication by \(U/V\) in
\(\mathbb Q[t]/(C)\) has the same degree, is squarefree, and has
nonzero constant and next-to-leading coefficients. These are the
tests in [the exact checker](tools/check_wall_fold_f4_inner.py).
A repeated source or repeated value would give a repeated eigenvalue.
The displayed degrees already exhaust Riemann–Hurwitz. Indeed the
number of distinct zeros and poles is at most \(4k^2+3k\) by the
degrees of their underlying factors, allowing at most \(4k^2+3k-2\)
ramification away from them. Equality forces all the asserted
distinctness, including at infinity. This also supplies the
multiplicities claimed above. Degree, distinctness and nonzero
coefficient tests persist on a Zariski open, as required.

The monodromy of \(R\) is symmetric. The conjugates of the swaps at
its finite nonzero critical values generate transitively. Otherwise
their orbits give a nontrivial connected intermediate cover branched
at most over zero and infinity. Such a cover is a power map, which
would force all orders at zeros and poles divisible by a common
integer greater than one. The orders \(6,2k,3\) preclude this.
Transitivity of the swaps proves symmetry. After the base change by
\(u^6\) this remains true, since the subgroup is normal and still
contains a transposition.

For all copies in §1 choose the same general direction, so the
variable on the line for the \(\rho\)-copy differs by division by
\(\rho\). We need a critical value unique to one copy. Distinct
scalings of a finite set can overlap despite having no stabilizer.
Here the distinction needed is for **general directions**. We give
the stronger test that no two of the nonzero finite critical values
of \(R\) have root-of-unity ratio generically. In the checker, use
multiplication in the same rational algebra at \(a=7,c=3\) and
its characteristic polynomial \(f\). The polynomial of ratios of
**distinct** roots is, up to a scalar,
\[
      \operatorname{Res}_z(f(z),f(Tz))/(T-1)^{\deg f}.
\]
It has no cyclotomic factor, tested as explained below. For any
fixed finite set of scalars this excludes all the corresponding
coincidences on a nonempty open. Apply this to the \(2d\) distinct
scalars \(\rho^6\), including their ratios. Therefore loops about
the finite nonzero simple branch values of each copy act on no
other copy. The induced simultaneous action on these selected sets
is the full product \(S_m^{2d}\), by conjugating individual swaps
and using the surjections to each symmetric group.

For precision on the cyclotomic test, let \(N=2(\deg f)(\deg f-1)\).
A ratio which is a primitive root of order \(l\) has
\(\varphi(l)\le N/2\), since it is a root of the rational ratio
polynomial of that degree. For any prime power \(q\) exactly dividing
\(l\), \(q/2\le\varphi(q)\le\varphi(l)\). Thus \(l\) divides the
least common multiple \(M\) of \(1,\ldots,N\). Reduce modulo
1,000,003 at which the monic \(f\) has integral coefficients, is
squarefree and has unit constant. Form the displayed ratio polynomial
there. Its gcd with \(T^M-1\) is one in each case, computed by modular
powering. This suffices over the rationals as the leading coefficient
is a unit. Testing the sum alone would have left the possibility of
partial overlap.

## 3. From selected pairs to double transitivity

The same compact lifting and residue argument as in
[§3 on the ends](WALL_FOLD_F4_END_SYMMETRIC.md) applies. We explain
the points needed here.

* A finite set of generating paths on the line avoids the finite
  branch values and all excluded factors, by (1) and the absence of
  base points there. Its selected solutions stay in the torus and are
  simple. Thus they persist for small nonzero \(\epsilon\), including
  their permutations. One may perturb the paths slightly off the
  other exceptional loci of the actual target. This yields independent
  symmetric actions on these disjoint sets by an actual subgroup
  preserving the sets. No condition on its remaining letters follows.
* The [orbital log argument](DOUBLE_TRANSITIVITY_THEOREM.md) makes the
  column of inverse pullbacks of an invariant top log form an
  eigenvector of every ordered orbital matrix with constant eigenvalue.
  Indeed the invariant space is one-dimensional, and the proper faces
  are reduced by the complete strings on edges. Take the residue at
  \(\epsilon=0\), keeping three free angular parameters by varying the
  line direction as well as \(u\). The scaled target parametrization
  is dominant. As in §3 on the ends, higher-growth sheets and sheets
  exposing an equal-growth positive-dimensional face give zero residue.
  At equal growth on a vertex it must be \(\pm\lambda\). Invert if
  needed and make the valuation dominant by inactive symmetry. Active
  cost at most one is forced, with equality precisely in the selected
  chart. At cost strictly below one the cheapest first-layer terms
  must have vanishing projected gradient. Their deficits omit an
  inactive simple coordinate of positive cost, since the first active
  lowering alone is cheapest. Thus the log gradient of the sum of
  deficit monomials vanishes outright (the omitted coordinate of
  \(\lambda\) is positive). The sum is homogeneous in the active
  variable. Its angular part is a face of \(P\), hence reduced. Indeed
  \(w+w^{-1}\) is squarefree and \(h_k\) on the ratio torus has
  squarefree faces, by the line or smooth conic for the whole
  polynomial and geometric sums on edges. The cover restoring angular
  weights is étale, and the two arms have independent variables.
  Vanishing therefore costs at least two dimensions before taking the
  valuation-scaling quotient. This gives zero residue here too.
* In the selected charts the residues are nonzero constant multiples
  (fixed within each copy) of the inverse angular volume forms. At a
  simple line collision the two inverse forms have opposite leading
  coefficients. Indeed varying the general line direction in (1)
  continues the simple critical point analytically and gives the local
  fold with that transverse line. Choose the base point near such a
  collision. The two entries differ. The continued labels may be taken
  in a common splitting field with one choice of extension of the
  valuation, by [the E argument](WALL_DET_END_ALTERNATING.md), §3.
  Permute the residue eigenvector by the actual subgroup transposition
  on this selected pair. All nonselected entries are zero, so the
  difference isolates this pair even if other letters are permuted.

Thus an elementary pair difference is a simultaneous eigenvector
of every orbital matrix, including its transpose. The corresponding
orthogonal rank-one projector commutes with every such matrix.
Consequently the pair transposition preserves all orbitals. By
[primitivity](WALL_FOLD_F4_INNER.md) its conjugate graph is connected,
so all permutations preserve them. This proves double transitivity.

## 4. Excluding the other doubly transitive groups

Use the [classification and dimension comparison](REGULAR_ALTERNATING_THEOREM.md).
Here there are \(2d\) independent sets of size \(m=12,48\), so
\(T=2d(m-1)\ge22d\). The isolated actions are excluded already by
divisibility by \(11^4\). The rank-one cases with solvable point
stabilizers are excluded by fixing a point in a selected set. The
remaining alternatives to alternating containment require degree
at least \(7\cdot 2^{T-5}\).

The simple-coordinate box gives degree at most
\[
             24\,(6\cdot12\cdot16\cdot8)\, d^4 ,
\]
by the normalized volume bound. Indeed \(\omega_2,\omega_3\) have
coordinates \((3,6,8,4),(2,4,6,3)\), respectively. This upper bound
is smaller already at \(d=2\) and grows much more slowly thereafter.
This proves alternating containment. [Oddness](WALL_FOLD_F4_PARITY.md)
finishes the proof, and the regular semisimple marking comparison
transfers the result to both other bases.

This argument determines the full individual permutation groups.
Neither uniqueness of a critical point in the actual generic branch
fiber nor simultaneous independence for different highest weights
is required or asserted.
