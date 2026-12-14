# Detecting even escape orders on E7 double covers

## 1. Statements

Let \(F:T\to V\) be a faithful irreducible Springer–Cayley
torus map in type E7, in the notation of the
[isogeny theorem](E7_ALL_ISOGENIES.md). For a primitive
\(r\in N=Q^\vee\), let \(E_F(r)\) be the order sum above
\(r^\perp\) in the **positive orientation only**, with
residue degrees as in [the boundary theorem](BOUNDARY_EULER_ROTATIONS.md).
Inversion combined with the central translation interchanges
orientations, so \(E_F(r)=E_F(-r)\). The question is whether
this integer can contribute to the geometric translation total
on full double covers.

I get the following deductions. They use the ordered transfer of
totals, without any arithmetic assumption.

1. For every primitive \(r\), formula (2) below reads \(E_F(r)\)
   modulo two from the leading products at a generic pole.
   There is also a necessary congruence on every term which
   could contribute oddly.
2. For a reflection perpendicular to \(r\), under the simple
   mod-two condition in §3 the parity passes to the fixed
   torus. This gives a second method independent of leading
   products.
3. Move \(r\) to the dominant chamber and let \(J\) be the
   nodes on which its Dynkin labels vanish. Then \(E_F(r)\)
   is **even** in each of the following families.
   * \(J\) contains \(2,5,7\). This includes every noncentral
     fundamental ray, meaning the primitive normals to the
     rays of \(\omega_1^\vee,\omega_3^\vee,\omega_4^\vee,
     \omega_6^\vee\) in the chosen chamber.
   * \(J\) consists of isolated nodes, allowing the empty set.
   * \(J\) consists of a single A2 component and possibly
     isolated nodes, provided that \(r\) is not congruent
     modulo \(2N\) to the coroot of any such isolated node.
     The A2 assertion uses the full highest-weight character
     in §5, including the lower layers of the Weyl numerator.

In particular the geometric translation totals vanish on the
double cover of the E7 minuscule map. Indeed for this last
statement the [minuscule face proof](EXCEPTIONAL_DEGREES.md)
shows that only the six-cross-polytope facets can have a
singular top character, and their normals are roots. A
necessary condition for escape is proved in §4.

These are partial restrictions on the possible bits, and no
claim that the displayed cases exhaust them is intended.

## 2. Reading parity at infinity

Use the leading products \(P_v(y)\) of §2 of the
[constant calculation](E7_ALL_ISOGENIES_SIGN.md) for **one**
entry and the generic pole \(h=y/s\). Here \(v\ne0\) runs
over all rational \(s\)-order vectors. At a hyperplane
\(L=r^\perp\) write
\[
                  \operatorname{ord}_L(P_v)=e_{v,L}r .
                  \tag{1}
\]
The homogeneous support and this normal direction follow
from the coefficient of \(s^{-1}\) in the differential
of the potential, as in §3 there. The following conclusions
use no assumption on the total space \(B\).
\[
                      E_F(r)\equiv\sum_{v>0}|e_{v,L}|\pmod2 .
                      \tag{2}
\]
Choose either orientation \(v>0\) for each opposite pair.
The absolute values are independent of that choice.

Indeed choose a weight \(m\in P\) pairing oddly with \(r\),
and nontrivially with every occurring \(v\). Such a choice
is possible since \(r\) is primitive and the order set is finite.
Use the norm on packets
\[
             R_m(h)=\prod_{\{t,z/t\}}
                     (t^m+2z'^m+z^m t^{-m}),\qquad (z')^2=z .
\]
The square-root character is the translation total evaluated
by \(m\), by §4 of the isogeny theorem. At any affine divisor
its order parity therefore vanishes except at homogeneous
hyperplanes, and at \(L\) it is \(E_F(r)\bmod2\).
Equivalently \(R_m\) is, over \(\mathbb C\), a rational
square times a product of homogeneous linear forms with
the prescribed parity. Taking the leading coefficient in
\(s\) after \(h=y/s\) preserves all these order parities,
since the leading coefficient of a square is a square and
each homogeneous form is just rescaled. On the other hand
each factor has leading term the leading \(t^m\) of the
member with \(\langle m,v\rangle<0\). Thus the coefficient
is \(\prod_{\langle m,v\rangle<0}P_v^m\), proving (2).

In particular \(E_F(\theta^\vee)\) is even for the highest
root \(\theta\). In the constant calculation, equations
(12) and (13) apply without the prior square-class assumption.
The noncollinear orbits contribute multiples of four to
the absolute sum. Every collinear exponent is even by the
homogeneity identity paired with \(\theta\) and the half-turn
multiplicity on the root ray.

### A necessary condition at an individual order vector

Write \(v=(a/d)u\) with \(u\in N\) primitive and \(a,d>0\)
coprime. Let \(b=2\omega_7^\vee\bmod 2N\).
The half-turn \(t(s)\mapsto zt(-s)\) acts on the leading
multiset by the translation
\(c=z\,u(\exp(\pi i a/d))\).
Its square generates the radial \(d\)-torsion. Its order is
\(2d\) unless \(u\equiv b\bmod2N\) and \(a,d\) are both odd,
in which case its order is \(d\).

For order \(2d\) take the product over \(c\)-orbits in the
quotient \(T/\langle c\rangle\) with multiplicities. This is a
rational point. Its image under \([x]\mapsto x^{2d}\) differs
from \(P_v\) by a constant torsion point, since one orbit
contributes \(\prod_{j=0}^{2d-1} c^j x=c^d x^{2d}\) to \(P_v\).
Thus the orders of the two products agree. The enlarged
cocharacter lattice is generated by
\(N\) and \((a u+2d\omega_7^\vee)/(2d)\), by lifting the
kernel generator to the exponential lattice. Thus
\[
       e_{v,L}r\in2dN+\mathbb Z(a u+2d\omega_7^\vee).
                    \tag{3}
\]
In particular, for odd \(e_{v,L}\) one must have
\(r\equiv a u+d b\bmod2N\). For the exception of order \(d\),
the same proof gives \(e_{v,L}r\in dN+\mathbb Zu\).
That latter condition need give no restriction modulo two.

There is also a stabilizer constraint. If (2) is odd, some
odd term belongs to an odd-sized orbit of \(W_r\) on opposite
order pairs. An element of \(W_r\) taking \(v\) to \(-v\)
would force \(e_{v,L}=0\), since \(r\) is fixed and the
opposite order has opposite exponent. Therefore the orbit
of such a term in the actual set of vectors has odd size too.
Its stabilizer contains a Sylow 2-subgroup of \(W_r\).
This condition and (3) must hold for the **same** order.

## 3. Parity under a perpendicular reflection

Here is a separate argument valid for a wider class of maps.
Take a complex torus with cocharacter lattice \(N\) of rank
\(n\ge3\). Give its real cocharacter space a positive definite
form and extend it complex linearly. Suppose
\[
        d\Phi=(F,d\log t),\qquad
        \Phi(1/t)=\Phi(t),\qquad \Phi(zt)=-\Phi(t)
\]
for a Laurent polynomial with dominant \(F\) and nonidentity
\(z\in T[2]\). Thus the effective involution \(j(t)=z/t\)
preserves the map. Let \(s\) be an orthogonal lattice reflection
preserving \(\Phi\) and fixing \(z\). Let \(\gamma\) be the
primitive cocharacter on the reversed line. Write
\(H=\gamma^\perp\), \(N_0=N\cap H\). Given primitive
\(r\in N_0\) suppose
\[
                          r\not\equiv\gamma\bmod 2N .             \tag{4}
\]
The order sums use the given form to identify normals and
targets.

**Reflection transfer.** On each component \(X\) of \(T^s\)
the restriction \(F_X\) takes values in \(H\). Retain just the
components on which \(F_X\) is dominant onto \(H\). Then
\[
                      E_F(r)\equiv\sum_X E_{F_X}(r)\pmod2 .       \tag{5}
\]
If \(z\) interchanges two components, their contributions
agree and cancel. When it preserves a component, the same
argument can be iterated there if the hypotheses continue
to hold.

To see the precise torus structure, \(s(n)=n-\xi(n)\gamma\)
with \(\xi\in N^*\) and \(\xi(\gamma)=2\), so
\(T^s=\ker(t^\xi)\) has one or two components, each a translate
of \(T_0\) with lattice \(N_0\). The translate may be chosen
of order dividing two. In such coordinates inversion is
ordinary inversion. The trace differential on \(X\) is
the differential of the restricted potential for the
restricted form. A dominant restriction has generically
finite separable fibers.

### Projecting to the angular torus

Let \(\bar T=T/\gamma(\mathbb C^\times)\) and
\(\bar N=N/\mathbb Z\gamma\). Projection takes the double-cover
translations to \(\bar N/2\bar N\), and the class of \(r\)
is nonzero there by (4). Consider the generic target
\[
                         h=h_0+x\gamma,\qquad h_0\in H
\]
with independent tangential parameters and transverse
Puiseux variable \(x\). Act on coefficients over
\(\mathbb C(H)\) while fixing all fractional powers of \(x\).

First compute the resulting total from the base. The ordered
translation character of the full double power has residues
\(E_F(u)u\) at the hyperplanes \(u^\perp\) for primitive
\(u\), and zero otherwise. This uses only the paired
meridian argument in the
[transfer rule](UNIFORM_MONODROMY_TRANSFER.md). An inversion
return on a packet cycle is impossible over a general
divisor, since it would negate a nonzero order vector or
fix one of finitely many torus points. The same argument
works in rank two. After applying each binary linear
functional this gives a square class represented by a
product of linear forms on affine space. Hence the tangential
character on coefficients is given by their restrictions to
\(H\), omitting the transverse form itself since \(x^{1/2}\)
is fixed. The forms restricting to a given wall in \(H\)
are grouped together.

Among those restricting to \(H\cap r^\perp\), forms exchanged
by \(s\) contribute equal orders and equal projected normals,
so cancel. A stable nontransverse form with this restriction
has normal on the line of \(r\). Thus the projected residue
there is \(E_F(r)\bar r\), where \(\bar r\) denotes the image
in \(\bar N/2\bar N\).

### Calculating the same total from the inverse points

All effective and lifted points have angular limits, since
the log residue identity forces any nonzero transverse order
to be along \(\gamma\). On the angular torus the projected
translation of a lifted representative is read by comparing
its limiting square root with the chosen one on its target
packet, using \(\bar z'/\bar x\) when the effective member
changes to the mate. The choices of angular square roots can
be made arbitrarily for each representative since
\(T[2]\to\bar T[2]\) is onto. The following argument retains
multiplicity even when many angular limits agree.

* For the escaping packets choose the member with positive
  \(\gamma\)-order. This choice is preserved by coefficient
  automorphisms, so the projected total is the character of
  a square root of the product of the angular limits of these
  members. But \(t(x)\mapsto j(s\,t(-x))\) preserves the set
  with positive order, and pairs the angular multiset by
  \(a\mapsto\bar z/a\). Its product is constant, since each
  pair contributes \(\bar z\) and each fixed value satisfies
  \(a^2=\bar z\). Hence the projected total from these
  packets is zero.
* Finite limits \(t_0\) off \(T^s\) occur in reflection pairs,
  with equal multiplicities by \(t(x)\mapsto s\,t(-x)\).
  A limit with \(s t_0=j t_0\) is impossible generically.
  The locus has dimension at most one because the linear
  map \(1+s\) has kernel of dimension one. It cannot dominate
  \(H\), of dimension at least two. A fixed point of \(j\)
  is likewise impossible. Orient each reflected pair of
  limiting packets using \(t_0,s t_0\), and give them the
  same angular square root. Coefficient automorphisms commute
  with both operations. On the reflected pair the choice of
  member therefore changes in the same way and the two
  projected translations are equal. All such contributions
  cancel, including each common multiplicity.
* The remaining finite limits lie on the \(X\) in (5).
  Over generic \(h_0\) each is a simple point of its restricted
  inverse problem. Its transverse multiplicity in the original
  problem is odd. Indeed use local logarithms about the
  reflection-fixed point and solve the tangential output
  equations using the invertible tangential derivative. The
  solved coordinates are even in the normal variable by
  reflection symmetry, and the remaining normal output is odd.
  It is not identically zero over the generic tangential
  parameters. Otherwise the full morphism would have positive
  dimensional fibers over a dense subset of the divisor \(H\),
  impossible by the dimension theorem for its proper closed
  preimage under a dominant map between irreducible varieties
  of equal dimension. Its order is thus finite and odd. The
  transverse inverse has exactly this many Puiseux sheets
  with the given limit. Choosing their angular square roots
  alike, the odd multiplicity leaves one copy of the
  projected translation contribution per limiting packet.

For the last group take the union of restricted inverse
problems, retaining both components if they are paired by \(j\).
The remaining projected character is the double-cover
character on these restricted packets mapped to the angular
torus. More explicitly, at a transverse meridian in \(H\)
a cycle closes on one effective member by the same
order-vector and finite fixed-point argument, since
\(\dim H\ge2\). Its lifted angular translation is the projected
winding of that member. Opposite members have opposite orders.
Thus at \(H\cap r^\perp\) the projected residue is
\(\sum_X E_{F_X}(r)\bar r\). The vector \(r\) is still primitive
in \(N_0\). Comparison with the earlier residue proves (5).

If \(z\) interchanges components, translation by \(z\) takes
the output to its negative and keeps character orders,
identifying the two counts. This proves the cancellation
assertion and finishes the transfer proof.

## 4. Two E7 consequences of the transfer

In type E7 we use the invariant form, with roots of squared
length two. The inverse character formula provides precisely
the hypotheses of §3. A reflection in a root perpendicular
to \(r\) is available whenever (4) holds. After restricting
to a fixed component, any further perpendicular reflection
in a root orthogonal to the preceding ones preserves each
current component. To check the last assertion explicitly,
on the current subgroup such a reflection changes a point
by an element in its coroot torus, which belongs to the
identity component of that subgroup. Its coroot remains
primitive. Before each transfer choose the translating point
in the component to be fixed by the next reflection. Indeed,
multiplication by a suitable element of the next coroot torus
makes its root letter one while leaving all earlier letters
unchanged. Each component of the resulting simultaneous fixed
subgroup contains a point of order dividing two. Its defining
roots are mutually orthogonal, so the saturation of their span
in \(P\) has quotient of exponent at most two, by pairing a
weight in the span with each root. Equivalently in Smith
coordinates each constrained letter is either one or a sign.
With this translating point the next action is an ordinary
linear torus reflection as in §3.

### Three orthogonal roots detecting the central sign

Suppose \(\gamma_1,\gamma_2,\gamma_3\) are mutually orthogonal
roots perpendicular to \(r\) and
\[
                    \nu=(\gamma_1+\gamma_2+\gamma_3)/2
                         \in P\setminus Q .
\]
Each discarded coroot satisfies (4), since \(\nu\) pairs
to one with that coroot and to zero with \(r\).
On the common fixed torus \(t^\nu=\pm1\), by squaring.
Its two signs are interchanged by \(z\). Thus after three
transfers all remaining contributions cancel, if they did
not already do so at an earlier step. In particular in the
dominant chamber take the simple roots at \(2,5,7\). Their
sum has coroot class \(b\) modulo two and its half is an odd
weight. They apply whenever those three labels of \(r\) vanish.

The fundamental rays whose primitive vectors do not reduce to
\(b\) are exactly those at nodes \(1,3,4,6\), by the inverse
Cartan matrix. This proves the first family in §1, including
the root ray by an argument independent of (2).

### Isolated nodes

A necessary condition for a finite-target escape of order
\(r\) is a singular zero of the leading face polynomial.
Indeed multiply the log gradient equations by the positive
power cancelling the pole at the given direction. Their
top terms are the angular derivatives of the face and its
nonzero height times the face value. Use the order direction
\(-r\) for the highest face, which gives the same count here
by inversion and target negation. The positive height follows
from inverse Cartan positivity and the nonzero highest weight.

For \(J\) consisting of isolated nodes the highest face is
a monomial times the product of the rank-one character strings
at these nodes. This follows either by the Levi highest
weight decomposition or by the grouped Weyl formula below.
For directions in a fixed component one uses its restriction
to that component. At a discarded node \(\alpha\), the root
letter \(t^{-\alpha}\) is one, so the string contributes its
positive dimension. At most one of the original nodes can
violate (4) since the distinct simple coroots have distinct
classes modulo two. After transferring all the others the
remaining face is therefore a nonzero monomial times at most
one polynomial \(1+X+\cdots+X^d\), \(X=t^{-\alpha}\).
Its nonzero roots are simple. The remaining root, if any,
is independent of the discarded roots and contributes a
nonzero angular derivative there. The face has no singular
zero. This proves evenness and includes the case of a
regular normal.

## 5. A2 and isolated nodes

Suppose \(J\) consists of a single edge \(\alpha,\beta\)
and a set of isolated nodes \(I\). Suppose (4) holds for
every node of \(I\). It holds automatically at \(\alpha\),
since pairing with \(\beta\) distinguishes \(r\) from
\(\alpha^\vee\) modulo two. Use §3 to impose
\[
                  t^{\alpha}=1,\qquad
                  t^{\gamma}=1\quad(\gamma\in I).
\]
If \(z\) exchanges components the assertion is already
proved. Otherwise consider any remaining component.
We prove absence of finite-target escape over a general
point of \(r^\perp\) for the restricted map there. Work
in the coordinate system of simple root letters
\(X_j=t^{-\alpha_j}\) for \(j\in R\), where \(R\) is the
complement of \(J\), and \(Y=t^{-\beta}\). They are independent
up to finite isogeny on the component, which suffices for
orders and logarithmic derivatives in characteristic zero.
The E7 diagram gives \(|R|\ge2\) for this family.

Use the following notation, distinct from the \(s\)-orders
of §2.
\[
        d_j=\langle\lambda,\alpha_j^\vee\rangle,\qquad
        p_j=d_j+1,\qquad
        \lambda=\sum c_j\alpha_j,\qquad c=C^{-1}d,
        \qquad H_\lambda=\sum_{j\in R}c_j r_j,\quad
        r_j=\langle\alpha_j,r\rangle>0\quad(j\in R).
\]
A putative escape to the highest face has orders
\(\operatorname{ord}X_j=r_j\), with \(Y\) a unit, after
rescaling the valuation. The order of \(t^\lambda\) is
\(-H_\lambda<0\). The logarithmic derivative of \(t^\lambda\)
in \(X_j\) is \(-c_jt^\lambda\). All statements below concern
actual orders on such an arc.

### The grouped numerator

Use the Weyl character formula, grouped by left \(W_J\)-cosets,
with one representative \(w\) such that \(w(\lambda+\rho)\)
is strictly dominant on \(J\). Write
\[
 n(w)=\lambda+\rho-w(\lambda+\rho)=\sum_i n_i(w)\alpha_i,\qquad
 p_i(w)=\langle w(\lambda+\rho),\alpha_i^\vee\rangle\quad(i\in J).
\]
All \(n_i(w)\) are nonnegative integers. The denominator away
from \(J\) is the unit
\(D=\prod_{\delta\in\Phi^+\setminus\Phi_J^+}(1-t^{-\delta})\)
with leading value one. In the fixed coordinates the formula is
\[
 \chi_\lambda(t)=t^\lambda\,D^{-1}\sum_w
       (-1)^{\ell(w)} X^{n_R(w)} Y^{n_\beta(w)}
       \left(\prod_{i\in I}p_i(w)\right)
       f_{p_\alpha(w),p_\beta(w)}(Y),
                         \tag{6}
\]
where
\[
                f_{u,v}(Y)=
               \frac{vY^{u+v}-(u+v)Y^v+u}{(Y-1)^2}.
\]
Indeed the inner sums give the Levi characters after removing
their highest monomial. For A2 the normalized character at
letters \((1,1,Y)\) is the last polynomial, by taking the
two-equal-letter limit of the three-letter alternant.
The rank-one factors give their dimensions.

Only the identity representative has cost
\(r\cdot n(w)=0\), since \(\lambda+\rho\) is strictly dominant
and \(r\) has zero set \(J\). In particular the leading face
is nonzero at \(Y=1\). The nonzero multiple roots of \(f_{u,v}\)
are exactly the common nonidentity roots of \(Y^u=Y^v=1\).
They are double. This follows by differentiating its numerator,
whose derivative is \(v(u+v)Y^{v-1}(Y^u-1)\), with simple
zeros away from zero. The singular-face condition therefore
forces \(Y\to\zeta\ne1\) of order \(D_0\) dividing
\(p_\alpha,p_\beta\). In particular both corresponding
highest-weight labels are at least one.

### First terms which can break the double zero

Call a node \(j\) a breaking node if \(D_0\nmid p_j\).
It lies outside the A2 edge. For each such \(j\), take the
unique path from \(j\) toward the edge, omitting the edge
vertices themselves. Starting at \(j\), reflect at its
successive vertices in that order and denote the resulting
element by \(w_j\). At a vertex \(i\) of the path let \(S_i\)
be its initial segment from \(j\) through \(i\). One has
\[
                   n_i(w_j)=\sum_{k\in S_i}p_k
                   \quad(i\text{ on the path}),               \tag{7}
\]
and zero off the path. Indeed each new vertex receives the
preceding positive label before being reflected. The element
is a reduced word. It is a valid coset representative. An
isolated vertex of \(J\) on the path is followed by a vertex
outside \(J\) before reaching the A2 edge. The next reflection
restores a positive label at that isolated vertex, equal to
the original shifted label of the next vertex. The two edge
labels stay positive.

Here are the details of the minimum-cost assertion. If both
edge labels \(p_\alpha(w),p_\beta(w)\) are divisible by \(D_0\),
the corresponding coefficient in (6) vanishes to at least
second order at \(\zeta\). Otherwise a reduced expression for
\(w\), in order of application, contains as a subsequence one
of the path words just described. Indeed an initially zero
label modulo \(D_0\) can become nonzero only by reflection
at a neighbor whose label was already nonzero. Trace the first
such change at the edge back through earlier changes until
an initially nonzero label is reached. Keeping first changes
makes the times strictly decrease, with no repeated vertices.
The tree gives the desired path.

By the Bruhat subword property \(w_j\le w\). For a dominant
weight \(\lambda+\rho\) this implies
\(n(w)-n(w_j)\) is a nonnegative sum of simple roots, by
following increasing reflection steps in Bruhat order.
If the costs agree the difference is supported on \(J\).
Both transformed weights are strictly \(J\)-dominant and have
the same squared length. Their sum pairs positively with
any nonzero positive sum of roots on \(J\), so that difference
must vanish. Regularity of \(\lambda+\rho\) then gives
\(w=w_j\). Thus the first possible breaking cost is
\[
                       \delta=\min_j\sum_{i\in R}r_i n_i(w_j)
                         \tag{8}
\]
when a breaking node exists. It is positive since a vertex
adjacent to the A2 edge outside it is in \(R\).

A minimizing \(j\) has no other breaking node strictly between
it and the edge. Otherwise the path from that nearer node
is strictly cheaper by (7). Hence exactly one of the new
edge labels is nonzero modulo \(D_0\), by (7). Substitution
in \(f_{u,v}\) shows that its value at \(\zeta\) is then
nonzero. This proves the relevant terms really occur.

### No cancellation at the minimum

Discard coordinates in \(J\) and consider the distinct vectors
\(n_R(w_j)\) of the minimizing paths. For each path let \(k\)
be its first vertex in \(R\). It is either \(j\) or the next
vertex, since the isolated nodes of \(J\) have no neighbor
in \(J\). All paths with the same \(k\) share the same
continuation after \(k\). If \(k\) itself is a breaking node,
a path starting farther away cannot minimize. Otherwise two
different minimizing paths with this \(k\) must start at
isolated neighbors \(j,j'\) with \(p_j=p_{j'}\), since the
cost is strictly increasing in that initial label. Their
projected vectors agree. Their terms in (6) have equal word
length, unchanged monomial in \(Y\), the same two edge
labels and positive rank-one dimension factors. Thus they
reinforce each other at \(\zeta\).

The resulting vectors for distinct \(k\)'s are linearly
independent. Each column is supported on its path from \(k\)
toward the edge with positive entry at \(k\). Restrict rows
to those first vertices and order them by distance to the
edge. The matrix is triangular with nonzero diagonal.

The costs in (8) satisfy the strict inequality
\(\delta<H_\lambda\). To verify it for any path and any
\(i\in R\) on it, use the E7 inverse Cartan inequalities
\[
           (C^{-1})_{ij}\ge1\quad\text{for all }i,j,\qquad
           (C^{-1})_{i,\alpha}+(C^{-1})_{i,\beta}>|S_i|.
                         \tag{9}
\]
Here the edge is outside \(S_i\). The second inequality uses
only 58 choices of edge, start and vertex on the E7 tree.
The [checker](tools/check_e7_all_isogenies_parity.py) verifies
that the left side exceeds the right side by at least two.
Since \(d_\alpha,d_\beta\ge1\), this gives
\(c_i>\sum_{k\in S_i}(d_k+1)=n_i(w_j)\).
At other \(i\in R\) the inequality follows from positivity.
Pair with the positive \(r_i\) to conclude.

### Orders in the actual gradient equations

Write \(B\) for the sum in (6) and \(\Psi=B/D\).
The boundedness of the \(Y\) component of the gradient gives
\[
                    (Y\partial_Y-c_\beta)\Psi
                               =O(s^{H_\lambda})
\]
in order notation for the arc parameter \(s\). With a
breaking node present the terms of cost below \(\delta\)
have a factor \((Y-\zeta)^2\), and the term of cost zero
has exactly this multiplicity. The last display therefore
forces \(\operatorname{ord}(Y-\zeta)\ge\delta\). Otherwise
the derivative of the cost-zero term would give the unique
lowest order. Division by \(D\), a unit of leading value one,
does not change this argument.

In the \(R\)-components of the log gradient, the terms of
order \(\delta-H_\lambda<0\) thus come only from the minimizing
paths, evaluated at \(Y=\zeta\). Log differentiation in the
\(X_i\) leaves the double-zero factors intact. After grouping
as above, the coefficients are nonzero scalars times the
vectors \(n_R(w_j)-c_R\), including the nonzero leading
monomial values on the arc. These vectors are linearly
independent. Indeed pairing a relation with \(r_R\) first
forces the sum of its coefficients to vanish because
\(\delta-H_\lambda\ne0\). Independence of the unshifted
columns then gives the result. This contradicts boundedness.

If there is no breaking node all shifted labels are divisible
by \(D_0\). Every term of \(B\) has the double-zero factor,
and the same derivative argument gives
\(\operatorname{ord}(Y-\zeta)\ge H_\lambda\).
All the \(R\)-components of the gradient then tend to zero.
This is impossible at a general point of the prescribed wall,
since the only linear relation on those \(|R|\ge2\) components
is pairing with \(r\). Here the component coordinates refer
to logarithmic output in the dual basis to the independent
root letters. The unramified change of torus coordinates
does not affect finite limits.

Both alternatives rule out the required escape after restriction.
By (5) this proves the A2 assertion.

## 6. Reproduction and remaining question

~~~sh
python -B tools/check_e7_all_isogenies_parity.py
~~~

The script checks the E7 graph and inverse Cartan conditions,
the congruence witness and the path matrices of §5 directly
in the shifted Dynkin labels. It also checks elementary
rank-two polynomial controls. The actual counts of escaping
places enter through the ordered meridian proof in §3 and
the minimum-cost argument, without sampling highest weights.

The geometric group on arbitrary covers was already determined
by the norm or oriented-order test. The [half-sum family](E7_ALL_ISOGENIES_RHO.md)
has a nonzero one-dimensional total space. It remains to
decide if a noncentral normal can contribute oddly and hence
give the entire seven-dimensional space. Condition (3)
alone does not exclude such a coefficient, and the reflection
transfer cannot divide by a projected coroot which becomes
zero modulo two. For larger connected components the rank-two
proof does not by itself control singular loci of positive
dimension.
