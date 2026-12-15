# Longer arithmetic ranges for E6 packet curves

This extends the [general path endpoint](E6_ALL_INTERPOLATION_REVIEW.md)
when the subgroup fixes a packet in a full-volume or sufficiently
large entry. The argument uses several functions at once. It gives
a criterion in terms of quadratic relations, a method for the
minuscule cone, and a uniform estimate absorbing powers of root
monomials even at escaping places.

## 1. Statement and conventions

Use a split simply connected E6 over a number field, the original
trace-normalized irreducible Springer–Cayley maps and the **ordered
Cartan**. Let \(Y\) be a smooth projective geometrically integral
curve, \(A\) an effective divisor of degree \(m>0\) with
\(L=\mathcal O_Y(A)\) base-point-free. Use a general path with six
coordinates in \(H^0(Y,L)\), read as functions in the rational
frame given by \(A\). Take a single effective inverse, called a
packet, on the torus of lattice \(M=Q+\mathbb Z\lambda\). Let
\(f:X\to Y\) be the resulting cover on smooth projective models.

**Claim.** For each row only finitely many points of the indicated
degrees on \(X\) have the same residue field as their image.

| Highest weight | \(M\) | Effective degree | Range of degrees \(d\) |
|---|---|---:|---:|
| \(\omega_1,\omega_6\) | \(P\) | 1080 | \(4d<25m\) |
| \(3\omega_1,3\omega_6\) | \(Q\) | 262440 | \(2d<13m\) |
| \(2\omega_2\) | \(Q\) | 179712 | \(2d<13m\) |
| \(\lambda-57\theta\) strictly positive in simple roots | \(Q+\mathbb Z\lambda\) | \(p_\lambda\) | \(2d<13m\) |

Here \(\theta=\omega_2\) is the highest root. The last condition
means that **every simple-root coefficient** of the difference
is strictly positive. It holds off a finite set of dominant
integral weights by positivity of the inverse Cartan matrix.
There is no strict-dominance requirement on \(\lambda\).

In particular **degree \(6m\) is included** in both ranges. For a
general affine line these results include degree six. They hold
over any fixed finite extension of the field of constants. For a
list, a subgroup fixing a packet in one of these entries projects
to such a point on that entry's curve, so the same exclusion holds.
This statement alone does not exclude a specialization preserving
only an unordered subset of size at least two.

The first three rows are the [full-volume cases](E6_FULL_VOLUME.md).
On them the toric map to projective space has no base point,
so all weight monomials have poles bounded by \(f^*A\). Set
\(U=1/J\) for the effective log Jacobian. By
[the path calculation](E6_ALL_PATH_REVIEW.md), §§2–3,7, the
general path has the full packet group and
\[
                 U f^*: f^*\omega_Y(6A)\hookrightarrow\omega_X .
\]
The same statements can be used geometrically over characteristic
zero. We use the gradient coordinates \(F=D\chi\) on the target,
a constant linear change of frame.

## 2. Quadratic relations from a dependence

Consider any cover with the preceding inclusion. Let
\(z_1,\ldots,z_N\) be functions of pole divisors bounded by \(f^*A\).
Suppose there is a dependence of canonical evaluations at points
away from the exceptional sets with distinct projections, using
\(l<13m\) points with nonzero coefficients. Denote their reduced
image divisor by \(S\). All calculations in this section are over
the geometric base function field \(K=\overline k(Y)\), or on
the geometric curve \(Y\).

For every monomial \(w\) of degree \(j\le3\) in the \(z_i\),
duality gives a rational function
\[
              P(w)\in H^0(Y,S-(6-j)A)
\]
with simple pole coefficients \(c_y w(x_y)\) at \(S\), where
\(x_y\) is the given point above \(y\) and each \(c_y\ne0\).
Indeed use \(Uw f^*\eta\) with \(\eta\) a section of
\(\omega_Y((6-j)A)\) and apply the residue calculation in
[the interpolation proof](E6_ALL_INTERPOLATION.md), §2.
In particular \(P(1)\ne0\). Extend \(P\) by linearity over \(K\)
on the formal monomials. We use this extension only after the
individual functions have been formed.

In fact the bound on the poles of each \(z_i\) separately is
unnecessary. We need just that each of the products
\(Uw f^*\eta\) used above is holomorphic, for every monomial
of degree \(j\le3\) and every such \(\eta\). Section 7 uses
this more flexible hypothesis.

If a polynomial \(B\) of total weight \(a\le3\) vanishes on
the functions, with each degree-\(j\) coefficient a section of
\((a-j)A\), then \(P(B)=0\). In fact all residues cancel, leaving
a section of \(-(6-a)A\). When \(a\le2\) also
\(P(z_i B)=0\). This allows affine equations involving the path
itself, with its coordinates of weight one.

Consider the symmetric matrix
\[
             (P(u v))_{u,v\in\{1,z_1,\ldots,z_N\}} .
\]
If it has rank one, set \(\bar z_i=P(z_i)/P(1)\). All equations
of total weight at most two as above hold at the \(\bar z_i\),
because \(P(z_i z_j)=P(1)\bar z_i\bar z_j\).
Each \(\bar z_i\) agrees with the given values at all the
nodes of \(S\).

In the remaining case choose a constant linear combination \(x\)
of the \(z_i\) such that
\[
                a=P(1)P(x^2)-P(x)^2\ne0 .
\]
This is possible by symmetry, characteristic zero and the
nonzero top left entry. Take rows \(1,x,z_i\) and columns
\(1,x,w\) with \(w\) of degree one or two. Their three-by-three
determinant has at most simple poles at \(S\), because the
matrix of leading coefficients has rank at most one. The sum
of row and column degrees is at most five. The determinant
therefore belongs to \(H^0(Y,S-13A)=0\). Thus the same two
pivot columns suffice even after adjoining every quadratic
column. Equivalently, there are \(u_i,v_i\in K\) such that
\[
        P\big((z_i-u_i-v_i x)w\big)=0
                              \qquad(\deg w\le2).
\]

Use the two-dimensional \(K\)-algebra
\[
 \begin{split}
 \mathcal R&=K[X]/(aX^2+bX+c),\\
 b&=P(x)P(x^2)-P(1)P(x^3),\\
 c&=P(x)P(x^3)-P(x^2)^2 .
 \end{split}
\]
Set \(\bar z_i=u_i+v_i X\). The two equations
\(P((ax^2+bx+c)w)=0\) for \(w=1,x\) follow by expansion.
Consequently for every formal polynomial of degree at most
three its \(P\)-value equals the linear functional on
\(\mathcal R\) with values \(P(1),P(x)\) on \(1,X\), applied
after substituting \(\bar z_i\). Indeed first replace one
factor at a time using the preceding pivot identity and then
reduce the resulting cubic. The multiplication pairing from
this functional is nondegenerate by \(a\ne0\). Applying it to
\(B\) and to \(x B\) shows that every equation \(B=0\) of
total weight at most two as above holds in \(\mathcal R\).

In either rank case this produces a solution of those quadratic
equations over a field of degree at most two over \(K\), by taking
a residue field if necessary. In the field case of degree two
the ramification degree is at most \(2l-18m\). Indeed the double
poles cancel in each of \(a,b,c\), which are sections respectively
of \(S-10A,S-9A,S-8A\). The discriminant \(b^2-4ac\) is a
section of \(2S-18A\), the square of a line bundle. The odd
orders of its rational representative belong to its zero
divisor as a section. In particular when \(2l<25m\) the
ramification degree is strictly less than \(7m\).

This criterion gives an arithmetic application without assuming
that individual prime divisors have unique effective classes.
Infinitely many degree-\(d\) points as in §1 give infinitely
many degree-\(d\) prime divisors on \(X\), with distinct
projections within each, avoiding any fixed finite set.
Mordell–Lang and Riemann–Roch give a canonical dependence on
the union of a pair with disjoint projections. For a
positive-dimensional translate in \(W_d(X)\) the fixed sum
class admits infinitely many decompositions into two effective
classes. For a repeated class two distinct divisors already
move. This is the [same argument](E6_ALL_PATH_REVIEW.md), §7.
Dropping any zero coefficients leaves \(l\le2d\).

## 3. The three root-lattice rows

Use \(z_\mu=t^\mu\) for every occurring weight. Every root occurs,
as does zero. For \(3\omega_1\) the difference from the highest
root \(\omega_2\) in the simple basis is
\((3,1,3,3,2,1)\), and use the reflected difference for
\(3\omega_6\). The difference for \(2\omega_2\) is the highest
root. To lower to a dominant weight \(\tau\) when the difference
from the current weight \(\eta\) is nonzero and nonnegative
in the simple basis, note that
\((\eta,\eta-\tau)>0\). Thus some simple root with positive
remaining coefficient can be lowered. This proves occurrence
and Weyl transport gives all roots.

Include the equations \(z_0=1\),
\(z_\mu z_\nu=z_{\mu+\nu}\) whenever all indices occur, and the
linear equation \(F=h\) of the path in the monomials.
Every field solution is an actual inverse. Indeed opposite
root letters multiply to one. Starting at the highest root,
the reverse of the lowering sequence determines the highest
weight letter from the simple root letters. All weights can
then be reached by simple lowerings from the highest weight,
so every letter is the corresponding monomial. The simple
roots form a lattice basis of \(M=Q\). The degree of an inverse
on the general path exceeds two by §1, contradicting §2.
This proves the two root-lattice lines of the table.

## 4. The cone for a minuscule character

Use the 27 weights of \(\omega_1\) or negate them for its dual.
Write \(z_\mu\) for the corresponding letters. Impose their
quadratic equations
\[
 z_\mu z_\nu=z_\sigma z_\tau\quad(\mu+\nu=\sigma+\tau)
\]
and the six equations \(F=\sum_\mu z_\mu\mu=h\). We will show
that §2 supplies a solution on the torus of the affine cone,
where the letters have the form \(z_\mu=s\,t^\mu\) with one
common scale. The scale need not be one.

Use the [cubic surface coordinates](E6_ALL_POWER_EXAMPLE.md), §1.
Call the letters \(u_i,v_i,w_{ij}\) for the weights
\(\mu_i,\nu_i,\kappa_{ij}\), with \(1\le i,j\le6,\ i\ne j\),
and \(w_{ij}=w_{ji}\). The products
\[
        u_i v_j w_{ij},\qquad
        w_{ij}w_{kl}w_{ab}\quad(\{i,j,k,l,a,b\}=\{1,\ldots,6\})
\]
are equal by the quadrics. Indeed two triples sharing one
letter give equal products, the mixed triples are connected
by sharing an \(i\) or a \(j\), and each matching triple
shares an edge with a mixed one. Denote their common value by
\(I\). On an actual inverse \(I=1\).

In rank one of §2 every letter is nonzero as a rational
function since all its values at \(S\) are nonzero. In rank
two the functional on \(\mathcal R\) takes \(I\) to \(P(1)\ne0\)
by the cubic identity. Thus some field component has \(I\ne0\),
with just the following possible concern. If \(\mathcal R\)
is nonreduced with \(I\) nonzero nilpotent, each displayed
triple has exactly one letter reducing to zero. Two such
letters in a triple would already give zero in the algebra.
This pattern is impossible. If \(\epsilon_i,\delta_i,e_{ij}\)
indicate the zeros among \(u_i,v_i,w_{ij}\), then
\(\epsilon_i+\delta_j+e_{ij}=1\) implies
\(\epsilon_i-\delta_i\) is constant. A nonzero constant makes
all \(e_{ij}=0\). A zero constant allows at most one index
with \(\epsilon_i=\delta_i=1\), giving at least two zeros in
each matching triple. Both contradict the matching condition.
The same argument shows that for integral orders of nonzero
letters all nonnegative, with some positive, \(I\) has order
at least two.

For \(I\ne0\) all letters are nonzero. After dividing by a
cube root \(s\) of \(I\) they are the ordinary torus monomials.
Indeed at value one the mixed triples give
\(u_i/v_i=c\), \(w_{ij}=1/(cv_i v_j)\) and the matching triples
give \(c^3\prod v_i=1\). These parametrize the weight torus.
The weights \(\alpha=\mu_i-\nu_i\) and \(\nu_i\) generate it
on the lattice side, since they generate all 27 weights, whose
differences include all roots and whose class generates \(P/Q\).
The one relation \(3\alpha+\sum\nu_i=0\) is primitive.
Thus the open cone is a seven-dimensional torus \(\mathcal C\)
and \(I=s^3\). We work on \(\mathcal C\) itself. The cube root
is needed only to verify the description, so the degree-two
bound on the field of the letters is unchanged.

## 5. A logarithmic estimate on the cone

For \(k=6,7\) and any wedge \(\Omega_k\) of \(k\) invariant
logarithmic one-forms on \(\mathcal C\), the tensor
\[
                         I\,\Omega_k^{\otimes2}                 \tag{3}
\]
is regular at any divisorial place with bounded \(F\). More
precisely this applies to the pullback by any rational family
of cone points on a smooth variety at the general point of
such a divisor. It need not give a dominant map to the cone.

If all letters are regular they are either all units, or \(I\)
has order at least two by §4. A wedge of log differentials has
at most one simple pole, so (3) is regular. If the largest
pole order of the letters is \(k_0>0\), all letters have that
pole order. Otherwise the leading part of \(F\) is a proper
face gradient vanishing at a torus point, impossible by full
volume. This follows also after extracting the common scale,
since the orders of the letters differ by weight pairings.
We may take \(s^3=I\) étale locally here, as its order is
\(-3k_0\). The normalized letters are units. Their residue
lies in the finite zero fiber of the minuscule gradient
\(F_0\) since \(F=sF_0\).

At every point of \(F_0^{-1}(0)\) the differential of \(F_0\)
has rank at least three, as checked below. Thus three of the
local coordinates of the angular torus can be taken from
\(F_0\), each vanishing to order at least \(k_0\). Three other
centered local coordinates vanish to order at least one since
the residue point belongs to a finite set. In a log frame,
differentiation preserves these lower bounds. Any six-fold
wedge uses at least five angular directions, contributing
at least \(2k_0+3\) in this frame. Passing to an ordinary
frame costs at most one. Squaring and multiplying by \(I\)
therefore still leaves nonnegative order. This proves (3).

**Zero-fiber rank.** Use a finite torus cover writing
\(u_i=a x_i,\ v_i=a^{-1}x_i,\ \prod x_i=1\) in the unscaled
letters. Then \(w_{ij}=x_i^{-1}x_j^{-1}\). Put
\(b=a+a^{-1},\ S=\sum x_i^{-1}\). The character is
\(b\sum x_i+\sum_{i<j}x_i^{-1}x_j^{-1}\).
At a critical point
\[
    (a-a^{-1})\sum x_i=0,\qquad
    p(X)=bX^3-KX^2-SX+1,\qquad p(x_i)=0
\]
for a common multiplier \(K\). The angular log Hessian is
diagonal with entries
\(b x_i+S/x_i-2/x_i^2=p'(x_i)/x_i\), plus the rank-one
matrix of the vector \((1/x_i)\), restricted to sum-zero
directions. On the sum-zero variations within each equal
group the rank-one term disappears.

All occurring roots are simple. With one value \(x\) we have
\(x^6=1\), \(b=\pm2\), and the diagonal entry
\((b x^3+4)/x^2\ne0\). With three distinct values simplicity
is automatic. For two values a repeated \(x\) and a distinct
\(y\) require a cubic with \(b=-1/(x^2 y)\) and
\(S=2/x+1/y\). If \(r\) of the letters equal \(x\), then
\[
       (r-2)/x+(5-r)/y=0,\qquad b^2=(y/x)^{4-r}.
\]
The only candidates \((r,y/x)\) are \((1,4),(3,-2),(4,-1/2)\).
None gives \(b^2=4\) or \(r+(6-r)y/x=0\). This contradicts
the first critical equation. Thus the internal variations have
rank at least \(6-3=3\), proving the assertion.

## 6. General paths have no such low-degree lift to the cone

Suppose the dependence of §§2 and 4 occurs for a Zariski dense
set of paths with \(2l<25m\). These conditions involve bounded
algebraic data. Indeed on the smooth family of packet curves
one can choose the \(l\) points with distinct projections and
an evaluation dependence in the projectivization of the dual
evaluation bundle, with nonzero coefficients and away from
the specified exceptional sets. Use finitely many choices of
\(l\). Thus some incidence dominates the affine parameter space
of paths. Over a finite extension of its function field one
may choose the data, by taking a closed point of the generic
fiber. Extend constants further if necessary and take one
geometric component of the degree-at-most-two field in §4.
Over the resulting geometric generic path we have a cover
\(\pi:C\to Y\) of degree \(b\in\{1,2\}\), with cone letters
in its function field and
\[
              F(z)=h(y),\qquad
              \deg\operatorname{Ram}(\pi)<7m .
\]
The ramification degree is zero for \(b=1\). The covers and
letters spread out over a generically finite change of the
parameter space. We use parameter derivatives on this family,
working at general coefficients. In particular when \(b=2\)
the branch points can be locally labeled away from exceptional
parameters.

Here is the local differential convention. Use derivatives of
the path coefficients holding \(y\) fixed and extend them to
the finite field of the cover in characteristic zero. When
evaluating a regular \(k\)-form on the total space on such
lifted derivatives, the loss at a point of the parameter curve
with ramification index \(e\) is at most \(e-1\), once for the
entire wedge. Indeed locally on the general family a coordinate
satisfies \(x^e=y-y_0\) with \(y_0\) varying in the coefficients.
Only one \(dx\) can occur and its derivative loses at most
\(e-1\) powers. Thus the loss for (3) is at most twice the
ramification divisor. A coefficient vector varying meromorphically
in \(y\) costs additionally its own pole bound in each tensor
factor. These estimates apply on a general complete fiber by
working at the generic points of the relevant divisors of the
total space. A generically finite change of path coefficients
is étale at general coefficients.

Use the six constant path variations \(\delta_i\) in a target
basis, and for \(u,v\in H^0(Y,L)\) and a target vector \(a\)
let
\[
          V=v(y)\delta_{u a}-u(y)\delta_{v a}.
\]
Here \(\delta_{u a}\) varies the path by \(ua\). Then
\(dF(\delta_i)\) are the six basis vectors and \(dF(V)=0\)
on the cone. All variations preserving the value at \(y\)
thus map into the same one-dimensional kernel in the tangent
space of the cone.

Evaluate (3) for \(k=7\) on \((\delta_1,\ldots,\delta_6,V)\)
in both factors. At finite values it has order bounded below
by minus twice the ramification contribution. At each pole
of \(A\) take a section \(u\) attaining the full pole there.
Replace each \(\delta_i\) by \(\delta_{u e_i}\) for the
corresponding basis vector \(e_i\). This multiplies the
evaluation by \(u^{12}\), since any additional kernel vector
wedges to zero with \(V\). Now divide all cone letters by \(u\)
so the target is bounded. The log differentials on the chosen
variations are unchanged, since \(y\) is held fixed. The factor
\(I\) scales by \(u^{-3}\). Applying (3) in these coordinates,
and charging \(V\) at most \(2\pi^*A\) for its coefficients
in the squared evaluation, gives the original function the
divisor lower bound
\[
          (12-3-2)\pi^*A-2\operatorname{Ram}(\pi).
\]
This has strictly positive degree for both \(b=1\) and \(b=2\).
The function must vanish. The six constant images are independent
by the target equation, so every \(V\) maps to zero on the cone.

Finally take a six-fold wedge whose value on the six constant
images is nonzero, possible by the same independence. Replacing
the six constants as before again multiplies the squared
evaluation by \(u^{12}\), now because each difference itself
maps to zero. With no extra \(V\) to charge the divisor lower
bound is
\[
                   9\pi^*A-2\operatorname{Ram}(\pi).
\]
It too has positive degree. This contradicts nonvanishing and
proves the exclusion on a nonempty open of paths. Since
\(l\le2d\), this completes the minuscule rows of §1.

## 7. A large weight supplies small root monomials

Assume \(\lambda-57\theta\) has all simple-root coefficients
strictly positive. For all roots \(\alpha\) take the variables
\[
                         z_\alpha=t^\alpha .
\]
We verify that the products required in §2 give holomorphic
differentials even though these variables can have poles over
finite values. In fact **every nonempty product through degree
three can use the same twist \(5A\)**.

Consider a divisorial place in the effective inverse over an
affine target divisor or the infinity hyperplane. Let \(v\)
be the negative torus order vector. For nonzero \(v\), move it
to the dominant chamber. Write
\[
   H=(\lambda,v),\qquad B=(\theta,v)=
                 \max_{\alpha\ {\rm root}} |(\alpha,v)|.
\]
Thus \(H>57B\). Let \(e\) be the ramification index over the
target and put \(a=0\) at a finite divisor, \(a=e\) at infinity.
In a logarithmic frame at this place let \(\delta\) be the order
of the invariant torus log volume. It is nonnegative, as all
torus log differentials belong to the log lattice. We claim
\[
                         H\le a+19\delta .                    \tag{4}
\]

In fact any proper face character has vanishing order at most
20 at every angular torus point. It is a Levi character up to
a monomial. Its Weyl numerator has a regular shifted weight
orbit as support, with nonzero coefficients. For such an orbit,
polynomials through degree the number of positive Levi roots
separate all its points simultaneously. To see this, use basic
invariants \(p_i\) of degrees \(d_i\) and fix one regular
orbit point \(\beta\). Write
\[
             p_i(X)-p_i(\beta)=\sum_j a_{ij}(X)(X_j-\beta_j)
\]
by changing one coordinate at a time, with entries of degree
at most \(d_i-1\). The determinant is nonzero at \(\beta\)
by the regular Jacobian and vanishes at every other orbit point.
Its degree is at most \(\sum_i(d_i-1)\), the positive root count.
Here only type A and D components are needed. Their invariants
are the elementary symmetric functions on the sum-zero space,
or the elementary symmetric functions in squares through the
penultimate one together with the coordinate product. Their
Jacobian assertions follow from Vandermonde, including at
one zero coordinate in type D by polynomial continuation.
Every proper E6 Levi has at most 20 positive roots, attained
at \(D_5\). Applying these interpolating polynomials as log
differential operators proves the bound on the numerator,
hence on the character by multiplication by the Weyl denominator.

Consequently some iterated log derivative of \(\chi\) of order
between one and 20 has pole order \(H\). If the face value is
nonzero use the radial derivative. Otherwise use a first nonzero
angular Taylor coefficient of the face. The first derivatives
have pole order at most \(a\). Every further invariant derivative
can lower the order by at most \(\delta\). Indeed invert the
matrix of torus log differentials in the local log frame. Its
entries are regular and the determinant has order \(\delta\),
while the dual local log vector fields preserve valuation ideals.
This proves (4).

At a finite place the order of \(U\) is \(\delta-e\).
For any product \(w\) of \(1\le j\le3\) variables the pole cost
is at most \(3B\). By (4), \(\delta>3B\), so
\(\operatorname{ord}(Uw)\ge1-e\).
When \(v=0\), the torus volume is already regular in the
ordinary frame and the same conclusion holds. At infinity
the order of \(U\) is \(\delta+6e\). Equation (4) implies
\(\delta+e\ge3B\), so
\(\operatorname{ord}(Uw)\ge5e\). These orders follow by
comparing the invariant volume to pulled-back affine volume.
A general path meets finite divisors transversely and uses
general directions at the poles. Hence the bounds give exactly
the holomorphic products in §2, also after any contact order
at infinity as in [the path interpolation argument](E6_ALL_INTERPOLATION.md).
This uses orders of the product \(Uw\), without asserting
regularity of \(w\) by itself. Thus every \(P(w)\) in §2 is in
\(H^0(S-5A)\), and \(P(1)\) still belongs to \(H^0(S-6A)\).
The choices agree with §2 because the residue coefficients
determine each function uniquely.

## 8. The small interpolating curve

Suppose there is a dependence as in §2 with \(l<13m\).
Use the quadratic relations among the root variables, including
root additions and the products of opposite letters equal to one.
They force a point of the root torus in each field component
of the algebra of §2. The simple roots are coordinates there,
and root addition and inversion recover every root.

We now bound the degree of this interpolating point as a function
of the base, and the number of nodes where it takes the required
values. The interpolation need not give a solution of the full
gradient equation away from these nodes.

**Rank one.** Here \(l\ge6m\) by \(P(1)\ne0\).
The zero divisor \(Z_1\) of \(P(1)\) as a section has degree
\(l-6m\). All interpolated letters have poles bounded by
\(\lfloor(A+Z_1)/2\rfloor\), since
\(P(z_i^2)=P(1)\bar z_i^2\). On \(C=Y\) they match all \(l\)
nodes. The common pole bound has degree at most
\((l-5m)/2<4m\).

**Rank two.** Let \(Z_2\) be the zero divisor of \(a\) in
\(S-10A\), of degree \(l-10m<3m\). For a variable \(z_i\)
the matrix of multiplication by \(\bar z_i\) in the basis
\(1,X\) is
\[
 \begin{pmatrix}P(1)&P(x)\\ P(x)&P(x^2)\end{pmatrix}^{-1}
 \begin{pmatrix}P(z_i)&P(x z_i)\\ P(x z_i)&P(x^2 z_i)\end{pmatrix}.
\]
Its entries are two-row minors divided by \(a\). Their double
poles at \(S\) cancel in the numerators. By the common twist
in §7 all entries have poles bounded by \(Z_2\). More strongly,
the determinant also has pole bound \(Z_2\), being the quotient
of the determinant of the second matrix by \(a\). This remains
true for multiplication by any constant linear combination of
the letters and 1.

Choose a general such combination. On each reduced component
it has the maximum pole order among all letters and 1 at
every point where a letter has a pole. Above the finite set
of corresponding base points it is a unit at every point where
there are no poles, by including 1 in the combination.
The determinant just computed is the norm, with multiplicity
two on a double component. Its pole divisor therefore measures
the whole common pole bound on both sheets together, without
any cancellation. Hence on any one component the least common
pole bound has degree at most \(\deg Z_2<3m\).

At the nodes outside \(Z_2\), the equation \(aX^2+bX+c=0\)
has the prescribed value of \(x\) as a root, by taking simple
pole coefficients in \(aP(x^2)+bP(x)+cP(1)=0\) after dividing
by \(a\). The entries of the first column above are regular
there. Taking residues in
\(P(z_i)=u_iP(1)+v_iP(x)\) shows that this root gives the
prescribed values of all the variables together. Each such
root is realized on the normalization of some field component.
This follows from monicity locally and finiteness of normalization,
also after reduction in the double-root case. Thus at least
\(10m\) distinct nodes are realized. If there are two components,
choose one realizing at least \(5m\) nodes.

Write \(\pi:C\to Y\) for the chosen smooth connected component,
\(b_0=\deg\pi\le2\), \(M_0\) for the degree of the least common
pole bound of all root monomials on \(C\), and \(\Gamma\) for the reduced divisor where
any root monomial vanishes or has a pole. Write \(R_\pi\) for
the ramification divisor. The inverses are also letters, so
\(\deg\Gamma\le M_0\) and each root monomial has degree at
most \(M_0/2\). Furthermore
\[
                        \deg R_\pi\le M_0 .
\]
This is automatic for \(b_0=1\). For degree two at least
one root monomial is not a base function, since the variables
generate the field. This monomial and its conjugate define two
distinct maps to the projective line agreeing at every ramification
point, including poles. Pull back the diagonal of bidegree
\((1,1)\) to get the bound.

Let \(N_0\) denote the number of realized nodes before removing
ramified ones. The inequalities imply
\[
 \tag{5}
        \deg\Gamma+\deg R_\pi<4b_0m,\qquad
        2b_0m+\deg\Gamma+\deg R_\pi<N_0.
\]
In rank one use \(N_0\ge6m\) and \(M_0<4m\). In rank two
use \(N_0\ge5b_0m\) and \(M_0<3m\). In particular at least
one node is unramified.

## 9. Evaluation-preserving variations at the nodes

If this situation held on a dense set of paths we could again
work with a family after a generically finite parameter change
as in §6. Use the moment construction on the geometric generic
path and spread out the chosen component and nodes. We may
locally label them. The original nodes are taken at regular
torus inverses, away from the poles and from ramification of the
packet map. At each realized node the root
letters of the interpolant agree with the actual inverse after
projection to the root torus. In particular they lie off
\(\Gamma\). Denote the six simple-root letters on \(C\)
by \(z\).

For each parameter variation at fixed \(y\), write \(W_\delta\)
for its six log derivatives on \(z\). The local convention of
§6 bounds every minor on constant variations by the divisor
\(\Gamma+R_\pi\) for its poles, independent of the size of
the minor. Indeed a wedge of log differentials has at most one
simple pole in the local log frame at the boundary, and the
change to derivatives at fixed \(y\) costs the ramification
divisor once. If one column is an evaluation-preserving
\(V=v(y)\delta_{u a}-u(y)\delta_{v a}\), it costs at most
\(\pi^*A\) more for its coefficients.

At an unramified node every pair \(W_V,W_{V'}\) is dependent.
To check this while allowing the node itself to move, choose
a local coordinate \(y\) there. Let \(B\) be the invertible
derivative of the actual gradient in log simple-root coordinates
at the selected inverse. These are valid local coordinates also
when \(M=P\), by étaleness of the torus isogeny. Differentiate
the agreement at the moving node. For any variation \(\delta\)
one obtains at that node
\[
        B W_\delta
        =\delta h(y)+\big(h'(y)-B\,\partial_y\log z\big)\delta y .
\]
Here the first term differentiates just the coefficients, while
\(\delta y\) is the velocity of the chosen node. The formula
also applies to a linear combination with coefficients evaluated
at the node. For \(V,V'\) the first term vanishes, proving the
dependence. For the six constant variations, the first terms
are a basis. Thus their six log derivative columns have rank
at least five, even allowing the rank-one correction.

At a ramified node take local coordinates \(t^2=y-y_0\) on
the moving family, with the selected node given by \(t=0\).
Then
\[
   W_\delta=(\partial_\delta\log z)|_{t}
                   -\frac{\delta y_0}{2t}\partial_t\log z.
\]
The first term for \(V\), evaluated at \(t=0\), is
\(B^{-1}h'(y_0)V y_0\), by differentiating agreement there.
The coefficients of \(V\) are regular functions of \(y\) at
the node. In \(W_V\wedge W_{V'}\) the two singular summands
wedge to zero, and the simple pole coefficients from the mixed
terms cancel by this formula. Thus the wedge is regular,
improving the allowed pole order by one also at these nodes.

The two-row minors for \(V,V'\), viewed as sections for
\(2\pi^*A+\Gamma+R_\pi\), vanish at all \(N_0\) nodes.
By (5) they vanish identically. Suppose some \(W_V\ne0\).
We can wedge it with four constant columns to get a nonzero
five-row minor because the constants have generic rank at
least five.

In rank one of §8 we can even wedge it with **five** constant
columns. Indeed some unramified node has \(W_V\ne0\), since
all nodes are unramified and the pole bound
\(\Gamma+\pi^*A\) has degree less than \(N_0\). At that node
the correction vector \(h'-B\partial_y\log z\) belongs to
the span of \(B W_V\) by the displayed velocity formula.
Together with the constant columns this recovers the entire
six-dimensional target.

Let \(r\) be five in rank one and four in rank two.
Replacing the \(r\) constant variations near a pole by the
corresponding variations with full pole \(u\) as in §6
multiplies the chosen minor by \(u^r\). All added
evaluation-kernel columns are proportional to \(W_V\).
Allowing the one extra pole cost for \(V\), the original
minor has divisor at least \((r-1)\pi^*A-\Gamma-R_\pi\).
This has positive degree by §8, since
\(\deg\Gamma+\deg R_\pi<3 b_0m\) in rank two.
Thus all such \(W_V\) vanish. Replacing the columns
of a nonzero five-row minor of the constant variations alone
now gives the still stronger lower bound
\(5\pi^* A-\Gamma-R_\pi\). This is the final contradiction.

The argument proves the last row of §1 for all weights in
its stated range, whether or not escaping places occur.
The root bound was chosen for uniformity,
with no optimality assertion. The external arithmetic input
is Mordell–Lang. The multivariate moments, the differential
tests and the resulting bounds are project deductions without
a priority claim. Extending the bound to the smaller weights
with singular proper faces would require better control of the
monomials or a different set of functions.
