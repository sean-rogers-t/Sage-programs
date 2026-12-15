# A strict volume deficit can coexist with a finite Springer–Cayley torus map

## The two-label theorem for \(\operatorname{Sp}_6\)

Consider **all** irreducible highest weights
\[
        a\omega_1+k\omega_2=(a+k,k,0),\qquad
        a,k\ge0,\qquad a+k>0
\]
in type \(C_3\). Use the normalized Springer–Cayley map on the torus,
equivalently its logarithmic character gradient up to invertible linear
target change. Put
\[
 d=\gcd(2,a),\qquad g=\gcd(a+1,k+1),\qquad
 m=a+k+2,\quad l=k+1,\quad H=a+2k.
\]
The effective lattice is \(\mathbb Z^3\) for \(d=1\), its even-sum
sublattice for \(d=2\). Write
\[
 \begin{split}
 V&=\frac8d\left(H^3-3k^3\right),\\
 L_A&=\frac{48}d(g-1)(m-3)
    +\begin{cases}
         24\big((m-3)(H-2)-2(g-2)\big),&g\ \text{even},\\
         0,&g\ \text{odd},
      \end{cases}\\
 L_C&=\begin{cases}
          0,& k\ \text{even},\\
          \dfrac{6(4k-2)}d(a+1),&k\ \text{odd},\ a\ \text{even},\\
          6(4k-2)(a+k),&k,a\ \text{odd}.
        \end{cases}
 \end{split}
\]

**Theorem (project deduction).** The effective degree is
\(V-L_A-L_C\). On the simply connected group and its torus multiply
by \(d\). The following are separate criteria.

* The torus map is finite exactly when \(k\) is even, or \(a\) is
  even and \(k\ge3\).
* The degree reaches the normalized polytope volume exactly when
  \(k\) is even and \(g=1\).

For example with \(a=0\) and every odd \(k\ge3\) the effective torus
map is finite of degree \(20k^3-12k+6\), strictly less than \(20k^3\).
When \(a=k=2\) it is again finite, but here the entire loss is on the
other facet type, including triple intersections. With \(a=k=1\)
both facet types contribute and the map is nonproper.

We use the constructions and standard inputs in the
[face classification](FACE_NONDEGENERACY_CLASSIFICATION.md), including
its local Morse theorem and the proof of the two rank-two smoothness
tests. The case \(k=0\) follows there already by the complete homogeneous
face characters. For the rest take \(k>0\). These are internal proofs
and computations. We make no priority claim. The theorem gives a
generic degree of the specified map. It makes no group-morphism
finiteness or monodromy assertion.

## Polytope, frames and degree bookkeeping

In a positive octant the polytope is the simplex \(\sum x_i\le H\)
cut by \(x_i\le a+k\). The three removed corners are simplices of
side \(k\) along the axes, with disjoint interiors. This follows
directly by taking the convex hull of the signed permutations of
\((a+k,k,0)\). It gives the displayed normalized volume. The six
coordinate facets have type \(C_2\) and the eight signed-sum facets
have type \(A_2\). Edges and vertices have no base points.

Write \(z_i\) for the ordinary symplectic torus coordinates and
\(X_i=z_i+z_i^{-1}\). The Weyl formula is
\[
 \chi=\frac{\det(z_i^{e_j}-z_i^{-e_j})_{i,j=1}^3}
            {\det(z_i^{b_j}-z_i^{-b_j})_{i,j=1}^3},
 \qquad e=(m+1,l+1,1),\quad b=(3,2,1).
\]
Equivalently use the polynomials \(U_{e_j-1}(X_i)\) in the numerator
and \(U_{b_j-1}(X_i)\) in the denominator, with the sine normalization
in the face note. Quotients extend across coincident coordinates by
alternation.

In a facet chart let \(t\) be a primitive transverse variable, \(h\)
the positive height, \(s\) tangent unit coordinates and \(S=t^h\chi\).
The three local equations for a general target are the two tangent
logarithmic derivatives of \(S\) and \(hS-tS_t\), set equal to constants
times \(t^h\). Affine escape requires these three numerators to be
\(O(t^h)\). All base points found below are isolated on smooth open
facet orbits. Subtract the lengths at them of the three equations from
\(V\), by intersecting general projective target hyperplanes. For a
Morse point one uses the scalar critical graph rule from the face
note. A transverse crossing of two smooth factors in two variables
is Morse. If it persists in the actual function as \(t\) varies, the
critical value on the graph is identically zero, giving cost \(h\)
and escape.

We will sometimes factor off an analytic unit in describing \(S\).
This does not change the ideal of the value and tangent derivatives.
When using a critical value **order**, an additional justification
is needed. At a Morse zero, if
\(S=U(t,s)(S_0(s)+t^b S_1(s)+\cdots)\) with \(U\) a unit and
\(S_1\) nonzero at that zero, the critical graph differs from the
initial point by \(O(t^b)\), by the invertible Hessian. Consequently
the first critical value order really is \(b\). The triple-point
calculation below keeps track of unit terms by weights.

## Six coordinate facets

Take \(z_1=t^{-1}\). This has primitive radial order even on passing
to the effective lattice. For \(d=2\) one may use a local lift to
the ordinary torus chart. On the facet the two sign-related tangent
points \((z_2,z_3)\) and \((-z_2,-z_3)\) then represent a single
effective point. The cover is étale here, as is seen by adjoining a
square root of the tangential unit \(z_2^2\) and using \(z_2/z_1\)
as a primitive transverse coordinate. Thus local intersection lengths
are unchanged and counts on this chart are divided by \(d\).

The height is \(h=a+k\). Expanding along the first row and cancelling
the two-variable Weyl denominator gives, up to a unit,
\[
 S=U(t,s)\left[
        B_k(X_2,X_3)-t^{a+1}B_{a+k+1}(X_2,X_3)
                      + O(t^{a+k+2})\right],
 \qquad
 B_j(X,Y)=\frac{U_{j+1}(X)-U_{j+1}(Y)}{X-Y}.
\]
Indeed the first two positive numerator exponents differ by \(a+1\),
and the third is lower by \(a+k+2\). The signs come from the minors.
The notation \(U(t,s)\) here and below denotes an analytic unit, distinct
from the one-variable Chebyshev polynomials \(U_j\).

For even \(k\) the rank-two test on labels \((k,0)\) excludes any
cost. For odd \(k\), \(U_{k+1}\) is even. Its \(k\) critical points
are simple, one at zero, by interlacing its \(k+1\) simple real roots.
Only opposite critical points can have equal values. To see this,
write \(X=2\cos\theta\), \(r=k+2\) and use
\(\sin(r\theta)=c\sin\theta,\ r\cos(r\theta)=c\cos\theta\)
at value \(c\). The equations determine \(X^2\), and exclude endpoint
values there. Its derivatives at \(2,-2\) are nonzero. There are
therefore precisely the following singular points of \(B_k\) on the
covering torus.

* \((X,Y)=(2,-2),(-2,2)\), two points.
* \(Y=-X\) with \(X\) a nonzero critical point, giving \(4(k-1)\)
  points after the four lifts of each ordered pair.

On the diagonal the divided difference is regular at a simple critical
zero as a hypersurface equation. Away from the diagonal each listed
point is Morse. The numerator is a difference of two functions of one
variable with simple critical points in the torus parameters, including
at the covering endpoints.

### Even \(a\), odd \(k\)

At each point above the second layer is nonzero. Indeed \(U_{a+k+2}\)
is odd, so evaluating its divided difference at \(X,-X\) amounts to
\(U_{a+k+2}(X)/X\). The endpoint check is immediate. We give details
of why the numerator cannot vanish at a nonzero critical point of
\(U_{k+1}\).

If it vanished, \(\theta\) would be a rational multiple of \(\pi\).
For \(k=1\) there are no such nonzero critical points. Otherwise
\(r=k+2\ge5\). The derivative equation is
\[
                  \tan(r\theta)=r\tan\theta.
\]
Neither tangent is infinite, since \(\cos\theta\ne0\) and the
critical-value equations also give \(\cos(r\theta)\ne0\). Write
\(\theta=b\pi/N\), \((b,N)=1\), \(N\ge3\). This tangent identity holds
for every coprime replacement of \(b\), by applying cyclotomic automorphisms
to its expression in \(e^{2i\theta}\) after cancelling the common factor
of \(i\).

For odd \(N\) take \(b=(N-1)/2\). The resulting tangent has maximum
absolute value among **all** the finite grid tangents. For \(4\mid N\)
use \(b=N/2-1\) with the same conclusion. If \(N=2\bmod4\), take
\(b=N/2-2\), still coprime. The largest possible ratio to its absolute
tangent is
\[
 \cot(\pi/N)/\cot(2\pi/N)
        =2/(1-\tan^2(\pi/N))\le3
\]
since \(N\ge6\). None can accommodate \(r\ge5\). This proves
nonvanishing.

It follows that the critical value starts at order \(a+1\). Each
point costs \(a+1\le h\), with escape exactly for \(k=1\).

### Odd \(a\), odd \(k\)

All exponents \(e_j\) are odd. The full numerator in \(X_i\) is
alternating in the **squares**. Thus the actual character has factors
\[
                   \prod_{i<j}(X_i+X_j).
\]
This is a polynomial divisibility assertion after cancelling the
ordinary Vandermonde. In particular the normalized local function
retains the factor \(X_2+X_3\). At an endpoint pair it has a singular
zero in the two torus variables for every \(t\). At a nonendpoint
Morse point this is a smooth factor, meeting the residual factor
transversely since the limiting zero is Morse and the residual
factor vanishes there. This intersection persists analytically.
Every point thus costs \(h\) and gives escape.

The total contribution of these six facets, dividing the point
counts by \(d\), is \(L_C\).

## Eight signed-sum facets

Use the all-positive facet. Its primitive normal is
\((1,1,1)/d\), so set
\[
 h=H/d,\qquad j=2/d,\qquad
 z_i=t^{-1/d} Z_i,\qquad Z_3=1 .
\]
These coordinates mean \(t=z_3^{-d},\ Z_i=z_i/z_3\).
The effective tangential characters are generated by the two ratios.
There is **no** extra quotient of their point counts. A fractional-power
expression in the ordinary torus coordinates is used only to read the
integral expansion in \(t\).

For a triple \(Z\) put \(V_Z=\prod_{i<j}(Z_j-Z_i)\) and
\[
 A_0=\det(1,Z_i^l,Z_i^m)/V_Z,\qquad
 A_1=\det(Z_i^{-2},Z_i^l,Z_i^m)/V_Z.
\]
After extracting a common unit the actual expansion is
\[
              S=U(t,Z)\left(A_0-t^j A_1+O(t^{2j})\right).
\]
Indeed replacing the smallest positive exponent **1 by \(-1\)**
changes the power in the translated alternant from 0 to **\(-2\)**.
This distinction is essential. Terms divided by \(V_Z\) extend
at coincident coordinates by alternation and the normalized denominator
is a unit there.

### All crossing types of \(A_0\)

Factor as
\[
 A_0=\left(\prod_{i<j}\frac{Z_j^g-Z_i^g}{Z_j-Z_i}\right)
       A_{\rm red}(Z_1^g,Z_2^g,Z_3^g),
\]
where the reduced alternant uses coprime \(l/g,m/g\). Its zero curve
is smooth or empty by the rank-two result, and it is nonzero when
all three arguments agree. The other factors are smooth lines of
nonidentity phase \(Z_j/Z_i\in\mu_g\). There are three types of
singular point.

1. **Two coordinates equal, the other different, all powers equal.**
   There are \(3(g-1)\) ordinary double crossings of two phase lines.
2. **All three coordinates distinct, all powers equal.** There are
   \((g-1)(g-2)\) ordinary triple crossings. The three linear tangents
   are distinct.
3. **One phase line meets the reduced factor.** After scaling and
   reordering write the powered coordinates as \(1,1,w\). Vanishing
   of the reduced alternant means that the third point of the monomial
   curve lies on its tangent at the first. Explicitly
   \[
            l w^{m/g}-m w^{l/g}+m-l=0,\qquad w\ne1.
   \]
   The root 1 is exactly double. The other \(m/g-2\) roots are nonzero
   and simple by coprimality. Thus there are
   \(3(g-1)(m-2g)\) transverse double crossings, allowing \(g\)
   lifts of \(w\). No further point occurs.

Call a phase **opposite** if its ratio is \(-1\). It can occur only
for even \(g\), which forces \(a,k\) odd and \(d=1\). The persistent
full-character factors above now apply too. In the present chart
\(X_i+X_j\) is a unit times \(t^{-1}(Z_i+Z_j)\) near an opposite
pair. Consequently its phase line divides the normalized \(S\)
for every small \(t\).

### Ordinary double crossings

In type 1 the correction \(A_1\) is nonzero unless the unequal ratio
is opposite. Normalize the repeated coordinate to 1. In the confluent
determinant the replacement column distinguishes the third point
through \(Z_i^{-2}\), and the remaining two columns have independent
value and derivative at 1 since \(m\ne l\).

In type 3 subtract the two rows with equal powers. Their replacement
entries differ unless the phase is opposite. The remaining minor
cannot vanish. Otherwise \(w^{l/g}=w^{m/g}\), and the tangent equation
forces both powers to be 1, impossible for \(w\ne1\).

Since these points require \(g\ge2\), we have \(j<h\). Each nonopposite
point therefore costs \(j\) with no escape. At an opposite point a
persistent factor meets the residual factor transversely on the face.
The zero intersection persists and costs \(h\), giving escape.

### Ordinary triple crossings

Use local analytic coordinates \(u=(u_1,u_2)\) centered at a triple
point. The initial term of \(A_0\) is a product \(P(u)\) of three
distinct linear factors. The constant term of \(A_1\) vanishes there.
Up to an overall nonzero scalar the leading expansions in weights
\(\operatorname{wt}(u_i)=j/2,\ \operatorname{wt}(t)=1\) are
\[
                    S=P(u)+t^j L(u)+\text{higher weight}.
\]
The linear form \(L\) is nonzero. Its restriction to any of the three
phase tangents is nonzero except for the tangent of an opposite pair,
where it vanishes. To verify this, keep the indicated phase ratio and
vary the third coordinate. In \(A_1\) subtract the two rows with
common powers. The difference in the replacement column is nonzero
exactly off an opposite ratio, and the remaining two-column determinant
has a simple zero as the third coordinate varies since \(m\ne l\).
The Vandermonde here is nonzero. At most one pair is opposite.

Here \(g\ge3\), so \(h>3j/2\). Solve the two tangent target equations
first. The resulting local algebra is finite free of rank four over
\(\mathbb C[[t]]\). Indeed the two initial derivatives modulo \(t\)
are quadrics with no common projective root, by distinctness of the
three factors of \(P\). The special length is four by their intersection
multiplicity. The two equations and \(t\) form a system of parameters
in a regular local ring, hence a regular sequence. Completeness and
finite special length give finiteness over the parameter ring and
regularity of \(t\) gives freeness.

After finite base change each solution has \(u=t^{j/2}v+\cdots\)
with \(v\ne0\) and
\(\nabla P(v)+\nabla L=0\). A smaller order would require a common
projective root of the two quadrics, and a larger one cannot balance
the nonzero linear perturbation. The use of ordinary instead of
logarithmic tangent derivatives here amounts to an invertible analytic
matrix on the left and bounded combinations of \(t^h\) on the right.
Whenever \(L(v)\ne0\), Euler's identity gives
\(3P(v)+L(v)=0\) and \(P(v)+L(v)\ne0\). The radial numerator then
has order \(3j/2\), with leading coefficient proportional to
\[
                (h-3j/2)(P(v)+L(v)).
\]
This follows by differentiating at fixed \(u\), including the power
\(t^j\). Higher terms from units remain of higher weight.

With no opposite pair, \(L(v)=0\) is impossible since then \(P(v)=0\)
and the tangent lines are all distinct from \(L=0\).
The local cost is \(4\cdot3j/2=12/d\).
Indeed intersecting with the last equation takes the order of its
multiplication determinant on the free rank-four algebra. Over a
Puiseux field this sums all four orders with multiplicities, including
if a leading root is multiple. There is no escaping branch. The same
order contradiction applies with any bounded tangential right sides
times \(t^h\).

With an opposite pair put its line at \(x=0\) in tangent coordinates
\((x,y)\). By linear changes preserving that line the leading scaled
function is
\[
                  x(y^2-cx^2+b),\qquad bc\ne0 .
\]
Its critical equations give four simple points. Two have \(x\ne0\)
and each costs \(3j/2\). The other two have \(x=0,\ y^2=-b\).
They come from persistent intersections. Indeed \(x\) divides the
whole normalized function, and the residual equation along \(x=0\)
has these two simple scaled roots, which lift. The exact critical
value on each such branch is zero. Here \(j=2\), so all scaled lifts
can be taken analytic in \(t\). Their tangent Hessians are \(t\)
times invertible matrices. Replacing zero by target terms \(O(t^h)\)
in the tangent equations moves each point by \(O(t^{h-1})\),
by applying the implicit theorem to the scaled equations divided
by \(t^2\). The radial numerator was zero on the exact critical graph.
Its tangent gradient is \(O(t^2)\) there by the weighted expansion,
so after this displacement it is still \(o(t^h)\), as \(h>3\).
A general last target equation therefore contributes order \(h\)
on each of these two lifts. Total cost is \(2h+6\), and the persistent
intersections give escape.

### Summation and finiteness

Counting every crossing first as nonopposite, one facet costs
\[
 \frac{2}d\,3(g-1)(1+m-2g)
       +\frac{12}d(g-1)(g-2)
       =\frac6d(g-1)(m-3).
\]
For even \(g\) there are \(3(1+m-2g)\) opposite double crossings
and \(3(g-2)\) triple crossings with one opposite pair. Correct their
costs by \(H-2\) and \(2H-6\), respectively. Over eight facets this
is the stated additional term of \(L_A\).

Thus all intersections and all possible boundary limits are accounted
for. The signed-sum facets give escape only for even \(g\), already
a nonproper case from the coordinate facets. The two criteria now
follow. In particular, testing the leading face alone will detect
degree loss but cannot tell whether the affine inverse has missing
limits.

## Independent checks and a failed simplification

The [checker](tools/audit_face_nondegeneracy.py) can be run from
this directory with assertions enabled.

~~~sh
sage -python tools/audit_face_nondegeneracy.py
~~~

First it tests the two rank-two smoothness statements independently
on labels from zero through five by polynomial ideal calculations.
Then it computes the \(\operatorname{Sp}_6\) character using the
weight multiplicities instead of the alternant expansion. For each
row there is a stored list over extensions of \(\mathbb F_{32003}\)
at the unnormalized gradient target \(y=(137,2441,8563)\).
The ordinary torus coordinates \(X_i=z_i+z_i^{-1}\) satisfy
\[
        (X_i^2-4)(\partial_{X_i}\chi)^2=y_i^2.
\]
Every solution recovers \(z_i\) uniquely by
\(2z_i=X_i+y_i/\partial_{X_i}\chi\), since the target entries are
nonzero. The script checks a squarefree parameter, its recovery,
each equation and the invertible Jacobian. Thus the listed distinct
simple points lift to characteristic zero and persist under target
perturbation. These are independent lower bounds meeting the predicted
degrees on the **simply connected torus**. They do not take solver
completeness on trust.

| \((a,k)\) and residue data | Verified simple points | What this tests |
|---|---:|---|
| [(0,1)](tools/face_c3_0_1.json) | 28 | Morse points with escape |
| [(0,3)](tools/face_c3_0_3.json) | 1020 | Finite with coordinate-facet loss |
| [(1,1)](tools/face_c3_1_1.json) | 96 | Persistent crossings |
| [(2,2)](tools/face_c3_2_2.json) | 1248 | Triple crossings without escape |
| [(3,3)](tools/face_c3_3_3.json) | 3360 | Both kinds of triple crossings and both facet types |

To regenerate instead, set MS to an msolve executable and pass
\(\texttt{--generate}\).

An initial argument predicted 120 instead of 96 in the third row.
It treated the first replacement in a translated alternant as
exponent \(-1\). The correct exponent \(-2\) fails to separate
opposite phases. The full alternant retains the factors \(X_i+X_j\)
in precisely the even-\(g\) setting under discussion. Accounting for
those persistent intersections corrects both the local order and
the global degree. The last row tests the repair in the presence
of triple crossings. These computations check the proof internally,
with no external review or claim about the other highest weights.
