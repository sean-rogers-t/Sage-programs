# The two smallest generic degrees in type F4

This is a further project deduction on the geometric inverse sets
in [the F4 classification](F4_CLASSIFICATION_SESSION.md).
There is no claim of priority or external verification.

**Theorem.** Let \(G\) be simply connected of type \(F_4\)
over \(\mathbb C\), in Bourbaki order with the long end first.
For a nonzero dominant integral weight
\(\lambda=\sum_{i=1}^4 d_i\omega_i\), let \(N_\lambda\) be
the generic degree of the Springer–Cayley map of the irreducible
representation of highest weight \(\lambda\). Then
\[
 \begin{array}{c|c}
       \lambda&N_\lambda\\ \hline
       \omega_4 &96\\
       \omega_1 &384\\
       \text{every other nonzero highest weight}&\ge408 .
 \end{array}
\]
The two equalities are earlier computations, respectively
[the minimal calculation](F4_MINIMAL_DEGREE.md) and
[the adjoint calculation](F4_MIXTURE_DEGREES.md) with
\((a,b)=(0,1)\). We prove the uniform lower bound.
The same degrees apply to the ordered torus, the simultaneous
Weyl quotient and the actual group map. Indeed over a regular
semisimple target every group inverse centralizes the target
by equivariance. It lies in the unique centralizing torus.
The Weyl group acts freely on regular targets, so fixing an
ordered target picks a unique representative of each quotient
inverse. We have no sharpness claim for 408.
The theorem concerns irreducible representations.
For instance the direct sums in the adjoint calculation need
not satisfy the same gap.

We use the [Kostant–Michor map](https://arxiv.org/abs/math/0109066)
and its torus description in [Rogers's formula](https://arxiv.org/abs/1701.01538),
up to invertible linear identification. Thus on the torus the
map is \(F=D\chi_\lambda\) for logarithmic differentiation \(D\).
The weight-polytope and character formulas used below are the
usual highest-weight theory and Weyl character formula. We do
not infer the degree from normalized volume, and use no
assumption that every face is nondegenerate.

## 1. A lower bound from exposed facets

Use the actual character lattice \(M\). If a facet of the
weight polytope has primitive outer normal \(e\in M^\vee\)
and positive integral height \(a\), denote by \(f\) its sum
of character terms, with multiplicities. Then \(F_f=Df\)
is dominant. Its log derivative at the identity is
\(\sum_\mu m_\mu\mu\otimes\mu\) over that face, positive
definite on the real log torus because a full facet of
nonzero height spans the weight space. At a general target
a simple preimage gives at least \(a\) distinct simple
preimages because the \(a\)-th roots of unity on the
primitive cocharacter \(e\) act freely and preserve \(F_f\).

In fact we may sum the generic degrees of \(F_f\) over
**any** collection of distinct facets as a lower bound for
\(N_\lambda\). Choose a common general target \(y\) for all
these face maps and the original map. Let \(L\) be a common
multiple of the heights. To solve
\[
                 F(t)=\epsilon^{-L}y
\]
near this facet, put \(t=\epsilon^{-(L/a)e}z\), using the
cocharacter notation. After multiplying the equation by
\(\epsilon^L\), its initial equation is \(F_f(z)=y\).
All other terms have strictly positive integral orders.
Each simple solution lifts by the implicit function theorem.
The valuations \(-(L/a)e\) distinguish different facets and
the leading units distinguish different lifts on each.
The general point of the line lies in the generic finite
étale open since \(y\) was chosen there. Hence all these
solutions count in \(N_\lambda\).

For a stronger lower bound in a face, write \(f\) as the
central radial monomial times its centered angular character
\(H\), using a finite cover for the centering if necessary.
Use \(E=e^\perp\) in the Euclidean realization. The radial
component of \(F_f\) evaluated on \(e\) is \(a f\).
Its angular part divided by \(f\) is \(D_E\log H\). Thus
when \(H\ne0\), each solution of the prescribed angular
log gradient on the quotient torus \(T/e(\mathbb C^\times)\)
gives exactly \(a\) radial choices over a target with nonzero
radial component and the prescribed angular ratio. Indeed a
primitive letter of height one identifies each radial orbit
with \(\mathbb C^\times\), and \(f\) there is a nonzero
constant times its \(a\)-th power. This also preserves local
length for each such radial choice, by elimination of this
one variable. The ratio descends even if \(H\) changes by
a constant sign on the angular cover.

One may bound the generic face degree by the sum of lengths
of isolated solutions of this angular problem at a special
ratio, multiplied by \(a\). A holomorphic map of equal
dimensions is finite locally at an isolated point of a
fiber. After restriction to small disjoint neighborhoods,
nearby general fibers have the same local count with
multiplicities, by finite flatness over the smooth base
(the source is smooth). Intersect this neighborhood with
the Zariski open of general targets for the face. Thus
the special ratios used for different facets need not
coincide. In §5 below we also use a perturbation exhibiting
several simple solutions near a nonisolated set, without
assigning a length to that set.

## 2. Facets and the actual lattices

Write \(\lambda=\sum a_i\alpha_i\). Then
\[
 (a_i)=
 \begin{pmatrix}
   2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2
 \end{pmatrix}(d_i).
\]
The \(i\)-th fundamental coweight is primitive in \(M^\vee\)
and exposes a face of height \(a_i\). The face character
is the character for the retained nodes, up to the central
translation. Indeed all weights are obtained by lowering the
highest-weight vector. A weight of the same height can only
use retained negative roots, and these generate exactly the
irreducible retained module. This face is a facet whenever
every connected component left after deleting \(i\) has a
positive label. The differences of retained orbit points
span each such component by irreducibility of its reflection
representation. The orbit of the normal has size 24 at
either end and 96 at either inner node, by the parabolic
stabilizers of orders 48 and 12 in a Weyl group of order
1152. Distinct nodes give disjoint orbits since each
orbit has just one dominant point.

In orthonormal coordinates use
\(M=\mathbb Z^4+\mathbb Z(1,1,1,1)/2\). With node 4
omitted the normal is \(2e_1\). The angular lattice
\(M\cap E\) is freely generated by \(e_2,e_3,e_4\),
the three B3 vector letters. There is no additional sign
quotient. With node 1 omitted the normal is \(e_1+e_2\).
In the C3 vector frame
\[
 v_1=(e_1-e_2)/2,\qquad v_2=(e_3+e_4)/2,\qquad
 v_3=(e_3-e_4)/2
\]
the angular lattice consists exactly of the integral
triples of even coordinate sum. Indeed
\((p,-p,q+r,q-r)/2\) is in \(M\) precisely for integral
\(p,q,r\) with this parity. Thus the angular torus in the
three vector letters \(x,y,z\) is to be divided by
**simultaneous sign only**. Inversion of the letters
is not included. We work in the cover using
\[
           X=x+x^{-1},\quad Y=y+y^{-1},\quad Z=z+z^{-1}.
\]

## 3. The two end rays

For \(d\omega_4\) use node 1 omitted, with height \(d\).
For \(d\omega_1\) use node 4 omitted, with height \(2d\).
Their angular characters \(H\) have series
\[
  H=[t^d]\frac{b(t)}
       {(1-Xt+t^2)(1-Yt+t^2)(1-Zt+t^2)},\qquad
       b(t)=\begin{cases}
       1&\text{C3},\\
       1+t&\text{B3}.
       \end{cases}
\]
These are the symmetric powers of the six-dimensional
symplectic vector representation and the traceless
symmetric powers of the seven-dimensional orthogonal
vector representation, as in [the ray check](F4_SINGLE_RAYS.md),
§4. We take angular ratio zero, so we need isolated critical
points of \(H\) with \(H\ne0\).

At pins \(x,y,z\in\{\pm1\}\) the log gradient vanishes.
Each ordinary derivative in a variable \(X_i\) multiplies
the series by \(t/(1-X_i t+t^2)\). Consequently at \(+++\)
the value and all three ordinary first partials are
nonzero. At \(++-\) the C3 value has series
\((1-t)^{-2}(1-t^2)^{-2}\), the positive-letter derivatives
multiply this by \(t/(1-t)^2\), and the negative-letter
derivative has series \(t(1-t^2)^{-4}\).
Multiplying each of the three series by \(1+t\) gives
its B3 counterpart.
In particular the values and positive-letter derivatives
are nonzero in either type for every \(d\ge1\).

When all three ordinary derivatives are nonzero the
log Hessian is diagonal and invertible, since the first
log derivative of each \(X_i\) vanishes and its second is
\(\pm2\). For C3 at \(++-\) and even \(d\), the negative-letter
derivative vanishes, but its next ordinary derivative has
series \(2t^2(1+t)^{-2}(1-t^2)^{-4}\), with positive even
coefficient for \(d\ge2\). The first two log equations
set the positive letters identically to 1 near the point.
The third vanishes to order three in the remaining log
coordinate since \(Z+2\) has order two. Its local length
is three. Counting \(+++\) and the three permutations of
\(++-\) gives four different C3 angular points modulo
simultaneous sign. Thus
\[
       N_{d\omega_4}\ \ge\
           \begin{cases}96d&d\text{ odd},\\240d&d\text{ even}.\end{cases}
\]
Only \(d=3\) still needs improvement besides \(d=1\).

For B3 all eight choices work. At \(--+\) the series for
the value, positive derivative and negative derivative are
\[
 (1+t)^{-1}(1-t^2)^{-2},\quad
 t(1-t)^{-1}(1-t^2)^{-3},\quad
 t(1+t)^{-3}(1-t^2)^{-2}.
\]
At \(---\) use \((1+t)^{-5}\) and \(t(1+t)^{-7}\).
Each required coefficient is nonzero by the binomial series.
Hence \(N_{d\omega_1}\ge24\cdot 8\cdot 2d=384d\), as needed.

## 4. Reduction to small C3 characters

Outside those two rays both end facets occur, giving
\[
    N_\lambda\ge24(a_1+a_4)
         =24(4d_1+7d_2+5d_3+3d_4).
\]
If \(d_1(d_3+d_4)>0\), the omitted-2 facet occurs with
\(a_2\ge5\), giving at least \(96\cdot5\) on that orbit
alone. If \(d_2d_4>0\), the omitted-3 facet similarly gives
at least \(96\cdot11\). In the remaining cases we need
only \(a_1+a_4\le16\), so the weight is on the list
\[
 \begin{gathered}
 (0,0,1,b),\quad 0\le b\le3,\qquad
 (0,0,2,b),\quad 0\le b\le2,\qquad(0,0,3,0),\\
 (b,1,0,0),\quad 0\le b\le2,\qquad
 (0,1,1,0),\quad(0,2,0,0).
 \end{gathered}
\]
This is just the displayed linear bound on singleton and
adjacent supports. We improve the count on the C3 orbit,
writing \(c=d_2,\ b=d_3,\ h=d_4\). Let \(r\) be a lower
bound on the number of angular solutions there at a general
ratio, modulo simultaneous sign. It suffices to prove
\[
                 r a_1+a_4\ge17 .                                  \tag{1}
\]
For \(3\omega_4\) alone omit \(a_4\) in (1).

For these small triples use the C3 character polynomial
\[
 H=\frac{\det(U_{k_j-1}(X_i/2))_{1\le i,j\le 3}}
                 {(X-Y)(X-Z)(Y-Z)},\qquad
     (k_1,k_2,k_3)=(3+c+b+h,\,2+c+b,\,1+c)
\]
with \(U_j\) the Chebyshev polynomial of the second kind.
This follows by dividing each sine row in Weyl's formula
by its single-letter sine. It is a polynomial identity,
including at repeated arguments. The next calculations
can be checked by \(U_{j+1}(T/2)=T U_j(T/2)-U_{j-1}(T/2)\).

## 5. Angular solutions for the finite list

Digits in the tables refer to \((c,b,h)\). First use the
following values at \(X=Y=2,\ Z=-2\).

| Triple | \(H\) | \(H_X=H_Y\) | \(H_Z\) |
|---|---:|---:|---:|
| 020 | 10 | 8 | −20 |
| 021 | 10 | 21 | 5 |
| 022 | 28 | 56 | −56 |
| 030 | −15 | −12 | 80 |
| 110 | 10 | 5 | −35 |
| 200 | 20 | 24 | −40 |

Together with \(+++\), these give \(r=4\), enough in
(1). At \(+++\) both the value and the log Hessian are
nonzero, the latter invertible by the same positive
weight-span argument as in §1 on the nontrivial angular
representation.

Next set \(P(T)=H(T,T,T)\) and
\(Q(T)=(H_{XX}-H_{XY})(T,T,T)\).

| Triple | \(P(T)\) | \(Q(T)\) | Choose \(T^2\) |
|---|---|---|---:|
| 003 | \(2T(5T^2-6)\) | \(5T\) | \(2/5\) |
| 012 | \(3(T^2-1)(5T^2+1)\) | \(4\) | \(2/5\) |
| 013 | \(8T^3(3T^2-5)\) | \(10T(T^2+1)\) | \(1\) |
| 100 | \(T(T^2+3)\) | \(-T\) | \(-1\) |

Take one of the two \(T\)'s in each row. Then \(P'=0\)
and \(PP''Q\ne0\) there. The gradient is zero by symmetry
and the Hessian in \(X,Y,Z\) has eigenvalues
\(P''/3,Q,Q\). All angular changes to the letters are
unramified since \(T\ne\pm2\). There are eight lifts at
the chosen \(T\), still distinct on the angular quotient
since \(T\ne0\) and the opposite sign lies over \(-T\).
This gives \(r=8\), enough also for \(3\omega_4\).

For 011 the character factors as
\[
                  H=(X+Y)(Y+Z)(Z+X).
\]
Take \(x=1,\ Y=Z=-2/3\), so \(H,H_X\ne0\). The other two
stationary equations reduce to \(2Y+Z+2=Y+2Z+2=0\)
with invertible Jacobian. All four lifts are simple and
distinct on the quotient because we fixed \(x=1\).
Thus \(r=4\) works.

The last weight is \(\omega_3\), triple 010, with
\[
                      H=XY+YZ+ZX+2.
\]
The point \(X=Y=Z=0\) gives four simple angular solutions
after simultaneous sign, since the Hessian has diagonal
zero and off-diagonal entries one. We need three more.
At \(++-\) the zero angular gradient has a nonisolated
fiber, so merely counting that pin would be invalid.
Instead prescribe \(D_E\log H=t^3(A,B,C)\) in the three
log-letter coordinates with \(ABC\ne0\). Set
\[
                 x=1+tu,\quad y=1+tv,\quad z=-1-t^3w .
\]
Since
\(H=-2+(X-2)(Y-2)+(X+Y)(Z+2)\), division by \(t^3\)
in the log gradient gives a regular system at \(t=0\)
with limit
\[
                     (-u v^2,-u^2 v,4w)=(A,B,C).
\]
Its three distinct solutions satisfy \(u/v=B/A\)
and \(v^3=-A^2/B\), with nonzero Jacobian determinant
\(-12u^2v^2\). Each lifts to a simple solution for small
nonzero \(t\). They remain distinct modulo simultaneous
sign and disjoint from the four classes near \(X=Y=Z=0\),
which persist by the implicit theorem.
Perturbing slightly further if needed gives \(r\ge7\)
at a general ratio. Thus \(r a_1+a_4\ge7\cdot2+3=17\).

This proves (1) throughout the finite list and finishes
the theorem. In particular the adjoint representation
is the unique representation of second-smallest degree
**among irreducible representations of F4**.

## 6. Independent arithmetic and scope

Run `python -B tools/audit_f4_degree_gap.py` with SymPy and
assertions enabled. The [checker](tools/audit_f4_degree_gap.py)
constructs the normals and lattice indices, exhausts the
finite list forced by the inequalities, and computes each
of its C3 characters independently from the Freudenthal
weight-multiplicity recursion. It compares to the
determinantal formula and verifies the small stationary
equations and the perturbation at 010. The run in this session
passed for all 12 retained triples. The analytic lifting
and proof that these angular solutions give a lower bound
on the **original** torus are mathematical arguments in
§1. No assertion about the exact remaining degrees or
the least degree of arbitrary equivariant rational maps
is implied.
