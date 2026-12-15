# Connected-facet polar tests and competing folds in \(F_4\)

This concerns the *number of critical inverse points on a particular
branch* of \(D\chi_\lambda\). It is supplementary to the geometric
permutation-group argument. Sections 1–18 first take \(d_i>0\).
Sections 19–27 extend the specified tests to supports of size
at least two, including orthogonal radial directions. See §28
for the precise division of cases across the proof notes and
for where the intermediate reductions are completed.
Throughout, \(n_i=d_i+1\), and
\((a_i), A, h, S, u, e, p, \delta, v_0\) follow
[the single-face note](F4_SINGLE_FACE_REVIEW.md). All results below are
project deductions. We use the existing vertex and cubic tests, without
claiming a new proof of the tests themselves. A competitor means an
additional critical inverse over a general point of the chosen
nonconical branch, along the Puiseux family in that note.

## 1. Audit of the existing reduction

I reran [the original test](tools/audit_f4_single_face.py). For an
independent check, run

```text
python tools/audit_f4_polar.py
```

This uses the 384 signed permutation matrices and the 768 orthogonal
matrices with all entries \(\pm 1/2\), directly in Euclidean coordinates.
They preserve the 48 roots, hence give the whole group by cardinality
(the diagram has no symmetry). Equivalently, preservation implies the
group can have at most \(24\cdot 48\) elements by considering the orbit
and stabilizer of \(e_1\). The signed permutations and a short-root
reflection in a half-sum generate the full orbit of \(e_1\) and the
signed permutations on the other three coordinates. This also verifies
that the list contains all the Weyl matrices. Pairing transformed
fundamental weights directly with coroots and taking differences in
the simple basis verifies all the deficit, earliest-change and parity
assertions in §§1–3, including both orientations. In particular it
reproduces the counts 96, 192, 144 independently of the word recursion.
The test covers all labels symbolically by linear coefficients.

### Signed plane at the equality of orders

Here is a detail to add in §2 of the single-face argument. With no
denominator wall and \(2q=U\), the gradient of the quartic and the
first quadratics has order at least \(3q\). A **later linear term**
at order \(3q\) must also be considered. The following argument
completes the exclusion.

Use the sine frame in which one first quadratic at order \(2q\) is
the product of the two displacements. In the node-1 frame, all phases
of that new pair are integer multiples of \(\pi\), so \(n_1x,n_1y\)
are multiples of \(\pi\). The old \(n_2x,n_2y\) are multiples of
\(\pi\) and \(n_3x,n_3y\) are multiples of \(2\pi\). A retaining
node 4 has \(n_4x,n_4y\) multiples of \(2\pi\) as well. By the even
coefficients of long labels in any new short label, every term
using only these shifts starts at displacement degree at least two.
In the node-4 frame the analogous assertion follows directly with
phases \((x\pm y)/2\) and the two integral frequencies \(b_2+b_3,b_2\).
In this frame \(n_2,n_3\), a retaining \(n_1\), and a quadratic
\(n_4\) all have integral-\(\pi\) phases. If both ends are
nonretaining, terms using both deficits cost at least \(4q\).
Thus the only possible first linear term through \(3q\) comes from
the opposite end \(j\) with a linear first change, at \(T=n_jp_j\).
The case \(T=2q\) was already excluded by the radial Hessian rows.
If \(2q<T<3q\), it gives a pure angular direction. For \(T=3q\),
write its nonzero angular gradient at that order as \(\ell\) including
the nonzero radial coefficient. All radial gradients have order
strictly greater than \(3q\). The angular gradients through that
order must therefore sum to zero by the root-plane test. In the
opposite radial row of the Hessian applied to the conormal, the
common monomial multiplies this zero sum. The terms from the quartic
and first quadratics have no opposite-end deficit. What remains up
to a common sign is \(n_j\ell(v_Z)\), impossible for general \(v_Z\).
Indeed the projective direction of \(\ell\) is fixed, since the old
quadruple phases form a finite list, and the projection of the normal
is general. A unit in the potential adds only higher terms in this
row (the omitted denominator factors reduce to 1). This justifies
using the quartic-plus-quadratic argument in the remaining case.

### Disconnected facets

In §4, the change \(x\mapsto\xi\) has invertible first derivative,
\(\partial_Z\xi=o(1)\), and bounded second derivatives. The first
mixed-Hessian comparison is invariant under this change because
the gradient has strictly higher order in that comparison.
At \(2q=kp,\ r\ge q\), the deficit test giving zero \(A_2\)
constant up to exponent \(2k-1\) is important. With displacement
weight \(q\), through weight \(4q\) the only possible extras to
\(\xi P+u^k\xi\ell\) are pure linear terms in \(Z\) and radial
constants of order \(4q\). A pure linear term of weight below \(4q\)
would show up before \(3q\) in the \(A_2\) gradient while the
\(A_1\) component has order at least \(3q\). This accounts for
the gradient after coordinate change. In the original radial row,
the extra order bound is \(3q+p\), since the log radial derivative
of \(\xi\) is \(O(u)\). Both \(4q\) and \(3q+p\) exceed \(3q+1\).
For the case of vanishing radial projection of \(\lambda\), the
next vertex coefficient has nonzero pairing generically. Indeed
the log derivative of \(\prod \alpha_i(v)^{a_i/A}\) in a nonzero
fixed direction of \(S\) has a nonzero residue at some wall.
Consequently \(D_0>3q\), as required for the rescaling in §4.

At the rescaled center \(a=M=0\) in the notation of that section,
the entire leading Hessian vanishes. The sole surviving cubic jet is
proportional to \(xP''(z)[Z,Z]\). When \(x=L(Z)\) on \(S\), a root
line or its perpendicular for \(L\) would place \(\lambda\) in a
root plane or on a reflection wall, respectively. This verifies the
squarefree, real essential space hypothesis of the
[cubic obstruction](CUBIC_VERTEX_OBSTRUCTION.md). The exponent on
the new gradient is \(D_0-3q>0\). No assertion about multiplicities
on reduced supports alone is needed in applying that test.

## 2. Critical values and the Kummer bound

I checked the field and length steps of §5 as follows. In the chosen
frame at a **fixed** angular limit, put \(K=\mathbb C(v_0)\) with
the scale of \(v_0\in S\) included. A change from \(\epsilon\) to
\(u\) gives \(\epsilon\sim b u^\delta\). The log \(u\)-derivative
of the character has first term
\(-\lambda(e)b^{-A}u^{-A\delta}\), nonzero since \(\lambda(e)\ne0\).
Thus the first coefficient of the character itself is
\(\lambda(e)b^{-A}/(A\delta)\). Parameter derivatives at fixed \(u\)
are \(F\cdot dZ=o(u^{-A\delta})\). Coefficient derivations extend
across algebraic extensions, so \(b\in\mathbb C^\times\).
The four restricted simple roots on \(S\) are nonzero and pairwise
nonproportional. In the rational function field \(K\), the least
positive power of the limiting support \(P\) in \(K\) is
\[
 N=A/\gcd_i a_i=A/\gcd_i d_i\ge55.
\]
Indeed valuations force divisibility by each reduced denominator
of \(a_i/A\) and the indicated power suffices. The field \(K(P)\)
is a splitting field of \(X^N-P^N\), with group contained in the
roots of unity. Any subgroup of order \(c\) fixes \(P^c\), so
the degree is exactly \(N\).

The substitution \(v_0\mapsto v_S+\sigma\dot Z\) is justified
coefficient by coefficient after clearing fractional powers. For
a field of algebraic parameter functions, a substitution reducing
to the identity lifts uniquely on each finite separable extension
by lifting the chosen simple root of its minimal polynomial. It
then acts by an automorphism on the complete coefficient series
ring, since it fixes the uniformizer and is the identity on each
graded piece. Use the already formed identity
\(DF(v_S+\sigma\dot Z)=\sigma\dot F\) before substitution.
Restricting to \(S\) kills the leading target, hence the approximate
gradient of the fixed polar has order at least
\(\gamma+\delta\), with \(\gamma=a-(A-1)\delta>0\). Its value
has leading term \(b^{1-A}P\,u^\gamma\).

For clarity, one can test the critical-value argument by working
with the finite algebra over the interpolated gradient itself.
For a polar with isolated critical point of length \(\mu\),
the formal graph \(T=\partial_Z L\) has source \(K[[t,Z]]\)
after \(u=t^m\). Completeness gives a finite module over
\(K[[t,T]]\) by lifting a basis modulo \((t,T)\). Those parameters
form a regular sequence in the source, so the Koszul complex gives
vanishing first Tor against the residue field. Applying Nakayama
to the relations of the lifted basis yields freeness of rank
\(\mu\). At \(T=\tau T_*(t)\) for the approximate gradient, the
coefficients of the characteristic polynomial of \(L\) belong to
\(\overline K[\tau][[t]]\). On every Puiseux solution the derivative
in \(\tau\) of \(L\) is \(\tau T_*(t)\cdot \partial_\tau Z\).
The coordinates have positive order since their reductions are
nilpotent. The derivative is therefore of order strictly greater
than \(m\gamma\). Each root of the characteristic polynomial,
including multiplicities, has coefficients through that order
independent of \(\tau\). In its evaluation at \(t^{m\gamma}X\)
the leading coefficient is consequently a nonzero polynomial in
\(X\) unchanged at both specializations. It is defined over \(K\)
at zero and vanishes at \(b^{1-A}P\) at one. Thus \(\mu\ge N\).
This argument permits singular critical schemes. With a fixed
rescaling of angles one uses the first nonconstant coefficient
in the gradient equations and includes the lengths at *all*
conjugate centers, as in §5. A center depending on the general
normal cannot simply be treated as constant.

## 3. A projective test for the connected facets

Let \(H_m\) be the initial homogeneous angular term of the face at
a fixed center of multiplicity \(m\ge3\), in the three orthogonal
angular displacements. Suppose its projective plane curve is
reduced and has no point of multiplicity three or more. Then a
necessary condition for competition is
\[
                  (m-2)^3\ \ge\ N .
\]
In particular, all such centers of multiplicity at most five are
excluded. At multiplicity six the same conclusion holds for
\(N>64\). The only primitive positive label vectors with \(N\le64\)
are \((1,1,1,1),(1,1,1,2)\), by the explicit formula for \(A\).

**Proof.** The projection from \(S\) to the orthogonal angular
space is an isomorphism because \(\lambda(e)\ne0\). The initial
polar is \(D_vH_m\) up to scalar, with \(v\) general. If the polar
is projectively singular at \(z\) over \(\overline{\mathbb C(v)}\),
then \(D_vH_m(z)=0\) and its gradient in \(z\) vanishes.
Differentiating the value with respect to the three normal
parameters forces \(\nabla H_m(z)=0\). Reducedness leaves only
finitely many projective points, so we can take \(z\) constant.
The polar gradient then requires \(H_m''(z)v=0\), impossible at
a point of multiplicity exactly two. Thus the three gradient
initial forms of degree \(m-2\) have only the origin as common
affine zero. They form a homogeneous regular sequence. Lifting
to the series ring preserves length, since every homogeneous
relation is generated by Koszul relations, which lift to exact
relations of the three series. The Hilbert series
\((1+t+\cdots+t^{m-3})^3\) gives length \((m-2)^3\), and §2 applies.
This test uses the actual angular order **after** Weyl division.

## 4. Aligned sine bases on the two connected facets

Here is a further exclusion, including a case where the critical
length in §2 is infinite. In a connected facet put
\[
 E=(n_1+n_2+n_3/2,n_2+n_3/2,n_3/2)\quad(B_3),\qquad
 E=(n_4+n_3+n_2,n_3+n_2,n_2)\quad(C_3).
\]
Take angular coordinates \(\xi_i+X_i\) with sine numerator
\(\det(\sin(E_j(\xi_i+X_i)))\); these are ordinary local logarithmic
coordinates up to a constant scalar. We call the bases *aligned* if
all nine sines at the center vanish and
\((\cos(E_j\xi_i))\) has rank one. In particular these centers are
fixed, since there are only finitely many on a finite angular cover.
The angular numerator there has order nine.

**Claim.** A competing inverse cannot limit to aligned bases on
either connected facet when the angular Weyl denominator is a unit.
The proof occupies §§4–8. No assumption on the sizes of the positive
labels is made. The degree-nine initial form has projective triple
and quadruple points, so just applying §3 would leave the claim open.

### Transformation of all radial terms

Denote the omitted node by \(j\), put \(h_1=n_j\), and put
\(s=n_4/2\) for \(B_3\), \(s=n_1\) for \(C_3\).
Write \((X,Y,Z)\) for the three displacements. Up to one common
analytic unit the full character, after removal of the radial
monomial, is the leading signed determinant plus signed determinants
at positive powers of \(u\). The first power is \(h_1\), attained
only by the simple reflection at \(j\); its new frequencies are
\(E+(s,s,s)\). To control the higher terms one must check the signs
of the *retained* labels as well. The independent Euclidean
enumeration above gives the following facts for the 24 representatives
in each case.

* In \(B_3\) the doubled new frequencies have even coefficients
  on \(n_1,n_2\), and the three coefficients on \(n_3\) have common
  parity. At an aligned point \(n_1,n_2\) have constant signs
  \(e^{i n_k\xi_l}\) across the three rows, and \(n_3/2\) has
  integral-\(\pi\) phases. Thus the retained phases can be
  eliminated by row and column signs.
* In \(C_3\) the new frequencies have integral coefficients and
  the three coefficients on \(n_2\) have common parity. Here
  \(n_3,n_4\) have constant signs across rows, and \(n_2\) has
  integral-\(\pi\) phases. The same elimination applies.
* In units of \(s\), the absolute shifts contributed by the omitted
  label, sorted, are \((0,0,0),(0,0,2),(1,1,1)\) with counts
  2, 6, 16. One may reverse whole frequencies to make these
  shifts nonnegative, allowing the corresponding sine column sign.
  The resulting frequencies have distinct nonzero absolute values.

Consequently after these harmless signs, with \(S_i=\sin(s\xi_i)\)
and \(C_i=\cos(s\xi_i)\), a term of the third kind has rows
\[
 S_i\cos(K_l X_i)+C_i\sin(K_l X_i)
\]
for its signed frequencies \(K_l\). A term of the second kind
has just one such column with the **double** phases and two pure
sine columns. A term of the first kind has three pure sine columns.
Let
\[
 P_9=XYZ(X^2-Y^2)(Y^2-Z^2)(Z^2-X^2).
\]
A pure sine determinant is divisible by \(P_9\) with nonzero
constant quotient, by the powers \(1,3,5\) and distinct squared
frequencies. A term with one shifted column starts at degree at
least four, by the two pure sine columns. The first change has
the following alternatives, up to nonzero scalars.

1. If all \(S_i=0\), all determinants retain \(P_9\).
2. If all \(C_i=0\), the first change starts with
   \(P_6=\prod_{\rm cyc}(X^2-Y^2)\), from powers \(0,2,4\).
   All terms retain \(P_6\), since the double phases give constant
   signs across the rows.
3. If only \(S_1\ne0\), the first change starts with
   \(P_4=YZ(Y^2-Z^2)\), from powers \(0,1,3\).
   These coefficient rows are independent because the first
   changed frequencies are positive and distinct. All terms retain
   \(P_4\) by oddness and alignment in the last two rows.
4. Otherwise the first change starts with
   \[
      P_3=c_1X(Y^2-Z^2)+c_2Y(Z^2-X^2)+c_3Z(X^2-Y^2),
      \qquad c_i=C_i S_j S_k
   \]
   for the other indices \(j,k\). This follows from powers \(0,1,2\);
   at least one \(c_i\) is nonzero. Every term vanishes identically
   on each coordinate axis and each signed diagonal
   \(X=\pm Y=\pm Z\). For the axes the two rows at zero are
   dependent. On signed diagonals the third kind has row span of
   dimension at most two, and the second kind has proportional
   pure sine columns.

These assertions concern the whole character. In the last case,
if after changing coordinate signs the \(c_i\) are all equal
and nonzero, the \(C_i/S_i\) agree in that frame. Then every
term retains the ordinary Vandermonde
\(V=(X-Y)(Y-Z)(Z-X)\). Indeed the third kind has equal phase
ratios, and the double phases in the second kind are the same.

### Leading tests used below

Here use the **orthogonal** angular frame and orders relative to
\(u\). Put \(f=u^a\chi\) and \(D=a-A/p>0\). The radial evaluation
\(\lambda(e)\ne0\) and logarithmic differentiation along the arc
give \(f\sim c u^D\) with \(c\ne0\). Thus
\[
                 \nabla_{X,Y,Z}f=O(f).                         \tag{7}
\]
The angular conormal \(v\) is general in three dimensions. In the
Hessian test the angular block is \(f''\) and a mixed radial
derivative applies \(a-u\partial_u\) to an angular derivative,
up to a common sign convention. It therefore preserves a term's
radial order. For example at common angular scale \(u^q\), if the
leading rescaled potential is \(u^w G(z)\), where
\(z=\lim u^{-q}(X,Y,Z)\), then
\[
                 \nabla G(z)=0,\qquad G''(z)v=0.                \tag{8}
\]
Indeed the angular gradient would otherwise have order \(w-q\),
and the angular Hessian has order at least \(w-2q\) while mixed
terms start no earlier than \(w-q\). An identically zero displacement
gives \(f=0\) in all four alternatives.

For the anisotropic arguments we also use the following two elementary
observations.

* A fixed product of homogeneous linear factors in transverse
  displacements \(B\), times a unit with bounded logarithmic
  \(B\)-derivatives on a rescaled chart, cannot satisfy (7) as
  \(B\to0\) on that chart. Contract the gradient with \(B\);
  the log derivative is the positive degree plus \(o(1)\).
  Derivatives in rescaled coordinates must be even smaller than
  (7) requires in the original frame.
* Suppose the leading potential on a chart of scale \(u^q\)
  vanishes at the moving center to order at least three in chart
  variables. For the cubic test, also suppose the jet there starts
  with a cubic of the required fixed type. More generally, at
  different scales \(u^q,u^r\) with \(r>q\), use the following
  criterion: the leading chart potential at order \(w\) has
  value zero, its first and second derivatives in the smaller
  scale variables vanish there, and its cubic in those variables
  passes the test. Then \(D>w\). Recenter all four log directions
  at the actual competitor and scale them *all* by \(u^r\)
  (by \(u^q\) for equal scales), dividing \(f\) by \(u^w\)
  with its radial monomial fixed at the moving point. The radial
  variations only multiply coefficients by units tending to one
  and perturb radial powers by higher orders. Variations of the
  larger-scale coordinate go to zero in its chart. Thus the
  limiting quadratic vanishes, the stated cubic survives, higher
  jets are bounded and the gradient exponent in vertex units
  becomes \(p(D+r-w)>0\). One may replace \(u^r,u^w\) by the
  corresponding powers of \(\epsilon\) since the cubic changes by
  a common scalar. These changes are invertible over the Puiseux
  field, so the repeated-pullback input of the cubic obstruction
  applies. In every use below the cubic is a product of independent
  real forms or a squarefree binary cubic on a fixed real plane.
  Projection from \(S\) onto the full angular space is an
  isomorphism.

## 5. Largest angular scale, and two simple ties

Let \(q>0\) be the minimum displacement order in \(u\), with
\(z\ne0\) the leading point. Case 1 of §4 is impossible by (7)
and the Euler identity for \(P_9\). In the other cases write
\(r_0=6,4,3\) respectively. The competing orders are \(9q\)
and \(h_1+r_0 q\). No further term can enter this comparison
by the divisibilities and degree bounds in §4.

When \(9q>h_1+r_0 q\), in cases 2 and 3 the exact common factor
\(P_{r_0}\) has remaining factor a unit after rescaling and removing
its power of \(u\), even at \(z\). This violates (7). In case 4,
the Hessian equation in (8) is \(P_3''(v)z=0\) by symmetry of the
third derivative. The determinant polynomial of \(P_3''(v)/2\)
is nonzero unless \(c_1^2=c_2^2=c_3^2\). Indeed its coefficients
at \(v_1^3,v_1v_2^2\) are
\(c_1(c_2^2-c_3^2),c_1(c_1^2+c_2^2-2c_3^2)\);
relabel to take \(c_1\ne0\). In the exceptional case sign changes
give the ordinary Vandermonde as exact factor with remaining
rescaled unit. Again use (7).

Now suppose \(9q=h_1+r_0 q\), first in cases 2 and 3. After
constant normalization the leading polynomial is
\[
          G=P_{r_0}(Q+c),\qquad c\ne0,\qquad
          Q=XYZ\ \text{or}\ X(X^2-Y^2)(X^2-Z^2)
\]
respectively. On just one line of \(P_{r_0}\) in the projective
plane, (8) requires \(Q+c=0\). At such a point the gradient of
\(Q\) is nonzero by homogeneity. The Hessian is proportional to
\(d\ell\otimes dQ+dQ\otimes d\ell\) for the vanishing linear
factor \(\ell\). It cannot kill \(v\), since \(\ell(v)\ne0\)
(apply the equation first to \(v\), then to an arbitrary argument).

At a multiple point of \(P_4\) the point is on the \(X\)-axis.
At a multiple point of \(P_6\) the point is on a coordinate axis
or a signed diagonal. On the axes for \(P_6\), \(Q=0\) and the
nonzero nodal Hessian has fixed direction up to scalar, impossible.
In the remaining cases \(P_{r_0}\) is a homogeneous transverse
product times a unit. If \(Q+c\ne0\) use the transverse Euler
test. If \(Q+c=0\), the exact quotient by the common transverse
product has nonzero derivative in the direction of the line
through \(z\), by \(\deg Q\cdot Q(z)\ne0\). Its logarithmic
derivative in that direction is unbounded on the rescaled chart,
again violating (7).

Off the arrangement, (8) gives \(9Q+r_0 c=0\). In either case
there are only finitely many possibilities for \(z\):

* For \(P_6\) the logarithmic derivative in each variable is
  \(X_i\partial_i\log P_6=2\). Writing
  \(J(t)=\prod(t-X_i^2)\) gives \(tJ''-2J'=0\) at all three
  distinct squared coordinates, hence identically. Thus
  \(J=t^3+\text{constant}\), with constant fixed by \(XYZ\).
* For \(P_4\), put \(a'=Y^2/X^2,\ b'=Z^2/X^2\). The equations
  in \(X,Y\) give
  \[
   5-3(a'+b')+a'b'=0,\qquad
   1+\frac{2a'}{a'-b'}+\frac{8a'}{5(1-a')}=0 .
  \]
  The first gives \(b'=(3a'-5)/(a'-3)\), and the second after
  this substitution is nonidentically zero (test \(a'=0\)).
  The fixed nonzero value of \(Q\) fixes the scale up to finitely
  many choices.

None of these points has \(G''(z)=0\), since
\(G''(z)z=-(9-r_0)c\nabla P_{r_0}(z)\ne0\). This contradicts
generality of \(v\).

## 6. The tie with a cubic

Here \(6q=h_1\) and \(G=P_9+P_3\), absorbing constants into
the coefficients of the latter.

### Critical points away from the arrangement

There are only finitely many. Otherwise on a curve of critical
points \(3P_9=-P_3\ne0\). Its projective image is still a curve,
since this equation fixes the scale up to six choices. On the
image \(P_9/P_3^3\) has zero differential by stationarity, hence
equals a nonzero constant \(\nu\) in characteristic zero. Thus
\(P_9-\nu P_3^3\) and its gradient vanish along that projective
curve, including its closure. Meet the closure with a coordinate
line, say \(Z=0\). There \(P_3=0\), so we are at a multiple point
of \(P_9\). A double point is impossible: its transverse quadratic
is the product of distinct lines, so the dehomogenized gradient
of the difference has a simple isolated zero there. The remaining
points on \(Z=0\) are coordinate axes.

At such a point use dehomogenized coordinates \((Y,Z)\) near
\((1,0,0)\), relabeling if necessary. On a branch of the curve
let the smaller order of \(Y,Z\) be \(b>0\). The order of the
transverse gradient of \(P_9\) is \(3b\), since its quartic is
squarefree binary. If \(P_3\) has no linear term the gradient of
its cube has order at least \(5b\), impossible. Otherwise the
gradient equation forces \(\operatorname{ord}P_3=3b/2\). Apply
the transverse Euler operator \(Y\partial_Y+Z\partial_Z\).
For \(P_9\) the logarithmic result tends to 4 by its exact
quartic factor and a unit. For \(P_3^3\) it tends to 3 since
terms beyond the linear have order at least \(2b\). This is a
contradiction and proves finiteness. As before,
\(G''(z)z=6\nabla P_9(z)\ne0\), so no such point satisfies (8).

### Points on the arrangement

Necessarily \(P_3=P_9=0\). At a simple projective point of
\(P_9\), either the restriction of \(P_3\) to that line has only
finitely many zeros, giving finitely many possible directions
and scales by the gradient equation, or the line divides both.
The former is excluded by \(G''(z)z\ne0\). In the latter case
use the same simple-factor Hessian test as in §5: the remaining
factor has nonzero radial derivative by the distinct degrees
and the nonzero quotient of \(P_9\) there.

At a double point take \(z=(t,t,0)\) up to relabeling and signs.
The condition \(\nabla P_3(z)=0\) forces \(c_1=c_2=0\).
The leading sum then factors as
\[
           Z(X^2-Y^2)\big[c_3-XY(Y^2-Z^2)(X^2-Z^2)\big] .
\]
A nonzero bracket gives a fixed nonzero Hessian up to scalar.
If the bracket vanishes, its linear part is a nonzero multiple
of \(dX+dY\). The initial cubic at this point has three
independent real factors, so the equal-scale cubic test of §4
excludes the point. At a coordinate axis \(z=(t,0,0)\) the
gradient forces \(c_2=c_3=0\); the cubic supplies a fixed
nonzero transverse Hessian, since \(P_9\) has order four there.

At a signed diagonal choose signs giving \(z=(t,t,t)\).
The gradient forces \(c_1=c_2=c_3\ne0\). There is an exact
ordinary Vandermonde factor in the full potential, not just
the leading sum, by §4. The leading quotient is a nonzero
constant plus a scalar times \(XYZ(X+Y)(Y+Z)(Z+X)\). Apply
the transverse Euler test if the quotient is nonzero, or the
derivative along the diagonal if zero, exactly as in §5.

## 7. Before the tie

Now \(9q<h_1+r_0 q\). By (8) the leading point \(z\) of \(P_9\)
is on an axis or a signed diagonal: at any of its finitely many
projective double points the Hessian is fixed nonzero up to
scalar. Let \(T\) be a coordinate along the line through \(z\),
\(B\) two transverse displacements, and \(r>q\) their minimum
order. Then \(\operatorname{ord}T=q\), and locally at this scale
the original term is a unit times
\[
                T^{9-d} R_d(B)
\]
where \(R_d\) is the transverse quartic \(YZ(Y^2-Z^2)\)
on an axis (\(d=4\)), or the transverse Vandermonde cubic
on a signed diagonal (\(d=3\)). Here the unit is regular and
nonzero in \(B/T,T,u\) near zero. Both binary forms have
nonvanishing gradient off the origin, and their Hessians at
nonzero arguments cannot kill a general transverse normal.
For the quartic use \(Y\pm iZ\), where it is a difference of
fourth powers; the cubic has the analogous split in orthonormal
coordinates on the sum-zero plane.

If the first change retains the whole transverse factor in all
terms, the leading quotient stays a unit after rescaling by
\(u^q\), since it is already a unit there for the leading
determinant divided by the factor. This covers the signed
diagonals for \(P_6\), the \(X\)-axis for \(P_4\), and the
signed diagonals where the gradient of \(P_3\) vanishes.
Use the Euler test. In each other case both the original
term and all changes vanish identically on the line, so
\(r<\infty\) by (7) and \(f\ne0\).

Whenever the first change has nonzero transverse gradient
there, the two possible first orders of transverse gradient
are
\[
                 (9-d)q+(d-1)r,\qquad h_1+(r_0-1)q .
\]
Each has a nonzero coefficient by the binary and linear tests.
All potential terms have strictly higher order than the lesser
of these (each contains a transverse factor), so (7) forces
equality. In the transverse Hessian the first term now gains
\(r\) in order whereas the changed terms gain at most \(q\).
The original transverse Hessian must therefore kill the general
transverse normal, impossible. This covers the other axes and
all diagonals for \(P_4\), the diagonals with nonzero gradient
for \(P_3\), and its axes with nonzero gradient. All mixed
directions used in this comparison gain at most \(q\), since
they differentiate in \(T\) or in the radial log variable.

## 8. Axes with vanishing changed gradient

Use \(T=X\), \(B=(Y,Z)\), and \(R_2=Y^2-Z^2,\ R_4=YZR_2\).
For \(P_6\) all terms retain \(R_2\). The competing transverse
Hessian orders are \(5q+2r,\ h_1+4q\), from \(X^5 R_4\)
and \(u^{h_1}X^4 R_2\), with nonzero coefficients. Unequal
orders contradict the general transverse normal, so they tie.
The leading transverse gradient must then vanish by (7).
In \(Y+iZ,Y-iZ\) the sum is diagonal, so its Hessian killing
a general transverse normal means both entries vanish.
The two derivatives of each \(a y^4+b y^2\) cannot vanish
together away from zero. This excludes the tie.

For \(P_3\) the case left has \(c_1\ne0,\ c_2=c_3=0\).
The first changed quadratic in \(B\) is proportional to
\(u^{h_1}X R_2\). We need the order of **linear** terms as well.

* If \(S_1=0\), then \(S_2S_3\ne0\). For a triple-shift term,
  the rows at zero in positions 2 and 3 are multiples of the
  vector of ones, and their derivatives are multiples of the
  frequency vector. The first row is pure sine, so its linear
  part in \(X\) contributes zero to either transverse derivative.
  These derivatives thus start at \(X^3\), and in the first change
  their coefficients there are proportional to
  \((C_2S_3,-C_3S_2)\) by independence of the powers \(0,1,3\).
  For a double shift in one column the two pure sine columns also
  force at least \(X^3\) in either derivative.
* If \(S_1\ne0\), then \(C_2=C_3=0\). Every triple-shift term
  has even transverse rows, and every single-column double shift
  has zero sine phase in both transverse rows. Thus there are
  no linear terms. This also holds in the previous case if
  \(C_2=C_3=0\).

The possible leading transverse Hessian orders are \(5q+2r\)
and \(h_1+q\). Mixed derivatives of a linear term start no
earlier than \(h_1+2q\), and no other mixed derivative can lead.
The Hessian test therefore forces
\[
                    5q+2r=h_1+q.
\]
A nonzero linear term has gradient order \(h_1+3q\), whereas
the two displayed orders give gradient order \(h_1+q+r\).
If \(r>2q\) a nonzero linear term would lead alone, impossible
by (7); if \(r<2q\), or there is no such term, the diagonal
quartic-plus-quadratic argument applies again.

Finally let \(r=2q,\ h_1=8q\) and rescale \(X\) by \(u^q\),
\(Y,Z\) by \(u^{2q}\). The whole potential at order \(13q\)
is, in chart variables,
\[
              G=A_0+B_0+C_0
               =aX^5R_4+bX R_2+X^3 L(Y,Z)
\]
with \(ab\ne0\) and \(L\) linear. Its transverse and longitudinal
gradients vanish by (7). Its transverse Hessian is zero by the
diagonal argument. The two Euler equations and the transverse
second derivative in the displacement direction give
\[
  4A_0+2B_0+C_0=0,\qquad
  5A_0+B_0+3C_0=0,\qquad
  12A_0+2B_0=0 .
\]
Thus all three values vanish. In particular \(Y=\pm Z\ne0\)
at this point. The transverse cubic comes solely from \(R_4\)
translated to this direction. In split coordinates it is a
sum of two nonzero cubes, hence squarefree, with fixed real
essential plane and fixed direction up to scalar. The two-scale
cubic test of §4 applies. This finishes the exclusion at all
aligned bases with angular denominator a unit.

## 9. Extension through all angular denominator walls

**Stronger claim.** Aligned sine bases cannot give a competitor on
either connected facet, including angular Weyl walls.

Let \(B\) be the product of pinned angular root factors through the
center, \(d=\deg B>0\). Up to scalar each is a distinct one of the
nine factors of \(P_9\). The angular numerator of **every** radial
term has \(B\) as an exact divisor by the angular Weyl denominator
identity. In particular \(B\) divides the first changed homogeneous
term. In the fully retaining case the potential is \(P_9/B\)
times a unit, and either (7) fails or the face value is nonzero.
Otherwise set
\[
 P=P_9/B,\quad R=P_{r_0}/B,\quad M=9-d,\quad l=r_0-d,\quad
 g=M-l=9-r_0 .
\]
Then \(f=P U+u^{h_1}W\), with \(U\) an analytic unit and
\(W(0,\cdot)\) starting with \(R\) up to scalar. In fact **every**
coefficient of \(W\) has angular order at least \(l\), by §4
and division. For \(r_0=4,6\) we have \(W=R\) times a unit.
Here \(U,W\) include the full common denominator unit. The initial
face term \(P U\) and the remainder \(u^{h_1}W\) separately are
invariant under the pinned reflections: the leading angular
quotient is invariant and the remaining denominator factors come
from positive roots outside the Levi, permuted by its Weyl group.
The actual angular derivative of \(f\) in each pinned normal
direction must have order \(D\) by regularity of \(\lambda\).

### A unit after division

Suppose \(l=0\), so \(W\) is a unit and \(M\ge3\). If the
displacement vanishes identically, all pinned derivatives vanish,
impossible. Otherwise \((M-1)q\le h_1\) is necessary: for a
strict reverse inequality \(D=h_1\) and each pinned derivative
is \(o(u^{h_1})\) by the invariance of \(W\). Thus
\((M-2)q<h_1\). The angular Hessian test gives \(P''(z)v=0\).
This alone forces \(z\) to be a projective point of multiplicity
at least three of \(P\). Indeed the argument in §3 differentiating
\(D_vP(z)=0\) gives \(\nabla P(z)=0\), then the finite list
of projective singular points gives \(P''(z)=0\). This reasoning
allows \(z\) to vary with \(v\) initially.

At such a point the transverse initial form is a product of
\(m=3\) or 4 distinct lines. A quartic here is the entire axial
quartic, and a cubic can be any squarefree binary cubic. Both
have the binary Hessian exclusion used in §7. With \(T\) along
the line, \(r>q\) transverse order, the original term's first
possible transverse Hessian order is
\[
                       (M-m)q+(m-2)r .
\]
If smaller than \(h_1\), the binary Hessian test is impossible.
Otherwise the original term has value and gradient of order
strictly greater than \(h_1\) (also if \(r=\infty\)).
Thus \(D=h_1\) and every pinned derivative is again too small.
This proves the unit case.

### Away from equality of orders when \(l>0\)

If \(gq>h_1\), an exact common \(R\) gives the Euler exclusion
for \(r_0=4,6\). For \(r_0=3\) the remaining degree \(l\) is
one or two; the nonzero linear gradient or the fixed nonzero
quadratic Hessian excludes a competitor. If \(gq<h_1\), the
leading point must again have multiplicity \(m\ge3\) on \(P\).
Use \(T,r\) as above.

* If \(R(z)\ne0\), the original transverse Hessian order must
  be at least \(h_1+(l-2)q\), by the binary test. Thus the
  original value has order strictly higher than \(h_1+lq\) and
  its longitudinal derivative has order strictly higher than
  \(h_1+(l-1)q\). The longitudinal derivative of the changed term
  attains that latter order since \(lR(z)\ne0\), contradicting
  (7). Infinite transverse order gives the same contradiction.
* If \(R(z)=0,\ \nabla R(z)\ne0\), use the gradient and Hessian
  comparison of §7 with \(9,d,r_0\) there replaced by \(M,m,l\).
  Even if a higher change no longer vanishes on the line after
  division, its value has order strictly higher than \(h_1+lq\),
  so cannot affect the comparison. Infinite transverse order
  would give the changed gradient alone.
* For \(r_0=4,6\) the remaining case of transverse order at least
  two in \(R\) either retains the entire transverse product, or
  is the \(P_6\) case on an axis with neither incident diagonal
  removed. In the latter situation the removed denominator is
  nonzero at the leading point. It contributes the same factor
  \(u^{-dq}\) times a rescaled unit to both terms of the transverse
  comparison in §8, leaving the argument unchanged.
* For \(r_0=3\), a multiple point of \(R\) on a signed diagonal
  requires \(\nabla P_3=0\) there. Thus the signed coefficients
  coincide, giving the exact transverse Vandermonde of §4.
  Since \(B\) divides this Vandermonde, the whole surviving
  transverse product is retained, so the rescaled unit test
  of §7 applies. At an axis the displayed \(P_3\) has order at
  most two. A remaining multiple point of \(R\) there therefore
  requires \(d=1\) and no denominator line through \(z\).
  Take the \(X\)-axis. Here \(P_3\) is proportional to \(X(Y^2-Z^2)\)
  and \(B=X\). The transverse comparisons of §8 are unchanged
  apart from a common \(u^{-q}\) factor. At the last tie the
  leading potential is \(G/X\) with \(G\) as there. Its longitudinal
  Euler equation now reads \(4A_0+2C_0=0\). Together with
  \(4A_0+2B_0+C_0=12A_0+2B_0=0\), it still forces all three
  values to vanish. The same binary cubic test applies.

## 10. Equality of orders on a denominator wall

Let \(gq=h_1,\ l>0\). We use (8) at the rescaled leading
polynomial \(G=P+cR\), with \(c\ne0\). Two finiteness arguments
will be useful. The phrase "off the arrangement" here means
\(P(z)\ne0\), even if a removed line passes through \(z\).

### The cases \(r_0=4,6\)

Up to harmless signs \(G=R(Q+c)\), with \(Q\) as in §5.
The exact common factor \(R\) gives the same exclusion at its
simple points. At any multiple projective point, write \(R\)
locally as the product of its incident lines times a unit. The
transverse Euler test applies if \(Q+c\ne0\), and the longitudinal
derivative test applies otherwise. These arguments also cover
the point where all remaining lines of \(R\) meet.

With \(R(z)\ne0\) we have \(M Q+l c=0\) by stationarity.
An infinite critical set would give a projective curve along
which the log differential of \(R^g/Q^l\) vanishes and this
ratio is a nonzero constant. Indeed the scale is fixed up to
\(g\)-th roots. Meet its projective closure with \(X=0\).
This point has \(Q=R=0\). Applying the local Euler operator in
a dehomogenized chart gives
\[
                   g\,\operatorname{mult} R
                      = l\,\operatorname{mult} Q,                \tag{9}
\]
because both are products of lines times units at the point.

For \(Q=X(X^2-Y^2)(X^2-Z^2)\), the multiplicity of \(Q\)
on \(X=0\) is one or three, and \(R\) has multiplicity one
there at any zero. Since \(g=5,\ 1\le l\le3\), (9) is impossible.
For \(Q=XYZ\), when \(Y,Z\) are nonzero the only vanishing factor
of \(R\) is independent of \(X\). Thus \(X\partial_X\log R\to0\)
while \(X\partial_X\log Q=1\), impossible. At either coordinate
axis on \(X=0\), \(Q\) has multiplicity two and \(R\) at most
two. The only possible equality in (9) has \(l=3\) and
\(\operatorname{mult}R=2\). But three pinned factors among
the six diagonals must include one from each coordinate pair.
Indeed a pinned diagonal is a signed equality of phases modulo
\(2\pi\); signed equality is transitive, and a doubled equality
within a triple forces all six. Thus for \(l=3\) the remaining
three also include one from each pair and the axial multiplicity
is one.

It follows that there are finitely many critical points with
\(R(z)\ne0\), all with \(G''(z)z=-gc\nabla R(z)\ne0\).
This contradicts (8).

### The case \(r_0=3\)

Here \(l=1,2\) and \(M=l+6\). We first show finiteness of
critical points off \(P=0\). Choose a line of \(P\) on which
every multiplicity \(m\) of \(P\) satisfies \(ml<M\). For
\(l=1\), any works since \(m\le4\). For \(l=2\) choose \(X+Y=0\)
after relabeling and sign changes so the removed line is
\(X=0\) or \(X-Y=0\). Its only original quadruple point lost
that removed factor.

As in §6, an infinite critical set would give a projective curve
along which \(P^l/R^M\) is a nonzero constant with vanishing
log differential. At a branch above a point of the chosen line,
both \(P,R\) vanish. Let \(b>0\) be the smaller local coordinate
order in a projective chart. If no incident line has greater
order, then \(\operatorname{ord}P=mb\), while
\(\operatorname{ord}R\ge b\), impossible. Otherwise exactly one
line has order \(w>b\); use it as local coordinate \(y\).
The quantity \(y\partial_y\log P\) tends to 1. Consequently
\(y\partial_y\log R\) tends to \(l/M\ne0\), forcing
\(\operatorname{ord}R\ge w\). But the ratio gives
\[
           \operatorname{ord}R=\frac lM((m-1)b+w)<w .
\]
This proves finiteness. Moreover \(G''(z)z=g\nabla P(z)\ne0\)
there. At a simple projective point of \(P\) with \(R=0\),
the same finite-direction or simple-factor argument as in §6
applies.

At any multiple point of \(P\), stationarity forces
\(\nabla R=0\), so only \(l=2\) needs consideration. If the
removed line is \(X=0\), then \(R\) is proportional to
\(Y^2-Z^2\), whose unique singular direction is the \(X\)-axis.
The quartic there contributes no Hessian, and the quadratic
contradicts (8). Otherwise the removed line may be taken as
\(X-Y=0\), so \(c_1=c_2=a'\) and
\[
                    R=-a'(XY+Z^2)+c_3 Z(X+Y).
\]
If \(a'\ne0\), its only possible singularity occurs when
\(c_3=\pm a'\), on \(X=Y=\pm Z\). There \(R\) is proportional to
\((X\mp Z)(Y\mp Z)\). The signed Vandermonde divisibility of
§4 retains these two factors exactly after division, so the
Euler or longitudinal derivative test applies. If \(a'=0\),
then \(R=c_3 Z(X+Y)\) and the singular direction has \(Z=0\),
\(X=-Y\). The leading \(G\) factors as \(Z(X+Y)\) times
a nonzero constant plus a scalar multiple of
\(XY(Y^2-Z^2)(X^2-Z^2)\) in the bracket. A nonzero bracket
gives a fixed nonzero Hessian up to scalar. At a zero bracket
the third factor has nonzero derivative along the line and
the initial cubic is a product of three independent real
forms up to scalar. The equal-scale cubic test applies.
This concludes the claim through all angular walls.

## 11. Polar length bound at several ordinary triple directions

Here is a useful variant of §§2–3. Retain a **fixed** angular center,
\(N=A/\gcd d_i\), \(\gamma=a-(A-1)/p\) and the minimum angular
displacement order \(q>0\) in \(u\) (possibly infinite).
Allow any fixed angular chart, using in the proof the complement
\(S=\ker\lambda\) of §2. The minimum order is unchanged by this
choice. The radial coordinate changes by a unit and the linear
map between angular tangent spaces is invertible. Let \(H\)
be the homogeneous initial term of the angular face after
division, of degree \(m\ge3\).

**Bound.** Suppose the projective curve of \(H\) is reduced, has
\(t\) ordinary triple points (three distinct tangent lines at each)
and no other points of multiplicity above two. Let \(s=m-1\).
For any integer \(k>s\) with \((k-1)q>\gamma\), a competitor
requires
\[
                      N\le (s-1)^3+t(k-s).                      \tag{10}
\]
The bound includes cases where the unmodified critical polar
has positive-dimensional singular locus. A smaller value may
be used for each node if one computes its critical value order
as below.

**Proof.** Put \(L_0=L(0,\cdot)\) as in §2. Its initial polar
\(J=D_vH\) has degree \(s\), with \(v\) general. By the
differentiation argument of §3 its projective singularities occur
only at the fixed triple points of \(H\). Each is an ordinary
node of \(J\): in a transverse plane the quadratic part is a
general directional derivative of the squarefree binary tangent
cubic, and has rank two. Indeed one can send any three distinct
lines to the factors of \(X^3+Y^3\) over \(\mathbb C\). There
are no other projective singularities. In particular \(J\)
is reduced.

Choose linear coordinates \(X,Y,T\) over the constants so that
\(T=0\) meets \(J=0\) transversely in distinct projective points,
avoiding its nodes. Such a line exists: the tangent lines at
smooth points are at most a curve in the dual plane, and the
lines through the finitely many nodes are a proper closed set.
A general constant choice works over \(K=\mathbb C(v_0)\)
by density. Modify the polar to
\[
                       \widehat L=L+cT^k,
\]
where \(c\) is a general constant. This does not affect its
leading value on the moving arc, and its gradient error still
has order strictly greater than \(\gamma\), by hypothesis.
That is sufficient in §2, since the derivative in the
interpolation parameter is then \(o(u^\gamma)\).

Compute the length of the modified gradient at \(u=0\).
The two equations \(L_{0X}=L_{0Y}=0\) define a finite free
algebra over \(K[[T]]\) of rank \((s-1)^2\): their reductions
at \(T=0\) start with two relatively prime binary forms of
degree \(s-1\), and the completeness and regular sequence
argument in §2 applies. On the Puiseux solutions, with lengths,
\(X,Y\) have order at least one in \(T\), or else the binary
forms would have a common nonzero root. Write
\(X=Tx,\ Y=Ty\). At the limiting \((x,y,1)\) we have
\(J_X=J_Y=0\). Unless this is a node, \(J_T\ne0\) and
\(\widehat L_{0T}\) has order \(s-1\) on that solution.
At each of the \(t\) nodes the transverse Hessian is invertible.
Consequently exactly one simple solution specializes to that
node by the implicit equations after division by \(T^{s-1}\).
Let
\[
 b_j=\operatorname{ord}_T L_0(Tx_j(T),Ty_j(T),T)
\]
on it, allowing \(+\infty\). Along this solution the ordinary
derivative of the displayed value equals \(L_{0T}\). Therefore
\(\widehat L_{0T}\) has order \(\min(b_j,k)-1\) for general
\(c\). This choice only avoids the finitely many possible
leading cancellations.

The determinant of multiplication by \(\widehat L_{0T}\)
on the free algebra is nonzero. Its \(T\)-order equals the
length of the cokernel by diagonalization over the power series
discrete valuation ring. It also equals the sum of the above
orders with their lengths by taking the determinant over a
Puiseux splitting field. The resulting gradient length is
\[
                 (s-1)^3+\sum_{j=1}^{t}(\min(b_j,k)-s).
\]
Using §2 proves (10). In particular a whole exact triple line
of the face, where the face and its first two derivatives
vanish identically, gives \(b_j=\infty\). If instead all
\(b_j\) are finite, the same proof without the added monomial
gives the bound with each \(\min(b_j,k)\) replaced by \(b_j\),
with no condition on \(q\).

## 12. A rigidity lemma for stationary sine rows

The proof, including the elementary height calculation, is in
[Three commensurable sine frequencies](THREE_SINE_RIGIDITY.md).
For distinct positive commensurable \(E_i\), if a nonzero
\(V(x)=(\sin(E_i x))\) has \(V'(x)\) proportional to it, then
\(V'(x)=0\). In particular a stationary row always consists of
signs, and all three cosines vanish. We use only this statement
below.

## 13. All three rows stationary and proportional

**Claim.** A connected-facet competitor cannot have three nonzero
stationary rows on the same projective line, with or without
angular denominator walls.

By §12 all cosines vanish and the sine signs are aligned. Thus
the leading numerator is exactly \(P_6\) times a unit. Any
denominator line is a diagonal \(X_i=\pm X_j\), since an
axis wall forces a zero row. Two pinned diagonals on different
pairs force a signed triple, and two on the same pair intersect
at an axis. With at least two removed lines the remaining
arrangement is reduced with no projective triple: for the pair
of opposite diagonals each signed diagonal point loses one line,
and for a signed triangle each such point loses at least one.
The center is fixed. Thus §3 (or the elementary order-two test
below) suffices. It remains to consider
\[
                 B=1\quad\text{or}\quad B=X-Y,\qquad d=\deg B .
\]

Put \(\theta_i=s\xi_i,\ C_i=\cos\theta_i,\ S_i=\sin\theta_i\),
where \(s\) is the omitted frequency shift of §4. All three
old frequencies are odd multiples of their common rational gcd,
and each \(\xi_i\) is an odd multiple of \(\pi\) divided by twice
that gcd, since all cosines vanish. In particular one cannot have
\(C_i=0\) and \(S_j=0\) for any pair: the common rational scale
would have to give an odd and an even integer upon multiplication
by odd integers. When \(B=X-Y\), \(\theta_1=\theta_2\bmod\pi\).

### Radial terms at a cosine center

The retained phases in §4 now give either a pure cosine or
a pure sine pattern up to row and column signs. Indeed the
last retained frequency has odd-half-\(\pi\) phases, the
other two gaps have integral-\(\pi\) phases with common signs,
and the coefficient parity of the last frequency is constant
across columns. Write \(h=h_1\) **locally in §§13–15 only**,
\(b=n_3\) for \(B_3\) or \(b=n_2\) for \(C_3\), and
\[
    d_* = 2h+2b+
             \begin{cases} 2n_2 &(B_3),\\ n_3 &(C_3). \end{cases}
\]
The coefficient checks in the Euclidean enumeration give:

* Zero shifts and single-column double shifts always have
  cosine pattern. The latter occur first, uniquely, at \(d_*\).
* Triple shifts with cosine pattern occur first, uniquely,
  at \(h\). Their rows have the form
  \(C_i\cos(K_l X_i)-S_i\sin(K_l X_i)\).
* Triple shifts with sine pattern occur first, uniquely,
  at \(h+b\). Their rows have the form
  \(S_i\cos(K_l X_i)+C_i\sin(K_l X_i)\).

All shifts here refer to the omitted frequency. The signs of
whole frequencies may be changed as in §4. A single-column
double shift replaces one pure cosine column by
\(\cos(2\theta_i+K_l X_i)\). Every determinant vanishes on
each signed diagonal \(X=\pm Y=\pm Z\), by dependence of the
two pure columns or span of the rows in dimension at most two.

If all \(S_i=0\), or all \(C_i=0\), all terms retain \(P_6\)
and we are done by (7). Otherwise with at most one \(C_i=0\)
the first changed numerator starts with
\[
   R_3=\sum_{\rm cyc} c_i X_i(X_j^2-X_k^2),\qquad
                  c_i=S_i C_j C_k ,
\]
up to scalar. This change is treated in §14. Two zero cosines
are treated in §15.

## 14. Cosine center with a cubic change

In this case \(R_3\ne0\). All other triple shifts have angular
order at least three. At \(d_*\) the double shift starts with
\[
         R_2=\sum_{\rm cyc} (\cos 2\theta_j-\cos 2\theta_k)X_i^2
\]
up to a nonzero scalar if the coefficients do not all vanish.
Indeed the two pure cosine columns first use powers \(0,2\).
When \(R_2=0\), the angles agree up to signs modulo \(\pi\).
After coordinate signs every term then retains the ordinary
Vandermonde \(V\), and \(R_3\) is proportional to it. Conversely
the only exceptional case \(c_1^2=c_2^2=c_3^2\) of the cubic
Hessian is this case (all three cosines are then nonzero).
All leading forms must be divided by \(B\).

For \(3q<h\) the surviving projective points of multiplicity at
least three are signed diagonals with no line removed there.
If \(\nabla R_3\ne0\) there use the transverse comparison of
§7 with original degree \(6-d\), transverse degree three and
changed degree \(3-d\). The first double shift cannot intervene
since \(d_*>2h\). If \(\nabla R_3=0\), the signed coefficients
agree and the exact transverse Vandermonde gives the Euler test.

### The first tie \(3q=h\)

After absorbing constants the leading polynomial is
\(G=(P_6+R_3)/B=P+R\). We prove that its critical points off
\(P=0\) are finite. As in §6, otherwise there is a projective
curve along which \(P^{3-d}/R^{6-d}\) is a nonzero constant with
zero log differential. At any point of its closure on \(P=0\)
both \(P\) and \(R\) must vanish.

If \(d=1\), at any such point put \(m=\operatorname{mult}P\).
For \(m\le2\) the local argument in §10 applies since \(2m<5\).
At \(m=3\), let the minimum transverse order be \(\beta>0\).
A quadratic \(R\) with order two at the point is homogeneous
quadratic in the dehomogenized chart and the local Euler test
would give \(2\cdot3=5\cdot2\). If \(R\) has a linear term,
\(\operatorname{ord}\nabla R=0\) while
\(\operatorname{ord}\nabla P=2\beta\), using the distinct
transverse lines. The two ratio relations imply
\[
        2\operatorname{ord}P=5\operatorname{ord}R,\qquad
        \operatorname{ord}P-\operatorname{ord}R=2\beta .
\]
Thus \(\operatorname{ord}R=4\beta/3<2\beta\) and its local
Euler ratio tends to one, contradicting \(2\cdot3\ne5\).

If \(d=0\), the curve would be a repeated component of
\(P_6-\nu R_3^2\) with \(\nu\ne0\), hence of degree at most
three. It cannot meet a signed diagonal point. Indeed the
gradient of \(P_6\) there has order \(2\beta\); if
\(R_3\) has no linear part, the gradient of its square has
order at least \(3\beta\). Otherwise the gradient forces
\(\operatorname{ord}R_3=2\beta\), hence
\(\operatorname{ord}P_6=4\beta\). The branch is therefore
tangent to one of the three arrangement lines, and so also
to the linear term of \(R_3\). At a signed diagonal such
tangency makes that line an **exact** factor of \(R_3\):
take the point \((1,1,1)\) and line \(X-Y=0\); its directional
condition is \(c_1=c_2\), giving the factor by substitution.
Taking the log derivative in that line coordinate times the
coordinate now gives limiting orders 1 and 2 on the two sides,
impossible.

Consequently on each of the six lines the curve could meet
only the coordinate axis on it. No nonzero plane polynomial of
degree \(j=1,2,3\) without such a line factor works. On each
\(X=\pm Y\) its restriction must be a nonzero multiple of
\(X^j\), and cyclically. The three coordinate points first
eliminate pure powers. The two signs eliminate the coefficients
of \(XZ^{j-1},YZ^{j-1}\) for \(j\ge2\), and cyclically. Only
\(XYZ\) could remain for \(j=3\), also impossible. This finishes
the off-arrangement finiteness proof. The finitely many points
cannot satisfy (8) since \(G''(z)z=3\nabla P(z)\ne0\).

At a simple projective point of \(P\) use the simple-factor
or finite-direction test in §6. For \(d=0\), multiple points
are signed diagonals and axes. At a signed diagonal stationarity
requires signed agreement of the \(c_i\) and hence the exact
Vandermonde. Use the transverse Euler test or the longitudinal
derivative of the remaining bracket, which is a constant plus
a homogeneous cubic in the leading chart. At an axis, say
\((t,0,0)\), stationarity gives \(c_2=c_3=0\). Then
\[
          G=(Y^2-Z^2)\big[(X^2-Y^2)(Z^2-X^2)+c_1 X\big].
\]
The bracket is either nonzero, giving a fixed nonzero Hessian,
or has simple zero along the axis. Its linear part there is
then purely longitudinal. The translated leading cubic has
three independent real factors, so §4 excludes it.

For \(d=1\), \(R=-a(XY+Z^2)+c_3 Z(X+Y)\), \(a=c_1=c_2\).
At a multiple point stationarity requires \(\nabla R=0\).
When \(a=0\) its singular point has \(X=-Y,\ Z=0\), which
is simple on \(P\). Otherwise the only possibility is
\(c_3=\pm a\) on \(X=Y=\pm Z\). The exact common pair
\((X\mp Z)(Y\mp Z)\) gives the Euler or longitudinal test
as in §10, here with quotient degree three.

### After the first tie

Suppose \(3q>h\). If \(R_2=0\), the exact ordinary Vandermonde
after signs, divided by \(B\), now has a remaining rescaled
unit, impossible. Otherwise compare \(h+(3-d)q\) and
\(d_*+(2-d)q\). When unequal, the first alternative gives the
cubic Hessian exclusion of §5 for \(d=0\) or a fixed nonzero
quadratic Hessian for \(d=1\). The second gives a fixed nonzero
Hessian for \(d=0\) or a nonzero linear term for \(d=1\).

At equality \(q=d_*-h\), for \(d=1\) the linear term leaves
the quadratic Hessian unchanged, impossible. For \(d=0\)
write the leading sum, with constants absorbed, as
\(G=R_3+R_2\). The equation \(G''(z)v=0\) determines \(z\)
rationally from \(v\) since \(R_3''(v)\) is invertible by §5.
It follows that \(G''(z)=0\), using the following short argument
from the [cubic polar test](F4_CUBIC_POLAR.md).

Indeed \(G''\) is trace free, as both forms are harmonic.
Rank one would give a rational isotropic line perpendicular
to \(v\) over \(\mathbb C(v)\). The perpendicular binary
form has determinant, up to squares, \(\sum v_i^2\), a
nonsquare; hence this is impossible. In rank two the kernel
is exactly \(\mathbb C v\), so differentiating
\(\nabla G(z)=0\) gives \(dz\) with image in that line. A
constant \(z\) would force the matrix to kill all \(v\).
Otherwise the image is a curve by characteristic zero, and
its tangent direction at general points cannot supply the
general projective direction of a three-space. This proves
the vanishing. Homogeneity then gives
\(\nabla R_3(z)=\nabla R_2(z)=0\) and \(G(z)=0\).
The translated cubic is \(R_3\), with nonzero Hessian
determinant polynomial. This also forces it to be squarefree,
since a ternary cubic divisible by a repeated linear factor
depends on at most two linear forms. Its essential space is
the full angular space, so the equal-scale cubic test applies.

## 15. Cosine center with a quartic change

Suppose \(C_1=C_2=0,\ C_3\ne0\), after relabeling. No \(S_i\)
vanishes. A denominator wall, if present, can only join the
first two phases, and signs give \(B=X-Y\). Put
\[
     J=(X^2-Y^2)/B,\qquad Q=(X^2-Z^2)(Y^2-Z^2).
\]
The **exact** potential, up to a common analytic unit, is
\[
 f=J L,\qquad
 L=Q U_0 +u^h XY U_1+u^{h+b} Z U_2+u^{d_*} U_3 ,                \tag{14}
\]
where all \(U_i\) are analytic units. Indeed triple shifts of
cosine pattern have pure sine rows in \(X,Y\), hence retain
\(XY(X^2-Y^2)\); the first one has nonzero quotient by powers
\(0,1,3\) of the positive frequencies. Triple shifts of sine
pattern have pure cosine rows there, and their \(Z\) row splits
into a cosine contribution retaining \(P_6\) and a sine term
retaining \(Z(X^2-Y^2)\) with first quotient nonzero by powers
\(0,1,2\). The double shifts have \(\cos 2\theta_1=\cos
2\theta_2=-1\ne\cos 2\theta_3\) and retain \(X^2-Y^2\) with
first quotient a unit. This gives (14).

Compare
\[
                    4q,\quad h+2q,\quad h+b+q,\quad d_* .
\]
The powers of the exact factor \(J\) are common. If \(Q\) leads
alone, only a signed diagonal of multiplicity three survives (8).
Use scaled coordinates at \(z\) on the \(u^q\) chart. Here
\(J\) is a transverse line times a unit, and \(Q\) a transverse
product of two more distinct lines times a unit. Let \(\eta>0\)
be the minimum transverse order on this chart and let
\(\sigma=\min(h+2q,h+b+q)-4q>0\). The original transverse
Hessian test gives \(\eta\ge\sigma\), since otherwise the
squarefree binary cubic alone contributes there. No zero
displacement on the line is possible since \(J\ne0\) on the
arc. The transverse derivative of the rescaled potential at
order \(\sigma\) forces the leading changes in the bracket
to cancel at \(z\). This requires both \(XY\) and \(Z\) terms
and leaves a nonzero longitudinal derivative there at order
\(\sigma\), by their different degrees on the line. The
original longitudinal derivative of the bracket has order at
least \(2\eta\). The logarithmic derivative of the bracket
is now unbounded in this direction, while the one for \(J\)
is bounded. This violates (7).

### Equality involving \(Q\)

If \(Q\) ties for first, \(d_*\) cannot tie by \(d_*>2(h+b)\).
Put \(U=X+Y,\ V=X-Y,\ \varepsilon=1-d\), so \(J=U V^\varepsilon\).
The leading polynomial, up to normalization, is \(U V^\varepsilon L_0\)
with
\[
 p=U^2,\quad r=V^2,\quad t=p-r,\quad w=p+r,\qquad
 L_0=t^2-8Z^2 w+16Z^4+A't+B'Z .
\]
Here \((A',B')\ne(0,0)\). The symbols \(p,r\) in this paragraph
are squared coordinates only. Write \(A',B'\) as \(a',b'\).

At \(J\ne0,\ UV\ne0\), stationarity gives
\[
  L_0+2p L_{0p}=0,\quad
  \varepsilon L_0+2r L_{0r}=0,\quad
                   -16Zw+64Z^3+b'=0 .
\]
For \(Z\ne0\), take \(w=4Z^2+b'/(16Z)\).
If \(\varepsilon=1\), addition and subtraction yield
\[
      a'b'+64a'Z^3+2b't=0,\qquad 3t^2-48Z^4+2a't=0 .
\]
They leave finitely many possibilities: \(b'=0\) is impossible,
and solving for \(t\) otherwise gives a nonzero polynomial in \(Z\).
For \(\varepsilon=0\) one has \(t=-4Z^2-a'/2\) and
\(-a'^2/4+8a' Z^2-b'Z/2=0\). If \(V=0,\ J\ne0\) instead,
use \(t=w\) in the first equation. Its numerator after clearing
\(256 Z^2\) is
\[
       48a'b'Z+3072a'Z^4+5b'^2+512b'Z^3 ,
\]
again nonidentically zero. At all these points with \(Z\ne0\)
the mixed \(U,Z\) Hessian entry is \(-32UZ J\ne0\).
For \(Z=0\), necessarily \(b'=0,\ a'\ne0\). If
\(\varepsilon=1\), the equations give \(w=0,\ t=-2a'/3\).
For \(\varepsilon=0\), \(V\ne0\) would give \(L_{0r}=0\)
and \(L_0=-a'^2/4\ne0,\ L_{0p}=0\), impossible. With \(V=0\)
one gets \(p=-3a'/5\). In both remaining cases the \(U,U\)
Hessian entry \(J(6 L_{0p}+8p)\) is nonzero. Finiteness
and (8) exclude them.

At a simple vanishing factor of \(J\), (8) requires
\(L_0=dL_0=0\), by the simple-factor Hessian test. Denote the
other coordinate by \(W\), initially taking \(W\ne0\). On this
plane the bracket is
\[
           (W^2-4Z^2)^2+\eta a' W^2+b'Z,\qquad \eta=\pm1 .
\]
The equations give \(W^2=4Z^2-\eta a'/2\),
\(b'=-8\eta a'Z,\ Z^2=-\eta a'/16\), with \(a'\ne0\).
The Hessian in \(W,Z\) has determinant \(64\eta a' W^2\).
The complementary entry for the vanishing coordinate is
\(\pm2a'\), with zero mixed entries there. Hence at each of
these finitely many points the translated cubic is a linear
factor times a nondegenerate quadratic. It is squarefree and
has nonzero Hessian determinant polynomial (evaluate in the
direction of the vanishing coordinate). Its essential space
is the full real-defined angular space. The cubic test applies.
Finally when \(U=V=0\), \(Z\ne0\), either the bracket
\(16Z^4+b'Z\) is a unit, or it has nonzero longitudinal
derivative. Use the Euler or longitudinal test on the exact
factorization, including the case \(\varepsilon=0\).

### After \(Q\) ceases to lead

If the term in \(Z\) leads or ties, its derivative in \(Z\)
is nonzero at the first scaled order and all other leading
terms are independent of \(Z\). Since \(J\) is independent
of \(Z\), this violates (7). If the constant leads alone,
use the Euler test on \(J\). A tie of \(XY\) with the constant
without the \(Z\) term cannot occur by \(d_*>2(h+b)\).

If \(XY\) leads alone, the scaled initial product \(J XY\)
is squarefree binary. Thus \(X,Y\) both have order at least
\(r>q\), with one of order \(r\), while \(Z\) has order
\(q\). Here \(2q>h,\ q<b\). Put
\[
                 v_*=\min(4q,h+b+q),\qquad w_*=h+2r .
\]
If \(v_*>w_*\), the first transverse gradient of \(J XY\)
contradicts (7). Indeed the \(Z\)-only and constant terms
are later and the other quadratic coefficients from \(Q\)
have radial order at least \(2q>h\). When \(v_*\le w_*\),
the coefficient at \(v_*\) from \(Z^4\) and \(u^{h+b}Z\)
cannot cancel: cancellation would leave the derivative of
\(L\) in \(Z\) at \(v_*-q\) nonzero, by the distinct powers,
contrary to (7). If \(v_*<w_*\), the transverse Euler identity
for \(J\) now contradicts (7). Thus \(v_*=w_*\) and at the
smaller transverse scale the leading product is
\[
                         J(a'' XY+b''),\qquad a'' b''\ne0 .
\]
Its gradient must vanish and its transverse Hessian must kill
the general transverse normal, as mixed derivatives gain at
most \(q<r\). If \(J=X^2-Y^2\), this is precisely the diagonal
quartic-plus-quadratic exclusion of §8. For \(J=X+Y\), the
Hessian is that of the squarefree binary cubic \(XY(X+Y)\)
at a nonzero point, also impossible. This finishes the stationary
triple proof.

## 16. Other sine rows on denominator walls

We now assume at least one sine row is nonzero and at least
one angular denominator wall is pinned. The proof here is
independent of the classification of *un*pinned, nonstationary
centers. Write
\[
 V(x)=(\sin(E_j x))_{j=1}^3,\qquad D_E=\operatorname{diag}(E_j^2).
\]
Use \(B\) for the product of the \(d\ge1\) pinned lines and
\(m\) for the angular multiplicity after division. If a row
vanishes, first factor out its displacement \(X\). Its reduced
row is
\[
 b-D_E b\,X^2/6+D_E^2 b\,X^4/120+\cdots,
                     \qquad b_j=\pm E_j .
\]
We call such a row a base. Nonzero rows with derivative
proportional to the row are stationary. By §12 they have
entries \(\pm1\) and derivative zero. All other nonzero rows
have independent value and first derivative. In the latter
case call the row ordinary. The terms of orders two and three
of every nonzero row with value \(v\) and derivative \(v'\)
are \(-D_E v/2,-D_E v'/6\).

The following elementary facts will be used repeatedly.

1. A plane spanned by a nonzero sine row and its independent
   derivative cannot be \(D_E\)-stable. A stable plane would
   be a coordinate plane, while each coordinate has a nonzero
   value or derivative. The same obstruction holds for a plane
   containing a reduced base or a stationary row.
2. If an ordinary row is proportional to a reduced base \(b\),
   its derivative cannot lie in \(\langle b,D_E b\rangle\).
   Indeed with row \(c b\) the squared ratios of the derivative
   to \(b_j\) are \(1-c^2 E_j^2\), incompatible with
   \((a+b' E_j^2)^2\) at three distinct squares and \(c\ne0\).
   The analogous assertion for a stationary sign vector \(v\)
   follows from the squared ratios \(E_j^2(1-c^2)\), which
   would force a stationary row. Neither a stationary row nor
   its plane with its second derivative can contain a reduced
   base: in the latter case the squared ratios would require
   \(E_j^2=(a+b'E_j^2)^2\).
3. Any projective value of an ordinary row determines its
   phase up to finitely many choices, because the sine ratios
   are nonconstant rational functions on a finite torus cover.
   The same holds if a row is required to lie in a fixed
   proper plane, by linear independence of the three sine
   functions. In a rank-two condition below we also use
   \(\det(b,V,V')=0\) for fixed \(b\ne0\). This is a finite
   condition, since it is the vanishing of the derivative of
   the nonconstant projective projection from \(b\), together
   with possible base points.
4. A pinned axis forces a base. A pinned diagonal makes the
   corresponding two rows identical up to signs and coordinate
   orientation, as germs in their own displacements. No pinned
   diagonal joins a base to a nonbase. The lowest nonzero
   determinant polynomial **before** division is harmonic in
   the three displacements by the scalar Laplace equation for
   the sine determinant.

Orders zero and one do not give critical zeros. Order two is
impossible even with a moving center. Indeed the Hessian
\(H\) of the divided face kills the general angular normal.
Each pinned normal is an eigenvector by reflection invariance,
and its pairing with the general normal is nonzero, so its
eigenvalue is zero. Thus \(H\) acts in a fixed real subspace
of dimension at most two. It has trace zero: the raw quadratic
times \(B\) is harmonic, \(B\) is harmonic by reflection
anti-invariance and minimal degree, and their cross term
vanishes since \(H\) kills every pinned normal. In dimension
two a nonzero singular trace-free symmetric matrix has an
isotropic kernel, which the projected general normal avoids.
The lower dimensions are immediate.

### Two bases

Write their displacements as \(X,Y\) and the third as \(Z\).
If the two sign vectors \(b,b'\) of the reduced bases are not
proportional, they agree after scalar signs on exactly two
indices, say 1 and 2. For the raw order to exceed three, the
third row \(w\) and its derivative must lie in their plane.
Hence \(w_1/E_1=\pm w_2/E_2\), with the corresponding relation
for derivatives. The sine-square identity forces
\(w_1=w_2=0\). Thus \(w\) is supported on the third index.
The left two columns from the bases then give a nonzero term
proportional to \(XY(X^2-Y^2)\). There is no \(XYZ^2\) term
because \(D_E w\) is proportional to \(w\). This gives \(m\le3\),
and when \(m=3\) a fixed squarefree binary cubic after division,
excluded by the cubic test of §4.

If the bases are proportional, remove column and row signs
so their first derivatives are both \(b=(E_j)\). The exact
raw determinant is divisible by \(P_4'=XY(X^2-Y^2)\). Define
\(L=\langle b,D_E b\rangle\) and let \(w\) denote the remaining
row including the column signs. The possibilities for the
leading raw term, up to scalar, are
\[
\begin{array}{c|c}
       w\notin L                     & P_4'\\
       w\in L,\ w'\notin L            & P_4' Z\\
       w,w'\in L                      & P_4'(X^2+Y^2-10Z^2).
\end{array}                                                       \tag{15}
\]
For the last row, \(w\) cannot be proportional to \(b\), by
fact 2. Thus \(D_E w\notin L\). The coefficient of \(Z^2\)
is nonzero, and the coefficient on \(X^2+Y^2\) is also nonzero
by the independent \(b,D_E b,D_E^2b\). The ratio follows from
harmonicity. All pinned lines belong to \(P_4'\).

The first row of (15) gives at worst a fixed squarefree binary
cubic, even if the third phase varies. In the other two rows
all phases are on finite lists. With \(d\ge2\), the tangent
after division has no projective triple: at most two distinct
binary lines remain, and the extra line or smooth conic avoids
their common point. Thus §3 applies. Only the last two rows
of (15) with \(d=1\) require more work, done in §§17–18.

### One base

Take the base first, with reduced row \(b\), and nonzero
rows \(v,w\) in positions \(Y,Z\). The determinant with the
base displacement removed must have order at least three to
leave \(m\ge3\). Suppose first the reduced rank is two.
If \(v,w\) are independent, their plane \(L\) contains
\(b,D_E b\), or order at most two already occurs. If neither
is proportional to \(b\), a second-order replacement in
either row forces \(D_E v,D_E w\in L\), impossible by fact 1.
If one is proportional, its derivative cannot be in \(L\)
by fact 2.

It remains in rank two that \(v,w\) are proportional and
independent of \(b\). For order at least three both first
derivatives and \(D_E v\) must lie in \(L=\langle b,v\rangle\).
The rows are ordinary, since a stationary row would put \(b\)
in its plane with its second derivative, contradicting fact 2.
Both third derivatives are outside \(L\) by fact 1. All
second-order replacements individually lie in the plane, so
the first term is now of raw order four, of the form
\[
       X\,[\,aY(Y^2-X^2)+b'Z(Z^2-X^2)\,],\qquad ab'\ne0 .          \tag{16}
\]
Here the ratios follow from harmonicity; first and second jets
in \(Y,Z\) alone stay in \(L\). The centers are fixed by fact 3.

In rank one \(v,w\) are both proportional to \(b\) and ordinary.
If their derivatives are independent modulo \(b\), the reduced
order is two. Otherwise each derivative is independent of
\(D_E b\) modulo \(b\) by fact 2, so the reduced order is three.
The terms with \(X^2Y\) and \(X^2Z\) before restoring the
removed \(X\) are nonzero. The raw form by harmonicity is
\[
        X[\,aY(X^2-3Z^2)+b' Z(X^2-3Y^2)\,],\qquad ab'\ne0 .        \tag{17}
\]
Again the centers are fixed.

Thus to leave a cubic one removes exactly \(X\) or, after
signs, \(Y-Z\). Removing \(X\), restriction to \(X=0\) gives
three distinct binary factors in either case, and the cubic
depends essentially on all three variables. Indeed a constant
direction annihilating it would have to vanish in \(Y,Z\)
by that restriction, then in \(X\) as well. Removing \(Y-Z\)
requires \(b'=-a\), and gives \(X\) times the nondegenerate
quadratic \(Y^2+YZ+Z^2-X^2\) or \(X^2+3YZ\).
Each such projective cubic is reduced with no triple point,
so §3 excludes it.

### No bases

A pinned diagonal gives an identical pair, say in \(X,Y\).
When the third row is independent of the pair, an ordinary
pair leaves raw order at most three by fact 1 (some one-row
replacement through order three leaves the plane). A stationary
pair can leave raw order four only when the third row and its
derivative belong to \(\langle v,D_E v\rangle\), writing
\(v\) for the sign row. Otherwise the order is at most three.
In the order-four case the fourth derivative \(D_E^2v\)
and the second derivative of the third row leave that plane.
The raw leading form is
\[
              (X^2-Y^2)(X^2+Y^2-6Z^2)
\]
up to scalar by harmonicity. All phases are fixed by fact 3.
Removal of one diagonal leaves a line times a smooth conic,
and more removal gives order at most two.

Finally suppose all three rows are proportional. The all-stationary
case is §§13–15. In a mixed stationary and ordinary triple,
one ordinary first derivative and one stationary second derivative
already supply a raw term of order three by fact 2. With all
ordinary, their derivatives must be proportional modulo \(v\)
or the raw order is two. Their common plane with \(v\) must
contain \(D_E v\) or the raw order is at most three. Under both
conditions every third derivative leaves the plane by fact 1,
so the raw order is four. There are only monomials of the form
\(X_i X_j^3\), with all coefficients nonzero. Harmonicity and
the antisymmetry in the identical pair give, up to sign,
\[
     a(XY^3-YX^3)+b'(YZ^3-ZY^3+ZX^3-XZ^3),\qquad ab'\ne0 .
\]
The phase of the pair is in the finite zero set of the
Wronskian \(\det(V,V',V'')\), nonidentically zero by the
independent powers \(1,3,5\) at zero. The third phase is also
fixed by fact 3. After division by one line, \(Y-X\), the
restriction at \(Z=0\) is \(aXY(X+Y)\) and the coefficient
of \(Z^3\) is nonzero. The cubic is reduced. It has no triple
point: its \(Z^2 X,Z^2Y\) coefficients vanish, so a constant
annihilating direction would first have zero \(Z\)-component,
then vanish by the binary restriction. Apply §3.

## 17. Two aligned bases and one nonzero row on exactly one wall

Continue with the last two rows of (15) and \(d=1\).
The pinned line \(B\) is \(X\) or \(X-Y\) up to signs and
interchange. Put
\[
        C_3=XY(X^2-Y^2)/B,\qquad j=m-3\in\{1,2\}.
\]
Here \(C_3\) denotes a binary cubic only. The third displacement
is \(T\). The original term, with the common analytic unit
suppressed, is
\[
                    C_3\,H(X^2,Y^2,T) .
\]
The factor \(H\) is symmetric in its first two arguments and
\(H(0,0,T)\) has order \(j\), by (15). The common analytic unit
and its inverse have bounded derivatives and are invariant under
the pinned reflection. Removing this unit preserves (7); in the
scaled Hessian it adds only terms of order at least \(D\), since
the first derivatives including the radial log derivative have
order at least \(D\). In particular the derivative of the stripped
potential along a pinned normal still has order exactly \(D\).
We again write \(h=n_{\rm omitted}\) and \(b=n_{\rm adjacent}\)
as in §13.

### Retaining phases

Let \(\theta_i=s\xi_i\) for the two bases, \(s\) the omitted
frequency shift. For \(B=X\), \(\sin\theta_1=0\). For \(B=X-Y\)
the two angles agree modulo \(\pi\). If both sines vanish, all
terms retain the entire raw \(XY(X^2-Y^2)\) by the same parity
test as in §4, now applied to the two base rows. Moreover after
division their remaining factors are symmetric in \(X^2,Y^2\).
Thus the potential is
\[
                 C_3\,V(u,X^2,Y^2,T)
\]
up to the common unit. If \(j=1\), the derivative \(V_T\)
is a unit, violating (7). If \(j=2\), write the transverse
expansion
\[
 V=A(u,T)+B'(u,T)(X^2+Y^2)+O((X,Y)^4)
\]
with \(B'\) and \(V_{TT}\) units by (15).

Let \(r\) be the smaller order of \(X,Y\), finite since the
potential is nonzero. Contracting (7) with the transverse
Euler vector gives \(\operatorname{ord} V\ge2r\); if the
leading transverse direction is nonisotropic equality holds,
while an isotropic direction would give strictly larger order.
In the isotropic case the cubic does not vanish in that direction,
so \(C_3\nabla_{X,Y}V\) would lead alone in the transverse
gradient at order \(4r\), impossible. In the equality case
the cubic still cannot vanish at the leading direction: the
other summand \(V\nabla C_3\) would then lead alone at order
\(4r\) by squarefreeness. Thus \(\operatorname{ord}C_3=3r\).
By (7), \(V_T=O(V)\). In the longitudinal row the Hessian entry
\(C_3 V_{TT}\) now leads alone at \(3r\): the transverse mixed
entries have order at least \(4r\) by the expansion of \(V\),
and \(u\partial_u V_T=O(u)\) at fixed displacements. This
contradicts the nonzero longitudinal component of the general
normal.

### Nonretaining phases and the scale required by the polar bound

Suppose now the two sines do not both vanish. We prove
\[
                       q\ \ge\ \min\{h/(j+1),b\}.                \tag{18}
\]
Assume a strict reverse inequality. Since
\((m-2)q=(j+1)q<h\), the original angular Hessian alone
gives \(H_m''(z)v=0\) at the leading displacement \(z\).
The argument of §9 forces a projective triple. The only such
point, by (15), is on the \(T\)-axis. Thus
\(\operatorname{ord}T=q\), and \(r=\min(\operatorname{ord}X,
\operatorname{ord}Y)>q\), allowing infinity. The original
transverse Hessian has first order \(jq+r\), and its binary
cubic test forces
\[
                           r\ge h-jq>q .
\]
In particular the original term has value and all first
derivatives of order strictly greater than \(h+q\), since
the transverse gradient starts at \(jq+2r\) and the
longitudinal one at least at \((j-1)q+3r\). Later radial
terms start at \(h+b>h+q\), by the Euclidean deficit rows.

For the first change let \(K_l=E_l+s\) and
\[
       \delta_l=\cos(E_l\xi_1),\qquad
       w_l(T)=\delta_l\sin(K_l(\xi_3+T)).
\]
After column and row signs the two changed base rows are
\(\sin(\theta_i+K_l X_i)\) with \(X_1=X,X_2=Y\).
The old third row \(\delta_l\sin(E_l\xi_3)\) is nonzero
and lies in \(\langle E,E^3\rangle\), with vector powers
entrywise, by (15).

We will need \(w(0)\ne0\). Otherwise the three
\(e^{iE_l(\xi_3-\xi_1)}\) equal signs \(\epsilon_l\) times
the common value \(e^{-is\xi_3}\). Thus the old row is a
nonzero multiple of the signs. If all signs agree, this
contradicts independence of \(1,E,E^3\). Otherwise an odd
cubic \(p(t)=A t+B t^3\) takes value \(1\) at two of the
positive frequencies and \(-1\) at the third, after possibly
negating \(p\). The three roots of \(p(t)-1\) consisting of
the two positive frequencies and the negative of the third
force the third frequency to equal their sum. The three
exponential equalities then force \(e^{-is\xi_3}=\pm1\),
again contradicting a nonzero old row. This verifies the
nonvanishing used below.

### Axis wall, or diagonal wall with nonzero shifted cosine

For \(B=X\) the second sine is nonzero. For \(B=X-Y\)
first suppose both shifted sines and cosines are nonzero.
In either case the first change after division, at \(X=Y=0\),
is a nonzero multiple of
\[
                          J(T)=\det(1,K,w(T)).
\]
A nonzero \(J(0)\) would give \(D=h\) but no derivative at
that order in the pinned normal. If \(J\) has order one or
two, the \(T\)-derivative of the first change leads strictly
before the value, by \(q<b\), \(r>q\) and the original-term
bounds. This contradicts (7). Thus assume order at least three.
Then
\[
                    w(0)=A'1+B'K,\qquad B'\ne0 ,
\]
because \(J''(0)=0\) puts \(K^2 w(0)\) in the same plane and
the nonzero constant vector alone would violate this condition.

For the diagonal wall, expansion of the two identical rows
through order two, followed by division by \(X-Y\), gives
a nonzero multiple of
\((X+Y)\det(1,K^2,w(0))\) in the transverse linear term,
nonzero by \(B'\ne0\). Its gradient leads at order \(h\)
before the value, impossible.

For the axis wall all triple shifts have **no** transverse
linear term even at moving \(T\): the first row after division
is even in \(X\) with value the frequency vector there, and
the second row's derivative is proportional to that vector.
Double shifts cost strictly more than \(2h\), by §13.
The first changed transverse quadratic at \(T=0\) is nonzero
since its \(X^2\)-coefficient is a nonzero multiple of
\(\det(K^3,1,w(0))\). This quadratic equals a multiple of
\(X^2-3Y^2\) by harmonicity after restoring \(X\):
the determinant at that radial term starts with raw degree
three, as \(J\) has order at least three and transverse linear
terms vanish. There are no \(T\)-mixed terms at that degree.

Thus \(jq+r=h\), since otherwise this fixed nonzero Hessian
would lead alone. At order \(h\) the transverse Hessian must
kill the general transverse normal, so it vanishes as a matrix:
all its terms lie in the plane of matrices
\(\left(\begin{smallmatrix} a&b'\\ b'&-3a\end{smallmatrix}\right)\),
where evaluation on a general vector is injective. Here the
other directions are later since \(r>q\) and the changed
longitudinal jet starts at order three. In transverse chart
variables the sum determining this Hessian is
\[
           A''Y(X^2-Y^2)+ B''(X^2-3Y^2),\qquad A''B''\ne0 .
\]
The zero Hessian forces \(X=0,\ Y=-B''/A''\). Its gradient
has nonzero \(Y\)-component and zero \(X\)-component.
This is the full transverse gradient coefficient at order \(h+r\):
later triple shifts have no transverse linear term, and
\(h+r<2h\). By (7) this implies \(D\le h+r\), whereas the
pinned \(X\)-derivative must have order \(D\) and starts later.
This contradiction completes the axis wall case.

### Diagonal wall with zero shifted cosine

The first change is now \(X+Y\) times a function even in each
of \(X,Y\). Its transverse linear coefficient is a nonzero
constant times
\[
                        J(T)=\det(1,K^2,w(T)).
\]
This time \(J\) has order at most two. Otherwise
\(w(0),K^2 w(0)\in\langle 1,K^2\rangle\) give
\(w(0)=A'1\ne0\). Also \(w'(0)\in\langle1,K^2\rangle\).
The squared entries of \(w'(0)\) are \(K_l^2(1-A'^2)\);
the same three-square comparison as in §16 gives
\(A'^2=1,\ w'(0)=0\). The old third row would then equal
\(A'\cos(s\xi_3)\) in every entry, impossible.

If \(J(0)\ne0\) its transverse gradient leads at \(h\) before
the value. Otherwise let its order be \(L=1\) or 2. The first
mixed \(T\)-transverse Hessian is at \(h+(L-1)q\).
If \(jq+r\) is smaller, the original transverse cubic Hessian
leads alone, impossible. If not, the longitudinal Hessian row
at \(h+(L-1)q\) consists solely of the changed mixed terms,
hence pairs a nonzero multiple of \(dX+dY\) with the general
normal. Indeed original terms with a longitudinal derivative
are later by \(r-q>0\), contributions from cubic and higher
transverse terms are later, as are radial log derivatives and
the next radial power \(h+b\). This final contradiction proves
(18).

## 18. The polar bound finishes the one-wall pair

Write \(g_0=\gcd d_i,\ N=A/g_0\) as in §2 and \(D_i=d_i/g_0\).
We have \(a\le A/4\) for the radial height on either connected
facet. The triple of the tangent in §17 is ordinary and unique.
Apply (10) with \(t=1,\ s=j+2\); it remains to choose \(k\)
with \((k-1)q>\gamma\).

If \(q\ge b\) then \(\gamma/q<a/b<N/4\), enough in both
cases below. Otherwise (18) gives \(\gamma/q<(j+1)a/h\).
For \(j=1\) this is less than \(N/2\). Taking \(k=N-6\)
gives the contradiction \(N\le N-1\).

For \(j=2\) take \(k=N-24\), again giving \(N\le N-1\)
provided \(\gamma/q<N-25\). On the \(C_3\) facet
\[
                  N-3a_1/g_0=5D_1+12D_2+9D_3+5D_4\ge31 .
\]
On the \(B_3\) facet
\[
                  N-3a_4/g_0=5D_1+9D_2+6D_3+2D_4 .
\]
This is at least 27 if one of the first three primitive labels
exceeds one. If \(D_4\ge2\), then \(3a_4/h<3N/8\) suffices.
The only exception to check is \(B_3\) with all primitive
labels one. Then the frequencies are proportional to \(5,3,1\).
The sine determinant is a nonzero scalar times
\[
           \prod_i\sin y_i\prod_{i<j}(\sin^2 y_i-\sin^2 y_j)
\]
in phases scaled by their least frequency, by the odd multiple
sine polynomials. At two bases and one nonzero row the raw order
is exactly four. In particular \(j=2\) does not occur.
All choices of \(k\) exceed \(s\) since \(N\ge55\).

This proves exclusion for **all** angular denominator centers
with at least one nonzero sine row. Sections 13–15 also handle
the unpinned all-stationary proportional case. Unpinned other
nonzero rows and nonaligned all-base centers require separate
arguments outside this conclusion.

## 19. Extension to highest weights on walls, with \(m(e)\ne0\)

In this section and §20 allow any ordinary support with **at least
two positive labels**. Here \(m\) denotes the *target covector*,
as in the [height comparison](F4_HEIGHT_REDUCTION.md).
Use \(A=\sum_{i\in\operatorname{supp}\lambda}a_i\) and the
branch selected there. The hypothesis is \(m(e)\ne0\), with
\(e\) the radial direction of the connected signed facet. The
support degree in the polar tests is now
\[
        N_{\rm wall}=b A/\gcd_i d_i>1
\]
by [the slice proof](F4_SUPPORT_DEGREE.md); see
[the Gauss counts](F4_GAUSS_COUNT.md). The two normal
properties needed in §2 are the generality of the limiting
normal in \(\ker m\) and the stated support degree, with no
monomial ansatz. In particular (7) and the three-dimensional
angular generality in (8) hold as before. We use no strict
support assumption in the following result.

**Wall result.** Under these conditions the two connected
facets admit neither an aligned base triple nor an all-stationary
proportional triple as a competitor. For angular denominator
centers with a nonzero row, §16 and §20 reduce the remaining
work to the two higher aligned-pair cases of (15) with exactly
one denominator line. The argument in this section also gives
a replacement for each strict cubic-test application in §§4–10
and §§13–15.

### What a missing retained label forces

A zero ordinary Dynkin label means a shifted label equal to one.
In either triple considered here the two successive frequency
differences \(E_i-E_{i+1}\) have common signs
\(\exp(i(E_i-E_{i+1})\xi_j)\) across all three rows, because
the sine or derivative signs are aligned. Each of these values
is \(\pm1\). If either difference is one, all three phases
are thus the same \(0\) or \(\pi\) modulo \(2\pi\).

* In \(B_3\), phases all zero give a base with all nine
  lines removed, so the face value is nonzero. Phases all
  \(\pi\) remove all six diagonals and no axes. At stationary
  rows this leaves a unit, while at bases it leaves the cubic
  \(XYZ\), excluded by the length-one test of §3. The same
  alternatives apply when just the terminal label is one,
  since \(E_3=1/2\) then forces exactly these phases.
* In \(C_3\), phases all zero or all \(\pi\) remove all nine
  lines and give a unit. If the terminal label is one, then
  \(E_3=1\). At bases the phases are multiples of \(\pi\);
  the shift \(s=n_1\) is integral, so every term retains
  \(P_9\) and the Euler test applies unless the face is
  already a unit. At stationary rows all phases equal
  \(\pi/2\) modulo \(\pi\). The three pinned diagonals
  form a signed triangle, leaving a product of three
  independent linear forms from \(P_6\), excluded by §3.

These arguments use the Weyl formulas on walls as well:
the shifted labels are still positive integers. If no
retained label is inactive then a non-strict support is
\(123\) or \(234\). Its target lies on precisely one
reflection hyperplane, since the roots orthogonal to a
dominant weight are supported on the inactive nodes.
In §§4–10 only the unit-after-division step of §9 uses a
nonzero pairing with a pinned normal. There the removed
degree \(d=r_0\) is at least three, so at least one such
normal still pairs nontrivially. Use that normal throughout
that step. The other estimates and the stationary analysis
in §§13–15 use the general angular conormal and (7), and
are unchanged, subject to the following cubic replacements.

### Equal-scale cubic replacement

At every equal-scale use of the cubic test in §§4–10 and
§§13–15, the chart potential starts at order \(w\), using
scale \(u^q\). The leading polynomial \(G\) has a **fixed**
point \(z\) with zero value, gradient and Hessian, with cubic
jet \(C\) whose Hessian determinant polynomial is nonzero
in all three variables. The fixedness at the last tie of
§14 follows from \(R_3''(z)=-R_2''\): the linear map
\(z\mapsto R_3''(z)\) is injective since \(R_3''(v)\)
is invertible for general \(v\). In all other uses the
positions already run over finite lists.

Here \(D>w\). In the frame of §2 use the orthogonal angular
projection of \(S=\ker m\) as coordinates. The change in radial
coordinate multiplies \(u\) by a unit tending to one after
constant normalization and does not change the leading chart
polynomial up to a fixed nonzero scalar. More explicitly, for
angular displacement \(B'\), write the complementary displacement
as \(B'+t e\) with \(t=-m(B')/m(e)\). Then \(u^a\chi\)
in this frame is \(e^{at} f(ue^{-t}, B')\). On the
\(u^q\) chart the first nonconstant angular polar coefficient
occurs at \(w-q\) and is proportional to \(D_v G\) in the
general projected normal direction. Its critical point at
\(z\) has length one, since its Hessian is the contraction
of the third derivative with \(v\), nonsingular by hypothesis.
The scaled version of §2 contradicts \(N_{\rm wall}>1\).
This avoids any use of a no-rational-inverse theorem for
affine slices of the support on walls.

### Two-scale binary replacement

There is an even shorter exclusion at the last tie of §8,
also after division by \(X\) in §9. Let \(B'=(Y,Z)\) and
write \(U=\nabla_{B'} A_0,\ V=\nabla_{B'} B_0,\ W=\nabla_{B'} C_0\)
for the three chart terms of §8 before division. At the
candidate point \(Y=\pm Z\ne0\), stationarity and the zero
transverse Hessian give
\[
               U+V+W=0,\qquad 3U+V=0 .
\]
The longitudinal row of the Hessian in the general transverse
normal direction has first coefficient, up to a nonzero
scalar,
\[
                       5U+V+3W=8U.
\]
Indeed the two transverse coordinates have order \(2q\) and
the longitudinal coordinate order \(q\); the mixed entries
gain \(3q\) from the chart order, while the longitudinal and
radial columns in this row gain at most \(2q\). After division
by \(X\) the three coefficients decrease by one and the same
sum results since \(U+V+W=0\). But \(U\) is a nonzero multiple
of one of \(dY\pm dZ\), and cannot annihilate the general
transverse normal. This also directly checks the strict
two-scale exclusion.

## 20. Wall extensions for the remaining lower-order denominator centers

Continue to assume \(m(e)\ne0\). Order at most two in §16
uses no strict hypothesis. Every application there of §3
has angular order three or four, the latter only when the
quotient of the last line of (15) has two binary lines and
a conic. The resulting lengths are at most 8, below the
minimum 14 in the support table. It remains to replace the
two binary cubic uses involving two bases.

### Unaligned bases

For raw order four with two unaligned bases, the nonzero
third row at the point has just the one entry described in
§16. The point runs over a finite list by the two sine zeros.
The two bases cannot satisfy a pinned diagonal (it would
align them). In the residual cubic case just one axis is
removed, say \(X=0\). With third displacement \(T\), the
divided face, up to a unit, is
\[
         Y[\,H(T)+\alpha(T)X^2+\beta(T)Y^2+
                           O((X,Y)^4)\,]
\]
where \(\alpha(0)\beta(0)\ne0\) and \(H\) has exact order
three. Indeed \(H(T)\) is a nonzero linear combination of
the two sines vanishing at the third row, their first
derivatives cancel, and the third derivatives then cannot
cancel since their squared frequencies differ. In the frame
of §2 the polar in \(X,Y\) has invertible Hessian from the
binary cubic, and at \(X=Y=0\) its two transverse derivatives
are \(O(T^2)\). Eliminating them by the implicit theorem
gives \(X,Y=O(T^2)\). The polar value still has order three,
with nonzero coefficient proportional to the \(Y\) component
of the general normal. Its remaining derivative has order
two, so the local critical length is two. This excludes it
by §2 without a strict-support cubic theorem.

### Aligned bases with a moving third phase

Consider the first line of (15) with just one wall.
Both bases must have all retained labels active: a unit gap
between frequencies forces the two base phases to be equal
and self-opposite modulo \(2\pi\), hence at least two pinned
lines. A terminal shifted label of one forces both axes
pinned. In particular \(p>A/a>1\) here for \(123,234\)
and for full support. The leading binary cubic \(C_3\)
of §17 has unit coefficient in a neighborhood of the
third phase, initially allowed to move. The retaining case
is impossible by the transverse Euler test. Otherwise the
transverse displacement order is at least \(h=n_{\rm omitted}\):
at any smaller order the original transverse Hessian leads
alone and contradicts the binary test. Thus \(D\ge h\).

In fact \(D=h\) is impossible even without fixing the third
phase. Let \(L=u^a v\cdot F\) in the orthogonal frame, now
using the actual moving conormal \(v\) at each point. The
radial Hessian row gives \((a-u\partial_u)L=0\) evaluated
with angular coordinates and \(v\) held fixed in the derivative.
The radial coefficients below \(h\) all come from a fixed
binary cubic factor in the potential. Their polar contributions
have order at least \(2h\) on the arc. The order \(h\)
coefficient disappears from \((h-u\partial_u)L\); the
remaining higher ones start at \(h+1\). Hence
\((a-h)L=O(u^{h+1})\). For \(D=h\) one has
\(a-h=A/p>0\), while the actual order of \(L\) is
\(h+1/p<h+1\), a contradiction.

When \(D>h\), the first change after division has zero value
and gradient at the angular limit, by (7) and the transverse
order bound. In the first two nonretaining situations of §17,
its value at \(X=Y=0\) is a nonzero multiple of
\(\det(1,K,w(T))\). In the diagonal zero-cosine situation
its transverse derivative is a nonzero multiple of
\(\det(1,K^2,w(T))\). Both are nonzero trigonometric polynomials
by independence of the distinct frequencies and their
negatives, so the third phase is now fixed on a finite list.
Their zero orders are at most five, by the Vandermonde
matrix for the six exponentials.

We finish with implicit elimination in the fixed polar of §2.
Solve its two transverse partials for \(X,Y\) in terms of
\(u,T\). Their derivative matrix at the origin is the
nonsingular general contraction of the binary cubic. The
solution is \(O(u^h)\) uniformly as a series in \(T\),
because the lower radial terms retain the binary factor.
At the moving approximate stationary point of §2, replacing
\(X,Y\) by these exact solutions changes the polar and its
remaining derivative by \(O(u^{\gamma+\delta})\), using the
invertible transverse derivative matrix. The reduced polar
has radial expansion beginning at \(u^h\); its coefficient
there is just the first changed polar at \(X=Y=0\).
This follows since the preceding polar terms vanish to at
least second order transversely. The frame change multiplies
the first changed potential by an analytic unit as in §19.
Consequently the coefficient at \(u^h\) in the reduced polar
vanishes at \(T=0\) to order between one and five. For a
nonzero value function of \(T\) above, taking its derivative
in the \(T\)-component of a general normal gives order at
most four. For the zero-cosine case use the indicated nonzero
transverse derivative instead. Generality precludes cancellation
with other components. The critical-value argument of §2 in
one variable now uses this remaining derivative divided by
\(u^h\), with \(\gamma>h\). Its initial length is at most
four (a nonzero constant derivative already contradicts
approximate stationarity). This is too small for the wall
support degree.

## 21. Orthogonal targets with a missing retained label

Here and below \(m(e)=0\); retain at least two active labels.
Write \(W=E\cap\ker m\) as in the
[orthogonal support calculation](F4_ORTHOGONAL_SUPPORT.md).
The available projected normals are general in this real-defined
two-plane. The target \(m\) is not proportional to any root,
since the dominant representative of a root in \(F_4\) is one
of the two end fundamental weights. Moreover the roots orthogonal
to \(m\) span at most a two-space. These facts follow also by
counting inactive simple roots in a dominant chamber. The
radial bound \(p>A/a>1\) holds on all the indicated supports:
for either end coefficient and any pair of active indices the
sum of their rows in the weight-to-root matrix strictly exceeds
the end row on the active entries. The common leading target
and conormal identities are those of the height comparison.
We no longer use (7).

**Aligned or all stationary when one or more retained labels
are inactive.** The phase restrictions in §19 still hold. For
the two remaining cubics \(XYZ\) and the quotient of \(P_6\)
by a signed triangle, each is a product of three independent
angular root forms. Their general contraction on \(W\) is
invertible, since \(m\) is not any of those roots. Use the
[three-variable cubic test](F4_CUBIC_POLAR.md).

It remains to check the mixed \(0,\pi\) phases at bases when
the terminal \(C_3\) label is inactive. With two equal phases
and one different, the three axes and both diagonals of the
equal pair are pinned. The full potential is, up to a unit,
\[
                      (X^2-Z^2)(Y^2-Z^2)
\]
by exact retention of \(P_9\). Here is a useful direct argument.
No line factor can vanish identically along the competing arc,
since the resulting gradient would be zero or proportional to
a root. Take the nonempty subset \(I\) of factors
\(\ell_i\) having **largest** order \(r\) on it. The first
coefficients \(c_i\) at that order are \(\ell_i(z)\ne0\)
for some \(z\), by taking the displacement coefficient there.
The first log gradient, at \(-r\), is
\[
                       \sum_{i\in I}\ell_i/\ell_i(z).
\]
It is nonzero by evaluation on \(z\), and must be proportional
to \(m\). It cannot be a single root. In the essential space
modulo the common kernel of these forms, only finitely many
projective \(z\) realize this direction. Indeed the equation
there is
\[
           \sum_{i\in I}d\log\ell_i=|I|\,d\log m .
\]
A positive-dimensional solution has a projective limit on the
deleted arrangement, since the complement is affine. Applying
the equation to the difference from normalized representatives
of that limit gives the number of vanishing \(\ell_i\) minus
\(|I|\) if \(m\) also vanishes. It cannot be zero, since the
\(\ell_i\) have no common projective zero in the essential
space.

The ordinary Hessian divided by the potential, at order
\(-2r\), is
\(R^t(\mathbf1\mathbf1^t-I_{|I|})R\), with rows
\(\ell_i/\ell_i(z)\) in \(R\). Every three of the four forms
are independent, so its rank is at least two: it has full
row-space rank for two or three factors, and at least
\(2\cdot3-4=2\) for four by the matrix rank inequality.
Radial mixed terms have order at least \(-r\). Thus the
matrix must kill the general projected normal in \(W\), which
is impossible by the finite list and its rank. This proves the
aligned and all-stationary exclusions with missing retained
labels.

## 22. Orthogonal targets at low-order angular walls with nonzero rows

The order-two argument of §16 works here as well. The projected
normal pairs nontrivially with every pinned root since \(m\)
is not a root. If the orthogonal complement to the pinned
roots is two-dimensional, the projection of \(W\) to it
is at least a line defined over the reals, so a general
projected vector is nonisotropic. This is enough for the
trace-free two-dimensional Hessian argument.

### The fixed ternary cubics

For each of the ternary cubic cases of §16, the determinant of
the contracted Hessian is nonzero on general \(w\in W\).
Here are the details to ensure that replacing a general
three-vector by a general vector in this specific plane is
legitimate. We use \(X,Y,Z\) as contraction variables.

* For (16) after removing \(X\), the determinant, up to a
  nonzero factor, is
  \[
                   X^2(a Z+b'Y)+3YZ(aY+b'Z).
  \]
  Any linear factor independent of \(X\) must divide both
  coefficients. One involving \(X\) and another variable would
  have its reflection in \(X\) as a second factor, again leaving
  such a common divisor. Thus only \(a=\pm b'\) can occur;
  the only linear factor is then a root, the remaining quadratic
  being nondegenerate.
* In (17) one in fact has \(a=\pm b'\). To see this, let the
  two nonzero rows be \(c b,\ d' b\) with \(b\) the reduced
  base. Write the ratios of their first derivatives to \(b_i\)
  as \(u_i,\ v_i\). Collinearity of derivatives modulo \(b\)
  gives \(v_i=\alpha+\beta u_i,\ \beta\ne0\). The \(u_i^2\)
  are pairwise distinct since \(u_i^2=1-c^2E_i^2\).
  Comparing
  \[
     (\alpha+\beta u_i)^2
          =1-(d'/c)^2+(d'/c)^2u_i^2
  \]
  at the three distinct \(u_i\) gives \(\alpha=0,\ (d'/c)^2=
  \beta^2=1\). In particular the two single-derivative
  coefficients in (17) agree up to sign. For \(a=b'\) and
  removal of \(X\), the determinant is a nonzero multiple of
  \((Y+Z)(X^2+3Y^2+3YZ+3Z^2)\); change a sign in the other
  case.
* For \(X(Y^2+YZ+Z^2-X^2)\), \(X(X^2+3YZ)\), and
  \((X+Y)(X^2+Y^2-6Z^2)\), the determinants, up to scalars,
  are respectively
  \[
    X(3X^2+Y^2+YZ+Z^2),\quad
    X(X^2-YZ),\quad
    (X+Y)(X^2+4XY+Y^2+6Z^2).
  \]
  All displayed quadratic factors are nondegenerate.
* The final ordinary-pair cubic in §16 is
  \(aXY(X+Y)+b'Z(Z^2-X^2-XY-Y^2)\). Its determinant, up to
  scalar, is
  \[
       (t^2-4)Z(X^2+XY+Y^2)+3tXY(X+Y)+3t^2Z^3,
                         \qquad t=b'/a\ne0 .
  \]
  A real linear factor restricts at \(Z=0\) to one of
  \(X,Y,X+Y\), up to scalar. By the permutation symmetry in
  \(X,Y,-X-Y\), take the factor as \(X+cZ\). Substitution gives
  \(t^2-4=3tc\) and \(c^3=-t\), hence
  \((c^2-1)(c^2+2)^2=0\). Thus \(c=\pm1\).
  Besides roots this allows only forms \(X+Y\pm Z\) up to
  signs. Such a target is perpendicular to two independent
  angular roots in addition to the radial coroot, impossible
  with at least two active labels.

The other ternary cubic appearing in (15) is a product of
three independent root forms, already handled in §21.
There is no three-line pinned subset inside the four signed
binary factors: three would force all four by the reflection
relations. Thus the list suffices. These checks let us invoke
the cubic test for all these fixed centers.

### Unaligned bases leaving a binary cubic

Use the notation of §20 and its Taylor expansion. In \(C_3\),
a base with a unit retained gap is on an axis, and a terminal
shifted label of one also pins both axes. We check the
supports in each orientation. For \(B_3\), an inactive terminal label
is impossible, and \(m(e)=0\) requires an inactive short root;
thus node 4 is inactive and the supports are \(13,23,123\).
For \(C_3\), inactive retained labels are impossible as just
explained. With all retained labels active, the support is
\(234\). (There may be no unaligned pair for some of these
possibilities.) On this list \(p>A/a>2\) and
\(D_e>2\) by [the orthogonal calculation](F4_ORTHOGONAL_SUPPORT.md),
§3.

For clarity the order and interpolation check does not require
a smooth projective polar here. The binary cubic has three
distinct **real** lines; its binary Hessian is nonsingular at
every nonzero real argument, by sending the three lines to a
real harmonic cubic by a real linear change. The transverse
projection of \(W\) is nonzero and \(w_Y\ne0\) generically.
Thus the limiting polar has length two as in §20.
If \(q<1/2\), the two transverse conormal equations first
force \(X,Y=o(u^q)\) by that invertible contraction. Then the
longitudinal row has a nonzero term at order \(2q\) from
\(w_Y H'(T)\) alone. The other original angular and radial
terms are later by the expansion, and changes cost at least
one. This contradiction gives \(q\ge1/2>\delta\); also
\(d_{\rm target}=a-A/p\ge1\). The same argument holds on
every interpolated polar solution in §2 of the orthogonal
calculation. Indeed the gradient error has order at least
one, and the extra normal coefficient \(u^\delta\tau\nu\)
is of smaller size than the leading \(w\). The coefficient
comparison there therefore applies with length two, impossible.

### Aligned bases leaving a fixed quartic

Here exactly two lines of the binary \(P_4'\) were removed.
The remaining binary pair is either the axes or the two
diagonals, since a pinned axis together with a pinned diagonal
would force all four. Rotating the transverse plane if needed,
the quartic up to scalar becomes
\[
                    Q=XY(X^2+Y^2-10Z^2).
\]
The two new coordinate forms are angular root directions.
We check explicitly that \(D_w Q\) is projectively smooth
for general \(w\in W\). A singular point \(z\) of this polar
would have \(Q''(z)w=0\), and differentiating in \(w\) as in
§3 now yields \(\nabla Q(z)\in\mathbb C m\).
At the finitely many projective singularities of \(Q\) its
Hessian has rank two, since every crossing is transverse.
If \(\nabla Q\ne0\) neither \(X\) nor \(Y\) can be zero,
or the gradient would be a root. For \(Z=0\) the binary
gradient gives finitely many possible directions because its
ratio is nonconstant; the Hessian has nonzero \(Z,Z\) entry
and a nonzero transverse block by Euler's identity. For
\(Z=1\) we have \(m_Z\ne0\) and
\[
  3X^2+Y^2-10=-20(m_X/m_Z)X,\qquad
  X^2+3Y^2-10=-20(m_Y/m_Z)Y .
\]
There are no common points at infinity, hence only finitely
many solutions. The Hessian here has rank at least two.
Rank one would give \(3X^2=3Y^2=-10\) using the \(Z,Z\)
entry; the \(X,Y\) entry would then be \(-30\) instead
of the required \(-20\). No such finite list of Hessians
can kill the general vector of \(W\).

For \(B_3\) the inactive terminal label cannot occur (it
would pin all four). The supports are \(13,23,123\).
For \(C_3\), a unit retained gap would pin all four,
so the supports are \(34,134,234\). On these lists \(p>2\)
and \(D_e>8\) by the orthogonal degree bounds, except on
\(34\) with \((d_3,d_4)=(1,1),(1,2)\). In the first exception
the frequencies are \(5,3,1\), for which the raw order at
two bases and one nonzero row is exactly four by §18.
In the second, the opposite \(0,\pi\) bases are unaligned
since \(n_4=3\) is odd. Thus the smooth-polar length-eight
test excludes this quartic.

## 23. Orthogonal target, aligned pair, binary cubic with moving third row

The remaining order-three case of §20 also permits an
orthogonal test. A single wall on a pair of aligned bases
already forces all retained labels active. Hence the supports
are \(123,234\), \(h=n_{\rm omitted}=1\), \(p>A/a\ge4\).
Since \(m(e)=0\) and the inactive subsystem has rank one,
\(m\) pairs nontrivially with **every angular root**.

All transverse variables \(X,Y\) have order at least one.
Indeed the leading transverse polar Hessian is invertible for
a general vector in \(W\) by the real binary cubic test of §22,
even if the third phase initially varies. The angular components
and radial component of the normalized gradient then have
order at least one. If \(d_0=a-A/p=1\) the exact radial-gap
argument of §20 gives the same contradiction: it only uses
the valuation \(d_0+\delta\) of the exact scaled conormal
pairing and the absence of terms below \(u^1\) except the
retained binary factor. Thus \(d_0>1\).

A fully retaining change cannot give the target, since the
transverse gradient of a squarefree binary cubic times a unit
has strictly earlier order than the third and radial derivatives,
contrary to \(m_T\ne0\). Otherwise the first change has zero
value and gradient at the limiting point. For its value use
\(R=(a-u\partial_u)\phi\), with \(a-1\ne0\). The preceding
coefficients vanish to at least third order in \(X,Y\).
Thus the phase is now fixed, as in §20. The angular derivative
in the pinned normal direction has order at least two,
by reflection invariance and \(X,Y=O(u)\). Therefore
\(d_0\ge2\).

Let \(V(T)\) denote the full angular gradient vector of the
first radial coefficient evaluated at \(X=Y=0\), recentering
the third phase at zero. Then
\[
                 1\le \ell=\operatorname{ord}_T V(T)\le4 .
\]
Indeed the determinant with row powers \(0,1\) in §20 has
order at most five, so for the first two nonretaining cases
use its derivative. In the zero-cosine case use the transverse
derivative proportional to \(\det(1,K^2,w(T))\). This last
function cannot have order five. If it did, the three even
jets force \(w(0)=0\), by the three distinct \(K_i^2\)
and the nonzero entries of a normal to \(1,K^2\). The two
odd jets put \(w'(0)\) and \(K^2w'(0)\) in the plane of
\(1,K^2\), forcing \(w'(0)\) to be constant across entries,
although their absolute values are the distinct \(K_i\).
The common analytic unit does not affect the indicated bounds.
Because \(V(T)\) kills the pinned normal and \(m\) does not,
the leading vector is not proportional to \(m\). In particular
\(w\cdot V(T)\) for general \(w\in W\) has order \(\ell\).

Now \(u V(T)=O(u^2)\) on the competitor by the first-derivative
bounds. Consequently \(\operatorname{ord}T\ge1/\ell\ge1/4>
\delta\). The coefficient argument of the
[orthogonal support proof](F4_ORTHOGONAL_SUPPORT.md), §2,
applies through the construction of the polar and its leading
critical-value coefficient. It remains to check the gradient
error in the length comparison. In the interpolated equations
solve the transverse partials implicitly for \(X,Y\), still
\(O(u)\) uniformly in \(T\), since the error has order
\(d_0\ge2\). For the longitudinal derivative of the polar this
gives
\[
            u(w+u^\delta\tau\nu)\cdot V'(T)+O(u^2).
\]
Indeed the preceding angular coefficient has a fixed transverse
cubic factor and gives only order at least two in that derivative.
After division by \(u\) this is a one-variable equation of
length \(\ell-1\le3\) (a unit already gives impossibility).
All interpolated solutions have order in \(T\) at least
\(1/(\ell-1)>\delta\) when \(\ell>1\), since the term
involving \(u^\delta\) is also divisible by \(T^{\ell-1}\).
The transverse orders are at least one as well. Thus in the
finite algebra of the reduced equation the derivative of the
polar value in the interpolation parameter has order strictly
above \(d_0+\delta\) by the same chain rule. The characteristic
polynomial comparison gives \(D_e\le3\), contrary to the
orthogonal degree on either support.

In particular §21 and §§22–23 exclude every denominator
center with at least one nonzero row **and an inactive retained
label** at an orthogonal target. They also leave only the two
higher single-wall pair cases of (15) among denominator
centers with nonzero rows apart from all-stationary triples
with full retained support.

## 24. Additional tests in the orthogonal, fully retained case

Now all three retained labels are positive and \(m(e)=0\).
The omitted ordinary label is zero, so the supports are
\(123\) on \(B_3\) and \(234\) on \(C_3\). The projected normal
\(w\) is general in \(W=\ker(m|_E)\) for a real angular-regular
\(m\). Indeed the orthogonal roots of \(m\) have rank one and
already include the radial direction. One has \(\delta=1/p<1/4\)
on \(B_3\), \(\delta<1/6\) on \(C_3\), by the height formula.
Use \(d_0=a-A/p\). The angular components of the scaled gradient
start at \(d_0\), the radial one at \(d_0+\delta\), with nonzero
coefficient by [the orthogonal support proof](F4_ORTHOGONAL_SUPPORT.md).
In particular the following comparisons are available.

1. On a chart of displacement scale \(u^q\) and leading potential
   order \(w_0\) obtained termwise, the radial gradient has order
   at least \(w_0\). Thus when \(q>\delta\), (8) holds with the
   projected normal in \(W\). For unequal scales the same
   gradient argument applies to each scale greater than
   \(\delta\). In using an exact common angular factor \(J\)
   independent of \(u\), divide the radial derivative by \(J\)
   first. If the remaining bracket has termwise order at least
   \(v_*\), the angular gradient divided by \(J\) has order at
   least \(v_*-\delta\). Thus the rescaled Euler and longitudinal
   derivative tests also work with scales above \(\delta\).
   The common factor cannot vanish identically since the radial
   component does not.
2. Even when \(q\le\delta\), a dominant homogeneous product
   \(P\) of distinct real angular root forms forces a projective
   point of multiplicity at least three, for the arrangements
   \(P_9/B\) and \(P_6/B\) used here. The leading Hessian
   equation gives \(P''(z)w=0\). Differentiating \(D_wP(z)=0\)
   with respect to \(w\) in its plane shows
   \(\nabla P(z)\in\mathbb C m\). A simple point would give a
   root. Double points are excluded by their rank-two Hessians
   at a fixed finite list. Off the product, rescale \(z\) so
   \(d\log P(z)=m\). Writing \(z=x+iy\) in real form and
   taking imaginary part on \(y\) gives
   \(-\sum\ell(y)^2/|\ell(z)|^2=0\), summing its real linear
   factors. Thus all denominators are real, and
   \(D^2\log P=-\sum\ell^{\otimes2}/\ell(z)^2\) has kernel
   precisely the common kernel of these forms. On \(w\) the
   first-log-derivative square vanishes, so \(P''(z)w=0\)
   would put \(w\) in this common kernel. A general \(w\)
   avoids every angular root. This proves the assertion.
   In particular an exact whole product times a unit is
   excluded by the same log argument applied to its deepest
   factors as in §21.
3. For a fixed finite list of critical points of leading
   chart potentials \(G\), a nonzero \(G''\) cannot kill
   general \(w\) if \(B G\) is harmonic and \(B=1\) or
   a product of pinned factors. Away from \(B=0\) the matrix
   is trace free by the product rule; a matrix killing \(W\)
   would be a scalar times \(m^{\otimes2}\), impossible since
   \(m\) is real. On a pinned line where the divided polynomial
   is reflection invariant, such a nonzero matrix would make
   \(m\) an eigenvector of that reflection. This would make
   \(m\) a root or orthogonal to one, both impossible.
4. At a fixed equal-scale cubic center as in §19 with
   \(q>\delta\) it suffices that the cubic contraction be
   invertible on a general \(w\) in \(W\). Indeed by
   [the orthogonal comparison](F4_ORTHOGONAL_SUPPORT.md), §2,
   through the computation of the coefficient \(B\) there,
   all that is required for that coefficient calculation is
   \(q>\delta\). On the scaled chart the initial polar is
   \(D_wG\) at order \(w_0-q\). Its gradient error after
   scaling and dividing is of order at least
   \(d_0+2q-w_0>0\), since \(d_0\ge w_0-\delta\).
   The derivative matrix is invertible at the stated center,
   giving one simple solution throughout the interpolation.
   Its coordinates in the original frame have order at least
   \(q>\delta\), so the derivative in the interpolation
   parameter of the polar value has order at least
   \(d_0+q>d_0+\delta\). The comparison now gives
   \(D_e\le1\), impossible. This uses the actual scaled
   polar value, without dividing it by its leading chart order.

## 25. Orthogonal stationary proportional triples with full retained support

**Result.** The stationary triple exclusion of §§13–15 also
holds under the hypotheses of §24.

When the denominator removes at least two diagonals, §13
leaves a unit or a product of degree at most four. With a
signed triangle removed the remaining cubic is as in §21.
With just an opposite pair removed the leading form is
\((X^2-Z^2)(Y^2-Z^2)\) up to permutation. Here both
removed roots are pinned, hence their phases are self-opposite;
at stationary rows this requires \(B_3\) with both phases
\(\pi\). For these arguments \(C_1=C_2=0\) in the notation
of §13. If the third phase also gives \(C_3=0\), every term
retains the product. Otherwise (14) holds with \(J=1\).
We treat this case first to avoid assuming that a quartic's
polar remains smooth on the available plane.

For \(J=1\), put \(Q=(X^2-Z^2)(Y^2-Z^2)\). The plane polar
\(D_wQ\) is smooth for general \(w\in W\). Indeed any
singular point satisfies \(\nabla Q(z)\in\mathbb C m\)
by §24. The double points have rank two, and a simple point
has root gradient. Off the product the log argument in §24
excludes such a point with \(Q''(z)w=0\). Thus use the
orthogonal length bound \(8<D_e\). This same argument works
whenever an angular initial product consists of distinct
real root lines with no triple point.

Suppose now \(B=1\) or \(X-Y\) as in §13. The fully retaining
case is immediate from §24. Before the first tie in either
§14 or §15, the only surviving directions are signed diagonals
with no removed incident line, by §24. Put \(r>q\) for the
transverse order there. When the first change retains the
transverse Vandermonde exactly, the original binary Hessian
leads alone. Indeed after division by that Vandermonde the
original quotient is a unit on the \(u^q\) chart at the
leading point and its derivatives in chart variables are
bounded. The binary Hessian at order one in the transverse
displacement then excludes the general projected normal.
The projection to the transverse plane may be a line,
but this real line suffices by the real binary Hessian test.

Otherwise the changed term has nonzero linear transverse
gradient along the diagonal. Let \(M=6-\deg B\) and
\(l=3-\deg B\) or \(4-\deg B\) respectively. The original
transverse gradient order is \((M-3)q+2r\), the changed
one \(1+(l-1)q\). All terms vanish along the diagonal.
The first order must be strictly larger: if it were no
larger, the original transverse Hessian would lead alone,
gaining \(r\) when the changed terms gain at most \(q\).
The strict inequality gives \(q+2r>1\) or \(2r>1\)
respectively, hence \(r>\delta\). Now the changed angular
gradient leads alone and the radial derivative has order
at least \(r\) higher, impossible. Infinite transverse order
already contradicts the nonzero radial gradient. Here \(h=1\)
and \(b\ge2\), so in the quartic-change case only the \(XY\)
term in the bracket can enter the first comparison.

At the first tie \(q=1/3\) or \(1/2\) and later, \(q>\delta\).
For §15 at equality one has \(A'\ne0,\ B'=0\). Thus the
special mixed cubic with \(B'\ne0\) there never arises.
Use the same finite-point and simple-factor calculations
with the tests in §24. Each leading raw homogeneous term
is harmonic by the sine determinant equation. The subsequent
transverse comparison in §15 applies with (7) replaced by
the common-factor bound in §24(1), including the comparisons
in \(Z\). Binary Hessian tests use the real transverse
projection of \(W\): for the quartic split, a general projected
vector has both split coordinates nonzero, and for the cubic
the determinant is definite up to scalar.

At the first tie of §14, the finite-point, simple-factor,
Euler and longitudinal derivative arguments carry over by
§24. Its translated cubic on an axis is a product of three
independent root forms, so its contraction is invertible on
general \(w\in W\) and §24(4) applies. After that tie, when
one homogeneous changed form leads alone, the only Hessian
check needing care concerns \(R_3\) with \(B=1\).
If \(R_2=0\) there is the exact Vandermonde. Otherwise \(R_3\)
is reduced with nonzero Hessian determinant polynomial.
Equation (8) puts \(z\) at one of finitely many projective
singular points. None has zero Hessian, because a zero
Hessian at a nonzero argument of a ternary cubic gives
a constant annihilating direction, contradicting that
determinant. The trace argument of §24(3) finishes the check.

### The late sum of a cubic and a diagonal quadratic

At equality of those terms, \(B=X-Y\) is immediate from
the fixed nonzero quadratic Hessian: its kernel cannot contain
\(W\) by the trace or reflection test. For \(B=1\) we need
a different argument from rational inversion on a general
three-vector. Use \(G=R_3+R_2\) as in §14, \(R_2\ne0\).
One has
\[
 \det D\big(X(Y^2-Z^2),Y(Z^2-X^2),Z(X^2-Y^2)\big)
                       =\pm 3 P_6 .
\]
Thus every projective singular point of \(R_3\) is on one of
these six lines. If there is none, the affine critical set of
\(G\) is finite by homogenization of its gradient. At a fixed
critical point §24(3) would force the whole Hessian to vanish.
Together with stationarity this would give
\(\nabla R_3(z)=0\) at \(z\ne0\), impossible.

Otherwise, after signs and permutations a singular point
has \(X=Y\). If \(X\ne0\), the restriction of \(R_3\)
to that line and its gradient imply \(c_1=c_2\). At \(X=Y=0\)
the gradient forces \(c_1=c_2=0\). First suppose
\(c_1=c_2=A'\ne0\). Then \(\cos 2\theta_1=\cos 2\theta_2\)
by the formula for the \(c_i\). Both forms share \(X-Y\).
In \(U=X+Y,\ V=X-Y\) the sum has form
\[
          V\,[\, -A'(U^2-V^2)/4-A' Z^2+c_3 U Z+\eta U\,] .
\]
Here \(c_3^2\ne A'^2\), since signed equality gives \(R_2=0\).
When \(V\ne0\), the two linear equations in \(U,Z\) determine
them uniquely, and the \(V\)-equation gives finitely many
points with nonzero Hessian. When \(V=0\), (8) forces both
the bracket and its differential to vanish since \(V(w)\ne0\).
There is at most one such point by the same invertibility.
The translated cubic \(V\) times the homogeneous quadratic
in the bracket has invertible contraction at general \(w\)
in \(W\): its determinant polynomial is \(V\) times a
nondegenerate quadratic, since the \(U,Z\) block is invertible
and the \(V^2\) coefficient nonzero. Thus §24(4) applies.
In fact in this case the nonzero linear coefficient
\(\eta\) and the nonzero \(Z^2\) coefficient already
prevent the stationary value of the bracket from being zero.

In the other case the sum is
\[
          (c_3 Z+d_1')X^2+(-c_3 Z+d_2')Y^2+d_3' Z^2,\qquad
               d_1'+d_2'+d_3'=0,\quad c_3\ne0 .
\]
For \(d_3'\ne0\) the first two bracket coefficients cannot
both vanish; the remaining derivative gives a finite list,
with nonzero Hessian from the \(Z,Z\) entry. For \(d_3'=0\)
this is the product \((X^2-Y^2)(c_3 Z+d_1')\).
A critical point at just two factors has Hessian a nonzero
multiple of their symmetrized product and cannot kill the
general \(w\). At the triple point §24(4) applies to three
independent angular root forms. This proves the orthogonal
stationary exclusion.

## 26. Orthogonal aligned triples with full retained support

**Result.** The exclusion of §§4–10 extends to the orthogonal
targets of §24. We give the extra order checks, including the
ties at or below \(\delta\). Here \(h_1=1\); it is useful
to keep \(P=P_9/B,\ R=P_{r_0}/B,\ M=9-\deg B,\ l=r_0-\deg B\)
and \(g=M-l\), allowing \(B=1\). No angular arrangement
intersection direction \(z\) has \(m(z)=0\). Indeed the axes
and the signed two-coordinate directions are angular root
directions, and the plane of any signed diagonal with the radial
direction contains another \(F_4\) root. Explicitly the omitted
simple root already has angular projection along a signed
diagonal, and signed permutations give the other ones. Since
\(m\) kills the radial root and no other root direction, this
proves the assertion. In particular \(P|_W\) is squarefree and
\(W\) projects onto the full transverse plane at every line of
intersection.

### Retention, unit change, and scales before the tie

Exact retention was handled in §24. For \(l=0\) the shifted
part begins with \(u\) times a unit. If
\((M-2)q\ge1\), the angular gradient has order at least one
but the scaled radial gradient has order exactly one,
impossible. This includes an identically zero displacement.
Otherwise the leading angular Hessian and the product test
of §24 force a projective triple or quadruple of \(P\).
As in §9, with transverse order \(r>q\) and transverse
multiplicity \(d'\), the original transverse Hessian must
have order \((M-d')q+(d'-2)r\ge1\), by the binary test.
The original term and its first derivatives are then strictly
later than one. This gives the same contradiction without
using any angular derivative of the shifted unit.

Now \(l>0,\ gq<1\). The product test again leaves only a
triple or quadruple. All the transverse Hessian comparisons
of §§7–9 still apply. For precision, near such a direction
write \(r>q\) for the transverse order. When the original
term retains the entire transverse product in all changes,
its transverse Hessian leads by the unit argument of §25.
When \(\nabla R\ne0\) at the leading point, the old
transverse Hessian alone is impossible. Thus
\[
             (M-d')q+(d'-2)r\ge 1+(l-2)q .
\]
For \(l=1\) this is a harmless weaker lower bound than the
actual shifted Hessian order. Consequently all original
angular gradients are strictly later than \(1+(l-1)q\).
The leading direction would have to be \(\nabla R\).
When \(R\) vanishes at the point, this kills the intersection
direction by Euler, impossible as just proved. When \(R\)
is nonzero there, at least one pinned line through the point
was divided out: before division every changed leading form
vanishes at these axes and signed diagonals. The gradient of
\(R\) at this point kills that pinned normal by reflection
invariance, also impossible. This reasoning includes infinite
transverse order. With finite order all original derivatives
in the longitudinal and radial directions are later than the
transverse comparison since they gain at most \(q\).

For the axial quadratic cases of §8, including the possible
division by \(X\) at the \(X\)-axis, the first transverse
gradient at its candidate order must vanish: longitudinal
differentiation only gains \(q<r\), and a pure transverse
gradient cannot give \(m\). This applies also if the linear
term in §8 leads by itself. The diagonal Hessian comparison
therefore still excludes every case except its final
two-scale tie. At that tie it is unnecessary to know the
longitudinal gradient. The transverse Hessian is zero by
diagonality in the split coordinates. Its off-diagonal entry
in the original \(Y,Z\) coordinates forces \(Y^2=Z^2\) at
once, by \(D_Y D_Z R_4=3(Y^2-Z^2)\). Now apply the mixed-row
calculation of §19, requiring just the transverse gradient
and Hessian to vanish. Its fixed root form does not kill the
general projected normal. This works also below \(\delta\).

### The tie \(gq=1\)

The full scaled radial gradient has term at order \(Mq\)
given by \(aP+(a-1)R\), absorbing the constants into the two
forms. At \(q>\delta\) we already have (8). At \(q<\delta\),
a nonzero leading angular gradient would require this radial
coefficient to vanish. This is excluded by
[the two-term polar obstruction](F4_TIED_POLAR.md), applied
to \(P,R,B\). In particular this application does not require
either homogeneous value to be nonzero.

For equality \(q=\delta\) and nonzero angular gradient,
comparison of \(d_0=a-A\delta=(M-1)q\) gives
\[
                            ga-A=M-1=8-\deg B .
\]
On \(C_3\) all ties have \(q\ge1/6>\delta\).
On \(B_3\), \(g=6\) gives
\(6a-A=3d_1+7d_2+6d_3\ge16\). For \(g=5\) one has
\(5a-A=d_1+3d_2+3d_3\ge7\), whereas the two zero shifted
sines are both at phases \(0\bmod 2\pi\), since
\(s=1/2\). This already removes four lines. For \(g=3\)
one has \(q=1/3>\delta\). Thus all ties satisfy (8).

When \(q>\delta\), §§5, 6 and 10 apply with the tests of §24.
Their isolated points with a nonzero Hessian use §24(3);
their equal-scale translated cubics are products of independent
root forms, so §24(4) applies. At the ordinary Vandermonde
factor or exact \(P_4/B,P_6/B\) factor the derivative tests
are valid at these scales.

Only \(B_3\) with the cubic change can require (8) at
\(q\le\delta\) with positive \(l\). Here there is no residual
translated cubic or common Vandermonde case. Indeed with
\(\theta_i=\xi_i/2\), a zero sine pins that axis and a
vanishing cosine means phase \(\pi\) modulo \(2\pi\).
In particular \(c_1=c_2=0,\ c_3\ne0\) in §6 implies that
\(S_3=0\) or \(C_1=C_2=0\). In the first case the axis
is pinned, and in the second both diagonals of the first
pair are pinned. Neither permits the §6 unpinned double
point or the §10 opposite-diagonal point with just the
single pin \(X-Y\). Signed equality of three nonzero
\(c_i\) would pin all three signed diagonals by equality
of the phase ratios, already giving \(l=0\).
Thus only the finite-list, Hessian and simple-factor
arguments of §§6 and 10 remain at the smaller scales.
They use (8), the real root pairing, and §24(3), with
no further radial hypothesis.

### After the tie

An exact common \(P_4/B\) or \(P_6/B\) times a rescaled unit
is excluded by §24(1) whenever \(q>\delta\). These cases
require no smaller scales: on \(B_3\) a quartic change
removes all four factors, and a sextic change has
\(q>1/3\). For the cubic change with a line removed the
shifted quadratic Hessian is fixed, nonzero and invariant
in the pinned reflection, so cannot kill \(W\). With two
lines removed the leading linear gradient kills a pinned
normal, impossible. With no lines removed and signed equality
of the three coefficients the Vandermonde argument applies;
on \(B_3\) signed equality would require pins. The last
case left is an unpinned \(P_3\) with unequal squared
coefficients. The following argument works without assuming
\(q>\delta\).

## 27. A real cubic Hessian criterion

Let \(C\) be a real harmonic ternary cubic with
\(v\mapsto C''(v)\) injective. Suppose \(W=\ker m\)
is a real-defined plane. If the determinant of \(C''\)
vanishes identically on \(W\), then the linear form \(m\)
divides \(C\).

Indeed, choose a real basis of \(W\) and let the corresponding
matrices be \(H_1,H_2\). These are linearly independent,
trace free, real symmetric and singular throughout their pencil.
After an orthogonal change and a scalar take
\(H_1=\operatorname{diag}(1,-1,0)\). The coefficients of
\(\det(H_1+tH_2)\) first give
\((H_2)_{33}=0,\ (H_2)_{13}^2=(H_2)_{23}^2\).
If both last entries are zero, the common kernel vector \(u\)
has \(C''(u)W=0\) by symmetry. Trace freeness and reality
then give \(C''(u)=0\), impossible. Otherwise
\(\det H_2=0\) forces \((H_2)_{12}=0\). The two quadratic
forms now share the factor \(X+Y\) or \(X-Y\), with the
sign given by the equal or opposite last-column entries.
Thus for a fixed real unit vector \(n\) the matrices of the
pencil have form
\[
                  C''(v)=n r(v)^t+r(v)n^t,\quad r(v)\perp n .
\]
If \(W\ne n^\perp\), choose \(0\ne u\in W\cap n^\perp\)
and \(v\in W\) with \(n^tv\ne0\). Then
\(C''(v)u=C''(u)v\) forces \(r(u)=0\), impossible.
Hence \(W=n^\perp\), so \(C\) vanishes on \(W\), as claimed.

Apply this with \(C=P_3\) from §4, whose coefficients
are real up to a common scalar by the real base phases.
Injectivity follows from the nonzero determinant polynomial
in §5. No form \(m\) with all three coefficients nonzero
can divide this \(P_3\). Indeed substitute \(Z=-pX-qY\)
with \(pq\ne0\). The pure cubes force
\(c_3=-p c_1=-q c_2\), with \(c_3\ne0\). The two mixed
terms then require both \(p^2-q^2=1\) and \(p^2-q^2=-1\).
Since the three angular axes are root directions, the
hypothesis on \(m\) holds. Consequently \(P_3''(w)\)
is invertible on general \(w\in W\), excluding
\(P_3''(w)z=0\) at any nonzero leading displacement.
This finishes §26.


## 28. Scope, routing, and independent checks

This is the complete case split used here after the
[height reduction](F4_HEIGHT_REDUCTION.md) has placed a
competitor at a connected \(B_3\) or \(C_3\) facet.
Assume at least two positive ordinary labels. Use the
[support degree](F4_SUPPORT_DEGREE.md) if \(m(e)\ne0\),
and the separate [orthogonal obstruction](F4_ORTHOGONAL_SUPPORT.md)
if \(m(e)=0\). We count bases **before** angular denominator
division. For a base the entire sine row is zero. A row with
some zero entries but at least one nonzero entry counts as
nonzero.

* **Three bases, with or without denominator walls.** Write
  \(E_i=g k_i\) with positive coprime-as-a-triple \(k_i\).
  A base has \(g\xi\in\pi\mathbb Z\), by Bézout, so its
  cosine signs have at most two projective types by parity.
  The case of exactly two types is
  [the two-sign calculation](F4_TWO_SIGNS.md). For one
  type apply §§4–10 and §19, or §§21 and 26–27 when
  perpendicular. At the two-term tie in the latter proof we
  use [the tied polar lemma](F4_TIED_POLAR.md).
* **One or two bases, no denominator wall.** Use
  [the partial-base calculation](F4_PARTIAL_BASES.md), §§1–9
  or §§10–13 for a perpendicular target.
* **No bases.** The all-stationary case, with any denominator,
  is §§12–15 and §19, or §§21 and 25 when perpendicular.
  Stationary nonzero rows are automatically proportional to
  one another: by [the rigidity lemma](THREE_SINE_RIGIDITY.md)
  the cosines vanish in each, so the \(k_i\) are odd and
  \(g\xi\) is an odd multiple of \(\pi/2\). The signs of
  the three sines therefore change only by an overall sign.
  All other cases off the denominator use
  [the nonzero-row proof](F4_NONZERO_ROWS.md), including
  a mixture of stationary and ordinary rows.
* **A denominator wall and zero, one, or two bases**, excluding
  the all-stationary case just routed. Apply the row
  classification of §16. Orders at most two, fixed ternary
  cubics, unaligned binary cubics, and the residual fixed
  quartic use §§19–20 and §§21–22. The aligned pair with
  exactly one removed factor and a moving third phase
  (the first row of (15), \(j=0\)) uses §20 or §23. For
  \(j=1,2\), use the transverse count in
  [the independent audit](F4_CLASSIFICATION_AUDIT.md), §15
  for a nonzero radial target and §§18–19 for an orthogonal
  target. These last arguments complete the intermediate
  reductions at the ends of §§19 and 23. Sections 17–18
  give the earlier strict-support calculation.

The split is by actual phase equalities on a finite angular
cover, so no separate argument for a lift of a torus point
or a limiting moving sign is needed. All structural exclusions
here concern the specified competing-fold chart. The scope
does not include one-node supports, a degree formula for
the character gradient, or a classification of all of its
branch components.

For independent computational checks, run in this directory
with Python and SymPy, keeping assertions enabled.

```text
python -B tools/audit_f4_single_face.py
python -B tools/audit_f4_polar.py
python -B tools/audit_f4_polar_jets.py
python -B tools/audit_f4_polar_walls.py
python -B tools/audit_f4_polar_stationary.py
python -B tools/audit_f4_polar_rows.py
```

The first script tests the prior small-face reduction. The
second reconstructs the Weyl enumeration in a different
frame, checks the matching low faces, and determines the
retained phase parities and first shifts on the connected
facets. The next three test Taylor forms, simultaneous
jet equations, divisibilities and the stationary-center
eliminations. The last tests the remaining row jets and
restricted Hessians, verifies the root directions, and
checks the height and equality comparisons used in §§22–27.
All six passed in the session. The valuation arguments,
degree comparisons, deformation lengths and non-dominance
arguments are mathematical deductions, outside the scope
of the computational checks.
