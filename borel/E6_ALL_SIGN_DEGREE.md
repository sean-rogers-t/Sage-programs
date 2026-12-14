# E6 packet signs on a line or a homogeneous level

## Two facts about the sign divisors

Use the ordered Cartan of simply connected E6 over \(\mathbb C\)
and any finite list of distinct nonzero dominant integral weights.
Use trace normalization as in [the classification](E6_ALL_CLASSIFICATION.md).
For a nonempty subset of the list take the product of its packet
signs. Let \(D\) be the reduced union of the **nonconical** affine
hypersurfaces on which this quadratic character ramifies. No
assumption on its conical ramification is needed.

**Theorem (project deduction).** The ordinary degree of \(D\)
is at least 13. For every nonconstant homogeneous polynomial \(f\)
on the Cartan, at least one component of \(D\) dominates the
\(f\)-line. In fact for the latter assertion one may use the same
component for all such polynomials.

The second assertion will concern general levels. The first gives
enough distinct simple intersections on a general line for the
arithmetic argument. Neither requires that every individual map
have just one nonconical branch.

## 1. The plane and two degree tests

Use the fixed plane of the even sign subgroup in the central D4
as in [the triangular sign theorem](WALL_E6_JOINT.md) and
[its audit](E6_ALL_SIGN_AUDIT.md). Its perpendicular complement
is the four-dimensional D4 reflection space. Along the plane
the Hessian splits into the plane block and a scalar D4 block.
Use the ordinary rows of that theorem first, then the 27, its
dual and the 650, as in [the alternative sign proof](E6_ALL_JOINT.md).
Take the first row present in the chosen product. The corresponding
plane fold has an ambient branch in \(D\), because its meridian
is even in every later row. We use a further choice of fold for
the 650 below. All Weyl translates of such a branch are again in
\(D\), since the packet signs are unchanged by transport.

Here are two details for estimating the degree from this plane
when the branch can be singular or reducible elsewhere.

* Let \(P(y,z)\) cut out \(D\) in linear coordinates on the
  plane and its complement. Take a nonzero coefficient in
  \(z\) of **lowest total \(z\)-degree**, say \(P_\alpha(y)\).
  It vanishes on every plane image curve obtained from these
  ordinary folds. In fact at such a point the image of the
  critical locus is locally a smooth hypersurface with normal
  in the plane. Its projection onto \(z\) is a submersion.
  On that hypersurface vary \(z\) freely from zero. The leading
  term of \(P\) is the whole homogeneous polynomial of lowest
  \(z\)-degree evaluated at the original \(y\), hence every
  coefficient vanishes. This applies even when \(P(y,0)\)
  vanishes identically. The same coefficient works on every
  such arc.
* Suppose the plane output has pole order \(h>0\) and its
  projective slope moves to exact order one in a parameter
  \(\epsilon\). Write it in a finite chart as
  \((Y,YR)\), \(Y=\epsilon^{-h}\) times a power series unit and
  \(R-r\) a parameter. If a nonzero polynomial of degree \(d\)
  vanishes on the arc, its leading binary form must have
  multiplicity at least \(h\) at that direction. Indeed divide
  by \(Y^d\) and compare the leading term with lower degrees.
  If \(h\) is rational of denominator \(l\) and the units and
  slope use ordinary integral powers, one needs multiplicity
  at least \(lh\), by separating fractional parts. At the
  same slope, two different germs of \(1/Y\) as analytic
  functions of \(R-r\), both vanishing to order \(h\) integral,
  require multiplicity at least \(2h\). The polynomial after
  division is divisible by both distinct graph equations in
  the convergent local ring. Set \(1/Y=0\) in that divisibility.

For horizontality use the same arc. Constancy of \(f\) on a
nonconical component must have nonzero value. Indeed an
irreducible hypersurface in \(f=0\) would be a homogeneous
component. Thus \(f\) restricts to a nonzero binary form on
the plane. If \(h>1\), its multiplicity in the limiting direction
would have to be \(h\deg f>\deg f\), impossible.

## 2. The ordinary rows

For these rows use the same vertex fold as in §2 of the
triangular proof. Its pole order is \(A=a+b\) for a hexagon,
\(A=4d/3\) for a triangle at \(d\omega_1\) or \(d\omega_6\).
Here \(a,b\) are the projected coordinates in that proof. The
first change in projective slope has exact order one. The
units in the plane expansion use ordinary integral powers by
the implicit equations for the two lowering variables after
stripping the vertex. In every case \(A>1\), proving the
homogeneous assertion.

For a hexagon the height is
\[
 A=2d_1+2d_2+3d_3+4d_4+3d_5+2d_6 .
\]
The A2 symmetry on the plane supplies six distinct projective
directions unless \(a=b\), when it gives three. This is the
orbit of an interior chamber vector, identified up to sign.
An unbalanced hexagon has \(A\ge3\), so the degree is at least
18. A balanced hexagon has even \(A\), by
\(2(d_1-d_6)+d_3-d_5=0\). Thus the same bound holds for \(A\ge6\).
The triangle has three directions. At \(d=2\) the denominator
three gives a bound \(3\cdot8=24\). At \(d\ge4\) the bound
is greater than 12 as well.

This leaves the adjoint, \(2\omega_2,\omega_4,3\omega_1\) and
\(3\omega_6\) among the ordinary rows. For the adjoint the
[unique branch](E6_ARITHMETIC_MONODROMY.md) has degree 8748.
For the last four rows the plane curve alone suffices. Exchange
the diagram to treat the dual triangle. In each of the three
remaining calculations the two vertex exponents are \(2,2\).
Write \(m_{bc}\) for the plane weight multiplicities by deficits
from this vertex. Put
\[
      M_{ij}=\sum m_{bc}(2-b)^i(2-c)^j x^b y^c,\quad
      U=M_{10},\quad V=M_{01},\quad Z=x^2y^2 .
\]
The plane map, up to an invertible linear transformation, is
\((U/Z,V/Z)\). The equation \(M_{20}M_{02}-M_{11}^2=0\)
has an invertible \(y\)-derivative at zero. Its unique solution
\(y=y(x)\) there begins \(-x\) and parametrizes the selected
plane critical arc. The 91 columns
\[
              U^i V^j Z^{12-i-j},\qquad i+j\le12 ,
\]
restricted to that solution through \(x^{179}\), have rank
91 for each row modulo 1013 and also modulo 1031. This proves
linear independence in characteristic zero. The coefficients
are rational with denominators units at those primes by the
implicit recurrence. Hence no polynomial through degree 12
vanishes there. As a negative control the same test with
exponents \(1,1\) on the adjoint has rank **90**. We used its
ambient branch degree above.

## 3. A pair of complex poles for the last three rows

Use plane letters \(A,B,C\) with \(p=ABC\), \(s=A+B+C\),
\(t=AB+AC+BC\). Their ratios \(A/B,B/C\) are the two plane
root characters. For the 27 take \(p=1\), for the 650 take
the projective tuple. Keep the notation of §§5–6 of the
[joint proof](E6_ALL_JOINT.md), so the characters are
\[
      f_1=s^2+6t,\qquad f_2=g/p^2,\qquad
      g=(s^2+6t)(t^2+6sp)-8stp-7p^2 .
\]
The differential operators \(D_1,D_2\) are the log derivatives
in \(A,B\) each minus that in \(C\). For \(P=f_1,g\) write
\(U=D_1 P,V=D_2 P,J=\det(D_i D_j P)\). The actual first output
is proportional to \(U/p^{2/3}\) or \(U/p^2\) respectively.
Write \(R=V/U\). The transverse second derivative on a D4
simple coroot is
\[
          4t/p^{2/3},\qquad
          4(t^3+p s^3+11pst-3p^2)/p^2
\]
respectively. For the second formula use the tensor subtraction
\(27\otimes27^*=1+78+650\). The D4 adjoint contributes 24
to the simple coroot second moment. Together with the six triality
terms the 78 therefore contributes \(12+4st/p\).

Look at \(B=1,C=0\), at either root of \(2A^2+A+2=0\).
For each row the following statements hold there.
The determinant \(J\) vanishes, \(J_A\), \(U\) and the transverse
numerator are nonzero, and \(R\) changes to first order on
\(J=0\). In fact the residues of
\[
  J_A(U V_C-V U_C)-J_C(U V_A-V U_A)
\]
modulo that quadratic are
\(-7200A-2880\) and \(6907275A/16+11791575/8\).
The limiting slopes are respectively the roots of
\[
                  4R^2-7R+4,\qquad 34R^2-67R+34.
\]
Permuting the letters gives six distinct slopes for each row,
disjoint between rows. All are nonreal. These identities also
verify that nearby generic critical points give ordinary folds
in the full map. The transverse block is invertible, the plane
determinant vanishes simply and the critical restriction has
nonzero derivative by slope variation. The resulting ambient
branch is nonconical because the radial direction is not
tangent at the selected plane points.

For the 27 and dual use the sign and separation proved in §5
of the joint proof and the [minuscule branch degree 6480](EXCEPTIONAL_MINIMAL_MONODROMY.md).
For horizontality the pole order is \(2/3\). A homogeneous
polynomial constant and nonzero along that branch would restrict
to a binary form with multiplicity \(2\deg f/3\) in **both**
directions at \(B=1,C=0\). Both occur on the same branch, by
irreducibility or just the plane conic. This is impossible.
Negating the target gives the dual conclusion.

**A second odd branch test for the 650.** Here the pole order
is two, sufficient for horizontality. To prove oddness take this
row last, so we need no comparison with a later entry. Work in
the actual effective fixed torus, where the projective tuple is
unambiguous. Any other fixed-plane critical point giving the
same output along a general arc must approach a pole with
the same nonreal slope. If the three orders of the letters are
distinct, the leading term is a single vertex, with real
direction. If all are equal there is no pole. In the remaining
case invert if necessary and permute to reach the open part of
a coordinate line. At \(B=1,C=0\)
\[
 (U,V)=2A^2(2A^2+12A+1,\ A^2+12A+2),\quad
 J=144 A^5(2A^2+A+2).
\]
These outputs cannot vanish together for \(A\ne0\). Thus there
are exactly six possible oriented coordinate-line limits and
their inverses. The six slopes are distinct before adding the
inverses. At any one of these six points the critical arc is
a single graph over \(R\). The opposite limit gives its inverse
graph by torus inversion and therefore the **negative** output
at precisely the same value of \(R\). Hence no second fixed-plane
critical point gives the selected general output. This reasoning
also applies after algebraic base change of the arc parameter,
so rules out a dominant family of competitors.

At a very general such point fixed boundary limits are excluded
by the same strongly convex cone and rational-line argument as
in the [weighted sign audit](E6_ALL_SIGN_AUDIT.md). The fixed
kernel normal lies in the plane, so any fixed interior competitor
must be critical for the plane map. Thus the weighted parity
argument gives oddness for this branch. It gives oddness for
all six coordinate-line choices and for their inverses. In each
of six directions there are two distinct germs of \(1/Y\) of
order two, by inversion. Consequently any nonzero plane polynomial
obtained in §1 has degree at least \(6\cdot4=24\). This completes
the lower bound for every nonempty product of signs.

## Reproduction and scope

~~~sh
sage -python tools/check_e6_all_plane_degree.py
~~~

The [checker](tools/check_e6_all_plane_degree.py) uses integer
weight recursion, implicit series modulo two different primes,
and characteristic-zero polynomial operations at the complex
poles. It also checks the entire 650 transverse moment with the
constant term from the D4 adjoint included. The ranks certify
the finite low-height implication only. The general fold and
degree reasoning uses the earlier sign theorem and the geometric
arguments above. No exact degree for an arbitrary branch, and
no assertion of uniqueness of a full 650 critical inverse over
an ambient branch, is used.
