# Angular tests for E8 longer strings

Use the [path conventions](E7_ALL_PATH.md), the E8
[diagram calculation](tools/check_e8_all_path.py) and the mass
pencils of [the selection proof](E7_ALL_PENCILS.md). The following
are project deductions for the E8 application.

* At a block with its mass retained, the mass and private angular
  submatrix has no eigenvector whose mass coordinate vanishes,
  for general private angles, with any shared outgoing components
  put at identity. For several final arrivals the same holds when
  just one simple angular component is kept, and the angular minor
  has simple spectrum.
* When a single final block loses its mass by the height equation,
  there is no monic positive-degree selection of its pure angular
  pencil in any of the following cases. The one remaining case,
  a single \(T_2\), needs the next coefficient in the original
  problem.

Here \(T_m\) is a defining character on \(m\) letters of product
one. Duals are allowed by inverting the corresponding alphabet.
The second column gives all possible denominators depending on the
final angles, ignoring factors living on earlier angles. Indeed
the [angular exponents](E8_ALL_VERTEX.md), §1, on a private
component count the total rank of the other private components
of this parent minus one, truncated at zero.

| Outgoing character | Possible inversions | Test |
|---|---|---|
| \(T_3,T_4\) | none | §1 |
| \(T_2T_3,T_2T_5\) | \(T_2\) only | §§1–2 |
| \(T_3T_5\) | either defining sum | §1 |
| \(\wedge^2\mathbb C^5,\wedge^2\mathbb C^7\) | none | [size five](E7_ALL_ANGLES.md), §1 here for seven |
| D5 half-spin | none | [spin pencil](E7_ALL_BRANCH_SPIN.md) |
| E6 minuscule | none | [fifth-degree calculation](E8_ALL_MINUSCULE.md) |

The last two are different. D5 can occur with a mass or with
other arrivals. The E6 minuscule occurs only as the single
terminal block at \(78,i=8\).

## 1. Type A components of size at least three

Compare \(P\), the character in the table, with
\(Q=\chi_{n\nu}\) in the ordinary case or
\(Q=\sum_b\chi_{(n+1)\nu-\alpha_b}\) in the corrected case,
where \(b\) runs over outgoing attachments. Here \(\nu\) is
the highest weight of \(P\), and \(n\ge2\) or \(n\ge3\),
respectively. The mass powers are 1 and \(N=n\) or \(n+1\).
A shared outgoing component frozen at identity supplies its
actual dimension in each summand.

For a defining alphabet of size \(m\) with a companion of
size \(s\), use
\[
 (m,s)=(3,1),(3,2),(3,3),(3,4),(3,5),
          (4,1),(5,2),(5,3).
\]
Size one means absent. At \((4,1)\) only the ordinary case is
required. The list includes the private sizes with a frozen
shared component from the rooted calculation. A frozen
companion in an ordinary single private comparison can always
be removed by constant rescaling. For the exterior square in
size seven take \(m=7,s=1\), and use \(a=2\) there, \(a=1\)
otherwise. In each case use the line
\(v=(m-1,-1,\ldots,-1)\) on this alphabet with the others at
identity. We have
\[
 D_v^3P(1)=(m-2a)D_v^2P(1),\qquad
 (D_v^3-(m-2a)D_v^2)Q(1)\ne0 .
\]
On this line with parameter \(b\), at \(b^m=-a/(m-a)\),
\[
                 D_v^2P=0,\quad D_v^2Q\ne0 .
\]
The defining sums that can be inverted in this calculation are
nonzero there. Moreover for the tensor pairs \(2,3\), \(2,5\),
\(3,5\), the ratios \(D_v^2 Q(1)/D_v^2 P(1)\) of the two
components are distinct.

Here is the verification of these uniform identities. On the
line put \(y=b^m\), \(h_j=h_j(y,1^{m-1})\),
\(H_j=\binom{j+s-1}{s-1}\). Then \(b^{aN}Q\) equals
\[
 H_n h_n,\qquad
 H_{n+1}h_n h_1+(sH_n-2H_{n+1})h_{n+1}
\]
for the two colors on defining factors. In exterior size seven
use the Schur functions of partitions \((n,n),(n+1,n,1)\),
respectively. The [checker](tools/check_e8_all_outer.py)
compares Jacobi–Trudi with interlacing and Weyl dimensions.
Apply \((my\partial_y-aN)^j\) for a moment of order \(j\).

At \(y=1\) the derivative formula
\(h_k^{(l)}(1)=l!\binom{k+m-1}{m-1+l}\) gives degree at most
15 in \(n\) through the third moment. At a pole the second
moment has form \(F(n)+y^nG(n)\) of degrees at most 12.
Indeed partial fractions in the generating variable give
\(h_{n+k}=U_k(n,y)+y^{n+k}V(y)\) with degree at most \(m-2\)
in the polynomial part and fixed \(V\). The exterior-square
Jacobi–Trudi combinations cancel the \(y^{2n}\) terms before
differentiation, just as in [the smaller calculation](E7_ALL_OUTER.md),
§3. Taking 26 inputs from \(n=2\) therefore determines both
polynomials, by applying \((E-y)^{13}\) for forward shift \(E\)
and inverting it on polynomials of degree at most twelve.

The checker verifies positive Newton coefficients up to possible
zeros, with positive constant term, for the tangent difference
and \(F\pm G\) from each required starting argument. In
\((3,1)\) corrected it starts at four and checks \(n=3\)
separately, where the tangent difference is \(-36\) and the
pole numerator \(171/4\). The tensor ratio differences have
strict sign by the same Newton test. These comparisons include
all large labels by the stated degree bounds.

For clarity, the implication for a mass block uses the
[private variation argument](E7_ALL_ANGLES.md), §3. At identity
restrict to a simple component. Its limiting eigenspace splits
by compression of a diagonal with distinct trace-zero entries,
using the cubic difference. Every limiting eigenvector pairs
nontrivially with the variation \(\xi\), since otherwise it would
be a coordinate eigenvector with sum zero. A component of rank
one has this property directly. For an eigenvector with zero mass
coordinate the omitted mass equation, to first order, is
\((N-1)\rho D^2P(\xi,v)=0\), with nonzero spectral ratio \(\rho\).
This is impossible. Distinct tensor ratios prevent cancellation
between private components. The same test for the exterior
square in size five is proved in the linked calculation.

For the terminal angular test the initial of the block at
its identity ratio is \(e_{m-1}(u_1,\ldots,u_m)\) in the
independent coordinates \(u_i=z-z_0+\gamma x_i\), with
\(\sum x_i=0,\ \gamma\ne0\). This is irreducible by primitive
linearity in \(u_m\). Any monic selection through this block
takes its whole initial. On the indicated line the radial
eigenvalue is simple to first order and is the rational
function \(D_v^2Q/D_v^2P\) by symmetry. Thus the selection
must contain it by continuation, impossible at its pole.
This is the argument of [E7 outer §2](E7_ALL_OUTER.md),
which uses just these moment tests.

## 2. The smaller tensor block and spin

To exclude selection of the \(T_2\) eigenvalue alone, fix
that alphabet at identity and vary the other of size \(m=3,5\).
Its rational eigenvalue has denominator \(2T_m\). In the
ordinary case its numerator is proportional to \(h_n^{(m)}\).
In the corrected case it is a nonzero multiple of
\(h_{n+1}^{(m)}\) modulo \(T_m\), since \(h_{n-1}^{(2)}\)
and \(h_{n+1}^{(2)}\) have different second moments. These
complete functions are nonzero modulo \(T_m\) at product one.
Indeed for even degree \(2l\) the term \(e_2^l\) survives,
and for \(2l+3\) use \(e_2^l e_3\) in the generating series,
with \(e_3=1\) in size three. Thus this eigenvalue also has a
forbidden pole. A finite connected cover preserves all these
local and rational tests.

For D5 use [the half-spin calculation](E7_ALL_BRANCH_SPIN.md),
§§1–4, including the exact fourth moments for both colors.
The pure angular monic test is already proved there. When the
mass is retained the first variation is zero. At order two the
angular variation has the form
\[
 cI+\alpha\operatorname{diag}(\xi_j^2)+2\beta\xi\xi^t
                    \quad\text{up to scale},\quad\alpha\ne0 .
\]
An eigenvector orthogonal to \(\xi\) at distinct nonzero squares
would be a coordinate vector. This gives the same first-order
contradiction from the omitted mass equation, since that
equation uses the second moments. It also gives simple angular
spectrum. For either private test, real positivity gives a
diagonalizable pencil, so failure of simple full spectrum would
give a zero-mass eigenvector too. No angular root is a full root
in the one-component test, by the nonzero mixed pairing and
the simple angular minor.
