# The second E8 inverse degree and the boundary of the 3875

For simply connected complex E8 use Bourbaki labels and
let \(N_\lambda\) be the generic degree of the Springer–Cayley
map of a nontrivial irreducible highest weight. By the
[all-weight theorem](E8_ALL_CLASSIFICATION.md) the geometric
inverse group is \(S_{N_\lambda}\).

**Theorem (project deduction).** The two smallest degrees
and the only weights attaining them are as follows.

| Highest weight | Representation dimension | Generic degree |
|---|---:|---:|
| \(\omega_8\) | 248 | 328,320 |
| \(\omega_1\) | 3,875 | 9,778,560 |

Every other \(\lambda\) satisfies \(N_\lambda\ge12\,441\,600\).
This last bound need not be sharp. The extremum is among
irreducible trace projections. The minimum among arbitrary
equivariant rational maps is a different question.

Use the [adjoint count](E8_ADJOINT_TORUS_DEGREE.md) for
the first row. The earlier [minimum](E8_ALL_MINIMUM.md)
and [strict gap](E8_ALL_MINIMUM_REVIEW.md) are independent
of this refinement. In the second row all corrections occur
away from the interiors of facets.

## 1. Exact degree for the 3875

Work on the root torus, the full torus here, and its
projective normal toric variety for the weight polytope.
As in the [exceptional degree calculation](EXCEPTIONAL_DEGREES.md),
the eight components of \(D\chi_{\omega_1}-y\) for a general
constant \(y\) are sections of the polytope line bundle.
On each boundary orbit the target monomial vanishes. A
radial equation forces the face character to vanish by
nonzero height. The other equations then impose a singular
zero. Once these intersections are finite and in smooth
charts, their multiplicities and the torus degree add up to
the normalized volume by the top intersection of the bundle.
A general torus fiber is finite and simple.

The only facet orbits come from deletions 2 and 8, since
each retained component must contain the sole active node 1
to span the required seven dimensions. There are 17,280 A7
defining simplexes of height 5 and normalized facet volume
one. There are 240 E7 adjoint facets of height 2 and normalized
facet volume 21,312 by [the E7 count](EXCEPTIONAL_DEGREES.md).
The retained simple roots give the entire saturated angular
lattice in each case. Pyramids from zero therefore give
\[
       \operatorname{Vol}=17\,280\cdot5+240\cdot2\cdot21\,312
                          =10\,316\,160.
\]

**Open facets.** Only the E7 adjoint needs checking. Let
\(X_j\) denote the fundamental characters of simply connected
E7 and \(G_{ij}=(DX_i,DX_j)\). The adjoint is \(X_1\).
The [Casimir calculation](tools/check_e8_all_second.py)
proves the identity in the polynomial character ring
\[
          (X_1,G_{11},\ldots,G_{17})=(1)
\]
using the Gram routine of the [full-volume tests](E78_FULL_VOLUME.md).
At a singular zero every displayed generator would vanish.
Only this direction is needed. A finite étale torus cover
preserves existence. The [independent calculation](E8_ALL_SECOND_REVIEW.md)
uses weight convolution and also seven A1 factors.

**Ridges.** In each E7 facet the only smaller faces with
singular zeros are the 56 E6 minuscule facets, each having
precisely 80 such points on its root torus with invertible
six-dimensional log Hessian. At each the E6 adjoint character
equals \(-3\). These are [the E6 orbit and smaller-face
checks](EXCEPTIONAL_DEGREES.md) of the E7 adjoint computation.
A defining simplex has no bad face. Each ridge belongs to
two facets, necessarily both E7 here, giving \(240\cdot56/2=6720\)
distinct bad ridges.

The representative ridge in the facet of
\(u=\omega_8^\vee\) is obtained by omitting 7 in E7.
Its second incident normal is
\(v=s_8u=\omega_7^\vee-\omega_8^\vee\), since \(s_8\)
fixes \(\omega_1\) and the retained E6 roots. The two
normals extend to a lattice basis and their orthogonal
kernel is exactly the E6 root lattice. Thus the open ridge
chart is smooth. For a deficit \(\sum n_i\alpha_i\) the
two orders are \(n_8,n_7-n_8\).

Use boundary parameters \(s,t\) and six torus letters \(z\).
In a monomial splitting write
\[
 \chi=(st)^{-2}H,\qquad
 H=P(z)+sA(z)+tB(z)+O((s,t)^2).
\]
Here \(P\) is the minuscule sum up to a monomial. The
order-one correction in either E7 character is the sum
of the E6 adjoint and 1 up to a monomial, since the E7
roots of seventh height zero are the E6 roots and there
are seven zero weights. Thus both \(A,B\) are units at
each point since \(-3+1=-2\).

Clearing gives radial equations with left sides
\(2H-sH_s,2H-tH_t\) and the six others have left side
\(D_z H\). The target occurs with factor \((st)^2\).
At the ridge singular zeros the radial equations have zero
derivative in \(z\) and radial block
\[
             \begin{pmatrix}A&2B\\2A&B\end{pmatrix}.
\]
Its determinant is \(-3AB\ne0\). The other diagonal
block is the invertible Hessian of \(P\). Every boundary
point therefore has length one, giving
\[
          N_{\omega_1}=10\,316\,160-6720\cdot80=9\,778\,560.
\]

## 2. Reducing the other weights to one chain

Write \(d_i\) for the labels and \(a=C^{-1}d\). If each
component of deletion \(j\) has an active label, then
\[
           N_\lambda\ge o_j a_j\prod_R D_R ,
\quad o=(2160,17280,69120,483840,241920,60480,6720,240).
\]
Here \(D_R\) is the degree of the angular map \(D\log f_R\)
of the retained character on the component root torus.
Dividing first by a monomial only translates the output.
The [facet and restriction lemma](E6_ALL_MINIMUM.md), §2,
supplies actual inverse points for this bound. It gives
\(D_R\ge1\) and \(D_R\ge D_{R'}\) for every active connected
subdiagram by a triangular extension of the angular equations.

Omitting node 2 gives A7 with labels
\(d'=(d_1,d_3,d_4,d_5,d_6,d_7,d_8)\) and height
\[
            a_2=H+8d_2,\qquad H=(5,10,15,12,9,6,3)d'.
\]
If \(d'\ne0\) it suffices to obtain \(H D_{A_7}\ge720\).
The exact test in §3 leaves only
\(1000000,\ 0000001,\ 1111111\).
The last one already works by deletion 5 with height at
least 98 and index 241,920. Write \(p=d_2\).

| Family | Condition | Lower bound and deletion |
|---|---|---|
| \(p\omega_2\) | \(p\ge3\) | \(2160\cdot15\cdot3^6\), node 1, restricting to \(2,4,5,6,7,8\) |
| \(\omega_1+p\omega_2\) | \(p\ge2\) | \(69120\cdot27\cdot2^6\), node 3, the same chain |
| \(\omega_8+p\omega_2\) | \(p\ge2\) | \(241920\cdot29\cdot2^4\), node 5, the chain \(1,3,4,2\) |

At \(p=0\) the two nontrivial cases are the stated minima.
The four remaining cases use deletion 8 in §4.

## 3. Chain test without a label cutoff

On \(A_k\) with sole active label \(p\) at an end the angular
degree is \(p^k\). In projective letters the character is
\(h_p\) or its dual. The projective map given by its first
log derivatives has no base point. On every coordinate
stratum apply homogeneity and the [complete-function lemma](E6_FULL_VOLUME.md).
Thus the hyperplane class pulls back to \(p\) times itself
and all general inverses are in the torus. Division by the
sum translates this to the log derivative of the logarithm.
In particular \(D\ge p\) for a label \(p\) anywhere by A1
restriction. A label in \(d'\) at least 16 suffices since
\(3\cdot16^2>720\).

For other chains use \(n=k+1\) letters modulo scale and
the Schur character of size \(b=\sum_i i d'_i\) in local
chain numbering. At \(r\) letters equal to \(x\) and
\(s=n-r\) equal to 1 write \(f(x)\) for the restriction.
The angular output with all entries \(b/n\) corresponds to
\[
              R(x)=nx f'(x)-rb f(x)=0,\qquad f(x)\ne0 .
\]
Choose simple roots away from 0 and 1. The axial derivative
is then invertible. Symmetry splits off the two possible
standard representations of the equal-letter groups. On
each nontrivial one test the second derivative of the original
character in a single log difference direction, since the first
derivative there vanishes. These tests suffice for simplicity.

The [rational checker](tools/check_e8_all_second.py) uses
\(e_i=n-i+\sum_{j\ge i}d'_j\). Expand the numerator alternant
by \(r\) rows, dividing out Vandermondes within each block.
For a decreasing subset \(L\) of \(l\) exponents put
\[
 d(L)=\prod_{i<j}\frac{L_i-L_j}{j-i},\qquad
 b(L)=\frac{2d(L)}{l^2-1}
 \left(\sum L_i^2-\frac{(\sum L_i)^2}{l}
                 -\frac{l(l^2-1)}{12}\right)
\]
for \(l>1\), using just the dimension for \(l=1\).
These are the value and the second derivative at identity
along a log difference. The latter is the trace form, with
Casimir eigenvalue the centered squared exponent norm less
the centered squared staircase norm. The difference has
squared norm two.

Thus \(N=(x-1)^{rs}f(x)\) is the signed sum over partitions
\(L,M\) of the exponents of sizes \(r,s\) of
\(x^{\sum L_i-r(r-1)/2}d(L)d(M)\) with Laplace signs.
Define \(U,V\) by replacing the respective dimensions by
\(b(L),b(M)\) in this sum. The two tests are nonvanishing of
\[
           (x-1)^2 U+2s xN,\qquad (x-1)^2 V+2r xN .
\]
Indeed the cross-block denominator has second log derivative
\(-2sx/(x-1)^2\) or \(-2rx/(x-1)^2\). The
[Jacobi–Trudi check](E8_ALL_SECOND_REVIEW.md) differentiates
the original character directly.

Count one inverse at identity by positive covariance.
For \(1\le r\le n/2\) count the admissible roots with
\(\binom nr\) positions per root, dividing by two for equal
sizes since swapping blocks inverts the ratio. Even at \(-1\)
the complementary subsets are distinct presentations of one
point. Different block sizes give disjoint configurations.
All these simple solutions persist at a common general output.
One can stop early with any of the bounds, taking maxima
with subchains. Prune a prefix when its height times its
bound reaches 720. This is valid under every extension by
restriction and height positivity. Both chain orders with
separate methods give the same three surviving nonzero
patterns in §2. No monotonicity in the labels is assumed.

## 4. E7 angular solutions on one line

The four remaining weights
\(\omega_2,2\omega_2,\omega_1+\omega_2,\omega_8+\omega_2\)
restrict by deletion 8 to E7 weights \(\tau\) in the table.
Set all E7 root letters but number 4 to one, the fourth
to \(t\), and put \(z=t+t^{-1}\). The coweight
\(\omega_4^\vee\) has integral coroot coefficients
\((4,6,8,12,9,6,3)\), so the character on this line is
a Laurent polynomial, a polynomial \(f(z)\) by inversion.

| \(\tau\) | Irreducible factor of \(f'(z)\) | Angular lower bound |
|---|---|---:|
| \(\omega_2\) | \(z^3+4z^2+4z-2\) | 30,240 |
| \(\omega_1+\omega_2\) | \(5z^6+26z^5+39z^4+z^3-29z^2-3z+3\) | 60,480 |
| \(2\omega_2\) | \(3z^8+16z^7+45z^6+38z^5-41z^4-54z^3+20z^2+24z-12\) | 80,640 |

The [Demazure calculation](tools/check_e8_all_second_angular.py)
verifies the factors and coprimality to \(f,f'',z^2-4\)
and the three transverse second moments along simple coroots
1, 2 and 5. These directions test the three irreducible
components A2, A1, A3 of the stabilizing Levi. Thus the full
gradient vanishes by symmetry and the axial equation, and
the full Hessian is invertible. The two lifts \(t\) of
each root are nontorsion. Indeed the first polynomial has
nonreal conjugates and the others are primitive irreducibles
with leading coefficient greater than one. A trace of a
root of unity is a totally real algebraic integer.

On the root torus a nontorsion point generates the entire
one-dimensional subtorus under Zariski closure. Its Weyl
stabilizer therefore fixes the coweight and has order
\(6\cdot2\cdot24\), giving orbit size 10,080. Distinct
traces give disjoint orbits since a lattice automorphism
preserving that line acts by a sign. Hence the table counts
simple solutions over one angular value. Each E8 weight
here has \(a_8\ge3\), so its degree is at least
\(240\cdot3\cdot30\,240=21\,772\,800\).
This completes the separation.

## Reproduction

~~~sh
PYTHONPATH=src:tools sage -python tools/check_e8_all_second.py
python -B tools/check_e8_all_second_angular.py
PYTHONPATH=src:tools sage -python tools/check_e8_all_second_review.py
~~~

The [independent review](E8_ALL_SECOND_REVIEW.md) reconstructs
the tests using separate formulas. This does not give an
ordering of all further degrees.
