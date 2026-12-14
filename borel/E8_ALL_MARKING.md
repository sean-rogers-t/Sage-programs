# Keeping the Weyl marking in type E8

**Theorem (project deduction).** On a general Lie path as in
[the specialization theorem](E8_ALL_SPECIALIZATION.md), let
\(f:X\to Y\) be the smooth projective coset curve of any
proper subgroup \(H<W(E_8)\) in the marking cover. There
are only finitely many closed points \(x\) of \(X\) with
\[
                 k(x)=k(f(x)),\qquad [k(x):k]<60m .
\]
Here \(k\) is a number field, the group is split, and \(m>0\)
is the degree of the prescribed effective pole divisor \(A\).
The purpose of the bound is to retain a marking when passing
from an ordered Cartan inverse to a Lie algebra inverse.
The proof uses the [two-prime method](E7_ALL_MARKING_PATHS.md)
and a separate estimate for the 120 root lines.

~~~sh
python -B tools/check_e8_all_marking.py
~~~

The [check](tools/check_e8_all_marking.py) tests the root
enumerations, determinant corrections, Hankel identities and
strict numerical bounds.

## 1. Reflections and differentials

Pass to a maximal proper subgroup. Residue equality persists
and the intermediate map is finite. The full marking group
occurs by §1 of the specialization proof. A general path
meets the Lie discriminant in \(240m\) simple finite points.
Indeed the discriminant restricts to the square of the product
of the positive roots, the adjoint quotient is smooth at a
general regular point of this divisor, and the ordered chart
is a simple reflection quotient there. After the double
base change a single root vanishes simply. The leading
directions at the poles are regular semisimple, with no
marking ramification. If \(H\) contains no reflections,
each inertia involution acts freely on the cosets. Thus
\(\deg\operatorname{Ram}(f)/(2\deg f)=60m\) and
[Song–Tucker–Vojta as stated by Faber et al., Theorem 4.3](https://websites.umich.edu/~zieve/papers/preimage.pdf#page=11)
gives the conclusion.

Otherwise let \(\Psi\) be the subsystem of roots whose
reflections lie in \(H\), put \(s=|\Psi^+|\), and denote
the positive root products by \(\Phi_\Psi,\Phi\) for
\(\Psi,E_8\). The ratio transforms by a sign of
\(H/W(\Psi)\). Suppose \(b\ne0\) is a homogeneous
polynomial of degree \(l\) of this same sign. Set
\[
                    U=b\Phi_\Psi/\Phi,\qquad M=120-s-l .
\]
Then multiplication by \(U\) after pullback gives an inclusion
\(f^*\omega_Y(MA)\to\omega_X\). On the marked curve the
simple poles at wall crossings are canceled by ramification
and regularity of differentials descends. Homogeneity gives
the estimate at poles of the path. Nonzero polynomial tests
remain nonzero there or at a chosen ordinary parameter as
needed by general positioning.

Let \(q\) be an \(H\)-invariant homogeneous polynomial
of degree \(c\) outside the \(W\)-invariants. Its values
are outside the geometric base field on a general path
and have poles bounded by \(cf^*A\). For \(M>2c\) the
[two-prime interpolation](E7_ALL_SPECIALIZATION.md), §3,
gives finiteness for
\[
                              d<(M-c)m .                      \tag{1}
\]
Here and below \(d\) denotes a fixed degree of primes with
unchanged residue field. Recall the proof. Infinitely many
would give either a moving prime or infinitely many rigid
primes with moving pairwise sums, by the Abel image and
Mordell–Lang as in [the path proof](E8_ALL_SPECIALIZATION.md),
§2. Avoid the finitely many exceptional points and take
disjoint projections. A moving effective divisor has dependent
canonical evaluations by Riemann–Roch. Use a dependence
over \(k\) on the one prime or the pair. It has full support
by conjugacy and individual rigidity in the latter case.

For projected divisor \(S\), applying the dependence to
\(Uq^j f^*\) gives \(P_j\in H^0(Y,S-(M-cj)A)\) for
\(j=0,1,2\), with simple pole coefficients
\(a_yq(x_y)^j\), \(a_y\ne0\), at the selected \(x_y\)
above \(y\in S\). Here and below use divisor notation for
sections of a line bundle. This is residue duality. The
lists annihilating the allowed differentials are exactly
these principal parts by the residue theorem and
Riemann–Roch. Negative twist ensures uniqueness. The
one-prime case is excluded by \(d<Mm\). On a pair,
\(P_0P_2-P_1^2\) has only simple poles on \(S\), hence is
zero by \(2d<(2M-2c)m\). Therefore \(P_1/P_0\) interpolates
\(q\) with extra pole degree above \(cA\) at most
\((2d-Mm)/2\), by the divisor of \(P_0\) as a section.
For a fixed first prime and varying second prime, differences
have pole degree at most \(cm+2d-Mm<d\). Thus all graphs
coincide, forcing \(q\) into the base field. This proves (1).

## 2. Finding the polynomials

If \(L=\operatorname{span}\Psi\) is proper, \(H\) is its
full stabilizer by maximality and irreducibility. All roots
in \(L\) lie in \(\Psi\) and none is perpendicular to \(L\).
The subsystem is parabolic by moving a general point of
\(L^\perp\) to the closed chamber. Enumerating the subdiagrams
with no perpendicular root gives the following possibilities.

| Rank | Positive root counts |
|---|---|
| 6 | 8, 12, 15 |
| 7 | 14, 16, 22, 23, 28, 37, 42 |

The action of \(H/W(\Psi)\) on \(L^\perp\) is faithful
by the point-stabilizer description. This space has a full
invariant lattice. Its finite integral orthogonal group here
has order at most 12 in dimension two and 2 in dimension
one, by the possible integral traces of rotations.
Interpolate the sign on a free orbit by polynomials of
degree at most the orbit size minus one, project to the
sign and take a nonzero homogeneous part. This gives
\(l\le11,1\) respectively. Use the squared norm of the
projection to \(L\) for \(q\). Thus \(M-c\ge60\).

In full rank the possible types lie among the simply laced
rank-eight diagrams with square Cartan determinant, by
unimodularity of E8. The polynomial \(q\) can be a sum
of squared norms on an isotypic part if there is more than
one type. With repeated copies of a single type use the
sum of fourth powers of their norms. For irreducible
\(A_8,D_8\) use the sum of fourth powers of their root
evaluations. The latter two quartics are not proportional
to squared total norm squared, as checked on two vectors.
The E8 invariants of degree four have dimension one by
[Steinberg, Theorem 24 and degree table](https://sites.math.washington.edu/~billey/classes/Hopf.algebra/bulletins/SpringerYaleNotes.pdf#page=137).

To compute \(b\), take the chamber-preserving lift of
each diagram symmetry. The required character is its
determinant. A permutation of equal components contributes
its sign just for odd rank. Multiply by the Vandermonde
in their squared norms in those cases. Correct the internal
diagram determinants as follows, multiplying over all copies.

* The \(A_j\) reversal has determinant
  \((-1)^{\lfloor j/2\rfloor}\). In the negative case take
  the cubic power sum on the trace-zero coordinates.
* The \(D_j\) reversal for \(j\ge5\) uses the coordinate
  product. For \(D_4\) use the Vandermonde on the three
  fourth-power sums for the vector and two half-spin orbits.
  They are permuted by triality, and distinct.
* The \(E_6\) reversal has positive determinant and \(E_7\)
  has no diagram symmetry.

There are two improvements. For \(D_8\) a reversal exchanges
the two spin cosets and cannot preserve the chosen E8
overlattice. For \(A_1^8\) that overlattice gives a binary
doubly even self-dual code of dimension four, by evenness
and unimodularity. It contains the all-ones word. In a
generator matrix with that first row all columns are distinct,
since equal columns would give a dual word of weight two.
The lower three entries therefore exhaust the binary affine
three-space. Every code permutation is affine there, hence
even by translations and elementary additions. In both
cases \(l=0\).

The checker enumerates the sixteen possible determinant
types, allowing extra types if no embedding exists. In
all but \(E_7+A_1\) the bounds give \(s+l+c\le60\) and
\(M>2c\). This proves the desired assertion in those cases.

## 3. The root lines

In the remaining case \(H=W(E_7)\times W(A_1)\) since
there are no diagram symmetries. This is the stabilizer
of a root line, of index 120. Let \(q\) be the square of
that root evaluation. It has field degree 120 by the
marking and separation at a general value. Here \(l=0\),
\(M=56\), \(c=2\). We need only address \(54m\le d<60m\).

Assume infinitely many primes occur. In the moving
one-prime case pass directly to §4. For rigid primes
\(D,E\) take their projections \(D',E'\), put \(S=D'+E'\)
and use the dependence of §1 for \(0\le j\le7\), so
\[
                     P_j\in H^0(Y,S-(56-2j)A).
\]
The residue matrix of the Hankel array \(P_{i+j}\)
has rank at most one. Hence every square minor with
available entries has at most simple poles on \(S\).
Three-row minors with sum \(u\le9\) of row and column
indices vanish by \(2d<(168-2u)m\).

Write \(K=P_0P_2-P_1^2\). If \(K=0\), put \(r=P_1/P_0\).
The minors on rows \(0,1,2\) and columns \(0,j-2,j-1\)
give \(P_j=P_0r^j\) successively for \(j=3,4\), since
they reduce to \(-P_0(P_j-P_0r^j)^2\).
Thus \(r\) interpolates \(q\) with pole excess above \(2A\)
of degree at most \((2d-56m)/4<16m\). For fixed \(D\)
this accommodates only finitely many \(E\), by the graph
argument of §1 and \(34m<d\).

For the remaining pairs put
\[
 R=(P_0P_3-P_1P_2)/K,\qquad L=(P_2^2-P_1P_3)/K .
\]
Recurrence \(P_{j+2}=RP_{j+1}+LP_j\) holds through \(j=5\)
by the initial equations and the minors on \(0,1,j\) and
\(0,1,2\). Hence
\[
 (P_5P_7-P_6^2)/K=(-L)^5,\qquad
 (P_0P_7-P_1P_6)/K=R^5+4R^3L+3RL^2 .
\]
Let \(Z_K\) be the divisor of zeros as a section of \(S-108A\).
The pole bounds for the left sides are \(20A+Z_K\) and
\(10A+Z_K\). Thus the poles of \(R,L\) are bounded by
\(2A+B,4A+B\) respectively, for
\[
     B=\lfloor Z_K/5\rfloor,\qquad
     \deg B\le(2d-108m)/5<12m/5 .
\]
Indeed the first bound treats \(L\), and if twice the
pole excess of \(R\) exceeds that of \(L\) the term \(R^5\)
dominates in the second. This rational \(B\) misses \(D',E'\)
by degree. Taking residues gives \(q^2=Rq+L\) on \(D,E\).

For fixed \(D\) choose two distinct quadratics by varying
\(E\). A fixed one cannot work infinitely often by the
degree of \(q\). Put \(V=R_1-R_2,\ W=L_1-L_2\). Then
\(Vq+W=0\) on \(D\) and \(V\) has no zero on \(D'\),
since otherwise both differences vanish identically by
conjugacy and the pole bounds. The resultant
\(W^2+R_1WV-L_1V^2\) vanishes on \(D'\), with poles
bounded by \(8A+3(B_1+B_2)\) of degree less than
\(22.4m<d\). Thus \(r_D=-W/V\) solves the first quadratic
identically and interpolates \(q\) on \(D\). The root
bound gives \(B_D=((r_D)_\infty-2A)_+\le B_1\).

## 4. Recovering all invariants

In the rigid case choose \(D,E\) with different \(r_D,r_E\).
This is possible by the degree of \(q\). The functions differ
everywhere on \(D'\) by conjugacy and
\(2m+\deg B_D+\deg B_E<d\). Apply the dependence to
\(U(q-f^*r_E)F f^*\) for each homogeneous \(H\)-invariant
polynomial \(F\) of degree \(h\le30\). The evaluations at
\(E\) disappear. Residue duality gives
\[
        V_F\in H^0(Y,D'+B_E-(M'-h)A),\qquad M'=54 ,
\]
with simple pole coefficients at \(D'\) equal to a fixed
nonzero multiple at each point of the corresponding value
of \(F\). In the moving case omit the factor \(q-f^*r_E\)
and take \(B_E=0,M'=56\). Uniqueness holds because
\((M'-h)m>\deg B_E\).

Let \(Z\) be the zero divisor of \(V_1\) as a section.
It misses \(D'\), and
\(\deg Z=d+\deg B_E-M'm<8.4m\). The ratios \(r_F=V_F/V_1\)
interpolate the selected values of \(F\) with poles at
most \(hA+Z\). For products with total degree \(j\le30\),
\(V_{FG}-r_F V_G\) has zero principal parts on \(D'\).
It therefore belongs to
\[
                  H^0(Y,B_E+Z-(M'-j)A)=0 .
\]
Thus the ratios are multiplicative within the degree bound.
They are linear in each degree by uniqueness. For every
\(W\)-invariant of degree at most 30 they agree with its
given path value by the same principal-part argument.

The invariant generators for \(H\) have degrees
\(2\) and \(2,6,8,10,12,14,18\). The E8 generators have
degrees \(2,8,12,14,18,20,24,30\), by the invariant theorem
cited above. Choose generators over the split field by
homogeneous bases modulo products. Substituting the ratios
for the \(H\)-generators therefore solves all eight defining
equations over \(k(Y)\). This would give a rational point of
the connected generic marking quotient of degree 120, which
is impossible. This completes the marking estimate.
