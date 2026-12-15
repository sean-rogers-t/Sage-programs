# Angular pencils for the E7 outer pairs at nodes 1 and 2

## Scope

Use the root Laurent ring and lowering letters of the
[E7 edge calculation](E7_ALL_EDGES.md). Write \(A\) for its normalized
complementary product, with the [vertex restrictions](E7_ALL_VERTEX.md).
Take either \((S,i,j)=(13,1,3)\) or \((24,2,4)\), where the
active support is \(S\), \(i\) the chosen edge and \(j\) the other
active node. The conclusion is that **no nonreal zero of the
edge string \(S_{d_i}\) belongs to the \(i\)-edge of \(A\)**,
uniformly in the two positive labels. This is an internal deduction
from Weyl character theory and the methods of the
[E6 outer proof](E6_ALL_OUTER.md). The tensor components here
have different sizes. We allow distinct initial eigenvalues
on those components.

## 1. The angular pencil in the full determinant

Delete \(i,j\) and take the angular simply connected subsystem.
For \(13\) it is A5 with \(j\) attached at the second node of
the chain \(24567\). For \(24\) it is the product of A2 and
A3 with chains \(31\) and \(567\). Thus the attachment weight
\(\nu\) has module \(\bigwedge^2\mathbb C^6\) or
\(\mathbb C^3\otimes\mathbb C^4\) after orienting the factors.
Put \(n=d_j+1\ge2\), \(m_i=d_i+1\), and
\[
  P=\chi_\nu,\qquad Q_0=\chi_{n\nu},\qquad
  Q_1=\sum_b\chi_{(n+1)\nu-\alpha_b},
\]
where \(b\) runs over the angular neighbors of \(j\).
Let \(x=x_i,\ y\) the \(j\)-letter centered off the angular system,
and \(\zeta^{m_i}=1,\ \zeta\ne\pm1\). Set \(\delta=0\) if
\(\zeta^n\ne1\), otherwise \(\delta=1\), and \(s=n+\delta\).

The numerator after grouping over the Levi deleting \(j\) and
dividing by its denominator starts
\[
 S_{d_i}(x)-y^n S_{d_i+n}(x)Q_0+
              y^{n+1} S_{d_i+n+1}(x)Q_1 + O(y^{n+2}).
\]
Indeed every prefix inversion of a minimal left Levi representative
contains \(j\). The first reflection in written order is \(s_j\)
of shifted cost \(n\). A second letter must be adjacent, and costs
one for angular neighbors or \(m_i\ge3\) for \(i\). The next
reciprocal denominator starts with \(1+y(1+x)P\) by the grade-one
root module. This gives the same two alternatives as in
[the E6 displacement calculation](E6_ALL_EDGES_REVIEW.md), §5.
At \(x=\zeta\) the normalized character first survives as
\(\gamma y^s Q_\delta\) with \(\gamma=-(1-\zeta^n)/(1-\zeta)\)
for \(\delta=0\) and \(\gamma=1\) otherwise.

To see the exact determinant implication, set
\(x=\zeta\exp(y^{s-1}w)\) and \(\beta=\partial S_{d_i}(\zeta)\ne0\).
Differentiate before substituting. Use \(D^2\chi_\lambda\)
divided by its highest monomial. This monomial has zero angular
exponent. The \(x,y\) pivot limits to a matrix with zero bottom
diagonal and nonzero mixed entry \(-a_j\beta\) for
\(a=C^{-1}d\). Its inverse first diagonal is \(O(y^{s-1})\).
Angular couplings have order at least \(1\) to \(x\) and \(s\)
to \(y\), respectively. Thus the Schur correction starts at
order \(s+1\), and the order \(s\) angular block is
\[
               \beta w(1+\zeta)D^2P+\gamma D^2Q_\delta.
\]
Before displacement the order was five with initial proportional to
\(W(x)S_{d_i}(x)^5(1+x)^5\det D^2P\), where \(W\) is edge curvature.
This follows from the same pivot with \(x\) variable. Its order
at \(\zeta\) is five. After displacement the full order is \(5s\)
since the coefficient in \(w^5\) is generically nonzero.

An initial of multiplicity \(l\) in \(x-\zeta\) can increase
the order by at most \(l(s-1)\), using its \(w^l\) term.
Multiplicativity forces equality on every factor. Consequently
if the edge of \(A\) contains \(\zeta\), the angular pencil
\[
                \det(z D^2P-D^2Q_\delta)
\]
has a positive-degree monic divisor over the angular Laurent ring
after inverting the leading angular coefficient of \(A\). Here
\(z\) is a nonzero constant multiple of \(w\). The angular
restriction at zero mass separates off the edge part by the
[edge review](E7_ALL_EDGES_REVIEW.md), §3. By the vertex restriction
only units need be inverted for \(13\). At \(24\) one may invert
both defining characters. A finite monomial cover for the centered
coordinates makes no difference to this necessary condition.

## 2. Why a monic factor would have to see a radial pole

On a simple component of vector size \(m\in\{3,4,6\}\) use
traceless log coordinates \(x_1,\ldots,x_m\) and
\(v=(m-1,-1,\ldots,-1)\). Write \(a=2\) when \(m=6\),
and \(a=1\) otherwise. At identity each angular block of either
Hessian is a positive scalar times the standard form. There is
no cross block by invariance. The third moment on each component
is a multiple of \(\sum x_i^3\), with mixed terms zero.
Write \(z_m\) for the ratio of the two Hessian scalars, with
\(Q_\delta\) in the numerator. On \(v\) the third-to-second
ratio for \(P\) is \(m-2a\). Section 3 shows for \(Q_\delta\)
that
\[
             (D_v^3-(m-2a)D_v^2)Q_\delta(1)>0 .
\]
Thus near \(z_m\) the linearized block after scaling by a
nonzero scalar is the compression to \(\sum x_i=0\) of
\(\operatorname{diag}(z-z_m+\gamma_m x_i)\), with
\(\gamma_m\ne0\).

Any positive-degree monic divisor specializes at identity with
at least one of the roots \(z_m\). The initial at that root of
the full determinant is the product of the determinant initials
of the blocks having that root, times a nonzero scalar. Each
block initial is a scalar times \(e_{m-1}(u_1,\ldots,u_m)\)
in independent coordinates \(u_i=z-z_m+\gamma_m x_i\),
by using basis \(e_i-e_m\). This elementary symmetric polynomial
is irreducible since it is primitive linear in the last variable,
with relatively prime coefficients. Distinct blocks give distinct
primes because they depend nontrivially on different coordinates.
Therefore the monic divisor contains one whole block in its
initial, whether the two initial eigenvalues coincide or differ.

On that component take \(x=\tau v\), putting all other logs at
zero. In \(z=z_m+\tau h\), the corresponding radial eigenvalue
has derivative \(-(m-2)\gamma_m\). The perpendicular eigenvalues
have derivative \(\gamma_m\), and any other block sharing \(z_m\)
has derivative zero. Thus the complementary initial is nonzero
at the simple radial root, forcing the divisor to contain this
actual eigenvalue by continuation along the line. Permutation
symmetry of the last \(m-1\) letters and the Weyl groups of the
other components makes the eigenvalue on that line equal to
\[
                           D_v^2Q_\delta / D_v^2P.
\]
The continuation is a rational identity in \(b=e^\tau\).
For \(Y=b^m\) the denominator times \(b^a\) is proportional
to \(a+(m-a)Y\), so it vanishes at
\(Y_0=-a/(m-a)\). This is a nonzero finite point where the
permitted defining factors are units, as the corresponding
defining value is proportional to \(m-1+Y_0\).
Section 3 proves that the numerator does not vanish there.
Thus the eigenvalue has a genuine pole. A monic equation over
the indicated localized Laurent ring cannot have this root.
A finite torus cover only requires replacing \(b\) by a power,
and the pole remains. This excludes the putative factor.

## 3. All-label verification of the two inequalities

Write \(d=a(n+\delta)\) and \(b^d Q_\delta=q_n(Y)\) on the line.
Let \(h_k=h_k(Y,1^{m-1})\) be the complete homogeneous functions.
For \(m=6\) the two partitions are \((n,n)\) and \((n+1,n,1)\).
Jacobi–Trudi gives
\[
  h_n^2-h_{n-1}h_{n+1},\qquad
  h_{n+1}h_nh_1-h_{n+1}^2-h_{n+2}h_{n-1}h_1+h_{n+3}h_{n-1}.
\]
On a tensor component let \(j=7-m,\ H_k=\binom{k+j-1}{j-1}\).
For \(\delta=0\) both factors are rows of length \(n\).
For \(\delta=1\) the two terms pair the hook \((n,1)\) with
the row of length \(n+1\) and interchange the roles. Thus
\[
             H_n h_n,\qquad
        H_{n+1}h_n h_1+(jH_n-2H_{n+1})h_{n+1}.
\]
An independent calculation uses interlacing to \(\mathrm{GL}_{m-1}\)
with the Weyl dimension formula for each interlacing partition,
including the dimensions of the companion tensor representations.

The scaled \(k\)-th moment is \((mY\partial_Y-d)^k q_n(Y)\).
At \(Y=1\) the \(l\)-th derivative of \(h_t\) is
\(l!\binom{t+m-1}{m-1+l}\). Hence the tangent difference in §2
is a polynomial of degree at most thirteen in \(n\).
At \(Y\ne0,1\) use the partial fractions of
\((1-Yu)^{-1}(1-u)^{1-m}\) in \(u\). For any fixed shift \(k\)
one gets
\[
           h_{n+k}=U(n,Y)+Y^{n+k}V(Y),\qquad \deg_n U\le m-2,
\]
where \(V\) is independent of \(k\).
Both exterior-square formulas cancel the \(Y^{2n}\) terms
identically before differentiation. At the pole it follows that
\[
         (mY\partial_Y-d)^2 q_n(Y)\big|_{Y=Y_0}
                   = F(n)+Y_0^n G(n),\qquad \deg F,\deg G\le10.
\]
The bound follows from two factors of degree at most four and
two derivatives. The tensor expressions obey the same bound.

The [checker](tools/check_e7_all_outer.py) compares both character
constructions at \(n=2,\ldots,23\) and obtains exact Newton
coefficients in the basis \(\binom{n-2}k\). Twenty-two values suffice
for the second identity since the sequences are annihilated by
\((E-1)^{11}(E-Y_0)^{11}\) for the forward shift \(E\).
To separate \(F,G\) it applies \((E-Y_0)^{11}\), then inverts this
operator on polynomials by triangular substitution. The coefficients
of the tangent difference and of \(F+G,F-G\) are all positive
through the indicated degrees, with no higher coefficients.
Entries give degree and value at \(n=2\).

| \(m,\delta\) | Tangent | \(F+G\) | \(F-G\) |
|---|---|---|---|
| \(3,0\) | \(8,\ 120\) | \(6,\ 200\) | \(6,\ 200/3\) |
| \(3,1\) | \(8,\ 720\) | \(6,\ 1240\) | \(6,\ 3160/3\) |
| \(4,0\) | \(8,\ 288\) | \(6,\ 162\) | \(6,\ 243/2\) |
| \(4,1\) | \(8,\ 1248\) | \(6,\ 6345/4\) | \(6,\ 22995/16\) |
| \(6,0\) | \(11,\ 960\) | \(8,\ 29440/27\) | \(8,\ 60160/81\) |
| \(6,1\) | \(11,\ 5760\) | \(8,\ 313120/27\) | \(8,\ 844960/81\) |

Therefore \(F>|G|\) throughout \(n\ge2\), proving the asserted
nonvanishing since \(|Y_0|<1\). These finite checks are identities
with explicit degree bounds, independent of the size of the
ordinary labels.

~~~sh
python -B tools/check_e7_all_outer.py
~~~
