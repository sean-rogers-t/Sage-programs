# Higher-pole exclusion at two sign rows on a connected F4 facet

**Claim.** Take at least two positive ordinary Dynkin labels in the
[height reduction](F4_HEIGHT_REDUCTION.md). At a B3 or C3 facet
suppose all three sine rows of the shifted angular alternant vanish
at the limiting point. If the three corresponding cosine sign rows
are *not* all proportional, this point cannot support a competing
critical inverse. The result includes denominator walls. It concerns
fixed characters and is a project deduction. Aligned sign rows and
positive rank of the sine matrix require separate arguments.

## 1. Frames and the unperturbed term

Use the sine convention of [the polar review, §4](F4_POLAR_REVIEW.md).
Let \(j=4,1\) be omitted on B3, C3 respectively, put
\(n_i=d_i+1,\ n=n_j\), and use the frequencies
\[
 \begin{array}{c|c|c}
 & E &s\\ \hline
 B3 &(n_1+n_2+n_3/2,\ n_2+n_3/2,\ n_3/2)&n/2\\
 C3 &(n_4+n_3+n_2,\ n_3+n_2,\ n_2)&n
 \end{array}
\]
in one orthogonal frame. Let \(u\) be the radial letter of omitted
gap one, with positive order \(p\) in the parameter \(\epsilon\).
The character is \(u^{-a}f\), where \(a=a_j\) is the coefficient
of the omitted simple root in the dominant weight and \(ap>A\).
In these cases \(a>n,\ A\ge a\). Both inequalities follow from
the inverse Cartan matrix in [the mixed proof](F4_MIXED_GEOMETRY.md)
using at least two active nodes. Thus \(p>1\).

In angular displacements \(X,Y,Z\) around the limiting phases
\(\xi_1,\xi_2,\xi_3\) the initial numerator is
\(\det(\sin(E_l(\xi_i+X_i)))\). Write \(E_l=g k_l\) with \(k_l\)
coprime as a triple and \(g>0\). Vanishing gives
\(g\xi_i=\pi h_i,\ h_i\in\mathbb Z\). The cosine signs are
\((-1)^{h_i k_l}\). Thus there are at most two proportionality
classes. In this note the \(k_l\) have both parities, and after
permutation \(h_1,h_2\) have the same parity and \(h_3\) the
opposite. Write \(B=(X,Y)\). After column signs the first two rows
are ordinary sine rows at \(X,Y\), the last is a sine row at \(Z\)
with column signs \(\tau_l=(-1)^{k_l}\) up to a common sign.
The numerator is
\[
          ZXY(X^2-Y^2)\cdot\text{unit}.
\]
Indeed every displayed factor divides by row vanishing or row
equality up to sign. The coefficient uses the determinant of
\(E,E^3,\tau E\), with pointwise operations. It is nonzero because
two equal signs belong to distinct squared frequencies and the
third sign is different.

Write \(m\) for the leading target in the competing chamber and
\(v_0\) for the general limiting conormal in \(\ker m\).
An angular coordinate axis and the radial axis are root directions,
so \(m\) lies on none of them. In fact \(m\) lies in no plane of
two angular coordinate axes here. The orthogonal complement of
any such pair contains a B2 root system, by the ordinary coordinate
frame for B3 and the orthogonal frame of long root lines
\(e_1-e_2,e_3+e_4,e_3-e_4,e_1+e_2\) for C3. For a mixed weight
this requires inactive nodes 2 and 3 and support 14. But then
on B3 the doubled frequencies are \(2d_1+5,3,1\), giving
aligned rows. On C3 the frequencies are \(d_4+3,2,1\), forcing
all three phases into \(\pi\mathbb Z\). The denominator already
has order at least five there, from the three individual sines
and one coincident pair of endpoint cosines. This cannot give
a singular zero of the face. Thus the projection \(w_B\) of
\(v_0\) onto the first two angular coordinates is general, and
its third component \(w_Z\ne0\). Phase coordinates differ from
log coordinates by a constant scalar. We use the transported
components of the normal when applying Hessians.

The initial angular character has vanishing value and gradient,
and its Hessian kills this normal. Its denominator at the pin
removes a subset of the five distinct linear factors displayed
above. This follows either from the angular denominator product
or by analytic divisibility of the numerator. Three removals
would leave a pair of independent lines, whose Hessian has rank
two and cannot kill the general normal, whose angular projections
span at least a plane. Four or five removals preclude a singular
zero. Two removals leaving three independent factors are excluded
by [the cubic polar test](F4_CUBIC_POLAR.md). Indeed every factor
is a root, so the general projected normal pairs nontrivially
with each and the cubic Hessian there is invertible. The pin is
one of a finite list since all \(g\xi_i\in\pi\mathbb Z\).

Thus the remaining unperturbed expression is
\[
                  Z^\delta R_b(B)\cdot\text{unit},
 \quad \delta=0,1,\qquad b=3,4 .
\]
Here \(R_4=XY(X^2-Y^2)\) and \(R_3\) is obtained by deleting
one of its lines. The value \(\delta=0\) indicates removal of
the denominator line \(Z\).

## 2. First change and exact divisibility

Use the expansion by retained Weyl cosets. Its omitted denominator
factors are common analytic units. The first change has order \(n\)
in \(u\), uniquely from reflection \(s_j\), with frequencies
\(E+(s,s,s)\). This follows by the first omitted step in a reduced
word on the shifted highest weight. Any preceding neighbor step
increases its cost, and all others commute past it. For every
coset the angular frequencies are integral combinations of the
\(E_l\) plus shifts whose absolute values, in units of \(s\), are
\(000,002,111\) up to permutation. To check this directly, use
the four entries \((E_1+E_2+E_3+2s,E_1,E_2,E_3)\). They are the
ordinary orthogonal coordinates in B3 notation, or the coordinates
\((a'+b',a'-b',c'+d',c'-d')\) of the shifted weight
\((a',b',c',d')\) in C3 notation. The scaled orthogonal change
normalizes the F4 Weyl group. Its matrices are signed permutations
or have all entries \(\pm1/2\), giving the assertion by addition.

Put \(S_i=\sin(s\xi_i),\ C_i=\cos(s\xi_i)\).
The first two rows have the same signs for retained combinations
in every column. In checking divisibility one may negate columns
to make their omitted shifts nonnegative. Thus the following
are properties of the **whole** character.

* If \(S_3=0\), all numerator terms are odd in \(Z\).
  When \(Z\) is removed by the denominator we always have
  \(S_3=0\), since the third angle is a multiple of \(2\pi\)
  on the B3 individual wall or of \(\pi\) on C3.
* If \(S_1=S_2=0\), every term contains \(XY(X^2-Y^2)\).
  Their first two rows are pure sines with the same column signs
  up to row signs. If \(C_1=C_2=0\), every term contains
  \(X^2-Y^2\). Now the \(111\) rows are pure cosines, and
  for \(002\) the doubled phases give the same sign.
* Otherwise every term vanishes at \(B=0\). In the \(111\)
  case the first two rows are proportional there. For \(002\)
  only one column can be nonzero in those rows.

If \(S_1=S_2=0\), this gives \(f=R_b\) times a unit for
\(\delta=0\), and \(f=Z R_b\) times a unit for
\(\delta=1,\ S_3=0\). For \(\delta=1,\ S_3\ne0\) it gives
\(f=R_b \widetilde Z\) where \(\widetilde Z\) is a local
coordinate starting at \(u=0\) with \(Z\) times a unit.
These cases will be treated as unperturbed below.

In all other cases the first changed term has leading part in
the first two variables, before any denominator division,
proportional to
\[
  L=S_1 C_2 Y-S_2 C_1 X \quad\text{if }L\ne0,\qquad
  D=X^2-Y^2 \quad\text{if }C_1=C_2=0 .
\]
The leading coefficient includes a factor \(Z\) for \(S_3=0\)
and has nonzero constant in \(Z\) otherwise. To see nonvanishing
write \(K=E+(s,s,s)\). The determinants for the linear case
use \(1,K,\tau\) or \(1,K,\tau K\). For the quadratic case
they use \(1,K^2,\tau\) or \(1,K^2,\tau K\). The first three
are nonzero by the two equal signs and distinct \(K_l>0\).
The fourth is a Vandermonde on the three signed frequencies.
If one line in \(B\) is removed it divides the displayed leading
part by analyticity of the individual Levi character. After
removal write this leading part as \(T_d\) with degree
\(d=0,1,2\). When \(d=2\), \(b=4\) and \(T_d\) is proportional
to \(D\). Constants are absorbed into \(T_d\) below. By the
preceding divisibilities **all later terms** have at least
degree \(d\) in \(B\), and for \(S_3=0\) have the factor
\(Z^\delta\). All orders here are after removing the common
denominator unit, which is restored in differentiation.

## 3. Orders and the unperturbed test

Measure orders in \(u\). Denote by \(q\) the minimum order
of \(X,Y\) and by \(r\) that of \(Z\), allowing infinity.
Strip the radial monomial only **after** differentiating. Thus
the angular gradient and Hessian use ordinary derivatives in the
phase variables (transport the constant factors), and a radial
row acts by \(a-u\partial_u\). The first nonzero gradient
coefficient has direction \(m\). The Hessian paired with the
moving conormal is zero. A leading gradient purely in the
\(B\)-plane or purely on the \(Z\)-axis is impossible by §1.

For \(q<\infty\), write \(B_0=\lim u^{-q} B\ne0\) using a
consistent Puiseux root. For either squarefree binary form \(R_b\),
\(\nabla R_b(B_0)\ne0\) and
\[
                    R_b''(B_0) w_B\ne0 .                         \tag{1}
\]
Indeed both forms become sums of two pure powers under an
invertible complex change (for the quartic use \(X\pm iY\)).
The possible projective kernels are finite. The same observation
applies whenever the leading \(B\)-Hessian is that of \(R_b\).

For a potential \(R_b\) times a unit, the leading angular
Hessian at order \((b-2)q\) already contradicts (1).
For \(Z R_b\) times a unit, the first Hessian order is
\[
                 \min(r+(b-2)q,(b-1)q).                        \tag{2}
\]
It cannot kill the limiting normal. For \(r<q\) use (1),
and for \(r>q\) use \(w_Z\nabla R_b\ne0\) in the first two rows.
At equality the necessary conditions, writing \(Z_0=\lim u^{-q}Z\),
are
\[
 \nabla R_b\cdot w_B=0,\qquad
 Z_0 R_b'' w_B+w_Z\nabla R_b=0
\]
at \(B_0\). Pairing the second with \(B_0\) gives
\(R_b(B_0)=0\) by Euler homogeneity. The first now puts \(w_B\)
on that one root line, impossible. This proof also applies to
\(\widetilde Z R_b\) of §2. In the new coordinate the limiting
change of angular frame is diagonal and invertible, with the first
two entries unchanged. Its radial derivative tends to zero.
The extra second derivative terms in the chain rule are bounded
multiples of gradient entries, strictly higher than the tested
Hessian order. If \(q=\infty\) these unperturbed expressions
give identically zero gradient.

## 4. Constant and linear changes

First suppose \(d=0\). If \(S_3=0,\ \delta=1\), the first change
starts with \(u^n Z\) times a unit. Otherwise it starts with
\(u^n\) times a unit. The orders in §3 must be at least \(n\)
as no perturbation affects the Hessian before \(n\). Therefore
the old gradients have order strictly greater than \(n\).
In the first case the gradient at \(n\) is purely on the
\(Z\)-axis. In the second case divide it by the changed value.
Its radial entry is \(a-n\ne0\), real, and its angular entries
are purely imaginary since the fixed phases belong to the compact
torus and every signed Levi character is real there. The changed
coefficient is that character up to sign and constant, since
any contribution from the other denominator factors multiplies
the old vanishing jet. Parallelism to the real \(m\) would
require a purely radial target, impossible. The same order
argument excludes \(d=1,\ S_3\ne0\), since the changed
gradient is then purely in \(B\).

In what follows, when \(q=\infty\), a change of degree at least
two gives zero gradient. A linear change gives only a gradient
in \(B\) or zero, since every term then vanishes identically
at \(B=0\). We may assume \(q\) finite.

## 5. Changes with the third sine still zero

Take \(S_3=0\) and \(d=1\) or \(2\). Put
\[
         M=\min(bq,n+dq),\qquad
         G=\operatorname{in}(R_b+u^n T_d)
\]
where the initial is taken after scaling \(B=u^q B'\) and
dividing by \(u^M\). Include the nonzero scalar factors from
§2, so \(G\) consists of one or both of \(R_b,T_d\).
After factoring \(Z^\delta\) the normalized expression is analytic
in a root of \(u\), \(B'\), and \(Z\). Its value at \(u=Z=0\)
is \(G(B')\). All angular derivatives in these scaled variables
and all log radial derivatives have bounded coefficients.

If \(\delta=0\), the order \(M-q\) of the \(B\)-gradient would
give a purely \(B\) target unless \(\nabla G(B_0)=0\). The
Hessian at \(M-2q\) requires \(G''(B_0)w_B=0\). If
\(\delta=1,\ r<q\), the same two conditions follow at
\(M+r-q\) and \(M+r-2q\) respectively, with the nonzero
leading coefficient of \(Z\). If \(\delta=1,\ r=q\),
the \(Z\)-row at \(M-q\) requires
\(\nabla G\cdot w_B=0\). Pairing the gradient at \(M\)
with the limiting normal gives \(w_Z G=0\), since this first
possible gradient is zero or parallel to \(m\). Thus \(G=0\),
and the \(B\)-gradient must vanish to avoid a purely \(B\)
direction. The first two Hessian rows again give
\(G''w_B=0\).

But \(\nabla G=0,\ G''w_B=0\) are impossible at nonzero
\(B_0\). Single terms are clear. With a linear perturbation
use (1). With a quadratic perturbation we have, up to scaling,
\[
                     G=(X^2-Y^2)(XY+c),\qquad c\ne0 .
\]
Every stationary point has invertible Hessian. In coordinates
\(l=X+Y,\ k=X-Y\) this is a nonzero multiple of
\(lk(l^2-k^2+4c)\). On the axes the mixed second derivative
is nonzero with zero diagonal. Off them the gradient equations
give \(l^2=-k^2=-c\) and the Hessian determinant is nonzero.

### The smaller third displacement

It remains here to treat \(\delta=1,\ r>q\). At order \(M-q\)
the mixed Hessian requires \(\nabla G(B_0)=0\). At \(M\) we
must have \(G(B_0)=0\) to avoid a purely third gradient. These
are isolated crossings with invertible matrix \(H=G''(B_0)\).
For the quadratic perturbation this was checked above. With a
linear perturbation, Euler's formula gives \(T_1=R_b=0\)
at the crossing. Thus \(B_0\) lies on one of finitely many
root lines and its scale is determined up to finitely many
choices by the gradient equation. The Hessian of \(R_b\)
is nonsingular there, since \(H B_0=(b-1)\nabla R_b\ne0\)
and \(B_0^t H B_0=0\), impossible for a symmetric rank-one
matrix in dimension two. In particular \(w_B^t H w_B\ne0\)
for the general projection, in either case.

One must still control terms beyond the initial crossing.
Scale all three coordinates by \(u^q\) and write
\[
    f=u^{M+q}P,\qquad
    P=Z' W(u,B',Z'),\qquad W(0,B',0)=G(B').
\]
Coefficients are analytic in a common root of \(u\). The numerator
is odd in \(Z\) before multiplication by the denominator unit,
and only lines in \(B\) were divided out. Thus \(W\) is even
in \(Z'\) times a unit. Solve
\(\partial_{B'} W(u,B_*(u),0)=0\) by the implicit function
theorem and put \(b_*(u)=W(u,B_*(u),0)\). This vanishes at
zero and may vanish identically.

Write the angular and radial components of the transported
moving normal as \(w,\sigma\), with the limiting angular vector
\((w_B,w_Z)\) as above. The angular rows of the kernel equation
in the scaled chart are
\[
 P''w+\sigma u^q \nabla\!\left[
     (a-M-q-u\partial_u+q(B',Z')\cdot\nabla)P\right]=0 .           \tag{3}
\]
Indeed the Euler correction differentiates at fixed old
coordinates, and all angular derivatives on this line are
in the scaled additive frame. At the moving center \((B_*,0)\)
the left side is \(O(b_*)\). For the Hessian this follows
from stationarity in \(B'\) and \(W_{Z'}=O(b_*)\) there by
evenness up to a unit. For the radial term the only additional
derivative required is \(u\,db_*/du=O(b_*)\), since the
\(B'\) derivative vanishes.

The derivative of (3) in the scaled point at \(u=0\) is
\[
             \begin{pmatrix}
               w_Z H&H w_B\\
               w_B^t H&0
             \end{pmatrix}.
\]
The pure third derivative in \(Z'\) vanishes since \(W\)
at \(u=0\) is independent of \(Z'\). This matrix is invertible
by \(w_Z\ne0,\ w_B^t H w_B\ne0\). Hence the actual scaled point
differs from \((B_*,0)\) by \(O(b_*)\), by the implicit equation
or by invertibility of the matrix of first differences. If
\(b_*=0\) identically the gradient is zero. Otherwise
\(\partial_{Z'}P=b_*+O(b_*^2)\),
\(\partial_{B'}P=O(b_*^2)\), and the radial entry in the
same gradient units is \(O(u^q b_*)\), by the operator in (3).
The leading direction is the third axis, impossible. This step
allows a crossing to move or even smooth under higher terms.

## 6. A quadratic change with the third sine nonzero

Now \(S_3\ne0,\ d=2,\ \delta=1,\ b=4\). We have, with
analytic units \(U,V\),
\[
       f=Z R_4(B)U+u^n D(B)V,\qquad D=X^2-Y^2 .
\]
Below absorb leading unit values into \(R_4,D\). By §3 the
first old Hessian order \(\min(r+2q,3q)\) must equal \(n\).
A smaller order was excluded there, and a larger one would
leave the invertible quadratic Hessian on \(B\) alone.

When \(r<q\), we have \(r+2q=n\). The \(B\)-gradient at
\(r+3q\) must vanish since it would be purely in \(B\).
Hence \(\nabla R_4,\nabla D\) are parallel at \(B_0\).
The \(Z\)-row at \(3q\) still gives
\(\nabla R_4\cdot w_B=0\) since \(n+q>3q\).
The two gradients are nonzero and their determinant is a nonzero
multiple of \((X^2-Y^2)(X^2+Y^2)\). Its vanishing leaves only
finitely many directions of \(B_0\), contrary to general \(w_B\).

When \(r\ge q\), write \(Z_0=\lim u^{-q}Z\), possibly zero,
and \(n=3q\). At Hessian order \(3q\) we have
\[
 \nabla R_4\cdot w_B=0,\qquad
 (Z_0 R_4''+D'')w_B+w_Z\nabla R_4=0 .
\]
Pairing the second equation with \(B_0\) gives
\(4w_Z R_4+\nabla D\cdot w_B=0\). Pairing the gradient
at \(4q\) with the normal gives
\(w_Z R_4+\nabla D\cdot w_B=0\). Therefore \(R_4=0\)
and \(w_B\) is on its corresponding root line, impossible.
This completes the two-sign exclusion.

## Limits of the argument

The use of real compact phases in §4 concerns the limiting pin,
while the competing series and conormal may be complex. Nothing
here requires \(m\) to have nonzero radial projection. The
argument does require a general projection of its annihilator
onto the two matching rows, the signed type of the remaining
root system, and the shifted-frequency calculation in §2.
It gives no exclusion by itself at three aligned rows or when
the initial sine matrix has positive rank.

The [independent algebra check](tools/audit_f4_classification_two_signs.py)
uses symbolic shifted labels in the Dynkin reflection matrices.
It recovers all 24 coset rows on each facet, verifies the shift
patterns, tests all mixed support inequalities and computes the
leading sine and moving-center determinants exactly. Run with
Python and SymPy, with assertions enabled. The order comparisons
and the implicit-function argument require the proof above.
