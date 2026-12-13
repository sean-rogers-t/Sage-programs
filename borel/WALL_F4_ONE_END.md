# F4 with one missing end, including all small labels

**Project theorem.** Suppose both middle labels of a nonzero
irreducible representation of complex F4 are positive. The Springer–Cayley
map has the symmetric group on its actual generic inverse points,
over the ordered Cartan, on simultaneous Weyl quotient and over the
Lie algebra. There is no size qualification.

The [strict theorem](IRREDUCIBLE_MONODROMY_CLASSIFICATION.md) and
the [middle face](WALL_F4_MIDDLE.md) handle two or zero active ends.
We prove the two cases with just one active end. The input and
normalization are the same as in the middle proof, including the
[published trace projection](https://arxiv.org/abs/math/0109066),
[explicit weight formula](https://arxiv.org/abs/1701.01538), the
Weyl character formula, and the finite doubly transitive classification
in the [configuration argument](REGULAR_ALTERNATING_THEOREM.md).

## 1. Reduction and notation

Order the diagram from the missing end. Call the three active positions
\(P,B,C\), with ordinary labels \(u,v,w\) and shifted labels
\(N=u+1,n=v+1,M=w+1\). Use a pair of lowering letters at \(P\)
as in the middle proof, and ordinary letters at \(B,C\).
Write \(a,a,b,c\) for their respective heights, the coefficients
of \(\lambda\) in this basis. Put \(m=-C_{BP}\) for the bond
multiplicity seen from \(B\), with \(C_{ij}\) the Cartan entries,
and \(m'=2/m\). Thus \(m=2\) when \(B\) is short. Write \(f\)
for the character stripped of its top monomial, and \(D\) for
log derivatives.

As in Section 1 of the middle proof the unique simple vertex
component of the Hessian determinant is Weyl stable and the remaining
product \(A\) is rational, with centered orbit hull whose only
possible nonzero labels \(i,j,k\) at \(P,B,C\) are its edge
degrees. Normalize \(A\) to have constant one. The same graph
and adjunction argument gives the theorem provided at least one
coordinate of \(E(i,j,k)\) is at most that of \(E(u,v,w)\), where
the two end heights in ordinary Bourbaki order are
\[
 E(u,v,w)=
 \begin{cases}
 (3u+2v+w,4u+3v+2w), &m=2,\\
 (2u+3v+2w,3u+4v+2w), &m=1.
 \end{cases}                                                       \tag{1}
\]
Indeed the two end facets still have full affine dimension three
with connected remaining support-bearing diagram. Here
\(H=2a+b+c\ge38\) by the inverse Cartan matrix and
\(H/\gcd(a,b,c)\ge38\) by dividing the weight by that gcd.
Ordinary height is \(H+a\le3H/2\), so the volume and local group
comparisons of the middle proof still apply. In particular its
use of [oddness](WALL_FOLD_F4_PARITY.md) still concerns actual
monodromy.

## 2. Three local tests

Use \(S_h(x)=1+\cdots+x^h\). At an edge of shifted label \(s\),
write \(S=S_{s-1}\), \(W=S D_x^2S-(D_xS)^2\). The edge of \(A\)
divides \(W\) times the product of the other linear coefficients
of \(f\) with any one omitted, ignoring monomials. The coefficients
are \(S\) times the first ratios. At a different position the
ratio is \(S_h\) with \(h\) the corresponding negative Cartan
entry (zero if nonadjacent). A twin at the same position has
coefficient \(S_{s-2}\). This follows from the same Weyl denominator
and paired-letter proof as before.

### A simple curvature zero

The [curvature obstruction](WALL_TERMINAL.md) extends directly
to a face of dimension two in four letters. We give the details
for use below. Take free face coordinates and two transverse
letters, with nonzero first ratios \(L_i\), and a simple zero of
the face log Hessian determinant on the torus away from \(f_0=0\),
where \(f_0\) is the normalized face character. Suppose the face
of \(A\) vanishes there with multiplicity one. Let \(V\) span the
kernel of \(D^2\log f_0\). Then necessarily
\[
          \Delta=V(\log f_0)-h(V)+\sum_i h_i V(\log L_i)=0,     \tag{2}
\]
where \(h\) is the face height covector and \(h_i\) the omitted
heights. Scale the transverse letters by \(\epsilon\) with directions
\(Y_i\) and continue the simple root analytically. In the log
Hessian subtract \(V(\log L_i)\) times each transverse vector
from the kernel vector. This removes its first-order transverse
couplings. Eliminate the invertible face direction in the log
Hessian, carrying the bordered log-gradient column along. The
remaining Hessian starts with \(\epsilon\) times a diagonal
matrix with entries a linear form and \(L_iY_i\). The remaining
gradient entries at order zero are \(\Delta,-h_i\), since at
zero the eliminated direction has zero couplings to them in the
Hessian. In the bordered determinant the new bottom corner is
bounded. Thus the first equation after dividing by the transverse
product is \(\Delta^2\) plus the linear form times
\(\sum h_i^2/(L_iY_i)\). This proves (2).

### Moving a string zero on the ordinary A2 face

Take the \(B,C\) face, starting at either edge with coordinate
\(x\) and nontrivial string zero \(\zeta\), and write \(y\) for
the other edge variable. Suppose the other shifted label \(s\)
satisfies \(\zeta^s\ne1\) and all first ratios at the starting
edge are units. Write \(f_0\) for the face character as above.
The two remaining letters at \(P\) have the same polynomial ratio
\(L(x,y)\), by the first denominator layer. As in (2) of the
middle proof the face of \(A\) divides
\[
      f_0 L G,\qquad G=f_0^3\det D^2\log f_0/(xy).
\]
Both \(f_0,G\) have simple zeros on this edge, since
\(G(x,0)=W S(1+x)/x\). In fact the **only possible** continuing
germ in the face of \(A\) is \(f_0\).

To see this, put \(q=f_0,\ \log(x/\zeta)=X(q,y)\). Write
\(B_0=D_x f_0|_{q=0},\ B_*=B_0(0)\ne0\). The A2 numerator gives
\[
 X(0,y)=K y^s+O(y^{s+1}),\quad K\ne0,\qquad
 B_0=B_*(1+(1+\zeta)y+O(y^2)).
\]
In fact \(K=(\zeta^s-1)/s_0\) with \(s_0\) the starting shifted
label, by the two terms after the simple string in the alternant.
In the frame of the \(x\) direction and the angular log direction
at fixed \(q\), put \(B'=D_x f_0\) (here the prime is a name).
The log Hessian entries are
\[
  -(B')^2/q^2+O(1/q),\qquad (D_y B')/q,\qquad
                         -B'D_y^2 X/q,
\]
where \(D_y\) in the last two entries holds \(q\) fixed.
Since \(X=X(0,y)+q/B_0+O(q^2)\), vanishing of the Schur complement
after multiplication by \(q/y\) starts with
\(-B_*s^2K y^{s-1}+q(1+\zeta)\), with error
\(O(y^s+qy+q^2)\). Thus the \(G\) germ is distinct, with
\(q\) of exact order \(s-1\). On it the null direction is the
angular direction plus \(O(qy)\) times the first direction. Its
log derivative of \(f_0\) is \(O(y)\), and it tends in log
coordinates to the \(y\) direction. Both ratios \(L\) are units
regular at the original point, so (2) tends to minus the nonzero
\(y\) height. This excludes the \(G\) germ. This argument also
covers a proposed face divisor containing both germs.

### Continuing the moving zero across the pair

The zero \(f_0=0\) just obtained has nonzero log curvature for
general small \(y\), since \(K\ne0\). Write \(f_h\) for the
normalized A2 character with **the ordinary label at B increased
by \(h\)**. The opposite paired letters first affect the implicit
zero by the two terms of (4) of the [middle proof](WALL_F4_MIDDLE.md),
now with
\[
             C_1=f_{mN}/B_0,\qquad C_2=f_{m(N+1)}/B_0
\]
as their two coefficients. Indeed the retained A2 alternant is
now the full A2 character, and its shifted label at \(B\) changes
by the bond multiplier times the cost as before. All returns beyond
the two stated cosets cost at least \(N+2\). In particular a use
of \(B\) before the opposite reflection increases that cost by
at least two. The two possible starting edges give the following.

* Starting at \(B\), \(C_1\) is generically nonzero. Even if
  \(\zeta^{mN}=1\), the displacement coefficient \(K\) changes
  by its new denominator \(s_0+mN\).
* Starting at \(C\), both coefficients vanish at \(y=0\) but
  have equal nonzero leading terms of order \(s\). In the
  normalized A2 numerator increasing the other label moves all
  corrections to the string past that order, leaving the same
  displaced string value for both.

Thus the proof of (5) there, including elimination of the moving
angular direction, applies. It forces odd \(N\) and
\[
        \frac{C_2}{C_1 L}
         = \frac{4g_2}{L^2}\frac{(N+1)^2-3}{N-1}
                          +\frac{2(N+2)}a.                        \tag{3}
\]
For a start at \(C\) the limiting left side equals one, and
\(L\to1,\ g_2\to1/2\) by the isolated first denominator string.
This is impossible. For a start at \(B\) the limiting \(L,g_2\)
and the numerator ratio are exactly those in the middle proof
with \(m\) and the chosen \(\zeta\). In particular if the limit
of \(C_1\) vanishes but that of \(C_2\) does not, cross
multiplication excludes the germ. Otherwise, taking a conjugate
nearest one, the same chord inequality excludes every order
\(t\ge3\) for \(m=1\), and every \(t\ge8\) for \(m=2\).
For \(m=2,\ t=4,5,6,7\) we simply impose the exact necessary
equation (3) at the edge in the cyclotomic field.

## 3. When both strings vanish

Suppose \(\zeta^n=\zeta^M=1,\ \zeta\ne1,-1\), with
\(S_m(\zeta)\ne0\). Then neither ordinary edge can contribute
this zero.

First a zero on the \(C\) edge would propagate to the \(B\)
edge. Indeed the normalized A2 numerator has the factor \(x-\zeta\)
with \(x\) the \(C\) letter, by pairing its terms under reflection.
Hence \(f_0\) has that factor. The same is true of \(G\), since
the determinant of the log Hessian has pole order at most two
along the binomial (only the \(xx\) entry can have a pole).
Both factors have simple edge zeros as above and \(L\) is a unit.
Thus the zero of the face of \(A\) forces this exact binomial
there. The A2 symmetry of the face carries it to the other
simple root. This propagation from \(C\) works even without
the assumption on \(S_m\), since the layer at the starting
\(C\) edge is one.

Now start at \(B\), with edge letter \(x\). The three transverse
letters are \(p,q\) at \(P\) and \(y\) at \(C\). On the latter
line alone the implicit zero \(x=\zeta\) stays put, by the same
A2 factor. When all three are scaled by \(\epsilon\), the first
motion of \(\log x\) is proportional, with nonzero constant, to
\[
  H=
   \begin{cases}
      \sum_{l=0}^{N}p^l q^{N-l}, &\zeta^{mN}\ne1,\\
      pq\sum_{l=0}^{N-1}p^l q^{N-1-l}, &\zeta^{mN}=1.
   \end{cases}                                                      \tag{4}
\]
Indeed apply the same two numerator layers at the fixed zero.
In the second case the next shifted power is nontrivial because
\(\zeta^m\ne1\). A correction involving \(y\) to the first
layer cannot occur one degree later. Before division by the
remaining denominator the A2 numerator has no such term since
\(M\ge2\). Denominator units do not move the implicit zero.

Here both arriving directions are earlier than the third.
We detail the obstruction, including the second line of (4).
Let \(s=\deg H\), take \(f=\epsilon^{s-1} Z\) and set
\[
 D_0=\operatorname{diag}(S_m(\zeta)p,S_m(\zeta)q,(1+\zeta)y),
 \qquad h=(a,a,c).
\]
As in Sections 5–6 of the [paired-letter argument](WALL_TERMINAL.md),
the leading equation for the determinant, up to a nonzero rescaling
of \(Z\), is
\[
                h^t\operatorname{adj}(ZD_0-D^2 H)h=0.             \tag{5}
\]
Indeed shear as in the middle proof and restrict the angular
block to the limiting mixed hyperplane. The displacement Hessian
starts in degree \(s\) and the coefficient of \(f\) there starts
with the first ratios on the diagonal in degree one. In the
second case the first ratios are still the stated units. The
normal and one transverse direction pivot together. Their
correction is higher order.

On the pair the two generalized eigenvalues are nonzero, distinct
and both eigenlines pair nontrivially with \((a,a)\), generically.
Nonsingularity follows also by positivity of the ordinary moment
sum at positive arguments. After dropping the common multiplier,
at \(p=1,\ q\to0\) the matrices
\(\operatorname{diag}(p,q)^{-1}D^2 H|_{\rm pair}\) tend to
\[
  \begin{pmatrix}N^2&0\\N-1&1\end{pmatrix}
      \quad\text{or}\quad
  \begin{pmatrix}0&0\\N&1\end{pmatrix}
\]
respectively, proving the other assertions since \(N\ge2\).
Consequently (5) is irreducible over the direction field.
After division by the diagonal product it is affine linear in
\(c^2/((1+\zeta)y)\), with coprime coefficients in \(Z\) by
the nonzero eigenvalue and pairing test. Its two roots are
simple and nonzero generically. Their sum has a pole at
\(h^tD_0^{-1}h=0\), since
\(h^tD_0^{-1}(D^2 H)D_0^{-1}h\) has a genuine \(1/q\) term at
both choices of (4), independent of \(y\).

The transverse initial has exactly two zeros counted near the
edge root after removing its transverse order, by the edge
formula and nonvanishing of all first ratios. Thus (5) exhausts
them. An analytic factor from \(A\) would have to select both
by irreducibility of the scaled equation. But the initial trace
of a monic preparation is polynomial in the directions, impossible
by the pole. This proves the exclusion.

## 4. Bounds in each direction

**Paired edge.** On the triangle of the two letters of \(P\),
the face of \(A\) divides \(h_u G\), in the notation of Section 2
of the middle proof, by omitting \(B\) (the first ratio at \(C\)
is one). The curvature test there is unchanged, replacing the
sum of opposite heights by \(b\), since \(m'b=3a-u\). In the
short case \(a\ge 3(u+1)+1\) as required. Thus \(G\) contributes
at most the common zeros of \(S_{u-1}\) and \(S_{m'}\), simple
by its edge formula and the second bound omitting the twin.
There are \(m'\) such zeros if \(m'+1\) divides \(u\), otherwise
none.

In fact the irreducible \(h_u\) cannot occur. At a general point
of it the log implicit zero has nonzero curvature along the
triangle, by the slope calculation in the middle proof. \(G\)
is a unit generically there. Let \(Y,Z\) be the transverse
directions at \(B,C\). The displacement starts with a nonzero
multiple of \(Y^n\), by increasing the triangular label by
\(m'n\) in the retained alternant. The new complete polynomial
does not vanish identically on the old curve, by the distinct
edge slopes even when their edge roots agree. The \(C\) letter
by itself cannot move the zero, and it cannot enter this first
term, since its shifted cost is at least two. The proof of the
leading division in Section 3 of the middle argument, with
perpendicular vector \((c,-b)\), now requires division of a
nonzero multiple of \(Y^n\) by
\(c^2 h_{m'}Y+b^2 Z\). The latter includes \(Z\) even if
\(h_{m'}=0\) on the curve. This is impossible. Thus
\[
                       i\le m'{\bf1}_{m'+1\mid u}.
\]

**End edge.** There are no curvature roots by the
[ordinary comparison](WALL_EFFECTIVE.md), with one letter at
this position. Omitting the neighbor bounds all other roots by
the square of the string. Apart from minus one, Section 2
requires \(\zeta^n=1\) and Section 3 then requires
\(S_m(\zeta)=0\). Hence
\[
             k\le 2{\bf1}_{2\mid M}
                       +4{\bf1}_{m=2,\ 3\mid n,\ 3\mid M}.
\]

**Remaining middle edge.** The string squared contributes at
most two for each possible root. Beyond that, omitting either
neighbor gives an extra factor dividing \((1+x)^2\) for \(m=1\)
or \(S_2\) for \(m=2\). In the first case the curvature zeros
are excluded by the same ordinary comparison with one letter,
and Sections 2–3 leave only minus one. Thus \(j\le2+2{\bf1}_{2\mid n}\).

For \(m=2\) there are at most six possible curvature zeros.
Indeed in the notation of the curvature test of the middle proof,
write \(v_0=S_{n-1}/n,\ Y=v_0+1/v_0\) at a curvature zero.
With \(2b=4a+c+n-1\), the necessary equation
\[
      0=D_x\log S_{n-1}-b+2aD_x\log S_2+cD_x\log S_1
\]
becomes
\[
  \frac{n+1}{Y+2}
     =\frac{4a(Y-2n)}{Y^2-3nY+3n^2-1}+\frac c{Y-2n}.
\]
Use \(x=(1-nv_0)/(v_0^2-nv_0)\) as there. Denominators correspond
to excluded values or unit-circle layer zeros. Clearing gives
degree at most three and the last pole is genuine. For fixed
labels let \(g\le6\) count the possible curvature roots by the
gcd of \(W/x\) with the cleared necessary equation in \(x\).
Then
\[
 j\le g+2+2{\bf1}_{2\mid n}+4{\bf1}_{3\mid n}
                          +2\sum_{t\in T}\varphi(t).
\]
Here \(T\subseteq\{4,5,6,7\}\) requires \(t\mid n,\ t\nmid M\),
odd \(N\), and the cross-multiplied edge test (3). This follows
from Sections 2–3, retaining all possibilities at orders two
and three. In particular \(j\le42\).

## 5. Exhaustion by necessary divisibility

The [exact check](tools/check_wall_f4_one_end.py) first bounds
\(u,v,w\) by (1), using \(i\le2,\ k\le6,\ j\le4\) or 42.
It then uses the actual bounds above, taking the gcd only when
needed. The possible violations of the width criterion are as
follows before testing higher-dimensional faces.

| \(B\) | weight triples | pairs of weight and residual triples |
|---|---:|---:|
| long | 15 | 55 |
| short | 24 | 158 |

Apply the two rank-three divisibility tests of the middle proof.
In ordinary Bourbaki order let \(l,h,g,r\) be the labels of
the residual hull, including the missing end zero. The required
degrees are \(6l+10h+6g\) and \(9h+8g+5r\), by the same two
inverse Cartan matrices. Again the bordered polynomial has a
coefficient one on these faces, using the three free letters.
The checks leave only the weight \((0,1,1,1)\) and residual
labels \((0,0,3,1)\) or \((0,0,3,2)\).

For that last weight use the full determinant. Specialize the
four simple lowering variables to \(2t,3t,7t,13t\) in
characteristic 1021. The rational normalized factor \(A\)
is integral at this prime. Indeed in the four-letter vertex
chart the lowest determinant coefficients are the squares of
the omitted heights, here among \(6,17,9\) before squaring.
This follows directly by Cauchy–Binet in the unimodular basis.
After clearing denominators to primitive factors the constant
of the residual one must divide these coefficients. Its opposite
coefficient is also a unit by Weyl symmetry. Thus the residual
degree after specialization is twice the ordinary height,
106 or 122. The checker computes the specialized determinant
by differentiating both full Weyl alternants to order two and
exact polynomial division, then removes the monomial. Neither
degree occurs as a subset sum of irreducible degrees. This
eliminates the last possibilities and proves the theorem.

The weaker approach using the two rank-three faces alone did not
resolve the final weight. The full determinant test here uses
only a necessary divisibility condition on a rational factor.
It does not certify absolute irreducibility of the Hessian.

The [independent replay](tools/audit_wall_f4_one_end.py) checks
the finite obstruction using Freudenthal multiplicities, other
specializations and the full F4 weight sum for the last input.
