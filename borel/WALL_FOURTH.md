# The last possible fourth root is excluded in E

Use the notation of [the effective theorem](WALL_EFFECTIVE.md).
This note closes the apparent exception in its small-order pole
test. On every simple-vertex support in E6, E7 and E8 **no edge
polynomial of the remaining determinant product \(A\) has a primitive
fourth root**. Thus all its edge roots are confined to \(-1\).
This project deduction uses the previous path and residue calculations,
classical highest weight theory and four elementary univariate
irreducibility checks. It claims neither absence of \(-1\) nor an
unconditional all-wall theorem.

## 1. What an exception requires

Suppose a fourth root persists. By
[the terminal proof](WALL_TERMINAL.md),
[its longer-tail extension](WALL_SIMPLE_VERTEX.md) and the sharpened
order comparison in [the effective theorem](WALL_EFFECTIVE.md), move
along blue positions to the selected center \(i\), preserving an edge
zero at \(\zeta\) of order four as a root of unity. The only
remaining possibility has a final arrival consisting of the two
letters of **one immediate red neighbor** \(b\). All descendants
would have later cost, so \(b\) has no other active neighbor.
Write
\[
      P=P_i\equiv0\bmod4,\qquad n=P_b\equiv1\bmod4,\quad n\ge5.
\]
The pole cancellation demands height \(2(n+2)\) on each of those
two letters. Therefore the ordinary simple coefficient of
\(\lambda\) at \(b\) equals \(4(n+2)\), with half of it at its
inactive attached end. The Cartan equation at \(b\) gives
\[
                       [\lambda]_i=5n+13.                        \tag{1}
\]

For this argument retain the preliminary bounds *allowing* two
extra roots at \(i\). If \(k=k_i\) and \(\ell_j\) denotes the edge
degree of \(A\) at \(j\), these are
\[
                  \ell_i\le r-k+v_i,\qquad \ell_b\le k.
\]
Indeed \(d_b\) is even and \(b\) has just the \(k\) letters at \(i\)
as active neighbors. There is no inductive use of the strengthened
conclusion.

## 2. Contact on the two-node face

Keep just the first letters \(x,y\) at \(i,b\), respectively. These
are the original simple lowering variables. The face \(A_{ib}\)
has rational coefficients. In fact the normalized determinant on
root letters has rational coefficients by the weight formula. Its
distinguished simple prime is intrinsic by the irreducible vertex
initial, so every automorphism over the rationals preserves it up
to units. The normalized remaining product with vertex at zero and
constant one is therefore fixed. This also follows by factoring
over the algebraic numbers first, which is enough over the complex
numbers by algebraic closedness.

The face has \(y\)-degree at most \(\ell_i+\ell_b\), by the orbit
hull of its highest vertex. Explicitly, a dominant covector zero
exactly at \(i,b\) exposes their parabolic orbit hull. The largest
deficit in either simple coordinate of this A2 polygon is
\(\ell_i+\ell_b\), by the lowest vertex. To see that the restriction
in the letter basis gives this very face, an omitted tail has zero
simple deficit at each inactive node precisely when all its
nonfirst letter exponents vanish. All letter exponents are
nonnegative. The face on \(x=0\) has degree \(\ell_b\) in \(y\).

Retain the same A2 face in the normalized character, giving
\[
 f=\frac{1-x^P-y^n+x^{P+n}y^n+x^P y^{P+n}-x^{P+n}y^{P+n}}
             {(1-x)(1-y)(1-xy)} .
\]
Set
\[
   G=(xy)^{-1}\det\begin{pmatrix} f&(Df)^t\\ Df&D^2 f\end{pmatrix}
\]
in logarithmic variables. This is polynomial. Extract the lowest
transverse determinant coefficient using each outside letter once
except for the second letter at \(b\), omitted entirely. It is
proportional to \(xyG\) times the product of the included linear
layers, by the face rule (expand squared determinants in the basis
with \(\lambda\) replacing the omitted letter of positive height).
The coefficient is nonzero and has the least possible total
transverse degree \(r-3\). Thus \(A_{ib}\) divides it, since \(A\)
contributes degree zero. We may remove \(xy\), as \(A_{ib}\)
has constant one.

Every included layer is a unit or \(f\) times a unit at
\((\zeta,0)\).

* A second or further letter at \(i\) gives on \(y=0\) the shorter
  geometric sum by the symmetric power, nonzero at \(\zeta\).
* A letter at another active position may be taken first there
  by the symmetry on its tail. Its coefficient is \(f\) times
  the attachment sum from the inverse denominator. Indeed the
  shifted label at that position is at least two. An inactive
  simple root in any tail cannot enter when the omitted letter
  exponents are zero, apart from the first bullet which was treated
  separately. At \(y=0\) this attachment sum is either one or
  \(1+x\), both nonzero at \(\zeta\).

Now both \(f,G\) vanish **simply in \(x\)** at this point. For
\(f\) this is the edge string \(S=1+\cdots+x^{P-1}\). For \(G\)
its restriction to \(y=0\) is \(W S(1+x)/x\), with
\(W=S D_x^2 S-(D_x S)^2\) nonzero at \(\zeta\). This follows from
the linear term \(S(1+x)y\) of \(f\). Along \(x=\zeta\), \(f\)
has order exactly \(n\) in \(y\) since \(\zeta^n\ne1\), say with
leading coefficient \(C\). Then \(G\) has order exactly \(n-1\).
Indeed in its bordered determinant the leading term before
division by \(xy\) is \(-(D_x S)^2 n^2 C y^n\). All other terms
use two entries of order at least \(n\) or also a mixed derivative
of positive order in \(y\).

Locally \(A_{ib}\) must therefore contain a smooth germ of \(f\)
or of \(G\), by the divisibility and its zero at \((\zeta,0)\).
Its restriction at \(x=\zeta\) cannot vanish identically since
neither indicated germ does. This proves
\[
                        n-1\le \ell_i+\ell_b\le r+v_i.             \tag{2}
\]
In particular \(n\le16\). The bound uses contact only, allowing
both kinds of germs.

## 3. A finite root and character calculation

Here are full instructions, also implemented by
[the checker](tools/check_wall_fourth.py). Enumerate subsets of
active nodes in the three E diagrams. Keep the simple-vertex
supports and choose a terminal \(b\) with \(k_b=2\) and only
active neighbor \(i\). Try \(n=5,9,13\) subject to (2). By (1)
and positivity of the other simple coefficients,
\(P-1<2(5n+13)\). Try all positive multiples of four in this
range for \(P\). Compute \((C^{-1}d)_i\), with \(C\) the Cartan
matrix, \(d_i=P-1,\ d_b=n-1\), the other active labels one,
the inactive labels zero. Discard if this **minimum** height
exceeds \(5n+13\). The remaining \((P,n)\) are just \((4,5)\)
and \((4,9)\), with \(k\le3\). No estimate of any other ordinary
label is needed.

For each row in the table both \(f\) and \(G\) are irreducible
over the rationals. Compute the gcd of their coefficients as
polynomials in \(y\) over \(\mathbb Q[x]\) separately. Both contents
are units. Specialize \(x=2\), reducing at the indicated primes.
Each degree in \(y\) is preserved, and each resulting polynomial
is irreducible. For example each indicated degree \(D\) is prime,
so it suffices to test divisibility into \(y^{p^D}-y\) and
coprimality to \(y^p-y\), using modular powering. This certifies
irreducibility over \(\mathbb Q(x)\) by clearing primitive
denominators and comparing degrees. The last column gives the
degrees after setting \(x=0\) instead.

| \(n\) | degrees of \(f,G\) | primes respectively | degrees on \(x=0\) |
|---:|---:|---:|---:|
| 5 | 7, 19 | 13, 127 | 4, 11 |
| 9 | 11, 31 | 17, 41 | 8, 23 |

The local divisibility now forces all of \(f\) or all of \(G\)
to divide \(A_{ib}\) rationally. For example take the gcd over
the rationals with the extracted product after discarding all
factors nonvanishing at the point. Equivalently a shared complex
curve germ forces zero resultant over \(\mathbb Q(x)\), since
the germ varies in \(x\) by its finite positive contact order.
Every degree in the last column exceeds the available \(\ell_b\le3\).
This contradiction proves the claim.

The finite calculation is intrinsic to the rank-two face. It
does not enumerate ambient characters or assume irreducibility
of their determinants.
