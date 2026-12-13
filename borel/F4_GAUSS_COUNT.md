# The exact degree of the first transverse support in F4

## Statement

For the eleven supports with two or more positive Dynkin labels,
the [slice theorem](F4_SUPPORT_DEGREE.md) gives a degree
\(b A/g\) over the affine normal. Here \(A=\sum_{j\in S}a_j\)
with \(\lambda=\sum a_i\alpha_i\), \(g=\gcd d_i\).
The factor \(b\), the generic degree of the projective normal on
the quotient by active scaling, is as follows.

| Ordinary support | \(b\) | Least \(bA/g\) |
|---|---:|---:|
| 12 | 4 | 56 |
| 13 | 2 | 28 |
| 14 | 10 | 70 |
| 23 | 1 | 24 |
| 24 | 5 | 70 |
| 34 | 1 | 14 |
| 123 | 1 | 38 |
| 124 | 3 | 75 |
| 134 | 2 | 50 |
| 234 | 1 | 38 |
| 1234 | 1 | 55 |

These numbers are project deductions about a limiting Gauss map.
They are **not** the degree of the Springer–Cayley map or a count of
ramified inverses over a branch point. They measure the algebraic
complexity of a selected family of tangent hyperplanes, useful in
[critical-value comparison](F4_POLAR_REVIEW.md).

## 1. The inverse equations

Use [the attachment table](F4_MIXED_GEOMETRY.md), §§1–3, in its
specified order. The seven nontrivial charts have
\(U=\sum p_j P_j\), where \(p_j\) are active letters,
\(P_j\) Laurent polynomials in the angles, and the exponent
column has active entries \(a_j\) and zero angular entries in
this frame. Write \(M_U=D^2 U\), with logarithmic derivatives.
Let the general normal have active coordinates \(v_j\) with
\(\sum a_j v_j=0\), and angular coordinates \(w\).
The equation \(M_U v=\lambda\) fixes active scaling uniquely
on the general orbit. With \(Q_j=v_j P_j+D_w P_j\) it becomes
\[
 p_j=a_j/Q_j,\qquad
                  \sum a_j\,D Q_j/Q_j=0,                        \tag{1}
\]
where the last derivatives are angular. Thus all \(Q_j\ne0\).
Changing the angular lift just changes the \(p_j\) by the
corresponding characters. The count in the table uses angular
root coordinates, as specified below.

At a simple solution of the angular equation with all \(P_j\)
nonzero, the full Hessian \(M_U\) is invertible exactly when
\[
                       \sum p_j P_j D^2\log P_j                  \tag{2}
\]
is invertible. This is its Schur complement on the angular block.
The simple solution persists for general normals by the implicit
function theorem. When (2) holds, it is a point of the intended
component, with the extra requirement on 13 that \(T\ne0\).
Indeed \(M_U^{-1}\lambda=v\) and the restriction to
\(\ker\lambda\) has a kernel. Moreover the inverse of \(v\)
is isolated and varies over the general normal, as required for
the degree. Conversely the generic points of that component
have all these nonvanishings and occur in (1), since the
Gauss map is dominant and generically separable. These arguments
justify using (1) for upper bounds and simple tested solutions
for lower bounds.

When the active letters are exactly the four unimodular
coordinates of §7 of the mixed geometry proof, \(M_U\) is
diagonal and the equation fixes every letter, giving \(b=1\).
In the three remaining pairs of **active** positions in §§4–5
we divide the two positive heights by their first entry, writing
them as \(1,h\), and use active normal \((h,-1)\), which fixes
only its immaterial scale. Thus \(h>1\) in all three cases and
\(h<2\) for 14.

## 2. Inactive A2

On 12 or 34 the only nonconstant attachment is \(P=h_k\) with
\(k=2,1\), in three letters with product one. The angular roots
are their ratios. Modulo the scalar of the triple the equations
are two homogeneous forms of degree \(k\) requiring equality
of the three log derivatives of the homogeneous \(Q\).
Thus there are at most \(k^2\) isolated solutions by Bézout.

Take \(w=0\). For \(k=1\) all letters are equal, a simple
critical point with invertible (2). For \(k=2\), write
\(L=X+Y+Z\). The equations are equality of \(X(L+X),Y(L+Y)\)
and \(Z(L+Z)\). The all-equal point and permutations of
\((1,1,-3/2)\) give four distinct solutions in ratios.
They are simple: differences factor as
\((X-Y)(L+X+Y)\) and its permutations. At equality the
second factors are nonzero; at a two-equal point one uses the
first factor for the equal pair and the second for an unequal
pair, independent on the projective chart. The polynomial
values are nonzero and simplicity gives exactly the angular
invertibility for (2). This proves the first and sixth rows.

## 3. A single inactive root

Write \(T=u+u^{-1}\) and use the root \(u^2\); a prime denotes
\(u\,d/du\). Apart from a constant attachment the two attachments
are \(B,T\), with \(B=T^2-1\) on 124 and \(B=T\) on 134.
Denote the two corresponding heights by \(b_1,b_2\), and
the normal components by \(v_1,v_2\). They can be chosen
independently by the constant attachment. In the root variable
the two \(Q\)'s are polynomials of degrees \(2,1\) or \(1,1\)
respectively, times powers of \(u\). Clearing denominators in (1)
gives degree at most 3 or 2.

On 124 take \(w=0\). The equation is
\[
     T'\left(2b_1 T/(T^2-1)+b_2/T\right)=0 .
\]
The root \(u^2=1\) and the two with
\(T^2=b_2/(2b_1+b_2)\) are distinct simple solutions. The
term \(D^2\log T=4/T^2\) in (2) is nonzero with a freely
variable multiplier, so all three pass for general \(v_1,v_2\).

On 134 the root \(u^2=1\) likewise passes. For the second
take the small scalar angular normal \(w=x\) and set
\(T=x T' s\) near \(T=0\), where \(T'\) is a unit.
Multiply (1) by \(x\) and reduce at \(x=0\) to get
\[
    \frac{b_1 v_1}{1+v_1s}+\frac{b_2 v_2}{1+v_2s}=0 .
\]
For general \(v_1,v_2\) the solution is simple and nonzero.
The ratio of the corresponding active letters tends to
\(-v_2/v_1\). Thus their sum is nonzero and (2) is invertible
at the nearby solutions. This also checks reconstruction when
a limiting attachment vanishes.

## 4. Two inactive A1 factors

On 13 and 24 write \(T=u+u^{-1}, C=v+v^{-1}\) in angular
letters; the root letters are \(u^2,v^2\). Primes mean log
derivatives in the respective letters. Use angular normal
\((x,y)\). The attachments are \(T,P C\), with \(P=T,T^2-1\)
respectively. Thus
\[
 Q_1=hT+xT',\quad Q_2=B_+v+B_-v^{-1},\qquad
 B_\pm=(-1\pm y)P+xP'.
\]
The second equation gives \(v^2=B_-/B_+\) with both coefficients
nonzero. The first becomes
\[
        2 Q_1'/Q_1+h(B_+'/B_++B_-'/B_-)=0 .                    \tag{3}
\]
In \(u^2\) the degree after clearing denominators is at most
\(1+2\deg_T P\). On 13 the root \(T=0\) is always a solution
of (3) for general \(x,y\). It belongs to the extra component,
so the upper bound is reduced to two. Indeed a generic inverse
of the distinguished Gauss map cannot be confined to its proper
subset \(T=0\).

At \(x=y=0\), \(T'=C'=0\) gives one simple solution on both
supports satisfying (2), as checked in §2 of the mixed geometry
proof. For 24 there are also two simple solutions with \(C'=0\)
and \(T^2=1/(1+2h)\). The angular complement is diagonal.
After multiplying (2) by \(h\) its first entry there is
\((3T^2-2)/T^4\), using
\(D^2\log P=4(T^2+2)/P^2\); its second is nonzero.
We take \(y\) general and small, keeping these solutions.

Now let \(x\) tend to zero in (3) near a simple zero of \(P\),
with \(P=xP's\) and \(y\) fixed as just chosen. Put
\(c_\pm=-1\pm y\). Multiplying (3) by \(x/h\) and reducing
gives
\[
 \frac{c_+}{1+c_+s}+\frac{c_-}{1+c_-s}+
     \begin{cases}
             2/(1+hs)&(13),\\
             0&(24)
     \end{cases}=0 .
\]
On 13 use the nonzero simple solution
\(s=(h+1+y^2)/((h+1)(1-y^2))\). On 24 use
\(s=1/(1-y^2)\) at each of the two roots of \(T^2=1\)
in \(u^2\). All denominators are nonzero and so is \(C\),
since \(B_++B_-\) has first coefficient proportional to \(1-s\).
The second entry of (2) is nonzero by \(D^2\log C=4/C^2\).
On 24 its first entry has a pole of order two from
\(D^2\log P\) with nonzero mass, the contribution of \(T\)
being bounded. On 13 the first entry is nonzero provided the
two active masses do not sum to zero. Indeed (1) in the
\(u\)-direction after multiplication by \(xs\) gives, at the
limit,
\[
   h m_1+(-1+y C'/C)m_2=0,\quad
   m_1=\frac1{h+1/s},\qquad m_2=\frac h{-1+1/s+y C'/C}.
\]
Thus \(m_2=-m_1\) would imply \(yC'/C=h+1\) and consequently
\(m_2=h m_1\), a contradiction. This proves \(b=2,5\)
respectively.

## 5. The inactive B2

On 14 keep the letters \(T,C\), now on the twofold angular
cover. The original torus uses \(uv,u/v\), so simultaneous
negation of \(u,v\) is the only identification. Set
\[
 P=1+TC,\qquad R=T+C,\qquad
 Q_1=hP+xT'C+yTC',\qquad Q_2=-R+xT'+yC'.
\]
Both become sections of bidegree \((2,2)\) on
\(\mathbb P^1\times\mathbb P^1\) after multiplication by
\(uv\). Clearing (1) gives two equations of bidegree \((4,4)\),
namely, for \(A_i=uvQ_i\),
\[
              A_2(D-1)A_1+h A_1(D-1)A_2=0
\]
in both log directions \(D\).

For general parameters the intersection is zero-dimensional.
This can be checked at \(x=y=0\). On the boundary a normal row
reduces up to sign to \((1+h)A_1A_2\), not identically zero.
In the torus, common zeros of the two \(Q\)'s are finite and
each alone has only isolated singularities by the displayed
expressions. Away from those zeros the equations are criticality
of \(\log P+h\log R\). Either one of \(T',C'\) vanishes or
\(T=C\) by subtraction, and in each case the other equation
leaves a finite list. By the intersection product the total
length is 32. The two sections \(A_i\) have eight common zeros
with length, all in the torus: at the edges \(A_2\) vanishes
only at corners and \(A_1\) is nonzero at each corner.
These eight conditions contribute at least eight to the
intersection length because both cleared equations are in
the ideal of the sections. The four corners themselves also
solve the cleared equations since \(A_2\) and its logarithmic
derivatives vanish there in the corresponding trivializations.
Thus at most 20 torus points remain on the cover and \(b\le10\).

For the lower bound take \(x=y=0\). On the complement of the
two divisors use the log Hessians of
\[
           H=\log P+h\log R,\qquad J=\log P-h^2\log R .
\]
The first tests simplicity and the second is \(h\) times (2).
Count modulo simultaneous negation.

* \(T=C=2\) gives one point. Both Hessians are invertible
  since \(4/5+h/2\ne0\) and \(4/5-h^2/2\ne0\), the latter
  using rational \(h\).
* \(T=2,\ C=-(4+h)/(2(1+h))\), and the reverse, give four
  points since the unpinned letter has two lifts. The Hessians
  are diagonal; their unpinned entries are respectively
  \((h+1)(5h+8)/3,\ (h+1)(h+4)/3\). Their pinned entries
  are proportional to \(C-2,\ C+2h\) with the unpinned
  value denoted by \(C\). Both are nonzero for \(1<h<2\).
* \(T=C,\ T^2=-h/(2+h)\) gives four more points.
  The two angular derivatives of the letters agree up to a
  sign, absorbed by reversing one log coordinate. The eigenvalues
  are respectively
  \[
       -(h+2)(5h+8)/2,\ (5h+8)/2,\qquad
       -(h+2)(h+4)/2,\ -(h^2-4h-8)/2 .
  \]
  All are nonzero in the indicated range.

For the tenth point let \(y=0\) and \(x\to0\) near
\(u=1,v=-1\). The second angular equation is satisfied by
\(v=-1\) identically. Set \(u=\exp t\).
Here \(Q_1\to -3h\), while
\(Q_2=-t^2+2xt+O(t^4,xt^3)\).
The cleared first equation has a simple solution
\(t=x+O(x^2)\) by its nonzero derivative in \(t\) at the origin.
At that solution \(Q_2\sim x^2\). The cleared second equation
has nonzero derivative in the \(v\)-direction by the simple
second derivative of \(Q_2\) there and \(Q_1\ne0\), with
mixed derivatives zero. The second active mass tends to \(h\)
since \(R\sim x^2\). Both diagonal entries of \(D^2\log R\)
are asymptotic to \(-2/x^2\) and the first attachment
contributes a bounded matrix to (2). This establishes simplicity
and invertibility at the additional point. The total is ten,
so the upper bound is attained.

## Verification

The [algebra check](tools/check_f4_gauss_count.py) tests the
rational expressions and the limiting roots. The independent
[root computation](tools/check_f4_support_degree.py) tests the
heights in the table. The twofold angular identification in
the last row of the attachment table and the removal of \(T=0\)
on 13 are both essential to the count.
