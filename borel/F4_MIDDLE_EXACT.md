# Residual determinant on the middle F4 face

## Result and dependencies

For ordinary labels \((0,d,e,0)\), \(d,e\ge1\), the logarithmic
Hessian determinant \(J\) of the irreducible character is reduced
irreducible on the F4 torus. This strengthens
[the middle width proof](WALL_F4_MIDDLE.md). The derivation here
is an internal research result. We use Weyl's character formula,
the [explicit torus calculation](https://arxiv.org/abs/1701.01538)
for the [trace projection](https://arxiv.org/abs/math/0109066),
and the vertex propagation, ordinary curvature exclusion and
moving triangle obstruction of the width proof. No generic
coefficient hypothesis is used.

The old proof supplies a single simple prime \(K\) carrying the
first determinant layer and a rational complementary product \(A\)
normalized to have constant one. Its centered orbit hull has
labels \((0,i,j,0)\). We prove \(i=j=0\). In §1 we also eliminate
the label at the paired position on each of the supports
\(123,234\), in the notation of [the one-end proof](WALL_F4_ONE_END.md).

At the chosen middle position write \(l\) for its ordinary label,
\(m=1\) if long and \(2\) if short, \(k=m+1\), \(b\) for its
height in the paired basis. Use the two letters \(x,p\) of that
position, the first simple and the second its product with the
inactive neighboring end letter. Put
\[
 f=h_l(1,x,p),\quad L=h_m(1,x,p),\quad
 G=\frac{f^3}{xp}\det D^2\log f,
\]
where \(h_s\) is complete homogeneous. For the doubly paired case
use \(y,z\) for the opposite two letters with equal height \(a\),
and \(N\ge2\) for the shifted label there. The two first
coefficients in the full normalized character are \(fL,fL\).
On \(123,234\) with just the selected pair, the two ordinary
letters have heights \(b_1,b_2\) and first coefficients \(fL,f\),
respectively, with \(b_1\) on the adjacent node. Thus
\[
           m(2a)=3b-l,\qquad\text{or}\qquad mb_1=3b-l
\]
respectively. In both cases \(b>l\). The restriction of \(A\)
to \(x,p\) divides \(f L G\) in the first case, \(f G\) in
the second. This is [face extraction](F4_MIXED_EDGES.md),
equation (6), in the unimodular paired letters. All
polynomials are normalized after removing monomials.

## 1. A curvature component cannot be selected

By the old proofs the only possible edge zeros coming from \(G\)
are common zeros of \(S_{l-1}\) and \(S_m\), with
\(S_i=1+\cdots+x^i\). Indeed \(G(x,0)=W S_{l-1}/x\), where
\(W=S_l D_x^2S_l-(D_x S_l)^2\). The zeros of \(W/x\) were
excluded in §2 of the middle proof and §4 of the one-end proof.
The second divisibility test, omitting the twin, allows only
the stated common zeros from \(S_{l-1}\).

At such a root \(\zeta\) one has \(k\mid l,\ \zeta^k=1,\ \zeta\ne1\).
The germ of \(G\) is simple there and \(f=1\). Put
\[
 A_l=-l/(1-\zeta),\quad
 H=-l(l+2)\zeta/(1-\zeta)^2,\qquad X=\log(x/\zeta).
\]
The log Hessian of \(f\), meaning \(D^2\log f\), has entries
along \(X=O(p)\)
\[
 H+O(p),\qquad A_l p+O(p^2),\qquad
          A_l Xp-4p^2/\zeta+O(p^3).
\]
Indeed \(f=S_l+p S_{l-1}+p^2 S_{l-2}+\cdots\).
Consequently on the germ of \(G\)
\[
 X=-\frac{(1-\zeta)(3l+8)}{\zeta l(l+2)}p+O(p^2),\qquad
 V=D_p-\big(A_l p/H+O(p^2)\big)D_x
\]
spans the null line in the second formula. The first derivative
of \(L\) in \(X\) is \(-k/(1-\zeta)\) at the edge, and its
ordinary \(p\) derivative is \(-1/\zeta\). Thus \(L\) has a
simple zero along this germ at its edge and
\[
          V\log L\ \longrightarrow\
           \frac{l(k-l-2)}{k(3l+8)-l(l+2)} .                    \tag{1}
\]
The denominator does not vanish for positive integers as its
quadratic discriminant is \(80\) or \(145\). The ratio is
negative or greater than one. For the latter use
\(l(l+2-k)-(l(l+2)-k(3l+8))=2kl+8k>0\).

If selected, this germ remains simple in the face at a general
nearby point since \(f,L\ne0\) there. Apply the
[curvature test](F4_MIXED_EDGES.md), equation (7), with first
ratios \(L,L\) or \(L,1\). We would need (1) to equal
\(m b/(3b-l)\), strictly between zero and one. This excludes
the germ. It eliminates every contribution from \(G\) by the
edge test. More explicitly, take gcds successively with the
displayed face factors. A residual divisor of \(G\) has
constant term one and is invisible on \(p=0\) unless it
supplies one of the edge zeros just tested. The face degree
of \(A\) is determined on this edge. When concluding an
identity on the **whole** triangle we also use the following
observation. Each chosen copy of \(f\) or \(L\) has the whole
triangular hull of its indicated size. Once it accounts for
the corresponding edge length, it accounts for the same
multiple of the entire orbit triangle by symmetry. A residual
factor of edge length zero then has a point hull by Minkowski
addition. Irreducibility of complete homogeneous polynomials
in these three letters was proved in §2 of the middle proof.

On the singly paired supports the \(f\) component is excluded
by §4 of the one-end proof. Thus **the paired label is zero**
on both of them. From now on consider \(23\) only.

## 2. The attachment does not occur separately

Suppose \(l\ne m\). We prove \(L\) cannot divide the triangular
restriction. We work at a general point of \(L=0\) where
\(f G\ne0\). Such points exist by the edge formula and §1:
at a nontrivial \(k\)-th root the edge of \(G\) is nonzero
unless \(k\mid l\), and in that case its germ is distinct
from \(L\). The factor would therefore be simple.

Let \(H_f=D^2\log f\) and let \(g_2\) be the coefficient of
\(y^2\) in the logarithm of the full normalized character with
\(z=0\). An analytic lift of this putative factor requires
\[
             (DL)^t H_f^{-1}DL=2g_2,\qquad
 2g_2=
 \begin{cases}
   L^2,&m=1,\\
   h_2(1,x^2,p^2),&m=2
 \end{cases}
       -2[N=2]\, h_{l+2m}(1,x,p)/f.                              \tag{2}
\]
For the coefficient calculation retain the rank-three facet
with simple opposite letter \(y\). The denominator description
in §3 below gives the first term. Only the shifted opposite
reflection at \(N=2\) corrects it. For the left equality put
\(y=\epsilon,\ z=-\epsilon\) **after** differentiation.
The simple factor lifts by displacing a face coordinate by
\(O(\epsilon)\). In the matrix consisting of the log Hessian
plus the square of the log gradient of the original character,
eliminate the two face directions and the common height
direction. This pivot is a unit since \(H_f\) is invertible
and the last height is nonzero. Its inverse has face block
\(H_f^{-1}\). The difference direction \(D_y-D_z\) has
first-order coupling \(2\epsilon DL\) to the face and zero
first-order coupling to the height. Its gradient component
starts in order two. Its diagonal in order two is
\(8\epsilon^2 g_2\), since the linear layer is proportional
to \(y+z\), and the mixed monomial \(yz\) has difference
weight zero. This proves (2).

Take \(\zeta\) of order \(k\) and approach the edge on \(L=0\).
Then \(X=\alpha p+O(p^2)\), with
\(\alpha=-(1-\zeta)/(k\zeta)\ne0\). There are only three
residue classes to consider.

* If \(k\mid l\), the entries from §1 apply. The Schur
  complement of the first entry starts with
  \(p^2(l/k-4+l/(l+2))/\zeta\). Invert this matrix in (2)
  and multiply by \(\zeta\). In the limit we need
  \[
  -\frac{k^2}{l(l+2)}+
  \frac{(k/(l+2)-1)^2}{l/k-4+l/(l+2)}
  =\frac{k(l^2+(2-3k)l+4k^2)}{l(l^2+(2-3k)l-8k)}
  =2[N=2].
  \]
  The first numerator after combination is positive. Equality
  to two would require \(l^3-5l^2-12l-16=0\) for \(k=2\)
  or \(2l^3-17l^2-27l-108=0\) for \(k=3\). Each has one
  positive root by signs, strictly between 7 and 8 or 10 and 11.
* If \(k=3,\ l\equiv1\pmod3\), \(f\) and \(G\) are units.
  The \(xx\) entry tends to a nonzero curvature, the \(xp\)
  entry is \(O(p)\), and the second pivot has order one.
  The left side of (2) therefore has nonzero limit, since
  \(D_x L\) is a unit. Both terms on the right tend to zero.
* If \(k\mid(l+1)\), \(f\) has order exactly one on this
  curve, since the corresponding log slope of its own zero
  is \(-(1-\zeta)/((l+1)\zeta)\), different from \(\alpha\).
  Also \(G\) is a unit. Thus \(H_f\) has entries of orders
  at least \(-2,-1,0\) and determinant of order \(-2\).
  The left side of (2) is \(O(p^2)\). If \(N=2\), the correction
  on the right has a pole for \(m=2\) or a nonzero limit for
  \(m=1\), by the same slope test on the shifted complete
  function. For \(N>2,\ m=2\) the right side has order one,
  by the motion of \(x^2\) at a simple zero of \(S_2\).
  Finally when \(N>2,\ m=1\) it vanishes identically. In
  dimension two vanishing of the left side is equivalent to
  \(H_f(V,V)=0\) for a nonzero tangent \(V\) to \(L=0\).
  For the log tangent with parameter \(p\) this entry equals
  \[
   D_p^2\log(f|_{L=0})-(D_p^2\log x(p))\,D_x\log f .
  \]
  The first term tends to zero since the restricted function
  has order one. The second has nonzero limit, by the nonzero
  log slope and the simple face zero.

This excludes every case of (2). When \(l=m\) the two polynomials
are identical and the argument is **not** applied.

## 3. One bounded label on a rank-three facet

By [the middle obstruction](WALL_F4_MIDDLE.md), §§2–3, \(f\)
cannot occur for \(m=1,l\ge2\) or \(m=2,l\ge7\). Consequently
the only possible nonzero labels of the complement are
\[
 \begin{array}{c|l}
  d=1 & i=1,2\\
  1\le e\le6,\ e\ne2 & j=e\\
  e=2 & j=2,4 .
 \end{array}                                                     \tag{3}
\]
For example \(e=2\) gives the coincident factors \(h_l=L\),
and either one or both can still occur at this step.

Assume the opposite ordinary label is at least 13, so \(N\ge14\).
Its residual label is zero by (3). Denote the chosen residual
label by \(j_*\). Retain the facet with letters \(x,p,y\)
and omit the opposite inactive end. Write \(g\) for the
normalized character of this facet, \(A_3\) for the corresponding
factor and \(\mathcal G\) for its four-by-four bordered moment
determinant formed from \(g\). Then \(A_3\mid\mathcal G/y\).
Indeed the retained letters form a unimodular basis, and \(A_3\)
has constant one. As a polynomial in \(y\),
\[
 \deg_y A_3\le
   \begin{cases}4j_* & m=1\quad(\mathrm B_3),\\
                 2j_* & m=2\quad(\mathrm C_3).
   \end{cases}                                                   \tag{4}
\]
These are twice the heights at the last simple root of
\(j_*\omega_2\) in the indicated rank-three systems, ordered
from the inactive end. The change to paired letters does not
alter this height.

Write \({\bf r}=(1,x,p)\) and let \(P,E,R\) be its elementary
symmetric functions, so \(R=xp\). By the rank-three Weyl
denominator and first shifted reflection
\[
 g=D_0\left(f-y^N h_{l+mN}({\bf r})+O(y^{N+1})\right),\qquad
 D_0^{-1}=
 \begin{cases}
  \prod_t(1-yr_t)\prod_{s<t}(1-y^2 r_s r_t),&m=1,\\
  \prod_{s\le t}(1-y r_s r_t),&m=2 .
 \end{cases}                                                     \tag{5}
\]
For example, in vector letters \(z_1,z_2,z_3\) we have
\(x=z_3/z_2,\ p=z_3/z_1,\ y=z_3^{-m}\).
The positive roots outside A2 give the inverse products
displayed. The first shifted reflection has cost \(N\),
raising the neighboring label by \(mN\). Earlier adjacent
steps would increase that cost and commuting steps can be
absorbed on the left. This proves (5) with analytic coefficients
near the torus of \(x,p\).

At a general point of \(f=0\), \(h_{l+mN}\) is nonzero by the
different edge slopes. The full two-dimensional bordered
moment of \(f\) there is nonzero since \(G\) is a unit generically
on \(f=0\) (use \(S_{l-1}\ne0\) at any upper edge root).
On this curve \(\mathcal G\) has exact \(y\)-order \(N\).
To check this, use the invertible bordered block on the
\(x,p\) directions. Without the numerator correction the
\(y\)-column is a multiple of the constant column at \(f=0\),
by (5). Subtract \(D_y\log D_0\) times that column and the
same row. The remaining couplings to the pivot are
\(O(y^N)\), while the diagonal starts with
\(-N^2 h_{l+mN}y^N\). This proves the order assertion.
As usual \((\mathcal G/y)|_{y=0}\) is a unit monomial times
\(G f L\).

If \(A_3\) selects **all** the copies of \(f\) in this last
product, the quotient is a unit at the general point in
question. Hence \(A_3\) itself has order \(N-1\) on \(f=0\),
contrary to (4), whose bound is at most 12 in (3). This covers
\(l\ne m\) and the double choice when \(l=m\).

## 4. A single choice at the coincident string

It remains to exclude \(l=m,\ j_*=m\) when \(N\ge14\).
Now \(A_3|_{y=0}=f=L\). By (4), \(A_3\) has degree at most
four in \(y\). At a general point of the curve \(L=0\) use
\(L,p\) as analytic coordinates, and let the simple root of
\(A_3=0\) be \(L=L(y)\) with \(p\) fixed. Its order \(a\) is
between one and four. Indeed \(A_3|_{L=0}\) cannot vanish
identically by the finite order of \(\mathcal G\) proved above,
and implicit inversion preserves the first order in \(y\).

Here is the leading equation for this root. The derivatives
below are taken in the original logs **before** restricting to it:
\[
                   D_y^2\log D_0=O(y^{\min(2a+2,a+4)}).          \tag{6}
\]
For the proof, \(g\) is nonzero along the punctured arc, so
the three-dimensional log Hessian of \(\log g\) must be singular.
By (5),
\(\log g=\log L+\log D_0+\log(1+O(y^N)/L)\).
The last term contributes at most errors vanishing to order
\(N-a\) in the \(yy\) entry, \(N-2a\) in the mixed column and
\(N-3a\) in the face block. In the face block use a log normal
and a log tangent to the levels of \(L\), taken as a pointwise
frame. The entries of \(D^2\log L\) have orders at least
\(-2a,-a,-a\), and its determinant has order \(-3a\) by the
nonvanishing of \(G\) at the general point. The inverse
entries therefore have orders at least \(2a,2a,a\), unchanged
by the higher terms. The mixed column starts with \(y DL\)
and has order at least two in its tangent component. The
Schur correction has order at least \(\min(2a+2,a+4)\),
proving (6) since \(N\ge14\).

### The long middle label

Here \(L=P\), and (5) gives, putting \(p_j=\sum r_s^j\),
\[
 D_y^2\log D_0= yP+2y^2P^2+3y^3 p_3+
                 4y^4\left(p_4+2\sum_{s<t}r_s^2 r_t^2\right)
                   +O(y^5).
\]
At \(P=0\), \(p_3=3R\) and the coefficient of \(y^4\) is
\(16E^2\). Thus \(a=2\), by comparing the first nonzero terms
in (6), and the \(y^2\) coefficient of \(P(y)\) is \(-9R\)
evaluated at \(P=0\).

On the other hand the centered B3 facet is invariant under
signed permutations on vector letters. In \(Z_s=z_s+z_s^{-1}\)
it has the form
\[
                 e_2(Z)+c e_1(Z)+d_0
\]
since the exponents lie in the signed orbit hull of \((1,1,0)\)
and the highest coefficient is one. Here \(e_j\) denotes
elementary symmetric functions. Normalization multiplies by
\(R y^2\). The coefficient of \(y\) at \(P=0\) is \(c E\),
so \(c=0\). The entire polynomial is then even in \(y\), as
is the simple implicit \(P(y)\). Consequently every contribution
to the \(y^4\) coefficient above vanishes except \(16E^2\),
which is generically nonzero. This contradicts (6).

### The short middle label

Now \(L=P^2-E\) and (5) gives
\[
 D_y^2\log D_0=y(L+yV+y^2 T+O(y^3)),\quad
 V=2h_2({\bf r}^2),\qquad T=3h_2({\bf r}^3).
\]
Here the powers act on each letter. Thus
\(V|_{L=0}=4 P R\ne0\) generically. It follows that \(a=1\)
and \(L+yV+y^2T=O(y^3)\) on the proposed root.

The centered C3 facet has signed orbit hull with vertex
\((2,2,0)\) and even total powers in vector letters. Its
degree-four component is determined by the leading \(L\).
Thus it is
\[
 e_2(Z)^2-e_1(Z)e_3(Z)+c e_1(Z)^2+d_0 e_2(Z)+e_0 .
\]
Indeed the degree-four exponent partitions allowed are \(22,211\),
and the coefficients on those two orbits are fixed by the
triangle. The lower possibilities are \(2,11,0\). The
normalization multiplies by \(R^2 y^2\). Using the variables
\(U_s=r_s^{-1}+y r_s\), this gives
\[
 A_3=R^2(e_2(U)^2-e_1(U)e_3(U)+y(c e_1(U)^2+d_0 e_2(U))+e_0 y^2).
\]
Write \(A_3=L+y A_1+y^2 A_2+\cdots\) in this paragraph.
At \(L=0\) we need \(A_1=V\), that is
\[
                    (3+c)P^4+(d_0-7)P R=4P R.
\]
The functions \(P^3,R\) are not proportional on \(L=0\),
as is seen by allowing \(p=0\) at a primitive cube root in
the \(x\) letter. Hence \(c=-3,\ d_0=11\).
With these values \(A_1-V=(7E-2P^2)L\). At the next order
one must have
\[
 0=\left.(A_2-T-(7E-2P^2)V)\right|_{L=0}
     =-9P^6+11P^3R+(e_0-42)R^2 .
\]
The same edge gives a contradiction. All substitutions here
are polynomial identities, so the edge evaluation is valid
even though the Hessian was analyzed at a general point.
This finishes the uniform reduction.

## 5. Finite check with both extreme coefficients

It remains only to test the ordinary labels \(1\le d,e\le12\)
against (3). There are 78 weights with a candidate, and
122 nonzero label pairs \((i,j)\). We use the refined
[degree and extreme coefficient test](F4_INDEPENDENT_REVIEW.md),
applied to the rank-three facets. In the ordered simple letters
of the retained facet take successively
\[
 \begin{array}{c|c|c|c}
  \text{retained nodes}&\text{prime}&\text{line constants}&
                           \text{remaining pairs}\\ \hline
  123&3061&(19,23,31)&19\\
  234&3109&(29,37,43)&0
 \end{array}
\]
Use \(c_s t\) for each of the three letters, and let \(C_3\)
in this paragraph denote the corresponding submatrix of the
F4 Cartan matrix, with coroot rows. For the retained candidate
labels \(q=(0,i,j)\) or \((i,j,0)\), put \(v=2 C_3^{-1}q\).
Since the opposite element of either rank-three system negates
the lattice, the required degree and leading-to-constant ratio
are \((\sum v_s,\prod c_s^{v_s})\).

The normalized factor has a well-defined reduction at both
primes by the unit minimal coefficient of the bordered determinant
in the paired basis, proved in §4 of the middle width argument.
Its two extreme coefficients are one by Weyl invariance, so the
required pair survives. The [finite checker](tools/check_f4_middle_exact.py)
differentiates rank-three alternants before substitution, divides
exactly to recover the moments, and tests attainable pairs by
forming all subproducts of the irreducible factors with their
multiplicities, discarding degrees above the largest requested.
It checks that neither specialized polynomial used in a test
is zero. The two tests together eliminate every possibility.
This proves the stated result.

~~~sh
sage -python tools/check_f4_middle_exact.py
~~~

For the symbolic curvature, coincidence and degree checks run
[the separate local verifier](tools/check_f4_middle_germs.py).
It uses the signed Euclidean root lists and polynomial remainders
on the triangle, independently of the substitutions in §4.

~~~sh
python tools/check_f4_middle_germs.py
~~~

See also [the independent review](F4_INDEPENDENT_REVIEW.md)
for a check using separate character data.
