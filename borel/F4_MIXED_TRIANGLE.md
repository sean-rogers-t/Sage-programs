# Exact complementary factors from an A2 face in F4

## Statement

Use the lowering variables and ordinary labels of
[the width proof](F4_MIXED_EDGES.md). We work over the complex
numbers with the fixed irreducible character \(\chi_\lambda\).
Here is a strengthening for four supports. It is separate from
the finite width check. Write \(K\) for the simple prime of
[the vertex argument](F4_MIXED_VERTEX.md). Up to Laurent units,
\[
                      \det D^2\chi_\lambda=B K
\]
on \(12,34,124,134\), where \(B\) is the product of the squares
of \(1+t^{-\alpha}\) over positive short roots if both ordinary
short labels are odd, and one otherwise. In particular the
remaining determinant on the original torus is reduced and
irreducible. This is a project deduction. The ingredients are
Weyl's character formula, the face and string bounds already
proved, and one additional calculation on a rank-three face.
No finite-field exclusion or representation cutoff is used.

Recall the diagram order \(p,i,q,r\), ordinary labels \(u,v,0,w\)
with \(u,v>0,\ w\ge0\). The bond seen at \(i\) has multiplier
\(h=1\) in this order from node 1 and \(h=2\) from node 4.
Write \(A\) here for the normalized **remaining** product
\(J/(B K)\) with vertex coefficient one. Its centered hull is
the orbit hull with labels \(l,j,0,0\) in this order. In fact
the inactive label is zero by the vertex argument, and the
\(r\) label is zero by [§3](F4_MIXED_EDGES.md) for \(w>0\).
The two edges have only the possible zero \(-1\). Subtract the
forced labels before applying the following bounds.

* For \(w=0\) use [the end sign proof](F4_MIXED_UPPER.md),
  §5, which gives \(l=0\), and the lower-string proof, which
  gives \(j\le h+1\) for even \(v\) and \(j\le 2(h-1)\)
  for odd \(v\) before forced subtraction.
* For \(w>0\) we need just §§1–4 of the end proof and the
  [width proof](F4_MIXED_EDGES.md), giving \(l\le2[u\ {\rm odd}]\)
  and \(j\le1\) for even \(v\) or \(j\le h\) for odd \(v\)
  before forced subtraction.
* In both settings if \(h=2\) and \(u,v\) are both odd, then
  \(j=l=0\) already. These are exactly the forced cases on
  the four supports. Hence we may and do take \(B=1\) below.

## 1. Shape of the face

Use \(x=x_i,\ y=x_p\), \(n=v+1,\ N=u+1\), and put
\[
 H=1+x+xy,\quad K'=1+y+xy,\qquad
 f=f_{v,u}=\frac{1-x^n-y^N(1-x^{n+N})
                        +x^n y^{n+N}(1-x^N)}
                       {(1-x)(1-y)(1-xy)} .
\]
Here \(f\) is the normalized A2 face character. The normalized
face \(A_0\) of \(A\) is an A2 invariant after centering. The
ordered triple of defining letters is \((1,x,xy)\) up to scale.
The face has the orbit polygon of \((j,l)\), with edge
polynomials \((1+x)^j,(1+y)^l\). All boundary coefficients
are determined by these edges and permutation symmetry.
Precisely the following forms can occur.
\[
 \begin{array}{c|c}
 (j,l)&A_0\\ \hline
 (j,0),\ j\le2&H^j\\
 (3,0)&H^3+c x^2 y\\
 (0,l),\ l\le2&(K')^l\\
 (1,l),\ 1\le l\le2&(K')^{l-1}(H K'+cxy)
 \end{array}                                                     \tag{1}
\]
Indeed \(H^j(K')^l\) has the required boundary. In the triangle
of size three the only interior lattice point has homogeneous
exponents \((1,1,1)\). For the last row the exponents sum to
\(1+2l\) and the interior ones have all entries strictly between
zero and \(1+l\). They are \((1,1,1)\) for \(l=1\) and the
permutations of \((2,2,1)\) for \(l=2\), with the same coefficient.
Divide by the highest monomial to obtain (1). The table exhausts
the stated bounds because \(j=2\) on a triple can occur only
at odd \(v\) and \(h=2\), with even \(u\) in the unforced case.

Write \(G_0\) for the bordered moment
\(\det\left(\begin{smallmatrix}f&(Df)^t\\Df&D^2 f\end{smallmatrix}\right)/(xy)\).
The first transverse coefficient at \(q\) is
\[
          L_q=f h_h(1,x,xy)-f_{v+h,u},                          \tag{2}
\]
with \(h_h\) complete homogeneous. This follows from the first
inverse-denominator layer and the shifted \(q\) reflection,
which has cost one. The [face extraction](F4_MIXED_EDGES.md),
equation (6), gives
\[
     A_0\mid G_0 L_q,\qquad
     A_0\mid G_0 f\quad\text{also if }w>0 .                       \tag{3}
\]
For \(w=0\) the first extraction still works since the other
omitted height is positive. We can test (3) after swapping
\(x,y\) and the two labels, provided we use the second test
or also swap the attachment in the first.

## 2. Testing the fundamental factors

Here are convenient local calculations. Let \(Z\) be a fixed
nonzero constant and specialize
\(x=-1+Z y+O(y^2)\). Put \(E=v(v+2)/4\) for even \(v\),
\(C=(v+1)/2\) for odd \(v\), and write \(M=xyG_0\).
The first terms are
\[
\begin{array}{l|l|l}
 & f & M\\ \hline
 v\ {\rm even}&1+O(y)&
   \{E(Z+4[N>2])-1\}y^2+O(y^3)\\
 v\ {\rm odd},\ N>2& C Z y+O(y^2)&
   -C^2\{C Z(Z+4)-9[N=3]\}y^3+O(y^4)\\
 v\ {\rm odd},\ N=2& C Z y+O(y^2)&
   -C^2 Z(C Z-4)y^3+O(y^4).
\end{array}                                                       \tag{4}
\]
To check, the coefficients of \(1,y,y^2\) in \(f\) before
specialization are \(S_v,S_v(1+x),S_v S_2-[N=2]S_{v+2}\).
For even \(v\) the first two rows and columns of the bordered
matrix have determinant \(E\) at the edge. The mixed derivative
\(D_xD_y f\) starts with \(-y\). For odd \(v\) the first
minor is \(-C^2\), the mixed derivative is \(O(y^2)\) and
\(D_y f=O(y^3)\). The coefficient of \(y^3\) in the original
\(f\) at \(x=-1\) is \(-[N=3]\) in this case. Thus only
\(D_y^2 f\) is needed in the last two rows. These calculations
also show \(D_x^2\log f\) has order exactly \(-2\) in the last
two rows when \(Z\ne0\).

On \(H=0\) we have \(Z=1\). In the cases requiring a test
at \(i\), \(v\) is even, or \(v\) is odd with \(N\ge3\), or
\(v\) is odd with \(N=2\). The last row at \(Z=1\) could
vanish only at \((v,u)=(7,1)\). In this case a direct
substitution \(x=2,\ y=-3/2\) gives
\[
                      f=4224,\qquad M=-125971200 .
\]
Thus \(H\) divides neither \(G_0\) nor \(f\) for any labels.
By interchange \(K'\) divides neither one either. This suffices
to exclude both fundamental factors for \(w>0\).

For \(w=0\) we need to check \(L_q\) on \(H=0\) as well.
When \(h=1\) we need only even \(v\). Then \(L_q=-f_{v+1,u}\)
there, of order one by (4). When \(h=2\), \(h_2(1,x,xy)=S_2(x)\)
there. The first part of the numerator of \(L_q\), after multiplication
by \((1-y)(1-xy)\), is
\[
                  S_v S_2-S_{v+2}=(S_v-1)(1+x).
\]
The next term is \(-y^N(S_{v+N}-1)(1+x)\), and the rest has
order at least \(N+n\). The first part has order two for even
\(v\), one for odd \(v\), so cannot cancel. This excludes \(H\)
in all cases where \(j>0\) is possible. In the exceptional
triangle \(j=3\), we have \(h=2,\ v\) even. If \(c\ne0\),
\(A_0\) has a germ with \(y=O((1+x)^3)\) at \(x=-1\), by
implicit solution in \(y\). Along it \(G_0\) and \(L_q\)
have orders one and two in \(1+x\), respectively, by their
edge values \(W S_v(1+x)/x\) and \((S_v-1)(1+x)\), with
\(W=S_v D_x^2 S_v-(D_x S_v)^2\). This contradicts (3).
This completes the pairs.

## 3. A hexagon on a three-node support

Only \(w>0,\ j=l=1\) remains. In particular \(u\) is odd.
Set \(Z=1+c\); the equation \(HK'+cxy=0\) has slope \(Z\)
at both sign edges in the convention of (4).

First let \(v\) be even. At the \(i\) edge the first row of
(4) applies, even for \(Z=0\). It gives by (3)
\(Z=1/E-4[N>2]\ne0\). At the \(p\) edge apply (4) with
the labels swapped. Since \(n=v+1\ge3\), we need
\[
                  \frac{u+1}{2} Z(Z+4)=9[n=3] .
\]
If \(N>2\) the left side is negative. If \(N=2\), it is
positive and at most \(9/4\) since \(E\ge2\). Both are
impossible.

Next let \(v\) be odd, so \(h=1\) by forced subtraction.
At \(x=-1,y=0\), \(L_q=-1\) by (2). Suppose \(Z\ne0\).
Then \(f\) is nonzero at general points of the moving germ,
so it must be a germ of \(G_0\). It is simple. In fact
\(G_0(x,0)=W S_v(1+x)/x\) has order two at \(-1\), and one
copy of \(1+x\) divides \(G_0\) by the A2 alternant with
both shifted labels even. Thus the moving germ, distinct
from \(x=-1\), can occur only once. On it the null vector
of the log Hessian can be taken as
\(V=D_y+O(y^3)D_x\), since \(D_xD_y\log f=O(y)\)
by the orders used in (4). In particular \(V\log f=O(y^2)\).
The curvature test (7) of [the width proof](F4_MIXED_EDGES.md)
now tends to \(-a_p=0\), impossible, since \(L_q\) is a
unit and \(L_r/f=1\). We are left with \(Z=0\), i.e.
\[
                   A_0=(1+x)(1+y)(1+xy).                       \tag{5}
\]

## 4. The exact sign on the A2 face cannot extend

Let \(n=2C,\ N=2D\) with integers \(C,D\ge1\). Denote by
\(z=x_q\) the previously omitted middle variable. Retain the
three nodes \(i,p,q\), omitting \(r\), and denote the normalized
face character by \(g=f+z L_q+O(z^2)\). The corresponding face
of \(A\) divides the bordered moment determinant of \(g\) in
three variables. This follows by Cauchy–Binet using the nonzero
omitted height, as in (6) of the width proof, now with four
points on the retained facet. By (5), at general \(y\) its
simple root near \(x=-1\) has
\[
      \log(-x)=L(y) z+O(z^2),\qquad (1-y^2)L(y)
                              \text{ is polynomial in }y.       \tag{6}
\]
Indeed \(D_x A_0(-1,y)=-(1-y^2)\). We analyze the bordered
moment to determine this coefficient, including its behavior
at \(y=0\) and at infinity. Set \(t=y^2\) and
\[
 b=D_x f(-1,y)=-\frac{C-(C+D)t^D+D t^{D+C}}{1-t},
 \qquad c_0=L_q(-1,y)=-\frac{1-t^D}{1-t}.
\]
These follow by differentiating the displayed A2 alternant and
using (2).

We claim that (6) forces
\[
 L(y)=-\frac{c_0}{b}\frac{D_y^2\log c_0}{D_y^2\log b}.          \tag{7}
\]
Here all log derivatives are rational. There is a direct moment
calculation. Write \(\delta=\log(-x)\). Then
\(g=b\delta+c_0 z+O((\delta,z)^2)\). At \(z=\delta=0\)
the bordered matrix has rank two, with pivot in the constant
and \(x\) columns of determinant \(-b^2\). Its kernel has basis
\(D_y-(b'/b)e_0,D_z\), where \(e_0\) is the constant column
and primes mean \(D_y\). On substituting \(\delta=Lz+O(z^2)\),
the coefficient of \(z\) restricted to this kernel is
\[
 \begin{pmatrix}
 L b''+c_0''-2(b'/b)(L b'+c_0')+(b'/b)^2(Lb+c_0)
            &c_0'-(b'/b)c_0\\
 c_0'-(b'/b)c_0 &c_0
 \end{pmatrix}.
\]
Terms of order two in the character need not be differentiated
in \(x\) here since neither kernel vector uses that column.
Its determinant must be zero. Expanding gives
\(c_0^2 D_y^2\log c_0+b c_0 L D_y^2\log b=0\).
The denominator in (7) is not identically zero, since \(b\)
is a nonmonomial polynomial. This proves the claim.

At \(y=0\) we also have \(L(0)=-1/C\). Indeed on the
\(i,q\) face the free character starts with \(S_v+z(S_v-1)\)
since \(h=1\). Its bordered determinant after monomial removal
is a unit at the sign, by the edge formula in §1. The outside
letter \(r\) is active, and its coefficient is the face
character times the attachment character, whose value at
\(z=0\) is one (the attachment is at \(q\)). By the
two-dimensional face test, the sign root of \(A\) must
continue on that face along the character itself. Its slope
in \(\log(-x)\) is therefore \(-1/C\). This is consistent
with the convention (6), which is regular there.

If \(D=1\), \(c_0\) is constant, contradicting this value by
(7). If \(D\ge2\), then \(c_0\) and \(b\) have degrees \(D-1\)
and \(D+C-1\) in \(t\). Each has nonzero penultimate coefficient.
For \(b\) this follows from
\[
             b=-C\sum_{j=0}^{D-1}t^j+D\sum_{j=D}^{D+C-1}t^j .
\]
Both log curvatures therefore have order \(1/t\) at infinity.
Equation (7) gives \(L=O(t^{-C})\), so the polynomial in (6)
would vanish at infinity if \(C>1\). It would then vanish
identically, again impossible.

Finally \(C=1,\ D\ge2\) forces \((1-t)L=-1\) by boundedness
and the value at zero. If \(D>2\), \(b\) and \(c_0\) agree
through degree two at zero with nonzero linear term, so (7)
gives \(L=-1+O(t^2)\). For \(D=2\),
\(b=-(1+t-2t^2),\ c_0=-(1+t)\), and (7) gives
\(L=-1-8t+O(t^2)\). Neither linear term agrees with
\(-1/(1-t)\). This finishes the exact sign exclusion.

In particular (5) illustrates why just detecting binomials
in a two-dimensional restriction would not settle the problem.
The obstruction here is the first derivative on the adjacent
rank-three facet. With \(j=l=0\) the remaining orbit hull is
a point. This proves the asserted factorization.

## Independent controls

[The checker](tools/check_f4_mixed_triangle.py) uses the
Gelfand–Tsetlin interlacing rule on the partition
\((u+v,u,0)\) to compute the A2 character directly. The
normalization divides by \(x^u\) on the defining letters
\((1,x,xy)\). It checks (4) at 144 label pairs as identities
in the free slope \(Z\), the exceptional rational evaluation
exactly, and the sign formulas at 36 odd pairs. It also expands
the unrestricted bordered determinant at symbolic jets of
\(b,c_0\) through the required order, independently of the
kernel argument. Run with assertions enabled.

~~~sh
python tools/check_f4_mixed_triangle.py
~~~

The sampled labels test the all-label derivations. They impose
no cutoff on the theorem.
