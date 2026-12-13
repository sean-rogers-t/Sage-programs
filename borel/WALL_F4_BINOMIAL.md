# Bounded width of binomial factors on all F4 walls

**Theorem.** Let \(\lambda\ne0\) be any dominant integral weight of
complex F4 with at least one zero ordinary Dynkin label. Let
\(J=\det D^2\chi_\lambda\) in logarithmic torus coordinates. Every
prime binomial factor of \(J\) is associated to \(t^\alpha-\xi\)
for a root \(\alpha\). For each positive root the **sum of
multiplicities** over all \(\xi\) is at most 14. In particular the
entire product of such factors has bounded Newton widths independently
of the weight. This statement includes contracted components and
respects pullback along any fixed torus isogeny.

This is a project deduction about the Jacobian of the
[trace-projection map](https://arxiv.org/abs/math/0109066), via the
[explicit weight formula](https://arxiv.org/abs/1701.01538).
We use the Weyl character formula, highest weight theory and the
[fan exclusion](WALL_GEOMETRY.md). The latter proves the assertion
on normals, including primitivity since the F4 weight lattice is
its root lattice. A binomial here means a prime defining a translate
of a codimension-one subtorus. Such translates descend under
isogenies, which are étale. Pullback of the product preserves its
widths in common coordinates.

**Later sharpening.** The [exact classification](WALL_F4_BINOMIAL_EXACT.md)
uses the extra rank-three coefficient at the small string orders.
It shows that on the walls one may replace 14 by two and that every
binomial component is contracted. The bound below suffices independently
for the phase argument.

## 1. The role of an inactive node

Fix one root length. All its roots are Weyl conjugate. If at least
one simple node of this length is inactive, take that node \(i\).
Expose its reflecting wall by a general cost on this wall in the
closed dominant chamber. The face of the determinant is a point or
an edge parallel to \(\alpha_i\). Its neighboring maximizing vertices
on opposite sides are reflections of one another. On the dominant
side the maximizing vertex is
\[
                4\lambda-\sum_{j\ne l}\beta_j
\]
by [the Newton formula](WALL_DET_NEWTON.md). Each of the three
\(\beta_j\) is a root, the sum on a shortest diagram path. The
length in primitive steps is at most six, since
\(\langle\lambda,\alpha_i^\vee\rangle=0\) and all three root pairings
have absolute value at most two. Each binomial factor parallel to
this direction contributes its multiplicity additively to this
length by Minkowski addition. This settles that case.

## 2. When both nodes of the chosen length are active

Use lowering letters \(y,x,z,u\) in chain order. The chosen length
occupies \(y,x\), with \(x\) a middle node. Both have positive
ordinary labels. Write \(d\) for the ordinary label at \(x\),
\(P=d+1\), and \(q,h\) for the **shifted** labels at \(z,u\).
One or both of \(q,h\) equal one. Put
\[
 m=-\langle\alpha_z,\alpha_x^\vee\rangle=
 \begin{cases}1&x\text{ long},\\2&x\text{ short},\end{cases}
 \qquad S_j=1+\cdots+x^j,\quad S=S_d,\quad T=S-1,\quad M=S_{m-1}.
\]
Test the potential factor \(x-\xi\) for \(\xi\ne0\).
The order at one is zero since \(J(1)\ne0\).

Here is the extraction rule we use repeatedly. Normalize the
character by \(t^{-\lambda}\), the determinant by \(t^{-4\lambda}\).
Retain any proper subsystem of \(s=1,2,3\) letters, with normalized
face character \(f\). It is the character for those labels by the
usual restriction to a highest face. Write \(f_j\) for the coefficient
using the one extra letter \(j\) just once. In the determinant take
the coefficient using each outside letter once except for one
omitted entirely. Up to a nonzero constant it is
\[
       G(f)\prod_{\text{included }j} f_j,\qquad
       G(f)=
       \det\begin{pmatrix} f&(Df)^t\\ Df&D^2f\end{pmatrix}
       = f^{s+1}\det D^2\log f.
\]
Indeed use Cauchy–Binet in the basis consisting of \(\lambda\)
and all simple roots except the omitted one. The omitted simple
coefficient of \(\lambda\) is positive. Each used extra direction
requires its own weight. Expanding along those leaves the squared
determinants of the \(s+1\) remaining affine face weights, yielding
the formula. Every nonzero coefficient obtained this way bounds
binomial multiplicity when \(x\) is retained.

Use first just the \(x\)-edge, with
\(W=S D_x^2 S-(D_x S)^2\). The layers at \(y,z\) are respectively
\[
               S(1+x),\qquad
    \begin{cases}S S_m &q>1,\\ M T&q=1.\end{cases}                 \tag{1}
\]
Indeed the inverse denominator at an extra node gives the string
for its attachment. A positive label excludes any shifted numerator
correction there, since any first use of its reflection costs at
least the shifted label. For \(q=1\), subtract \(S_{d+m}\)
from \(S S_m\), using \(s_z\) in the numerator. Equivalently group
the shifted sum by minimal left Levi representatives. At extra
grade one only its simple reflection can contribute, since all
prefix roots of such a word have positive extra grade. The same
rule holds on higher faces, replacing strings with Levi characters.
The layer at \(u\) is \(S\) if \(h>1\).

Thus \(x-\xi\) divides \(W\) times the product in (1). We first
exclude **every curvature zero** \(W(\xi)=0\). It is off the unit
circle, by the simple geometric string zeros and the positive
log curvature elsewhere on the circle. In detail, each root
\(\eta\) contributes \(-x\eta/(x-\eta)^2\) to \(D_x^2\log S\),
strictly positive on the circle off the roots. Retain \(x,y\),
include \(z\), omit \(u\). The latter layer \(f_z\) has nonzero
constant in \(y\) at \(\xi\), by (1). Here \(f=S(1+(1+x)y+O(y^2))\).
At \(x=\xi\) the log Hessian is
\[
             y\begin{pmatrix}\xi&\xi\\\xi&1+\xi\end{pmatrix}
                      + O(y^2).
\]
Its determinant has nonzero leading coefficient \(\xi\). Thus this
extracted polynomial cannot vanish identically at the proposed root.

It remains to exclude string orders greater than four. At such
a root all of \(1+x,M,S_m\) are nonzero. Suppose first
\(q=1,\ T(\xi)=0\). Return to the same \(x,y\)-face, where
\(G(f)\) starts in \(y\) with \(W S(1+x)y\), nonzero at \(\xi\).
On that face write \(g\) for the normalized A2 character of labels
\((m,0)\) in \(x,y\)-order and \(f'\) for \(f\) with label at
\(x\) increased by \(m\). Then \(f_z=fg-f'\) by the same first-layer
formula. In \(g=h_m(1,x,xy)\) the linear coefficient of \(y\) is
\(x M\). Therefore in \(f_z(\xi,y)\) this linear coefficient is
\(\xi M(\xi)\), using \(S(\xi)=1,\ S_{d+m}(\xi)=S_m(\xi)\).
It is nonzero. This excludes the shorter string.

## 3. A zero of \(S\) with order greater than four

Retain the two central letters \(x,z\), include \(y\), omit \(u\).
The layer \(f_y\) is \(f\) times an attachment character with
nonzero \(z\)-constant at \(x=\xi\), since \(y\) is active and
\(1+\xi\ne0\). If \(f(\xi,z)\) does not vanish identically, write
its leading term \(C z^j\), \(j>0\). Then \(D_x f\) starts with the
nonzero \(D_x S(\xi)\), and \(D_xD_z f=O(z)\). The bordered
determinant at \(\xi\) starts with
\(- (D_x S(\xi))^2 j^2 C z^j\). Thus such a zero is impossible.

In particular this handles \(q=1\), by (1) at \(S=0\). Suppose
\(q>1\), so \(h=1\). Use the ordinary rank-two sine determinant.
Write \(x=t_0^{-\delta},\ z=t_0/t_1\), with \(\delta=2\) in C
(long \(x\)) and \(1\) in B (short \(x\)). Put \(E=\delta P/2\).
The shifted frequencies are \(E,E+q\). Take \(t_0=b\) with
\(b^{-\delta}=\xi\). Local powers can be fixed on a cover. We have
\(b^{2E}=1,\ b^2\ne1\). The numerator is the determinant of the
two rows of \(t_j^s-t_j^{-s}\) for the indicated frequencies \(s\).
The denominator does not vanish identically. Thus the only case
with \(f(\xi,z)\equiv0\) requires
\[
                              b^{2q}=1.
\]

Now retain \(x,z,u\), omitting \(y\), and call this larger face
character \(F\). The derivative \(D_x F\) at \(x=\xi,u=0\)
is nonzero as a function \(A(z)\), since at \(z=0\) it gives
\(D_x S(\xi)\). On \(x=\xi\) we have
\[
                       F(\xi,z,u)=u L(z)+O(u^2).
\]
Here \(L\) is, up to sign, the normalized two-node character
with shifted frequencies \(E,E+q+1\), evaluated on this line.
Indeed the extra label is zero, so subtract the shifted reflection
term. The other term multiplies \(f(\xi,z)\), identically zero.
This new rank-two character is nonzero since
\(b^{2(E+q+1)}=b^2\ne1\). More precisely up to a nonzero scalar
and monomial it is
\[
           \frac{t_1^E-t_1^{-E}}
           {(t_1^{\delta/2}-t_1^{-\delta/2})
                    (t_1+t_1^{-1}-b-b^{-1})}.
\]
This follows by factoring the two-by-two sine denominator in
either type. It grows in modulus at both zero and infinity,
since \(P\ge5\) gives \(E>\delta/2+1\). In particular \(L\)
cannot be monomial.

The bordered determinant \(G(F)\) on this line starts with
\[
             -u^2 A(z)^2\big[L D_z^2 L-(D_z L)^2\big].
\]
Indeed subtract the last row from the first and similarly for
columns in its \((1,x,z,u)\) log frame. The new first row has
\(x\)-entry \(A+O(u)\), all others \(O(u^2)\). The \(z,u\)
block has all entries \(O(u)\), giving exactly the displayed
coefficient. It is nonzero, since zero log curvature would make
\(L\) a monomial. This contradicts the final binomial possibility.

Thus with both nodes of a length active only \(-1\), the two
primitive cube roots and the two primitive fourth roots need be
retained as candidates. From (1) their respective orders are at
most four, three, two since all the strings are simple and \(W\)
is nonzero there. This gives \(4+2\cdot3+2\cdot2=14\) as claimed.
The bound is deliberately loose. No assertion that any candidate
occurs is needed.

For an independent check on the last coefficient from actual B3
and C3 characters, see [the F4 review](WALL_F4_REVIEW.md).
