# The gradient dimension bound for the three-plus-two polynomial

This is a project deduction for the type A wall comparison.
The polynomial below uses coordinates on a five-letter block
modulo common translation. The two centered letters are
\(t,-t\) and the other three have coordinates
\(x_1,x_2,x_3\) relative to the same center. We prove
the algebraic statement over \(\mathbb C\).

## Statement

Put
\[
 F=\prod_{i=1}^3(x_i^2-t^2),\qquad
 G=x_1x_2+x_2x_3+x_3x_1+t^2,\qquad V=F+cG,\qquad c\ne0 .
\]
Let \(\lambda=(l_1,l_2,l_3,l_4)\) with \(l_1,l_2,l_3\)
real and nonzero. The entry \(l_4\) is arbitrary. Then
\[
                \dim (\nabla V)^{-1}(\mathbb C\lambda)\le1 .
\]
This includes \(c=\pm1\) and \(l_4\) equal to the
difference of the two centered slots of a marked covector.
The proof works over any algebraically closed field of
characteristic zero provided
\(l_1l_2l_3\ne0,\ \sum_{i=1}^3 l_i^2\ne0\).

## 1. Directions at infinity

Suppose an irreducible component of the inverse image has
dimension at least two. Take its closure in \(\mathbb P^4\)
with homogenizing coordinate \(h\). Every component of
its hyperplane at infinity has dimension at least one,
and this hyperplane section is nonempty. The equations
for the gradient to lie on the line homogenize to
\[
             \nabla F + c h^4\nabla G\in\mathbb C\lambda,       \tag{1}
\]
where both gradients use the four original variables.
In particular at infinity \(\nabla F\in\mathbb C\lambda\).

First consider directions with \(F\ne0\). By Euler's
identity \(\nabla F\ne0\), so by rescaling a representative
we may impose \(\nabla\log F=\lambda\). Then
\[
 \frac{2x_i}{x_i^2-t^2}=l_i,\qquad
                  -\sum_i\frac{l_i t}{x_i}=l_4 .
\]
For fixed \(t\) the first equations have only finitely
many choices. For \(t\ne0\) they give
\[
         l_i x_i=1+d_i,\qquad d_i^2=1+l_i^2t^2,\qquad
                \sum_i d_i=3-l_4t ,
\]
because \(l_i t/x_i=(d_i-1)/t\).
The product of \(\sum_i d_i-3+l_4t\) over all eight
choices of square roots is a polynomial in \(t\), by
invariance under each sign change. It is not identically
zero. Expand the factors formally at \(t=0\). Unless
all three initial signs are positive the constant term is
nonzero. With all three positive the coefficient of \(t^2\)
is \(\tfrac12\sum_i l_i^2\ne0\). Thus the directions
with \(F\ne0\) form a finite set.

If exactly one linear factor of \(F\) vanishes, the
gradient is a nonzero multiple of the corresponding
linear normal. It cannot lie on the given line since
at least two of the first three slots of that normal
are zero. Therefore a positive-dimensional component
at infinity must lie on an intersection of two distinct
linear factors. The full list of these vector planes is
\[
 \begin{array}{ll}
    x_i=t=0 & (1\le i\le3),\\
    x_i=\sigma t,\quad x_j=\tau t
           & (1\le i<j\le3,\quad \sigma,\tau\in\{1,-1\}).
 \end{array}
\]
Each projectivizes to a line, so a positive-dimensional
component there must be one of the whole lines. On its
generic point exactly the two specified factors vanish.

## 2. The first displacement from a plane

Work at a generic point of such a line. We can use a
discrete valuation ring of the closure above this point,
for instance the local ring of its normalization at a
prime divisor over the line. Indeed the hyperplane section
has codimension one and normalization is finite. Choose
a projective chart by setting a nonvanishing coordinate
on the line to one, and write
\[
                            w=c h^4 .
\]
This has strictly positive order and is nonzero in
the fraction field since the component came from the
affine chart. In (1) write the covector on the left as
\(k\lambda\). Its entries are regular in this chart,
so \(k\) lies in the valuation ring. All differentiations
are in the four vector coordinates before the chart
normalization.

Let \(n_1,n_2\) be the two vanishing linear factors,
and extend them by linear coordinates on the plane.
Let \(I=(n_1,n_2)\) in the valuation ring. We have
\(F=n_1n_2 U\) with \(U\) a unit at the generic point.
All tangential derivatives of \(F\) thus lie in \(I^2\).
The restriction of \(\lambda\) to the plane is nonzero,
since at least one \(x_i\) is free. A tangent equation
in (1) gives \(k\in I^2+(w)\). The normal equations then
give \(n_1,n_2\in I^2+(w)\), since the two normal
derivatives of \(F\) modulo \(I^2\) are \(n_2U,n_1U\).
As \(I\) lies in the maximal ideal, \(I\subseteq(w)\)
by Nakayama's lemma modulo \((w)\). In particular
\(k\in(w)\).

Divide the tangent equations by \(w\) and take residues.
The differential of the restriction of \(G\) to the
plane must be proportional to the restriction of
\(\lambda\) at a generic point of its projectivization.
This is impossible for a nondegenerate binary quadratic,
whose differential is a linear isomorphism to the dual
plane. On \(x_i=t=0\) the restriction is the product
of the two free letters. On
\(x_i=x_j=\sigma t\) it is \(2t^2+2\sigma t x_k\)
for the remaining index \(k\). Both are nondegenerate.
This leaves the opposite signs, for which the restriction
vanishes identically.

## 3. Opposite signs

Permute the first three coordinates to write
\(x_1=t,\ x_2=-t\) on the plane. Use the chart \(t=1\)
and set
\[
                   x_1=1+u,\qquad x_2=-1+v,\qquad x_3=s .
\]
The elements \(s-1,s+1\) are units since the point
is generic on the line. Section 2 gives \(u,v\in(w)\).
Write \(O(w^j)\) for membership in \((w^j)\).
The third equation of (1) gives
\[
   k l_3=2s(x_1^2-1)(x_2^2-1)+w(u+v)=O(w^2),
\]
so \(k=O(w^2)\). The first and second equations modulo
\(w^2\) now read
\[
 \begin{aligned}
       -4(s^2-1)v+w(s-1)&=O(w^2),\\
       -4(s^2-1)u+w(s+1)&=O(w^2).
 \end{aligned}
\]
Consequently
\[
         u=\frac{w}{4(s-1)}+O(w^2),\qquad
         v=\frac{w}{4(s+1)}+O(w^2).
\]
Substitute these in the third equation. Its right side is
\[
    -8suv+w(u+v)+O(w^3)
      =-\frac{s w^2}{2(s^2-1)}+\frac{s w^2}{2(s^2-1)}
                                                +O(w^3).
\]
Hence \(k=O(w^3)\).

On the other hand,
\[
 \begin{aligned}
 F&=-4(s^2-1)uv+O(w^3)=-w^2/4+O(w^3),\\
 G&=(s-1)u+(s+1)v+uv=w/2+O(w^2).
 \end{aligned}
\]
Pairing (1) with \((x_1,x_2,x_3,t)\) and using Euler's
identity gives
\[
   k(l_1x_1+l_2x_2+l_3x_3+l_4 t)
               =6F+2wG=-w^2/2+O(w^3).
\]
The left side belongs to \((w^3)\), a contradiction.
This excludes every possible line at infinity and proves
the dimension bound.
