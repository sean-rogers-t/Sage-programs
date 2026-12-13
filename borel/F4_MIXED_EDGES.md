# Two-dimensional faces and the F4 width obstruction

This note concerns the fixed [Kostant–Michor map](https://arxiv.org/abs/math/0109066)
for a nonzero dominant integral highest weight of complex simply connected
F4. We use [Rogers's weight formula](https://arxiv.org/abs/1701.01538)
in the root lattice, here equal to the weight lattice, and write
\(D\) for log differentiation. These are project deductions. The
single-representation map on the torus is \(D\chi_\lambda\) up to
a constant invertible linear transformation.

## 1. Statement and inputs

Put \(J=\det D^2\chi_\lambda\). Use the simple, Weyl-stable vertex
component \(K\) and the complementary product \(A=J/K\) of the
[vertex proof](F4_MIXED_VERTEX.md). Remove a monomial and constant
so that \(A\) is a rational polynomial with constant coefficient one
in the simple lowering variables \(x_j=t^{-\alpha_j}\). Its centered
Newton polytope is the Weyl orbit hull with ordinary labels \(\ell_j\),
the degrees of the corresponding edges. These vanish wherever the
ordinary labels \(d_j\) of \(\lambda\) vanish. The reflection action
on the centered polynomial has trivial scalar, by nonvanishing at
the identity. All multiplicities in \(A\) are retained.

**Width theorem.** For each support
\(12,34,13,24,14,124,134\) at least one of the following holds.

* At one of the two end coweights the width of \(K\) is at least
  three times the width of the weight polytope.
* The only torus critical components besides \(K\) are contracted
  into root lines.

The second alternative is important. It would be wrong to insist
unconditionally on the width test for \(K\). For instance at
\(d=(1,0,1,1)\) the forced factors already exceed its budget at
both ends.

Indeed the simple-root coefficients of the highest weight are
\(a=C^{-1}d\), where \(C\) has coroot rows and
\[
 C^{-1}=\begin{pmatrix}
 2&3&2&1\\3&6&4&2\\4&8&6&3\\2&4&3&2
 \end{pmatrix}.
\]
At either end the remaining connected diagram has a nonzero label,
so the top facet contains four affinely independent weights at
nonzero height. Cauchy–Binet gives width exactly \(8a_j\) for
\(J\) there, since the opposite Weyl action is minus the identity.
The width of \(K\) is thus \(8a_j-2(C^{-1}\ell)_j\). To prove the
first alternative it suffices to show
\[
                   (C^{-1}\ell)_j\le a_j
                       \quad\text{for some }j=1,4.                \tag{1}
\]

We take as input the edge divisibilities after curvature exclusion
in the vertex proof. On 13, 24 and 14 they already imply
\(\ell_j\le d_j\) everywhere. For the other four cases use the
following notation, with the letters denoting positions.

| \(h\) | \(p\) | \(i\) | \(q\) | \(r\) | labels in this order |
|---|---:|---:|---:|---:|---|
| 1 | 1 | 2 | 3 | 4 | \(u,v,0,w\) |
| 2 | 4 | 3 | 2 | 1 | \(u,v,0,w\) |

Here \(u,v\ge1\), \(w\ge0\), \(h=-C_{iq}\), and \(p,i,q,r\)
are consecutive on the diagram. Put \(S_j(x)=1+\cdots+x^j\),
\(X=1+x\). In each entry in the next table \(S=S_{d_j}(x)\)
refers to that edge and \(T=S-1\). Ignore powers of \(x\).
Each displayed polynomial is a multiple of the edge of \(A\).

| \(h\) | \(w\) | at \(p\) | at \(i\) | at \(r\) |
|---|---|---|---|---|
| 1 | 0 | \(S^2 X^2\) | \(T X^{[2\mid v]}\) | 1 |
| 2 | 0 | \(S^2 X^2\) | \(T X^2\) | 1 |
| 1 | positive | \(S^2\) | \(S X^{[2\mid v]}\) | \(S\) |
| 2 | positive | \(S^2\) | \(S X\) | \(S\) |

We use the [upper-string proof](F4_MIXED_UPPER.md) at \(p\)
for all four rows. It excludes all non-sign zeros of \(S\) there.
Below we give the remaining bounds, using two-dimensional
faces on the three-node supports.

## 2. Lower strings on 12 and 34

Assume \(w=0\). Let \(x\) be the \(i\) letter and let \(x=\zeta\)
be a root of \(x^v=1\) other than \(1,-1\). In §1's table this is
a simple possible root. We will exclude it. Use the \(p\) letter
\(Y\), and set \(x_q=Zz,\ x_r=z^{-2}\). Write \(P=z+z^{-1}\),
\(P_2=z^2+1+z^{-2}\), \(M=S_{h-1}(x)\). Centering removes the
angular height since \(d_r=0\). For \(f=t^{-\lambda}\chi_\lambda\)
the first terms are
\[
 f=S+SX Y+TM ZP+ f_2+\cdots,\qquad
 f_2|_{Y=0,x=\zeta}=-\zeta(h-1)S_2(\zeta)Z^2 P_2 .              \tag{2}
\]
Subscripts count total \(Y,Z\) degree. The first terms are the
first Levi layers. For the last identity set the \(p\)-deficit
to zero. The remaining three-node character is independent of
\(d_p\), so the pure \(Z^2\) term is exactly the one in
[the internal-ray proof](WALL_FOLD_F4_INNER.md), §3. This can
also be obtained from the symmetric square of the layer \(S_hP\),
the second grade \(xP_2\) or \(x^2\) in the inverse-denominator root
list, and the numerator \(S-Z S_{v+h}P+Z^2 S_{v+2h}\).

Scale \(Y,Z\) by \(\epsilon\). A root of the edge of \(A\) would
give \(x=\zeta\exp(\epsilon L+O(\epsilon^2))\) with \(L\) Laurent
in \(z\) and linear in \(Y,Z\), by simple implicit lifting and
the polynomial normalization. Use the matrix
\[
      D^2\chi_\lambda/\chi_\lambda
       =D^2\log f+(D\log\chi_\lambda)(D\log\chi_\lambda)^t .
\]
The \(x\) log and a linear combination of the two charged logs
pairing to one with their heights give a unit two-by-two pivot
at order zero, with determinant \(H=D_x^2\log S(\zeta)\) and
inverse first diagonal entry \(1/H\). The remaining logarithmic
directions can be chosen as \(a_q D_Y-a_p D_Z\) and \(D_z\).
After eliminating the pivot the former has first entry
\(\epsilon a_q^2 X(\zeta)Y\) to first order. The mutual entry
is \(O(\epsilon^2)\) and the angular entry is \(O(\epsilon^2)\),
since \(T(\zeta)=0\). Thus the coefficient of order two in the
angular entry must vanish identically, including its pure
\(Z^2\) coefficient. Taking this coefficient after the pivot
does not require inverting \(Y\).

Write \(L_Z\) for the coefficient of \(Z\) in \(L\). That equation is
\[
 (D_x T) M L_Z P
 -\zeta(h-1)S_2 D_z^2 P_2
 - (D_xT)^2 M^2 (D_zP)^2/H=0,                                    \tag{3}
\]
with unmarked \(x\)-functions at \(\zeta\). Indeed the first term is
the displacement in the linear layer. The quadratic log term
from squaring that layer vanishes at \(Y=0\). The order-one
coupling of the angular direction is solely with \(x\), giving
the last term. Now \(H=-v(v+2)\zeta/(1-\zeta)^2\) and
\((D_xT)^2/H=-\zeta v/(v+2)\). At \(z=\sqrt{-1}\) the Laurent
coefficient \(L_Z\) is regular, \(P=0,\ (D_zP)^2=-4\), and
\(D_z^2 P_2=-8\). Consequently
\[
                  \frac{v}{v+2}=
              2(h-1)\frac{S_2(\zeta)}{M(\zeta)^2}.              \tag{4}
\]
For \(h=1\) this is impossible. For \(h=2\) the fraction on the
right before doubling is
\(1-1/(2+\zeta+\zeta^{-1})\). Rationality would force the real
algebraic integer \(\zeta+\zeta^{-1}\) to be \(-1,0,1\).
The corresponding fractions are \(0,1/2,2/3\), contradicting (4).

Thus both active edges have only the possible root \(-1\).
Their degree bounds, including multiplicities, are
\[
 \ell_p\le 2+2[u\text{ odd}],\qquad
 \ell_i\le
 \begin{cases}
    h+1&v\text{ even},\\
    2(h-1)&v\text{ odd}.
 \end{cases}                                                     \tag{5}
\]

An [independent reconstruction](tools/check_f4_mixed_upper_lower_control.py)
of (2)–(4) uses the roots and shifted Weyl action before the local
matrix calculation.

## 3. The two-dimensional face test

Assume now \(w>0\), so the full support is 124 or 134. We give
the details of two uses of face restriction. If two consecutive
nodes are retained with letters \(x,y\), write \(f_0\) for the
normalized character on this face, \(A_0\) for the corresponding
restriction of the normalized complement, and \(L_j\) for the
coefficient of the transverse variable \(x_j\) at order one
in \(f\). Then, up to Laurent units,
\[
 A_0\ \bigm|\ G L_j\quad\text{for each of the two outside nodes},
 \qquad
 G=\frac{1}{xy}
   \det\begin{pmatrix} f_0&(Df_0)^t\\ Df_0&D^2f_0\end{pmatrix}
 =\frac{f_0^3}{xy}\det D^2\log f_0 .                            \tag{6}
\]
Indeed in \(t^{-4\lambda}J\) total transverse cost zero gives
rank at most three. At cost one choose three weights on the face
and one in the specified layer. The squared determinant is the
squared affine area determinant on the face times the squared
height at the **other** omitted node. This gives (6) by
Cauchy–Binet. Since \(A\) starts with \(A_0\ne0\), and \(J/A\)
after monomial normalization is regular in these variables, the
coefficient extraction gives divisibility. Factors of \(x,y\)
can be stripped since \(A_0(0,0)=1\). In particular we may make
this test at \(x\ne0,y=0\). If \(f_0=S+yT_1+\cdots\), the
restriction of \(G\) at \(y=0\) is \(WT_1/x\), where
\(W=S D_x^2S-(D_x S)^2\).

We will also use the following curvature test. At a smooth simple
zero of \(G\) with \(f_0\) and both \(L_j\) nonzero, the occurrence
of that divisor in \(A_0\) implies
\[
 V\log f_0-a(V)+\sum_{j\ {\rm transverse}} a_j V\log(L_j/f_0)=0,  \tag{7}
\]
where \(V\) is a null vector of \(D^2\log f_0\). This is
[the two-variable curvature test](WALL_F4_ONE_END.md), §2.
In brief, the simple root lifts with displacement linear in
the two transverse letters scaled by \(\epsilon\). Eliminate
the one invertible face direction in the log Hessian and subtract
the transverse directions with multipliers \(V\log(L_j/f_0)\)
from \(V\). The residual Hessian starts with order one in
\(\epsilon\), with diagonal entries a linear form and the two
first character ratios times their letters. The residual gradient
has entries the left side of (7) and \(-a_j\) at order zero.
The leading determinant of the Hessian plus gradient square
would require a linear form times the sum of two nonzero
reciprocal monomials to equal a nonzero constant if (7) failed.
That is impossible in the Laurent ring.

### The middle position \(i\)

Take \(x=x_i,\ y=x_p\) and \(n=v+1,\ N=u+1\).
At the edge \(y=0\) consider \(\zeta^n=1,\ \zeta\ne1,-1\).
The A2 face has \(T_1=S(1+x)\). The outside node \(q\)
has \(L_q(x,0)=(S-1)S_{h-1}\), nonzero at \(\zeta\).
This follows from the first charged layer in the vertex proof.
The other node \(r\) is active and disjoint, so \(L_r=f_0\).
As \(G(x,0)\) has a simple zero, (6) with \(j=q\) forces the
simple \(G\) germ into \(A_0\) if this edge root occurs.

If \(\zeta^N=1\), \(x-\zeta\) divides \(f_0\) by pairing the A2
alternant across the simple reflection. Indeed the shifted root
pairings are \(n,N,n+N\) up to signs. This factor divides \(G\)
too, since the second logarithmic derivative of the factor only
affects one diagonal entry and gives at worst a double pole.
It must then be the entire simple germ. By the parabolic Weyl
symmetry of the face of \(A\), sending \(\alpha_i\) to \(\alpha_p\),
the edge at \(p\) would have the same root. The upper-string
proposition excludes this.

If \(\zeta^N\ne1\), put \(t=f_0\) and invert locally to write
\(\log(x/\zeta)=X(t,y)\). The A2 numerator at \(x=\zeta\)
starts in order \(y^N\) with a nonzero coefficient, as follows
by taking the first shifted reflection at \(p\). Thus
\[
 X(0,y)=K_0 y^N+O(y^{N+1}),\quad K_0\ne0,\qquad
 B_0=D_x f_0|_{t=0}=\beta(1+(1+\zeta)y+O(y^2)),\quad\beta\ne0 .
\]
For clarity, take \(D_x\) and the \(y\)-log direction at fixed \(t\).
Writing \(B=D_x f_0\), the log Hessian has entries
\(-B^2/t^2+O(1/t), (D_yB)/t, -B D_y^2 X/t\),
where \(D_y\) holds \(t\) fixed. The Schur complement times
\(t/y\) starts with
\(-\beta N^2 K_0 y^{N-1}+t(1+\zeta)+O(y^N+ty+t^2)\)
by \(X=X(0,y)+t/B_0+O(t^2)\). The \(G\) germ therefore has
\(t\) of exact order \(N-1\). Its null vector is the \(y\)-log
direction at fixed \(t\) plus \(O(ty)D_x\). It tends to \(D_y\)
in the original log coordinates and \(V\log t=O(y)\). At
general small nonzero \(y\) we may use (7). Although \(L_q/f_0\)
has a pole at the original point, \(L_q\) is a unit there.
Thus \(V\log(L_q/f_0)\to0\). Equation (7) would tend to
\(-a_p=0\), a contradiction. This excludes every such root.

### The isolated end \(r\)

Use \(x=x_r,\ y=x_q\) and transverse letters \(I=x_i,\ P=x_p\).
Here \(f_0=h_w(1,x,xy)\) with \(h_w\) complete homogeneous.
At every nontrivial root \(\zeta\) of \(S=S_w\), including
the sign when present, \(T_1=x S_{w-1}=S-1\) is nonzero.
Thus \(G\) is a unit at \((\zeta,0)\). As \(L_p=f_0\), any
edge root there would force \(A_0\) to have exactly the simple
germ \(f_0=0\). We exclude its continuation.

Take a general small nonzero \(y\) and use the analytic inverse
\[
 \log(x/\zeta)=X(t,y,I,P),\qquad t=f,\qquad B=D_x f .
\]
Write \(X_*(y)=X(0,y,0,0)\), \(B_*(y)=B|_{t=I=P=0}\).
Then \(X_*\) has nonzero linear term at \(y=0\), so
\(D_y^2 X_*\ne0\) for the chosen \(y\). Put \(s=v+1,\ k=2/h\).
We have, with orders in \(I,P\),
\[
 \begin{aligned}
 X(0,y,I,P)&=X_*(y)+c(y) I^s+O_{\ge s+1},\qquad c(y)\ne0,\\
 B|_{t=0}&=B_*(y)(1+L(y) I+P+O_{\ge2}),\qquad L(y)\ne0 .         \tag{8}
 \end{aligned}
\]
Here \(L\) is the attachment character for the \(i\) layer
on \(q,r\), normalized at the top and evaluated at \(X_*\).
It is a unit since \(L(0)=1\). To see the first equation,
group the shifted Weyl numerator into \(q,r\) cosets. Terms
without an \(i\) reflection are multiples of \(f_0\) after
division by the face denominator, since \(p\) is disjoint.
The first \(i\) reflection costs at least \(s\), with no other
transverse deficit allowed at total cost \(s\). An earlier
\(q\) step would increase this cost, and earlier \(r\) steps
alone commute through it. The first new term is therefore
\(-I^s f_0^+\), where \(f_0^+\) increases the \(q\) label
by \(ks\). The remaining inverse denominator has constant one.
On \(y=0\), \(f_0^+\) still equals \(S\) but its \(y\) coefficient
is \(S(1+x)\), zero at \(\zeta\). This differs from \(-1\)
for \(f_0\), so it is generically nonzero along the moving
zero of \(f_0\). Implicit differentiation gives (8), including
the second line by the first denominator layers.

We spell out the determinant at this moving zero, as it is
essential to control possible lifts of multiplicity one.
Retain \(D_x\), and take as the other three directions the
log derivatives in \(\eta=(y,I,P)\) at fixed \(t\). Write
primes for these derivatives, set \(v_0=a_\eta+a_r X'\), and
evaluate the Hessian divided by the highest monomial on this
pointwise frame. Its mixed row and tangential block are
\[
      B'-(B-a_r t)v_0,\qquad -B X''+t v_0v_0^t.                 \tag{9}
\]
Indeed the tangent vector in direction \(j\) is
\(D_j+X'_j D_x\), and differentiating \(f=t\) twice gives
the tangential Hessian of \(f\) equal to \(-B X''\). In the
mixed entry \(B'\) already includes the motion of \(x\).

Scale \(I,P\) by \(\epsilon\) in independent directions.
On the proposed analytic lift \(A=0\) one has \(t=O(\epsilon)\).
Use \(D_x\), the \(y\) tangent and the \(P\) tangent as a
three-dimensional pivot. At order zero the last direction
pairs only with \(D_x\), by \(-B_* a_p\ne0\), and the \(y\)
diagonal is \(-B_*D_y^2 X_*\ne0\). Choose the last tangent
\[
                    a_p D_I+(-a_i+O(\epsilon))D_P
\]
at fixed \(t\), killing its mixed entry with \(D_x\) exactly.
Its pairing with \(v_0\) is \(O(\epsilon)\) by the first part
of (9). Its couplings with the other pivot directions are
\(O(\epsilon^s+t\epsilon)\), by (8) and
\(X=X|_{t=0}+t/B|_{t=0}+O(t^2)\), where the linear coefficient
means the reciprocal of \(B|_{t=0}\). All derivatives involving
\(I\) or \(P\) of the higher coefficients are \(O(\epsilon)\).
Squaring these couplings in the Schur complement gives only
higher order terms. With \(I,P\) now denoting the unscaled
directions the critical equation is therefore
\[
 0=-B_* c s^2 a_p^2\epsilon^s I^s+
          t\epsilon(a_p^2 L I+a_i^2 P)
           +O(\epsilon^{s+1}+t\epsilon^2+t^2\epsilon).
\]
Comparison of homogeneous coefficients forces \(t\) to start
in degree \(s-1\) with a nonzero scalar times
\(I^s/(a_p^2 L I+a_i^2 P)\). This is not polynomial, contrary
to analytic lifting of the simple \(A_0\) root. Hence
\[
  w>0:\qquad \ell_r=0,\quad \ell_p\le 2[u\text{ odd}],\quad
  \ell_i\le\begin{cases}h&v\text{ odd},\\1&v\text{ even}.\end{cases}       \tag{10}
\]
The \(i\) bound is the sign multiplicity in the table of §1
and the \(p\) bound uses the upper-string proposition.

## 4. The forced product and the complete finite reduction

When both ordinary short labels \(d_3,d_4\) are odd, put
\[
 B=\prod_{\alpha>0\ {\rm short}}(1+t^{-\alpha})^2,\qquad
 b=(0,0,2,2).
\]
Otherwise put \(B=1,\ b=0\). We need only the elementary inclusion
in [the binomial theorem](WALL_F4_BINOMIAL_EXACT.md), §1.
All short coroot pairings of \(\lambda+\rho\) are even in the
first case, since reflection preserves the sublattice having
even coefficients at the two long-root coroot positions.
Pair the Weyl numerator across the given short reflection on
\(t^{-\alpha}=-1\). The character vanishes, so the gradient
there lies on the root line. Its log Hessian has zero tangential
three-by-three block, giving order at least two in \(J\).
None of these primes is \(K\) since \(K\) is Weyl stable and the
root lines are not. Thus \(B\) divides \(A\). Its edge degrees
are exactly \(b\) by inspection on the four edges. Centering
the product gives a Weyl-invariant orbit hull with top vertex
\(\sum_{\alpha>0\ {\rm short}}\alpha\), of labels \(b\), either
by simple reflection or the twelve-root sum.

Use (5) and (10) as componentwise bounds on \(\ell\). Impose
\(\ell\ge b\), and keep only violations of **both** inequalities
in (1). This is finite without a search cutoff. In the order
\(p,i,q,r\) an absolute bound for \(\ell\) is \((4,3,0,0)\)
on a pair and \((2,2,0,0)\) on a triple. The first row of
\(C^{-1}\) is strictly positive, so the scalar product of this
row with the corresponding bound, divided by the coefficient
of any given label, is an upper bound for that label.
If \(\ell=b\), then \(A/B\) has degree zero along every edge
and is constant, by Minkowski addition of the two orbit hulls.
This proves the contracted alternative in that case.

Here is the full list after using the bounds, writing \(d_1d_2d_3d_4\)
as a string. The count excludes \(\ell=b\). The last column
gives the first successful **prefix length** of the four tests
below, applied in the displayed order.

| Weight | Candidate vectors \(\ell\ne b\) | Tests |
|---|---:|---:|
| 1100 | 1 | 1 |
| 1200 | 4 | 2 |
| 3200 | 1 | 4 |
| 0011 | 2 | 3 |
| 0021 | 9 | 2 |
| 0031 | 1 | 2 |
| 0041 | 1 | 3 |
| 0012 | 2 | 2 |
| 0022 | 2 | 1 |
| 0013 | 2 | 1 |
| 0023 | 4 | 3 |
| 0015 | 1 | 1 |
| 0025 | 1 | 1 |
| 1011 | 0 | 0 |

## 5. Exclusion over characteristic zero

For \(x_j=c_j t\) over \(\mathbb F_p\), take successively
\[
 (p,c)=(1009,(2,3,7,11)),\ (1013,(7,11,19,23)),
        \ (1019,(17,19,33,41)),\ (1021,(3,7,31,71)).
\]
The [finite checker](tools/check_f4_mixed_finite.py) takes
the alternating sums for \(\lambda+\rho,\rho\), each normalized
to constant one, together with their first and second log
moments **before** line restriction. These give the normalized
character \(f\), its log-coordinate derivatives and the matrix
\(((D_i-a_i)(D_j-a_j)f)_{ij}\) by exact polynomial divisions.
Its determinant is \(t_{\rm torus}^{-4\lambda}J\) on the line.
Strip the lowest power of the line parameter and divide by \(B\).
A candidate \(A/B\) requires a divisor of degree
\[
                   2\,{\bf 1}^t C^{-1}(\ell-b).                 \tag{11}
\]

Here is why the test cannot discard a genuine complex factor
product. The complement with its prescribed normalization is
rational by the vertex argument. The residual polynomial has
constant one, unique top in the all-positive grading, and top
coefficient one by the longest Weyl element acting as minus
the identity. Degree (11) follows from the two opposite
vertices. Its coefficients are integral at each indicated prime.
Indeed factor the integral normalized \(J\) over the rationals
by Gauss's lemma, clearing the residual polynomial to primitive
integer content. Its constant coefficient divides the coefficient
of \(J\) at a generic strictly dominant cost minimum in lowering
coordinates. With unique shortest paths and a unique farthest
node \(j\), this coefficient is \(a_j^2\) by the
[Newton calculation](WALL_DET_NEWTON.md) in the simple-root basis.
Such costs exist by avoiding finitely many equalities, and
\(0<a_j<p\) throughout the list. Thus primitive rescaling
is a unit locally at \(p\). The same argument gives a polynomial
quotient there. The residual coefficient at each extreme survives
every stated line, and the constant term permits removal of
all powers of the line parameter. The specialized determinant
is checked nonzero.

Factor over the finite field. Starting with the set \(\{0\}\),
for each irreducible factor of degree \(e\), **with repetition**,
adjoin the current set translated by \(e\). This is exactly the
set of possible divisor degrees. Each of the 31 vectors fails
(11) in at least one of the four tests, with the counts recorded
above. This is an exhaustive exclusion of the offending vectors,
without asserting irreducibility from a random specialization.
Run with assertions enabled from this directory.

~~~sh
sage -python tools/check_f4_mixed_finite.py
~~~

Consequently the width theorem of §1 holds. It does not by
itself make a statement about the number of ramifying points
over a general value. The independent geometric implication is
in [the leading-map argument](F4_MIXED_GEOMETRY.md).
