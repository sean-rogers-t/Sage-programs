# E8 curvature and shorter strings, with the spin correction

**Lemma.** For a [mixed support](E8_ALL_SESSION.md), let \(A\) be a
polynomial with constant term one in the lowering letters dividing
\(t^{-8\lambda}\det D^2\chi_\lambda\) in the root Laurent ring.
At the three one-mass edges below suppose its restriction on
setting all active letters to zero divides the indicated product.
Then the only possible zeros of its restriction to the \(i\)-edge
are \(-1\) and the nonreal roots of \(S_d=1+\cdots+x^d\),
\(x=x_i,\ d=d_i\). No bound on the positive labels is imposed.

This is a project deduction. Here we state the changes to the
[E7 proof](E7_ALL_EDGES.md) and its
[rank-independent calculation](E7_ALL_EDGES_REVIEW.md).
The input from the vertex calculation concerns only the allowed
angular denominators. In particular no conclusion about the
irreducibility of the full determinant is needed.

## 1. Curvature

Let \(I\) be the inactive neighbors of \(i\). Use the masses
\(u_b\) at \(I\), \(y_j\) at \(S-\{i\}\), and center off the
remaining angular diagram. With the notation of E7 §1 the
mass-linear part is
\[
 (S_d-1)\sum_b u_bP_b+S_d\sum_j y_j L_j P_j,
 \qquad L_j=1+x\ (j\sim i),\quad 1\text{ otherwise}.
\]
Here \(P\) denotes an attachment character. This follows from
the edge strings and the Weyl numerator. The shortest path and
separation argument there applies with six transverse positions
after the edge and height pivots. It leaves the displayed factors
and \(W=S_d\partial^2 S_d-(\partial S_d)^2\) with
\(\partial=x\,d/dx\). A nonzero curvature root is simple and
off the unit circle. Put \(a=C^{-1}d_{\rm labels}\),
\(c_0=\sum_{b\in I}a_b,\ b_0=2a_i-d-c_0,\ n=d+1\).
The motion calculation of E7 §2 forces
\[
 \Delta=\partial\log S_d-a_i+c_0\partial\log((S_d-1)/S_d)
                   + b_0 x/(1+x)=0 .
\]
Indeed with at least two masses a nonzero square of this number
would appear over \(\sum a_l^2/m_l\) in a linear first
displacement, with independent mass letters \(m_l\).
With one mass the angular contraction instead has a pole at a
zero of the radial second derivative with nonzero first derivative
and permitted denominators nonzero. For \(T_j\) a defining sum of
size \(j\), the complete data are

| \(S,i\) | Character at the mass | Allowed product | Frequency and multiplicity |
|---|---|---|---|
| \(13,1\) | \(\wedge^2\mathbb C^7\) | 1 | \((-2,15),(5,6)\) |
| \(24,2\) | \(T_3 T_5\) | \(T_3^3 T_5\) | \((-1,2),(2,1)\) on the first factor |
| \(78,8\) | E6 minuscule at 6 | 1 | \((-2,10),(1,16),(4,1)\) |

The lines are the endpoint fundamental coweight multiplied by
the vector size on a chain, or \(3\omega_6^\vee\) in E6,
allowing orientation reversal. In each case the fixed space
of the stabilizer of the cocharacter is the radial line, so the
rational contraction can be computed there by continuation from
identity even if another eigenvalue also vanishes. Both checks
below verify the required coprimeness.

Writing \(v=S_d/n\), the necessary equation becomes
\[
 (a_i-n)(v+1/v)+2a_i-(n+1)c_0+n^2+1=0.
\]
Here \(a_i>n\) since the smallest entry of \(C^{-1}\) is two
and another label is positive. The [real-root argument](E7_ALL_EDGES_REVIEW.md),
§3, gives \(n=3,5\) and \(3a_i-2c_0=d-1\). But the left
side is \(2d-a_i+2b_0\), strictly smaller for \(b_0=0\) and
greater than \(2d\) otherwise by the Cartan equation at an
active neighbor. This eliminates curvature.

## 2. The shorter-string pencil

Take \(\zeta^d=1,\ \zeta\ne\pm1\). Only \(I\ne\varnothing\)
needs consideration. Use \(u_b=\epsilon p_b,\ y_j=\epsilon^2q_j\),
and move \(x\) to
\(\zeta\exp(\epsilon z\zeta/\partial S_d(\zeta))\).
Let \(Q_b\) be the character of twice the attachment weight,
\(U=\sum p_bP_b,\ V=\sum p_b^2Q_b,\ c=d/(d+2)\).
The identity in [E7 review §1](E7_ALL_EDGES_REVIEW.md)
applies in every simply laced rank. The pure layer of order two
at \(\zeta\) is \(-\zeta V\). After the two pivots the leading
pencil on the height kernel is
\[
 zD^2U-D^2V+c\,DU(DU)^t+
     \sum_j (L_j(\zeta)/\zeta)D^2(q_jP_j).
\]
The \(c\) term comes from
\(-(\partial S_d)^2/(\zeta\partial^2\log S_d)\).
If the \(p\)'s and incident angles have dimension \(e\), projection
onto them is onto because another active mass is present. The
original order is \(12-e\), with coefficient vanishing exactly
to order \(e\) at \(\zeta\), and the moved order is twelve
with degree \(e\) in \(z\). This follows by positive definiteness
first on the projection and then on its kernel, absorbing the
nonzero multipliers of the \(q\)'s. These orders force the
maximal order increase separately on each factor.

An edge zero of \(A\) thus selects a monic factor with coefficients
of degree at most \(\lfloor l/2\rfloor\) in the \(q\)'s at drop
\(l\). Scale the adjusted positive \(q\)'s by \(\tau\). The Schur
complement of the projection kernel adds \(\tau B,\ B\ge0\).
By min-max, eigenvalues are bounded or grow linearly, so the
selected \(O(\sqrt\tau)\) roots are bounded and their polynomial
coefficients constant. At \(\tau=\mathrm i\) the imaginary part
of the Hermitian contraction forces an eigenvector in \(\ker B\).
It must have zero \(p\)-height and no angular coordinates shared
with any \(q\). This necessary condition specializes to shared
angles at identity by projectivity. We show that it fails.

## 3. Testing the private components

Put \(k_b=4Q_b(1)/P_b(1)^2,\ m_b=p_b P_b(1)\).
At identity the mass matrix is
\(\mathrm{diag}(m_b(z-k_bm_b))+c\,mm^t\).
In every case \(\sum1/k_b<1\), so the mass determinant is
irreducible over the mass field by the change \(t_b=z-k_bm_b\)
of [E7 §4](E7_ALL_EDGES.md). Its eigenvectors generically all
couple to the height. The private angular components on any
one mass have distinct sizes. Except for D5 they are defining
chains of size \(N\) or the exterior square in size five.
Their eigenvalue at \(m_s=1\) is \(r=k_s(N+2)/(2(N+1))\).
As in E7, the compressed diagonal variation splits the private
block with every eigenvector coupling to a general log variation.
Both the moments and the height identities have been rechecked.

**The D5 case.** Here \(S=78,\ i=7,\ s=6\). This is a single
\(p\)-mass and its only private angular block is half-spin.
Set \(m_s=1\). In doubled spin coordinates let \(a,b,e\)
denote the sums of \(w_1^2,w_1^4,w_1^2w_2^2\) over weights with
multiplicity. They are \((16,16,16)\) for \(P\) and
\((280,1120,640)\) for \(Q\). One obtains these either by
Demazure operators or by removing the vector module from the
symmetric square of the 16 sign vectors of fixed parity. The
highest summand has dimension 126 and the remaining ten weights
are the vector orbit. Thus \(r=280/256=35/32>c\).
The cubic moments vanish. For log variation \(\epsilon u\)
the first splitting, at order two, is a scalar matrix plus
a multiple of \(uu^t\) and a **nonzero** multiple of
\(\mathrm{diag}(u_j^2)\). Indeed the diagonal anisotropy
before the common nonzero factor is \(b-3e+2a=-240\) for
\(Q\) after subtraction of the matching \(P\) moment, as in
[the spin computation](E7_ALL_BRANCH_SPIN.md), §2. The
additional \(c\)-term contributes just to \(uu^t\).
For distinct nonzero \(u_j^2\), an eigenvector perpendicular
to \(u\) would be a coordinate eigenvector, impossible.
For an eigenvector with zero mass component the unused mass
row to first order is a nonzero multiple of
\((c-r)u^tv\). This excludes it, even in the event of a
coincidence with a mass eigenvalue.

For the other single-mass cases \(r\ge1>c\) also. In the
multiple-mass cases use the two necessary comparisons of E7 §4,
obtained respectively at infinity and at individual simple poles
in the other masses:
\[
 \frac1c=\frac1r+\sum_{b\ne s}\frac1{k_b},\qquad
 \frac{a_b}{a_s}=\frac{r^2}{k_b(2r-k_s)} \quad (b\ne s).
\]
The first right side exceeds one only twelve times, counted
with the choice of private component. The second check computes
the required ratio and the upper bound
\(\max_{j\in S}(C^{-1})_{bj}/(C^{-1})_{sj}\)
for a contradicting \(b\) in every such case. For instance
at \(58, i=5,s=4,b=6\) the two required ratios are
\(25/24,8/9\), both greater than \(2/3\).
This rules out the shorter string for every label.

## 4. Two calculations

~~~sh
python -B tools/check_e8_all_edges.py
python -B tools/check_e8_all_edges_review.py
~~~

The [first](tools/check_e8_all_edges.py) uses truncated Weyl
alternants and Weyl dimensions. The [second](tools/check_e8_all_edges_review.py)
uses a reflection orbit of roots, a count of level-one roots
to recognize mixed supports, PBW symmetric squares, and Demazure
operators. The PBW coefficient comparison is that of
[E7 review §2](E7_ALL_EDGES_REVIEW.md). They agree on 225 supports,
903 marked positions, 143 distinct retained diagrams for the
shorter string and 170 private occurrences. The tests concern
finite data for arbitrary-label deductions, not a truncation of
the classification.
