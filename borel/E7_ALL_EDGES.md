# Curvature and shorter-string exclusion in E7

## Precise input and conclusion

On the root torus of complex E7 use lowering letters
\(x_i=t^{-\alpha_i}\), Bourbaki edges \(13,34,45,56,67,24\).
Write \(d_i\) for the Dynkin labels of a nonzero irreducible
highest weight \(\lambda\), \(a=C^{-1}d\) for its simple
coefficients and \(S=\{i:d_i>0\}\). The determinant
\(J=t^{-7\lambda}\det D^2\chi_\lambda\) uses logarithmic
derivatives in any constant frame. Work with any mixed support
of the [session record](E7_ALL_SESSION.md). Let \(A\) be a
polynomial of constant term one dividing \(J\) in the root
Laurent ring. In the three one-mass cases below assume the
indicated angular restriction. It is needed only for curvature.

For every \(i\in S\), put \(x=x_i,\ d=d_i,\ n=d+1\),
\(S_d=1+\cdots+x^d,\ T=S_d-1,\ \partial=x\,d/dx\) and
\(W=S_d\partial^2S_d-(\partial S_d)^2\).
**Every edge zero of \(A\) is \(-1\) or a nonreal zero of
\(S_d\).** This is a project deduction. It does not by itself
eliminate the nonreal \(S_d\) zeros.

Use the [E6 edge proof](E6_ALL_EDGES.md), §§1–4, with the
[review](E6_ALL_EDGES_REVIEW.md), §§1–4. We give the dimensional
changes, verify every diagram hypothesis, and supply the extra
argument required when the private-angle estimate in E6 fails.

## 1. Edge and transverse coordinates

Keep \(x\), use masses \(u_b\) for \(I=\{b\sim i:b\notin S\}\)
and \(y_j\) for \(J'=S-\{i\}\), and center these letters off
the remaining inactive subsystem \(R\) as in the E6 proof.
Write \(P_l\) for the product of angular characters of the
fundamental attachment weights, one on each component of \(R\)
incident with \(l\). Write \(Q_l\) for the product with twice
each highest weight. These are characters on a monomial cover.
The normalized character \(t^{-\lambda}\chi_\lambda\) starts
\[
 S_d+T\sum_bu_bP_b+S_d\sum_j y_j L_jP_j,\qquad
 L_j=\begin{cases}1+x&j\sim i,\\1&j\not\sim i.\end{cases}
\]
These are the first missing-node and active coefficients of
the [face calculation](E6_ALL_SIEVE.md), §1, before extracting
angular monomials. Equivalently use the Weyl denominator on
the angular components and the active edge string. The
[shortest-path lemma](WALL_DET_NEWTON.md) now uses two edge
weights and five transverse positions, dropping the farthest.
It gives edge candidates from \(W,T,S_d\) and the \(L_j\).
There is no \(T\) candidate if \(I\) is empty.

At equal mass costs the first determinant is \(W\) times the
bordered Hessian of the displayed mass-linear term, with border
\(h=(a_b,a_j,0_R)\). Each mass multidegree separates in edge
and angular variables and some coefficient is nonzero at the
angular identity by positive definiteness at positive masses.
Thus the mass-zero restriction of \(A\) separates as its edge
times its angular restriction, up to monomials. Indeed it divides
each coefficient, and nonzero factors of a separated product
remain separated by unique factorization. Specialize the original
angular lowering letters to zero to identify the edge. This
justifies using the same root at general angles and at identity.

## 2. Curvature

At a nonzero root of \(W\) set \(a=a_i,\ b_0=\sum_{j\sim i,j\in J'}a_j\)
and \(c_0=2a-d-b_0\). The root is simple, off the unit circle,
and the first ratios \(T/S_d,L_j\) are units there by
[the string calculation](WALL_DET_END_RAYS.md). The first-order
motion of a root selected by \(A\) must be linear in the
transverse masses by the implicit function theorem. At the
angular identity the rank-one calculation of [E6 §2](E6_ALL_EDGES.md)
gives a linear expression plus a nonzero multiple of
\[
 \frac{\Delta^2}{\sum_l a_l^2/m_l},
 \qquad
 \Delta=\partial\log S_d-a+c_0\partial\log(T/S_d)
                              +b_0 x/(1+x),
\]
where \(m_l\) absorb the first ratios and dimensions.
The calculation subtracts the log derivatives of the ratios
times their mass rows and columns from the edge row and column.
Only the diagonal mass form and the outer product of the
height column are needed for the denominator. With at least
two masses its reciprocal is not a linear polynomial and
therefore \(\Delta=0\).

With just one mass the same numerator is required to vanish
by varying the angular point. In place of the reciprocal above
use the factor \(P-(DP)^t(D^2P)^{-1}DP\) of
[the one-mass calculation](WALL_DET_END_RAYS.md), with \(P\)
the mass character. The following are all cases. The angular
restriction of \(A\) is assumed to divide the indicated product
up to a monomial. The last column gives frequencies with
multiplicities on one line in the logarithms, dropping unused
constant factors.

| \(S,i\) | Angular module | Allowed product | Frequencies |
|---|---|---|---|
| \(13,1\) | \(\wedge^2\mathbb C^6\) or dual | 1 | \(-2:10,\ 4:5\) |
| \(24,2\) | \(\mathbb C^3\otimes\mathbb C^4\) up to duals | \(P_{31}^2 P_{567}\) | \(-1:2,\ 2:1\) |
| \(67,7\) | D5 half-spin | 1 | \(-3:5,\ 1:10,\ 5:1\) |

Here \(P_{b_1\cdots b_l}=1+x_{b_1}+\cdots+x_{b_1}\cdots x_{b_l}\).
Take the first vector cocharacter \((m-1,-1,\ldots,-1)\)
on the indicated A factor or the direction \((2,2,2,2,2)\)
on the spin torus, reversing orientation if necessary.
The fixed space of the permutations of equal letters and the
unused factor Weyl groups is just the radial line. Thus the
contraction is the square of the radial first derivative
divided by the second derivative there, as a rational function
by continuation from identity. The second derivative has a
nonzero zero where the first derivative and \(P\) are units
by the displayed frequencies. The allowed angular factors are
units there too. This is a forbidden pole of the root motion
unless \(\Delta=0\).

At this root put \(v=S_d/n\). Substitution gives
\[
 (a-n)(v+1/v)+2a-(n+1)c_0+n^2+1=0 .
\]
Here \(a>n\) for \(d\ge2\) since the least diagonal of \(C^{-1}\)
is \(3/2\), its least entry is one and another active node exists.
There is no curvature candidate for \(d=1\). Thus \(v+1/v\)
is rational. The [real and Chebyshev test](WALL_EFFECTIVE.md),
§3, gives only \(n=3,5\) and then \(3a-2c_0=d-1\).
But \(3a-2c_0=2d-a+2b_0\). This is smaller if \(b_0=0\),
and exceeds \(2d\) otherwise by the Cartan equation at any
active neighbor. This excludes curvature.

## 3. The shorter string

Suppose \(\zeta^d=1,\ \zeta\ne\pm1\). Set
\[
 u_b=\epsilon p_b,\quad y_j=\epsilon^2 q_j,\quad
 x=\zeta\exp(\epsilon z\zeta/\partial T(\zeta)),\qquad
 U=\sum p_bP_b,\quad V=\sum p_b^2 Q_b,\quad c=d/(d+2).
\]
The pure second layer at the edge point is \(-\zeta V\),
with zero mixed coefficients. The [checker](tools/check_e7_all_edges.py)
compares the truncated Weyl numerator with the denominator
times \(1-x V\) on every retained diagram, where \(x^d=1\).
At these grades the active label contributes a multiple of
\(d\) at \(i\) only. Indeed propagation across an inactive
neighbor needs transverse degree at least \(d\ge3\).
The code tracks this contribution separately using nonnegative
deficits in a reduced expression, truncating at the smallest
\(d=3\). All second-layer character comparisons are integer
identities before evaluating the angular variables.

The [two-scale substitution](E6_ALL_EDGES_REVIEW.md), §3,
on the five-dimensional height kernel gives the equation
\[
 \det_{\ker h}\left(zD^2U-D^2V+c\,DU(DU)^t+
                 \sum_j q_j L_j(\zeta)D^2(y_j P_j)|_{y_j=1}/\zeta
                \right)=0 .
\]
Log derivatives include masses. In particular the correction
comes from the edge pivot via
\(-(\partial T)^2/(\zeta\partial^2\log S_d)=c\).
If \(e\) counts the \(p_b\) and their incident angular ranks,
then before motion the determinant order is \(10-e\),
its initial edge coefficient has order \(e\) at \(\zeta\),
and after motion the order is ten with degree \(e\) in \(z\).
For these ranks use the positive moment forms of the two sets
of masses successively on the \(p\)-directions and on the
kernel of projection onto them. There is another active mass
of nonzero height. Equality of the order increase with the
upper bound passes to every factor by additivity.

An edge root of \(A\) would select a monic positive-degree
factor of this pencil. Its coefficient dropping \(l\) degrees
has degree at most \(\lfloor l/2\rfloor\) in the \(q\)'s by
the costs of the Taylor expansion. Absorb \(L_j(\zeta)/\zeta\)
and scale the positive resulting \(q\)'s by \(\tau\). Eliminate
the kernel of projection onto the \(p\)-directions, leaving
\(zD^2U-D^2V+c\,DU(DU)^t+\tau B\), where \(D^2U>0,\ B\ge0\).
The kernel of \(B\) is given by the \(p\)-height equation and
zero coordinates on all angles incident to a \(q\), by minimizing
the positive sum of squares in the eliminated variables.
The ordered real roots are bounded or grow linearly in \(\tau\),
by congruence and the min-max principle. The selected roots
are \(O(\sqrt\tau)\) so their polynomial coefficients are bounded
and constant. A constant root gives an eigenvector in \(\ker B\)
by taking \(\tau=\mathrm i\) and contracting against the conjugate
transpose. This necessary condition is closed under specialization
near positive angular identity by projectivity and invertibility
of \(D^2U\).

## 4. Height test including the three exceptional inequalities

Set shared angles to identity. At full angular identity put
\(m_b=p_bP_b(1),\ k_b=4Q_b(1)/P_b(1)^2\).
The center pencil is
\[
 M(z)=\mathrm{diag}\big(m_b(z-k_bm_b)\big)+c\,mm^t.
\]
The checker proves \(\sum1/k_b<1\). The polynomial after
stripping masses is irreducible over the mass function field,
by using \(z,t_b=z-k_bm_b\) as independent coordinates. It is
\((1-c\sum 1/k_b)\prod t_b+cz\sum k_b^{-1}\prod_{l\ne b}t_l\),
primitive linear in \(z\) in those coordinates, and monic in \(z\)
in the original ones. Thus all center eigenvectors couple to the
height, since otherwise conjugacy gives vanishing on a basis.

A private angular component is attached to a single \(p_s\) and
to no \(q\). All are defining A modules in size \(N\) up to
duality except \(67,i=6\) with exterior square in size five.
No two private components at one arm have the same size.
Their angular roots are \(r m_s\) with
\[
                 r=k_s\frac{N+2}{2(N+1)}.
\]
Indeed the ratios of normalized second moments at twice the
highest weight versus the fundamental are \(2(N+2)/(N+1)\),
also for that exterior square by subtracting \(\wedge^4\)
from its symmetric square. The cubic-to-quadratic ratios of
the two characters differ for \(N>2\) by the symmetric-square
moment calculation in [E6 §4](E6_ALL_EDGES_REVIEW.md) and
the exterior-square check. Thus along generic trace-zero log
perturbations \(\delta\) the first variation splits the angular
eigenspace by the compressed diagonal of \(\delta\). Every
limiting eigenvector \(v\) has \(\delta^tv\ne0\), since otherwise
it would be a coordinate eigenvector with sum zero. For \(N=2\)
this follows directly. Shared angular coordinates can be deleted
since they decouple at their identity.

Normalize \(m_s=1\). With only one mass the height condition
forces its component to vanish before diagonalization, even in
case of coincidence. The missing mass equation then has derivative
\((c-r)\delta^tv\) up to the positive normalized second moment.
It is nonzero since \(r\ge1>c\) in all these cases.
With several masses no generic coincidence is possible by
irreducibility. Divide the first mass correction by the nonzero
coupling just used, with scalar chosen so the equation is
\(M(r)w=r e_s-cm\). The two mixed moment terms are \(r-2r\)
in row \(s\) since the powers are one and two. For \(h_b=a_b\)
the vanishing of \(h^tw\) requires
\[
 h_s r\left(1+c\sum_b\frac{m_b}{r-k_bm_b}\right)
   =c(2r-k_s)\sum_b\frac{h_b}{r-k_bm_b}.
\]
Taking all other masses to infinity and comparing each simple pole
separately yields **both** conditions
\[
 \frac1c=\frac1r+\sum_{b\ne s}\frac1{k_b},\qquad
 \frac{h_b}{h_s}=\frac{r^2}{k_b(2r-k_s)}\quad(b\ne s).
\]
The first right side is at most one except in three cases.
There the second equation fails as follows, by multiplying the
indicated rows of \(C^{-1}\) by the positive labels on the support.

| \(S,i,s\) | Forced \(d_i\) | \(b\) | Forced ratio | Actual upper bound |
|---|---:|---:|---:|---:|
| \(14,4,5\) | 20 | 2 | \(25/24\) | \(2/3\) |
| \(47,4,3\) | 24 | 2 | 1 | \(3/4\) |
| \(57,5,4\) | 40 | 6 | \(25/32\) | \(2/3\) |

This repairs the numerical implication that would fail if one
copied only the first inequality from E6. Thus the shorter string
contributes no nonreal root in E7.

## Reproduction

Run the [exact checker](tools/check_e7_all_edges.py) with
`python -B tools/check_e7_all_edges.py`. It covers 96 distinct
retained shorter-string diagrams and 78 occurrences of private
components, as well as the scalar checks. The determinant and
specialization implications above are arguments over characteristic
zero. The finite checks concern their explicit inputs.
