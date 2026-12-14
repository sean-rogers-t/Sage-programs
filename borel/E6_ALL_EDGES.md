# Two different transverse scales at a nonsimple E6 edge

This is a project deduction about the logarithmic determinant
\(J=\det D^2\chi_\lambda\). Work over the complex numbers with E6
in Bourbaki numbering. Use ordinary labels \(d_i\), shifted labels
\(P_i=d_i+1\), and simple coefficients \(a_i=(C^{-1}d)_i\).
The active set \(S\) consists of the positive ordinary labels.
Assume it is one of the 45 mixed nonsimple supports in the
[session record](E6_ALL_SESSION.md).

Let \(A\) be any factor of \(t^{-6\lambda}J\) over the Laurent
ring of the root lattice, translated to a polynomial with constant
term one in the lowering variables. This includes the product of
the factors left over after taking out the distinguished prime.
On the active edge \(i\), put \(x=t^{-\alpha_i}\) and
\[
 d=d_i,\quad n=d+1,\quad S_d=1+x+\cdots+x^d,\quad
 T=S_d-1,\quad \partial=x\,d/dx,\quad
 W=S_d\partial^2 S_d-(\partial S_d)^2.
\]

**Conclusion.** Every nonzero edge root of \(A\) is either
\(-1\) or a nonreal root of \(S_d\). No curvature root of \(W\)
and no nonreal root of the shorter string \(T\) occurs. For the
one-mass curvature argument below we use the angular restriction
from the [vertex proof](E6_ALL_VERTEX.md) for the complementary
product, which also bounds the individual factors.

## 1. The transverse directions

Put \(I=\{b\sim i:b\notin S\}\), \(J'=S-\{i\}\), and let \(R\)
be the remaining diagram after deleting \(i,I,J'\). There is at
least one member of \(J'\). In addition to \(x\), use centered
letters \(u_b\) for \(I\), \(y_j\) for \(J'\), and angular variables
on the components of \(R\). Centering a letter means replacing
its simple root by its orthogonal projection off \(R\). Use any
finite monomial cover needed for this substitution. Write \(P_b^*\)
and \(P_j^*\) for the characters on \(R\) of highest weight equal
to the sum of the fundamental weights at the attachments of that
letter. A missing attachment contributes one. The highest monomial
has no angular part and its orders in the letters are \(-a_l\).

Write \(f=t^{-\lambda}\chi_\lambda\). Its first transverse terms are
\[
 S_d+T\sum_{b\in I}u_bP_b^*
    +S_d\sum_{j\in J'} y_j L_j P_j^*,\qquad
 L_j=\begin{cases}1+x&j\sim i,\\1&\text{otherwise}.\end{cases}
 \tag{1}
\]
Indeed through a first active deficit the Weyl numerator receives
no reflection at that active node. Roots of grade one give the
corresponding module on the remaining diagram by the root strings.
At an inactive neighbor instead the first layer starts at \(x\)
and ends at \(x^d\), by the symmetric-power A2 string. Equivalently
the numerator reflection there removes the longer end terms.
These are also the [internal-ray first layers](WALL_DET_INTERNAL_EDGE.md)
on each relevant subdiagram.

The factors in the edge initial can be read by ordinary path
costs. Take cost zero on \(i\) and generic positive costs on
the others. The two weights on the edge contribute \(W\).
Each selected shortest transverse path contributes \(T\) if
it starts at \(i\), or \(S_d L_j\) if it starts at another
active \(j\). There are four selected paths, omitting the
farthest transverse position. This follows by the
[greedy proof](WALL_DET_NEWTON.md), expanding the determinant
on its transverse rows and summing over the difference of the
two edge indices. If a path starts at another node and reaches
an inactive neighbor of \(i\), it would be beaten there by
the path from \(i\). Thus there is no extra edge attachment
along such a path. This proves the initial candidate list.

Here is a detail needed when the variables of \(R\) are kept
nonzero. The restriction of \(A\) setting \(u=y=0\) separates
as its edge factor times an angular factor, after normalizing
monomials. In the initial with all transverse letters of degree
one, the determinant is proportional to
\[
             W\,h^t\operatorname{adj}(D^2 U_1)h ,
 \quad U_1=T\sum u_bP_b^*+S_d\sum y_jL_jP_j^*,
\]
where the derivatives are transverse and angular and \(h\) has
coordinates \(a_b,a_j,0\) in those directions. This follows
by the same two-edge expansion. In any fixed mass multidegree
the coefficient separates into factors in \(x\) and a Laurent
polynomial on \(R\). At least one coefficient is nonzero at the
angular identity since the positive mass Hessian is positive
definite there. The restriction divides every coefficient. Unique
factorization and specializing the original angular lowering
letters to zero prove the separation and nonvanishing of the
angular factor at the identity. In particular an edge root
persists at general angular coordinates.

## 2. Curvature

Let \(\xi\ne0\) be a root of \(W\). All the first layers are
units in the edge direction and this root is simple and off
the unit circle by [the curvature calculation](WALL_DET_END_RAYS.md).
Set \(a=a_i,\ c_0=\sum_{b\in I}a_b,\ b_0=2a-d-c_0\).
At the angular identity give all transverse letters degree one,
with independent directions. A factor containing this root would
continue it to first order by a **linear** function of the
directions. In the log Hessian of \(\log f\) plus the outer
square of the gradient of \(\log\chi_\lambda\), subtract the
log derivative of each first ratio times its mass row and column
from the edge row and column. The only nonlinear term in the
required motion, up to a nonzero scalar, is
\[
 \frac{\Delta^2}{\sum_l a_l^2/m_l},\qquad
 \Delta=\partial\log S_d-a+
        c_0\partial\log(T/S_d)+b_0\,x/(1+x),
 \tag{2}
\]
where \(m_l\) are the independent masses including their first
ratios and angular dimensions. Indeed the mass block after
scaling is diagonal, and angular first derivatives vanish.
This is the rank-one determinant calculation of
[§2 of the internal edge proof](WALL_DET_INTERNAL_EDGE.md).
With at least two masses the pole requires \(\Delta=0\).

With only one mass the cases are \(13,i=1\) and \(24,i=2\)
up to symmetry. Use the same shear at general angular coordinates,
as in [the end-ray proof, (5)](WALL_DET_END_RAYS.md). The reciprocal
in (2) now uses, up to constants and the mass variable,
\(P-G^t H^{-1}G\) with \(P=P_j^*,G=DP,H=D^2P\). Single out a
vector letter \(z\) of A4 in the exterior square, or of one A2
in the tensor of two defining modules. Up to constants
\(P=z^{-2/5}(6+4z)\) or \(z^{-1/3}(2+z)\), using a dual
cocharacter if needed. The parallel second derivative vanishes
at \(-2/3\) or \(-1/2\) while the first does not. By symmetry
only that direction contributes to the contraction on this
line. The angular restriction of \(A\) is a unit there, since
the possible angular factors for 24 are defining characters and
there is none for 13. Thus again the pole requires \(\Delta=0\).

Put \(v=S_d(\xi)/n\). The geometric-string identities of
[the effective calculation, §3](WALL_EFFECTIVE.md) give
\[
  (a-n)(v+v^{-1})+2a-(n+1)c_0+n^2+1=0.
\]
Here \(a>n\) for \(d\ge2\), using \(C^{-1}_{ii}\ge4/3\)
and another active column contributing at least \(2/3\).
When \(d=1\) there is no curvature root. Thus \(v+1/v\)
is rational. The real-root and Chebyshev argument there leaves
only \(n=3,5\), and requires \(3a-2c_0=d-1\).
If \(b_0=0\), then \(3a-2c_0=2d-a<d-1\).
Otherwise at an active neighbor \(k\) its Cartan equation
gives \(2b_0\ge2a_k>a\), so \(3a-2c_0=2d-a+2b_0>2d\). This excludes all curvature roots.

## 3. A free perturbation of the lower string pencil

At a nonreal root \(\zeta^d=1\) the shorter string vanishes
simply while \(S_d=1\) and \(1+\zeta\ne0\). If \(I\) is empty
there is nothing to prove. Use the two different scales
\[
 u_b=\epsilon p_b,\qquad y_j=\epsilon^2 q_j,\qquad
 x=\zeta\exp(\epsilon z\zeta/\partial T(\zeta)).
\]
Put
\[
 U=\sum p_bP_b^*,\qquad V=\sum p_b^2 Q_b,\qquad
 Q_b=\chi_{2\nu_b},
\]
where \(\nu_b\) is the highest weight of \(P_b^*\).
The pure second layer at \(\zeta\) in the \(p_b\)'s is
\(-\zeta V\), including zero mixed coefficients. This is
[the second-layer identity (2)](WALL_DET_INTERNAL_EDGE.md),
applied on the diagram containing \(i\) and its inactive
arms only. It applies on a shortened arm by retaining just
the indicated variables. The checker independently
compares the whole identity after multiplication by the Weyl
denominator. Through grade two in \(I\) the deficit of
\(d\omega_i\) from any retained Weyl term can only contribute
at \(i\), since \(d\ge3\) and propagation to another node
requires passing a neighbor. Thus it evaluates to one at
\(\zeta\). Tracking the two deficits of \(\rho\) and of
\(\omega_i\) separately, pruning at \(d=3\) and canceling
the common \(R\)-denominator verifies every larger \(d\) too.

The initial determinant equation up to a nonzero scalar is
\[
 \det_{\ker h}\left[
   zD^2U-D^2V+c\,DU(DU)^t+
              \sum_j Q_j' D^2(q_jP_j^*)\right]=0,
 \qquad c=\frac{d}{d+2},\quad Q_j'=L_j(\zeta)/\zeta .
 \tag{3}
\]
Log derivatives include the mass variables. Indeed the edge and
one direction pairing to one with \(h\) give a unit pivot by
\(W(\zeta)\ne0\). The restricted angular and mass block starts
in degree two. The mixed edge column in degree one gives the
rank-one correction since
\((\partial T)^2/(\partial^2\log S_d)=-c\zeta\).
The other mass and angular entries from the active neighbors
start in degree two and give exactly the last term.
This also follows by adding that term to (4) of the cited proof.

If \(A\) had the edge root, (3) would have a root **independent
of the variables \(q_j\)**. To see this let \(D_0\) be the number
of \(p_b\)'s plus the total rank of the angular components
incident with them. Before moving \(x\), the initial transverse
orders on \(\ker h\) are one on these \(D_0\) directions and
two on the rest. The first set can be used freely because
there is another active mass with nonzero height. The leading
determinant therefore vanishes to order exactly \(D_0\) in
\(T\), by positivity of the two Hessians on their respective
spaces after absorbing the nonzero scalar coefficients into
the masses. Moving \(x\) raises the determinant order by
exactly \(D_0\), since (3) has degree \(D_0\) by that same
argument. By additivity of orders equality must hold for each
factor. In particular the initial of \(A\) has degree equal
to its positive edge multiplicity in \(z\). In its Taylor
expansion a \(q_j\) costs two, so its coefficients could a priori
involve these variables. However all roots of (3) grow at most
linearly in a common scaling of the \(q_j\)'s, and for a
nonzero eigenvalue slope grow exactly linearly. The monic
initial of \(A\) has coefficient of \(z^{m-l}\) of degree at
most \(\lfloor l/2\rfloor\) in that scaling, hence all its
roots grow at most as the square root.

More explicitly choose positive real \(p_b\), positive real
angular letters and absorb \(Q_j'\) into independent positive
masses. Write \(E\) for the space of the \(D_0\) directions
just specified. On \(\ker h\) project onto \(E\) and eliminate
the kernel of this projection by the last, positive semidefinite
form in (3), which is positive definite on that kernel.
The resulting pencil on \(E\) is
\[
          zD^2 U-D^2V+c\,DU(DU)^t+\tau B
\]
when all the active masses are scaled by \(\tau>0\).
Here \(D^2U>0\) and \(B\ge0\). Its zero space consists of
vectors orthogonal to the \(p\)-heights and vanishing on
every angular component also touched by a \(q\). Indeed the
last form in (3) is a sum of positive outer products, spanning
all the \(q\)-directions and their incident angular spaces.
The eigenvalues for large \(\tau\) either have nonzero linear
slope or stay bounded, by the real symmetric min-max theorem
after congruence. Therefore all roots of the putative monic
factor stay bounded. Its coefficients are polynomial in
\(\tau\) so are constant. A constant eigenvalue requires an
eigenvector in \(\ker B\). For example, differentiate along
an interval of constant rank with a differentiable kernel
vector and contract with that vector. This forces its
\(B\)-norm to vanish. All these arguments can be made at
every positive general angular point, since the initial
leading coefficient of \(A\) stays nonzero there.

## 4. No such eigenvector

Fix the shared angular components at identity. The common-kernel
condition is closed by projectivity, so it persists if it held
generically. Keep the private components, those touched by
a \(p\) but by no \(q\), free. Each such component occurs on
just one arm and is a defining module of size two or three,
up to duality. This assertion refers to the angular components
after deletion of the neighbors in \(I\). The tree prevents a
component from belonging to two \(p\)'s.

First take all angular points at identity. Put
\[
 m_j=p_j P_j^*(1),\qquad k_j=4Q_j(1)/P_j^*(1)^2
\]
using indices \(j\in I\) in this subsection. The mass pencil is
\[
             M(z)=\operatorname{diag}(m_j(z-k_j m_j))+c mm^t .
\]
For a private component of size \(N\) on arm \(s\) the angular
root is \(r m_s\), where
\[
        r=k_s\frac{N+2}{2(N+1)}.
\]
This follows from \(h_2(P)=(P^2+P(t^2))/2\) for a defining
character. The two estimates used here are
\[
 \sum_j1/k_j<1,\qquad 1/r+\sum_{j\ne s}1/k_j\le1.
 \tag{4}
\]
They are checked by the small diagram calculation below.
There is no coincidence of two private scalars for general
masses, since two private components at the same arm have
different sizes.

After stripping the masses the center determinant is irreducible
over the mass function field. Indeed in the independent
coordinates \(z,t_j=z-k_jm_j\) it is
\[
 (1-c\sum1/k_j)\prod t_j+cz\sum_j k_j^{-1}\prod_{l\ne j}t_l,
\]
primitive linear in \(z\). For just one mass use its linear
root directly. Consequently every center eigenvector pairs
nontrivially with the mass heights for generic masses. Otherwise
simplicity and conjugacy give the opposite assertion on a full
basis. For at least two masses the private roots are distinct
from the mass roots by irreducibility. With just one mass
coincidences can occur and require a separate argument.

Perturb the private component on arm \(s\) by trace-zero log
letters \(\delta\). On its contrast space the first variation
of the pencil at \(z=r m_s\) is a nonzero multiple of the
compressed diagonal of \(\delta\) when \(N=3\), since the third
and second log moments of \(h_2\) relative to the defining one
are \(N+4\) and \(N+2\). For \(N=2\) the space is a line.
At general \(\delta\) the eigenvectors \(v\) of the variation
are simple and \(\delta^tv\ne0\). Otherwise \(v\) would be a
coordinate eigenvector of the uncompressed diagonal in the
sum-zero space. Thus each branch couples to the mass block.
The shared angles at identity decouple exactly throughout, so
one can delete them in this argument.

Here is the height test for that coupling. Normalize \(m_s=1\).
With just one mass the height condition sets its coordinate
identically to zero. First diagonalize the angular pencil alone.
In the omitted mass equation the derivative for a private
eigenbranch is \((c-r)\delta^tv/N\), nonzero by (4).
This excludes even coincidence with the center root at identity.
Henceforth take at least two masses.
After dividing by the nonzero common scalar
\(\delta^t v/N\), the first mass correction \(w\) satisfies
\[
              M(r) w=r e_s-cm .
\]
Indeed the mixed variation of the two Hessians contributes
\(r-2r=-r\) in row \(s\), and the rank-one term contributes
\(cm\). If the heights \(h_j=a_j\) annihilated \(w\)
identically, direct solution of these equations would give
\[
  h_s r\left(1+c\sum_j\frac{m_j}{r-k_jm_j}\right)
   = c(2r-k_s)\sum_j\frac{h_j}{r-k_jm_j}.
\]
Let all other masses tend to infinity. Since \(r\ne k_s\)
this forces \(1/c=1/r+\sum_{j\ne s}1/k_j\), impossible by
(4). For generic masses every private eigenbranch therefore
leaves the height kernel under perturbation. This contradicts
the necessary common eigenvector and proves the shorter-string
exclusion.

## Reproduction

The [edge checker](tools/check_e6_all_edges.py) verifies diagram
inputs and arithmetic. The two-scale argument, the use of an
independent positive perturbation, and the eigenvector exclusion
are deductions, not consequences of a numerical sample.

~~~sh
python tools/check_e6_all_edges.py
~~~
