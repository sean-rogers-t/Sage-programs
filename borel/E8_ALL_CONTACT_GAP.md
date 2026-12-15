# Isolated top faces would force two-power curves in E8

## Statement

Use the [mixed contact theorem](E8_ALL_CONTACT.md), with
the positive marked chart and all 225 mixed supports. Let
\(p\) be the order vector of a proposed second actual
critical inverse over the selected moving fold, \(H\) the
selected height, and \(h=H+\delta\) its competing height,
\(\delta\ge0\). Sections 1–5 use the additional hypothesis

\[
  \text{every weight strictly below the exposed face has
        height at most } H-1 .                                \tag{1}
\]

These are project deductions for the
[Springer–Cayley character formula](https://arxiv.org/abs/1701.01538).

* At equal height the competitor is impossible. This
  includes every integral equal-height cost vector.
* At higher height the leading face must have a singular
  zero in a single contributing active Levi component,
  with the entire transformed target direction in its root
  span. Its first arrival must meet that component from every
  positive-cost node. Further constraints are in §§1 and 3.
* A general point of the **selected leading** critical
  hypersurface \(K_0\), in its unprojected first-gradient
  coordinates \(W=DU\), must lie on a two-dimensional
  linear space in \(\overline{W(K_0)}\). The direction
  transverse to scaling has exactly the radial powers of §2.
* The plane in the preceding conclusion is impossible for
  **all 225 mixed supports**. Thus (1) excludes every other
  actual critical inverse on this branch. Section 4 gives
  the independent plane obstruction, with a second route
  in §5 for 110 mixed supports.

Section 6 removes the gap hypothesis and proves the
**strict arrival bound**. Every node of the competitor
must be reached from an active node by an inclusive
simple path of cost strictly less than \(1+\delta\).
Thus any remaining competitor must expose a positive-dimensional
face, have intervening layers, and satisfy both this strict
bound and the [exposed-face restrictions](E8_ALL_CONTACT.md).
These are necessary conditions. General uniqueness of
the actual folded inverse remains open.

## 1. Comparing the isolated top face

Write the scaled target and its common normal as
\[
   \epsilon^H F=\lambda+\epsilon y+O(\epsilon^2),\qquad
   v_\epsilon=v+\epsilon v_1+O(\epsilon^2),
   \quad \lambda(v)=0,\quad \lambda(v_1)=H-1,\quad y(v)=-H ,
\]
so \(y=-W\bmod\lambda\). The signs in this note correspond to
\(F=D\chi_\lambda\) in the original torus variables.
In (1), let \(\psi\) be the sum at height \(h\), including
its monomial, and \(\phi\) the sum at height \(H-1\).
Write the competing point as \(\epsilon^{-p} u_\epsilon\),
\(u_\epsilon=u\exp L\), \(L=o(1)\). Put
\[
        A=D\phi(u),\qquad R=y-A .
\]
The equations are
\[
 \begin{split}
     D\psi(u_\epsilon)&=\epsilon^\delta
                                (\lambda+\epsilon R+o(\epsilon)),\\
     D^2\psi(u_\epsilon)\,v_\epsilon&=O(\epsilon^{\delta+1}).
 \end{split}                                                       \tag{2}
\]
Use a dot for differentiation by \(\epsilon\partial_\epsilon\).
Apply it to the first equation and pair with \(v_\epsilon\)
after differentiating. The left side is
\(O(\epsilon^{\delta+1})\dot L=o(\epsilon^{\delta+1})\).
Thus, putting \(a=h/(1+\delta)\),
\[
        \delta (H-1)+(1+\delta)R(v)=0,\qquad
        A(v)=-a,\qquad R(v)=-(H-a).                               \tag{3}
\]

Write \(d\) for differentiation in the six leading parameters.
For \(\delta=0\), the coefficient of \(\epsilon\) in
\(\psi(u_\epsilon)\) is \(\lambda(L_1)\), with \(L_1\)
the coefficient of \(\epsilon\) in \(L\). Indeed use
\(\dot\psi=D\psi\cdot\dot L\) and (2). Differentiating in
the leading parameters gives \(R\cdot d\log u=0\).
In this case \(d_0=\dim T_u\le5\) by the equal-height bound
in §1 of the contact theorem. On a positive-dimensional
fixed-\(u\) fiber, \(R\) projected modulo \(\lambda\) therefore
lies in the tangent directions \(T_u^\perp\cap v^\perp\)
of that fiber, by (3) and nontangency. The Euler vector
field centered at the projection of \(A\) is tangent
generically, so the closure of the fiber contains lines
through its general points. For example the tangent derivation
preserves the ideal and separates centered homogeneous
components by interpolation. This contradicts §6 of the
contact theorem.

Henceforth \(\delta>0\). Euler homogeneity and (2) give
\(h\psi(u_\epsilon)=\epsilon^\delta(\lambda(p)+
\epsilon R(p)+o(\epsilon))\). The dot derivative of the left
side is \(o(\epsilon^\delta)\) by (2), so \(\lambda(p)=0\).
Comparing the next coefficients in that derivative and
also in \(d\psi=D\psi\cdot(d\log u+dL)\) gives
\[
    [\epsilon^{\delta+1}]\psi(u_\epsilon)
       =R(p)/h=\lambda(L_1)/(1+\delta),\qquad
                   R\cdot d\log u=-\frac{\delta}{h}d(R(p)).
                                                                    \tag{4}
\]
Lower fractional powers of \(L\) do not enter the indicated
coefficients. We use \(\lambda\cdot d\log u=0\) as in (2)
of the contact theorem.

### The cost and arrival restrictions

Move \(p\) into a dominant chamber, transforming the target
direction \(\lambda\) with it. In this paragraph use
\(\eta\) for the transformed target and \(\lambda_+\) for
the dominant vertex in the new frame. Write \(S\) for the
positive Dynkin labels of \(\lambda_+\), \(C\) for the
zero-cost nodes, \(B\) for the remaining nodes, and
\(\lambda_+=\sum a_i\alpha_i\).
Every positive simple cost is exactly \(1+\delta\). The
normal budget of §7 of the contact theorem now has upper
bound \(1+\delta\), by the extra growth of the leading
monomial. Every node outside \(C\) is reached by a path
of cost at most this number starting at an active node.
The prefix through its first positive cost is itself an
available lowering, since the sum on the simple path is
a root pairing positively with \(\lambda_+\). So that cost
is at least \(1+\delta\) by (1). This proves the claim and
rules out any additional paid step. In particular
\[
                  a=\sum_{i\in B}a_i\in\mathbb Z,\qquad 0<a<H .
\]
In the normalized character, the contribution at the
first positive cost is linear in the letters of \(B\).
Each such parent contribution must have nonzero
\(v\)-derivative before removing the leading monomial,
since the corresponding log derivative of the normalized
normal pairing is \(a_i\) times that pairing of exact
order \(1+\delta\). If \(i\) were active the first layer
in its letter would be divisible by the normalized top
character. Indeed in the Weyl numerator the first changed
term uses at least \(d_i+1\) copies of that letter and
any other outside letter is too expensive. Only the
denominator contributes. The top is a singular zero,
so this is impossible. Thus \(S\subseteq C\).

## 2. The induced differential equation on the leading branch

Return to the original frame and work modulo \(\lambda\)
on the output side. The function \(p\cdot y\) is fixed over
fixed \(u\) by (4). Thus \(p\in T_u\). Indeed if
\(d_0<6\), the fixed-\(u\) fiber fills a hypersurface of the
affine space given by fixing \(y|_{T_u}\). Another independent
linear constraint would make it an open part of a hyperplane,
contradicting the absence of lines. If \(d_0=6\), the unit
image is a full component of the singular locus of the
reduced face in the eight-dimensional torus. This component
is stable under \(p\)-scaling by homogeneity and connectedness,
so its log tangent contains \(p\) as well.

Take a derivation \(D\) on the parameter field with
\(D\log u=p\), possible by separability. It gives
\(D A=(H-1) A\) by homogeneity. The one-form on the
right of (4) is closed. Evaluating its exterior derivative
in the expression on the left, with one direction \(D\),
gives
\[
         (D R)\cdot d\log u=d(R(p))=
                          -\frac h\delta R\cdot d\log u .
\]
The vector
\[
                V=(H-1)A-\frac h\delta R
\]
is tangent to the leading branch by (3). Thus \(V-Dy\)
annihilates \(T_u\) and \(v\), which are exactly the
constraints describing tangents to the fixed-\(u\) fiber
by nontangency. In dimension zero for that fiber the
constraints mean \(V=Dy\). Otherwise correct \(D\) by a
vertical derivation so that \(Dy=V\). The corrected
derivation then gives
\[
                D A=(H-1)A,\qquad D R=-\frac h\delta R .
\]
All statements involving \(A,R,y\) in this calculation are
in the quotient. The scalar \(R(p)\) is well defined there.

These derivations are rational vector fields on a finite
parameter cover. Locally through a general point we can
integrate the corrected one. Consequently the image contains
the germ
\[
                   y(s)=s^m A+s^{-n}R,\qquad
                    m:n=(H-1):\frac h\delta ,
                                                                    \tag{5}
\]
where \(m,n\) are positive coprime integers and \(s\) is near
one. Choose a common multiple of the exponents to clear
denominators and reparametrize analytically at one. The curve
lies algebraically in the branch closure. Its two coefficient
vectors are independent, for otherwise it is nonconstant
on a line by the nonzero pairings in (3).

### Restoring the unprojected first gradient

The leading critical inverse \(x(s)\) is rational in \(s\)
by uniqueness on the selected radial level, since the curve
passes through a general point there and the characteristic
is zero. Along it the differential
\[
                        dU=-y(s)\cdot d\log x(s)
\]
uses only the projected output since \(x^\lambda=1\).
The rational function \(U\) therefore has no finite poles
away from zero, and the pole orders at zero and infinity
are at most \(n,m\). Indeed a pole of order \(j>0\) of a
rational function gives one of order \(j+1\) in its ordinary
differential. Hence \(W\) has Laurent powers only from
\(-n\) through \(m\), by \(\ell(W)=U,\ \ell(\lambda)=H\).

Since \(Hm/(m+n)=H-a\) is integral, scaling the active
letters by \(\zeta^m\) for \(\zeta^{m+n}=1\) preserves
\(x^\lambda=1\). It produces a critical lift of \(y(\zeta s)\).
The [leading uniqueness](E8_ALL_BRANCH.md) includes all
components of this level, so \(W(\zeta s)=\zeta^m W(s)\)
as rational functions. The exceptional loci where a lift
is undefined do not contain the whole curve, since its
basepoint is general. Only the two endpoint powers remain
in \(W\). Scaling back by \(s^n\) gives an affine line in
the closure of \(W(K_0)\), with independent constant and
linear terms in parameter \(s^{m+n}\). The containing cone
therefore contains a plane through the general point.

This line has another restriction. With parameter
\(z=s^{m+n}\), the radial value after the scaling is
\(x^\lambda=s^{nH}=z^a\). Thus the required planes carry
a radial function with a prescribed nontrivial exponent.


## 3. A singular contributing component is necessary

This strengthens the smooth-zero exclusion in the
[E7 isolated-face comparison](E7_ALL_HIGHER.md) without a
small-diagram enumeration. In the dominant competitor frame
the top character, up to a nonvanishing monomial, is a
product of Levi characters \(f_i\) in disjoint angular
blocks. Because \(\eta(p)=0\), the leading target
\(\eta\) lies in the span of those blocks, by (2) and
the extra order of the value of \(\psi\). More explicitly
the term from differentiating the monomial is proportional
to \(\psi\), of order at least \(\delta+1\). Use \(\eta_i\)
for the projections to these block spans in their direct sum.

Let \(G=D_{v_\epsilon}\psi(u_\epsilon)\), with the normal
held fixed in spatial derivatives. Equations (2) and (3)
give
\[
     G=\epsilon^{\delta+1}
              \left(\frac{H-1}{\delta+1}+o(1)\right),\qquad
                        D G=O(\epsilon^{\delta+1}).              \tag{6}
\]
If one factor vanishes identically on the arc then it is
the only such factor, and that block alone contributes to
\(\eta\). No other factor can even tend to zero. Indeed
take the spatial logarithmic derivative of \(G\) along
the velocity of another block. By (6) it tends to zero.
By the product rule it tends to the order of the other
factor, since the velocity tends to zero and the differentiated
identically vanishing factor is independent of this block.
The contributing factor therefore has a singular zero
at the limit, by \(D\psi(u)=0\).

Otherwise let \(\operatorname{ord}\psi(u_\epsilon)=\delta+b\)
with \(b\ge1\). At least one factor vanishes. Define
\[
        S=G/\psi,\qquad T_i=D_{v_\epsilon}\log f_i .
\]
Here \(S\) is the sum of the \(T_i\)'s plus a bounded
monomial term, and has order \(1-b\). The block gradients
\(D\log f_i\) are \(O(\epsilon^{-b})\), with leading
coefficient proportional to \(\eta_i\) at that order.
For the blocks with \(\eta_i=0\) they are even
\(O(\epsilon^{1-b})\). This follows by dividing the gradient
equation in (2) by \(\psi\), using disjoint block coordinates
and a monomial term with bounded log derivative.

Let \(m_i=\operatorname{ord} f_i(u_\epsilon)\) and \(X_i\)
be the logarithmic parameter velocity in this block.
Thus \(X_i=o(1)\) and \(D_{X_i}\log\psi=m_i+o(1)\).
Differentiate \(S\) in this direction at fixed normal,
using (6), and then include the changing normal to obtain
\[
        \dot T_i= - (m_i+o(1)) S
                   +o(\epsilon^{1-b})+
                        D_{\dot v_\epsilon}\log f_i .
                                                                    \tag{7a}
\]
The last term is \(O(\epsilon^{1-b})\) since
\(\dot v_\epsilon=O(\epsilon)\). In particular
\(T_i=O(\epsilon^{1-b})\), as any power strictly below
\(1-b\le0\) would survive the dot derivative. Hence
\(\eta_i(v)=0\) for each \(i\). These projected vectors
are fixed once the frame is chosen. The generality of
\([v]\) in \(\mathbb P(\eta^\perp)\) forces all nonzero
ones to be proportional to \(\eta\). Thus there is one
contributing block.

If \(b=1\), (7a) shows \(m_i=0\) on every other block,
since the last term tends to zero there and the dot
derivative has zero constant term. The contributing
block is singular by \(D\psi(u)=0\). If \(b>1\), then
on every noncontributing block (7a) gives
\(T_i/S\to m_i/(b-1)\). If the contributing zero were
smooth, a local coordinate \(r=f_i\) on that block would
give \(T_i/S\to1\). Indeed differentiate \(G=\psi S\)
in \(r\) and multiply the resulting quotient by \(r/\psi\).
The derivative of the numerator of
\(T_i=(D_{v_\epsilon}r)/r\) is bounded, giving
\(S-T_i=O(rS)+O(1)\) by (6). Here \(S\) is unbounded.
All other vanishing factors would then give positive
additional limits in the sum for \(S\), an impossibility.
There must be another such zero if the sole contributor
is smooth, since \(D\psi(u)=0\).

Finally every outside node meets this singular component.
Indeed its first lowering retains the top factor on every
untouched component, either by the Levi lowering words or
the Weyl formula. Retaining even one singular factor
annihilates the required first derivative in §1. No
smoothness assumption about other zeros was used.


## 4. A plane through the general point is impossible

Here is the uniform obstruction completing the proof under (1).
It is independent of the size of the height gap. It concerns
the **full** first-gradient coordinate \(W\) at general points
of \(K_0\), rather than just the leading projection modulo
\(\lambda\).

**Plane lemma.** For every mixed E8 support, the cone
\(\Sigma=\overline{W(K_0)}\) contains no two-dimensional
linear space through its general point.

Use a basis from the first roots as in
[the signed chart](E8_ALL_CONTACT.md), §2. Now write \(r_i=-b_i\ge0\)
for its costs with opposite sign, and \(A_i\) for the
coefficients of \(\lambda\) in this basis, unrelated to \(A\)
in §§1–2. The top set \(J=\{i:r_i=0\}\) has at least two
indices. Again all \(A_i\ne0\) and if there are only two
ties their sum is nonzero. At small parameter \(t\) use
\[
   x^{\gamma_i}=t^{-r_i}X_i,\qquad Z_i=t^{r_i} W_i .
\]
For an extra first root write \(m\) for its integer basis
coordinates, \(I=\operatorname{supp}m\), and set
\[
 h_m=-\sum_j m_j r_j,\qquad P_m=mm^t-\operatorname{diag}m,
 \qquad q_m=h_m+\min_{(P_m)_{ij}\ne0}(r_i+r_j).
\]
Require \(h_m+r_i>0\) for every \(i\in I\). Thus the system
\[
              Z_i=X_i+\sum_m t^{h_m+r_i}m_i X^m
\]
has a unique local algebraic inversion at \(X=Z\) for
\(t=0\). Terms with zero \(m_i\) are omitted. Its formal
expansion uses Laurent polynomials in \(Z\), by recursive
inversion starting from units.

### Finite root tests

The [integer checker](tools/check_e8_all_contact_planes.py)
constructs charts satisfying all the following requirements.

1. We have \(q_m\ge\max_{i\in I}r_i\). Equality is possible
   only at \(m=e_i+e_j-e_k\) with \(r_k>\max(r_i,r_j)\).
2. There are numbers \(d_i\) such that, for every extra root
   and all \(i,j\in I\),
   \[
      d_i\le q_m,\qquad d_j\le d_i+h_m+r_i,\qquad
                       d_i+h_m+r_i>\max_{a\in I}r_a .             \tag{7}
   \]
3. The quadratic expressions
   \[
      c_k=A_k^2-2\sum_{m=e_i+e_j-e_k} A_i A_j                   \tag{8}
   \]
   never vanish. Each unordered pair in (8) occurs once.

The script contains eight simple-root costs per support
and recovers the basis by exact greedy independence. It
obtains 247 flags with top sizes 2, 3, 4 respectively on
241, 5, 1 supports, including the 22 simple controls.
Of 1,623 extra roots, 1,288 give equality in test 1. In
test 3 the symmetric matrix of each form in the original
positive Dynkin labels is entrywise weakly of one sign and
nonzero. Thus the test applies to arbitrary positive labels
on a fixed support. No bounded sample of representations is
used.

### The coefficient detected at each level

Let
\[
      Q(t,Z)=\lambda^t M^{-1}\lambda,\qquad
      M=\sum_{\gamma\in\Gamma} x^\gamma\gamma\gamma^t .
\]
Use the local inverse just constructed. The identity needed
below is
\[
      Q=\sum_i \frac{c_i t^{r_i}}{Z_i}
          +\sum_{j>0} t^j R_j(Z_i:r_i<j),                        \tag{9}
\]
where \(R_j\) are Laurent polynomials. In particular, for
\(i\in J\) one has \(c_i=A_i^2\).

Here is a differential proof of (9). Put
\(T=\operatorname{diag}(t^{r_i})\). Then
\[
 M=\operatorname{diag}(t^{-r_i} Z_i)+
                         \sum_m t^{h_m}X^m P_m,\qquad
 MT=\operatorname{diag}Z+O(t).
\]
Put \(v=M^{-1}\lambda\), so
\(v_i=t^{r_i}(A_i/Z_i+O(t))\). Differentiating the inverse
matrix in log source coordinates and using \(dW=M\,d\log x\)
gives
\[
 -d_W Q=v^{\circ 2}+
     M^{-1}\sum_m t^{h_m} X^m (v^t P_m v)\,m .                   \tag{10}
\]
Here \(v^{\circ 2}\) means the column of entrywise squares.
Indeed the gradient in log source coordinates of \(-Q\) is
\(\sum x^\gamma\gamma(\gamma^t v)^2\). Subtracting
\(M v^{\circ 2}\) leaves only the extra roots with the
displayed quadratic factor.

Since \(d_Z Q=T^{-1}d_W Q\), the second term of (10)
in scaled coordinates uses \((MT)^{-1}\). The input
supported on \(I\) has order at least \(q_m\). The
diagonal inverse \((\operatorname{diag}Z)^{-1}\) preserves
that order. Every further step of the geometric-series
inverse, using some root \(m'\), from entry \(i\) to
entry \(j\), increases order by at least \(h_{m'}+r_i\).
By (7) it leaves order at least \(d_j\) and strictly
greater than \(r_j\). Thus only the first diagonal inverse
can contribute at order \(r_k\) of its \(k\)-th entry,
and only for the equality roots in test 1. Such a root
has \(q_m=r_k\) and its only contributions there in
\(v^tP_m v\) come from the pair \(i,j\). Since
\(X^m\) leads with \(Z_i Z_j/Z_k\) and \(m_k=-1\),
the signed correction to \(-\partial_{Z_k}Q\) at order
\(r_k\) is \(-2A_i A_j/Z_k^2\). The entrywise square
term gives \(A_k^2/Z_k^2\). Thus \(-\partial_{Z_k}Q\)
has no terms below order \(r_k\) and its coefficient
there is precisely \(c_k/Z_k^2\). This proves (9) by
coefficientwise differentiation in characteristic zero.
The order-zero expression also follows immediately from
the limiting diagonal inverse.

### The projective line test

Choose \(Z^*\) general with nonzero entries on
\(\sum_{i\in J}A_i^2/Z_i^*=0\). The other coordinates
are independent. As in the signed chart, this is a
simple fold at leading order, with nonzero limiting
cubic \(\sum_{i\in J}A_i^3/(Z_i^*)^2\) and nonconical
image. The cubic does not vanish identically on the
reciprocal hyperplane by the tie conditions. Lift to
\(Z(t)\) on \(Q=0\) by one tied variable, keeping all
other entries general. The full \(M\) is invertible there.
Thus for nonzero \(t\) we are on the selected prime
\(K_0\), at a general point of the cone \(\Sigma\) where
its germ in full output coordinates is given by \(Q=0\).

If a plane passed through general points of \(\Sigma\),
choose one in this chart over a finite Puiseux extension.
Indeed the incidence with planes is algebraic and the
chosen basepoint can be taken over the field of seven
independent general constants and \(t\), by the local
inversion. There is a vector \(D(t)\) in the scaled plane
with one prescribed tied coordinate zero. It can be chosen
nonzero and normalized to have integral entries in the
valuation ring with nonzero reduction. Then as a germ in
\(z\),
\[
                    Q(t,Z(t)+zD(t))=0 .                          \tag{11}
\]
The formal identity is valid coefficient by coefficient
in \(t\) too. Indeed the local inverse above has nonzero
unit Jacobian at \(t=z=0\), so its germ is the same
after extension to the parameter field and expansion in
\(z\). The reduced coefficients used below are rational
functions in \(z\), regular at zero.

Put \(s_i=D_i(0)/Z_i^*\). At order zero of (11) we have
\[
                \sum_{i\in J}
                    \frac{A_i^2/Z_i^*}{1+zs_i}=0 .
\]
No nonempty proper subsum of the numerators is zero.
Partial fractions give equal tied slopes, so all of them
vanish by our choice of \(D\). Let \(r>0\) be the smallest
\(r_i\) with some \(s_i\ne0\). Every expression at order
\(r\) coming from variables of smaller cost is polynomial
in \(z\), since their initial entries are constants.
By (9) the only possible poles thus come from
\[
                 \sum_{r_i=r}
                       \frac{c_i/Z_i^*}{1+zs_i}.
\]
For each nonzero slope the matching numerators have
nonzero sum by the independence of the lower entries and
test 3. Thus this function has a pole, contradicting
(11). This proves the plane lemma, and with §2 excludes
all isolated top faces satisfying (1).

The [independent verification](E8_ALL_CONTACT_REVIEW.md)
checks the frame, order estimates and specialization.
The explicit defining-family calculation below supplies
a separate route in a large subfamily.

## 5. Simultaneously defining attachments

Assume each inactive component \(D\) is a chain attached
to a single common endpoint of that chain. Let \(n_D\)
be its rank plus one and \(I_D\) the nonempty set of active
parents incident to it. Use centered coordinates as in
[the leading map](E8_ALL_BRANCH.md). The angular character
is \(\sum_{j=1}^{n_D} z_{Dj}\) on product-one letters.
Write \(B_i\) for the active outputs, \(a_i>0\) for the
corresponding simple-root coefficients of the selected
\(\lambda\), and
\[
 T_D=\sum_{i\in I_D} B_i,\qquad
 c_D=\sum_{i\in I_D} a_i,\qquad
 R_{Dj}=\frac{T_D z_{Dj}}{\sum_k z_{Dk}} .
\]
Each \(R_{Dj}\) is a linear form of the **full** output
\(W\), since the angular centered gradient gives
\(R_{Dj}-T_D/n_D\). The ratios \(R_{Dj}/R_{Dk}\) recover
the angular root letters. Each active root letter is
\(B_i\) times the product over its attachments of the
highest angular letter divided by its character sum.
Thus the full \(W\) has a rational inverse on the
complement of \(B_i T_D R_{Dj}=0\), with all relevant
indices understood. Conversely these formulas give
any such output. On this open the radial function is
\[
     x^\lambda=\prod_i B_i^{a_i}\,
                \prod_D T_D^{-c_D}
                   \prod_j R_{Dj}^{c_D/n_D}.                     \tag{8b}
\]
One may raise to a common power to remove all fractional
exponents, by taking the geometric mean of each
product-one angular list. Log derivatives in (8b) are
unchanged by any constant root choices.

Since the full gradient is an isomorphism there, the
critical equation on radial levels for projection along
\(\lambda\) is precisely the log derivative of (8b) in
that direction. In the full \(W\) variables this is
\[
                  \sum_i\frac{a_i^2}{B_i}
           -\sum_D\frac{c_D^2}{T_D}
           +\sum_{D,j}\frac{c_D^2/n_D^2}{R_{Dj}}=0.              \tag{9b}
\]
Combine proportional denominators and remove zero
coefficients. The remaining linear forms span the full
dual space. Indeed the \(R_{Dj}\)'s are distinct up to
proportion and none is proportional to an active-only
form. They recover \(T_D\) and every angular output.
An active form \(B_i\) removed by cancellation must
itself be \(T_D\) for a one-parent component, hence is
also recovered.

The numerator of (9b) in lowest terms is irreducible.
On the stated open its divisor is exactly the simple
prime \(K_0\) in the full output chart. The removed
angular and shared factors of the initial determinant in
[the vertex proof](E8_ALL_VERTEX.md) vanish only outside
this open, and \(K_0\) meets it by the reciprocal-mass
point. No surviving denominator divides the numerator by
distinctness and nonzero coefficients. A discarded
hyperplane could in principle divide the numerator, so
we check this too. Every discarded linear form is an
active \(B_i\) with exactly one private attachment, since
an aggregate with two or more parents has only negative
contributions and each private contribution cancels
one copy of \(a_i^2/B_i\). On \(B_i=0\) the private
\(R_{Dj}\)'s sum to zero. If the chain has two letters
their reciprocal sum cancels, but if it has three or
more that sum is nonconstant in those angular letters.
In either case choose another active node \(i'\).
If it has any angular attachment \(D'\), its mass
\(T_{D'}\) remains generically nonzero on \(B_i=0\).
The reciprocal sum in that distinct angular block is
then nonconstant. If \(i'\) has no attachment, its
positive uncanceled reciprocal remains and no other
term depends on its variable. Thus (9b) does not vanish
identically on that hyperplane either.

Write the reduced expression as \(\sum c_j/L_j\) with
distinct nonproportional forms \(L_j\). Its numerator has
degree \(N-1\) for \(N\) terms. No proper nonempty
subsum can vanish at a general point of its zero divisor,
since that subsum has nonzero numerator of smaller degree.
On any affine line \(W_*+t b\) on the divisor through
such a point, group equal slopes \(L_j(b)/L_j(W_*)\).
Partial fractions, including the constant group, force
the corresponding subsums at \(W_*\) to vanish. All
slopes are therefore equal, whence \(b\) is proportional
to \(W_*\) by spanning. This gives the alternative plane obstruction under the
extra hypothesis of this section.

## 6. A sharper exclusion without the height gap

**Strict arrival bound.** For any remaining competitor, take
a dominant frame for \(p\) and let \(d_i(p)\) be the shortest
inclusive simple path cost from any active node to \(i\).
Then
\[
                        d_i(p)<1+\delta\quad\text{for every }i.
                                                                    \tag{12}
\]
Thus even one last arrival at the full allowable cost
is impossible. In particular (1) is excluded independently
of the isolated-face argument.

The [normal budget](E8_ALL_CONTACT.md), §7, gives
\(d_i(p)\le1+\delta\) even at higher height, since the
normalized moving normal pairing has exactly this order.
If any equality holds, choose a node of positive cost
having that distance. Such a node exists by following a
shortest path and stopping at its last paid letter. Its
prefix has the same minimum distance, since otherwise a
shorter walk to the original node gives a cheaper simple
path.

Transport the fundamental coweight of this node back to
the original frame and call it \(w\). Write \(b\) for the
coefficient of the **dominant vertex** on this node, so
all weights strictly above \(H-1\) evaluate to \(b\) on
\(w\). Indeed every lowering using this node costs at least
\(1+\delta\). At \(H-1\) the evaluations are \(b\) and
\(b-1\) only, since any extra copy costs strictly more.
Use \(\phi\) just for the sum of the terms of evaluation
\(b-1\) at that level and put \(A=D\phi(u)\). We have
\(0<b<2H\) by the inverse Cartan comparison in the
[second plane check](tools/check_e8_all_contact_planes_review.py).
In particular \(b\) is an integer. The following equations
do not assume a gap.

Put \(G=\epsilon^H\chi_\lambda(u_\epsilon\epsilon^{-p})\).
The evaluation on \(w\) gives
\[
  \lambda(w)+\epsilon y(w)= bG-\epsilon\phi(u)+o(\epsilon).
\]
Pairing the differentiated weight formula against \(w\)
and the moving kernel gives
\(0=b(-\epsilon+O(\epsilon^2))-\epsilon A(v)+o(\epsilon)\).
Consequently, for \(w'=w-bp/H\),
\[
      \lambda(w')=0,\qquad A(v)=-b.
\]
Here \(G_0=\lambda(p)/H\), as in the contact lemma.
Writing \(G_1=[\epsilon]G\) and using the two differential
identities for \(G\) gives
\[
 \begin{split}
  dG_1&=\lambda\cdot dL_1+y\cdot d\log u,\\
  (1-H)G_1&=\lambda(L_1)-y(p).
 \end{split}
\]
Subtracting yields \(H\,dG_1=y\cdot d\log u+d(y(p))\), and
therefore
\[
                  d(y(w'))=(b y/H-A)\cdot d\log u .              \tag{13}
\]

The direction \(w'\) lies in \(T_u\). For \(d_0<6\) apply
the same fixed-fiber argument as in §2 using (13).
For \(d_0=6\) the unit image is a full singular component
of the exposed polynomial. This polynomial is homogeneous
for both \(p\) and \(w\). Its singular components are
therefore stable under both scalings. In either case
\(w'\ne0\), since otherwise all costs other than that of
the chosen node would vanish and (1) would hold, already
excluded.

As in §2, take a derivation with \(D\log u=w'\). The
second identity in (2) of the contact lemma implies
\((Dy)\cdot d\log u=d(y(w'))\). Since
\(V=b y/H-A\) is tangent to the branch by the pairings
with \(v\), correct the derivation along a fixed-\(u\)
fiber so that \(Dy=V\) modulo \(\lambda\). Also
\(DA=(b/H-1)A\) by the common evaluation on \(w'\).
Integration with \(s\) as parameter gives
\[
                   y(s)=s^{b-H} A+s^b(y-A)
                           \pmod\lambda .                        \tag{14}
\]
If \(b=H\), the no-line theorem forces \(y=A\) modulo
\(\lambda\) at general points. But \(A(w')=0\) then by
homogeneity, so the projected image would be in a fixed
hyperplane. This contradicts generality of the projective
normal.

If \(b\ne H\), the coefficients in (14) are again independent
by (3)'s pairing argument with \(A(v)=-b\), together with
the absence of lines. The unprojected \(W\) lifts with
the same two powers. Indeed the action \(s\mapsto\zeta s\)
for \(\zeta^H=1\) multiplies \(W\) by \(\zeta^b\) by leading
uniqueness. Exactness of \(dU\) bounds the powers as in §2.
When \(b>H\) both exponents are positive and \(U\) might
have a constant term by the differential estimate alone,
but \(H<b<2H\) excludes that term by the scaling action.
This contradicts the plane lemma and proves (12).
