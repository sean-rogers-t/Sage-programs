# Odd centers on simple type A walls

## Result

Use the setup of [the edge analysis](A_WALL_COMPLEX.md), §§2,8.
Here \(N\ge5,\ r=N-1\), the nonempty support of ordinary labels
\(d_i\) is an interval of at least two nodes, and some nodes are
inactive. Write \(P_i=d_i+1,\ k_i\) for the multiplicity of
lowering letters at an active position, and \(v_i\) for the total
number of letters at its active neighbors. For the residual
product \(R\), normalized to constant one after removing the
distinguished simple vertex prime from the logarithmic Hessian
determinant of the character, take as input
\[
            R_i(x)=(1+x)^{\ell_i}
\]
at each active edge. The centered Newton polytope of \(R\) is an
orbit polytope of dominant labels \(\ell_i\) on the active nodes
and zero on the tails. The transformation under every simple
reflection is a monomial of scalar one, by comparing endpoint
coefficients (or the fixed vertex if the edge is absent).

**Proposition.** Suppose \(\ell_i=0\) at every even positive
label. If any active position has degree zero then \(R=1\).
In particular this applies whenever some \(d_i>0\) is even.

This is a project deduction. The statement is conditional on
the separate even-center test. Its proof allows arbitrary
positive labels and arbitrary inactive tail lengths. The Weyl
character formula is the underlying character input. The
single-letter version of the local analysis is in
[the regular proof](ADE_REGULAR_DETERMINANT.md), and the
transverse exclusion used below is in
[the simple vertex proof](WALL_SIMPLE_VERTEX.md), §1.

## 1. Linear motion at an odd center

Let \(d_i\) be odd, \(m=P_i\) even. Keep one edge letter \(x\)
at \(i\) free. Count \(b=k_i-1\) siblings, \(v=v_i\ge1\)
neighboring letters, and \(c=r-k_i-v\) distant letters.

Around \(x=-1\), give \(x+1\) and all transverse letters
degree one. The order of \(R\) there is **exactly** \(\ell_i\).
Write \(U_i\) for its initial form, a homogeneous polynomial
monic in \(Z\), the direction of \(x+1\). Set the sibling and
distant directions to zero. For the two possible neighboring
positions \(j,k\) use directions
\(p=(p_1,\ldots,p_s),\ q=(q_1,\ldots,q_t)\), with
\(s=k_j,\ t=k_k\), \(s+t=v\). Take \(t=0\) if no second
neighbor is present. Put \(S=\sum p,\ T=\sum q\), and
\[
 B_l=(1+2/m)\mathbf1_{P_l=2},\qquad
 E_l(Y)=
 \begin{cases}
    (2/m)s_{(2,1)}(Y)& P_l=2,\\
    -(2/m)h_3(Y)& P_l=3,\\
    0& P_l\ge4.
 \end{cases}
\]
Here \(h_d\) is complete homogeneous, and
\(s_{(2,1)}(Y)=((\sum Y)^3-\sum Y_a^3)/3\).
Use the cubic
\[
 \begin{split}
 \Psi={}&Z^2(S+T)+Z\big(\sum p_a^2+\sum q_a^2-ST
                  -B_j h_2(p)-B_k h_2(q)\big)\\
       &\quad+E_j(p)+E_k(q).
 \end{split}                                                     \tag{1}
\]
With \(A\) the vector of neighboring heights, constant and
positive in each block, the specialized \(U_i\) divides
\[
           Z^c A^t\operatorname{adj}(D^2_{\log}\Psi)A,           \tag{2}
\]
where the Hessian is in \(p,q\) only. An empty block makes
no contribution. The adjugate of a scalar is one.

### Verification

In the normalized character \(f=t^{-\lambda}\chi_\lambda\) put
\(w=f,\ x=-\exp X\), and use \(X=X(w,y)\) with \(y\) the
transverse letters. This is regular because
\(B=f_X=-m/2\) at the edge point. To first order
\[
            w=(m/2)(x+1)+\sum_{\text{siblings}} y_a.
\]
In derivatives at fixed \(w\) the first terms of \(X\)
involving siblings are independent nonzero linear terms.
The first terms involving distant letters are diagonal to
degree two, \((2w/m)\sum_{\text{distant}} y_a\). Every term
involving a neighboring letter has degree at least three.

Indeed, keeping only the center letters gives the symmetric
power \(h_{m-1}(1,x,y_{\rm sib})\). At first order in any
one letter outside that block the ratio to the symmetric power
is \(1+x+\sum y_{\rm sib}\) for a neighbor and 1 otherwise.
This follows by the denominator roots, since any outside
reflection costs at least two at its position. In the shifted
numerator the only possible new terms at degree two come from
a shifted label two. Evaluated at \(x=-1\) with siblings zero,
the neighboring coefficient vanishes since \(m+2\) is even,
and a distant coefficient contains the vanishing edge numerator.
This proves the stated orders, including mixed terms.

To compute the first neighboring terms put the siblings and
distant letters zero. In the Weyl denominator inverse the log
terms of degree one and two in these neighbors are
\[
  (1+x)(S+T)+\tfrac12(1+x^2)(\sum p_a^2+\sum q_a^2)+xST.
\]
For each neighbor \(l\) the next shifted numerator terms after
\(1-x^m\) are, through degree three,
\[
   -(1-x^{m+P_l})h_{P_l}(Y)
       +(1-x^{m+P_l+1})s_{(P_l,1)}(Y),
\]
discarding degrees above three. This is the tail alternation
in [the edge analysis](A_WALL_COMPLEX.md), §5. The next
possible interaction costs at least four. In particular at
\(P_l=2\) one must keep the second, three-box term.
The two-box term divided by \(1-x^m\) is regular with ratio
\(-B_l\) on \(h_2\) at \(-1\). Solving for \(X\) at fixed
\(w\) now gives exactly (1) as its cubic neighboring terms,
using \(Z=2w/m\) in that homogeneous part. This agrees to
first order with \(x+1\) after sibling deletion.

For the determinant use the log-coordinate shear of §8 of
the same note. Primes mean angular log derivatives at fixed
\(w\). Write \(a,\alpha\) for all transverse heights and
the free height. Up to the vertex monomial, the mixed column
and angular block are
\[
    -BM,\quad -B X''+w VV^t,\qquad
    V=a+\alpha X',\quad M=(1-\alpha w/B)V-(\log B)' .
\]
Pivot on the edge and one neighbor. This two-by-two block
is a unit, since \(M\) tends to \(a\) and the angular block
vanishes. Use \(e_l-(M_l/M_*)e_*\) for all remaining vectors,
where \(*\) is the chosen neighbor. On these adjusted directions
\(V\) acts by \((\log B)'/(1-\alpha w/B)\), of order at
least one and of order at least two on adjusted neighbors.
Indeed \(B=1/X_w\) and \(X\) has no neighboring term below
degree three. Thus the outer square does not affect the
orders used below. Couplings to the pivot on adjusted vectors
are zero in the edge entry and of order at least two in the
other entry, at least three on adjusted neighbors. The raw
pivot letter has \(V_*\) a unit. Thus the corrections have
order at least four, and at least six on the neighbor block.

The surviving determinant has sibling entries diagonal in
order one, distant entries diagonal in order two, and
neighboring block of order at least three. Mixed entries cost
at least the larger of the two orders. Divide each column by
its indicated scaling power. The limiting matrix is block
triangular, so only the diagonal blocks matter. Remove the
sibling and distant direction monomials, and then set these
directions zero. The result up to a nonzero scalar is (2).
Its leading coefficient in \(Z\) is nonzero since the order
two coefficient of the neighboring Hessian in \(Z\) is
\(\operatorname{diag}(p,q)\) and all heights are positive.

Consequently the total determinant order is exactly
\[
 b+2c+3(v-1)=(r-2)+(r-k_i+v_i-2).
\]
The restriction of \(R\) bounds its order above by \(\ell_i\).
For the complementary factor take the transverse coefficient
of order \(r-2\) omitting a neighbor, in (2) of
[the edge analysis](A_WALL_COMPLEX.md). The complement has
that order in the transverse letters at a general edge point,
since \(R_i\) is nonzero there. Its indicated coefficient at
\(-1\) has order \(r-k_i+v_i-2-\ell_i\). This gives a
complementary upper bound summing with the first to the
exact determinant order. Thus both bounds are equalities.
In particular the initial \(U_i\) exists as asserted and
is monic in \(Z\) by the edge normalization. It is coprime
to the direction monomials, so division before their deletion
and the specialization used in (2) is valid.

## 2. A full face of zero neighboring degree

Suppose \(\ell_i>0\) and \(\ell_j=0\) at an active neighbor.
Then
\[
           R_{\{i,j\}}=(1+x+x\sum_{a=1}^s p_a)^{\ell_i},\qquad
           U_i(Z,p,0)=(Z-S)^{\ell_i},                             \tag{3}
\]
retaining only the chosen center letter and all \(j\)-letters.

Indeed orient this subchain starting at \(i\), reversing the
diagram if necessary. Its face in the centered orbit polytope
is the orbit hull of \(\ell_i\omega_1\) on this chain up to
translation. This follows by exposing the omitted simple
directions with positive costs. Permutations through the
inactive tail of \(j\) are included. If \(i\) itself has
siblings, setting them to zero keeps only the simple edge
there, equivalently deleting its own tail. Thus this face
polynomial has the form
\[
                  H(1,x,xp_1,\ldots,xp_s)
\]
for a symmetric homogeneous polynomial of degree \(\ell_i\).
The simplex gives nonnegative exponents in the homogenized
coordinates and the scalar-one Weyl action gives symmetry.
It vanishes to order \(\ell_i\) at \((1,-1,0,\ldots,0)\)
by §1 and homogeneity. A form of degree \(d\) vanishing to
order \(d\) at a vector is constant along that direction,
by expanding in coordinates with that vector first.
Symmetry therefore kills every difference direction, proving
(3) with the normalization at the vertex.

## 3. Equal directions in the two blocks

Assume the proposition false. By connectedness take a positive
residual degree \(i\) with a zero-degree active neighbor \(j\).
Then \(m=P_i\) is even. A second neighbor \(k\) is optional.

Set all \(p_a=p,\ q_a=q\) in (2). Contrasts within a block
are perpendicular to its all-ones vector. The restricted
Hessian on \(A^\perp\) separates into these contrasts and,
if both blocks are present, one direction constant in each
block with weighted sum zero. This computes (2) up to
\(Z^c\) and a nonzero scalar. On the \(j\)-contrasts the
eigenvalue is \(p\) times
\[
 C_j= Z^2+\big((4-B_j(s+2))p-tq\big)Z+e_j p^2,
\quad
 e_j=
 \begin{cases}
  (2/m)(s^2-3)&P_j=2,\\
  -(s+2)(s+3)/m&P_j=3,\\
  0&P_j\ge4.
 \end{cases}                                                     \tag{4}
\]
There is a symmetric formula for \(C_k\).
The remaining radial factor at \(q=0\) is a nonzero scalar
times \(p\) times
\[
   C_* = Z^2+(4-2B_j(s+1))pZ + e_*p^2,\qquad
   e_*=
   \begin{cases}
     (6/m)(s^2-1)&P_j=2,\\
     -3(s+1)(s+2)/m&P_j=3,\\
     0&P_j\ge4 .
   \end{cases}                                                   \tag{5}
\]
For example, the log Hessian of \(h_2\) at all ones has
contrast and radial eigenvalues \(s+2,2(s+1)\), respectively.
Those of \(h_3\) are \(\binom{s+3}{2},3(s+1)(s+2)/2\)
by differentiating \(\prod_a(1-zp_a)^{-1}\). For \(s_{(2,1)}\)
they are \(s^2-3,3(s^2-1)\). These give (4) and (5).

By (3), each monic irreducible factor of the specialized
\(U_i\) must at \(q=0\) be a positive power of \(Z-sp\).
It cannot divide \(Z^c\) or any pure direction monomial.
The \(j\)-contrast and radial factors cannot supply the
required root except possibly
\[
                      m=8,\quad P_j=2,\quad s=1 .               \tag{6}
\]
Indeed for \(P_j\ge4\) evaluation at \(Z=sp,\ q=0\)
gives \(s(s+4)p^2\). For \(P_j=3\) a contrast would
require \(m=(s+2)(s+3)/(s(s+4))<2\) when \(s\ge2\).
The radial factor would require
\(m=3(s+1)(s+2)/(s(s+4))\), strictly between 2 and 4.
For \(P_j=2\), a contrast requires \(m=2+3/s\) with
\(s\ge2\), never an even integer. The radial factor would
require \((m-2)s(s-2)=-6\), giving exactly (6).

Outside (6) only the \(k\)-contrasts can supply such a
factor. In particular \(t\ge2\), so \(k\) is a multiple
endpoint and \(i\) has just one letter. If \(P_k=2,3\)
then \(e_k\ne0\), and \(C_k\) is irreducible, since its
discriminant
\[
       ((4-B_k(t+2))q-sp)^2-4e_k q^2
\]
is a product of distinct linear forms. But at \(q=0\)
it has a zero root as well, impossible. For \(P_k\ge4\)
we are forced to have
\[
                  U_i(Z,p,q)=(Z-sp+4q)^{\ell_i}                 \tag{7}
\]
on this equal-letter section. At \(p=0\) this contradicts
(3) on the \(k\)-side if \(\ell_k=0\). We next handle
\(\ell_k>0\).

### The other endpoint of positive degree

Both \(P_i,P_k\) are then even. On the ordinary A2 face
of one \(k\)-letter \(z\) and the \(i\)-letter \(x\),
**every** one of the \(\ell_k\) roots at \(z=-1\)
persists as the exact binomial \(1+z\).
Indeed apply (2) at \(k\) with its sole neighbor letter \(x\).
The adjugate is one. Thus the linear-scale slopes toward
\(x\) are all zero.

To turn this into exact persistence, the normalized A2
character \(f_0\) is \(u=1+z\) times a unit near \((u,x)=(0,0)\)
by the even shifted labels. The omitted-letter coefficient
in §4 of [the edge analysis](A_WALL_COMPLEX.md) is a nonzero
constant times \(f_0^r\det D^2_{\log}\log f_0\) times the retained
outside linear ratios. A sibling of \(k\) has its ordinary
linear coefficient a unit at \((0,0)\) by the shorter string,
so its ratio only divides by a unit times \(u\). An outside
neighbor of \(i\) has ratio \(1+x+zx\), a unit, and all
remaining ratios are 1. There are no siblings of \(i\).
After extracting powers of \(x,u\) and units the only
possible moving factor comes from
\[
 \frac{u^2}{x}\det D^2_{\log}\log f_0
       =-(u+4b'x)+O((u,x)^2),
 \qquad b'=
 \begin{cases}
       -2/P_k&m=2,\\
       1&m>2 .
 \end{cases}
\]
This follows by writing \(\log f_0=\log u+\log(\text{unit})\),
with first \(x\)-term \(ux\) and second coefficient \(b'\)
at \(u=0\). Since \(b'\ne0\), its motion has nonzero slope.
The coefficient is divisible by the face of \(R\), proving
persistence there.

The A2 Weyl action then gives the factor
\(((1+z)(1+x)(1+xz))^{\ell_k}\) on the face and
\(\ell_i\ge\ell_k\). Dividing leaves the simplex of
labels \((\ell_i-\ell_k,0)\) from \(i\) toward \(k\),
with scalar-one action. This follows also by subtracting
support functions of the orbit polytopes, linear on every
Weyl cone.
 At the \(i\)-edge point the quotient order is
\(\ell_i-\ell_k\) by §1. The symmetry argument of §2 makes
the quotient \((1+x+xz)^{\ell_i-\ell_k}\).
Thus the coefficient at \(Z^{\ell_i-1}\) in \(U_i\) with
\(p=0\) and one \(k\)-direction free is
\(-(\ell_i-\ell_k)q_1\). It is linear, so by tail symmetry
it is \(-t(\ell_i-\ell_k)q\) on the equal section. This
contradicts \(+4\ell_i q\) in (7).

## 4. The slope resonance

In (6), on the A2 face \(x,y\) of \(i,j\), the factor
\(l=1+x+xy\) is required by (3). Let
\[
 F_{M,D}=
 \frac{1-x^M-y^D+x^{M+D}y^D+x^M y^{M+D}-x^{M+D}y^{M+D}}
      {(1-x)(1-y)(1-xy)},\qquad
 f_0=F_{8,2},\qquad H=D^2_{\log}\log f_0.
\]
At \(x=-1/3,\ y=2\) on \(l=0\), direct differentiation gives
\[
              f_0=2816/2187,\qquad
              \det H=-18225/10903552 .
\]
All outside layers except those at \(k\) are units at a
general point of this line. Indeed at \(x=-1,\ y=0\)
any \(i\)-sibling has nonzero linear coefficient, and
letters on the \(j\)-side have ratio \(1+y+xy\) or 1.
If \(k\) is absent or has just one letter, omit that
letter if present from the first transverse determinant
coefficient. This already contradicts divisibility.

Suppose \(k\) has \(t\ge2\) letters. Their common linear
ratio is exactly \(l\).
 In \(\log f\) the pure quadratic
terms for these letters on the line are
\[
 \tfrac12 u\sum q_a^2+\tfrac12 v_0(\sum q_a)^2,\qquad
 u=1+x^2+x^2y^2-E,\quad v_0=-E,\quad
 E=\begin{cases}
       F_{10,2}/F_{8,2}&P_k=2,\\
       0&P_k>2 .
   \end{cases}
\]
Indeed the denominator intervals meeting \(k\) give
\(1,x^2,x^2y^2\). At shifted cost two the only numerator
change is the first reflection through \(k\), raising
the shifted label at \(i\) by two. Alternating the tail
gives \(-E h_2(q)\).

At the same point \(x=-1/3,\ y=2\), the logarithmic
gradient \(Dl=(-1,-2/3)^t\) gives
\[
   \theta=(Dl)^tH^{-1}Dl=778624/6561,\qquad
   F_{10,2}/F_{8,2}=1183/1152 .
\]
Hence \(u=14/9\) or \(203/384\), and \(v_0\le0\).
Thus \(2u\ne0\) and \(2u+t(v_0-\theta)<0\) for every
\(t\ge1\) there, implying nonvanishing at a general
point of the line.

The transverse test of [the simple vertex proof](WALL_SIMPLE_VERTEX.md),
§1, applies there with \(B=2u,\ C=v_0-\theta\) and
excludes \(l\). This resolves (6). Hence every degree
vanishes, and the orbit polytope is a point. This proves
the proposition.

## 5. All active labels odd

**Theorem.** Under the hypotheses of the proposition, except
that no zero degree is required, \(R=1\). In other words,
given vanishing at all even positive labels, the same holds
for *all* remaining positions. This includes the case with
no even positive labels.

By §§1–4 we need only consider all \(d_i\) odd with all
\(\ell_i>0\). Choose an endpoint \(i\) with siblings, which
exists on a genuine wall. Use \(w=f\) as before. We will
exclude \(\ell_i>0\). The edge order available in the
determinant, after removing the transverse power \(r-2\),
is
\[
                       r-k_i+v_i-2 .
\]
Indeed at generic transverse directions this is exact by
the distinct monomials in (2) of
[the edge analysis](A_WALL_COMPLEX.md). The same order
holds in \(w\) since \(f_X\ne0\) at the edge point.
We may prepare \(R\) as a monic degree-\(\ell_i\) factor
in \(w\) with analytic transverse coefficients by
Weierstrass preparation. In particular if a leading
nonzero group of its selected roots after transverse
scaling is specified, their sum at that order is polynomial
in all directions, provided the other selected roots have
higher order. This follows from the coefficient of degree
\(\ell_i-1\). We will also use monic polynomial initials
directly where two orders coincide.

### 5.1. At least three active positions

The only neighbor \(j\) of \(i\) is a single letter. Thus
\(v_i=1\), and there are \(c=r-k_i-1\ge1\) distant letters.
The exact order available is \(c\). Apply the arrival
calculation of [the edge analysis](A_WALL_COMPLEX.md), §5,
or [the path proof](WALL_TERMINAL.md), §§4–5, to the
numerator and the matrix, with the following checks.

* At \(\zeta=-1\) every active shifted label is even.
  All active steps are blue in the terminology there.
  The immediate tail of \(i\) gives the required red
  witness of shifted cost one. Replacing its sibling
  letters by their ratios to \(x\) is a regular coordinate
  change at this edge and leaves all distant heights
  unchanged. Label the successive positions down the
  active chain by \(l=1,\ldots,h\), starting with \(j\).
  The \(l\)-th first cost in \(X_0=X(0,y)\) is
  \[
                   s_l=1+\sum_{a=1}^l P_a,
  \]
  and its term involving this position at that cost is
  \[
       C\,T_0\prod_{a=1}^l h_{P_a}(Y_a),\qquad C\ne0.
  \]
  Here \(T_0\) is the sum of the new sibling directions,
  and \(Y_a\) gives all directions at position \(a\).
  In fact \(C=P_1((-1)-1)/m^2\) by the minimal path
  formula. It uses only vanishing of the shifted powers
  on cancellation in the numerator, an immediate red
  first displacement and simple edge derivative. A red
  witness on this same arm would cost at least two extra
  degrees because the first step is single and all active
  shifted labels are even. In particular the final
  possibly multiple position has only its \(h_{P_h}\)
  term. No division by \(1+\zeta\) enters these numerator
  assertions.
* Use all transverse directions scaled by \(\epsilon\).
  At cost \(s=s_l\) set \(w=\epsilon^{s-1}Z\).
  With \(M\) the log Hessian on the arriving position
  of the displayed term times \(f_X|_{\rm edge}\),
  extended by zero on the later ones, the leading
  determinant is proportional to
  \[
                   a^t\operatorname{adj}(ZD-M)a                \tag{8}
  \]
  on all remaining letters with their height vector
  \(a\). The diagonal \(D\) uses each remaining direction
  itself, **except** at the immediate letter \(j\), where
  it is zero. Indeed its layer is \(1+x=0\).
  To check (8) without invertibility of \(D\), take
  the same unit two-by-two pivot as in §1 on the edge
  and any remaining letter, and adjust vectors to the
  mixed-height hyperplane. Earlier diagonal blocks,
  of orders \(s'<s\), are invertible at their own orders,
  since each earlier position is single or a sibling
  with independent diagonal linear term. Mixed entries
  to remaining letters are \(O(\epsilon^s)\) by the
  path costs. On the adjusted vectors the outer square
  costs at least \(s+1\) and the pivot corrections at
  least \(2s\). In \(X=X_0+w/B_0+O(w^2)\), \(B_0\)
  being \(f_X\) at \(w=0\), the linear angular terms of
  \(\log B_0\) on remaining letters are exactly their
  linear layers. Thus (8) follows by eliminating earlier
  blocks, which cannot affect the leading remaining
  block. Adjustment to the mixed-height hyperplane
  tends to the adjustment to \(a^\perp\). The rule
  includes the case of a single remaining letter.

The key change at this real root is the very first pencil.
Write \(M_j\ne0\) for the scalar immediate entry of \(M\).
It is independent of all distant directions. Up to their
product (8) is
\[
 Z^{c-1}\left(a_j^2 Z-M_j\sum_{\rm distant} a_l^2/Y_l\right).
\]
Its unique nonzero root has a pole in each distant letter
and cannot be selected. At every subsequent single arrival
with later positions still present, \(D\) is now invertible.
The unique nonzero root is
\[
 \frac{M_{ll}}{Y_l}\,
     \frac{\sum_{b>l} a_b^2/Y_b}
          {a_l^2/Y_l+\sum_{b>l} a_b^2/Y_b},
\]
where the sum is over later letters. Its denominator can vanish
by varying one later letter with the numerator nonzero, so
again selection is impossible.

A final block of size \(t\) contributes \(t-1\) nonzero
roots. For \(t=1\) this is empty. For \(t\ge2\) it uses
the contrast pencil
\[
       Z\operatorname{diag}(p)-C_* D^2_{\log}h_n(p)
                         \quad\text{on }\mathbf1^\perp,          \tag{9}
\]
with \(n=P_h\) even, \(p=Y_h\) and \(C_*\ne0\) depending
only on earlier directions. This pencil is irreducible
and its trace has a pole, as checked below. Thus none
can be selected. The first root, further single roots
and final roots number \(1+(c-t)+(t-1)=c\), all roots
at the edge. This excludes \(R_i\) of positive degree
in every such rank.

### 5.2. Contrast tests

Here and below the determinant on \(\mathbf1^\perp\)
means the determinant in any constant basis of that
hyperplane, up to a fixed factor. For
\[
              ZD-M,\qquad D=\operatorname{diag}(p_a^d)
\]
the sum of the restricted generalized eigenvalues is
\[
 \operatorname{tr}(D^{-1}M)
   -\frac{\mathbf1^tD^{-1}MD^{-1}\mathbf1}{\sum p_a^{-d}}.      \tag{10}
\]
This is the trace with the \(D\)-orthogonal projection
onto the hyperplane inserted. A genuine pole at nonzero
coordinates forbids full selection by a monic polynomial
with polynomial coefficients.

For the irreducibility test let \(t\ge2\), take all \(p=1\),
and suppose \(M\) has common contrast eigenvalue \(\mu\).
Perturb by \(\delta_a\). If the first-order pencil around
the common root has the form
\[
        (Z-\mu+L(\delta))I+
                       b\operatorname{diag}(\delta_a)
             \quad\text{on }\mathbf1^\perp,\qquad b\ne0,        \tag{11}
\]
its determinant is irreducible over the direction field.
Indeed these independent diagonal entries give the sum of
products omitting one entry, irreducible by inversion and
absence of monomial factors. Any monic factorization extends
over the normal local ring at equal letters since the
leading coefficient is a unit there. Both factors would
vanish at the common root, contradicting irreducibility of
the initial. This also handles \(t=2\), when the degree is one.

For \(M=D^2_{\log} h_n\) compute from
\(\prod(1-zp_a)^{-1}\). The Hessian of that generating
function is the function times
\[
 \operatorname{diag}\!\left(\frac{zp_a}{(1-zp_a)^2}\right)
                    +uu^t,\qquad u_a=\frac{zp_a}{1-zp_a}.
\]
The outer term has zero first variation on contrasts at
equal letters. Thus
\[
 \mu_n=\binom{t+n}{n-1},\qquad
 b_n(d)=-\mu_n\left(1-d+\frac{2(n-1)}{t+2}\right).             \tag{12}
\]
Here \(b\) is for \(ZD-M\) and follows by differentiating
the displayed diagonal term. For (9), \(d=1,\ n\ge2\),
so \(b_n(1)\ne0\) and all roots are generically nonzero.

In (10) for (9), dropping \(C_*\), take
\(p_1=\cdots=p_{t-1}=1,\ p_t=-1/(t-1)\).
For \(t=2\) the numerator is
\(\sum_{a=0}^n(-1)^a(n-2a)^2=n(n+2)>0\) for even \(n\).
For \(l=t-1\ge2\) it is the coefficient of \(z^n\) in
\[
 \frac{lz((1-z)^{-2}-(1+z/l)^{-2})+
            z^2(l/(1-z)+1/(1+z/l))^2}
           {(1-z)^l(1+z/l)}.
\]
This is positive by expansion, grouping one \(1-z\) with
\(1+z/l\) in the denominator. Thus (10) has the asserted
pole. This completes the check of (9).

## 6. All odd, only two active positions

If just one endpoint has siblings use that endpoint.
Here \(v_i=1,\ r=k_i+1\), so the available order is zero.
Suppose both have siblings. Orient them as \(i,j\) with
\(m=P_i,\ n=P_j\), taking \(m=2\) if either shifted label
is two. Use sibling directions \(y\) at \(i\), write
\(Y=\sum y_a\), and put \(p=(p_1,\ldots,p_t)\) at \(j\)
with \(t=k_j\ge2\). There are no distant letters.
Put \(z=x+1\), using \(z\) for its direction also.
By the same symmetry and order argument as in §2, the
full sibling face of \(R\) is
\[
               (1+x+\sum y_a)^{\ell_i}.                         \tag{13}
\]
Indeed the symmetric simplex now comes from one active
position of degree \(\ell_i\) with its own inactive tail,
oriented with \(i\) first. The corresponding restriction
of the homogeneous initial \(U_i\) is \((z+Y)^{\ell_i}\).

### 6.1. The initial including siblings

Let \(W=z+(2/m)Y,\ L=z+Y\). The analogue of (2), **before**
setting the sibling directions to zero, is the determinant
on the contrasts of the log Hessian in \(p\) of
\[
 \begin{cases}
   W(L\sum p_a+\sum p_a^2)&n\ge4,\\
   L^2\sum p_a+L\sum p_a^2-(2z+Y)h_2(p)+s_{(2,1)}(p)
                                              &n=m=2 .
 \end{cases}                                                     \tag{14}
\]
Again \(U_i\) is a monic divisor, since the removed sibling
direction factors do not depend on \(z\).
For verification put \({\cal X}=(1,x,y_1,\ldots)\),
unscaled. Up to the nonzero denominator factors already
absorbed in the symmetric powers, the character is
\[
 \begin{split}
 f={}&\prod_{a,b}(1-{\cal X}_a p_b)^{-1}
   \big[h_{m-1}({\cal X})-h_{m+n-1}({\cal X})h_n(p)\\
  &\hspace{35mm}+h_{m+n}({\cal X})s_{(n,1)}(p)
                         +O((p)^{n+2})\big].                    \tag{15}
 \end{split}
\]
This is the two-tail alternation of
[the edge analysis](A_WALL_COMPLEX.md), §5, applied at
\(j\). The first incoming exponent raises the center
shifted label by \(n\) and the second by \(n+1\).
Equivalently expand in permutation cosets for the
\(j\)-tail. The \(j\)-group receives the first outside
entry with exponent \(n\), and replacing the next tail
entry raises cost by one. Receiving the following outside
entry costs at least \(m+n\). Two entries cost more.
The remaining center block with one entry shifted
still has symmetric-power character.

Since the linear part of \(h_{m-1}\) is \((m/2)W\), implicit
inversion at fixed \(w\) gives the first line of (14) from
the log denominator inverse \(L\sum p_a+\sum p_a^2\)
through degree two. For \(n=m=2\), \(h_3({\cal X})\)
has linear part \(2z+Y\) and \(h_4\) has constant one,
giving the second line. This proves (14) with the pivot
estimates of §1.

For \(n\ge4\) the determinant in (14) is \(W^{t-1}\)
times the contrast determinant of
\[
                          \operatorname{diag}(p_a(L+4p_a)).
\]
The latter has no positive-degree monic divisor in \(L\).
Indeed it is irreducible over the direction field by (11)
with common root \(-4,\ b=4\), and (10) has numerator
\(-4t\) in the fraction there for \(M=-4\operatorname{diag}(p_a^2)\).
Consequently \(U_i=W^{\ell_i}\). By (13) this requires
\(m=2\) and \(\ell_i\le t-1\).

### 6.2. The two shifted labels equal to two

For \(m=n=2\) in (14) keep \(Y\) generic and let
\(p\mapsto\delta^2 p,\ z=-Y+\delta h\). After dividing by
\(\delta^4\) the leading matrix on contrasts is
\[
                 h^2\operatorname{diag}(p)+Y D^2_{\log}h_2(p).
                                                                    \tag{16}
\]
The \(2(t-1)\) roots of (14) in \(z\) all have this
scaling, with nonzero leading displacements, since (16)
has full degree and invertible constant term generically.
The monic divisor \(U_i\) therefore selects a nonempty
monic factor of the determinant of (16), with coefficients
polynomial in the directions including \(Y\). Indeed
translate by \(-Y\), divide by \(\delta^{\ell_i}\), and
take the initial. Negative powers cannot occur by the
root bound. The other sibling coordinates can be chosen
independent of \(Y\).

By (9) this polynomial is irreducible in \(h^2\) over
the direction field. It is irreducible in \(h\) as well.
In fact, with \(\mu\) a root of (9) for \(C_*=1,\ n=2\),
the further equation \(h^2=-Y\mu\) is quadratic over the
field generated by \(\mu\), by the simple valuation in the
independent variable \(Y\). Thus the entire determinant
must be selected. The sum of squared roots now has the
pole of (10) multiplied by \(-2Y\), impossible.

### 6.3. Shift two against \(n\ge4\)

Here \(m=2\). Return to common scaling
\((y,p)\mapsto\epsilon(y,p)\). The first line of (14)
has \(t-1\) nonzero roots in the linear coordinate
\(w/\epsilon=L+O(\epsilon)\), already excluded. The
remaining \(t-1\) roots are found by setting
\(w=\epsilon^{n-1} Z\). At this scale the leading matrix
on contrasts, up to a nonzero scalar, is
\[
 4Z\operatorname{diag}(p_a^2)+D^2_{\log}
       \big((n/2)Y h_n(p)+s_{(n,1)}(p)\big).                    \tag{17}
\]
For precision, in (15) at \(w=0\) the center root with no
\(p\) is \(x=-1-\sum y_a\). At this point the linear term
of \(h_{n+1}({\cal X})\) in the siblings is
\(-(n/2)\sum y_a\), while \(h_{n+2}\) has constant one.
Thus the first \(p\)-dependent part of \(X_0\) is exactly
the potential in (17), in order \(n+1\).
Also \(\log B_0\) at \(w=0\) has first \(p\)-terms
\(\sum p_a^2\), with no mixed sibling term at that order,
since \(\sum{\cal X}_a=0\) before the displacement.
Now in \(X=X_0+w/B_0+O(w^2)\) the \(w^2\)-terms involving
\(p\) cost at least \(2n-1>n+1\).
The outer square on adjusted neighbors costs at least
\(n+3\), and the mixed entries with the sibling block
cost at least \(n+1\), since the \(p\)-derivative must
hit a displayed term or a later one. Eliminating the
order-one siblings does not alter (17).

This time put \(d=2\) in (12). The first variation
\(b_n(2)\) can vanish at \(t=2n-4\). But the second
summand in (17) includes
\(s_{(n,1)}=h_1h_n-h_{n+1}\). On contrasts the Hessian of
\(h_1\) is \(\operatorname{diag}(p_a)\), whose contrast
variation relative to \(D=\operatorname{diag}(p_a^2)\)
contributes as well. More explicitly the coefficient for
\(s_{(n,1)}\) is
\[
                t b_n(2)+h_n(\mathbf1)-b_{n+1}(2).
\]
The product of gradients contributes no first-order
variation on contrasts. When \(b_n(2)=0\), the remaining
terms are strictly positive since \(b_{n+1}(2)<0\).
Otherwise use the independent coefficient of \(Y\).
Hence (11) gives irreducibility of the determinant of
(17). Its constant term is generically nonzero, already
by the highest power of \(Y\) at equal letters.

To see the pole in (10) it suffices to use the coefficient
of \(Y\), with \(M=D^2_{\log}h_n\). When \(t\ge3\), on
\(\sum p_a^{-2}=0\) let \(p_1\to0\), fixing the letters
from the third onward at one and choosing \(p_2/p_1\to
\mathrm i\). The contraction in the numerator starts with
\[
           (1+\mathrm i)p_1^{-3} h_{n-1}(1,\ldots,1)
\]
from the two diagonal terms, nonzero. When \(t=2\)
use \(p=(1,\mathrm i)\). The contraction is
\(\sum_{a=0}^n (n-2a)^2\mathrm i^a\), nonzero for every
even \(n\ge4\). In fact the real part for \(n=4d\) is
\(16d(d+1)\), and the imaginary part for \(n=4d+2\) is
the same \(16d(d+1)\), by pairing terms. Thus (17) is
also impossible. The linear and later roots together
account for the edge order \(2(t-1)\). This finishes
the all-odd proof.

## 7. Independent character controls and scope

Run [the exact checker](tools/check_a_wall_odd.py) with

    python -B tools/check_a_wall_odd.py

The direct side forms full logarithmic Hessians by interlacing
integer rows, summing the multiplicity-weighted outer products
of the first \(N-1\) centered weight entries scaled by \(N\).
For the expected form it instead uses the stated lower-rank
pencils. All comparison directions are specified in the
checker. It compares the coefficient of the indicated total
degree in the scaling variable, checking that every earlier
coefficient vanishes. It uses more integer interpolation points
than the degree bound in the moving edge parameter, so the
equality up to a single nonzero constant is polynomial on
each tested section. The A2 rational tests likewise use
interlacing to compute the two characters and log Hessian.

| Ordinary labels | Test | Determinant orders |
| --- | --- | ---: |
| \((0,1,1,2)\) | Both types of cubic corrections in (1) | 6 |
| \((0,2,3,1,0)\) | Both neighboring blocks multiple in (1) | 9 |
| \((0,1,1,0,0)\) | Second line of (14) | 7 |
| \((0,3,3,0)\) | First line of (14) | 4 |
| \((0,1,3,0)\) | Linear and delayed forms (14), (17) | 4, 6 |
| \((0,1,3,0,0,0)\) | Resonance \(n=t=4\) | 10, 16 |
| \((0,1,1,1,0)\) | First and final arrivals in (8) | 7, 9 |
| \((0,1,1,1,1,0)\) | All three arrivals in (8) | 10, 14, 16 |

These checks do not replace the arbitrary-rank arguments.
This note assumes the residual edge-polynomial description
and the separate vanishing at even ordinary labels. It does
not address disconnected support or a single active node.
