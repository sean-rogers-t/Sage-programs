# The first projected angular coefficient without a linear term

This project deduction generalizes
[the projected variation argument](A_STRICT_ROUTE_PROJECTED.md)
to an arbitrary Hessian order between the adjusted radial
order and the largest pin. Throughout, assume the real
[adjusted comparison](A_STRICT_CONTACT_ADJUSTED.md) with
\(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\),
\[
   0<\rho\le h\le p<C<1+\rho,\qquad
      h=-\nu DG(0),\qquad
      \delta=C-p,\quad\alpha=C-\rho .
\]
Write \(v\) for the leading marked normal, \(U\) for the
span of normalized angular residues, and assume **\(v\in U\)**.
Use \(K=\lambda^\perp\) in the sum-zero space,
\(\pi=\operatorname{pr}_K,\ L=\lambda(X),\
x=L/\|\lambda\|\), and
\[
   P_C=\pi G(\epsilon^C X),\quad m=\nu P_C,\qquad
   H_m=[\epsilon^m]\,\epsilon^{-C}
                  (g(\epsilon^C X)-g(0)).
\]
The first coefficient is \(P_m=\pi\nabla H_m\).

**Theorem.** Suppose \(m<1\) and
\(\nu(\epsilon^C\pi DG(0))>m\). Then
\[
   2\delta\le m\le3\delta,\qquad
   \deg H_m\le4,\qquad P_m=x^2 D(X),
\]
where \(D\) is affine with \(D(0)\ne0\). Moreover if
\(m<3\delta\), then \(D\) is constant and \(m\ge C-h\).
This result does not assume a comparison of \(q\) with
\(\alpha\).

## 1. The homogeneous term

By [the early bound](A_STRICT_SECOND_EARLY.md) the full
gradient starts its nonconstant variation at order at
least \(\delta\). Thus \(m\ge\delta\). The drift calculation
in §2 of the projected variation argument works with
\(\delta\) in place of its \(\alpha\), since it uses
only that full lower bound and \(p>0\). In particular
\[
 m\le3\delta,\qquad
 \Delta P_m=\text{constant}
      -[m=3\delta]\,4\pi B X ,
 \qquad
               \Delta P_m=0\quad\text{if }m<2\delta .
\]
Here the brackets denote the truth indicator. In this
note \(B\) is the pin matrix of that proof, built from
the offsets \(r\) at maximal pins. We use \(L_0\) for
the positive weighted graph Laplacian there, so
\(Br=L_0\lambda\). If \(m=3\delta\) then
\(L_0\lambda=\kappa_0\lambda\) for \(\kappa_0>0\), by
the vanishing of the projected constant at \(2\delta\).
We need no relation between \(r\cdot\lambda\) and zero.

Use the full angular family at displacement order \(C\),
with all the scaled angular columns, no radial change,
and common translation added. It has rank \(n-2\) inside
\(L=0\) and lies in no proper affine subspace there.
For this last fact the tangent space is the varying span
of the normalized angular residues with common translation.
A fixed normal in the complement of the initial slow residues
would therefore be annihilated by all marked normals on
the fastest angular family, since \(v\in U\) holds identically.
This is excluded by strict curvature, as in §2 of the
early bound. The angular velocities lie in \(K\) in residue
by the symmetry estimates in that proof.
Since \(m<1\) and the linear coefficient is absent,
\(P_m=DP_m=0\) along the family, by shifting the estimates
at the moving angular parameters.

Suppose \(\ell=\deg H_m\ge5\). Write \(F=(H_m)_\ell\).
As in §2 of the projected argument, the full degree-\(i\)
gradient has order at least \(\min(i\delta,m)\) for
\(i\ge1\) by induction using the scalar Weyl equation.
In particular \(F\) is harmonic since \((\ell-1)\delta>m\).
If \(L\nmid F\), the family closure is a hypersurface
in \(L=0\) and the highest part of its equation gives
a codimension-two component \(V_0\) over the algebraic
closure with
\[
                F=\nabla F=D^2F=0\quad\text{on }V_0 .         \tag{1}
\]
Indeed the first and second derivatives of \(H_m\)
with at least one direction in \(L=0\) vanish on the
family. Take highest parts and recover the missing
second derivative by harmonicity and then the value and
gradient by homogeneity. We will exclude both \(L\mid F\)
and (1).

## 2. Moving to a nearby displacement order

If \(\gamma=\nu g(0)>p\), the first meeting argument
in §3 of the projected proof applies verbatim with
\(\delta\) in place of its \(\alpha\), except that the
first meeting may already occur at the original scale.
Explicitly decrease \(C\) by
\(\min_{i\ge2}(s_i-\delta)/(i-1)\), where \(s_i\) are
the projected gradient orders in each degree.
This is nonnegative and at most
\((m-\delta)/(\ell-2)<\delta\). A term of degree at
least \(\ell-1\) attains the projected bound at the
new scale, including when \(m=\delta\). The full
gradient satisfies the same lower bound by the scalar
induction, starting with the linear term of order at
least the new scale minus \(p\). The quartic proof used
there gives degree at most three for the potential, a
contradiction.

Assume \(\gamma\le p\), choose a sufficiently small
positive rational \(\eta\) and put
\[
 b=C-\eta,\quad d=b-p,\quad t=b-\gamma,\quad
 u=m-(\ell-1)\eta,\quad D_*=t+u .
\]
Thus \(0<u<3d\), \(t\ge d\), and we can avoid \(u=d,2d\).
The expansion (5) of the projected proof now gives
\[
 \log\big(g(\epsilon^b X)/g(0)\big)_{\ge2}
      = c_2 L^2+c_3 L^3+
        \epsilon^{D_*}F/\Gamma+o(\epsilon^{D_*}),\qquad
             \nu c_2\ge t+d,\quad \nu c_3\ge t+2d ,           \tag{2}
\]
where \(\Gamma=\operatorname{res}\epsilon^{-\gamma}g(0)\).
To verify this, all lower spatial degrees at orders
through \(u\) are purely radial in the gradient by the
small decrease in scale. Their degree-\(i\) costs are
at least \(id\), by the scalar divergence induction
at \(b\) with all nonradial components absent through
that order. Thus only the linear and quadratic gradient
parts can occur below the homogeneous term. The linear
scalar ratio uses \(L+O(\epsilon)\), with \(u<1\), so
taking the logarithm gives (2). When \(u<d\), no lower
radial variation survives. We may avoid equality
\(\nu c_i=D_*\) by the distinct scaling slopes.
The radial chain rule gives \(\partial_w F=0\), since
the degree-\((\ell-2)\) gradient has order strictly above
\(u\), as in the same proof.

Here is a useful strict bound whenever cancellation matters.
Let \(h_2=\nu c_2\), with value infinity allowed.
Then
\[
  \min(h_2,D_*)<2b,\qquad
              h_2>D_*\ \Longrightarrow\ u<b .                \tag{3}
\]
If \(m\le C\) this follows from the strict inequality \(u<b\)
and \(t<b\). If \(m>C\), every nonradial row of \(DG(0)\)
has positive order, by the projected order. Thus its
leading matrix at order \(-h\) is \(\tau\lambda\lambda^t\)
with \(\tau\ne0\). Since \(b-h<b<u\), the actual quadratic
scalar divided by the central value and half the square
of the linear term have orders \(t+b-h\) and \(2t\),
both less than \(D_*,2b\). They could cancel in their
first order only if \(\gamma=h,\ \tau\Gamma=1\).
Here \(h<C<m<1\). Put \(v_r=\dot{\log s}\).
The exact radial equations give
\[
   \lambda\cdot v_r
       =\epsilon^h((h-A)\Gamma+o(1)),\qquad
               DG(0)v_r=-A\lambda+o(1).
\]
Indeed \(G(0)=\lambda+O(\epsilon)\) and
\(G(0)\cdot v_r=(\dot{\ }-A)g(0)\).
All mixed and \(KK\) entries of \(DG(0)\) are \(o(1)\)
by symmetry, so the second equation gives
\(\tau(h-A)\Gamma=-A\), contradicting \(h>0\).
This proves (3).

## 3. Chord costs

Take first \(u<d\). Then \(t>u\), the nonlinear log
starts with \(F/\Gamma\) at order \(D_*\), and the
full gradient first varies at \(u\). The
[large-scalar cycle theorem](A_STRICT_CONTACT_CYCLE_FACTOR.md)
gives cycle support without low chords for the cliques
\(2u_{ij}<D_*\) and excludes the factor \(L\).
Here \(u_{ij}\) are the reference edge orders in the
symmetric gauge at \(b\). There is no equality
\(2u_{ij}=D_*\) after the small generic decrease of scale.
Thus (1) holds and the [complex normal test](A_STRICT_ROUTE_CONE.md)
gives the contradiction directly. In detail the shifted
log starts in nonlinear degrees at \(D_*\), all crossing
pair products agree past this order with the reference
at the generic point of \(V_0\), and \(u<b\) for the
single-letter estimate.

Suppose \(u>d\), and set
\[
             d_2=t+d,\qquad d_3=\min(t+2d,D_*)>d_2 .
\]
The entire cost proof of §4 of the projected argument
up to its last use of a nonzero quadratic coefficient
works with just the bounds in (2). In particular loop,
pair and triangle discrepancies cost at least \(t,d_2,d_3\),
respectively, using the real internal-triangle sign test.
For length at least four, the reference comparison
modulo order \(D_*\) uses \(d_3+d>D_*,\ d_2+2d>D_*\)
and \(d_2<2b\). A low chord for the cliques
\(2u_{ij}<d_2\) gives strict comparison, and on a support
with the low pairs forming a matching the contributing
cycle is unique. Products of two or more simple cycles
give no discrepancy through \(D_*\) in total length
at least four. Thus \(F\) is a sum of length-\(\ell\)
cycle forms with no low chord.

On such a cycle, *every chord*, including one involving
the omitted slot if present, has actual pair cost
\(e_{ij}\ge d_3\). Indeed splitting along it gives
two cycles of cost at least \(d_3\), one of cost at
least \(D_*\) by \(\ell\ge5\) and the matching property.
The sum of their costs is \(D_*+e_{ij}\) for nonzero
chord product. This gives the following cases.

* If \(h_2<d_3\), every chord with two active endpoints
  must have reference pair cost \(2u_{ij}=h_2\),
  since the discrepancy at the center has order exactly
  \(h_2\) by (2). By (3) this is a pin threshold. Apply
  §6 of the projected proof. On any cycle the active
  vertices are connected by their chords. Dropping the
  omitted slot by setting it to zero therefore gives
  a sum of harmonic polynomials on disjoint pinned blocks.
  There are at least two active blocks by the nonvanishing
  of the exposed face when all active letters are pinned
  together. Each summand is squarefree by the positive
  definite metric, so both \(L\mid F\) and (1) are
  impossible by the disjoint-block argument.
* If \(h_2\ge d_3\) and \(d_3<D_*\), each chord has
  reference pair cost at least \(d_3=t+2d\) as well.
  The coefficient \(c_3\) in (2) has order exactly \(d_3\).
  In fact the linear part of the radial log equation at
  that order has drift derivative
  \(-2(L_0\lambda)\cdot X/\Gamma\ne0\).
  Products involving the logarithmic quadratic cost at
  least \(h_2+d>d_3\), so the cubic Laplacian must supply
  that term. Choose an active chord. The two first
  derivatives of its actual pair product \(P_{ij}\)
  at zero have exact order \(d_3\) by the nonzero pure
  cubic, since the reference derivatives cost at least
  \(d_3+d\). The mixed second derivative has order at least
  \(D_*\) by (2) and \(d_3+d>D_*\). In the
  [Cramer identity](A_STRICT_CHANGE_PAIR.md)
  \[
       P_{ij}\partial_i\partial_j P_{ij}
          =(\partial_i P_{ij})(\partial_j P_{ij})+2P_{ij}^3
  \]
  the left side costs strictly more than \(2d_3\)
  by the chord bound, while the right side costs exactly
  \(2d_3\), a contradiction.
* If \(h_2\ge d_3=D_*\), then by the choice of scale
  \(h_2>D_*\) and \(\nu c_3>D_*\).
  Enlarge the low cliques to \(2u_{ij}<D_*\), possible
  by (3). The chord bound gives no low chord also for
  this new partition, since the pair discrepancy at
  zero has order strictly above \(D_*\). No equality
  occurs in the reference threshold by the distinct
  slopes in \(\eta\). Crossing pairs now cost at least
  \(D_*\), as do crossing triangles by the individual
  triangle comparison. All longer crossing cycles cost
  at least \(D_*\), since their references cost more.
  Moreover any such longer cycle of cost \(D_*\) would
  contribute visibly, by the same order comparison and
  uniqueness on its support. Thus path interchange gives
  fixed gaps on crossing pairs for the length-\(\ell\)
  cycles, since no higher degree occurs at \(D_*\).
  This is the argument of the large-scalar cycle theorem,
  giving \(L\nmid F\).

  In this last case (1) applies and the complex normal
  test again gives a contradiction. To verify its inputs,
  the order-\(D_*\) nonlinear log at a translated point
  is the translated \(F/\Gamma\) after its affine terms
  are removed. Thus the Cramer equation at generic
  displacement gives the mixed derivative constraint,
  and at the generic point of \(V_0\) all pair products
  agree strictly past \(D_*\) with their references.
  The reference entries have positive orders and the
  actual loops also have positive orders. Hence the
  crossing triangle and quadrilateral argument of §5 of
  the early comparison applies, including when some
  internal triangles have reference order below \(D_*\).
  The single-letter argument of §5 of the projected
  proof applies by \(u<b\). Alternatively a low clique
  of at least \(n-2\) slots is impossible directly,
  since each cycle uses at most two vertices from it and
  has length \(\ell\ge5\). This is all the single-letter
  bound has to exclude in the complex normal test.

This proves \(\deg H_m\le4\).

## 4. Consequences of low degree

Use §7 of [the projected proof](A_STRICT_ROUTE_PROJECTED.md).
The restriction of \(H_m\) to \(L=0\) is constant by
triple vanishing on the nonaffine angular family. Likewise
\(\partial_x H_m\) there is constant by double vanishing.
Hence \(P_m=x^2D(X)\) with \(D\) affine. If \(D(0)=0\),
its \(xx\) derivative must vanish throughout the angular
family by transport of the angular coefficient at the
origin. Nonaffinity forces \(P_m=x^3D_0\) for a constant
nonzero vector \(D_0\).

In this case the Laplacian forces \(m=3\delta\) and
\(\pi B K=0\) by §1, so \(\operatorname{rank} B\le2\).
But \(Br=\kappa_0\lambda\) with \(\kappa_0>0\).
The rank argument of §1 of the projected proof needs
only these two conditions here. Indeed each active
maximal pin clique contributes rank at least one.
There are at least two such cliques by the exposed
face test. Rank two would therefore require two rank-one
active cliques, one with at least three active slots.
On such a clique the off-diagonal entries of \(B\)
would give additivity of the cubes of three distinct
offset differences around a triangle, impossible.
This proves \(D(0)\ne0\) even when \(r\cdot\lambda=0\).

Now \(\Delta P_m\) has nonzero constant term \(2D(0)\),
giving \(m\ge2\delta\). If \(m<3\delta\), the degree-four
potential is harmonic by the divergence induction, so
it vanishes since it is divisible by \(x^2\). Hence
\(D\) is constant. If \(m<C-h\), the **entire** Hessian
of \(H_m\) vanishes on the family by shifting the full
linear bound. Its \(xx\) entry restricted to \(x=0\)
is then affine linear with nonzero derivative
\(2D(0)\) along \(K\), again impossible by nonaffinity.
This proves all assertions.

## 5. Application when the Hessian starts at the radial order

**Corollary.** If \(h=\rho\) and \(q>\alpha\), a competitor
with \(v\in U\) is impossible. This includes \(p>\rho\).
Together with the [transverse result](A_STRICT_CHANGE_TRANSVERSE.md)
and [the equal-pin comparison](A_STRICT_ROUTE_RANK_ONE.md)
it excludes \(h=\rho,\ \rho\le p<C,\ q>\alpha\).

First suppose \(\alpha>2\delta\).
Then \(m>2\delta\). Indeed otherwise \(m<1\) and
the projected linear term is absent through \(m\) since
the full linear term has order \(\alpha\).
The theorem would give \(m\ge C-h=\alpha\), impossible.
At the pin scale the jets
\[
   J=\epsilon^p D^2g(0),\quad T=\epsilon^{2p}D^3g(0),
       \quad R=\epsilon^{3p}D^4g(0)
\]
therefore satisfy
\[
 \nu J=p-h=\alpha-\delta>\delta,\qquad
          \bar T=c_0\lambda^{\otimes3},\qquad
          \nu R>-\delta .
\]
For \(T,R\) use the full gradient orders
\(\min(i\delta,m)\) from §1 with \(i=2,3\), and that
the projection is absent through \(2\delta\).
The differentiated Weyl equation at the pin then gives
\(L_0\lambda=\kappa_0\lambda,\ c_0=2\kappa_0/\|\lambda\|^2>0\)
as in §1 of the [isolated cubic proof](A_STRICT_DEFORM_DRIFT.md).
There are at least two active maximal pin cliques by the
same exposed-face argument as before.

If \(\gamma>p\), §2 of that proof gives the contradiction.
The triangle discriminant there uses only the first three
jets, the pin Laplacian relation, two active cliques and
reality, with no prior isolation of the growth. In fact it
forces each active clique to contain at least half the
total squared norm of \(\lambda\), then each of exactly two
cliques to have at most two active slots. The case
\(\gamma=\infty\) is included there by a tiny generic shift.
If \(\gamma\le p\), §§1–3 of
[the weighted identities](A_STRICT_DEFORM_PIN.md)
give constancy of \(w\) on all active letters. Their inputs
are exactly the first three scaled jets, real letter ratios,
and \(0<\gamma\le p\), needed to give
\(0\le\nu(\epsilon^p/g(0))<p\). Thus the sole remaining
growth pattern isolates one omitted slot. The isolated
cubic proof now excludes this by its theorem with
\(\tau=\delta\). All its strict order assumptions have
just been verified.

Suppose next \(\alpha\le2\delta\).
The first nonconstant gradient order at \(C\) must be
\(\alpha\). If earlier, the first term has no linear
part and cannot be purely radial since a degree-\(i\)
radial term with \(i\ge2\) before the first projected
coefficient has order at least \(\min(i\delta,m)\).
Hence \(m<\alpha\), again contradicting the theorem.
Let \(M=\operatorname{res}\epsilon^\rho DG(0)\). It
kills \(U\), sends \(\bar e\) to \(-A\lambda\), and is
symmetric. At scale \(\beta=\rho+q>C\) the gradient
thus has the form
\[
        G(\epsilon^\beta X)=\lambda+\epsilon^q M X
                                           +o(\epsilon^q)
\]
by regrading. Rank two is excluded by §2 of the
[rank test](A_STRICT_ROUTE_RANK.md) for \(\beta>C\).
Indeed its argument at that scale needs only this expansion
and the corrected one-parameter motion. The single projected
equation in the frozen normal plane has a nonzero linear
term defining a line, and lifting it gives a polynomial
target modulo the fixed direction \(b_0\in K\cap U^\perp\).
The moving conormal kills that direction by the same
transport as in the projected argument.

In rank one, \(M\) is a nonzero multiple of
\(\lambda\lambda^t\), so \(\lambda(\bar e)\ne0\).
Follow the corrected motion at \(\beta\) as in §1 of
[the projected argument](A_STRICT_ROUTE_PROJECTED.md).
The first projected coefficient there must have order
\(s<1\) and form \(b_0 Q(x,y)\) for \(y=b_0\cdot X\),
where \(b_0\) is a fixed unit vector in \(K\cap U^\perp\).
Moreover \(Q\) must have a nonlinear term involving \(y\).
These conclusions use just the displayed expansion,
the varying \(x\), the symmetry on \(K\), the fixed \(U\)
on this motion, and the bounded chamber argument. The
separate estimate \(s<3q\) in that proof is unnecessary.

As in (2) of that argument we obtain
\[
                 m\le s-2(q-\alpha),\qquad
                  \nu(\epsilon^C\pi DG(0))>m .
\]
Thus the theorem applies. The quadratic term \(x^2D(0)\)
necessarily survives at \(\beta\) at order \(m+2(q-\alpha)\).
Consequently \(s=m+2(q-\alpha)\) and every higher degree
there costs strictly more. The resulting \(Q\) has no
nonlinear term involving \(y\), the required contradiction.
This finishes the corollary.
