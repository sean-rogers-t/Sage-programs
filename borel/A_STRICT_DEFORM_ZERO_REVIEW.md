# Checking the angular reductions for a vanishing pin quadratic

This is a local mathematical audit and one shorter project
deduction, in the notation of the
[strict type A program](A_STRICT_SECOND_SESSION.md).
It checks which estimates are available at the change of
displacement scale. It takes as inputs the angular exclusions
and polynomial estimates cited below. It does not claim an
independent proof of all those inputs or address the remaining
nonzero quadratic by itself.

## 1. The precise interface

In the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
with \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\),
the range here is \(0<\rho\le p<C<1+\rho\).
Use \(K=\lambda^\perp\) in the sum-zero space, \(U\)
the span of the normalized angular velocities,
\(v\) the first marked normal, and \(\pi\) the orthogonal
projection to \(K\). Write
\[
 h=-\nu D^2g(0),\quad \alpha=C-\rho,\quad \delta=C-p,
 \quad q=\max_i(C_i-\nu a_i),\quad \beta=\rho+q .
\]
The [bounded scale](A_STRICT_CHANGE_SCALE.md) gives
\(\rho\le h\le p\) and coefficientwise boundedness of
\(G(\epsilon^C X)\). The
[early estimate](A_STRICT_SECOND_EARLY.md) gives
\(\delta\le a\le\min(\alpha,2\delta)\) for its first
nonconstant coefficient order. In particular
\(0<\delta\le\alpha<1\).

The pin tensors
\[
    J=\epsilon^pD^2g(0),\quad T=\epsilon^{2p}D^3g(0),
                  \quad R=\epsilon^{3p}D^4g(0)
\]
are related to the gradient at displacement order \(B\)
by multiplying them respectively by
\(\epsilon^{B-p},\epsilon^{2(B-p)},\epsilon^{3(B-p)}\)
and contracting with \(X,X^2/2,X^3/6\). Polarization over
characteristic zero recovers the exact same order for the
tensor from its associated polynomial.

The case in question has
\[
     \bar J=0,\qquad \bar T_{ijl}=\lambda_i\lambda_j b_l+
         \lambda_i b_j\lambda_l+b_i\lambda_j\lambda_l ,
                                                               \tag{1}
\]
with \(T\) integral. Thus \(h<p\). We distinguish
\(b\parallel\lambda\), the pure cubic case, including
when the projected cubic is zero. Under (1) the vector
\(b\) cannot vanish since
\[
  S=\lambda\cdot\lambda,\quad
      b=a_0\lambda-2D\lambda/S,\quad
  a_0=4\lambda^tD\lambda/(3S^2)<0,\quad
                \lambda\cdot b=-2\lambda^tD\lambda/(3S)>0
\]
by the pin radial equation. Here \(D\) is the negative
pin Laplacian.

The scalar order \(\gamma=\nu g(0)>0\) may be infinite.
For \(0<\gamma\le p\), the
[weighted identities](A_STRICT_DEFORM_PIN.md), §§1–3,
use just the jet and force \(w\) constant on every active
letter. Nonconstant growth and strictness imply exactly one
omitted letter \(o\). For \(\gamma>p\), in the pure case
the triangle discriminant in §2 of the
[isolated cubic proof](A_STRICT_DEFORM_DRIFT.md) applies
even before knowing this growth pattern. Indeed
\(-D\lambda=\kappa\lambda\), \(\kappa>0\),
and \(\bar T=(2\kappa/S)\lambda^{\otimes3}\).
If a single pin cluster contained every active letter,
the growth would be constant everywhere, or there would
be one zero slot and all active ratios would tend to one.
The latter would make the exposed character terms have a
common phase, impossible. With two or more active clusters
the proof of the discriminant contradiction uses only
their coefficient sums, the eigenvalue, the real cycle
products and these jets. It includes a zero central value
by a sufficiently small auxiliary shift.

In the nonpure cases below, the order-\(\delta\)
coefficient of \(G(\epsilon^C X)\) in positive degree
is at most linear. For \(\gamma>p\) the first-meeting
argument in §5 of the
[arbitrary scalar test](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md)
therefore gives boundedness of the full gradient at
order \(p\) and isolates the omitted letter. To check
the scale: at \(p+\zeta\), \(0<\zeta<\delta\),
the normalized scalar order deficit is
\((p+\zeta-\min(\gamma,p+\zeta))/\zeta<1\);
the denominator scale is exactly one in these units.
The assumed jet gives gradient orders at least
\(\zeta,2\zeta\) in degrees one and two. If any higher
degree is unbounded at \(p\), its order first meets
\(\zeta\) strictly between \(p\) and \(C\), since
the order-\(\delta\) term has no such degree.
The quartic obstruction at that first meeting applies
to the full gradient as stated there. The finiteness
of the exponential sum makes the meeting a minimum
over finitely many relevant degrees.

The [large-scalar-order proof](A_STRICT_DEFORM_TIE.md)
now excludes \(\gamma\ge p\), including equality, where
no pin-scale boundedness assumption is needed. For
\(0<\gamma<p\), the
[first velocity test](A_STRICT_SECOND_LARGE.md) gives
the radial bound and equation (1) of the
[block proof](A_STRICT_DEFORM_BLOCK.md).
The remaining inputs needed in the nonpure case are
\[
     0<\eta<D_*=p-1,\qquad
     \nu J\ge\eta,\qquad \nu R\ge-\delta,\qquad
                         D_*+4\eta>\delta                      \tag{2}
\]
on the last tie \(\gamma=1<p\). For the initial
block reduction on a putative \(L_*\ne0\) one instead
uses \(D_*=p-\gamma\ge p-1\), since then necessarily
\(\gamma\le1\). In either case \(C\ge2n/(n-2)>2\)
by §1 there, so \(\rho>C-1>1\).

## 2. When \(q\le\alpha\)

The [augmented angular proof](A_STRICT_SECOND_AUGMENT.md)
has both the fixed-radial angular motions and the adjusted
one at \(C\), including equality \(q=\alpha\).
Its two remaining cases exhaust this side.

* For \(a<\alpha\) all lower potential terms in degrees
  at least two below order \(2\delta\) are pure radial
  quadratics. At order \(2\delta\) the coefficient is
  divisible by \(L^2=(\lambda\cdot X)^2\). Its Laplacian
  is affine, so the degree cannot exceed three: any higher
  top part would be harmonic with a repeated real factor.
  Thus \(T\) is integral with (1), and
  \(\nu R\ge-\delta\). Since \(\bar J=0\), \(a>\delta\).
  Set \(\eta=a-\delta\), giving \(\nu J\ge\eta\)
  and \(p-\eta=C-a>\rho>1\). This does **not** require
  that \(J\) have an actual nonzero coefficient at
  \(\eta\) when \(a=2\delta\).
  The lower bound \(a+1-\alpha\ge2\delta\) is automatic
  then, and otherwise follows from the stopping order in
  §§4–5 there. Since \(\alpha\ge\delta\), this gives
  \(2\delta-\eta\le1\), hence
  \(D_*\ge1-\delta\ge\delta-\eta\), sufficient for (2).
* For \(a=\alpha\), the surviving case of §3 there
  has \(2\delta<1\) and \(\pi G(\epsilon^C X)\) of
  strictly higher order than \(2\delta\).
  Thus terms through this order are univariate, with
  degree at most three in the potential by the Laplacian.
  This is a pure cubic at the pin. In particular the
  order-\(C\) linear gradient term must cost exactly
  \(\alpha\), since \(a=\alpha\le C-h\le\alpha\).
  Therefore \(h=\rho<p\); \(\eta=\alpha-\delta\)
  is strictly positive, \(\nu R>-\delta\),
  \(D_*\ge1-\delta>\delta\), and (2) holds here too.
  In this case one cannot infer \(\nu J>\delta\);
  the argument below avoids that stronger hypothesis.

## 3. When \(q>\alpha\)

Now \(\beta>C\). Split first by \(h=\rho\) or \(h>\rho\).

* For \(h=\rho\), \(p=\rho\) is impossible under
  \(\bar J=0\). For \(p>\rho\) the transverse case
  \(v\notin U\) is excluded by
  [the projection at the radial Hessian order](A_STRICT_CHANGE_TRANSVERSE.md).
  In \(v\in U\), §5 of the
  [general projected estimate](A_STRICT_ROUTE_GENERAL.md)
  excludes \(\alpha\le2\delta\) by the projected variation
  and lifting. For \(\alpha>2\delta\) the projected
  gradient order \(m\) at \(C\) must be greater than
  \(2\delta\): otherwise the linear term is absent
  through \(m\), so \(m\ge C-h=\alpha\), impossible.
  The full gradient order bound \(\min(i\delta,m)\)
  in degree \(i\) gives
  \(\nu J=\alpha-\delta>\delta\),
  \(\bar T\) a pure cube, \(\nu R>-\delta\).
  Thus §4 below applies. Here \(\delta<1/2\), so (2)
  would also be available with \(\eta=\delta\).
* For \(h>\rho,\ v\in U\), the
  [tangent-normal proof](A_STRICT_CHANGE_TANGENT.md)
  gives \(2\delta\le m<1\) and the same full degree
  bounds. At \(m=2\delta\) the degree-two projected
  gradient term is \(x^2 D(0)\), where
  \(x=L/\|\lambda\|\). Integrating in \(K\) leaves
  only a possible radial cube. At \(m>2\delta\) the
  cubic is pure. Thus (1) holds and
  \(\nu R\ge-\delta\). Set \(\eta=p-h>0\).
  Since \(h>\rho>1\) and \(\delta<1/2\), (2) follows.
* For \(h>\rho,\ v\notin U\), let
  \(\ell=\beta-h,\ \tau=\beta-p\), so
  \(0<\delta<\tau<\ell<q<1\).
  The final section of the
  [partial Legendre proof](A_STRICT_CHANGE_LEGENDRE.md)
  excludes \(\ell<2\tau\). The
  [transverse cubic proof](A_STRICT_CHANGE_TRANSVERSE_CUBIC.md)
  excludes equality and yields a pure cubic for
  \(\ell>2\tau\). In this case
  \(\nu J=p-h=\ell-\tau>\tau\),
  \(\bar T\) is pure, \(\nu R>-\tau\).
  The fourth derivative here is estimated at **\(\beta\)**,
  and \(\nu R\ge-\delta\) does not follow just by
  regrading. The separate argument below suffices.
  Alternatively the [isolated cubic proof](A_STRICT_DEFORM_DRIFT.md)
  uses exactly \(\tau\), as required.

These alternatives include both endpoint equalities for
the angular loss and the transverse cubic. The pin order in
this audit is strictly below \(C\). The equality and larger
pin comparisons are separate.

## 4. A shorter exclusion for the pure cubic when \(0<\gamma<p\)

Here is a direct deduction from just the three-jet data
and the moving first target after isolation. In particular it
does not need the fourth derivative, the refined height bound,
or a hypothesis on \(\eta\). Write \(m_i=b_i/\lambda_i\)
on active slots. These values are a single
\(M=-a_0/2>0\). Every maximal pin cluster containing an
active slot has zero coefficient sum since
\(-D\lambda=\kappa\lambda\) with \(\kappa>0\).
Thus \(L_*=0\) in the first velocity proof, since its
active offsets are constant within clusters. Consequently
\(\gamma=1<p\) and \((1-A)\Gamma=\Delta Y_o\).

Choose the valuation-preserving derivation fixing an
isolated ratio as in §1 of the
[sink proof](A_STRICT_DEFORM_SINK.md). Its first active
difference has order \(r<p\). Denote the bounded normalized
velocity residues by \(f_i\), nonconstant on the active
set and constant within pin clusters. Since at least two
residue groups occur, choose maximal clusters \(I,H\)
in different groups and having different velocities.

For any triple in at least two groups define
\(W_{ihl}=\operatorname{res}(V_{ihl}/u)\). Every pair
between groups is \(o(u)\) by \(\bar J=0\), and
the triangle products and sums give
\[
           W_{ihl}W_{ilh}=0,\qquad
           W_{ihl}+W_{ilh}=3M\lambda_i\lambda_h\lambda_l .
\]
For an anchor \(i\), on all slots outside its group
the arrows \(j\to l\) defined by \(W_{ijl}\ne0\)
therefore form a tournament. No path \(j\to l\to s\)
has both endpoints on one maximal cluster. Indeed
\[
                V_{ijl}V_{ils}P_{js}
                         = P_{il}V_{ijs}V_{jls} .
\]
In this situation \(P_{js}\) is a unit,
\(P_{il}=o(u)\), \(V_{ijs}=O(u)\), and
\(V_{jls}\) is integral, a contradiction.
It follows that the cluster \(H\) has exactly two
letters: three tournament vertices would have a
two-step path, and a singleton is impossible by the
zero coefficient sum.

Fix \(i\in I\) and take \(h\in H\) with the arrow
from \(h\) to its partner in the tournament at \(i\).
The angular commutator on this directed pair gives
\[
              \sum_{l\ne i,h,o} (f_i-f_l) W_{ihl}=0
\]
as in §2 of the sink proof. Terms from \(I\)
vanish by the velocity difference. Every third maximal
cluster contributes zero by its zero coefficient sum.
Indeed on a cluster outside the group of \(i\), all
arrows comparing its slots with \(h\) have a common
orientation by the path rule at \(i\). Inside the
group of \(i\) use instead the path rule at \(h\)
and \(W_{ihl}=W_{hli}\). Thus the only remaining
term comes from the partner of \(h\), and it is nonzero.
This is the contradiction.

## 5. Audit conclusion

The [block proof](A_STRICT_DEFORM_BLOCK.md) in conjunction
with the [velocity moment](A_STRICT_ROUTE_MOMENT.md)
gives the required scalar tie on the nonpure branches.
The inequalities in (2) then hold in each such branch.
The [anchored comparison](A_STRICT_DEFORM_ANCHOR.md),
§§1–3, the [two clique moments](A_STRICT_CHANGE_MEANS.md),
§§1–3, and the [sink proof](A_STRICT_DEFORM_SINK.md)
give a contradiction. The pure cases were checked
separately above, including the different fourth derivative
order in the last transverse comparison.
Thus there is no additional branch with vanishing pin
quadratic left by these angular estimates.

For fixed exact algebra checks see the
[coefficient controls](tools/check_a_strict_deform_drift.py),
[order grids](tools/check_a_strict_deform_block.py)
and [directed product checks](tools/check_a_strict_deform_anchor.py).
The orders and cases above are uniform deductions.
