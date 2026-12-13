# Independent review of the mixed F4 determinants

**Assessment.** I found no counterexample or missing implication in the
argument for supports \(12,34,13,24,14,124,134\). In particular, the
width test plus the contracted alternative suffices. On the ordered
Cartan the argument gives \(S_n\) on the \(n\) actual generic inverse
points, subject to the earlier inputs specified below. This review
adds an exact finite exclusion using **one line** and a separate
test of the analytic calculations directly on the four-by-four
Hessian.

Work over \(\mathbb C\) with one irreducible representation of the
simply connected F4 group, whose character lattice is the root
lattice. Write \(d_i\) for ordinary Bourbaki labels, \(C\) for the
Cartan matrix with coroot rows and \(a=C^{-1}d\). Set
\(x_i=t^{-\alpha_i}\) and \(f=x^a\chi_\lambda\). The map is the
logarithmic gradient of \(\chi_\lambda\) up to a fixed linear
target isomorphism. Using either sign of all four log coordinates
gives the same normalized determinant
\[
  J_0=x^{4a}J=\det\big((D_i-a_i)(D_j-a_j)f\big)_{ij},
  \qquad D_i=x_i\partial_{x_i}.
\]
All assertions about monodromy below concern geometric monodromy.

Sections 1–5 review the [vertex proof](F4_MIXED_VERTEX.md),
[upper strings](F4_MIXED_UPPER.md) §§1–4, [other edges](F4_MIXED_EDGES.md),
[finite audit](F4_FINITE_AUDIT.md) and [geometry](F4_MIXED_GEOMETRY.md)
§§1–6. These steps suffice for monodromy. Sections 6–8 separately
review the stronger determinant claims, including supports
\(23,123,234\).

The stronger arguments give the following outcome up to Laurent
units. In this table \(B\) is the forced product of squares on
positive short roots when \(d_3,d_4\) are both odd and one otherwise.
In every row \(K\) denotes a simple irreducible Laurent prime.

| Supports | Determinant | Decisive additional check |
|---|---|---|
| \(14\) | \(K\) | Both edge degrees vanish in the vertex argument |
| \(13,24\) | \(K\) | The separated-end and inner-edge displacements in §6 |
| \(12,34,124,134\) | \(BK\) | The sign and rank-three facet tests in §6 |
| \(23\) | \(K\) | The coincident-string analysis and 122-vector exclusion in §7 |
| \(123,234\) | \(BK\) | The two displacements and alternant quotient in §8 |

I found one sign error in the inner-edge slopes on \(13\). The
corrected values, recorded in §6, still distinguish the two germs.
The four fundamental rays and the full support \(1234\) are outside
this review.

## 1. A shorter finite exclusion

Let \(A\) be the full complement of the simple vertex prime and
\(B\) the forced product from the edge proof, both normalized to
constant one in the lowering variables. Let \(\ell,b\) be their
dominant labels before removing the dominant monomials. The quotient
has labels \(\eta=\ell-b\ge0\), by subtracting the linear support
functions on the dominant chamber. Write \(m=C^{-1}\eta\).
The two opposite coefficients of \(A/B\), at \(0,2m\), are **equal**.
Indeed the centered factors are Weyl invariant and the longest
element acts by negation. Both monomials are unique extremes for any
positive cost, even when some labels of \(\eta\) vanish.

For clarity, rationality follows from uniqueness of the distinguished
prime and the normalization. After clearing denominators let \(R\)
be the primitive integral polynomial representing \(A/B\), with
\(R(0)=k>0\). All factors can be treated as polynomials in the
lowering variables. In particular, the lowest exponent in each
variable of the quotient \(J_0/(BR)\) is nonnegative by additivity
of minimum exponents and the constant terms of \(B,R\). Gauss's
lemma makes that quotient integral. For a generic strictly positive
cost the coefficient of the first monomial of \(J_0\) is \(a_j^2\)
for a farthest node \(j\). In the [path calculation](WALL_DET_NEWTON.md)
the four chosen weights have multiplicities one and determinant
\(\pm a_j\) in root coordinates. Thus \(k\mid a_j^2\).

Take a prime \(p>\max_i a_i\), \(x_i=c_i t\) with \(c_i\ne0\)
modulo \(p\), and require that the specialization of \(J_0\) is
nonzero. Remove the specialized \(B\) and all powers of \(t\).
Any candidate \(\eta\ne0\) requires a divisor whose pair of
invariants is
\[
  (\deg,\ \text{leading coefficient}/\text{constant coefficient})
       =\left(2\sum_i m_i,\ \prod_i c_i^{2m_i}\right).
\]
Both extremes survive since \(p\nmid k\). These invariants compose
by addition and multiplication respectively. For each irreducible
factor, retaining multiplicities, adjoin to the current set its
translate under this operation. Start from \((0,1)\). This gives
all possible pairs exactly, irrespective of any change in
factorization on reduction.

For the finite range I used the first row of \(C^{-1}\) at the
coarse edge cap, regardless of orientation. A violation of both
end tests requires each label \(d_i\) to be strictly below that cap
height divided by \((C^{-1})_{1i}\). I then applied the parity
bounds (5), (10) of the edge proof, both strict width failures and
the forced lower bound. This gives 31 extra vectors over 13 weights.
The additional weight \(1011\) has only \(\ell=b\).

The [new computation](tools/audit_f4_mixed_fresh.py) uses
\(p=3061,\ c=(19,23,31,47)\). Exactly five candidates survive degree
alone. Here are all possible coefficient ratios at their degrees.

| \(d\) | \(\eta\) | Degree | Required ratio | Available ratios |
|---|---|---:|---:|---|
| 0012 | 0022 | 92 | 1994 | 604, 649, 1795 |
| 0021 | 0014 | 94 | 3028 | 1831 |
| 0022 | 0031 | 106 | 1344 | 2022, 3043 |
| 0022 | 0032 | 122 | 1157 | 694, 2637 |
| 1100 | 4000 | 88 | 2873 | 344, 513, 571, 779, 1756, 2778, 2968 |

None match. Consequently whenever both end tests fail, \(A/B\)
has point hull. On the short-root sign divisors the character
vanishes by alternant pairing, so its gradient lies on a root
line. This proves exactly the other alternative needed in the
geometric argument. In particular one must allow
\(\ell=b\) in the reduction.

## 2. Vertex and curvature checks

The active-cost calculation can be made before any angular change.
At cost three, four independent weights must include the highest
weight and three first-layer weights. The latter are
\(\lambda-\gamma\) for roots \(\gamma\) of active cost one, each
with multiplicity one by the inactive Levi denominator cancellation.
The resulting Cauchy–Binet form is the restricted determinant.
The finite angular cover can split primes but cannot turn a
nonmonomial initial into a monomial.

Here is an independent certificate of primitivity on \(12,34\).
For \(B=h_k(X,Y,Z)\), form the three-by-three moment matrix by
summing \(X^iY^jZ^l\,ww^t\) with \(w=(1,i-l,j-l)\) over
\(i+j+l=k\). Its lower two-by-two principal determinant \(R\)
and full determinant \(L_0\) give the two relevant coefficients.
They are homogeneous of degrees \(2k,3k\). A common nonconstant
homogeneous factor would vanish somewhere on the projective line
\(Z=X+2Y\). Setting \(X=1,\ Y=t\), one gets for \(k=1\)
\(R=2t^2+4t+1,\ L_0=18t^2+9t\). For \(k=2\) one gets
\[
 \begin{aligned}
 R&=104t^4+158t^3+175t^2+106t+24,\\
 L_0&=702t^5+2079t^4+1998t^3+783t^2+108t.
 \end{aligned}
\]
The first pair has \((t+1)R+tL_0=1\) modulo 5. The second has
\((2t^4+2t^3+5t^2+t+6)R+(5t^3+9t^2)L_0=1\) modulo 11.
In both tests \(R\) retains degree \(2k\), excluding infinity
as well. Thus the binary resultant is nonzero in characteristic
zero. Passing from projective ratios to \(XYZ=1\) is finite and
preserves the absence of a common curve.

On \(124,134\) the null vector of the
angular matrix at its nontrivial determinant root pairs with the
height vector by \(-bB'/B-cT'/T\), whose limit at infinity is
strictly negative. The constant angular content test comes from
the \(z^2\) coefficient. On \(14\) the numerator and denominator
tests for a rational root leave only a constant times \(T+C\).
The two required constants, \(-1/8\) and \(-(h+1)^2/h^2\), are
incompatible for positive \(h\). A degree-four field extension
cannot introduce a root of this irreducible cubic. For \(13,24\)
the distinct nonzero roots in \(C^2\) of the discriminant suffice,
since at most one can be the branch value \(4\).

On \(13\) the extra \(T\) needs both crossings. At either
\(u=\pm\sqrt{-1}\) the leading restricted matrix in the two angular
directions has determinant \(-(T'D_vC)^2\). The remaining null
direction is \(N\) of the vertex proof. Its coupling to a radial
active direction vanishes to first order. The change from original
to centered coordinates has determinant of absolute value four.
Consequently in the **original** normalization the coefficient of
order four is \((C^2-4)N^2V/4\) at \(q=1\). Its remainder modulo the
specialized quadratic has constant coefficient
\[
       (C^2-4)a^2(4+4[d_1>1]-3[d_3=1]).
\]
This is nonzero for general \(C\). Each crossing therefore joins
the same prime, even if the quadratic specializes reducibly.

Propagation to the Weyl group uses projections of faces. For the
chosen wall, all terms with the same transverse exponent have the
same two string factors and positive squared-minor coefficients.
Their least \(x\) orders depend only on the charged exponents.
The small change of costs in the vertex proof cancels those
orders, so the projected support of the whole initial is unchanged.
For each factor the new projected face lies inside the old one.
Equality of their sums forces equality individually by support
functions. This gives a unique prime with nontrivial projection
at the wall, and a simple reflection preserves it.

For the curvature test let \(T_1\) be the transverse log Hessian
coefficient, \(A_*\) the transverse heights and \(w\) the string
log derivatives. Eliminating the transverse block of the **log**
Hessian gives off-diagonal correction \(T_1w\) and adjusted free
gradient \(\Delta=D_x\log S-a+A_*^tw\). A simple complement root
would give a Laurent first displacement and hence a Laurent
coefficient \(E\) satisfying
\[
                 E\,A_*^tT_1^{-1}A_*=-\Delta^2.
\]
With at least two charged letters, angular specialization to one
leaves a sum of distinct reciprocal monomials on the left after
removing \(E\). The matrix stays generically invertible there.
With one charged letter the obstruction is the relatively prime
angular numerator and denominator. Thus \(\Delta=0\) is necessary.

I also checked the arithmetic cutoff. The cancellation formula in
the vertex proof forces \(v+v^{-1}\in\mathbb Q\) since \(a>d+1\)
for \(d\ge2\). The off-circle condition then forces real \(v\)
and negative real \(\xi\), and the reciprocal expression for
\(\xi\) gives \(z=-\xi-\xi^{-1}\in\mathbb Q\). The monic reciprocal
curvature polynomial makes \(z\) an integer at least three.
The recurrence in \(z\) at its smallest value gives \(1,2,5,13\)
for indices \(1,3,5,7\) and increasing increments thereafter.
The only remaining pairs \((3,4),(5,3)\) require
\(3a-2B=d-1\). If \(B=0\) the left side is too large. If
\(2a-d-B=0\) it is nonpositive. At the other positions it is
\(d_1+2d,\ a+a_4+d\) or \(a/2+d\), all too large.

## 3. The analytic edge reductions

### Upper and lower strings

Through neighbor deficit \(N+m\), the shifted first neighbor
reflection costs \(N\), or \(N+m\) after the intervening reflection.
The end reflection would add \(n>m\) to that first cost. With
first cost \(N\), a repeated neighbor reflection needs an
intervening end or middle step, raising the total above \(N+m\).
In the delayed case the terms of neighbor deficit \(N\) vanish
regardless of the far deficit. This explains why a far active node
does not supply a competing surviving term.

In the displaced Hessian the mixed pivot has limiting determinant
\(-b^2\beta^2\). Its inverse has first diagonal entry of order at
least \(s-1\), and the two off-block couplings have orders at least
\(1,s\). The correction to the pencil therefore starts at \(s+1\),
including \(s=2\). A simple complementary root would split the
quadratic. A double root would require a Laurent trace, since
the leading coefficient of the corresponding factor in the
displacement is a unit. On A2 the unequal normalized cubic moments
make the first discriminant term a rank-two quadratic. The two
trace poles used in the proof have just one vanishing denominator
each. On A1 the potentially exceptional equality for \(s=N\) is
\(k+1/r=2+2/N\). The height inequalities exclude it separately in
both orientations. The conic dehomogenization is legitimate since
\(\det M\ne0\) over the function field.

For the lower root at \(z=\sqrt{-1}\), the mixed coefficient of
\(YZ^2\) in the original order-three determinant is
\[
 a_q^2(1+\zeta)\left(2H\zeta(h-1)S_2+
                          (D_xT)^2 S_{h-1}^2\right)
\]
in the notation of the edge proof. The factor \(1/4\) from the
angular change is included. The displacement term is zero there.
For \(h=2\) cancellation would require
\(0<S_2/(1+\zeta)^2<1/2\) and rationality. The only rational
possibilities are \(0,1/2,2/3\). For \(h=1\) the second summand
already rules out cancellation.

### Middle edge on a three-node support

For two retained letters the order-one determinant coefficients
are proportional to \(xy\,G L_j\) by the squared area determinant.
A factor supported on \(G=0\), at a smooth simple point with all
required units, must satisfy (7) of the edge proof. Indeed the
adjusted residual log Hessian has leading diagonal
\(\epsilon(D,Q L_q/f_0,R L_r/f_0)\) for independent transverse
directions \(Q,R\), with \(D\) linear in those directions.
In the determinant after the gradient square is restored, choosing
\(a_q^2 f_0/(Q L_q)+a_r^2 f_0/(R L_r)=0\) removes the entire
unknown displacement. The remaining term forces precisely (7).

If the two A2 shifted labels vanish modulo the order of the root,
parabolic symmetry transfers its linear factor to the upper edge.
Otherwise put \(t=f_0\), \(X=\log(x/\zeta)\) and \(B=D_x f_0\).
In the pointwise frame with \(y\) varied at fixed \(t\) the
Schur complement of \(D_x^2\log f_0\), multiplied by \(t/y\), is
\[
   -\frac{B}{y}D_y^2 X+
   \frac{t(D_y B)^2}{y(B^2-t D_x^2 f_0)} .
\]
Here \(D_y\) fixes \(t\). Since the shifted reflection at \(p\)
contributes \(-S_{v+N}(\zeta)y^N\) to \(f_0(\zeta,y)\), the simple
\(G\) germ satisfies
\[
       t=\frac{N^2 S_{v+N}(\zeta)}{1+\zeta}\,y^{N-1}
          +O(y^N).
\]
The null vector tends to the original \(D_y\), with derivative
of \(\log t\) tending to zero. The outside coefficient \(L_q\)
is a unit and \(L_r=f_0\). Thus (7) would give \(-a_p=0\).

### Isolated end

The first shifted reflection at \(i\) contributes
\(-I^s f_0^+\), where \(s=v+1\), and on the \(f_0=0\) germ
the raised character is generically nonzero. Indeed its \(y\)
coefficient at the edge root is zero while that of \(f_0\)
is \(-1\). Terms involving only \(p\) in the transverse
numerator still vanish on this germ. In the notation of (8),
\(c=f_0^+/B_*\) there. In the frame tangent to \(t=f\), the
matrix \(D^2 f\) has tangential block
\(-BX''\). Restoring the highest monomial adds \(t v_0v_0^t\).
The mixed row is \(B'-(B-a_r t)v_0\).

The pivot with \(x,y,P\) has determinant
\(B_*^3 a_p^2 D_y^2 X_*\) at zero. The remaining vector
\(a_p D_I+(-a_i+O(\epsilon))D_P\) contributes the compensating
squared basis factor \(a_p^2\). Thus for \(I=\epsilon,\ P=\epsilon Y\)
and \(t=\epsilon^{s-1}Z\), the actual coefficient of \(\epsilon^s\)
in \(J_0\) is
\[
  B_*^3 D_y^2 X_* \left[-B_* c s^2 a_p^2+
                      Z(a_p^2 L+a_i^2Y)\right].
\]
All other pivot couplings after killing the mixed row contribute
only higher order. In particular they cannot change this coefficient
when \(s=2\). An analytic lift would have to start in degree \(s-1\)
by the nonzero linear form multiplying \(t\epsilon\). But setting
\(Y=-a_p^2 L/a_i^2\) rules out any polynomial coefficient at that
degree. Keeping both directions independent is essential.

## 4. From the initial divisor to actual inverse points

I checked the following potential ambiguities in the geometric step.

* The conormal \(Z=M^{-1}A\) on the leading fold is normalized
  without a choice of sheet. It pairs with the common projected
  gradient to \(H\), because \(M\ell=W_1\). A second fold sharing
  the image would therefore satisfy the same \(M(y)Z=A\). Active
  rescaling saturates each component on each slice densely in
  \(K_0\), since its intersection with a rescaling orbit is finite.
  Thus a competing pair may indeed be specialized to the test
  point of §2 of the geometry proof.
* At the largest pole order the angular components of \(Z\) tend
  to zero. The active rows force each affected face value to vanish.
  The two angular equations separate the at most two nonconstant
  attachments by their distinct limiting coefficients. The only
  possible singular faces are full two-dimensional faces of
  \(TC,(T^2-1)C,T+C\). Their stationary zeros have invertible
  angular Hessian. Both angular orders must then be zero and the
  other active mass tends to zero by the radial equation. The
  vanishing angular gradient forces the remaining mass to tend
  to zero as well, contradicting the conormal pairing.
* At a finite limit the stationary \(h_2\) exception has
  \(X=Y_0=t,\ Z_0=-3t/2,\ t^3=-2/3\) up to permutation. Its
  \(h_2\) value has modulus \(9|t|^2/4<6\), inconsistent with
  the two masses and radial equation. All remaining angular
  choices give the same original inactive root letters. The
  masses then determine the original point. Hence the comparison
  counts ramified points on the original torus, without multiplying
  by a cover degree.
* In the top-form residue calculation a single nonzero homogeneous
  equation on the angular leading units suffices. It leaves at most
  two independent angular differentials. For a competing vertex
  of order \(H\), an active order below one would force the first
  projected correction to vanish. Its monomials omit at least one
  coordinate, so the entire gradient would vanish, giving such
  an equation. All nonzero residue entries are therefore on the
  stated \(2g\) sets. A loop about the separated leading fold
  produces a difference on two entries, and the degree-two local
  neighborhood identifies this pair at the actual fold.
* The single swap obtained from the residue difference preserves
  every orbital because the transpose relation is also an orbital.
  The actual meridian can have additional cycles. Its two chosen
  indices are in one graph component, so its induced block cycle
  has length one while its letter cycle has length two. This gives
  the required index over the intermediate field. Irreducibility
  transports it to the generic prime. Weyl return permutes the
  orbitals, hence preserves the component partition as a whole.
* The lifted leading permutations act on actual disjoint subsets,
  which permits the projective configuration bound in the
  [alternating argument](REGULAR_ALTERNATING_THEOREM.md). The
  smallest \(L/g\) is 14, using the extra regular fiber on \(14\).
  Thus \(B\ge13L/7\), and \(24(3L/2)^4<7\cdot2^{13L/7-5}\)
  already at \(L=14\) with strictly increasing margin.

The geometric conclusion uses the earlier [log trace](BLOCK_LOG_TRACE_THEOREM.md),
[conical inertia](CONICAL_INERTIA_THEOREM.md),
[adjunction](WALL_ADJUNCTION.md), finite doubly transitive
classification and [odd meridian](WALL_FOLD_F4_PARITY.md)
results. This is an internal review of their application here.
I have not independently certified the classification or repeated
the prior all-weight parity computation.

## 5. Replay and limits of the computation

Run from this directory with Sage and assertions enabled.

~~~sh
sage -python tools/audit_f4_mixed_fresh.py
~~~

The checker uses the reduced word \((s_1s_2s_3s_4)^6\), verifying
its action as \(-1\) and its length against the positive roots.
It computes full integral characters by the Demazure string
operators and checks dimensions against the Weyl product. It
does not import any other project checker. Substitution follows
differentiation in the original root coordinates.

The local tests over \(\mathbb F_{3061}\) include eight crossing
determinants, all sixteen edge orientations at a curvature root
for label two, six lower strings, twelve upper strings including
the four A2 trace-pole tests, six middle germs with four further
smooth-point tests, and six isolated-end determinants for
\(s=2,3,4\). These are finite controls on formulas. Only the finite
exclusion of §1 is exhaustive, conditional on the all-label edge
bounds. No generic inverse degree or exact residual factorization
in the width cases is inferred from the tests.


## 6. Separate review of the exact factorization on the seven supports

This section concerns [upper strings](F4_MIXED_UPPER.md) §§5–6
and the [A2 face argument](F4_MIXED_TRIANGLE.md). I found one
sign correction, now incorporated in the upper-string note. It
leaves the exclusion unchanged. The additional arguments support
\(J=B K\) up to units on all seven supports, with \(B\) as in §1.
This is stronger than what the preceding monodromy proof uses.

### The sign at the active end of a pair

For even \(d\), the coupling to the end in the angular Schur
complement is \(-y\,DB\) in the notation of the upper-string note.
The reciprocal curvature there is \(4/(d(d+2))\le1/2\). The
rank-one correction therefore preserves the nonzero radial
numerator \(15-9\cdot4/(d(d+2))\) at the \(h_1\) trace pole.
At the \(h_2\) pole the antisymmetric direction kills the gradient
entirely. The identity expansion of the pencil is unchanged through
angular degree one. The only exceptional pencil has \(k=1,N=2\).
Its nonzero root has a pole, so the only possible remaining
selection has a simple zero and a Laurent displacement.

In that case the second term at \(x=-1\) cancels and its log
\(x\)-derivative vanishes as well. Indeed \(S_d S_2,S_{d+2}\)
have the same values and first derivatives there, and the other
term has factor \((1+x)^2\). The surviving order-four character
at that point is \(h_2^*\). Consequently in the direction
\(V=(Y-Z,Z-X,X-Y)\), the first possible displacement term after
the order-three test is the ratio
\(H_{h_2^*}(V,V)/(e_1e_2-9)\). Evaluating at \(e_1=1,e_2=9\)
is legitimate since the cubic has constant \(-1\) and nonzero
discriminant. The numerator on \(e_1e_2=9\) is nonzero there.
The direct Hessian test below also uses a point on this locus,
leaving the proposed cubic displacement as an indeterminate.

For odd \(d\) the first-scale polynomial when \(s>3\) has
a double root at zero and an irreducible quadratic with a trace
pole. A factor with Laurent unit leading coefficient cannot take
the quadratic, even together with zero roots, since adding zero
roots preserves its trace. At the second scale a monomial of
\(w\)-degree above the previous *lowest* degree acquires strictly
higher weight. The two old lowest degrees sum to two, which is
also the new total degree. Thus the selected factor keeps its
unit leading coefficient. The identity moment and pole tests
with \(q=-4\) or \(16\) apply to the remaining quadratic.
For \(s=\infty\) the bound of two suffices by the forced product.

For \(s=3\) the two scalar roots at the angular identity are
distinct. The sole possible failures of the nonzero angular
variation would require \(w=5/2\) in I, \(\rho=15/32\) in II,
or \(14\rho^2-26\rho+11=0\) in III. These are excluded by the
first scalar equation, integrality of \(2/\rho\), and rationality
of \(\rho\), respectively. Each rank-three tangent cone therefore
forces a full pair of coincident roots into one factor. The
repeated-letter line then joins the two pairs. I checked that the
first diagonal discriminant is nonsquare on that line. In II the
candidate monic cubic square misses the \(q^2\) coefficient by
\(10+1/(4\rho)\). In III the difference at that coefficient is
\(-20\rho(7\rho^2+4\rho+9)/(\rho-1)^2\) for \(\rho\ne1\).
The quartic at \(\rho=1\) fails the constant-term comparison.
The extension from \(q\) to \(t\) has odd degree. Both specialized
factors retain their degree at \(t=1\), and the irreducible
diagonal entry has invertible leading coefficient near that point.
Hence the argument really forces selection of the whole quartic.
Its trace pole rules that out.

### Separated nodes

For the extra sign on the inner edge of \(13\), the log displacements
in \(h_v(1,z,w)=0\) and \(h_{v+2}(1,z,w)=0\) are **positive**
\(2/(v+1),2/(v+3)\) per unit \(w\). In fact for odd \(v\) the
derivatives in \(\log z,w\) at \((-1,0)\) are \(-(v+1)/2,1\).
The two germs remain distinct. At a lower string zero the null
direction in (10) need not be tangent to \(G=0\). Applying it
pointwise gives \(v/(3v+8)\) for the regular attachment case.
When \(k=2,\zeta=-1,v\) even, the leading quadratic of \(L\) is
\(w^2-vu^2/2\). Its restriction coefficient
\(P(v)/(v(v+2)^2)\) cannot vanish at a positive even integer,
since the only positive root is strictly between 18 and 20.
The two comparisons with \(2/3,1\) have numerators of the same
strictly positive sign over \(P(v)\), excluding the height ratio.

On the other edge the change \(Y=z,\ Z=zt\) preserves the
lattice and the two heights agree. In the shifted numerator the
possible prior \(y\) step contributes exactly when \(k=1\),
adding the term with \(C''\) in (12). To check its effect without
a choice of normalization of the kernel, set \(Y=\epsilon\),
\(Z=\epsilon u\), and displace \(\log x\) by \(w\epsilon^{N-1}\).
With \(D=D_Y-D_Z\), the coefficient of \(\epsilon^N\) in the
original \(J_0\) is
\[
 a^2 B_*^4 D_y^2X_* \left[wL(1+u)-C(D^2H_N)(1,u)\right].
\]
This uses the tangent \(a(D_Y-D_Z)\) at zero. The linear
coefficient of the displacement at \(u=-1\) is zero, excluding
even \(N\) by the value \(N(N+2)\) of the second derivative.
For odd \(N\) the required displacement there is \(R_0\) in
the upper-string proof. The next coefficient divided by
\(B_*^4D_y^2X_*\) becomes
\[
 R_0(8a^2g_2+4aL^2)-2aLCN(N+1)
             -a^2C'(N^2-1)+a^2C''(N+1)(N+3).
\]
In particular the sign of the extra term agrees with (13).
The omitted errors \(b^2\epsilon\) and
\((\epsilon^N+b\epsilon)^2\) have higher order even at \(N=3\),
since \(b=O(\epsilon^{N-1})\). The limit as \(y\to0\) excludes
the asserted identity.

### A2 boundary shapes and the last rank-three obstruction

The classification of face shapes in (1) follows by subtracting
\(H^j(K')^l\) and enumerating the interior exponent triples.
For \(j=1,l=2\) they have partition \(221\), giving the single
normalized orbit sum \(xyK'\). When \(j=3,l=0\) the correction
has just the term \(x^2 y\). The coefficient of \(y^r\) in the
character through \(r=3\) is
\[
 S_v S_r-[r\ge N]\,S_{v+N}S_{r-N},
\]
since \(n+N\ge4\). Differentiating this expression first and
then putting \(x=-1+Z y\) recovers the three orders and leading
coefficients of (4), as checked symbolically below. On \(H=0\)
only \((v,u)=(7,1)\) needs another evaluation. Substitution of
\((x,y)=(2,-3/2)\) gives nonzero \(f\) and bordered determinant.
For \(h=2\) the first attachment term on this curve is
\((S_v-1)(1+x)\), of order one or two. The correction with a
factor \(y^N(1+x)\) starts too late to cancel it.

On a triple, a hexagon with both labels one requires the two
slope conditions of §3 of the face argument if \(v\) is even.
For \(N>2\) the necessary \(Z\) lies strictly between \(-4\)
and zero. For \(N=2\) it is in \((0,1/2]\). Neither is compatible
with the other edge. For odd \(v\) the moving germ with nonzero
slope has to be simple since \(1+x\) already divides \(G_0\) and
the edge multiplicity there is two. The pointwise null direction
has \(x\) coefficient \(O(y^3)\), giving the claimed height
contradiction. The remaining zero-slope product must be tested on
the neighboring rank-three facet.

For that test write \(W(b)=bD_y^2b-(D_y b)^2\), and similarly
for \(c_0\). On setting \(x_r=0,\ x_q=z,\ x_i=-(1+Yz)\) after
differentiation, the order-two coefficient of \(J_0\) is
\[
      -a_r^2\left[b^2W(c_0)+bc_0 Y W(b)\right].
\]
The height square comes from the omitted constant coordinate.
The leading kernel is spanned by
\(D_y-(D_y b/b)e_0,D_z\), giving the bracket above. This is
precisely the slope condition (7) of the face proof. The other
face fixes \(Y(0)=-1/C\). For \(D=1\) the first curvature is
identically zero. For \(D>1\) the behavior at infinity forces
\(C=1\) and \((1-y^2)Y=-1\). In the variable \(t=y^2\) the
linear coefficient of (7) is zero for \(D>2\) and \(-8\) for
\(D=2\), both inconsistent with the required \(-1\). This
excludes the last face shape.

### Extra checks

Run the [additional checker](tools/audit_f4_mixed_fresh_optional.py)
from this directory.

~~~sh
sage -python tools/audit_f4_mixed_fresh_optional.py
~~~

It checks the A2 slope formulas with a symbolic label and all
three ranges \(N=2,3,\ge4\). For direct four-dimensional Hessian
controls it uses the Demazure engine of §5. The finite tests cover
seven odd sign pencils, the exceptional even displacement, six
separated-end leading polynomials in free direction and displacement
variables with both \(N=3\) next coefficients, and five rank-three
sign obstructions as identities in the retained \(y\). It also checks
the polynomial identities for the short middle case below.

## 7. Independent review of the exact middle-face argument

The [middle proof](F4_MIDDLE_EXACT.md) concerns the additional
support \(23\). I found no gap in the reduction to the small box
or in the finite exclusion. It uses the earlier
[moving triangle test](WALL_F4_MIDDLE.md) and the
[paired-edge argument](WALL_F4_ONE_END.md) where indicated.

### Curvature and attachment

At a nontrivial \(k\)-th root of unity with \(k\mid l\), the two
log derivatives of the attachment \(L\) at the edge are governed by
\(-k/(1-\zeta)\) in \(X\) and \(-1/\zeta\) per unit \(p\).
Substituting the first-order null direction and the displacement
of \(G=0\) separately gives
\[
        V\log L\longrightarrow
        \frac{l(k-l-2)}{k(3l+8)-l(l+2)} .
\]
The denominator quadratics have discriminants 80 and 145.
The quotient is negative or exceeds one, whereas the required
height ratio \(mb/(3b-l)\) lies in \((0,1)\). On the triangle
an invisible residual factor cannot enlarge the hull without
enlarging the edge. Indeed all selected copies of the irreducible
complete functions have full triangles of their respective sizes.
Once their edge lengths add to the edge of the original orbit
triangle, their Minkowski sum has that entire hull. Thus any
remaining summand is a point.

For \(l\ne m\), placing the two transverse letters at
\((\epsilon,-\epsilon)\) kills their linear sum. In the difference
direction the pure second terms give \(8\epsilon^2g_2\), the mixed
monomial has zero difference weight, and the face coupling is
\(2\epsilon DL\). Inverting the common height pivot leaves
\(H_f^{-1}\) as face block. Thus the necessary equation really
is \((DL)^t H_f^{-1}DL=2g_2\). The inverse denominator gives
\(2g_2=L^2\) or \(h_2({\bf r}^2)\) before the shifted correction.
The first formula includes the three roots of grade two in B3.

I checked all three edge limits in §2 of the middle proof. For
\(k\mid l\) the Schur pivot at \(L=0\) has leading coefficient
\((l/k-4+l/(l+2))/\zeta\). The resulting positive-root tests
for equality to two are the cubics in that proof, with roots
strictly between successive integers. The numerator for equality
to zero has negative discriminant and positive leading coefficient.
For \(k=3,l\equiv1\pmod3\) the shifted string on the right vanishes
while the first entry on the left survives. In the last residue
class, \(k\mid l+1\), the left side has order at least two.
In the sole case where the right side vanishes identically, the
tangential curvature test has nonzero limit because the slope
of \(L=0\) is nonzero and \(f\) vanishes simply along it.

### Large opposite label

Restricting the bordered moment to \(f=0\) first is crucial.
Removing the \(D_y\log D_0\) multiple of the constant row and
column leaves the diagonal term \(-N^2h_{l+mN}y^N\).
The other couplings to the invertible pivot are \(O(y^N)\).
The order of \(\mathcal G/y\) on this curve is therefore
\(N-1\). If all copies of \(f\) are selected, this is also the
order of the facet divisor, too large for its \(y\)-degree
when \(N\ge14\).

For one copy at \(l=m\) the possible order \(a\) of the root is
at most four. The face inverse in normal and tangent directions
has orders at least \(2a,2a,a\), since the face determinant
has order \(-3a\). The mixed column starts in orders one and
two in these directions. The numerator correction has orders
at least \(N-a,N-2a,N-3a\) in the \(yy\), mixed and face entries,
respectively. Thus all omitted terms respect the bound
\(\min(2a+2,a+4)\) in (6), including \(a=4,N=14\).
In B3 the leading comparison forces \(a=2\), making the
coefficient of \(e_1(Z)\) zero. Evenness of the implicit
solution then leaves the nonzero \(16E^2\) term at degree four.

For C3 the three expressions \(R e_i(U)\), in order, are
\[
 E+PRy,\qquad P+(PE-3R)y+ERy^2,\qquad
 1+(P^2-2E)y+(E^2-2PR)y^2+R^2y^3 .
\]
Expansion gives \(A_1=P^2E+(2+c)E^2+(d_0-7)PR\). Comparing to
\(V\) on \(E=P^2\) forces \(c=-3,d_0=11\). The next residual is
\(-9P^6+11P^3R+(e_0-42)R^2\). It cannot vanish identically
because \(R=0,\ P\ne0\) at the primitive cube-root edge. These
identities were checked symbolically in the additional checker.

### Alternative finite test

The [independent middle checker](tools/audit_f4_mixed_fresh_middle.py)
constructs the two rank-three systems from Euclidean roots. It
computes their full characters using nine Demazure operators over
the integers, checks the dimensions, and forms the bordered moment
directly in deficit coordinates. It uses no other project script.
Take simple lowering letters \(c_j t^{s_j}\) in the order indicated.
In the notation of §1 the required degree is now \(s\cdot v\)
and the constant of the **monic** divisor is \(c^{-v}\), where
\(v=2C_3^{-1}q\) in the rank-three system. The normalized
complement on the facet is integral because its primitive integer
multiple divides the bordered moment and its constant divides
the unique first coefficient one in the paired grading. This
coefficient uses the deficits \(0,(0,1,0),(1,1,0),(0,0,1)\) in
the indicated simple order.

| Retained order | Prime | \(s\) | \(c\) | Remaining weights | Remaining vectors |
|---|---:|---|---|---:|---:|
| Before restriction | | | | 78 | 122 |
| 123 | 2003 | \(2,1,1\) | \(3,5,13\) | 19 | 23 |
| 432 | 2011 | \(1,2,1\) | \(7,11,17\) | 0 | 0 |

~~~sh
sage -python tools/audit_f4_mixed_fresh_middle.py
~~~

Thus the degree and coefficient requirements on the two facets
exclude every nonzero label vector in the reduced box. Together
with the large-label argument this verifies the stated residual
irreducibility for support \(23\).


## 8. Independent review of supports 123 and 234

I checked [the one-missing-end proof](F4_ONE_END_EXACT.md) §§1–6.
In its notation \(m=1\) corresponds to \(123\) and \(m=2\) to
\(234\). The argument gives the asserted \(J=B_* K\) in both
cases. Here are details of the tests, including a separate proof
of the GL3 input.

### Curvature and the two exact-root displacements

In (2) all rational conjugates of a possible \(Y\) must be
nonreal. Indeed the real ranges separated by \(-2,2n\) leave
only \(Y<-2\), which gives positive \(\xi\). The cleared equation
has degree three and nonzero leading coefficient \(n+1-4a-c\).
Thus \(Y\) has degree two. The integral \(t=\xi+\xi^{-1}\)
is nonreal as a real value off the unit circle would force
\(\xi\), then \(Y\), real. I verified the bound \(n\le19\) and
the three quadratic possibilities. With \(P_j(t)=\xi^j+\xi^{-j}\)
one can work directly with
\[
              Y=\frac{2+\sum_{j=1}^{n-1}P_j(t)}{n}.
\]
This follows from \(v_0^2=\xi^{n-1}\). The three remainders in
the order \(n=4,5,7\) are \(t/2+6,\ t+6,\ 2t+12\). Substitution
gives precisely the three inadmissible height pairs of §1.

For the exact binomial with \(S_m(\zeta)=0\), retain general
\(y\) first. Put \(E=D_p+D_q\). The pivot \(D_x,E\) has determinant
\(-4a^2 b_0^2\) at the origin of the transverse parameters. Using
\(V,W_0\) as the two remaining directions multiplies the full
determinant by four. The terms of order \(\epsilon^s\) from
differentiating the displacement \(C_0 H\), in this ordered pair,
are governed by the symmetric matrix
\[
  C_0
  \begin{pmatrix}
      V^2 H & \alpha V H \\
      \alpha V H & (\alpha^2+D_y^2\log C_0)H
  \end{pmatrix}.
\]
In particular one must hold \(r\) fixed in each second differential.
An extra term from differentiating \(r\) would change the second
root. The \(p,q\)-only adjustment to \(V\) keeps its mixed
normal entry zero and its errors from the terms quadratic in
\(t\) of order \(O(t^2\epsilon)\). At the first scale the other
direction can have an error \(O(t^2)\), still higher than its
leading term of order \(\epsilon^{s-1}\). At the second scale
these errors are higher than \(\epsilon^s\) even for \(s=2\).

For an independent normalization check take \(p=\epsilon\),
\(q=\epsilon u,\ t=\epsilon^j Z\). Abbreviate \(B=b_0 C_0\),
\(K=D_y^2\log C_0\) locally here and evaluate \(H,VH,V^2H\)
at \((1,u)\). The leading coefficient of the original \(J_0\)
divided by \(-a^2 b_0^2\) is
\[
\begin{array}{c|c|l}
 j &\text{order}&\text{coefficient}\\ \hline
 s-1&2s-1&\kappa Z\big(L_*(1+u)Z-BV^2H\big)\\
 s&2s&B^2\big(K H V^2 H+\alpha^2(HV^2H-(VH)^2)\big)
                           -B\kappa Z V^2H .
\end{array}
\]
These are the two displacements in (5). For the first one the
pole comes from \(L_*\). For the second it comes from \(\kappa\),
since \(\alpha(0)\ne0\) and the two difference moments have
strictly positive variance at positive \(p,q\). If both roots
are selected, the first pole is visible in their sum because
the scales differ. The contradiction with regularity at \(y=0\)
requires the independent exclusions of the attachment and other
moving germs. Neither exclusion assumes the two-scale result.

### Attachment, other germs and the A2 endpoints

On \(L=0\) for \(m=1\), the even-label Hessian determinant has
first coefficient \(E d_0-1\) in degree two. The adjugate numerator
has coefficient \(E+2+d_0\), so the ratio is positive. For an odd
label the only negative \(b_*\) occur at \(M=3,C_1=1\) or
\(M=2,C_1=1,2,3\). Their reciprocals differ from both proposed
right-hand limits. At \(M=2,C_1=4\) the numerator tends to
\(-1\), while the determinant tends to zero and is nonzero
generically by the exceptional evaluation in §6 of this review.

For \(m=2,\ 3\mid n\), at the primitive cube-root edge,
\(f=(n/3)y+O(y^2)\). The \(y^2\) coefficient of \(f\) before
restriction contains \(-[M=2]S_{n+1}\), which contributes
\(-12[M=2]/n\) to the linear coefficient of the \(yy\) log
curvature after dividing by \(1+\zeta\). This gives both special
values \(n=12,24\). At \(x=1,\ y=-1+\sqrt{-2}\) the attachment
vanishes. The checker below obtains nonzero \(f\), invertible
log Hessian, and unequal sides of (6) over \(\mathbb Q(\sqrt{-2})\)
for both choices of the indicator \(N=2\). When \(3\nmid n\)
the surviving exceptional limit of the right side is
\(2/\zeta\), which differs from \(-9/(v(v+2)\zeta)\).

On the moving \(G\) germ for a nonreal string root the only
attachment issue occurs at the cube roots. For \(M=2\) the
logarithmic displacement is \(4(\zeta-1)y/n+O(y^2)\).
Since \(D_x S_2(\zeta)=-3/(1-\zeta)\), the first coefficient
of \(L\) is \(12/n-1\) there, while that of \(VL\) is \(-1\).
At the sign for even ordinary label, the exceptional \(m=1\)
limit is \((E+1)/(d_0 E-1)\). It is outside \((1/3,1/2)\),
including equality to \(1/3\) for \(E=2,d_0=5\).
For odd ordinary label the two sign slopes are distinct.
In the zero-slope case at a moving zero, passing to the fixed
\(t=f\) frame gives normal correction \(O(ty)\) and
\(V\log f=O(y)\). Thus the test also covers \(t=o(y)\).
The slopes in (8) force \(1/(1-Z)\) outside the allowed
height interval whenever finite.

For the final exhaustion, a positive-dimensional factor of an
orbit polygon has some exposed edge, possibly the full segment.
Its normal exposes an edge of the full polygon by Minkowski
addition. All these normals are carried to one of the two
ordinary edges by the A2 Weyl action. The centered character,
the attachment and the bordered determinant all transform up
to Laurent units, so the edge exclusions apply to each of
their possible common factors with \(A_0\). Thus only \(f\)
can supply the remaining factor. At a \(C\)-edge root with
\(\zeta^n\ne1\), its nonzero displacement starts in degree
\(n\). Both shifted characters have later displacements there,
so they have the same nonzero degree-\(n\) leading term on
the original germ. Equation (9) would tend to one on the
left and to a larger number on the right. This includes the
sign and proves that the remaining \(C\) label is zero.

### A direct proof of the GL3 alternant input

The relevant published result is
[C. S. Rajan, Theorem 2](https://www.ams.org/tran/2014-366-12/S0002-9947-2014-06080-7/S0002-9947-2014-06080-7.pdf#page=3),
which also credits Dvornicich and Zannier. I checked the statement
against the decreasing exponent sequence \((n+M,M,0)\).
Here is a self-contained verification for three letters. It only
uses complex polynomial covers, and also deals with the power
substitution in the quotient.

Put \(d=\gcd(n,M),\ A=(n+M)/d,\ B=M/d\) in this paragraph.
We have \(A>B>0,\ \gcd(A,B)=1\). For three independent letters
\(u_i\) write \(z_i=u_i^d\). Consider the polynomial
\[
   Q(u)=\frac{\det[(z_i^A,z_i^B,1)]_{i=1}^3}
                   {\det[(z_i^2,z_i,1)]_{i=1}^3}.
\]
The quotient is polynomial by alternation in the \(z_i\).
For \(A=2\) it is one. Suppose \(A\ge3\).

First fix \(P\ne0\) and vary \(Q_0\) in
\(z^A+Pz^B+Q_0=0\), removing zero and the critical values.
The nonzero critical points satisfy \(z^{A-B}=-BP/A\).
They are simple and their images are distinct, since the images
are a common nonzero multiple of \(z^B\). Hence the corresponding
meridians are transpositions. Their normal closure is transitive.
Indeed on its orbits the action is generated by the loop about
zero, since the punctured plane is generated by its finite
meridians. This loop fixes a sheet near a nonzero root of
\(z^{A-B}=-P\). It therefore fixes one orbit, and transitivity
of the original polynomial cover gives only one orbit.
The transpositions then generate \(S_A\).

Now lift each root to all its \(d\)-th roots. With their labels
chosen, permutations commuting with the simultaneous root-of-unity
multiplication act by permutations of the \(A\) packets and
rotations in each. The \(B\)-th power of a zero meridian acts on
the \(B\) small roots by one full turn in \(z\) on each, and has
zero winding on the others. In the rotation kernel this gives
the indicator of a \(B\)-element subset of the \(A\) packets,
with coefficients in \(\mathbb Z/d\). Its conjugates give all
such indicators. Their differences supply all coordinate
differences because \(1\le B<A\). The \(A\)-th power of the
meridian at infinity gives the all-ones vector up to sign,
by the leading term \(z^A\). Since \(A,B\) are coprime,
the two possible totals generate \(\mathbb Z/d\). Together with
the coordinate differences they give every rotation vector.
In particular the action on ordered triples with distinct
\(d\)-th powers is transitive.

Over the open parameter plane of nonzero \(P,Q_0\) giving simple
roots, the incidence of these ordered triples is therefore
connected, already by loops at a fixed \(P\). Being finite étale
over a smooth base, it is irreducible of dimension two. Its
projection to triples lies in \(Q(u)=0\). Conversely, when the
\(z_i\) are distinct and their \(B\)-th powers are not all equal,
the vanishing determinant determines \(P,Q_0\) uniquely by the
linear equations \(z_i^A+P z_i^B+Q_0=0\).
The exceptional triples with all \(z_i^B\) equal have dimension
one. Triples over excluded parameters also have dimension at
most one since the root choices are finite for each parameter.
No divisor in the torus on which two \(z_i\) coincide can be a
component of the quotient. On each such divisor there is a point
with all \(z_i=1\), where the confluent value is \(AB(A-B)/2\)
by the first two derivatives. There is no coordinate factor
either, as setting one \(z_i=0\) leaves a nonzero polynomial in
the other two. Thus every hypersurface component is accounted
for by the same irreducible incidence.

Finally, on a general triple, add \(P\) times the second column
and \(Q_0\) times the third to the first. The first column now
vanishes. Differentiating in a coordinate for which the other
two \(B\)-th powers differ gives the derivative of a simple root
times a nonzero two-by-two minor and \(d u_i^{d-1}\ne0\).
Hence the quotient has multiplicity one. This proves absolute
irreducibility. In the Laurent coordinates
\((u_1,u_2/u_1,u_3/u_2)\), homogeneity removes just a unit
power of \(u_1\). The resulting polynomial at \((1,x,xy)\)
is consequently irreducible on the two-torus.

### Last possible triangle and the numerical limits

Removing the Vandermonde binomials subtracts \(d-1\) from each
ordinary edge length. Thus zero \(C\)-degree requires \(M=d\).
In the nonconstant case \(n>M\), and the quotient is
\(h_{n/M-1}(1,x^M,(xy)^M)\) by the three-variable divided
difference formula. The chord estimate in the one-end proof
works for all \(m=1\) and for \(m=2,\ n\ge8\), since
\((2/9)(13/2)>3/(1+\sqrt2)\).
If \(\zeta^{mN}=1\), the next shifted term has nonzero edge
value while \(F_N\) has zero edge value and distinct displacement.
The cross-multiplied identity therefore still excludes this case.

The remaining \(m=2\) tests are as follows.

* For \((n,M)=(4,2)\), the left side of (9) is zero in the
  limit since \(N\) is odd. The first multiplier on the right
  is \(-2\), and \(a\ge3(N-1)\) keeps the sum strictly negative.
* At \(n=6\) the first multiplier is zero. For
  \(N\equiv2\pmod3\) the left limit vanishes, contradicting
  the positive second term. For \(N\equiv1\pmod3,\ M=2\),
  the whole curve annihilates \(g_2\). The change
  \((x,y)\mapsto(-x,-y)\) preserves it and the ratio
  \(F_{N+1}/F_N\), but changes the attachment by
  \(-2x(1+xy)\), nonzero generically. Equation (9) is impossible.
* For \(N\equiv1\pmod3,\ M=3\), the same irreducible component
  reaches \((-1,0)\) since it is \(1+x^3+(xy)^3=0\).
  There the restriction of \(F_j\) to it has leading coefficient
  \(2j/6\) in degree three. Hence the left limit is
  \((N+1)/N\), whereas the first multiplier on the right
  is \(6\). This excludes the last case.

### Direct test of the two scales

~~~sh
sage -python tools/audit_f4_mixed_fresh_one_end.py
~~~

The [checker](tools/audit_f4_mixed_fresh_one_end.py) recovers
\(x\) by implicit inversion of the full normalized Demazure
character before taking the two coefficients of the original
four-by-four Hessian determinant. It leaves the transverse ratio
and displacement formal over \(\mathbb F_{3061}\). With
\(n=M=m+1\) the observed order pairs for \((m,N)=(1,2),(1,3),
(2,2),(2,3)\) are \((5,6),(5,6),(3,4),(7,8)\), respectively.
Both coefficient polynomials agree at every test, including
the case \(s=2\). The conic exceptions \(n=12,24\) are checked
separately using three rank-two Demazure operators and exact
quadratic-field arithmetic. The unbounded cases rely on the
analytic reductions reviewed above.
