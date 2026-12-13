# The signed curve on an unpinned connected F4 facet

This is a supplementary geometric deduction for the
[one-fold investigation](F4_HEIGHT_REDUCTION.md). Use **at least
two positive labels**. In this note no row of the angular sine
numerator vanishes, and the angular Weyl denominator is a unit.
We work after a finite cover and with ordinary local angle
coordinates, which differ from log coordinates by a common scalar.
Use [the facet frames](F4_POLAR_REVIEW.md), §4. The row and
frequency matrix are
\[
 S(x)=(\sin(k_jx))_{j=1}^3,\qquad D=\operatorname{diag}(k_j^2).
\]
The frequencies are distinct and positive. They can all be
scaled by a common rational number if the angle is scaled inversely.

Write \(e\) for the primitive omitted gap, \(a\) for the height on
it, and \(m\) for the actual transformed target direction.
The projection \(w\) of the general limiting normal onto the
angular space is general in the full three-space or, when
\(m(e)=0\), in the real-defined plane \(m^\perp\) there.
In particular \(w\) annihilates no signed root. The competitor
has height \(pa>A\) and \(p>1\). Indeed the inverse Cartan
matrix gives \(A>a\) for either end on all eleven supports.
With \(u\) the radial parameter, \(u^a F\) has exact order
\(a-A/p\) and leading direction \(m\); pairing with the common
conormal increases that order by exactly \(1/p\). The leading
angular function has zero value and gradient. Its Hessian must
kill \(w\).

We first prove that **the angular center cannot move** with the
general normal on this chart. Then we analyze rank two and the
fixed-center possibilities. All finiteness assertions below are
on a torus, not on its logarithmic universal cover.

## 1. Generic separation on the signed curve

Scale the frequencies to relatively prime positive integers
\(a'<b'<c'\). The map to the projective plane given by the
row \(S\), after dividing out \(\sin x\), is given by the
three Chebyshev polynomials of respective degrees
\(a'-1,b'-1,c'-1\) in \(X=2\cos x\). There are no common
base points. At finite \(X\) the roots of each polynomial are
simple and neither endpoint \(2,-2\) is a root. At infinity
the last coordinate leads. Let \(d\) be the generic degree to
the normalization of the image.

Only infinity maps to the point of the normalization determined
by infinity. Indeed the first and second coordinate ratios to
the third vanish there to **different** orders \(c'-a'\)
and \(c'-b'\); any finite preimage of the same plane point
has orders \(1,1\), so cannot be on this branch. Thus infinity
is totally ramified, and \(d\) divides both orders. If the
ratios are \(r_1,r_2\), the germ
\(r_2^{c'-a'}/r_1^{c'-b'}-1\) has order \(2a'\) there.
To see it, put \(X=t+t^{-1}\) near \(t=0\) and substitute
\[
             r_i=t^{c'-k_i}(1-t^{2k_i})/(1-t^{2c'})
\]
with the scaled frequencies ordered increasingly. The first
change comes from \(1-t^{2a'}\) with nonzero exponent.
Thus \(d\) divides 2 and is 1 unless all frequencies are odd.
In that case \(X\mapsto-X\) gives degree exactly 2.

Consequently if the common row direction varies, any two angles
giving it differ, after possible sign changes, by fixed translations
\(\tau\) with \(e^{ik_j\tau}=\pm1\) **the same sign in all
three columns**. Here and below we revert to the original
frequency scale. In particular the infinitesimal motions of
coinciding projective rows agree up to signs. This proof does
not assume injectivity over any particular special row.

## 2. Moving rank two

At rank two let \(P\) be the row plane with normal \(L\).
If no two rows are proportional, stationarity implies that all
three first derivative rows also belong to \(P\). If \(P\)
moves, differentiating the three incidences gives \(L'\) killing
the three rows, impossible for a projectively varying \(L\).
For fixed \(P\) there are only finitely many choices on the
nonlinear signed curve. In fact rank two with no two proportional
cannot have zero Hessian. Zero pure second derivatives would
give \(D P\subseteq P\), so \(P\) would be a coordinate plane.
At a zero sine entry its first derivative is nonzero.

Now let the first two rows be proportional with direction \(R\).
Both first derivatives must be in the row plane. If \(R\)
varies, §1 gives the two angles equal up to a sign and a fixed
translation. The second derivatives in these two positions
are nonzero in the determinant at a general such point. Indeed
\(S,S',S''\) are independent generically by the Wronskian of
three independent sines, and \(P\) contains \(S,S'\). Their
mixed derivative gives zero because the two derivatives are
proportional. Thus the Hessian has rank at least two. Its
kernel contains the tangent to the singular curve, whose first
two velocities agree up to sign. It cannot contain \(w\).

If \(R\) is fixed but the third angle varies, the planes
\(\langle R,S(x_3)\rangle\) vary. Both derivative rows at the
fixed positions must be parallel to \(R\). No entry of \(R\)
is then zero. In particular \(D R\) is independent of \(R\);
at a general third angle it is outside the row plane. Once
again the two diagonal Hessian entries in the first two positions
are nonzero, and now their mixed entries with the third vanish.
This also excludes competition.

## 3. Moving rank one

Here all row directions agree, so after signs the angles at
the center are \(x+\tau_i\), with \(x\) varying generally
and \(\tau_1=0\) as in §1. The face is the ordinary
Vandermonde in the three displacements times a unit by the
Wronskian. It has a transverse binary cubic \(P_3\) in the
sum-zero plane. Let \(q\) be the minimum order of transverse
displacement in \(u\), incorporating the varying common
displacement into \(x\). As in
[the plane argument](F4_MIXED_FACES.md), its contracted
Hessian at the general projected normal on this plane is
invertible. This uses only that the projection is general or
a fixed real line, never zero.

The first new numerator term has exponent \(n=n_j\) at the
omitted node and adds \(s\) to all frequencies, with
\(s=n_4/2\) or \(n_1\) respectively. Put \(K_i=k_i+s\).
After the same row signs its three rows at a common angle are
\[
          \cos(s\tau_i)S_K(x)+\sin(s\tau_i)C_K(x),
\]
where \(C_K\) uses cosines. Its value is zero identically on
this translated diagonal. Its first derivatives, up to common
scalar, are
\[
 \ell_i=\sin(s(\tau_l-\tau_j))
       \big(\cos(s\tau_i)D_1(x)+\sin(s\tau_i)D_2(x)\big)
              \qquad ((i,j,l)\text{ cyclic}),
\]
where \(D_1,D_2\) are the determinants of \(S_K,C_K\) and
respectively \(S_K',C_K'\) as third row. They are independent
as functions. One is odd and the other even. Near \(x=0\)
the leading terms use the rows \(1,K,K^3\) and \(1,K,K^2\)
respectively, both independent for distinct positive entries.

If all phase angles \(s\tau_i\) agree modulo \(\pi\), every
term retains the translated Vandermonde. This follows from the
[24-row calculation](tools/audit_f4_polar.py): retained shifts
give constant row signs by the signed frequency differences
and twice the smallest frequency, while the omitted shifts
have one parity in the three columns. Thus the entire potential
has the factor times a unit. A finite \(q\) gives the impossible
binary Hessian and infinite \(q\) gives zero target.

Otherwise the first changed term has nonzero linear part for
general \(x\). If exactly two phase angles agree modulo
\(\pi\) the direction of \(\ell\) is their difference root.
If the three are distinct modulo \(\pi\), its direction varies,
since the two column coefficient vectors are independent.
When \(q<n\) the original binary Hessian still excludes the
arc. When \(q\ge n\) the leading target is purely angular and
has direction \(\ell\), which can neither equal a fixed nonroot
direction for general \(x\) nor agree with a target having
radial component. Thus a moving rank-one center is impossible.

## 4. Consequence of fixation

At a fixed center the angular Hessian must kill the entire space
of projected normals. It is zero. Indeed rank one would require
a complex multiple of \(m^2\) with \(m\) real angular, and
the angular Casimir trace at a critical zero is zero, whereas
\(m\) is nonisotropic. This conclusion used neither a generic
self-intersection assertion for the signed plane curve nor a
coprimality assumption on the shifted gaps.

## 5. Fixed rank two

We prove exclusion of all such centers in full support. For every
mixed support the conclusion up to the final quartic applies.

As seen in §2 the first two rows can be assumed proportional.
Normalize them to \(R\), denote their angle increments by \(X,Y\)
and the third by \(Z\). Their first derivatives \(T_i\) after
the same constant normalization and their second derivative
\(-DR\) lie in the row plane \(P\).

If \(R\) has just one nonzero entry, \(P\) contains its axis
and the nonzero derivative in the other two entries, proportional
there to \((\pm k_j,\pm k_l)\). The mixed Hessian forces the
third derivative row (the **first derivative of row three**)
to lie in \(P\). Thus the third phase has equal normalized
sines \(\sin(k_jx)/k_j,\sin(k_lx)/k_l\) and equal cosines,
up to the same signs. The sine-square equation at distinct
frequencies makes both sines zero, contradicting independence.

Otherwise \(R,DR\) span \(P\), so \(R\) has no zero entry
by \(T_i\in P\). Write \(T_i=(a_i'+b_i'D)R\),
\(i=1,2\). With normalizing scalars \(r_i\) so the original
rows were \(r_iR\), one has at the three values \(d=k_l^2\)
\[
       r_i^2\big((a_i'+b_i'd)^2+d\big)=d/R_l^2 .
\]
The two left quadratics therefore agree identically. Both
\(b_i'\) vanish or neither does.

In the latter case the mixed Hessian forces the first derivative
of the third row into \(P\). The pure cubes in \(X,Y\) have
nonzero coefficients because \(D^2R\notin P\). Mixed cubic
terms can only be \(XZ^2,YZ^2\), since every jet of order
at most one is in \(P\) and both repeated-row second jets
are in \(P\). Here and below the third pure powers vanish
by proportionality of the other two rows. The leading
homogeneous polynomial of the sine determinant is harmonic,
by the constant coefficient Laplace eigenfunction equation.
Thus the cubic is
\[
            A_1(X^3-3XZ^2)+A_2(Y^3-3YZ^2),\quad A_1 A_2\ne0.
\]
Its Hessian determinant is proportional to
\(XY(A_1X+A_2Y)+Z^2(A_1Y+A_2X)\).
Its only possible linear factors are \(X\pm Y\). Indeed a
factor independent of \(Z\) must divide both coefficients,
while a factor involving \(Z\) would force its opposite as
well and the quotient of the two coefficients to be a signed
square. Its orders at \(X=0,Y=0\) are one. This proves the
hypothesis of [the cubic test](F4_CUBIC_POLAR.md).

If \(b_i'=0\), a third-row first derivative outside \(P\)
gives leading cubic \((X^2-Y^2)Z\), again covered by the
same test. If that derivative is in \(P\), the first nonzero
jet is quartic. The pure \(X^4,Y^4\) coefficients are opposite
and nonzero by \(D^2R\notin P\). The first three jets of the
repeated rows all lie in \(P\); the only other possible
monomials are \(X^2Z^2,Y^2Z^2\), since first derivatives of
the two repeated rows are parallel to \(R\). Harmonicity gives
\[
                         (X^2-Y^2)(X^2+Y^2-6Z^2).
\]
This quartic has only ordinary projective double points.
For strictly positive labels the
[angular polar length bound](F4_POLAR_REVIEW.md), §3, gives
length 8, strictly below the required 55. This finishes rank
two in full support.

## 6. Fixed rank one and the initial jet

Normalize all three sine rows to the same \(R\) by nonzero
constant factors. Let \(T_i\) be the corresponding first
derivatives. As their pairwise determinants with \(R\)
are zero by §4, write \(T_i=a_i'R+b_i'B\) for a common
second vector \(B\), unless all are parallel to \(R\).

* If all are parallel, no entry of \(R\) is zero, and the
  constant and linear coefficients in the quadratics of §5
  show the normalizing scalars agree up to sign and the
  logarithmic slopes \(a_i'\) agree up to sign. By angle
  reversal and row signs all phases agree up to common-sign
  periods. The powers \(0,2,4\) in the row expansion are
  independent by the Vandermonde on \(D\). Odd powers 1
  and 3 are in the previous even spaces. The leading form is
  the degree-six Vandermonde in \(X_i^2\). We treat this case
  separately.
* If \(R,B,DR\) are independent, the leading jet is the cubic
  \[
                      \det(1,b_i' X_i,X_i^2)_{i=1}^3 .
  \]
  Here the displayed entries are rows. At least one \(b_i'\)
  is nonzero. The associated Hessian determinant is nonzero
  as a polynomial unless all \(b_i'^2\) agree. Indeed with
  \(b_1'\ne0\) its coefficients include nonzero multiples of
  \(b_1'(b_2'^2-b_3'^2)\) and
  \(b_1'(b_1'^2+b_2'^2-2b_3'^2)\), as in
  [the aligned calculation](F4_POLAR_REVIEW.md), §5.
  In full support the projected normal is general. Thus the
  [cubic test](F4_CUBIC_POLAR.md) applies except when all
  three squares agree.
* If \(R,B,DR\) are dependent and \(DR\) is independent of
  \(R\), use \(B=DR\). There are no zero entries and all
  \(b_i'\ne0\) by the polynomial identity of §5. With
  \(D^2R\) as third vector the powers \(0,1,3\) give the
  leading jet
  \[
                     Q_4=\det(1,b_i' X_i,b_i' X_i^3)_{i=1}^3 .
  \]
* If \(DR\) is parallel to \(R\), its only nonzero entry
  is on one axis. The vector \(B\) can be taken supported
  on the other two axes, with entries their signed frequencies.
  Each \(b_i'\ne0\); the third independent vector is \(DB\).
  The same \(Q_4\) results.

Restriction of \(Q_4\) to any coordinate plane gives, up to
scalar, \(XY(X^2-Y^2)\), proving reducedness since a repeated
homogeneous factor would also occur there. At a projective
triple point all second derivatives vanish. By the mixed
entries all \(X_i^2\) agree, then by the diagonal entries all
\(b_i' X_i\) agree. Thus unless all \(b_i'^2\) agree, §3 of
the polar review excludes this quartic for full support.
In the exceptional quartic the signs can be adjusted to give
the ordinary Vandermonde times \(X_1+X_2+X_3\), with just
one ordinary triple point at the common diagonal. The
exceptional cubic is the Vandermonde itself with the same
triple direction.

## 7. Splitting the triple direction

Use the notation of the last paragraph of §6, with the angle
signs already chosen and \(b_i'\) rescaled to one. For full
support put \(g_0=\gcd d_i,\ N=A/g_0\ge55\).
We use [the length refinement](F4_POLAR_REVIEW.md), §11.
The initial angular order \(m_0\) is three or four, the
initial polar has degree \(s_0=m_0-1\) and a single projective
node. It suffices first to study the unmodified polar on
its transverse critical solution above the common diagonal.

In the cubic case use the row basis \(R,B,DR\), divide the
first coordinate out of each row and take its second coordinate
\(t_i\) as local parameter. Here \(t_i=X_i-a_i'X_i^2+\cdots\).
Its last coordinate starts
\[
        -\tfrac12 t_i^2+
            (-2a_i'/3+C)t_i^3+O(t_i^4)
\]
where \(C\) is independent of \(i\), by \(S'''=-DS'\).
If the \(a_i'\) are not all equal, the gradient at common
\(t_i=T\) starts at order three in \(T\), in the fixed direction
represented by \(\det(1,dt_i,a_i')\). In the quartic case
with \(B=DR\), equality of the \(b_i'\) forces equality of
the \(a_i'\) by the leading and linear coefficients in §5.
In the quartic case \(DR\parallel R\) the last two coordinates
are common functions of their individual angles, starting,
after constant column scalings, with \(X_i,X_i^3\).
The first starts \(1+a_i'X_i+\cdots\). If the \(a_i'\)
are not all equal, differentiation at \(X_i=T\) now gives
a nonzero multiple of \(T^4\det(1,dX_i,a_i')\) at first order.
The coefficient uses the difference \(3-1\).

In both unequal cases the unmodified polar thus has a nonzero
term of order \(m_0\) on this diagonal, because its angular
direction is general. The face value vanishes on the diagonal
in these coordinates. A monomial unit or a change to the
complement \(\ker m\) therefore does not affect the nonvanishing.
After the blowup of §11, the transverse stationary point moves
by \(O(T)\) in the transverse ratios, so that leading value is
unchanged: the initial ratio function has a node there. Thus the
critical-value order \(b_j\) of that section is \(m_0\).
The length bound is \((m_0-2)^3+1\le9\), impossible.

In every remaining case the normalized first derivative rows
are identical as well as the normalized sine rows. The identity
\(S_j'^2+k_j^2 S_j^2=k_j^2\) forces the original normalizing
scalars to agree up to signs. Therefore these three phases
are translates as in §3, and the triple line is exact for the
leading face.

## 8. How close can a competitor come to an exact triple line?

We continue with full support. Write \(M=\min_i n_i\ge g_0\),
\(n\) for the omitted shifted label and \(q\) for the minimum
order of all three angular displacements in \(u\). We claim
\[
                            q\ge M/4 .                          \tag{1}
\]
All terms after the first radial change in the Weyl numerator
have exponent at least \(n+M\). For example use the nonnegative
deficit rows in [the 24-term check](tools/audit_f4_polar.py),
or add the positive contributions in a reduced word. In this
argument keep the whole remaining denominator together with
the angular units. The logarithmic angular derivatives of the
unit are bounded. Thus the normalized angular gradient being
\(O(\phi)\), for \(\phi=u^a\chi\), also holds before including
that unit, by the nonzero radial pairing and the derivative
along the arc as in §4 of the polar review.

### Order of the changed gradient on the line

First suppose the phases \(s\tau_i\) in §3 are not all equal
modulo \(\pi\). The vector \(\ell\) has zero order at most
three at **any** common angle, where order zero includes a
nonzero value. To check this, let \(K=K_1+K_2+K_3\) and
\(d_i'=K-2K_i\). The numbers \(d_i'^2\) are distinct. By
expanding the two determinants \(D_1,D_2\), one obtains up to
fixed nonzero constants
\[
    D_1=\sum c_i\sin(d_i'x),\qquad
    D_2=\sum c_i\cos(d_i'x),\qquad
    c_i=K_j-K_l\quad((i,j,l)\text{ cyclic}).
\]
If all three angles are distinct modulo \(\pi\), both functions
occur independently. The corresponding sum of three exponentials
has order at most two by the ordinary Vandermonde determinant.
If two agree, choose one of those two as reference. It suffices
to treat \(D_1\).

Suppose the first four jets of \(D_1\) vanish. By the two
Vandermonde kernels for the even and odd derivatives this implies
\[
        \sin(d_i'x)=P K_i,\qquad d_i'\cos(d_i'x)=Q K_i
\]
for constants \(P,Q\), since
\((d_j'^2-d_l'^2)/c_i=-4K_i\).
A zero \(d_i'\) forces \(P=Q=0\), impossible for the other
indices. If \(P=0\) then \(|K/K_i-2|\) is independent of
\(i\), impossible since three distinct real numbers cannot have
one absolute value. Otherwise
\(d_i'\cot(d_i'x)=Q/P\) is common to the three distinct
positive commensurable frequencies \(|d_i'|\), since reversal
of a frequency does not change this expression. By the
[three-frequency lemma](THREE_SINE_RIGIDITY.md) it must be
zero. Thus \(P^2K_i^2=1\) for all three indices, again
impossible. This proves the asserted order bound.

### Displacement estimate

Suppose \(q<M/4\). In the Hessian equation the first face
jet of order \((m_0-2)q\) precedes the first changed term.
The limiting displacement must lie on the common diagonal,
by the uniqueness of the projective node of the polar.
Write the common displacement as \(T\) of order \(q\),
and the transverse displacements as \(B\) of minimum order
\(r>q\) (possibly infinite). The original face numerator
has the form
\[
                  P_3(B)\,U(B,T),\qquad
                 \operatorname{ord}U(0,T)=(m_0-3)q.
\]
Here \(P_3\) is the binary Vandermonde. Consequently if the
first change also preserves the translated diagonal, every
term retains \(P_3\) by §3. The remaining factor has leading
value \(U(0,T)\); its transverse logarithmic derivative
contracted with \(B\) tends to zero. Euler's formula on
\(P_3\) contradicts the angular gradient being \(O(\phi)\)
(or the value itself vanishes).

Otherwise the transverse Hessian row at order
\(r+(m_0-3)q\), if this is below \(n\), cannot kill the
general transverse normal, by the binary cubic calculation.
Other entries involving the common direction are strictly
later because \(r>q\). Hence \(r\ge n-(m_0-3)q\).
If the changed gradient has zero order \(b\le3\) in the
preceding calculation, its angular contribution on the line
has order \(n+b q\). This is strictly less than each of
\[
    n+M,\qquad n+r,\qquad 2r+(m_0-3)q ,
\]
using \(q<M/4,\ m_0\le4\). These bound respectively all
later numerator terms, the effect of moving off the line
in the first change, and the old angular gradient. The
value itself has higher order since the changed determinant
is zero identically on the line. This contradicts the same
angular gradient estimate, proving (1).

Finally choose \(k=\max(s_0+1,\lfloor4a/M\rfloor+2)\).
Then \((k-1)q>\gamma=a-(A-1)/p\). The polar length bound
of §11 gives
\[
                  N\le (m_0-2)^3+k-s_0\le 9+4a/M .
\]
But \(A-4a\ge11 g_0\) on either connected facet by the
inverse Cartan matrix, so \(N\ge 11+4a/g_0\).
This excludes both exact triple cases.

The angular arguments of §§5–8 exclude all points in this chart
in full support except the all-stationary degree-six case
identified in §6, for which a separate calculation is needed.
The arguments through §4 apply to all eleven supports. The
full-support length inequalities must not be inferred for an
arbitrary wall weight without a separate support-field argument.

## 9. Orthogonal growth and a restricted pencil of polars

We now remove strict dominance in this chart. The nonorthogonal
case \(m(e)\ne0\) follows by the
[Gauss degrees](F4_GAUSS_COUNT.md) and
[the independent extension, §16](F4_CLASSIFICATION_AUDIT.md).
For the quartic in §5 there is a stronger unconditional exclusion
by [§10 of the same audit](F4_CLASSIFICATION_AUDIT.md), using
the [arithmetic lemma](THREE_SINE_RIGIDITY.md). The stationary
degree-six case belongs to the [separate analysis](F4_POLAR_REVIEW.md).
In the remaining sections suppose \(m(e)=0\), all original
sine rows are nonzero and the denominator is a unit, as at
the beginning. Use \(W=E\cap\ker m\) and \(D_e\) from
[orthogonal support](F4_ORTHOGONAL_SUPPORT.md).
It remains to exclude the nonstationary rank-one cases of §6.

Here is a useful elementary restriction test. Let \(Q\) be a
reduced harmonic ternary form of degree at least three with
ordinary double points as its only projective singularities.
If the real form \(m\) is not a factor, the projective
polar \(D_w Q\) for general \(w\in W\) is smooth. In fact differentiating the
polar value at such a singularity gives \(\nabla Q\parallel m\)
as the normal varies in \(W\). For a fixed point the Hessian kills
all of \(W\), hence is zero by the harmonic trace and reality of
\(m\). This forces at least a triple point. A moving point would
give a projective curve on which the two \(W\)-derivatives vanish.
In the line \(m=0\) this would make \(m\) a factor by Euler.
On \(m=1\) the restriction is then constant \(c\) on the curve,
so \(Q-cm^{\deg Q}\) has a repeated factor. At every intersection
of that factor with \(m=0\) the Hessian of \(Q\) has rank at
most one, and the point is singular. This excludes a double
point. For the only triple forms needed here, the Vandermonde
\(P_3\) on the transverse pair or its product with the common
direction \(T\), one can instead determine the polar singularities directly,
as follows.

For \(P_3\), a general projected binary polar is a nonsingular
quadratic since projection to the pair is either general or a
fixed real line. For \(T P_3\) the polar is
\[
                w_T P_3+T D_{w_B}P_3 .
\]
Here \(B\) denotes the transverse pair. We have \(w_T\ne0\):
the signed three-coordinate diagonal is never parallel to
a mixed weight. Indeed in the B3 frame its four-dimensional
direction is \((0,1,1,1)\), on the orbit of \(\omega_3\)
up to scale; in the C3 frame it is \((1,-1,2,0)\), on the
orbit of \(\omega_2\). Sign choices amount to angular Weyl
changes. Away from the axis a singular point would have both
\(D_{w_B}P_3=0\) and \(P_3=0\), forcing \(w_B\) onto a root
line. Thus in both forms the sole singularity is the ordinary
node of the polar at the axis. We use the general restriction
test only in the absence of triple points.

For the cubic in §6 with not all squares equal, first note
that \(m\) cannot have a zero angular entry in a rank-one case
here. Otherwise \(m\) lies in a signed two-coordinate plane.
Its orthogonal roots include the perpendicular B2, forcing
support 14 (or one positive label). But on 14 the two smallest
retained frequencies are \(3/2,1/2\) or \(2,1\), respectively,
whose sine ratio recovers the angular cosine. The denominator
unit and nonzero rows forbid coincidences. This same observation
excludes 14 altogether in the rank-one case.
The cubic is reduced: two nonzero \(b_i'\) give a squarefree
restriction to their coordinate plane, while one gives three
independent factors. If an all-nonzero linear form \(m\) divided
the cubic, the three restrictions to the coordinate planes
would require \(m_i/m_j=-b_j'/b_i'\) for each pair, impossible
(the vanishing of any single \(b_i'\) already forbids a factor
of this kind on a plane containing a nonzero coefficient).
A projective triple would make the cubic binary and its Hessian
determinant identically zero, excluded in §6. A reduced cubic
can also have a double point with coincident tangents, which
would not be covered by the restriction test. In this particular
cubic that cannot occur: the following direct calculation
supplies the needed check.

Here is the check for both determinants with unequal squares.
Write the affine row points as \((b_i'X_i,X_i^2)\) for the
cubic or \((b_i'X_i,b_i'X_i^3)\) for the quartic. For the cubic
with only one nonzero \(b_i'\) the product factorization already
suffices. Otherwise a singular determinant with three distinct
row points would need a line tangent at all three parameters,
by differentiating each row. A vertical line is impossible
since at least one \(b_i'\ne0\). For a line of finite slope
\(c\), simultaneous tangency in the quadratic case gives
\(2X_i=c b_i'\) and in the cubic-ordinate case \(3X_i^2=c\).
Substitution into the line equation forces equality of the
row points (or all coordinates zero). This also treats
a zero \(b_i'\) in the quadratic case. Three coincident points
would give equal squares of the \(b_i'\).
Thus two row points coincide. They cannot both be the origin
since one has a nonzero horizontal derivative there and the
third point would have to have second coordinate zero.
After signs and relabeling take \(X=Y=1,\ b_1'=b_2'=a_0\ne0\).
The determinant has the factor \(X-Y\), and the remaining factor
restricts on this line, up to scalars, to
\[
     a_0(1+Z^2)-2 b_3' Z
       \quad\text{or}\quad b_3'(Z^3-3Z)+2a_0
\]
respectively. Both have only simple roots because
\(b_3'^2\ne a_0^2\), with \(b_3'\ne0\) in the quartic.
Every such singularity is therefore an ordinary node.

The cubic is now excluded by the smooth projective polar,
equivalently the [ternary cubic test](F4_CUBIC_POLAR.md).
For the quartic with unequal squares, \(m\) likewise cannot be
a factor. Its nonzero coefficients would have to agree up to
sign by the restrictions \(XY(X^2-Y^2)\). This would be a
signed diagonal. Consequently its restricted polar is smooth.
We have \(p>2\) for all the relevant supports by the Cartan
matrix (14 was excluded). Thus (2) of
[the orthogonal comparison](F4_ORTHOGONAL_SUPPORT.md) requires
\(D_e\le8\), already impossible except possibly on 34 with
\(d_3=1,\ d_4\in\{1,2\}\). There the angular diagram is C3,
since the inactive roots are long. With \(k_3=1,k_2=3\)
the sine ratio is \(4\cos^2 x-1\), allowing at most two
distinct angular cosines with the same projective row.
The denominator unit requires three.

## 10. Split and exact triple lines with \(m(e)=0\)

Consider the remaining cubic or quartic with equal squares
in §6. The projected polar has exactly one ordinary node by
§9. We keep the notation \(j=3,4\) for the degree of the
initial form and write \(T\) for the displacement along the
diagonal and \(B\) for the transverse pair.

In either degree at least two normalized first derivative
rows coincide after the signs used in §7. Indeed all derivatives
are \(a_i'R+B_0\) for one common \(B_0\) independent of
\(R\). There are at most two distinct \(a_i'\). For three
distinct values the identities
\[
        (a_i' R+B_0)^2+D R^2=c_i D\mathbf 1
\]
(entrywise products) would imply, by interpolation in \(a_i'\),
that both \(R^2\) and \(RB_0\) are proportional to
\(D\mathbf1\). This would make every entry of \(R\)
nonzero and \(B_0\) proportional to it, impossible.
Thus two of the phases are identical up to a common-sign
translation as in §7. On B3 a retained difference of 1 or
a smallest frequency \(1/2\) would force the translation to
be \(0\bmod 2\pi\), violating the denominator condition.
On C3 a retained difference of 1 has the same consequence,
and smallest frequency 1 allows at most two distinct phases
modulo \(2\pi\) related by such translations. It follows
that the possible supports are 123 on B3, or 234, 134, 34
on C3. In each case \(p>A/a\ge4\).

### Unequal \(a_i'\)

In this case the critical-value order calculation in §7 still
applies: the vector of the \(a_i'\) has exactly two equal
entries, so \(\det(1,w_i,a_i')\ne0\) by the root test. The
unmodified central polar on \(E\) thus has length at most
\((j-2)^3+1\le9\) by
[the nodal length calculation](F4_POLAR_REVIEW.md), §11,
which only requires the stated projective node with invertible
transverse Hessian. Here we use the polar in \(E\) with
general \(w\in W\).

We justify the growth estimates needed for the use of this
length. If the order \(q\) of the total displacement were
less than \(1/(j-1)\), the angular rows of the conormal
equations would force a leading displacement on the diagonal,
since all radial changes start at order at least one. Use
\(T\) as scale and write \(B=T b\). In the polar of the
central face for the moving \(v\), allow the radial term
\(a s(u)\phi(0,Z)\) in addition to its angular derivative.
Divide by \(T^{j-1}\). Its leading polynomial in \(b\) has
a node at \(b=0\) **for every nearby normal**. The value
at its transverse stationary point has first term a nonzero
multiple of \(T\) by §7. The radial multiple contributes
nothing to this coefficient since the leading face jet
vanishes on the diagonal. The transverse equations give
\(b=O(T)\) by the nonsingular node and the error of order
\(u/T^{j-2}=o(T)\). The remaining derivative, along the scale
at fixed \(b\), has nonzero first coefficient of order
\(T^{j-1}\). Indeed the degree-\((j-1)\) term has coefficient
\(O(b^2)\) and the next term has nonzero coefficient at zero.
No radial change can cancel it. This proves \(q\ge1/(j-1)>\delta\).
Consequently \(d\ge1\). The identical argument applies to
the angular comparison polar of §2 of
[the orthogonal proof](F4_ORTHOGONAL_SUPPORT.md) with its
interpolated gradient errors \(O(u^d)\). Its length comparison
is therefore valid with the actual central length at most 9.
The only possible \(D_e\le9\) is on 34 with \(2d_3+d_4\le5\).
We excluded \(d_3=1\) above. For \(d_3=2,d_4=1\), the
frequencies \(6,4,1\) allow no nontrivial common-sign
translation: the smallest frequency and the even frequency
force a multiple of \(2\pi\). This excludes the split cases.

### Equal \(a_i'\)

Here all three phases are common-sign translates. Only supports
123 and 234 are possible by the preceding translation argument.
The first omitted shift therefore has order one. The phases
of this shift cannot all agree modulo \(\pi\): the shift is
\(1/2\) on B3 and 1 on C3, with three distinct original phases
modulo \(2\pi\). Also \(m\) has nonzero component along the
signed diagonal. Otherwise in the two frames of §9 it would
kill both \(e\) and that diagonal, hence a second independent
root (take a signed sum or difference of the two directions
with suitable scaling). Its perpendicular root system has only
one root pair.

Let \(r,q\) be the orders of \(T,B\) respectively, allowing
infinity. Put \(i=j-3=0,1\). Before multiplication by a common
unit the potential starts
\[
     P_3(B)U(B,T)+u\big(\ell(T)B+O(B^2)\big)+O(u^2),
               \qquad U(0,T)\sim cT^i,\quad c\ne0 .
\]
By §8 the vector \(\ell\) has order \(l\le3\) on the line.
The leading conormal test gives
\[
        q\ge1/(1+i)\quad(q\le r),\qquad q+i r\ge1\quad(q>r).
\]
Indeed in the first case the initial polar has no projective
singularity off the axis; in the second the transverse angular
block contracts the binary cubic with a general normal.
In particular \(q\ge1/2\) always and \(q\ge1\) if \(i=0\).
The axial gradient has order at least \(3/2\) by the expansion,
so \(d\ge3/2\) since \(m\) has nonzero axial component.
The transverse gradient of the old term has order at least
\(2q+i\min(r,q)\ge3/2\). Thus \(\ell(0)=0\).
If \(r<1/4\), then \(q\ge1-ir\) and the axial gradient
has order at least \(2-r\). Yet the transverse term
\(u\ell(T)\) has order \(1+lr<2-r\), strictly earlier than
all other transverse terms, impossible. Hence \(r\ge1/4\).

Use the shrinking-cylinder comparison in
[§4 of the orthogonal proof](F4_ORTHOGONAL_SUPPORT.md), with
\(r_0\) strictly between \(\delta\) and \(1/4\).
We detail the count. For transverse preparation take \(T\)
as axial coordinate, allowing a general tilt in the choice of
transverse plane while keeping the same axis. This guarantees
that the initial projective polar meets the transverse line at
infinity in simple points, avoiding its node. The tilt can be
taken over the constants. It changes neither the leading
critical coefficient on the axis nor the radii estimates.
The polar transverse gradient has length \((j-2)^2\) at the
central special fiber. On \(|T|=|u|^{r_0}\), scaling \(B\)
by \(T\) gives one simple transverse root on the axis and
\((j-2)^2-1\) off-axis with multiplicities, as in
[the transverse norm computation](F4_PARTIAL_BASES.md), §7.
The \(u\) terms and \(O(u^d)\) interpolation errors are smaller
than \(T^{j-2}\). The \(u^\delta\) perturbation of the normal
preserves the central face's exact triple line. Hence the
off-axis contribution to residual derivative winding is
\(((j-2)^2-1)(j-2)\).

At the remaining simple root \(B=O(u/T^i)\), by the transverse
Hessian on the axis. The axial derivative of the polar has
leading term
\[
        u\,\partial_T\{J(T)\ell(T)w_B\}
\]
where \(J\) is a unit at zero. Its order on the circle is
\(1+(l-1)r_0\), since the general normal projects onto a
general transverse vector. Indeed \(m\) is nonzero on the
axis. Variations of the normal change the coefficient by
\(o(1)\) relatively. Terms from the old polar in this derivative
are \(O(B^2)\) since the line is triple; other errors are
\(O(u B,u^2,u^d)\). All are strictly later since
\(d\ge3/2,\ r_0<1/4,\ l\le3\).
Thus the additional winding is \(l-1\le2\).
The transverse boundary can be taken at a large fixed multiple
of \(|u|^{r_0}\), since otherwise rescaling would give a
transverse root at infinity. The counts apply identically on
every fixed smaller positive multiple of the axial circle,
so all solutions counted have displacement order strictly
above \(r_0\). By the argument principle and the norm length
rule the total is at most \(6+2=8\), contradicting
\(D_e\ge11\).

This finishes all nonstationary, nonzero-row points off the
angular denominator in the perpendicular growth case.
