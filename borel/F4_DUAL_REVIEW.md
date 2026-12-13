# Independent check of the interchange of F4 root lengths

## Result

This audits §§2–6 of the [affine comparison](F4_AFFINE_RIGIDITY.md).
I obtain the same exclusion. In particular the squared denominator
in the trivial-tail calculation must include the square of the
change of scale. I give a direct Hessian check, an alternate
stationary-point resultant, one parity test handling two different
competitors and a second torsion calculation for the minimal weight.

There is a version independent of the number of nonconical branches.
Use complex simply connected F4 with character lattice
\(M=\mathbb Z^4+\mathbb Z(1,1,1,1)/2\). For a nonzero dominant
integral highest weight let \(F_\lambda=D\chi_\lambda\) on the
actual torus, with the logarithmic gradient in the common
orthogonal frame. Use
\[
 R=\operatorname{diag}(R_2,R_2),\qquad
 R_2=\frac1{\sqrt2}
       \begin{pmatrix}1&1\\1&-1\end{pmatrix}.
\]
This involution exchanges the long and short *lines* and
normalizes the Weyl group \(W\). It need not act on \(M\).

**Independent signs in both frames.** For any finite list of
\(\kappa R^j F_\lambda\) with \(j=0,1\) and
\(\kappa\in\mathbb C^\times\), identify entries with the same
\(\lambda,j\) and the same \(\kappa\) up to sign. On the ordered
Cartan the resulting inverse permutations have independent signs.
Their nonconical odd branch supports have independent square
classes. In particular, writing \(O_\lambda\) for the reduced
union of nonconical divisors with odd meridian for \(F_\lambda\),
\[
                     O_\mu\ne c R O_\lambda
                  \quad(c\in\mathbb C^\times).
\]
A Weyl transformation on any target just relabels the inverse
points. This is a deduction about the torus maps, allowing
arbitrary additional target scales. It makes no assertion of
an action of \(R\) on the group or its Lie algebra.

## 1. Specialization in different frames

I use the [independent sign proof](F4_JOINT_REVIEW.md) for the
same-frame comparisons, the selected ordinary ambient folds,
and the geometry of the angular zeros. Order the entries as
in §2 there. In standard coordinates \(\lambda=(a,b,h,k)\)
with \(a\ge b+h+k,\ b\ge h\ge k\ge0\), the octagons have
\(a>b>0\), with pole \(A=3a+b\). The ends \(d\omega_1,d\omega_4\)
have \(A=2d\). Use decreasing \(A\), ends first at a tie,
node 1 before node 4. Order copies of \(\omega_4\) by decreasing
absolute scale, including across frames.

Fix an earlier selection and test a later entry in the other
frame. Work in the earlier frame, absorbing the relative
nonzero scale into the competing potential \(P\). Suppose the
later meridian is odd at the selected nonconical branch. Away
from the minimal selection, use the two commuting short tail
reflections in the **candidate** frame. Their conjugates by
\(R\) are the reflections in \(e_3+e_4,e_3-e_4\) in the
selected frame. Both fix the selected fold, whose two tail
letters are one. One may use a different pair of reflections
for each comparison since the selected ambient graph is fixed
by each pair. Choose simultaneous eigenvectors for its free
output coordinates.

The odd weighted count at the generic graph now specializes
by §1 of the sign proof. An invariant valuation cocharacter
would lie in the first two coordinates. The logarithmic
residue identity precludes escape since the projective target
varies in that plane. There is therefore a Puiseux candidate
satisfying
\[
                    DP=RT,\qquad D^2P\,R\nu=0,                    \tag{1}
\]
where \(T,\nu\) are the selected target and normal. The entire
candidate fixed torus has letters \(z,w\) of characters
\(-\beta=(e_2-e_1)/2,-\gamma=-e_2\), obtained by killing
\(e_3,e_4\) in \(M\). This use of short signs avoids dropping
torsion components. At an ordinary candidate fold we also have
equality of the ambient graph germs after applying \(R\),
by the unique lift of the prescribed critical section through
the successive valuations. In §4 below, for a different choice
of subgroup, the torsion is retained explicitly.

Both selected projective departures, of target and normal,
have order one. The change of frame preserves these orders,
interchanges axis and diagonal, preserves the distinction
between real and nonreal projective directions, and carries
the interior of the standard positive plane chamber to itself.
We can therefore use the edge exclusions in §§3 and 6 of the
sign proof, with one important change.

* An end cannot occur with both chart orders positive. An
  octagonal corner has interior limiting line. Where the
  limiting angular face is nonzero the edge height \(L\)
  must satisfy \(L\ge A\), impossible for octagonal edges.
  A simple zero has invertible plane Hessian. A double zero
  requires an axial or diagonal limiting line and odd pole
  \(2L-1\), incompatible with an end of even pole.
* For a higher angular zero the persistent case gives zero
  target. In the changing case the balance with angular
  leading target has curvature tending to zero, whereas
  the selected ends have orders \(-1,-3\). Orthogonality
  preserves this curvature order. The other balance requires
  the axial pin \(-1\) and odd first changed grade \(p\).
  Grades \(p\ge3\) fail the normal departure test. For
  \(p=1\) the selected end would now be node 1, of curvature
  order \(-1\). The old curvature bound is insufficient.
  The parity test in §3 handles this case.

Thus we need only octagonal corners, this last pin, and ends
at equal pole. The minimal selection requires a separate axis
point rather than a pole.

## 2. Octagonal corners

Put \(u=2a,\ v=a+b\), so the projected top is
\(\lambda_0=u\beta+v\gamma\) and \(A=u+v\). Primes denote
candidate data. At a candidate corner the pairing with the
normal divided by the vertex monomial has order one. By (1),
holding that normal fixed, its two log derivatives in the
plane letters equal \(u',v'\) times itself. Each derivative
is divisible by its respective letter in the chart polynomial.
Thus both chart orders are at most one. The pole gives
\(A\le u'+v'\le A\), forcing both orders one.

After taking valuations into the plane chamber, the limiting
interior lines can match only up to overall inversion. Use
full inversion and change the scalar sign if necessary.
Matching directions and poles forces
\[
 \theta=\frac{u+v}{u+2v},\qquad \ell=\sqrt2\,\theta,\qquad
 (a',b')=\theta(a+b,a-b),\qquad (u',v')=\theta(2v,u).
                                                               \tag{2}
\]
Both folds are ordinary by the corner equations of §5 of the
sign proof. Write the local character up to scale as
\[
 z^{-u}w^{-v}H(t)
       \big(1+z V_1(t)+w V_2(t)+O((z,w)^2)\big)
\]
with orthogonal tail logs \(t\) and B2 character \(H\) of
highest weight \((h,k)\). The ambient curvature in that proof
has order \(-1\) for \(H=1\) and positive order for
\(H\ne1\), including possible vanishing. Hence the tails
must be either both trivial or both nontrivial.

### Nontrivial tails

Write \(T_{\rm plane}=Y(u\beta+v(1+W_*)\gamma)\) and
\(\xi=T_{\rm tail}/Y\). In the \(\beta,\gamma\) basis
\(R_2\) sends \((r,s)\) to \((\sqrt2s,r/\sqrt2)\).
Consequently
\[
 Y'=(1+W_*)Y/\ell,\qquad W_*'=-W_* /(1+W_*),\qquad
 \xi'=\ell R_2\xi/(1+W_*).
\]
The change in \(W_*^A Y\) is a unit whose value at
\(W_*=0\) is a nonzero constant. The regular critical graph
extension there, from §5 of the sign proof, and equality of
the full germs imply
\[
    P_\lambda^*(\xi)=C P_\mu^*(\ell R_2\xi),\qquad
    P_\lambda^*=H(t)V_1(t)^u V_2(t)^v,\qquad
    t=(\nabla\log H)^{-1}(\xi).                                  \tag{3}
\]
Indeed the change of \(W_*,\xi\) is regular and invertible
at the origin, so the comparison by completed translation of
the moving point still applies. Positivity at \(\xi=0\)
forces \(C>0\). The inverse real moment map is analytic in
the interior of the weight polygon by positive covariance
and coercivity. Thus (3) continues on the common real interior.

Set the ordinary labels equal to
\((l_1,l_2,l_3,l_4)=(b-h,h-k,2k,a-b-h-k)\) and put
\(S=[l_4=l_3=0]\), \(T_0=[l_1=0]\). From the two B2
degree-one slices in §5 of the sign proof the exponential
rates of \(P_\lambda^*\), using \(t=(s,0),(s,s)\) and
\(s\to+\infty\), are respectively
\[
  E=h+u/2+v-uS-vT_0,\qquad
  h+k+u(1-[l_4=0])+v(1-[l_1=l_2=0]).
\]
For instance, a Cartan subtraction for the spin slice costs
one unit on the diagonal, and costs one on the axis only
when the short label \(l_3\) vanishes. For the vector slice
the cost of subtraction is one on the axis and one on the
diagonal only when the long label \(l_2\) vanishes.
The axis rate is nonzero since \(h\le b<a\), and the
diagonal rate is positive.

On each ray the distance in the moment coordinate to its
endpoint is asymptotic to \(c e^{-s}\) with \(c>0\). All
weight gaps in the ray direction are integral, and the
string lowering by \(e_3\) occurs since \(h>0\). It gives
the first gap one on both rays. The endpoints must therefore
match in (3), since a mismatch would equate a finite positive
interior value to a limit of zero or infinity. Exchanging
axis and diagonal gives
\[
   (h',k')=\theta(h+k,h-k),\qquad
   (l'_1,l'_2,l'_3,l'_4)=\theta(l_4,l_3,2l_2,2l_1).
\]
Comparing the selected axis to the candidate diagonal now
requires equal exponential rates because the endpoint distances
are constant multiples. But the candidate rate is
\(E'=\theta(2h+2v(1-T_0)+u(1-S))\), and
\[
 E'-E=(2\theta-1)\big(h+u/2+v(1-T_0)\big)+(1-\theta)uS>0
\]
since \(1/2<\theta<1\). This excludes the corner.

### Trivial tails by the two linearized Hessian equations

Take the normal \(\nu=\nu_0+\epsilon\nu_1\) with
\(\beta\cdot\nu_0=v,\ \gamma\cdot\nu_0=-u,
\lambda_0\cdot\nu_1=1\). For the candidate take \(R_2\nu\).
Use the full-pole output component \(T_*=\nu_1\cdot T\),
transporting both vectors by \(R\) on the candidate side.
For either plane top \(p\) and corresponding normal
\(m_0+\epsilon m_1\), put \(b_*=p\cdot m_1\). It equals
\(1,\ell\) respectively. Define
\[
   M_p=(p-\beta,\ p-\gamma),\qquad
   J=\operatorname{diag}(M_p^t m_0),\qquad
   c=(1/4,2/5)^t .
\]
The columns of \(M_p\) are the two first-layer plane weights.
Let \(Z_i\) be the coefficient of \(\epsilon\) in
\(z V_1(0),w V_2(0)\), respectively. The two plane Hessian
equations and the tail Hessian and its normal derivative
at first order, after removing the leading monomial and
constant, give
\[
       M_p J Z=-b_*p,\qquad H_1=c^t Z,\qquad H_2=c^t J Z.
\]
The variances \(c_i\) are those of the spin and vector
characters. Both \(M_p,J\) are invertible since the pole is
greater than one and the conormal has nonzero pairings with
both basis elements. In \(T_*\,\nu\cdot T''\) for a unit
tail displacement, the coefficient of \(1/\epsilon\)
is \(b_*H_2/H_1^2\).

Set \(x=u/v\). Direct inversion gives the two coefficients
\[
 -\frac{20v x^2(A-1)(5x+8)}{(5x^2-8)^2},\qquad
 -\frac{5v x^2(A-1)(x+2)(4x+5)}
             {(x+1)(2x^2-5)^2}.
\]
In particular the \(Z\) vectors are
\((x,-1/x)^t/(A-1)\) and
\(\theta^2(-4/x,x)^t/(A-1)\).
This independently checks the scale factor in the squared
denominator in §4 of the affine comparison. Their curvature
difference is
\[
 \frac{5v x^2(A-1)(x^2-2)(4x^2+9x+8)(5x^2+18x+10)}
      {(x+1)(2x^2-5)^2(5x^2-8)^2}.
\]
Neither a pole nor a zero is possible for positive rational
\(x\). This excludes the remaining corner.

## 3. The ends

A selected node 4 of label \(d\ge2\) becomes diagonal.
The tie order allows only node 4 as a competing end, and its
diagonal edge has \(L=d<A=2d\). The axial edge has constant
leading character and axial limit. Thus only a selected node 1
remains here. Its diagonal line becomes axial.

### One parity test for two possible axial limits

Write \(R_0,U_0\) for the radial and angular outputs in the
centered edge chart and \(S_0=U_0/R_0\). In the node 1
selection with angular letter \(z\) these outputs are
\(T_1+T_2,T_2-T_1\). In the axial frame with angular letter
\(w^{-1}\) they are \(2T'_1,T'_2\). The change of frame
multiplies them respectively by \(\sqrt2,-1/\sqrt2\),
up to harmless signs from chamber choices. Thus a nonzero
linear term of \(R_0 S_0^A\) as a function of \(S_0\) is
preserved. Such a term occurs at every selected node 1 by
equation (4) in the sign proof. In its radial parameter the
relative linear coefficient is \(-2/5\) for \(d=1\) and
\(8-4/A\) otherwise, with nonzero slope derivative.

In the candidate axial chart take
\[
            w^{-1}=-e^q,\qquad r=z\sqrt w.
\]
Locally at \(q=0\) the Weyl reflection in \(e_2\) sends
\((z,w)\) to \((zw,w^{-1})\) and hence
\((r,q)\) to \((-r,-q)\). It fixes the radial output and
negates the angular one. On any invariant critical arc
where \(S_0\) is a local parameter, \(R_0 S_0^A\) must
therefore be even in \(S_0\), since \(A=2d\).
This contradicts the selected linear term. It suffices to
check invariance and the local parameter in each case.

1. For a candidate node 4 the leading character is constant,
   with next coefficient \(4(t^{1/2}+t^{-1/2})\) at
   \(t=w^{-1}\) after choosing compatible square roots.
   The plane critical equation after removing the radial
   pivot and the common radial factor begins with the second
   angular derivative of this coefficient. Its only zero is
   \(t=-1\), simple in \(q\). The implicit plane solution
   \(q=q(r)\) is unique, hence invariant. Its slope has
   nonzero linear coefficient \(\pm4i/A\) in \(r\). This
   includes \(d=1\) and needs no ambient ordinary candidate
   fold or second-layer formula.
2. At the changed axial pin on an octagon, \(p=1\). Use
   §6 of the sign proof. In that notation the first face
   starts with \(Cq^5\), the first changed coefficient has
   \(B_0\ne0,\ B_q=0,\ B_{qq}\ne0\), and the balance
   requires \(r=s q^3\) with \(s\) a unit. The determinant,
   normalized by the scale and \(r^{-2L}\), starts in
   degree six in \(q\) with coefficient
   \[
               (L-1)^2 B_0 s(20C+B_{qq}s).
   \]
   Its nonzero root is simple, so the analytic \(s=s(q)\)
   is unique. This proves invariance under simultaneous
   negation. In units of the scale times \(r^{1-L}\)
   the radial output tends to \((L-1)B_0\), and the
   angular output starts with
   \(5Cq^4/r+B_{qq}q\sim(3/4)B_{qq}q\).
   Thus the slope is a local parameter.

### A centered B3 stationary obstruction

The only remaining end candidate is node 1 on its axial
edge of height \(2m=2d\). Its nonzero leading character
\(f_m(x)\) would have to satisfy
\(D_x f_m=D_x^2 f_m=0\), \(D_x=x\partial_x\), by the
axial limiting target and singular plane Hessian.
This is a different test from the one in §3 of the sign
proof, which uses \(x^m f_m\) for a diagonal target.

The generating series in that proof gives the monic integral
degree \(m\) polynomial in \(y=x+x^{-1}\) with series
\[
 \sum_{m\ge0} f_m(x)t^m=\frac{1+t}{(1-t)^4(1-yt+t^2)}.
\]
At \(x=\pm1\) the second log derivative is nonzero. Indeed
the \(y\)-derivative at \(y=2,-2\) has series respectively
\(t(1+t)/(1-t)^8\) and \(t/((1-t)(1-t^2)^3)\).
Elsewhere the two conditions imply a common zero of the
first and second \(y\)-derivatives.

Here is an elimination without the second-order differential
equation of the affine comparison. Put \(n=2m+5\) and
\[
 \begin{split}
 U&=x^5w^2-1-\tfrac{n(n^2-1)}{24}w(x^4-x)
                    +\tfrac{n(n^2-9)}8 w(x^3-x^2),\\
 \mathcal D&=x\partial_x+mw\partial_w,\qquad
 V=(x-1)\mathcal D U-(m(x-1)+5x)U .
 \end{split}
\]
Since \(U(x,x^m)=(x-1)^5 x^m f_m(x)\), the two stationary
equations require \(V=\mathcal D V=0\) at \(w=x^m\).
The quadratic-quadratic resultant is
\[
 \operatorname{Res}_w(V,\mathcal D V)=
 -\frac{n^2}{36}\Big(\prod_{j=0}^5(m+j)\Big)
     x^9(x-1)^6\big(c(y^2-4)+6y+8\big),
 \qquad c=(m+2)(m+3).
\]
The last quadratic has discriminant \((4c-4)^2+20\),
strictly between consecutive squares since \(c\ge12\).
Hence \(my\) has quadratic trace \(-6m/c\), strictly
between \(-1\) and zero. But \(my\) is integral since
the \(y\)-derivative has leading coefficient \(m\).
This contradiction finishes the end comparisons.

## 4. The last axial comparison on a different fixed locus

Only copies of \(\omega_4\) are left. Use the axial ordinary
fold with unscaled squared Hermitian target norm
\(36+24\sqrt3\) from §4 of the sign proof, in the earlier
frame. The plane argument of §1 is replaced by all three
tail signs there. The transported signs in the candidate
frame are the commuting reflections in
\(e_1-e_2,e_3-e_4,e_3+e_4\). Their only invariant
cocharacter direction is the target line \(e_1+e_2\).
No nonzero order on that line pairs to zero with the target.
Thus the same flag specialization yields an actual torus
point fixed by these reflections, critical in that direction.

Here the fixed locus has **four** components. With
\(t_j=t^{e_j}\) and \(b=t^{(e_1+e_2+e_3+e_4)/2}\)
we have \(t_1=t_2=z,\ t_3=t_4=\delta=\pm1,\ b=\eta z\)
where \(\eta=\pm1\). This follows by imposing the three root
equations together with \(b^2=\prod t_i\). The short-root
character plus its two zero weights has coefficient
\(M=2+\eta(1+\delta)^2\) on \(z+z^{-1}\), with all remaining
terms constant. Thus criticality on the fixed line forces
\(z=\pm i\) and the unscaled squared target norm is
\(2M^2\le72\). The earlier scale has at least the later
absolute value, so this is impossible. The
[other choice of signs](F4_AFFINE_RIGIDITY.md), §6, has only
two components and yields the same two possible squared norms.

This completes the cross-frame exclusions. Each earlier
selected meridian is odd for its own map and even for all
later entries. Together with the same-frame proof this gives
a triangular sign matrix with ones on the diagonal, proving
the statement in the introduction.

## Reproduction

Run the [independent check](tools/audit_f4_dual_review.py)
with assertions enabled.

~~~sh
PYTHONPATH=src:tools sage -python tools/audit_f4_dual_review.py
~~~

The symbolic calculations address the two linearized Hessian
equations and the centered B3 resultant. The changed-pin
calculation in one representation checks the signs and units
in the local balance. The involution proof, not that finite
example, treats all labels. The last check sums the minimal
weights directly and tests all four fixed components.
