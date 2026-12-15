# Independent audit of the two-pair argument

This is a local mathematical review of the [strict self-dual
argument](A_STRICT_SELFDUAL.md), not external review. It covers
the proof for \(n\ge5\), trivial central character, regular
self-dual weight, using the earlier determinant, generic
finiteness and monodromy results cited there as inputs. It
does not reprove those inputs or treat a nontrivial central
character. The deductions below use the notation and equation
numbers of that argument.

**Outcome.** The first version's assertion that the balanced
product has at most three nonconstant powers fails when both
gaps differ and there is a positive common factor exponent.
The curvature correction in §5 resolves this issue. A second
proof using the derivative between the two pin kernels is
given below. I found no further gap in the plane comparison,
specialization, lateral analysis or recovery of the full
character under the stated hypotheses.

## Geometry and specialization

At the marker let \(q_0=1+b/a\). Direct expansion gives
\(2z\sim-a\omega/q_0\) and \(2mw\sim(a+b)\omega\). In
particular \((h_2-(b/a)h_1)/U\sim-A\omega\). The transverse
block on the two means, in the basis of covectors
\(dL-dM,dM\), has diagonal entries \(2z,2mw\) after division
by \(U\), to first order. Its derivative before division along
the frozen kernel direction has corresponding entries
\(-a\omega,-(a+b)\omega\). On the tail, the terms coming from
differentiating the leading character and its scalar multiple
in the first corrections sum to \(-u_0\omega\). Differentiating
the coefficient of \(X+Y\) contributes \(-2w\). This confirms
that the inverse-Hessian expression in (3) is definite despite
the two means having opposite Hessian signs. The sign change
under a signed permutation \(O\) in (7) follows because
\[
 O(-b/a,1)^t=\det(O)(-b_1,a_1)^t/a,
 \qquad (a_1,b_1)^t=O(a,b)^t.
\]
The scalar resetting the second normal coefficient is
\(\det(O)a/a_1\) at leading order. The potential ratio \(P/U\)
has leading value \(a_1/d\). This gives the sign of the slope
change, even for inversions of individual letters.

The specialization uses an odd factor of the critical cover,
not a count of points at the special value. The group acts
semilinearly on the successive fields through signs of the
transverse parameters. It preserves every valuation in their
flag. At each residue an odd degree remains odd. At the final
residue the group acts over the ground real Laurent field,
and its image is trivial by odd degree. A nonzero first order
vector of an escaping torus point modulo scalars would be fixed
by the group. Pairing with the gradient and taking the constant
coefficient of the logarithmic uniformizer derivative of the
potential forces it to be orthogonal to the target, also after
subsequent specializations. In the fixed plane the two target
coordinates have nonconstant ratio. This excludes a nonzero
rational order vector. Thus specialization retains an actual
torus point.

A useful way to check the repeated-divisor step is to work
over the real ground field with the algebraic chart of the
marked critical section over its independent outputs. The plane
parameter \(h_1(\omega)\) is transcendental over the ground
field. The additional formal outputs are independent, so the
generic lift here still tests a critical prime of codimension
one. Form the fiber product with the other source over the
independent outputs. Near the marked fold this product is
étale over the other source. The graph equation and its
differential both vanish at the generic critical lift by
conormality. Hence the graph equation has multiplicity at
least two along the prime there. The joint chart and source
point specialize along the flag, so the closure of the prime
contains the resulting pair. Locally at that pair the ring is
regular, hence factorial, and a repeated divisor remains
after completion. No assertion that the *whole* branch is
smooth at the special target is required.

If the transverse Hessian of the pullback were nonzero, the
quadratic term would be a nonzero square with transverse
normal. Solve the smooth repeated divisor for a transverse
variable. The sign involution preserves this unique divisor,
so with all other transverse variables zero the solution is
zero. This would place the entire local plane in the graph.
Differentiating would make the plane gradient Jacobian zero
as a formal germ. The plane potential is nonconstant since
the prescribed gradient is nonzero, and stable under both
inversions and the interchange of pairs, so its support spans
the plane. The Jacobian is not zero. In fact choose a generic
weight giving distinct heights to the support. The highest
nonzero vector and the highest vector independent of it are
the unique heaviest independent pair, which contributes a
nonzero squared minor. Thus (4) holds without inverting the
specialized competitor Hessian. At an ordinary competing fold
the repeated divisor must be its smooth critical divisor,
and the independent outputs give a nonsingular local chart.
Lifting back through the flag is then unique.

## Alternants and height

At a tail pin, even and odd log derivatives alternate between
the two spaces. When \(n\) is odd, there is one odd count and
the frequencies are integral. When \(n\) is even, both counts
are even and the roles of the two spaces reverse at the
negative sign. This proves the free-space counts, and also the
following convenient rule. If \(C\) is the type of the first
omitted row at one sign, the last included row at the other
sign, if present, has type \(C\). This includes an absent
first sign. Half-integral row functions at negative values
can be evaluated in one common phase with the inverse letter
given the opposite log branch. Signs cancel in each quotient.

The two denominator factors \(B_\pm\) have growth exponent
\(\rho_2\), because the number of pin equations of each type
plus the basic growth exponent gives exactly that sum.
Therefore \(J_\pm\ge\rho_2\), and \(I_\pm-J_\pm\ge2\)
by the shifted gaps. The diagonal strings each arise by
dividing a binomial of length \(I_\pm-J_\pm\) by the first
difference. Every nonzero root is simple in that factor.
Thus a singular diagonal zero has order two with Hessian
normal the angular difference. The limiting marked kernel
does not annihilate this difference in any signed frame.

At equal height the two lowering orders are at most one by
the normal-pairing equation, so equality forces both to be
one and both top pivots retained in each space. The first
correction \(2w\sum\sigma_i\) must be nonzero. The magnitude
comparison uses the normalized middle character at signs,
of absolute value at most one. The strict decrease when both
signs occur already follows from
\(\left|\sum\sigma_i\right|<m\). With a common sign, normalize
it to one. Then \(a,b\) are even and the leading potential
is positive, excluding the inverse orientation.

## The balanced product and the correction

The monomial-count shortcut alone is invalid. For example take
\[
  B(t)=t^2(t^{14}+6)(t^2-3/2).
\]
At \(t=1\) its two ratios \(r_i\) in §5 are \(1/7,-2\).
It has \(B\ne0\) and \(B'=B''=B'''=0\) there. This is an
abstract bracket example only. The logarithmic derivatives
of the *separate* brackets and the pin constraints matter.

The curvature repair works as follows. A pole of a ratio
\(r_i\) would force a negative leading sum in the second
radial log derivative, so both ratios are finite. When
balanced, one is in \((0,1)\) by the second-derivative
variance, so its stripped logarithmic angular derivative
times \(u\) has strictly positive limit \(T\). The other
has limit \(-T\). Away from a pin (8) gives a term of order
\(-2q\) in \(k_{MM}\). Its differentiated order is at least
\(-3q\), violating (7). At a pin the denominator difference
times \(u\) has limit \(C=\pm1\), with the positive space
written first. Unless \((C+2T)^2=1\) the same contradiction
applies. Thus \(T=1\). The relevant common angular exponents
are even, so the positive space has no common power and
\(H r_+=1\). Write \(h r_-=-1-l\) for the other space.
The variance gives
\[
             H-1=(1+l)(h+1+l).
\]
If the third derivative also vanished, the cubic logarithmic
moment would give \(H-2=h+2(1+l)\), forcing \(l(h+l)=2\).
This is impossible for nonnegative even \(l\) and positive
even \(h\).

Here is an independent argument for the same nonvanishing
at a pin, without the curvature test there. Let \(C\) be
the first omitted type, \(D\) the other, and \(M\) the
number of letters at the pin. Their unstripped orders are
\[
\begin{array}{c|cc}
 & f & g\\ \hline
 C&M+l_C&M+l_C+h\\
 D&M+1+l_D&M+1+l_D+H .
\end{array}
\]
Set \(l=l_C+l_D\). Differentiating \(g_C\) puts it in the
\(D\) kernel of the pins. In fact \(h\) is even and positive,
so the next \(C\) row at this pin vanishes. At the other
pin the last included type is \(C\), if present, so there
is no extra condition. The derivative retains leading
frequency \(J_C>0\). If \(l_C>0\), the derivative of
\(f_C\) belongs to the \(D\) kernel as well, with leading
frequency \(I_C\). Thus the pivots agree in the two spaces
and \(h=H\) from the common balance order \(q\).

For any \(h,H\), if the first three derivatives vanish at a
nonzero \(t_0\) where \(B\ne0\), the variance and cubic moments
give
\[
 h(1-2r_C)=H(1-2r_D),\qquad
                     (h-H)^2=4l(h+H+l).
\]
The second identity follows by substituting
\(hr_C+Hr_D=-l\). For \(l=0\) or \(h=H\) there are at most
three positive powers, so three vanishing derivatives are
impossible by the ordinary Vandermonde test on their distinct
positive exponents. We may therefore take \(l_C=0,\ l_D=l>0\).
If \(J_C=J_D\), the derivative of \(g_C\) is proportional to
\(g_D\), giving \(l=h-H-2\). But
\((l+2)^2<4l(h+H+l)\). If \(J_C=I_D\), the derivative has
a nonzero \(f_D\) coefficient, giving \(l=h-2\). The moment
identity would require
\(H=3l+2\pm4\sqrt{l(l+1)}\), impossible for a positive
integer \(l\). These exhaust the possible leading pivots.

Thus the scaled plane determinant has nonzero \(t\)-derivative.
In its implicit expansion, after multiplying angular
derivatives by \(\tau^q\), only nonnegative powers of
\(\tau,\tau^{2q}\) occur. One can see this by removing the
dominant power of each bracket separately before treating
the two variables as independent. The leading coefficient
of each stripped bracket at \(t_0\) is a unit. The nonzero
order \(q\) required for \(\tau^qP_2/P\) must be of the form
\(j+2kq\) with \(j,k\ge0\) integral, forcing \(q\) integral.
The slope would then have integral order of variation, whereas
\(0<\beta<1\).

## Unequal bracket orders

Since \(u D_2\log P\to0\), each selected angular term is a
unit. A switched ratio has order \(s_i+q>0\) with
\(s_i=(h_i-1)q-\delta_i\). Each angular derivative costs
at most \(q\), while a radial derivative preserves the order
bound. This proves the estimates for third derivatives in
(12), using the trace contraction away from pins. The extra
terms at repeated tail letters contract \(R\) with positive
squares, since the singular radial coefficient times the
root derivative reduces to the second root derivative. The
curvature inequality therefore bounds each diagonal entry.

At a pin the vanishing exponents \(h_i\) are positive even
integers. If \(s\le0\), the leading terms of the second
angular derivative must cancel with opposite signs, so their
first-derivative difference does not cancel. In (8) its
cross term with the denominator difference of order \(-q\)
has exact order \(s-q\). Its derivative has order at least
\(s-2q\), contradicting (7) since
\(2s-2q-\beta<s-2q\). If \(s>0\) the second slope tends
to zero by evenness, also impossible.

Away from pins, if \(s<0\), boundedness of the first and
second angular log derivatives forces a tie, opposite first
terms, the same \(h\) and then the same gap. In any tie the
Wronskians in (9) have orders \(-I_i,s+I_i\). Unequal upper
pivots would give
\(\operatorname{ord}k_{LM}=s-|I_+-I_-|<(\beta+s)/2\),
contradicting (7) and (12). When \(s\ge0\), (12) directly
forces equality of the two selected frequencies. These
comparisons justify discarding the first-order contribution
of the squared difference in (8) in the noncancelling case
of (13). For the cancelling case with \(s\ge0\), the linear
correction of radial power \(-\delta\) can reappear after
further angular powers. Its derivative has order \(s+lq\)
if the surviving analytic factor has order \(l\). The first
possible nonlinear contribution with one angular derivative
has order \(2s+q\), and all other radial powers cost at least
one extra order. These estimates give precisely the alternatives
in (14).

The mixed pin test survives cancellation of the two leading
angular derivatives. In the common pivot case \(Dg_+-Jg_-\)
has zero pivot coefficients but order \(h-1\) at \(y_0\).
Thus it violates the last constraint at the unique possible
pin. After rescaling it is the pin dual vector \(H\), with
leading frequency strictly below \(J\). In the mixed derivative
the new pin row projects onto the free plus row with exact
order \(J\). In the reverse projection, on the minus side,
the term \(U_-H(y)\) has order \(s-J\), while the other two
terms have order at least \(1-J\). There is no tie since
\(s<1\). For \(h\ge2\) the derivative on \(H(y)\) alone
produces the order loss \(q\) in the leading term. Derivatives
on the correcting ratios cost strictly less because \(s>-q\).
This proves (15) including the differentiated estimate.
For \(h=1\), the weaker tail coefficient \(\omega\) in (7)
already requires \(\operatorname{ord}R_{LL}\le\beta+2s<s\).
For \(h\ge2\) the square inequality requires
\(|R_{LL}R_{NN}|\gtrsim\tau^{2s-2q}\). The indicated bounds
give a strict contradiction also at \(s=0\).

## Recovery of the character

After the tail Schur complement, the leading rank-one plane
Hessian has a scalar proportional to
\(H-\nabla H^t(D^2H)^{-1}\nabla H\), nonzero near the
identity. For the means use \(w=zt\) and divide by \(z\).
At their leading solution the separate mean derivatives of
both first corrections vanish, so they contribute no term
of order \(z\) in the kernel direction of the Schur
complement. The centered tail contributes only from order
two there. The resulting leading fold equation gives
\(t=-q_0^2/\sqrt{XY}\) with the chosen branch. In particular
\[
       (h_2-bh_1/a)/R \sim 2q_0(1+q_0)z .
\]
Substitution into \(R\sim C H z^{-A}t^{-a-b}\) gives the
stated normalized angular germ. Equality of graph expansions
at the moving fold permits substitution of the scaled tail
outputs \(Rg\) coefficientwise in formal \(g\) with Laurent
coefficients. The nonsingular implicit system then computes
their limit. The Taylor factor
\(1-j(1+v_1/u_0)\) follows by differentiating the inverse
gradient to first differing degree, and is strictly negative
for \(j\ge3\). This recovers the normalized character, with
the trivial one-letter middle case separate. Hence the
argument proves distinctness as well as oddness in its
specified family.

## Extension to central order two

This section audits the proposed [paired extension](A_STRICT_SELFDUAL_PAIRED.md).
Now \(n\) is even, the highest weight entries are
half-integral, and the effective lattice consists of the
sum-zero integral and sum-zero half-integral vectors. The
deck involution is \(j(t)=z/t\), with \(z\) the nonidentity
central element of the effective torus.

The odd-degree packet factor has a real final residue for
the entire valuation flag including the last plane parameter.
A nonsplit quadratic lift is impossible. The element
\(D=t^\lambda\) would go to \(-1/D\); valuation uniqueness
at each stage gives zero orders throughout. On the last
residue the involution is trivial or complex conjugation,
and \(D\bar D=-1\) is impossible in either case. Choose a
representative over the odd field itself.

For a tail transposition choose a half-integral exponent
with all entries \(1/2\) except one entry \(1/2-n/2\) outside
that transposition. It is fixed by the transposition, so a
twisted action would send its value to minus its reciprocal.
The same unit and residue argument excludes this. Thus the
two orders agree within each tail pair. **At this stage a
ratio need not yet be assigned residue one merely from
equality of orders**, since a semilinear action can reverse
the sign of a leading term of a nonunit.

If inversion with \(\pi\) twists, its action on the representative
is \(z\pi\). Orders also agree within each free pair. Choose
a half-integral exponent with opposite entries \(\pm1/2\)
in every pair. Its value \(u\) is now a unit throughout the
flag. The ratio of a tail transposition applied to \(u\)
to \(u\) is the corresponding tail ratio or its inverse, hence
has residue one since the final action on coefficients is
trivial. The action by \(z\pi\) requires the product of the
free pair ratios, with the corresponding orientations, to
have negative residue. But \(u^2\) has positive residue and
is the product of *all* pair ratios with those orientations,
up to simultaneous inversion for the free pair comparison.
This is impossible. Once the twist is excluded, the fixed
plane and no-escape argument applies as before, and tail
equalities follow using units at the intermediate reductions.

The pinned numerator now uses nonzero integer frequencies.
At both pins the multiplicities are even, so every included
plus row has its successor minus row included. Differentiation
therefore maps the entire two-dimensional minus kernel into
the plus kernel, injectively since all frequencies are nonzero.
It preserves the respective leading frequencies, proving
\(I_+=I_-\) and \(J_+=J_-\) even before taking an angular
limit. Consequently a double balance has \(h=H\), and vanishing
of the first three derivatives is already impossible by the
three-power argument. In the common switched cancellation
case \(Dg_-=Jg_+\), impossible at an off-pin zero of equal
positive orders. This removes the need for the mixed pin
test there.

In (11) split the product denominator artificially according
to the integer-frequency numerator types. The two factors
\(B_\pm\) have powers \(\rho_2-1/2,\rho_2+1/2\) at infinity.
Their product is unchanged since
\((x^{1/2}+x^{-1/2})(x^{1/2}-x^{-1/2})=x-x^{-1}\).
For (8) retain the actual half-integer Weyl denominator, so
its first radial difference is still \(O(\tau)\). At a pin
the angular numerator and denominator differences may start
with *opposite* residues \(\pm1\) in units of \(1/u\). Square
the two separately. Their pole squares cancel; the remaining
leading term in the single dominant case is the cross term
with the **numerator** residue. Thus the order comparison in
§6 is unchanged. Finally a projective rescaling of the tail
letters is accompanied by the chosen sign of the effective
lift. If the inverse orientation survives the magnitude test,
applying \(j\) returns to the chosen orientation in the same
packet. The paired case has odd \(a,b\), so equality with
the integral case's even \(a,b\) cannot occur.
