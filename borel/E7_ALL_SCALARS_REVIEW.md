# Audit of the E7 last scalar and terminal A1 calculations

Use the conventions of [the scalar proof](E7_ALL_SCALARS.md) and
[the terminal proof](E7_ALL_TAILS.md). I checked the path and
coefficient inputs, the scalar obstructions, and the terminal
identities including the extra terminal power. This review takes
the initial pencil and the pivot estimates used to extract that
power as separate inputs. It does not infer a monodromy group
from these tests alone.

## 1. Scalar tests

On the restricted diagonal pencil the trace correction is the
numerator \(\sum_j a_j^2 C_j Y_j^{e_j-2}/L_j^2\) divided by
\(\sum_j a_j^2/(L_jY_j)\), by projection along the metric dual
of the height. For two positions substituting
\(Y_k=-a_k^2L_jY_j/(a_j^2L_k)\) gives first equality of the
exponents and then precisely (2) in the scalar proof. For three,
if some exponent exceeds two, its variable can tend to infinity
while the two others stay finite and nonzero on the pole
divisor. For all exponents two, terms with the same nonempty
stem are positive real multiples of a common coefficient at
positive angular arguments. Distinct stems separate by active
powers. In (5) of the [path proof](E7_ALL_PATH.md) the variable
of the free blue neighbor never occurs in the immediate
minimizing terms. It separates arms, then taking a fixed such
minimizing term separates stems and removes the extra same-arm
power. An empty immediate blue stem cannot have exponent two.
For direct retained positions with exponent two, at most one
attachment at \(i\) has nonzero constant term and the others
have distinguishable path monomials.

For two final leaves on the same stem the first angular
monomials follow from the following calculation. Set a lowering
letter on the path between the two attachments to zero. The
product of the two normalized characters agrees with the
normalized highest constituent by disconnection or removal of
one weight. The difference is thus divisible by the whole
path product. At squarefree degree on a path with \(l\) nodes,
the product has \(l+1\) choices of a split between its ends.
The single constituent has \(l\) choices. Indeed the shifted
end reflections have deficit at least two, so the inactive
interior denominator cancels and only intervals meeting an end
remain. There is either one whole interval or a cut into two.
For coincident ends the rank-one string gives difference one.
When the first attachment is corrected, its own letter
multiplies the shortened path. With coincident attachments the
second constituent is omitted. Both rules again give coefficient
one. Corrections elsewhere cost an extra letter. This also
explains why a direct step can match a corrected shared step in
leading degree only with a single correcting neighbor and
coincident attachments. The residual ratio then compares
\(\chi_{m\nu}\) to \(\chi_\nu^m\), whose normalized simple
coefficients are \(1\) and \(m\).

For the potentially equal retained steps of §3 of the scalar
proof, on \(A(N,1)=0\) one has
\[
 x^N=(1-v)/(1-xv)+O(v^3),\qquad x=\zeta\exp(\eta v+O(v^2)),
 \qquad\eta=(\zeta-1)/N .
\]
The two numerators are \((1-v)(1-x^m)\) and \(1-x^N\)
modulo \(v^3\). Their ratio has value \(m/N\) and logarithmic
derivative \(-1+(m-N)\eta/2\). Adding the derivative of the
two fundamental factors gives
\[
 -1+(m-N)\eta/2+m\left(1+\zeta-\zeta(1+\eta)/(1+\zeta)\right).
\]
Multiplying by \(2N(1+\zeta)/\zeta\) gives the polynomial in
the scalar proof, positive on the specified conjugate for
order at least four. The order-three sign is opposite to the
required one.

For an empty free blue stem, equality of powers requires the
other stem to consist exactly of one immediate minimizer.
The shared-step test above removes every indirect last step.
For a direct last step, the possible pairs of ends in this
order are \(1,2\) and \(2,1\). The checker verifies
\(2a_k>a_j\) coefficientwise in both orientations. In the
remaining equation (3) of the scalar proof, every conjugate of
\(2+\zeta+\zeta^{-1}\) is positive with the same \(m\)-th
power. The integer possibilities are \(1,2,3\), giving orders
three, four and six. Order three fails by sign. For either other
order and \(a_k/a_j=c/d\) in lowest terms, the numerator of
\(m/n_i\) is divisible by \(c^{2(m-1)}\), since cancellation
in the power of \(2\) or \(3\) introduces no factors of \(c\)
into the denominator. This forces \(c=1\), then \(2a_k>a_j\)
forces \(d=1\). But the right side has modulus at least
\(2^{m/2}\ge m\).

## 2. The terminal series

Let \(D=u\partial_u-v\partial_v\) and
\(H=((1-tu)(1-tv))^{-1}\). At \((u,v)=(1,-1)\)
\[
        DH=2t/(1-t^2)^2,\qquad D^2H=8t^2/(1-t^2)^3.
\]
For \(m=2k+1\) the value of \(D^2h_m/(u+v)\) there is
\((k+1)(4(k+1)^2-3)\) by taking the coefficient of \(t^m\)
in \(\partial_vD^2H\). The perturbation
\((a+\epsilon L,-a+\epsilon L)\) gives the cross term
\(2aLCm(m+1)\) in the numerator. The \(uv\) multiplier in
\(-C'uvh_{m-1}\) is annihilated by \(D\) and equals \(-1\)
at this point. Hence its contribution is \(a^2 C'(m^2-1)\),
whereas \(-E h_{m+1}\) contributes \(-a^2 E(m+1)(m+3)\).
The first log layer gives \(4aL^2\) and the pure second powers
give \(8a^2g_2\). Subtracting the continued leading root times
this denominator correction and dividing by
\(a^2 C L(m^2-1)\) gives exactly (2) in the terminal proof.

## 3. The incoming step and the extra power

Let \(p\) be the preceding active position, \(j\) the terminal
and \(q\) the outgoing leaf. Let \(R\) be the inactive components
outgoing from \(p\), excluding \(q\). Use normalized characters
\(\chi\) on \(R\), and let \(\nu_p,\nu_j\) be their attachment
weights there. For a shared step let \(b\) be the neighbor of
\(j\) toward \(p\). Put \(s=n_p\) for an ordinary parent or
\(s=n_p+1\) for a corrected one. In the ordinary case use
a single dummy \(l\) with \(x_l=1,\alpha_l=0\). For a
correction sum over \(l\in R\) neighboring \(p\).
Write \(d_l=s\nu_p-\alpha_l\). The ordinary or corrected
first factor and the next two brackets are
\[
 P=\sum_l x_l\chi_{d_l},\qquad
 T_h=\sum_l x_l\big(\chi_{d_l}\chi_{h\nu_j}
        -[l\ne b]\chi_{d_l+h\nu_j}\big),\quad h=m,m+1 .
\]
The actual \(C,C'\) use \(T_m,T_{m+1}\) times the same prior
factor. At the incoming reflection use \(e=(m+1)\nu_j-\alpha_b\).
The corresponding \(E\) up to the same prior factor is the
sum of \(x_lx_b\chi_{d_l}\chi_e\), with the following terms.

* For \(l=b\) add \(x_b\chi_{d_l+(m+1)\nu_j}\). This uses one
  lowering and one reversed sign, because one reflection feeds
  both active rows.
* For \(l\ne b\), when \(b\) is not adjacent to \(p\) and
  \(l\) is not adjacent to \(b\), subtract
  \(x_lx_b\chi_{d_l+e}\).
* In the other cases the simultaneous entry is absent.

These possibilities exhaust the row budgets in
[the path review](E7_ALL_PATH_REVIEW.md), §2. An uncorrected
parent at its blue minimum would need a displacement of at
least two more degrees, exceeding its budget. In a longer
shared path any previous active position is adjacent to \(p\)
in these diagrams. Thus it is incompatible with selection of
\(p\) regardless of the corrections. If instead \(p,j\) are
adjacent, the terminal selection itself is incompatible and one
uses \(T_m=T_{m+1}=P,\ E=0\). The same suffix division works
when the incoming factor at \(p\) depends on previous angles.
The diagram test rules out a tie through a free blue neighbor
for these terminal positions. The only free centers that have
such a path have no second arm for a minimizing activation.

The formulas give \(E/C\ge0\) at positive letters by the tensor
product decomposition and \(C'/C\to1\) by the leading path
test in §1. In the log denominator at pure degrees one and
two only grade-one roots contribute, since a root with
coefficient two at \(j\) and zero at \(q\) would pair to
\(-2\) against the simple root at \(q\). This is impossible
for such a positive root. Hence \(L,2g_2\to1\) on these paths,
contradicting the necessary terminal equality.

## 4. Retained positions and checks

With \(l\) the retained attachment, at zero exterior powers
other than \(j\), through \(m+1\) there are exactly the minimal
left representatives
\(1,s_j,s_js_q\), and \(s_js_l\) if \(l\ne i\).
The last two terms have positive sign in the numerator and
therefore negative sign in the solved displacement relative
to the first terminal term. The outgoing one contributes
\(x_qh_{m-1}(1,x_q)\) and shifts \(m\) to \(m+1\) on the
retained component. The incoming one contributes
\(x_l h_{m+1}(1,x_q)\) with retained shift
\((m+1)\omega_l-\alpha_l\). At \(l\ne i\) the raised
predecessor has the same path coefficient as in the first
term after multiplication by \(x_l\), including the shift by
one at \(i\) if it is that predecessor. At \(l=i\) there is
no incoming correction and the two denominator strings give
\(L\to1+\zeta,\ 2g_2\to1+\zeta^2\).
The limiting equation (4) of the terminal proof fails for
orders at least five by the stated chord estimate and for order
three by \(3a>m-1,\ m\ge5\) when \(\zeta^m\ne1\). If
\(\zeta^m=1\) the numerator at \(m+1\) has a nonzero limit
while the one at \(m\) vanishes, with a blue singleton already
removed. Order four would require \(a_j=4(m+2)\), but the
only orientations are \((i,j)=(4,3),(5,6)\). The corresponding
inverse Cartan bounds \(24+6(m-1),15+4(m-1)\) are strictly
larger.

The [independent checker](tools/check_e7_all_scalars_review.py)
uses all 362 pointed diagrams. It finds 60 retained positions,
34 adjacent steps and 24 shared steps, of which 12 can have
a corrected parent. It tests all 60 lists of retained
representatives and checks the height inequalities directly.
For the adjacent and shared cases it also computes raw integer
alternants on \(R\cup\{p,j,q\}\) by monotone orbit enumeration.
Write \(D_{ab}\) for the coefficient at exterior powers \(a,b\)
in \(p,j\), and \(\tau=-1\) for ordinary use, \(+1\) for
corrected use. With \(H_h=h_h(1,x_q)\) the checked identities
are
\[
 \begin{aligned}
 D_{s0}&=\tau P D_{00},\\
 D_{sm}&=\tau(PD_{0m}+T_mH_mD_{00}),\\
 D_{s,m+1}&=\tau\left(PD_{0,m+1}-
             (T_{m+1}x_qH_{m-1}+E H_{m+1})D_{00}\right).
 \end{aligned}
\]
Here \(E\) omits the prior common factor. This verifies the
signs before suffix division, independently computing the
angular characters by Demazure operators. The 84 distinct
controls use \(n_p=2,3\), \(m=3,5\) and corrections at
\(n_p=3\). These finite labels stress the formulas. The uniform
argument uses the representative bound, not extrapolation.

~~~sh
python -B tools/check_e7_all_scalars_review.py
~~~
