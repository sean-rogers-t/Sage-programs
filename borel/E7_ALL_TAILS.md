# One final active position in E7

Use the notation and hypotheses of [the path proof](E7_ALL_PATH.md)
and [the pencil proof](E7_ALL_PENCILS.md). We prove there is no
selection at a single final position \(j\). This finishes the
longer-string exclusion together with [the scalar argument](E7_ALL_SCALARS.md).
The conclusion is over \(\mathbb C\) with no restriction on
the positive ordinary labels of a mixed support.

## 1. Reduction to one attached A1

The final mass coordinate is removed by the height equation.
If no outgoing angle remains there is no root. Otherwise the
limiting pencil is, up to nonzero earlier factors,
\[
                            Z D^2 P-D^2 Q
\]
in the remaining angular directions. Here \(P\) is the outgoing
attachment character and \(Q\) its multiple of shifted degree
\(n_j\), or its corrected sum in (4) of the path proof. Earlier
coefficients in the displacement, even if they use an already
eliminated angular component, are independent of these last
angles. The [diagram checker](tools/check_e7_all_path.py) gives
exactly the possibilities below. Write \(T_d\) for a defining
character on \(d\) letters, allowing duality independently
on each chain. The second column bounds the functions of
the remaining angles that preparation may invert. Factors
depending just on earlier arguments are units.

| Outgoing character | Possible inverted factors | Proof excluding a polynomial selection |
|---|---|---|
| \(T_3\) | none | [angular proof](E7_ALL_ANGLES.md) |
| \(T_2 T_3,\ T_2 T_4\) | \(T_2\) | [angular proof](E7_ALL_ANGLES.md) |
| \(\wedge^2\mathbb C^5\) | none | [angular proof](E7_ALL_ANGLES.md) |
| \(T_3T_4,\ \wedge^2\mathbb C^6\) | defining sums of the tensor only | [outer proof](E7_ALL_OUTER.md) |
| D5 half-spin | none | [spin proof](E7_ALL_BRANCH_SPIN.md) |
| \(T_2\) | none | §§2–4 below |

These tests cover also the case in which a terminal position
occurs behind other active nodes, using the ordinary highest
weight multiple there. Only a direct free-center attachment
can give the corrected character. If that attachment consists
of just one private leaf and \(j\) is blue, use
[the A2 propagation](E7_ALL_PATH.md), §1, to start at \(j\)
instead, which is not free. Thus first prove the nonfree
cases, then assume that an immediate final \(T_2\) at a free
center has red mass. This is the only use of transfer in this
reduction.

## 2. The next coefficient at \(T_2\)

Set \(m=n_j\) and write \(u,v\) for directions of the two
letters of this position. Concretely, for the centered mass
\(Y_j\) and determinant-one angular letters \(z,z^{-1}\), use
\(u=Y_jz,\ v=Y_j/z\). A monomial in earlier angles may rescale
both letters. They may be regarded as independent on the
root lattice after fixing those angles, since the ordinary
mass letter and the missing leaf give \(u,v/u\) up to earlier
units. The height per letter is \(a=a_j/2>0\). Let \(L\)
be the first-layer multiplier, including the incoming character.
Write \(h_m(u,v)=\sum_{l=0}^m u^{m-l}v^l\) and
\(\partial_-=u\partial_u-v\partial_v\). At the last cost
\(s\) the root must have first coefficient
\[
             R_0=C\,\partial_-^2 h_m(u,v)/(L(u+v))
\]
where \(C h_m\) is the relevant displacement term multiplied
by \(B_*\). For even \(m\) the numerator at \(1,-1\) is
\(C m(m+2)\ne0\), a forbidden pole. For odd \(m\ge3\)
the numerator is divisible by \(u+v\). At order \(s+1\)
keep only degree \(m+1\) in these two letters in that
displacement. It has the form
\[
                   -C' uv h_{m-1}-E h_{m+1}.                   \tag{1}
\]
Here and below one can extract a common earlier mass monomial
from \(C,C',E\). The coefficient \(C'\) comes from the outgoing
leaf and \(E\) from an incoming inactive reflection. They
include \(B_*\). We justify their values in §§3–4.

Let \(g_2\) be the pure \(u^2\) coefficient, equal to the pure
\(v^2\) coefficient, of \(\log\mathcal B\) at \(w=0\) and
zero earlier exterior masses, in the notation of the pencil
proof. Regularity of the next coefficient requires
\[
 \frac{C'}{CL}-\frac{(m+1)(m+3)E}{(m^2-1)CL}
    = \frac{4g_2}{L^2}\frac{(m+1)^2-3}{m-1}
                                   +\frac{2(m+2)}{a}.          \tag{2}
\]
We recall the calculation to specify its applicability.
The adjusted perpendicular in the final two log coordinates
is \((a-\epsilon L v,-a+\epsilon L u)\) through first order,
up to scalar. This uses \(\gamma v_{\rm height}-g\) of
[the pencil proof](E7_ALL_PENCILS.md), §2, since \(s\ge3\).
At \(u=1,v=-1\) the continued \(R_0\) and the required
numerator and denominator corrections are
\[
 \begin{split}
 R_0&=C(m+1)((m+1)^2-3)/(2L),\\
 N_1&=2aLCm(m+1)+a^2C'(m^2-1)-a^2 E(m+1)(m+3),\\
 D_1&=8a^2g_2+4a L^2 .
 \end{split}
\]
These follow from alternating power sums of orders one to
three on a string, or by differentiating the finite geometric
series. In particular the mixed \(uv\) log term is killed by
\(\partial_-\). The condition \(N_1=R_0D_1\) is (2).

For the order check, work on the kernel of the actual mixed
column and use the unit pivot of the pencil proof. The edge
pivot contributes order at least \(2s\) on final directions.
The \(w^2\) remainder there has order at least \(2s-1>s+1\).
Earlier tangential directions have a bounded inverse and
mixed entries of order at least \(s\). For earlier arriving
directions the inverse has order at worst \(1-s\), and at
that order its coefficient is independent of the final
letters. At order \(s\) each mixed entry with the final
perpendicular has final degree at least \(m\), since the
displacement needs \(m\) powers and the continued \(R_0\)
of degree \(m-1\) multiplies a term with a final letter.
This remains true when a previous angular direction is also
incident to the final position. The contraction with the
earlier inverse can therefore contribute only degrees at
least \(2m>m+1\) at order \(s+1\). Terms multiplying the
whole leading equation by units cancel, and terms involving
earlier masses in the second log layer have final degree
at most one. These checks justify taking just the indicated
degree before division by \(u+v\), including a gap of one.
Compare the [independent degree check](E6_ALL_FREE_REVIEW.md)
and the [retained pivot](E6_ALL_TOUCH.md), §3.

## 3. A final position behind an earlier active position

If the parent is adjacent and active, then
\[
                         C'=C,\quad E=0,\quad L=1,\quad 2g_2=1
\]
in the coefficient comparison. The first two identities use
the two-row correction of the shifted numerator. At terminal
degree \(m+1\) one extra deficit can only come from a preceding
inactive neighbor. Its outgoing leaf contributes
\(-s_{m,1}(u,v)=-uvh_{m-1}(u,v)\), with \(m\) increased
to \(m+1\) elsewhere in the path coefficient. There is no
other neighbor of cost one. This is also immediate by retaining
the last two angular letters in the path proof, §4.
At degrees one and two the normalized Weyl denominator gives
the other two identities as \(m\ge3\).

For an incoming shared inactive component let \(r\) be the
attachment of the preceding active node \(p\) and \(b\) the
attachment of \(j\) on that component. Work with normalized
angular characters, absorbing their highest monomials into
the masses. This does not affect (2), which is homogeneous
under a common rescaling of \(u,v\). We claim that in a
limit of positive angular lowering letters tending to zero
\[
          L\longrightarrow1,\qquad 2g_2\longrightarrow1,
          \qquad C'/C\longrightarrow1,\qquad E/C\ge0 .        \tag{3}
\]
In the inequality we mean along the positive approach, after
canceling earlier common factors. No upper bound on this
last ratio is needed.

The coefficient \(C\) contains the shared bracket of
[the path proof](E7_ALL_PATH.md), (2) or its corrected form.
The same expression with \(m\) replaced by \(m+1\) gives
\(C'\), since the extra outgoing reflection shifts the
label and does not touch the previous position. After stripping
the angular highest monomials both expressions have leading
term the product of letters on the path from \(r\) to \(b\),
with coefficient one by [the scalar argument](E7_ALL_SCALARS.md),
§2. All other terms contain that path and at least one further
letter. For a corrected parent, include the extra factor
\(x_r\) in the summand corrected at \(r\). Summands corrected
on another component have an additional letter there. This
proves the ratio limit including a coincidence \(r=b\).
The linear \(L\) is the normalized incoming character.
The pure squares at these degrees come from the ordinary
denominator, since a shifted active use needs degree at least
three. A root using \(j\) twice with zero deficit on the
leaf would have pairing \(-2\) there, impossible for a positive
root in this simply laced system. Hence \(2g_2\) is the same
normalized incoming sum on the squared letters.

For \(E\) the incoming reflection at \(b\) gives the weight
\((m+1)\nu_{jD}-\alpha_b\) on the shared component \(D\),
and the complete function of degree \(m+1\) on the remaining
leaf. The sign is negative as in (1). For an ordinary parent
the bracket is the product of angular characters minus
the Cartan summand when both reflections can occur, or just
the product if \(r=b\). Both are nonnegative on positive
points. For a corrected parent use the rule of §4 of the
path proof with the two allowed extra units, one per position.
If the correcting reflections are different they either
occur simultaneously, subtracting the Cartan summand, or are
incompatible, leaving the product. If both corrections use
the same inactive node, the simultaneous term uses the node
just once. Its sign reverses relative to subtraction, giving
a sum of characters. This verifies \(E/C\ge0\). The rule is
exhaustive by the row budgets of that proof and because
\(2m>m+1\). In particular an uncorrected first blue term at
its minimum needs two further degrees of displacement, so
cannot replace its one corrected unit.

The [rooted diagram check](tools/check_e7_all_path.py) also
shows that a last position of this shape cannot start down a
free blue arm in (5) of the path proof. Indeed the free center
would need both the initial free neighbor on this path and a
different neighbor attaining the minimum \(h\). No E7 mixed
support supplies that configuration leading to a nonimmediate
terminal position with exactly one private leaf. Thus no
comparison of correction terms from tied blue paths is needed
at this order.

The left side of (2) now has upper limit at most one, and
the right side has limit greater than one. Thus (2) fails.

## 4. A direct attachment to the retained component

Use \(l\in B\) for the point of attachment. Suppress \(B_*\)
in the common ratios. The same shifted-label calculation gives
\[
       C=C_l(m),\qquad C'=C_l(m+1),\qquad
       E=\begin{cases}
         0& l=i,\\
         z_l f_{B,+(m+1)\omega_l-\alpha_l}/B_* & l\ne i ,
       \end{cases}
\]
where \(z_l\) is its lowering letter and all characters are
evaluated on the retained zero. These are the coefficients
of [the retained A1 calculation](E6_ALL_TOUCH.md), §3. If
\(l\ne i\), divide by \(C\) and let the retained lowering
letters tend to zero on a common scale. Equations (1) of
the path proof give \(C'/C\to1\), and \(E/C\to1\) since
the nearest changed label in the new character is at the
predecessor of \(l\), with \(z_l\) restoring its path.
In case this predecessor is \(i\), its increase by one gives
\((\zeta-1)/n_i\) as required. Also \(L\to1,\ 2g_2\to1\).
This again contradicts (2).

For \(l=i\) use a conjugate \(\zeta=\exp(2\pi\mathrm i/o)\).
Here \(L\to1+\zeta,\ 2g_2\to1+\zeta^2\), by the two
denominator strings. If \(\zeta^m=1\) the left side diverges
by (1) of the path proof, with the singleton case already
removed by transfer. Otherwise the limiting equality would be
\[
 \frac{\zeta^{m+1}-1}{(\zeta^m-1)(1+\zeta)}
   =\frac{2\cos(2\pi/o)}{1+\cos(2\pi/o)}
       \frac{(m+1)^2-3}{m-1}+\frac{2(m+2)}a .                  \tag{4}
\]
For \(o\ge5\) the left modulus is at most \(2/|1+\zeta|\)
by the shortest chord. The first factor on the right exceeds
\(4/9\) and the next one is at least \(13/2\).
At order three the left side is zero or one whereas the right
side is negative, since \(3a>m-1\) by the Cartan equation
and \(m\ge5\) here.

At order four positivity on the right forces \(m\equiv1\bmod4\)
and \(a=2(m+2)\). There is an immediate E7 obstruction not
requiring further terms. The attaching node \(j\) has degree
two, one neighbor a leaf, one \(i\). Hence \((i,j)=(5,6)\)
or \((4,3)\). As \(d_i\ge3\), the inverse Cartan rows give
respectively
\[
 a_6\ge 5\cdot3+4(m-1),\qquad
 a_3\ge 8\cdot3+6(m-1).
\]
Both exceed the required \(a_j=2a=4(m+2)\). This rules out
the entire fourth-root resonance. Thus no polynomial selection
is possible at a single final position.
