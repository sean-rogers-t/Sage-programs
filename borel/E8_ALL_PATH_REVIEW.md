# E8 audit of path motion, scalar ties and the terminal two-letter block

This checks the [E8 path proof](E8_ALL_PATH.md) against the
[E7 path](E7_ALL_PATH.md), [scalar](E7_ALL_SCALARS.md) and
[terminal](E7_ALL_TAILS.md) arguments. It uses the same root and
lowering-coordinate conventions. The shift at a node \(j\) is
\(n_j=d_j+1\). The starting letter \(x_i\) is near a nonreal
\(\zeta\) with \(\zeta^{n_i}=1\). The message of the audit is
that two E7 diagram shortcuts fail, but the coefficient comparisons
survive. The results here are deductions from the Weyl character
formula and the stated pencil inputs. They do not replace the
[preparation and shear argument](E7_ALL_PENCILS.md) or the
[larger angular calculations](E8_ALL_ANGLES.md).

## 1. A uniform test on the shifted words

Let \(E=S-\{i\}\) and let the retained Levi have the complementary
nodes. For a Weyl element \(w\) write
\[
        \Gamma_{ab}(w)=(\omega_a,(1-w)\omega_b).
\]
Here simple roots have squared length two. Every column is a
nonnegative integral deficit of a fundamental weight. Its nonempty
support is connected and contains the column index, by lowering
from that one active start. Since \(\Gamma(w)^t=\Gamma(w^{-1})\)
the same holds for rows. In particular a nonempty row \(a\)
has \(\Gamma_{aa}\ge1\). At the shifted highest weight the deficit
at \(a\) is \(e_a=\sum_b\Gamma_{ab} n_b\).

Consider minimal left representatives for the retained Levi and
the simultaneous budgets \(e_a\le n_a+1\) for all \(a\in E\).
For a used row the excess \(e_a-n_a\) is nondecreasing in all
the shifts. It suffices to enumerate at \(n_i=3\), \(n_a=2\)
on \(E\), and the inactive shifts one. The [independent
checker](tools/check_e8_all_path_review.py) walks the orbit of
\(\sum_{a\in E}\omega_a\), retaining inverse images of every
fundamental weight in Dynkin coordinates. At \(w\) a right extension
by \(s_j\) is allowed exactly when
\[
              \sum_{a\in E}(w^{-1}\omega_a,\alpha_j)>0.
\]
Indeed \(w\alpha_j\) must be positive and meet the exterior rows.
These are precisely the length-increasing extensions preserving
minimality. The inverse roots of a reduced prefix are a subset of
those of the whole word, so no representative is lost by building
from the identity. The deficit increases by \(n_j w\alpha_j\).
Truncation is exact and the strictly dominant shifted weight
identifies each representative.

On each of the 903 rooted mixed diagrams the signed matrices
agree exactly with the following rule.

* Choose an independent set of exterior positions, each used once.
* Initially in time, act by an independent set of inactive neighbors
  of the chosen positions, using at most one such neighbor per
  chosen position. Then act by the chosen exterior reflections.

There are 20466 signed matrices counted with their rootings. In
this description a used exterior exponent is its own shift plus
the number of chosen inactive neighbors. The inactive correction
has exponent one at its own letter. These statements hold for
all larger shifts. The minimal budgets alone amount to deleting
the corrections. There is no internal reflection at \(i\) in
either rectangle. This last restriction matters because the
grouped alternant at a singleton center has the exact form
\(D(x,y)-x^{n_i}D(x^{-1},y')\) with \(y'_b=x y_b\) for neighbors
of \(i\). The first argument of \(D\) cannot simply be omitted
for general exponents.

For a retained nonsingleton \(B\), the coefficient of the full
path to an inactive \(l\in B\) in its normalized character at
the edge is \(xS_{n_i-2}(x)=-1\) at \(x=\zeta\), using the
complete function on that chain. The derivative of the edge
string is \(n_i/(\zeta-1)\) in log coordinates. Hence the first
coefficient of the implicit displacement there is
\((\zeta-1)/n_i\). Raising the label at \(l\) eliminates a
term linear in its letter from the shifted numerator. Evaluating
the raised character on the old zero leaves coefficient one
at the path monomial, giving the same ratio. Raising at \(i\)
by \(t\) instead gives constant \((\zeta^t-1)/n_i\).
When it vanishes, comparing the two displacements with shifts
\(n_i\) and \(n_i+t\) and accounting for the derivative ratio
gives \(t(\zeta-1)/n_i^2\) on each first inactive neighbor.
This recovers the needed retained coefficients without assuming
that the new label is generic.

## 2. The tie through a free blue position

The 903 rootings include 261 free centers. A vertex is free if its
neighbors are active. It is blue if its shift is a multiple of the
order of \(\zeta\). A connected component of free vertices can touch
the nonfree boundary at more than one vertex. The checker obtains
the component \(56\) on \(4567,14567,124567\), and \(245\) on
\(234568\). Thus a choice of preferred minimizer does not justify
assuming every tied second vertex free.

Choose the free blue root \(i\) adjacent to an immediate frontier
minimizer. Let its minimum effective cost be \(h\), counting a
nonfree blue frontier at \(n_b+1\) and a red one at \(n_b\).
Let \(v\) be a free blue neighbor, and \(v,u,\ldots,j\) an
exterior active path. In the paired numerator a term surviving
at \(\zeta\) has \(w^{-1}\alpha_i\) positive with some red
position \(k\), counting inactive positions as red. Otherwise
the paired terms cancel. Since \(k\ne i\),
\[
 0<(\omega_k,w^{-1}\alpha_i)
      =\sum_{l\sim i}\Gamma_{lk}-2\Gamma_{ik}.
\]
The connected column at \(k\) reaches a neighbor of \(i\).
For every \(a\) between \(i\) and \(k\), excluding \(i\),
the connected row at \(a\) then contains the entire path from
\(a\) to \(k\). This gives
\[
                 e_a\ge \sum_{t\in[a,k]} n_t .
\]
The same witness bound applies to the implicit displacement,
which is the paired numerator at \(\zeta\) times a unit in the
local ring. Dependence on \(j\) also requires the minimal powers
along its active path by disconnection on setting a separating
mass to zero.

On the arm through \(v\), the witness alone requires at least
\(h\) extra at \(v\). A vertex farther than the second step raises
a second exterior exponent, since every neighbor of \(v\) is
active. At the minimum total cost the witness on this arm must be
the second vertex \(u\) on the path, red with \(n_u=h\).
The first action of \(u\) in time precedes that of \(v\),
since \(e_u=h\) is minimal. The first use of \(v\) then spends
its full budget \(n_v+h\). An internal \(s_i\) before \(v\)
would exceed it and one afterwards could commute to a left
Levi descent. In particular, even for large \(h\) this case does
not require extrapolating the small rectangles in §1.

The single entry represented by the pair \(u,v\) in time order
has positive sign. The only contribution to any outgoing
inactive component of \(u\) is its **ordinary** shift \(h\),
because \(v\) has no inactive neighbor. A later active vertex
at its minimum can coexist across an inactive component and
contributes the ordinary summed highest weight there. It cannot
coexist if adjacent. This remains true if \(u\) has two outgoing
components, because a path continues into only one of them.

One can now use the signed suffix recursion. For a successive
active pair set \(r=0\) in the adjacent case and otherwise set
\(r\) equal to the highest constituent divided by the product
on their common component. For a suffix whose next entry has
absolute weight \(Y\), the ratio of the sums with the previous
entry present and absent, leaving out its weight, is
\[
                 \frac{1-rY R}{1-Y R}=1+(1-r)Y R .
\]
Here \(R\) is the next suffix ratio and \(Y^2=0\) at the powers
in use. The exceptional positive pair has consumed the full
two-row budget, so it contributes just the reversed first sign
and the ordinary suffix factors. Thus its term in the formula
of [E8 §2](E8_ALL_PATH.md) is
\(-(\zeta^h-1)y_v^h U_j/n_i\), with the full ordinary angular
brackets in \(U_j\).

A witness on another arm at the minimum must be an immediate
activation. Through its exponent \(h\) and the minimal path
exponents of the chosen arm, §1 excludes an internal \(s_i\).
The logarithmic difference of the two halves separates over the
arms. The path multiplier \(x^{n_v}-1\) has variation \(n_v X_h\),
giving \(n_v X_h U_j/n_i\). This other-arm coefficient has
the minimal \(v\)-power and cannot cancel the same-arm coefficient.
The new coordinates at each equal-cost arrival remain disjoint.

## 3. The terminal coefficient with two letters

A terminal block with one private A1 has two final letters \(u,v\)
in the notation of [the terminal argument](E7_ALL_TAILS.md).
In this section \(v\) denotes the second letter. There are
130 immediate, 116 later adjacent and 80 later shared positions.
A blue immediate attachment at a free center transfers along the
A2 edge to a nonfree center by omitting the private leaf last.
In the cases still to check the power of the final mass is
\(m=n_j\). Even \(m\) gives the pole immediately. At odd
\(m\ge3\) write
\[
        h_m=\sum_{\ell=0}^{m}u^{m-\ell}v^\ell,\qquad
        \partial_-=u\partial_u-v\partial_v.
\]
With earlier factors included, the leading displacement is \(C h_m\)
and the part of final degree \(m+1\) at the next cost is
\(-C'uvh_{m-1}-E h_{m+1}\).

The alternating sums \(A_r(k)=\sum_{\ell=0}^{k}(-1)^\ell
(k-2\ell)^r\) vanish for mismatched parity. For matched parity
the recurrence \(A_r(k+2)+A_r(k)=2(k+2)^r\) gives
\(A_1(k)=k+1,\ A_2(k)=k(k+2),\
A_3(k)=(k+1)((k+1)^2-3)\).
Thus \(\partial_-^2 h_m/(u+v)\) at \((1,-1)\) equals
\(A_3(m)/2\), and the next two terms contribute
\(C'(m^2-1)-E(m+1)(m+3)\) to the second derivative.
The changed height perpendicular is
\((a+\epsilon L,-a+\epsilon L)\) there to first order, with
\(a=a_j/2\). It adds \(2aLCm(m+1)\) to the numerator after
restoring the leading \(a^2\) factor on the previous derivatives.
The denominator correction is \(8a^2 g_2+4a L^2\). Subtracting
the leading continued root times this correction gives
\[
 C'-\frac{m+3}{m-1}E
   = CL\left( \frac{4g_2}{L^2}\frac{(m+1)^2-3}{m-1}
                               + \frac{2(m+2)}a\right).           \tag{1}
\]
The extraction of final degree \(m+1\) uses the shear estimates
of the pencil proof. A contraction through an earlier block at the
relevant order has two entries of final degree at least \(m\)
and an inverse coefficient independent of the final letters.
Hence it cannot affect that degree. Multipliers of the leading
equation vanish at the pole test. In particular (1) is linear
in \(C,C',E\) with multipliers independent of **earlier masses**.

### The selected earlier coefficient

Here are all configurations in which a later terminal A1 can
be reached through a free blue neighbor with another arm available
for a minimizing activation. The last column gives the exterior
active path in order, including the terminal.

| Support | Center | Path |
|---|---:|---|
| \(4567,14567,124567\) | 5 | \(6,7\) |
| \(35678,235678\) | 7 | \(6,5,3\) |
| \(123457\) | 3 | \(4,5,7\) |
| \(234568\) | 5 | \(4,3\) |

Use (1) before division by \(C\). Choose a single immediate
minimizer on the other arm. In all three coefficients take
its effective mass exponent \(h\), the ordinary minimal powers
at all preceding positions on the path and zero at other
earlier masses. The common scalar from the moving zero is
nonzero by §2. The same-arm term exceeds the prescribed power
of the first vertex. Even one order later it cannot contribute
at those powers, since the extra unit has been assigned to the
terminal row. The minimum-arm term and this extra terminal
power are within the simultaneous rectangle of §1. There is
no central reflection, so the logarithmic difference separates.
The first multiplier on the free blue arm must be displaced.
Only the selected immediate activation can do so. There is
no budget to repeat that activation or a required path entry.
Thus its multiplier is common to all three coefficients and
the ordinary terminal calculation applies.

### Successive shared components

A further shortcut in [the E7 terminal audit](E7_ALL_SCALARS_REVIEW.md)
needs a change. Two **successive** shared steps occur in the
following cases.

| Support | Center | Path |
|---|---:|---|
| \(1357,12357\) | 1 | \(3,5,7\) |
| \(3578,23578\) | 8 | \(7,5,3\) |

The middle active position has its minimum exponent. Its incoming
and outgoing components are disjoint. The two interaction ratios
in the suffix recursion of §2 multiply, including when the first
step is corrected. Indeed a correction on the first component
can make the middle row unavailable in that pair precisely when
it touches that row. It has no effect on the coefficients on
the second component. The same applies to a correction on the
other side. If either makes a simultaneous selection impossible
its interaction ratio is zero. Otherwise the summed highest weights
on the two sides are independent. In particular the earlier
bracket is a common nonzero factor for \(C,C',E\). The middle
letter need not be adjacent to the preceding active node.

For clarity, in the remaining local pair let \(p\) be the predecessor
of \(j\), and let \(D\) be their shared component, if present.
With the extra terminal unit the possible preceding inactive
reflections at the terminal are the private leaf or the incoming
neighbor. The former gives \(x_q h_{m-1}(1,x_q)\) on the
private leaf with lowering letter \(x_q=v/u\), together with
the incoming label raised to \(m+1\). The latter gives
\(h_{m+1}(1,x_q)\) with a corrected incoming character. In
normalized coordinates each correction at \(l\in D\) subtracts
\(\alpha_l\) from the relevant raised weight and multiplies
by \(x_l\). If corrections at the two active nodes coincide,
the simultaneous contribution uses just one reflection and
adds the Cartan term with one such subtraction. Different
corrections give the product minus its Cartan term if compatible,
and just the product if incompatible. These alternatives follow
from §1. Hence after canceling earlier common factors \(E/C\)
is nonnegative at positive angular coordinates.

At the corner the shared bracket has leading term the product
of lowering letters from one attachment to the other, coefficient
one. On a path of length \(l\) in vertices the product has \(l+1\)
squarefree splits and the highest constituent has \(l\), by
partitioning into intervals each meeting an end. When the first
attachment is corrected, the nearest nonzero label advances
one step and its missing letter is restored by the correction.
At coincident attachments the subtraction is absent. The leading
term is unchanged when raising \(m\) to \(m+1\). Thus
\(C'/C,L,2g_2\to1\), using absence of any positive root with
terminal coefficient two and private-leaf coefficient zero.
The latter would pair to \(-2\) with the leaf. For an adjacent
step one has \(C'=C,E=0,L=2g_2=1\) directly. In both cases (1)
is impossible since the normalized right-hand limit exceeds one.

For an immediate step the only new diagram data are the bounds
at order four. The retained character shifts for the ordinary,
outgoing and incoming terms are \(m\omega_l\), \((m+1)\omega_l\)
and \((m+1)\omega_l-\alpha_l\) respectively at the retained
attachment \(l\), with the last available only when \(l\ne i\).
These are exactly the representatives of §1 for a sole exterior
row through \(m+1\). Thus the [retained comparison](E7_ALL_TAILS.md),
§4, applies. At order four it would require \(a_j=4(m+2)\),
while the two possible \((i,j)=(6,7),(4,3)\) give lower
bounds \(24+6(m-1)\) and \(60+14(m-1)\), respectively.

## 4. Final scalars

The only possible scalar terminals are original leaves \(1,2,8\).
Their physical neighbors are distinct. At two final scalars the
trace numerator on the pole line forces equal shifted exponents
\(m\), followed by the ratio
\[
              \frac{C_j/L_j^m}{C_k/L_k^m}
                 =(-1)^{m+1}(a_k/a_j)^{2m-2}.
\]
If a stem passes through a free blue first vertex, no other arm
contains that vertex in its leading coefficient, including in
\(X_h\). For comparisons within the arm take the coefficient
of the same fixed minimizing activation as in §3. This removes
the extra same-arm term. Different lists of earlier active powers
now separate, and for equal lists the final shared-path products
separate by the distinct physical neighbors. In the exceptional
direct versus coincident corrected comparison the residual ratio
\(\chi_{m\nu}/\chi_\nu^m\) is nonconstant, by comparing the first
simple coefficients \(1\) and \(m\). With three scalars any
exponent beyond two gives an unbounded term on the pole divisor.
At exponent two the equal-stem contributions are positive multiples
of the same coefficient and the same separation works. A free blue
immediate scalar is then impossible.

For empty retained stems at distinct attachments, the leading
path argument and the one-variable A2 test of
[the scalar calculation](E7_ALL_SCALARS.md), §3, depend only
on the retained edge. For an immediate free blue scalar the only
remaining direct configurations are the pair \(1,2\) in either
order. The checker verifies twice either end row of the inverse
Cartan matrix strictly exceeds the other componentwise. Thus
\(2a_k>a_j\), exactly the bound used in §4 of that calculation
after clearing the coprime numerator of \(a_k/a_j\). The scalar
exclusion transfers without a new exceptional ratio.

## 5. Controls in the original lowering variables

Run the [checker](tools/check_e8_all_path_review.py) from borel.

~~~sh
python -B tools/check_e8_all_path_review.py
~~~

In addition to the all-label representative calculation of §1,
the checker makes 1929 integer tests without grouping the numerator
by parabolic cosets. It walks directly through the orbit of the
strictly dominant shifted weight by increasing simple deficits.
Exterior powers are truncated to the specified rectangle. Retain
the angular variables formally. Reduce the central exponent modulo
\(n_i\) **after** taking the log derivative. For shifted numerator
\(N\) and predicted displacement \(X\) the checked equation is
\[
               n_i N(\zeta)+(n_i X)\partial_{\log x}N(\zeta)=0
                        \pmod{\zeta^{n_i}-1}.
\]
The checker verifies that no product of two proposed displacement
terms survives the rectangle. The predicted characters are computed
separately by signed Demazure strings. In the exterior-suffix controls
at a retained nonsingleton, a dummy free scalar at the attachment
provides the common first coefficient. These controls test the
exterior calculation only. The actual retained ratio is the one
proved in §1.

| Test | Count |
|---|---:|
| Same-arm red witness | 576 |
| Different-arm red minimizer | 576 |
| Different-arm corrected minimizer | 99 |
| Terminal extra unit after a free blue step, red or corrected minimizer | \(28+8\) |
| Nonimmediate terminal suffix, ordinary or corrected first step | \(196+50\) |
| Shared first pair, ordinary and corrected | \(198+198\) |

The tied controls use \(n_i=3,4,6,\ n_v=2n_i\) and \(h=2,n_i+1\).
The terminal extra unit uses \((n_i,h)=(3,5),(4,3),(4,5),(6,7)\),
with terminal shift \(h\). Other suffixes use center shift three,
ordinary initial shift two or corrected initial shift three,
terminal shift three. The shared-pair tests use second shift two.
These controls exercise signs, powers and coincidence of correcting
letters. The uniform conclusions use the row inequalities and
coefficient proofs, without extrapolation from these shifts.
