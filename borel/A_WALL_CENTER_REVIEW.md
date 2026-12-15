# Audit of the real edge tests for arbitrary intervals

I checked [mixed neighbors at an even center](A_WALL_MIXED_CENTER.md)
and [odd centers](A_WALL_ODD.md), including the extension to an
interval of odd labels with no known zero degree. I obtain their
conclusions. These are project deductions for \(N\ge5\) and
one active interval of length at least two with a nonempty
inactive tail. The input from [the nonreal test](A_WALL_COMPLEX.md)
is the distinguished simple factor and the residual orbit hull
with edge restrictions \((1+x_i)^{\ell_i}\). This review
concerns the remaining local determinant argument, independently
of the packet and sign deductions.

## 1. Even center with a label-one neighbor

For clarity the letter of the even center has label \(2a\);
\(H=a(a+1)\). An adjacent group at label one is called low
as in the source. The other neighbors are high. I use (1)
and (2) of [the even test](A_WALL_EVEN_DETERMINANT.md)
for the bordered and deleted matrices.

### Deriving the altered block

Restrict to the center letter and \(t\) letters of one low
group. The ordinary shape, after orientation and a common
shift, is \((2a+1,1,0^t)\) in \(1,x,xy_1,\ldots,xy_t\).
The shifted exponents are
\[
                 2a+t+2,\quad t+1,\quad t-1,t-2,\ldots,0.
\]
In the numerator expansion the first exchange replaces
\(t+1\) by \(t-1\) at the first two letters. It has negative
sign. The front minors have ratio
\(x^{-2}(1-x^{2a+3})/(1-x^{2a+1})\), while the rear
minors have ratio \(x^2 h_2(y)\). There is no competing
term of cost two. Thus in the logarithm the change at
\(-1\) is \(-h_2(y)\), giving diagonal zero and
off-diagonal \(-1\) on this group. There is no change
to the slopes or other groups.
Indeed the ordinary simple deficit at the neighbor is the
sum of its letter degrees. Every shifted reflection there
costs at least two at that position. The same argument
excludes all high corrections through degree two.
The determinant leading \(h\)-coefficient depends only
on the slopes and the heights, so the order and deletion
proofs in the [earlier review](A_WALL_REAL_REVIEW.md) §1
are unchanged.

### Sibling and low group together

The centered residual face retaining the center letter
and a sibling is the degree-\(\ell_i\) symmetric simplex
in \(1,x,y\) up to orientation. The full-order vanishing
at \((1,-1,0)\) forces invariance under translation along
that vector by homogeneity. Permutations then give
\((1+x+y)^{\ell_i}\). Thus if \(\ell_i>0\), on the
sibling axis the monic factor must have only slope \(-1\).

Delete a low letter. The distinguished sibling slope in
the deleted pencil is \(-4/a+1/(a+1)\ne-1\), as equality
requires \(a^2-2a-4=0\). If this is a pure sibling pencil,
it is irreducible, including size one. In general a pure
group with diagonal \(t\), off-diagonal \(q\), slope
\(\kappa\) has the shifted matrix
\[
      wI+(cI+e\mathbf1\mathbf1^t)\operatorname{diag}(p),
      \quad c=2(t-q)/\kappa,\quad e=q/\kappa-\kappa/H.
\]
Multiaffinity at \(w=1\) and pair discrepancy \(-e^2\)
preclude disjoint factors. Only \(w\) could be lost,
exactly when \(c+le=0\) at size \(l\). For low letters
\(c=2,\ e=-1-1/H\) and \(2H/(H+1)\) lies strictly between
one and two. For siblings \(c,e>0\). Thus both pure
families are irreducible.

In a mixed sibling-low pencil the distinguished low slope
\(1/H\) differs from the competing \(1,-1/a\).
For a mixed pair the difference in the quadratic square test
is \(-8/(a^2(a+1))\), so one irreducible factor takes
all distinguished roots. A factor missing these roots
becomes linear upon setting a repeated-group direction
to zero, by induction from a mixed pair. It has the
deleted row's slope there. If both groups repeat, either
deletion can retain a low direction and prescribes a
different coefficient on it. If only one repeats,
deleting each repeated slot in turn determines every
coefficient. Setting the singleton to zero then excludes
the candidate by pure invertibility, unless the singleton's
own row gives the same coefficient on the repeated group
as their within-group coefficient. This requires repeated
siblings at \(a=1\). In this case at the proposed
\(h=-\sum p_i\), removing column factors gives
\(\operatorname{diag}(2,\ldots,2,-2)+\mathbf1\mathbf1^t/2\).
For \(l\) siblings its determinant is
\(-2^{l+1}(1+(l-1)/4)\ne0\).
This completes the induction. The distinguished sibling
slope is required and gives the contradiction.

### Centers with no sibling

A single high group is handled by its neighbor's zero
degree and the endpoint argument of the earlier review.
If multiple, that neighbor meets just one external letter.
For a high odd label the transverse coefficient omitting
it is a unit at \(-1\), since all retained shorter strings
and the curvature numerator are nonzero. For a high even
label the neighbor has siblings and is covered already.
A singleton needs only the bound \(\ell_i\le m-1\)
when \(m=1\) letter is listed. Two high groups use the
unchanged high-group argument. All-low lists give the
pure pencil above after any deletion.

For mixed low-high lists the two-slot determinant in
directions \(p,q\), low first, is
\[
 (h-q-p/H)(h-p+(4-1/H)q)-(1+1/H)^2pq .
\]
The discriminant test gives \(4-8/H\). At \(H=2\)
the factors are \(h-p-q,\ h-p/2+7q/2\). Both
distinguished slopes are in the second, and unselected
slots on their axes give only the competing slopes.
Thus the common-factor argument still works. I checked
the size induction separately, since the mixed two-slot
pencil itself need not be irreducible.

* With just one high slot and at least two low slots all
  off-diagonal entries of \(Q\) are \(-1\). The pure
  multiaffine proof works with \(c=2,6\) individually
  and \(e=-1-1/H\), since \(1+e\sum 1/c_j<0\).
* At one low and two high, setting the low variable
  zero gives a pure high two-slot determinant and the
  only possible extra linear factor \(h-p_1-p_2\).
  Setting a high variable zero forces \(H=2\) and
  the candidate \(h-\sum p_i\) from the two-slot test.
  At all directions one and \(h=3\) the determinant
  is \(-12\), ruling it out.
* At larger sizes a deletion leaving both kinds again
  forces any extra factor linear. With both repeated,
  two deletions give incompatible coefficients on a
  common retained high slot. With only highs repeated
  the candidate root is the low direction itself.
  At low direction zero and the remaining directions
  one, the high block is \(4I-\mathbf1\mathbf1^t/H\).
  It is nonsingular except at size \(4H\). In that
  size take the low direction one too. Both couplings
  are nonzero on the constant kernel line. The whole
  matrix is invertible.

Thus a deletion giving an irreducible determinant exists
even at the exceptional pure high sizes, by deleting one
high when there are \(4H\) highs and one low.
When \(m>1\) the proposed positive-degree divisor would
therefore have degree \(m-1\), making division of the
restricted determinant by its leading coefficient polynomial.

### Singular leading coefficient

With one negative direction on the reciprocal zero set,
the restriction of \(D=\operatorname{diag}(p_i)\) to the
height hyperplane has a single null vector
\(z=(b_i/p_i)\) and is positive definite modulo that line.
The identically vanishing determinant in \(h\) forces the
null diagonal of the constant block to vanish and, by the
next coefficient, also every null coupling. This uses real
directions in the sum of squares. Hence \(B(0,p)z\parallel b\).
For \(m\ge3\) linear functions agreeing on that reciprocal
locus agree everywhere. To see this set \(1/p_m\) by the
relation and send any other reciprocal to zero keeping the
rest positive. The remaining coordinates are bounded. This
kills the corresponding coefficient of a vanishing linear
form and then the last one. Comparing off-diagonal entries
forces a constant off-diagonal of \(-1\) when lows are
present, excluding two highs. In the other cases the
diagonals \(t_i\) give
\(2(t_i+1)b_i=(1+1/H)\sum b_j\). Two lows already make
the resulting sum of reciprocal factors too large.

For \(m=2\) the two low numerator is
\(2(b^2+c^2)-(1+1/H)(b+c)^2\). A zero would make
\(H=a(a+1)\) a rational square, impossible between
successive integer squares. For low and high the numerator
is at least \((b-3c)^2/2\), low first. Equality at zero
would contradict the Cartan bounds \(b+c<2d,\ d<2c\)
on the center coefficient \(d\). This completes the
mixed-center audit.

## 2. Local order at an odd center

Write \(m=P_i\) even and use \(b,c,v\) in the sense
of [the odd test](A_WALL_ODD.md), namely numbers of
siblings, distant letters and neighbors. Write \(x=-e^X\),
\(Z=x+1\), \(w=f\), \(B=f_X\). At the edge \(B=-m/2\).
The first sibling coefficients are one. A distant
first ratio is one, while an adjacent first ratio is
\(1+x+\sum y_{\rm sib}\). This gives the sibling term
\(2\sum y_{\rm sib}/m\) and distant term
\((2w/m)\sum y_{\rm dist}\) in the implicit edge log.
No adjacent letter can occur below degree three in it.
The only extra quadratic numerator terms can arise at
shifted label two. For a neighbor their numerator has
the factor \(1-x^{m+2}\) and for a distant group the
edge factor \(1-x^m\), both vanishing at this point.

After setting siblings and distant directions zero,
the part of \(f\) involving neighbors through total
degree three is precisely \((m/2)\Psi\) in (1) there.
For the numerator use the two largest shifted exponents
against the adjacent group's staircase. The first
exchange costs \(P\) and contributes
\(-(1-x^{m+P})h_P\) before the edge denominator.
Taking the second staircase letter instead costs one
more and contributes \(+(1-x^{m+P+1})s_{(P,1)}\).
The other outside exponent costs at least \(m+P\).
Two adjacent groups both used cost at least four.
For \(P=2\) this gives
\(-(m/2+1)Z h_2+s_{(2,1)}\) after the denominator,
and for \(P=3\) just \(-h_3\). The denominator-only
part gives the pure squares, opposite product with
minus sign and linear-direction term with \(Z^2\).
Dividing by \(m/2\) gives exactly the implicit correction
since \(B=-m/2\).

**Order correction made during the audit.** Before
pivoting the angular block is \(-B X''+wVV^t\).
In the adjusted directions of §1 the values of \(V\)
have order at least one generally and at least two at
neighbors. But the unadjusted pivot neighbor has unit
\(V\)-value. Thus the coupling to that pivot can have
order two, for example from the first distant term of
\(\log B\). The correct bounds on the Schur correction
are four generally and six in a neighbor-neighbor
entry. The source has been corrected accordingly.
These estimates exceed the needed orders \(1,2,3\).

Column division now gives the determinant order
\(b+2c+3(v-1)\). After extracting the sibling and
distant direction monomials their deletion gives (2)
there, since the neighboring Hessian's leading term
in \(Z\) is \(Z^2\operatorname{diag}(p,q)\).
Omitting one neighbor in the ordinary transverse
coefficient gives order \(r-k_i+v_i-2\) on the edge.
The same complementary-order calculation as at an even
center forces the residual order exactly \(\ell_i\),
including when \(v=1\). Its initial is monic in \(Z\),
so the factorizations survive the prescribed deletions.

## 3. Adjacent zero degree and the resonance

The simplex argument with directions \(1,x,xp_1,\ldots\)
gives \(U_i(Z,p,0)=(Z-\sum p_a)^{\ell_i}\) when the
neighbor \(j\) has degree zero. This uses the entire
neighbor tail on the parabolic face. The inactive part
of the center's own tail is deleted first. After making
directions equal within each of the two groups, contrast
spaces split off, and with two groups there is one
additional common-direction line in the height hyperplane.
I checked (4) and (5) there by the following contrast
and radial eigenvalues of log Hessians at \(s\) ones:

| Polynomial | Contrast | Radial |
| --- | ---: | ---: |
| \(h_2\) | \(s+2\) | \(2(s+1)\) |
| \(h_3\) | \((s+2)(s+3)/2\) | \(3(s+1)(s+2)/2\) |
| \(s_{(2,1)}=(h_1^3-\sum p_i^3)/3\) | \(s^2-3\) | \(3(s^2-1)\) |

At \(Z=sp,q=0\), shifted label at least four gives
\(s(s+4)\) after the direction factors are removed.
For shift three the required \(m\) is below two for
contrasts with \(s\ge2\), strictly between two and
four for the common direction. For shift two a
contrast gives \(m=2+3/s\), no even integer when
\(s\ge2\). The common direction gives
\((m-2)s(s-2)=-6\), exactly \(s=1,m=8\).

Except at this resonance a selected root would have
to come from the other block's contrasts, so that block
is multiple. At shift two or three the discriminant
is a product of two distinct linear forms and the
irreducible quadratic contributes a zero root as well
on setting \(q=0\). This violates the required pure
power at that specialization. At shift at least four
the only candidate is \((Z-sp+4q)^{\ell_i}\).
Its \(q\)-slope conflicts immediately with the simplex
face if the second neighbor has degree zero.

If that neighbor \(k\) has positive degree it has even
shift \(P_k\) and its only adjacent letter is the
singleton at \(i\). At the \(k\)-edge the initial toward
\(i\) has only zero slopes by (2) with \(v=1\). On the
two-node face put \(u=1+z\) for the \(k\)-edge variable
and \(x\) for the other direction. The face character
is \(u\) times a unit by the two even shifts.
Except for coordinate powers and units the only possible
moving factor in the leading outside coefficient comes
from the face logarithmic curvature. Indeed sibling
coefficients are units before division by that character,
and the remaining ratios are units here. In the log
of the unit the \(x\) coefficient is \(u\), and at \(u=0\)
the quadratic coefficient is \(b'=1\), corrected to
\(-2/P_k\) when \(m=2\). Thus the log Hessian determinant
times \(u^2/x\) starts with \(-(u+4b'x)\). This has
nonzero slope. All selected roots must therefore be
the exact binomial \(u\), to total multiplicity \(\ell_k\).
The three binomials in the two-node Weyl orbit divide
to that power. The residual simplex then gives linear
coefficient \(-(\ell_i-\ell_k)q_1\) toward one \(k\)
letter, hence \(-t(\ell_i-\ell_k)q\) on \(t\) equal
directions. This cannot equal \(+4\ell_i q\).

At the resonance use \(x=-1/3,\ y=2\) on \(l=1+x+xy=0\).
I independently evaluated the three-letter shape \((8,1,0)\)
by its weight moments, obtaining
\[
  f_0=2816/2187,\quad \det D^2\log f_0=-18225/10903552,
  \qquad (Dl)^t (D^2\log f_0)^{-1} Dl=778624/6561 .
\]
With fewer than two letters at \(k\) omit the sole
vanishing first layer if present. With two or more
the first ratio is \(l\) and the only possible
second-order numerator change is \(-E h_2\), since
the first exchange through \(k\) raises shift eight
to ten. The independent moment calculation gives
\(E=1183/1152\) if the shift at \(k\) is two, and
zero otherwise. Thus \(u=203/384\) or \(14/9\)
and \(v_0=-E\) in the notation of §4 there.
This gives \(2u>0\) and \(2u+t(v_0-\theta)<0\)
for every positive integer \(t\), where \(\theta\)
is the contraction above. These nonvanishings hold
at the general point of the line, so the remaining
first-layer units need only be checked generically.
The [transverse test](WALL_SIMPLE_VERTEX.md) §1 is
applicable and excludes \(l\). The point computation
avoids having to resolve a tangency near \(x=-1\).

## 4. Odd labels throughout, at least three positions

I reconstructed the first-arrival coefficients of §5
without specializing a nonreal root formula. Choose
the endpoint having siblings. Divide its sibling
letters by \(x\), and let their sum in the new frame
be \(T_0\). Label the successive active positions
on the other arm \(1,\ldots,h\), so \(h\ge2\).
All but possibly the last are single. Write
\(U_j=h_{P_j}(Y_j)\), a single power at a singleton.

Consider the normalized shifted numerator, after
cancellation of inactive Vandermondes. On setting any
position to zero, its dependence splits across that cut.
The implicit root thus loses all positions beyond the
cut. Further, any monomial using a position has total
power there at least its shifted label by the shifted
deficit. This is preserved in implicit inversion since
the scalar derivative is a unit. Consequently dependence
on position \(l\) costs at least \(\sum_{j\le l}P_j\).
At these minima an adjacent active pair cannot both
use their own neighboring exchanges. For a minimum
deficit through a cut exactly the nearest exponents
must exchange, since any later exponent increases the
cost. Two consecutive cuts at minimum would give
nonnested sets of leading exponents. Thus the
allowed minimum exchanges are disjoint adjacent
transpositions. At the last multiple slot alternating
the remaining letters replaces its ordinary monomial
by \(U_h\).

Through these minimum degrees write \(I_j=I_{j+1}-U_jI_{j+2}\),
ending in ones beyond the active list. Keep the center
unrestricted. Its numerator with no siblings is then
\[
      A_m=(1-x^m)I_2-(1-x^{m+P_1})U_1 I_3.
\]
Indeed if the first cut is inactive in the exchange
pattern, the two center letters can permute. If active,
the two exponents remaining there have gap \(m+P_1\).
A single exchange from the opposite sibling tail gives
the linear correction \(-T_0 A_{m+1}\), by the same
argument with an exponent increased by one. The formula
is used modulo degrees greater than \(P_j\) at any
position and modulo sibling degree two. For zero
sibling degree an excess of one at any nonterminal
cut is impossible, since on both sides further active
gaps cost at least two. Only the terminal staircase
allows such an excess. That exchange increases the
preceding gap, so its term cannot use the preceding
cut at its old minimum. It cannot enter the sought
coefficient in the implicit root either: fixing just
that terminal exchange leaves a shorter all-even shifted
numerator with immediate center gap \(m\), and to make
it nonzero at \(-1\) a raised preceding gap would
have to be used at greater than minimum power. Here
\(h\ge2\) is essential.

All displayed \(A_m\) terms vanish at \(x=-1\) in the
minimum quotient. Hence the first arriving term comes
from \(T_0 A_{m+1}/D_xA_m\), evaluated there. The
ratio through first order in \(U_1\) is
\[
    -\frac2m
       \left(1+\frac{P_1}{m}U_1\frac{I_3}{I_2}\right).
\]
Expanding the recurrence shows that the coefficient
of \(U_2\cdots U_l\) in \(I_3/I_2\) is one.
This recovers the stated cost \(s_l=1+\sum_{j\le l}P_j\)
and coefficient \(-2P_1/m^2\) on \(T_0U_1\cdots U_l\).

At \(w=\epsilon^{s_l-1} Z\), a derivative involving a
remaining letter costs at least \(s_l\) in \(X_0\) and
costs at least one in the analytic coefficient of \(w\).
The mixed-height adjustment leaves the outer square of
order at least \(s_l+1\), and the raw pivot coupling
has order at least \(s_l\). Earlier full blocks are
invertible at their earlier orders, so Schur corrections
to the remaining block have higher order. The term
linear in \(w\) supplies \(Z\operatorname{diag}(Y)\)
except at the immediate position, where the linear
layer vanishes. The sign of the other term is minus
the product of the displacement Hessian and \(f_X\).
This verifies (8), including its initially singular
diagonal.

The first nonzero root is a nonzero multiple of a
reciprocal sum of later variables and has a pole.
At subsequent nonfinal single arrivals the pole moves
to the full remaining reciprocal zero set, and the
numerator is nonzero there. Each root is the only
one at its order, and selecting it first would give a
nonpolynomial leading coefficient of an analytic root
sum. At the last group of size \(t\) one gets the
contrast pencil (9). Its \(t-1\) roots, the first
root and all further nonfinal single roots number
\(1+(c-t)+(t-1)=c\), exactly the edge multiplicity.
When \(t=1\) the last group supplies no root.

## 5. Odd labels throughout, two positions

A sole multiple endpoint with singleton neighbor
has order bound zero there. With two multiple ends
choose the one of shift \(m=2\) first when available.
Use the unmodified sibling directions and the letters
\({\cal X}=(1,x,y_1,\ldots)\) of §6.
For an independent check of (15), with \(a=k_i,\ t=k_j\),
the full shape is \(((m+n-2)^a,n-1,0^t)\). Take the
actual middle variable one, the other front variables
the reciprocals of \(x,y_l\), and the rear ones \(p_b\).
The front shifted exponents descend from the left in
unit steps until the gap \(m\) to \(n-1+t\).
The rear staircase starts at \(t-1\). Thus exchanging
with its first two members costs \(n,n+1\), with
signs minus and plus after sorting. In the front
alternant the symmetric power degree increases by the
same amount, and the rear shapes are \((n)\) and
\((n,1)\). Receiving the next outside exponent costs
at least \(m+n\). The denominator across the cut has
factors \(1-{\cal X}_a p_b\). This gives (15).

Through degree three the denominator inverse has the
relevant part \((z+Y)\sum p+\sum p^2\), multiplying
the center linear term \((m/2)z+Y\). At \(m=n=2\)
the two numerator corrections are
\(-(2z+Y)h_2+s_{(2,1)}\). Together with the unit
pivot of §2 this checks (14) before deleting any sibling.
When \(n\ge4\) the root \(W=z+(2/m)Y\) has multiplicity
\(t-1\). The remaining contrast pencil is irreducible
and has a trace pole by (11) and (10) with
\(M=-4\operatorname{diag}(p_a^2)\). Therefore only
powers of \(W\) may be selected. The homogeneous
sibling face \((z+Y)^{\ell_i}\) then forces \(m=2\).

At \(m=n=2\) the substitution \(z=-Y+\delta h\),
\(p\mapsto\delta^2p\) into the homogeneous pencil
gives (16) at order four. The determinant in \(h^2\)
is irreducible after rescaling by the independent
variable \(Y\). The nonzero root \(\mu\) of (9)
for \(n=2\) is algebraic over the direction field
without \(Y\), so \(h^2=-Y\mu\) has degree two by
the simple valuation of \(Y\) even after adjoining
\(\mu\). The monic divisor after translation and
rescaling is integral in \(\delta\): all its roots
have the indicated size since the initial determinant
in \(h\) has full degree and nonzero constant. Hence
one must select the whole determinant, impossible by
the pole of the sum of squares of the roots.

At \(m=2,n\ge4\) use \(w=\epsilon^{n-1}Z\).
For \(p=0,w=0\) the exact center root is \(-1-Y\).
At it \(h_{n+1}({\cal X})\) has linear term
\(-((n+2)/2)Y+Y=-(n/2)Y\), and \(h_{n+2}\)
has constant one. Since \(f_X=-1\) initially,
the \(p\)-dependent displacement starts with
\((n/2)Y h_n+s_{(n,1)}\). At \(w=0\) the \(p\)-dependent
part of \(\log B_0\) starts with \(\sum p^2\), since
the sum of the front letters vanishes before that
displacement. This gives \(4Z\operatorname{diag}(p_a^2)\).
Powers \(w^2\) against any \(p\)-derivative cost at least
\(2n-1>n+1\). The adjusted-neighbor outer term costs at
least \(n+3\), and a mixed entry to the earlier siblings
at least \(n+1\). The pivot and sibling eliminations
therefore preserve the pencil (17).

### Contrast and trace checks in both cases

For the pencil \(Z D-M\) with \(D_{aa}=p_a^d\),
the contrast trace is the ambient trace minus
\(\mathbf1^t D^{-1} M D^{-1}\mathbf1/(\sum p_a^{-d})\)
by projection. At equal letters the first contrast
splitting for \(M=D^2_{\log}h_n\) follows by differentiating
the diagonal generating term \(zp_a/(1-zp_a)^2\).
At degree \(n\) the contrast eigenvalue is
\(\mu_n=\binom{t+n}{n-1}\), and the nonscalar
coefficient of the perturbed pencil is
\[
            b_n(d)=-\mu_n(1-d+2(n-1)/(t+2)).
\]
Products of first gradients vanish through first order
on the contrast space. Thus for
\(s_{(n,1)}=h_1h_n-h_{n+1}\) the coefficient is
\(t b_n(2)+h_n(\mathbf1)-b_{n+1}(2)\). This uses
\(ZD-M\), or equivalently \(-4Z\) for the pencil
parameter in (17) after multiplication by \(-1\).
It is positive when \(b_n(2)=0\), namely \(t=2n-4\).
Otherwise the independent \(Y\) term suffices. The
nonzero contrast splitting yields the irreducible
reciprocal initial after perturbing all the directions
independently. In detail, a monic factorization over
the direction field extends over the normal local ring
at equal letters since the leading coefficient is a
unit. Both factors vanish at the common eigenvalue,
contradicting the irreducible initial
\(\sum_i\prod_{j\ne i} v_j\) in the independent shifted
diagonal entries \(v_j\). The degree-one case is automatic.

For \(d=1\) take \(t-1\) ones and a final \(-1/(t-1)\).
If \(t=2\), the contraction equals
\(\sum_{j=0}^n(-1)^j(n-2j)^2=n(n+2)\) for even \(n\).
For \(t\ge3\) the diagonal generating factor after
summing is
\((t-1)z((1-z)^{-2}-(1+z/(t-1))^{-2})\).
The outer contribution is the square of
\(z((t-1)/(1-z)+1/(1+z/(t-1)))\), and the common
complete generating function has positive coefficients.
The contraction is nonzero. For \(d=2\), take the
coefficient of \(Y\) in (17). At \(t\ge3\) keep
\(p_3,\ldots,p_t\) at one and let \(p_1\to0\)
on \(\sum p_i^{-2}=0\) with \(p_2/p_1\to i\).
The two diagonal terms give the leading coefficient
\((1+i)h_{n-1}(1^{t-2})p_1^{-3}\). Off-diagonal
terms cost at most a pole of order two. At \(t=2\)
the contraction at \(1,i\) is the even alternating
square sum above times four for \(n=4d'\), with
that smaller sum at \(2d'\). For \(n=4d'+2\)
only the odd terms survive and multiply this same
answer by \(i\). Both give magnitude \(16d'(d'+1)\)
for \(n\ge4\). All the required trace poles are
therefore genuine. The linear and later pencils
each give \(t-1\) roots for \(m=2,n\ge4\), exhausting
the available order. This closes the all-odd case.

## 6. Exact independent controls

Run

    python -B tools/check_a_wall_center.py

The [checker](tools/check_a_wall_center.py) uses horizontal
strip branching and signed weight moments. It compares
252 even and 378 odd charts with the ordinary jets and
checks 32 full determinant initials. It checks the
mixed quadratic split and the exceptional high block
at sizes 8, 24 and 48. The resonance line is evaluated
using actual three-letter moments, then adding two
terminal letters at shifts two, three and four.
Further tests solve the implicit edge equation in series
and compare each leading coefficient directly with the
full determinant, including 13 separate arrival scales,
five two-tail linear pencils and five later pencils.
The zero of \(b_n(2)\) is tested at \(n=4,t=4\).
These finite controls do not substitute for the all-size
arguments. The resulting determinant conclusion does
not settle parity or branch separation for every such
wall.
