# Realizing the entire wreath product for every odd prime power

We prove the following existence result. It concerns the original
additive Springer–Cayley map over \(\mathbb C\).

**Theorem.** Given any odd prime power \(t\ge3\), there is a strictly
dominant irreducible of a simply connected \(SL_N\) with central
kernel cyclic of order \(t\) and geometric monodromy
\[
                             C_t\wr S_m
\]
on its actual inverse points, where \(m\) is the effective degree.
This holds on the ordered, unmarked and Lie targets.
Among the nonmiddle stretched columns below, an even-order central
kernel always has an even total. Our proof makes no general
exclusion outside this family.

These are deductions using [the group and total theorem](UNBOUNDED_CENTRAL_TOTAL.md),
including its determinant and vertex-separation inputs. That
theorem also realizes large **proper** total subgroups. Here
we need the total to generate the whole central kernel. Along the
way we give a polynomial number of integer operations, in the rank,
for testing any stretched column. This removes the need to enumerate
cell partitions or solve torus equations, also for composite kernels.

## 1. An integer formula for the total test

Take \(\lambda=s(\rho+\omega_a)-\rho\) with \(s\ge2,\ 1\le a<N\),
\(2a\ne N\). In this section write \(m\) for an angular block size.
Define exponential coefficients \([F]_j=j![x^j]F(x)\). Put
\[
 H=1+s(e^{-x}-1),\qquad
 A=-\frac{\log H}{s},\qquad
 B=\frac{s-1}{2}\frac{x^2 e^{-2x}}{H^2}.
\]
These \(A_j=[A]_j,\ B_j=[B]_j\) are exactly the cell polar counts
and those marked by a passing edge in
[the total theorem](UNBOUNDED_CENTRAL_TOTAL.md). The sign comes
from evaluating the original chromatic formula at \(-x\).
For \(r,h\ge1\) set
\[
 Q_r(h)=\frac{[H^{-h}]_r}{s h}
             =[e^{-x}H^{-h-1}]_{r-1}.
\]
The second expression by differentiation also defines an integral
polynomial in \(s,h\) even at \(h=0\). Indeed
\[
 [H^v]_r=(-1)^r\sum_{d=0}^r {r\brace d}
          v(v-1)\cdots(v-d+1)s^d
\]
by Stirling numbers, for positive and negative \(v\). In particular
\(Q_r(0)=A_r\). This avoids any modular division by \(h\).

Use the \(T_i\) from that theorem. If \(a=i\), only point terms
occur and
\[
               T_i=A_i B_{N-i}+B_i A_{N-i}-A_i A_{N-i}.
\]
Otherwise set
\[
 (m,l,d)=
 \begin{cases}
 (i,N-i,a)& i>a,\\
 (N-i,i,a-i)& i<a .
 \end{cases}
\]
Thus the active block of size \(m\) carries subsets of size \(d\).
Then the entire integer for that orientation is
\[
\boxed{\begin{split}
 T_i={}&-A_m A_l+\sum_{u=0}^{d-1}\binom m u
  \left\{ B_l Q_r(h)[H^h]_u\right.\\
  &\hspace{18mm}+\left.A_l\left([BH^{-h}]_r[H^h]_u
                       -[H^{-h}]_r[BH^h]_u\right)\right\},
             \qquad r=m-u,\quad h=d-u .
\end{split}}                                                       \tag{1}
\]
The group is the full wreath product precisely when the integers
\(i(T_i-T_{N-i})\) generate modulo
\(g=\gcd(N,sa+(s-1)\binom N2)\). More generally their subgroup
gives the exact total restriction.

The [odd cyclic realization theorem](ODD_CYCLIC_REALIZATION.md)
uses this integer formula to prescribe any subgroup of any odd
cyclic kernel. The prime-power constructions below require
considerably smaller ranks for full totals.

To verify (1), only splits of the active block contribute in
positive dimension. The passive block stays one whole cell,
since the projected residual polytope is constant there.
For cells of sizes \(r_1,\ldots,r_b\) on the active block the
projected polytope before stretch is the section
\[
                  0\le z_j\le r_j,\qquad \sum z_j=d .
\]
Projection of the hypersimplex gives this entire slice, by distributing
each \(z_j\) among the positions in its cell. In the sum-zero lattice
its normalized \((b-1)\)-volume is
\[
          \sum_{J:\ u_J<d}(-1)^{|J|}(d-u_J)^{b-1},
                  \qquad u_J=\sum_{j\in J}r_j .
\]
This follows by inclusion-exclusion in the standard simplex using
\(b-1\) coordinates. It also gives one when \(b=1\).
The stretch adds \(s^{b-1}\).

Mark cells in \(J\) with \(-1\) and record their total size by
\(y\). Write \(\Delta F=F(x)-F(xy)\). For fixed \(u<d\) and
\(h=d-u\), the exponential series for the partitions with weight
\((sh)^{b-1}\) times their polar products is
\[
                   \frac{\exp(sh\,\Delta A)-1}{sh}.
\]
If one cell marks an edge, use
\(\Delta B\exp(sh\,\Delta A)\) instead. Indeed products of
exponential series assign disjoint labeled positions, and division
by the factorial of the number of undistinguished cells forgets
their order. The mark can also belong to the passive block. Taking
the coefficient of \(y^u\) and the exponential coefficient of
\(x^m\), the identity
\(\exp(sh\,\Delta A)=H(xy)^h H(x)^{-h}\)
gives exactly the two terms of (1). The remaining subtraction
\(-A_m A_l\) is the adjustment from marked edges to the
point-flat order \(b_{\rm edges}-1\).

**Sheet count from the same sum.** Keep the point term and all
projected volumes, now with the unmarked weights in the
[transverse degree formula](TRANSVERSE_STRETCH_DEGREES.md).
This gives the angular factor
\[
        L_i=A_l\sum_{u=0}^{d-1}\binom m u Q_{m-u}(d-u)
                                         [H^{d-u}]_u,
\]
and \(L_i=A_iA_{N-i}\) for \(i=a\).
Thus the actual sheet number is
\[
 N\sum_{i=1}^{N-1}\binom Ni
 \left((s-1)\frac{i(N-i)}2+
           s\frac{\min(i,a)(N-\max(i,a))}N\right)L_i.
\]
Indeed the parentheses are the height in root coordinates,
the binomial counts the oriented facets, and the actual lattice
index is \(N\). Divide by \(g\) for the effective degree. This
degree formula also works on a middle column. For example the
\(SL_{15}\) column of length three and stretch two in §4 below
has effective degree \(858768808541542320\).

The even-kernel restriction is immediate. If \(s\) is even the
point terms cancel between orientations and all positive-dimensional
terms are even. If \(s\) is odd, every marked cell has even signed
count by the factor \(s-1\) in \(B\), since \(j![x^j]x^2/2\)
against an integral exponential series uses the integer
\(\binom j2\). Again the point terms cancel.

## 2. A useful reduction modulo odd primes

For fixed \(s\) and prime \(p\), any rational function of \(z=e^{-x}\)
regular at \(x=0\) over \(\mathbb F_p\) can have its exponential
coefficients computed by applying \(-z\partial_z\) and evaluating at
one. In positive degrees these coefficients repeat modulo \(p\)
with period dividing \(p-1\). Indeed the \(p\)-th iterate is a
derivation in characteristic \(p\), agreeing with \(-z\partial_z\)
on the generator \(z\), hence equal on rational functions. One
performs the actual differentiation in characteristic zero before
reducing, or equivalently uses this derivation over the residue field.
This observation applies to \(H^v\) and \(e^{-x}H^{-h-1}\), also
when \(h=0\). Take account separately of the shift in \(Q_r\)
and the explicit \(x^2/2\) in \(BH^v\).

## 3. All powers of \(p\ge5\)

Let \(t=p^a,\ a\ge1\), now using \(a\) just for the prime exponent.
Take \(N=3t\) and the column of length \(t\).
We will choose \(s\) prime to three. The central kernel then has
order exactly \(t\). Compare \(i=t-1\) with the opposite deletion.
The passive size is \(l=t-1\), the active size \(m=2t+1\), and
the subset sizes to compare are \(d=1\) and \(d=t\). We get
\[
             T_i-T_{N-i}\equiv
                       2s(2s-1) B_{p-1}(s)\pmod p .                 \tag{2}
\]

Indeed in (1) the coefficients for \(0\le u<t\) vanish modulo \(p\)
except \(u=0,1\), by expanding
\((1+X)^{2t+1}=(1+X^t)^2(1+X)\) modulo \(p\).
Each surviving sum has no mark in the active block, since the
coefficient of \(BH^v\) in degree \(j\) contains \(\binom j2\)
and \(u,r=0,1\bmod p\) in some order. Also
\(B_l=B_{p-1}\) modulo \(p\) by the preceding reduction on the
remaining derivative of order \(l-2\).

For \(d=1\) the multiplier of \(B_l\) is
\(Q_m(1)=Q_3(1)=1-6s+6s^2\bmod p\).
For \(d=t\) the \(u=0\) term gives
\(Q_m(t)=Q_m(0)=Q_3(0)=1-3s+2s^2\bmod p\).
The \(u=1\) term has multiplier
\(Q_{m-1}(-1)[H^{-1}]_1=-s\bmod p\), using the derivative
expression for \(Q\) also at \(-1\). This proves (2).

As a polynomial in \(s\) over \(\mathbb F_p\),
\(B_{p-1}(s)/(s-1)\) has degree at most \(p-3\) by expansion of
the displayed series. It is nonzero since at \(s=0\) it equals
\(\binom{p-1}2(-2)^{p-3}\ne0\). At \(s=1\) it vanishes, since
\(e^{-2x}/H^2\) specializes to one. Hence at least one of the
\(p-3\) residues other than \(0,1,1/2\) makes (2) nonzero.
Choose any such residue and lift to \(s\ge2\) prime to three.
Now \(i=t-1\) is a unit modulo \(p\), and its generator gives
the entire group modulo \(t\). The stretch can be arbitrarily large
in the chosen congruence classes.

## 4. All powers of three

For \(t=3\), take \(s=2,\ N=15\), column length three.
The central kernel has order three. Formula (1) at deletions
7 and 8 gives respectively \(302500840565\) and \(428333121069\).
Their difference times seven is two modulo three.

Let \(t=3^a,\ a\ge2\), and take \(s=2,\ N=3t\), column length
\(t\). Again the central kernel has order \(t\).
Compare \(i=2\) and its opposite. The passive size is two,
with \(A_2=B_2=1\). The active size is \(m=3t-2\), and the two
subset sizes are respectively \(t-2,t\). We compute modulo three.

For \(0\le u<t\) the binomial coefficient \(\binom m u\)
vanishes at \(u=2\bmod3\), and at \(u=3b\) or \(3b+1\)
it is \((-1)^b\). Indeed in this range we may replace
\((1+X)^m\) by \(1/(1+X)^2\) modulo three. The mark in the active
block contributes zero exactly as in §3. Only
\(Q_{m-u}(h)[H^h]_u\) remains, with \(h=d-u\).
For positive \(u\), direct differentiation and §2 give
\[
 [H^h]_u=
 \begin{cases}h&u\text{ odd},\\ h(h+1)&u\text{ even},\end{cases}
 \qquad
 Q_{m-u}(h)=
 \begin{cases}1-h&u\text{ odd},\\ h^2&u\text{ even}.\end{cases}
\]
The \(Q\) rule uses \(m-u>2\). It holds also for \(u=0\), where
the first factor \([H^h]_0\) must instead be one.

Subtract the sum for \(d=t-2\) from that for \(d=t\).
The term \(u=0\) changes by \(-1\). The extra term \(u=t-1\)
has zero binomial coefficient. At \(u=t-2>0\) one may insert
the missing summand at \(h=0\), since \([H^0]_u=0\).
For the remaining positive indices substitute
\(h=-u,1-u\bmod3\) respectively into the two formulas.
The difference on the supported indices is one for \(u=0,1\bmod6\)
and zero otherwise. The nonzero differences have binomial
coefficient one. Their number in \(1\le u<t\) is \(t/3\),
divisible by three. The resulting difference equals \(-1\bmod3\).
Since two is a unit this proves the full wreath result.

## Checks

The [integer checker](tools/check_unbounded_central_total.py)
compares (1) with explicit partition multiplicities and projected
volumes obtained by finite differences of lattice-point counts.
It verifies complete generators in small examples and in several
higher prime powers, including kernels 25 and 27. With three
arguments \(N,a,s\) it evaluates the degrees and ordinary integer
orientation counts directly for a nonmiddle column of feasible size.
