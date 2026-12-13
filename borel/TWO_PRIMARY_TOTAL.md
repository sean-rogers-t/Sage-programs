# Unbounded two-primary total translation

The [odd cyclic realization theorem](ODD_CYCLIC_REALIZATION.md)
allows every subgroup for every odd-order cyclic kernel. Even kernels
behave differently in the stretched columns. Their total is always
even. Nevertheless its two-primary part is **unbounded**, with an
explicit family realizing index exactly eight.

## The family

Take \(t=2^a,\ a\ge3,\ N=4t\), and
\[
                G=SL_N,\qquad \lambda=\rho+2\omega_t.
\]
For the original Springer–Cayley map, the representation kernel \(C\)
is the whole center, cyclic of order \(4t\). The geometric monodromy
on actual inverse points is exactly
\[
                  \{(d,\sigma)\in C^m\rtimes S_m:
                                  \textstyle\sum_i d_i\in8 C\},
\]
where \(m\) is the effective sheet degree. This holds on the ordered,
unmarked and Lie bases. In particular the allowed total subgroup
has order \(t/2\).

This is a deduction from the [stretched-column group and flat
formula](UNBOUNDED_CENTRAL_TOTAL.md) and its
[integer implementation](FULL_CYCLIC_WREATH.md). The kernel statement
follows from \(2t+\binom N2=0\bmod N\). By those results it suffices
to prove that the integers \(i(T_i-T_{N-i})\) generate \(8C\).
Here \(T_i\) denotes the weighted affine order in orientation \(i\),
and the stretch is two throughout.

## 1. Divisibility by eight at every wall

Recall the angular cells in the two blocks of sizes \(i,N-i\).
Terms of dimension zero cancel between opposite orientations.
For a positive-dimensional term only the active block may be split.
If the column ends exactly at the cut there is no such term.
Otherwise write \(m_0\) for the active block size and \(d\) for
the subset size there. Denote the other size by \(l\).
Each unordered partition of the active letters into \(j+1\)
nonempty cells contributes
\[
            2^j V\sum_b B_{r_b}\prod_{c\ne b} A_{r_c},
\]
where the sizes \(r_b\) include the passive block and \(V\) is
the normalized volume of the slice for \(d\). The marked cell
has weight \(B\), the others \(A\). Modulo four,
\[
    A_u \text{ is odd},\qquad
    B_2=1,\qquad B_3=2,\qquad B_u=0\quad(u\ne2,3).
\]
Indeed \(A\) has these parities by the cell congruence at two.
For \(B\) use
\[
 B_u=\binom u2[e^{-2x}(2e^{-x}-1)^{-2}]_{u-2}
                   \equiv \binom u2(-2)^{u-2}\pmod4
\]
when \(u\ge2\), since \((1+2(e^{-x}-1))^{-2}=1\bmod4\).
Here \([\,]_j\) denotes exponential coefficient.

### Even index

For even \(i\) only \(j=1\) need be considered, modulo two after
removing \(2i\). The active block and subset size are even. The
segment for two cells of sizes \(u,v\) has length
\[
                    w_d=\min(u,v,d,m_0-d).
\]
A marked cell of size two inside the active block gives even length.
If the passive block itself has size two, a nonzero term needs two
odd cell sizes. The number of such splits of given sizes is even.
For unequal sizes this is immediate from the binomial coefficient
with even top and odd lower index. For equal sizes the common size
\(u=(N-2)/2>1\) is odd and
\(\binom{2u}{u}/2\) is even, for example by counting binary carries.

### Odd index, two cells

Both block sizes are odd. We may assume \(i<N/2\). If \(i<t\)
the active block has size \(m_0=N-i\) in both orientations.
The two subset sizes are \(t-i,t\). A mark on an active cell of
size \(u=2,3\) contributes with multiplicity \(\binom{m_0}u\).
The lengths for that split are identical unless \(t-i=1\).
In the exceptional case \(m_0=3t+1=1\bmod8\), and the binomial
multiplicity already kills the term modulo four for either mark.

A passive mark could still matter at \(l=i=3\), where its weight
is two modulo four. We need only compare parities of the length
sums. Represent each unordered split by its odd cell of size \(u\).
Then \(\binom{N-3}u\) is odd exactly for \(u=1\bmod4\), by the
binary digits of \(N-3\). For these \(u\) the lengths for \(t-3\)
and \(t\) differ in parity exactly when
\(t+1\le u\le N-3-t\). This follows directly from
\(w_d=\min(u,d)-\max(0,u-(m_0-d))\).
The number of such \(u\) is \(t/2\), even. This completes the
comparison for \(i<t\).

If \(t<i<N/2\), in each orientation \(m_0>t\), \(d=t\)
and no passive mark contributes modulo four. If \(m_0=1\bmod4\)
then both relevant binomial multiplicities are even. When
\(m_0=t+1\), where the length could drop, the congruence
\(m_0=1\bmod8\) again suffices. In the other cases the lengths
are two and three. Even multiplicities therefore give zero modulo
four. For \(m_0=3\bmod4\) both multiplicities are odd. Since every
\(A_u\) is odd, the marked contributions are each two modulo four
and cancel. This proves what is needed for \(j=1\).

### Odd index, three cells

Now work modulo two after the factor \(4i\). Only a marked active
cell of size two can matter. The factor \(\binom{m_0}2\) reduces
us to \(m_0=3\bmod4\). In all these cases \(d\) is zero or three
modulo four, and \(1<d<m_0-1\). Indeed for \(i<t\) one then has
\(i=1\bmod4\), and for \(i>t\) one has \(d=t\).

For remaining cell sizes \(u,v\), compute the normalized slice area
by inclusion-exclusion in the simplex as in the integer formula.
It is the alternating sum of positive-part squares
\((d-r_J)_+^2\) over subsets of the three active cells with total
size \(r_J\). Pair subsets with and without the marked two.
Modulo two they can differ only when the sum without it is \(d-1\).
The inequalities just noted exclude the empty and whole remaining
sets. Hence any odd term requires \(u=d-1\) or \(v=d-1\). The
number of choices is even, since \(u+v=m_0-2=1\bmod4\) and
\(\binom{m_0-2}{d-1}\) is even for \(d=0,3\bmod4\).
The two remaining sizes are unequal, so one may distinguish
the required size in this count. All higher \(j\) vanish already.
This proves the upper containment in \(8 C\).

## 2. A wall attaining the subgroup

This step uses a finite residue calculation, included explicitly
to make the uniform range clear. For \(t=8\) the integer formula
gives \(7(T_7-T_{25})=8\bmod16\).
For \(t\ge16\) take \(i=t+1\) and \(m_0=3t-1\).
The active sizes in the two orientations are \(i\) and \(m_0\),
respectively. The corresponding subset sizes may be taken as
one and \(t\). In the first block complementing subsets changes
size \(t\) to one and preserves projected volumes.

Write \(F(m,l,d,u)\) for the expression in braces in formula (1)
of [the integer note](FULL_CYCLIC_WREATH.md), at stretch two.
After the common term the near orientation contributes
\(F(i,m_0,1,0)\), and the far orientation contributes
\(\sum_{0\le u<t}\binom{m_0}u F(m_0,i,t,u)\).
Modulo 16 the complete table needed is
\[
\begin{array}{c|l}
 \text{quantity}&\text{value}\\ \hline
 F(i,m_0,1,0)&4\\
 F(m_0,i,t,u),\quad u=0,\ldots,5&12,\ 12,\ 4,\ 8,\ 0,\ 12\\
 F(m_0,i,t,u),\quad u\ge6,\quad u\bmod4=0,1,2,3&0,\ 12,\ 0,\ 4 .
\end{array}
\]

For reproduction, substitute everywhere
\[
 [e^{-a x}(2e^{-x}-1)^v]_j=
 (-1)^j\sum_{b=0}^3 2^b\binom vb
       \sum_{c=0}^b(-1)^{b-c}\binom bc(a+c)^j\pmod{16}.
\]
This is the ordinary binomial expansion at \(1+2(e^{-x}-1)\).
It depends only on \(v\bmod16\), since \(2^b/b!\) is integral
at two for these \(b\). From \(j=4\) on, powers of even bases
vanish modulo 16 and those of odd bases have period dividing four.
Allowing the shift by two and the prefactor \(\binom j2\) for
\(B\), every needed coefficient has period dividing 32 from
index six on. Thus for the table it suffices to take \(t=64,80\),
covering both classes modulo 32. For the last row take exactly
\(u=6,\ldots,37\), covering all residues. The large complementary
indices are always in range.

For \(0\le u<t\),
\[
                \binom{3t-1}u=(-1)^u\prod_{j=1}^u (1-3t/j)
\]
is \((-1)^u\bmod4\) on the first half, and \(3(-1)^u\bmod4\)
on the second. Indeed only \(j=t/2\) can affect a factor modulo
four in the two-local ring. All table entries are multiples of
four. Consequently if one uses the periodic last row throughout,
each half contributes zero modulo 16 by blocks of four.
The actual first six terms change this total by
\(12+0+4+12+0+0=12\bmod16\), including binomial signs.
The difference of the orientations is \(4-12=8\bmod16\). Since
\(i\) is odd this attains the required subgroup for every \(t\).

The [verification script](tools/check_two_primary_total.py) checks
the whole finite table, the separate small case, all orientations
for the first four sizes and further direct end comparisons.
The divisibility argument applies to **every** wall. The single
wall attaining the subgroup would only prove one inclusion.
