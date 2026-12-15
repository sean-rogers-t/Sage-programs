# One odd label. A real jet test without positivity

This is an extension of the [even wall comparison](A_WALL_EVEN_SIGNS.md).
Use the notation there. The new statements are deductions here.
The input on the character side is the ordinary Schur alternant
and the [one exceptional parity root count](REGULAR_REAL_ODDNESS.md).
The novelty of the argument within this project is the control of
**negative** ratios under column replacement.

## 1. A real block lemma

Let \(f\) be a Schur polynomial in \(l\ge2\) letters with at
most one odd adjacent difference of its partition. Consider
distinct nonzero real letters \(t_i\), with \(f(t)\ne0\).
Write \(D_i=t_i\partial_{t_i}\). Suppose
\[
                  D^2\log f=D^3\log f=0 .                     \tag{1}
\]
Here log means formal logarithmic derivatives, including for
a negative value. Then some two entries of \(D\log f\)
are equal. The statement works over every real closed field.

For the proof, remove a common monomial power, which shifts
all entries by the same amount. Write \(M_{ai}=t_i^{p_a}\)
for the alternant, \(0=p_1<\cdots<p_l\) with all gaps odd
except possibly one. Use a superscript \(0\) for the
Vandermonde with consecutive exponents starting at zero.
Set
\[
    B=M^{-1}\operatorname{diag}(p_a) M,\qquad
    u_i=B_{ii}-B^0_{ii}=D_i\log f,\quad
            r_{ij}=(t_i+t_j)/(t_i-t_j)\quad(i\ne j).
\]
Assume all \(u_i\) are distinct and order the \(t_i\)
increasingly.

By (1) and the [matrix calculation](A_WALL_SIGN_REVIEW.md)
we have, for distinct indices,
\[
 \begin{split}
 R_{ij}:=\frac{B_{ij}}{B^0_{ij}}
       &=\frac{f(t_1,\ldots,t_{i-1},t_j,t_{i+1},\ldots,t_l)}
               {f(t)},\\
 R_{ij}R_{ji}&=1,\qquad
         R_{ij}R_{jk}R_{ki}=\sigma_{ijk}\in\{1,-1\}.
 \end{split}
\]
Call a triangle negative if \(\sigma_{ijk}=-1\).
The third derivative with a repeated index gives
\[
  u_j-u_i=\sum_{k:\,\sigma_{ijk}=-1}(r_{ik}-r_{jk}).            \tag{2}
\]
Indeed \(D_i(B_{ij}B_{ji})\) equals
\((B_{jj}-B_{ii})B_{ij}B_{ji}+\sum_{k\ne i,j}B_{ij}B_{jk}B_{ki}\).
Subtract the reference expression and use
\[
       \frac{B^0_{jk}B^0_{ki}}{B^0_{ji}}=
       \frac{t_k(t_i-t_j)}{(t_k-t_j)(t_i-t_k)}
       =\tfrac12(r_{ik}-r_{jk}),
\]
by ordinary one-variable interpolation. In particular every
pair lies in at least one negative triangle.

### The possible signs

In any row \(i\), put \(R_{ii}=1\). As \(j\) increases
the signs change at most once. In fact the alternant with
column \(i\) variable is a nonzero polynomial in that letter
with the given exponents, having the \(l-1\) prescribed
roots from the other letters. Descartes on the two signs
bounds its number of nonzero real roots with multiplicity
by \(l\). If the constant term vanishes the bound for the
remaining list drops to at most \(l-1\). After dividing
by the prescribed linear factors, there is therefore either
at most one real root or only a possible root at zero.
This proves the sign assertion, also for the confluent
ratios used here.

The negative entries are symmetric in sign. If \(i<j\)
is a negative pair then every \(i'\le i,\ j'\ge j\) is
also negative by the row property. No index has negative
neighbors on both sides. Thus we have a first segment with
a nonempty suffix of negative neighbors, a middle segment
with none, and a last segment with a nonempty prefix.
Two rows with the same signs have their pair in no negative
triangle, impossible by (2). Therefore the middle has size
at most one. The nonempty nested suffixes have distinct
lengths, bounded by the size of the last segment. The
analogous prefix bound gives the reverse inequality.
The two outer segments have the same size \(m\ge1\)
and their lengths of negative neighborhoods exhaust
\(1,\ldots,m\). With no middle the first and last sign
rows are opposite, again giving no negative triangle on
that pair. We conclude
\[
        l=2m+1,\qquad R_{ij}<0\quad\Longleftrightarrow\quad
                           |i-j|\ge m+1.                      \tag{3}
\]

### Excluding the signs

For \(m\ge2\), use cyclic indices modulo \(2m+1\).
Whether a triangle is negative is unchanged by a cyclic
shift, since moving the last index to first toggles
every incident edge sign at that index. For \(1\le h\le m\)
the pair \(i,i+h\) has negative triangle indices
\(i+m+1,\ldots,i+m+h\), directly from (3) at \(i=1\).
Subtract (2) on the two successive pairs from (2) at
distance two. With \(k=i+m+1\) this gives
\[
       (r_{i+1,k}-r_{i+2,k})+
                       (r_{i,k+1}-r_{i+1,k+1})=0.
\]
For cyclically successive \(a,a+1\) and any other \(b\),
\(r_{a b}-r_{a+1,b}\) has the sign of \(t_b\), since it is
\[
         2t_b(t_{a+1}-t_a)/((t_a-t_b)(t_{a+1}-t_b)).
\]
Across the end both the numerator difference and denominator
change sign. Thus every \(k,k+1\) has opposite letter signs,
impossible on an odd cycle.

For \(m=1\) put \(a=r_{12},\ b=r_{23},\ c=r_{31}\).
Summing (2) gives \(a+b+c=0\). Hence \(u_2-u_1=a\)
and cyclically. Write \(\widetilde u\) for the centered
vector. Since \(B^0_{ii}=\sum_{j\ne i}t_i/(t_i-t_j)\),
we get
\[
                 B^0_{ii}-1=-\tfrac32\widetilde u_i .
\]
The off-diagonal pair products in the two matrices agree.
Comparing the traces of their squares after subtracting
their respective mean eigenvalues gives
\[
     \sum_{a=1}^3(p_a-\overline p)^2
                =2-2\sum_i\widetilde u_i^2<2.
\]
But three distinct integral exponents give at least two,
by the sum of squares of their pairwise differences
divided by three. This proves the lemma.
