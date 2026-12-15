# Three commensurable sine frequencies and the common-angle problem

This is a local proof draft, discovered while analyzing the signed
angular determinants in the [strictly dominant \(F_4\) fold
calculation](F4_POLAR_REVIEW.md). The theorem is independent of
the root system and of any monodromy assertion. We make no claim
of novelty or independent external validation.

## The three-frequency theorem

**Lemma.** For three distinct positive commensurable frequencies
\(E_i\), suppose the row \(V(x)=(\sin(E_i x))_i\) is nonzero
and \(V'(x)=r V(x)\) at a complex \(x\). Then \(r=0\). In
particular all entries are signs and all three cosines vanish.

**Proof.** A zero entry contradicts proportionality, so all entries
are nonzero. Scale the frequencies to integers \(m<n<l\) with
\(\gcd(m,n,l)=1\), changing \(x,r\) accordingly. Write
\(w=e^{2ix}\) and \(R=r/i\). Then
\[
                R=k\,\frac{w^k+1}{w^k-1},
                      \qquad k=m,n,l .                          \tag{1}
\]
In particular \(w^k\ne1\). Suppose \(R\ne0\). The inverse
fractional linear expressions and Bézout's identity give
\[
                \mathbb Q(w^k)=\mathbb Q(R)=\mathbb Q(w)
\]
for each \(k\). Write \(g_0=\gcd(m,n)\), \(m=g_0 M,\ n=g_0 B\).
The number \(z=w^{g_0}\) satisfies
\[
     (B-M)(z^{M+B}-1)-(M+B)(z^B-z^M)=0.
\]
The nonzero polynomial here is divisible by \((z-1)^3\),
and \(z\ne1\). Since \(\mathbb Q(w^{g_0})=\mathbb Q(w)\),
we obtain the degree bound
\[
                d=[\mathbb Q(w):\mathbb Q]\le M+B-3\le2B-4.       \tag{2}
\]

First every complex conjugate of \(w\) has absolute value one.
Otherwise, by inversion if necessary, take a solution with
\(u=\log|w|>0\), using conjugate values of \(R\) as appropriate.
Taking absolute values in \(w^k=(R+k)/(R-k)\) yields
\[
             |R|^2+k^2=2\operatorname{Re}(R)\, k\coth(ku).
\]
Here \(\operatorname{Re}(R)>0\). The right side is strictly
concave as a function of \(k^2>0\), so cannot agree with the
left side three times. Indeed the negativity of the second
derivative of \(\sqrt t\coth(u\sqrt t)\) is equivalent, for
\(v=u\sqrt t>0\), to
\(\sinh^2 v+v\tanh v>2v^2\). This follows from
\(\sinh^2 v>v^2+v^4/3\) and
\(\tanh v\ge v-v^3/3\), the latter by differentiation.

If \(w\) is integral, its powers have bounded-degree monic
integral minimal polynomials with uniformly bounded coefficients,
by the conjugate bound. Hence \(w\) is a root of unity of order
\(D\), say. The possible orders \(D_k\) of \(w^k\) divide \(D\)
and have \(\varphi(D_k)=\varphi(D)\), by the field equality
and the cyclotomic degree formula. There are at most two, \(D\)
and possibly \(D/2\), by the prime factor formula for \(\varphi\).
When two orders agree, the sets of conjugates of the two
corresponding \((w^k+1)/(w^k-1)\) coincide. Their common maximum
absolute value is positive since \(R\ne0\). Multiplication by
two different positive \(k\)'s cannot then give the same maximum
for \(R\), contradicting (1).

For completeness we exclude nonintegral \(w\) explicitly. Take a
prime \(p_0\) and a \(p_0\)-adic conjugate with
\(v_{p_0}(w)=-c<0\), normalizing \(v_{p_0}(p_0)=1\). Such a
choice exists since some coefficient of the monic minimal
polynomial is nonintegral. By (1) the three
\(v_{p_0}(k)=v_{p_0}(R)\) agree, hence equal zero by the
gcd hypothesis. Subtracting each \(k\) from (1) gives
\[
       v_{p_0}(R-k)=v_{p_0}(2)+kc,\qquad
       v_{p_0}(k'-k)=v_{p_0}(2)+kc\quad (k<k').
\]
In particular \(mc,nc\) are positive integers, hence \(g_0c\)
is a positive integer. Since \(p_0\nmid g_0\), \(B-M\)
is divisible by at least 4 if \(p_0=2\) and by a prime at
least 3 otherwise. Thus \(B\ge4\), and
\[
           t=l-m>l-n\ge 2^{B+1},\qquad l\le B t.                 \tag{3}
\]
For the second inequality use \(t\ge g_0(B-M)\).

Here is the short height calculation contradicting (3).
For two entries \((u,v)\ne(0,0)\) in the field of degree \(d\),
let \(d h(u:v)\) be the sum of
\(\log\max(|\sigma u|,|\sigma v|)\) over all \(d\) embeddings
at the complex place and at each rational prime, using
\(|p|_p=p^{-1}\). Scaling does not affect the sum by the
rational product formula applied to the field norm. Also
\(d h(w:1)\ge\log 2\): at the chosen prime a coefficient of
the monic minimal polynomial has absolute value at least
\(p_0\), bounded above by the product of the maxima at that
prime by the ultrametric inequality. Yet (1) gives
\[
  w^l=\frac{(m+l)w^m+(m-l)}{(m-l)w^m+(m+l)} .
\]
At the finite places the integral matrix cannot increase the
maximum, and at the complex place it increases it by a factor
at most \(2l\). Hence
\[
    (l-m)h(w:1)\le\log(2l),\qquad
             t\le (2B-4)\log_2(2Bt).
\]
This contradicts \(t>2^{B+1}\). Indeed \(t/\log_2(2Bt)\)
is increasing there, and
\((2B-4)(B+2+\log_2 B)\le (B-2)(3B+4)\le 2^{B+1}\)
for \(B\ge4\), by induction from 4. This concludes the proof.

## The frequencies \(1,m,n\)

Eugene Gutkin's
[Capillary Floating and the Billiard Ball Problem, J. Math. Fluid Mech.
14 (2012), 363–382](https://doi.org/10.1007/s00021-011-0071-0)
poses the two equivalent questions on p. 378, §§7.1–7.2,
[Eq. (24) and Conjectures 1–2](https://link.springer.com/content/pdf/10.1007/s00021-011-0071-0.pdf#page=16).
The premise about roots below follows his explicit convention
immediately after Corollary 5.

**Common-angle corollary (Conjecture 2).** Distinct integers
\(m,n>1\) admit no common solution of
\[
       \tan(mx)=m\tan x,\qquad \tan(nx)=n\tan x,
                          \qquad 0<x<\pi/2 .
\]
Indeed all three sines and cosines are nonzero there at any
putative solution. Taking reciprocals gives
\(\cot x=m\cot(mx)=n\cot(nx)\ne0\). This contradicts the
theorem with frequencies \(1,m,n\).

**Polynomial corollary (Conjecture 1).** For \(k>1\) put
\[
 S_k(z)=(k-1)(z^{k+1}-1)-(k+1)(z^k-z).
\]
The monic gcd over \(\mathbb C\) for distinct \(m,n>1\) is exactly
\[
              \gcd(S_m,S_n)=(z-1)^3
                   (z+1)^{\,\mathbf 1_{\{m,n\text{ both odd}\}}}.
\]
In particular the two sets of roots excluding \(1,-1\)
are disjoint, as required by Gutkin's convention.

To prove it directly, zero is never a root. If \(z\ne1\)
and \(z^k=1\), then \(S_k(z)=2k(z-1)\ne0\). Otherwise, for
\(z\ne1\) the equation \(S_k(z)=0\) says
\[
           \frac{z+1}{z-1}=k\frac{z^k+1}{z^k-1}.
\]
A common root away from \(\pm1\) would give (1) for
\(1,m,n\), with a nonzero common value, which was ruled out
in the proof. Finally \(S_k(1)=S_k'(1)=S_k''(1)=0\) and
\(S_k'''(1)=k(k^2-1)\ne0\). At \(-1\) the polynomial is
nonzero for even \(k\), and for odd \(k\) its value is zero
with derivative \(-2(k^2-1)\ne0\).

This implication does not depend on the paper's proof of
equivalence or on locating all the individual roots on the unit
circle. The arithmetic argument above addresses the simultaneous
equations directly. It says nothing by itself about whether a
resolution had already appeared elsewhere.
