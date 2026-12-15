# An independent arithmetic check of the three-frequency argument

While reviewing competing critical inverses on F4 facets we needed
the [three-sine lemma](THREE_SINE_RIGIDITY.md). Here is a separate
audit. We verify the polynomial gcd directly, using an integer norm
estimate in place of the height bound, and give details about the
conjecture numbering. The proposed proof is a project deduction. No
priority claim or external validation is intended.

## 1. Exact statement and its relation to Gutkin's paper

For integers \(1\le i<j\) put
\[
 B_{i,j}(X)=(j-i)(X^{i+j}-1)-(i+j)(X^j-X^i).
\]
For \(1\le m<n<l\), let \(g=\gcd(m,n,l)\).
The monic gcd over \(\mathbb Q\) is
\[
 \gcd(B_{m,n},B_{m,l})=(X^g-1)^3
   \begin{cases}
       X^g+1& m/g,n/g,l/g\text{ all odd},\\
       1&\text{otherwise}.
   \end{cases}                                                    \tag{1}
\]
One may compare any two edges of this triangle of indices.

In [Eugene Gutkin, *Capillary Floating and the Billiard Ball Problem*,
preprint, Eq. (24)](https://arxiv.org/pdf/1012.2448#page=23)
the polynomial \(S_n\) is \(B_{1,n}\). Immediately before Corollary
7 he explicitly excludes \(+1,-1\) when saying “complex roots.”
Consequently (1) supplies the assertion in **Conjecture 1** in
his convention. His **Conjecture 2** is the equivalent absence of
a simultaneous solution to
\(\tan(nx)=n\tan x,\ \tan(lx)=l\tan x\) in \(0<x<\pi/2\)
for distinct integers \(n,l>1\). See
[the exact statements](https://arxiv.org/pdf/1012.2448#page=24)
and [the journal article](https://doi.org/10.1007/s00021-011-0071-0).
Both claims concern pairwise disjointness. Irreducibility of each
remaining polynomial is stronger and is not asserted here. The
rational-angle exclusion for a *single* equation is a different
question, answered by [Van Cyr](https://arxiv.org/abs/1103.5072).

The distinction also appears in the introduction to
[Borisov, Filaseta, Lam and Trifonov, *Classes of polynomials
having only one non-cyclotomic irreducible factor*](https://people.math.sc.edu/filaseta/trifmaterial/papers/noncycl.pdf#page=1).
They trace the pairwise question to a 1991 problem session
and state the stronger individual irreducibility assertion
as their Conjecture 3. This numbering differs from Gutkin's.
A targeted literature search did not establish priority
for the pairwise result.

For the geometric use, the \(k\)-th logarithmic slope of a nonzero
sine at \(x\) is \(k\cot(kx)\). Equality of all three gives the
two equations in (1) at \(X=\exp(2ix)\). The alternative \(X^g=1\)
is excluded there and \(X^g=-1\) gives zero slope. A common rational
rescaling of all frequencies is harmless.

## 2. Primitive reduction and the complex places

Scale out \(g\) using \(B_{gi,gj}(X)=gB_{i,j}(X^g)\).
Assume henceforth \(g=1\). A common root \(w\ne0\) at which any
of the three powers is 1 has all three powers 1 by substitution,
and hence \(w=1\). Otherwise
\[
                 R=k\frac{w^k+1}{w^k-1},\qquad k=m,n,l          \tag{2}
\]
is independent of \(k\), by cross multiplication. If \(R=0\)
all powers equal \(-1\), so \(w=-1\) and all indices are odd.
The same reductions work with any two pairs. Substitution of
\(X=\exp t\) gives exact order three at 1 with coefficient
\(ij(j^2-i^2)/6\) for the pair \(i,j\). For two odd indices
substitution of \(-\exp t\) gives order one and coefficient
\(2(j^2-i^2)\) at \(-1\). It remains to rule out \(R\ne0\).

Every complex conjugate of \(w\) has modulus one. Otherwise
replace that conjugate by its reciprocal if necessary (negating
\(R\)) and set \(x=\log|w|>0\) for this conjugate. Taking
absolute values of \(w^k=(R+k)/(R-k)\) gives
\[
            |R|^2+k^2=2\operatorname{Re}(R) k\coth(kx).
\]
In particular \(\operatorname{Re}(R)>0\). The right hand side
is strictly concave in \(k^2>0\). For a direct check, set
\(z=x\sqrt t\); the second derivative of
\(\sqrt t\coth(x\sqrt t)\) has the sign of
\[
          2z^2\cosh z-z\sinh z-\cosh z\sinh^2 z.
\]
The coefficient of \(z^{2j}\) times \((2j)!\) is
\(2(2j)(2j-1)-2j-(3^{2j}-1)/4\), zero at \(j=0,1,2\)
and strictly negative thereafter by induction. A straight line
cannot meet the strictly concave graph at the three indicated
distinct abscissae.

As \(R\) recovers all three powers, Bézout for the indices gives
\[
                    \mathbb Q(w^k)=\mathbb Q(R)=\mathbb Q(w)
                          \quad(k=m,n,l).
\]
If \(w\) is a root of unity of order \(b\), the possible orders of
the three powers divide \(b\) and have the same totient as \(b\).
Only \(b\) and possibly \(b/2\) can do so, by the prime factor
formula. Two powers must have equal order. The maximum of
\(|(w^k+1)/(w^k-1)|\) over embeddings is then the same for
these two indices, since both conjugate sets contain all primitive
roots of the shared order. It is positive by \(R\ne0\). Multiplying
by two different \(k\)'s contradicts (2).

## 3. A local lower bound on the largest index

Let \(d=[\mathbb Q(w):\mathbb Q]\), and \(A>0\) be the leading
coefficient of the primitive integer minimal polynomial. If \(A=1\),
the powers of \(w\) are algebraic integers with bounded degree and
every conjugate of modulus one. Their monic minimal polynomials
have bounded integer coefficients by symmetric functions. There are
only finitely many possibilities, so \(w\) would be torsion. Thus
\(A\ge2\).

Take a prime \(p\mid A\) and a conjugate in
\(\overline{\mathbb Q}_p\) of negative valuation \(-c\), with
\(v_p(p)=1\). One exists by primitivity: otherwise every
coefficient is divisible by \(p\) by the formula in roots.
Equation (2) gives \(v_p(R)=v_p(k)\) for every \(k\), so all
three indices are units by primitivity. Further,
\[
 v_p(R-k)=v_p(2)+kc,\qquad
 v_p(k'-k)=v_p(2)+kc\quad(k<k').
\]
Write \(m=bM,\ n=bN,\ \gcd(M,N)=1\). Since both \(mc,nc\)
are integers, \(bc\) is a positive integer. Hence \(N-M\)
is divisible by \(p^{v_p(2)+M}\), which forces \(N\ge4\).
Also
\[
     l-m>l-n\ge p^{v_p(2)+N}\ge 2^{N+1}.
\]
For odd \(p\) the last inequality uses \(N\ge4\). In particular
\(l>n\) gives \(l\le N(l-m)\). Since \(w^b\) generates the
same field by (2) for \(k=m\), and is a root of \(B_{M,N}\)
different from 1, we have
\[
                d\le M+N-3\le2N-4 .
\]
The divisor \(b\) here need not be 1. Omitting this degree
reduction would invalidate the uniform bound.

## 4. A global upper bound by a resultant

Set \(D(X)=(m-l)X^m+(m+l)\) and
\(C(X)=(m+l)X^m+(m-l)\). We have \(w^l D(w)=C(w)\)
and both values are nonzero by the nonzero two-by-two
determinant. The absolute resultant
\[
                  R_* = A^m\left|\prod_\sigma D(\sigma w)\right|
\]
over the complex embeddings is a nonzero integer at most
\(A^m (2l)^d\). In fact it is divisible by \(A^l\).

To see this fix *any* prime \(p\) and work with all the roots
\(w_i\) of the minimal polynomial in \(\overline{\mathbb Q}_p\).
Then
\[
             \sum_{v_p(w_i)<0} -v_p(w_i)=v_p(A).
\]
This follows by multiplying the coefficient sup norms of the
linear factors: the norm is multiplicative by reducing unit-norm
polynomials modulo the maximal ideal, and the whole primitive
polynomial has norm one. For a root with valuation \(-c_i<0\)
the equation with \(C,D\) gives \(v_p(D(w_i))\ge(l-m)c_i\).
For all other roots \(D(w_i)\) is integral. Including the
factor \(A^m\) gives the asserted divisibility. Thus
\[
                        2^{l-m}\le(2l)^d.
\]

With \(t=l-m>2^{N+1}\), this would require
\(t/(2N-4)\le\log_2(2Nt)\). At \(t=2^{N+1}\) the reverse
weak inequality holds: it is equality at \(N=4\), and the
left side increases by a factor at least \(4/3\) per step
while the right side equals \(N+2+\log_2 N\), increasing by
less than two. The difference of the two sides is strictly
increasing in \(t\ge2^{N+1}\) by differentiation. This
contradicts the strict lower bound and completes the proof.

For bounded independent checks see the
[polynomial test](tools/check_f4_frequencies.py). The proof
of (1) uses no frequency cutoff.
