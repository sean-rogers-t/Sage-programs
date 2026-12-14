# Half-spin angular monodromy from a projective pencil

This is a second proof of the [angular half-spin theorem](E7_ALL_HALF_SPIN.md)
for every \(n\ge4\). We compute the ramification by a differential
on a complete curve and give the cycle lengths at projective infinity.
We also recover the angular variables directly from any generic cycle
completion. Our count uses the same torus presentation and local
conormal as the first proof. It is independent of its pole count
for the critical equation, multiquadratic fiber degree and affine
fundamental group argument.

The numerical degree of the Gaussian cycle problem is a published
input for comparison [in Dinu and Vodička, Theorem 1.3](https://arxiv.org/pdf/2503.02704#page=2).
The arguments below are deductions in these notes. They concern
\(D\log P\) for a half-spin character \(P\), including the D6
angular layer of E7. They make no degree claim for the full
half-spin map \(DP\).

## 1. A general pencil

Set \(m=n-2,\ c=(-m,1,\ldots,1)\) and take the connected torus
\(T=\{t\in(\mathbb C^\times)^{n+1}:t^c=1\}\). Use coordinates
\[
 y_j=t_j+t_j^{-1},\qquad z_j=t_j-t_j^{-1},
 \qquad \tau(t)=-t,\quad \iota(t)=1/t .
\]
As in the angular theorem, the map to \(\mathbb P^n\) is
\(t\mapsto[y_0:\cdots:y_n]\), divided by \(\langle\tau,\iota\rangle\)
on the source. We first work on \(T\) before taking the quotient.
On the open with all \(z_j\ne0\), the log differential into affine
\(y\)-space is diagonal on \(c^\perp\). Projectivizing it gives
critical equation
\[
 R=\sum_j c_j y_j/z_j=0 .
\]
In fact a vector mapping to \(y\) has coordinates \(y_j/z_j\),
and this tests whether it belongs to \(c^\perp\). The determinant
itself equals \(R\) times a unit wherever a nonzero projective
coordinate has been chosen. One can adjoin \(y\) as last column
to the differential in affine space to see this. The equation
has a pole at a general \(t_1=1\), so the map is dominant.
One zero \(z_j\) gives an invertible projective differential
since \(y_j\ne0\) and \(c_j\ne0\). Any two such zeros have
codimension two. The indeterminacy consists of \(2^n\) points
with \(t_j=\pm i\), subject to the one sign relation.

Choose a general projective line \(\ell\), cut out by \(n-1\)
linear forms. Write \(f_k\) for these forms evaluated on \(y\),
and \(C\) for the smooth complete inverse curve before quotient.
Here is a justification of its geometric setup.

* Restrict the map to a dense open in the target on which it
  is finite étale. Successive general hyperplanes there have
  irreducible inverse image by [Poonen–Slavov, Theorem 1.5](https://arxiv.org/pdf/2001.08672#page=2).
  At every step the map to the current projective space is
  dominant with zero-dimensional nonempty fibers and the current
  target dimension is at least two. The theorem bounds the
  dimension of the bad hyperplanes by one.
* Away from the bases the full torus equations \(f_k=0\) give a
  smooth curve. Indeed a general line avoids images of dimension
  at most \(n-2\). Each divisorial exceptional set it meets can
  be tested at general points of components mapping to that
  divisor. There the restriction of the map to each component
  has rank \(n-1\) by separability. Transversality to the line
  then gives \(n-1\) independent differentials. A component
  of the curve confined to the omitted target locus would have
  to lie in one fiber over a general point of such a divisor,
  where all fibers are zero-dimensional by the dimension bound.
* At every base point the differential of \(y\) is injective
  with hyperplane image. The \(n-1\) cuts remain independent
  there, so the curve through the point is smooth with tangent
  line given by the intersection with that hyperplane. Each
  base contributes one point to \(C\).

It remains to supply the ends of this affine complete intersection.
We do this explicitly. In particular the computation below uses no
assumption of transversality along a singular toric compactification.

## 2. All boundary points

If some \(t_j\) has a zero or pole, let \(w_j\) be its signed
pole order, positive for a pole. We have \(c\cdot w=0\). The
largest absolute order \(h\) is the common pole order of all
maximally growing \(y_j\). A smaller absolute order forces a
zero of the corresponding projective coordinate. A general line
has no point with two coordinates zero. Normalize \(w\) first
to be primitive, with \(h\) scaled accordingly. There are two
possibilities.

1. **Balanced.** All \(|w_j|=1\), with \(c\cdot w=0\).
   There are \(2n\) such sign words. The leading direction
   satisfies
   \[
                          \prod_j Y_j^{c_j w_j}=1.
   \]
   This defines an irreducible hypersurface on the projective
   torus since the zero-sum exponent vector is primitive.
   Its projective closure has degree \(n-1\) by summing positive
   exponents. The line meets it transversely in \(n-1\) points
   with nonzero coordinates. There is one curve end per point
   for this choice of \(w\).
2. **One coordinate omitted.** If a positive-index letter is
   omitted, the remaining signed sum with coefficient \(-m\)
   at zero is odd in units of \(h\), so the last coordinate
   cannot have absolute order below \(h\). Thus only zero
   can be omitted. For \(\epsilon\in\{\pm1\}^n\) set
   \[
     a=\sum_{j=1}^n\epsilon_j,\qquad |a|<m,\qquad
     g=\gcd(a,m),\quad b=a/g,\quad h=m/g,\quad
     w=(b,h\epsilon_1,\ldots,h\epsilon_n).
   \]
   The limit is the unique point of the line on \(Y_0=0\).
   There are exactly \(g\) ends for this word, including
   \(g=m\) if \(a=0\).

Here are the multiplicity details. A primitive \(w\) splits
the torus into a radial coordinate \(\rho\) and a complementary
torus. Write \(t_j=\rho^{-w_j}A_j\) in such a splitting. The
leading \(\rho^h f_k\) use the nonzero coordinates
\(A_j^{\operatorname{sgn}w_j}\) at the maximal positions. On
the complementary torus these projective coordinates identify
it with the balanced product locus in case 1. Indeed common
scaling of the \(Y_j\)'s is exactly the radial action. In case
2 they give an étale map of degree \(g\) to the torus in
\(Y_0=0\). To see this choose a projective representative there.
Then \(A_j^{\epsilon_j}=Y_j\) for \(j>0\) leaves \(m\) choices
of \(A_0\) using \(A_0^m=\prod_{j>0}A_j\). Residual scaling
by \(\mu_h\) acts freely on these choices since \((h,b)=1\).
The map is a torus isogeny. Therefore the angular derivative
of the \(n-1\) equations is invertible at every indicated
leading point in both cases. Each has a unique solution arc
with parameter \(\rho\) by the implicit theorem. Conversely
every missing point gives one of these leading points by
taking orders of its torus coordinates. The transverse
parameter really has order one on the normalization since
the local graph is smooth with coordinate \(\rho\).

Write \(B=2n(n-1)\) for the number of balanced ends. In sums
over \(\epsilon\) below keep only the words with \(|a|<m\)
and include both signs. Define the total height
\[
 V=B+\sum_{\epsilon} gh
   =2n(n-1)+(2^n-2n-2)(n-2)=m2^n+4 .
\]
A general linear form in the \(y_j\) has pole degree \(V\).
Its zeros include each base once. Thus the map of curves to
\(\ell\) has degree \(D=V-2^n\). The group generated by
\(\tau,\iota\) acts freely over a general direction, so the
angular degree is
\[
                         N=D/4=1+(n-3)2^{n-2}.
\]

## 3. Ramification from a logarithmic volume form

Take a nonzero invariant torus volume \(\Omega\). Its division
by \(df_1\wedge\cdots\wedge df_{n-1}\) along the curve defines
a differential \(\eta\) regular and nonvanishing on the torus
part, including each base. This notation means solving
\(\Omega=df_1\wedge\cdots\wedge df_{n-1}\wedge\eta\)
in local coordinates, then restricting \(\eta\) to the curve.
At a boundary chart \(\Omega\) has a simple logarithmic pole.
Replacing \(f_k\) by \(\rho^h f_k\) gives an invertible
angular derivative there, so the order of \(\eta\) is
\((n-1)h-1\). Consequently
\[
                2g(C)-2=(n-1)V-B-\sum_{\epsilon}g .
\]
This is adjunction by local coordinates on the curve.

Compute the exceptional indices for \(C\to\ell\).

* At each base \(t^*\), write \(y=sY\), where \(Y\) is a
  local representative of a point of \(\ell\). The product
  relation in logarithms reads
  \(\sum c_j\operatorname{arsinh}(sY_j/z_j^*)=0\).
  Divide by \(s\). The first term is linear in \(Y\), followed
  by \(s^2\) times a nonzero cubic on that hyperplane.
  Indeed in the coordinates \(Y_j/z_j^*\) use \(1,1,-2\)
  at three positive indices and zero elsewhere. The image of
  the base is a general point of the hyperplane, hence index
  two. The involution \(\tau\iota\) fixes this point of \(C\)
  and reverses \(s\).
* At a balanced end write \(y=Y/s\). Then
  \(t_j^{w_j}=(Y_j/s)(1-s^2/Y_j^2+O(s^4))\).
  In the product equation the next coefficient on its leading
  hypersurface is a nonzero multiple of \(\sum c_jw_j/Y_j^2\).
  After making this sum homogeneous of degree zero by multiplying
  by \(Y_0^2\), the Laurent characters are distinct modulo the
  primitive product relation. The transverse order is therefore
  two. The involution \(\tau\) fixes the end and reverses \(s\).
* At an omitted end \(Y_0/Y_1\) has order
  \(e=h-|b|=(m-|a|)/g\). For \(b=0\) the limiting \(y_0\) is
  a unit since the direction is general, by the formula for
  \(A_0^m\) in §2.

Thus Riemann–Hurwitz gives the ramification left on the defined
torus, off the base and boundary, with multiplicity
\[
 \begin{aligned}
 R_{\rm int}
 &= (n-1)V-B-\sum g+2D-2^n-B-\sum g(e-1)\\
 &= (n+1)V-2B-3\cdot 2^n-\sum_{\epsilon}(m-|a|)\\
 &= n V-4n(n-1)-3\cdot2^n
          +2n\binom{n-1}{\lfloor(n-1)/2\rfloor}.
 \end{aligned}
\]
For the last identity first sum over all sign words. By telescoping
\((n-2k)\binom nk=n[\binom{n-1}k-\binom{n-1}{k-1}]\) on
the positive half, the absolute sum is twice the final binomial
times \(n\). Omitting the two words of absolute sum \(n\) adds
four to the sum of \(m-|a|\). The words of absolute sum \(m\)
contribute zero. This proves the formula without any count of
poles of \(R\).

## 4. Which branches did the count detect?

On the torus with all \(z_j\ne0\), the log derivative of \(R\)
is the restriction of \(-4(c_j/z_j^2)_j\) to \(c^\perp\).
Its vanishing forces all \(z_j^2\) equal, a locus of dimension
at most one. Thus every critical component is generically
reduced. Over a general point of any divisorial critical image
its restriction has rank \(n-1\) by separability, making the
one-dimensional kernel transverse. This gives an ordinary fold.
Components with smaller image are missed by \(\ell\).

Furthermore the conormal of a divisorial image is represented
by \(L=(c_j/z_j)_j\). Given a direction \(Y\) and that conormal,
the equations
\[
                   A^2 Y_j^2-B'^2 c_j^2/L_j^2=4
\]
recover the two unknown scale squares uniquely, since rank
one would force all \(y_j^2\) equal. The four sign choices
of \(y,z\) recover exactly the four points permuted by
\(\tau,\iota\), using \(t_j=(y_j+z_j)/2\). This proves
generic uniqueness on the quotient even without irreducibility
of the critical divisor.

For completeness there is a short irreducibility check. Let
\(P_0=t_0^m/\prod_{1\le j\le n-2}t_j\) and
\(C_0=m y_0/z_0-\sum_{1\le j\le n-2}y_j/z_j\).
The last two letters have product \(P_0\). The squares of
their sum and difference are
\[
                     (P_0\pm1)^2-2(P_0^2-1)/C_0 .
\]
At the prime \(P_0=1\) the difference square has a simple zero
and the sum square is four. At \(P_0=-1\) the roles reverse.
On either prime \(C_0\) is generically finite and nonzero.
Indeed letting \(t_1\) approach one gives it a pole while
\(t_2\) solves the product and stays general. Here \(n\ge4\)
is used. Thus the two square classes are independent and
their square roots recover both remaining letters, proving
generic irreducibility over the first \(n-1\) letters. Vertical
components would require \(C_0=0\) and \(P_0^2=1\) simultaneously
to leave a free last letter, a condition of codimension two.
There is no other divisorial critical locus by §1.

Since \(R_{\rm int}>0\) the critical locus has divisorial
image. Its projective degree is \(d_n=R_{\rm int}/4\), the
formula of the angular theorem. It exceeds \(n-1\) already
using \(R_{\rm int}\ge16(n-3)(n+1)-4n(n-2)\). In particular
it is distinct from the hyperplane at infinity, all base
hyperplanes and all balanced products.

On \(C/\langle\tau,\iota\rangle\) the base and balanced
indices have disappeared. Every branch value on the affine
part of the line now has a single transposition. Only the
one point at infinity can have other ramification. The
relation of puncture loops on the sphere expresses its
monodromy in the subgroup generated by the finite branch
loops. Connectedness makes the group's transposition graph
connected, so the line already gives \(S_N\). This proves
full geometric monodromy on the angular problem.

In the fourfold cover a general base hyperplane involves
only the two bases related by sign, since their signs are
determined up to simultaneous reversal. A general balanced
hypersurface involves only the opposite pair of sign words
because the exponents are primitive and fixed up to sign.
Thus each of the two involutions \(\tau\iota,\tau\) occurs
by itself in a single packet. Conjugating by the transitive
action supplies both at each packet. Commuting with the
deck operations puts the group inside the corresponding
wreath product, so equality follows. Dividing by \(\tau\)
gives the asserted independent pair flips on vector letters.

## 5. The omitted inertia on the quotient

One obtains the following addition to the affine description.
At a general point of projective infinity consider unordered
bipartitions of the \(n\) indices into parts of sizes \(k,n-k\),
where \(2\le k\le\lfloor n/2\rfloor\). Each bipartition gives
the following contribution on the \(N\) angular points.
\[
 \boxed{\quad d=\gcd(n-2,k-1)\ \text{cycles of length}\quad
                       \frac{k-1}{d}.\quad}
\]
The number of bipartitions of this size is \(\binom nk\),
halved when \(2k=n\). The remaining
\(\frac n2\binom{n-1}{\lfloor(n-1)/2\rfloor}-2^{n-2}\)
sheets are fixed.

Indeed a bipartition corresponds to a pair \(\{\epsilon,-\epsilon\}\)
of omitted words from §2. Let \(\delta=1\) if \(b\) and \(h\)
are both odd, zero otherwise. Inversion interchanges the two
boundary directions.
Common negation fixes an end exactly when its angular class
is unchanged, equivalently \((-1,\ldots,-1)\) belongs to
the radial subtorus for \(w\). A primitive cocharacter is
injective, so this requires its value at \(-1\) to be that
common sign. Thus the stabilizer has order \(1+\delta\).
There are \(2g\) points before the quotient, with orbits
of size \(4/(1+\delta)\). Divide the local index by the
stabilizer order. Now \(|a|=m-2(k-1)\), so \(g=\gcd(m,2(k-1))\).
If \(m/d\) is odd, \(g=d\) and \(\delta=1\). If it is even,
\(g=2d\) and \(h-|b|\) is odd, so \(\delta=0\).
Thus the orbit count is \(d\) and the index is \((k-1)/d\).
Subtract \(\sum_\epsilon(m-|a|)/4\) from \(N\), using the
binomial sum in §3, to obtain the fixed sheets outside this
list. By §4 there is no other ramification there.

In rank seven the nontrivial part is 35 transpositions.
All indices are one exactly in ranks four through six and
eight. Equivalently each integer from one to \(\lfloor m/2\rfloor\)
must divide \(m\). For odd \(m\ge5\) the last integer fails
this test. For even \(m\ge8\) the penultimate one fails.

## 6. Direct reconstruction of the cycle parameters

Write \(M\) for a symmetric covariance matrix with diagonal
one and with adjacent entries \(r_i\) on the cycle. Suppose
\(K=M^{-1}\) has diagonal \(c_i'\) and edges \(-b_i\), with
other entries zero. Put \(q_i=1+2b_i r_i\). From
\((KM)_{ii}=1\) we have \(c_i'=(q_{i-1}+q_i)/2\).
Eliminating \(M_{i-1,i+1}\) from \((KM)_{i,i\pm1}=0\)
gives
\[
         c_i'(b_{i-1}r_{i-1}-b_i r_i)=b_{i-1}^2-b_i^2 .
\]
Hence \(q_i^2-4b_i^2\) has a single value \(a^2\).

All \(b_i\) and \(a\) are nonzero at **every** completion
of generic standardized data. Indeed on the irreducible
\(2n\)-dimensional family of inverses of invertible symmetric
matrices with cycle support the conditions \(b_i=0\) and
\(q_i^2-4b_i^2 M_{ii} M_{i+1,i+1}=0\) are proper and invariant
under diagonal rescaling. Properness follows by varying the
edge entries of \(K\) and by testing the latter equation at
the identity. Their images in the \(2n\) observed coordinates
cannot be dense. If one occurred for generic standardized
data, arbitrary diagonal rescaling would make its image dense.

Choose one square root \(a\). Set
\(u_i=(q_i-a)/(2b_i)\) and \(v=\prod_i u_i\).
They are nonzero and changing the sign of \(a\) replaces
every \(u_i\) by its reciprocal. Algebra gives
\[
 b_i=\frac{a u_i}{1-u_i^2},\qquad
 q_i=\frac{a(1+u_i^2)}{1-u_i^2},\qquad
 K=a B_0^t \operatorname{diag}(1-u_i^2)^{-1} B_0,\quad
                 (B_0x)_i=x_i-u_i x_{i+1}.
\]
In particular \(u_i^2\ne1\) since \(a\ne0\).
The determinant of \(B_0\) is \(1-v\), necessarily nonzero.
Its inverse has entries \(A_{ij}/(1-v)\), where \(A_{ij}\)
is the forward path product, with \(A_{ii}=1\). The diagonal
of \(M\) now telescopes by
\(\sum_j A_{ij}^2(1-u_j^2)=1-v^2\), giving
\(a=(1+v)/(1-v)\). The relation \(q_i=1+2b_i r_i\) recovers
\[
                      r_i=\frac{u_i+v/u_i}{1+v}.
\]
Conversely the path matrix with entries
\((A_{ij}+v/A_{ij})/(1+v)\) has this inverse \(K\).
Multiplying first by \(B_0\) gives entry
\((1-u_i^2)A_{ji}/(1+v)\), as follows by subtracting
the two consecutive path products. Multiplication by
\(B_0^t\) on the right finishes the identity. This verifies
both directions without counting solutions of the matrix
equations. It also identifies exactly the simultaneous
inversion in that parametrization.

## 7. Reproducible arithmetic cross-check

For a check in small and medium ranks one may apply Riemann–Hurwitz
to the angular quotient in two ways. First compute its genus
from \(C\), whose order-four quotient map ramifies at the
\(2^n\) bases, the \(B\) balanced ends and those omitted ends
with stabilizer two. All these stabilizers have order two, and
the inversion-fixed points \(t_j=\pm1\) are missed by the
general line. Independently compute the genus from the affine
degree and the bipartition formula at infinity. The following
Python check also compares the unsimplified cycle calculation
with that formula. It tests arithmetic consequences of the
proof, without any finite-rank inference for larger \(n\).

~~~python
from collections import Counter
from itertools import product
from math import comb, gcd

for n in range(4, 18):
    m, B = n-2, 2*n*(n-1)
    V, L, fixed = B, B, B + 2**n
    raw = Counter()
    for word in product((1,-1), repeat=n-1):
        a = 1 + sum(word)
        if abs(a) >= m:
            continue
        g = gcd(a,m)
        b, h = a // g, m // g
        stab = 1 + ((b*h) % 2)
        assert (g*stab) % 2 == (h-abs(b)) % stab == 0
        V += 2*g*h
        L += 2*g
        fixed += 2*g*(stab-1)
        raw[(h-abs(b))//stab] += g*stab//2
    profile = Counter()
    for k in range(2, n//2 + 1):
        d = gcd(m,k-1)
        profile[(k-1)//d] += d*comb(n,k)//(1+(2*k == n))
    assert raw == profile
    M = n*comb(n-1,(n-1)//2)
    profile[1] += (2*M-2**n)//4
    N = 1 + (n-3)*2**(n-2)
    assert N == sum(e*k for e,k in profile.items())
    assert 4*N == V-2**n
    branch = n*V + 2*M - 3*2**n - 2*B
    top = (n-1)*V-L
    assert (top-fixed) % 8 == 0
    infinity = sum((e-1)*k for e,k in profile.items())
    assert top-fixed == -8*N + branch + 4*infinity
    assert (infinity == 0) == (n in (4,5,6,8))
~~~
