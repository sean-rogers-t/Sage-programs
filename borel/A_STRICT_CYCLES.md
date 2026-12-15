# The polynomial at a fast type A contact is a sum over directed cycles

This is a project deduction complementing the
[transverse scale](A_STRICT_TRANSVERSE_SCALE.md). The polynomial
is substantially more constrained than an arbitrary harmonic
polynomial. The theorem uses the alternant itself, works with
arbitrary integral shifted gaps and does not assume reality.
It does not by itself exclude all further contacts.

## A determinant lemma

Over a Puiseux field of characteristic zero write \(\nu\) for
the valuation, \(\tau^h\) for a fixed monomial of value \(h\),
and let \(B\) be an \(n\)-by-\(n\) matrix. Take \(d>0\).
Give the arrow \(i\to j\) cost \(\nu B_{ij}\); a zero entry
means infinite cost. Suppose

* every loop has cost strictly greater than \(d/2\);
* every principal minor of size at least two has order at least \(d\).

Then every simple directed cycle of length at least two has
cost at least \(d\). Moreover on any prescribed subset of at
least two vertices at most one directed cycle through exactly
that subset attains \(d\), up to cyclic rotation.

**Proof.** Induct on the length \(k\), starting with the
two-by-two determinant. On a prescribed set take a cycle of least
cost \(c\) through all its vertices and suppose \(c\le d\).
If another such cycle had the same cost, its union with the first
as a directed multigraph would split first along a shorter cycle.
Use a differing arrow of the second and return along the first.
The residual balanced graph splits into simple cycles. At most one
can have length \(k\). Without a \(k\)-cycle there are at least
three shorter ones, giving cost at least \(3d>2c\). With one,
the cost is at least \(c+2d>2c\) since the remaining \(k\)
edges include the chosen shorter cycle. No loops occur here.
Thus there is a unique minimum. All determinant terms proper
products of disjoint cycles have cost greater than \(d\), counting
fixed points as loops. The minor therefore has order \(c\), giving
the assertions.

## The polynomial

For a simple cycle \(C\) of length \(k\ge2\) with its directed
cyclic order, set
\[
 Z_C(X)=
    \sum_{\varnothing\ne J\subset C}(-1)^{|J|-1}
                \prod_{j\in J}\frac{X_j^{\ell_j(J)}}{\ell_j(J)!},
\]
where \(\ell_j\) counts arrows since the previous selected vertex,
including the arrow arriving at \(j\). A singleton uses length \(k\).
In particular
\(Z_{(i,j)}=(X_i-X_j)^2/2\).
The coefficient of \(\prod_{j\in C}X_j\) is \((-1)^{k-1}\).

Consider the matrix with columns \(\exp(X_j B)e_j\) and the
formal log of its determinant, omitting the linear part. This
series has valuation at least \(d\), and its residue after division
by \(\tau^d\) is
\[
      \sum_{\operatorname{cost}(C)=d}
               \operatorname{res}\left(
                     \tau^{-d}\prod_{i\to j\ \mathrm{in}\ C}B_{ij}
                                 \right)Z_C(X).                 \tag{1}
\]
Indeed in a determinant term each nonconstant column picks a path
of length its monomial degree from the permutation row to that
column index. These concatenate to closed walks. In degree at least
two, a contribution of cost at most \(d\) consists of exactly one
simple cycle, by the lemma. Its nonconstant columns form \(J\);
the associated permutation has the indicated sign. Products in
the log beyond the determinant itself have order greater than \(d\).
This proves (1). In particular **no cancellation** can remove the
squarefree monomial of a contributing cycle.

If every eigenvalue of \(B\) has order greater than \(d/2\)
(in an algebraic closure), for every fixed \(k\) the sum of the
residual coefficients in (1) for cycles of length \(k\) is zero.
Apply the same cost argument to \(\operatorname{tr}B^k\), in
which each cycle occurs \(k\) times. In particular **the degree
is at most \(n-1\)** since a cycle using every vertex would be
unique.

## Application to the transverse scale

Take the notation of the transverse proof, with \(w\cdot\lambda\ne0\)
and \(b>e+2p\) in its ordered group. These are **additional**
hypotheses. Write \(g_0=\operatorname{res}g(0)\);
by the radial identity \(g_0=w\cdot\lambda/A\ne0\).
Here we use \(B\) for a matrix and denote the transverse polynomial
by \(B_{\rm tr}\). Work in \(n\) independent log variables by
using weight representatives of sum zero. A common displacement
acts trivially. Set
\[
 M_i=\mu_i+(n+1)/2-i,\qquad E=(s_j^{M_i})_{ij},
 \qquad B=\tau^b E^{-1}\operatorname{diag}(M_i)E,\quad d=e+b .
\]
We can use compatible fractional powers after a finite lift.
The Weyl numerator matrix \(E\) is invertible since the denominator
is nonzero and \(g(0)\) is a unit.

**Conclusion.** The transverse polynomial is
\(g_0\pi\nabla\) of (1). In particular its degree is at most \(n-2\).
The same conclusion holds at the primary rate before the
\(\delta\) refinement if the primary inequalities are strict.

Indeed the gradient at scale \(\tau^b\) has transverse variation
of order at least \(e\). Its radial variation has the same bound.
To see that, symmetry gives it in all transverse derivatives.
The radial square is then controlled by (3) of the transverse
proof since \(b-p>e\), \(G\) is bounded and \(g\) is bounded.
Consequently the nonlinear terms of \(g(\tau^b X)\) have
order at least \(d\), and passing to its log after removing the
constant changes the residue in those degrees only by \(1/g_0\).
This uses \(2b>d\).

For the Weyl denominator the nonlinear terms of the log have
order at least \(2(b-p)>d\) by the root product formula.
Its linear part has order at least \(b-p>d/2\). It follows that
the Weyl numerator determinant divided by its constant has
linear terms of order greater than \(d/2\) and all higher terms
of order at least \(d\). Left multiplication by \(E^{-1}\)
exhibits this ratio as exactly the matrix determinant above.
The linear terms are the diagonal entries of \(B\), and the
coefficient of each squarefree monomial is the corresponding
principal minor. The determinant lemma applies. The eigenvalues
are \(\tau^b M_i\), so the final degree reduction applies as well.
This proves the conclusion.

## An anisotropic restriction

Suppose in the primary residue that the secondary comparison
selects a further scale in one direction \(t\), as in the
[harmonic coefficient theorem](A_STRICT_PARITY_NEWTON.md).
If \(Q\) there is obtained as the leading scaled normal component
of the primary gradient under an affine change of the source
coordinates, then
\[
                  m+\deg\Sigma \ \le\ n-2 .
\]
Indeed coefficientwise specialization and affine changes cannot
increase total degree. The term of degree \(m\) in \(t\) has
coefficient proportional to \(\Sigma\). In particular a prime
with exponent \(\beta\) in that theorem must satisfy
\((1+\beta)N+\deg\Sigma\le n-2\), with \(N\) divisible by
the reduced denominator of \(\beta\). This is a necessary test,
not a bound on every possible scale near a moving root collision.
