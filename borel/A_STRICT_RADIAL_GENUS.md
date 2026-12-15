# A genus bound from the curvature calculation

Use the [unscaled line](A_STRICT_CONTACT_RADIAL_LINE.md)
with the [quadratic output polynomial](A_STRICT_RADIAL_CUBIC.md)
for \(n\ge7\). Denote by \(C\) the smooth projective curve
of \(L(t,u,h)\) over the algebraic closure \(L\) of the
angular coefficient field. Write \(N=[L(C):L(t)]\)
and \(E=t^*(\infty)\).

**Theorem (project deduction).** The functions
\[
                   V_i=t^2/Z_i,\qquad 1\le i\le n-1,
\]
span the entire degree-\(N\) field over \(L(t)\).
Consequently
\[
                      1\le g(C)\le N-1 .
\]
Here \(N\) is a degree on the residual curve, unrelated to the
number of inverses of the initial Springer map.

## Proof

Use \(B,S,R(t)\) of the [curvature proof](A_STRICT_RADIAL_SHAPE.md).
The angular coordinate \(h\) generates \(L(C)\) over \(L(t)\).
Let \(v\) have simple-root evaluations \(\alpha_i(v)=V_i\).
Thus \(v\) is a rationally scaled marked normal in \(K\),
with \(\xi=\operatorname{pr}_B v\ne0\).
The curvature proof gives
\[
     (R(t)+h S)\xi=0,\qquad \xi^t S\xi\ne0 .
\]
The second assertion follows at \(t=1\) on the initial sheet
and hence as a function. The curves and derivations in the
argument use general angular data, so the coefficients of the
symmetric matrices are in \(L(t)\).

Apply all \(N\) embeddings into a splitting field. For
two different embeddings \(a,b\) the eigenvalues \(h_a,h_b\)
are distinct and subtraction gives
\[
          (h_a-h_b)\xi_a^t S\xi_b=0 .
\]
Each diagonal pairing is nonzero. Thus all projected vectors
are independent. The same holds before projection, so the
matrix with rows \((V_{i,a})_i\) has rank \(N\). This proves
the spanning statement.

The [endpoint bounds](A_STRICT_CONTACT_RADIAL_METRIC.md)
give \(V_i\in H^0(C,\mathcal O(2E))\). At a general finite
fiber \(E'\sim E\) their evaluations have rank \(N\).
For \(\ell(D)=\dim H^0(C,\mathcal O(D))\) it follows that
\[
                 \ell(2E)-\ell(E)=N .
\]
By Riemann–Roch this gives \(\ell(K_C-E)=\ell(K_C-2E)\),
where \(K_C\) denotes a canonical divisor. In fact
\(\ell(K_C-E)=0\). Any differential vanishing along \(E\)
must vanish also along each general \(E'\), since the
subspace vanishing on \(E+E'\) has the same dimension by
linear equivalence. Thus \(\ell(E)=N+1-g\).
As \(1,t\) are independent sections we have \(g\le N-1\).
The [projective trace calculation](A_STRICT_ALTERNATE_RADIAL_TRACE.md)
gives a nonzero regular differential on \(C\), proving the
lower bound.

This bound gives another automatic test in small degree.
It does not bound \(N\) independently of rank. At equality
\(g=N-1\) one has \(\ell(E)=2\) and \(\ell(2E)=N+2\).
