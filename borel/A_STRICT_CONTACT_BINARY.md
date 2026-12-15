# A two-dimensional harmonic bound at the unscaled radial motion

Keep the real strictly dominant \(\mathrm{SL}_n\) comparison
of [the adjusted radial chart](A_STRICT_CONTACT_ADJUSTED.md),
with \(n\ge5,\ c>1,\ j=0,\ \lambda(w)=0\), and put
\[
                  \beta=\rho+q>C,\qquad p<\rho .
\]
Here \(C\) is the largest angular elementary order,
\(\rho=c-1>0\), \(0\le q<1\), and \(p\) is the largest
positive pin order or zero.

**Theorem.** In the two-plane \(E\) perpendicular to all
the normalized angular residues, the leading gradient
variation at order \(q\) at displacement scale
\(\epsilon^\beta\) has a harmonic potential \(H\) with
\[
               \lambda\in E,\qquad 2\le\deg H\le3.
\]
Its Hessian at zero is invertible on \(E\).
This includes \(q=0\) and any central scalar order \(\gamma\).
It does not by itself exclude the residual curve.

## Order and dimension

Use the notation of (1) in the adjusted chart and
\[
              D_*=\epsilon^q\dot{\ }
                         -\sum_i\epsilon^{q-C_i}a_i D_i .
\]
Then \(D_*\log s=\epsilon^\beta e\) and this derivation
preserves orders, including when \(q=0\). As before
\[
 D G(0)e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
 D G(0)u_i=O(\epsilon^{1-C_i}).
\]
By symmetry all \(\bar u_i\in K=\lambda^\perp\).
Thus \(E=\langle\bar u_i\rangle^\perp\) has dimension
two in the sum-zero space and contains both \(\lambda\)
and \(\bar e\). Also \(w\perp E\) by (1) of the adjusted
chart since \(\rho>0\).

Write \(a\le q\) for the order of nonconstant variation
of \(G(\epsilon^\beta X)\), using the displayed derivative
in direction \(e\). Its leading variation is a gradient
\(\nabla H\) on \(E\) since all the angular orders are
strictly smaller than \(\beta\). In detail the derivative
in direction \(u_i\) is the angular derivative of the
series multiplied by \(\epsilon^{\beta-C_i}\), with
constant spatial term of order at least \(1+\beta-C_i\).
The potential without constant and linear terms is harmonic
by \(\beta-p>q\ge a\) and the scalar radial equation,
as in the adjusted chart.

The formal flow of \(D_*\) displaces the logarithmic point
by order at least \(\beta\). After division by \(\epsilon^\beta\)
its projection to \(E\) has nonzero initial velocity \(\bar e\).
The actual gradient with the original normalization on the
flow is
\[
             (\epsilon'/\epsilon)^{-A}
                      (\lambda+\epsilon' Y'+O((\epsilon')^2)).
\]
It differs from \(\lambda\) by order at least \(q\), also
when \(q=0\). Thus if \(a<q\), \(\nabla H\) would vanish
on a moving curve in \(E\), contradicting harmonic
squarefreeness after subtracting the zero value at the
origin. Equivalently the two partials of a nonconstant
binary harmonic polynomial of degree at least two have
only finitely many common zeros, by writing them in the
two complex isotropic coordinates. Therefore \(a=q\)
and \(D^2H(0)\bar e=-A\lambda\). The nonzero real
trace-zero two-by-two Hessian is invertible. In particular
the surviving conormal at the base point satisfies
\(\operatorname{pr}_E v=0\).

## Binary harmonicity versus the cycle support

Suppose \(d=\deg H\ge4\), and let \(F=H_d\). Write
\(E\) in a real orthonormal frame \((u,v_0)\) and set
\(z_i=u_i+\mathrm i(v_0)_i\) in letter coordinates.
The use of \(u_i\) here is just for a component of \(u\).
Then
\[
                  F(X)=\operatorname{Re}\big(B(z\cdot X)^d\big)
\]
for a nonzero complex constant \(B\) over the ordered
residue field. All active \(z_i\) are nonzero since
\(\lambda\in E\). Two nonzero \(z_i,z_j\) are called
independent when they are nonparallel as real two-vectors.
For an independent pair no two consecutive coefficients
on the two-letter plane can vanish. Indeed after removing
binomial coefficients they have the form
\(\operatorname{Re}(B z_i^{d-m}z_j^m)\). Two consecutive
zeros with nonzero arguments would make their quotient
\(z_j/z_i\) real.

If \(q>0,\ \gamma\le\rho\), the
[large-scalar cycle comparison](A_STRICT_CONTACT_CYCLE_FACTOR.md)
applies with displacement \(\beta\) and variation \(q\).
For \(q=0,\gamma<\beta\), use its order-zero variant instead.
In either case \(F\) is a sum on cycles of length \(d\),
with nonzero squarefree monomial on every selected cycle.
No selected cycle can therefore include a zero \(z_i\).
On a crossing pair among the vertices of a cycle at most
one interior exponent is allowed, and on a low pair only
the two endpoint exponents \(1,d-1\) are possible.
If \(d\ge5\), either condition leaves two consecutive
interior coefficients zero. Thus every pair on the cycle
is parallel. The restriction of \(F\) to that cycle is a
constant times the \(d\)-th power of a linear form with
all coefficients nonzero. An absent interior coefficient
forces that constant to be zero, contrary to the squarefree
coefficient.

For \(d=4\), each crossing adjacent pair has two consecutive
interior exponents missing, so again is parallel and the
entire pair restriction is zero. The low edges form a
matching, so every vertex is incident to a crossing
adjacent pair. Thus every pure coefficient on the cycle
vanishes. Opposite vertices are crossing, and only the
interior exponent two can occur. If those two vectors
were independent, the restriction would be a nonzero
binary harmonic form in an invertible linear frame,
hence squarefree in that frame. It cannot be a multiple
of \(X_i^2X_j^2\). Therefore opposite pairs are also
parallel. The opposite pairs together with a single
crossing adjacent edge connect the cycle, giving the
same contradiction.

## Other scalar orders

For \(q>0,\ \gamma>\rho\), use normalized order variable
\(\epsilon^q\), displacement order \(\beta/q\) and
\(t=(\beta-\min(\beta,\gamma))/q<1\). The denominator
entry orders in its gauge are at least
\((\beta-p)/q>1\), and the central gradient error has
order \(1/q>1\). The [quartic argument](A_STRICT_QUARTIC.md)
excludes higher degrees when \(0<t<1\), by the small
rank-one estimate or the active chord test. When \(t=0\)
its remaining quartic has form (2) there, also after a
generic recentering if necessary. Since \(\partial_w F=0\)
with nonconstant \(w\), the mixed coefficient argument of
§3 there gives zero quartic as well. In this use one
already has \(\partial_w F=0\) from \(w\perp E\).

Finally let \(q=0,\gamma\ge\beta\). At order \(\beta\)
the initial scalar is \(\Gamma+\lambda(X)+H\), a common
nilpotent determinant because \(p<\beta\). The top form
\(F\) satisfies the [row grade condition](A_STRICT_CONTACT_STATIONARY.md),
§5. On any two-letter plane there are at most two monomials.
Take independent active \(z_i,z_j\). Such a pair exists:
the vector components sum to zero, so collinearity on
all but a possible omitted index would imply collinearity
everywhere. For \(d\ge5\) at most two monomials among
\(d+1\) leave two consecutive absent exponents, impossible.

For \(d=4\), the only pattern leaving no two consecutive
missing exponents consists of exponents \(1,3\) both
present, all others absent. Hence the quotient \(z_j/z_i\)
is purely imaginary: its square is real by the vanishing
at exponents \(0,2\), and the pair is independent.
Moreover the initial slot grades at \(i,j\) are equal,
since
\[
                   \{p_i+1,p_j+3\}=\{p_i+3,p_j+1\}.
\]
Take a third active slot \(k\). Its vector must be
parallel to one of the two orthogonal lines by the
same argument on each independent pair. Suppose it is
parallel to \(i\), exchanging \(i,j\) if needed. Then
\(p_k=p_j=p_i\). The term with exponents \(2,1,1\)
on \(i,k,j\) has nonzero coefficient, by expanding the
nonzero term \(X_i^3 X_j\) along the proportional
directions \(z_k,z_i\). But the row grades on these
three slots must be the common initial grade plus
\(3,1,0\) in some order. This is a contradiction.

This proves the degree bound in all scalar regimes.
