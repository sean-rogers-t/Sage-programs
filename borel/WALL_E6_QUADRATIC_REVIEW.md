# Independent check of the E6 two-layer argument

The [five-label proof](WALL_FIELD_E6_COMPLETE.md) treats directions
missing node 3 or 4, with the case missing 5 obtained by diagram
symmetry. I checked its new analytic steps and the changes to the
interior-pencil tests. I reran both linked saved-seed checks at
257 and 173 successfully. I also obtained the residual quadratic by
a rank-two determinant identity and checked its geometric
irreducibility at a third prime. This is an internal mathematical
review. It takes the earlier specialization, transport and group
results as inputs. The conclusion for the entire chamber still
allows an unspecified finite set of weights.

## A direct formula for the quadratic

Use the path slots and projected covectors \(X,Z\) of the five-label
proof. On the mirror remove the one vanishing positive root. Keep
all other 35 projected positive roots, with multiplicity, in a list
\(\mathcal B\). The returning vertex omits just the mirror from the
ambient root lines. Its homogeneous scalar is therefore proportional
to \(R=\prod_{\beta\in\mathcal B}\beta(y)^{-1}\). Put
\[
 N=35,\qquad h=\frac{N}{N+1},\qquad
 g=\frac{DR}{R},\qquad H=\frac{D^2R}{R}.
\]
Derivatives here are ordinary derivatives in the linear mirror
coordinates. Write \(x=X/X(y)\), \(z=Z/Z(y)\). The projected pole
scalars are proportional to \(X R\) and \(Z R\), respectively,
so their normalized tangential Hessians satisfy
\[
 L_P=H+gx^t+xg^t,\qquad L_Q=H+gz^t+zg^t .
\]
These formulas ignore constant signs, which cancel on dividing
each Hessian by its own scalar. They apply to both paths.

Let \(\eta=x+uz\). The Euler relation gives
\(H^{-1}g=-y/(N+1)\) and \(g^t H^{-1}g=h\).
Apply the matrix determinant lemma to
\((1+u)H+g\eta^t+\eta g^t\) of size five. After dividing by
\((1+u)^3\det H\), its determinant is
\[
 (1+u+g^tH^{-1}\eta)^2
             -(g^tH^{-1}g)\eta^tH^{-1}\eta
 =h\big[h(1+u)^2-\eta^tH^{-1}\eta\big].
\]
Thus only a binary quadratic form from \(H^{-1}\) is needed.
The linear algebra works in any mirror dimension \(s\), replacing
\((1+u)^3\) by \((1+u)^{s-2}\), when the two pole scalars have
this form. That identity alone supplies no further monodromy result.

### Third prime

Use \(p=1019\). Drop the first path coordinate by the mirror
relation and give the remaining five coordinates in Bourbaki order.
On the mirror \(X\) is the last path root and \(Z\) is the negative
of the first.
Take
\[
 y_A=(137,582,867,821,782),\qquad
 y_B=(64,261,120,507,779).
\]
All denominators used above are units at both points. The bracket
in the last display gives the following table. Coefficients are in
ascending degree.

| Path | Point | Coefficients | Discriminant | Square |
|---|---|---|---:|---|
| 134 | A | 129, 1012, 666 | 815 | no |
| 134 | B | 738, 243, 934 | 193 | yes |
| 345 | A | 375, 118, 52 | 121 | yes |
| 345 | B | 204, 270, 915 | 838 | no |

If the discriminant were square over \(\mathbb C(y)\), its rational
factorization would have even orders at all nonconstant primes,
since characteristic-zero irreducibles stay squarefree over the
algebraic closure. Thus it would be a rational constant times a
rational square. Its ratio at two independent arguments would then
be a rational square. The ratio is a unit at the joint modular point.
The local ring of the polynomial ring over \(\mathbb Z_{(1019)}\)
there is integrally closed, so a putative rational square root
would reduce there. The opposite quadratic characters contradict
this. Both residual quadratics are geometrically irreducible over
the function field with algebraically closed constants.

This short replay uses ordinary Python and SymPy. It reconstructs
the roots by reflections and checks the determinant identity at
three values as a control on normalization. I ran it and obtained
the displayed rows.

~~~python
import sympy as s

p = 1019
C = 2*s.eye(6)
for i,j in [(0,2),(2,3),(1,3),(3,4),(4,5)]:
    C[i,j] = C[j,i] = -1
I = s.eye(6)
roots = [I[:,i] for i in range(6)]
for v in roots:
    for i in range(6):
        t = v - I[:,i]*C[i,:].dot(v)
        if t not in roots:
            roots.append(t)
assert len(roots) == 72
h = 35*pow(36,-1,p) % p
for a,b,c in [(0,2,3),(2,3,4)]:
    def cut(v):
        t = v - v[a]*(I[:,b]+I[:,c])
        t.row_del(a)
        return t
    roots0 = [cut(v) for v in roots if sum(v)>0 and any(cut(v))]
    assert len(roots0) == 35
    for y in ([137,582,867,821,782],[64,261,120,507,779]):
        def norm(v):
            return v*pow(int(v.dot(s.Matrix(y))),-1,p) % p
        D = s.Matrix.hstack(*map(norm,roots0))
        g = -D*s.ones(35,1)
        H = (D*D.T + g*g.T) % p
        x,z = norm(cut(I[:,c])), norm(-cut(I[:,a]))
        B = s.Matrix.hstack(x,z)
        L = B.T*H.inv_mod(p)*B
        f = [(h-L[0,0])%p, (2*h-2*L[0,1])%p, (h-L[1,1])%p]
        d = int((f[1]**2-4*f[0]*f[2])%p)
        assert f[0] and f[2] and d
        for u in [0,1,2]:
            M = (1+u)*H + g*(x+u*z).T + (x+u*z)*g.T
            q = f[0]+u*f[1]+u*u*f[2]
            assert (M.det() - (1+u)**3*H.det()*h*q) % p == 0
        print(f, d, pow(d,(p-1)//2,p))
~~~

## Review of the analytic extension

1. **The residual degree.** At the homogeneous degeneration the
   cubic left after the common powers has relatively prime factors
   of degrees one and two. The irreducible quadratic suffices in
   [the interior proof](WALL_FIELD_INTERIOR.md) §2. A separation
   would force the linear root deforming the Euler root. The norm
   crossing and nonzero first variation exclude that root. The
   power substitution still requires the separate simple zero
   used there. The quadratic computation alone says nothing about
   irreducibility after taking a power in the chord coordinate.

2. **Returning term.** On the two retained coordinates after deleting
   the three off-path coordinates, the log Hessian difference is \(B=-xx^t+zz^t\). The difference of the returning
   and first pole log gradients is \(-x\), so \(B^{-1}(-x)\)
   projects \(y\) to its \(X\)-coordinate along the \(Z\)-coordinate.
   Substitution in the bordered inverse expansion there gives
   \(-4AA'X(y)Z(y)/(2T(y))\) as first-order coefficient, with
   \(T=-AX-A'Z\). It is nonzero at the stated tests for positive
   corrections. The identically zero leading coefficient cannot
   pick up a first-order term from moving the test point.

3. **The metric.** Fix the two activated coordinates \(k,l\).
   Since \(c_b\ne0\) they give coordinates on \(V\). The metric
   there has rank one. A symmetric rank-one matrix over \(\mathbb C\)
   with radical generated by \((n_k,n_l)\) is proportional to
   \((n_l,-n_k)^t(n_l,-n_k)\), an outer product.
   The tested condition \(n_k n_l\ne0\) therefore makes both
   proper nonempty principal minors nonzero. The
   smooth-zero test differentiates the constrained form including
   variation of the basis of \(\ker c\). Thus one may keep its
   determinant zero, first in the identity deformation and then
   in undoing the weighted degeneration. For the latter lift, the
   metric equation at parameter zero is independent of the chord
   phase, whereas the scalar equation has nonzero chord derivative.
   The two implicit equations can be solved simultaneously, and
   the rank and nonzero coordinate conditions persist.

4. **The two scalar coefficients.** Increasing the first endpoint
   label leaves the returning vertex and \(Q\) tied after pole cost.
   Their relative phase exponent is unchanged because these vertices
   place the same highest entry. Increasing the second endpoint
   instead gives the same assertion with \(P\), now using the
   shared lowest entry. On eliminating the returning parameter
   from the old trinomial the new binomial therefore retains a
   nonzero term from the other pole. Both layer scalars are nonzero
   on an open part of the same parametrized patch. This also works
   when both activations increase the same endpoint.

5. **The simultaneous tuning.** On \(V\) each exact exponential
   ratio contributes a nonzero multiple of the corresponding
   coordinate square modulo \(G\). The two adjustable transverse
   leading coefficients are independent, even after the root
   cover, since any nonzero complex constant admits all required
   roots. For diagonal entries \(a,d\) of \(G\), choose these
   multiples as \(a,-d\). Then the determinant after adding
   any multiple of \(G\) is \(-ad\ne0\). The generic multiplicity
   calculation of the interior proof §5 applies with the common
   weighted order replacing its one-node order. At a general nearby point
   the metric is invertible and the two scalar copies have total multiplicity
   two. At the tuned point a putative separate owner of one or both
   copies would have a positive-degree leading polynomial dividing
   this constant. The preservation of its leading coefficient uses
   the extreme pole term and primitive normalization there.

I found no gap in this extension. The two larger implications still
use separate arguments. First, transport uses the inactive interior
of the secured path. Second, in each five-node coordinate subspace
under consideration every four-subset contains at least two ends.
The recursive specialization therefore needs no unproved fourth
direction on these subspaces. This gives no numerical cutoff and
does not decide whether the remaining finite set is empty.
