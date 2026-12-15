# A curvature bound on the residual shift

This is a project deduction for the [unscaled radial line](A_STRICT_CONTACT_RADIAL_LINE.md)
at \(q=0,\ p<\rho,\ C<\rho=\beta\). Use the
[endpoint calculation](A_STRICT_CONTACT_RADIAL_METRIC.md), in particular
\[
   t=\tau^{-A},\qquad Y_t=t^{1/A-1}(P(t)+h(t)b),\qquad
                 Z_i=P_i(t)+u(t)+h(t)b_i.
\]
Here \(Y_t\) denotes the **projected** first marked output at
the moved parameter. The polynomial \(P\) takes values in the
initial normalized angular span \(U\subset K=\lambda^\perp\).
The vector \(b\) has unit length in \(K\cap U^\perp\).
All directions and coefficients at the starting point may depend
on the general angular parameters \(z\).

Write \(l\) for the multiplicity of the largest fixed-radial
angular order \(C\) and \(T\) for the span of the slower
normalized angular residues. Set
\[
         W=K\cap T^\perp,\qquad B=U\cap T^\perp ,
     \qquad W=B\oplus\mathbb R b,\qquad \dim B=l .
\]
Use the real residue field in place of \(\mathbb R\) if necessary.
The unit normal to the order-\(C\) angular displacements in
\(W\) is \(b\). Denote by \(S:B\to B\) the derivative of
that unit normal, with either consistent choice of orientation.
Let \(L\) be the algebraic closure of the angular coefficient field.

**Theorem.** For the entire moving family,
\[
      2\ \le\ [L(t,u,h):L(t)]=[L(t,h):L(t)]
          \ \le\ \operatorname{rank} S \ \le\ l .
\]
In particular a simple largest angular order is impossible.
So is a locally cylindrical angular hypersurface whose unit
normal has just one independent variation. No sign of the
curvature of that hypersurface is assumed.

## Transport at fixed radial ratio

By the [angular calculation](A_STRICT_CONTACT_SINGULAR.md), (3)–(4),
we have \(C>0\). At the starting parameter choose the
\(l\) fastest angular derivations \(D_j\) so that the
reductions of \(\epsilon^{-C}D_j\log s\) form an
orthonormal basis \(e_j\) of \(B\), subtracting slower
columns with coefficients of positive order as needed.
Complete these to the angular frame with the slower columns.
Write \(\delta_j\) for the reductions of the \(D_j\) on
angular parameters. They are independent since the column
change is integral and invertible.

Take the radial flow in the line proof. Its moved radial
ratio has derivative one in residue, so by formal inversion
of the **full** series use the ratio itself as parameter.
It can be held exactly equal to \(\tau=t^{-1/A}\) while
varying \(z\) at fixed \(t\) near one. In particular
\[
   \log(s'/s)=O(\epsilon^\rho),\qquad
   D_j\log s'=\epsilon^C(e_j+o(1)).
\]
The estimates are coefficientwise in the parameter. The
corresponding equalities for slower derivatives hold with
their original orders and residues. The angular changes at
fixed \(t\) are invertible, starting at the identity. Thus
the normalized spans \(T,U\) at the new point agree with
the old ones. The initial normal \(b\) is still a unit
normal, and the moving marked conormal \(v_t\) belongs to
\(U\) by the [binary Hessian](A_STRICT_CONTACT_BINARY.md).

The columns \(\delta_j Y_t\) belong to \(W\) and
\[
                   e_i\cdot\delta_j Y_t=e_j\cdot\delta_i Y_t .
                                                   \tag{1}
\]
Indeed pair derivatives of the actual output and log point.
The matrix is symmetric by the Hessian. In the pairings
between a slower and a fastest column, divide by the lower
order times the first target scale \(\epsilon\), using the
common radial normalization. The pairing with the slower
residue must vanish. The marked leading coefficient is
constant and \(\tau\) is held fixed. The same comparison
of two fastest columns yields (1).

For clarity the operator \(S\) has columns
\(\operatorname{pr}_B\delta_j b\).
At \(t=1\) use the angular flows corrected to stay in
\(T^\perp\), as in the angular proof cited above. Their
rescaled reduced displacements are an immersion with tangent
\(B\) and moving tangent in the fixed \(W\). At every point
the moved slow span is the same and the moved unit normal
therefore belongs to \(W\). The derivative of the correction
at the start has zero residue because the slower orders
are strictly smaller. Thus the derivatives of this normal
are exactly the \(\delta_j b\) there. Symmetry of \(S\)
also follows by differentiating its orthogonality to the
tangent columns of the immersion.

## Why the characteristic root is simple

Let \(R(t)\) have columns \(\operatorname{pr}_B\delta_j P(t)\).
It is polynomial in \(t\). By (1),
\[
 M(t)=R(t)+h(t) S
       =t^{1-1/A}\left(e_i\cdot\delta_j Y_t\right)_{ij}
\]
is symmetric, so \(R\) is symmetric too. At \(t=1\) the
map \(dY_1\) on the indicated \(l\) parameters is injective.
The vector \(\xi=\operatorname{pr}_B v_1\) is nonzero.
Otherwise \(v_1\in T\) identically at general parameters,
and along the corrected angular family \(T\) is fixed.
Then \(d v_1\cdot dY_1=0\) on these nonzero directions,
contrary to [strict variance](A_STRICT_PARITY.md), (1).
Here and below this is the real definite second fundamental
form of the marked slice, applied to one direction twice.

The image of \(dY_1\) is therefore the full hyperplane
\(W\cap \xi^\perp\). Its projection to \(B\) has rank
\(l-1\), so symmetry gives \(M(1)\xi=0\).
For the variation \(\delta_\xi=\sum \xi_j\delta_j\),
\[
     \delta_\xi Y_1=\kappa b,\qquad \kappa\ne0,
       \qquad
     \delta_\xi v_1\cdot\delta_\xi Y_1
           =-\kappa\,\xi^t S\xi\ne0 .
\]
Indeed differentiate \(v_1\cdot b=0\) and use
\(\delta_\xi b\in B\). This proves that the polynomial
\(\det(R(1)+x S)\) has a simple root at \(h(1)\), by
the adjugate formula at rank \(l-1\).
At varying \(t\), (1) and the conormal in \(U\) still
give \(\det(R(t)+h(t)S)=0\), since the projected
conormal stays nonzero. The nonzero polynomial in \(x\)
has degree at most \(\operatorname{rank} S\).
This proves the upper bound for \(h\).

## Recovering the common shift and the lower bound

The derivatives with respect to all original angular
coordinates of \(P+h b\) at fixed \(t\) belong to
\(L(t,h)\) by separability. Their span in \(K\) has
codimension one by the initial rank, so they recover
the projective normal \([v_t]\) over that field. The
reciprocal letters \(Z_i\) are a common scalar divided
by \(\alpha_i(v_t)\). Pairing \(P+h b\) with \(v_t\)
gives that scalar times \(A\), since the common shift
contributes \(u\lambda\). Thus every \(Z_i\), and
hence \(u\), belongs to \(L(t,h)\).

Suppose \(h\) rational. It is polynomial by endpoint
regularity. Write \(D=\deg P\ge2\). Both shifts have
pole order at most \(D\) relative to \(t\) at infinity
by the endpoint bounds on all letters and independence
of their two coefficient vectors. At any place over
infinity the weight of letters of exponent \(D\) is at
most \((A-1)/D<A/2\). Thus for every pair of such
places some letter has exponent below \(D\) at both.
Its leading coefficient equation fixes the value of
\(t^{-D}u\) there, since \(t^{-D}h\) has fixed limit.
It follows that the leading coefficients of all letters
at this order are identical across the places. Some
coefficient is nonzero by projecting to \(P\).

For this letter the function \(Z_i/t^D\) has no zeros.
At infinity it is a unit, at zero its order is at most
zero, and away from these two fibers it is a unit.
It is therefore constant on the projective model. This
makes \(u\) rational too. All letters would be polynomial
units away from zero, hence monomials. This contradicts
the generic no-subsum condition by the endpoint calculation.
The proof of both bounds is complete.
