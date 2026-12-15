# The angular order at a quartic contact

This is a project deduction. Work in the setting of
[the higher-height argument](A_WALL_CUBIC.md), \(n\ge6\).
Use the simple-vertex marking \(\lambda\) with at least
two consecutive positive labels and none elsewhere.
When there is just **one** slot outside the vanishing
block require at least three positive labels. The
[one exterior proof](A_WALL_EXTERIOR.md) treats that
configuration separately even for a two-label mark.
Assume a real competitor with at most three odd labels
has a face of multiplicity four at its leading units.

Write \(V\) for the sum-zero space, \(K=\lambda^\perp\),
\(r=n-1\), \(H>A\) for the competing monomial height,
\(\delta=H-A,\ L=1+\delta\). Use
\[
 g(X)=\epsilon^H\Phi(s\exp X),\quad
 J=D^2g(0),\quad T=D^3g(0),\quad
 \kappa=\nu T,\quad F=\operatorname{res} D^4g(0)[X^4]/24 .
\]
We use the minimum entry order for a tensor. The gradient
at zero is \(\epsilon^\delta(\lambda+\epsilon Y+\cdots)\)
and \(Jv_\epsilon=0\). All spatial derivatives are integral.
Use the angular orders \(C_i\) and \(C=\max C_i\) from
the cubic proof. In particular
\[
 D_i\log s=\epsilon^{C_i}u_i,\quad
 Ju_i=\epsilon^{L-C_i}(Y_i+o(1)),\qquad Y_i=\bar D_iY ,
\]
where \(D_i\) is a moving angular frame, \(\bar D_i\)
its residue and the \(\bar u_i\) are independent. Reserve
\(c\) for the largest joint order after adjoining
\(\epsilon\dot{\log s}\) before diagonalization.

**Theorem.** Necessarily
\[
         c>C>\kappa>0,\qquad
              2C+\kappa\le L,\qquad
                 U=\langle\bar u_i\rangle\subset K .           \tag{1}
\]
In particular the cubic at its first nonzero order is
constant under the fastest angular motions.

## 1. The quartic on the marked hyperplane

By [the rectangular tangent theorem](A_STRICT_PARITY_FOUR.md),
§§1–3, and [the parity bound](A_STRICT_PARITY_MULTIPLICITY.md),
there is a single vanishing block. Its two clusters have
sizes \(P,Q\ge2\). The symbol \(P\) here is a cardinality.
The proof of that restriction uses the competing character
alone. In particular the case \(P+Q=5\) is impossible by
the linear interpolation at three exponents of the same
parity in §2 there. The leading quartic \(F\), up to a
nonzero scalar, is exactly (5) of the rectangular proof.
It uses \(P+Q-1\) essential variables, by the nonsingular
Hessian at the pure mean difference. It is squarefree over
the complex numbers by weighted harmonicity and
[the orthogonality argument](A_STRICT_PARITY_CUBIC.md), §1.

We need the following stronger assertion about a section.
\[
      F|_K\text{ is squarefree and uses at least three
                         essential variables}.               \tag{2}
\]
Essential dimension means the dimension modulo translation
directions annihilating the polynomial identically.

Extend to independent letter coordinates by common translation.
If any entry of \(\lambda\) off the active block is nonzero,
projection of \(K\) to the block modulo its diagonal is
surjective, proving (2). Otherwise precisely one slot is
outside, because the marking has at most one zero entry.
All \(P+Q=n-1\) active entries are nonzero, and \(P+Q\ge6\)
by the exclusion of size five. They are not constant on
both clusters, as in this one-exterior case the marking
takes at least four distinct values, including the omitted
zero.

Let \(z\) be the difference of the cluster means and \(x,y\)
their centered coordinates. On \(z=0\), restricting further
to \(K\) puts one nonzero linear constraint on the centered
spaces. Denote this subspace by \(S\), of dimension
\(P+Q-3\). Write \(U_2=x\cdot x,\ W_2=y\cdot y\).
The restriction is proportional to
\[
               (U_2-a W_2)(U_2-b W_2)|_S
\]
with positive \(a,b\) equal exactly when \(P=Q\).
Indeed the two square coefficients in (5) are positive,
the mixed coefficient negative, and the sign of the
discriminant is the sign of
\((PQ-1)^2-(P^2-1)(Q^2-1)=(P-Q)^2\).
Each restricted quadratic has rank at least \(P+Q-4\)
by nondegeneracy before restriction. If \(P\ne Q\)
they cannot share any real linear factor, since that
would force both norms to vanish on a hyperplane of \(S\).
If \(P=Q\) the same conclusion about the absence of
real linear factors of their product follows whenever
\(P+Q\ge8\), by rank.

There is one precaution in size six. For \(P+Q=6\)
the rank lower bound just given is only two. If \(P\ne Q\),
a repeated real linear factor still requires either a
common factor or rank one, both excluded. If \(P=Q=3\),
even a rank-two indefinite restriction of \(U_2-W_2\)
could in principle split. We handle it separately below.

In this last case suppose a repeated real linear factor
exists. Its hyperplane in the active quotient inside \(K\)
has dimension three. It cannot be \(S\), since \(F|_S\)
is nonzero. Its intersection with \(S\) has dimension
two and satisfies \(U_2=W_2\). It is the graph \(y=Bx\)
of a real isometry between the centered planes, since
projection to either one is injective. Thus on the
whole putative hyperplane write \(y=Bx+zb\) for a
fixed centered \(b\). In these coordinates up to scalar
\[
 F=z^4-\tfrac14z^2(U_2+W_2)
       -\tfrac16z\big(\sum x_i^3-\sum y_i^3\big)
                           +\tfrac1{24}(U_2-W_2)^2 .
\]
Since the factor is repeated, the full differential on
this hyperplane must be proportional to the fixed marked
form. Its centered \(x\)-gradient **before** substituting
\(y=Bx+zb\) is
\[
 -\tfrac12 z^2 x-\tfrac12 z\,\operatorname{pr}_{\mathbf1^\perp}
              (x_i^2)_i +\tfrac16(U_2-W_2)x .
\]
After the substitution the coefficient of \(z^2\) equals
\(-(\tfrac12+\|b\|^2/6)x\), which spans the plane as \(x\)
varies. This excludes the last real linear square. In
particular the coefficient of \(z\) alone should not be
used without the centered square term.

To exclude a scalar times a square use the two-letter
test in [the quadric proof](A_STRICT_ANGULAR_QUADRIC.md),
§3. In the present situation all active coefficients
are nonzero and at least one cluster has differing
coefficients. Hence the ratios between the two chosen
coefficients take at least two values. The derivative
in (5) there is nonzero for at least one choice, giving
a smooth zero on \(K\). This excludes a square.
A repeated nonreal linear factor of a real quartic
would require its conjugate as well, hence a square.
This proves squarefreeness.

When \(P\ne Q\), a translation direction annihilating
the product on \(S\) annihilates both factors by degree
in that direction. Thus it annihilates \(U_2+W_2\),
a positive definite form, so the product already uses
\(\dim S\ge3\) variables. When \(P=Q\), the restriction
to \(S\) is a square using at least two variables.
If the whole restriction to \(K\) used only two,
\(S\) would map onto that two-dimensional space and
a linear right inverse would make \(F|_K\) a square
up to scalar. This completes (2).

## 2. The joint fastest columns

All letters here denote actual angular or joint velocities
on the moving real critical family. We verify the extension
of the [cubic joint argument](A_WALL_CUBIC.md), §2.
If the target of the fastest joint columns has positive
rank \(j\) modulo \(\lambda\), then the leading nonconstant
gradient at their displacement scale \(c\ge1\) has
degree at most three by integrality and the quartic
of order zero. If its order is earlier than \(L\) and
it has degree three, the leading potential has a
repeated prime, from the displaced family of codimension
one in the fast plane. Its degree-four part is \(F\).
A repeated prime would give a repeated top factor in
\(F\), impossible. The slow-column argument used in
[the joint comparison](A_STRICT_ALTERNATE_RADIAL.md)
ensures the leading variation only depends on that plane,
so this tests the full \(F\). If the gradient degree is
at most two, the cubic joint argument applies directly.
It includes the case of a radial normal.

At order \(L\) the argument on the critical hypersurface
is independent of pin orders. The gradient polynomial
already has bounded derivative on the whole fast plane
after scaling. If the map on that plane lacks full
generic rank the moving image gives the excluded rational
parametrization. Otherwise apply the
[logarithmic differential estimate](A_STRICT_ROUTE_LOG.md)
to that polynomial map. Its use of the lowering letters
requires only their basis property, the one relation with
all coefficients nonzero on \(K\) and positive rational
heights. If the plane has dimension \(m\), its \(m-1\)
fast columns have \(j=m-1\) or \(j=m-2\). The respective
degree lower bounds are \(m+1\) and \(m\). In particular
a positive \(j\) requires degree three in the only
remaining possibilities, and \(F\) descends to this
plane. But \(F\) uses \(P+Q-1\ge3\) variables.
This rules out \(j=m-1\), and in the other case forces
\(m=3,\ P=Q=2\). In the latter case the plane contains
\(\lambda\) and must equal the essential space of \(F\),
which is supported on the four slots of the active block.
This is impossible since \(\lambda\) has at least
\(n-1\ge5\) nonzero entries.

Thus only a fastest column with purely radial image survives.
The proof of (2) in the cubic argument gives
\[
                 c>C,\qquad U\subset K,\qquad
                                  \eta:=\nu J\le L-c .
\]
By multiplicity \(\kappa>0\), and \(\kappa\le C\) since
differentiating \(T\) in the angular directions gives
\(\epsilon^{C_i} D^4g(0)[u_i,-,-,-]\). At least one
angular residue acts nontrivially on \(F\) by dimension.
Finally strict curvature, by the paired conormal derivative
in §1 of the cubic proof, gives \(2C+\kappa\le L\).

## 3. If \(C=\kappa\)

Assume equality. Put \(B=\langle\bar u_i:C_i<C\rangle\),
\(E=K\cap B^\perp\) and write \(l\) for the number of
indices with \(C_i=C\), so \(\dim E=l+1\).
As in §3 of the cubic proof \(B\) is stable under the
fast residue derivations, \(B,v\) and the \(l\) fast
derivatives of \(v\) span \(K\), and \(v\notin B\).
Set \(T_*=\operatorname{res}\epsilon^{-C}T\),
\(R_*=\operatorname{res}D^4g(0)\). For fast \(a\),
\[
 \bar D_aT_*=R_*[\bar u_a,-,-,-],\qquad
                 \bar D_a R_*=0,\qquad R_*[B,-,-,-]=0 .
\]
The last assertion follows by differentiating \(T\)
in the slower directions and dividing by the corresponding
power of \(\epsilon\).

Whenever \(\eta<2C\), the leading matrix of \(J\)
is constant under these fast residue derivations by
\(D_a J=\epsilon^C T[u_a,-,-]\). It kills \(U,v\)
since \(L\ge3C\). Hence by the spanning assertion
it is a nonzero multiple of \(\lambda\lambda^t\).
On \(K\) use the exact scalar Schur complement \(M\)
in §3 of that proof when \(\eta<2C\), otherwise just
restrict \(J\). The same lifted arguments, reducing to
the inclusion of \(K\), give
\[
     D_i M=\epsilon^{C_i}T[u_i,\widehat{\ -\ },\widehat{\ -\ }].
\]
Here the hats denote the linear lifts perpendicular
to the eliminated coordinate for \(J\), or the identity
when restricting. The scalar complement kills
\(\pi v_\epsilon\) and takes \(\pi u_i\) to the projected
\(Ju_i\) with the corresponding tilt. For the restriction
these assertions hold modulo \(o(\epsilon^{2C})\)
because \(\eta\ge2C\) and the residues lie in \(K\).
Thus \(\nu M\ge 2C\). Indeed any earlier leading
matrix would be constant in the fast directions, kill
\(B,v\), and therefore vanish. Put
\(M_*=\operatorname{res}\epsilon^{-2C}M\). Then
\[
 \begin{split}
 M_*B&=0,\qquad M_*v=0,\qquad T_*[B,K,K]=0,\\
 \bar D_a M_*&=T_*[\bar u_a,-,-]|_{K\times K},\\
 M_*\bar u_a&=
       \begin{cases}
           0 & 3C<L,\\
           \pi Y_a & 3C=L .
       \end{cases}
 \end{split}
\]
Use the displayed derivative for slow indices to get
the claim on \(T_*\).

Integrate on the fast angular flows exactly as in §5 of
the cubic proof. Write \(Z\) for the displacement divided
by \(\epsilon^C\), reduced and projected to \(E\).
It has rank \(l\), and the slow span is unchanged.
The resulting stationary or target equations are
given by the polynomial potential on \(E\)
\[
          V(Z)=\tfrac12 M_*[Z^2]
                 +\tfrac16 T_*[Z^3]+\tfrac1{24}R_*[Z^4].
\]
Indeed \(dT_*'=R_*[dZ,-,-,-]\) on \(E\), then
\(dM_*'=T_*'[dZ,-,-]\) there. The last line of the
matrix display gives \(\nabla V(Z)=0\) if \(3C<L\)
or \(\nabla V(Z)=\pi(Y'-Y)\) if \(3C=L\), with primes
denoting transported data. The omitted slow directions
drop out by the displayed vanishings. The leading part
\(F|_K\) descends unchanged to \(E\).

In the strict inequality case the stationary family
fills a hypersurface. Its equation divides \(V\) twice
since the value on the family equals \(V(0)=0\).
This contradicts squarefreeness in (2). In the equality
case the derivative of the polynomial map along the
family is the transported \(M_*'\) and is killed on
the left by the nonzero projection of \(v'\).
The target has rank \(l\) in the moving parameters
and contains the general point of the reciprocal
hypersurface over the original constants at the start
of the flow. As in §2, a generic rank defect would give
a forbidden rational image, so apply the full angular
rank part of the logarithmic differential estimate.
It requires degree at least \(\dim E+1\ge4\) by (2),
impossible for a cubic map. This proves (1).

## Remaining issue

When \(C>\kappa\) the cubic at order \(\kappa\) no
longer varies at the fastest angular scale. One cannot
replace \(C\) by \(\kappa\) in the preceding integration,
since the output ranks there need not persist. The
proof of (1) does not by itself exclude such a family.
The [first exchange](A_WALL_TRANSFER.md) excludes it.
That note also gives a shorter route using the gradient
fibers of the rectangular quartic.
