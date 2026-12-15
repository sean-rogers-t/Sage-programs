# A second angular contact when the first motion is radial

These are project deductions for the
[strict type A comparison](A_STRICT_SESSION.md). The method uses
two ordinary implicit equations, the units of the marked reciprocal
slice and a real bounded chamber in a plane. No parity assumption
on Puiseux denominators enters.

## Conclusions

Work in the [joint velocity test](A_STRICT_ALTERNATE_RADIAL.md),
with \(r=n-1\ge4\), and assume
\[
           c=1,\qquad j=0,\qquad \lambda\cdot w=0 .
\]
Thus the unique motion of largest order has only radial image.
Write \(C\) for the largest order of the angular columns alone,
and \(l\) for its multiplicity.

1. Suppose the full nonconstant variation of
   \(G(\epsilon^C X)\) has order \(C\). Write its leading
   coefficient as \(\nabla H(X)\) with \(H(0)=0\).
   **Then \(\deg H\ge4\).** A more precise obstruction below
   applies even in higher degrees. This conclusion allows
   moving pins and a zero entry of the normal.
2. If \(p=0\) and **every** vector-letter entry of
   \(\lambda\) is nonzero, the stated radial case is
   **impossible**. The order hypothesis in part 1 is automatic
   here, and an alternant calculation gives \(\deg H\le3\).

The proof treats local algebraic families with real ordered
coefficients and the full marked conormal. It does not impose
dominance on the competing point within its real chamber.

## 1. The two variables to eliminate

Use
\[
   g(X)=\epsilon^A\Phi(s\exp X),\qquad G=Dg,\quad J=D^2g(0),
   \qquad K=\lambda^\perp,\quad \pi=\operatorname{pr}_K
\]
in the sum-zero space. The marked target is
\(\lambda+\epsilon Y+O(\epsilon^2)\) after scaling, with
projective normal reducing to \(v\). Its angular first term
\(\bar Y=\pi Y\) belongs to the marked hypersurface \(M\) of
the [primary differential test](A_STRICT_ALTERNATE.md).
The real angular second fundamental form is definite.

We recall the angular reduction in the
[three-jet argument](A_STRICT_ALTERNATE_JETS.md). The claims
needed here before the order calculation are independent of
the pins and of vanishing individual normal entries. Indeed the
column \(\epsilon\dot{\log s}\) has order one and there are
\(r-2\) orders below one in the joint matrix. They come from
the angular columns. Their normalized residues are linearly
independent of \(w\), since otherwise the radial column could
be raised to order greater than one. They belong to \(K\) by
the scalar differentiation \(\lambda\cdot\partial_z\log s
=O(\epsilon)\). We have \(0<C<1\), since at order zero the
residues together with \(w\) are tangent to the singular face
locus of dimension at most \(r-2\).

Let \(T\) be the span of the normalized angular residues of
orders less than \(C\). Put
\[
   E=T^\perp,\quad e=\lambda/\|\lambda\|,\quad
   f=\operatorname{pr}_E w/\|\operatorname{pr}_E w\|,\quad
   L=E\cap\langle e,f\rangle^\perp .
\]
The denominator for \(f\) is nonzero by independence, and
\(\dim L=l\). Use orthonormal coordinates
\(X=Z+xe+yf\) on \(E\), where \(Z\in L\).

Follow the \(l\) angular motions of order \(C\), adding
corrections by slower angular motions as in the primary proof,
so that displacement lies in the frozen \(E\). No radial
motion is added and \(\epsilon\) stays fixed. The displacement
divided by \(\epsilon^C\) is integral and its reduction projects
onto \(L\) with rank \(l\), by the independence from \(w\).
Use its **actual** \(Z\)-projection as parameter by formal
inversion. Write \(x_\epsilon(Z),y_\epsilon(Z)\) for the two
other coordinates. The varying reduced target \(\bar Y'\)
has rank \(l\) in \(\bar Y+(E\cap K)\). Indeed the pairings
of the slow and fast derivatives via the symmetric matrix \(J\)
give perpendicularity to \(T\), which stays fixed as in the
primary proof. The projected normal \(v'_{E\cap K}\) is
generically nonzero by strict curvature. All variations are
through the initial generic marked point.

For now assume the order hypothesis of part 1. At that order
the potential \(H\) has no constant or linear term, is
independent of \(T\), and satisfies
\[
                         (D^2H)(X)w=A\lambda .
\]
These assertions follow by differentiating in the slower
angular directions and in the radial direction, as in the
three-jet argument. They use the scaling \(\epsilon^A\)
of the potential and the constant leading gradient.
The reduced family has \(x=0\) since its displacement is in
\(K\) in residue. Its gradient \(\nabla H\) is zero there,
since \(C<1\). On \(K\), \(H\) is invariant along \(w\)
by the displayed equation. As the family projects onto \(L\)
with full rank and \(H\) vanishes on it, \(H|_K=0\).
Consequently
\[
     H=x\big(\kappa y+q(Z,x)\big),\qquad
      \kappa=A\|\lambda\|/\|\operatorname{pr}_E w\|\ne0 ,
      \qquad Q(Z)=q(Z,0)/\kappa .
      \tag{1}
\]
The reduced family is \(x=0,\ y=-Q(Z)\).

## 2. A polynomial and a pencil of symmetric matrices

Set \(\eta=1-C>0\), and form on \(E\) the potential
\[
    V=\epsilon^{-2C}\big(g(\epsilon^C X)-g(0)
                               -\epsilon^C\lambda\cdot X\big).
\]
Its coefficients are integral, polynomial in the spatial
variables at each order, with reduction \(H\).
On the actual family its gradient is
\(\epsilon^\eta(\operatorname{pr}_E Y'+o(1))\).
Solve the two equations \(V_x=V_y=0\), holding \(Z\) fixed,
about \(x=0,\ y=-Q(Z)\). The limiting Jacobian in the two
variables is
\[
                   \begin{pmatrix} H_{xx}&\kappa\\
                                   \kappa&0\end{pmatrix}.
\]
The determinant is a nonzero constant. Thus the lifted
solutions \(x_0,y_0\) have polynomial coefficients in \(Z\)
by successive substitution. The actual solutions differ
from these by \(O(\epsilon^\eta)\), by the invertible
divided-difference matrix. In particular, putting \(t=f\cdot Y'\),
\[
                 x_\epsilon-x_0
                      =\epsilon^\eta(t/\kappa+o(1)).
\]
The coefficient \(B(Z)=[\epsilon^\eta] V(Z,x_0,y_0)\)
is polynomial. Its gradient is the same coefficient of
\(V_Z(Z,x_0,y_0)\), since the other two partials vanish
there. Now \(H_{Zy}=0,\ H_{Zx}=\kappa\nabla Q\) at the
reduced solution. The angular target is therefore exactly
\[
   \bar Y'=P(Z)+t U(Z),\qquad
   P(Z)=\operatorname{pr}_T\bar Y+\nabla B(Z),\qquad
   U(Z)=f+\nabla Q(Z).
   \tag{2}
\]
In particular \(U\) never vanishes.

The actual conormal equation reduces to
\(D^2H(X)v'=0\) there. The \(x\)-row and \(v'\in K\)
give \(v'\cdot U=0\). Thus \(v'_L\ne0\) generically, by
the preceding nonzero projection to \(E\cap K\).
Differentiating (2) and using \(v'\cdot d\bar Y'=0\) gives
\[
                  (B''(Z)+t Q''(Z))v'_L=0.
                  \tag{3}
\]
Here and below double primes are Hessians.

## 3. Two obstructions for the slope

We claim that **\(\det Q''\) is a nonconstant polynomial**.
If \(\deg H\le3\), then \(\deg Q\le2\) by (1), proving
part 1 from this claim.

Write \(\lambda=\sum_{i=1}^{r} a_i\alpha_i\), \(a_i>0\),
and represent \(P=\sum a_i p_i\alpha_i\),
\(U=\sum a_i u_i\alpha_i\) by the simple root basis.
The \(u_i\) are not all equal since \(U\in K\setminus\{0\}\).
On the marked reciprocal sheet the letters \(W_i\) satisfy
\[
   W_i=p_i+t u_i+T_0,\qquad
   \prod_i W_i^{m_i}=D\ne0,\qquad
   \sum_i m_i/W_i=\sum_i m_i u_i/W_i=0 ,
   \tag{4}
\]
where the \(m_i\) are positive integers proportional to \(a_i\).
Indeed \(W_i=R(v')/(A\alpha_i(v'))\) by the primary formula.
The common summand \(T_0\) allows for projection by \(\pi\).
The two sums vanish by orthogonality of \(v'\) to \(\lambda,U\).
The letters are rational on the general marked sheet because
its normal recovers \([v']\) and \(R(v')=v'\cdot\bar Y'\).

### A nonzero constant determinant

If \(\det Q''\) is a nonzero constant, (3) gives a monic
equation of degree \(l\) in \(t\) after division by that
constant. Over the algebraic closure \(F\) of the angular
coefficient field, \(t\) is integral over \(F[Z]\), of
field degree at most \(l\). All \(W_i\) belong to \(F(Z,t)\)
by rational recovery. That formula holds on the formal
family since it starts at the original generic marked point.
The product in (4) gives a monic equation for \(T_0\) and
then makes the \(W_i\) integral units.

The normalization of projective \(l\)-space in \(F(Z,t)\)
has at most \(l\) divisors above infinity. The divisors of
the \(W_i\) are supported on these. Their multiplicative
rank modulo constants is at most \(l-1\), since a full-rank
subgroup of the divisor lattice on this support contains a
nonzero effective divisor, impossible for a principal divisor
on a projective variety. The kernel on functions consists of
constants by normality and properness. It follows that the
field generated by the letters over \(F\) has transcendence
degree at most \(l-1\), contradicting rank \(l\) of \(\bar Y'\).

### An identically zero determinant

If \(\det Q''=0\), then \(U=f+\nabla Q\) is constant on
an affine line through a general \(Z\). To see this, take a
polynomial relation \(R_0(\nabla Q)=0\) of least degree.
The vector \(b(Z)=\nabla R_0(\nabla Q(Z))\) is generically
nonzero in characteristic zero. By symmetry \(Q''b=0\).
The vector field \(b\) therefore keeps both \(\nabla Q\)
and \(b\) constant along its flow. The flow is \(Z+s b(Z)\)
and the identities hold for all \(s\) by polynomiality.
All of this can be done over the real coefficient field.

Choose a general real point and such a line, with \(s=0\)
at the point. Then the \(u_i\) in (4) are fixed and the
\(p_i=p_i(s)\) polynomial. The use of real points is
justified also for the formal family. The last two equations
of (4) in \((T_0,t)\) have Jacobian
\[
        -\sum_i\frac{m_i}{W_i^2}
                 \binom{1}{u_i}(1,u_i),
\]
negative definite. Hence the formal branch is the unique
implicit lift from its initial pair. The coefficients of the
lift are rational expressions in the finite initial data and
the polynomial coefficients, using just the initial units
and the Jacobian determinant in denominators. Specialize the
algebraic angular data on a real open patch preserving these
nonvanishings and the rank at the origin. The lift is then
real analytic near the origin by the implicit function theorem.
The product identity holds there by equality of Taylor series.
One can move the starting point slightly to ensure \(b\ne0\).

Fix the signs \(\sigma_i\) of the \(W_i\) at the chosen
point. In the \((T_0,t)\)-plane at parameter \(s\) consider
the open chamber
\[
                   \sigma_i(p_i(s)+T_0+t u_i)>0
                       \quad\text{for all }i .
\]
Whenever nonempty it is bounded. Indeed a nonzero recession
direction \((h,k)\) would satisfy \(\sigma_i(h+k u_i)\ge0\),
with at least one strict inequality. At the initial solution
this would contradict
\(\sum_i m_i(h+k u_i)/W_i=0\). The argument depends only
on the fixed directions and signs. It also shows that the
chambers are uniformly bounded on compact parameter intervals,
by dividing any unbounded sequence of points by their norms.

The function \(\sum_i m_i\log(\sigma_i W_i)\) is strictly
concave there by the same Jacobian formula, and tends to
minus infinity at the boundary. Its unique maximizer solves
the two sums in (4). The maximizer is analytic in \(s\)
on each interval of nonempty chambers. On the interval
containing zero the maximum is the constant \(\log|D|\)
by (4) and analytic continuation. There is no finite endpoint
of this interval. Uniform boundedness at such an endpoint
would give a limiting point of a sequence of maximizers.
The constant nonzero product would make every inequality
strict at the limit, so the chamber would stay nonempty
past that endpoint.

For large positive \(s\) the vertices of the closed chamber
are polynomial in \(s\), with fixed indexing. Indeed each
pair of nonparallel boundary lines gives a polynomial
intersection, and feasibility is decided by finitely many
eventual polynomial signs. Average the feasible vertices.
This point is interior, so the signed letters there are
eventually positive polynomials. Their weighted product
is at most \(|D|\) by maximality. Every one must therefore
be constant. Consequently \(p(s)-p(0)\) takes values in
\(\langle\mathbf1,u\rangle\), first on a tail relative to
any other point on that tail, then everywhere by polynomiality.
The optimization problems now all differ by translations
of \((T_0,t)\), so the maximizing letters themselves are
constant along the line. By (4), \(\bar Y'\) is constant
there. This contradicts rank \(l\) at its starting point.

This proves the claim and part 1.

## 4. The unpinned case with no zero normal entry

Now assume \(p=0\) and every \(\lambda_i\ne0\).
The [three-jet argument](A_STRICT_ALTERNATE_JETS.md) proves
the required order \(C\) for the full gradient variation,
and gives \(0<q_0=\nu g(0)\le b_0\), where
\[
                b_0=\max_{j\ge2}
                         \frac{-\nu D^j g(0)}{j-1}.
\]
In fact \(b_0<C\), since every displayed quotient is at
most \((j-2)C/(j-1)\) by the order \(C\) estimate and a
positive maximum is attained. Put
\[
                t_*=C-q_0>0,\qquad D_*=C+t_* .
\]
In particular \(2t_*<D_*<2C\). The ratio
\(g(\epsilon^C X)/g(0)\) has linear term with each
coefficient of order \(t_*\), and higher terms of order
at least \(D_*\).

Use the Weyl numerator matrix of the
[pinned-cycle calculation](A_STRICT_PINNED_CYCLES.md)
at scale \(C\), writing
\[
    M_i=\mu_i+(n+1)/2-i,\quad E_0=(s_j^{M_i})_{ij},\qquad
    B_0=\epsilon^C E_0^{-1}\operatorname{diag}(M_i) E_0 .
\]
Here \(\mu\) is the competing weight in centered coordinates.
The numerator is nonzero at the center since \(g(0)\ne0\).
Its ratio to its central value is
\[
                        W=\det[\exp(X_j B_0)e_j]_j .
\]
The analogous denominator ratio has degree-\(j\) coefficient
of order at least \(jC\) by the unpinned Vandermonde product.
Therefore \(W\) has the same linear order \(t_*\) in each
slot, and all higher terms have order at least \(D_*\).
In degrees at least three the two ratios \(W\) and
\(g(\epsilon^C X)/g(0)\) agree modulo order strictly
greater than \(D_*\).

We prove that every coefficient of \(W\) in degrees
\(\ge4\) has order greater than \(D_*\). Use squarefree
coefficients, which are principal minors of \(B_0\), and put
\(d_i=(B_0)_{ii},\ p_{ij}=(B_0)_{ij}(B_0)_{ji}\).
For opposite triangle products \(R,R'\) on a triple \(i,j,k\),
these minors give
\[
   \nu d_i=t_*,\qquad
   p_{ij}=d_i d_j+O(\epsilon^{D_*}),\qquad
   R+R'=2d_i d_j d_k+O(\epsilon^{D_*}) .
   \tag{5}
\]
The product \(RR'=p_{ij}p_{jk}p_{ki}\) has order \(6t_*\).
Hence each triangle has order at least \(\min(3t_*,D_*)\).

If \(4t_*>D_*\), split a simple cycle of length \(j\ge4\)
along a chord. The shorter cycle products multiply to that
of the original times the pair product of the chord, of order
exactly \(2t_*\). Repeated splitting therefore bounds the
original order below by
\[
               (j-2)\min(3t_*,D_*)-(j-3)2t_*>D_* .
\]
Every product of simple cycles of total length at least four
has order greater than \(D_*\) as well. For the shorter
lengths in such a product use (5) and the triangle bound.
This controls all determinant terms, including repeated
variables, since each exponential column chooses a path from
its permutation row to its index, giving closed walks.

If \(4t_*\le D_*\), divide the triangle sum and product
by \(d_i d_j d_k\) and its square respectively. The two
normalized roots have sum \(2+O(\epsilon^{D_*-3t_*})\)
and product \(1+O(\epsilon^{D_*-2t_*})\). Each is
\(1+O(\epsilon^{(D_*-3t_*)/2})\), by their quadratic
equation. Use a diagonal change of basis to make
\((B_0)_{1j}=d_j\) for \(j\ne1\). The pair and triangle
estimates then give, throughout the matrix,
\[
       B_0=R_0+J_0,\qquad (R_0)_{ij}=d_j,\qquad
       \nu J_0\ge t_*+(D_*-3t_*)/2=C/2 .
\]
This change does not affect \(W\). Since \(\sum_i d_i=0\)
by the centered spectrum, \(R_0^2=0\). In a column expansion
any term of degree at least four using at least two \(J_0\)'s
costs at least \(C+2t_*>D_*\). Otherwise it has at least
three \(R_0\)'s and at most one \(J_0\). A nonzero term
cannot have adjacent \(R_0\)'s in a word, and at most one
column can start on the left with \(R_0\) by rank one.
Thus every \(R_0\) except at most one needs a preceding
\(J_0\), impossible.

This proves the degree bound. At order \(2C=q_0+D_*\)
in the potential it says \(\deg H\le3\), contradicting part 1.

The remaining inputs to this method are genuinely distinct.
With a pin one needs the gradient order at the angular
scale and a degree bound compatible with the denominator.
With a zero entry the pair order in (5) can fail on edges
through that slot and the three-jet lemma itself has an
exception. The general obstruction of §§1–3 is independent
of this last alternant calculation.
