# Separating an adjusted radial velocity at a larger primary scale

These are project deductions for strict \(\mathrm{SL}_n\), \(n\ge5\).
Use the real moving family and actual conormal in the
[joint primary test](A_STRICT_ALTERNATE_RADIAL.md), with
\[
                  c>1,\qquad j=0,\qquad \lambda(w)=0 .
\]
All operations below are in the real ramified series field.
The symbols \(g,G,\epsilon,A,\lambda,Y,p\) have the meanings
of that test. Let \(r=n-1,\ K=\lambda^\perp\) in the sum-zero
space. In particular
\(G(0)=\lambda+\epsilon Y+O(\epsilon^2)\) and
\(D G(0)v_\epsilon=0,\ v_\epsilon=v+O(\epsilon)\).

## Angular parameters alone

Put the \(r-2\) angular velocity columns, at fixed \(\epsilon\),
into the form
\[
       D_i\log s=\epsilon^{C_i}u_i,\qquad
                        C=\max_i C_i
\]
by invertible integral column operations. Here the \(D_i\) are
the resulting derivations and the \(u_i\) have independent
residues. Write the orthogonal splitting
\[
 d=\dot{\log s}=\sum_i a_i u_i+\epsilon^\rho e,\qquad
 e\perp u_i,\quad \nu e=0,\quad
 q=\max_i(C_i-\nu a_i),\quad \dot{\ }=\epsilon\partial_\epsilon.
 \tag{1}
\]
The Gram determinant of the \(u_i\) is a unit by reality,
and \(e\) exists because the full velocity has rank \(r-1\).
The \(a_i\) are integral.

The elementary orders satisfy
\[
 c=1+\rho>C,\qquad 0\le q<1,\qquad
                 \beta=\max(C,\rho+q),
 \tag{2}
\]
where \(\beta\) is the largest order of the
[unscaled matrix](A_STRICT_CONTACT_VELOCITY.md).
Indeed for the joint matrix
\([\,\epsilon d,\epsilon^{C_i}u_i\,]\), the inverse on its
image sends \(u_i\) to the corresponding coordinate vector
times \(\epsilon^{-C_i}\) and sends \(e\) to
\[
       \epsilon^{-\rho}
               (\epsilon^{-1},-\epsilon^{-C_i}a_i)_i .
\]
The \(u_i,e\) form a basis of the saturated image lattice.
The worst pole order is the largest elementary order, as
one sees in Smith bases. The residues after multiplying by
\(\epsilon^c\) must all be purely radial because \(j=0\)
and the angular target columns are independent modulo
\(\lambda\). This proves \(C<c,\ q<1,\ c=1+\rho\).
Thus \(\rho>0\) and some \(a_i\) is a unit since
\(\operatorname{res}d=-w\ne0\). The same inverse with
the first entry \(\epsilon^{-1}\) replaced by \(1\) gives
the last formula. In particular a fastest **unscaled** motion
changes the radial parameter in residue if and only if
\(\beta=\rho\), equivalently \(q=0,\ C\le\rho\).

**Theorem.** There is no such competing family when
\[
                      C>\rho+q,\qquad p<\rho .                 \tag{3}
\]
In particular this includes the unpinned case with a strictly
larger angular order than \(\rho+q\). No assumption on
\(\gamma=\nu g(0)\) is made.

## Determining the order of gradient variation

Put
\[
 \alpha=C-\rho,\qquad q<\alpha<1,\qquad
 R=\dot{\ }-\sum_i\epsilon^{-C_i}a_i D_i,\qquad
 G_C(X)=G(\epsilon^C X).
\]
Then \(R\log s=\epsilon^\rho e\) and \(R\) loses at most
\(q\) in coefficient orders. In particular \(R G_C(0)\)
has order at least \(1-q>0\). Direct differentiation gives
\[
          \partial_e G_C=\epsilon^\alpha
             (R G_C-A G_C-C\,\mathrm{Euler}_X G_C).
 \tag{4}
\]
At zero this shows that the order \(a\) of the nonconstant
variation is at most \(\alpha\). At any nonconstant spatial
degree the right side has order at least \(\alpha+a-q>a\).
The leading variation is a gradient \(\nabla H\), with
\(H\) having neither constant nor linear term. It satisfies
\[
   D^2H\,\bar e=
     \begin{cases}
       0 & a<\alpha,\\
       -A\lambda & a=\alpha ,
     \end{cases}                                               \tag{5}
\]
where the bar denotes residue. For any \(C_i<C\) the identity
\(\partial_{u_i}G_C=\epsilon^{C-C_i}D_i G_C\)
shows that \(H\) is independent of
\(T=\langle\bar u_i:C_i<C\rangle\), using
\(D_iG_C(0)=O(\epsilon)\).

Here \(H\) is harmonic. In the radial Weyl equation, scale
the spatial Laplacian by \(\epsilon^{C-a}\). The drift has
coefficient orders at least \(-p\), since \(C>p\), and
the scaled gradient before extracting the variation has
orders at least \(\min(0,a)\). Thus the drift term tends
to zero by \(C-p>\alpha\ge a\). The scalar term tends to
zero too, since \(g(0)\) is bounded and its nonconstant
terms at this scale have orders at least
\(C+\min(0,a)\). This argument includes negative \(a\).

Let \(l\) be the multiplicity of \(C\), and \(E=T^\perp\),
of dimension \(l+2\). Use the formal flows of the fastest
angular derivations, correcting by slower angular columns
to stay in the fixed plane \(E\), exactly as in
[the angular contact proof](A_STRICT_ALTERNATE_FOLD.md), §1.
No change of \(\epsilon\) occurs. The correction coefficients
on a slower derivation have order at least \(C-C_i>0\)
by projecting its normalized columns onto \(T\).
The residues of the projected fast columns are independent
and perpendicular to \(\bar e\). Hence the reduced displacement
\(X\) after division by \(\epsilon^C\) projects with rank \(l\)
onto \(E\cap\bar e^\perp\), a space of dimension \(l+1\).
On the family \(\nabla H=0\) since \(a<1\).

If \(a<\alpha\), \(H\) is independent of \(\bar e\)
by (5), and thus has a gradient vanishing on a hypersurface
in \(E\cap\bar e^\perp\). The dimension follows from rank
\(l\) and the nonzero gradient polynomial. The irreducible
equation over the real coefficient field divides \(H\)
twice, since its value is constant zero on the formal
family through the origin. This is impossible by the
[real harmonic squarefreeness argument](A_STRICT_ALTERNATE.md).
Thus \(a=\alpha\).

## The normal and the second angular contact

By (5) and (4) we have
\[
   D G(0)e=\epsilon^{-\rho}(-A\lambda+o(1)),\qquad
   D G(0)u_i=O(\epsilon^{1-C_i}).
\]
Symmetry and \(1-C_i>-\rho\) imply \(\bar u_i\in K\)
for every \(i\). These assertions hold generically in the
angular parameters, hence on the formal family. In particular
the reduced displacement lies in \(K\), by integration.
The span \(T\) stays fixed under the flows. Indeed applying
an initial slow derivation to the log displacement gives
order at least \(C\), while the chain rule expresses the
transported slow column by integral combinations of the new
angular columns. The independent normalized slow residues
then give inclusion of the initial slow span in the new one
and equality by dimension. As in the primary test, symmetry
between fast and slow columns implies that the projected
targets \(\bar Y'=\operatorname{pr}_K Y'\) vary in
\[
                 \bar Y+W,\qquad W=K\cap E,\quad\dim W=l+1
\]
with rank \(l\). In fact the orders \(1-C_i\) for slower
columns are larger than \(1-C\), so their residues pair
to zero with the fast target differentials. The angular
columns in the original first target are independent
modulo \(\lambda\). Strict curvature gives that no nonzero
fixed vector of \(W\) is killed by all the moving normals
\(v'\), by the tangent-space argument of
[the primary proof](A_STRICT_ALTERNATE.md).

Suppose first \(\lambda(\bar e)\ne0\). Then
\[
               H_0=H+\frac{A(\lambda X)^2}{2\lambda(\bar e)}
\]
is independent of \(\bar e\) by (5). It is nonzero because
\(H\) is harmonic, and its gradient vanishes on the family.
The same hypersurface argument implies a repeated factor.
Its top degree cannot exceed two because in higher degree
that part would be harmonic with a repeated real factor.
Thus \(H_0\) is a nonzero multiple of the square of a
linear form with vector \(b\in E\cap\bar e^\perp\).
The surviving conormal equation
\(D^2H(X)v'=0\), with \(v'\in K\), now gives \(b\cdot v'=0\).
The projection of \(b\) onto \(W\) is nonzero since
\(\lambda(\bar e)\ne0\). This contradicts strict curvature.

Thus \(\bar e\in K\). On \(K\) equation (5) gives
\(\partial_{\bar e} H=0\). The family projects with full
rank \(l\) onto \(E\cap K\cap\bar e^\perp\).
Since \(H\) vanishes there on the family, independence of
\(T\) gives
\[
                     \lambda(X)\mid H .
\]
In the two-variable calculation of
[the angular contact proof](A_STRICT_ALTERNATE_FOLD.md),
use \(f=\bar e/\|\bar e\|\) for the second direction,
and \(\lambda/\|\lambda\|\) for the first. Their mixed
Hessian coefficient is now \(-A\|\lambda\|/\|\bar e\|\)
by (5), still a nonzero constant. The normalized potential
and remaining order in §2 there become
\[
  V=\epsilon^{-(C+\alpha)}
        (g(\epsilon^C X)-g(0)-\epsilon^C\lambda X),
                  \qquad \eta=1-\alpha>0 .
\]
Then \(V\) has residue \(H\) and gradient
\(\epsilon^\eta(\operatorname{pr}_E Y'+o(1))\)
on the actual family in \(E\). The parameter \(\epsilon\)
stays fixed. Thus the same two implicit equations, projected
marked target of rank \(l\), and surviving conormal give
equations (2)–(4) of that proof, with the new nonzero
mixed coefficient. Its unit and chamber arguments apply
without any dependence on the old numerical value of
\(\eta\). In particular \(\deg H\ge4\).

## Alternant contradiction

If \(\gamma\le\rho\), then \(C-\gamma\ge\alpha\)
and \(C-p>\alpha\). The
[cycle-factor theorem](A_STRICT_CONTACT_CYCLE_FACTOR.md)
excludes the linear divisor of the top form.

If \(\gamma>\rho\), work in the order variable
\(\tau=\epsilon^\alpha\), with displacement order
\(C/\alpha>1\) and gradient variation one.
Then \(0\le t=(C-\min(C,\gamma))/\alpha<1\);
the denominator in its gauge has entries of order at
least \((C-p)/\alpha>1\). The
[quartic comparison](A_STRICT_QUARTIC.md), §§1–2, now applies.
Indeed the gradient error at the initial point has order
\(1/\alpha>1\), so a possible omitted coordinate satisfies
the required order, even after the generic recentering
when \(t=0\). At \(t\ge1/2\) every active chord has pair
cost \(2t<1+t\), eliminating degree at least four.
At \(0<t<1/2\) the rank-one bound eliminates those degrees.
At \(t=0\) the quartic identity excludes the top form with
this linear divisor and all higher terms have higher order.
In every case we have a contradiction, proving the theorem.

The comparison \(C>\rho+q\) was used for the **strict** gain
in (4). When equality holds, the angular derivative there
can act on the leading variation itself. The condition
\(p<\rho\) ensures harmonicity including the quadratic trace.
The argument does not claim either restriction is automatic.
