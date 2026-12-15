# When the adjusted radial motion fits at the angular scale

These are project deductions in the
[second strict type A comparison](A_STRICT_SECOND_SESSION.md).
Use the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
with \(n\ge7,\ c=1+\rho>1,\ j=0,\ \lambda(w)=0\).
The case considered here is
\[
  0<\rho\le p<C<1+\rho,\qquad q\le\alpha=C-\rho,\qquad
                0<\delta=C-p\le\alpha<1 .
\]
Write \(L=\lambda\cdot X,\ e_x=\lambda/\|\lambda\|\),
\(x=e_x\cdot X,\ K=\lambda^\perp\) in the sum-zero space,
and
\[
   V=\epsilon^{-C}(g(\epsilon^C X)-g(0))-L,\qquad
   B=G(\epsilon^C X)=\lambda+\nabla V,\qquad
   M=D_X B .
\]
Let \(a\) be the least order of a nonconstant term of \(B\).

**Theorem.** A competitor requires the
following jet, with the indicated equalities of coefficients
only through degree three:
\[
 \epsilon^{-p}\big(g(\epsilon^p X)-g(0)\big)
       =L+\tfrac h2 L^2+\tfrac12 L^2 L_1(X)+o(1),          \tag{1}
\]
where \(L_1\) is linear. More precisely either

* \(a<\alpha\), and \(V\) has only multiples of \(x^2\)
  below order \(2\delta\) in degrees at least two, with
  \(x^2\) dividing the order \(2\delta\) term there, or
* \(a=\alpha\), \(2\delta<1\), with \(\pi_K B\)
  of order strictly greater than \(2\delta\).

In the second alternative the cubic term in (1) is a
multiple of \(L^3\). The theorem does not by itself exclude
this pin jet.

## 1. Uniform bounds at this scale

By the [early angular exclusion](A_STRICT_SECOND_EARLY.md)
\[
                    \delta\le a\le\min(\alpha,2\delta).
\]
The linear part of \(V\) has order at least one. Write
\(\gamma=\nu g(0)>0\), allowing infinity. Positivity follows
from boundedness and
\((\dot{\ }-A)g(0)=\dot{\log s}\cdot G(0)=o(1)\).
The radial Weyl equation as in (1) of the
[earlier pin proof](A_STRICT_ALTERNATE_PINS.md)
gives constant Laplacian for each potential coefficient
below \(2\delta\), and affine Laplacian at \(2\delta\).
For the last assertion the possible extra term from
the drift times the first Hessian matters if \(a=\delta\).
In our applications at this endpoint the order-\(\delta\)
potential is a pure quadratic in \(x\), so the product
is constant in the differentiated equation. When
\(a=2\delta\) there is no such extra term.
More precisely the contribution of the differentiated
drift at \(2\delta\) is a nonzero constant vector, since
its pairing with \(\lambda\) is a nonzero sum of squares
on the maximal pins. The scalar eigenvalue in the
differentiated equation has order at least \(2C>2\delta\).

We use the following degree rule. Suppose
\(\delta\le b\le\min(1,2\delta)\), and in degrees at
least two all coefficients of \(V\) below order \(b\)
are pure multiples of \(x^2\). Then if \(H=V_b\) has
degree \(d\ge4\), its top form is harmonic and has the
cycle support required by
[the moving hypersurface proof](A_STRICT_SECOND_GRAPH.md).
In particular \(x\nmid H_d\).

For \(0<\gamma\le p\), put \(t=C-\gamma\ge\delta\).
For \(b>\delta\) use §2 of the
[chord proof](A_STRICT_ALTERNATE_CHORDS.md)
with its \(a=\delta,\ m=b\). The scalar ratio has
linear, quadratic and higher orders at least
\(t,t+\delta,t+b\), respectively. Thus its logarithm
has the required bounds since \(2t\ge b\).
Logarithm and ratio differ strictly beyond \(t+b\)
in degrees at least four. For \(b=\delta\) use instead
the [large scalar rule](A_STRICT_CONTACT_CYCLE_FACTOR.md)
with first variation \(\delta\). These arguments give
the fixed chord distances, the no-reversal on common
four-cycle triples and the linear-factor exclusion,
also with one omitted slot.

For \(\gamma>p\) a degree \(d\ge4\) is impossible.
Decrease the displacement exponent continuously from \(C\)
to \(C-r\) with \(0\le r<\delta\). A term of gradient
degree \(i\ge2\) at order \(b_i\) first meets the bound
\(\delta-r\) when \(b_i-\delta=(i-1)r\). Take the first
such meeting for **degrees at least three**. It exists
at \(r\le(b-\delta)/2\), and all degree-two terms still
have order at least \(\delta-r\), since their original
orders were at least \(b\). Linear terms also satisfy
the bound. The minimum is attained because the original
exponential sum has finitely many frequencies and its
coefficients at scale \(C\) have order growing at least
as \(i C-O(1)\).
Use order unit \(\delta-r\) at that meeting.
The denominator entries have orders at least one, the
initial gradient error has order at least one, and the
scalar parameter in the
[quartic calculation](A_STRICT_QUARTIC.md) is
\((C-r-\min(C-r,\gamma))/(\delta-r)<1\). As in §1 of
[the rank proof](A_STRICT_ROUTE_RANK.md), that calculation
excludes degrees at least four in the potential, including
the case of zero scalar parameter. For this last case
the leading potential is independent of \(w\), since
differentiation of the scaled gradient in the radial
velocity costs \(C-r>\delta-r\) by the radial chain rule.
This proves the degree rule.

## 2. Full motions and the target

Let \(T\) be the span of the normalized slow residues
\(\bar u_i\) with \(C_i<C\), \(E=T^\perp\), \(W=K\cap E\).
Write \(m=\dim W\), so \(m-1\) is the positive multiplicity
of \(C\). Use
\[
       D_*=\epsilon^\alpha\dot{\ }
                  -\sum_i\epsilon^{\alpha-C_i}a_iD_i ,
\]
with the coefficients of the adjusted chart. Since
\(q\le\alpha\) this preserves orders, and
\(D_*\log s=\epsilon^C e\) with \(\bar e\) nonzero and
perpendicular to the \(n-3\) independent angular residues
spanning \(U\). At the initial point
\[
   M e=\epsilon^\alpha(-A\lambda+O(\epsilon^{1-\alpha})),
   \quad M u_i=O(\epsilon^{1+C-C_i}),\quad M v_\epsilon=0.
                                                               \tag{2}
\]
In particular \(U\subset K\) by symmetry. These estimates
hold also at the moved points with the moved columns, up
to units in the scale ratio.

Use the fastest angular motions together with \(D_*\),
correcting by slow motions to stay in the frozen \(E\).
As in [the quadric comparison](A_STRICT_CONTACT_QUADRIC.md),
the resulting displacement divided by \(\epsilon^C\)
has rank \(m\) in reduction. Its leading radial parameter
change is
\[
        r=\epsilon'/\epsilon=1+\epsilon^\alpha R ,
\]
where \(\bar R\) has nonzero derivative. At this displacement
\[
               B=r^{-A}(\lambda+\epsilon rY'+O(\epsilon^2)).
                                                               \tag{3}
\]
The fixed-radial subfamily has rank \(m-1\) in reduction
and its marked angular targets \(\pi_K Y'\) have rank
\(m-1\) in a fixed translate of \(W\), as in the
[adjusted chart](A_STRICT_CONTACT_ADJUSTED.md).
We allow the full family to move off this translate.
When desired we can also use all angular motions without
corrections, scaling each \(D_i\) by \(\epsilon^{C-C_i}\).
Together with \(D_*\) the resulting displacement in the
whole sum-zero space has rank \(n-2\) in reduction.

An order-\(a\) leading potential \(H\) is independent of
\(T\) by
\[
             \partial_{u_i} B=\epsilon^{C-C_i}D_i B
\]
for a slow column, with spatial variables fixed on the
right. This also proves that the first coefficient of
\(\pi_K B\), even if later, is independent of \(T\).
In the latter case its \(T\)-projection may depend on
\(x\). The same argument will be used with \(x\) replaced
by the radial gradient coordinate.

## 3. When the joint motion is transverse to \(K\)

Suppose \(\lambda(\bar e)\ne0\). The reduction of the
\(x\) coordinate of the motion is submersive and the
fixed-radial family lies in \(x=0\) in reduction.
Let \(s\) denote the first coefficient order of the
full projected gradient \(\pi_K B\). It is at most one
by (3). We claim
\[
                               s>2\delta .
\]
In fact for \(s\le2\delta\), all terms of the potential
below \(s\) depend on \(x\) only and have constant
Laplacian, hence are pure quadratics. Thus the degree
rule applies to \(V_s\). All conditions of the
[moving hypersurface theorem](A_STRICT_SECOND_GRAPH.md)
hold. In detail, its (1) follows by taking \(\pi_K v'_\epsilon\)
for the lifted normal since the \(x\) component removed
has order at least one and \(M=O(\epsilon^a)\).
For its hypothesis 3 suppose the reduced displacement
fills an affine hyperplane with normal projecting
nontrivially on \(W\). The angular residues \(U\)
are then the fixed subspace in \(K\) orthogonal to that
projection, including \(T\). To justify this statement
at the starting point, differentiate the corrected motions
and use their ranks. Along the fixed-radial family the
same argument works at a moved point by transport of the
angular frame, as in §1 of
[the early comparison](A_STRICT_SECOND_EARLY.md).
In particular \(v\notin U\) at a general point by
strict angular curvature. This holds throughout a
generic formal neighborhood since the corresponding
minor is a unit there.
The moved \(u_i,v'_\epsilon,e\) now form a basis in
residue by \(\lambda(\bar e)\ne0\). Equation (2) gives
\(\pi_K M=O(\epsilon)\) on the family, as required.
The moving hypersurface theorem gives the contradiction.

For \(s>2\delta\) all potential terms through \(2\delta\)
depend only on \(x\). By (2) necessarily \(a=\alpha\).
Indeed if \(a<\alpha\), \(V_a\) is univariate and its
second derivative vanishes at every reduced point of
the motion by applying the first equation of (2) there.
This is impossible by variation of \(x\). In case
\(a=\alpha=2\delta\), the constant term in \(M e\)
after division by \(\epsilon^\alpha\) is nonzero,
so a quadratic is present even if the cubic is present
at the same order. The Laplacian bound through \(2\delta\)
shows that the last term has degree at most three.
Regrading gives (1) with a pure radial cubic.

## 4. When the joint motion lies in \(K\)

Assume \(\lambda(\bar e)=0\). Now the joint displacement
fills \(W\) in reduction, or fills \(K\) using the full
angular frame. These assertions hold throughout the
motion since the vanishing of the normal component is
an identity at general angular parameters. Use actual
\(Z=\pi_W X_\epsilon\) as local parameters for the
corrected motions in \(E\).

If \(a=\alpha\), then \(V_a|_K=0\) by (3), and its
degree is at most three by §1. Write
\(f(Z)=\partial_x V_a(0,Z)\). Its gradient is affine
with symmetric linear part, nonzero at the origin by
(2), and lies in \(W\) since \(V_a\) is independent
of \(T\). In \(\pi_K B(x,Z)\) the order-\(a\)
coefficient vanishes at \(x=0\) and has \(x\)-derivative
\(\nabla f\) there. The reduced conormal annihilates
this derivative by the exact kernel equation.
The actual \(x_\epsilon(Z)\) has positive order, and
\(\pi_K B(x_\epsilon,Z)=O(\epsilon)\).
Solve successively for \(x_\epsilon\) below order \(1-a\)
as in the [affine slope lemma](A_STRICT_SECOND_PENCIL.md).
The same proof applies to the nonlinear dependence
on \(x\), since the constant term of \(x_\epsilon\)
is prescribed to be zero and every unknown positive
order enters first with coefficient \(\nabla f\).
Those affine components are coprime by normal variation,
as explained there. At order one we therefore have a
polynomial vector plus an unknown scalar times \(\nabla f\),
impossible by the extra-components version of that lemma.

Take \(a<\alpha\). The leading coefficient \(V_a\)
vanishes doubly along \(K\) by (3). If \(a=2\delta\)
this gives (1) immediately by the Laplacian bound
and harmonic squarefreeness. Otherwise \(V_a=\tau x^2/2\)
with \(\tau\ne0\). Set
\[
 b=\min\{2\delta,\ a+1-\alpha,\
              \text{first coefficient order not pure }x^2\},
                 \qquad \theta=b-a .
\]
Thus \(a<b<1\).
Again \(V_b|_K=0\), because every earlier
projected gradient vanishes identically and \(\pi_K B\)
has order at least one on the full motion. By §1,
\(V_b\) has degree at most three.

## 5. Inverting one component

In all spatial variables \(X=x e_x+Z,\ Z\in K\) solve
\[
         B_x=\|\lambda\|+\epsilon^\alpha t,\qquad
         x=\xi(Z,t),\qquad P(Z,t)=\pi_K B(\xi e_x+Z)
\]
with \(B_x\) denoting the component along \(e_x\).
Division by \(\epsilon^a\) gives constant linearization
\(\tau\), so \(\xi=o(1)\) with polynomial coefficients.
By (3) the actual \(t\) is integral with nonconstant
residue \(-A\|\lambda\|\bar R\).
The gradient and angular chain rules give
\[
  P_t=-\epsilon^\alpha(\xi_Z)^t,\qquad P_Z=P_Z^t,\qquad
     \partial_{\pi_K u_i}P=\epsilon^{C-C_i}D_i P .
\]
The last identity follows by differentiating \(B_x\)
at fixed \(t\) to eliminate the \(x\) column. In particular,
writing \(f=\partial_x V_b|_K\), we have
\[
              P_t=\epsilon^{\alpha+\theta}
                     \big(\tau^{-1}\nabla f(Z)+o(1)\big).      \tag{4}
\]
Indeed \(\xi_Z=-M_{xK}/M_{xx}\), with denominator leading
coefficient \(\tau\) at order \(a\), and the numerator
starts at order at least \(b\) since all earlier terms
are pure. Substitute \(\xi=o(1)\) at that order.

Put \(s=\alpha+\theta\le1\). All lower coefficients
of \(P\) vanish. They are independent of \(t\) by (4)
and vanish successively by the full motion over \(K\).
Thus the coefficient \(P_s\) is independent of \(T\)
by the slow-column identity, and its \(T\)-component
depends only on \(t\) by symmetry. Restrict now to
\(Z\in W\) and write
\[
                  P_s=B_0(Z)+tD(Z),\qquad D=\tau^{-1}\nabla f .
\]
This slope is affine with symmetric linear part in \(W\),
and its \(T\)-component is constant. On the actual motion
\(v'_K\cdot P_t=O(\epsilon^{1+\alpha})\) by differentiating
the inverted output and using the actual conormal,
so the marked normal kills \(D\).

At \(s=1\) the affine slope lemma gives a contradiction.
If \(s<1\), \(P_s\) vanishes at the moving \(t\) whose
residue varies. The constant \(T\)-component of \(D\)
is therefore zero. A nonzero \(P_s\) would give the
lower-order lifting contradiction of the same lemma.
So \(D=0\), whence \(x^2\mid V_b\), since \(f\)
vanishes at zero. If \(b<2\delta\) the constant Laplacian
makes \(V_b\) a pure square term, contradicting the
choice of \(b\) and \(s<1\). Thus \(b=2\delta\).
Regrading from \(C\) to \(p\) costs \(\delta\) in
degree two and \(2\delta\) in degree three, proving
(1) and completing the theorem.
