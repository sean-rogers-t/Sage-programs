# Scaling at a competing E7 edge in E8

This is the off-pin argument in the E8 branch comparison. It treats an angular point \(y_0<0\), \(y_0\ne-1\), on the E7 edge of the [D6 fixed plane](E8_D7_EDGE_SESSION.md). Allow arbitrary positive character scales and assume the nonconical branches coincide. Use the real competitor from the [plane proof](E8_D7_EDGE_SESSION.md), retaining the [repeated factor and harmonic boundary lemmas](E8_HARMONIC_BOUNDARY.md). For rational scale ratios one may alternatively use the odd-degree specialization in the latter note. We show that it cannot specialize to this edge point.

The main issue is that angular high multiplicity can coexist with a much larger transverse derivative. The first scaling below detects that derivative. The last part follows **one repeated divisor** through intermediate radii when the first scaling loses angular dependence. The argument uses the actual character, including its Weyl radial differential equation, and makes no assumption of simple ramification at the competing point on the fixed plane.

## At the center of the competing arc

Use \(s\) for a radial log coordinate increasing toward the **finite** chart, a unit Euclidean angular coordinate \(u\) on the highest-root line of the E7, and transverse orthonormal coordinates \(z\) of the D6. Choose \(s\) orthogonal to that E7, scaled so that restricting to the edge chart means \(s\to-\infty\). Passing to this frame from the projected simple letters adjusts the radial variable by a unit power of the angular letter. Take \(x>0\) tending to zero for the magnitude of this new radial variable on the arc, so \(s=\log x\) up to a constant translation. Use Puiseux orders \(\nu x=1\). One may work throughout over the real Puiseux field. For ordinary real choice, take the invariant iterated-field contribution over real Laurent series in the vertex parameter, including conjugation. In more detail one can start over the real constants with real simultaneous sign parameters, take a sign-stable odd-degree factor and successive residues, then a real embedding of the final odd-degree residue over the real Laurent vertex field into its real Puiseux closure. This is the odd-degree argument with real constants replacing rationals. It preserves the equation of the chosen image germ with multiplicity. Signs of the torus letters are held fixed locally. Center the angular variable at the limiting letter and denote the arc itself by \(u=u_c(x), z=0\). In particular \(\dot u_c=o(1)\), where a dot is \(x\,d/dx\).

The selected vertex parameter \(\epsilon\) has order \(r>0\), and the target has pole order \(d=Ar>0\) in \(x\). Let \(L_*\) be the competitor's radial end exponent. We are in the strict case \(d<L_*\). As in the fixed-plane proof, the leading target has nonzero radial component. It has nonzero angular component as well. Indeed a strictly dominant vertex in the B2 plane lies on no chamber wall or root direction.

Use the normalized potential
\[
                 G=x^d\chi_\mu/c_\mu .
\]
For spatial derivatives, keep the displayed scale fixed and differentiate in the original log variables at or near the arc. Its gradient components are written \(S=G_s,\ F_u=G_u,\ Y=\nabla_z G\). When using vector coordinates on the target, these are covector components with their dual frames, so no metric factor enters the pairing. The metric coefficient in the plane Laplacian on the radial coordinate is some fixed \(c_s>0\).

Normalize the moving normal to \(v=\partial_u-k\partial_s\). This is possible since the radial target leads nontrivially. We have \(k=k_0+O(x^r),\ \dot k=O(x^r)\). Write \(K=D_v G=G_u-k S\). A subscript \(c\) on a function denotes evaluation at the arc center. The target and conormal conditions give
\[
          S_c\to S_*\ne0,\quad (G_u)_c\to f_*\ne0,\quad Y_c=0,
          \quad K_c=O(x^r),\quad (D^2G)_c v=0 .
\]
Here \(G_c\) is a unit. Indeed \(\dot G_c-dG_c=S_c+\dot u_c (G_u)_c\), and an unbounded term could not survive this equation. The constant term is \(-S_*/d\). The plane entries of \((D^2 G)_c\) are bounded, by differentiating the two gradient components along the arc and testing also on \(v\), independent of its velocity in the limit.

### The graph equation with its first derivatives removed

On the selected target germ use \(S,Y\) as free coordinates. Call its pulled back equation \(\mathcal L=0\), in the form
\[
 \mathcal L=K-K_c-x^r B_x(S-S_c,Y).
 \tag{1}
\]
Here \(B_x\) is an analytic germ in its two displayed arguments, with Puiseux-integral coefficients (nonnegative order), invariant under the transverse Weyl group. It vanishes to order at least two in those arguments. In particular \(\mathcal L\) has zero first derivative at the center. The occurrence of the competing point over this specific sheet implies a repeated factor through the center, as proved in the [companion lemmas](E8_HARMONIC_BOUNDARY.md). We can restrict to the slice of fixed \(s\) throughout. Nonvanishing of that restriction will also follow below.

The reduction \(B_0\) satisfies
\[
                 B_0(0,Y)=g(Y)-g(0).
 \tag{2}
\]
Up to a common nonzero real multiplier, \(g\) is invariant, analytic on the interior of a bounded Weyl-invariant polytope containing zero and algebraic there. It has a unique minimum at zero, a positive definite Hessian there and tends to positive infinity at every boundary point. In particular the quadratic term of (2) is \(c_0\|Y\|^2\) for some **nonzero** \(c_0\), by irreducibility.

Here is a derivation to specify the branch and exponent. In the selected vertex frame of the [plane proof](E8_D7_EDGE_SESSION.md), take the first plane component divided by its positive end exponent as radial output \(R\), and the ratio of the other divided component to \(R\) minus one as projective departure \(w\). Write \(\xi\) for the transverse outputs divided by \(R\). These auxiliary outputs use the **unscaled** gradient. On the selected critical sheet \(w,\xi\) are local parameters extending to the vertex chart. Indeed the first-layer expansion with projected end exponents \(a,b\), transverse character \(H_0\), orbit sums \(U_0,V_0\) and inverse letters \(x_1,x_2\) gives
\[
 w=X-T+O((x_1,x_2)^2),\qquad
 X=x_1 U_0/a,\quad T=x_2 V_0/b .
\]
The critical equation starts with \(aT+bX\) times the nonvanishing transverse log-character Hessian determinant, up to sign, by taking the Jacobian of the log radial output, departure and transverse ratios. The leading transverse ratio is \(\nabla\log H_0(z)\), locally invertible at zero. Consequently \(X\sim aw/A,\ T\sim-bw/A\) along the sheet, in the sense of first terms with \(\xi\) free. The function \(w^A R\) is analytic and nonzero near the corner, with limit a nonzero real constant times
\[
    H_0(z(\xi))\,U_0(z(\xi))^a V_0(z(\xi))^b,
                  \qquad \nabla\log H_0(z(\xi))=\xi.
 \tag{3}
\]
These computations are the two-variable determinant calculation of the [E6 comparison](E6_JOINT_BRANCH.md), here for D6. In the current fixed frame \(S\) is \(x^d R\) times a linear function of \(w\) nonzero at zero, and the uncentered normal with coefficient \(k_0\) pairs to a nonzero constant times \(x^d Rw\). Also \(\xi\) is \(Y/(x^d R)\). Set \(w=x^r\widetilde w\) and solve the equation for \(w^A R\) for \(\widetilde w\) with \(S,Y\) free. Its derivative in \(\widetilde w\) is nonzero at the chosen finite nonzero root since \(d=Ar\). Thus all these expansions are analytic germs with integral Puiseux coefficients. At \(S=S_c\) the first normal output coefficient is proportional to the \(1/A\)-power of (3) at a fixed nonzero scalar multiple of \(Y\). The real determination is taken locally, absorbing any sign into the common constant. Subtracting the affine tangent term gives (1) since the specified \(k\) kills the linear part. It gives (2) since the transverse linear term vanishes.

The real inverse gradient in (3) runs over the interior of the D6 weight polytope. This follows by strictly positive covariance and minimization of \(\log H_0(z)-\xi\cdot z\), coercive there by the support function bound. The normalized orbit sums have minima at zero by symmetry and positivity, and \(H_0\) grows without bound at infinity and has unique minimum at zero with positive definite Hessian. This proves the stated real properties after composition and scaling. Algebraicity follows because the log gradient and the character sums are Laurent-rational in torus variables on a common lattice, with generically finite inverse by local invertibility. One can realize the real graph on the nonsingular algebraic chart given by the positive transverse torus, this inverse with invertible Jacobian, and the chosen nonzero root.

## A nonzero angular quadratic derivative

The argument uses two facts at the center. Write \(T_G\) for the scalar transverse Hessian of \(G\) at plane points. Then
\[
              (D_v T_G)_c=O(x^r),\qquad
              (K_{uu})_c\longrightarrow C\ne0 .
 \tag{4}
\]
The first follows from the [rank-one curvature test](E8_D7_EDGE_SESSION.md) once \((T_G)_c\) is bounded. In normalized coordinates the transverse derivative of the target normal is \(O(x^r)\) by (1). The test applies to specialization over this particular sheet and uses only vanishing minors. It therefore also applies in the Puiseux coefficient field of the odd-degree construction. Equivalently, the original repeated factor before slicing means the Hessian of (1) has rank at most one at the center. Its transverse block is scalar by symmetry and so must vanish. Directly this gives \((D_v T_G)_c I=x^r (D_Y^2 B_x)(0,0)(T_G)_c^2\). This second proof works also with the singular drift in the addendum. Here are details of the bound and the second assertion.

Use the Weyl radial equation
\[
 (c_s\partial_s^2+\partial_u^2+\mathcal D_z+b\cdot D-\kappa)G=0,
 \qquad
 \mathcal D_z=\Delta_z+2\sum_{\alpha>0,\ \alpha\in D6}
                         \frac{\partial_\alpha}{\alpha(z)}.
 \tag{5}
\]
It follows by applying the constant log Laplacian to the Weyl numerator and denominator. The drift \(b\) is the residual regular part after subtracting the displayed polar D6 terms. In particular the roots outside D6 contribute \(\coth(\alpha/2)\partial_\alpha\), using the actual torus value for the hyperbolic cotangent. All coefficients of \(b\) are bounded and analytic here. Every root with nonzero radial exponent gives a constant in the limit, also to derivative order in bounded displacements. The non-D6 roots of radial exponent zero are those of E7 outside D6. At \(y_0\ne-1\) negative none evaluates to one.

On the plane the transverse Laplacian term including its D6 drift is \(66 T_G\). All remaining terms are bounded at the center as observed above, giving bounded \(T_G\). Differentiate (5) spatially along \(v\), keeping \(k\) fixed, and evaluate at the center. The plane trace of \(D^2 K\) then tends to
\[
                  C=-\lim (D_v b)_c\cdot (DG)_c .
 \tag{6}
\]
Indeed \(K_c\to0,\ (DK)_c=0\), and the transverse term tends to zero by the first part of (4). The only varying limiting plane drift comes from the E7 angular roots. The 32 positive roots of exponent one and one of exponent two are obtained by deleting the D6 subsystem from E7, or by listing roots against the highest root. At \(y_0=-e^t\), its derivative up to a nonzero constant in unit coordinates is
\[
                   8\operatorname{sech}^2(t/2)-\operatorname{csch}^2 t .
\]
In fact take the second derivative of the log Weyl denominator along the angular line, with factors proportional to \(\cosh(t/2)^{32}\sinh t\). Its vanishing would give \(y_0+y_0^{-1}=-17/8\), excluded for an actual angular zero by the [11-adic check](E8_E7_PIN.md). For rational scale ratios there is an independent exclusion by the odd-degree residue argument in the [companion lemmas](E8_HARMONIC_BOUNDARY.md). The angular output \(f_*\ne0\), so \(C\ne0\). Finally differentiate \((D^2G)_c v=0\) along the arc. Each row of the plane Hessian of \(K\) paired with \((1,\dot u_c)\) is \(O(x^r)\), since \(\dot k=O(x^r)\) and the plane Hessian of \(G\) is bounded. Together with its trace limit this gives the second claim in (4).

In particular \(\mathcal L_{uu}\) at the center tends to \(C\), since the two plane derivatives of the normalized map in the angular direction are bounded and the transverse one vanishes there. This checks the generic multiplicity-two hypothesis used for following the same divisor through different scales.

## The two scales

Let \(G_j\) be the homogeneous term of degree \(j\) in the unscaled angular and transverse displacements about the center. Use the smallest order of its coefficients as \(\nu G_j\), ignoring zero terms. All orders are bounded below by \(d-L_*\), from the character expansion. Some order for \(j\ge2\) is negative since the angular leading edge coefficient has finite nonzero multiplicity at least two. The quadratic order is nonnegative by boundedness of the plane and transverse Hessian.

Set
\[
 q=\max_{j\ge2}\frac{-\nu G_j}{j-1}>0,\qquad
 \gamma(\beta)=\min_{j\ge2}\{\nu G_j+(j-1)\beta\}.
\]
At radius \(\delta=x^\beta,\ \beta\ge q\), write the angular displacement as \(\delta U\), the transverse one as \(\delta Z\). Here \(U\) is scalar. Nonconstant gradient terms first have order \(\gamma=\gamma(\beta)\ge0\), zero at \(\beta=q\). If \(2q>r\), define \(p>q\) by
\[
                       2p=r+2\gamma(p).
\]
There is a unique such \(p\). Indeed \(\gamma(\beta)-\beta\) is strictly increasing while negative, since the quadratic order is nonnegative and only finitely many terms can attain the minimum. Eventually it reaches at least zero. Use only \(\beta=q\) when \(2q\le r\), and otherwise \(q\le\beta\le p\). In all these cases \(\gamma<\beta\). We take rational scales, clearing denominators as necessary.

In these scaled variables retain the symbols \(G,S,K,Y,\mathcal L\) for the evaluated functions. All order comparisons of series may be read coefficient by coefficient. There are only finitely many terms up to any specified order before applying the target graph. At the largest radius \(\beta=q\) its composition is in a power series ring over the valuation ring since the centered inputs have zero constant term in the spatial variables. Its reduction there is analytic.

### Derivative estimates during scaling

The degree at least two terms of \(G\) begin with
\[
                     x^{\beta+\gamma}P(U,Z)
\]
for a nonzero real polynomial \(P\) with no constant or linear terms. It is harmonic for
\(\mathcal D=\partial_U^2+\mathcal D_Z\).
For precision, the potentially troublesome radial derivative on a normalized potential is given by
\[
 S=(\dot{\ }-d-\beta E)G-\dot u_c\,\delta^{-1}\partial_U G ,
 \tag{7}
\]
where the dot now holds \(U,Z\) fixed and \(E\) is their Euler operator. The second radial derivative uses the same operator on \(S\). Thus
\[
       S-S_c=O(\delta)+o(x^\gamma),\qquad
       \delta^2 G_{ss}=O(\delta^2)+o(x^{\beta+\gamma}).
\]
Here \(G_{ss}\) means the original spatial derivative evaluated on the scale. In particular the whole gradient is bounded. Equation (5) multiplied by \(\delta^2\) gives the stated harmonicity. The singular D6 part is exactly homogeneous and acts on invariant Taylor polynomials with no denominators remaining.

Write \(j\) for the initial order of \(K-K_c\). It is finite, with
\[
                 \gamma\le j\le2\beta
\]
by (4) and (7). Its leading polynomial is \(\mathcal D\)-harmonic if \(j<2\beta\). To see this, differentiate (5) along \(v\) to obtain the same operator on \(K\) with extra right side \(-(D_v b)\cdot DG\). This is bounded. For clarity, the second radial derivative on \(K\) here keeps the value of \(k\) fixed. In (7) one adds \(\dot k S\) for the first radial derivative of \(K\), and uses the product rule
\[
      M(f(x)S)=\dot f S+fMS,\qquad
      M=\dot{\ }-d-\beta E-\dot u_c\delta^{-1}\partial_U .
\]
Accordingly the exact corrections to \(M^2K\) are just \(\ddot k S+2\dot k G_{ss}\). To bound them more sharply use \(G_u=K+k S\) in (7). After subtracting center values this gives
\[
            (1+k\dot u_c)(S-S_c)
                 =O(\delta)-\dot u_c(K-K_c).
\]
Consequently \(G_{ss}=O(1)+o(x^j/\delta)\). Applying the formula for \(M\) to \(K\) now gives
\[
 \delta^2 K_{ss}=o(x^j)+o(\delta^2),\qquad
 \delta^2 b\cdot DK=o(x^j)+o(\delta^2).
\]
For the first estimate each second angular differentiation inside \(M^2\) is multiplied by \(\dot u_c^2\delta^{-2}\), and center terms are \(O(x^r)\). This proves the harmonicity assertion for \(j<2\beta\).

Let
\[
                       m_\beta=\min\{2\beta,r+2\gamma\}.
\]
We claim \(j\ge m_\beta\). Otherwise (1) and the centered quadratic graph bound show that the first nonzero reduction of \(\mathcal L\) is that same harmonic polynomial. But it has a repeated factor through zero by the choice of the competitor and the scaling lemma. A nonzero harmonic polynomial cannot have a square factor, by its highest homogeneous term and weighted orthogonality as in the [companion proof](E8_HARMONIC_BOUNDARY.md). This proves the claim.

In particular \(j>\gamma\). By (7) the contribution at order \(\gamma\) of \(K-K_c\) would be \(\partial_U P\), so \(P=H(Z)\) is purely transverse. This is where just looking at the leading harmonic obstruction runs out of force. We have
\[
       Y=x^\gamma \nabla H(Z)+o(x^\gamma),\qquad
       S-S_c=o(x^\gamma).
\]
Let \(Q\) be the coefficient at \(m_\beta\) in \(K-K_c\), possibly zero. If \(m_\beta<2\beta\), it is harmonic. If \(m_\beta=2\beta\), it satisfies
\[
                        \mathcal D Q=C,\qquad Q_{UU}(0)=C\ne0 .
\]
Indeed the preceding derivative estimates leave only the right side \(-(D_v b)\cdot DG\) in the limit. Even at \(\gamma=0\) this is the same constant (6). The limiting \(D_v b\) has zero transverse projection by symmetry at the angular center, and the two plane outputs have constant limits. The second equality is (4).


## The main radius

Return to \(\beta=q\). At this scale \(\gamma=0\) and \(B_x(S-S_c,Y)\) reduces to
\[
                  b_*(Z)=g(\nabla H(Z))-g(0).
\]
This analytic germ cannot be polynomial. Indeed equality with a polynomial would continue over the connected component of the inverse image of the open polytope containing zero and contradict divergence at its boundary, as in the harmonic boundary lemmas. This component is proper since the polynomial map \(\nabla H\) is nonconstant.

**Case \(2q<r\).** After division by \(x^{2q}\), the first reduction of \(\mathcal L\) is \(Q\) with \(\mathcal D Q=C\ne0\) and \(Q_{UU}(0)=C\). A degree greater than two would give a highest harmonic homogeneous term with a square factor, impossible. Hence \(Q=C U^2/2\). Indeed there is no linear term by centering and an invariant quadratic with a square factor and this nonzero \(UU\) derivative has exactly this form. Apply formal implicit elimination to \(\partial_U(\mathcal L/x^{2q})=0\). The unique solution \(U=W(Z)\) reduces to zero. Along it \(\mathcal L=0\) identically. For instance over the Puiseux field the repeated factor through the origin divides the derivative, which has a simple linear term in \(U\). All lower powers through **strictly before** order \(r-2q\) in the elimination have polynomial coefficients in \(Z\). Indeed before this order only \(K-K_c\) enters, with finite-degree coefficients at each order, and implicit recursion divides only by \(C\). At order \(r-2q\) in the original equation divided by \(x^{2q}\), the same is true apart from \(-b_*(Z)\). The new coefficient of \(W\) cannot enter there since the leading expression has derivative zero at \(U=0\). This would make \(b_*\) polynomial, impossible.

**Case \(2q\ge r\) when \(Q\) depends on \(U\).** The first reduction after division by \(x^r\) is
\[
                         Q(U,Z)-b_*(Z).
 \tag{8}
\]
The highest positive \(U\)-coefficient of \(Q\) is transverse harmonic, since \(\mathcal D Q\) is zero or constant. The repeated formal factor forces a critical-value identity. Indeed if the resultant in \(U\) of (8) and its derivative is nonzero, every repeated formal prime divides this power series in \(Z\) alone by the resultant combination. Such a prime is, up to a unit, independent of \(U\) since adjoining a formal variable keeps a prime of the coefficient power series ring prime. Thus its square divides the highest coefficient, impossible by harmonicity. The resultant must vanish. The [harmonic critical-value obstruction](E8_HARMONIC_BOUNDARY.md) excludes just that identity. This treats in particular \(2q=r\), where the \(UU\) coefficient is nonzero.

**Remaining case.** We have \(2q>r\) and at \(\beta=q\) the first reduction (8) depends on \(Z\) only, with \(Q\) harmonic. A repeated factor alone would not now give a critical-value identity. We will show that (8) has a repeated formal factor whose **lowest homogeneous term takes both signs on the real space**. The last sign argument of the [harmonic boundary proof](E8_HARMONIC_BOUNDARY.md) then excludes (8), using (2). To match its normalization divide by the common real multiplier so the convexity at the minimum has the positive sign, and absorb the constant into the harmonic \(Q\).

## Carrying real sign information from smaller radii

For \(q<\beta\le p\), \(\gamma>0\) and \(r+2\gamma\le2\beta\). At such a radius the first reduction of \(\mathcal L\), after division by \(x^{r+2\gamma}\), is the polynomial
\[
                  Q(U,Z)-c_0\|\nabla H(Z)\|^2.
 \tag{9}
\]
Here \(H,Q\) depend on the scale. Formula (9) uses the centered expansion in (1) and \(S-S_c=o(x^\gamma)\). It is nonzero since the Laplacian of the squared gradient is nonconstant, whereas \(\mathcal D Q\) is zero or constant. Indeed \(H\) has degree greater than two since \(\gamma<\beta\) and the center Hessian is bounded. Lift the radial harmonic polynomial \(H\) to the compact Lie algebra as in the harmonic boundary proof. There the Laplacian of the squared gradient is twice the squared norm of its Hessian. The gradient restricts to \(\nabla H\) on the Cartan by invariance, first at regular points and then by continuity.

Choose the compatible repeated divisor of the [companion proof](E8_HARMONIC_BOUNDARY.md) once at \(\beta=q\), with reductions \(D_\beta\) for \(q\le\beta\le p\). Explicitly use the real maximal square divisor, meaning \(D\) with \(D^2\) the square part up to units in the power series ring over the valuation ring after a common Puiseux extension. It has identically zero constant term in the spatial variables. Choose a Weyl-invariant representative as in the companion proof, averaging after the unit comparison. Every initial form is taken after dividing out its scalar order. Indeed the square root of the square part is preserved up to a unit. Comparison on its generic nonzero linear \(U\) coefficient, forced by \(\mathcal L_{uu}\ne0\), makes the transformation unit have constant spatial coefficient one. As the companion proof explains, \(D_q\) is a nonunit formal divisor, and for \(\beta>q\) the \(D_\beta\) are nonconstant polynomials with square dividing (9). There are only finitely many changes of initial form between these radii. In decreasing \(\beta\), the highest homogeneous part at a transition becomes the lowest at the next one, up to nonzero scalar. This follows directly by minimizing coefficient order plus degree times \(\beta-q\). It applies also at the final formal \(D_q\) by taking its lowest degree.

If \(Q\) in (9) depends on \(U\), then \(D_\beta\) divides \(\partial_U Q\), a nonzero harmonic polynomial. Consequently the highest homogeneous part of \(D_\beta\) takes both real signs. Indeed it divides the highest homogeneous part of that harmonic polynomial. A sign-definite nonconstant real divisor is excluded by exactly the sphere orthogonality proof excluding a square, integrating against the lower-degree quotient with the radial weight. **This starts the argument at \(\beta=p\)** since there \(Q_{UU}(0)\ne0\). It restarts it at any other transition with \(U\)-dependence.

Otherwise (9) is independent of \(U\), \(D_\beta\) is a polynomial in \(Z\), and \(Q\) is transverse harmonic since \(\beta<p\). At a transition the lowest homogeneous part of \(D_\beta\) already takes both signs. We claim the same of its highest part. Here is the proof.

Lift \(D_\beta,H,Q/c_0\) by invariant restriction to polynomials \(D',H',Q'\) on the compact real Lie algebra. These lifts preserve degrees and signs, and \(H',Q'\) are harmonic. Write \(Y'=\nabla H'\), a vector of harmonic polynomials. On every zero of \(D'\) one has
\[
              Q'=\|Y'\|^2,\qquad
                 \nabla (Q'-\|Y'\|^2)=0,
\]
because the square divisibility lifts as well. The polynomial \(D'\) changes sign. If its highest part had constant weak sign, let \(E\) be the nonempty open set where it is \(D'\) itself that has the opposite strict sign. The volume fraction of \(E\) in balls centered at zero would tend to zero by rescaling and ignoring the null set of the leading form.

For each affine supporting function \(\ell\) of the squared norm, \(\ell(Y')-Q'\) is harmonic and nonpositive on the boundary of \(E\). Take its positive part on \(E\), extended by zero outside. This is a nonnegative subharmonic function of polynomial growth. The ball mean inequality at radii \(R/2\) about points of the centered \(R/2\) ball bounds its supremum there by the centered radius-\(R\) supremum times \(2^N\) times the volume fraction, in ambient dimension \(N\). Iterating as the fraction tends to zero contradicts polynomial growth unless the function vanishes everywhere. Taking all \(\ell\) gives \(Q'\ge\|Y'\|^2\) throughout \(E\).

Now \(Q'-\|Y'\|^2\) is superharmonic. It is nonconstant on every open set since \(\|\nabla Y'\|^2\) is not identically zero. It must therefore be positive in \(E\). At a boundary point tangent to an interior ball the Hopf lemma contradicts the zero gradient. Such a point exists by taking a point inside \(E\) and a nearest point in its nonempty closed complement, so no smoothness assertion about the full zero locus is needed. This proves the claim.

Induction through the finite transitions now gives the required sign change of the lowest part of \(D_q\). Since the square of this divisor divides a series in \(Z\) alone, its lowest part is independent of \(U\). One can take the divisor itself independent of \(U\) by formal prime factorization as in the resultant argument, changing only a unit. This completes the reduction to the final harmonic sign obstruction.

## What the scale argument uses

The successive tests serve different purposes. Curvature and the radial equation give a nonzero local angular quadratic derivative. At an intermediate radius it supplies harmonic divisors with sign-changing leading forms. Centering removes linear graph terms and the rank-one critical comparison retains an actual repeated divisor at every radius. This lets real sign information survive even when the final reduced graph equation has lost the angular variable. The proof of that last real obstruction in the companion note uses more than just counting dimensions.

All scaling arguments are local deductions. The nonzero drift derivative, the real fold graph with its polytope coefficient, the odd specialization and the compatible-divisor and real boundary lemmas are inputs. A different edge may lose any of these properties. A point where the residual Weyl denominator vanishes requires a change to the differential estimates, as detailed below.


## Addendum. The same method at the pin

There is a second way to check the [negative pin exclusion](E8_E7_PIN.md). It changes the scale to account for one extra radial reflection wall. It uses no label-specific pin order computation. Also the regular case above works directly on a D7 edge, even at its negative pin, because the D7 vector angular powers on the roots outside D6 are only \(\pm1\). There the limiting drift derivative in (6) is a nonzero positive multiple of \(\operatorname{sech}^2(t/2)\). These observations give independent alternatives to the two edge multiplicity calculations.

At the E7 pin there is one extra positive root taking value one on the limiting angular torus, namely the highest root on its own axis. Use \(u=0\) at this wall. The potential is now even in \(u\), also with arbitrary small transverse displacement. Indeed the reflection in the root fixes the torus point with angular parameter \(-1\), for each radial coordinate, and reverses exactly this direction. Equation (5) acquires the extra term
\[
                               \frac2u\,G_u ,
\]
with the rest of the drift still regular. The center \(u_c\) is nonzero since \((G_u)_c\to f_*\ne0\). Write \(u_c\sim a_0 x^\xi\), \(a_0\ne0,\ \xi>0\). The plane nonparallel estimates, including bounded normalized plane Hessian, are unchanged. Equation (1) and its graph properties are unchanged as well.

The center now has
\[
       66 (T_G)_c\sim -2 f_*/u_c,\qquad
       (D_vT_G)_c=O(x^r/u_c^2),\qquad
       u_c^2(K_{uu})_c\longrightarrow 2 f_*.
 \tag{10}
\]
The first estimate follows from the new term. The second follows by the same rank-one argument. Differentiating the equation along \(v\) puts \(2 G_u/u^2\) on the right, and \(K_u=0\) at the center. Multiply by \(u_c^2\) and use the same tangent Hessian comparison after (6) to obtain the third estimate. Consequently the angular second derivative of \(\mathcal L\) is still nonzero, since the corrections from the graph involve only bounded plane derivatives and zero mixed derivatives there.

The first gradient radius satisfies \(q\ge\xi\) from the transverse quadratic block. Suppose \(q=\xi\). In the scaled variables at \(\beta=q\) write
\[
                    G=G_c+\delta W(U,Z)+o(\delta).
\]
Here \(W_U(0)=f_*\ne0\) and \(W\) is polynomial, even in the shifted coordinate \(V=U+a_0\). For the latter conclusion take the leading coefficient of the reflection identity. Substitution by the shifted reflection is valid at this order since the Taylor degrees increase the lower bounds on Puiseux orders uniformly, even after a bounded shift in the scaled variables. The leading equation for \(W\) becomes
\[
                 (\partial_V^2+2\partial_V/V+\mathcal D_Z)W=0 .
\]
For instance multiply the equation by the angular letter displacement \(u\) to avoid any division and compare polynomials. Formula (7) still controls the radial derivatives, which have no contribution to this equation, and \(S\to S_*\).

The polynomial \(\partial_V W/V\) is nonzero, even and harmonic for the operator with \(4\partial_V/V\) replacing \(2\partial_V/V\), by direct differentiation. Its top homogeneous part is squarefree. This is the same sphere orthogonality as before with \(V\) now the radial variable of a Euclidean five-space. Explicitly a real square divisor would give a polynomial of lower degree to test against the harmonic, by dividing by the square and averaging over the sign in \(V\) and the D6 Weyl group. The averaged test lifts by evenness in \(V\) and invariant restriction on D6. Equivalently integrate on the Cartan sphere with weight \(V^4\prod_{\alpha>0}\alpha(Z)^2\). The same argument excludes a complex square by conjugation. Evenness therefore excludes even a single factor \(V\) in that top part. Thus the highest part of
\(\partial_U W-k_0 S_*\)
is squarefree too, as the product of two coprime squarefree forms. But this is the first reduction of (1) at \(\beta=q\), and it must have a repeated factor. This contradiction proves \(q>\xi\).

Here are the exact replacements in the rest of the scaling proof.

1. Replace \(2\beta\) in the threshold comparisons by \(h_\beta=2(\beta-\xi)>0\). This includes the definition of \(p\) by \(h_p=r+2\gamma(p)\) if \(h_q>r\), and that of \(m_\beta=\min(h_\beta,r+2\gamma)\). Existence and uniqueness of \(p\) use \(\nu G_2=-\xi\) in place of the old bound. Throughout the radii used we have \(\gamma<\beta-\xi\).
2. The estimate (7) for \(S\) is unchanged. In (5) after multiplication by \(\delta^2\), the extra drift term has order at least \(2\beta-\xi>\beta+\gamma\). Hence the nonlinear potential term \(P\) is still harmonic for \(\mathcal D\), without the extra radial variable, since this radius is much smaller than \(|u_c|\).
3. The estimate on \(j\) now reads \(\gamma\le j\le h_\beta\) by (10). For the kernel derivative equation the extra drift on \(K\), after multiplication by \(\delta^2\), has order at least \(j+\beta-\xi>j\). The new right side \(2\delta^2 G_u/u^2\) has order at least \(h_\beta\). The other estimates are unchanged, and all \(O(\delta^2)\) errors are now \(o(x^{h_\beta})\). Consequently \(j<m_\beta\) would again give a harmonic repeated polynomial, so \(j\ge m_\beta>\gamma\) and \(P=H(Z)\). In particular \(G_u\to f_*\) throughout the scaled variables. At \(m_\beta=h_\beta\) the constant in the equation \(\mathcal D Q=C\) and in \(Q_{UU}(0)=C\) is now \(2 f_*/a_0^2\ne0\). For \(m_\beta<h_\beta\), \(Q\) is harmonic.
4. If \(h_q<r\), the implicit elimination uses division by \(x^{h_q}\) and the coefficient at order \(r-h_q\). If \(h_q\ge r\), the reduction (8), the intermediate polynomials (9) when applicable and the entire sign propagation are unchanged.

Thus the negative pin is excluded independently. This extension uses the rank-one angular reflection and the nonzero limiting angular output. Additional angular walls need their own argument.

## Reproduction and checks

Run the [exact checker](tools/check_e8_scale_session.py) with Python and SymPy from this folder.

~~~sh
python tools/check_e8_scale_session.py
~~~

The checker constructs the 240 vector roots and the plane projection, and verifies the fixed-group difference lattice, first transverse orbit sums and residual drifts. It obtains the constant in the [11-adic test](E8_E7_PIN.md) independently from the Weyl denominator. At shifted weight \(\rho\), take the coefficient of order 33 in the product after canceling the perpendicular D6 denominator. All nonperpendicular positive roots have angular value one except the highest with value two. This factor two cancels the opposite-term factor two in the odd moments. Thus the quotient after dividing by the full root product is
\[
                33! \big/ \prod_{\alpha>0,\ (\alpha,\theta)>0}
                                \operatorname{ht}(\alpha)=70715340 ,
\]
an 11-adic unit.

The same script checks a general exponential monomial with a moving angular center, retaining symbolic exponents and a variable normal, including both corrections to the second radial derivative. It verifies the angular wall differential identity, and builds a nontrivial D6 quartic harmonic, its squared gradient and an intermediate polynomial with an actual repeated factor. This tests the radial Laplacian convention and the sign in the gradient identity. The script also checks the independent D7 vector argument as described in the [plane note](E8_D7_EDGE_SESSION.md).

For the [joint result](E8_JOINT_BRANCH.md) I checked the logical passage between the notes as follows. The specialization must retain an image **sheet**, as in the étale incidence argument, to give a repeated factor of (1). At a fixed plane point that factor supplies the curvature relation even if the transverse Hessian vanishes. Over the Laurent field the nonzero \(UU\) coefficient then gives exactly degree two at the center. In the compatible-divisor step, ordinary preparation of the integral series followed by monic division in the Laurent field keeps that same repeated contribution through all radius changes. The real coloring in the companion proof works for the **reduced** union of the repeated local factors, since coprime analytic equations remain without a common divisor on shrinking. Its unit transition signs define a covering even over its real zero set. The two colors do not have to be chosen by following an individual component across intersections. These checks are internal and use the prior ADE determinant, individual oddness and group lower bound as stated inputs. Neither the finite calculations nor the edge comparison asserts that the total complex number of critical lifts is one.
