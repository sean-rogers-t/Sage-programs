# A partial Legendre transform and the pin drift

These are deductions for the [strict type A comparison](A_STRICT_SECOND_SESSION.md).
Use the real [adjusted chart](A_STRICT_CONTACT_ADJUSTED.md)
in an arbitrary ramified series field of characteristic zero.
Keep the full Weyl character, its trace normalization and the
actual conormal. Write \(K=\lambda^\perp\) in the sum-zero
letter space, \(U\subset K\) for the span of the normalized
fixed-radial angular velocities, and \(v\in K\) for the first
marked normal. The angular comparison has \(n\ge7\) and
\[
 c=1+\rho>1,\quad j=0,\quad\lambda\cdot w=0,\qquad
                 \rho<p<C<\beta=\rho+q,\quad q<1 .
\]
We write \(h=-\nu DG(0)\) in the unscaled log coordinates,
\(G=\nabla g\). The first [order bound](A_STRICT_CHANGE_SCALE.md)
gives \(h\le p\).

**Theorem.** If \(h=p\) then \(v\in U\).

The proof needs neither a degree bound on the first angular
potential nor an estimate on the central scalar beyond boundedness.
Its extra information after the first derivative in the radial
output comes from the Weyl drift in the Laplace equation. We give
the root calculation separately.

## 1. Derivatives of the pin sum

Use maximal pin clusters, including singleton clusters. In each
cluster choose distinct real offsets \(d_i\) with
\(d_i-d_j=\operatorname{res}\epsilon^{-p}\log(s_i/s_j)\).
Use the rational function
\[
               D(d)=\sum_{i<j\text{ in one cluster}}
                           \frac{\lambda_i-\lambda_j}{d_i-d_j}.
\]
There are at least two clusters by nonconstant growth \(w\),
and at least one nontrivial cluster since \(p>0\).

**Lemma.** If \(D(d)\ne0\) and \(\nabla D(d)\parallel\lambda\)
then the Hessian of \(D\) restricted to \(K\) has rank at least
two. Common translation has no effect on these statements.

In fact \(-\nabla D=L_d\lambda\), where \(L_d\) is the graph
Laplacian of the clusters with positive edge weights
\((d_i-d_j)^{-2}\). Therefore \(L_d\lambda=\kappa\lambda\)
with \(\kappa>0\) by the distinct entries of \(\lambda\).
The entries sum to zero on each cluster and a singleton
entry must be zero. There is at most one such entry.
Put \(H=\tfrac12D''(d)\). Its off-diagonal entries within
a cluster are
\[
                       H_{ij}=-\frac{\lambda_i-\lambda_j}
                                             {(d_i-d_j)^3}.
\]
It is a block Laplacian with \(Hd=\kappa\lambda\)
and \(d^tHd=D(d)\ne0\). Thus
\(\operatorname{rank}H=1+\operatorname{rank}H|_K\)
by adjoining the vector \(d\) to \(\ker\lambda\) in the
full letter space.

Suppose \(\operatorname{rank}H\le2\). Each nontrivial
cluster contributes at least one to this rank. If there
are two such clusters, each has rank one, so on each block
\(H\) is a nonzero multiple of \(\lambda\lambda^t\) in
those coordinates, by \(Hd=\kappa\lambda\). No entry in
such a block is zero since all off-diagonal entries are
nonzero. Writing \(f_i=1/\lambda_i\), we obtain
\(f_i-f_j=a(d_i-d_j)^3\) with one nonzero \(a\) on that
block. Summing around any three indices gives a nonzero
right side by the sum-of-cubes identity, impossible.
This leaves at most five letters in total.

So there is a single nontrivial cluster with \(m=n-1\ge6\)
letters. All these entries are nonzero, since the singleton
is the zero entry. The rank-one case is impossible as
above. In rank two we have
\[
                   H=a\lambda\lambda^t+bzz^t,\qquad
             a b\ne0,\qquad z\cdot d=z\cdot\mathbf1=0 .
\]
Indeed remove the rank-one matrix
\((Hd)(Hd)^t/(d^tHd)\). Work on this one cluster and
put \(u_i=z_i/\lambda_i\). The off-diagonal identities now read
\[
             f_i-f_j=(d_i-d_j)^3(a+b u_i u_j).               \tag{1}
\]
For an indeterminate \(X\) form the expressions
\[
          f_i+(X-d_i)^3(a+b u_i V).
\]
They agree at \(X=d_j,V=u_j\) for **every** \(j\).
The difference of two expressions is \(P(X)+Q(X)V\)
of degrees at most two and three respectively. Some
\(Q\) is nonzero since the \(u_i\) are not all zero.
For any two differences, \(P Q'-P' Q\), where the
primes label the other difference, has degree at most
five and vanishes on all \(m\ge6\) points. Hence there
is a rational function \(V(X)\) with numerator degree
at most two and denominator degree at most three making
all expressions identical. At \(d_j\) at least one \(Q\)
is nonzero, by comparing \(j\) and any \(i\ne j\) with
\(u_i\ne0\), possible by \(z\cdot\mathbf1=0\). Thus
\(V\) is regular there and takes value \(u_j\).
The common expression gives a rational function \(f(X)\)
of numerator degree at most six and denominator degree
at most three, taking the distinct values \(f_i\) at
the \(d_i\). Using the expression at \(i\) proves
\(f'(X)\) has a zero of order at least two at each
\(d_i\). Its numerator has degree at most eight, a
contradiction. This proves the lemma.

## 2. Inverting the radial gradient component

Assume now \(h=p,\ v\notin U\), and put
\[
 \tau=\beta-p,\qquad 0<\tau<q,\qquad
 e_x=\lambda/\ell,\quad\ell=\|\lambda\|,\qquad
              b\text{ a unit vector of }K\cap U^\perp .
\]
We write \(X=x e_x+Z\), \(Z\in K\), \(y=b\cdot Z\).
Set \(B(X)=G(\epsilon^\beta X)\), \(M=D_X B\).
At the origin the first Hessian
\(\operatorname{res}(\epsilon^{-\tau} M(0))\) has
rank one since \(h>\rho\). It kills \(U\) and \(v\)
by the actual angular and conormal equations. Thus it
is \(\theta e_x e_x^t\) for a nonzero real \(\theta\).
The [scale estimate](A_STRICT_CHANGE_SCALE.md) gives
a bounded gradient at scale \(C\). Its first nonconstant
order \(a\) there need not be large for this argument.
For the regrading to \(\beta\) we first verify
\[
 B=\lambda+\epsilon^\tau\theta x e_x+o(\epsilon^\tau).
                                                               \tag{2}
\]

If any nonlinear term has order at most \(\tau\),
take the first order \(a_0\) of the variation, so
\(a_0\le\tau<q\). The first variation is \(\nabla H\)
with \(H\) polynomial and dependent only on \(x,y\).
Indeed for an angular column
\(\partial_{u_i} B=\epsilon^{\beta-C_i}D_iB\), with
strictly positive exponent. At that order
\(\Delta H\) is constant: the drift in the scaled
radial equation has order \(\tau\) and constant first
coefficient since \(\beta>p\). The scalar term is later.
In particular the highest part of \(H\) is harmonic
if the degree is at least three.

Use the [one-parameter adjusted motion](A_STRICT_CONTACT_RADIAL_LINE.md),
only its construction at the beginning of the proof.
Correct the adjusted derivation
\(D_*=\epsilon^q\dot{\ }-\sum\epsilon^{q-C_i}a_iD_i\)
by angular derivations with coefficients of orders at
least \(\beta-C_i>0\) to stay in the frozen plane
\(\langle e_x,b\rangle\). The displacement is
\(\epsilon^\beta(x_\epsilon e_x+y_\epsilon b)\) with
integral formal series. Its residue has derivative
\(\bar e\ne0\) at zero in the notation of the adjusted chart.
Since the leading Hessian kills \(\bar e\) by \(h>\rho\),
this is a nonzero multiple of \(b\). The gradient changes
first in the radial direction of order \(q\), so
\(\nabla H\) vanishes along the reduced moving curve.
A polynomial in two variables with gradient vanishing on
this real curve through the origin, and value zero there,
has a repeated real factor. Indeed the prime equation
of its closure divides the polynomial and both partials.
The highest part would then have a repeated real factor,
contrary to [harmonic squarefreeness](A_STRICT_ALTERNATE.md).
This proves (2).

The moving gradient has the form
\[
 B(x_\epsilon e_x+y_\epsilon b)
     =r^{-A}(\lambda+\epsilon r Y'_\epsilon+O(\epsilon^2)),
              \qquad r=1+\epsilon^q R_\epsilon ,
\]
where \(\bar R_\epsilon\) starts at zero with derivative one.
We use \(t=\epsilon^{-q}(B_x-\ell)\) as a variable,
where \(B_x=e_x\cdot B\). Its residue \(t_*\) on the motion
is nonconstant, as is \(y_*=\bar y_\epsilon\).
The first angular target
\(\bar Y'=\operatorname{res}\pi_K Y'_\epsilon\) is nonconstant
since the adjusted motion has nonzero angular parameter
velocity and the marked first angular differential is injective.
It passes through the original general point of the marked
hypersurface over \(\mathbb C\). Hence it cannot be rational
in one parameter over the angular coefficient field, by
[the projective differential](A_STRICT_ALTERNATE.md).

Solve \(B_x=\ell+\epsilon^q t\) for \(x=\xi(Z,t)=o(1)\)
by (2) after dividing by \(\epsilon^\tau\), using the constant
linearization \(\theta\). This is a formal series in the
order variable with polynomial coefficients in \(Z,t\).
It applies to the actual moving point by uniqueness. Write
\[
           P(Z,t)=\pi_K B(\xi e_x+Z),\qquad
           s=\min(1,\text{coefficient order of }P).
\]
By (2), \(s>\tau\). Using block entries of \(M\) at this
argument gives the exact identities
\[
\begin{split}
  \xi_t&=\epsilon^q/M_{xx},\qquad
      \xi_Z=-M_{xK}/M_{xx},\qquad
      P_t=-\epsilon^q(\xi_Z)^t,\\
  P_Z&=M_{KK}-M_{Kx}M_{xK}/M_{xx},\\
  \operatorname{tr} M
       &=\epsilon^q (1+\|\xi_Z\|^2)/\xi_t+\operatorname{tr}P_Z .
\end{split}                                                   \tag{3}
\]
The symmetry used here is for the full gradient including
the scaled spatial variable. In particular \(P_Z\)
is symmetric. Denote by \(P_s\) the coefficient at order
\(s\). It is nonzero, since if \(s=1\) its value on the
motion is \(\bar Y'\). It is independent of \(U\).
Indeed chain differentiation at fixed \(t\), using the
spatial identity for \(B\) and solving for the derivative
of \(\xi\), gives
\[
               \partial_{\pi_K u_i}P
                        =\epsilon^{\beta-C_i}D_i P .
\]
The positive gains and symmetry yield
\[
                   P_s=A_0(t)+ b f(y,t),\qquad A_0(t)\in U .
                                                               \tag{4}
\]
Here and below these coefficients are polynomials.
In fact \(s>q\). Otherwise \(s<1\) and \(P_t=o(\epsilon^q)\)
by (3) and \(\xi=o(1)\), so \(P_s\) depends only on \(y\).
It must vanish at the nonconstant \(y_*\) by the actual
target order, impossible.

## 3. The second radial derivative

We claim
\[
                         (P_s)_{tt}\text{ is constant}.        \tag{5}
\]
Use the radial Weyl equation
\[
 \operatorname{tr} M
    =\epsilon^\beta(\kappa g-\mathcal D\cdot B),\qquad
 \mathcal D=\sum_{\alpha>0}\alpha\,
       \frac{s^\alpha\exp(\epsilon^\beta\alpha(X))+1}
            {s^\alpha\exp(\epsilon^\beta\alpha(X))-1},
\]
where \(\kappa\) is the scalar eigenvalue and the source
point \(s\) in this display is distinct from the order
denoted by the same letter. In (3) put
\[
        J=\epsilon^p(\kappa g-\mathcal D\cdot B)
                      -\epsilon^{-\tau}\operatorname{tr}P_Z.
\]
Then \(J\) is a unit with constant residue \(\theta\), and
\[
       P_{tt}=-\epsilon^{\,2q-\tau}
             \nabla_Z\left(\frac{1+\|\xi_Z\|^2}{J}\right).
                                                               \tag{6}
\]
Introduce \(W(X)=-\epsilon^p\mathcal D(X)\cdot\lambda\).
As a function of the independent variable \(X\), it has
an expansion
\[
  W(X)=W(0)+\epsilon^\tau a_\epsilon\cdot X+
      \tfrac12\epsilon^{2\tau}X^t H_\epsilon X+O(\epsilon^{3\tau})
\]
with integral coefficients, and
\[
       \operatorname{res}(W(0),a_\epsilon,H_\epsilon)
                    =-2\big(D(d),\nabla D(d),D''(d)\big).     \tag{7}
\]
For a maximal pin use \(2/\log(s_i/s_j)+O(\log(s_i/s_j))\)
for the ratio before displacement and expand with the added
log difference. Smaller pins have strictly higher orders in
each displayed coefficient and all unpinned ratios are regular.
In particular \(D(d)\ne0\) since \(\theta=\operatorname{res}W(0)\).

In (6), to compute through order \(s\), the numerator may
be replaced by one, since \(\xi_Z=O(\epsilon^{s-q})\) by (3)
and \(2q-\tau+2(s-q)>s\). The last term in \(J\) can be
deleted, since \(2q-\tau+(s-\tau)>s\). The part from
\(\pi_K B=P\) has order at least \(s\) in \(J\) and may
also be deleted. For the scalar \(g\), its spatial change
at this scale is \(O(\epsilon^\beta)\); its derivative
in \(Z\) after substitution has order at least
\(\beta+s-q\) by the full gradient times
\(e_x\xi_Z+I_K\). Thus the differentiated \(g\) has
no contribution at the needed order. Retaining the exact
unit \(J^{-2}\) throughout, we have
\[
 P_{tt}=\epsilon^{\,2q-\tau}
       \frac{1+\epsilon^q t/\ell}{J^2}
       \left\{\epsilon^\tau\pi_K a_\epsilon
          +\epsilon^{2\tau}\pi_K H_\epsilon Z
          +o(\epsilon^{2\tau})\right\}
            +o(\epsilon^s).                                   \tag{8}
\]
Indeed the \(Z\)-derivative of \(\epsilon^p\kappa g\)
is negligible after the prefactor as just shown. In
differentiating \(W(\xi e_x+Z)\) the derivative of \(\xi\)
costs a term of order at least \(\tau+s-q\), hence gives
order greater than \(s\) after the prefactor. The argument
\(\xi=o(1)\) has no effect on the displayed second term.
All estimates hold coefficientwise in the independent
variables, before restriction to the moving curve.

If \(\pi_K\bar a_\epsilon\ne0\), (8) starts at order
\(2q\) with a nonzero constant, up to \(o(\epsilon^s)\).
In particular \(s\le2q\) and (5) follows. Otherwise
\(\bar H_\epsilon|_K\) has rank at least two by (7)
and the lemma in §1. The braces in (8) then start at
an order no larger than \(2\tau\), with constant first
coefficient if strictly smaller, and a nonconstant affine
function of \(Z\) with linear part of rank at least two
at equality. There is no cancellation between the constant
and the linear part. Since \(P_{tt}\) has order at least
\(s\), only the first coefficient of the braces can ever
contribute at order \(s\). But (4) gives \(Z\)-differential
rank at most one for that contribution. This proves (5)
in every case.

## 4. Rational recovery

Let \(t_\epsilon\) be the actual value of the new radial
parameter on the motion. The conormal \(v'_\epsilon\) there
has \(x\)-component \(O(\epsilon)\), and its projection
\(v'_K\) has \(b\)-component a unit by the hypothesis
at the initial point. The conormal kills both the \(Z\)
and \(t\) derivatives of \(B(\xi e_x+Z)\) at the actual
moving point. In particular
\[
                    v'_K\cdot P_Z=0,\qquad
                    v'_K\cdot P_t=O(\epsilon^{1+q}).           \tag{9}
\]

First take \(s=1\). Then by (4) and (5),
\[
      \bar Y'=A_0(t_*)+b f(y_*,t_*),\qquad
       f(y,t)=a_2 t^2+a_1(y)t+a_0(y)
\]
with constant \(a_2\). By (9), \(f_y(y_*,t_*)=0\).
If \(a'_1\ne0\), \(t_*\) is rational in \(y_*\), giving the
forbidden rational motion. If \(a'_1=0\) then \(a'_0=0\)
as \(y_*\) varies. This gives a polynomial motion in
\(t_*\), again impossible.

Now take \(s<1\). On the reduced curve \(P_s=0\), so
\(A_0=0\) in (4). The nonzero polynomial \(f\) has the
same displayed shape. By (9), \(f_t(y_*,t_*)=0\) as well.
If \(a_2=0\) this would give \(a_1=a_0=0\). Therefore
\(a_2\ne0\) and \(t_*=-a_1(y_*)/(2a_2)\).
Solve
\[
               b\cdot P_t(y b,t)=0
\]
after division by \(\epsilon^s\), near this reduced graph.
Its linearization in \(t\) is the nonzero constant \(2a_2\),
so the lift \(t_0(y)\) has polynomial coefficients.
We justify replacing the actual \(t_\epsilon\) by this
lift. Write \(P_U=\pi_U P\). At fixed \(Z=y_\epsilon b\)
let \(d_\epsilon=t_\epsilon-t_0(y_\epsilon)\), which is
\(o(1)\). If \(d_\epsilon\ne0\), then
\[
   \nu\big(b\cdot P_t(y_\epsilon b,t_\epsilon)\big)
                                    =s+\nu d_\epsilon ,
\]
whereas the \(U\)-part of \(P_t\) has order strictly above
\(s\) as a series. To infer sufficient accuracy from
(9) one needs control of this latter part along the
**actual** graph. The following direct argument supplies it.

At each moving point the \(K\)-projections of the moved
normalized angular columns and the actual conormal form
a basis in residue. For each such column \(u\),
\(M u=O(\epsilon^{1+\beta-C_i})=o(\epsilon)\).
Also \(u\cdot e_x=O(\epsilon^{1-q})\). This follows
by symmetry from
\[
   DG(0)e=\epsilon^{-\rho}(-A\lambda+O(\epsilon^{1-q})),\qquad
   DG(0)u_i=O(\epsilon^{1-C_i}),
\]
since \(1+\rho-C_i>1-q\), and the same formulas hold with
the moved parameters and the unit scale ratio. The conormal
satisfies the corresponding bounds as well. Pairing each
column with the \(x\)-column of \(M\) and dividing by
\(M_{xx}\) of order \(\tau<q\) therefore gives
\(M_{Kx}/M_{xx}=O(\epsilon^{1-q})\). This is also the
[Schur estimate](A_STRICT_SECOND_SCHUR.md) in this setting.
Consequently \(P_t=O(\epsilon)\) on the actual graph by (3).
It follows that \(\nu d_\epsilon\ge1-s\).

The change in \(P\) when replacing \(t_\epsilon\) by
\(t_0(y_\epsilon)\) is thus \(o(\epsilon)\). Indeed
the linear term at the actual graph has order at least
\(1+\nu d_\epsilon\) and all higher ones have orders at
least \(s+2\nu d_\epsilon\). In the polynomial-coefficient
series \(P(y b,t_0(y))\) every term below order one now
vanishes identically. Any first surviving term would
survive at the nonconstant \(y_*\), contradicting the
actual angular target order. The coefficient at order one
gives \(\bar Y'\) polynomial in \(y_*\). This is the final
contradiction.

The scalar order bound \(h=p\) enters (7) through the
nonzero drift sum. The transverse normal hypothesis
\(v\notin U\) supplies the last basis bound and the
nonzero projection in (9). These uses should not be
inferred for the other orders or for a tangent normal.

## 5. A lower Hessian order

The same transverse-normal conclusion holds for
\[
                  \rho<h<p,\qquad \beta-h<2(\beta-p).        \tag{10}
\]
Here retain \(\tau=\beta-p\), put \(l=\beta-h\) and
\(r=q-l=h-\rho>0\). Thus \(\tau<l<\min(q,2\tau)\).
The absence of a nonlinear term through order \(l\)
in (2) follows by the same proof with \(l\) in place of
\(\tau\). In detail, if the first nonconstant gradient order
is \(a_0\le l\), the spatially varying part of the scaled
trace has order at least \(\min(2\tau,\tau+a_0)>a_0\).
The first bound comes from the variation of the drift
itself. The scalar on the right of the scaled radial
equation has a bounded gradient, so its variation contributes
only from order \(2\beta\). Thus the leading potential has
constant Laplacian as before. Its gradient vanishes on the
nonconstant motion since \(a_0\le l<q\). This supplies the
same harmonic obstruction and proves (2) with \(l\).
The setup and identities through (4) then hold, with
\(s>q\) as before.

For clarity about the different orders, the denominator
and prefactor in (6) now are
\[
 J=\epsilon^{-l}\{\epsilon^\beta(\kappa g-\mathcal D\cdot B)
                                -\operatorname{tr}P_Z\},
        \qquad -\epsilon^{\,2q-l}.
\]
Here \(J\) has constant nonzero residue \(\theta\) by (2)
and (3). Use \(W\) exactly as in (7), still at pin order
\(p\). The derivative expansion replacing (8) reads
\[
 P_{tt}=
    \epsilon^{\,2q-2l+\tau}
      \frac{1+\epsilon^q t/\ell}{J^2}
       \left\{\epsilon^\tau\pi_K a_\epsilon
          +\epsilon^{2\tau}\pi_K H_\epsilon Z
          +o(\epsilon^{2\tau})\right\}
            +o(\epsilon^s).                                  \tag{11}
\]
The numerator correction has order at least
\(2q-l+2(s-q)=2s-l>s\), the projected trace correction
at least \(2q-l+s-l=s+2r>s\), and the projected gradient
part of the drift at least \(2r+\tau+s>s\).
The scalar term after differentiation has order at least
\(2r+2\beta+s-q>s\). Differentiating \(\xi\) in \(W\)
costs at least \(2r+2\tau+s-q>s\), since
\(2r+2\tau-q=r+2\tau-l>0\). These are all the changes
needed for (11). The same estimates include \(l=\tau\)
when \(h=p>\rho\).

We now need the weaker rank fact
\[
        \nabla D\parallel\lambda
                 \quad\Longrightarrow\quad D''|_K\ne0 .      \tag{12}
\]
The block argument of §1 proves it even without \(D\ne0\).
Indeed vanishing on \(K\) would give full rank at most
two. The eigenvector condition \(L_d\lambda=\kappa\lambda\)
still gives \(\kappa>0\), at most one singleton and
\(Hd=\kappa\lambda\). Two or more nontrivial blocks
are therefore impossible as in §1, since two rank-one
blocks can use only four active slots in total. A single
nontrivial block with one singleton is excluded here by
the actual exposed face. Growth is constant on the block
and different on the singleton. All unit ratios inside
the block tend to one. Its highest face character is
a block character on equal letters times a monomial and
therefore nonzero, by the dimension formula. This is
impossible for a higher-height comparison with bounded
\(g(0)\). This proves (12) and also gives an alternative
to the interpolation step in §1 when the face is used.

By (11) and (12), \(P_{s,tt}\) is at most affine linear
in \(Z\), with constant term independent of \(t\).
Hence in (4) we have
\[
        f(y,t)=a_2(y)t^2+a_1(y)t+a_0(y),\qquad\deg a_2\le1 .
\]
At \(s<1\) the same proof as in §4 forces \(a_2\ne0\)
and \(t_*=-a_1(y_*)/(2a_2(y_*))\). The graph lift works
over rational functions in \(y\), since \(y_*\) is
nonconstant and the linearization \(2a_2(y_*)\) is nonzero.
In the basis estimate at the actual point use order
\(l<q\) for \(M_{xx}\). It still gives \(P_t=O(\epsilon)\)
there. Thus replacement is justified exactly as before,
and we obtain the same forbidden rational motion.

At \(s=1\) use \(f_y(y_*,t_*)=0\). Only \(a'_2\ne0\)
is new. In that event \(t_*\) satisfies a monic quadratic
over the polynomial ring in \(y_*\), after division by
the nonzero constant \(a'_2\). All coordinates of
\(\bar Y'=P_1(y_* b,t_*)\) are integral over this ring
in the extension of degree at most two. The
[quadratic unit argument](A_STRICT_ALTERNATE_RADIAL.md)
excludes this. In short, the reciprocal letters are in
the same field by normal recovery. They are units over
the affine \(y_*\)-line since their pairwise differences
are integral and their weighted product is a nonzero
constant. A common pole or any zero at a finite place
would violate this product. At most two places lie above
infinity. Hence the lattice of divisors of these units
has rank at most one. They would all be constant, or
all constant multiples of powers of a common function.
Both outcomes contradict the nonconstant angular motion
and the projective differential. This proves (10).
