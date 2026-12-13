# Degree, escape and both lift groups for the three-box hook

Let \(n\ge3\), \(G=SL_n(\mathbb C)\), and use the irreducible Schur character of shape \((2,1)\), or its dual. Set
\[
 d=\gcd(n,3),\quad r=n/d,\quad a=3/d,\quad
 C_l=\binom{l}{(l-1)/2}\qquad(l\text{ odd}).
\]
The effective torus divides the determinant-one torus by the scalar \(\mu_d\).

**Theorem (project deduction).** The effective degree is
\[
 M=\frac{1}{d}\left(n3^{\,n-1}-
 \sum_{\substack{1\le l<n\\l\ {\rm odd}}}
 \binom nl C_l\,\min(n,3(n-l))\right).
\]
The simply connected degree is \(dM\). The image of the ordered total shift on lifts is
\[
 B=\left\langle C_l\bmod d:\ 2n/3<l<n,\ l\ {\rm odd}\right\rangle
 \ \subseteq\mathbb Z/d .
\]
For \(n\ge9\), combining with the [stable hook theorem](A_HOOK_MONODROMY.md), the effective geometric inverse group is \(S_M\). The full group on simply connected inverse points is
\[
 \left\{(c,\sigma)\in(\mathbb Z/d)^M\rtimes S_M:
                      \ \sum_i c_i\in B\right\}
\]
on the ordered Cartan, the simultaneous Weyl quotient and the Lie base. In particular the two outcomes with nontrivial center kernel really differ. At \(n=9\) the allowed \(l=7\) gives \(C_7=35\), so all shifts occur. At \(n=12\) the values \(C_9=126,\ C_{11}=462\) both vanish modulo three, giving precisely sum-zero shifts. No stable-range assumption enters the degree or the calculation of \(B\).

## A projective ratio curve

Write \(x=(x_i)\), \(s=\sum x_i\). By the elementary hook formula \(S=(s^3-\sum x_i^3)/3\), the unnormalized log gradient on determinant-one points is the centered vector of
\[
 f_i=x_i(s^2-x_i^2).
\]
This is the [weight formula](https://arxiv.org/abs/1701.01538). Denote centering by \(\Pi\). For a general nonzero target \(y\) of sum zero, take the projective locus in \(\mathbb P^{n-1}\) given by
\[
 \Pi f=\lambda y ,
\]
with \(\lambda\) a scalar cubic section (read from any nonzero target component). This imposes \(n-2\) cubics.

The base locus \(\Pi f=0\) is finite. All \(x_i\) must be drawn from the three roots \(u,v,-u-v\), counted with multiplicity, of a cubic \(X^3-s^2 X+c\). The coefficient condition is \(s^2=u^2+uv+v^2\). For any assignment of roots to coordinates, \(s\) is a fixed linear form in \(u,v\). Its square cannot equal this nonsquare binary quadratic identically. The roots are not all zero in projective space. This proves finiteness.

Consequently the general projective locus is a complete intersection curve of degree \(3^{n-2}\), generically reduced. Indeed off the finite base this is a general fiber of a dominant rational map to \(\mathbb P^{n-2}\) (dominance follows from the trace differential on the torus). Generic smoothness there and the dimension bound for the intersection of \(n-2\) equations give the assertion. No component lies in a coordinate hyperplane: its complement of the base on that hyperplane maps either nondominantly or with zero-dimensional general fiber by dimension. Thus we can work with the normalized curve components and count divisors with multiplicity.

Up to its \(d\) equivalent lifts, restoring determinant one and the prescribed target requires a common scale \(U\) with
\(U^n=(\prod x_i)^{-1}\) and \(U^3=\lambda^{-1}\). The exact compatibility equation off the coordinate and base loci is
\[
 Z=\lambda^r/(\prod x_i)^a=1.
\]
Since \(\gcd(r,a)=1\), compatibility recovers \(U^d\) rationally by Bézout. In particular this equation also identifies effective function fields locally when we later vary \(y\). Scaling \(y\) generically changes the right side to an arbitrary general nonzero scalar on the same curve. Thus the number of effective inverse points is the total zero order of \(Z\), including the possibility of components with constant nonzero \(Z\), which contribute nothing to either count. Generic separability allows counting individual points.

## Local analysis of the missing coordinates

A base point with a missing coordinate has \(f_i=0\) for every \(i\), hence \(s\ne0\). Normalize \(s=1\). The point has \(l\) active coordinates \(\epsilon_i=\pm1\) summing to one, the others zero. Thus \(l\) is odd. There are \(\binom nl C_l\) such points for each \(l<n\).

Let \(I\) be the active set, \(O\) its complement and \(p=|O|=n-l\). Write \(f_i=c+\lambda y_i\). Near the base point invert \(x_i-x_i^3=c+\lambda y_i\) using the prescribed value at zero. The linear inverse coefficients are \(-1/2\) on \(I\) and \(1\) on \(O\), with quadratic coefficients \(-3\epsilon_i/8\) and zero respectively. The derivative of the sum constraint in \(c\) is
\[
 S_1=p-l/2=(3p-n)/2\ne0,
\]
because \(l\) is odd. Thus \(c\) is analytic in \(\lambda,y\) with expansion \(\lambda c_1+\lambda^2 c_2+\cdots\). From the sum constraint we obtain
\[
 c_1=-\frac{3}{3p-n}\sum_{i\in O}y_i,\qquad
 c_2=\frac{3}{8S_1}\sum_{i\in I}\epsilon_i(c_1+y_i)^2.
\]
In particular \(\lambda\) is a parameter for a fixed target, and
\[
 x_j=\lambda\big(c_1+y_j+\lambda c_2+O(\lambda^2)\big)
                 \qquad(j\in O).
\]
Each indicated linear term is nonzero as a form on the target. If \(p=1\), its coefficient is \(-n/(3-n)\) in the applicable ranks. For \(p>1\) one can vary two missing target entries oppositely.

For a general direction the orders of \(\lambda,\prod x_i\) at this smooth curve point are therefore \(1,p\). The divisor of \(\lambda^r\) has degree \(r 3^{n-1}\) on the whole curve. On normalization this remains its total degree by projection. Away from the indicated base points no cancellation of a zero in \(Z\) can occur. Subtracting \(\min(r,ap)\) for each such point proves the degree formula.

## All divisorial escape places

Consider now a varying finite target. At any escape over a general point of a target divisor, take projective ratios. Their limit has a zero coordinate, since convergence to the projective torus makes the determinant-one lifts bounded with bounded inverses. In a chart where some coordinate equals one the required common scale tends to infinity. Consequently \(\lambda=U^{-3}\to0\), and the limit is one of the base points just analyzed. This reasoning also works directly with valuations after finite extension. The same chart \(s=1\) is valid near the limit.

The compatibility equation and \(x_j/\lambda\) regular imply \(r\ge ap\). Equality is impossible because \(3l=2n\) with \(l\) odd has no solution. Hence \(l>2n/3\) and at least one leading small coordinate must vanish. The candidate hyperplanes are
\[
 H_{I,j}:\quad (3p-n)y_j-3\sum_{i\in O}y_i=0,\qquad j\in O .
\]
They are distinct for distinct data \((I,j)\). Modulo a common constant the coefficients are zero on the unique majority \(I\), equal to \(-3\) on \(O\setminus\{j\}\), and strictly smaller at \(j\). After fixing the majority coefficient to zero, proportionality requires a positive scalar, so the distinguished minimum is intrinsic even for \(p=1\). Thus over a general point of this wall precisely one cancellation occurs and the limits can use only this \(I,j\).

Write \(G=x_j/\lambda\), a regular transverse coordinate replacing \(c_1+y_j\) at \(\lambda=0\), keeping all tangential target coordinates fixed. Define the unit
\[
 V=\prod_{i\in I}x_i\prod_{i\in O\setminus\{j\}}(x_i/\lambda).
\]
Then the effective equation in these local variables is
\[
 (GV)^a=\lambda^b,\qquad b=r-ap>0,\quad \gcd(a,b)=1 .
\]
Using \(GV\) as coordinate is allowed by its nonzero normal derivative. This is a single binomial branch with normalization \(\lambda=t^a,\ GV=t^b\). The same calculation works in formal series over the wall function field in characteristic zero. In particular the residue field of this place is that field itself.

To confirm that the branch really leaves the wall in the target, its normal output \(c_1+y_j\) has leading candidates \(t^b/V_0\) and \(-c_2 t^a\), evaluated at the wall, where \(V_0\) is the limiting unit. The coefficient \(c_2\) is nonconstant as the active target coordinates vary with fixed sum and fixed missing entries. Indeed \(l>2n/3,\ l<n\) forces \(l\ge3\), and two equal active signs can be varied oppositely in their target entries to produce a nonzero quadratic coefficient. Meanwhile \(V_0\) stays fixed. Thus the leading term of lower order is generically nonzero, even in case of equality of orders where the two coefficients combine. Tangential outputs are free, so this normalized germ defines a divisorial place of the generic inverse, with escape as \(t\to0\). This also proves that the listed walls occur. Every such place has been counted since the effective compatibility equation recovers the inverse on its punctured open. There is one place per sign pattern, of residue degree one. Its ramification index over the wall is \(\min(a,b)\).

Finally the determinant-one lift has valuation vector
\[
 v_i=
 \begin{cases}
 -1/d,&i\in I,\\
 2/d,&i\in O\setminus\{j\},\\
 2/d+b,&i=j .
 \end{cases}
\]
Here valuations are measured using the **effective** uniformizer \(t\), so the lift can have fractional entries. Indeed \(U^3=1/\lambda\) contributes \(-a/3=-1/d\), while \(x_i\) contributes \(0,a,a+b\) respectively. These coordinates sum to zero. Their common fractional part identifies the effective cocharacter class modulo the simply connected lattice with the same generator of \(\mu_d\) for every sign pattern. The [norm valuation formula](GENERAL_ROTATION_FORMULA.md) sums this class with residue degrees, with no extra ramification multiplier. Interior places have zero vector. This proves the stated formula for \(B\). Dualizing changes signs without changing the generated subgroup.

The calculation explains why interior single-fold information alone cannot determine the full simply connected group for a non-self-dual representation. Here the central translation missing from the sum-zero lift group comes exactly from a signed count at infinity, and that count may vanish modulo three.

## Direct checks

Run the [audit script](tools/audit_type_a_hooks.py) from this directory.

~~~sh
sage -python tools/audit_type_a_hooks.py
~~~

The checks passed. Direct determinant-one fiber ideals at rational targets have full lengths \(18,56,230\) for \(n=3,4,5\). The script also tests the escape calculation independently of the implicit expansion above. When \(d=3\), use ratios with first active entry one, all other active entries \(\epsilon_i+u z_i\), ordinary missing entries \(u z_i\), and the distinguished one \(u^{b+1}z_j\). The original cubic outputs use multiplier \(1/u\), so the determinant constraint is exactly \(\prod x_i=u^{n/3}\). The script checks the wall identity symbolically and the full Jacobian of centered outputs and the divided product constraint at explicit rational leading units. Its rank is \(n\) for \((n,l)=(6,5),(9,7),(12,9),(12,11)\). Thus the actual transverse branches in these tests are unramified on the effective torus and the lift winds by a primitive cube root. Exhaustion of the walls and all residue multiplicities uses the proof above.
