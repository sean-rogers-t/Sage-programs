# E7 edge audit and a shorter-string identity for simply laced types

This is an internal review of the [curvature and shorter-string
proof](E7_ALL_EDGES.md). We use its notation for \(i,S,I,J',R\),
the ordinary label \(d=d_i\), \(x=x_i\), the masses and the angular
characters. The statement concerns a normalized factor with constant
term one, with the prescribed angular bounds at the three one-mass
edges. The audit found no outstanding gap under these hypotheses.
It does not treat the nonreal zeros of \(S_d=1+\cdots+x^d\).

## 1. Uniform identity at \(x^d=1\)

There is a direct argument requiring no exceptional-group computation.
Work in any finite simply laced root system and suppress all active
letters except \(i\) by setting them to zero, after stripping the
highest monomial. It suffices to keep the connected component \(B\)
through \(i\), with highest weight \(d\omega_i\) there. Let \(I\)
be its neighbors and \(R=B-\{i\}-I\) the other vertices. Grade by
the sum of the coefficients at \(I\), writing \(u_b\) for their
letters. Use centered masses so the angular characters \(P_b,Q_b\)
are those of the attachment weight and its double, respectively.
Equivalently use the original masses and normalized angular characters.
At \(x^d=1,\ x\ne1,\ d\ge3\) the normalized character satisfies
\[
                    f=1-x\sum_{b\in I} u_b^2 Q_b
                            \pmod{\text{grade at least three}}.
\]

Compare the normalized Weyl numerators \(N_d\) and \(N_0\) at
this point. A term at \(w\) has deficit
\[
           \rho-w\rho + d(\omega_i-w\omega_i).
\]
The two terms agree if the second summand is supported at \(i\)
alone, including if zero. Otherwise it uses a neighbor, so its
grade is at least three. To see this, follow a reduced word in
time order. The deficits of \(\rho\) increase by a positive
multiple of the current simple root and those of \(\omega_i\)
increase by a nonnegative multiple. Before the first \(s_i\)
the second deficit is zero and after it the deficit remains
\(\alpha_i\) until action at a neighbor.

The missing terms of \(N_0\) in grades through two are precisely
the disjoint left cosets
\[
                         W_{\{i\}\cup R} s_b s_i,\qquad b\in I.
\]
To prove this, choose a minimal representative \(v\) of each left
coset for the Levi \(\{i\}\cup R\). The two transverse grades of the
deficits of \(\rho,\omega_i\) are constant throughout a left coset.
Every positive root inverted by \(v^{-1}\) lies outside that Levi.
The sum of these roots is \(\rho-v\rho\), so its grade is at least
the length of \(v\). Only lengths at most two need inspection.
A missing term requires the action of \(i\), followed in time by a
neighbor \(b\). Thus only \(s_b s_i\) remains. Each is indeed minimal
on the left since its two inverted roots are \(\alpha_b\) and
\(\alpha_i+\alpha_b\). Its \(\omega_i\) deficit uses \(b\).

The alternant in such a coset has positive representative sign.
The shifted labels of \(s_b s_i\rho\) on \(\{i\}\cup R\) are one
on \(i\), and one plus twice the attachment labels on \(R\).
Divide by the Levi denominator to get precisely
\(x u_b^2 Q_b\) for the missing term. The full normalized denominator
\(N_0\) differs from the Levi denominator by factors equal to one
in grade zero. Division is valid at general angular coordinates
since \(x\ne1\). The resulting character equality extends to all
angular coordinates by Laurent polynomial identity. This proves the
claim, including the absence of grade-two mixed products.

## 2. Independent PBW reconstruction

For E7 the [checker](tools/check_e7_all_edges_review.py) uses the
positive roots in the orbit of one simple root and the Demazure
operators of the angular subsystems. A second derivation of the
identity uses the Poincaré–Birkhoff–Witt basis for the induced
module from the parabolic deleting \(i\). Through \(i\)-deficit
\(d\) this character agrees with the finite irreducible character
because the relation \(f_i^{d+1}\) on the highest vector and all
its lowerings have larger deficit.

Among positive roots using \(i\), those through neighbor grade
two have coefficient one at \(i\), since \(2a_i-\sum_{b\sim i}a_b
\le1\) for roots other than \(\alpha_i\), using simple coefficients
\(a\) of the root here. Remove \(\alpha_i\) from these roots.
The grade-zero remainder is zero. Denote by \(U\) and \(H\) the
grade-one and grade-two sums of remainder monomials. The checker
verifies directly in all 96 different branches that
\[
             U=\sum_b u_b P_b,\qquad
             \operatorname{Sym}^2 U=H+\sum_bu_b^2 Q_b.
\]
For each grade-two monomial the coefficient at \(x^1\) in the
character is the corresponding coefficient of \(H\), and from
\(x^2\) through \(x^d\) it is that of \(H+\operatorname{Sym}^2U\).
The pure root \(\alpha_i\) fills unused \(i\)-degree. Reflection
at \(i\) exchanges \(x^j\) and \(x^{d+2-j}\) in grade two and
completes the coefficient polynomial. At \(x^d=1\ne x\) this gives
\[
               2x H-x(H+\operatorname{Sym}^2 U)
                =-x\sum_bu_b^2 Q_b .
\]
At grade one the corresponding polynomial is \((x+\cdots+x^d)U\)
and vanishes.

## 3. Curvature

The [path test](E7_ALL_SIEVE.md) at a retained active letter gives
the candidate zeros of the determinant. At generic angular values
with all masses of cost one, the initial uses the curvature
\(W=S_d\partial^2 S_d-(\partial S_d)^2\) times a five-dimensional
moment determinant on the transverse height kernel. Each mass
coefficient is separated in edge and angular letters. A nonzero
one at angular identity exists by positivity. Consequently the
mass-zero coefficient of the normalized factor separates, and
its edge roots persist at generic angles and at the identity.
The constant term normalization rules out losing the whole
polynomial when the original angular lowering letters are set
to zero.

The shear calculation of [the E6 review](E6_ALL_EDGES_REVIEW.md),
§2, is rank independent. At a simple curvature root, logarithmic
differentiation of each mass coefficient divided by \(S_d\)
gives the shear that diagonalizes its first interaction with the
edge. The rank-one outer square contributes the only nonlinear
part of the first displacement, proportional to
\(\Delta^2/(\sum_l a_l^2/m_l)\) with \(a=C^{-1}d\).
With two or more masses the pole contradicts linearity unless
\(\Delta=0\). With a single mass the angular contraction replaces
the reciprocal. The checker reconstructs the three frequency
lists directly from Demazure characters and compares the first
and second radial derivatives. A root of the latter is off the
zeros of both the character and first derivative. In the \(24\)
case the two allowed defining factors are units at the chosen
point. The other two cases allow no angular denominator. Thus
\(\Delta=0\) is again necessary.

With \(n=d+1,\ v=S_d/n\), the checker verifies the equation
in \(v+1/v\) by polynomial multiplication. Here is an independent
way to finish the real-root test without resultants. The
[curvature calculation](WALL_EFFECTIVE.md), §3, gives real
negative \(x\), odd \(n\), and \(x+x^{-1}\le-3\) integral.
Indeed \(v^2=x^{n-1}\), \(v+1/v\) is rational as \(a_i>n\), and
\(x=(1-nv)/(v^2-nv)\) is inverted when \(v\) is inverted.
The monic polynomial \(W/x\) has constant one, giving integrality.
Write \(x=-\exp(2s)\) up to reciprocal and \(u=\cosh^2 s\ge5/4\).
Set \(f_k=\cosh(ks)/\cosh s\) for odd \(k\). The equation is
\(f_n=n\). We have \(f_1=1,\ f_3=4u-3\) and
\[
                        f_{k+2}=(4u-2)f_k-f_{k-2}.
\]
The polynomial \(f_7\) has constant 13 and positive higher
coefficients in \(u-5/4\), and the recurrence more than doubles
each term thereafter. The only possibilities are \(n=3,u=3/2\)
or \(n=5,u=5/4\), giving \(v+1/v=4,7\) respectively. Both
force \(3a_i-2c_0=d-1\) with \(c_0\) the sum of the neighboring
inactive heights. The Cartan equations and \(a_i>n\) exclude
this as in the main proof.

## 4. Shorter string, orders and private heights

Use the moving edge and the mass scales \(\epsilon,\epsilon^2\)
of [the main argument](E7_ALL_EDGES.md), §3. Before displacement
one can pivot in the edge and a height-one transverse direction.
The pivot is nonsingular since \(S_d=1\) and
\(\partial^2\log S_d=-d(d+2)x/(1-x)^2\ne0\) at \(x=\zeta\).
The dimension of the residual height kernel is five. Projection
to the \(p\)-masses and their angles, of dimension \(e\), is
surjective because a \(q\)-mass is present. Before displacement
the order-one form is the pullback of
\((S_d-1)D^2U/S_d\). On the kernel of this projection the
order-two form uses just \(q\)-masses. The two forms are
nonsingular on their respective spaces for positive parameters
after absorbing the complex \(q\) multipliers. Thus the original
order \(10-e\) has coefficient vanishing exactly to order \(e\)
in \(x-\zeta\). On displacement, the order-one pivot coupling is
\((\partial S_d)DU\) in the edge direction and zero on the other
pivot position. The correction after dividing by \(\zeta\) is
\[
                -\frac{(\partial S_d)^2}
                       {\zeta\,\partial^2\log S_d}
                  DU(DU)^t=\frac d{d+2}DU(DU)^t .
\]
Together with §1 this recovers the full pencil. Its determinant
at order ten has degree \(e\) in the displacement, again by the
two nonsingular forms. Since an edge multiplicity \(l\) allows an
order increase at most \(l\) by the degree-\(l\) displacement
term, every factor attains its bound by additivity.

For the normalized factor the leading coefficient in the displacement
is independent of the masses. Every \(q\) costs two units. Thus
scaling positive \(q\)'s by \(\tau\) makes the selected roots
\(O(\sqrt\tau)\). The positive Schur complement argument survives
unchanged in dimension five. Congruence by the first positive form
gives the ordinary real symmetric eigenproblem \(H-\tau B,\ B\ge0\).
By the min-max estimate all ordered eigenvalues are bounded or
linear at infinity. The selected roots stay bounded, making their
polynomial coefficients constant. Setting \(\tau=\mathrm i\)
and taking imaginary parts of Hermitian pairings gives a kernel
vector annihilated by \(B\). By compactness of unit vectors this
condition persists on moving shared angles to identity near
positive parameters.

The checker computes \(k_b=4Q_b(1)/P_b(1)^2\) independently
and verifies \(\sum_b1/k_b<1\). This makes the center determinant
primitive linear in \(z\) after the independent substitution
\(t_b=z-k_bm_b\) and removal of mass factors, so it is irreducible
over the mass function field. A center eigenvector cannot generically
be invisible to the height, since then all conjugate eigenvectors
would be invisible. At each of 78 private angular occurrences the
checker computes the second and third moments by its direct
Demazure weights. It verifies the claimed
\(r=k_s(N+2)/(2(N+1))\) and the cubic distinction when \(N>2\),
including the exterior square. No two private blocks on one
mass have the same size. Compression of a diagonal with distinct
entries to the sum-zero space has no eigenvector perpendicular
to the entries vector, since such a vector would already be
an eigenvector of the uncompressed diagonal. This also ensures
simple spectrum, giving the stated first-order height coupling.

With one mass the height condition removes the mass direction
before treating a possible coincidence. The checker confirms
\(r\ge1\), so \(c-r\ne0\) with \(c=d/(d+2)\).
With several masses set \(m_s=1\) and
\(M=\mathrm{diag}(m_b(r-k_bm_b))+c\,mm^t\).
Solving \(Mw=r e_s-cm\) by contracting first with \(m\) gives
\[
 (r-k_s)\left(1+c\sum_b\frac{m_b}{r-k_bm_b}\right)h^tw
 =h_sr\left(1+c\sum_b\frac{m_b}{r-k_bm_b}\right)
       -c(2r-k_s)\sum_b\frac{h_b}{r-k_bm_b}.
\]
Sending other masses to infinity and then testing individual poles
of this identity gives both required equalities. The three cases
where \(1/r+\sum_{b\ne s}1/k_b>1\) are reproduced below.
The final column is \(\max_{j\in S} (C^{-1})_{bj}/(C^{-1})_{sj}\),
an upper bound for \(h_b/h_s\) by positivity of the labels.

| \(S,i,s\) | \(d_i\) | \(b\) | Required \(h_b/h_s\) | Upper bound |
|---|---:|---:|---:|---:|
| \(14,4,5\) | 20 | 2 | \(25/24\) | \(2/3\) |
| \(47,4,3\) | 24 | 2 | \(1\) | \(3/4\) |
| \(57,5,4\) | 40 | 6 | \(25/32\) | \(2/3\) |

No additional exclusion on ordinary labels is needed.

~~~sh
python -B tools/check_e7_all_edges_review.py
~~~

The finite checks cover the 362 pointed mixed supports in E7.
The projector argument and the identity in §1 apply independently
of those finite checks, under their indicated algebraic hypotheses.
