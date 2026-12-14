# A Hessian nonvanishing theorem for every E6 highest weight

## 1. Result and a Lie specialization consequence

Let \(V\) be the complex Cartan vector space for E6, identified with
its dual by the metric of squared root length two. For an irreducible
character \(\chi=\chi_\lambda\) of nonzero highest weight write
\(F=D\chi\), \(B=D^2\chi\) for its logarithmic gradient and Hessian
on the torus. The lattice can be the weight lattice or the
effective lattice \(Q+\mathbb Z\lambda\), since the isogeny is étale.
Trace normalization just scales \(F,B\) by a common nonzero scalar.

**Theorem (project deduction).** For any polynomial
\(T:V\to\operatorname{Sym}^2V\),
\[
          \operatorname{tr}\big(T(F(t)) B(t)\big)\equiv0
                         \quad\Longrightarrow\quad T=0 .       \tag{1}
\]
Equivalently the 21 Hessian entries on and above the diagonal
are linearly independent over the full gradient field
\(\mathbb C(F)\), by clearing denominators. Thus the Hessians
at all inverses of a general target span the entire symmetric
square. Indeed the generic fiber vectors form the matrix of
embeddings of these 21 entries. Its rank is 21 by separability,
since scalar extension to a splitting field identifies the
packet field tensored with that extension with the product
indexed by the embeddings. No Weyl transformation, trace,
or kernel condition on \(T\) is needed. For the application
one takes a specific tensor transforming by the additional
Weyl sign.

In particular, on a general **Lie** path as in
[the path argument](E6_ALL_PATH_REVIEW.md), §§1–2, consider the
smooth complete coset cover \(f:X\to Y\) of a subgroup whose
projection on one packet set is intransitive. Let \(A\) be the
fixed pole divisor on \(Y\), of degree \(m>0\), with \(|A|\)
base-point-free. Then
\[
                    f^*\omega_Y(21A)\hookrightarrow\omega_X.  \tag{2}
\]
Over a number field with the
[usual constants convention](E6_ALL_INTERPOLATION.md), this
implies finiteness on \(X\) of points of degree \(d<20m\) with
the same residue field as their image. This applies to any
finite list of distinct nonzero highest weights with the
trace-normalized maps and all actual lifts, allowing one common
marking. It concerns the intransitive packet subgroups. It makes
no claim for a pure marking or a cyclic quotient.

### Deduction of (2) from (1)

Use the power sums \(I_j(h)=\sum_{\nu\in W\omega_1}(\nu,h)^j\).
Via the metric and a fixed volume, form the skew endomorphism
\[
 R=*(\nabla I_2\wedge\nabla I_5\wedge\nabla I_6\wedge\nabla I_8)
 \quad\text{and put}\quad
 T=R\,D^2 I_5-(D^2 I_5)R ,
\]
using ordinary derivatives in \(h\). Then \(T\) is symmetric,
trace-free, transforms by conjugation with a Weyl sign, and has
degree \(1+4+5+7+3=20\). It kills \(h\) because \(\nabla I_2\)
is a nonzero scalar multiple of \(h\) and
\((D^2 I_5)h=4\nabla I_5\). It is nonzero. In fact at
\(((\alpha_i,h))_i=(0,1,3,7,11,13)\), the four gradients together
with \((D^2 I_5)\nabla I_6\) have rank five by the integer check
below, so \(T\nabla I_6\ne0\).

Write \(\Phi(h)=\prod_{\alpha>0}(\alpha,h)\). For a nonempty
proper invariant set \(I\) of packets use
\[
           U=\sum_{i\in I}
            \frac{\operatorname{tr}(T(h)B(t_i))}
                 {\Phi(h)\det B(t_i)},\qquad h=F(t_i).
\]
This descends through the common Weyl marking by cancellation of
signs. By (1) a summand is nonzero on the ambient cover and this
persists on a general path. Vanishing of \(U\) would give vanishing
of every \(|I|\)-subset sum by the symmetric packet action. Single
exchanges force all terms equal, and hence zero, a contradiction.

The [five-form calculation](E6_ALL_SPECTRAL_REVIEW.md), §2,
applies unchanged. Every entry of \(B/\det B\) is a signed
coefficient of a log five-form. At finite primes on the ordered
normalization of index \(e\) it has order \(> -e\). At a root
wall division by \(\Phi\) gives order \(> -2e\), sufficient
because the local Lie marking is a double cover. Thus
\(U f^*\beta\) is regular away from poles for regular \(\beta\).
At infinity the corresponding order of the individual quotient
is at least
\[
                            (5+36-20)e=21e .
\]
These orders survive any of the prescribed pole multiplicities,
proving (2). The function \(\sum_{i\in I}\chi(t_i)\) has poles
bounded by \(f^*A\) and does not descend to \(Y\), as in
[the interpolation theorem](E6_ALL_INTERPOLATION.md), §3. Its
§2 applies replacing 6 by 21. The double-pole cancellation leaves
a section of degree \(2d-40m<0\), and the difference of two
interpolants has pole degree at most \(2d-20m<d\).
This proves the stated arithmetic consequence.

## 2. Local tests at critical points

Suppose the contraction in (1) vanishes identically for some
nonzero \(T\). Write \(T(sh)=s^j(T_j(h)+s T_{j+1}(h)+\cdots)\)
with \(T_j\ne0\), using zero for absent terms. A critical point
\(t_0\) with nonsingular Hessian admits inverse germs for all
targets \(sh\) as \(s\to0\). Divide by \(s^j\) and take the limit.
\[
                      \operatorname{tr}(T_j(h) B(t_0))=0.      \tag{3}
\]
The same argument applies when a general ray \(sh\) admits a
Puiseux inverse tending to \(t_0\). We give the details of this
condition below. We can use all Weyl translates of \(t_0\) in (3)
with the **same** \(h\). The identity element itself is a
critical point with nonzero scalar Hessian by irreducibility
and positivity of the second moment. Its third derivative
vanishes by absence of an invariant cubic. Thus the constant
and linear terms of the divided identity at that inverse give
\(\operatorname{tr}T_j(h)=\operatorname{tr}T_{j+1}(h)=0\).
For the rest of the proof write \(T\) for \(T_j\). Only at
first order at scalar Hessians could \(T_{j+1}\) enter, and
there it contracts to zero by this second trace identity.

Let \(v=\omega_1\), \(r=(v,v)=4/3\). On the axis
\(t(u)=\exp(uv)\), the Weyl subgroup of type D5 fixing \(v\)
acts irreducibly on \(v^\perp\). Hence \(F(t(u))\) is parallel
to \(v\). The Hessian has eigenvalues \(b_1,b_5\) along the axis
and its perpendicular space, of multiplicities one and five.
The squares \(\nu\otimes\nu\) for \(\nu\in Wv\) span the full
21-dimensional symmetric square, as checked below. Thus (3)
at an axial critical point with \(b_1\ne b_5\) forces \(T=0\)
by subtracting the scalar part of the Hessian.

### If just one Hessian eigenvalue vanishes

A general ray still has the required inverse. Use logarithmic
coordinates \((y,x)\) centered at \(t_0\) in the Hessian kernel
and its orthogonal complement. For a target \(s(a,b)\), solve
\(D_x\chi=sb\) by the implicit function theorem as \(x=x(y,sb)\).
The reduced function \(\chi(y,x(y,0))\) is nonconstant. If the
kernel is the axis this is the original axial character since
the transverse derivative vanishes identically there. If the
kernel has dimension five, constancy would make all first
derivatives vanish on the graph of \(x(y,0)\), a hypersurface.
This would give a repeated component of \(\chi-\chi(t_0)\).
That is impossible by the
[reduced-edge argument](E6_ALL_PATH_REVIEW.md), §3. The Newton
polytope and the multiplicity-one edge strings are unchanged
since zero is interior to the weight polytope.

Write \(P\) for the first nonconstant homogeneous term of this
reduced function, of degree \(j\ge3\). Its gradient is dominant.
For one variable this is immediate. In five variables \(P\) is
D5 invariant by uniqueness of the implicit solution. Here is a
general argument for an essential irreducible reflection group.
If there is a relation \(Q(\nabla P)=0\), take one of least
positive degree. Then \(L(y)=(\nabla Q)(\nabla P(y))\) is
generically nonzero by minimality. Differentiation gives
\(D^2P\,L=0\). Thus the derivation \(L\cdot\nabla\) kills all
entries of \(\nabla P\) and of \(L\) itself. Taylor expansion
gives \(\nabla P(y+sL(y))=\nabla P(y)\) for every scalar \(s\).
The span of the image is the whole space by irreducibility and
the image closure is irreducible, so the general image avoids
every reflecting hyperplane. But the nonconstant line just
found meets some reflecting hyperplane since its normals span.
Its image there lies on that hyperplane by equivariance, a
contradiction.

Substitute \(s=\epsilon^{j-1}\), \(y=\epsilon w\) in
\(D_y\chi(y,x(y,sb))=sa\) and divide by \(s\). The equation at
\(\epsilon=0\) is \(\nabla P(w)=a\) since the mixed Hessian
block at \(t_0\) vanishes. Dominance and characteristic zero give
a regular solution for general \(a\), which lifts by the implicit
function theorem. This proves (3) also in the singular case used
here.

### If the Hessian is a nonzero scalar

Expand the inverse at target \(sh\) to first order in \(s\).
The first-order change in log coordinates is \(sh/b_1\). Thus
\[
                  \operatorname{tr}\big(T(h)D^3\chi(t_0)[h]\big)
                    =0 .                                     \tag{4}
\]
The D5-invariant cubic has only two terms, a combination of
\((v,y)^3\) and \((v,y)(y,y)\). Indeed the even sign changes and
permutations on \(v^\perp\) admit no invariant linear or cubic
form and just one quadratic form up to scalar.

If the first term has nonzero coefficient, (4) at the Weyl
translates and the trace condition give a constant \(c_0\)
such that for general \(h\), writing \(S=T(h)\),
\[
              (\nu,S\nu)=c_0\,\frac{(\nu,Sh)}{(\nu,h)}
                              \quad(\nu\in Wv).
\]
For \(c_0=0\) the square span forces \(S=0\). Otherwise multiply
by \(\nu\) and sum. The left hand side vanishes because the
third moment is a Weyl-invariant cubic, necessarily zero.
Consequently
\[
        M_h Sh=0,\qquad M_h=\sum_{\nu\in Wv}
                                      \frac{\nu\otimes\nu}{(\nu,h)} .
\]
The kernel of \(M_h\) is exactly \(\mathbb C h\) generically.
Indeed \(M_h h=0\) by the orbit sum. At \(h=v\) the operator
commutes with D5 and has trace 45 since the pairings with \(v\)
are \(4/3,1/3,-2/3\) with multiplicities \(1,16,10\). Thus
it is nonsingular on \(v^\perp\). It follows that \(Sh\)
is parallel to \(h\), so \((\nu,S\nu)\) is constant across
the orbit. This forces \(S\) scalar by the square span,
and zero since its trace is zero.

Hence if \(T\ne0\), the axial derivatives at every such point satisfy
\[
                             b'_1=3b'_5,                       \tag{5}
\]
where primes are derivatives in \(u\). This follows by evaluating
the remaining polarized cubic on the unit axial vector three
times and on that vector with two equal unit perpendicular
vectors.

## 3. Character moments and critical values of a rational function

Set \(C=(\lambda,\lambda+2\rho)>0\). In logarithmic coordinates
\(x\) let \(\chi(x)\) now denote \(\chi(\exp x)\). The Weyl
character and denominator identities give
\[
  \Delta_V\chi+\sum_{\alpha>0}
        \coth((\alpha,x)/2)D_\alpha\chi=C\chi .                \tag{6}
\]
Indeed multiply \(\chi\) by \(\prod_{\alpha>0}2\sinh((\alpha,x)/2)\)
and apply the ordinary Laplacian. The product, an alternant, has
eigenvalue \(\|\lambda+\rho\|^2\) while the denominator has
eigenvalue \(\|\rho\|^2\). At a wall the singular summand extends
by symmetry. For a perpendicular Hessian eigenvalue \(b\) on
the normal root line it contributes \(2b\).

At the origin, write \(R_x=(x,x)\). Through degree four the
normalized character is
\[
 \chi(x)/\chi(0)=
      1+\frac{C}{2\cdot78}R_x+
        \frac{C(C-4)}{8\cdot78\cdot80}R_x^2+O(\|x\|^5).         \tag{7}
\]
Here the Weyl invariants of degrees one and three vanish and
degrees two and four are spanned by \(R_x,R_x^2\). This can be
seen from the basic degrees \(2,5,6,8,9,12\), or by the
independent finite test below. In (6) the Laplacian plus the
leading \(2/(\alpha,x)\) terms take \(R_x\) to \(2\cdot78\)
and \(R_x^2\) to \(4\cdot80 R_x\). The next terms
\((\alpha,x)/6\) applied to \(R_x\) give \(4R_x\) since
\(\sum_{\alpha>0}(\alpha,x)^2=12R_x\) by invariance and trace.
This gives (7).

On the minuscule axis put \(z=e^u\), \(\phi(u)=\chi(uv)\),
and
\[
 \begin{split}
    a&=(\lambda,\omega_1),\qquad b=(\lambda,\omega_6),\\
    \phi(u)&=e^{-bu}P(z),\qquad
    M(z)=\phi'/\phi=zP'(z)/P(z)-b,\qquad U_0=Cr .
 \end{split}
\]
Here \(a,b>0\), \(P\) is a polynomial of degree \(a+b\), and
\(P(0)\ne0\). These are the extreme weights in the minuscule
direction, since the longest element takes \(\omega_1\) to
\(-\omega_6\) and the other weights differ by root-lattice
vectors. The rational function \(M\) has values \(-b,a\) at zero
and infinity. Its finite zeros occur only where \(\phi\ne0\),
because every distinct nonzero root of \(P\) is a pole of \(M\).
The fractional exponents of \(\phi\) cause no ambiguity in \(M\).
Primes on axial functions, including \(M\) below, mean
\(d/du=z\,d/dz\), except that \(P'(z)\) in this display is
the ordinary polynomial derivative.

For \(z\ne1\) there are 20 positive roots perpendicular to \(v\)
and 16 pairing to one. Equation (6) on this axis reads
\[
       b_1+45b_5+\frac{16}{r}\frac{z+1}{z-1}\phi'=C\phi,
       \qquad b_1=\phi''/r .                                  \tag{8}
\]
Assume for contradiction \(T\ne0\) in (1). At a zero of \(M\)
other than 1 the right hand side is nonzero. Thus \(b_1,b_5\)
cannot both vanish. Section 2 forces \(b_1=b_5=C\phi/46\),
and then (5) applies. Differentiating (8) at that point gives
\(16b'_1+16(z+1)b_1/(z-1)=0\), so
\[
       M'=U_0/46,\qquad M''/M'=-(z+1)/(z-1) .                 \tag{9}
\]
At \(z=1\), (7) gives \(M=0\), \(M'=U_0/78\), \(M''=0\).
In particular **all** the zeros of \(M\) are simple.

## 4. The forced fourth moment

List the zeros as \(z_1=1,z_2,\ldots,z_k\) and put
\[
     c=46/U_0,\quad \delta=32/U_0,\quad N=k-1,\quad
     X=39+23N .
\]
Partial fractions of \(1/M\), including its constant at zero,
give
\[
       \frac1M=-\frac1b+c\sum_{i=1}^k\frac z{z-z_i}
                                +\delta\frac z{z-1}.
                                                                    \tag{10}
\]
Consequently \(1/a+1/b=ck+\delta\). Put
\[
      l_i=\tfrac12+\sum_{j\ne i}\frac{z_i}{z_i-z_j},\qquad
      r_i=\frac{z_i+1}{z_i-1}\quad(i\ne1).
\]
The constant term of \(1/M\) in \(\log(z/z_i)\) is
\(-M''(z_i)/(2M'(z_i)^2)\) in the axial derivative convention.
For \(i=1\) it is zero, and for \(i\ne1\) it is \(c r_i/2\).
Using (10) yields
\[
               l_1=1/(bc)-8/23,\qquad
               l_i=l_1+(7/46)r_i\quad(i\ne1).                 \tag{11}
\]
Each unordered pair contributes one to the double sum for
\(\sum_i l_i\), so \(\sum_i l_i=k^2/2\).
Also \(\sum_{i\ne1}r_i=k-2l_1\) directly from \(l_1\).
Summing (11) therefore gives \(l_1=k/2\) since \(k\ge1\).
In particular
\[
        a=b,\qquad 3aX=4C,\qquad \sum_{i\ne1}r_i=0 .           \tag{12}
\]
For the second equality use \(2/a=ck+\delta=2X/U_0\).

For \(i\ne1\), rewrite (11) as
\[
       \sum_{\substack{j\ne i\\ j\ne1}}\frac{z_i+z_j}{z_i-z_j}
                        =-\frac{16}{23}r_i .
\]
Multiply by \(r_i\) and sum. Each pair on the left contributes
\((r_i-r_j)(z_i+z_j)/(z_i-z_j)=1-r_i r_j\). By (12),
\[
                 \sum_{i\ne1}(1-r_i^2)
                         =\frac{N(23N+32)}{55}.               \tag{13}
\]
These identities include the empty sum when \(N=0\).

At \(z=e^u=1\) compare the coefficients of \(u\) in the Laurent
series for \(1/M\). From (7) it is
\[
              \frac12\left(1-\frac{78(C-4)}{80C}\right)
                     =\frac{C+156}{80C}.
\]
From (10), using \(z/(z-1)=1/u+1/2+u/12+\cdots\), it is
\[
               \frac{78}{12 U_0}
                 +\frac{46}{4 U_0}\sum_{i\ne1}(1-r_i^2).
\]
Equate the two, substitute \(U_0=4C/3\) and (13), and obtain
\[
       C=234+\frac{138}{11}N(23N+32),\qquad
       11C=6X^2-276X+4212 .                                   \tag{14}
\]
The endpoint \(a=b\) is integral because \(3a\) and \(a+b=2a\)
are integers. Combining (12) and (14) gives
\[
                   33aX=24X^2-1104X+16848 .
\]
Hence \(X\mid16848\) and \(X=39+23N\) for \(N\ge0\). The only
possibilities are \(39,108,936\). The latter two both give
\(24X-1104+16848/X\equiv27\bmod 33\), impossible. Thus
\(X=39,\ a=b=8,\ C=234\).

## 5. The remaining weight

In Dynkin coordinates \(d_i\ge0\), test
\[
 (4,3,5,6,4,2)\cdot d=(2,3,4,6,5,4)\cdot d=24,\qquad
              d^t(3A_{\rm Cartan}^{-1})(d+2\mathbf1)=702 .
\]
All coordinates are bounded by the first two equations.
The only solution is \(d=(1,1,1,1,1,1)\), as checked below.
This is \(\lambda=\rho\).

Instead use any root axis \(\alpha\). At its torus point put
\(z=e^u,\ q=z+z^{-1}\). The doubled Weyl denominator gives
\[
   \chi_\rho(u\alpha)=
      \prod_{\gamma>0}2\cosh(u(\alpha,\gamma)/2)
           =2^{15}q(q+2)^{10}.
\]
Indeed 15 positive roots are perpendicular, 20 have absolute
pairing one and one has absolute pairing two. At \(q=-2/11\)
the first derivative vanishes and the character does not.
The transverse Weyl group is A5, irreducible on the perpendicular
space. Thus this is a critical point and its Hessian again has
two eigenvalues. The axial eigenvalue divided by the character
is \(66\), using \((q')^2=q^2-4\) and the axial squared norm two.
Equation (6) gives the transverse ratio
\((234-66)/35=24/5\). Both are nonzero and unequal. Now (3)
for all root translates forces \(T=0\) since the squares of roots
span the symmetric square. For example sums of simple roots along
all paths in the E6 tree are roots. Their squares give all mixed
terms by subtracting the squares of the paths with the first,
last, or both endpoints removed. This contradiction proves (1).

## 6. Reproduction

Run the [integer checker](tools/check_e6_all_hessian.py) from
the borel directory.

~~~sh
python -B tools/check_e6_all_hessian.py
~~~

It generates both Weyl orbits by simple reflections, checks the
minuscule square span and the five-column tensor witness, bounds
the low invariant dimensions by modular rank, and verifies the
finite integer reductions in §§4–5. The character identities
and the uniform critical-point argument are the proof, with
no cutoff on the original labels.
