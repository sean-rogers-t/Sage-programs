# The critical-value obstruction when the target is perpendicular to the facet

## 1. A different normal parameter

Use [the F4 height test](F4_HEIGHT_REDUCTION.md), at least two
positive labels, and an escaping critical inverse on a connected
facet. Write \(e\) for its growth vector of omitted gap one,
\(a\) for the corresponding face height, and \(m\) for the Weyl
transform of the original leading target. Here
\[
                              m(e)=0 .
\]
The two end coweights are coroots, so in the vertex frame we can
take \(e\) to be the coroot of a simple inactive root of the same
length, by using the inactive Weyl group. This additional freedom
is only in the vertex frame. Let \(E=e^\perp\) in the facet frame,
\(W=E\cap\ker m\), and fix \(\nu\in E\) with \(m(\nu)=1\).
Use \(v_0=w+s e\) for a general vector of \(\ker m\).
Let \(P=P(w,s)\) be the support of the leading transverse
vertex fold with the sign chosen so \(P=v_0\cdot Y\) for
\[
         F=\epsilon^{-A}(m+\epsilon Y+\cdots).
\]
In particular \(P_s=Y(e)\). Put \(f=P^A\) and
\(\mathcal E=\mathbb C(w,s,f)\), a field of one variable over
\(\mathbb C(w)\). We prove a second degree obstruction
\[
                  D_e=[\mathcal E:\mathbb C(w,f_s)] .           \tag{1}
\]
The distinction is important: the other
[polar length proof](F4_SINGLE_FACE_REVIEW.md), §5, fixes the
leading radial coefficient using \(m(e)\ne0\). Here that
coefficient must be allowed to vary.

### A simple zero of \(f_s\)

By the [slice theorem](F4_SUPPORT_DEGREE.md), \(P\) has degree
\(b A/g\) over the affine normal. Active scaling on one primitive
slice realizes all \(A/g\) multiples of \(P\) by these roots of
unity. No two further branches have the same \(A\)-th power:
they would differ by a constant in \(\mu_A\), hence have
proportional transverse targets by differentiation. Scaling
the active letters by this constant leaves the full radial
level fixed, so separation between **all** slices recovers the
same point up to scaling. Consequently \(\mathcal E\) is
precisely the field of the [angular Gauss solutions](F4_GAUSS_COUNT.md)
over the general normal, of degree \(b\).

The function \(f_s\) has a simple zero on the general curve,
above \(s=0\). Use the controlled fold of
[the mixed calculation](F4_MIXED_GEOMETRY.md), §2, choosing
the angular identity and active masses there. The normal is
purely active and hence in \(W\). At this point the full map
from log letters to the unscaled normal \(v=M_U^{-1}\lambda\)
has invertible derivative by §1 of the height test. Varying the
normal in the pure inactive direction \(e\) gives log displacement
\(-H^{-1}M_U e\), where \(H=D^3 U(v,-,-)\). Both matrices
are block diagonal in centered letters and \(H\) has positive
definite real inactive block. The first radial change vanishes
because \(\lambda\) kills the inactive space. After imposing
the radial level the derivative of the transverse target in
this direction therefore pairs with \(e\) as a nonzero
multiple of
\[
                       (M_U e)^t H^{-1}(M_U e) .
\]
Here \(M_U\) is real and invertible at the unscaled point.
The first derivative \(P_s\) vanishes by inactive reflection
symmetry. These properties persist above general \(w\) at
\(s=0\). Indeed the local inverse is unique and equivariant
under the reflection, whose fixed hyperplane is \(s=0\).
For supports \(23,123,234\) the same assertion follows
directly from the twin factors in §3 below. This proves the
simple zero and nonconstancy. In particular \(P_s\ne0\)
generically.

## 2. A length inequality on an angular chart

Assume a fixed angular center, with
\(t=u^{-e}t_*\exp Z,\ Z\in E,\ Z\to0\). Write
\[
 \phi=u^a\chi(t),\quad G=\partial_Z\phi,\quad
 R=(a-u\partial_u)\phi,\quad
 p=\operatorname{ord}_\epsilon u,\quad
 \delta=1/p,\quad d=a-A\delta,\quad \gamma=d+\delta.
\]
Thus \(G,R\) are the angular and radial components of \(u^a F\),
using evaluation on \(e\) for the latter. Put
\(\epsilon=\beta u^\delta(1+o(1))\). The orders of \(G,R\)
are \(d,\gamma\), respectively. All orders in this section
refer to \(u\).

**Proposition.** Suppose the angular initial homogeneous term
\(Q\) of the face has degree \(j\ge3\). Assume the projective
polar \(\partial_w Q\) is smooth for general \(w\in W\),
and \(p>j-2\). Then competition requires
\[
                             D_e\le (j-2)^3 .                  \tag{2}
\]
This is a project deduction. The degree on the left will be
computed or bounded from the vertex family without using the
competing face.

**Proof.** The angular rows of the conormal equation first give
\(\operatorname{ord} Z\ge1/(j-2)>\delta\).
Otherwise the order-\((j-2)\operatorname{ord} Z\) term is the
gradient of the leading polar at a nonzero point. Every changed
coefficient has integral radial order at least one, and mixed
radial entries from the leading face have angular degree at
least \(j-1\). Thus \(d\ge1\) by the expansion of \(G\).
Write a dot for logarithmic differentiation along the arc in
\(u\). Then
\[
         \dot\phi=a\phi-R+G\cdot\dot Z,\qquad
         d_{\rm par}\phi=G\cdot d_{\rm par}Z .
\]
The last products are of order greater than \(\gamma\), where
the parameter derivatives are taken at fixed \(u\).
Since \(\gamma<a\), \(R\) has leading coefficient
\[
                        r=\beta^{1-A}P_s\in\mathbb C^\times .    \tag{3}
\]
Indeed the coefficient of \(\phi\) at that order is
\(r/(a-\gamma)\), constant by the parameter equations.
In particular \(\beta\) need not be constant.

Let \(v=v_E+s(u)e\) be the moving conormal, \(s(u)\to s\).
For \(H_Z=\phi_{ZZ}\) we have the exact identity
\[
         H_Z(v_E+s(u)\dot Z)=s(u)(\dot G-aG).
\]
As \(\dot Z=o(u^\delta)\), the vector on the left in parentheses
has the form \(w'+u^\delta\tau'\nu\) with \(w'\in W\),
\(w'\to w\), and
\[
            \tau'\longrightarrow
          \tau=-\frac{A-1}A\,\beta P .
\]
For the last equality differentiate the vertex target along
\(\epsilon\), using \(v\cdot dF=0\). In particular
\[
             \tau^{A-1}=\left(-\frac{A-1}A\right)^{A-1}
                                      \frac{f_s}{Ar}.           \tag{4}
\]
The binomial for \(\tau\) over \(\mathcal E\) is irreducible
by the simple zero proved in §1, using the corresponding
discrete valuation. Thus \(w,\tau\) are independent parameters.
Characteristic zero gives separability. We can use \(w',\tau'\)
as the new fixed parameters in series in \(u\), as in
[the implicit parameter argument](F4_POLAR_REVIEW.md), §2:
after a finite Puiseux extension the substitution is the identity
on reduction in these parameters and lifts on finite separable
coefficient fields. We make this substitution after forming
the dotted identity.

Consider the angular polar over \(K=\mathbb C(w,\tau)\)
\[
                        L=(w+u^\delta\tau\nu)\cdot G .
\]
At the competing point the gradient in \(Z\) has order at
least \(d\). The coefficient of \(u^\gamma\) in its value
is, by the vertex conormal identity,
\[
                  B=\beta^{1-A}P/A-sr .
\]
The dotted correction contributes strictly later. The coefficient
has degree **exactly** \(D_e\) over \(K\). Indeed
\[
     B=-\tau\beta^{-A}/(A-1)-sr,\qquad
                       \partial_\tau B=\beta^{-A}.
\]
The derivative follows by (3) and the formula for \(\tau\),
differentiating with \(w\) fixed. Hence \(B\) recovers
\(\beta^{-A}\) and \(s\) in \(K(B)\), and then \(f\) by the
\(A\)-th power of \(\tau\). Conversely \(\beta^{-A}\) lies
in \(\mathcal E(\tau)\). By the tower law and (4) the degree
is (1), since adjoining \(\tau\) has degree \(A-1\) over both
\(\mathcal E\) and \(\mathbb C(w,f_s)\). In particular \(B\ne0\).

It remains to justify comparison despite the gradient error of
order only \(d\). The central angular gradient algebra is of
length \((j-2)^3\) by smoothness of the projective polar and
the homogeneous complete intersection calculation. Interpolate
the gradient from zero to the actual error by multiplying the
latter by an independent \(\xi\). Every solution in the local
algebra has \(\operatorname{ord} Z\ge 1/(j-2)\) by the same
initial-form calculation as above, since \(d\ge1\).
Therefore \(\partial_\xi L=\partial_Z L\cdot\partial_\xi Z\)
has order at least \(d+1/(j-2)>\gamma\). The characteristic
polynomial argument of [the polar comparison](F4_SINGLE_FACE_REVIEW.md),
§5, now gives a nonzero equation over \(K\) for \(B\) of
degree at most \((j-2)^3\), with no assumption of simple
solutions. This proves (2).

## 3. Evaluating the second degree

Write \(s\) for the normal coordinate along the inactive coroot
as before. Rescaling it by a nonzero constant, or translating
it by a linear form in \(w\), does not change the field degree.
On the unimodular charts \(23,123,234\), the inactive end \(i\)
occurs in two twin factors of equal exponent \(a_i\) and no
other factor. Hence
\[
           f=C(w)(s-s_1)^{a_i}(s-s_2)^{a_i},
      \qquad D_e=2a_i-1
\]
with distinct \(s_1,s_2\). This follows from
\(v_j=b_j/z_j'\) in the unimodular coordinates before active
rescaling, and the coroot pairings on the two roots are
opposite. In particular \(D_e\ge9\) on 23 and \(D_e\ge11\)
on 123 and 234. Here the **actual** coefficients \(a_i\)
occur even if they have a large common divisor.

For clarity we give lower bounds also on several nonunimodular
charts. In the centered coordinates and with the actual heights
of [the Gauss count](F4_GAUSS_COUNT.md), §1,
\[
                        f=C\prod Q_i^{a_i}, \quad C\ne0 .
\]
Indeed the letters before scaling are \(a_i/Q_i\), and the
normal pairing before scaling is constant. Each branch over
\(s=\infty\) with growth \(f\sim c s^b\), \(b>1\), contributes
at least \(b-1\) to (1), by differentiating. In counting branches
we use the equality of the field of \(f\) with the Gauss field
in §1. We only need branches obtained at simple nonzero critical
solutions of the leading angular equations as \(s\to\infty\).
The Gauss count exhausts the degree of (1) there in the
notation of that note, namely the angular equations before the
present derivative test. Thus a solution varying over the
general normal and avoiding the listed extra factor does count.

* For 12 choose the angular coroot changing the first two
  defining letters oppositely. All inactive roots are conjugate
  in this A2. The changed attachment has leading coefficient
  \((X-Y)(2X+2Y+Z)\) at \(s\), with \(XYZ=1\). Its two simple
  critical points in ratios satisfy \(Z=4(X+Y)\) and
  \((X-Y)^2=-3(X+Y)^2\). Indeed the log derivative in \(Z\)
  must be \(2/3\) and those in \(X,Y\) equal. This gives
  \(D_e\ge2(a_2-1)\ge16\).
* For 34 the attachment is linear and its critical letters
  are inverse to its three coefficients up to scale. Thus
  \(f\) is a nonzero factor in \(\mathbb C(w)\) times the
  product of the three coefficients raised to \(a_3/3\).
  Exactly two coefficients vary linearly in \(s\). Hence
  \(D_e=2a_3/3-1=4d_3+2d_4-1\).
* For 13 and 24 take the terminal inactive root (4 and 1,
  respectively). In §4 of the Gauss count the second attachment
  has leading coefficient \(P C'\). The first stays fixed.
  Its special choice proportional to \(T\) suffices for testing
  simple critical points; these persist for general values of
  the other normal variables. At \(T'=0,C=0\) there is such
  a point, giving \(D_e\ge a_3-1\ge9\) on 13. On 24 use
  also \(T^2=1/(1+2h), C=0\) as there. These give three in
  the angular root letters and \(D_e\ge3(a_2-1)\ge21\).
* For 124 take the leading product for the two varying
  attachments \((2TT')^{a_2}(T')^{a_4}\).
  The critical ratios satisfy \(T^2=4a_2/(2a_2+a_4)\), giving
  \(D_e\ge2(a_2+a_4-1)\). On 134 the two attachments with
  nontrivial angular factors both become multiples of \(T'\)
  to leading order. The simple critical ratio \(T=0\) gives
  \(D_e\ge a_1+a_3-1\).

These lower bounds are recorded only where needed. For
example the formula for 34 by itself does not give \(D_e>8\)
when \((d_3,d_4)=(1,1),(1,2)\).

## 4. A version using a shrinking angular neighborhood

For a fixed center the same coefficient comparison applies
without an isolated central polar if one proves the following
two estimates. Assume every coordinate of the competing
displacement has order greater than \(\delta\). This suffices
for (3), (4) and the leading critical-value formula, without
the smooth-polar hypothesis. Pick a rational
\(r_0>\delta\) strictly below the displacement orders.
Use a closed cylinder with all radii constant multiples of
\(|u|^{r_0}\). Suppose that for small positive \(u\) the
equations
\[
              d_Z L=\xi\, T_*(u),\qquad 0\le \xi\le1
\]
have no solutions on its boundary and at most \(M\) solutions
with lengths in it, where \(T_*(u)\) is the substituted
gradient at the moving competitor. Then \(D_e\le M\).

For the application one must check the following detail about
the conjugate solutions. Either the same count holds for every
radius multiplier in a fixed finite enlargement of the cylinder
containing all conjugate limits, or solutions in the cylinder
have order **strictly greater** than \(r_0\). We use the latter
condition. The proof of [the deformation comparison](F4_PARTIAL_BASES.md),
§6, works at each small positive \(u\). The solutions over
\(\xi=1\) lift to paths to \(\xi=0\) by properness within
the cylinder and finiteness. On each path integration by parts
in \(dL=\xi T_*\cdot dZ\) bounds variation by
\(O(u^{d+r_0})=o(u^\gamma)\). The algebraic equations in torus
letters at zero, with \(w,\tau\) fixed generally, give a
Puiseux branch having the same leading value coefficient.
Its coefficient conjugations preserve the order condition and
are counted in the cylinder. This proves the assertion. In
this use all parameter choices and implicit inversions can be
made algebraically in torus coordinates over the normal function
field, then specialized at algebraically independent complex
parameters as in that reference.

## 5. The other inactive directions

We supply the remaining elementary lower bounds, using angular
coordinates as in [the exact Gauss count](F4_GAUSS_COUNT.md).
In particular for every support in the theorem \(D_e>8\),
except possibly the two small 34 labels of §3.

**13 and 24 at the intermediate inactive root.** The parameter
\(x\) of §4 of the Gauss count varies affinely with \(s\)
and \(y\) is independent and general, after normalization of the
active normal. Call the two active heights \(a',b'\) here.
Both are even. With \(j=1,2\) respectively and \(P=T,T^2-1\),
the critical value, up to nonzero factors constant in \(x\),
is
\[
             f=Q_1^{a'}(B_+ B_-)^{b'/2}.
\]
At \(t=u_{\rm ang}^{-1}=0\), with \(u_{\rm ang}\) the first
angular letter, \(B_\pm=t^{-j}(-1\pm y+jx+O(t^2))\).
Make the leading coefficient \(\ell=-1\pm y+jx\) zero
at \(x_0\). The next coefficient \(c\) of \(t^2\) in the
bracket is nonzero there for general \(y\), by \(P=t^{-1}+t\)
or \(t^{-2}+1+t^2\). The other \(B\) and \(Q_1\) have nonzero
leading terms. Set \(L=a'+jb'\) and \(t^2=\ell z\).
The critical equation \(t\,\partial_t\log f=0\) reduces to
\[
                       -L+b' c z/(1+c z)=0 .
\]
The solution is nonzero and simple, so it lifts. It gives a
pole of \(f\) of order \((L-b')/2\) at \(x_0\). There are
four distinct parameter values from the two signs and the
two ends of the first angular letter (reverse \(x\) at the
other end). Thus poles of \(f_s\) give
\(D_e\ge4(1+(L-b')/2)>8\). This calculation is over the
original root letters, using \(t^2\), and never at the extra
13 solution.

**14.** Write the active heights as \(a',b'\), with
\(h=b'/a'\) and \(A=a'+b'\). The coroot directions in the
spin letters, up to scale, permutation and sign, are
\((1,0)\) and \((1,1)\). In the latter direction the leading
attachments at \(s=\infty\) are \(T'C+TC'\) and \(T'+C'\).
In coordinates \(z=uv,\ y=u/v\) these are
\(2(z-z^{-1})\) and
\((\sqrt z-1/\sqrt z)(\sqrt y+1/\sqrt y)\).
There are two simple critical points at
\[
            y=1,\qquad 2a'(z^2+1)+b'(z+1)^2=0 .
\]
Thus \(D_e\ge2(A-1)\).

In direction \((1,0)\) the leading attachments at infinity
are \(T'C,T'\), with a simple point at \(T=0,C'=0\)
giving \(D_e\ge A-1\). In addition approach \(x=1\) in
the Gauss calculation with the angular coefficient \(y\)
there fixed and general. Write \(u_{\rm ang}=(x-1)^{-1}z\).
At leading order the product defining \(f\), after removing
\((x-1)^{-a'}\), is
\[
        (z((h+1)C+yC'))^{a'}(z-C+yC')^{b'} .
\]
At \(y=0\) the stationary equation in \(z\) gives
\(z=a'C/A\), with simple derivative at \(C'=0\).
The other equation after this elimination is criticality
of \(C^{2a'+b'}\), also simple there. These solutions
persist at general \(y\), so \(f_s\) contributes at least
\(a'+1\) at this further pole. Thus \(D_e\ge A+a'>8\).

In taking these poles, one can base change from \(\mathbb C(w)\)
to its algebraic closure and add the valuations on all resulting
components. The total degree is unchanged. Each listed branch
already solves the Gauss equations for the general normal by
deformation. Thus the estimates do not require a geometric
irreducibility assumption on the individual curves over fixed
values of \(w\).
