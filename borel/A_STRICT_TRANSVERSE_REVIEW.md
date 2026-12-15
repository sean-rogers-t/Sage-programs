# Independent audit of the transverse scale in strict type A

I checked [the two-rate scale argument](A_STRICT_TRANSVERSE_SCALE.md)
using coefficientwise valuations in the formal Taylor series. I found
no gap in the scale proposition under the stated two-rate bounds.
This audit concerns the proposition. It does not exclude competitors
or settle oddness.

## Order conventions

Use \(\nu\) lexicographic with \(\epsilon\) first.
\(O(\epsilon)\) here means at least \(e=(1,0)\), including the second
component. All \(o(1)\) have strictly positive joint order.
For a formal power series, impose lower bounds on each coefficient.
When \(b-p=(0,t)\) with \(t>0\), powers of the ratio of the scaled
increment to a root pin **need not** eventually reach positive
primary order. No such cofinality is needed.

At the vertex the lowest determinant comes from the rank-one
highest-weight matrix and \(r-1\) distinct first-lowering matrices.
Their squared minors are \(a_l^2\). A higher power of \(\epsilon\)
cannot intervene after the \(\delta\) refinement. Among these
minors, omitting \(i\) or \(j\) minimizes the refined order. Solving
the two leading conditions on \(X_i,X_j\) uses
\(X_j/X_i=-a_j^2/a_i^2\) and \(X_i^{q a_i}X_j^{q a_j}\) fixed.
The determinant factor is a nonzero multiple of \(a_i+a_j\).
For \(v\in\ker\lambda\) as chosen there,
\(\alpha_j(v)=-a_i\alpha_i(v)/a_j\). Hence the normal coordinate
is \(-\alpha_i(v)X_i(1+a_j/a_i)\), as required.
The real sign choice concerns a suitable pair. For arbitrary
prescribed indices the sign-product condition must still be checked.

## The derivative bounds

The normalized scalar at zero is bounded in the joint valuation.
In its \(\epsilon\)-Euler equation the logarithmic derivative of the
normalizing unit has zero primary residue. A negative leading joint
order in the scalar, even one of primary order zero and negative
secondary order, cannot have primary order \(A>0\). It therefore
cannot cancel in the differentiated scalar equation, whose gradient
term is bounded. Differentiating the gradient equation gives
\(D^2g(0)(w+o(1))=A\lambda+o(1)\). The small vector belongs **inside**
the Hessian until boundedness of that Hessian is known.

The primary face after removing its monomial has at least two
different weights since its value cancels. Its positive-height
affine hyperplane contains at most one point of the radial line.
Thus the projected exponential sum has a nonconstant Taylor
coefficient of negative primary order before rescaling. Finiteness
of the weight list bounds all derivative orders from below. The
maximum for \(b\) has positive primary component and is attained.

If \(p\ge b\), then \(p\) itself has positive primary order. The
affine pin equation at that scale is
\[
      \alpha(X)=-\tau^{-p}\log(s^\alpha).
\]
Its constant has order zero and nonzero residue. The lowest
coefficient of the entire scaled gradient is radial, and Hessian
symmetry makes its scalar factor depend only on \(\lambda(X)\).
This coefficient is a polynomial since the scaling has positive
primary order. On the reduced pin the linear coordinate
\(\lambda(X)\) is free, while \(\alpha\cdot\lambda\ne0\).
Consequently the root-wall vanishing contradicts that coefficient.
This proves \(b>p\).

Write \(G_b=G(\tau^b X)\). Once \(b>p\), the divergence equation
gives, coefficientwise,
\[
 \operatorname{div}_X G_b=\tau^b(\kappa g_b-d_b\cdot G_b),\qquad
 d_b=O(\tau^{-p}).
\]
Were the leading order \(l\) of \(G_b\) negative, the right side
would have order strictly above \(l\), using
\(g_b-g(0)=O(\tau^{b+l})\). A radial gradient of the form
\(\lambda P(\lambda(X))\) of zero divergence is constant, impossible
at such an order since \(G(0)\) is bounded. At order zero the same
argument gives exactly \(\lambda\).

Decompose \(G_b=u\lambda+V\) where \(V=\pi G_b\). Every coefficient
of \(V\) has order at least \(e\). The formal scalar \(u\) is an
invertible series over the valuation ring with residue one, so its
formal inverse has integral coefficients too. The projected
differentiated radial equation is
\[
 \Delta_X V=\tau^{2b}\big(
   \kappa V-\pi(Dd)_b(u\lambda+V)-\pi(DG)_b d_b\big).
\]
The Hessian \((DG)_b\) is symmetric and
\(\pi(DG)_b=\tau^{-b}D_X V\).
After division by \(\epsilon\), the errors other than
\(-\tau^{2b-e}u T_b\) have orders bounded below by \(2b\),
\(2b-2p\), and \(b-p\), respectively. All are strictly positive.
The left side is integral. Multiplying by \(u^{-1}\) proves the
bound for every coefficient of \(T_b\) **before** reducing it.
This justifies the step even for a purely secondary gap \(b-p\).

## Sharp pin and tie checks

For \(\nu(s^\alpha-1)=p>0\), the leading term of the second
logarithmic derivative of \((z+1)/(z-1)\) at \(z=s^\alpha\)
is \(4/(s^\alpha-1)^3\). All smaller positive pins have
strictly higher order. Ratios of nonzero valuation have bounded
drift derivatives. Hence the possible cancellation in the scaled
linear term is precisely the projected matrix in the main note.
If its projection vanished, the symmetric zero-row-sum matrix
would be \(c\lambda\lambda^t\). One active off-diagonal forces
\(c\ne0\). All pairs of nonzero entries of \(\lambda\) must
then realize the same pin order. Ratios multiply, so their leading
differences add. The prescribed cubes would also add since they
are proportional to differences of reciprocals of the corresponding
weights. Three distinct nonzero entries exist and
\(3xy(x+y)\ne0\) for their pin differences. Thus cancellation is
impossible, and \(b-3p\ge e-2b\).

For \(p=0,\ b<e/3\), the transverse Hessian has positive order.
Symmetry and the bounded trace from the undifferentiated radial
equation make the whole Hessian bounded. Its residue is radial, so
the differentiated gradient equation forces \(\lambda(w)\ne0\).
The constant and unscaled linear drift projections have positive
order at least \(e-2b\) and \(e-3b\). Both unprojected residues kill
\(w\), since a nonzero drift derivative requires a ratio of joint
valuation zero. Hence the unprojected residues vanish as well.
The linear off-diagonal entries force every tied ratio to reduce
to \(-1\). The tied classes now have size at most two. A surviving
pair contributes a nonzero vector to the constant term, with
support disjoint from all other pairs. No tie is possible. A
strict joint ordering of letters gives a unique extremal weight,
contradicting the canceled leading output.

Finally each degree-\(j\) drift term after scaling has order at
least \((j+2)(b-p)-e\). The resulting linear, constant and zero
ranges follow with their stated strict inequalities.
