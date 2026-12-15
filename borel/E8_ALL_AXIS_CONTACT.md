# Why the exceptional quartic hyperplane cannot persist

In the [D6 quartic notation](E8_ALL_QUARTIC.md), suppose
\(Q_p=0\), the first term \(H_l\) is odd in \(h\), and
\(g_4\) is a nonzero multiple of \(e_2(Y_i^2)\).
Rescale the equation so the multiple is one. Assume the
lowest part of the repeated divisor is divisible by \(h\).
We show this is impossible. The proof uses both the restricted
operator equations and the [nonconstant axis restriction](E8_ALL_MOMENTS.md).
The highest weight remains arbitrary.

## Blowing up one coordinate hyperplane

Write \(Z=t(s,w)\) with \(w=(Z_2,\ldots,Z_6)\) now the five
independent direction coordinates. Work formally over
\(\mathbb R(w)\). Set \(P_w=\prod w_i,\ e=P_w^2\), and
\[
   H_l(s,w)=s f(w)+O(s^3),\qquad
   f=P_wJ,\qquad J=(H_l/h)|_{s=0}.
\]
The polynomial \(J\) is nonzero. In fact for each restricted
space \(V_m\), \(4\le m\le38\), the following two maps are
injective on the indicated parts.

* On the even part set \(h=e=0\).
* On the odd part first divide by \(h\) and then set \(h=e=0\).

Here \(h=e=0\) corresponds to setting two coordinate variables
to zero. The rank tests below prove both assertions on bases
and check that the two parities span each space. Equivalently,
these parts are separated by reflection of one of the coordinates.
The even part vanishes above degree 32.

Divide the full equation \(Q-g(\nabla H)+g(0)\) by \(t^p\)
after substitution. At \(t=0\) the result starts at
\(-s^2 f^2\|Df\|^2+O(s^4)\), where \(D\) here denotes the
five ordinary derivatives in \(w\). The coefficient is nonzero
since \(f\) is real and homogeneous of positive degree. Hence
the transformed repeated divisor has a simple zero at \(s=0\)
after removing its power of \(t\). This follows even if only
divisibility of its initial form by \(h\) was assumed. Its
formal root must coincide with the unique solution of the
stationary equation in \(s\). In particular the stationary
value must vanish identically.

## The first possible stationary value

Use infinity for an absent term. Define three positive even gaps.

* \(k_E\) is the first gap from \(l\) to an even-in-\(h\)
  term of \(H\). Write \(E\) for this term at \(s=0\).
* \(k_C\) is the first gap from \(p\) to an odd-in-\(h\)
  term of \(Q\). Write \(C\) for this term divided by \(h\)
  and evaluated at \(s=0\).
* \(v\) is the first gap from \(p\) to an even-in-\(h\)
  term of \(Q\). Write \(V\) for its value at \(s=0\).

Set \(k=\min(k_E,k_C)\). On the vector axis write the first
term of \(g-g(0)\) as \(c_0 Y_1^{2j}\), \(j\ge3\). This term
exists by the moment note. Its gap is \(b=(2j-4)(l-1)\).

At \(s=0\) the odd terms of \(H\) give purely axial gradients.
The first even perturbation adds \(t^{k_E}DE\) in the remaining
directions after dividing the gradient by \(t^{l-1}\).
Terms of \(g\) of degree above four have zero transverse
linear term on the axis by the D5 stabilizer. Thus the value
at \(s=0\) at the first possible order \(\min(v,b,2k)\) is
\[
            V-c_0 f^{2j}-f^2\|DE\|^2,
\]
keeping only terms at that order. At order \(k\) the derivative
in \(s\) contributes \(P_w C-2f^2(Df,DE)\), again keeping only
terms at the indicated gap. Indeed for the odd terms alone
the \(s\)-derivative of the axial gradient is zero and the
derivative of \(g\) on transverse vectors is zero there.
An even perturbation of that derivative in a higher-order
target term has strictly larger gap. If the displayed linear
coefficient vanishes, the stationary correction at order
\(2k\) is simply zero.

If \(\min(v,b)<2k\), cancellation is impossible. A nonzero
\(V\) stays nonzero on setting one more coordinate to zero,
where \(f\) vanishes. Otherwise \(k<\infty\) and the leading
stationary equation, by completing the square and multiplying
by \(T=\|D(f^2)\|^2=4f^2\|Df\|^2\), is
\[
 T\left(V-c_0 f^{2j}-f^2\|DE\|^2\right)
             +e\big(C-J(D(f^2),DE)\big)^2=0.                 \tag{1}
\]
Here \(V,c_0\) occur only for the respective ties \(v=2k,b=2k\),
and \(C,E\) only at their gap \(k\). At least one of \(C,E\)
is nonzero.

## Contradiction

When \(l\ge12\), \(p>38\) and \(Q=0\). For an even perturbation
of degree \(m=l+k\le32\), an axial tie would require
\(m-1=(j-1)(l-1)\). Both \(m,l\) are even, so \(j\ge4\) is
even and \(m\ge34\), impossible. Equation (1) now says that
\(DE\) and \(Df\) are parallel everywhere, by equality in
real Cauchy–Schwarz. Euler's identity makes \(E^{l-1}/f^m\)
constant on a nonempty open set and therefore as a rational
function. This contradicts the two-coordinate injectivity for
\(E\).

For \(l=6,10\) the odd leading space is one dimensional.
Use its checked generator, rescaling \(H\) and the argument
of \(g\) correspondingly and readjusting the common multiplier.
Expand (1) in the basis coefficients of \(V\), the possible
axial coefficient, and all unordered products of the basis
coefficients of \((E,C)\). For distinct indices we may divide
the polarized column by two. These columns are independent
over \(\mathbb Q\), hence also over \(\mathbb R\), for every
even \(2\le k\le38-l\). The axial column is needed only if
\(l-1\) divides \(k\), in which case \(j=2+k/(l-1)\).
This range includes all possibilities since \(p>l\). The
independence forces all the individual squares of coefficients
of \(E,C\) to vanish, a contradiction.

[The exact check](tools/check_e8_all_axis_contact.py) works in
the elementary symmetric functions of the five remaining
squares. It sets \(h=0\) in the invariant metric on expressions
independent of \(h\), which gives exactly the five-variable
metric. It checks injectivity, parity, the tie bounds and
the indicated column ranks.

~~~sh
sage -python tools/check_e8_all_axis_contact.py
~~~

This argument is local. It does not assume that the first
quartic is definite or that it is nonzero on a coordinate
axis. It excludes the repeated divisor only with the hypotheses
at the beginning of this note.
