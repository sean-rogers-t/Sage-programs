# Four active letters with a single outside end

This is a local strict type A deduction. It gives the simultaneous
classification for **all strictly dominant weights of
\(\mathrm{SL}_5\)**, including non-self-dual inputs. It uses a
more general obstruction for a product of linear forms with
one smoothing term. That obstruction has no rank restriction.

## A real product obstruction

In logarithmic displacement coordinates \(X\) let a real
potential \(\phi\), up to a monomial and a unit, have the
following description at a limiting point in a face chart:
\[
       \phi=\mathcal U
          \bigg(\prod_{i=1}^d L_i(Z)
                    +t^\gamma R(X,t)\bigg),\qquad d\ge3 ,
 \tag{1}
\]
where \(t\) is a vanishing boundary parameter of positive
order and \(\gamma>0\). The \(L_i\) are real linear forms
spanning the dual of an angular quotient \(Z\), with at
most two of the forms vanishing at any nonzero point. Additional variables are
allowed. The unit has a nonzero real limit and bounded
logarithmic derivatives through order two. A boundary
log derivative of a positive power preserves its order.
We assume the regular remainder, including its first two
logarithmic derivatives, is bounded and has limiting values.
Assume \(R(0,0)=0\) and its limiting gradient is nonzero
and not parallel to the prescribed leading gradient \(\lambda\).
These gradient conditions refer to derivatives of the potential
before removal of the monomial, after dividing those derivatives
by its value. Since the two summands vanish at the limit,
the fixed monomial contributes nothing to the leading gradient
of the smoothing term. Take a limiting conormal \(v\)
with \(L_i(v)\ne0\) for all \(i\).

Then no moving point tending to this face point has gradient
of leading direction \(\lambda\) and Hessian killing a
moving conormal tending to \(v\).

Indeed put \(F=\prod_i L_i\). For nonzero \(z\) the Hessian
\(D^2 F(z)\) cannot kill \(v\). At most two factors can vanish.

If none vanishes the log Hessian is negative definite
on the angular quotient, being the negative sum of
\(L_i\otimes L_i/L_i(z)^2\). Euler's identity first forces
any Hessian kernel into the gradient kernel, so the log
Hessian excludes it. At exactly one vanishing factor
Euler's identity still forces the gradient to kill \(v\),
impossible since the gradient is proportional to that
factor. At two vanishing factors the Hessian is a nonzero
multiple of their symmetric product. It would force
both to kill \(v\).

Write \(s\) for the positive order of \(Z\) along the arc,
allowing infinity. If \((d-2)s<\gamma\nu t\), dividing
the Hessian equation by the monomial, unit and leading
power gives exactly \(D^2 F(z)v=0\) at a nonzero real
residue \(z\). All terms differentiating the prefactor
are higher order. Otherwise \((d-1)s>\gamma\nu t\),
so the leading gradient is the gradient of the smoothing
term, contrary to the assumed direction. This proves
the obstruction.

## The four-letter end

Use the [marked comparison](A_STRICT_PARITY.md) and its
[face-multiplicity obstruction](A_STRICT_PARITY_CUBIC.md).
The comparison is allowed between two different strictly
dominant weights and uses real effective lifts. Any higher
competitor must have a proper face zero of multiplicity
at least four. For \(n=5\) this forces four letters in a
single tied block, all three internal labels odd, and
two letters at each of two opposite nonzero values, by
§2 of the [sign calculation](A_STRICT_SIGN_CYCLES.md).
The fifth letter is alone at one extreme of the growth
order. When all four labels are odd the full Weyl product
already gives the [real product obstruction](REGULAR_REAL_ODDNESS.md)
of the original project. We therefore suppose that the
outside label is even.

Scale the four letters to the limiting values \(1,1,-1,-1\).
For an outside letter tending to zero take its ratio to
the common scale as \(t\); for an outside letter tending to
infinity invert all letters and use the dual representation.
Inversion negates the gradient and preserves the Hessian,
so this makes no change in the direction tests. Work with
independent centered log increments, extending to all five
by invariance under common translation.

Subtract a common shifted exponent so the five increasing
frequencies in the Weyl numerator are
\[
                       0,\quad b_1<b_2<b_3<b_4.
\]
Then \(b_1=d_{\rm out}+1\) is odd and all four \(b_i\)
are odd. Expand the numerator along the single outside
column. The four-letter denominator Vandermonde divides
every coefficient, and all cross terms of the full
denominator are units. After extracting monomial and unit,
the expansion therefore starts with the alternant quotients
on frequencies
\[
        (b_1,b_2,b_3,b_4),\qquad
        t^{b_1}(0,b_2,b_3,b_4)
\]
with opposite cofactor signs. All further terms have
strictly higher orders in \(t\), also after logarithmic
differentiation. In the first term factor the differences
of squares by halving the even exponent differences.
The remaining character on squared letters is nonzero
at the limiting point by the dimension formula.
Thus the first term is a unit times the four cross sums
between opposite letters. In centered angular logs these
are units times the four cross differences. They give
the four edges of the complete bipartite graph on two
positive and two negative letters, with every three
edges spanning a tree. The hypotheses on \(L_i\) in (1)
therefore hold on the three-dimensional quotient of
the four log coordinates by common translation.

For the second term take the confluent limit within both
pairs. Up to units its determinant has as columns the
values and first log derivatives at \(1,-1\).
Use
\[
         A_j=(b_2^j,b_3^j,b_4^j)^t,\qquad
         C_0^\pm=(1,\pm A_0)^t,\quad
         C_j^\pm=(0,\pm A_j)^t\quad(j>0)
\]
in block column notation. There is rank three at the
limit, since \(C_1^+,C_1^-\) are opposites.
Differentiate by moving the two positive letters together
in logs. The derivative of \(C_0^+\) contributes zero
by repetition, and replacing \(C_1^+\) by \(C_2^+\)
gives a nonzero determinant by the Vandermonde on
\(b_2,b_3,b_4\). Unit derivatives disappear. Its gradient
has equal entries within each pair by symmetry, so cannot
be parallel to the regular leading weight. Thus (1) applies
with \(\gamma=b_1\), since the general limiting marked
normal avoids every root hyperplane. This excludes all
higher competitors.

## Monodromy consequence

Every strictly dominant weight of \(\mathrm{SL}_5\) has an
odd meridian on its effective packets. Otherwise the
additional critical packets above its general marked
branch would include a real one by the odd-count argument.
Lower height is impossible and equal height gives only
the marked packet as in [the real comparison](REGULAR_REAL_ODDNESS.md).
For coincident branches of two weights mark at the larger
height. The other has odd degree on the common branch by
the same result just proved for it and uniqueness of the
[nonconical critical divisor](ADE_REGULAR_DETERMINANT.md).
It therefore supplies a real competitor, so both heights
must be equal. All simple orders must equal one, forcing
identical or dual weights by regularity and the height.
In the distinct dual case the positive trace normalization
requires an effective central minus, impossible in order
dividing five.

Thus every finite list has independent symmetric groups
on packets after repetitions, with these signs realized
at zero deck totals. Use the [one-letter test](A_STRICT_LIFTS.md)
and [lifting theorem](REGULAR_LIFT_AND_SIGN.md) to restore
the actual inverses. The argument counts parity of critical
packets and makes no assertion of uniqueness over the complex
numbers. It depends on the cubic obstruction, not on a list
of possible escaping heights or pin scales.
