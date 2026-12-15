# A projective differential on the residual radial curve

This project deduction uses the [unscaled line](A_STRICT_CONTACT_RADIAL_LINE.md)
at \(q=0,\ p<\rho,\ C<\rho\) in the real strict
\(\mathrm{SL}_n\) comparison, \(n\ge5\), with the same
trace-normalized gradient on the effective torus. Work
over the algebraic closure \(L\) of the angular function
field of transcendence degree \(m=r-2,\ r=n-1\), over
\(\mathbb C\). Write \(F=L(t,u,h)\) for the field of the
[endpoint calculation](A_STRICT_CONTACT_RADIAL_METRIC.md).

**Theorem.** The residual extension cannot have degree two.
Together with the [curvature calculation](A_STRICT_RADIAL_SHAPE.md)
this gives
\[
             3\le [F:L(t)]\le \operatorname{rank} S\le l .
\]
The proof uses all angular parameters in the total family,
even when only one radial variable is visible over \(L\).

## A nonzero relative differential

Write \(Z_i=P_i(t)+u+b_i h\) for the letters, and
\(D=\deg P\). By the [endpoint distributions](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
the maximum exponent over each place above zero is \(D\ge2\),
and the minimum pole degree at every place above infinity is
zero. The letters are units away from these fibers.
The vector \(v\) given by \(\alpha_i(v)=1/Z_i\) lies in
\(K=\ker\lambda\) by the first stationary equation. It
represents the moving marked normal. The power-product
identity for the letters gives \(R(v)=\text{const}\cdot
t^{-1+1/A}\) after a finite extension if needed.

Use the [projective differential](A_STRICT_ALTERNATE.md), (2),
divided by \(t^{1/A}\). In the coordinates \(1/Z_j\)
with one omitted index \(i\) this gives, up to nonzero
constant, the absolute \(m\)-form
\[
 \Theta=t^{-1}Z_i
       \bigwedge_{j\ne i,k} d\log(Z_j/Z_k),\qquad k\ne i.
 \tag{1}
\]
Indeed contracting the coordinate volume by the Euler field
and dividing by the product of those coordinates gives
the wedge of the log ratios. The omitted coordinate in
the product supplies the extra factor \(Z_i\). Changing
either index multiplies the formula by a constant, because
every \(r-1\) of the linear forms on \(K\) is a basis.
In particular (1) is defined over \(F\) itself.

At \(t=1\) the marked normal varies with full projective
rank \(m\) in the angular parameters \(z_1,\ldots,z_m\).
Its variation in \(t\) is nonzero projectively, since
the first projected target moves with rank one and is
\(dR(v)\). Thus \(\Theta\) has a nonzero component involving
\(dt\). For some \(j\), wedging \(\Theta\) with \(dz_j\)
and removing the base volume \(dz_1\wedge\cdots\wedge dz_m\)
gives a nonzero relative differential \(\omega\) on the
smooth projective curve of \(F/L\). All angular extensions
in this calculation are separable.

## Trace bounds

Let \(e\) denote the ramification index at a geometric
place. In a local parameter \(\xi\), a log differential
of a letter is a constant multiple of \(d\xi/\xi\)
plus regular terms, including its angular components.
The wedge in (1) thus has at most a simple pole.
The base volume stays independent in the residue field.

Over zero take the omitted index \(i\) with exponent \(D\);
over infinity take one with pole degree zero. At other
places all the letters are units. It follows that
\[
 \operatorname{ord}(\omega)\ \ge\
      \begin{cases}
        e(D-1)-1 & t=0,\\
        e-1 & t=\infty,\\
        0 & \text{elsewhere}.
      \end{cases}
\]
In particular \(\omega\) is regular, so its trace to the
projective line vanishes. Also each \(\omega/Z_i\) has
order at least \(-e-1\) over zero and at least \(e-1\)
over infinity. These are exactly the orders of the pullback
of \(dt/t^2\). The trace of a differential regular above
an ordinary base point is regular there even in the presence
of ramification. Indeed its coefficient relative to a base
uniformizer differential has order at least \(1-e\), so
the trace has integral order greater than \(-1\).

Consequently, for constants \(c_i\) in \(L\),
\[
  \operatorname{Tr}\omega=0,\qquad
  \operatorname{Tr}\frac{\omega}{Z_i}=c_i\frac{dt}{t^2}.
 \tag{2}
\]
There is also a direct bound for the letters themselves.
The trace of \(Z_i\omega\) has order at least \(D-2\)
at zero since \(e(D-1)-1\) is the order of the pullback
of \(t^{D-2}dt\). At infinity the same base differential
has pullback order \(-e(D-1)-1\), a lower bound for the
order of \(Z_i\omega\). Thus
\[
       \operatorname{Tr}(Z_i\omega)=(c'+b_i c'') t^{D-2}dt
 \tag{3}
\]
for two constants in \(L\), using \(\operatorname{Tr}\omega=0\)
and at least two distinct slopes. Equations (2) and (3)
hold at arbitrary field degree.

## Degree two

Suppose \([F:L(t)]=2\) and use a star for the involution.
Write \(\omega=f\,dt/t^2\) with \(f\ne0\).
By (2), \(f^*=-f\). Each letter has norm
\(Z_i Z_i^*=N_i t^{s_i}\) with \(N_i\in L^*\)
and integer \(s_i\), by the unit property. Therefore
\[
    f\big((u-u^*)+b_i(h-h^*)\big)
         = f(Z_i-Z_i^*)=-c_i N_i t^{s_i}.                  \tag{4}
\]
The [overlap theorem](A_STRICT_CONTACT_RADIAL_OVERLAP.md)
says that no nonzero \(L\)-linear combination of \(u,h\)
is rational in \(t\). Thus the two differences \(u-u^*\)
and \(h-h^*\) are linearly independent over \(L\), and
every \(c_i\) is nonzero.

There are at least three distinct \(b_i\). A single slope
is impossible since \(b\ne0\) in \(K\), and with two slopes
the two stationary sums separate into proper vanishing
subsums, excluded at the initial normal. Pick three distinct
slopes. The corresponding left sides of (4) lie in one
two-dimensional space over \(L\) and are pairwise linearly
independent. The right sides are nonzero monomials. Pairwise
independence makes the three exponents distinct, so the three
are linearly independent, a contradiction.

Equivalently, (3) alone with (2) gives this last step by
forcing all \(s_i=D\) and then making the left sides of (4)
proportional. The proof of the degree-two exclusion uses
the angular variation of the normal and the genericity
assumptions in the overlap theorem. It would fail for an
isolated stationary solution without these hypotheses.

## Degree three with collinear leading shifts

**Further exclusion.** If \([F:L(t)]=3\), the leading shifts
at infinity must be noncollinear, hence \(D=2\).

Assume the contrary. There are at least two leading shift
points and the common incidence lines have a single slope
\(b_*\), by the overlap theorem. Put
\[
      s=u+b_* h-\kappa_D t^D,
\]
subtracting the common coefficient of \(t^D\). Write \(J\)
for the indices with \(b_i=b_*\). These are exactly the
common lines since each incidence line must meet a leading
point. Thus \(Z_i=s+Q_i(t)\) for \(i\in J\), with
\(\deg Q_i\le D-1\). At every infinity place those letters
have pole degree at most \(D-1\), and the same bound holds
for \(s\). Every other letter has pole degree \(D\) at
at least one infinity place.

Write \(f=t^2\omega/dt\) as before and
\(\mathcal L(x)=\operatorname{Tr}(fx)\).
At zero \(f\) has order at least \(eD\), and at infinity
it is regular. For \(x\) regular at all finite places the
trace \(\mathcal L(x)\) is polynomial, by the same
ramification estimate as in (2) off zero. Its order at
zero is at least \(D\), and its degree is bounded by
the maximum pole degree of \(x\) relative to \(t\)
at infinity. In particular
\[
 \mathcal L(1)=\mathcal L(s)=0,\qquad
 D\le\deg\mathcal L(s^2)\le 2D-2 .
\]
Indeed \(s\) is nonrational by the overlap theorem, so
in degree three \(1,s,s^2\) form a basis and the last
trace is nonzero by separability.

For \(i\in J\), let \(N_i=\operatorname{Norm}(Z_i)\), a
nonzero constant times a power \(t^{s_i}\). Multiply the
characteristic equation of \(Z_i\) by \(1/Z_i\) and apply
\(\mathcal L\). This gives
\[
     \mathcal L(s^2)=\mathcal L(Z_i^2)
                    =N_i\mathcal L(1/Z_i)=c_i N_i .
\]
Thus every common letter has \(s_i\ge D\). For the other
letters the same inequality follows from the occurrence
of pole degree \(D\) somewhere at infinity, as all other
pole degrees are nonnegative. But the norm of the product
identity gives \(\sum a_i s_i=3(A-1)<3A\). This contradicts
\(D\ge3\).

### Collinear points at \(D=2\)

Now \(\mathcal L(s^2)=c\,t^2\) with \(c\ne0\).
At infinity use the traces of
\(f,\ f(s/t),\ f(s/t)^2\), whose values are \(0,0,c\).
At zero use those of
\(f/t^2,\ (f/t^2)s,\ (f/t^2)s^2\), again \(0,0,c\).
All the functions in these two lists are regular at the
respective fibers. Reducing their traces sums the residue
values with the local multiplicities. It follows that
\(s/t\) has three different values at infinity and \(s\)
has three different values at zero. Otherwise the square
would agree with an affine function on the at most two
values and the last trace would be zero. Hence each fiber
has three distinct unramified points.

Write \(Z_i=s+x_i t+y_i\) on \(J\). Each of these letters
has norm of degree two. Its two zeros with multiplicities
are all over zero, and \(s\) takes three distinct values
there. Thus its zero has order two at a single place.
The value and first derivative of \(s\) at that place fix
both \(y_i\) and \(x_i\). Distinct common slots cannot have
identical letters by the generic initial normal. This gives
at most three common slots with distinct \(y_i\).

At each infinity place some common letter has pole degree
zero. Indeed if the number of distinct leading points is
\(m_0\ge2\), the weight of degree-zero letters outside
\(J\) there is at most \(A_2/(m_0-1)\), by the equal
incident weights in the overlap calculation. The total
weight is \(A_0=A_2+1\). The three distinct values of
\(s/t\) must therefore each be canceled by some \(x_i\).
There are exactly three common letters with the \(x_i\)
also distinct. In their product each place above zero
contributes order two and each place above infinity
contributes pole order two. Thus
\[
                 \prod_{i\in J}(s+x_i t+y_i)=c_0 t^2,
                          \qquad c_0\ne0.                     \tag{5}
\]

This is a monic cubic equation for \(s\) and is its minimal
polynomial by nonrationality. Specialize on a real angular
patch preserving all distinct values, as in the endpoint
proof. The coefficients \(x_i,y_i,c_0\) are real. The
stationary equations force all branches over every nonzero
real \(t\) to be real. Indeed the imaginary-part test in
the endpoint proof applies to every conjugate, and the
roots of the cubic remain real at exceptional real values
by continuity.

If \(c_0>0\), the minimum of the three lines
\(-x_i t-y_i\) changes its minimizing line between the
negative and positive ends. At some real \(t_0\ne0\)
two smallest values agree, since the slopes are distinct
and at zero the values are distinct. For those values
the monic cubic on the left of (5), in the variable \(s\),
is nonpositive up to its largest root and strictly increasing
after it. It takes the positive value \(c_0 t_0^2\) only
once, with simple root. This contradicts reality of all
three branches. If \(c_0<0\), use the maximum of the lines
and the two largest values instead. This completes the
collinear exclusion.

The case of degree three with three noncollinear points
at \(D=2\) is separate from this argument. The trace bounds
(2) and (3) remain available at any degree.

## Three noncollinear leading shifts in genus two

**Theorem.** If \(n\ge7\) and \([F:L(t)]=3\), the
noncollinear alternative with curve of genus two is also
impossible. Here the degree is the number of sheets and
\(D=2\) is the polynomial degree.

Use the [endpoint argument](A_STRICT_RADIAL_DEGREE.md)
for lack of ramification at zero and infinity. There are
three points \(P_1,P_2,P_3\) above infinity and three
\(Q_1,Q_2,Q_3\) above zero. The three leading shift
pairs above infinity are distinct and noncollinear.
Every letter has pole degree two at some \(P_j\), since
a line cannot contain the three leading pairs. It has
smaller pole degree at some other \(P_j\) by the overlap
theorem. There are at least five distinct \(b_i\).
Indeed if there are \(j\) distinct values then the unit
slope vector in the curvature theorem varies in a fixed
subspace of dimension \(j-1\) inside \(K\). One dimension
is lost because all equal letters represent the vector
\(\lambda\) perpendicular to \(K\). The unit condition
therefore bounds \(\operatorname{rank}S\) by \(j-2\).

### A common double cover

Riemann–Roch gives dimension five for the space of functions
with poles bounded by \(2(P_1+P_2+P_3)\). The functions
\(1,t,t^2,u,h\) form a basis. Indeed a linear relation
in degree two across the three infinity places would give
an affine relation on the three leading shift pairs.
The functions \(t^2/Z_i\) lie in this same space by the
endpoint bounds, so
\[
               t^2/Z_i=A_i(t)+B_i u+C_i h               \tag{6}
\]
with \(A_i\) of degree at most two and constant \(B_i,C_i\).

In the splitting field label the three conjugates by
\(a,b,c\). Define
\[
      x^c=-(u^a-u^b)/(h^a-h^b).
\]
The denominator is nonzero since \(h\) generates the
cubic extension. This defines \(x\in F\), since the
expression is symmetric in the other two conjugates.
It is nonconstant. A value constant over \(L\) would
make two conjugates of \(u+x h\) equal, hence make this
combination rational by prime degree. Subtract (6)
on the two conjugates \(a,b\), using
\(Z_i^a Z_i^b Z_i^c=N_i^0 t^{s_i}\). One obtains
\[
          \frac{Z_i}{t^{s_i-2}}
              = N_i^0\,\frac{C_i-B_i x}{x-b_i} .         \tag{7}
\]
No fraction is constant by the overlap theorem.
Thus the fibers of the map \(x\) over every \(b_i\)
are supported on the six endpoints. For its degree \(d\)
these fibers alone contribute at least \(5d-6\)
to ramification. Riemann–Hurwitz gives
\(5d-6\le2d+2\), so \(d=2\) since the curve has genus two.

A fiber of this double cover cannot be contained in a
single fiber of \(t\) over an endpoint. Otherwise
the three simple poles of \(t\), or its three simple
zeros, would support \(1,t\) or \(1,1/t\) together
with a function whose pole divisor is the double-cover
fiber. These three functions are linearly independent
by their poles, contradicting dimension two by
Riemann–Roch.

The norm degrees \(s_i\) are between two and five, since
every pole degree list contains both a two and a smaller
entry. A norm degree of five makes the left side of
(7) have pole degree four over zero, impossible for
a double cover. If \(s_i=3\), the pole degrees are \(2,1,0\)
in some order. The zero orders must also be \(2,1,0\),
since \(1,1,1\) would give degree one in (7).
Then (7) has four distinct simple zeros and poles,
all unramified for the double cover. But at least four
of the six endpoints must be ramification points since
at least five fibers are supported on the six. This is
impossible. For \(s_i=2\), poles are a single double
pole, and two distinct simple zeros are impossible by
the preceding fiber argument. For \(s_i=4\), the pole
and zero orders are each either \(2,2,0\) or \(2,1,1\).
The latter would put a whole double-cover fiber over one
endpoint by (7). Thus **all exponents are even**.

To see the ramification directly,
each \(P_j\) is the sole double pole of a letter with
\(s_i=2\). Indeed the incidence weight on the side
joining the other two leading points is at least
\(A-2A_2=1\), and those incident letters have exponent
zero there. Hence each \(P_j\) is fixed by the
double-cover involution. Their simple poles in \(t\)
cancel in the sum of \(t\) and its transform, giving
a constant. At least one \(Q_j\) is fixed too since
at least four endpoints are ramified. Thus that constant
is zero. The involution preserves the three zero places,
and cannot exchange two of them by the fiber argument.
Consequently all six endpoints are fixed, and
\[
       t^2=R(x)=c_1\frac{Q(x)}{P(x)},\qquad
       P(x)=\prod_{j=1}^3(x-p_j),\quad
       Q(x)=\prod_{k=1}^3(x-q_k),
\]
where \(p_j=x(P_j)\), \(q_k=x(Q_k)\) in a coordinate
making all six values finite. This follows by descending
the square and taking its divisor. Each \(Z_i\) descends
as well by (7).

### The two sets of incidence weights

Up to a nonzero constant each letter is now one of
\[
     I_{jk}(x)=\frac{x-q_k}{x-p_j},\qquad
     II_{jk}(x)=\frac{R(x)}{I_{jk}(x)} .
\]
The first type has norm degree two and the second four.
Let \(w_{jk}\) and \(z_{jk}\) be the sums of the weights
\(a_i\) on the two respective types. The total of the
first array exceeds that of the second by three. Indeed
\(A_1=0,\ A_0=A_2+1\) and the summed infinity orders
give \(2\sum w+4\sum z=6A_2\). At \(P_j\) the weight
of exponent two is the first row sum in row \(j\)
plus the second total minus the second row sum in row
\(j\). At \(Q_k\) the same formula uses column sums.
Hence
\[
       \sum_k(w_{jk}-z_{jk})=1,\qquad
       \sum_j(w_{jk}-z_{jk})=1.
 \tag{8}
\]
Every row and column of both arrays is occupied, since
individual weights are greater than one.

For two independent arguments \(x',x\) the moment kernel
of the overlap theorem gives the rational identity
\[
   \sum_i a_i\frac{Z_i(x')}{Z_i(x)}
        = A_0+A_2\frac{R(x')}{R(x)}.
\]
Divide by \(R(x')/R(x)\), then take \(x'\to p_l,\ x\to q_m\).
The result is
\[
 A_2=
 w_{lm}\frac{-(p_l-q_m)^2P'(p_l)Q'(q_m)}{Q(p_l)P(q_m)}
 +\sum_{\substack{j\ne l\\k\ne m}}
       z_{jk}\frac{(p_l-p_j)(q_m-q_k)}
                    {(p_l-q_k)(q_m-p_j)} .                  \tag{9}
\]
Indeed the type I ratio contributes only at \(j=l,k=m\)
and the type II ratio is \(I_{jk}(x)/I_{jk}(x')\)
after division. Equation (9) depends only on the six
points modulo projective changes, as follows also from
the invariant normalized ratios in the kernel.

These equations impose at least one nontrivial relation
on the three moduli of the six points. To verify this,
take \(w_{lm}>0\) and let \(q_{k_0}\to p_l\) for
\(k_0\ne m\) with the others general. Multiply (9) by
\(p_l-q_{k_0}\). The surviving type I contribution is
nonzero and has a pole when the remaining third \(q\)
approaches \(p_l\), with \(q_m\) still general. The
surviving type II contributions use only \(k=k_0\)
and are independent of that third \(q\). Hence the
equation cannot be identically satisfied.

For \(r=6\), (8) requires precisely one slot in each
row and column of each array, with column permutations
\(\sigma\) for type I and \(\tau\) for type II.
For each \(l\) take \(m\) different from both
\(\sigma(l)\) and \(\tau(l)\). Then (9) has just one
nonzero summand, from \(j\ne l\) with \(k=\tau(j)\ne m\).
Its pair \(q_m,q_k\) omits exactly \(q_{\tau(l)}\).
Fix the three \(p\)'s by a projective transformation.
The resulting cross-ratio equation determines either
one of the two indicated \(q\)'s given the other, by
injectivity of a nonconstant linear fractional function.
Two choices of \(l\) give two different pairs. Thus
at most one of the three moduli remains free for \(r=6\).

Finally let \(x_0\) be the initial value of \(x\) at
\(t=1\). The normalized functions \(Z_i(x)/Z_i(x_0)\)
are determined by the six points, their discrete labels
and \(x_0\), independently of the projective coordinate.
The ratios of \(R\) are determined this way too. The
initial projective reciprocal vector \([1/Z_i(x_0)]\)
requires at most one further parameter. Indeed the
differences of the normalized vectors between two sheets
over a common \(t\) span the plane generated by
\((1/Z_i(x_0))_i\) and \((b_i/Z_i(x_0))_i\). It suffices
to take the two independent differences of leading
coefficients at infinity since the shift triangle is
noncollinear. These leading coefficients of the normalized
functions are read off by dividing by \(t^2=R(x)\)
and evaluating at the \(p_j\), where \(R(x_0)=1\)
fixes its scalar.

The initial projective vector has dimension \(r-2\)
by the generic marked normal. For \(r\ge7\) the upper
bound just proved is \(2+1+1=4<r-2\). For \(r=6\)
it is \(1+1+1=3<4\). This excludes the genus-two
alternative for \(n\ge7\).

## Three noncollinear leading shifts in genus one

**Theorem.** If \(n\ge7\), degree three is impossible also
in genus one. Hence the radial degree is **at least four**.

First, the two genus cases suffice. The nonzero regular
differential above gives positive genus. In the triangle
of leading points, call a slot a side slot when its line
passes through two points, and a corner slot otherwise.
Let \(X_0\) be the total corner weight. The total side
weight is \(3(A_1+1)+X_0\). Indeed the weight missing
each point is \(A_2\), with side slots counted once and
corners twice, and \(A=A_1+2A_2+1\). This exceeds
\(3A_1\). Therefore some side slot has degree zero at
both incident places and a double pole at the opposite
place. This gives a map of degree two. Together with
\(t\) of degree three it gives a birational map to a
curve of bidegree \((2,3)\) and arithmetic genus two,
by coprimality. The genus is therefore at most two.
Compare the [noncollinear count](A_STRICT_CONTACT_RADIAL_OVERLAP.md).

### A pencil of lines on the plane cubic

In genus one write \(D_\infty=P_1+P_2+P_3\) and let
\(s\) complete \(1,t\) to a basis of functions with poles
bounded by \(D_\infty\). This degree-three complete linear
system embeds the curve as a smooth plane cubic with affine
coordinates \(t,s\), since Riemann–Roch gives independent
values at any two points and separates tangent directions.
Write \(H\) for the homogeneous coordinate at infinity.
The six functions \(1,t,s,t^2,ts,s^2\) form a basis
for the functions bounded by \(2D_\infty\), since a
cubic satisfies no quadratic equation. This space contains
\(Z_i,t^2/Z_i,u,h\).

For \(G=G_0(t)+a s+bts+c s^2\) in this space there is a
linear form
\[
        \ell_G=a+b t+c(\operatorname{Tr}s-s)
\]
homogenized in the plane, since \(\operatorname{Tr}s\)
is affine in \(t\). The difference of \(G\) on two sheets
divided by the corresponding difference of \(s\) equals
this linear form evaluated on the third. As in (7),
\[
          \frac{Z_i}{t^{s_i-2}}=
              -N_i^0\,\frac{\ell_{t^2/Z_i}}
                              {\ell_u+b_i\ell_h}.             \tag{10}
\]
The two forms \(\ell_u,\ell_h\) are independent because
\(1,t,t^2,u,h\) are independent. In fact their common
point \(w_0\) is finite. Otherwise a nonzero linear
combination of \(u,h\) would have the form
\(G_0(t)+a s\) with no \(ts,s^2\) terms. Its order-two
coefficient would be constant across the three infinity
points, contrary to noncollinearity. Thus all the
denominator lines in (10) pass through \(w_0\).

Again \(s_i\) is between two and five. For \(s_i=5\)
the left side has pole divisor of degree four at zero,
impossible for a quotient of lines. For \(s_i=3\)
the list of zero orders cannot be \(1,1,1\), since
then the left side has a single simple pole. Thus the
possible exponent lists are as follows, up to permutations
in each column.

| \(s_i\) | Infinity list | Zero list |
| --- | --- | --- |
| 2 | \(2,0,0\) | \(2,0,0\) or \(1,1,0\) |
| 3 | \(2,1,0\) | \(2,1,0\) |
| 4 | \(2,1,1\) or \(2,2,0\) | \(2,1,1\) or \(2,2,0\) |

The three side slopes are distinct and all occupied.
Indeed the weight through any two leading points is
at least \(A-2A_2=A_1+1\), so it includes a slot of
degree zero at each of the two places. For a given
side opposite \(P_j\), a slot with infinity list
\(2,0,0\) and one with \(2,1,1\) cannot coexist.
They have the same \(b_i\) and hence the same denominator
line in (10). The former ratio requires a double pole
at \(P_j\) and the latter two poles with multiplicities
over zero. A line has intersection degree three, a
contradiction.

### No exponent one

Suppose \(A_1=0\). As in (8), the slots with \(s_i=2\)
and \(s_i=4\) are indexed by their exceptional pole and
zero positions, with all three rows and columns occupied
for both types. This uses only the weights, so applies
in genus one as well. Each \(P_j\) is a double pole of
some ratio in (10) with \(s_i=2\), and each \(Q_k\)
is a double pole of one with \(s_i=4\). All six tangents
of the plane cubic at these points must therefore pass
through \(w_0\).

Let \(F_3(t,s,H)\) be its homogeneous real equation.
The polar conic \(D_{w_0}F_3\) vanishes at those six
points and thus contains both lines \(H=0,\ t=0\).
It is a nonzero multiple of \(tH\), since a zero polar
would make the cubic a cone. The point \(w_0\) is real,
using the real basis of the complete linear system.
Restrict to the vertical line through \(w_0\), namely
\(t=t_0 H\) with \(w_0=(t_0,s_0,1)\). The binary cubic
there has three distinct real projective roots. This
is the real fiber property and absence of ramification
of \(t\), including at zero. Its directional derivative
in the direction \(w_0\) must have two distinct real
projective roots. For example send \(w_0\) to infinity
in that line and use Rolle's theorem, with one root of
the derivative at infinity if \(w_0\) is itself a root.
But the restricted polar is a multiple of \(H^2\)
or zero. This contradiction excludes \(A_1=0\).

### Positive weight of exponent one

Suppose \(A_1>0\). We give the rank details because the
initial normal must be general with all angular parameters.

The \(L\)-span of the reciprocal letters \(1/Z_i\)
contains \(1,t^{-1},t^{-2}\) by the moment equations
since all three weights are positive. Its span over
\(L(t)\) has dimension three. Indeed the three conjugates
of \(h\) are distinct simple roots of the characteristic
pencil of the curvature theorem. The nonzero derivative
of the determinant at the initial point proves simplicity
on the generic sheet and hence on all three conjugates.
The projected conormals \(\xi_d\), one on each sheet,
are the corresponding kernel vectors. They satisfy
\[
     \xi_d^t S\xi_d\ne0,\qquad
     \xi_d^t S\xi_{d'}=0\quad(d\ne d').
\]
The first assertion follows by the adjugate at a simple
root and the second by subtracting the two symmetric
pencil equations. Thus the projected conormals are
independent. Each is, up to a common factor on its
sheet, the same linear projection of the vector of
reciprocal letters, by the marked normal formula.
The three conjugate rows of those letters therefore
have rank three, proving the span assertion.

Consequently the span over \(L\) has dimension at least
five. One needs at least two further vectors beyond
the three rational functions already present to reach
rank three over \(L(t)\). There are two independent
constant relations from stationarity, so \(r\ge7\).

Let \(D_1,K_1\) be the \(r\times3\) matrices of infinity
and zero exponents respectively. The three columns of
\(D_1\) are independent. Choose one side slot with a zero
at one incident point on each side. The three chosen
rows give a strictly diagonally dominant matrix after
ordering by the opposite points. Set
\(a=\operatorname{rank}[D_1,-K_1]\ge3\). Then
\[
                       r-2\le 8-a.                           \tag{11}
\]
Indeed choose an elliptic modulus and take \(Q_1\) as
origin. The principal divisors of the letters give the
group relations \(D_1 P=K_1 Q\) between the remaining
five elliptic points. The coefficient matrix still has
rank \(a\) after deleting that column since all row sums
in the full matrix vanish. Thus at most \(5-a\) parameters
remain for the points. This follows by solving a maximal
nonsingular square submatrix using its adjugate and
finiteness of integer multiplication fibers. The map
\(t\) with prescribed divisor costs one scalar. With a
point above \(t=1\) chosen from a finite set, every
normalized letter \(Z_i/Z_i(1)\) is fixed by its divisor.
The projective initial reciprocal vector costs at most
one more parameter by the leading difference plane
argument following (9). This proves (11), with elliptic
modulus included.

Thus \(r=7,\ a=3\). There is a rational matrix \(M\)
with \(K_1=D_1 M\). Row and column sums of \(M\) are
one, by equality of the letter divisor degrees and by
the common weighted column sum \(A-1\). No two rows
of \(D_1\) can agree. They would give identical full
divisors, so their letters would be proportional.
This would force a rational shift combination, or two
identical initial letters, both excluded by the
overlap theorem.

### The exponent matrix has to permute the three places

Write \(v_j=e_j-\mathbf1/3\) as row vectors. Use
\(K_1=D_1M\) after subtracting each row's mean. There
are at least two distinct corner rows of \(D_1\), since
the three side slopes alone cannot supply the required
five slopes. Corner rows have type \(2,2,0\), with
centered vector \(-2v_j\) at the exceptional slot \(j\).
From two such rows, after permuting the source slots,
\[
        v_1M=r_1 v_{j_1},\qquad v_2M=r_2 v_{j_2},\qquad
                              r_i\in\{1,-1/2\}.
\]
There must also be a row of type \(2,1,0\). Otherwise
the required side rows having a zero would all be
\(2,0,0\), and the incompatibility of side slots proved
above would exclude \(2,1,1\) everywhere, contrary to
\(A_1>0\). The centered \(2,1,0\) row is a root
\(v_j-v_k\) and its image is also a root. Thus
\(j_1\ne j_2\), since the line of one \(v_j\) contains
no root. Permute the target slots to put \(j_i=i\).

If \(v_3M\) is proportional to any \(v_j\), then
\(v_3M=-r_1v_1-r_2v_2\) requires \(r_1=r_2\).
The root condition forces \(r_1=r_2=1\), as desired.
Otherwise the only possible non-root centered rows of
\(D_1\) have their exceptional slot among \(1,2\), since
all the corresponding rows in the zero-order list also
center to multiples of vertex vectors. There are at most
four such rows, two corner rows and at most one side
choice per exceptional slot by incompatibility. Moreover
\(\{r_1,r_2\}=\{1,-1/2\}\). The three root directions
have representatives with coefficients
\((1,-1),(2,1),(1,2)\) in \(v_1,v_2\). Multiplying the
two entries by the two different \(r_i\) sends at most
one of these to a root up to sign. Hence at most two
distinct root rows are possible. This gives at most
six rows, a contradiction. We conclude that \(M\)
is a permutation.

Relabel the \(Q_j\) accordingly and set
\(\Delta_j=P_j-Q_j\) in the elliptic group. Their sum
vanishes by the divisor of \(t\). The two corner rows
force \(2\Delta_1=2\Delta_2=0\), hence also
\(2\Delta_3=0\). But a row of type \(2,1,0\) gives
\(2\Delta_i+\Delta_k=0\) for two different indices,
forcing \(P_k=Q_k\). This is impossible. The genus-one
case is excluded.

Combining the two genus arguments with the collinear and
degree-two exclusions proves
\[
       4\le [F:L(t)]\le\operatorname{rank}S\le l
                         \qquad(n\ge7).
\]
These results leave the higher-degree extensions open.

## Arithmetic controls

Run the [trace checker](tools/check_a_strict_alternate_radial_trace.py)
from this directory with

    python -B tools/check_a_strict_alternate_radial_trace.py

It verifies the cubic annihilating trace, the signs of the
two-sheet differences in (7) and (10), 162 entries of
(9) at distinct rational endpoints and 144 singleton
witnesses in the six-slot argument. It also reconstructs
the possible matrices \(M\) directly from two corner rows
and the three column sums. Of 66 candidates, exactly the
six permutations support a seven-row selection with the
required two corners, a root row and the incompatible
pairs excluded. The test accepts 10,386 selections before
further weight conditions. These finite controls test the
algebraic identities and the combinatorial subargument.
The field-degree conclusion uses the real moving family
and the geometric arguments above.
