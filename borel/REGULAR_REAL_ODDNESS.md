# Odd inertia from a real vertex

## What the argument decides

Let the group be simple, complex, simply connected of rank at least three.
Take a **strictly dominant** highest weight \(\lambda\), with ordinary
Dynkin labels \(l_i\) and shifted labels \(P_i=l_i+1\). We use
[the torus formula](https://arxiv.org/abs/1701.01538), writing the map as
\(F=D\chi_\lambda\) in logarithmic derivatives, up to its fixed trace scalar.
Pass to the effective torus with character lattice \(M=Q+\mathbb Z\lambda\),
where \(Q\) is the root lattice and \(q=[M:Q]\).
Take the inverse letters modulo the [deck group](UNIVERSAL_TORUS_DECK_THEOREM.md).
On this torus the only further identification is \(t\sim z/t\) in
the self-dual case of central order two, with \(z\) the central minus sign.

**Theorem.** The nonconical branch through a general vertex fold has
odd meridian on these letters in each of the following families.

1. All labels even, in every type.
2. All labels odd, in every type.
3. All short labels odd and all long labels even, in B, C and \(F_4\).
4. At most one label odd in A, B or C. The same holds in D if the two
   fork-end labels agree.

The parity here is the sign of a permutation of deck orbits. In particular
the theorem applies with no central condition on the chosen weight.
The meridian has trivial total in the abelianized deck group, also on
lifting to the simply connected torus.

Where the [one-divisor argument](REGULAR_ALTERNATING_THEOREM.md) applies,
the result gives the **full symmetric group** on these letters.
This includes all the indicated simply laced weights and weights satisfying
the [double-bond gcd tests](BC_EDGE_GCD_DETERMINANT.md).
In rank three see also the [direct result](RANK_THREE_ALL_MONODROMY.md).
For a single such input the sign can be discarded in the
[lift decision](REGULAR_LIFT_AND_SIGN.md), since this meridian supplies
it separately. Any remaining total constraints must still be imposed.
We make no simultaneous sign assertion for potentially coincident branch
divisors.

This is a research deduction. It uses the previous vertex construction,
Weyl's formula, the root-string description of faces, and Descartes'
rule of signs. It counts the real critical inverse orbits. Nonreal
competitors can remain, so the meridian need not have been proved to
be a transposition.

## A real criterion

Work at a vertex. Put \(x_i=t^{-\alpha_i}\),
\(U=t^\lambda\), \(\lambda=\sum a_i\alpha_i\) and \(A=\sum a_i>1\).
The normalized character \(\chi_\lambda/U\) is a real polynomial in
the \(x_i\). Its coordinate faces, up to harmless monomials, are
the corresponding normalized Levi characters. For real points in the
face charts allow **all** signs on the nonvanishing \(x_i\). Neither a
positive torus nor a lift to real simply connected coordinates is assumed.

It suffices that each real singular zero in every proper face chart
satisfy one of the following tests.

* Its logarithmic face Hessian has rank at least two, and the possible
  kernels belong to a finite list. Extend these Hessians by zero in the
  discarded root coordinates.
* In the **whole chart**, the normalized character is locally a unit
  times a product of linear forms in the centered angular logarithms,
  each with differential a root. Angular coordinates here are the
  nonvanishing simple-root coordinates.

There is no condition at a smooth face zero.

To see this, take a general real \(v_0\in\lambda^\perp\), put
\(b_i=\alpha_i(v_0)\), and arrange that
\(\prod\operatorname{sign}(b_i)^{q a_i}=1\). There is a nonempty open
sign chamber with this property. Give a single even-exponent coordinate
negative sign, or two negatives if every exponent is odd. The other signs
are positive and the single relation \(\sum a_i b_i=0\) is feasible.
Avoid all root hyperplanes. A regular weight cannot be proportional to a
root in rank at least three.

Set \(v=v_0+\epsilon v_1\) with \(\lambda(v_1)=1\).
The [vertex calculation](STRETCHED_VERTEX_SEPARATION.md) at strictly
dominant weights gives the unique small solution to the normal equations
\(D^2\chi_\lambda\,v=0\),
\[
 x_i=\epsilon\,a_i/((A-1)b_i)+O(\epsilon^2).
\]
In brief, for \(f=v\cdot F/U=\epsilon-\sum b_i x_i+O(2)\) the equations
are \(x_i\partial_i f=a_i f\), with invertible linearization.
The log Hessian has corank one and \(D_v^3\chi_\lambda/U\) starts with
\(-\epsilon\sum a_i b_i^2/(A-1)\). This is a fold with branch normal \(v\).
It lies on a nonconical branch since \(v\cdot F\) has pole order \(A-1\).
The target itself has pole order \(A\) and leading line \(\lambda\).
For positive small \(\epsilon\) there is a real effective lift, since
\(U^q=\prod x_i^{-q a_i}>0\). This sign choice matters for parity on
the effective letters.

The normals vary in full dimension projectively. Real parameters in
that chamber are Zariski dense, so work over general branch values and
approach the vertex on a general such arc. The map is finite nearby by
the [escape theorem](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md).
Every critical competitor then has the same kernel line by generic
separability on each dominating critical divisor and symmetry of the
log Hessian. We can also avoid all images of fixed points of nontrivial
deck operations, which are finite. An additional real competitor
persisting arbitrarily close to the limit may be followed on a real
Puiseux arc. Indeed the equations with a positive small parameter,
including the locally distinguished implicit solution, are semialgebraic,
so one can use real curve selection and reparametrize.

Move this competing arc into a chamber, with simple-coordinate orders
\(w_i\ge0\). Its height \(h=\sum a_i w_i\) is at least \(A\),
since after division by the new vertex monomial the gradient is regular.
If \(h=A\), its corresponding \(f\) has order one. The equations
\(x_i\partial_i f=a_i f\) give \(w_i\le1\) for every \(i\), hence
all are one. The new vertex lies on the original leading line,
so it is the same vertex or its negative. In the first case implicit
uniqueness and the different scalars on the \(q\) lifts give the original
point. The negative requires self-duality. Inversion then preserves the
kernel and negates the target, so the only possibility is the stated
central mate.

If \(h>A\), the limiting normalized face gradient vanishes, using the
full gradient divided by the vertex monomial. Pair with the exposing
direction, of nonzero height on the face, to see that the face character
vanishes too. Thus this is a real singular zero. The limiting normalized
kernel equation becomes \(H v_0=0\) for the face Hessian \(H\), with
the appropriate Weyl frame change. Derivatives of the vertex monomial
drop out by the singular-zero condition. The first test excludes this,
since no listed kernel contains a hyperplane and there are finitely
many frames.

For the second test no vanishing root factor stays identically zero
along the arc. Otherwise the gradient stays on a root line or vanishes.
Let the highest vanishing order be \(p>0\) and let \(S\) consist of the
forms of that order with leading real coefficients \(c_\gamma\ne0\).
For \(g=D\log\chi_\lambda\), meaning the log derivative even on a
negative sign chamber, the leading limits are
\[
 \epsilon^p g\longrightarrow G=\sum_{S}\gamma/c_\gamma,\qquad
 \epsilon^{2p} Dg\longrightarrow -\sum_S
             \gamma\gamma^t/c_\gamma^2.
\]
All chart unit terms stay bounded before scaling. Pair \(G\) with the
order \(p\) coefficient of the angular displacement to obtain \(|S|\).
Thus \(G\) is nonzero and lies on the leading target line. In
\((Dg+gg^t)v=0\) the scaled square term consequently kills \(v_0\).
The real sum of root squares now forces each root in \(S\) to kill
\(v_0\), impossible.

We have found exactly one real critical deck orbit and it gives a fold.
In the paired case a conjugation-stable orbit consists of real points,
since \(\bar t=z/t\) would imply \(|t^\lambda|^2=-1\).
All remaining critical orbits thus come in complex conjugate pairs.
Their local permutations have matching signs, even if conjugation
reverses the meridian orientation. Hence the total sign is odd.
Near a general branch value choose one disjoint neighborhood for each
special inverse, equivariantly under the free deck action. Each inertia
cycle closes in its own neighborhood, so the product of shifts around
each cycle is trivial. This proves the assertion on abelianized totals
at every level.

## Positivity, and what happens at a real zero

The normalized character of a dominant weight with even labels is
**strictly positive** for every split real root-coordinate input.
The same reasoning works at a particular sign \(s:Q\to\{\pm1\}\)
whenever \(s^{w\lambda-\lambda}=1\) for every Weyl element \(w\).
Write the input as \(s\exp u\) with \(u\) real. Let \(R_0\) be the
subsystem of roots of sign \(+1\), with inherited positives and Weyl
group \(W_0\). Expand the normalized alternants at \(\beta=\lambda+\rho\)
and at \(\rho\). Apart from positive exponentials the sign of the term
at \(w\) in each is
\[
                    \det(w)\,s^{w\rho-\rho}.
\]
Group the terms by left cosets \(W_0\sigma\), taking
\(\sigma^{-1}R_0^+\subset R^+\). Such a representative sends the
strictly dominant chamber into the positive \(R_0\)-chamber.
Every positive root made negative by \(\sigma^{-1}\) has sign
\(-1\). The inversion-sum formula thus gives sign \(+1\) at \(\sigma\).
Within that coset the sign changes by exactly the determinant on \(W_0\).
Divide by the common \(R_0\) denominator. Every coset then contributes
a positive exponential times a positive \(R_0\)-character evaluated
at \(\exp u\), for both alternants. Indeed the projected exponents are
strictly dominant integral before subtracting the subsystem Weyl vector.
These expressions extend across all walls. Their ratio is positive.
Even labels ensure the needed sign condition since \(w\lambda-\lambda\)
lies in \(2Q\). This proof applies unchanged on each face.

For all odd labels use the rescaled root system with roots
\(m_\alpha\alpha\), \(m_\alpha=2\). For odd short and even long labels
use \(m_{\rm short}=2,m_{\rm long}=1\), the dual rescaling in lacing
two. In either case the Weyl formula gives the normalized character as
\[
 \prod_{\alpha>0} S_{m_\alpha-1}(t^{-\alpha})\quad
 \times\quad\text{the normalized character in the rescaled system
 with labels }P_i/m_i-1,
 \qquad S_j(x)=1+x+\cdots+x^j.
\]
Indeed the two numerators agree and the product accounts for the
denominator change. The last character and its faces are positive by
the sign criterion above. Each rescaled simple reflection difference
on its highest weight is an **even** multiple of the original simple
root, since \(P_i-m_i\) is even. All Weyl differences therefore have
positive sign, using restriction of the original sign homomorphism.
The product supplies root equations in the full chart. Any factor
vanishing in the face depends only on angular coordinates and is a
linear root form times a local unit. This proves the first three
families.

A stronger local restriction helps explain the limits of a positivity
argument. **No real zero of a normalized face character is sign-definite,
even at a root wall.** To prove this, take a zero and write \(H\)
for its first nonzero homogeneous Taylor term in real log displacements,
of degree \(d>0\). In a face use the corresponding Levi root system.
Let \(J(u)\) be the product of the positive roots evaluating to one
at this point, taken as linear forms on displacements. Then
\[
                   \operatorname{div}(J^2\nabla H)=0 .
\]
Indeed multiplying the unnormalized character by the Weyl denominator
gives a constant-coefficient Laplace eigenfunction. So does the denominator.
The lowest derivative terms of the quotient equation are
\(\Delta H+2\nabla\log J\cdot\nabla H=0\) away from the hyperplanes.
Here use the invariant Euclidean metric. A locally chosen phase or
nonvanishing monomial affects only higher orders after a common scalar.
Clearing denominators gives the polynomial identity everywhere.
Integration over the unit ball and homogeneity give
\(d\int_{\mathbb S}J^2 H=0\). Thus \(H\) assumes both signs and so
does the character locally. In particular a nonzero quadratic leading
term has rank at least two. The same calculation in degree two is
related to the [face Hessian test](STRETCHED_HESSIAN_SEPARATION.md).

Even labels are also necessary for positivity on the **whole** split
real root torus. With any odd label its normalized edge string is
negative on the interval \(x<-1\). Take the other chart coordinates
sufficiently small. A positive value is attained on the positive torus.
The sign-change lemma alone imposes no finiteness of singular kernels
and allows leading terms of degree larger than two.

## One exceptional parity in a classical chain

For the last family, every proper face is a product of normalized
parabolic characters. The components with even labels are positive,
so there is at most one component to examine. In B, C and D the
components are ordinary A chains or terminal diagrams of the same
classical type. A terminal D component retains both equal fork labels.
Rank-one strings have simple nonzero roots. We now analyze arbitrary
ranks of the affected components, including repeated letters.

### An interpolation observation

Write a quotient of alternants as the determinant of evaluations
of \(n\) independent real polynomials \(f_i\), divided by the ordinary
Vandermonde, using \(n\) real letters \(X_j\). Suppose every nonzero
linear combination has at most \(n\) roots counted with multiplicity
on a specified set containing all the letters. Suppose an
\((n-1)\)-dimensional subsystem has the bound \(n-2\).
At a zero of the quotient use confluent evaluation, taking the first
\(m\) Taylor coefficients at each cluster of multiplicity \(m\).
The confluent denominator is nonzero. The numerator has corank exactly
one. In fact deleting the last row of any one cluster gives independent
conditions, by the subsystem bound. The kernel polynomial has exactly
the prescribed multiplicity at every cluster, by the full bound.
Differentiating while moving all letters of one cluster together now
gives a nonzero derivative. Only its last row matters modulo the
earlier rows, that row has nonzero cofactor vector proportional to
the kernel, and the next Taylor coefficient of the kernel is nonzero.
The denominator derivative drops out at the zero. By symmetry the
individual letter derivatives within that cluster are equal and
nonzero as well.

In the root counts below one may drop any zero coefficients before
applying Descartes. Bounding variations using a full sign list is
valid since inserting omitted signs cannot decrease the variation.

### A chains

Use real nonzero vector letters, possible after common rescaling
because their ratios are real. The ordinary Schur alternant has
monomials with \(n\) descending exponents and successive gaps \(P_i\).
For any nonzero combination, sum Descartes' bounds for the positive
and the negative roots. An odd gap contributes one variation over
the two lists, an even gap at most two. Thus with just one even gap
there are at most \(n\) nonzero real roots. Delete its **higher**
endpoint exponent. The remaining gaps are all odd, giving the
subsystem bound \(n-2\). Monomial normalizations have no effect
at a zero. The interpolation observation proves smoothness in
the vector letters, hence in root coordinates since common scaling
contributes zero derivative there.

### B and C chains, and the equal fork in D

Use vector coordinates \(t_j\), \(X_j=t_j+t_j^{-1}\).
Weyl's formula gives, up to harmless units, the quotient of
alternants above, with polynomials as follows. Write \(e_i\)
for the coordinates of the shifted highest weight. Successive
differences are \(P_i\) along the chain.

* In B, \(e_n=P_n/2\). An odd terminal label is covered already by
  the short-root case. Otherwise the \(e_i\) are half-integers and
  \(f_i(X)=(t^{e_i}-t^{-e_i})/(t^{1/2}-t^{-1/2})\).
* In C, \(e_n=P_n\) and
  \(f_i(X)=(t^{e_i}-t^{-e_i})/(t-t^{-1})\).
* In D, \(e_n=0,\ e_{n-1}=P_{n-1}=P_n\) is odd, and
  \(f_i(X)=t^{e_i}+t^{-e_i}\). The sine alternant vanishes because
  of the zero exponent.

Indeed in each case the denominator polynomials have consecutive
degrees from zero, giving the Vandermonde. In B all vector letters
are real. In C and D all are real or all purely imaginary, since
their ratios and \(t_n^2\) are real.

First take real vector letters. Count polynomial roots in
\((-\infty,-2]\cup[2,\infty)\). Each costs two nonzero real
\(t\)-roots including multiplicity, also at \(X=\pm2\) where the
substitution ramifies. Clear the common denominator, and use a
common monomial to make all exponents integral and nonnegative.
In B use the identity with ordinary integer exponents after the
half-integer shift, so negative real letters cause no issue.
Let \(k\le1\) count even gaps among \(e_i-e_{i+1}\). Descartes
on both signs gives the following bounds.

| Type | Expanded exponent gaps | Bound in \(t\) | Additional forced roots from clearing |
|---|---|---:|---|
| B | mirrored outer gaps, odd central gap \(P_n\) | \(2n-1+2k\) | \(1\) |
| C | mirrored outer gaps, even central gap \(2P_n\) | \(2n+2k\) | \(1,-1\) |
| D | mirrored gaps, common central exponent zero before shifting | \(2n-2+2k\) | none |

Subtracting the forced multiplicities gives the bound \(n-1+k\)
in \(X\). If \(k=0\) the evaluation determinant never vanishes.
Otherwise deleting the higher endpoint exponent of the one even
gap gives the subsystem bound as in A.

For imaginary vector letters in C or D put \(t=iu\),
\(X=iY,\ Y=u-u^{-1}\). Rephase each \(f_i(iY)\) to a real polynomial
using its parity. Each real \(Y\) has a unique positive \(u\) with
nonvanishing derivative. After clearing and shifting, the coefficient
signs at the mirrored exponents are related by
\(-(-1)^{e_i}\) in C and \((-1)^{e_i}\) in D.
Use Descartes on **positive** \(u\) only. Each mirrored pair of
odd gaps contributes one variation, each even pair at most two.
In C the central gap contributes \([P_n\text{ even}]\).
In D there is just one central constant before shifting.
Thus the bound is \(n-1+k+[P_n\text{ even}]\) in C and \(n-1+k\)
in D. Both are at most \(n\). In the borderline case delete the
higher endpoint exponent as before, or delete the final exponent
in C if \(P_n\) alone is even. In that last case the new terminal
exponent is odd. This gives the required subsystem bound here too.

Consequently every letter derivative at a zero is nonzero.
The map \(t\mapsto X\) can lose its derivative only at \(t=\pm1\).
A singular log zero therefore requires **all** letters pinned there.
The log Hessian then has diagonal entries
\(X_j\partial_{X_j}\chi\) up to the common unit, with zero
off-diagonal entries. It is nonsingular on that component and has
only finitely many possible kernels on the whole face. Multiplication
by the other, nonvanishing, component characters only scales that
Hessian. This proves the real criterion for the last family.

## Checks and limits

Run [the exact audit](tools/audit_real_oddness.py) with
`sage -python tools/audit_real_oddness.py`.
It enumerates coefficient signs on the actual expanded exponent
lists for 120 Descartes profiles, checks 403 subsystem coset signs
directly by Weyl matrices including \(F_4\), and tests a genuine
singular pin. In \(C_4\) with ordinary labels \((1,2,2,2)\) take
\((1,1,-1,-1)\). The quotient of the confluent Chebyshev determinant
vanishes there. Its derivatives moving either cluster of \(X\)-letters
are both \(12474\). Independently the original sine alternant on
a torus ray with log velocities \((1,2,3,5)\) gives second derivative
\(-361746\), as the pinned diagonal formula predicts.
This character can be a face factor in higher rank. Discarding
singular face points outright would lose this case.

The tests are sufficient conditions. Several odd labels can defeat
the interpolation bound and disconnected face zeros may meet.
The sign-change identity still holds there. For a different method,
including unrestricted parity in some classical ranks, see
[fixed-plane specialization](SIGNED_PLANE_PARITY.md).
