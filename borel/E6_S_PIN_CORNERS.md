# The two coordinate corners at a same-parity D5 pin

This local argument is part of the [E6 parity comparison](E6_PARITY_CHAMBERS.md). It checks a possible extra contribution when two of the leading forms vanish together. It is a project deduction. We include all coordinate pieces, in particular the one on which the first angular letter is identically zero.

At the powered point the five vector letters are based at \((+,+,+,-,-)\), the first three being equal. Use local displacement coordinates \(y,r,s\), from zero, for the three independent letters. The three string equations are, up to units, \(y,r+s,r-s\). For algebraic parameters use \(x-x^{-1}\) on each letter, changing its sign on the negative pins if desired. These are étale coordinates locally on the vector cover. By choosing a lift one gets the same local calculation on the quotient. Equality and inverse-equality at the indicated signs give the exact linear factors near the point. Write \(T\) for the powered radial coordinate.

## Local statement

Suppose the residual has the same-parity leading part, followed by half-integer and then quartic terms. Here are the precise hypotheses needed in the calculation. Blow up the angular origin and consider the direction \(y=r=0\), \(s\ne0\) in the projective plane. Use \(s=z,\ y=za,\ r=zu\) there. Near \(T=z=a=u=0\) write
\[
 f=z^{12}(a^2-u^2)^3 U
       +T^d z^2(u V+z a^3 W)+T^k z^4 L,\qquad k>2d>0,             \tag{1}
\]
with four units. The symmetric form at \(y=s=0\) interchanges \(r,s\). Then **both corners contribute zero to the first open-divisor count \(v_E\chi_c\)**, at every threshold and for every string label. This refers to the local sum over these directions after separating the mixed pair terms by the parity comparison. It also holds for the corresponding first terms of the residual zero piece. Here \(v_E\) is the order of \(T\) and the open part omits the other boundary components. Any normalizing radial lift factor does not affect the conclusion. We make no claim about pair terms localized to a direction without the separate global cancellation argument.

For the application, (1) follows from three properties of the Weyl terms, also useful for recognizing its hypotheses.

* When all shifted D5 vector frequencies have the same integral parity, they are twice an integral or half-integral weight. The ordinary stretch-two product has the twelve vanishing factors across the two sign clusters, giving \(((y^2-r^2)(y^2-s^2))^3\). The other factors and the residual on squared letters are units by positivity at the identity. In the chosen chart the second pair gives a unit after extracting \(z^6\).
* Each half-integer term has the form \(rs V'+y^3 W'\) with units by the two confluent alternants in the parity comparison. A unique earliest radial term of this kind gives the asserted units even after adding higher terms of the same kind.
* For a \(4+1\) split of shifted frequency parities the leading angular quartic is nonzero on the axis \(y=r=0\). For example in the sum-of-powers alternant the four columns with equal signs need four distinct even Taylor orders. The remaining column can start at order zero. After removing the two squared-displacement Vandermondes, the coefficient is a nonzero constant times the divided-difference expression
  \[
       \frac{(r^2-y^2)^3-(s^2-y^2)^3}{r^2-s^2}.
  \]
  Indeed the four common columns give the Vandermonde in their squared frequencies at orders \(0,2,4,6\). The fifth contributes the sign indicator on the two rows of the negative cluster after subtracting a constant column. Expansion in that indicator and division by the within-cluster Vandermondes give the displayed expression, continued polynomially across coincidences. The difference-of-powers alternant has no term of this degree. Thus a unique earliest quartic term contributes the unit \(L\).

In the E6 application with the aligned singleton at the top of the 27 weights, the other 16 and 10 weights form the two D5 orbits of radial drops one and two in the minuscule difference lattice. The closest drop-one weight is \(s_1\omega_1\). If \(\eta\) is the regular shifted seed, this gives \(d=\langle\eta,\alpha_1^\vee\rangle\). Every drop-two weight has deficit using \(2\alpha_1\) and some additional positive simple-root coefficients (the pure double lowering is absent). Hence \(k>2d\). Each radial minimum in its orbit is unique by Levi regularity. This verifies the order separation when those two orbits supply the half-integer and quartic terms respectively.

## Why a free angular coordinate suffices

Here is the precise use of orders below. Stratify by which local coordinates are nonzero, keeping \(T,z\) nonzero on the pieces under study. In a positive order cone suppose every initially minimal set of monomials of \(f\) is affinely independent and its differences have rank strictly smaller than the number of remaining **angular** variables. The order of the full scalar may additionally include monomials in the variables from string and radial powers. Resolve by a regular subdivision of the order cones, including the scalar sign test. On an open ray over the origin the leading equation on the orbit torus, up to a monomial, is the sum of the corresponding nonzero monomials. It is smooth on its zeros by affine independence. This gives transversality, by the toric chart calculation in the [projected facet proof](NEWTON_PIN_FORMULA.md). In particular the residual strict transform contributes its ordinary zero piece if present. The rank bound leaves a positive-dimensional free torus after saturation on that orbit, both on zeros and on their complement. Each Euler number is therefore zero. Extra monomial factors can change the sign test but preserve this conclusion. A coordinate with a freely varying **unit** direction can be held fixed first, then one uses Euler pushforward. These arguments apply over the relevant open strata of a prior blowup. The initial units here reduce to nonzero constants, or functions of just the fixed unit direction. Exact coordinate zeros are handled by their own pieces. Equivalently take nearby Euler characteristics for the radial coordinate on the graph of a suitable integral power of the scalar, as in the parity comparison. This is an open-divisor test and does not discard a mixed pair in the full horizontal formula.

## Check every direction

Use orders relative to \(T\), with \(p=\operatorname{ord}z>0\), \(\alpha=\operatorname{ord}a>0\), \(\beta=\operatorname{ord}u>0\). Use infinity for an identically zero coordinate. The only nonunit angular string coordinate after extracting powers of \(z\) is \(a\).

1. If \(\alpha<\beta\), the four possible costs in (1) are
   \[
            12p+6\alpha,\quad d+2p+\beta,\quad
                      d+3p+3\alpha,\quad k+4p .
   \]
   Their angular exponents are affinely independent. Equality of the first, third and fourth would require \(10p=2d-k<0\). With finite \(\beta\) even a triple leaves a free variable among \(z,a,u\). For **\(u=0\)** the second term is absent and a triple is impossible, leaving a free variable among \(z,a\).
2. If \(\beta<\alpha\), omit the third term, and replace \(6\alpha\) in the first by \(6\beta\). A triple would force both \(10p+5\beta=d\) and \(\beta=k-d+2p>d\), impossible. This includes **\(a=0\)**, when there are still the two variables \(z,u\). If **both vanish identically**, the single surviving \(T^k z^4\) times a unit leaves \(z\) free. The same free variable works if an identically missing factor makes the scalar zero.
3. For equal finite orders use the blowup of \(a=u=0\). Fix the nonzero finite ratio \(a/u\) in the residue. Off \(\pm1\) the two-variable count of step 2 applies, since the cubic spin term is strictly higher and the first coefficient remains a unit. Near either exceptional ratio use \(a=u(\pm1+w)\). The first cost gains \(3\operatorname{ord}w>0\). A triple is still impossible by the same inequalities. This leaves a free variable also for an **exact** ratio, when the first term disappears. The other charts of this blowup are precisely steps 1 and 2 with the smaller letter divided by the larger. These monomial changes preserve the indicated ranks, including their coordinate faces.

This proves the vanishing in both corners. In particular the angular locus \(y=0\), on which the other two string parameters are nonzero on the punctured piece, has not been dropped. Assuming merely that the quartic term is later than the spin term would miss the inequality in step 1.

