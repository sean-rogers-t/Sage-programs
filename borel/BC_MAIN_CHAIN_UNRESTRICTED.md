# Removing the last main-chain dependence on the double-bond gcd

## Statement

Use strictly dominant weights in \(B_r,C_r\), \(r\ge4\). We keep the notation of the [double-bond proof](BC_EDGE_GCD_DETERMINANT.md). After removing the genuine global string contribution \(\Theta^{r-2}\) and the distinguished vertex factor of the log Hessian determinant, let \(A\) be the normalized remaining product. We use the vertex, face and winding reductions there, including Weyl invariance after centering. Here is the precise additional implication.

**If every copy of every special edge root of \(A\) persists as its exact binomial on the terminal two-node face, then \(A\) has zero degree on every main node \(1,\ldots,r-1\), with no gcd hypothesis.** In particular degree zero at the special node \(r\) alone implies \(A=1\).

Here is how to use the more general hypothesis. Let \(x,z\) denote the penultimate and terminal variables and \(S(z)\) the terminal edge polynomial, of degree \(d\). Divide the two-node face polynomial by \(S(z)S(x^\delta z)\) with \(\delta=1\) for B and \(2\) for C. Indeed these are the two terminal-length positive directions, and Weyl symmetry supplies the second family of factors. The normalized product has Weyl polygon with labels \((0,d)\) and obeys the reversal under the reflection fixing \(x\), by reciprocity of \(S\). Hence division subtracts this polygon, by Newton additivity, and preserves reversal up to the corresponding monomial. The remaining polygon has labels \((\ell,0)\), \(\ell\) the main edge degree there. More explicitly its support function is the difference of the two Weyl support functions, given in each chamber by the pairing with the corresponding vertex. The divided-out product is a unit near every main edge test at \(z=0\). Use reversal (3) of the double-bond proof on this quotient throughout. Nonvanishing at fixed \(x\) deduced by face divisibility passes to the quotient. Unit removal preserves all the small local roots used there.

Thus the special-end problem can be attacked separately. In what follows a *genuine edge root* is one of the possible extra string zeros left after the global stretch, as defined in the double-bond proof. The only delicate new phenomenon on the main chain is a primitive cube root at the C penultimate position with a compatible long end. At this root the usual first-layer coefficient vanishes. The proof uses a different scale and accounts for one additional root of the local determinant on that scale. All arguments here are internal deductions. We rely on the local frame and analytic preparation of the [row proof](STRETCHED_ROW_DETERMINANT.md) and the [ADE determinant proof](ADE_REGULAR_DETERMINANT.md).

## What passes through

The initial edge list and the exclusion of a nongenuine shared sign root do not use the terminal gcd. Indeed the global string removed at a nongenuine root is exact along the entire binomial, and the two-neighbor calculation uses the displayed pure coefficients there. The following checks concern genuine nonreal roots.

* For B the main-chain proof needed only the zero degree at \(r\). In the blue component propagation include the terminal node when its label is divisible by the root order. This never creates a new red boundary. There is always a blue main center next to a minimum-label red neighbor. The single or delayed two-arm formulas, their phases, and the pure second layer at an immediate short leaf in the final-pair check are unchanged.
* For C the terminal node is blue when \(d\mid 2t\), where \(d\) is the root order and \(t=P_r\) the shifted label. It can be included when blue for the same frontier argument, using the doubled row multiplier. When the center is away from the terminal bond the proof of the path cost lower bound and coefficients uses no further information about that terminal color. At the penultimate center with a red end the argument also uses just the color. For instance the order-four exception at an immediate arrival of terminal label two cannot be red. If a cube is tested by the red-end degree bound, remove any genuine sign copies on the two-node face first as in the last part of the double-bond proof.
* If the C terminal is blue, the penultimate center has an immediate red neighbor on the left, and the terminal first layer \(L=1+\zeta+\zeta^2\) is nonzero except at order three. For \(d\ge4\) the final part of the double-bond proof already handles the case \(d\nmid t\). If \(d\mid t\), the very same delayed coefficient is nonzero. A nonfinal trace cancellation would again need \(t=2\), impossible here. In the final-pair equation (5) there a cancellation requires a negative real value of \((-L)^t\). Conjugate to the principal primitive root, where \(L=\zeta(1+2\cos(2\pi/d))\). Rationality forces \(d=4,6\) by the conjugate magnitude argument there. But in both cases \(d\mid t\) gives positive sign.

After all nonreal cases are excluded, the genuine sign exclusions carry over. At the C penultimate sign root the degree-two numerator displacements vanish regardless of the terminal label. There is just one zero layer, so all selected linear motions vanish. The neighboring zero-degree test on the main chain is unchanged, and all-positive degrees there in C would make the sign root nongenuine. For B that last situation requires the terminal shifted label odd, independently of any gcd hypothesis. Exactly the two-node reversal and quadratic slope test at the end of the main B proof apply. This accounts also for a main endpoint with just one neighbor. A positive main edge degree would now be impossible. If the terminal degree also vanishes the orbit-polytope argument makes \(A\) constant.

It remains to justify the exclusion at order three. Do the other nonreal orders first. For each nonreal root the choice of a red frontier of minimum label is made for its own blue component. If an order-three root is already excluded at a center off the penultimate node by that rule there is nothing more to do for that component. We may therefore assume an order-three center at \(i=r-1\). The red terminal case in the preceding paragraph includes both \(t=2\) (single missing layer in the early pencil) and \(t>2\) (reversal). Below the terminal is blue.

## The blue cube corner

Write \(x=x_i,\ z=x_r,\ P=P_i,\ t=P_r,\ h=P_{r-2}\). Here
\[
                         3\mid P,\qquad 3\mid t,\qquad 3\nmid h.
\]
Set \(x=\zeta\) at a primitive cube root. At \(z\) small with all main variables other than \(x\) zero, the two-node numerator has an exact factor \(x-\zeta\), since all its shifted short-coroot pairings are multiples of three. It has a simple zero near the corner. The normalized character \(f\) has the same property. This use of the face does not assert a global factor.

In fact every prepared copy of \(x-\zeta\) selected by \(A\) stays exactly there on this two-node face. First remove the sign copies **on that face**, as in the double-bond proof. For a sign copy the face character has an exact sign binomial, and the \(z\) layer at the sign is nonzero. Divisibility there gives all required copies and their reflected copies. Let \(\ell\) be the remaining edge degree. Here one may defer a red-end test until after all noncube orders have been treated. The two primitive cube roots have equal multiplicity \(\ell/2\) by reflection. Every selected root has zero linear motion on the \(z\)-axis. Indeed on the ordinary common first-order scale the \(z\) layer vanishes and the order-two displacement can only involve the left neighbor. Restriction to the height hyperplane therefore gives a degree \(r-2\) leading polynomial with roots zero except possibly a constant times that left variable. The full edge order near the cube for general ordinary directions is \(r-2\). Hence any selected prepared subset has roots of at least first order and its monic initial equation specializes to a pure power on the \(z\)-axis. This is the linear-motion argument of the earlier cube test, valid when \(3\mid t\) also. We count motions in \(w=f\), where \(w=0\) at \(x=\zeta\) all along this axis.

If \(\ell>0\), evaluation at \(\zeta\) thus has order greater than \(\ell/2\) in \(z\), impossible by reversal (3) unless the specialization vanishes identically. By the same argument at the inverse root and by parabolic reflection, we can divide off
\[
                 (1+x+x^2)(1+xz+x^2z^2).
\]
The quotient still has the reversal, with the \(z\)-degree bound and the edge degree reduced by two. Its remaining local roots still have zero linear motion on the axis, since they come from the original prepared factor with one exact root removed. Iteration proves the assertion.

## The weighted deformation

Use \(x=\zeta\exp X\), \(w=f\), \(X_0=X|_{w=0}\) and \(B=x\partial_x f\), \(B_*=B(0,0)\ne0\) in the \((w,\text{transverse})\) chart. Let \(\epsilon\) tend to zero. Scale all left main variables \(y_j=\epsilon Y_j\), but take
\[
                 z=\epsilon^{1/3} Z,\qquad t=3g .
\]
Work over complex constants with general directions, clearing the fractional exponent. All primes on angular quantities below denote log derivatives. The leading diagonal data for the ordered cost test will now be
\[
 \begin{array}{c|c|c|c}
   & D & \text{arrival cost} & M\\ \hline
 j\le r-2&
 L_jY_j & \sum_{a=j}^{r-2} P_a &
 B_*P_j^2 b\prod_{a=j}^{r-2}Y_a^{P_a}\\
 r & 9c Z^3 & h+g &
 B_*t^2 (2t/P)b\,Y_{r-2}^h Z^t
 \end{array}
\]
where
\[
 b=(\zeta^h-1)/P,\qquad L_{r-2}=1+\zeta,\quad L_j=1\ (j<r-2),
 \qquad c=\begin{cases}1&t>3,\\ -6/P&t=3.\end{cases}
\]
Here \(b\) is a scalar, distinct from the height vector notation in the row proof. All displayed coefficients are nonzero.

For the left entries these are the ordinary first red paths. Any occurrence of a left variable in \(X_0\) requires its path powers. Any occurrence of \(z\) requires both \(z^t\) and \(y_{r-2}^h\). Indeed the numerator first uses \(z\) at power \(t\), and when the left neighbor is absent there is the exact cube binomial. At power \(y_{r-2}^h z^t\) formula (2) of the double-bond proof gives precisely the coefficient \((2t/P)b\). One can see it directly using the two terms \(1-x^P\) and \(-z^t(1-x^{P+2t})\) together with their left-shifted analogues with \(P+h\) and prefactor \(-y_{r-2}^h\). Those are all terms at the indicated truncation by the first-use rule for reflections. These path facts prove the cost and \(M\) columns and the absence of leading couplings between simultaneous arrivals.

For \(D_r\) consider \(B(0,y,z)\) at \(y=0\). The three denominator factors involving \(z\) multiply to \(1-z^3\). The derivative of the numerator divided by its constant term starts with \(1-(1+2t/P)z^t\), by the two pure terms just used. Thus the log of \(B\) has first nonconstant term \(cz^3\). Its log Hessian gives \(9c Z^3\) at weight one. On the left the ordinary linear terms of \(\log B\) give the other diagonal entries. Every mixed term involving \(z\) and a left variable has weight greater than one.


## Counting and discarding the extra small root

On this scale one must account for **\(r-1\)** small determinant roots. Simply declaring the \(r-2\) restricted roots exhaustive would be incorrect. We prove the count, then locate the extra one.

Use the exact shear from (1)–(2) of the row proof. Denote the angular height vector by \(a\), let \(v=a+a_i\nabla X\), and write \(\gamma=\nabla\log B\) in the \(w\)-chart. The mixed column tends to a nonzero scalar times \(a\) for all small fixed \(w\) as \(\epsilon\to0\). The angular block is
\[
 -B X_0''+ w T,\qquad
 T=-B(X-X_0)''/w+\eta B(v\gamma^t+\gamma v^t)
\]
with \(\eta\) regular. At \(w=0\), the first term of \(T\) is
\((\log B)''-\gamma\gamma^t\). At fixed \(w\), put \(x_0=x(w,0,0)\). In the first term of \(T\) the coefficient linear in any one transverse variable is its **ordinary layer at \(x_0\)** on the corresponding diagonal. Indeed implicit differentiation of \(f=f_{\rm edge}(x)(1+\sum L_j(x)y_j+L(x)z+\cdots)\) gives coefficient \(-wL(x_0)/B(w,0,0)\) in \(X\) at \(z\), and similarly on the left. Here \(L(x)=1+x+x^2\). All off-diagonal entries of that first term require both variables.

For the fixed-\(w\) count, divide the determinant by \(\epsilon^{r-3+1/3}\). Its limit as an analytic germ in \(w\) is
\[
  \text{unit}\ \cdot w^{r-2} L(x_0) Z\,
       \sum_{j\ {\rm left}} a_j^2
          \prod_{k\ {\rm left},\,k\ne j} L_k(x_0)Y_k .
\]
One precise way of checking the orders is to expand in the independent transverse variables first. A determinant term of the whole function uses at least \(r-2\) different transverse positions, since it uses a spanning set of \(r\) weights, and omission of two transverse positions prevents spanning. The same lower bound holds after the implicit coordinate change. At the specified least weight the only possible monomials are squarefree, use \(z\), and omit one left position. For the coefficient omitting \(j\), put that variable equal to zero in the sheared frame. Then the \(j\)-th component of the mixed column is a unit. Use it to make all other mixed components zero by subtracting multiples of direction \(j\) from the other angular directions. On those directions \(v\) has zero constant part after the operation, since the mixed column was proportional to \(a\) at the origin. Both \(v\) after the operation and \(\gamma\) have their respective coordinate factors there. Hence their symmetric product has at least second total order, also in entries involving the omitted axis after restriction to the complementary directions. The lower block on the remaining directions has linear diagonal \(w L_k(x_0)y_k\) or \(w L(x_0)z\). The full angular determinant multiplied by the bounded first diagonal is of higher degree. Expanding by the mixed entries gives the displayed coefficient with common nonvanishing scalar. This argument concerns the Hessian itself, with only Laurent monomial units normalized away.

For general \(Y,Z\) the sum at zero is nonzero. Since \(L(x_0)\) has a simple zero in \(w\), preparation after the indicated power division gives exactly \(r-1\) roots tending to zero with multiplicity.

At \(w=\epsilon^{2/3}V\) all entries of \(T\) are \(O(\epsilon)\). Indeed at \(w=0\) this follows from the calculation of \(\log B\), and the change is \(O(w\epsilon^{1/3})\) since the transverse constant terms vanish. On the height hyperplane the leading diagonal of \(T/\epsilon\) is the one in the table with its terminal entry changed to
\[
                         9c Z^3+V Z\,(\zeta L'(\zeta))/B_* ,
\]
where the prime on \(L\) here is ordinary differentiation. This follows from the linear-in-\(z\) coefficient just computed. The mixed outer products vanish upon restriction at this order. The order of \(X_0''\) is at least two, strictly above \(1+2/3\). Thus the limiting determinant after scaling is a nonzero factor times \(V^{r-2}\) times the restriction determinant of this diagonal. The latter has one simple root
\[
 V_0=-\frac{B_*}{Z\zeta L'(\zeta)}
         \left(9c Z^3+
            \frac{a_r^2}{\displaystyle\sum_{j\ {\rm left}}
                                  a_j^2/(L_jY_j)}\right).
\]
In particular **it already has a pole** in the directions, since there are at least two left positions. Neither denominator can be removed by adding the first term. This also shows that the exact **main** copies observation above is optional in the weighted argument.

At the subsequent scales \(w=\epsilon^{s-1}V\), \(s\) an arrival cost, \(w\epsilon^{1/3}=o(\epsilon)\). Now the limiting angular derivative has exactly the table entries, after restricting. Eliminate earlier pivots as in the row proof. In detail the still uneliminated angular entries joining a position of cost \(s_j\) to one of lesser cost have order at least \(\min(s_j,s)\) by the path test and \(wT=O(\epsilon^s)\). The same lower bound holds on the diagonal, with leading \(-M_j\) from \(-BX_0''\) at its cost. Simultaneous positions have no off-diagonal contribution from \(X_0''\) at that cost. Earlier pivot inverses have strictly smaller pole orders than \(s\), so Schur corrections to the remaining block are \(o(\epsilon^s)\). Corrections to the mixed column tend to zero and the first diagonal has pole order less than \(s\). Restricting to the remaining height hyperplane kills the restricted outer terms from the shear. Consequently for the remaining positions \(T_0\) with current arrivals \(S\), the limiting determinant after nonzero factors is
\[
       \sum_{j\in T_0}a_j^2
       \prod_{l\in T_0\setminus\{j\}}
                (V D_l-\mathbf1_{l\in S}M_l).
\]


## Exhaustion and the last possible tie

At a nonfinal cost the displayed determinant has \(|S|\) simple nonzero roots for general directions. If one position arrives this follows directly by taking the ratio of the constant and linear coefficients after removing zero powers. For two simultaneous arrivals the remaining later positions are on the left. Thus in the proof of the ADE nonfinal test the variable
\(\sum_{\rm later}a_j^2/D_j\)
is again an independent rational coordinate. The two ratios \(M_j/D_j\) are distinct as functions since the new left variable has exponent at least two in its numerator. The same primitive linear equation in the independent coordinate gives irreducibility even over the field including \(Z\). The sum pole is present unless
\[
                    \sum_{j\in S}a_j^2 M_j/D_j^2=0
\]
identically. For a single arrival this is impossible. For a tie the two independent new variables force \(P_j=2\) on the left and \(t=6\) at the end to allow cancellation. The arriving left position cannot be the immediate neighbor, whose cost is smaller. Thus its layer is one. Both coefficients after removing the common \(B_* b\) are positive, so there is no cancellation.

At the last cost a single remaining position produces no root and a final pair produces one simple root unless the numerator vanishes identically, which is impossible by independence of its variables. Consequently we have obtained
\(1+(r-1)-1=r-1\)
simple roots across all scales, for general directions. Each simple root lifts analytically after the power substitution, by the above limiting determinants and the implicit function theorem. This exhausts the count.

For a final pair the root is
\[
                \frac{a_r^2 M_1+a_1^2 M_r}
                     {a_r^2 Y_1+a_1^2\,9c Z^3}.
\]
To avoid a pole the preceding monomials must be proportional, forcing \(r=4\), and the powers of \(Z\) after substituting the pole relation must agree, forcing \(P_1=g\ge2\). Thus \(c=1\). With \(a=a_1,b'=a_4\), put \(q=-9a^2/(b')^2\). Substitution requires
\[
                (b')^2 q^g + a^2\,9\,(2t/P)=0.
\]
Hence \(g\) is odd, \(g\ge3\), and
\[
                        (3a/b')^{2g-2}=6g/P .
\]
In C4 the actual root coefficients give
\[
        a=4g+h+P-4,\qquad b'-a=(P+5g-2)/2.
\]
In particular \(b'/a\le 7/4\), by \(h\ge2,\ P\ge3\). Thus the left side is at least \((12/7)^{2g-2}>2g\), first at three and then by increasing the exponent. But \(6g/P\le2g\). This proves the pole.

Finally a selected nonempty prepared subset must have polynomial trace coefficients in the directions. This follows by preparing its own analytic equation in \(w\), whose specialization at zero transverse variables is nonzero of finite order of vanishing. Each coefficient after substituting the scaled variables is a series with polynomial coefficients at each power of \(\epsilon^{1/3}\). At the earliest selected nonzero scale the leading nonzero roots must form a rational subset over the direction field. This follows by rescaling the monic prepared polynomial and reducing its coefficients, removing zero roots at that scale. At the extra early root the trace already has a pole, and at each subsequent cost every possible nonempty selection has the sum pole just proved. This contradiction excludes the last cube case.

## Checks

The [independent checker](tools/check_bc_blue_cube.py) evaluates full characters from signed permutations, checks the ordinary and fractional layer data, and tests leading determinant coefficients against the extra-root equation. Its examples exercise the cubic cost one and the later different phase, including a tie. The order estimates and the exhaustion argument above are needed for arbitrary rank.

