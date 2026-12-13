# Degrees and simply connected lifts for signed hook characters

## The groups

Use the [signed row and column theorem](SIGNED_STABLE_MONODROMY.md) and [hook theorem](SIGNED_HOOK_MONODROMY.md) in their stated stable ranges. Write the highest weight of a simply connected complex group of type B, C or D as \((a,1^b)\), \(k=a+b\ge2\). Let \(N\) be the generic degree on the **vector torus** with coordinates \(t_1,\ldots,t_n\). Thus \(N\) is the degree on the symplectic group and \(2N\) is the degree on Spin. Below we calculate \(N\) uniformly. Write \(A_m(C)=\ker(C^m\to C)\) for sum in an abelian group.

The following geometric monodromy answers hold on the ordered Cartan, on forgetting its Weyl marking, and for the actual Lie algebra target.

* In B put \(m=N\). In C and D for **even** \(k\) put \(m=N/2\). In all these cases the effective group is \(S_m\). For the simply connected group take \(A_m(C)\rtimes S_m\), where \(C\) is the central translation kernel. In B it is the spin kernel of order two. In C and D with even \(k\) it is the entire center.
* In C and D for **odd** \(k\) put \(p=N/2\). On the vector torus, which is effective, the group is \(A_p(C_2)\rtimes S_p\), acting on pairs for \(J(t)=-1/t\). This finishes C.
* In D for **odd** \(k\), the simply connected answer uses \(D_0=\langle\kappa,\tau\rangle\simeq C_2^2\), where \(\kappa\) is the spin translation and \(\tau\) lifts \(J\) by inversion followed by central multiplication. With one origin per four-point orbit, take
\[
 \boxed{\quad
 \{(d_1,\ldots,d_p)\in D_0^p:\ \textstyle\sum d_i\in B_0\}\rtimes S_p,\qquad
 B_0=
 \begin{cases}
 \langle\kappa\rangle,&a\ \text{even and } n=2^j-1\text{ for an integer }j,\\
 0,&\text{otherwise}.
 \end{cases}
 \quad}
\]
In particular both a single row and a single column have zero total. The smallest genuine hook \((2,1)\) already exhibits the extra spin shift. It arises from escape with all vector coordinates diverging after sign changes. It cannot be detected by only counting ordinary torus folds.

These are project deductions. For the representation and effective branch inputs see the two linked proofs. We use the [torus formula](https://arxiv.org/abs/1701.01538) for the [generalized Cayley construction](https://arxiv.org/abs/math/0109066). The separate degree calculation below uses published inputs explicitly identified there. No literature priority claim is intended.

## Reduction to totals

The [conical inertia argument](CONICAL_INERTIA_THEOREM.md) applies on every lift. Nonconical meridians and their conjugates generate all permutations of the appropriate deck orbits and all shifts of total zero. Therefore it suffices to compute the subgroup of possible totals. Weyl return commutes with all the indicated deck operations. It can increase a group only by increasing this subgroup. The Lie algebra comparison uses the regular semisimple orbit, which is geometrically integral, as in the signed theorem.

For central translations over the effective map, self-duality makes the ordered total zero by the [rotation formula](GENERAL_ROTATION_FORMULA.md). The product of all effective inverses is a constant Weyl-fixed torus point. The possible extra total on forgetting the marking is precisely the Weyl action on its lifts. For C and D in even size the effective lattice is the root lattice. Every simple coroot in these ranks pairs to one up to sign with some lattice element, by the Cartan columns. A Weyl-fixed point must therefore annihilate every root, so is the identity. Its lifts are central. For B one must exclude the extra Weyl-fixed point with all vector coordinates \(-1\). We do this next.

For odd size in C and D the [general parity argument](SPIN_MINUSCULE_MONODROMY.md) gives total zero for \(J\), even on the quotient in these ranks. It applies at places escaping to infinity as well. The D spin total will need a different argument.

## B. Computing the norm even with escape

Use
\[
 x_i=t_i+t_i^{-1},\quad y_i=t_i-t_i^{-1},\quad F_i=y_i\partial_{x_i}\chi,
\]
and work over a general transverse disk at \(F_i=0\), with parameter \(s=F_i\) and all other outputs fixed. Each inertia cycle has a vector of normalized integral valuations on the source torus. By the [logarithmic residue theorem](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md), any nonzero vector here must be parallel to the \(i\)-th axis.

### Interior factors

Inversion of \(t_i\) exchanges the parameters \(s,-s\). Interior limiting points occur with equal lengths under this symmetry. Their contributions to the constant product of the \(i\)-th coordinates cancel except possibly those with \(t_i=-1\). Work on that fixed torus. The remaining map is the logarithmic gradient of the restricted inversion-symmetric character. If nondominant, there are no such points. Otherwise the general fixed-torus inverses are étale there. Solve the tangential equations locally and use \(\log(-t_i)\) as parameter. The normal output is odd, of finite order since no positive-dimensional fiber can persist above a generic target divisor. Indeed such a family would have full source dimension over a proper target locus. Thus each such point contributes odd local length.

The degree of **any** dominant inversion-symmetric Laurent gradient in positive rank is even. Add to its potential
\[
 \epsilon\sum_j(t_j^M+t_j^{-M})
\]
with integer \(M\) larger than all original exponent one-norms. For \(\epsilon\ne0\) every proper face has simplex support with independent vertices as vectors, hence the gradient has normalized volume degree \((2M)^{\rm rank}\) by the [toric argument](GENERAL_CAYLEY_DEGREE.md). Over a geometric generic target use Puiseux series in \(\epsilon\). Points of zero valuation vector recover the original degree by unique lifting at the simple inverses. At any nonzero vector the number equals that at its negative. Compose inversion with an extension of negation on the independent target coordinates to the algebraic closure of their function field. Thus losses have even total. Applying this on the fixed torus proves that the interior contribution equals one.

### Escaping factors

Pair an escaping cycle with the one given by reflection. If the product of its \(i\)-th coordinates is \(g(s)\) with order \(v>0\), the paired product is \(1/g(-s)\). The order \(v\) is the **normalized** valuation of the individual character on the branch, since the cycle length cancels the fractional denominator. Thus the pair contributes \((-1)^v\) in the limit. It is enough to show that the positive places occur in even orbits, including residue degrees.

Consider the prime divisors of the finite target normalization above the wall with \(v>0\). Signed permutations of the other \(m=n-1\) positions preserve \(v\) and residue degree. Suppose an orbit is odd. Its stabilizer contains every independent sign inversion, since these form a normal two-group. The irreducible closure \(Z\) of the residual torus coordinates is therefore stable under each inversion. It lies in the singular-zero locus of the face character. Indeed the leading logarithmic moments must vanish, including the radial one whose nonzero height times the face value occurs. This face, up to its vertex-coordinate factor, is the exterior character of size \(b\) in the remaining \(B_m\). The extremal weights on an exposed face give the irreducible character of its Levi, by lowering only along roots of height zero. Here the remaining highest weight is the column of length \(b\). For \(b=0\) the residual character is one and escape is already impossible.

On \(Z\) a constant coordinate equals \(1\) or \(-1\). The \(x_j=t_j+t_j^{-1}\) for the remaining \(h\) nonconstant coordinates are generically distinct. Equality of two would force their torus coordinates to agree or be reciprocals identically, incompatible with either separate inversion. Pin the constants. The residual character
\[
 [z^b]\,(1+z)\prod_{j=1}^{m}(1+x_jz+z^2)
\]
is symmetric multiaffine in the \(h\) free \(x_j\), hence affine linear in their elementary functions. At a general point of \(Z\) these functions have independent ambient differentials by Vandermonde and the torus coordinate changes are étale in the free positions. Singular vanishing therefore forces this polynomial to vanish identically with the indicated constants pinned. The conclusion includes \(h=0\).

Let \(b_-\) be the number pinned to \(-1\). The orbit size is a multiple of \(\binom{m}{b_-}\), hence \(\binom{2m+1}{2b_-}\) is odd by the binomial theorem modulo two. Set every free coordinate to \(1\). With \(M=2m+1\) the value becomes
\[
 K_b(2b_-),\qquad K_j(r)=[z^j]\,(1-z)^r(1+z)^{M-r}.
\]
Double-counting two subsets with sign given by their intersection gives
\(\binom Mr K_j(r)=\binom Mj K_r(j)\).
But \(K_{2b_-}(b)\equiv\binom M{2b_-}\pmod2\), so the value is nonzero. This contradiction proves the even-orbit claim. Both norm contributions are one. Thus also in B the product is the identity and all its lifts are Weyl-fixed.

## D in odd size. Where a spin total can occur

On Spin write \(U^2=\prod_i t_i\). Take \(\tau\) acting by \(J\) on the vector torus and \(U\mapsto\alpha/U\), where \(\alpha^2=(-1)^n\). Both choices are central translation followed by inversion, since the translating vector has all coordinates \(-1\). The spin translation \(\kappa\) negates \(U\). These commuting involutions act freely on a generic fiber and the fixed set of any nontranslation involution here is finite.

On an ordered target meridian, cycles on individual vector-torus points occur in disjoint pairs under \(J\). For nonzero valuations \(J\) reverses the vector, and for zero valuations a stable cycle would limit to a fixed point over a generic target divisor. Following a cycle of \(J\)-pairs therefore amounts to following one full individual vector cycle. Its spin shift is the parity of
\[
                              \sum_i v_i,
\]
since \(U^2=\prod t_i\). Here the integral vector \(v\) is normalized on the individual vector cycle. Either member gives the same parity. Only escaping cycles matter.

Every possible wall is rational linear by the residue theorem. Choose a sufficiently general *purely imaginary* point on it, possible by Zariski density, and a purely imaginary transverse direction. On this disk the antiholomorphic operation
\[
                          t_i\longmapsto -\overline{t_i}
\]
preserves the inverse problem while conjugating the disk parameter, because the character is real of odd parity. It acts on the set of cycles and preserves \(v\). Choose from each escaping \(J\)-pair the direction with one specified orientation on the normal. Cycles moved by this operation contribute zero in pairs. For a fixed cycle, every finite nonzero vector coordinate has purely imaginary limit. Among \(x_i=t_i+t_i^{-1}\) diverging with the same pole order, the ratios of their leading coefficients are real. Indeed such ratios have well-defined limits on the cycle, and the common sign cancels on applying the operation.

We classify all cycles with these two properties. The **only** possibilities, after inverting some vector coordinates, have all \(t_i\to\infty\) at the same rate, \(a\) even, \(n\) odd, and leading \(x_i\) proportional to a sign vector with one more plus than minus. Independent inversions are available here as character symmetries on the vector torus even when outside the Weyl group, by the signed character formula.

### Real restrictions on the leading terms

Set \(u=a-1\), so \(u+b=k-1\) is even. The [hook derivative formula](SIGNED_HOOK_MONODROMY.md) in type D is
\[
 \partial_{x_i}\chi=H_i E_i,\quad
 H_i=[z^u]\frac{1-z^2}{(1-x_i z+z^2)\prod_j(1-x_j z+z^2)},\qquad
 E_i=[z^b]\prod_{j\ne i}(1+x_jz+z^2).
\]
It holds also for the endpoint shapes. In alphabets we write \(X+c\) for adjoining one copy of a letter and \(X-c\) for deleting a specified copy. Denote complete and elementary functions by \(h_j,e_j\), setting negative indices to zero. We need two elementary facts.

1. For a nonzero real alphabet \(X\), \(h_u(X+c)\) is strictly positive for even \(u\). For odd \(u\) it has strictly positive derivative in \(c\). Indeed \(u!h_u\) is the \(u\)-th moment of a linear combination of independent standard exponential random variables with the letters as coefficients. This follows from their factorial moments. Differentiate the odd moment under the integral.
2. Consecutive coefficients in the degree range of a real-rooted polynomial with nonzero constant term cannot both vanish. Otherwise some derivative has a multiple root at zero. By interlacing, or the strictly decreasing logarithmic derivative between roots, that multiple root would have to come from a zero of the original polynomial. In particular for \(b<|X|\) and nonzero real letters, \(e_b(X-X_i)\) cannot vanish for two distinct letter values. Subtraction would give consecutive vanishing for the remaining product \(\prod(1+X_jz)\), with the top-degree endpoint immediate.

Let \(r\) coordinates have the largest pole order. Invert coordinates if necessary so every divergent \(t_i\) has a pole. Normalize those \(r\) leading \(x_i\) to a real alphabet \(X\) of nonzero values. Every lower group with equal positive pole order likewise has real leading ratios. A leading moment cancellation requires a singular zero of the exposed character, as in the B calculation.

### Exclusion if \(r\le b\)

The leading face factors, up to nonzero monomials and scaling, as
\[
              \left(\prod X_i\right)h_u(X)\ \cdot\
              \operatorname{in} E^{\rm tail}_{j},
 \qquad j=b-r+1,\quad
 E^{\rm tail}_q=[z^q]\prod_{i\ {\rm outside\ top}}(1+x_i z+z^2).
\]
This is the exposed Levi character. The top \(GL_r\) factor has weight \((a,1^{r-1})\). Below it the remaining ones give an exterior power, restricted in turn to the leading face for the lower orders. The exterior identification here also covers an empty residual root system, by the same signed subset expansion. In detail, an entirely filled lower block of positive height contributes its product. A partially filled block contributes one ordinary elementary function. If all positive blocks are filled, the remaining positions contribute the indicated signed exterior coefficient on the finite coordinates. No two partially filled factors occur.

At the actual leading values the tail factor is smooth at every zero, and whenever it vanishes the initial coefficient for \(j+1\) is nonzero. To see both facts, a partially filled positive block gives consecutive elementary coefficients of a product with real letters, after common scaling. The elementary hypersurface is smooth on its torus. Vanishing of all derivatives implies vanishing of the preceding elementary function by summation, then all its derivatives by subtraction and division by the variables. Iterate to get a contradiction. A filled endpoint product cannot vanish. On a finite block write \(x_i=i_{\mathbb C} z_i'\) with real \(z_i'\), where \(i_{\mathbb C}^2=-1\). On substituting \(z=-i_{\mathbb C}w\), the generating factors become \(1+z_i'w-w^2\), all real-rooted. Consecutive nonvanishing in the stated sense follows again. To check smoothness suppose also that one free partial vanishes at a zero of coefficient \(q>0\). Omitting that factor gives coefficients \(c_j\) with
\(c_{q-1}=0,\ c_q=c_{q-2}\).
For \(q=1\) the first condition is impossible. Otherwise the adjacent coefficients around a missing interior coefficient must have opposite signs, by interlacing applied to the \((q-2)\)-nd derivative and its nonzero constant term. This contradicts equality. Here \(q\) is at most the finite block size, and \(q+1\) still lies in the degree range. Finite coordinates are away from \(t_i=\pm1\), so the changes to \(x_i\) are étale.

Similarly \(h_u(X)\) is smooth at any real zero on this torus. For odd \(u\) each partial is \(h_{u-1}(X+X_i)>0\), and even \(u\) has no zero. Thus singularity forces *both* factors to vanish. There are distinct top letters at positions \(i,l\), since equal nonzero letters cannot give zero. Every \(H_i\) in that block has nonzero leading coefficient \(h_u(X+X_i)\) by strict increase from \(h_u(X+0)=0\). Hence \(E_i,E_l\) must be \(O(R^{-u-1})\) by boundedness of the corresponding targets, where \(R\) is the largest absolute scale.

Put \(P(z)=\prod_{h\ne i,l}(1+x_h z+z^2)\). Subtract the two expressions for \(E_i,E_l\) and use \(|x_i-x_l|\) comparable to \(R\). This gives \([z^{b-1}]P=O(R^{-u-2})\), and therefore
\[
                        [z^b]\,(1+z^2)P=O(R^{-u-1}).
\]
Yet its highest possible order comes from all the other \(r-2\) top positions and tail coefficient \(j+1\). Each lost top position costs more than a lower position can recover. For precision, when \(j+1\) extends into the finite positions the surviving factor also includes \(1+z^2\), so the relevant finite coefficient is \(c_{q+1}+c_{q-1}\) in the **original** variable. After imaginary substitution it becomes, up to a common phase, \(c_{q+1}-c_{q-1}\) in the real-rooted coefficients of the full finite block. The missing \(c_q\) makes this nonzero by opposite signs. When \(j\) ends in a partially filled positive block the extra \(z^2\) has strictly lower order. Thus the leading coefficient is nonzero in all cases and has at least constant order of magnitude. This contradiction excludes the case.

### The leading singularity if \(r\ge b+1\)

On the top positions the leading equations are
\[
                       h_u(X+X_i)\,e_b(X-X_i)=0 .
\]
The elementary factors cannot all vanish, since they differentiate \(e_{b+1}\) which is smooth on its torus by the preceding argument and Euler's identity. Hence \(u,b\) are odd. The complete factors cannot all vanish either, since strict increase would force all letters equal. The two elementary facts now leave exactly two values. Let \(\gamma\) have multiplicity \(L\) and kill the complete factor, and let \(\delta\) have multiplicity \(M\) and kill the elementary one. No letter kills both. They have opposite signs by positivity on a one-sign alphabet. Orient the common scale so that \(\gamma<0<\delta\). In particular \(M\ge2\), since otherwise deleting \(\delta\) leaves a single repeated nonzero value.

Now \(h_u(X)\ne0\) by strict increase and \(e_b(X)\ne0\) because \(e_{b-1}(X-\delta)\ne0\) at the missing coefficient. Thus for any position of lower scale both factors have nonzero leading terms, of total order \(R^{k-1}\). A slower divergent position has unbounded \(y_i\), and a finite position has purely imaginary \(t_i\) and hence nonzero limiting \(y_i\). Both contradict bounded targets. Thus \(r=n=L+M\).

At such a point \(X\) the vector of leading partials
\(q_i=h_u(X+X_i)e_b(X-X_i)\)
has derivative of rank \(n-1\), with kernel the radial line. Indeed a vector in its kernel preserves the vanishing complete factors in the first block, and the elementary ones in the second, to first order. Differences within each block force the vector entries equal there. The complete difference has nonzero multiplier \(h_{u-1}(X+\gamma+\gamma)\). In the second block the multiplier up to sign is \(e_{b-1}(X-\delta-\delta)\), also nonzero. To see the latter, set \(C=X-\delta\), so
\[
 (M-1)e_{b-1}(C-\delta)
   =\partial_\delta e_b(C)
   =-\gamma(n-b)e_{b-1}(C)/(\delta-\gamma).
\]
Differentiate jointly in the two block values, using Euler and the sum of all single-letter derivatives. Finally varying \(\gamma\) alone changes \(h_u(X+\gamma)\) to first order, by the same strict derivative test. This proves the rank. The derivative matrix is symmetric since the partials come from the top homogeneous character. Both its left and right kernel are spanned by \(X\).

### The second layer forces balance

Write \(q_i^{(2)}\) for the next term in \(\partial_{x_i}\chi\), homogeneous of degree \(k-3\). A necessary condition for escape is
\[
                            \sum_i X_i q_i^{(2)}(X)=0 .
\]
Indeed use one of the \(x_i\) divided by its nonzero leading label as the common scale, now denoted \(R\) itself. The normalized tuple is \(X+O(R^{-2})\). To see this divide the partials by \(R^{k-1}\), use boundedness of the targets and \(|y_i|\) comparable to \(|R|\), and invert a transverse minor of the leading derivative. The coefficient errors start at \(R^{-2}\) by parity. Pairing with \(X\) kills the linearized leading correction. Terms of order \(R^{-2}\) must cancel since the normalized partials are \(O(R^{-k})\) and \(k\ge3\).

Set \(A=X+\gamma,\ C=X-\delta\). Direct expansion gives
\[
 H_i^{(2)}=-(n+u)h_{u-2}(X+X_i),\qquad
 E_i^{(2)}=(n+1-b)e_{b-2}(X-X_i).
\]
For example factor \(1+z^2\) out of each quadratic and expand in \(z/(1+z^2)\). The two nonvanishing factors on the opposite blocks satisfy
\[
 M h_u(X+\delta)=-\gamma(n+u)h_{u-1}(A),
 \qquad L e_b(X-\gamma)=\delta(n-b)e_{b-1}(C).
\]
For the first, subtract \(h_u(A)=0\) and use the difference multiplier \(h_{u-1}(A+\delta)\). Evaluate \(M\) times the latter by differentiating \(h_u(A)\) jointly as above. The second follows by subtracting \(e_b(C)=0\) and differentiating it in \(\gamma\). Hence the necessary condition, after division by nonzero factors, is
\[
 (n-b)\frac{h_{u-2}(A)}{h_{u-1}(A)}
   +(n+1-b)\frac{e_{b-2}(C)}{e_{b-1}(C)}=0 .
\]
The two-value coefficient recurrences give
\[
 (n+u-1)\gamma\delta\frac{h_{u-2}(A)}{h_{u-1}(A)}
       =(L+u)\gamma+(M+u-1)\delta ,
\]
\[
 (n+1-b)\gamma\delta\frac{e_{b-2}(C)}{e_{b-1}(C)}
       =-(L-b+1)\gamma-(M-b)\delta .
\]
Differentiate the two ordinary generating functions in their series variable and clear the two linear denominators to obtain these identities at \(h_u(A)=e_b(C)=0\). They include index one with negative coefficients set to zero. Substitution leaves
\[
                (u+b-1)((M-1)\gamma+L\delta)=0 .
\]
Since \(u+b\ge2\), this forces \(\gamma/\delta=-L/(M-1)\). If \(M>L+1\), the positive letters of \(A\) are more numerous and larger in absolute value than the negative ones. Starting with balanced pairs and extra positive letters shows \(h_u(A)>0\), by increasing the negative letters and using the positive partials. For \(M<L+1\) the sign is reversed. Therefore \(M=L+1\) and \(\gamma=-\delta\), as claimed.

### Counting actual places, with ramification

Rescale \(X\) to a sign vector \(\sigma\) with sum one. Each such vector is genuinely possible, and gives a **single** geometric place in the direction where every \(t_i\to\infty\). In fact this place has ramification index \(k\). Here \(u,b\) are both odd. At the full line \(x=R\sigma\), all partials vanish identically. For a negative position, adjoining an extra negative to form \(H_i\) balances the two signs and its generating function is even. For a positive position, deleting it to form \(E_i\) similarly balances the signs. The leading rank proof applies to these values, since the opposite factors do not vanish.

Fix an index \(j\), let \(R=x_j/\sigma_j,\ s=1/R\), and prescribe general fixed targets \(F_i\) for \(i\ne j\). Near this branch each \(x_i\) determines the unique large \(t_i\), with \(y_i\sim x_i\). The scaled equations \(R^{-k}F_i\) are analytic in \(s,x/R\). Their derivative in the normalized coordinates other than \(j\) at \(s=0\) is invertible. Indeed the full derivative there is \(\operatorname{diag}(\sigma)H_0\), with \(H_0=Dq(\sigma)\) symmetric of rank \(n-1\) and kernel \(\sigma\). Thus the implicit theorem gives exactly one analytic solution in \(s\), and
\[
 x=R\sigma+\xi,\qquad \xi=R^{1-k}(\eta+o(1)),\quad \eta_j=0 .
\]
Here the exact critical line gives the stated order and \(\eta\) varies freely with the prescribed outputs. The left kernel of the leading scaled derivative consists of constants. Consequently the limiting wall is \(\sum_i F_i=0\).

To check that the germ actually crosses nearby targets, put \(H(R)=\chi''(R\sigma)\) in the \(x\) coordinates and \(Y=R\sqrt{1-4/R^2}\) using the unit square root. The sum of targets has no linear term in \(\xi\), since \(H(R)\sigma=0\) by differentiating the critical line. Its quadratic term is
\[
 \xi^t\left(\frac RY H(R)+\frac Y2 H'(R)\right)\xi .
\]
Indeed \(y_i=\sigma_iY+(R/Y)\xi_i+\cdots\), and contracting the third potential derivative with \(\sigma\) differentiates \(H(R)\). Since \(H(R)\) has leading term \(R^{k-2}H_0\), the sum starts with
\[
                   \frac k2 s^k\,\eta^t H_0\eta .
\]
Higher Taylor terms have strictly smaller size, also seen by expanding the analytic scaled equations in \(\xi/R=O(s^k)\) and multiplying by \(R^k\). The quadratic coefficient is generically nonzero by the same principal minor. This gives one cycle of length \(k\), with uniformizer \(s\) recovered from an actual coordinate. Its valuation entries are all \(-1\), each counted **once** for the spin total.

The cycle is fixed under negative conjugation at general imaginary wall targets, by uniqueness for the sign pattern. Different patterns with sum one give distinct limiting ratios. Inverting coordinates gives the same count at each all-sign normal. Thus at such a wall the possible odd total is exactly
\[
                      n\binom{n}{(n-1)/2}\pmod2
\]
when \(n\) is odd and \(a\) even. No other cases contribute. The binomial is odd precisely when \((n-1)/2\) and \((n+1)/2\) have disjoint binary supports. For consecutive positive integers this says \(n=2^j-1\). This proves the ordered formula, including occurrence of the extra total.

### Forgetting the D marking

It suffices to test the reflection interchanging coordinates one and two, since the possible extra total factors through the Weyl group after dividing by ordered totals. Follow the quotient meridian as a half-turn with Weyl return. Over the generic reflection wall the only nonzero valuation directions are multiples of \((1,-1,0,\ldots,0)\). Thus \(U\) has nonzero finite limit in every case and is fixed as a character under this Weyl swap.

Follow a cycle on the \(D_0\)-orbits back to its initial orbit. If the vector point returns without applying \(J\), the limit of \(U\) precludes any spin shift. An interior return via \(J\) would require a point fixed under \(J\) or its product with the reflection. The fixed sets have dimension at most one and cannot dominate this wall. An escaping return via \(J\) must include the swap, since \(J\) reverses valuation. It forces every untouched limiting \(t_i\) to satisfy \(t_i^2=-1\). It also forces the leading ratio of \(x_1,x_2\) to equal its reciprocal, as \(J\) negates both and the swap interchanges them. The ratio is well defined along the cycle before Weyl return, so these are exactly the imaginary-limit and real-ratio hypotheses used in the exclusion above. They would require all positions to diverge, a contradiction. Thus no further total occurs.

## Degree I. A general topological formula

Let \(\Phi\) be **any** Laurent polynomial on a complex torus \(T\) of positive dimension \(n\), with dominant logarithmic gradient. Write \(\mathrm e\) for compactly supported Euler characteristic, which agrees with ordinary Euler characteristic on complex algebraic sets. For a general constant \(c\) one has
\[
                    \boxed{\deg D\Phi=(-1)^{n-1}\mathrm e\{\Phi=c\}.}       \tag{1}
\]
In particular this computes the degree of any fixed irreducible Springer–Cayley map when the character lattice used is the actual one on the group. A lattice isogeny scales both sides by its degree.

**Published input.** [Huh's smooth very affine theorem, Theorem 1](https://arxiv.org/abs/1207.0553) counts the zeros of a general invariant logarithmic one-form on a smooth closed subvariety of a torus by its signed Euler characteristic. Apply this on each smooth component of the general level. Here is the additional step comparing this count with the degree of the gradient. It is included explicitly because the gradient equates an actual vector and the critical-point problem on the level only equates directions.

Choose a very general direction \(v\), with coordinates independent over the rationals. On the inverse curve of the line \(D\Phi=\lambda v,\ \lambda\ne0\), pass to the smooth projective model of each component. Over nonzero \(\lambda\) the map is finite, since a very general line avoids every nonproper hyperplane there by the [residue theorem](LAURENT_NONPROPER_HYPERPLANES_AUDIT.md). Work initially over its étale open. The sum of the degrees of \(\lambda\) is the gradient degree. No omitted point over an exceptional nonzero \(\lambda\) affects a general level, by finiteness. On each model
\[
                  d\Phi=\lambda\sum_j v_j\,dt_j/t_j .
\]
At a pole of \(\lambda\), some \(t_j\) has nonzero valuation, because a torus limit would give finite gradient. Thus the logarithmic form has a simple pole there with nonzero residue by the choice of \(v\). The order of pole of \(\Phi\) equals that of \(\lambda\). Conversely a pole of \(\Phi\) forces one of \(\lambda\), by the same identity. The two rational functions therefore have equal degrees on every component.

A general level meets this curve as many times as that sum of degrees. Exactly there the indicated invariant form vanishes on the level, since \(D\Phi\) is nonzero everywhere on a general level. The generic choices may be made jointly. All exclusions apart from rational dependence are algebraic generic conditions on \(v,c\), using constructibility of critical-point counts. Equivalently work with algebraically independent parameters. If the logarithmic form theorem is stated for general integral exponents, the same generic count follows by constructibility and their Zariski density. This proves (1). It does not identify a special critical fiber with a generic level.

## Degree II. Reduction to at most \(k-1\) variables for signed characters

Suppose
\[
 \Phi=f(p_1,\ldots,p_k),\qquad
 p_j=\sum_{i=1}^{n}x_i^j,\qquad x_i=t_i+t_i^{-1}.
\]
Here \(f\) is any polynomial, and for the hook formula it is linear in \(p_k\) with constant nonzero coefficient. Indeed the leading coefficient of \(\partial_{x_i}\chi=Q(x_i)\) is \((-1)^b\), so the coefficient of \(p_k\) is \((-1)^b/k\). The lower terms in \(f\) matter and can be taken from the hook character formula. The following algorithm allows arbitrary \(f\) at the cost of computing its ordinary level Euler characteristic in \(k\) variables as well. All formulas use the same general \(c\).

Choose \(A\) positive pins \(x_i=2\), \(B\) negative pins \(x_i=-2\), and \(m=n-A-B\) free positions. Put \(q_j=A2^j+B(-2)^j\) and
\[
 \mathcal B=\{p\in\mathbb C^k:f(q+p)=c\},\qquad
 E(d_1,\ldots,d_h)=
 \mathrm e\!\left\{z\in\mathbb C^h:
          \left(\sum_i d_i z_i^j\right)_{1\le j\le k}\in\mathcal B\right\}.
\]
The dependence on the pins is understood. For hooks \(\mathrm e(\mathcal B)=1\) by solving for the last moment. Write \(L_m=E(1,\ldots,1)\) with \(m\) arguments. The empty tuple contributes zero at a general level. Since \(t\mapsto t+1/t\) has fiber count \(2-[x=2]-[x=-2]\), (1) and Euler integration give the vector degree
\[
 \boxed{N=(-1)^{n-1}
       \sum_{A+B+m=n}\frac{n!}{A!B!m!}(-1)^{A+B}2^m L_m .}          \tag{2}
\]

For \(m<k\) keep \(L_m\) as defined. Otherwise put
\[
 C_{m,k}=k!\,[z^{m-k}]\frac{(1+z)^m}{\prod_{j=1}^k(1+jz)}.
\]
For a set partition \(\Pi\) of \(\{1,\ldots,m\}\) and permutation \(\sigma\) of its blocks, let \(d(\Pi,\sigma)\) list the total sizes of the blocks in each cycle of \(\sigma\). Then
\[
 \boxed{L_m=C_{m,k}\mathrm e(\mathcal B)+
      \sum_{j=1}^{k-1}(-1)^{m-j}
      \sum_{|\Pi|=j}\ \sum_{\sigma\in S(\Pi)} E(d(\Pi,\sigma)).}     \tag{3}
\]
All remaining level calculations for hooks thus involve at most \(k-1\) variables, independent of rank. For fixed \(k\) one can aggregate the inner sum by block sizes. A multiset of sizes \(s_1,\ldots,s_j\) occurs
\(m!/(\prod s_i!\prod_t m_t!)\)
times, where \(m_t\) counts blocks of size \(t\). Thus the number of different calls grows at most polynomially in \(n\) for fixed \(k\).

The Euler numbers in (3) are effective algebraic data. Treat the level equation over a field with \(c\) transcendental over the coefficients. Upon projecting off the last variable, stratify by univariate degree and by degrees of greatest common divisors with derivatives, using coefficient tests and subresultants. This gives the number of distinct roots or Euler number one for the entire line. For multiple equations take the common gcd first, treating all-zero and nonzero constant cases separately. Inequations can be removed by inclusion-exclusion. Integrate these finite fiber counts by the same procedure on the lower-dimensional strata. This terminates at points and also works by generic complex specialization. For univariate input \(E(d)\) is just the degree, with zero for a constant polynomial.

### Proof of the moment reduction

Consider the first \(k\) power sums on \(\mathbb C^m\) with \(m\ge k\). Every fiber is a complete intersection of dimension \(m-k\). Indeed at projective infinity its equations are the homogeneous moments equal to zero. No nonzero solution has at most \(k\) distinct nonzero entries. Grouping by value would give an invertible Vandermonde system in the nonzero values times their multiplicities. Hence infinity is smooth of expected dimension \(m-k-1\), or empty for \(m=k\), and transverse on compactifying every fiber. Surjectivity in the affine chart follows from Newton identities with \(m-k\) unused variables set to zero. A component of excessive dimension would force one at infinity. These arguments apply also to the shorter initial lists of moment equations.

The Euler number of a smooth fiber is \(C_{m,k}\). Use the tangent normal sequence and Gauss–Bonnet on its projective compactification of multidegree \(1,\ldots,k\), then subtract the same expression on the infinity hyperplane. The numerator changes from \((1+z)^{m+1}\) to \((1+z)^m\) by this subtraction.

By the derivative Vandermonde, singular points of a fiber are exactly tuples with equality partition \(P\) of size \(h<k\). They are isolated since the first \(h\) moment equations in the distinct block values already have invertible derivative there. At such a point use \(\mu_j(P)\) for the local Milnor number of the first \(j\) moment equations through the point, with \(\mu_h=0\). For zero-dimensional fibers use local length minus one. Replacing isolated singularities by their Milnor fibers changes the Euler number by the sum of \((-1)^{m-k}\mu_k(P)\). There is no change at infinity by the transverse compactification. Thus to recover the possibly singular fiber from the smooth number one **adds** \((-1)^{m-k+1}\mu_k(P)\) per singular point.

We use the classical Milnor fiber theorem for isolated complete intersections and the Lê–Greuel formula, in its count of Morse points on a smoothing (see [The Lê–Greuel formula for functions on analytic spaces](https://www.jstage.jst.go.jp/article/tmj/68/3/68_1474652267/_article/-char/en) for context). In this setting the count can be made explicit. For \(h\le j<k\),
\[
 \mu_{j+1}(P)+\mu_j(P)
 =\sum_{\substack{s_D\ge1\ (D\in P)\\\sum s_D=j}}
          \prod_{D\in P}s_D!\,
                 {\left\{\begin{matrix}|D|\\s_D\end{matrix}\right\}}.       \tag{4}
\]
The braces count partitions of a set into a prescribed number of nonempty blocks.

Here are the details ensuring that the right side uses the actual smoothing. Perturb the first \(j\) target moments generically near their given values. Critical points of moment \(j+1\) on this smoothing have exactly \(j\) distinct entries. Fewer are excluded by genericity and more by the derivative rank. They are Morse. The Lagrange derivative polynomial of degree \(j\) vanishes at the \(j\) distinct entries and hence has simple zeros. Its derivative gives a nonzero scalar on each block in the diagonal Hessian of the constrained function. The tangent space is the direct sum of the blockwise sum-zero spaces by the Vandermonde equations. The standard quadratic form on each such space is nondegenerate. Coincident critical *values* do not change the Morse count. This smoothing computes the Lê–Greuel count since the critical point of the next function on the original local complete intersection is isolated. Indeed a critical tuple has at most \(j\) values and for each partition its first as-many moment equations have invertible derivative in the distinct values. Equivalently a further tiny generic perturbation of the function preserves every simple critical point, with no other points entering the local ball, by this isolation.

Near the given point, choose how each original block \(D\) splits into \(s_D\) nonempty blocks. Their values solve \(j\) moment equations with positive multiplicity weights. We claim their local degree is \(\prod_D s_D!\). To see it write the new values as the old distinct centers \(c_D\) plus increments \(z_i\). For the \(s_D\) increments near \(c_D\), put \(M_{D,t}=\sum d_i z_i^t\) with positive subblock sizes \(d_i\). The matrix of the first \(j\) moment differences on the columns \(M_{D,t},\ 1\le t\le s_D\), is invertible. Its entries are \(\binom{\ell}{t}c_D^{\ell-t}\) in row \(\ell\). A linear relation among rows would give a degree-at-most-\(j\) polynomial without constant term whose derivative vanishes at the centers to total order \(j\). Give increments in group \(D\) weight \(1/s_D\). All omitted terms have weight greater than one. After inverting the matrix the initial equations are therefore precisely \(M_{D,t}=0\) for the stated ranges. By Vandermonde and positivity their common zero is only the origin.

These weighted initial equations retain local degree. For example scale each increment by \(\epsilon^{1/s_D}\) and divide the corresponding output by \(\epsilon^{t/s_D}\). The rescaled map converges uniformly to the initial map on a sphere, where the latter avoids zero. Local degree is unchanged by this homotopy and by invertible scalings. Within each group the initial map has ordinary homogeneous degrees \(1,\ldots,s_D\) and only the origin over zero, hence degree \(s_D!\). This proves the claim. The nearby solutions are distinct for general perturbations. Counting all refinements gives (4).

Integrate the resulting fiber Euler numbers over \(\mathcal B\). Expand \(\mu_k\) from (4) by alternating summation. The term at level \(j\) now has sign \((-1)^{m-j}\). Interpret each summand as choosing a refining partition \(\Pi\) into \(j\) subblocks and a permutation of those subblocks preserving their assigned values. At any given tuple, \(\prod_D s_D!\) is exactly the number of such permutations. Conversely, fixing \(\Pi,\sigma\) allows all assignments constant on the cycles, with equality on different cycles also allowed. Their moment test is precisely the level in \(E(d(\Pi,\sigma))\). The exact coarser equality partition \(P\) is recovered automatically from the assignment. This proves (3) without having to subtract diagonals a second time.

## Direct degree formulas and independent checks

**Single rows.** On every proper face of the radius-\(k\) cross-polytope, the character is a complete symmetric polynomial \(h_k\) in the corresponding signed coordinates. This follows directly from the symmetric generating function, as trace corrections have smaller total exponent norm. Such a face has no common logarithmic derivative zero on its torus. Summing ordinary derivatives gives \((r+k-1)h_{k-1}\) in \(r\) variables. If all derivatives vanish, use
\(\partial_i h_k=h_{k-1}+x_i\partial_i h_{k-1}\)
and divide by \(x_i\) to repeat. This is impossible at degree one. Thus the [normalized volume argument](GENERAL_CAYLEY_DEGREE.md) gives a finite map and
\[
                              N=(2k)^n .
\]
This proof is independent of the level formula.

**Columns of length two and the hook \((2,1)\).** Write \(c_0=1\) in B and \(0\) in C or D. For the column the answer is
\[
 N=4^n-n2^n-
 \begin{cases}
 2n\binom{n-1}{(n-1)/2},&c_0=0,\ n\ {\rm odd},\\
 0,&\text{otherwise}.
 \end{cases}
\]
This agrees with the earlier [adjoint degree calculations](BD_ADJOINT_BRANCH_DEGREE.md) in the orthogonal cases. For \((2,1)\),
\[
 \boxed{N=6^n-[u]\,(2u+2u^{-1}+2)^n
               -2[u v^{-c_0}]\,(2u+2u^{-1}+v^2+v^{-2})^n .}
\]
Here brackets select the indicated Laurent coefficient, with both variables specified in the last expression.

For an independent proof set \(R=\sum_i x_i+c_0\). The gradient has \(F_i=y_i Q(x_i)\), with \(Q(X)=R-X\) for the column and \(R^2-X^2\) for \((2,1)\). First let \(R\) vary independently and impose the equations
\[
                 (x_i^2-4)Q(x_i)^2=F_i^2
\]
over general \(F_i\). These give a free algebra over the \(R\)-line by monicity. The norm polynomial of \(\sum_i x_i+c_0-R\) has degree precisely the desired length. Indeed the quotient by this element recovers exactly the inverse scheme, since \(F_i\ne0\) recovers \(y_i\), hence \(t_i\). The cokernel length is the degree of the determinant by Smith form over a polynomial ring in one variable.

Compute the norm growth by taking all choices of roots at infinity. For either \(Q\) there are two finite choices tending to \(\pm2\), differing from their limits by \(O(R^{-2\deg_X Q})\). For the column there are two further roots \(R+O(R^{-1})\), with first corrections \(\pm F_i/R\). For the hook there are two near each of \(\pm R\), with first corrections \(\pm F_i/(2R^2)\). These assertions follow by substitution and simplicity of the indicated leading equations. The norm factor for a tuple has a simple pole unless the large-root signs sum to one. In that case the pole is lost. If also the finite limits sum to \(-c_0\), the factor vanishes to order one for the column and two for the hook. The nonzero leading coefficient follows from generic independent targets, with at least one large root. Counting these alternatives gives the formulas. They explicitly include losses invisible to the leading normalized volume alone.

### Column of length three

The reduction gives a purely binomial formula also for this column. Start with
\[
                      2^n(3^n-n2^n+\tbinom n2),
\]
the signed polytope volume (split into orthants and truncate the simplex by unit coordinate bounds). For each \(A+B+m=n\) put \(s=2(A-B)\),
\[
 p=s+c_0,\quad
 q=\tfrac12(s^2-4(A+B))+c_0s+n-1-[\text{type C}].
\]
Subtract \(\binom{n}{A,B,m}2^m\) times the following number, with Iverson brackets denoting indicators.
\[
 \begin{cases}
 0,&m=0,\\
 [q=0],&m=1,\\
 [p=0,\ q\ne0],&m=2,\\
 m[(m-1)p^2=2(m-2)q],&m\ge3 .
 \end{cases}
\]

Indeed after pinning, the character is \(e_3+p e_2+q e_1\) up to a constant in the free \(x\)'s. Thus \(L_1=1-[q=0]\) and \(L_2=[p=0,\ q\ne0]\) by a linear or hyperbola calculation. For \(m\ge3\), the one-variable test has Euler number three. Among two-block tests, if both sizes are at least two, the binary cubic top part has three distinct projective roots. One check uses the elementary derivative recurrence with repeated arguments. On the two-dimensional torus all partials cannot vanish simultaneously, since vanishing of each repeated-block derivative is vanishing of every corresponding individual derivative. On an axis the top value is nonzero if the surviving multiplicity is at least three, and the transverse derivative is nonzero if it is two. Hence a general affine level is a smooth projective cubic minus three points, of Euler number \(-3\). This cancels the one-variable permutation term. For a singleton split, the equation is linear in that entry with coefficient
\(\binom{m-1}2 z^2+(m-1)p z+q\)
in the other value \(z\). For a general level the Euler number is one minus the number of distinct roots of this quadratic by projection. Finally inserting \(\mathcal B=\mathbb C^3\) in the general moment calculation gives
\(C_{m,3}=1-(-1)^{m-1}-(-1)^{m-2}(2^m-2)\).
Consequently
\[
 L_m=1+(-1)^{m-2}
   \big(2m-2^m+m[(m-1)p^2=2(m-2)q]\big),\qquad m\ge3 .
\]
Inserting these values into (2) and applying the binomial theorem gives exactly the stated volume minus losses.

### Independent calculations and scope

Run [the exact checker](tools/check_signed_degree_lifts.py) from this directory with assertions enabled.

~~~sh
sage -python tools/check_signed_degree_lifts.py
~~~

* The checker implements (2)–(3) through size three. It computes affine cubic Euler numbers by a separate finite projection with constant top coefficient. At a zero of the projected discriminant count one missing point and count another if the derivative has a double root there. This calculation is over the rational function field in the general level. Rows and two-box columns and the three-box interior hook agree with the independent formulas above. The column-three specialization also agrees.
* For the odd spin correction the checker differentiates full type D Weyl alternant quotients at distinct rational coordinates, then interpolates the first derivatives along perturbations of the balanced line. This avoids both hook factorization and power-sum gradient formulas. At \((n,a,b)=(7,2,1),(15,2,3),(15,4,1)\) the tested leading radial coefficients were \(35424,-35421120,53131680\), with the predicted order and factor \(k/2\). It also checks the second-layer simplification symbolically and tests the two binary parity calculations.
* The checker returned the following **vector** degrees. At \(n=7\) the column-three entry uses only the degree theorem, outside the sufficient rank bound of the row and column monodromy argument for this shape.

| Type | Rank | Row two | Column two | Row three | \((2,1)\) | Column three |
|---|---:|---:|---:|---:|---:|---:|
| B | 7 | 16384 | 15488 | 279936 | 234240 | 164576 |
| C | 7 | 16384 | 15208 | 279936 | 187760 | 167936 |
| D | 7 | 16384 | 15208 | 279936 | 187760 | 167936 |
| B | 9 | 262144 | 257536 | 10077696 | 8589312 | 7736832 |
| C | 9 | 262144 | 256276 | 10077696 | 7248168 | 7736832 |
| D | 9 | 262144 | 256276 | 10077696 | 7248168 | 7613856 |

For example the degree on Spin for \(D_7,(2,1)\) is \(375520\), with the extra total spin shift. The general Euler formula applies far beyond hooks. The classification of totals here uses the actual hook layers. In particular it gives no permission to use the same binary criterion for arbitrary shapes.
