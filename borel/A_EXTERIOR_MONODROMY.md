# Exterior powers of the defining representation

Work on the ordered complex Cartan of \(SL_n\). Let \(1\le k<n\), \(d=(n,k)\), and take the irreducible representation \(\Lambda^k\mathbb C^n\) of highest weight \(\omega_k\). Write \(E(r,s)\) for the Eulerian number counting permutations of \(r\) letters with \(s\) descents. Merging complementary exterior powers by duality, one can assume \(k\le n/2\). The map for the dual is the negative of the original after inverting the torus.

**Degree in every rank.** The torus map is everywhere finite flat. Its effective degree and simply connected degree are respectively
\[
 m=(n/d)E(n-1,k-1),\qquad dm=nE(n-1,k-1).
\]

**Stable monodromy theorem.** Suppose \(2\le k\le n/2\) and \(n\ge4k\). Then the effective geometric inverse group is \(S_m\) and the group on the \(dm\) individual points is
\[
 \ker\big((\mathbb Z/d)^m\xrightarrow{\sum}\mathbb Z/d\big)\rtimes S_m .
\]
These groups hold over the ordered Cartan, the simultaneous Weyl quotient and the full Lie algebra. The effective affine branch hypersurface on the ordered Cartan is irreducible of ordinary degree \((n-1)m\). Its general meridian is one transposition. The proof of symmetric monodromy also works for \(k=2,n=7\). These are sufficient ranges. We address extensions separately below.

The argument is a project deduction from the [trace construction](https://arxiv.org/abs/math/0109066), [weight formula](https://arxiv.org/abs/1701.01538), elementary polynomial interpolation and standard toric theory. The Eulerian volume in the root lattice is classical, reviewed in [Lam–Postnikov, §2](https://arxiv.org/abs/math/0501246). No publication priority is asserted.

## Degree and a useful wall test

Use coordinates \(t_i\ne0,\ \prod t_i=1\). The character is \(e_k(t)\), an elementary symmetric function. Write \(F_i=t_i e_{k-1}(t_{\hat i})\) and let \(\Pi\) subtract the coordinate average. In the sum-zero hyperplane the trace-normalized Springer–Cayley map is \(\Pi F/\binom{n-2}{k-1}\), since on traceless directions the matrix of second moments has eigenvalue \(\binom{n-1}{k-1}-\binom{n-2}{k-2}\). Use \(\Pi F\) throughout. The weights, the \(k\)-subset indicators projected along the diagonal, have differences generating the root lattice. Their common central character has order \(n/d\). Thus their lattice \(M\) contains the root lattice with index \(n/d\), and the corresponding effective torus has kernel \(\mu_d\) on the simply connected torus. Every translation preserving the map fixes all its monomials by linear independence, so the full translation kernel is accounted for.

The Newton polytope \(\Delta\) in \(M\) is the projected hypersimplex, with zero interior. On its normal projective toric variety the sections \([1:\Pi F]\) of the ample polytope bundle have no common zero. At an orbit of a proper face a vanishing leading vector would force the face character itself to vanish by pairing with a supporting normal of positive height. The remaining equations require all its tangent derivatives to vanish there. The same assertion can be checked after lifting the orbit to torus coordinates and removing a monomial unit. The face fixes some coordinates at zero or one in the hypersimplex, so the character becomes \(e_j\) on \(r\) free torus variables or a single monomial. But vanishing of all \(e_{j-1}(t_{\hat i})\) gives \(e_{j-1}=0\) by summation and then vanishing of all \(e_{j-2}(t_{\hat i})\) by subtraction and division by \(t_i\). Descending yields a contradiction. Tangent derivatives in the ratio torus suffice here, since the missing common scale derivative vanishes by homogeneity at a zero.

The resulting projective map is finite by ampleness. Its affine chart pulls back exactly to the torus and gives flatness there by smoothness and equality of dimensions. The degree is the normalized volume in \(M\), giving the formula. This argument proves finiteness only for torus and quotient. Equivariance transports the generic degree to the group.

For \(2\le k\le n/2\), no critical divisor maps into a target root wall. Indeed
\[
 F_i-F_j=(t_i-t_j)e_{k-1}(t_{\widehat{i,j}}).
\]
The latter elementary factor has smooth zero set by the same derivative argument, including the empty case. The remaining \(n-2\) coordinates are free on the source with \(t_i\) as extra variable. Thus the two factors are reduced and share no component. Finiteness and generic separability on the reduced pullback give the claim. In particular the \(t_i\) are distinct at a generic critical point of any divisor.

## Encoding the critical normal

Put
\[
 P_j(z)=\sum_{s=1}^j(-1)^{s-1}e_{j-s}z^s,\qquad P=P_k,\qquad T(z)=zP'(z).
\]
Then \(F_i=P(t_i)\). For a nonzero logarithmic vector \(v=(v_i)\), \(\sum v_i=0\), write \(\ell(U)=\sum v_i U(t_i)\). Thus \(\delta e_j=\ell(P_j)\). The projectivized kernel equation \(d(\Pi F)v=0\) is exactly
\[
 v_i T(t_i)=A(t_i),\quad
 A(z)=K+\sum_{r=1}^{k-1}(-1)^r \ell(P_{k-r})z^r ,
 \tag{1}
\]
where \(K\) is the common value of \(\delta F_i\). The logarithmic Hessian is symmetric, hence the kernel line also gives the target normal wherever the critical image has full divisorial rank. Summing \(\delta F_i\) gives
\[
 nK=k\,\ell(P)=k\sum_i v_i(\Pi F)_i.                 \tag{2}
\]

Consider the incidence of \((t,[v])\) satisfying (1) on the distinct-coordinate open. Here \(A\ne0\). Otherwise \(v\) is supported on at most \(k\) roots of \(T\), and its moments through degree \(k-1\) vanish, contradicting Vandermonde independence. Take as parameters the \(k-1\) coefficients \(e_1,\ldots,e_{k-1}\) and \([A]\in\mathbb P^{k-1}\). A local choice of scale determines the entire functional \(\ell\) on degrees below \(k\), since \(1,P_1,\ldots,P_{k-1}\) form a triangular basis.

### The linear interpolation count, including cancellations

Assume for now \(n\ge3k\). Fix the parameters. Let \(B\) be the monic gcd of \(A,T\), of degree \(l\). Put \(D=T/B\), of degree \(b=k-l\), and \(R=A/T\) in lowest terms. Let \(H\) be the set of indices with \(T(t_i)=0\), of size \(h\le l\). Their distinct coordinates are fixed among the common roots, up to finite choices. Fix temporarily also their \(h\) vector entries. Elsewhere \(v_i=R(t_i)\). The monic polynomial
\[
 f(z)=\prod_{i\notin H}(z-t_i)
\]
has its first \(k-1\) coefficients below the leading term and its nonzero constant fixed by the parameters and product constraint. There are \(n-h-k\) free coefficients.

Impose the \(k\) moment equations on \(\ell\). For \(U\) of degree below \(k\), the polynomial part of \(UR\) has degree at most \(k-2\), so its sum on the remaining coordinates is already fixed. The possible proper fractions span **all** fractions with denominator \(D\) and numerator degree below \(b\), by coprimality of the reduced numerator and \(D\). It follows that the equations, if consistent, prescribe
\[
 \sum_{i\notin H}(t_i-\alpha)^{-j},\quad 1\le j\le m_\alpha
\]
at each pole \(\alpha\) of multiplicity \(m_\alpha\). Since \(f(\alpha)\ne0\), these are exactly prescriptions for the first \(m_\alpha\) Taylor coefficients of \(f(z)/f(\alpha)\) there. This follows triangularly from the expansion of \(f'/f\), and holds scheme-theoretically in characteristic zero. They are \(b\) independent affine linear constraints. Indeed Hermite interpolation on the free terms of degrees \(1,\ldots,n-h-k\) allows even the values at all nonzero poles as extra data. The number of extra values is at most \(k-1\), since \(T\) vanishes at zero. We have \(n-h-k\ge b+k\). This leaves the dimension bound
\[
 n-h-k-b+h=n-2k+l
\]
for the fiber over the original parameters, restoring the \(h\) vector entries. Passing between squarefree monic coefficients and ordered roots is finite étale here.

The parameter stratum of gcd degree \(l\) has dimension at most \(2k-2-l\). Indeed \(T\) has one forced root at zero and otherwise free roots, up to order. Choose \(l\) roots with multiplicity for \(B\), and require \(B\mid A\). If \(T\) has repeated roots the bound drops by one. For \(l>0\) and simple \(T\), one more compatibility relation is decisive. Apply \(\ell\) to \(D\), of degree less than \(k\). We must have
\[
 \ell(D)=\sum_{i=1}^n(A/B)(t_i)
       +\sum_{i\in H}\big[v_iD(t_i)-(A/B)(t_i)\big].             \tag{3}
\]
The first sum on the right is a fixed polynomial in the top coefficients. When \(h>0\), \(D(t_i)\ne0\) on \(H\) so (3) cuts down the free entries. When \(h=0\), (3) is a proper restriction on **every** such parameter family. To see this, order the other roots of \(T\) and write \(A=B A_0\). The compatibility is polynomial in those roots and coefficients, even as all roots coalesce at zero. At \(P=(-1)^{k-1}z^k,\ B=z^l,\ A_0=1\), its right side is \(n\) and the left side is \(k\), since \(\ell(z^{k-l})=(-1)^{k-1}\) by (1). Thus the identity cannot hold identically for any chosen subset. Using this specialization only to test a polynomial avoids assuming the original open conditions there.

Every cancellation stratum therefore has dimension at most \(n-3\). With \(l=0\) there are precisely \(k\) independent interpolation constraints and no other moment conditions. The incidence is a smooth open of an affine bundle, followed by the étale ordering cover. Its dimension is \(n-2\), and every component dominates the full parameter space. Over generic parameters each \(t_i\) is transcendental over them. Indeed the value of \(f\) at any further fixed point away from the poles and zero is still free by the same interpolation count with one extra condition. No ordered root can be fixed even after algebraic extension.

Consequently the critical determinant vanishes simply at the generic point of every component. To justify this step, there is a critical divisor, since a finite étale cover of affine space by this nontrivial torus is impossible. The nonzero determinant defines a hypersurface. Every component has dimension \(n-2\), avoids the excluded wall pullbacks generically, and has nonempty projectivized kernel there. The incidence dimension bound forces corank one generically. Inverting a complementary minor, the projective kernel equations solve for the vector uniquely and the one remaining equation is the determinant up to a unit. The incidence description used only invertible substitutions here, so smoothness gives multiplicity one. Tame divisorial ramification in characteristic zero now gives index two, equivalently an ordinary fold at a general point of each component.

### One effective fold over a general branch point

Assume \(n\ge4k\). Two critical inverses \(t,t'\) over a general point of the same branch have a common normal line by separability and symmetry. Choose the **same** vector \(v\) for both. Their constants \(K\) agree by (2), and are generically nonzero by parameter dominance. Normalize to \(K=1\). Use tildes for the data of the second inverse. The pairs \((t_i,t'_i)\) satisfy
\[
 \widetilde P(y)=P(x)+\delta,\qquad
 \widetilde R(y)=R(x),                                      \tag{4}
\]
with a common offset \(\delta\). If the locus off poles were finite, both tuples would be algebraic over the two parameter sets and \(\delta\), of joint dimension at most \(4k-3\). But their locus has dimension at least \(n-2>4k-3\). Thus the two parametrized plane curves agree up to the indicated translation.

For generic parameters \(x\mapsto(P(x),R(x))\) is birational to its image. Indeed \(P\) has simple roots and \(R\) has a pole over \(P=0\) only at zero. A map of degree greater than one to the normalized image would have only that one inverse over the corresponding point. Total ramification there contradicts the simple zero of \(P\). Equivalently the pullback multiplicities in a composition of maps of smooth projective curves multiply. Moreover zero is the unique finite pole of \(R\) where the map \(P\) is unramified. The same facts hold for the tilde curve. The parameter change is a Möbius transformation fixing infinity by the pole of \(P\), and fixing zero by this distinguishing property. Thus \(y=\zeta x\) and \(\zeta^k=1\) by leading coefficients. Also \(\delta=0\).

There cannot be isolated mismatches among the coordinate pairs. The map \((P,R)\) is generically injective, with its exceptional finite set defined over its own parameters up to algebraic extension. Each \(t_i\) is transcendental over those parameters. Consequently \(t'_i=\zeta t_i\) for every \(i\), and the product condition forces \(\zeta^n=1\). These two inverses represent exactly the same effective point.

For \(k=2,\ n=7\), the dimension inequality alone falls short. Clear the two equations in (4). They have degrees at most two and three. The seven distinct coordinate pairs force a common curve by Bézout. There is no vertical or horizontal component in the first equation, so the common curve meets the open off poles. The rest of the proof applies unchanged.

## Irreducibility in the stated ranges

The interpolation incidence over the generic parameters is geometrically irreducible even after ordering the roots. Indeed the generic polynomial in that affine family has geometric permutation group \(S_n\). Here is a proof.

Work over the algebraic closure of the parameter field. Fix any squarefree member \(f_0\) of the open family. Its constant term is nonzero, and it avoids every pole of \(R\). Set \(M_0=T^2\). Both \(M_0\) and \(z M_0\) are admissible variations: they preserve the required jets at all simple poles including zero and have degree at most \(n-k\), since \(n\ge3k+1\). Consider the pencil with two affine parameters
\[
 f_0(z)+M_0(z)(u+vz).
\]
Its ordered pair cover is irreducible because two distinct roots away from the poles solve uniquely for \(u,v\). A double root at \(a\) corresponds to tangency of the line \(u+vz\) to \(g=-f_0/M_0\). Since \(g''\) is not identically zero, a general such contact has order two. Its parameter curve has derivative \(g''(a)(-a,1)\), so the tangent recovers \(a\) uniquely over a general contact parameter. Hence a meridian gives a transposition. Double transitivity and one transposition yield symmetry. These permutations also occur in the full affine family. Equivalently one may apply this argument to general complex fixed parameter values, where continuation inside a slice is continuation in the family.

The ordering torsor is therefore irreducible over the generic parameters. Every divisorial kernel component dominates those parameters, so the simply connected critical divisor is irreducible, and the same holds after dividing by the center and taking the branch image.

## Group conclusions

The effective map is finite with irreducible source. Every branch meridian acts by a single transposition. Such meridians normally generate on an affine space complement by contracting loops and making filling disks transverse to the divisors away from smaller strata. The group generated by these conjugate swaps is transitive, hence symmetric.

For a connected isogeny of the effective torus with kernel \(C\), the norm of any effective character is a unit on affine space by finiteness, hence constant. The product of the lifted origins therefore remains fixed under continuation. The ordered lifted group embeds in the sum-zero subgroup of the wreath product. Equality follows by the finite case of the [spanning-tree argument](POSITIVE_CHARACTER_LIFT_THEOREM.md), which here needs no symmetry of the character. Each meridian exchanges two blocks with opposite phases, leaving all other lifts fixed by étaleness of the isogeny. Adjusting origins on a spanning tree gives pure permutations. Removing the permutation part of each conjugate meridian leaves a pair difference. Their coefficients generate the whole kernel by transitivity upstairs, and permutation generates every pair difference.

For the actual simply connected group the product of all effective points is Weyl-fixed. The root lattice embeds in the effective lattice, and each simple root is a difference of a weight in this lattice and its reflection (already a neighboring root works up to sign). Thus the product annihilates every root, and any lift lies in the scalar center of \(SL_n\). Weyl identification preserves that product and acts trivially on the deck group. This gives the same upper bound over the quotient, hence equality. The group inverse problem over the regular semisimple Lie locus is obtained by pulling back the quotient family, since equivariance forces inverses into the centralizer torus. The generic conjugacy orbit is geometrically integral, preserving the group.

Finally the torus Jacobian determinant extends as a section of \((n-1)L_\Delta\). No boundary divisor occurs: each facet spans the full vector space and its positive real identity gives a nonsingular sum of rank-one matrices. The critical divisor maps generically one-to-one onto the reduced branch on the effective torus by the fold comparison. Projection formula gives degree \((n-1)m\).

## Beyond the interpolation range

The [full exterior theorem](A_EXTERIOR_GLOBAL.md) resolves the remaining ranks by using a pair of adjacent facets. The [angular proof](EXTERIOR_ANGULAR_PROOF.md) gives another derivation of the generic critical multiplicities.
