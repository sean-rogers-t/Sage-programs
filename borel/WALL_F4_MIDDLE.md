# Both middle nodes of F4, with no finite qualification

**Theorem.** For the complex simply connected group of type F4 and
\(\lambda=d\omega_2+e\omega_3,\ d,e\ge1\) (Bourbaki), the geometric
monodromy on the actual inverse points of the Springer–Cayley map
is the full symmetric group. This holds on the ordered Cartan, the
simultaneous Weyl quotient and the Lie algebra. With the
[ray theorem](WALL_FOLD_F4_INNER_SYMMETRIC.md) this covers the
entire closed middle face away from zero.

This is a project deduction from the [published construction](https://arxiv.org/abs/math/0109066),
[torus formula](https://arxiv.org/abs/1701.01538), classical Weyl
theory and the previous project arguments indicated below. In
particular we use the classification of finite doubly transitive
groups as in the [configuration proof](REGULAR_ALTERNATING_THEOREM.md).
Here we reduce the infinitely many wall determinants to **24**
finite possibilities and exclude the necessary factors in those
cases by divisibility in two proper faces. This gives no joint
independence assertion.

## 1. How much of the determinant is needed?

Write \(D\) for log differentiation, \(\Phi=\chi_\lambda,\ J=\det D^2\Phi\).
The torus map is \(D\Phi\) up to an invertible target normalization.
Use the four lowering letters belonging to
\[
      \alpha_2,\quad\alpha_1+\alpha_2,\quad
      \alpha_3,\quad\alpha_3+\alpha_4.
\]
These are a lattice basis. Their coefficients in \(\lambda\)
are \(3d+2e\) twice and \(4d+3e\) twice. Reflection at each end
permutes the two corresponding letters. Thus
\(f=t^{-\lambda}\Phi\) is polynomial in the letters and begins with
one plus their sum, by the simple-root deficits and the permutations.

Apply Section 1 of the [paired-letter proof](WALL_TERMINAL.md).
The lowest determinant sum omitting one letter at a time is
irreducible after inversion. Its unique simple component \(K\)
is Weyl stable. Indeed at an active edge the next reciprocal sum
in the three remaining letters is still irreducible over the edge
field and fixed up to units by the edge reflection. Only its
coefficients change at the double bond, as computed below.
Consequently the rest \(A\), normalized to have constant one,
has centered hull the orbit hull with labels \((0,i,j,0)\).
Here \(i,j\) are its two edge degrees. It is rational, since the
distinguished initial specifies \(K\) uniquely over the rationals.
After centering it is invariant by evaluation at the identity.

It suffices to prove
\[
            3i+2j\le 3d+2e\quad\text{or}\quad
            4i+3j\le 4d+3e .                                      \tag{1}
\]
Indeed use the orbital graph, internal inertia at the vertex fold,
and [adjunction](WALL_ADJUNCTION.md) exactly as in Sections 1–2
of the [effective argument](WALL_EFFECTIVE.md). The graph joins
two points if their transposition preserves every orbital. Its
components are Weyl stable as a partition. At a vertex collision
the two local branches in one such edge meet on \(K\), since
\(A\) is a unit there. A disconnected graph would make its
index two internal to the intermediate field. At either end
coweight the determinant reaches four times the weight height.
The facet consists of the orbit under the connected remaining
diagram and contains four linearly independent weights, so its
Cauchy–Binet leading sum is nonzero. The opposite end direction
has the same height. Thus (1) makes the width of \(K\) at least
three times the weight width in one direction, contradicting
strict adjunction. Connectivity gives double transitivity.

We spell out the range checks for this use of the previous proofs.
There is no isogeny or pairing in F4. All four letters are positive
roots, the coefficients above are positive, and the edge strings
are geometric. Hence the boundary residue comparison of Section 1
there applies, including squarefreeness on proper faces. Write
\(H=14d+10e,\ g=\gcd(3d+2e,4d+3e)\). The opposite chart has the
negative right side in the vertex equation. Thus there are \(2g\)
independent local symmetric actions of size \(H/g\ge24\) on the
selected subsets, since \(\lambda/g\) has integral positive
active labels. Ordinary height is \(3H/2\), so the volume upper
bound on the inverse degree satisfies
\[
       24(3H/4)^4 < 7\cdot 2^{2(H-g)-5}.
\]
Check at 24 and use \(g\le H/24\) and log differentiation.
The configuration argument therefore gives alternating containment.
Apply [oddness](WALL_FOLD_F4_PARITY.md) and the standard passage
from the ordered base. This argument does not require isolation
of the vertex exchange from other ramification.

## 2. A triangular face and a linear bound independent of the labels

Take either middle node. Write \(l\) for its ordinary label,
\(n=l+1,\ m=1\) for the long node or \(m=2\) for the short.
Use \(x,p\) for its letters (simple first), with height \(b\),
and \(y,z\) for the other two, with height \(a\). Then
\(2ma=3b-l\). Write \(N\) for one plus the opposite label.
Write \(H_k^{\rm sym}\) for the complete symmetric polynomial
of degree \(k\). Set \(h_k=H_k^{\rm sym}(1,x,p)\),
\(S_k=H_k^{\rm sym}(1,x,0)=1+\cdots+x^k\), and \(L=h_m\). On \(y=z=0\), the
normalized character is \(h_l\) by the A2 face. The first
coefficients of both \(y,z\) are \(h_l L\). Indeed opposite
shifted cost is \(N\ge2\), and the positive roots of cost one
contributing to the chosen letter give the monomials of \(h_m\)
by the F4 root strings.

The face of \(A\) divides
\[
        h_l L G,\qquad G=h_l^3\det D^2_{x,p}\log h_l/(xp).
                                                                    \tag{2}
\]
Extract the coefficient of \(y\) with \(z\) absent. The three
weights in the triangular face give the bordered moment determinant
in \(G\), and the fourth gives the stated first coefficient.
The omitted height is nonzero. Removing monomials is harmless
since \(A(0)=1\) in this chart. Put
\(S=S_l,\ W=S D_x^2 S-(D_x S)^2\). At \(p=0\),
\(G=W S_{l-1}/x\). Also the edge of \(A\) divides
\(W(S S_m)^2/x\) by omitting \(p\) instead, as in the edge
formula of the paired-letter proof.

### Curvature

No nonzero zero of \(W\) can belong to this edge of \(A\).
Such zeros are simple, off the unit circle. At any one put
\(v=S/n,\ Y=v+1/v\), so
\[
   v^2=x^{n-1},\qquad x=(1-nv)/(v^2-nv),\qquad |v|\ne1.
\]
The first-order pole test of Section 2 of the paired-letter
proof applies since the other factors are units. It requires
\[
 0=(nv-1)/(v+1)-b+b(1/(v+1)-1)+2a D_x\log S_m .
\]
For \(m=1\) this is already excluded by Section 3 of the
effective argument with \(k=2\). For \(m=2\), substitution
and clearing the nonzero factors gives
\[
 (2n-4b)Y^2+(9bn-6b-5n^2+n-2)Y
             +(-3n^2+12n+1)b+3n^3-n^2+3n-1=0 .
\]
Both roots are real. Its discriminant has positive coefficients
in \(n-2,\ b-3n-1\), both nonnegative. Thus every conjugate
of \(v\) is real, since it is off the unit circle. Every conjugate
of \(x\) is negative by positivity of \(W\), and \(n\) is odd.
Up to inversion write \(x=-\exp(2u),\ u>0\). The equation
\(\cosh(nu)=n\cosh u\) has just one positive solution by strict
increase of the ratio. Thus \(x+1/x\) is rational, hence integral
since \(W/x\) is monic with constant one. As in the effective
argument this forces \(n=3,5\), with \(Y=4,7\), respectively.
The displayed quadratic becomes \(30b,63b\), impossible.

### The only possible large contribution

Consequently \(G\) contributes at most \(m\) edge degrees in
(2). Its remaining possible zeros are simple zeros of
\(S_{l-1}\) shared with \(S_m\), since consecutive strings
are coprime. Formally intersect the face divisor with the factors
on the right of (2) successively using gcd. Their edge evaluations
cannot vanish identically since the products have constant one.
The chosen divisor from \(G\) must also divide the second edge
bound after evaluation. \(L\) itself contributes at most \(m\).

The polynomial \(h_l\) is irreducible over \(\mathbb C\).
For a quick proof take ordered triples of distinct roots of
\(T^{l+2}-uT-v\). Over the simple-root open this incidence is
irreducible. Indeed for fixed nonzero \(u\) the simple critical
values are distinct, so finite branch loops give transpositions
generating a transitive group, hence the symmetric group. For a
triple of distinct letters the condition on them is precisely
vanishing of their second divided difference of \(T^{l+2}\),
namely the complete symmetric polynomial. The parameters are
then uniquely determined. One can include multiple-root parameters
without introducing another component, since the ordered-root
incidence is finite over the parameter plane and their locus
has dimension at most one. No diagonal is a factor, and the
polynomial has multiplicity one by its simple edge zeros.
Dehomogenization gives the assertion.

We next exclude this whole contribution whenever
\[
                 m=1,\ n\ge3\qquad\text{or}\qquad m=2,\ n\ge8 .
                                                                    \tag{3}
\]

## 3. An obstruction at a general point of the triangle curve

Assume (3). Take \(\zeta=\exp(2\pi i/n)\). At \(x=\zeta,p=0\)
the factors \(L,G\) are units and \(h_l\) has a simple zero.
If \(h_l\) divides the face of \(A\), its multiplicity is one.
Thus \(A=0\) continues as an analytic root in \(x\), including
for general nearby \(p\). We will need this **moving** root.
At the edge alone a leading numerator in the test can vanish.

Use \(w=f,\ x=\zeta\exp X(w,p,y,z),\ X_0=X(0,p,y,z)\).
Put \(x_0=\zeta\exp X_0(p,0,0)\), and in this section evaluate
the triangular polynomials at \(x_0,p\) unless indicated.
Write \(H_s=\sum_{i=0}^s y^i z^{s-i}\). Through degree \(N+1\)
in the last two letters,
\[
 X_0=X_0(p,0,0)+C H_N-C' yz H_{N-1},\qquad
 C=\frac{h_{l+mN}}{D_x h_l},\qquad
 C'=\frac{h_{l+m(N+1)}}{D_x h_l}.                               \tag{4}
\]
Here is the character calculation. After cancellation of the
denominators of the retained A2 and opposite inactive A1, the
numerator to this order is
\(h_l-h_{l+mN}H_N+h_{l+m(N+1)}yz H_{N-1}\).
The first opposite reflection has cost \(N\) or \(N+1\) according
as its inactive neighbor has not or has already acted. The retained
A2 label increases by \(m\) times this cost. Summation over the
retained groups gives the complete functions and the two A1
strings, the second with its extra \(yz\). To see exhaustion,
a preceding use of the active middle neighbor costs at least
two more by the shifted labels. A repeated opposite reflection
within this budget can only return through the inactive neighbor,
the braid already counted by pairing the A1 strings. Indeed a
return through the active neighbor adds at least its shifted
label since the product of the two bond multiplicities is two.
Inactive reflections commuting with the opposite one are absorbed
in the retained sum. This is the shifted-label calculation of
Section 4 of the paired-letter proof with the bond multiplier.
The remaining inverse denominator is a unit here. Implicit
substitution gives (4) because \(2N>N+1\).

In particular \(C\) is nonzero for general nearby \(p\).
If \(h_{l+mN}\) vanishes at the chosen edge point then \(n\)
divides \(l+mN+1\). The two implicit roots of the complete
functions have different slopes there, respectively
\((\zeta-1)/(l+mN+1)\) and \((\zeta-1)/n\), by the coefficient
\(S_{s-1}\) of \(p\) in \(h_s\). Also the log second derivative
of \(X_0(p,0,0)\) in \(p\) is nonzero near but off zero, by
that same first-order displacement.

Let \(B=D_x f\) evaluated at the implicit point and \(B_0=B|_{w=0}\).
Write
\[
 \log B_0=\mathrm{const}(p)+L(y+z)+g_2(y^2+z^2)+g_{11} yz+\cdots .
\]
For \(N\ge3\) its pure quadratic coefficient comes only from
the inverse denominator, since the displacement and the other
numerator terms begin at \(N\). In particular at \(p=0\),
\[
 (L,g_2)=
 \begin{cases}
 (1+\zeta,(1+\zeta)^2/2), &m=1,\\
 (1+\zeta+\zeta^2,(1+\zeta^2+\zeta^4)/2), &m=2.
 \end{cases}
\]
The long-first case includes the positive root contributing
\(xy^2\) when \(p=z=0\).

### Necessary pole identities

For fixed general \(p\), the analytic continuation requires \(N\)
odd, and then
\[
 \frac{C'}{CL}=
  \frac{4g_2}{L^2}\frac{(N+1)^2-3}{N-1}+\frac{2(N+2)}a.         \tag{5}
\]
This is the final pair comparison of Section 8 of the paired-letter
proof. We justify its use here, where one angular direction is
already moving on the triangle.

In the log frame with first direction \(x\) and remaining
directions tangent to \(w=\mathrm{const}\), denote angular
derivatives by primes. The Hessian of \(\Phi\), divided by
\(t^\lambda\), has first entry \(h\), mixed column
\(B g-(B-bw)v\) and angular block
\(-B X''+w vv^t\), where \(v=(b,a,a)+bX'\) and \(g=(\log B)'\).
Add \(\eta w v_i\) times the first vector to each angular vector
using the analytic solution of
\(1-2(B-bw)\eta+h\eta^2 w=0\). The new mixed column is
\(M=B g-(B-bw-h\eta w)v\), and the angular block is
\[
                  -B X''+\eta B w(vg^t+gv^t).
\]
On the mixed hyperplane \(M^\perp\), replace \(v\) in contractions
by \(Bg/(B-bw-h\eta w)\). By
\(X=X_0+w/B_0+O(w^2)\), the restricted block becomes
\[
              -B X_0''+w(\log B_0)''+O(w^2)
\]
up to a smooth unit \(1+O(w)\) on the second term. For entries
tested only against \(y,z\) directions the error has at least
one additional last-letter power. Indeed each last derivative
has this property, including in the expansion of \(g\).

Scale both last letters by \(\epsilon\), retaining \(y,z\) for
their directions. Test against the vector in \(M^\perp\) using
just those two coordinates. Up to a common factor its components
are \(a-\epsilon L z,-a+\epsilon L y\) through first order
when \(w=O(\epsilon^{N-1})\). A common correction of order \(w\)
to the two heights can be absorbed in that factor. The other
three directions, normal, one last letter, and \(p\), give a
unit pivot at the origin of the last letters and \(w\). Indeed
the mixed last height is nonzero and the \(p\) log curvature of
\(X_0\) is nonzero. Couplings from the test vector into that pivot
are \(O(\epsilon^N+w\epsilon)\). For the angular couplings use
(4), and in the shear term the contraction of \(v\) is proportional
to that of \(g\), hence \(O(\epsilon)\). Thus the eliminated
correction is of squared order.

The analytic root \(w\) starts at order at least \(N-1\).
Otherwise its first nonzero homogeneous term times the nonzero
linear \(L(y+z)\) would survive alone by these estimates.
Through order \(N\), and also \(N+1\) when \(N\ge3\), the
resulting equation therefore computes the analytic quotient
\(w/B\) by dividing the perpendicular contraction of \(X_0''\)
by that of \((\log B_0)''\) to the required orders. Its leading
term, suppressing the power of \(\epsilon\), is
\[
              R_0=\frac{C(D_y-D_z)^2 H_N}{L(y+z)}.
\]
For even \(N\) the numerator does not vanish at \((1,-1)\),
impossible. For odd \(N\) evaluate the next division there.
The continued \(R_0\) equals \(C(N+1)((N+1)^2-3)/(2L)\)
by the alternating sum of cubes. The next numerator and denominator
before division, with the common \(a^2\) retained, are
\[
       2aLCN(N+1)+a^2 C'(N^2-1),\qquad 8a^2g_2+4aL^2 .
\]
These follow by contracting (4) with the first-order perpendicular
above. A mixed \(yz\) in the quadratic log term drops out. The
first number must equal \(R_0\) times the second, proving (5).
The [direct differentiation check](tools/check_wall_tails.py)
also checks these contractions at the first several odd indices.

### Specialize only now

Cross multiply (5) and set \(p=0\). If \(\zeta^{mN}=1\),
\(C=0\) there while \(C'\ne0\), impossible. Otherwise the
left side has absolute value at most \((m+1)/|S_m(\zeta)|\)
by the minimal nonzero chord and the triangle inequality.
For \(m=1\) this is at most two and \(4g_2/L^2=2\).
For \(m=2,\ n\ge8\) the bound is \(3/(1+\sqrt2)\) while
\[
 \frac{4g_2}{L^2}
 =\frac{2(1+2\cos(4\pi/n))}{(1+2\cos(2\pi/n))^2}\ge 2/9 .
\]
In both cases the first term on the right of (5) already exceeds
the bound since \(((N+1)^2-3)/(N-1)\ge13/2\) for odd \(N\ge3\).
This proves (3).

## 4. The finite step

The resulting bounds are
\[
          i\le 2+{\bf1}_{d=1},\qquad
          j\le 4+e\,{\bf1}_{e\le6}.
\]
Failure of even the first inequality of (1) forces
\(1\le d\le4,\ 1\le e\le6\). We use **necessary divisibility**
for the rational residual factor \(A\). Keep the B3 or C3 diagram
obtained by deleting an end. There are three free variables and
the whole determinant face is the bordered determinant
\[
          \det\begin{pmatrix} f_0 & D^t f_0\\
                               D f_0 & D^2 f_0\end{pmatrix}
\]
up to a nonzero scalar, by changing basis so the omitted coordinate
is constant on this facet. Here \(f_0\) is the normalized character
of that retained diagram. This polynomial has a coefficient one.
Use the term taking the highest weight and the three first letters,
in the corresponding letter basis of the facet, of determinant
one. The omitted height scalar has already been removed. Thus
the face of \(A\) divides the displayed polynomial integrally
by Gauss's lemma and its normalization at the constant term.
More explicitly, clear denominators to a primitive divisor.
Its constant divides that coefficient one since it alone can
contribute to a minimal total letter degree of the product.

Substitute nonzero constants times a common \(t\) for the three
**simple** lowering variables and work modulo a prime. The
specialized divisor has constant one and degree exactly
\(10i+6j\) on B3 and \(9i+8j\) on C3. Indeed the top and opposite
vertices are unique, with unit coefficients by invariance, and
these are twice the respective retained heights by the inverse
Cartan matrices. This remains valid after converting between
simple and paired letters. So each degree must be a subset sum
of the irreducible factor degrees with multiplicities, after
discarding the monomial at zero.

Run the [finite checker](tools/check_wall_f4_middle.py). It builds
the two characters by exact Weyl division, specializes the moment
matrices and tests the subset sums. In every one of the 24 cases
the intersection of the necessary conditions with failure of
(1) is empty. This completes the proof. A first attempt using
only the B2 face left possible degrees, for instance \((2,0)\)
at \((d,e)=(1,1)\). The larger faces are important. No inference
about a characteristic-zero Galois group from a guessed pattern
of modular permutations is used here.


The [independent replay](tools/audit_wall_f4_middle.py) uses
Freudenthal multiplicities, other primes and lines, and degree
counts by Frobenius gcd. It confirms the exclusions.
