# Checking the integer rule and measuring both finite and infinite poles

## Scope and audit

I checked the field and valuation steps in
[the weight-moment argument](WEIGHT_MOMENT_ROTATIONS.md).
I find the degree, oriented counts, deterministic line test and
stated inequalities justified. Below is a stronger inequality,
including places above projective infinity, and independent controls
that distinguish every term. This is a project deduction using the
earlier [primitive-element](CHARACTER_PRIMITIVE_ELEMENT.md) and
[total rotation](GENERAL_ROTATION_FORMULA.md) proofs.

* The effective torus and volume must use the **same lattice**.
  The nontrivial irreducible character has full-rank support, and
  identity gives an étale preimage of zero by its positive second
  moment. Thus the primitive-element argument applies. Its relative
  constant-field check on the generic radial curve comes from the
  formal inverse over the direction field. An Euler-constant quotient
  of two equal-value inverse tuples gives a translation on this
  geometric curve. Its finite order forces a constant torsion tuple,
  then support generation forces identity. Integrality at finite
  target primes and the total degree statement both follow by
  differentiating the potential in a uniformizer. Thus its minimal
  polynomial is available in precisely the indicated total degree.
* With rational coordinate choices the kernel of the Gram is the
  kernel of the rectangular coefficient matrix, also on extending
  scalars to the complex numbers. This follows first over the reals
  by positivity, then by preservation of rank. One may use the
  rectangular matrix directly. The target coordinates are
  algebraically independent by generic étaleness. The single-line
  kernel at first dependence follows from the height-one ideal,
  including when a different last coordinate has proper intermediate
  degree. The Hilbert growth bound counts disjoint **vector space
  summands** after multiplying by a basis over the image field.
  Their monomial supports need not be disjoint. A fixed finite shift
  of supports is absorbed because zero is interior to the polytope.
* The two end coefficients of a primitive relation retain both
  oriented multiplicities. At a base prime their separate orders
  come from the Gauss valuation before canceling the rational
  quotient. Crucially the normalization multiplicity is the degree
  of the full torus field over the image field. A ramified place
  contributes its residue degree times its integral order after
  extending the base-normalized valuation to the conjugates. There
  is no extra ramification multiplier left.
* In E6 the normal coordinates for the line test are the integers
  \(\alpha_i(v)\). Bounding all \(\langle w(3\omega_1),v\rangle\)
  is legitimate because all those characters still lie in the
  same weight polytope, and whichever of the two polarities occurs
  is detected in one of the end coefficients. In the base-expansion
  separation, the key identity is
  \[
   \sum_{i,j}(v_i w_j-w_i v_j)\, B^{i-1+6(j-1)}=0 .
  \]
  Reduce modulo \(B\) and divide successively. Absolute digit bounds
  strictly below \(B\) suffice, even with negative digits. Both
  constant and linear parts are nonzero for each nonzero normal.
  All actual finite factors are homogeneous linear by the residue
  theorem, so the line compares all their multiplicities correctly.
  It is applied to end coefficients **after** the full relation has
  been obtained. Evaluation of \(3\omega_1\) identifies the
  order-three central kernel with cube roots. Constants have no
  geometric Kummer obstruction. The retained relation vectors
  annihilate all meridian columns, giving exactly the stated rule.

## Stronger budget by a single test polynomial

Use any map \(F\) as in the degree argument with effective degree
\(d\), and write \(P_0\) for its full-dimensional weight polytope,
containing zero in its interior. Put \(V=r!\operatorname{vol}(P_0)\)
in the effective lattice. Let
\[
             h(u)=\max_{\mu\in P_0}\langle\mu,u\rangle,\qquad
             g=\sum_{\mu\text{ vertex}} c_\mu t^\mu .
\]
Take general coefficients. Use the same primitive relation \(R_g\)
computed by the integer rule with this new last coordinate, of
\(Z\)-degree \(s\), leading coefficient \(A_g\). Set \(e=d/s\).
General rational coefficients exist, or one can keep indeterminates.
The argument itself only needs genericity to avoid cancellation
at the finitely many places used below. The Hilbert growth proof
gives \(e\deg R_g\le V\) also here.

At a place \(E\) in the torus field above a base prime, let
\(v_E\) give the integral orders of torus characters. Write \(b_E\)
for ramification index and \(f_E\) for residue degree. Only finitely
many finite primes have places with nonzero \(v_E\), by testing the
zeros and poles of a lattice basis on the finite normalization.
Also include all places over the generic hyperplane at infinity in
the projective target. At each of these places a general combination
gives
\[
                        -\operatorname{ord}_E g=h(-v_E).
\]
Indeed the terms of minimum order have nonzero leading coefficients
and the choice avoids one proper linear condition. If \(v_E=0\)
at another finite place then there is no pole. Above infinity
\(h(-v_E)\ge b_E\) since each target coordinate has pole order
\(b_E\) and its expression is supported in \(P_0\).

The leading and total degree of this relation give
\[
\begin{aligned}
  e\deg A_g&=\sum_{E\text{ finite}} f_E h(-v_E),\\
  e\deg R_g-d
   &=\sum_{E\text{ finite}} f_E h(-v_E)
     +\sum_{E\mid\infty} f_E\big(h(-v_E)-b_E\big)
     \ \le\ V-d.                                               \tag{1}
\end{aligned}
\]
Here “finite” means above finite **prime divisors**, with terms
zero unless the base divisor is a hyperplane by logarithmic residue.
This last fact is why the first line needs no further divisor-degree
weights. It follows by the leading coefficient valuation proof.
For the second line, take target variables \(y_i=Y_i/\delta\)
with generic independent direction coordinates in a projective
chart and also \(Z=Z_0/\delta\) with \(Z_0\) independent.
Then \(R_g(y,Z)\) has pole order exactly \(\deg R_g\), and its
leading coefficient in \(Z\) has pole order \(\deg A_g\).
In a splitting field each factor \(Z-g(t)\) has pole order
\(h(-v_E)/b_E\), since a tie at one cannot cancel against an
independent \(Z_0\). Raising to \(e\) counts all \(b_E f_E\)
conjugates there. Use \(\sum_{E\mid\infty} b_E f_E=d\).
This proves (1), including nonprimitive \(g\).

In particular one may bound the sum of the separate support maxima
over **all** oriented finite rays,
\[
                       \sum_v E(v)h(-v)\le V-d ,
\]
where \(E(v)\) is the sum of positive integral magnitudes on the
primitive oriented ray \(v\), with residue degrees. This can improve
on every individual monomial test. In E6 with central triples and
a nonzero total we get
\[
       V-d\ \ge\ 27\min\{(\lambda,\omega_1),(\lambda,\omega_6)\}.
\]
Indeed one whole orbit of at least 27 cocharacters is present in
a nontrivial central class. Move **minus** its representative to
the dominant chamber. As explained in the original proof its orbit
hull contains one of the two minuscule representatives. Weyl
invariance and convexity of the support function give at least
the displayed minimum there. Both orbit size and the bound are in
the effective convention.

## Three independent controls

Run [the integer convolution check](tools/check_weight_moment_audit.py)
with Sage Python. The examples isolate the valuation phenomena using
small Laurent potentials. No irreducible representation hypothesis
is needed for these checks. Put \(Q(y)=y+2+y^{-1}\), and use \(A,B\)
for the two log gradient outputs. The script uses the rectangular
coefficient matrix and rational nullspaces. For the test last
coordinate it takes a specific weighted sum of the vertex monomials.

| Potential | \(V\) | \(d\) | \(e\deg R_g\) | \(e\deg A_g\) | Infinity excess |
|---|---:|---:|---:|---:|---:|
| \(xQ(y)+x^{-1}\) | 4 | 3 | 4 | 1 | 0 |
| \(x^2Q(y)+x+x^{-1}\) | 6 | 5 | 6 | 0 | 1 |
| \((x+x^{-1})Q(y)\) | 8 | 6 | 8 | 2 | 0 |

There is a direct valuation check that these chosen coefficients
attain all required maxima. Each asserted contribution can be
exhibited locally, saturating (1). Even without assuming genericity
of these particular coefficients, the bound using a **general**
combination still excludes any further positive contributions.
The measured leading and total degrees for the specified combinations
then prove equality at every relevant pole.

1. In the first case take \(x=1/\delta\) and \(B\) generic, with
   \(y\to-1\). Solving \(B=x(y-y^{-1})\) gives
   \(y=-1+B\delta/2+O(\delta^2)\). Thus
   \(A=-(1+B^2/4)\delta+O(\delta^2)\). This gives one finite pole
   above \(A=0\) of support height one.
2. In the second case take \(A=1/\delta,\ B=b/\delta\), with
   \(b\) generic. Set \(x=X/\delta,\ y=-1+\delta U\).
   Multiplying both equations by \(\delta\) gives initial system
   \(X=1,\ 2X^2 U=b\), with simple solution. This gives a place
   at infinity with ramification one and support height two.
3. In the third case the same expansion as in the first works with
   \(x=\delta\) **or** \(x=1/\delta\). The extra opposite term
   changes neither the initial \(B\) equation nor the pole order.
   The leading \(A\) is now \(\pm B^2\delta/4\). Hence two opposite
   finite poles occur over the same hyperplane. In the monomial
   relation for \(x\), both end coefficients have exactly the
   factor \(A\) up to constants. The rational quotient has none.

For an independent degree check on the first two examples set
\(p=1,2\) respectively, \(D=x^pQ(y)\).
Then \(pD=A-(p-1)x+1/x\) and
\(B^2=D(D-4x^p)\). Clearing \(x^2\) gives degrees three and five
with nonzero constant term. The equations recover \(y\) by
addition of its sum and difference with its inverse. The generic
fiber is reduced by characteristic zero. In the third case set
\(U=x+x^{-1}\). From
\(A^2=(U^2-4)Q^2\) and \(B^2=U^2Q(Q-4)\), eliminating \(U^2\)
gives
\[
                  B^2 Q=(A^2+4Q^2)(Q-4).
\]
There are three simple roots generically, two choices of \(U\)
for each, and unique \(x,y\) by the same sum and difference rule.
