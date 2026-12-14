# A nonzero geometric translation total in E7

## 1. Result

Use the split, simply connected E7 torus \(T\) with weight
lattice \(P\), root lattice \(Q\), and cocharacter lattice
\(N=Q^\vee\). Write \(\rho=\sum_{j=1}^7\omega_j\) for the
half-sum of positive roots. Let \(D\ge2\) be an integer and
take the irreducible representation of highest weight
\(\lambda=(D-1)\rho\), with trace-normalized torus map \(F\).
Write \(E_D(r)\) for the oriented escape order on the actual
torus, in the notation of the
[boundary theorem](BOUNDARY_EULER_ROTATIONS.md).
For each node let \(r_j\) be the primitive vector of \(N\)
on the positive ray of \(\omega_j^\vee\). Use Bourbaki numbering.

**Dependence on the earlier results.** The
[arrangement theorem](RHO_ESCAPE_AND_DEGREE.md) already gives
the escaping cycles, their windings and their tangent chamber
multiplicities for products of binomials. Multiplying the
cycle count by the order magnitude there cancels the radial
gcd and gives exactly (1) below. The
[earlier audit](RHO_ESCAPE_AUDIT.md) gives the angular index
and the degree by affine Dynkin diagrams. It also uses
inversion on angular vertices and checks binary complete
bipartite arrangements for the ordinary group covers,
as in [the transfer proof](RHO_TRANSFER.md).
Sections 2–3 here recover the needed local count directly
using the radial letter as parameter. The additional results
concern the **oriented order** as a function of \(D\),
the actual E7 values and the simultaneous extra translation
on arbitrary connected isogenies of its faithful torus.
The earlier degree period concerns the total number of
inverse sheets. It does not by itself compute these orders.

**Theorem (project deduction).** The only possible escape
directions are the Weyl translates of the seven \(r_j\).
For each \(j\) the order \(E_D(r_j)\) is given by the finite
arrangement formula (1) below. It is a quasi-polynomial in
\(D\) of degree at most six and period dividing 12.

If \(D\) is even the representation is faithful. For every
such \(D\), uniformly,
\[
           \big(E_D(r_1),\ldots,E_D(r_7)\big)
                       \equiv(0,1,0,0,1,0,1)\pmod2.
\]
In particular the [geometric translation space](E7_ALL_ISOGENIES.md)
on the full double power is exactly
\[
                      B=\mathbb F_2 b,\qquad
                     b=2\omega_7^\vee\bmod2N.
\]
Thus a nonzero translation total really occurs. It is the
vector representing the central element. For a list consisting
of any distinct odd multiples of \(\rho\), the single nonzero
joint total is \(b\) **simultaneously in every entry**.
For other isogenies take its image in the corresponding
product of \(N/(N'_i+2N)\). This coupling concerns the extra
torus covers. The original paired actions remain independent.

Here are the seven oriented orders at \(D=2\), i.e. for
highest weight \(\rho\). They are orders above one hyperplane
in one orientation, with residue degrees included.

| \(j\) | Root subsystem after deletion | \(E_2(r_j)\) |
|---:|---|---:|
| 1 | D6 | 1,109,654 |
| 2 | A6 | 50,169 |
| 3 | A1 + A5 | 9,240 |
| 4 | A2 + A1 + A3 | 444 |
| 5 | A4 + A2 | 1,545 |
| 6 | D5 + A1 | 47,840 |
| 7 | E6 | 1,887,669 |

The nonzero bit at node 2 alone has an elementary count
in §5 independent of the larger table. The table is a finite
check on the full formula and identifies the exact parity
of every ray.

## 2. Arrangement formula

The Weyl denominator identity applied at \(D\rho\) gives
\[
      \chi_{(D-1)\rho}(t)=
       t^{-(D-1)\rho}\prod_{\alpha>0}
              \big(1+t^\alpha+\cdots+t^{(D-1)\alpha}\big).
\]
Its log gradient is the torus equation of
[Rogers, Theorem 1](https://arxiv.org/pdf/1701.01538),
after the invertible trace identification.

For node \(j\), let \(J\) be the complementary Dynkin diagram,
with root lattice \(Q_J\) and positive roots \(\Phi_J^+\).
Put
\[
 d_j=[P\cap r_j^\perp:Q_J],\quad
 S(x)=\{\alpha\in\Phi_J^+:x^\alpha\in\mu_D\setminus\{1\}\}
                 \quad(x\in\operatorname{Hom}(Q_J,\mathbb C^\times)).
\]
In this note \(\mu_D\) is the group of \(D\)-th roots of unity.
For a set \(S\) of positive roots define
\[
           B(S)=\sum_{\substack{A\subseteq S\\
                          \operatorname{rank} A=6}}(-1)^{|A|}.
\]
The letter \(B(S)\) counts bounded chambers below and is
distinct from the translation space \(B\).

The formula is
\[
        \boxed{\quad E_D(r_j)=d_j\!
          \sum_{\substack{x\\\operatorname{rank} S(x)=6}}
                    (|S(x)|-1)\,B(S(x)) .\quad}                 \tag{1}
\]
The sum is finite, since six independent roots taking
\(D\)-torsion values leave only finitely many points.

Indeed the angular torus at \(r_j\) has character lattice
\(P\cap r_j^\perp\). Restriction of characters gives a cover
of the \(Q_J\)-torus of degree \(d_j\). Since
\(Q\cap r_j^\perp=Q_J\), the index is at most two.
The functional of the center on \(P\) is pairing modulo two
with \(b\). If \(r_j\equiv b\), every angular character is
in \(Q\), so \(d_j=1\). Otherwise \(r_j\) and \(b\) are
independent modulo two. An odd character with even pairing
with \(r_j\) can be made exactly perpendicular by subtracting
an even multiple of a character pairing to one. Thus \(d_j=2\).
The inverse Cartan matrix gives
\(r_j\equiv b\) precisely for \(j=2,5,7\).

## 3. Local order at an angular point

The following local argument proves the multiplicity in (1).
It also excludes all nonfundamental rays without a face
nondegeneracy assumption.

Take any primitive \(r\), moved to the dominant chamber.
Choose a splitting of its radial torus and write \(x\) for
the radial letter, with order one on \(r\). Use logarithmic
coordinates \(Y\) centered at an angular limit. The form of
the character gives the following expression in the completed
local ring there,
\[
            \chi=x^{-H}u(x,Y)g(Y),\qquad
            H=(D-1)\langle\rho,r\rangle>0,\quad
            g(Y)=\prod_{\alpha\in S}\alpha(Y).                   \tag{2}
\]
Here \(u\) is a unit and \(S\) consists of the positive roots
perpendicular to \(r\) whose angular values are nonidentity
\(D\)-th roots of unity. All roots with positive pairing give
units after the highest pole has been removed. A vanishing
geometric series has a simple zero, giving exactly a linear
form times a unit in logarithmic coordinates. Distinct roots
in \(S\) are nonproportional.

Over the general transverse line keep the six angular outputs
\(\beta\) fixed and independent, and let the radial output
tend to zero. These are the log derivative outputs in the
chosen splitting. They are legitimate linear target
coordinates by the trace identification. Along a branch of
the required orientation \(x\to0\). The radial derivative is
\(x^{-H}g(-Hu+xu_x)\), so
\[
           x^{-H}g\longrightarrow0,\qquad
           x^{-H}\nabla g\longrightarrow \beta/u(0,0).
                       \tag{3}
\]
In particular \(S\) must span the entire six-dimensional
angular dual space. If fewer than six simple roots are
perpendicular to the dominant \(r\), this is impossible.
For the remaining rays it makes the angular point one of
the finite torsion points of §2, including its choice of lift.

### Necessity of a common scale

Set \(m=|S|\). No factor is identically zero on the generic
inverse arc. Otherwise \(\chi\) and its radial output would
vanish identically there. Normalize orders with respect to
\(x\), and let \(w>0\) be the largest order of a linear factor.
The coefficient of order \(-w\) in
\[
                     \nabla g/g=\sum_{\alpha\in S}
                                             \alpha/\alpha(Y)
\]
is nonzero. Indeed pair it with the coefficient of order \(w\)
of \(Y\). The result is the number of factors of order \(w\).
By (3) these maximal-order factors must span the whole dual
space, since \(\beta\) avoids the finitely many proper spans.
Hence \(Y\) itself has order at least \(w\). Every factor
therefore has exactly order \(w\), and
\[
     w=\frac{H}{m-1},\qquad
     Y=x^w(A+\cdots),\qquad
     \nabla g(A)=\beta/u(0,0),\qquad g(A)\ne0 .                  \tag{4}
\]
This rules out uncounted branches with several scales.

Conversely every simple solution of (4) lifts uniquely to a
Puiseux expansion with \(x\) as the base parameter. Substitute
\(Y=x^w Z\) in the six angular equations and work in a common
fractional power of \(x\). The equations are regular with
invertible initial derivative by simplicity. The formal
implicit function theorem applies. The radial output has
leading term
\(-H u(0,0) g(A)x^w\), which is nonzero at that order, so
these are actual branches dominating the transverse line.

To relate this count to \(E_D\), work over an algebraic
closure of the tangential parameter field. The angular
equations define the generic inverse curve of the transverse
line. At a branch above radial output zero, the number of
its Puiseux expansions using \(x\) as parameter is the order
of \(x\) in a source uniformizer. Indeed a local equation
\(x=t^e\) times a unit gives \(e\) embeddings into fractional
powers of \(x\) in characteristic zero. On our curve \(e\)
is precisely the integral order magnitude for the primitive
normal \(r\). Extending the residue field has already counted
the residue embeddings. Conversely the lifted branches above
have nonconstant radial output and thus represent places of
the original inverse field, via normalization of this generic
line. No additional factor for ramification of the **target**
parameter is appropriate. This is the same convention as in
the [boundary proof](BOUNDARY_EULER_ROTATIONS.md).

### Counting the homogeneous solutions

Let \(g\) be any product of \(m\) distinct real linear forms
spanning the dual of \(\mathbb R^n\), here \(n=6\). Take a
general real linear form \(\ell\). The projective solutions
to \(\nabla g\parallel\ell\) off \(g=0\) are exactly the
critical points of \(\log g\) on \(\ell=1\), using
logarithmic derivatives. Euler's identity gives their
equation \(\nabla g/g=m\ell\). They are all real. For a
complex solution \(A=X+iY\), pair this equation with \(Y\)
and take imaginary parts. One gets
\[
                   -\sum_{\alpha\in S}
                      \frac{\alpha(Y)^2}{|\alpha(A)|^2}=0,
\]
forcing \(Y=0\). On each real chamber \(\log|g|\) has
negative definite Hessian by spanning. It has a unique
maximum in every bounded chamber because \(|g|\) vanishes
on its boundary. On an unbounded chamber a nonzero recession
direction gives strictly positive directional derivative,
so no stationary point occurs. All critical points are simple.
The derivative of \(\nabla g/g\) restricted to the tangent
hyperplane is invertible as a bilinear form. At a critical
point this is also the restriction of the Hessian of \(g\)
divided by \(g\). The complementary radial direction pairs
trivially with the tangent directions and has nonzero second
derivative by homogeneity. Thus every projective solution
gives exactly \(m-1\) simple solutions to (4) by scaling.

The real calculation gives the generic complex count. The
generic finite étale open of the polynomial gradient meets
every Euclidean open of real directions, after allowing an
overall scalar in the output. Dominance also follows from
the existence of a nonsingular solution, since a basis
subarrangement has a bounded chamber on a general slice,
and adding hyperplanes preserves at least one.

For completeness the number of bounded chambers on the
general slice is
\[
             (-1)^n\sum_{A\subseteq S,\ \operatorname{rank} A=n}
                                                    (-1)^{|A|}.
\]
For an independent basis there is one, by using the form
values as coordinates. Otherwise delete a hyperplane while
keeping full rank, and restrict the remaining arrangement
to it. The number for the original arrangement is the sum
for deletion and restriction. Indeed cutting a chamber
adds one bounded chamber exactly when its section is nonempty
and bounded. For an unbounded chamber with bounded section,
its pointed recession cone lies strictly on one side away
from zero, so exactly one of the two pieces is bounded.
For an unbounded section both pieces remain unbounded.
This proves the recurrence on a general affine slice, with
the restriction still general. The displayed alternating
sum satisfies the same recurrence by separating subsets
which contain the deleted form. Repeated proportional
restrictions collapse because the alternating sum over
nonempty subsets of a repeated group is \(-1\).
This proves the formula, and in dimension six finishes (1).

## 4. Dependence on \(D\)

For any full-rank \(A\subseteq\Phi_J^+\), write \(L_A=\mathbb Z A\).
The number of points with \(A\subseteq S(x)\) is
\[
   C_A(D)=\sum_{R\subseteq A}(-1)^{|R|}
                     [Q_J:L_R+D L_A].                           \tag{5}
\]
This is inclusion-exclusion for the conditions that \(x\)
be trivial on \(D L_A\) and nontrivial on each root of \(A\).
The finite index counts characters of the corresponding finite
abelian quotient. Expanding \(B(S(x))\) in (1), the contribution
of \(A\) inside that signed sum can be counted by
\[
             (|A|-1)C_A(D)+
              \sum_{\gamma\in\Phi_J^+\setminus A}
                                   C_{A\cup\{\gamma\}}(D).
\]
Thus (1) and (5) are a finite formula independent of the
size of \(D\).

With \(k=\operatorname{rank} R\), let \(s_1,\ldots,s_k\)
be the positive Smith factors of \(L_R\subseteq L_A\).
Then
\[
           [Q_J:L_R+D L_A]=[Q_J:L_A]D^{6-k}
                                    \prod_{\ell=1}^k\gcd(D,s_\ell).
\]
Each \(s_\ell\) is at most four. Indeed choose a basis over
\(\mathbb Q\) from \(R\), then extend to six independent roots
from \(A\). The index of their lattice in \(Q_J\) is bounded
by \(\sqrt{2^6/\det C_J}<5\), by the Gram determinant bound.
Here the seven deleted Cartan determinants are
\(4,7,12,24,15,8,3\). The saturation defect of \(L_R\)
inside \(L_A\) has order at most that index. To see this,
the quotient of its rational span intersected with \(L_A\)
by the chosen first \(k\) generators injects into the quotient
by all six chosen generators, by linear independence.
Passing to \(L_R\) only decreases the order. Hence all periods
divide \(\operatorname{lcm}(1,2,3,4)=12\).
This proves the claimed degree and period bounds.

For even \(D\) take inversion on the indexing set of (1).
It preserves the root set \(S(x)\). Only \(x^2=1\) can
contribute modulo two, and at these points \(S(x)\) is
exactly the set of roots of value \(-1\), independent of \(D\).
The factor \(d_j\) eliminates every noncentral normal. The
three remaining parities can thus be checked entirely with
binary labels, without enumerating larger torsion points.

## 5. A direct odd count in A6

At \(j=2\) the angular torus is the adjoint A6 torus of seven
letters modulo common scale. At \(D=2\) the forms in \(S(x)\)
are the edges \(i,j\) of opposite letters \(x_i=-x_j\).
Their span has rank six exactly when this graph is connected.
Thus all seven letters must be \(\pm1\) up to common scale,
with both signs present. The graph is complete bipartite
\(K_{k,7-k}\) with \(k=1,2,3\) after identifying opposite
choices. There are \(\binom7k\) such points for this \(k\).

The real chambers are acyclic orientations, by ordering the
seven coordinates. Choose the slicing functional to have
positive coefficients on six coordinates and a negative
coefficient on a chosen vertex in the size-\(k\) part, with
sum zero. Direct each edge from smaller to larger coordinate.
A chamber has a bounded section precisely when the chosen
vertex is the unique source. In that case it is a minimum
on the entire closed cone, and the functional is strictly
positive there away from zero modulo constants. If there
is another source, lowering that coordinate alone gives
a closed-cone direction with negative functional, excluding
a nonempty bounded section. One may take positive coefficients
in general position in this open cone.

With the first source prescribed, each acyclic orientation
is a sequence of nonempty alternating blocks from the two
parts, beginning with that singleton. This follows by removing
all current sources at each step. Vertices in opposite parts
are adjacent and cannot be sources together. Conversely the
blocks determine the orientation uniquely. If there are \(q\)
further blocks from the first part, the second part has \(q\)
or \(q+1\) blocks. The numbers are therefore
\[
      \sum_{q\ge0} q!\,{k-1\brace q}
        \left(q!\,{7-k\brace q}+(q+1)!\,{7-k\brace q+1}\right)
                         =1,\ 31,\ 115 ,
\]
respectively, using Stirling numbers of the second kind.
With \(m=k(7-k)\) this yields the independent count
\[
                  7\cdot5+21\cdot9\cdot31+35\cdot11\cdot115
                                      =50\,169 .
\]
Thus the central translation genuinely occurs, independently
of the other six evaluations.

## 6. Exact checks and interpretation

Run with ordinary Python, assertions enabled.

~~~sh
python -B tools/check_e7_all_isogenies_rho.py
~~~

The [checker](tools/check_e7_all_isogenies_rho.py) generates
the six-node roots by reflections and enumerates the needed
angular torsion orbits. At \(D=2\), six spanning roots of
value \(-1\) imply that \(x^2\) has order dividing the index
of those six roots, at most four by §4. The order of \(x\)
is even, hence \(2,4,6\) or \(8\) suffice, with a smaller
bound when the determinant allows. The computation uses
deletion and restriction over the rational numbers for the
chamber count. In addition to the A6 direct count, the
binary checks on the other two central normals are as follows.
Each tuple gives orbit size, number of forms and bounded
chambers.
\[
 \begin{array}{c|l}
   5 & (15,6,1),\ (30,8,7)\\
   7 & (27,16,597),\ (36,20,2201)
 \end{array}
\]
Terms from angular characters of order greater than two
cannot simply be discarded for **exact** orders. For instance
node 7 also has \((1080,9,15)\) from order four and
\((2160,6,1)\) from order six. The full table includes them.

Combining §4 with the binary counts gives exactly the three
odd entries in §1. Every contributing primitive normal is
congruent to \(b\), and every odd multiple of \(\rho\) gives
the same binary function on all hyperplanes. The simultaneous
translation conclusion now follows from the
[ordered isogeny formula](E7_ALL_ISOGENIES.md), §4.
This supplies a family with a one-dimensional nonzero total
space. It leaves open whether a faithful irreducible E7
representation can have the entire seven-dimensional space.
