# The volume criterion for a general sum in a regular Weyl polytope

## 1. Scope and statements

Let \(G\) be simple and simply connected over \(\mathbb C\), with
Weyl group \(W\), root lattice \(Q\), weight lattice \(P\), simple
nodes \(I\), and rank \(r\). Fix a **strictly dominant** integral
weight \(\lambda\), write \(d_i=\langle\lambda,\alpha_i^\vee\rangle\)
and let \(\Delta=\operatorname{conv}W\lambda\). Choose any intermediate
lattice \(Q\subseteq M\subseteq P\). Vary the multiplicities of all
irreducibles of dominant highest weights in
\(\Delta\cap(\lambda+M)\). Equivalently vary the invariant Laurent
polynomial \(\Phi\) on this support, by highest-weight triangularity.
General means on a nonempty Zariski open, which can also be sampled
at positive integral multiplicities.

We ask when the logarithmic gradient \(D\Phi\) on the torus with
character lattice **\(P\)** has generic degree
\[
                       r!\operatorname{vol}_P(\Delta).
\]
The trace normalization does not change this degree. The use of
\(\lambda+M\) allows both the full support \(M=P\) and a single
central character \(M=Q\). The latter is often a strictly smaller
system. These results concern general sums. No claim about an
individual irreducible follows from passing the test.

**Theorem A (project deduction, no size hypothesis).** For \(M=Q\)
the degree is full precisely under the following diagram conditions.
For each nonempty connected proper subdiagram \(J\) let
\(\lambda_J=\sum_{i\in J}d_i\omega_i^J\), using fundamental weights
of the subsystem, and let \(c_J\) be its class in \(P_J/Q_J\).

1. If some node outside \(J\) has no edge to \(J\), require \(c_J=0\).
2. Otherwise use the following table.

| Connected type | Allowed \(c_J\) |
| --- | --- |
| \(A_\ell\) | Any |
| \(C_\ell\), \(\ell\ge3\) odd | Any |
| \(D_\ell\), \(\ell\ge5\) odd | \(2c_J=0\) |
| All other types | \(c_J=0\) |

In particular this treats the full system in types \(E_8,F_4,G_2\).
A failure of the criterion forces a strict degree loss. In the
full-degree case the affine torus map is finite.

Here is the extension to arbitrary \(M\). Section 7 below
removes the preliminary size restriction. For each nonempty proper \(J\), now possibly disconnected,
write \(V_J=\mathbb R Q_J\) and
\[
 A_J=P_J/Q_J,\qquad
 S_J=(M\cap V_J)/Q_J\subseteq A_J,\qquad
 \Gamma_J=S_J^\perp\subseteq\Omega_J=\operatorname{Hom}(A_J,\mathbb C^*).
\]
A weight in \(M\cap V_J\) belongs to \(P_J\) by its simple coroot
pairings. On \(\Gamma_J\) write \(a_i\) for the character of
\(\omega_i^J\) and \(\chi\) for that of \(\lambda_J\).
For \(K\le\Gamma_J\) with \(\chi|_K\ne1\), put
\[
 d(K)=\#\{i\in J:a_i|_K=1\},\qquad
 m(K)=\#\{i\in J:a_i|_K=\chi|_K\}.
\]

**Theorem B (project deduction).** The following condition
is necessary for every strictly dominant \(\lambda\).
\[
             m(K)>d(K) \qquad\text{for all indicated }J,K.       \tag{1}
\]
It is also sufficient for **all** strictly dominant weights by §7.
The first proof in §4 gives this for \(d_i\ge2\) for every \(i\),
independently of the rank and the choice of \(M\).
More precisely, for sufficiency it is enough that \(\lambda_J\)
dominate each sum of fundamental weights with class \(\chi\)
on \(\Gamma_J\) using at most \(|\Omega_C|\) weights from
each connected component \(C\) of \(J\). Here dominance
means the difference is in the nonnegative real simple-root cone.

The second theorem expressly allows coupling between simple
factors of the subsystem through \(S_J\). Applying componentwise
central-character restrictions to the whole weight lattice without
that check would change the problem.

## 2. Face systems and the degree test

The standard toric intersection argument is given in
[the face test](FACE_NONDEGENERACY_CLASSIFICATION.md), in the
subsection on full volume. It applies here on the lattice \(P\).
The sections \(1,D\Phi\) have no common point on the open torus.
On a proper face orbit a common zero is precisely a singular zero
of the face polynomial. Contraction with the exposing covector
gives the value equation, since zero is strictly interior.
On the normalized graph, write \(A=B+E\) for the ample polytope
bundle pulled back from the source, the moving hyperplane class
and the effective base divisor. The degree loss is
\(\sum_{j=0}^{r-1} E A^{r-1-j}B^j\). The terms are nonnegative,
and one is positive when \(E\ne0\) since \(A+B\) is ample.
With no base points the map is finite by ampleness and the
preimage of the affine chart is the torus. Dominance holds for
general parameters by the positive second moment at the identity
for positive multiplicities. The highest orbit spans.

A proper face, up to \(W\), is \(\operatorname{conv}W_J\lambda\),
where \(J\) consists of the zero nodes of a dominant exposing
direction. Its dimension is \(|J|\) by strict dominance. Vertices
are harmless for general coefficients. Each orbit meeting the face
meets it in one \(W_J\)-orbit. Indeed the dominant member maximizes
the exposing functional, and sorting another maximizer to the
dominant chamber uses only strict improvements against simple
coroots with exposing value zero. Consequently the face system
contains every subsystem orbit sum allowed by the lattice.
Only finitely many faces need be tested.

Translate the face by \(-(\lambda-\lambda_J)\). The translated
polytope is \(\operatorname{conv}W_J\lambda_J\) and its allowed
weights lie in \(\lambda_J+(M\cap V_J)\). Work on the simply
connected subsystem torus \(T_J\) with weight lattice \(P_J\).
Indeed after first translating by the vertex \(-\lambda\) the
face orbit uses \(P\cap V_J\), and passage to \(P_J\) is a finite
étale torus cover. Multiplication by the monomial of \(\lambda_J\)
then gives the stated system without changing singular zeros.

Thus the face system is precisely the \(W_J\)-invariants on this
polytope transforming by \(\chi\) under translations by
\(\Gamma_J\). The affine quotient \(T_J/W_J\) has polynomial
coordinates \(u_i\), the fundamental characters. This follows
from triangularity of their monomials in dominant orbit sums.
The center \(\Omega_J\) acts diagonally with weights the classes
of the fundamental weights. In particular a monomial \(u^b\)
belongs to the face system whenever
\[
          \prod a_i^{b_i}=\chi,\qquad
          \lambda_J-\sum b_i\omega_i^J\in\sum_{i\in J}
                                  \mathbb R_{\ge0}\alpha_i .   \tag{2}
\]
Indeed all its weights lie in the Weyl polytope of its highest
weight, which is contained in the stated polytope by dominance.
This also follows by maximizing against each dominant direction.

## 3. The stabilizer calculation, including reflection strata

For brevity suppress \(J\). Let \(H\) be the stabilizer of \(t\in T_J\)
under the commuting actions of \(W_J\) and \(\Gamma\). Its kernel
in projecting to \(\Gamma\) is \(H_0=(W_J)_t\), and its image is
\(K\). Equivalently \(K\) fixes the coordinate tuple \(u(t)\)
pointwise, as the finite quotient separates orbits.

If \(\chi|_K\ne1\), every section vanishes at \(t\). Its differential
belongs to the \(H_0\)-invariant covectors transforming by
\(\chi|_K\) under precomposition with lifts of \(K\).
Let \(m_t\) denote the dimension of this space and \(d_t\)
the dimension of the \(H\)-fixed tangent space. The key inequality is
\[
                          m_t-d_t\ \ge\ m(K)-d(K).               \tag{3}
\]
In particular testing the regular locus as in (1) suffices,
even though torus differentials can lose rank on the walls.

Here are the affine Weyl group inputs. Use the ordinary alcove for
\(Q_J^\vee\rtimes W_J\). Its stabilizer in
\(P_J^\vee\rtimes W_J\) identifies with \(\Omega_J\) via
\(P_J^\vee/Q_J^\vee\). It permutes the vertices in each irreducible
factor. See [Garnier, §§1.3, 2.1–2.2 and Tables 1–2](https://arxiv.org/pdf/2409.16483)
for the standard alcove facts and permutations. For a compact
torus point take its logarithm in the closed fundamental alcove,
a product of simplices. An element of the extended affine group
fixing that logarithm acts on the torus by its Weyl part followed
by the corresponding central translation. Conversely a stabilizer
on the torus has a unique such lift fixing that logarithm.
The subgroup in the ordinary affine group is generated by the wall
reflections through the point. Indeed the incident open alcoves
are connected by crossing walls through the point, and the action
on open alcoves is simply transitive. After composing by this
subgroup, a stabilizer preserves the fundamental alcove. This gives
the claimed action of \(K\) on the smallest face containing
the point.

In each factor take the set of vertices with **positive**
barycentric coordinates at this logarithm. The tangent space
fixed by \(H_0\) is the complexified direction of that face.
As a representation of \(K\) it is the permutation representation
on these vertices minus one trivial summand per factor.
The dual has the same multiplicities. Thus \(d_t\) is the total
number of \(K\)-orbits on positive vertices minus the number
of factors. For nontrivial \(\chi|_K\), \(m_t\) is the number
of these orbits whose vertex stabilizer in \(K\) lies in
\(\ker\chi\). This follows by writing a covector on a transitive
orbit in terms of its value at one vertex.

To compare with the full vertex sets, take the barycenter in
each factor. There \(H_0=1\) and all of \(\Omega_J\) acts on the
quotient tangent by its fundamental character weights, since
the quotient map is étale there. Restrict this action to \(K\).
The full orbit counts therefore give precisely \(d(K),m(K)\).
Deleting an orbit of vertices drops the first count by one and
the second by at most one, proving (3).

This covers complex torus points as well. Write a logarithm
as \(x+iy\) in real coordinates with period lattice \(Q_J^\vee\)
and exponential normalized by \(2\pi i\). A pair \((z,w)\) fixes
the point exactly when \(wx+\widetilde z-x\in Q_J^\vee\)
and \(wy=y\), where \(\widetilde z\) represents \(z\).
Replace the logarithm by \(x+\epsilon y\) with small generic
real \(\epsilon\). The same finite list of pairs fixes the new
compact point by discreteness of the period lattice. Log tangent
actions depend only on the pair, so all counts persist.

## 4. Proof of Theorem B

Let \(S=\{i:u_i(t)\ne0\}\). The weights \(a_i\) for \(i\in S\)
generate precisely the characters of \(\Gamma\) trivial on \(K\),
by finite abelian duality applied to the intersection of the kernels.
Each such character is a product of at most \(|\Gamma/K|-1\)
of these generators. In the finite directed Cayley graph every
element is reachable, and a shortest path has no repeated vertex.
Moreover in a shortest product the subword coming from any one
component \(C\) has length at most \(|\Omega_C|-1\). Indeed
one can reorder letters to put that component first. Its partial
products lie in the image of the character group of \(\Omega_C\)
in the characters of \(\Gamma\), and cannot repeat.

**Sufficiency.** If \(\chi|_K=1\), a monomial in the nonzero
coordinates of shortest length has character \(\chi\). It is available
by (2), so the point lies outside the base locus. The general
section is smooth at its zeros off the base locus by Bertini in
characteristic zero.

Suppose now \(\chi|_K\ne1\). The \(du_i\) span the \(H_0\)-fixed
covectors. Indeed a prescribed invariant first jet at \(t\) is
realized by a regular function invariant under \(W_J\). Prescribe
the translated jets on the finite orbit by the Chinese remainder
theorem, then average, and use the polynomial description of the
quotient. The \(du_i\) transform by \(a_i|_K\), so those with
\(a_i|_K=\chi|_K\) span the required subspace. For each such \(i\),
\(u_i(t)=0\). Multiply \(u_i\) by a monomial \(g_i\) in the nonzero
coordinates of character \(\chi a_i^{-1}\) on \(\Gamma\) and
shortest length, at most \(|\Gamma/K|-1\). The differential of \(u_i g_i\)
is \(g_i(t)\,du_i\) there. All these monomials occur by (2).

Thus singularity imposes \(m_t\) independent linear conditions on
the parameters at this point. The stratum of a given stabilizer
has dimension \(d_t\), since finite group actions linearize locally
at a fixed point, here directly in translated log coordinates.
By (1) and (3), \(m_t>d_t\). The incidence of singular zeros has
nondense projection, taking the union over finitely many
stabilizers. This proves sufficiency. Only monomials up to length
\(|\Gamma/K|-1\) for the first case and \(|\Gamma/K|\) for the
second were used.

**Necessity for all labels.** Suppose \(\chi|_K\ne1\) and
\(m(K)\le d(K)\). At the product of the alcove barycenters,
\(H_0=1\), and \(K\) acts through a group of lifts
\((z,w_z)\) fixing this point by central translation and Weyl
action together. Take the connected component \(U\) of their
common fixed locus through the point in \(T_J\). It is a
translate of a subtorus of dimension \(d(K)\), since the
quotient differential at the barycenter is invertible. The
face value vanishes on \(U\) by the nontrivial twist. In log
coordinates the linear actions are constant, so the gradient
on all of \(U\) belongs to one fixed eigenspace of dimension
\(m(K)\). This uses only the given group of lifts and allows
larger point stabilizers on \(U\).

Project \(U\) to the face orbit of the ambient projective toric
variety by the finite torus cover of §2. Translation of exponents
merely rescales the gradient by a nonvanishing monomial because
the value is zero. Thus the ambient gradient belongs to the
same fixed subspace inside the ambient weight space. In particular
the constant section and all but at most \(m(K)\) independent
linear combinations of the gradient sections vanish identically
on the projective closure of this image. That closure has
dimension \(d(K)\) by finiteness. If the remaining sections had
no common zero, they would give a morphism to a projective
space of dimension at most \(m(K)-1\) pulling back
\(\mathcal O(1)\) to an ample bundle. Such a morphism has finite
fibers, impossible by dimension. If \(m(K)=0\), every point
already works. Hence the projective system has a base point,
possibly on a smaller face, for every choice of coefficients.
This proves necessity without assuming that \(K\) occurs as
an exact stabilizer.

For a second check of the mechanism, when the labels are large
one can work on the affine quotient itself. Put
\(S=\{i:a_i|_K=1\}\), replace \(K\) by
\(K'=\bigcap_{i\in S}\ker a_i\), and put
\(R=\{i:a_i|_{K'}=\chi|_{K'}\}\). This leaves \(d\) unchanged,
preserves nontriviality and can only decrease \(m\). On the
coordinate subspace with coordinates outside \(S\) zero,
only partial derivatives in \(R\) can survive. For
\(|R|\le|S|\), choose an injection \(\sigma:R\to S\). At the
point with all free coordinates one, these derivative equations
have a joint solution transverse in the chosen free coordinates
for the section
\[
 \sum_{i\in R}u_i g_i\big(u_{\sigma(i)}^{b_i}-1\big),
 \qquad b_i=\operatorname{ord}_\Gamma(a_{\sigma(i)}).
\]
Here \(g_i\) is a shortest monomial in \(S\) for character
\(\chi a_i^{-1}\). All terms are available if \(d_j\ge
2|\Gamma|\) on \(J\) by (2). The Jacobian is diagonal with
entries \(b_i\). Thus the parameter image of this incidence
contains a Euclidean open, hence a dense Zariski open by
constructibility, and these solutions lift to singular zeros
by the chain rule. For empty \(R\) no equations are needed.
The projective proof removes this extra size bound entirely.

**Uniform sufficient bound.** It remains to check that \(2\rho_C\)
dominates any sum of at most \(|\Omega_C|\) fundamental weights
on each connected \(C\). For every simple root take the sum
of its coefficients in the fundamental weights and divide by
the largest of these coefficients. The required lower bound on
this ratio is \(|\Omega_C|/2\). It is automatic if
\(|\Omega_C|\le2\) since all the coefficients are nonnegative.
For \(A_\ell\) the ratio is exactly \((\ell+1)/2\), and for
\(D_\ell\) it is at least \((\ell+1)/2\) by the formulas in §5,
which also hold for even \(D\). For \(E_6\) the simple-root
coefficient sums and maxima in the numbering of §6 are
\[
     (8,11,15,21,15,8),\qquad (2,3,4,6,4,2)
\]
respectively, by inversion of the Cartan matrix. This proves
the bound, since \(d_i\ge2\) implies \(\lambda_C\ge2\rho_C\).

## 5. Removing the size bound for the root-lattice coset

Take \(M=Q\). Then \(\Gamma=\Omega_J\), the product of the full
centers. For a connected \(J\) with nontrivial \(c_J\), condition
(1) is equivalent to
\[
           \chi \text{ is trivial on every alcove vertex
                       stabilizer in }\Omega_J.                  \tag{4}
\]
In fact by the orbit count in §3 for the full vertex set,
\(m(K)-d(K)\) is one minus the number of orbits with vertex
stabilizer on which \(\chi\) is nontrivial. Taking \(K=\Omega_J\)
shows necessity for (1), and passage to subgroups gives
sufficiency. Condition (4) is necessary for smoothness without
any label bound. At a vertex violating it the value vanishes
by the twist, and all derivatives vanish since the incident
alcove walls have independent normals spanning the tangent space.

The list in Theorem A is the evaluation of (4). Here are checks
using the untwisted affine diagram actions in
[Garnier, Table 2](https://arxiv.org/pdf/2409.16483).

* In \(A_\ell\) the center rotates all \(\ell+1\) vertices freely.
* In \(B_\ell\), \(\ell\ge2\), the involution fixes a vertex
  outside the exchanged pair. In \(C_\ell\) it reverses the
  path of \(\ell+1\) vertices. It has a fixed vertex exactly
  for even \(\ell\), consistently for \(B_2=C_2\).
* In \(D_\ell\) the four outer vertices form a free orbit.
  The internal path has \(\ell-3\) vertices. For even \(\ell\)
  the middle vertex is fixed by everyone. For odd \(\ell\)
  the center is cyclic of order four and a generator exchanges
  the ends, reversing the internal path. Its square fixes the
  internal vertices. Thus exactly the characters of order at
  most two satisfy (4).
* In \(E_6,E_7\) a vertex of maximal mark is fixed by the
  whole center. The other exceptional types have trivial center.

We next prove the stronger obstruction when a further node
\(p\) has no edge to connected \(J\). If \(c_J\ne0\), consider
the proper face for \(J\cup\{p\}\), proper by connectedness
of the ambient diagram. On the \(J\)-factor choose the point
with barycentric coordinates supported equally on the orbit
of the vertex zero, zero elsewhere. That orbit is free and
transitive under \(\Omega_J\), since an alcove-preserving element
fixing zero belongs to the ordinary affine Weyl group and must
be the identity. Its invariant tangent under the wall reflections
is therefore the regular permutation representation minus the
trivial line. For the nontrivial twist the value is forced zero
and there is just one allowed derivative direction.

Vary the \(A_1\) coordinate \(t\) of node \(p\) on its simply
connected torus. The value and the \(t\)-derivative remain zero.
The sole possible derivative on the first factor is a scalar
Laurent polynomial in \(t\). The system on the two factors is
the tensor product of their systems, since both the root coset
and the polytope are products. Either all these derivatives
vanish identically, or for general coefficients the scalar
contains both extreme powers \(t^{d_p},t^{-d_p}\), by multiplying
a nonzero derivative on \(J\) by the orbit sum of the extreme
\(A_1\) weights. Since \(d_p>0\), in either case it has a
zero in \(\mathbb C^*\). This proves the obstruction with no
interpolation hypothesis. Conversely on any disconnected proper
face each component has such a remote node, so the stated
conditions make the total character trivial. These faces and
all other trivial-character faces contain the constant section
on the translated polytope and are handled by Bertini.

It remains to check that the short monomials in the sufficient
direction of §4 occur for connected faces satisfying (4).
All lengths below refer to total degree in the \(u_i\).

* In \(C_\ell\) the group has order two, so length one suffices.
  Every strict \(\lambda_J\) dominates each fundamental weight
  in the real cone order.
* In odd \(D_\ell\), \(\ell\ge5\), length three suffices. Indeed
  for \(K=1\) the bound is three, and for \(K\ne1\) it is at most
  two. In the standard numbering the coefficient of \(\alpha_j\)
  in \(\rho_J\), and the largest such coefficient among fundamental
  weights, are respectively
  \[
     \left(\tfrac{j(2\ell-j-1)}2,j\right)
             \quad (j\le\ell-2),\qquad
     \left(\tfrac{\ell(\ell-1)}4,\tfrac\ell4\right)
             \quad (j=\ell-1,\ell).
  \]
  These follow from the vector and half-spin weights in orthogonal
  coordinates. The first entry is at least three times the second.
  Thus \(\lambda_J\ge\rho_J\) suffices.
* In \(A_\ell\) length \(\ell\) suffices. The maximum coefficient
  of \(\alpha_j\) among fundamental weights is
  \(j(\ell+1-j)/(\ell+1)\), while its coefficient in \(2\rho_J\)
  is \(j(\ell+1-j)\). The singleton obstruction already makes
  \(d_i\) even for every node having a nonneighbor. Thus
  \(\lambda_J\ge2\rho_J\) unless a node of the ambient graph is
  adjacent to all others. Length one is automatic for \(A_1\).
  In ambient rank three a proper \(A_2\) containing the central
  node has labels at least \((1,2)\) up to reversal. Its
  simple-root coefficients are at least \((4/3,5/3)\), enough
  for length two. In ambient rank four the only graph with a
  universal neighbor is \(D_4\). Its proper \(A_2\)'s have the
  same bound, and the \(A_3\)'s have labels at least \((2,1,2)\)
  giving root coefficients \((5/2,3,5/2)\), enough for length
  three. There are no larger finite irreducible diagrams with
  a universal neighbor.

The cases with \(\chi|_K=1\) and \(\chi|_K\ne1\) are both covered
by these bounds. This proves Theorem A.

## 6. Checks and consequences

**All-or-none statement for existence.** In either theorem the
failure of the conditions (within the indicated size range)
also excludes an isolated dominant full-degree polynomial in
the same linear system. Indeed the parameters giving a base
point are a closed set. Project the closed incidence on the
complete toric variety times the parameter space. Thus generic
failure implies universal failure. Conversely the existence of
one base-point-free member suffices for generality.

**E8.** Here \(P=Q\). A connected subdiagram with no remote
node must contain the chain \(3,4,5,6,7\), since otherwise
it fails to reach one of the ends \(1,8\) or is disconnected.
All singletons and edges have remote nodes, so the path tests
make all labels even and all congruent modulo three. Evenness
kills the classes of even \(D\) and \(E_7\). In odd \(D\)
the spin labels agree modulo four by the three-node path
through the fork, since twice the middle label is divisible
by four. This path has a remote node, and the other weights
have order at most two. In \(E_6\) the congruence of all labels
modulo three suffices since \(2\rho_{E_6}\in Q_{E_6}\) and
the center has order three. Thus the entire test reduces to
\[
                   \sum_{b=1}^\ell b\,d_{j_b}
                       \equiv0\pmod{\ell+1}
\]
on paths \(j_1,\ldots,j_\ell\) with a remote node, as in the
[independent elementary argument](COMMON_POLYTOPE_E8.md).
In particular the \(D_7\) on nodes \(2,\ldots,8\) has spin ends
\(2,3\), and the path \(2,4,3\) has remote node \(8\).

**Why the lattice matters.** Take ambient \(A_3\), with \(J\)
the two end nodes. In the full weight lattice the half-sum
\((\alpha_1+\alpha_3)/2\) is integral, and the two separate
halves are not. Thus \(\Gamma_J\) is the diagonal group of
order two inside the two order-two centers. For a nontrivial
twist it gives \(m=2,d=0\). In a single root coset the two
centers act separately, and the subgroup acting on one
odd-labeled end gives \(m=d=1\). In particular \((5,6,4)\)
passes Theorem B with \(M=P\) on the end pair and fails for
\(M=Q\). This is only a comparison on that face.

**Independent finite arithmetic.** The following Sage Python
block checks the connected table by computing the central
pairings from inverse Cartan matrices and enumerating the
subgroups in (1), without using affine diagram permutations.
It covers all exceptional types and the classical ranks shown.
The interpolation and all-rank arguments are in §§3–5.

```python
from sage.all import CartanMatrix
from itertools import combinations

def finite_check(t, n):
    C = CartanMatrix([t, n])
    N = int(C.det())
    # Rows pair fundamental coweights with the fundamental weights.
    B = C.inverse()
    assert all(2*sum(row) >= N*max(row) for row in B.rows())
    rows = [tuple(int(N*x) % N for x in row) for row in B.rows()]
    zero = (0,) * n

    def add(x, y):
        return tuple((a+b) % N for a, b in zip(x, y))

    omega = {zero}
    for row in rows:
        for _ in range(N):
            omega.update(add(x, row) for x in tuple(omega))
    assert len(omega) == N
    # Fundamental weights and zero realize all classes in simple type.
    a = [tuple(row[i] for row in sorted(omega)) for i in range(n)]
    classes = set(a + [(0,) * N])
    assert len(classes) == N
    allowed = classes.copy()
    for k in range(2, N+1):
        if N % k:
            continue
        for rest in combinations(range(1, N), k-1):
            I = (0,) + rest
            K = {sorted(omega)[i] for i in I}
            if any(add(x,y) not in K for x in K for y in K):
                continue
            def restrict(c):
                return tuple(c[i] for i in I)
            weights = list(map(restrict, a))
            d = weights.count((0,) * k)
            for c in classes:
                if any(restrict(c)) and weights.count(restrict(c)) <= d:
                    allowed.discard(c)
    if t == "A" or (t == "C" and n % 2):
        assert allowed == classes
    elif t == "D" and n % 2:
        assert allowed == {x for x in classes if all(2*v % N == 0 for v in x)}
    else:
        assert allowed == {(0,) * N}
    if t == "D" and n % 2:
        assert all(sum(row) >= 3*max(row) for row in B.rows())

for family, lo in [("A", 1), ("B", 2), ("C", 2), ("D", 4)]:
    for rank in range(lo, 13):
        finite_check(family, rank)
for family, rank in [("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)]:
    finite_check(family, rank)
```

## 7. Removing the last size restriction for an arbitrary lattice

**Strengthening of Theorem B (project deduction).** Condition
(1) is necessary and sufficient for every strictly dominant
\(\lambda\), including labels one, for all \(Q\subseteq M
\subseteq P\). This concerns the same general-sum linear
system as in §1. We give the additional short-product argument.

Assume (1) holds on all faces. In §4 choose every monomial
in nonzero coordinates by a shortest word. For one connected
component \(C\) let \(g=|\Omega_C|\). The subgroup generated by
the available nonzero letters from \(C\), as characters of
\(\Gamma_J\), has order at most \(g\). Thus the word uses
at most \(g-1\) such letters. If the differential being
supplied also comes from \(C\), its charge is nontrivial
on \(K\). Every nonzero auxiliary letter is trivial there.
The subgroup they generate from this component then has
order at most \(g/2\), as the full component image contains
the differential charge. Counting the final letter as well
requires at most \(g/2\) in this case. Thus \(g-1\) is always
enough for a nontrivial component center. A trivial center
requires no letters. The argument is valid even if the
component images overlap in the character group.

* Order two requires just a single fundamental, dominated
  by \(\rho_C\). In E6 the order is three, and \(\rho_C\)
  dominates any two fundamentals by its inverse Cartan
  matrix. For D of rank at least five use the row formulas
  of §5, valid in both parities. For D4 a shortest word
  in the image of the Klein group uses at most two factors,
  since any generating set contains a vector space basis.
  This also bounds the count including a differential by
  the preceding paragraph. The rows of the D4 inverse
  Cartan matrix have sums at least twice the largest entry.
* A component of type \(A_\ell\) requires at most \(\ell\)
  letters. The bound from §5 applies if every label there
  is at least two. To force this inequality use a separate
  two-node test in (1).

Specifically, let \(v_i\) be the vector of simple coroot
pairings of the ambient simple root \(\alpha_i\), reduced
modulo two. Suppose there is a nonadjacent node \(j\)
with \(v_i\ne0\) and \(v_i\ne v_j\). On the two-node face
\(\{i,j\}\) every element of \(S_{\{i,j\}}\) has zero
\(i\)-coordinate in the two root cosets. Indeed neither
\(\alpha_i/2\) nor \((\alpha_i+\alpha_j)/2\) belongs to
\(P\). Thus the subgroup \(K\) acting by sign on \(i\)
alone is available, even for \(M=P\). An odd \(d_i\) gives
\(m(K)=d(K)=1\), impossible.

If \(J\) is disconnected and \(C=A_\ell\) with \(\ell\ge2\),
take any \(j\) from another component. On the nodes of \(C\)
the vector \(v_j\) vanishes and \(v_i\) is nonzero for
every \(i\in C\), since each node has a neighbor joined by
a simple edge. Thus all labels in \(C\) are even. For
connected \(J=A_\ell\), \(\ell\ge4\), one may take \(j\)
on the path itself. Every node has a nonneighbor and the
neighbor sets on such a path are all distinct. Again all
labels are even.

There remain the connected faces \(A_2,A_3\). If
\(\Gamma_J\) is proper in the center it has order at most
two, requiring at most one letter by §4. If it is the full
center, all required monomials have the class of \(\lambda_J\)
modulo \(Q_J\). Thus in each simple-root coordinate the
difference between their highest weight and \(\lambda_J\)
is integral. In \(A_2\) the coefficient in a product of
length at most two is at most \(4/3\), against at least
one for \(\lambda_J\), so no positive integral excess
occurs. In \(A_3\) the end coordinates are at most \(9/4\),
against at least \(3/2\), and the middle coordinate at
most three against at least two. A positive excess would
require the product of three copies of the middle fundamental
character. This cannot be a shortest word, since that
character has central order two. A product containing a
designated differential letter already has length at
most two. This completes the monomial check and the proof.

The argument proves the same all-or-none existence statement
of §6 in the full range of this strengthening. The test no
longer needs a size bound for regular highest vertices.
It does not classify degree loss at singular highest vertices.
