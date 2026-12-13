# One branch hypersurface inside the 52-dimensional Lie algebra

Let \(G\) be the simple group of type F4 over \(\mathbb C\)
and \(\mathfrak g\) its Lie algebra. Use **the actual maps**
\(\theta_\lambda:G\to\mathfrak g\) of
[Kostant and Michor](https://arxiv.org/abs/math/0109066) with
the trace convention of [Rogers](https://arxiv.org/abs/1701.01538).
Let \(B_\lambda\) be the reduced nonconical branch of the
trace-normalized map on the Cartan \(\mathfrak t\). Set
\[
       \mathcal B_\lambda=
           \overline{\operatorname{Ad}(G) B_\lambda}
             \subset\mathfrak g .
\]

**Theorem.** For every nontrivial irreducible the hypersurface
\(\mathcal B_\lambda\) is the only nonconical divisorial branch
of the geometric inverse problem on \(\mathfrak g\). If \(L\)
is an invertible affine transformation of \(\mathfrak g\), then
\[
       L\mathcal B_\lambda=\mathcal B_\mu
       \quad\Longleftrightarrow\quad
       \lambda=\mu,\qquad L\in\{\pm\operatorname{Ad}(g):g\in G\}.
       \tag{1}
\]
Thus this single reduced hypersurface determines the adjoint
group as the identity component of its affine stabilizer.
The minus sign is necessary. It is induced by inversion in
the group and is not an automorphism of the nonabelian Lie algebra.

**Joint version.** For a finite list of \(L_i\theta_{\lambda_i}\)
on a common Lie algebra target, with arbitrary invertible affine
\(L_i\), the geometric inverse group is the direct product of
the \(S_{N_{\lambda_i}}\), identifying only entries with equal
highest weight and equal coset
\(L_i(\pm\operatorname{Ad}G)\). Each identified collection acts
diagonally by the indicated identifications.

These are deductions from the [classification](F4_CLASSIFICATION_SESSION.md),
the [complex scale comparison](F4_JOINT_REVIEW.md) and the
**finiteness** argument in
[§1 of the Cartan calculation](F4_AFFINE_RIGIDITY.md). The
interchange of short and long directions in the Cartan proof
is not required here. An input from the literature concerning
all invariant functions is described below. The assertion
about one hypersurface needs an additional step.

## 1. Locating the branch

Over the regular semisimple open, make the finite étale base
change
\[
        G/T\times\mathfrak t_{\rm rs}\longrightarrow
        \mathfrak g_{\rm rs},\qquad
        (gT,h)\longmapsto\operatorname{Ad}(g)h.
\]
The inverse family pulls back to the product of \(G/T\) with
the ordered Cartan family. In fact any inverse centralizes its
target. Over the marked open its centralizer condition places
it in \(gTg^{-1}\), also scheme-theoretically by the smooth
centralizer there. Conjugation back to \(T\) is independent
of the representative. Conversely this construction recovers
every inverse. The same argument gives
\[
    \mathcal B_\lambda\cap\mathfrak t_{\rm rs}
                       = B_\lambda\cap\mathfrak t_{\rm rs}
\]
since \(B_\lambda\) is Weyl invariant and finite étale descent
on the regular semisimple open preserves closed sets and their
reduced local equations. This open meets \(B_\lambda\) densely,
since root hyperplanes are cones.

The marked product proves the asserted dimension and local
branch behavior. Its closure is irreducible. All other
possible divisorial contributions over that open come from
[linear escape hyperplanes](LOGARITHMIC_GRADIENT_NONPROPER_THEOREM.md)
on the Cartan, hence have conical closures. The complement
of the regular semisimple open is itself invariant under
nonzero scalar multiplication, so all its irreducible
divisorial components are cones too. The marked meridian
of odd sign gives one of the same sign downstairs by local
étaleness. The lack of a cone structure on \(B_\lambda\)
also holds on \(\mathcal B_\lambda\) by the displayed restriction.

## 2. A general tangent argument

Let \(\mathfrak a\) be any complex simple Lie algebra, \(A\)
its adjoint group, \(\mathfrak h\) a Cartan subalgebra.
Let \(B\subset\mathfrak h\) be a reduced Weyl-stable
hypersurface with regular semisimple points dense and
**finite linear stabilizer**. Put \(\mathcal B=\overline{AB}\).
Then
\[
              \operatorname{Stab}_{GL(\mathfrak a)}
                         (\mathcal B)^\circ=A .
              \tag{2}
\]
The same proof works with zero infinitesimal linear stabilizer.
For a tangent endomorphism \(D\) of this stabilizer at the
identity and a general \(x\in B\), split
\(\mathfrak a=\mathfrak h\oplus[\mathfrak a,x]\).
The projection is the Killing projection \(p_{\mathfrak h}\)
and is independent of regular \(x\) there. The tangent space to
\(\mathcal B\) at \(x\) is
\(T_x B\oplus[\mathfrak a,x]\) by §1. Thus the linear field
of \(p_{\mathfrak h}D|_{\mathfrak h}\) is tangent to the
hypersurface \(B\) on the smooth dense part of each component.
For a reduced defining polynomial, its derivative along that
field is divisible by it and has no larger degree. So the field
is an infinitesimal linear symmetry, hence zero. By conjugation
this holds for every Cartan. In particular
\[
        D x\in [\mathfrak a,x]\quad
             \text{for every regular semisimple } x .
             \tag{3}
\]

**Published route.** Every invariant polynomial has zero
derivative along \(D\) on this dense set and therefore everywhere.
Hence \(\exp(tD)\) fixes all invariant polynomials. The adjoint
case of [Schwarz, Proposition 2.1 and its proof](https://arxiv.org/pdf/0708.2890#page=1),
using Dixmier, gives \(D\in\operatorname{ad}\mathfrak a\).
Conversely \(A\) preserves \(\mathcal B\), proving (2).
The extra step here is obtaining (3) from one hypersurface.

**Independent root proof.** For a direct verification let
\(b(x,y)=(D x,y)\) with the Killing form. It vanishes on
each pair from the same Cartan. Thus \(D\) is skew by density
and polarization. The space of such \(D\)'s is invariant under
\(A\), contains all inner derivations and is closed under
commutators with them. Fix \(\mathfrak h\). Differentiating
\(b\) on the two conjugated Cartan entries by a root vector
\(e_\alpha\) gives
\[
           \alpha(h)b(e_\alpha,k)=
                   \alpha(k)b(e_\alpha,h).
\]
Thus the root components of \(D h\) are multiples of their
respective roots evaluated on \(h\). Subtracting one inner
derivation with these coefficients makes \(D\mathfrak h=0\).

For this adjusted \(D\), differentiate the Cartan pair twice
by \(e_\alpha,e_\beta\). The terms with an unchanged Cartan
entry vanish. What remains is
\[
    \big(\alpha(h)\beta(k)-\beta(h)\alpha(k)\big)
                  b(e_\alpha,e_\beta)=0 .
\]
Hence \(D e_\alpha=d_\alpha e_\alpha\) and
\(d_{-\alpha}=-d_\alpha\). For every root \(\gamma\) the operator
\[
         [D,\operatorname{ad}e_\gamma]
                       -d_\gamma\operatorname{ad}e_\gamma
\]
also has the Cartan-pair property and vanishes on the fixed
Cartan, so it too is diagonal. But its nonzero entries could
only change weights by \(\gamma\), so it is zero. This gives
\(d_{\alpha+\gamma}=d_\alpha+d_\gamma\) whenever the sum is
a root. By induction from the simples it is evaluation at
one Cartan element. Thus the adjusted \(D\) and the original
one are inner, confirming (2).

## 3. Recovering the representation and the joint action

For F4, \(B_\lambda\) has finite linear stabilizer by the
Cartan calculation. Its adjoint saturation is invariant by
negation and by \(A=\operatorname{Ad}G\). There is no nonzero
translation preserving it, because the resulting lines of
translations would span the irreducible adjoint representation.
Hence zero is its unique center of symmetry, forcing every
affine equivalence to be linear. Such an equivalence normalizes
\(A\) by (2). Its conjugation on \(\operatorname{ad}\mathfrak g\)
induces a Lie automorphism of \(\mathfrak g\), inner since
the F4 Dynkin diagram has no automorphism preserving root
lengths. Removing that inner automorphism leaves a scalar by
irreducibility. Restriction to the regular Cartan and closure,
followed by the complex scale comparison, now force equal
highest weights and scalar \(\pm1\). The converse follows
from equivariance and self-duality, proving (1).

For the joint claim, none of the selected hypersurfaces
can be an affine transform of a cone. A cone has a center
of symmetry, and if carried to \(\mathcal B_\lambda\) its
center must be sent to zero, contradicting nonconicality.
Thus in the common finite étale problem the odd meridian
of each selected hypersurface is trivial in every genuinely
distinct problem. As in [the Cartan proof](F4_AFFINE_RIGIDITY.md),
the individual symmetric projections and independent signs
give exactly their direct product. In identified problems the
inverses correspond by conjugation and possibly inversion,
since \(\theta_\lambda(x^{-1})=-\theta_\lambda(x)\) on the
dense semisimple open and hence everywhere. This proves the
joint version on **group elements**, without quotienting by
conjugacy.
