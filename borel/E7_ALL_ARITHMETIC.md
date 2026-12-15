# Arithmetic groups on all E7 torus levels

Let \(k\) be a characteristic-zero field. Work with the split
E7 trace maps for a fixed finite list of distinct nonzero
highest weights and connected split torus isogenies, using the
[geometric notation](E7_ALL_ISOGENIES.md). This note concerns
generic function fields. For each twisted entry set
\(c=\omega_7^\vee\) and choose \(z'\) using this vector as in
[the Weyl return argument](E7_ALL_MARKING.md).
Define
\[
 e=\operatorname{lcm}\left(
   \{\exp(A_i)\}_i,\quad
   \{\operatorname{ord}(c\bmod N'_i\text{ in }P^\vee/N'_i):
                  i\ \text{twisted}\}\right).
\]
Use 1 for an empty least common multiple. This is the common
order needed to define all deck operations with these choices.
In particular the power \(x\mapsto x^m\) on a twisted entry
uses \(2m\), even though translations alone have exponent \(m\).

## 1. Group and field of constants

**Theorem (project deduction).** In suitable origins the
arithmetic group on the ordered base is the ordered geometric
group extended by \(\Gamma=\operatorname{Gal}(k(\mu_e)/k)\).
A cyclotomic multiplier \(u\) acts diagonally by
\[
               \alpha_u(a)=ua,\qquad
               \alpha_u(j)=((u-1)c)\,j
\]
in additive translation notation, omitting the second formula
on central entries. Here \(u\) is a residue modulo \(e\), and
\((u-1)c\) is read modulo \(N'\). It is integral in \(Q^\vee\)
on a twisted entry since \(u\) is odd. The field of constants
of the ordered splitting field is exactly \(k(\mu_e)\).

For the unmarked simultaneous Weyl quotient require the lattices
to be Weyl stable. Add the common Weyl action
\(\alpha_w\) of [the marking theorem](E7_ALL_MARKING.md).
It commutes with \(\alpha_u\). The constants in the unmarked
splitting field are precisely
\[
                    k(\mu_e)^{\,\Gamma\cap\{1,-1\}} .
\]
The same assertion holds after pullback to the Lie target.
If the marking itself is retained the constants are \(k(\mu_e)\).
In the original problem \(e\) divides two and there is no
arithmetic enlargement on any base.

## 2. From the full doubles to all levels

The coefficient action in the displayed formulas follows by
applying Galois to the torsion points. It detects \(u\) modulo
each translation exponent and, from the action on \(j\), modulo
the order of \(c\) in \(P^\vee/N'\). The common kernel is
therefore exactly congruence to one modulo \(e\). It remains
to show that no additive correction to the translation sums
is needed. This is a separate issue from the coefficient action.

Choose origins in all central entries with product one and
lift simultaneously to the logarithmic choices used in the
marking theorem. The product identity is rational. Hence the
central translation sums stay zero. In the twisted entries
flip sums are already arithmetically zero by
[the original classification](E7_ALL_CLASSIFICATION.md), §6.
Pass to common refinements of the prescribed isogenies with
the full double powers. In Weyl-normalized origins the
[constant-sign theorem](E7_ALL_ISOGENIES_SIGN.md)
puts the vector of twisted translation sums on the doubles
in their geometric space \(B\). Reduction to
\(N/(2N+N')\) gives exactly the required assertion on the
prescribed covers. This works even if those lattices are
not Weyl stable, since the normalization was made first on
the full doubles and the origins can be lifted through the
common refinement.

Arithmetic acts on deck-labeled packets by the indicated
automorphisms followed by shifts and permutations. The
geometric theorem now removes all those shifts and permutations.
Every coefficient automorphism occurs because the ordered base
is geometrically integral. Conversely a diagonal automorphism
in the geometric group must commute with every left deck action
and fix each origin, and so is trivial. This proves the ordered
assertion including its field of constants by the geometric
and arithmetic exact sequence.

## 3. Intersection of Weyl and coefficient actions

On stable levels the same argument and the geometric marking
theorem give the generated group. In the calculation of the
constants one must divide the image of \(\Gamma\) by its
intersection with the Weyl image. Negation is always available
geometrically on the unmarked base since \(-1\in W\).
The equality \(\alpha_{-1}=\alpha_{w=-1}\) includes the
translation of \(j\).

Here is a direct lattice proof that these are the only possible
coincidences. For any stable \(N'\subset P^\vee\), take the
smallest positive \(m\) with \(m\alpha^\vee\in N'\) for one
root and hence every root. Reflection differences give
\[
                        mQ^\vee\subset N'\subset mP^\vee .
\]
These are the only two choices by index two. If every \(m=1\)
then the central entries have exponent dividing two and the
twisted entries have \(N'=Q^\vee\), so \(e\mid2\).
Otherwise choose an entry with \(m\ge2\). Equality of actions
on translations gives \(w\alpha-u\alpha\in mP^\vee\) for all
roots, identifying roots with coroots. Take \(|u|\le m/2\)
modulo \(m\), possible since the order of a root is \(m\).
For \(m\ge3\) the length is strictly below
\(m\sqrt{3/2}\), using \(\sqrt2(1+\lfloor m/2\rfloor)\).
The latter is the lower bound on nonzero lengths in \(mP^\vee\)
from the positive inverse Cartan matrix. Hence \(w=\pm1\).
For \(m=2\) both \(w\alpha-\alpha\) and \(w\alpha+\alpha\)
belong to \(2P^\vee\). Their squared lengths sum to eight,
so they cannot both have squared length at least six.
Thus \(w\) preserves each root line and is again \(\pm1\)
by connectedness. Faithfulness of the common multiplier then
proves the stated intersection. The independent marking and
the geometrically integral orbit pullback give the other cases.

## 4. Review of the constant-sign input

The [proof on the doubles](E7_ALL_ISOGENIES_SIGN.md) is a
separate argument. Here are checks of the steps where passing
to square classes could lose a constant.

* The residual total is fixed by \(W\) only **modulo** the
  geometric space. Formula (4) of the isogeny theorem identifies
  its fixed part with the radical column modulo \(J_1\).
  Testing a sum of entries annihilating \(J_1\) by
  \(\omega_7\) therefore suffices. On that sum the whole
  translation vector vanishes geometrically.
* The symmetry used at \(h=i y/s\) combines complex conjugation
  on the fourth roots with **Weyl inversion** when required.
  This combination acts trivially on the binary deck group.
  Otherwise a change of packet orientation can change the
  answer by a constant bit. Inversion exchanges orders in
  every packet, accounting for \((-1)^{p/2}\).
* For a root stretch \(v=(a/d)\theta^\vee\) the half-turn on
  leading units has order \(2d\). A primitive \(d\)-th root
  appears after the full turn, and the angular projection
  of the half-turn has order two. Dividing its multiset into
  \(r\) orbits makes \(m_v/2=dr\). Pairing the total degree
  identity with \(\theta\) shows that, besides the root
  hyperplane, every orbit contributes a multiple of eight:
  even pairings have orbit length divisible by four, and
  odd pairings require a D6 spin label. The exponent from the
  root hyperplane is \(ar\bmod 2\) after halving.
* The product of angular representatives modulo the half-turn
  descends to the adjoint D6 torus. Its rational constant is
  fixed by that Weyl group after factoring the same oriented
  linear forms, hence trivial. The two angular representatives
  of each full-turn orbit pair contribute the central element
  times a square. Since \(d\omega_7-(a+d\bmod2)(\omega_7-\alpha_1)\)
  kills the half-turn, this gives exponent \((a+d)r\bmod2\)
  from the constant. Adding the two exponents gives \(dr\),
  exactly the required correction. This treats all prime
  square classes, including two.

The calculation does not determine whether the geometric
translation space of any given twisted entry is nonzero.
That question is instead decided by the norm tests in the
isogeny theorem.
