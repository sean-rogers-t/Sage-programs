# A degree-27 marking curve controls the E6 packet fields

## 1. A curve statement for every highest weight

Use the trace-normalized irreducible Springer–Cayley maps on a
simply connected complex group of type E6, with any finite list
of distinct nonzero dominant integral highest weights. Take a
**general affine line in the Lie algebra**, \(x=a+s b\).
The splitting field of the inverse sets with one common Cartan
marking has geometric group
\(G=\Gamma\times W\), in the [notation of the classification](E6_ALL_CLASSIFICATION.md).
For \(H\le G\) let \(X_H\) be the smooth projective curve of
its fixed field over this parameter line. Gonality below means
the least degree of a nonconstant rational function over the
algebraically closed ground field.

**Theorem (project deduction).** The degree-27 minuscule marking
curve has genus 190 and gonality exactly 25. If the projection of
\(H\) on **any one** packet permutation group is intransitive, then
\[
                          \operatorname{gon}(X_H)\ge25 .
\]
No minimum degree of the representation and no regularity of
its highest weight are required. The torus of a packet has
character lattice \(Q+\mathbb Z\lambda\). The unmarked inverse
points are the ones on the simply connected group, so triple
packets are retained.

In particular such a subgroup cannot contain the geometric group
after a base change from a curve of gonality at most 24. Indeed a
map of the new curve to \(X_H\) would result. Over a number field
there are only finitely many points of degrees through 12 on
each such \(X_H\). This follows by the usual Frey argument with
Mordell–Lang. Infinitely many points of a fixed degree \(d\)
would give two degree-\(d\) divisors whose sum moves, as in
[the interpolation proof](E6_ALL_INTERPOLATION.md), §2, giving
gonality at most \(2d\). The [arithmetic application](E6_ALL_LIE_DEGREES.md)
handles subgroups that remain transitive.

## 2. The minuscule marking curve

Write \(h\) for a Cartan marking of \(x\), \(w=\omega_1\) and
\(q=w(h)\) on the quotient \(C\) by the stabilizer \(W_w\)
of that weight in the Weyl marking cover. The opposite orbit
gives the same quotient up to conjugation. The field is
\(\mathbb C(s,q)\), since the 27 weight values are generically
distinct. This is the spectral curve defined by the characteristic
polynomial of the Lie element in the 27, with normalization
understood. Put \(f:C\to\mathbb P^1\) for the degree-27 map.

The orbit action is primitive. For example the other 26 weights
have orbits of sizes 10 and 16 under the D5 stabilizer. A block
containing \(w\) would have to have size among \(1,11,17,27\)
and divide 27. These sizes and further root data can be checked
by [the finite calculation](tools/check_e6_all_spectral.py).
There are 72 simple intersections with the Lie discriminant
and no marking ramification at infinity. Each reflection
exchanges six pairs by the 27-weight list. Riemann–Hurwitz
gives \(2g-2=72\cdot6-54=378\).

In fact the canonical bundle of \(C\) is \(f^*\mathcal O(14)\).
The polynomial
\[
             D_w(h)=\prod_{\alpha:\ (w,\alpha)=1}\alpha(h)
\]
has 16 factors and is \(W_w\)-invariant. On \(C\) it vanishes
at exactly the ramification points, each simply, since the
reflection interchanges the two sheets precisely for a root
with nonzero pairing. The marking local parameter is the
root value. At infinity its pole is of order 16 at each
point by generality. Thus \(ds/D_w\) has divisor exactly 14
times the fiber over infinity. In particular all polynomials
in \(s,q\) of ordinary degree at most 14, multiplied by this
differential, are canonical sections.

The plane map \([1:s:q]\) is given by a base-point-free
subspace of \(f^*\mathcal O(1)\), of degree 27. It is birational.
No point has inverse image of length more than two, and the
map is immersive. To see this, at infinity the slopes are
distinct, and at an unramified point \(s\) is a parameter.
At a ramification point \(s=s_0+t^2\) and \(q\) has a nonzero
linear coefficient in \(t\), since this weight pairs nontrivially
with the reflecting root. Three distinct weights cannot be
collinear, by their equal Euclidean norm. Thus equality of
three weight values imposes two independent linear conditions.
The finite quotient carries these exceptional sets into
codimension two, and a general Lie line misses their inverse
images. One can see the codimension by regular submersion on
the regular locus and the codimension of the nonregular locus,
or by taking the corresponding closed proper conditions on
each divisor. The Lie pullback of any irreducible quotient
divisor is irreducible and dominant over that divisor as in
[the Lie comparison](E6_ALL_ARITHMETIC.md), §5. Finally there
**are** points with two distinct preimages. Take a pair whose
difference is not a root direction, for example a pair at
squared distance four. Its equality hyperplane gives a divisor
distinct from the reflection discriminant, and a general line
meets its Lie pullback off the latter. Projection from such a
plane point gives a pencil of degree 25.

For the converse, suppose there is a pencil of minimum degree
\(k\le24\), and let \(D\) be a general fiber. Its points have
distinct \(s\)-coordinates. Indeed the field generated by the
pencil and \(s\) is the whole function field, by primitivity
of \(f\) and \(k<27\). The canonical evaluations at \(D\)
are dependent by Riemann–Roch.

A set of at most 24 distinct plane points imposing dependent
conditions on polynomials of degree at most 14 has at least
16 collinear. Here is an elementary version. Otherwise, to
separate one point \(x\), group the others by their lines
through \(x\). There are at most 23 others and the largest
group has size at most 14. Pair points of different groups
and leave singles so there are at most 14 pairs or singles
in total. This uses the elementary minimum
\(\max(\lceil n/2\rceil,\max n_i)\), by pairing across largest
groups, for \(n\) objects in groups of sizes \(n_i\).
The joining lines of the pairs, and one suitable line through
each single, miss \(x\). Their product separates it.

In our situation all of \(D\) must therefore be collinear.
Indeed any point outside the line containing at least 16
points can be separated by multiplying its equation by at
most seven further line equations, hence has coefficient zero
in any canonical dependence. A proper subset of \(D\) with
dependent canonical evaluations would itself move by
Riemann–Roch, contradicting minimality of \(k\).
The lines through these varying fibers leave a residual
divisor of degree \(27-k\) in a fixed linear system. Since
\(16\le k\le24\), this degree is less than \(k\), so that
divisor is fixed. Two different lines of the family would
have common inverse image of length at least \(27-k\ge3\),
impossible by the plane calculation. This proves gonality 25.

## 3. A marking quotient in a limit

Use the [scaling valuation argument](HIGHEST_LINE_PULLBACK_AUDIT.md),
§2, now for the general affine Lie line. Here are the details
needed for this family. First work with the geometric generic
line and independent \(a,b\), embedded in a valued constant
field by replacing them with \(t^{-1}a_0,t^{-1}b_0\) where
\(a_0,b_0\) are independent over the field of definition.
For instance work over the algebraic closure of \(k_0((t))\)
with algebraically closed residue field \(k_0\) containing
these general constants. Normalize \(\operatorname{ord}t=1\)
and choose a prolongation of the Gauss valuation in \(s\) to the
joint splitting field. Its decomposition group \(D\) projects
onto \(W\) since the marking after rescaling is exactly the
ordinary marking of \(a_0+s b_0\). This marking already has
full degree in residue. Write \(h=t^{-1}h_0\) for the marked
Cartan target.

Color each packet in the chosen intransitive entry by the
orders of its torus characters in this marking. The vector
is nonzero since the target has a pole, while all torus
characters being units would imply the gradient is bounded.
The decomposition group transports the colors by the Weyl
action. This follows by applying each valuation-preserving
automorphism to the character evaluations and undoing its
change of marking.

Some minuscule color orbit of size 27 occurs, with one common
positive multiplicity \(b_0'\) per color. Indeed delete an
end 1 or 6 leaving an active node in the connected remainder.
The facet normal \(v\) is a positive multiple of that minuscule
weight. With primitive normal in the effective lattice and height
\(h_v\), the leading face gradient has an étale inverse at a
general vector by positivity of its second moment and affine
spanning. The residue direction \(h_0\) is general. The
implicit function theorem with \(t^{1/h_v}\) gives a packet
of order \(-v/h_v\). The full Weyl projection supplies the
orbit. Other packets are unrestricted.

Let \(I\) be an invariant subset of the projected subgroup,
with \(1\le k=|I|\le p/2\) after taking complements. A conjugate
\(J\) of \(H\) can be chosen whose invariant set of that size
uses **one uniquely most frequent** minuscule color within
the specified 27. Use \(\min(b_0',k)\) copies of one color and
at most \(b_0'-1\) copies of each of the other 26. For \(k>b_0'\)
the remaining capacity is \(p-b_0'-26\ge k-b_0'\) since
\(p\ge162\). This works also with \(b_0'=1\). Full symmetric
packet action realizes the required conjugation.

Thus \(\operatorname{pr}_W(D\cap J)\) fixes this particular
color. The residue field of the fixed field by \(J\) contains
the corresponding minuscule marking field. Indeed the residue
of the fixed field contains the invariants of the decomposition
group \(D\cap J\) on the residue of the splitting field.
For a direct lift use weak approximation at the finitely many
conjugate valuations and average, as in the cited scaling
argument. The curve for \(J\) is isomorphic to \(X_H\).

## 4. Why this proves a gonality bound

We include the specialization argument to distinguish a bound
on gonality from one on genus. Descend the curve, any proposed
degree-\(k\) pencil, and lifts of generators of the minuscule
residue field to a finite extension of \(k_0((t))\), with
further finite extension for [semistable reduction](https://stacks.math.columbia.edu/tag/0E8C).
Resolve the map \(s\) on the regular model by point blowups.
The chosen valuation must now have center at a generic point
of the special fiber, since \(s\) has transcendental residue.
Its residue is the function field of the corresponding
component. That field contains the minuscule marking field by
the chosen lifts. Any component introduced by the blowups is
rational, which is impossible here. We thus have a component
of the reduced semistable fiber, with multiplicity one.

A minimal pencil on the generic curve gives a nonconstant
function of no larger degree on the normalization of this
particular component. To see it, let \(u\) be the pencil,
normalize the component valuation to have uniformizer \(\pi\)
in the base, and subtract constants and divide by powers
of \(\pi\) until the residue of \(u\) is nonconstant. The
process terminates. Otherwise the subtracted series converges
to a constant in the complete base field and the original
function equals that constant by separation of the valuation.
After this affine change the valuation restricts to the Gauss
valuation in \(u\), by transcendence of its residue. The
degree of the residue extension is at most the degree of the
function by the valuation degree inequality. This proves the
claim without assuming that an initially chosen pencil is
nonconstant on every component in one fixed coordinate.

Gonality cannot decrease on taking a finite cover of curves.
Given a function upstairs, choose a scalar so the norm of
its difference with that scalar is nonconstant. Such a choice
exists since the characteristic polynomial cannot have all
constant coefficients for a nonconstant function. Its pole
degree downstairs is bounded by the original pole degree, by
the order formula for a norm. Applying this to the inclusion
of the minuscule field proves \(k\ge25\).

Finally this bound holds on an ordinary nonempty Zariski open
of lines. Spread the smooth projective models and their finite
group actions as in the scaling argument. The locus carrying
a \(g^1_k\) is closed in a smooth projective family by the
proper relative Picard space and the closed condition
\(h^0\ge2\). Equivalently use the proper relative degree-\(k\)
symmetric product with the same section condition on its
universal divisor. Only finitely many subgroups and degrees
are needed. This proves the stated uniformity for a fixed list.
