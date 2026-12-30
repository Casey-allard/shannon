# Closing all single-coordinate removal tests at capacity

[Grid test](GRID_SUPPLY.md) · [G226](../G226.md) · [Adversarial review](../G227.md) · [Exact finite checks](../checks/keller_closure.py)

**Result.** For every fixed nonempty separated code F of length m
there are separated codes of growing length N with log rate tending
to $\log |F|/m$ that satisfy the quadratic removal inequality for
**all** one-coordinate unit translations, every fractional deletion,
and all $0.56\le s\le0.57$. A diagonal sequence therefore approaches
the actual capacity. Yet two unit changes expose a first-order failure,
and a change of magnitudes one and two gives an entirely separated
translate. These are not globally minimizing laws.

The previous grid left unprotected coordinates at the end of a
sequence of checks. We use a cube tiling to close that sequence.
This differs from [the earlier torus approach](../../../05_exact_theta_stages/stage29_grand_discovery/phase2_track_c_physics_torus/S29_C_COP_TORUS_KELLER.md):
the tiling routes changes between groups of words, with no assertion
that physical heptagons tile. The broken assumption is that every
such dependency needs an unprotected last group.

## Criterion and the eight groups

Write $W=(I+sA(C_7))^{\otimes N}$. For a code C, M words, uniform
law p and translation d let $R_{xy}=W(x+d,y)$ on C. It suffices
that R dominate a doubly stochastic matrix entrywise. Indeed for
$0\le v\le p$ put $a=Mv$. Then $E=p^TWp=1/M$ and
$$
 M^{-1}\|(1-R(1-a))_+\|_2^2\le M^{-1}\|Pa\|_2^2
 \le M^{-1}\|a\|_2^2=v^TWv/E
$$
for such a matrix P. This is exactly the [necessary global test](SUPPLY.md#how-exact-globality-detects-this-failure-on-the-main-axes).
All claims concern individual translations applied to the whole code.

Use the [eight-dimensional Keller clique](https://www.cs.cmu.edu/~mheule/Keller/)
as checked in [Clune's Lean data](https://github.com/JOSHCLUNE/Keller_reduction/blob/dc392b3da352fc1ffcfbecb1d4717d05f5faed4a/src/verified_clique.lean).
Write the eight entries of a vertex as $2x_i+f_i(x)$ with binary
color x and binary phase f. Two vertices differ by two in some
coordinate and differ in at least two coordinates. The 256 high-bit
vectors are therefore distinct and exhaust the cube. In particular

1. any distinct colors have some different bit with the same phase,
2. flipping bit i leaves its phase fixed and changes at least one
   other phase.

The checker has the derived phase table and verifies both properties
directly. No undocumented geometric assumption about tilings is used.

We will construct four equal-sized word families $B_{c,h}$ indexed
by a bit c and phase h. Within one phase their union is separated,
with disjoint color classes. For each sign and site there is a
bijection to the other color in the same phase whose difference
there is twice that sign, elsewhere 0 or ±1, with $O(\sqrt n)$
changed sites. At fixed color there is a doubly stochastic transition
to the other phase whose entries times a factor $\exp(\Omega(n^{3/4}))$
are bounded above by the cross matrix of W.

Given these properties take
$$
 C=\bigcup_{x\in\{0,1\}^8}\prod_{i=1}^8 B_{x_i,f_i(x)}.
$$
Property 1 gives separation across products. For a unit shift in
group i flip bit i. On that group use the signed bijection, at
cost at worst $s^{O(\sqrt n)}$ in the translated kernel. In each
changed phase use the cross transition and elsewhere the identity.
This permutes equally sized products and uses doubly stochastic
matrices within matched products. Property 2 supplies at least one
exponential gain, paying the cost uniformly. Thus R dominates the
resulting transition on **every** axis, once the four families are
built.

## Eight-symbol markers

All arithmetic here is modulo seven. Take H with the four identity
columns followed by the columns 1024, 6314, 0522, 3325 (digits top
to bottom). Let $S=H\{0,±1\}^8$ and use four-vectors
$t=6542$, $q=0333$, $r=1000$. The checker exhausts 6561 inputs:

* Only zero maps to zero. Neither t nor $q,q±t$ lies in S.
* $r,r-q,r±t$ lie in S.
* $±t-σH_j\in S$ for each column j and each sign σ.

A marker stores every word with syndrome $a+bt$, where a is its
offset and b a free bit. For fixed offset this union is separated.
Between bits a signed contact at any desired marker site j is a
bijection: translate by $σe_j+z$ where $Hz=(1-2b)t-σH_j$ and z
is ternary. Its j entry is necessarily $2σ$ because the syndrome
of the difference is outside S. Other entries are ternary.
Whenever a change of syndrome is in S, a fixed ternary translation
also bijects the corresponding cosets.

Encode a raw check value in $\mathbb Z_7$ by a marker for each
unordered pair of far residues (distances two and three). Orient
each pair once. Use offsets 0 and q for the two endpoints and r
for all other values. A far change separates on its own marker
regardless of bits. A change of 0 or ±1 is attainable by ternary
translations preserving all bits, since the offset changes are
among $0,±r,±(r-q)$.

## Building the four families

Let n be a multiple of m. Put $l=\lceil n^{3/4}\rceil$,
$p=\lceil n^{2/3}\rceil$ (here p is a length), and
$K=\lceil\sqrt{n+1760l+2p}\rceil$. The body has $K^2$ actual
sites, including zero padding before adding offsets.

* For the first n sites choose a subset of $F^{n/m}$ with block
  distance greater than $2K$. Greedy deletion loses only a factor
  $\exp(O_F(K\log n))$ by the block ball bound.
* In phase 0 use all tails in $A^l$, in phase 1 all in $B^l$,
  from [Supply](SUPPLY.md#two-tails-with-many-contacts).
  Recall equal size, separation and a regular relation of degree
  $J^l$ in both directions, changing every tail letter by one
  step with $J(14/25)^{1760}>9$.
* Append two p-site tags. In phase h only tag h is active, with
  values ±1, the other identically zero. Assign active tags to
  tails so any two distinct tails within Hamming distance $2K$
  have tags at Hamming distance greater than $2K$. Greedily each
  tail has at most $\exp(O(K\log n))$ such predecessors, and
  each excludes at most $\exp(O(K\log n))$ possible tags.
  Their product is below $2^p$ eventually. Tags can repeat on
  far tails. Across phases all tag differences are ternary.
* Pad to the square. Within each phase two distinct initial bodies
  now have **more than** $2K$ separating sites: each different
  outer block separates somewhere, each different tail symbol
  within a phase separates, and opposite signs on the active
  tag separate.

Use every pair $u,v\in\mathbb Z_7^K$ and add $u_i+v_j$ to the
body at cell (i,j). The raw checks as in [Grid](GRID_SUPPLY.md)
are the entries of u,v, linear tests on each vector, and
$g=3(\sum u+\sum v)$ and $\sum u-\sum v$. Specifically each
vector gets $8K$ tests with ternary coefficients detecting all
ternary differences of support at least two. Existence follows
from the previously checked union bound $7^K(7/9)^{8K}<1$.
Only the markers encoding the checks are transmitted, never
the raw checks. Append one extra marker with offset $gr$.
Allow all bit strings on these markers of parity c, with all
coset members independently. This defines $B_{c,h}$.

**Separation and counting.** Within a phase, if the ordinary
markers are mutually confusable, all raw checks are confusable.
The copies and linear tests leave at most one unit difference
in each of u and v. The two sums exclude a lone difference and
opposite signs. Thus the states coincide or differ by a signed
row and column step. Such a step affects at most $2K-1$ cells,
so distinct initial bodies still separate. Equal initial bodies
with a step separate at the intersection. At identical state and
body the marker offsets are fixed, so marker separation gives
identical bits and words in the absence of a separator.
Consequently there is no multiplicity. The phase sizes agree,
the parity halves are equal, and each family has log size
$(n/m)\log |F|+o(n)$ as all choices beyond the outer code add
only $O(l+K)$ to log size. Each group has length $n+o(n)$.

**Color change at fixed phase.** For a marker site flip its marker
bit by the signed contact translation, holding everything else.
For a body site (i,j) increment $u_i,v_j$ by the desired sign σ.
It gives $2σ$ at the target, ternary differences elsewhere and
changes g by $-σ$. Preserve all ordinary bits and translate their
cosets by ternary vectors. Flip the extra bit, possible by
$±r±t\in S$. For every pair of source and target syndromes use
one fixed translation. Both rules are bijective since the state
and bit changes are invertible and every fiber uses translations.
Only $O(K)$ sites change. This proof also handles single shifts
of magnitude 2 or 3: the residual at the target is still ternary.

**Phase change at fixed color.** Preserve the outer codeword,
grid, bits and all markers. Use the uniform regular relation on
tails and change tags as specified. This transition is doubly
stochastic, and on each of its positive entries the ratio of
kernel to transition weight is
$$
 J^l s^{1760l+2p}>9^l(14/25)^{2p}
$$
where the strict inequality uses the integer tail margin.
The logarithm is $\Omega(l)$, as required.

## Where the construction fails

In one group perturb only the extra marker. If a codeword can
contribute to the field there, its color vector must be unchanged
or a Keller witness for a differing bit with unchanged phase must
occur in this very group. In either case this group's phase agrees.
The untouched ordinary checks and body therefore force the same
grid, initial body and ordinary markers by the separation argument.
Only the extra bit and its coset member can still vary here.

* Add $e_2+2e_7$ within this marker (one-based indices). The syndrome
  change is $-q$. Neither the original nor flipped bit can supply
  a confusable word since $q,q±t$ are holes. The whole translated
  code is separated from the original. Doubling this family has
  vanishing log-rate effect. No finite optimum is claimed.
* For an original extra bit zero, add $-e_1-e_4$ instead. Its
  syndrome D satisfies $D-t\notin S$. The bit cannot flip, so
  the color vector is unchanged and every other group is fixed.
  The only ternary preimages of D have weights 2 and 7. The
  normalized field is exactly $s^2+s^7<1$. Thus two unit changes
  already fail with no deletion. A sufficiently small transfer
  of probability to that site strictly decreases energy.

This separates one-site from two-site tests on these codes. It does
not establish that all near-capacity codes have such a pair, or
that the conclusion persists at small positive mismatch. The
pentagon diagonal and keyed codes pass all removal tests at their
threshold by the PSD bound. No statement about cube cliques or
this seven-letter syndrome map is required for general graph
controls. Neither capacity endpoint changes.
