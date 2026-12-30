# Exponential loss for single-valued reverse simulation

[Whole cosets](BLOCK_EXTRACTION.md) lift a code on the
quotients to physical words. To go backwards, one could assign
physical representatives to quotient labels and pull back an
arbitrary physical code after translating it. Unlike the
[exact cube analysis](DIAGONAL.md), allow an arbitrary joint
assignment on a subset, with no requirement that its image
projects back to its argument. We prove exponential loss for
this approach even with a positive density of ordinary spectator
letters. This is a statement about universal conversion. It
does not preclude a direct code or a conversion tailored to
a particular independent set.

Let X denote the m quotient coordinates (any mixture of
$Q_{22},Q_{26}$), S the k ordinary heptagon coordinates,
$n=3m+k$ and $M=49^m7^k$. Use $T=\vartheta(C_7)$ and
$t=T^3/7$. A domain of pairs $(S,X)$ is mapped to physical
words Y in n coordinates. Whenever two distinct labels in
the domain are confusable, their images must be **distinct
and confusable**. No condition on other pairs is imposed.

**Claim.** For every fixed $\rho>0$ and $m\ge\rho n$ there
is a constant $c_\rho>0$ such that the domain has size at
most $M\exp(-c_\rho n)$ for all sufficiently large n.

## Two entropy constraints

Assume otherwise along a sequence, and choose a uniform domain
label with entropy $\log M-o(n)$. All logarithms are natural.
For **any** law on this domain, including posteriors below,
$$
 \sum_i|\mathbb E\exp(2\pi iY_i/7)|^2\le
 C_0(\log M-H(S,X)). \tag{1}
$$
To see this, represent the labels by unit vectors orthogonal on
distinct nonconfusable pairs, with squared overlap $T^{-k}t^{-m}$
with a fixed unit handle. Use the unit-diagonal positive kernels
$I+uA_{C_7}$ and their line sums from [Melody](MELODY.md),
$u=1/(2\cos(\pi/7))$. The normalized sum of the Gram vectors
is the handle by constant row sum.

For each physical position independently choose unit vectors
orthogonal at **adjacent** letters, with squared handle overlaps
$p_j$. At the symmetric optimum $p_j=p_*=T/7$. For any real
mean-zero vector h on the seven letters of norm at most one
we may take
$$
 p_j=p_*+\epsilon h_j+O(\epsilon^2)
$$
uniformly for small $\epsilon$. Indeed use vectors
$(\sqrt{p_j},\sqrt{1-p_j}\cos\phi_j,\sqrt{1-p_j}\sin\phi_j)$
and increments $\arccos(-\sqrt{p_jp_{j+1}/((1-p_j)(1-p_{j+1}))})$.
Their sum at the symmetric point is $6\pi$. Its derivative is
a nonzero multiple of the sum of the perturbations. Add a
common scalar correction by the implicit function theorem to
keep the sum fixed. Smoothness on a compact neighborhood gives
the uniform error.

Tensoring label and physical vectors gives orthonormal vectors
over the domain by the mapping condition. Bessel bounds the
sum of their squared handle overlaps by one. The constant
overlap at symmetry is $T^{-k}t^{-m}p_*^n=1/M$.
Thus the mean log gain over symmetry is at most
$\log M-H(S,X)$ by the entropy inequality. In each position
take a first cosine phased to give expectation equal to the
modulus in (1), scaled to norm at most one, and take its
perturbation size a sufficiently small constant times that
modulus. The linear gain minus the uniform quadratic error
proves (1).

The second constraint for the original uniform law is
$$
 H(Y\mid S)\ge m\log(49/t)-o(n).
 \tag{2}
$$
Indeed for fixed S and Y the possible X form a separated set
of size at most $t^m$ by the same label vectors. Subtract
this entropy bound from $H(X\mid S)$.

## Weak harmonic observations

Take B to be the noisy labels from [Edge entropy](EDGE_ENTROPY.md),
using independent fair zero-one increments on the n underlying
coordinates. Each conditional label support given B is a clique:
differences of the increments are ternary. Consequently the
conditional values of each $Y_i$ lie on a single edge or point,
and the squared modulus of their first harmonic is at least
$\eta=\cos^2(\pi/7)$.

Choose a uniform independent random order of physical positions.
Observe the first $l=\lfloor\lambda n\rfloor$ positions, where
$0<\lambda<1/2$ and $\lambda\log7<\rho\log(49/t)/4$.
All informations below condition on the order and average over
it. Write U for the l noisy readings, independent of B given
the label, with channel
$$
 \Pr(U_i=j\mid Y_i=y)=
 (1+\epsilon\cos(2\pi(j-y)/7))/7 .
$$
For any prior on y the deficit of a reading from uniform is
$\epsilon^2|\mathbb E e^{2\pi i y/7}|^2/4+O(\epsilon^3)$
uniformly by Taylor expansion. Put $d=\epsilon^2/4$.
In particular $I(U;S,X)\le l(d+O(\epsilon^3))$.

Before each reading the expected posterior deficit of the label
is at most $o(n)+l(d+O(\epsilon^3))$. The next position is
uniform among the remaining ones given the past order and
readings. By (1) its mean squared harmonic is $o(1)+O(d)$.
The chain rule gives
$$
 I(U;B)\ge l d(\eta-O(\epsilon)-o(1)).
 \tag{3}
$$
Indeed the entropy of U is within $ld(O(\epsilon)+o(1))$
of $l\log7$, whereas given B the one-reading deficits are
each at least $d(\eta-O(\epsilon))$. Future order entries
carry no information about the label given the past.

Even after revealing S and earlier readings, the average
entropy of the next physical symbol is bounded below by
a fixed positive constant. By (2) the full word retains at
least $m\log(49/t)-o(n)-l\log7$ entropy, and deleting the
previously queried positions costs at most another $l\log7$.
Use subadditivity on the remaining coordinates and random
order. On a finite alphabet a law with unit first-harmonic
modulus is a point mass. Compactness (or averaging separately
above and below half the entropy lower bound) bounds the
average squared modulus away from one. Thus for some
$c>0$ independent of small $\epsilon$,
$$
 I(U;X\mid S)\ge l d(c-O(\epsilon)). \tag{4}
$$
Here the conditional entropy given S and X uses determinism
of Y and independent reading noise.

Apply the mixed contraction of Edge entropy to the label
law given U, then average. In detail the sign matters here:
$$
 I(U;B)=\mathbb E_U D(B\mid U)-D(B)\le\mathbb E_U D(B\mid U).
$$
Also $\mathbb E_U D(S\mid U)=D(S)+I(U;S)$ and
$\mathbb E_{S,U} D(X\mid S,U)=\mathbb E_S D(X\mid S)+I(U;X\mid S)$.
This uses a uniform reference throughout. The two prior
deficits sum to $o(n)$, so
$$
 I(U;B)\le o(n)+\eta I(U;S,X)
                -(\eta-\beta)I(U;X\mid S).
$$
Together with (3) and (4) this is impossible for sufficiently
small fixed $\epsilon>0$ followed by large n, since $\beta<\eta$.
This proves the claim.

## What this rules out

For a fixed such map and an arbitrary physical code C, the
preimage of a uniform translate of C is independent. Its
expected size is exactly $|\mathrm{domain}|\,|C|/7^n$.
To reproduce $|C|/7^m$ in expectation at root rate one needs
domain size $Me^{-o(n)}$. The claim rules this out even when
the domain is chosen jointly across blocks. It does not bound
the best translate for a given C.

More generally take a set of occurrences $(S,X,Y)$ in which
distinct occurrences with confusable labels have distinct
confusable images, allowing repeated labels. These are exactly
the independent sets in
$$
 \left(C_7^{\boxtimes k}\boxtimes
        Q_{22}^{\boxtimes a}\boxtimes Q_{26}^{\boxtimes b}\right)
     \boxtimes\overline{C_7^{\boxtimes n}},\qquad a+b=m.
$$
This is the [diagonal](DIAGONAL.md) comparison with complement
taken after the physical power. Picking one occurrence per label
shows that a set of size $Me^{-o(n)}$ requires exponentially
many images per occupied label on average. Under the uniform
occurrence law $H(Y\mid S,X)\ge c_\rho n-o(n)$ since the number
of occupied labels is at most $Me^{-c_\rho n}$.
Each fiber is in an edge cube. The noisy report B is still
almost uniform in entropy: it has entropy at least
$H(S,X,Y)+n\log2-n\log2$ since increments project injectively
and each report admits at most $2^n$ occurrences. But the
label entropy can now lose a linear term. Replacing it by
the report entropy in the last contraction argument would be
invalid.

This difference matters even for genuine codes: if a full
occurrence family exists at that rate, a translated physical
code can still be pulled back using all occurrences, since
two occurrences with equal label cannot both be selected.
A strict bound for single-valued maps alone does not give
a strict bound on that comparison or on Shannon capacity.

## Controls

Ordinary coordinates only give the identity map. The strict
step requires the three nonzero coefficients of every quotient
line. A quotient keeping an untouched letter lacks that step.
For the pentagon the same reasoning for a full-support
independent triple line uses $s=1-\cos(2\pi/5)$ in the cubic
theorem, but the numerical estimates above are specific to
seven. No exclusion for the pentagon follows from those
estimates. In particular the conclusion concerns maps of
nearly the whole alphabet, not the existence of theta-rate
independent sets. It makes no claim about the Haemers control
or a new spectral point.

In particular, assigning several physical representatives of the
**same coset** cannot repair this universal conversion. Distinct
points of such a coset are separated because the period lines
are independent. A fiber of occurrences must be a clique.
The same proof excludes a menu of subexponentially many cosets
per label, or physical images confined to a sublinear Hamming
neighborhood of their prescribed quotient labels after projection.
Each candidate coset supplies at most one image, and a sublinear
ball in a fixed alphabet has subexponential size.

Conversely, if occurrence counts reach $Me^{-o(n)}$, then for
any physical code C the expected number of selected occurrences
under a uniform translate of C is $|C|7^{-m}e^{-o(n)}$. Their
labels are distinct and form a quotient code. Thus at any
fixed positive density of the repeated mixed pattern, a
full-rate occurrence family would make theta attainment for
that product equivalent to physical theta attainment. It
would not by itself establish either equality.
