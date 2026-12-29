# Mixed directions and hidden cancellations

[One-pool example](PLATEAU.md) · [Line test](LINES.md) · [Pooled count](POOL_TAIL.md) · [Interval checks](../checks/cancellation.py)

B144 excludes the vertical support of B142. We first change its assumption that a lift must choose one board in each triple. We then use a property of the actual B131 maps that distinguishes even mixed lifts from the original kernel. All claims below concern the uncut weight unless specified.

## B145 · Two boards suffice to evade the line test

Keep one global $22$ pool with $r=m/3$ rows. Absorb the incidence signs into the input boards by negation. On each board write $t=x+y$, and on a triple write $h=2\sum t$. We want a nonnegative kernel $g$ with nonnegative Fourier transform, unit origin, supported on $D^3$, whose mass in each fiber of $h$ is one.

On just one board this forces the vertical line. Indeed use frequencies $(a,b)$ acting by $ax+bt$. Relative to the unit vertical line the change in
$$6\widehat g(1,1)+4\widehat g(1,5)+\widehat g(3,6)$$
per unit mass moved in a fiber from zero horizontal coordinate to $x\ne0$ is
$$\sum_{(a,b,w)=(1,1,6),(1,5,4),(3,6,1)}w[\cos(2\pi(ax+bt)/7)-\cos(2\pi bt/7)].$$
This is below $-1$ at every allowed site with $x\ne0$ and $t\ne0$ by interval evaluation. The initial expression vanishes and the zero fiber is fixed, proving rigidity.

Instead choose two different positions of the triple uniformly in order. Put $W(t)$ on $(0,t)$ in the first. Independently choose $d=(1,2)$ or $(2,1)$ fairly and put $L(s)$ on $sd$ in the second. Keep the third at zero. Average the resulting product weights to obtain $g$. Each factor has nonnegative transform by restriction of characters to the indicated line. The output before doubling is $t+3s$. Its Fourier transform at $j$ is $\widehat W(j)\widehat L(3j)$, zero away from zero because the first factor is supported on $0,\pm1$ and the second vanishes at $\pm1$. The total mass is $T(7/T)=7$, proving the fiber claim. The origin has weight one, so the zero fiber is concentrated there. The checker verifies $g\le K^{\otimes3}$ on all 121 atoms using the twelve equally weighted choices.

With $f'$ exactly as in B142 replace the core by
$$ F(d)=f'(Hd)\prod_{i=1}^r g(d_{i,1},d_{i,2},d_{i,3}). $$
It has nonnegative transform by multiplication, and $0\le f'\le1$ by positivity and unit origin. Thus the board envelope holds. Projection still gives $f'$ exactly. The minimum support, both B141 low-support estimates for this pool, and $\lambda(H^\top(3,\ldots,3))\to .6$ follow unchanged from B142.

After restoring $L^{\otimes r}$, each nonzero output has $t+3s=\pm3$, so $s\ne0$. Conditional on the outputs and positions, each such row independently chooses between two different directions on the second board. For any prescribed line template each active row misses with probability at least half. There are more than $.01r$ active rows on every nonzero contribution. A binomial lower-tail bound and $Z\to7$ give the B144 conclusion even for every individual template with uniform constants. This example has no claimed factorization into the other signed rows.

[G66](../G66.md#audit) gives a second construction by seven-point autocorrelation and a shorter dual.

## B146 · Cancellation is extensive in the real product

In either global pool call a triple **cancelling** if its signed port values sum to zero but at least one value is nonzero. There is a B131 sequence satisfying B141 and B144 on which, for some $\eta,c>0$, the total off-diagonal weight $a$ with fewer than $\eta m$ cancelling triples in either pool is at most $e^{-cm}$. In B145 that count is identically zero.

Fix a pool and use the B141 notation $F$ for the product without it, $b$ for the port string before signs, and $f$ for the projection of $F$ to $b$. We work in the random ensemble before girth selection. Very small port support is covered by the B141 small-port proof on the distance event. Two further cases need care.

**Nearly constant nonzero magnitude.** Suppose all but $\epsilon m$ port magnitudes equal $j\in\{1,2,3\}$. For $j=1$ drop the other rows to bound $f(b)$ by the product of board fiber masses. At each ordinary site the fiber mass is $C_1=2u^3+u^2$. For $j=2,3$ use the B141 partial transform estimate $f(b)\le .87^{\mathrm{wt}(b)}f(0)$ with $C_2=C_3=.87$. Here $f(0)\le Z$ and is independent of this pool, so its expectation is subexponential.

At least $r-\epsilon m$ triples have three ordinary sites. Independently averaging signs on them gives factors $p_1=3u/4,p_2=u/4,p_3=0$. Count two signs per ordinary port value in the sum over $b$. The checker gives
$$ (2 C_j)^3p_j<.93 $$
for every $j$. For the first two cases the exceptional positions, values, bounded fiber factors and omitted rows cost at most $\exp(m h_2(\epsilon)+O(\epsilon m)+o(m))$ with natural binary entropy $h_2$. The third case has zero mass for $\epsilon<1/3$. Thus all three are exponentially negligible for small enough fixed $\epsilon$.

**Remaining types.** As in B141, conditional on the port magnitude counts the exponent per triple for a law $Q$ of ordered signed triples with allowed sums is
$$ H(Q)+\mathbb E_Q\log L(\mathrm{sum}) $$
up to a common term and sublinear errors. Only the aggregate magnitude counts are fixed. If the proportion of cancellations could approach zero with no fixed loss in this exponent, take a convergent subsequence of numerator maximizing types. The limit has at least two distinct magnitudes of positive frequency by the previous exclusions.

If one is zero, $(0,j,-j)$ gives an available cancellation. Otherwise use one of $(1,1,-2),(1,3,3),(2,2,3)$ according to the pair. No allowed triple contains three threes. If the limiting proportion of threes is strictly below $2/3$, choose a bounded multiset of positive-frequency triples containing the slots of the proposed cancellation and with enough slack that after extracting it there are still at least half as many non-threes as threes. This is possible by adding copies of a triple with fewer than two threes. Take six copies of this multiset and extract six cancellations. Group the remaining threes in pairs with any non-three, choosing companions in batches of three of the same magnitude. Each of $(3,3,j)$ for $j=0,1,2$ admits an allowed signing. Remaining counts are multiples of three and each constant triple of magnitude $0,1,2$ admits an allowed signing. Replace a small proportion $v$ of the original triples by this rearrangement. A previously absent cancellation gains entropy of order $v\log(1/v)$ against bounded linear cost on the removed positive atoms. Rounding the number of batches down on approximating types preserves the aggregate counts exactly. This gives a fixed rate gain, a contradiction.

The boundary $2/3$ requires a separate estimate. Every limiting triple then has two threes. With third magnitude zero or one a sign change gives a cancellation, again yielding a strict entropy gain if either type has positive mass. This leaves only $(3,3,2)$ up to order. For a fixed permutation, use the sharper [partial transform](POOL_TAIL.md#small-port-support-for-the-convolution) ratios $.555$ for magnitude three and $.863$ for magnitude two, verified below. Each such row has three orders, eight input signs and expected weight $u/4$. Thus the summed factor per row is at most
$$3\cdot8\cdot .555^2\cdot .863\cdot u/4 < .89.$$
The projected bound has one overall factor $f(0)$, independent of the pool, with subexponential expectation. Any sufficiently small fixed fraction of exceptional triples is absorbed by the strict margin since each has at most $7^3$ choices. Exclude this neighborhood from the numerator only, keeping the denominator unrestricted in the compactness argument, so the boundary cannot occur.

Combining the type loss with $\mathbb E Z=e^{o(m)}$ gives exponential decay in expectation on the distance-restricted sum. Markov and the same girth selection as in B141 finish the proof for both pools.

## Block consequence

Fix any subexponential family of partitions of the triples into blocks of bounded size $b$ before the random wiring. On the same selection, except for exponentially small weight, each partition has linearly many blocks consisting entirely of cancelling rows. Indeed conditional on the unordered triples their order is uniform and the product weight does not depend on this order. With at least $\eta m$ cancellations each block has probability at least $(\eta m/(2r))^b$ of consisting entirely of them for large $m$. There are at least $r/b$ blocks. Exposing a random permutation gives bounded martingale differences of at most two by coupling two possible draws by a transposition. Exponential concentration, $\mathbb E Z=e^{o(m)}$ and a union bound give the assertion for fixed $b$.

Thus even allowing arbitrary dependence inside each such block, lifts which put only zero inputs over each all-zero output block miss essentially all the off-diagonal weight. The estimate leaves the phases of those hidden inputs uncontrolled. In particular frequencies in the pool span see only the output, so cancellation alone cannot imply a pointwise spectral bound.
