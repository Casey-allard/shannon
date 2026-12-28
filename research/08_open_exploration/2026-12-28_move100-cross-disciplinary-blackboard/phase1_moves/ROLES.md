# Different roles recover the five-letter law

[B94](CEILING.md) excludes mixtures of identical independent redraws. Break the identical-law assumption. Use five different channels with randomly assigned roles at each site. A single public observation must work for all five channels, even though their output distributions on the code can differ. The following gives an explicit sufficient condition for this to work.

**Theorem.** For a sequence of codes at limiting rate $R\ge3.25$, suppose the augmented output condition below holds for the specified channel. Then
$$
 \liminf Z_{\rm far}^{1/n}\ge L_*(R).
$$
The same lower bound holds with the additional restriction that the empirical distribution of the entire ordered five-letter tuple lies in any fixed neighborhood of $\pi=W/\sum W$. At hypothetical $R=T$ the base exceeds $0.0089423476$. This improves on [PINNING](PINNING.md) under the extra condition. Typical translated trees satisfy the condition. The [larger root](SPLITS.md) for those trees includes other contributions. The [overlap criterion](#removing-the-moment-hypothesis) below suffices even without the moment condition. No universal output condition is assumed for extremal codes.

## Exact one-site construction

A template consists of five probability vectors on offsets $(-1,0,1)$. In this table a triple of integers is divided by 20. The vectors $L,M,R'$ give probability $998/1000$ respectively to the left, middle or right and $1/1000$ to each other position.

| 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| $L$ | $R'$ | $R'$ | $R'$ | $R'$ |
| $L$ | $M$ | $R'$ | $R'$ | $R'$ |
| $L$ | $M$ | $M$ | $R'$ | $R'$ |
| 1,18,1 | 1,18,1 | 6,8,6 | 6,8,6 | 6,8,6 |
| 1,12,7 | 1,13,6 | 1,12,7 | 2,11,7 | 3,10,7 |
| 1,13,6 | 2,10,8 | 1,13,6 | 3,9,8 | 1,13,6 |
| 1,13,6 | 1,13,6 | 1,14,5 | 2,11,7 | 3,10,7 |
| 1,18,1 | 4,12,4 | 5,11,4 | 5,11,4 | 5,11,4 |
| 5,8,7 | 1,12,7 | 1,13,6 | 1,13,6 | 1,13,6 |

Under the reference law draw a template, a uniform orientation and center on the heptagon, and a uniform permutation of its five vectors. Call this public frame $Z$, with $B$ the frame excluding the permutation. Given the frame, sample five independent letters in the oriented window, using the assigned vectors.

To define the template weights exactly, group tuples by the pair counts $(d_1,d_2)$ in [CEILING](CEILING.md). These are the nine orbits under letter dihedral symmetry and permutation of word labels. Indeed one occupied letter gives one class, two occupied letters give two multiplicity splits for each distance, and for three occupied letters the middle count and the unordered endpoint counts give four classes. A triple with multiplicities $(i,j,k)$ has counts $((i+k)j,ik)$. Let $A$ have one column of nine orbit probabilities per template before symmetrization. Use weights $A^{-1}\pi_{\rm orbit}$. The [exact replay](../checks/five.py) inverts the rational matrix and encloses the target with the algebraic bounds on $u$. Every weight exceeds $0.0038$. They sum to one by column normalization. Thus the unconditional tuple law is exactly $\pi$. Every role has mean conditional entropy above $0.838$ nats and every pair has probability above $0.056$ of distance two.

## Output condition

Use iid copies of the above reference, denoted $P^0$. For role $r$ take the reverse channel from its uniform letter to $Z$. Given a letter, sample the template, orientation and permutation with the original weights and choose a center with likelihood given by the corresponding offset probability. Use this memoryless channel on a uniform codeword to define $P_r^C$. Let $S$ be a fresh independent set including each position with probability $\epsilon=0.02$. Write $Y_r=(Z,S,X^r_S)$, now using $Z$ for the entire public sequence. Require for some fixed $h>0$
$$
 \log\mathbb E_{P_r^C}\left[
 \left(\frac{P_r^C(Y_r)}{P^0(Y_r)}\right)^h\right]=o(n).
$$
By permutation symmetry one role suffices. For translated trees this follows in probability from [the fractional moment proof](CEILING.md#separated-codes-with-nearly-scalar-posteriors), since $\log7-(1-\epsilon)0.838<\log3.25$. It also holds for deterministic sequences selected from these trees.

## One frame for all roles

The coarse marginal $P^C_B$ is common to all roles by averaging permutations. Let $Q$ draw this marginal, attach independent uniform permutations, then draw five words independently using their respective code posteriors given $Z$. Their supports are nonempty on exactly the same frames since all vectors have full support within the window. Add the independent shared $S$.

Write $L_r(Y_r)$, $L_r(Z)$ and $L_B(B)$ for the code likelihood ratios relative to the reference. Under each role's own law all three upper tails above $e^{\delta n}$ are exponentially small for fixed $\delta>0$, by the moment condition and conditional Jensen. The lower tail of $L_B$ below $e^{-\delta n}$ has probability at most $e^{-\delta n}$ under $Q$.

**Transfer.** For every fixed $\rho>0$, under $Q$ the ratio $L_B/L_r(Z)$ exceeds $e^{\rho n}$ only with exponentially small probability. To see this, given $B$ write $f=\log(L_r(Z)/L_B)$ on the product space of uniform permutations. The conditional role law has density $e^f$ there. Changing one permutation changes $f$ by at most $c=\log 998$ since every compatible word's likelihood changes by at most this factor.

Outside exponentially rare coarse frames the role law puts at least half its conditional mass on $-\delta n\le f\le2\delta n$. The lower tail follows from the density, the upper from the preceding bounds and Markov. Hence under uniform permutations the set $f\ge-\delta n$ has probability at least $e^{-2\delta n}/2$. By the bounded differences inequality $\Pr(f-\mathbb E f\ge t)\le e^{-2t^2/(nc^2)}$, this forces $\mathbb E f\ge-(\delta+c\sqrt{\delta+o(1)})n$. Choose $\delta$ small relative to $\rho$ and use the lower-tail inequality. This proves the transfer.

The marginal of $Q$ on $Y_r$ differs from $P_r^C$ by exactly the factor $L_B/L_r(Z)$. Thus the event $L_r(Y_r)>e^{\alpha n}$ still has exponentially small probability under $Q$ for each fixed $\alpha>0$. Split at the preceding ratio with $\rho<h\alpha$. The same estimates show $|\log L_r(Z)|$ and $|\log L_B|$ are below $\alpha n$ except with exponentially small probability, adjusting the tail thresholds.

## From a shared sample to the count

On the joint revealed observation $(Z,S,X^1_S,\ldots,X^5_S)$ the density of $Q$ relative to the joint reference is
$$
 L_B\prod_{r=1}^5 L_r(Y_r)/L_r(Z).
$$
This uses independence conditional on $Z,S$ in both laws. The preceding estimates make its upper tail above $e^{\alpha n}$ exponentially small under $Q$ for every fixed $\alpha>0$. Every exponentially unlikely reference event therefore stays exponentially unlikely by taking $\alpha$ smaller than its exponent. Under the reference the marked tuple counts divided by $n$ concentrate exponentially at $\epsilon\pi$. Because $S$ is independent of the entire tuple under $Q$, those counts also concentrate at $\epsilon$ times the actual empirical frequencies. This proves exponential concentration at $\pi$ for the full tuple under $Q$, in particular all ten separations.

Finally, under the joint reference the chance that all words belong to $C$ and satisfy a tuple event $E$ equals $\sum_{C^5}\mathbf1_E W^{\otimes n}/(\sum W)^n$. Alternatively, given the frame each word belongs to $C$ with probability $(M/7^n)L_r(Z)$. Thus the normalized weighted sum on $E$ satisfies the exact identity
$$
 \frac{Z_E(C)}{L_*(M^{1/n})^n}
 =\mathbb E_Q\left[\mathbf1_E\frac{\prod_r L_r(Z)}{L_B}\right].
$$
Take the far event intersected with the specified neighborhood. Restrict to typical likelihoods, then let their log tolerance per site tend to zero. This proves the claim. The unresolved step for general codes is controlling the likelihood ratio and the empirical tuple law together when the augmented moment has a positive exponent.

## Removing the moment hypothesis

In fact it suffices that the augmented output laws have **subexponential overlap** for one role:
$$
 \sum_y\min(P_r^C(y),P^0(y))=e^{-o(n)},\qquad y=(Z,S,X^r_S).
$$
This includes divergence $D(P_r^C\Vert P^0)=o(n)$ since overlap is the expectation of the exponential of minus the positive part of the log likelihood ratio. Apply Jensen and bound the expected negative part by one. The same argument works with any fixed positive reveal probability. The quoted rate check for trees uses $0.02$.

First, the proof above needs only that for every fixed $\alpha>0$ the role likelihood exceeds $e^{\alpha n}$ with exponentially small probability under its own law. This property passes to projections by splitting the density at $e^{\alpha n/2}$ before taking conditional expectation and using Markov on the remaining part. In the transfer choose $\rho$ below the actual tail exponent.

We obtain this property on a subcode of relative size $e^{-o(n)}$. Write $P$ for the original role output law, $P_0$ for its product reference, $V(y\mid x)$ for the product channel, and $a$ for the overlap. The good set $G=\{P\le(2/a)P_0\}$ has $P(G)\ge a/2$, since the overlap outside is at most $a/2$. Retain all $x$ with $V(G\mid x)\ge a/4$, a fraction at least $a/4$. This selects the same subcode $C'$ for all roles by relabeling permutations.

For each retained $x$ consider the Hamming distance to $G$ **inside the support of $V(\cdot\mid x)$**. This is a one-Lipschitz function of independent output sites with probability at least $a/4$ of being zero. Bounded differences gives mean at most $\sqrt{n\log(4/a)/2}=o(n)$ and exponentially small probability of exceeding $\delta n$ for fixed $\delta>0$.

Split the subcode output law into the joint mass of near pairs $(x,y)$ and the remaining exponentially small mass. For each near pair some good $y'$ within $\delta n$ has $V(y'\mid x)>0$. With $K_0$ bounding ratios of positive one-site channel probabilities and $K_1$ the corresponding reference constant, the near density at $y$ relative to $P_0$ is at most
$$
 \frac4a K_0^{\delta n}
 \sum_{\substack{y'\in G\\d_H(y,y')\le\delta n}}\frac{P(y')}{P_0(y)}
 \le \frac8{a^2}(K_0 K_1)^{\delta n}
 \sum_{j\le\delta n}\binom nj |\mathcal Y|^j.
$$
The first inequality sums the original code's likelihoods **after** allowing every possible neighboring output. No ratio across a zero transition is used. For each $\alpha>0$ take $\delta$ small enough to put this bound below $e^{\alpha n/2}$ eventually. Wherever the full density exceeds $e^{\alpha n}$ at least half its mass must come from the exponentially small remainder. This proves the required tail estimate on $C'$. The weighted count on $C$ dominates that on $C'$ times $|C'|/|C|$, preserving the lower exponent.

## What a failure now requires

Suppose the far root stays strictly below $L_*(R)$ along a subsequence. Then the overlap above is exponentially small along it, since otherwise a further subsequence satisfies the theorem. Equivalently, some event has probability $1-e^{-\Omega(n)}$ on the code and $e^{-\Omega(n)}$ under the reference. Use the region $P>P_0$. This holds for every fixed positive reveal probability, with exponents allowed to depend on that probability.

In the other direction [PINNING](PINNING.md) allows one to keep $4D(P_F\Vert\mathrm{Unif})/n$ in the log lower bound. Take the expected frame log mass in Jensen instead of bounding it by counting. It is uniformly $O(n)$ on realized frames and the pin charge is $o(n)$. Thus failure also requires
$$
 \limsup D(P_F\Vert\mathrm{Unif})/n
 \le \tfrac14\left[1.7334+\log\!\left(L_*(R)/(R/7)^4\right)\right]
 <0.000759.
$$
The same restrictions hold on every subcode losing only $o(n)$ log size. The two channels are different. The small constant for the pinned channel does not imply sublinear divergence, and one cannot transfer it to the role channel by assuming the two output laws agree.
