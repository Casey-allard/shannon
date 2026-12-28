# A separated-code test below capacity

The [hidden-phase control](LATENT.md) was an optimal matrix. For each $3.25\le R<\Theta(C_7)$ we can realize the following version with actual separated words. Use one **fixed** matching of successive pairs. All assertions persist for any subcode losing $o(n)$ log size.

* On every partition into bounded blocks the sum of divergences of the input block marginals from uniform is $o(n)$.
* Even when all sites except a target are observed through the full noisy role channel, the mean magnitude of the target's two lower Fourier coefficients tends to zero, averaged over the targets. For a uniform random fixed-density holdout of size at most $0.2n$ the third mode is predictable with positive mean advantage on a linear number of targets.
* The conditional permutation test of [HIDDEN](HIDDEN.md) has exponentially small overlap and the pinned divergence per site is below $0.000759$. Yet the far root is strictly above $L_*(R)$.

This uses a positive rate allowance. None of these examples at fixed positive signal can be promoted to capacity by sending the allowance to zero in this argument.

## Parameters and channels

Let $p_h$ be the pair law of LATENT and $g=D(p_h\Vert\mathrm{Unif})/2>0$, independent of the phase. Take small fixed $\tau>0$ so $R e^g<\Theta(C_7)$. For each phase use [ADAPT](ADAPT.md) to match marginal $p_h$ on a pair of sites, with gain per pair $G>0$ identical by translation. As $\tau\to0$ the scaling tends to the uniform one by uniqueness and the compactness argument there. The reference mean twos thus clears the threshold for small $\tau$.

Use three observation channels $V$, acting on independent pairs given input and phase. Take the original full role frames, the PINNING frames, and the adapted role frames respectively. Include independent reveals of both input letters with small fixed probability per pair. For the adapted channel the observation law depends on the phase. For every channel and phase require
$$
 g+\tfrac12 I_{p_h}(X_{\rm pair};V_{\rm pair})<\log R .
$$
This is possible by continuity from uniform with zero reveals. At that point the adapted observations are the original two independent role frames (the simultaneous orbit in ADAPT is just a regrouping), and the original information per site is below $\log7-0.838<\log3.25$. For PINNING use $0.90$ in place of $0.838$. Also take $\log(1+\tau)/2<0.000759$.

Use the phase subspace of LATENT, now with one matching. Choose its log size per **physical site** $a$ positive and small enough for the decoder estimates, $a<g$ and $4a<G/2$. After choosing the subspace rate we may decrease all reveal probabilities so they are below half the relative dual distance. Put $R_h^{\rm tree}=R e^{g-a}<\Theta(C_7)$, where this tree rate does not depend on the phase. Take [independently translated trees](CLOSURE.md) at rates tending to it, with even block lengths tending to infinity and number of blocks tending to infinity.

## Selecting words

For phase vector $l$ write $p_l$ for the product of the pair laws on $n=2m$ sites, $u$ for uniform input and $w_l=p_l/u$. The shifted sums $x_{2i-1}+x_{2i}-l_i$ have an iid positive law under $p_l$. Require their empirical counts to be a nearest integer rounding of the expected counts with total $m$. This has probability $e^{-o(n)}$ by multinomial counting, and $w_l$ is a common constant $e^{gn+o(n)}$ on that type, the same for every $l$. Also require the unique output of a fixed maximum likelihood decoder on the **input** to be $l$, with deterministic tie breaking. Its error is exponentially small under each phase by the same affinity bound as in LATENT. The resulting sets $T_l$ are disjoint and still have mass $e^{-o(n)}$ under their respective laws.

Retain tree words in their union. Write $B$ for tree size, $D$ for the number of phase vectors, and for each channel let
$$
 f_l(y)=\frac1B\sum_{x\in{\rm tree}\cap T_l}
 w_l(x)\frac{V_l(y\mid x)}{(p_l V_l)(y)} .
$$
Use reference $l$ uniform and then $y\sim p_l V_l$. Its integral $A$ of $f$ is common to all channels. The mean of $A$ over trees is $e^{-o(n)}$ by uniform translations. Also for some fixed $b>0$,
$$
 \mathbb E_{\rm tree}\int f^{1+b}\le e^{o(n)}
$$
simultaneously for these finitely many channels.

To verify this last estimate drop the type restriction, increasing $f$. Integrate one copy of $f$ by choosing a uniform path, weighting its input by $w_l$, and passing through the channel. Averaging over path translations makes the input law $p_l$. Each rival ratio beyond its split has mean one under fresh uniform translations. The common-prefix log ratio is a sum of independent pair terms $\log[w_{l_i}(X_i)V_{l_i}(Y_i\mid X_i)/(p_{l_i}V_{l_i})(Y_i)]$ in pair notation, with mean strictly below twice the log tree rate. The split block of length $d$ costs at most $7^d$ since each term before taking the log is at most 49. The fractional moment calculation in [CEILING](CEILING.md) now bounds the integral by $7^{bd}\sum_j \eta^{jd/2}$ with fixed $\eta<1$ for small enough $b$. The same $b$ works by finiteness.

Select trees with $A=e^{o(n)}$, $1/A=e^{o(n)}$ and all displayed moments at most $e^{o(n)}$. Explicitly choose subexponential Markov thresholds growing fast enough that the integral of $A$ on their exceptional sets is less than half its mean, by Hölder and the bound on $\mathbb E A^{1+b}$. Some remaining tree has $A$ at least half the original mean. The moment upper bounds also bound $A$ above.

Since $A$ equals the retained size times $e^{gn+o(n)}/(BD)$, the retained rate tends to $R$. Normalized $f/A$ is exactly the density under a **uniform** retained word with its decoded label and output. Every subcode of relative size $e^{-o(n)}$ preserves the sublinear log fractional moments by density domination. Hence all three joint output divergences from their respective references are $o(n)$ and exponentially unlikely reference events stay exponentially unlikely.

## Consequences

1. Project the original channel to just the fresh reveals and forget $l$. On fewer pairs than the dual distance, their reference input letters are independent uniform. Larger reveal counts have exponentially small probability and the count law is the same on the code. Thus the average divergence of revealed letters from uniform is $o(n)$, bounding the exceptional cost by $n\log7$ times its probability. For any bounded-block partition the revealed set contains each block of size at most $k$ with probability at least $\epsilon^k$, where $\epsilon>0$ is the reveal probability. Divergence from a product dominates the sum on disjoint blocks. This gives the first assertion.
2. Under the original channel, write $Z$ for the full frames before reveals. The divergence chain rule with the independent pair reveals gives
$$
 \sum_i\mathbb E D(Q_{X_i\mid l,Z}\Vert P_{X_i\mid l,Z})=o(n),
$$
where $Q$ is the actual law and $P$ the reference. Indeed under $P$ the pairs given $l,Z$ are independent, so averaging the divergence on the revealed pairs dominates $\epsilon$ times the sum of the pair divergences. Each controls both single-site terms separately. Remove the target's observation $Z_i$ as follows. Conditional on $l,Z_{-i}$, the reference prior for $X_i$ is bounded away from zero since it uses only the mate's observation and $p_h$ is strictly positive. For any competing prior, the average posterior divergence after observing $Z_i$ is continuous in the two priors and zero only when they agree. Equality forces their ratio to be constant on every output window meeting the competing support, hence everywhere since the windows cover adjacent letters. Compactness and the displayed bound give mean prior variation $o(1)$. The reference prior has zero lower harmonics by LATENT. The same mean estimate follows after forgetting the phase and any further observations by conditional expectation. For the third-mode predictor use a typical held set with linearly many crossing pairs, decode the phase on complete pairs, and apply LATENT's aligned mate score. The ideal score concentrates exponentially by independence across pairs given the phase. The same transfer applies to this score with the true hidden target letters by using a fresh revealed fraction of crossing pairs, then removing that independent sampling. A random holdout of the indicated fixed density has linearly many crossing pairs except with exponentially small probability.
3. The conditional detector using all coarse and fine frames transfers its exponentially small true error by the moment estimate. Its false-positive bound was conditional on every coarse sequence. The reference PINNING output has density at most $(1+\tau)^m$ against uniform by input domination. Its divergence comparison with the true output thus gives the stated bound.
4. On the adapted channel the chain rule gives label divergence to uniform $o(n)$ and mean conditional output divergence $o(n)$. Except for vanishing word mass the label classes have rate at least $R e^{-a-o(1)}$ and output divergence $o(n)$ given the label. The size assertion follows by counting the $D$ classes. Apply ADAPT inside each such class, since divergence $o(n)$ implies subexponential overlap. The lower estimate is uniform over the good classes by subsequence selection (there are just seven block types). Counting only tuples within one class and averaging with their word fractions gives
$$
 \liminf Z_{\rm far}^{1/n}\ge L_*(R)\exp(G/2-4a)>L_*(R).
$$
Here the cost $4a$ is essential. A detector can recover a latent choice at a small positive rate, and the local gain can still pay for matching that choice.
