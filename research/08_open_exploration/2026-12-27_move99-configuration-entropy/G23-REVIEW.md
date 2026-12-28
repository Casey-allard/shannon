# G23 · Simultaneous mark tests can pass at large projection loss

[Gemini's adversarial assignment](G23.md) returned a four-site parity construction with randomized silent guards. This verification uses even block counts and a simpler second-moment proof for the guards with fixed rates. No optimality of those rates is needed.

**Conclusion.** All five requested distributional properties hold on genuine codes, even for any fixed allocation of the three types of marks. The loss grows linearly in the exterior length. [PARITY_EXCLUSION](PARITY_EXCLUSION.md) shows why any low-loss implementation of the same flag circuits is impossible, even if all the guards are redesigned.

## Main part

Use $k$ independent copies of the following experiment with even $m\to\infty$ blocks of four sites each. Use a uniform path letter and let $C$ be its reflected class. A background block has a target report vector $y$. Set $t(y)=1$ if both consecutive pairs are nonempty. Use the background law $Q$ uniform within each value of $t$ and giving both values mass $1/2$ (nine versus seven strings). Implement a report by letter zero and silence by an independent interior letter of law
$$
 \sigma=(\alpha,\beta,\beta,\alpha),\qquad
 \alpha=(1-u^2)/2,\quad \beta=u^2/2
$$
on $2,3,4,5$, rounded symmetrically within $O(1/m)$ to denominator $m$. For the unrounded law, the central mark of THINNING has probability $u$, and either pivot 3 or 4 reports with probability $q=u(1+u)/2=1/s$. Hence all three mark laws agree with their references on a fixed background silence up to $O(1/m)$ after rounding.

The flag is the parity of all $t$ values. Use these class-dependent choices.

- Class 1 has all background blocks conditioned on odd parity.
- Class 2 uses one uniform exceptional block with letters $1,1,0,a$, where $a$ is a rounded interior draw. The remaining backgrounds have odd parity.
- Class 3 uses one uniform exceptional block $1,1,1,1$ and the remaining backgrounds have even parity.

At every fixed input the success probabilities are exactly $1,(1-u)^2,(1-(1-u)^2)^2$. In class 2 this is because the exceptional $t$ must vanish. All choices before channel noise are rational. Use a uniform list of labeled inputs with multiplicities realizing this law exactly. For example a common list length per letter is $m2^{m-1}(63m^4)^m$, since 63 is divisible by 7 and 9 and parity conditioning leaves powers of two. Take the product of $k$ lists including letter choices and write $N$ for the total length.

## Posterior and marks

First use the reference background law of reports and ideal marks, conditioned on flag $f$. In class 1 only mark rounding changes this. In classes 2 and 3, first ignore rounding outside the exceptional block. Given $C,f$, the likelihood ratio with respect to the reference is the average over the $m$ possible exceptional blocks of their single-block likelihood ratios (exceptional law conditioned on the required $t$ divided by the **unconditioned** background). Both parity normalizers are 2. Every ratio has mean one and is uniformly bounded, because the reference supports every feasible four-site pattern and the three mark choices have positive probabilities at silence. Distinct blocks remain pairwise independent given parity for $m\ge3$. Thus the chi-squared divergence of the average is $O(1/m)$.

More directly for rounding, take a reference using rounded marks on all backgrounds. The same likelihood proof applies. Passing to the ideal reference adds $O(1/m)$ in KL. Indeed the log ratio of rounded to ideal reference is a sum of local mark log ratios. In expectation each background site costs $O(m^{-2})$ by the Bernoulli KL bound, and each of at most four exceptional sites costs $O(m^{-1})$ even without a mean cancellation. This proves the joint KL estimate $O(1/m)$ given $C,f$.

Discarding the marks gives $I(C;U\mid F)=O(1/m)$ per copy. By the chain rule the conditional mark cost given reports is also $O(1/m)$ on average. Further, the ideal marks alone asymptotically hide the parity. For independent background blocks the posterior sign expectation of parity given all marks is the product of the single-block posterior sign expectations. The mean of the absolute value is at most $a^m$ for some $a<1$, since the all-unmarked event has positive probability on both values of $t$ uniformly in the finitely many allocations. The mark laws conditioned on either parity therefore approach the same law in variation. Pinsker for the preceding KL comparison and continuity of conditional entropy on the **finite class/flag alphabet** imply $I(C,F;V)=o(1)$ per copy. This continuity is uniform in the mark alphabet by coupling and paying a mismatch indicator and the class/flag value on errors.

## Turning labels into separated words

Append an interior guard of length $L=\lceil\log N/\log(1.08)\rceil$. We need $N$ equal bins of guards, one per labeled input. Draw $2N$ independent bins each containing $K=\lceil1.6^L\rceil$ independent words of law $\sigma^{\otimes L}$ without rounding. Two draws fail separation with probability $[(1+u^4)/2]^L$. The expected fraction of draws involved in any collision is exponentially small since $1.08\cdot1.6(1+u^4)/2<1$. Markov twice, or Markov on the total fraction and then counting, gives at least $N$ bins with exponentially small fractions of colliding words with probability tending to one.

For a fixed allocation of mark types in a bin let $R$ be the product reference, $P$ the empirical output mixture. Independence gives
$$
 \mathbb E\chi^2(P\Vert R)
 = K^{-1}\left[\prod_i\left(2-\frac{\mathbb E b_i(1-b_i)}{r_i(1-r_i)}\right)-1\right].
$$
Here $b_i$ is the random mark probability at a guard letter and $r_i=\mathbb E b_i$. For pivot marks the numerator is $u(1-u)/2$ and for central marks it is $(1-u^2)u/(1+u)^2$. The factors are below $1.51$ by [rational arithmetic](checks/gates.py). Thus expected total variation is exponentially small by Cauchy–Schwarz. Changing a single sampled word changes variation by at most $1/K$. The bounded differences inequality at deviation $e^{-\epsilon L}$ for sufficiently small fixed $\epsilon>0$ gives failure probability at most $\exp(-2K e^{-2\epsilon L})$. Union over $2N$ bins and $3^L$ fixed allocations preserves success.

Choose $N$ good bins, remove all colliding words and trim equally by an exponentially small fraction. Variation remains exponentially small. Relative entropy to the reference is then exponentially small as well by entropy continuity on $2^L$ outcomes and the $O(L)$ bound on negative log reference probabilities. Thus for every label the guard marks add exponentially little conditional divergence or information. The guard reports are identically silent, and the guards separate all pairs. The uniform physical code therefore gives exactly the intended input law and $o(k)$ errors in all the requested information tests.

## Loss

Let $D=4mk+L$. The guard contributes $L\log s$ to the output cross entropy budget after paying for silent reports. With $Z$ the path reports, $H(U,Z)=O(km)$ and $\log|\mathcal C|=\log N+L\log1.6+o(1)$. Since $L=\Theta(km\log m)$ for the stated list length,
$$
 g_+=L[\log s-\log(1.08\cdot1.6)]+O(km)=\Theta(D).
$$
The physical separation and both mark tests allow the construction. The actual projection loss excludes it from near saturation.
