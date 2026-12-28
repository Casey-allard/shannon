# A complementary observation hides the path flags

B79 realizes the path flag laws by physical codes at large cost. We enforce a second observation under the same projection budget. It is independent of the original reports given the word and close in conditional divergence to a thinning of the silent positions given those reports. This gives two conditional independence statements in opposite directions. Together they prohibit even weak prediction of the flags by bounded numbers of reports.

## A finite inequality

Use any joint law $Q$ from [SILENCE](SILENCE.md), including arbitrary channel changes. Independently given the word, generate a new string $V$ with independent bits of probabilities
$$
 b(0)=b(1)=b(6)=0,\quad b(2)=b(5)=u/(1+u),\quad b(3)=b(4)=1.
$$
Write $R(V\mid Y)$ for independent marks of probability $u$ on the silent sites of $Y$, zero elsewhere. Then
$$
 \boxed{\mathbb E D(Q_{V\mid Y}\Vert R(\cdot\mid Y))\le G.} \tag{1}
$$
In particular this is a joint divergence bound even with arbitrarily many exterior sites. Applied to the [edge experiment](EXPONENT.md) after conditioning on $L$, the same inequality has right side $G_L$ and includes $L$ in the conditioning on the left. Thus $I(V;L\mid U)\le G_L$ there, writing $U$ for the original exterior reports.

**Proof.** Use the orthogonal directions $v_0$ and $g=(v_3+v_4)/\sqrt{2(1+u)}$. Complete with the normalized residual of $h$ after projecting onto their span. Multiplying the corresponding component overlaps by $\sqrt T$ gives three nonnegative masses $w(a), b(a), 1-w(a)-b(a)$, where $w$ is the original pivot channel. The reference masses multiplied by $T$ are $1,2/(1+u),s-2/(1+u)$. The cubic for $u$ gives $2/(1+u)=su$. Thus the last two outcomes split silence with reference marking probability $u$. The word law of the two bits factors since $w(a)b(a)=0$ and the two outcomes are disjoint. Extending $Q$ with the true marking law therefore adds nothing to the conditional channel cost $K$. The output divergence gains exactly the left side of (1). Bessel applied to the three directions proves the inequality. One can also use $v_3$ or $v_4$ alone in place of $g$, with the corresponding rotated pivot channel and mark probability $1/s$.

## No information at linear rate

Suppose the original observed exterior gap satisfies $g_+=o(m)$. Use the terminal block $J$ of size $j$, outside reports $U$, and flags $F$ of [RESAMPLING](RESAMPLING.md). Generate $V$ on the outside positions as above, independently of all original reports given $X$. All entropies and divergences below condition on the sampled sets. On the same smaller random block $K\subset J$ of size $k=\lfloor\eta j\rfloor$ as [PRODUCT_FLAGS](PRODUCT_FLAGS.md), write $C$ for the reflected path classes on $K$, and abbreviate $F_K$ by $F$. Then
$$
 \boxed{I(C,F;V)=o(k),\qquad
 \mathbb E D(P_{V\mid U}\Vert R(\cdot\mid U))=o(k).} \tag{2}
$$
Here the letter $K$ denotes a subset, distinct from the KL cost in (1).

To see the second bound, apply (1) before removing the reports on $J$. Use the original word law and observations, refine just the outside sites and discard the reports on $J$ by convexity. For the first bound the two conditional laws of PRODUCT_FLAGS hold with $U,V$ together in its second line:
$$
 \mathbb E D(P_{F^*\mid X,V}\Vert\bigotimes_i {\rm Bern}(\pi_{C_i}))=o(k),
 \qquad
 \mathbb E D(P_{C^*\mid U,V}\Vert\bigotimes_i q^{F_i})=o(k).
$$
The first follows by conditional independence of the new marks. For the second, repeat the class-revelation test there with the refined outside directions. Distinct outside strings $(U,V)$ are still orthogonal. The flags stay fixed functions of $U$. In the old Jensen estimate the exterior conditional log likelihood gains the conditional divergence of the new output law against the thinning reference. Equivalently, in the slack $n\log T-H(X)-D(P_U\Vert\mu)-2\mathbb E\sum_{i\in J}\log l_i$ of RESAMPLING, replacing the outside channel by the refined one increases the output divergence and leaves the last term unchanged. Thus the available budget is still $o(j)$. The class test and subsampling work with the same revelation probability. No assumption on exterior length enters.

For detail on combining the laws, let $B_i=(C_i,F_i)$ and let $\lambda$ be the single-site reference of PRODUCT_FLAGS. The two corrected laws imply
$$
 I(F;V\mid C)+I(C;V\mid F)=o(k),\qquad
 D(P_{B^k}\Vert\lambda^{\otimes k})=o(k)
$$
with the following support convention. The last divergence uses corrected pairs $(C^*,F)$, as in PRODUCT_FLAGS. All entropy statements transfer to the uncorrected pairs at cost $o(k)$ since the expected edit count is $o(k)$ on a fixed alphabet. The first two information statements follow by decomposing the conditional divergences and transferring the corrections in this way.

Set $Z_i=(V,B_{<i})$. From the product divergence and the chain rule,
$$
 \sum_i I(F_i;Z_i\mid C_i)+\sum_i I(C_i;Z_i\mid F_i)=o(k).
$$
For example the first sum is at most $\sum_i H(F_i\mid C_i)-H(F\mid C,V)$, which is sublinear by the preceding estimates. Also the marginal pair laws approach $\lambda$ in mean variation. In the limit the posterior given $Z_i$ must have both reference conditionals. This determines the entire joint law because the support graph of $\lambda$ is connected (both interior classes see both flags and class 1 sees flag 1). More explicitly the average conditional divergences from the **actual** two marginal kernels vanish. Pinsker makes the posterior satisfy the corresponding two linear joint-mass equations with vanishing mean error. The marginal kernels converge in mean to the reference kernels since both one-variable marginals have full support. Compactness on the finite simplex and uniqueness imply mean convergence of these posteriors to $\lambda$. Entropy continuity gives $\sum_i I(B_i;Z_i)=o(k)$, proving (2).

## No bounded-query correlation, even with reuse

For any fixed integer $r$, let $f_i(U)\in[-1,1]$ depend on at most $r$ fixed outside bits per flag, with arbitrary overlap across $i$. The functions and supports may depend on the sampled sets. Write $\rho=\Pr_\lambda(F_i=1)$. Necessarily
$$
 \frac1k\sum_{i\in K}\left|\mathbb E[(F_i-\rho) f_i(U)]\right|=o(1), \tag{3}
$$
averaged over the sampled sets. A fixed-depth adaptive decision tree also qualifies by taking the union of its queried positions. The bound holds for every choice, hence uniformly over those choices.

Fix an integer $B$. Let $H$ be the positions used by more than $B$ functions, so $|H|\le rk/B$. Give their true reports $U_H$ away. For each remaining argument use the multilinear expansion of $f_i$ in the silence indicators, substituting $V_a/u$ for $1-U_a$ and leaving $U_H$ unchanged. Call the resulting function $g_i(V,U_H)$. It is bounded in absolute value by a constant $M_r$ independent of dimension, and under $R$ its conditional expectation given $U$ is $f_i(U)$ exactly.

For the remaining supports $S_i$, the sum of divergences of $P_{V_{S_i}\mid U}$ from their product references is at most $B$ times the joint divergence, by expanding each marginal in the same coordinate order and conditioning on more previous variables in the full chain rule. Thus at fixed $B$ the average error in replacing $f_i$ by $g_i$ in (3) tends to zero by Pinsker, since $F$ is a function of $U$.

Finally $\sum_i I(F_i;V,U_H)\le I(F;V)+H(U_H)+\operatorname{TC}(F)\le o(k)+(rk/B)\log2$, using (2) and PRODUCT_FLAGS. The individual flag means tend to $\rho$ in mean. Pinsker bounds the limsup in (3) by a constant depending on $r$ times $B^{-1/2}$. Send $B$ to infinity. This proof uses the true marks throughout the decoding step. Small divergence per flag does not imply small total variation of the whole string.

## Collective tests with unbounded input size

Consider any family of bounded scores $g_i(V)\in[-1,1]$, even when each reads the entire marked string. Let
$$
 S(U,V)=\sum_i (F_i(U)-\rho) g_i(V).
$$
Suppose that under the **ideal** thinning $R$ at each fixed $U$, for some absolute $C$ and all sufficiently small real $t$ in a fixed neighborhood of zero,
$$
 \log\mathbb E_R\exp(t(S-\mathbb E_R S))\le Ckt^2. \tag{4}
$$
Then $\mathbb E_U\mathbb E_R S=o(k)$. Indeed the expectation under the true marks is $o(k)$ by (2), the flag product divergence and Pinsker applied separately to each flag given $V$. Relative entropy against the exponential tilt in (4) bounds the absolute difference between the two expectations by $o(k)/t+Ckt$ for any fixed small $t>0$. Send $t$ to zero after the limit. This avoids using a total-variation approximation to the full ideal string.

For example (4) holds if the sum of squared single-bit oscillations of the score is $O(k)$, by exposing independent marks one at a time and applying the bounded-variable exponential estimate to each martingale difference. Independently, the subset divergence argument of (3) applies directly to any bounded functions on arbitrarily large subsets with bounded reuse per bit. Thus even predictions that read a growing number of marks must evade these concentration or overlap conditions if they correlate at positive average rate under the ideal thinning. This concerns predictions from **marks**. Recovering functions of the original reports by polynomial inversion generally incurs growing costs.

## Remaining question

The flags have linear entropy and are stable under independent resampling at the same word in a specific sense. If $U'$ is an independent copy given $X$, the average covariance of $F_i(U),F_i(U')$ tends to $\operatorname{Var}_{c\sim{\rm Unif}\{1,2,3\}}(\pi_c)>0$ by RESAMPLING. Yet (3) hides them from every bounded set of input bits. The unresolved issue is whether this resampling correlation can be maintained by functions of growing numbers of bits while the physical projection loses only $o(j)$. Hidden parity on deterministic sites defeats generic claims that positive resampling correlation implies local prediction. The geometry and projection loss must enter. No claim is made for other calibration graphs.
