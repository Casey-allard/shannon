# A controlling set identified only on success

[B84](G24-REVIEW.md) defeats [SELECTORS](SELECTORS.md) by hiding a special block on failure. Here the decoder need never identify anything on failure. We use the projection loss **before** applying the mark test. The cost of naming successful positions can be linear, so treating these names as an ordinary shared selector would be invalid.

Work in [THINNING](THINNING.md) under the hypothetical $g_+=o(m)$, on its sampled sets with $g_+=o(k)$. All entropy estimates condition on those sets, averaging afterwards. For each row $i$ allow a set $A_i(X)$ of exterior report sites chosen by the entire true word. Width, overlap and the number of possible choices are unrestricted. The local decision may even use a different truth table at each word.

## Count theorem

The following requirements cannot all hold, with exceptions of $o(k)$ expected rows.

1. Given $X$, a Boolean function of $U$ restricted to $A_i(X)$ agrees with the true $F_i$.
2. On success $F_i=1$, a decoder given $U$ identifies the silent subset of $A_i(X)$. It also returns the rank described below.
3. For each $X,i$ there is a list of at most a fixed $r$ possible **counts** of silences in $A_i(X)$ on success. The rank is the position of the actual count in this increasing list.

The list may depend on $X$. For example a known block rule accepting a fixed number of count levels, with its block address identifiable on success, qualifies even if the levels are widely separated and the blocks grow. A bound on the cardinality of the sets themselves also suffices. The list must remain fixed at the word when reports are redrawn.

The proof works more generally if the number of endpoints in $A_i(X)$ is bounded on all but a vanishing fraction of word rows and a bounded integer rank readable on success strictly increases along proper extensions of the successful silence sets at that word. Only the count theorem needs to deduce the endpoint bound.

## 1. Removing unreliable rows

Write $p_i(X)=P(F_i=1\mid X)$. By [PRODUCT_FLAGS](PRODUCT_FLAGS.md) the mean absolute difference from $\pi_{C_i}$ vanishes. The conditional probability of any exception in 1–3 tends to zero in mean over word rows. Retain rows based on $X$ for which $p_i(X)\ge\pi_2/2$ and the conditional exception probability is at most $\pi_2/4$. We discard $o(k)$ rows in expectation.

At a fixed retained row with $b$ endpoints the silence count is a constant plus $\mathrm{Bin}(b,1-u)$. Its probability of belonging to the indicated list is at least $\pi_2/4$. The largest binomial atom is at most $C/\sqrt b$ for $b>0$ by the Fourier integral in [PAIRED_REPORTS](PAIRED_REPORTS.md). Hence $b\le b_0$ for an absolute constant depending on $r$. For the more general version simply discard rows above the assumed bound.

For a retained, successful row without exceptions, record the silent set and rank as $D_i$. Otherwise record a null symbol. Then
$$
 H(D\mid U)=o(k),\qquad H(D_i\mid X)\le O_{b_0,r}(1).
$$
For the first estimate the decoder knows $F$ and only needs an erasure mask with $o(k)$ expected ones. For the second, only the endpoint reports fluctuate at a fixed word and there are finitely many rank and erasure options.

## 2. Sampling rows pays for their union

Let $V$ be the true marks and $R_U$ the independent ideal thinning on silences. We have
$$
 \Delta_*=\mathbb E D(P_{V\mid U,C,D}\Vert R_U)
 \le \Delta+I(C;V\mid U)+H(D\mid U)=o(k).
$$
Indeed $F$ is known given $U$, so $I(C;V\mid U)\le I(C;U,V\mid F)=o(k)$ by the corrected conditional laws. Take $B\to\infty$ so slowly that $B(g_++H(D\mid U)+\Delta_*)=o(k)$.

Sample each row independently with probability $1/B$ and call the records on this sample $L$, conditioning on the sample itself. Let $W$ be the union of their recorded sites. Its expected cardinality is $O(k/B)$. To see this, the [conditional slack identity](SELECTORS.md) bounds the mean slack after revealing $L$ by
$$
 g_++H(L\mid X)+H(L\mid U)\le o(k/B)+O(k/B).
$$
Every site in the now fixed union is silent, hence nonzero. At most $b_0 k/B$ endpoint occurrences are expected there. The [joint tilt](JOINT_TILT.md) charges at least a constant per site whose conditional endpoint probability is below $1/6$, since the reference is $1/3$. Sites above that threshold have expected count at most six times the expected endpoint count. This proves the union estimate.

For each realized $D$ let $s_j$ count occurrences of site $j$ in the records. The probability of including it in $W$ is $1-(1-1/B)^{s_j}\ge (1-e^{-1})\min(s_j/B,1)$. Consequently
$$
 \mathbb E\sum_j \min(s_j,B)=O(k). \tag{1}
$$
At fixed $X$ call $d_j$ the number of retained sets containing $j$ **when its letter is nonzero**, and zero otherwise. For interior sites each of these rows records the site with conditional probability at least $\pi_2/4$. Since $s_j\le d_j$, the chord lower bound for the concave function $\min(s_j,B)$ on $[0,d_j]$ gives
$$
 \mathbb E[\min(s_j,B)\mid X]\ge(\pi_2/4)\min(d_j,B).
$$
Endpoint occurrences in the retained sets already total at most $b_0 k$. Hence the word-dependent heavy set $H=\{j:d_j>B\}$ has expected size $O(k/B)$. The **recorded** light sites $\{j:s_j\le B\}$ include every site outside $H$. No independence between different successes at a word was needed.

## 3. Mark and resample

Reveal the true report values on $H$ at cost $H(U_H\mid X)=o(k)$. The conditional success probabilities given $X,U_H$ still approach $\pi_{C_i}$ in mean absolute error. Indeed conditioning the corrected product comparison costs at most that entropy in additional divergence. The probability of an exception given $X,U_H$ also vanishes on average. Thus a uniform row outside a negligible set of contexts has both estimates with errors tending to zero.

Take a uniform row $i$. On any subsequence pass to limits for all probabilities of $C_i=2$ with $D_i$ non-null of each rank. The total tends to $\pi_2/3>0$. Let $l$ be the highest rank with positive limit.

Consider this class and rank event, measurable given $U,C,D,i$. By (1) the number of recorded light sites in the selected row is bounded in expectation. Thus on a positive fraction of the event it is bounded by a fixed constant $a$. Under $R_U$ the chance all those sites are marked is at least $u^a$. The same conjunction has positive limiting lower probability under the true marks. Indeed given $U,C,D$ the row sets of light sites have overlap at most $B$, so the sum of marginal divergences is at most $B\Delta_*=o(k)$ by the product chain rule. Apply Pinsker. This transfer required the **recorded** light set, since the word itself cannot be supplied to this test.

Each such mark rules out an endpoint. Consequently every silence in $A_i(X)$ outside $H$ is an interior and remains silent on every redraw at the same word. Discard the negligible exceptional contexts of the first paragraph of this step. Redraw all reports outside $H$ independently given $X,U_H$, ignoring the marks and old reports. If there are $b$ endpoints in $A_i(X)$ outside $H$, all of them originally reported. The chance of matching the original local pattern is $u^b$. This pattern was accepted by the local truth table. Since the conditional acceptance probability is within $o(1)$ of $\pi_2$, and
$$
 u^3<\pi_2=(1-u)^2<u^2,
$$
we must have $b\ge3$. The conditional probability of another successful nonexceptional draw with a different local pattern is at least $\pi_2-u^3-o(1)>0$. This new silent set strictly contains the original one, so the rank increases.

The fresh experiment preserves the unconditional law of $X,U$. The positive probability of the original marked event times this uniform lower bound therefore contradicts maximality of $l$. This proves the claim.

## Boundary

The same argument with class 3 uses $u<\pi_3<1$. The domain of this result differs from [THRESHOLDS](THRESHOLDS.md). It allows unbounded reuse, arbitrary truth tables and a location completely hidden on failure, but needs bounded rank on successes. Tightness of the rank alone would allow a succession of increasingly rare larger ranks. In particular a proof for arbitrary Boolean flags still needs a reason they must admit such a description, or a way to handle the unbounded ranks directly.
