# Short lists of pivot patterns have exponentially small success

The [terminal block theorem](TERMINAL.md) rules out zero ambiguity. A mean entropy statement alone would allow a large fraction of easy inputs and very hard exceptions. We use the theorem again **on a subcode selected by success probability**, retaining the original independent observation channel by a coupling. This argument adapts the independent reviewer's change-of-law suggestion without requiring the theorem for nonuniform priors.

Write $\gamma=2^{-4000040}$ and $\eta=\gamma^4$. Fix any $k$-position block, any one pivot per position and any ordinary exterior. Let $X$ be a uniform word of a heptagon code of deficit $\Delta$. The observation $Y$ reports a pivot surely, a neighbor independently with probability $u$, and nothing otherwise, on the block only. Let $A$ be the exact set of pivot occurrences. For every list rule $\mathcal L$ of size at most $e^{\eta k}$,
$$
 \boxed{\Pr[A\in\mathcal L(Y)]\le 2\exp(\Delta-\eta k).} \tag{1}
$$
The constants are deliberately conservative. The estimate applies also to independent randomization by fixing its seed. For $\Delta=o(k)$ it makes even the best single guess exponentially unlikely.

**Proof.** Suppose the success probability is $b>2e^{\Delta-\eta k}$. Keep the words with individual success at least $b/2$. Their fraction is at least $b/2$, so their new deficit $\Delta'$ satisfies $\Delta'\le\Delta+\log(2/b)<\eta k$. Use a uniform input on this subcode. As in [TERMINAL](TERMINAL.md), $\mathbb E(k-|A|)>k/4$, since $h(1/4)+\log(6)/4<\log T-\eta$. Thus
$$
 H(A\mid Y)>(\gamma/4-\eta)k .
$$

For each retained word generate $\widetilde Y$ with its conditional output law given list success for **that word**. The divergence to the original output law given the word is at most $\log(2/b)<\eta k$. Couple these two outputs one position at a time using a fresh shared uniform random variable, thresholded at the two respective conditional probabilities. The original probability depends only on the word, by independence. The changed one uses the actual changed history. Each conditional disagreement probability equals the absolute difference of the probabilities. By binary Pinsker ($D''\ge4$), the divergence chain rule and Cauchy–Schwarz, expected Hamming distance is at most $k\sqrt{\eta/2}$. Deterministic positions never change.

Consequently
$$
 H(A\mid Y)\le H(\widetilde Y\mid Y)+H(A\mid\widetilde Y)
 \le k h(\sqrt{\eta/2})+\eta k ,
$$
using the bitwise error pattern and guaranteed list inclusion. This contradicts the lower bound since $h(\gamma^2)\le\gamma^2(1+2\log(1/\gamma))$ and $2\eta+h(\gamma^2)<\gamma/4$.

A consequence is that for any fixed $0<\delta<1/2$ with $h(\delta)<\eta$, predicting **within $\delta k$ errors** also has success bounded by (1), by taking the whole Hamming ball. The result survives additional side information with at most $\exp((\eta-h(\delta))k)$ possible values by union of lists. An unrestricted exterior observation can have far more values. Even linear posterior ambiguity can coexist with a valid code at lower rates. There is no general decoding procedure established here.
