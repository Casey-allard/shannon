# Matching harmonic exponents despite exponential loss after optimal deletion

[Last block](LAST_BLOCK.md) changed only the root. Keeping one branch repairs that example at no asymptotic cost. [Ambient samples](AMBIENT_SAMPLE.md) are hard to repair but miss the coherent frequencies of long constant suffixes. Drop the assumption that a layer producing a large Fourier measurement has to carry a comparable fraction of the words. Allocate **squared** amplitudes to different cuts, allowing exponentially unequal fiber sizes.

## Result

Take $3.25<r\le T=\vartheta(C_7)$, $n=d^2$, $M=b^d$, $r_d=b^{1/d}\to r$, with $r_d\le T e^{-1/\sqrt d}$ and $7\nmid b$. Write j for the last nonzero d-letter frequency block, zero at the origin. For any prescribed menu of $\exp(o(n))$ nonnegative weights w there exist sets F with

* $|F|=(1+o(1))M$ and **every separated subset has size below $2.92^n$**,
* $|F|^{-1}\sum_{x\ne y\in F}K^{\otimes n}(x,y)=o(1)$, where $K=I+uA$, $u=1/(2\cos(\pi/7))$,
* simultaneously on the menu, writing $A_F(k)=|\sum_{x\in F}\chi_k(x)|^2/|F|$,
$$
 \sum_k w(k) A_F(k)=e^{o(n)}\sum_k w(k)b^{d-j(k)}. \tag{1}
$$

At any attainable r here choose b by thinning actual length-d codes along a sequence. The separated trees of Last block have the same formula (1) with the same b. At T the false positive exists unconditionally. The separated comparator there is conditional on equality. The menu can include both signs separately of the hard Fourier test. By triangle inequality the soft quadratic form tends to one uniformly over all modulations of the uniform unit vector.

Every nonempty subset $F'$ has hard energy (average closed confusable degree) at least $|F'|/2.92^n$ by random ordering and Jensen. Thus even after retaining only an $e^{-o(n)}$ fraction the hard energy remains exponential.

## Allocating amplitude

For $i=1,\ldots,d$ put $t=id$, $s=n-t$ and
$$
 S_i=(M r_d^s)^{1/2},\qquad L_i=e^{-\sqrt d}S_i\quad(i<d),\quad L_d=S_d.
$$
Draw layers independently in the probabilistic sense. They are deliberately allowed to contain confusable pairs. Sampling a fixed count means uniformly without replacement.

1. If $L_i\le7^s$, use one uniform t-letter prefix and sample $\lfloor L_i\rfloor$ suffixes.
2. Otherwise sample $m=\lceil L_i^2/49^s\rceil$ prefixes and attach **all** suffixes to each.

Take their union. Layer d is an ambient sample of M words. Other layers have size at most $M b^{-1/2}$ in case 1 and $2M(r_d/7)^s$ in case 2. Each has constant inclusion probability over the ambient space. Expected total pairwise intersections are at most $O(d^2 M^2/7^n)$ by independence. This is exponentially below $\sqrt M$ since $T^{3/2}<7$. By Markov the passage from sums over layers to sums over the union costs at most $e^{-\Omega(n)}\sqrt M$ in every character sum with high probability.

For the soft estimate use mean kernel entry $T^{-s}$ on an iid suffix pair, at most twice that for distinct suffixes. Normalizing by M, the within-prefix off-diagonal contribution in expectation is at most $2L_i^2 T^{-s}/M$ in case 1 and at most $m49^s T^{-s}/M$ in case 2. For $i<d$ both are at most $2e^{-2\sqrt d}$. At d there are no within-prefix distinct pairs. For distinct prefixes of case 2 the expected contribution is at most twice the squared layer size times $T^{-n}/M$ by averaging the two parts separately. Between independent layers use the product of sizes times $T^{-n}/M$. Thus the total tends to zero since $M/T^n\le e^{-d^{3/2}}$. Positivity allows deletion of duplicates, and Markov gives the claim.

## Why no large separated subset survives

Use the [ambient containers](AMBIENT_SAMPLE.md) on length h. The number is at most $\exp(O(h^2\,2.8535^h))$, size at most $6.02^h+O(h\,2.8535^h)$, and each separated set lies in one of them. For a sample of size N each container has mean occupancy at most $2N(6.02/7)^h$ for large h. The hit tail at k is at most $(e\,\mathrm{mean}/k)^k$ by counting k-subsets. Thus with high probability the largest separated subset of the sample has size at most
$$
 n^4\max\{2.854^h,N(6.02/7)^h\}.
$$
Here $h\ge d$ in both applications. The union over d layers is harmless.

In case 1 take $h=s$, $N\le S_i$. As $r_d^{1/2}(6.02/7)>1$, the second term is at most $(T\cdot6.02/7)^n<2.854^n$.

In case 2 take $h=t$, $N=m\le 2r_d^t(r_d/7)^{2s}$. Thus the prefix sample has independence number at most $\operatorname{poly}(n)2.854^t$. For each binary suffix box the words of any separated subset inside it have **distinct separated prefixes**. Each suffix occurs in $2^s$ of the $7^s$ boxes. Averaging gives a bound of $(7/2)^s$ times the smaller of m and the prefix independence bound. When $s\le n/10$ this is at most
$$
 \operatorname{poly}(n)(2.854^{9/10}3.5^{1/10})^n.
$$
For $s>n/10$ it is at most $2T^n(T/14)^{n/10}$. Both bases are strictly below 2.92, including after absorbing the polynomial and summing over layers for large n.

## Fourier estimates

For a nonzero frequency with last block j the desired amplitude is $S_j$. If $i<j$, case 2 contributes zero, and case 1 has a nontrivial suffix character. If $i\ge j$, case 1 contributes exactly $\lfloor L_i\rfloor$ in modulus and case 2 contributes $7^s$ times a nontrivial prefix character sum. Simultaneously all nontrivial sample sums of size N here are bounded by $O(\sqrt{nN})$ with high probability. Indeed expose a uniform ordered sample. The martingale of its final real sum has each increment bounded by two, since the remaining average compensates the exposed value with coefficient between zero and one. Use Azuma on both parts and union over $d7^n$ tests. This proves the pointwise upper estimate $O(d\sqrt n)S_j$. If layer j is case 1 it also gives the lower estimate $\tfrac12 L_j$, since the earlier terms are $O(d\sqrt{nM})$, $s\ge d$, and $S_{j+1}=S_j/\sqrt b$.

For j in case 2 let $a=\sqrt{n(d+\log(2+\#\text{menu}))}=o(n)$. Use the first $i\ge j$ with $m_i\ge e^a$, which exists at latest at d. Case 2 persists and the unrounded count grows by $(49/r_d)^d$ per step with a possible extra increase at d. Thus $(i-j)d=O(a+d)$ and $7^s\sqrt{m_i}\ge S_j e^{-O(a)}$.

Condition on all other layers. For the selected layer couple its ordered prefix sample of size m to iid prefixes, replacing repeats of previously accepted outputs by fresh uniform unused values. The expected number replaced is at most $m^2/7^t$. Dividing by $\sqrt m$ gives $O((T^{3/2}/7)^t)$ since $m\le 2T^t$. Here $t\ge a/\log T-O(1)$. For the iid sum the chance of a disk of radius $2e^{-c a}\sqrt m$ at **any fixed offset** is $O(e^{-c a}+m^{-1/2})$ by exposing a pair of roots as in Last block. By Markov on replacements, choosing a sufficiently small absolute $c>0$, the probability of modulus below $e^{-O(a)}S_j$ for the total with multiplicities is $e^{-\Omega(a)}$. Average this bad indicator with weights proportional to $w(k)S_j^2$ and use Markov and the menu union bound as in Last block. The zero mode is direct. The uniform duplicate error is negligible compared with the threshold. This proves (1) on the same high-probability event as the other claims.

## Adaptive tests on the body

One can also obtain **pointwise two-sided** agreement after averaging over a short tag's frequencies. Use $n^2$ independent copies with distinct separated tags over 0,2,4 of length $O(\log n)$. For each fixed k the false positive has probability tending to one of power at least $e^{-o(n)}b^{d-j}$ by the single-test argument. For the genuine tree the analogous bound has probability bounded below uniformly. Indeed the independent root sum Z in Last block satisfies $\mathbb E|Z|^2=N$ and $\mathbb E|Z|^4\le2N^2$ by pairing, so $\Pr(|Z|^2\ge N/2)\ge1/8$. The base sum costs $e^{O(d)}$ by the norm argument. Condition each copy on its simultaneous size, pointwise upper, separation or deletion bound, and soft estimate with deterministic errors tending to zero. These events have probability tending to one, so the single-test success probabilities remain bounded below. A union bound over $7^n$ frequencies now gives at least one success for each k.

Parseval over tag frequencies gives precisely the size-weighted average power of the copies. Hence agreement in exponent holds for arbitrary nonnegative body weights even selected afterwards. The separated tags preserve both rate statements. This is not a pointwise claim for frequencies resolving the tag.

## Limits and next comparison

The layers before d carry a vanishing fraction of the words. They can therefore be censored by an observer who can reweight or delete inputs before measuring. In particular a single case-2 prefix comes with an entire suffix cube. A genuine code cannot use this device. Any test that depends only on the exponents in (1), even with soft energy $1+o(1)$, cannot certify extraction at the proposed rate. This does not preclude a rate proof using much more precise cancellations or measurements stable under deletion. The constants use the seven-cycle container estimates and do not apply to the pentagon, keyed equality codes, W32.3 or Haemers graphs.

## A test surviving deletion, and exactly what it measures

For $|F|=r^{n+o(n)}$, let $m_t(x)$ count words with x's prefix of length t. Average $A_F$ over frequencies with zero suffix. Orthogonality gives
$$
 P_t(F)=7^{-t}\sum_{k_{>t}=0}A_F(k)=|F|^{-1}\sum_{x\in F}m_t(x).
$$
Consider the requirement that $P_t(B)=r^{n-t}e^{o(n)}$ uniformly over cuts for **every** sequence $B\subseteq F$ with $|B|=|F|e^{-o(n)}$. This holds on genuine uniform trees. At aligned cuts each fiber has size exactly $b^{d-i}$ before deletion, and Cauchy on at most $b^i$ prefixes gives the lower bound after deletion. Intervening cuts cost $e^{O(d)}$ by monotonicity.

The false positive passes the original aligned-cut measurements by including them in (1). Indeed restricting the reference sum to words ending by block i gives the i-th term of size $b^{d-i}$ up to a factor $1-7^{-d}$ for $i>0$ and a geometric backward tail of ratio $b/7^d$. But remove everything outside the ambient layer d. This retains a $1-o(1)$ fraction. At an aligned cut $t=n/2+O(d)$ the expected value for that layer is
$$
 1+(M-1)(7^{n-t}-1)/(7^n-1).
$$
By Markov with factor $e^{\sqrt n}$ this is an upper bound up to $e^{o(n)}$ on the same realization, exponentially below $r^{n-t}$ since $1<r<7$.

More generally the requirement is equivalent to the following two conditions together.

1. $P_t(F)\le r^{n-t}e^{o(n)}$ uniformly.
2. For every fixed $\epsilon>0$, the fraction of words with $m_t(x)<r^{n-t}e^{-\epsilon n}$ is exponentially small uniformly in t.

Necessity follows by retaining exactly the exceptional set along any subsequence where its fraction has zero log rate. For sufficiency the upper bound costs at most $|F|/|B|$ by counting pairs. Outside the exceptional set at most $r^t e^{\epsilon n+o(n)}$ different prefixes occur. These carry a $1-o(1)$ fraction of B. Apply Cauchy and let $\epsilon$ tend to zero. For example, testing only sets of size $(1-o(1))|F|$ misses the following contamination. Add $\lfloor M e^{-\sqrt n}\rfloor$ uniform distinct words to a genuine tree. The expected prefix statistic for the added set alone is at most $1+M7^{-t}$, so Markov gives all upper bounds with factor $e^{\sqrt n}$ simultaneously. The union inherits them by squaring the sum of counts with factor two. Almost-full subsets retain almost all tree words and hence the lower bounds. The added sample alone violates the lower bound at the middle cut by the same calculation as layer d.

This recovers prefix multiplicity, **not** the geometry of the available children. A tree of arbitrary b-element alphabets satisfies it identically. For instance choose as many initial coordinates in every block unrestricted as possible, then one partly used coordinate and freeze the remaining coordinates (take an arbitrary b-subset of that box). At most $n\log r/\log7+o(n)$ sites vary, giving independence root at most $T^{\log r/\log7}<r$. This last example is a control only for the prefix requirement. It does not satisfy the soft estimate.

[Arithmetic and finite checks](../checks/heavy_slices.py) cover the constants, clique counting and Fourier normalization. The container argument is the maximum-degree encoding of [Kleitman and Winston, surveyed by Samotij](https://arxiv.org/abs/1412.0940), with the seven-cycle estimates proved in Ambient samples.
