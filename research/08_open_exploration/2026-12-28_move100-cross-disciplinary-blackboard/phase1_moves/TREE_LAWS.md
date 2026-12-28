# All eight frame divergences can vanish despite an exponential count excess

[SATURATION](SATURATION.md) gives eight necessary divergence conditions for equality in the count exponent. Here is a test of the converse. [DETECT](DETECT.md) used a positive density of low-rate sites and could not reach capacity. Here no such sites are needed. The obstruction works **even at capacity** if its value is in the stated range.

## The tree

For any attainable limiting rate $R\ge3.25$ take separated codes of length $d$ and size $B$ with $B^{1/d}\to R$. Form $m$ levels with $d,m\to\infty$, $n=md$, $M=B^m$, $R_n=B^{1/d}$. A node reads a fresh ordered set of $d$ sites and writes the codeword indexed by its outgoing edge plus a uniform random translation in $\mathbb Z_7^d$. Translations are independent between nodes. Sites along each path never repeat. The site schedule can vary by node and is fixed independently of all translations. The first differing block ensures separation, since the two paths are still in one node there.

With probability tending to one over translations, for every subcode of size $M'$ and the original four successive draws of [HISTORY](HISTORY.md) on it, write $T_k$ for the maximum number of shared initial message blocks among the first $k$ words. Let $h_i$ be the conditional entropy of the pins at step $i$ given history and frame, $L=\log(M/M')$. Then
$$
 d\,\mathbb E T_k+n\sum_{i<k}\Delta_i
 =O\left(d+\log n+L+\sum_{i<k}h_i\right),\qquad 2\le k\le5. \tag{1}
$$
The tree event works simultaneously for every choice of pin rules. In particular if $L=o(n)$ and the usual pins are used, all eight expected divergences are sublinear. The conditional block and entropy conclusions of SATURATION follow from its inversion proof. Yet for $R\ge3.315$, [following the tree](TRANSCRIPT.md) forces a strict excess in the 1% exponent, even on every such subcode. The [ordinary tree](SPLITS.md) also admits a more precise asymptotic computation for the full code.

## First moment of a cell

Write $\pi_k$ for the marginal of $\pi$ on the first $k$ letters and $P_k=\pi_k^{\otimes n}$. Put $a=\log(7/R_n)$. For each ordered message tuple let $r$ be the largest shared prefix length in blocks over every pair except the last pair $(k-1,k)$, taking zero for an empty list. Write $l$ for the last pair's shared length and $t=\max(r,l)$. Group tuples into cells by $r,t$. We claim that the expected value of
$$
 e^{kna}P_k(\text{cell in the full code})
$$
is at most $\exp(C_k d(r+1)-c d t)$ for an absolute $c>0$ and finite $C_k$.

Indeed, multiplying by $e^{kna}$ and summing over codewords means averaging $7^{kn}P_k$ of the written tuple over independent uniform messages. The probability that the last two messages match for $l$ or more blocks is $B^{-l}$. Fix the messages within this average. Discard from the calculation the union of the first $r+1$ blocks on every path and the last pair's first differing block, ignoring nonexistent blocks. This costs at most $7^{k(k+1)d(r+1)}$ since each local density is bounded by $7^k$. Elsewhere the letters at each site are independent uniform except where the last two are still using a shared node. Different sites use independent translation components, even when orders vary across branches. At least $dl-(k+1)d(r+1)$ sites are shared by that pair outside the discarded region.

A free site has expected density one. A shared site has expected density $7p$ where $p=\pi\{x_1=x_2\}\in(.45498,.45499)$ by symmetry. Thus $7p>1$ and the expected density is at most $e^{O_k(d(r+1))}(7p)^{dl}$. The [interval check](../checks/adaptive.py) gives $7p/3.25<.98$, hence $B^{-l}(7p)^{dl}\le e^{-cdl}$ eventually. Summing over $l$ with $\max(r,l)=t$ proves the claim, absorbing $crd$ when $t=r$.

By Markov with multiplier $n^4$ and a union bound over $k,r,t$, the same bounds with this multiplier hold simultaneously with high probability. They only increase by at most $e^{kL}$ for the corresponding subcode cells normalized using $a'=\log7-\log(M')/n$, by containment.

## The posterior sampler

For the original draws on the subcode let $Q_k$ be the joint law. The expected likelihood identity in HISTORY gives
$$
 kna'-D_{\rm KL}(Q_k\Vert P_k)
 =\sum_{i<k}(k-i)(n\Delta_i-h_i).
$$
Apply log-sum on the cells. The left side is at most the mean log of the normalized reference cell masses plus the entropy of $(r,t)$, at most $2\log(m+1)$ for the entropy term. Hence
$$
 cd\,\mathbb E T_k+\sum_{i<k}(k-i)n\Delta_i
 \le C_k d(1+\mathbb E r)+kL+O(\log n)+\sum_{i<k}(k-i)h_i .
$$
For $k=2$ we have $r=0$. Otherwise deleting either of the last two words has law $Q_{k-1}$. The two maxima on those deletions cover all the pairs used for $r$, so $\mathbb E r\le2\mathbb E T_{k-1}$. This proves (1) by induction.

The point of the cell argument is that the original sampler mostly splits early. Exponentially important tuples for the weighted count can arise from a long shared path that is rare under this sampler. Conditioning on an arbitrary early split without paying its probability would miss this distinction.
