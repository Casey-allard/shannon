# Random pivots with access to the exterior

The [path theorem](TERMINAL.md) keeps fixed pivots and leaves exterior reports unobserved. Here allow **all exterior reports** and choose the block pivots independently and uniformly. This breaks B78's reliance on finding a cheap decoder before testing the block. The proof uses the actual posterior entropy required by the code. It gives a constraint, not a decoder.

Take any block of $k$ positions and $d$ ordinary exterior positions, and sample a uniform codeword $X=(B,E)$ with deficit $\Delta=(k+d)\log T-\log|C|$. Use any fixed pivots outside and the [binary channel](PIVOT.md) there, producing $V$. Let $R$ be the vector of uniform independent pivots on the block, $Y$ its reports, and $A_i=\mathbf1_{B_i=R_i}$. Then
$$
 H(A\mid R,Y,V)\ge 0.0035\,k-\Delta/20.
 \tag{1}
$$
Further, if $\Delta\le 0.001k$, any list of at most $e^{0.001k}$ guesses for $A$ using $(R,Y,V)$ succeeds with probability at most $e^{-10^{-10}k}$. Constants are conservative. Both assertions are averaged over the pivots. In particular the list claim covers decoders chosen separately for each pivot vector.

## Keeping the exterior charge

Allow any changed law $Q$ on $(X,V)$ supported on the same possible inputs and outputs. Write $W(v\mid e)$ for the ordinary exterior observation channel, $\mu$ for the product Bernoulli $p=1/T$ reference there, and $D_e=\mathbb E_Q D(Q_{V\mid X}\Vert W(\cdot\mid E))$. Then
$$
 H_Q(B\mid V)\ge H_Q(X)-d\log T-2D_e . \tag{2}
$$
Indeed for fixed $B=b$ the possible exterior words form a code. For any prior $\pi$ on them project the unit vector $\sum_e\sqrt{\pi(e)}v_e$ as in [PIVOT](PIVOT.md). Thus
$$
 \sum_v\frac{(\sum_e\sqrt{\pi(e)}W(v\mid e))^2}{\mu(v)}\le T^d .
$$
Take $\pi=Q_{E\mid b}$. Jensen on the outer sum with $Q_{V\mid b}$ and on the inner sum with $Q_{E\mid v,b}$ gives
$$
 H_Q(E\mid b)+D(Q_{V\mid b}\Vert\mu)
 \le d\log T+2\mathbb E_Q[D(Q_{V\mid X}\Vert W(\cdot\mid E))\mid b].
$$
Average over $b$ and use $\mathbb E_Q D(Q_{V\mid B}\Vert\mu)\ge I_Q(B;V)$ to get (2). Unlike a clique label chosen after observing $V$, the exact prefix determines a single exterior code beforehand.

## One letter

For any prior $q$ on a letter $L$, let $r$ be its independent uniform pivot, $y$ its binary report and $a$ the exact hit. We claim
$$
 H(L\mid r,y)\le0.713+20 H(a\mid r,y). \tag{3}
$$
If the prior has independent support, enclose it in a rotated triple $024$. Each independent pair on $C_7$ extends to such a triple. Upper-bound the conditional entropy by the conditional cross entropy against the posterior of reference weights $(9,10,9)/28$ on the ordered triple (the middle letter has the larger weight). For a fixed true letter $j$ therein the cost is
$$
 \frac17\sum_r\left[
 w_j\log\frac{\sum_{b\in\{0,2,4\}}m_b w_b}{m_j w_j}
 +(1-w_j)\log\frac{28-\sum_{b\in\{0,2,4\}}m_b w_b}{m_j(1-w_j)}
 \right]
$$
where $(m_0,m_2,m_4)=(9,10,9)$ and $w_b$ equals one on the pivot, $u$ on its neighbors and zero elsewhere. Ignore zero-weight terms. These costs are all below 0.699 by [rational enclosure](checks/terminal.py).

For a general prior greedily retain a maximum remaining mass letter and remove its remaining neighbors until exhausted, including letters of mass zero. The retained independent set is maximal, hence a triple (two closed neighborhoods cover at most six letters). Write $\delta$ for the discarded mass. With $\ell(x,y)=(x+y)h(x/(x+y))$ extended by zero at the origin, we have
$$
 7H(a\mid r,y)=\sum_i\ell(q_i,u(q_{i-1}+q_{i+1}))
 \ge\delta[\ell(1,u)+\ell(1/2,u)] .
$$
Indeed each discarded letter has a retaining neighbor of at least its mass. Each retained letter deleted neighbors of total mass at most twice its own. Use monotonicity and homogeneity of $\ell$ on each group. Thus the hit entropy is at least $0.249\delta$. Revealing the discard indicator gives
$$
 H(L\mid r,y)-20H(a\mid r,y)
 \le h(\delta)+(1-\delta)0.699+\delta(\log4-4.98)
 \le\log(e^{0.699}+4e^{-4.98})<0.713.
$$
This sharpening of the triple estimate was supplied by independent review.

## Applying the chain rule and testing rare successes

Generate the block pivots and reports by the original channel after $(X,V)\sim Q$. Before processing $i$ condition on $V,B_{<i}$ and all other pivots and reports. The current pivot is still independent and uniform and its report follows the same one-letter channel, so (3) applies. Summing gives
$$
 H(B\mid R,Y,V)\le0.713k+20 H(A\mid R,Y,V).
$$
Indeed earlier block letters with their pivots determine earlier exact hits, so the sum of the hit entropies conditioned on those letters can only be smaller. On the other hand (2) and the channel entropy give
$$
 H(B\mid R,Y,V)\ge H_Q(X)-d\log T-2D_e-k[h(p)-2h(u)/7].
$$
Here each report has unconditional probability $p$ by uniform pivot choice, and the mean report entropy given the word and pivots is $2h(u)/7$ per site. Since $\log T-h(p)+2h(u)/7>0.783$, the original law proves (1).

If the asserted list bound fails, condition the full original law on success. Its relative entropy cost is less than $10^{-10}k$. Take $Q$ to be the resulting marginal on $(X,V)$. The chain rule bounds the sum of $\log|C|-H_Q(X)$, $D_e$ and the conditional divergence of the changed block channel by this same budget. Reset only the block channel to its original law given $(X,V)$. By the preceding inequalities the reset hit entropy given $(R,Y,V)$ exceeds $0.003k$ when $\Delta\le0.001k$.

Couple the changed and reset block channels sequentially as in [LISTS](LISTS.md), now with the fourteen outcomes $(R_i,Y_i)$, using maximal coupling at each step. The expected discrepancy fraction is at most $\sqrt{10^{-10}/2}<10^{-5}$ by Pinsker and the chain rule. Encoding the error pattern, the old pair at each error and the corrected hit bit there costs at most $k[h(10^{-5})+10^{-5}\log28]$. With the old observations the list always contains the old hit vector. Adding $0.001k$ for its index gives less than $0.003k$ total, a contradiction.

The proof does not establish the bound for a prescribed block pivot vector with all exterior reports. Its single-letter comparison depends on sampling several different pivots. The threshold is heptagon-specific. In particular, transplanting the one-letter test to an optimal pentagon code requires a new numerical comparison.
