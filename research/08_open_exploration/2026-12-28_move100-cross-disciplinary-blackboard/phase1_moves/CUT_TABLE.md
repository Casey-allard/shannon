# One table defeats the overlapping matching strategy

[Phase matchings](PHASE_MATCH.md) asked whether overlapping blocks make it hard to use one table. [Fibers](FIBERS.md) treated small cuts of ordinary words. Here the inputs are fixed, the labels injective, and the adversary can inspect all earlier matchings before picking the next cut and gap rules. **Even exponentially many distinct far partners with those quantifiers do not force a single large valid tag.** Retaining weights changes the test.

[Exact margins](../checks/cut_table.py) · [G170](../G170.md)

## A counterexample on the full input cube

Use the same uniform injection as [three-code recovery](SCHEDULE_COUNT.md). With probability tending to one it needs at least $N/3^n$ tags, has no confusable clique larger than 159 and has exponentially small character biases on all the stated affine restrictions. The following properties hold simultaneously with these.

In each of $\lfloor e^{.6n}\rfloor$ rounds specify **any nonempty cut** and any one allowed separating gap per address there. We can match all but an $e^{-.19n}$ fraction, with no unordered pair ever reused, at distance at least $.2n$ in addresses. Every matched pair has exactly one separating common slot, at any one site of the cut chosen by the adversary, with its required gap. These conclusions in particular cover the quantitative phase matching test with $r=.09$ on all cuts up to $.1n$ even with $.47$ as the round exponent. They concern existence of matchings, not every greedy choice.

### Proof

Start with independent uniform label words. Split the schedules equally by parity of all input bits. For a fixed site i and its prescribed gaps, form the bipartite graph of the required pairs before imposing distance. Conditional on one vertex's word, incident edges are independent. The common address at i requires a prescribed absolute gap with probability $2/7$. At any other site j, a different address is unrestricted, while a shared one requires a confusable letter with probability $3/7$.

Summing over opposite parity gives every vertex the same expected degree
$$
 D_i=\frac17\left[\prod_{j\ne i}(q_j-4/7)-(-4/7)^{n-1}\right],
$$
where $q_j$ is two or four. Indeed the signed sum at j is $3/7-1$ since the full parity sum is zero. The fraction of four-slot sites tends to $\log_2 T-1$. Thus $D_i>e^{.99n}$ eventually. Chernoff with relative error $e^{-.22n}$ permits a union bound over all vertices, i and at most sixteen gap rules at i.

Couple to a uniform injection by replacing a repeated draw with a uniform unused word sequentially. Each resulting draw conditional on the past is uniform on unused words. The expected number of changed rows is at most $N^2/7^n<e^{.46n}$, hence at most $e^{.55n}$ with high probability. Discard changed vertices on both sides and balance the sides by discarding as many additional vertices as needed. Surviving labels have not changed. The distance restriction removes at most $e^{.73n}$ neighbors per row by the address ball estimate. Prior rounds remove at most $e^{.6n}$ per row, regardless of how chosen.

Consequently both sides have degrees between $D_i(1-O(e^{-.22n}))$ and $D_i(1+O(e^{-.22n}))$. For any subset of one side, counting outgoing edges bounds the size of its neighborhood below by its size times the minimum-to-maximum degree ratio. Hall's theorem with dummy vertices now leaves at most an $O(e^{-.22n})$ fraction unmatched, including the discarded vertices. This works anew after every history. No independence between matchings is claimed.

## A separating test using only pairs with a real witness

For a set S of M schedules fix a cut J of size k. Use the [phase kernel](PHASE_MATCH.md) with forbidden gap three throughout J and the ordinary physical kernel elsewhere, sharing only the constant component across addresses. Call the product K. Let
$$
 W=\frac1M\sum_{x\ne y\in S} K(x,y)\,\mathbf1\{\text{some common slot separates}\}.
$$
Only pairs separating by gap two inside J and with no other kind of separation contribute. Let $W_0$ be its expectation upon independently redrawing all labels uniformly, keeping the schedules. Put $b=B^{-k}T^{k-n}$ and $a=(\cos(\pi/7)+\cos(2\pi/7))/(1+\cos(\pi/7))$. At a shared site in J the confusable part has mean $(1+2a)/7$, while the full mean is $1/B$. At mismatches the full weight survives. Outside J all positive terms already require confusability on common slots. Thus with $p=B(1+2a)/7<1$,
$$
 W_0=\frac bM\sum_{x\ne y}(1-p^{s_J(x,y)}),
$$
where s counts shared addresses inside J. On a valid tag the handle gives $W\ge Mb-1$. Hence
$$
 W-W_0\ge (M-1)T^{-n}\left(\frac{T(1+2a)}7\right)^k-1.
$$
The parenthesis exceeds $e^{.21}$. At $M\ge 3.258^n$ this forces exponential absolute excess on **every** tenth-length cut. At theta rate it does so on every fixed positive fraction. The excess can be small relative to the full mean.

On the counterexample $M=N$, simultaneously for every $1\le k\le .1n$, $|W-W_0|\le e^{-.1n}$ with high probability. Here are details for sampling without replacement. Write $L=7^n$. Each ordered summand has mean at most b under independent sampling and vanishes on identical outputs. Its injection mean is divided by $1-1/L$. For two distinct unordered pairs their independent-sampling product mean factors even if they share one vertex, by translation invariance conditional on that vertex. Conditioning up to four draws to be distinct bounds this product mean above by $(1+O(1/L))b^2$ and, more precisely, by $1+O(1/L)$ times the product of their respective independent means. Thus covariance is at most $O(b^2/L)$. Repeated and reversed pairs contribute at most $O(b)$ to the variance of W. Altogether
$$
 |\mathbb EW-W_0|=O(Nb/L),\qquad
 \operatorname{Var}W=O(b+(Nb)^2/L).
$$
Use $Nb\le e^{.046n}$, $N\ge T^n/2$ and at most $e^{.33n}$ cuts. Chebyshev and a union bound suffice.

**Decision.** Drop unweighted overlap as a discriminator. The positive excess distinguishes the random control, but the projection proof alone supplies no upper bound on the excess of deliberately structured assignments. Any proposed obstruction must respect the [block construction](FULL_SCHEDULES.md) at the known lower rate. This argument compares actual tags with random injections. It makes no general spectral assertion for W32.3 or Haemers. For the pentagon the one-gap price equals theta, so the excess exponent cannot be positive there, including on keyed powers.

## Why one aggregate weight per cut still fails

Change a vanishing fraction of the same random injection. Use the first $\lfloor n/4\rfloor$ addresses as a prefix. For each site i reserve a different fixed prefix, requiring address zero at i if i belongs to the prefix. There are exponentially many choices. For this prefix also fix address i to zero if outside. On this group of $\exp((.75\log T+o(1))n)$ schedules, choose a free suffix site j different from i. Use the address itself (integer 0 through 3) as label everywhere except i. There put 4 or 6 according to the low bit at j. The labels identify the group by their unique entry above 3 and recover all free addresses. This prescription extends to an injection by swapping outputs, changing at most twice the reserved count.

For **every** J containing i, pairs in the group with different low bits at j have exactly one common separator, of gap two at i. Their local factor there is the fixed positive $(\cos(\pi/7)+\cos(4\pi/7))/(1+\cos(\pi/7))$. At j the mismatch costs at worst $1/T$. Summing over other free sites gives a factor $1+(q_l-1)/T$ per site. The floor schedule gives limiting mean log factor above .54 on the suffix. Thus
$$
 W\ge \exp\{(.75\cdot .54-.25\log T-o(1))n\}>e^{.10n}
$$
on every nonempty cut. This exceeds even the full projection requirement on all cuts up to $.1n$. The number of tags remains exponential on the untouched schedules by the original size bound. The affine biases remain $O(e^{-.09n})$ since the changed fraction in each queried fiber is at most $\exp((-.25\log T+.25\log 2+o(1))n)$. Matchings on the original table can simply discard edges incident to changed vertices, with $o(e^{-.19n})$ additional loss. The original calculation had slack of .03 in that exponent.

This example **does lose the clique control**. Fix the low bit as well in one group to obtain an exponentially large confusable set. It also fails after removing changed rows: for a cut of size $\lfloor .1n\rfloor$ the remaining total W per original row is at most the original random W, while the required projection total per original row decreases by at most $O(e^{(-.25\log T+.046+o(1))n})$. The original deficit grows exponentially. Genuine tags satisfy the projection inequality on every induced subset. This motivates the bounded clique test below. A clique here corresponds to one possible list of messages for a shared observation, in the sense of [zero-error list coding](https://yoksis.bilkent.edu.tr/pdf/files/10.1109-18.335947.pdf).

## Even a bounded clique number alone permits excess

Use instead independent letters with probabilities $p'=(1.01,.99,1,1,1,1,1)/7$, drawing whole words again on a duplicate. For every history the excluded probability is at most $N(1.01/7)^n=o(1)$. The clique and tag counts from [three-code recovery](SCHEDULE_COUNT.md) work with
$$
 7^4(2.01T/7)^{200}<1,\qquad (5.5/3)^3(1.01/7)<1.
$$
Indeed any prescribed adjacent pair costs at most $2.01/7$ per letter before rejection, and each prescribed word has probability at most $(1.01/7)^n$. Thus whp every clique has size below 200 and no tag reaches $3^n$.

First consider the independent draws before rejection. For every nonempty J choose one witness site i in J and count only pairs sharing its address and having gap two there. Their mean local contribution averaged over schedules is bounded below by a positive constant because $q_i\le4$. At each remaining site in J, the mean local kernel is at least $1/B$ by the handle. At an exterior site with common address the mean is
$$
 1/T+2(.01/7)^2(1-u),\qquad u=1/(2\cos(\pi/7)),
$$
by expanding the perturbation on two adjacent letters. Thus averaging also over independent uniform schedules gives an exterior factor at least $(1+\epsilon)/T$ for some fixed positive $\epsilon$. Equal schedules can cost at most one in W when omitted. Independence across sites proves $\mathbb EW\ge c_0 Nb(1+\epsilon)^{n-k}-1$ for fixed $c_0>0$.

Concentration survives this change. For each ordered pair the mean is at most $1.01^{2n}b$ by comparison with uniform. Disjoint pairs are independent. Overlapping pairs with three distinct vertices have product expectation at most $1.01^{3n}b^2$ by the same comparison on three words. Thus the variance is $O(1.01^{2n}b+N\,1.01^{3n}b^2)$. Chebyshev still gives simultaneous absolute error below one on all the cuts up to $.1n$. At most $e^{.50n}$ first draws are changed whp by the history bound and Markov. The total weight in any row even after changes is at most
$$
 \prod_{l\notin J}(1+(q_l-1)/T)\prod_{l\in J}(1+(q_l-1)/B)<e^{.60n}
$$
eventually by the schedule proportions. So W changes by at most $4 e^{1.10n}/N=o(1)$. This gives exponential surplus over the required aggregate on every such cut while retaining the bounded clique property. The tilt fails even the unconditional character test. The two counterexamples do not jointly defeat simultaneous balance, deletion and clique constraints.

## Combining the tests on one injection

In fact the tilted example can meet **all** the matching conclusions, a constant clique bound, exponential conditional character cancellation (with a smaller exponent), and exponential aggregate surplus simultaneously. The mechanism is an almost invisible common shift. It predicts a definite amount of letter bias after paying for a summary.

Write $v$ for the uniform seven-letter law and $D=\|p'-v\|_2$. Fix
$$
 0<\eta<\min(.001, .9\log(1+\epsilon), D^2/(8\cdot2704)).
$$
Choose a list of $R=\lceil e^{\eta n}\rceil$ shift words in $\mathbb Z_7^n$ with every nontrivial character mean at most $e^{-\eta n/3}$ in modulus. Independent uniform words work by Hoeffding on the two components and a union bound. For each schedule independently draw a uniform list index and add the indicated word to an independent tilted output. Use first draws, resolving repeats afterwards by redrawing both parts as above. Retain the **first** index as a function Y of the input.

All point and adjacent-box bounds survive mixing, so the tag, clique and edit estimates persist. The product character mean before rejection factors into the shift mean times a coefficient of modulus at most one. Hoeffding again on each affine restriction of codimension at most $n/4$ gives simultaneous error at most $e^{-\eta n/3}$ before edits. The edit fraction there is at most $e^{.50n}2^{n/4}/N$, negligible. For the W lower bound keep only pairs with the same shift index. This costs $1/R$ in the mean, preserving exponential surplus. The variance upper bound still holds since the pointwise density bounds are unchanged and the omitted terms only reduce the second moment estimates for overlapping pairs. With three distinct vertices both retained edges require three indices to agree, of probability $1/R^2$, and the conditional density comparison still holds. Apply concentration to the retained sum. This proves the weight claim **for every nonempty cut of size at most $.1n$**, with forbidden gap three.

### Fresh partners inside each shift

Use the same bipartition and one chosen witness i as before. Weight candidate pairs with equal first index by a symmetric product. At different addresses use factor one. At shared slots work with **unshifted** tilted letters. For each local rule choose a symmetric coupling H of $p'$ to itself on the permitted pairs. Give a pair of letters a,b factor
$$
 \frac{d}{7}\frac{H(a,b)}{p'_a p'_b},
$$
where d is two for the witness (prescribed gap), three for other common slots (confusable). Thus the expected factor given one letter is exactly $d/7$. At confusable slots use $1/21$ on each directed adjacency and $p'_a-2/21$ on the diagonal. At the witness solve $h_{a-g}+h_a=p'_a$ for the weight on undirected edges from a to $a+g$. Alternating around the odd cycle gives deviation from $1/14$ at most $\|p'-v\|_1/2=.01/7$. All weights are positive on their permitted sets. Each factor is at most $1.03/.99^2<e^{.06}$.

Conditional on one row including its index, the weighted degree therefore has expectation $D_i/R$ with independent summands bounded by $e^{.06n}$. Rescaling to the unit interval gives simultaneous relative error below $e^{-.21n}$ by multiplicative Chernoff. Distance exclusions, previously used partners and removal of edited vertices (and balancing) together cost at most $e^{.06n}(e^{.73n}+e^{.6n}+2e^{.50n})$ per row. Compared with $D_i/R$ the relative loss is $o(e^{-.19n})$. Weighted edge counting gives the same Hall conclusion as before. Only one specified site needs to witness per pair. No new labels are chosen between rounds.

### A test that catches the hidden shift

Before edits, conditioning on Y and the local address gives empirical letter distributions within $o(1)$ of a translate of $p'$ simultaneously at every site and index, by binomial concentration on exponentially populated cells. Even the total edit bound is negligible compared with the smallest such cell. Thus [the conditional handle inequality](FULL_SCHEDULES.md) with no removed coordinates gives
$$
 \log r\ge nD^2/(4\cdot2704)-H(Y)-\log2
 \ge n(D^2/(4\cdot2704)-\eta)-O(1)
$$
for the number r of tags on this fixed labeling. The earlier counting bound is stronger here. This test identifies a cause without counting configurations. It does not depend on recovering the index algorithmically.

**Question before the [upper test](CUT_LAW.md).** Does the required weighted excess on all small cuts imply an inexpensive predictor of this kind, or can it all come from correlations with no such predictor? The exponent supplied by projection is an **absolute** excess, potentially exponentially small relative to the independent baseline. Multiplicative excess in the shifted control is much stronger. Any inverse argument must handle this difference and must survive the genuine block construction.
