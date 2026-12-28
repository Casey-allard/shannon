# Directed contacts on occupied letters, even at vanishing density

[FOCUS](FOCUS.md) counted all positions. [OCCUPIED](OCCUPIED.md) priced partial words when the marked occupancy is linear in the ambient length. Neither estimate by itself licenses replacing the ambient length by the occupied length in the directed contact argument. Here the clock advances only on fixed letters. In particular an arbitrarily long string of blanks costs no concentration budget. The price is an extra possible kind of contact.

## Statement

Consider separated words over $\mathbb Z_7\cup\{*\}$, where only two fixed letters at distance two or three can separate. All words have $d$ fixed letters and exactly $k$ of them lie in a common set of sites $J$. Their positions within $J$ can differ by word. Write $M$ for the number of words, $T=\vartheta(C_7)$ and $\Delta=d\log T-\log M$. Assume $k\to\infty$, $\Delta=o(k)$. There is **no** upper restriction on the ambient length.

Reveal the exterior first, then a uniform random permutation of $J$. Use independent common directed chords as in [FOCUS](FOCUS.md), with its decisions made using the letter law **conditional on occupancy at the present index**. Use the uniform law on this code before deletions. At a history with no occupied choice the decision is immaterial.

For a pair let $S$ be its actual separators and $B$ the positions in $J$ at which just one word is occupied. Join two words if

* $S\subseteq J$, every separator is the prescribed chord and decisions disagree at every separator,
* $|S|+|B|\ge c k$.

For an absolute $c>0$ the expected maximum independent fraction is $e^{-\Omega(k)}$. This remains true if an independent fair retention mask must contain **every actual separator**. No condition is imposed on retention of $B$.

Consequently, except with probability $e^{-\Omega(k)}$ over the choices and a uniform word, the following statements hold for the unthinned graph, decreasing positive constants as needed.

1. Even after forbidding any $\epsilon k$ occupied sites of this word as separators, it has at least $e^{\epsilon k}$ neighbors.
2. Either it has $e^{\epsilon k}$ partners with $|B|\ge ck/2$, or it has exponentially many partners with linearly many actual separations and linearly separated sets of separators in symmetric difference.
3. At the first separator the histories have differed already, by an adjacent fixed pair or a blank against a fixed letter. A blank against a letter does **not** certify a separating or one-step difference.

In particular, if the number of distinct occupied sets in $J$ is $e^{o(k)}$, one can obtain the actual-separation conclusion **within** the occupied sets by first partitioning and then using [FOCUS](FOCUS.md) with the law of each part and the partial exterior modification below. Alternatively use the proof below within each part with the original predictor, summing the per-part Gram bounds. For the latter argument use high words from the original law, and $B$ is empty on each part.

## Proof of the occupied clock

After revealing the exterior and any history, the remaining uniform fiber $F$ is separated with $j$ occupied sites per word. Put $L=\log|F|/j\le\log T$ for $j>0$ by using the unit handle at every blank in the usual Bessel proof. Let $p_i$ be occupancy probability and $q_i$ the conditional letter law at each remaining site of positive occupancy. Then $\sum p_i=j$. A site is bad when two adjacent letters each have $q_i$-mass at least $10^{-6}$. Put $b=\sum_{\rm bad}p_i/j$ and $a=2\cdot10^{-6}\log2$. We have
$$
 \sum_i (p_i/j) H(q_i)-L\ \ge\ a b. \tag{1}
$$
Merge one such pair on each bad site. Distinct words still differ at some jointly fixed position. Fill each blank independently from the merged conditional marginal at that site, ignoring identically blank sites. The result determines the original word by disjointness. Its entropy is $\log|F|+\sum_i(1-p_i)H(q_i^{\rm merged})$ and is at most $\sum_i H(q_i^{\rm merged})$. Merging costs at least $a$ at each bad site. This proves (1).

Expose the random permutation in stages. Sample whether the next site is occupied **before** reporting its index. A blank step reveals its index, shrinks the fiber and can only decrease $L$. Conditional on reaching an occupied step and the complete preceding history, the index has probabilities $p_i/j$ and the observed letter has law $q_i$. This is deferred disclosure of the ordinary permutation experiment, since each remaining index was equally likely. The event of occupancy alone has probability $j$ divided by the number of remaining sites for every word, so it does not reweight the fiber. Prediction uses the original conditional law as specified above.

Write $\bar H=\sum(p_i/j)H(q_i)$ at this point. At the occupied step with $j>1$,
$$
 L_{\rm after}-L=\frac{L+\log(p_i q_i(X_i))}{j-1}
 \le\frac{-a b+Z_j}{j-1},\qquad Z_j=\bar H+\log q_i(X_i).
$$
Conditionally $Z_j$ is centered, bounded above by $\log7$, with bounded second moment independent of $p_i$. Thus $\mathbb E e^{s Z_j}\le e^{Cs^2}$ for $0\le s\le1$. Iterate over the occupied steps, conditioning also on intervening blank histories. For fixed $\rho>0$ and sufficiently small $\lambda>0$, applying this at $s=\lambda k/(j-1)$ for $j>\lfloor\rho k\rfloor$ shows $\sum Z_j/(j-1)\le1$ outside $e^{-\Omega_\rho(k)}$ probability. The exponent from the second moments is $O(\lambda^2 k/\rho)$ against $-\lambda k$.

Telescoping gives $\sum a b/(j-1)\le\log T+1$. Choose fixed $\rho$ with $(a/2)\log(1/\rho)>\log T+2$. A linear number of occupied steps therefore have $b<1/2$. At these steps the conditional mean of the bounded [focus score](FOCUS.md#1-enough-useful-histories) is at least $0.0001$, and it is nonnegative on the rest. Bounded martingale differences on the $k$ occupied steps give sum at least $\eta k$ outside exponentially small probability for an absolute $\eta>0$. This uses the two distinct separating distances of the heptagon.

## Gram comparison

Use the [charged perturbation](FOCUS.md#2-charge-the-adjacent-entries) on occupied sites in $J$ only. At blanks use $h\otimes h$ with no charge. At exterior letters use the original $v_l\otimes h$. Given the word and order there are exactly $k$ independent marked factors with possible perturbation. The occupied score estimate and Hoeffding give relative handle gain at least $e^{h_*\tau k}$ for all but an exponentially small expected fraction of words for some $h_*>0$ and every sufficiently small fixed $\tau>0$. The baseline is $T^{-d/2}$. This holds with retention probability one or one half, using the corresponding charge.

The Gram $G$ vanishes on pairs violating the chord, decision or retention requirements. At fixed actual separating set $S$ of size $s$, condition on its chords and retention and on the entire order. The nonzero factors on $S$ have magnitude at most one. Elsewhere the expected absolute entries are bounded by the undeformed entries times

* $e^{O(\tau^2)}$ per jointly occupied marked position, by the adjacent charge calculation,
* $e^{O(\tau)}$ per marked blank-letter mismatch, since its baseline $1/\sqrt T$ is strictly positive and the local change is uniformly $O(\tau)$.

The exterior remains undeformed. The first-order mismatch term is why we retain the alternative involving $B$.

For the comparison restrict to words fixing every position of $S$ at a prescribed endpoint. Group by the letters there and pair opposite groups. Within each group the undeformed remaining tensors are orthonormal by separation, including blank handles. Between opposite groups the cross Gram is a nonnegative contraction with entries zero if there is a further separation. Its sum over any mask is at most the combined vertex count when counting both orientations, by Cauchy–Schwarz. Use the identity for $S=\varnothing$. Thus the expected absolute Gram sum for $s+|B|<ck$, divided by $M$, is bounded by
$$
 e^{K(\tau^2+\tau c)k}\sum_{s\le ck}\binom{k}{s}.
$$
Indeed before exposing any endpoints only words occupying $S$ can be charged, and each word has exactly $\binom{k}{s}$ such subsets. Counting by $\binom{|J|}{s}$ would lose uniformity.

Choose $\tau$ small then $c$ small to make the bound at most $e^{h_*\tau k/2}$. For the high words $U$ of any avoiding family the handle lower bound on the Gram sum divided by $M$ is $(|U|/M)^2 e^{2h_*\tau k-\Delta}$. Every nonvanishing term is covered by the preceding absolute estimate. Average, use Cauchy–Schwarz and add the low fraction. This proves the independent fraction assertion.

## Extracting partners

In the retained graph the expected reciprocal of one plus the degree at a uniform word is at most the expected independent fraction by random priorities. Hence for some $a_0,b_0>0$, except with probability $e^{-b_0k}$ the retained degree is at least $e^{a_0 k}$. Conditional on the unthinned data and word, the failure probability is at most $e^{-b_0 k/2}$ outside another exponentially small exception. For each given set of at most $\epsilon k$ forbidden sites, retaining none there has probability at least $2^{-\epsilon k}$. Taking $\epsilon\log2<b_0/2$ guarantees a successful mask for **each** set, even chosen after seeing the data.

If fewer than $e^{\epsilon k}$ neighbors have $|B|\ge ck/2$, take $\epsilon<a_0$. Every successful mask then retains some support of size at least $ck/2$. Take a maximal packing of these supports at symmetric difference distance $ck/8$. For a support in a ball to survive, at least three quarters of its center must be retained. This costs $e^{-\Omega(k)}$ per center, forcing exponentially many centers. This proves the second assertion. The first actual separation cannot be the first difference because the decisions would agree.

## Why this applies to minimal partial codes

For $r\uparrow T$ suppose the [minimal witnesses](RECORD.md#selective-erasure-gives-a-local-constraint) exist. Normalize weights $r^{-d(x)}$ to a probability. For fixed $\beta,\zeta>0$, outside an event of probability exponentially small in a lower cutoff $D$ under the entire law, all words with $d\ge D$, $k\ge\beta d$ lie in $(d,k)$ layers satisfying $\Delta\le\zeta k$, for any prescribed $J$. Indeed a failing layer contributes at most $\exp(d\log(T/r)-\zeta\beta d)$ and there are at most $d+1$ choices of $k$ at each $d$. Within a layer the law is uniform. The proof above works at any sufficiently small fixed $\zeta>0$. The predictors can use the layer label.

This argument does **not** control mass at bounded cost. The [countable alternative](LIMIT.md) handles that quantifier separately.

## Where the mismatch occurs

The physics review identified a sharper form. Given any fixed $0<\epsilon_0<1$, one can make the following the second edge condition instead. Either $|S|\ge ck$ or **on each word separately at least a $1-\epsilon_0$ fraction of its positive focus scores are at blanks of the other word**. Both words have linearly many positive scores. In this version first discard exceptional words, counted in the independent fraction bound. The constants and the predictor may depend on $\epsilon_0$.

Here are the details. Lower the maximum rival-to-focus ratio to $\lambda>0$. In the good-site argument use focus threshold $\lambda/4$ and heavy cutoff $\lambda^2/8$ for $0<\lambda<0.01$. The middle letter of a heavy independent triple either meets the focus threshold or has mass below $\lambda$ times the larger outer mass. This gives the same drift with different constants. Let $P_x$ and $N_x$ be the counts of positive and negative scores. Except for an exponentially small fraction in expectation, $P_x\ge\eta' k$ and $N_x\le4\lambda P_x$. Indeed the positive lower bound follows from the score estimate, and the conditional mean of the negative indicator is at most $2\lambda$ times that of the positive one. Apply bounded martingale differences to their difference with this multiplier.

Write $s=p\tau/(28\sqrt T)$ with retention probability $p$. Multiply the previous local occupied vectors by $\exp(-s F_i)$ where $F_i$ denotes the [realized score](FOCUS.md#1-enough-useful-histories). Their expected relative handle amplitude is at most one, since before the two exponential charges the mean was $1+s(F_i+C_i)$ and $1+t\le e^t$. All local amplitudes are positive. Thus the expected absolute overlap at a mismatch now costs at most its baseline exactly. At jointly occupied sites outside $S$, the overlap bound retains the factor $\exp(-s(F_i(x)+F_i(y)))$ beyond $e^{O(\tau^2)}$. Handle log gain on the whole word is at least $-\nu\tau k$ except with exponentially small probability for any fixed $\nu>0$ and small enough $\tau$ by Taylor and Hoeffding.

Partition the high words by dyadic bins of $P_x$ from $\eta'k$ to $k$. Within one bin, if at least $\epsilon_0 P_x$ positive scores on one side are shared and $|S|< ck$, the sum of both scores on shared positions outside $S$ is at least
$$
 0.35(\epsilon_0 P_x-ck)-7\cdot4\lambda(P_x+P_y).
$$
Choose $\lambda$ so $84\lambda<0.1\epsilon_0$, then $c<\epsilon_0\eta'/4$. The sum exceeds $0.1\epsilon_0\eta' k$. The fixed-support estimate on off-diagonal terms of an avoiding set now costs at most
$\exp(-a\tau k+K\tau^2k)\sum_{j\le ck}\binom{k}{j}$ after division by $M$, for some $a>0$.

**Diagonal qualification.** The same decay holds on the diagonal. Indeed on each high word the sum of the two scores there is $2\sum F_i$, at least $2(0.35-28\lambda)P_x$, and every occupied position is shared. Choose $\nu<a/8$, then $\tau$ small, then decrease $c$ to make the total exponent below $-a\tau k/2$. The handle lower bound has exponent $-2\nu\tau k-\Delta$. Sum the resulting exponentially small fractions over the bounded number of bins. Low words are covered by the original exceptional probability. The retention argument still applies.

## A control requiring a second alternative

Assume $\Theta(C_7)=T$. Take an $\ell$-level branching tree with a fresh private block of $b$ sites at every internal node. Children are labeled by the different words of a maximum $b$-code. A path fixes those blocks along the path and is blank elsewhere. Take $J$ to be the entire layout. Then $d=k=\ell b$ and $\Delta/k=\log T-(\log A_b)/b\to0$ as $b\to\infty$. Two paths separate only in their first divergent block. As $\ell,b\to\infty$ each word has at most $\ell 2^b=e^{o(k)}$ possible separating supports. Thus under equality a universal transfer of the full-word support conclusion to arbitrary sparse layers fails. This control does not have the layout minimality of [RECORD](RECORD.md).
