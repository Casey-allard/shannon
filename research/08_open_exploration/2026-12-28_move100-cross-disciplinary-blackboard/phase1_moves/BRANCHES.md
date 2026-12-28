# Two independent observations force mutual threes

This resolves the last question of [REDRAW](REDRAW.md). All logs are natural. Write $T=\vartheta(C_7)$, $\ell=\log(3T/7)$ and $\Delta=n\log T-\log |C|$ for a full separated code. Fix **any** block $J$ of size $k$. We work with $k\to\infty$, $\Delta=o(k)$ unless stated otherwise. The argument uses the entropy of an actual conditional draw. [B70 and the earlier walks](../../2026-12-27_move99-configuration-entropy/WALKS.md) warn that counting weighted contacts of prescribed types on a fixed tree can reproduce product-law statistics. They do not give the conditional coding cost used here.

## Experiment and conclusions

Start from any coupled pair $X,X'$ of uniform codewords, including $X'=X$. Given the starts, perform the following **independently** in each branch. On $J$ draw $Z_i$ independently uniformly from $X_i-1,X_i,X_i+1$. Redraw $Y$ uniformly from all codewords within one of $Z$ on $J$, with unrestricted exterior. Use primes for the second branch. Write $D_i=Y_i-X_i$, $D'_i=Y'_i-X'_i$, represented in $[-2,2]$.

1. Prescribe $r_i\in\{0,\pm2,\pm3\}$ arbitrarily from the two starts. Except with probability $e^{-\Omega(k)}$, at least $0.0001k$ sites satisfy $D'_i-D_i=r_i\bmod 7$.
2. For **either** $j=2$ or $3$, and **any** prescribed subset $S$ of $J$ depending on the starts, the actual set $\{i\in J:\operatorname{dist}(Y_i,Y'_i)=j\}$ is at symmetric difference distance at least $0.0001k$ from $S$ except with exponentially small probability. In particular the two redraws have linearly many mutual threes. With a common start even the two orientations are separately forced by part 1.
3. With a common start, exponentially many independent branches can be drawn at once. For every two outputs both types of separation occur linearly often. Relative to every output, the other outputs have pairwise linearly separated patterns of each type. This last assertion requires a three-branch argument because the reference is shared.

The estimates are uniform over starting couplings and rules. The first two conclusions still hold if one also conditions the rule on independent extra randomness given the starts. A union bound therefore handles lists of exponential size with sufficiently small exponent. The exterior in this version may have arbitrary differences. [The last section](#requiring-a-confusable-exterior) gives the alternative with a common exterior clique.

## What survives a rare conditioning

Suppose some failure event has probability $e^{-o(k)}$ along a subsequence. Denote the original law by $P$, its conditioning by $Q$, the starts by $L$ and $d=D_{\rm KL}(Q\|P)=o(k)$. Write $m=n-k$. Under $P$ the fiber $F_z$ used to draw $Y$ has $|F_z|=3^k|C|P_Z(z)$. The relative entropy chain rule for $L,Z,Y$ gives
$$
 H_Q(Y\mid L,Z)
 \ge \log(3^k|C|)-H_Q(Z)-d
 \ge m\log T+k\ell-\Delta-d. \tag{1}
$$
Indeed the loss in conditional entropy relative to $\mathbb E_Q\log|F_Z|$ plus $D_{\rm KL}(Q_Z\|P_Z)$ is at most $d$. The argument for the other branch is identical.

The original conditional independence gives $I_Q(Y;Y'\mid L)\le d$. Form a transcript $U$ by repeatedly disclosing a pair $(Y_i,Y'_i)$ for a deterministic index with $I_Q(Y_i;Y'_i\mid L,U)>\epsilon$, where $\epsilon=\sqrt{(d+1)/k}$. Each disclosure reduces the conditional mutual information of the two vectors by at least that amount. This follows by expanding both vectors starting with their respective disclosed symbols. The transcript entropy given $L$ is at most $(d/\epsilon)\log25=o(k)$ since each offset has five possibilities. Both lower bounds (1) survive given $U$ up to $o(k)$. At every site the joint conditional offset law given $L,U$ differs from its product of marginals by $o(1)$ in mean total variation by Pinsker. We need no conditional independence of the entire vectors.

The noises $N_i=Z_i-X_i$ are also near uniform on average given $L,U$. Their joint divergence from the uniform product law given $L$ is at most $d$, and conditioning on $U$ increases it by at most $H_Q(U\mid L)$. The sum of marginal divergences is at most the joint divergence, so the average total variation is $o(1)$. The primed noises satisfy the same statement.

## A matching of endpoint decisions

Fix a context $(L,U)$ and a site. The three possible noises $s=-1,0,1$ offer three endpoint pairs $E_s=\{s-1,s+1\}$. Match the three unprimed decisions bijectively to the three primed decisions, designating one endpoint on each side of each match. For a prescribed difference $r$ the following lists give the ordered designated endpoints. Reverse pairs for negative $r$.

| $r$ | First | Second | Third |
|---|---|---|---|
| $0$ | $(-2,-2)$ | $(-1,-1)$ | $(2,2)$ |
| $2$ | $(-2,0)$ | $(-1,1)$ | $(0,2)$ |
| $3$ | $(-2,1)$ | $(-1,2)$ | $(2,-2)$ |

In row two the left zero belongs to $E_1$ and the right zero to $E_{-1}$. Each side designates distinct letters. For part 2 the required local event is disagreement with the prescribed membership bit. If that bit is zero, choose one of $\pm j-(X'_i-X_i)$ modulo seven outside $\{\pm1\}$. Such a choice exists for $j=2,3$ because the two residues do not differ by $\pm2$. If the bit is one, choose any of the five allowed differences avoiding the two residues. Each matched pair then certifies disagreement. Rows for displacement one alone would be impossible, since the two sets $\{-2,0,2\}$ already have two endpoint pairs each but no mutual one.

For the actual observation send the bit indicating that the corresponding designated endpoint occurs. Given $L,U,Z$ and all these bits, the possible $Y$ have no separation on $J$. At a zero bit only the center and the other endpoint remain. Thus the exterior projections are injective and separated, with at most $T^m$ choices. This is the reason arbitrary exterior length is affordable. For a matched pair let $t,t'$ be the probabilities of bit one in the two respective noise cases given this context. They may be set to zero on impossible cases. Consequently
$$
 H_Q(Y\mid L,U,Z)+H_Q(Y'\mid L,U,Z')
 \le 2m\log T+\tfrac13\sum_{i\in J}\mathbb E_Q\sum_{\rm matches}[h(t)+h(t')]+o(k), \tag{2}
$$
where $h$ is binary entropy. We used the marginal noise estimate and boundedness of $h$.

The marginal probabilities of the two designated letters are at least $t/3$ and $t'/3$ up to the respective noise errors. The three designated pairs are disjoint as events in $(D_i,D'_i)$. Using the product approximation above, if $\rho$ is the mean fraction of hits under $Q$ then
$$
 \sum_{i\in J}\mathbb E_Q\sum_{\rm matches}tt'\le 9k\rho+o(k).
$$
No independence after revealing both noises is assumed here.

For $v=\max(t,t')$, $s=\min(t,t')$ we have
$$
 h(v)+h(s)\le\log 2+0.0016+26vs.
$$
When $v<0.1$ use $2h(0.1)<\log2$. Up to $v=0.25$ use $h(v)\le h(0.25)$ and $h(s)\le\log(1+e^{-2})+2s$. Above that use $h(v)\le\log2$ and the same tangent bound with slope $6.5$. Substituting in (2) and comparing to (1) forces
$$
 2\ell\le\log2+0.0016+78\rho+o(1).
$$
This fails for $\rho\le0.0001$. If no uniform exponential estimate held one could pick a subsequence with $-\log P(\text{failure})/k\to0$, justifying the starting contradiction.

## A common reference

Take three branches from the same start. Suppose the separation patterns of the second and third relative to the first, for a fixed $j=2$ or $3$, differ at $o(k)$ sites with probability $e^{-o(k)}$. Repeat the conditioning proof with total correlation (sum of the three marginal entropies minus joint entropy, all conditional on the start). It is bounded by $d$ by the product chain rule. Disclosing one site triple drops it by at least the total correlation at that site, since conditioning the remaining variables on the other branches' disclosed letters can only reduce their marginal entropies. Thus the same transcript proof gives an $o(1)$ average total variation error to three independent site marginals.

Given the start and transcript, retain in each site marginal the offsets of probability at least $\tau_k$, forming $A,B,C_0\subseteq[-2,2]$ respectively. Choose $\tau_k\downarrow0$ sufficiently slowly that the mean product-law probability of a pattern disagreement is $o(\tau_k^3)$. Then outside $o(k)$ expected sites every triple in $A\times B\times C_0$ agrees. Denote the number of endpoint pairs contained in $A$ by $e(A)$, and similarly for the other two supports.

At such a site $e(A)+e(B)\le3$. Indeed, if no pair in $A\times B$ has distance $j$, the endpoint matching above hits at least one missing endpoint in each matched decision. Otherwise for one $a\in A$ **all** members of $B$ have distance $j$ to $a$, by comparison with any one element of $C_0$. The two possible letters are not at distance two from each other, hence $e(B)=0$. The small threshold ensures all three supports are nonempty.

In each of the first two branches report the exceptional positions where the offset is outside its retained support and their values. This costs $o(k)$ in conditional entropy, by subadditivity and the bound $5\tau_k$ per position. On the rest only noise cases with both endpoints retained need a bit. Using the marginal noise estimate and the exterior list bound, the sum of their conditional entropies is at most
$$
 2m\log T+\tfrac13\log 2\sum_i\mathbb E_Q[e(A)+e(B)]+o(k)
 \le 2m\log T+k\log2+o(k).
$$
But $2\ell-\log2=0.0107808\ldots>0$. This contradiction implies some fixed positive linear radius and exponential failure rate, by choosing a subsequence otherwise. Union over pairs and triples proves part 3. It would be invalid to treat the target pattern from one pair as independent of the reference branch in the other pair.

## A lower rate threshold for the two absolute distances

For two branches with a **common start**, part 2 holds with some positive linear radius (no longer claiming $0.0001$) whenever
$$
 \ell-\Delta/k\ \ge\ \tfrac49\log2+\eta
$$
for a fixed $\eta>0$. The proof charges centers in opposite directions for twos and threes.

Use the same threshold argument with two branches. For any fixed target pattern, at all but $o(k)$ expected sites either **all** cross pairs in $A\times B$ have the target distance $j$, or **none** do, according to the target bit. In the first case both tie counts vanish. In the second $e(A)+e(B)\le 3$, and equality has just these possibilities, up to interchange.

| Forbidden distance | $A$ | $B$ |
|---|---|---|
| 3 | $\{-2,-1,0,1,2\}$ | $\{0\}$ |
| 2 | $\{-2,0,2\}$ | $\{-1,1\}$ |

For an elementary finite verification run over the 31 nonempty $A$. Form $B_{\max}$ by removing from $[-2,2]$ every letter at distance $j$ from a member of $A$. Count $e(B)$ for each nonempty subset of $B_{\max}$. The [checker](../checks/branches.py) exhausts these cases.

Let $J_1,J_2$ indicate a tie at the two realized noise values. Let $C_1,C_2$ indicate that the redraw equals its observation there. In place of one whole bit per tie, charge
$$
 B_* = J_1(1-C_1)+J_2(1-C_2).
$$
This is a valid **expected** cost in bits. After reporting exceptions, use independent fair signs on tie sites and impose a sign only where the word is off-center. For each complete sign choice the matching words project to an injective separated exterior, of size at most $T^m$. Summing the resulting cylinder masses gives at most $T^m$. The log-sum inequality gives the charge plus $m\log T$ in nats per branch after conversion. No center mask is transmitted. Under $P$ each $(Y,Z)$ has the original product noise given $Y$, so both total center counts concentrate exponentially about $k/3$. Under $Q$ their expected sum is $2k/3+o(k)$ since $d=o(k)$.

* For threes, add $(C_1+C_2)/3$ to $B_*$. Where the tie counts sum to at most two, this costs at most $2/3+2(J_1+J_2)/3$, at most $10/9$ on average. In the equality case the first branch costs at most one and the second is fixed at offset zero, contributing $1/9$ on average.
* For twos, subtract $(C_1+C_2)/3$ from $B_*$. Where the tie counts sum to at most two the expectation is at most $2/3$. In the equality case the even offsets force a center precisely at noise zero and the odd offsets precisely at nonzero noise. The tie counts give mean one and the expected center sum is one. The modified cost is again at most $2/3$.

All averages above allow errors summing to $o(k)$ from the marginal noise estimate, exceptional sites and discarded letters. Undoing the adjustment gives $\sum_i\mathbb E_Q B_*\le(8/9)k+o(k)$ in both cases, contradicting (1). For $k=n$ the rate threshold is $R_*=7\cdot2^{4/9}/3=3.17517666\ldots$, below even the known constructive rate.

## Requiring a confusable exterior

For any fixed $J$, draw a uniform word, then on every exterior site independently choose a uniform adjacent pair containing its letter. Conditional on these pairs the word is uniform on the surviving code. Projection to $J$ is injective and separated. If $M$ is the original size, a specified tuple of pairs retaining $b$ words has probability $b/(M2^m)$. Thus
$$
 \Pr\{b<M(2/7)^m e^{-\epsilon k}\}\le e^{-\epsilon k}.
$$
Run both observations from this common start **inside that projection**. For $\Delta=o(k)$ the lower threshold just proved applies whenever $k/n$ exceeds
$$
 \frac{\log(3.5/T)}{\log(3.5/R_*)}=0.54929413\ldots
$$
by a fixed margin. Hence both kinds of separation occur linearly often between branches, all inside $J$, with exponential control even for target patterns chosen from the start and the exterior pairs. The corresponding threshold for the full conclusions 1–3 is obtained by allowing a sufficiently small positive projected deficit per site in the strict inequalities above. This exterior experiment changes the law. It cannot be identified with the unrestricted redraw on a small block.

These are constraints on actual codes. They do not force a rate loss. In particular all the events concern at most a few branches at once before taking a union bound. The possibility of simultaneous consistency across **different choices of the block or observation channel** remains open.
