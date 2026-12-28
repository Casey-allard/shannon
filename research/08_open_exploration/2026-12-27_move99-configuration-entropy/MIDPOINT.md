# A two-step estimate using actual common boxes

[PARITY](PARITY.md) rules out transferring the ambient entrywise law across a code projection by PSD order. Here a genuine intermediate word lies in a common box. The [earlier separator proposal](../../05_exact_theta_stages/stage26_theta_c7/integration/CYCLE6_FUSED_BLACKBOARD.md#L141) counted candidate observers. We bound the operator for each possible set of two-step separations and allow the endpoints to predict that set using two different rules.

Take [PREFIX](PREFIX.md) notation. Suppose a subset $U$ of size $M=T^n e^{-o(k)}$ consists of centers with $\alpha(S_x)\le L$. For failure at $2.8$ one can take all failing centers along a subsequence where their fraction is bounded below, with $L=2.8^k$. Keep only $U$. Let $W$ be the physical tail kernel $K$ on $U$ restricted to good ordered pairs, with the table tolerance taken in a transpose-invariant norm. Transposition conjugates the first amplitude and preserves the second, so $W$ is symmetric. The argument also applies with $L$ any uniform upper bound on the number of good partners of a center whose tails lie in a single edge box, even if $\alpha(S_x)$ is much larger.

Give each triple $(x,y,z)$ probability $W_{xy}W_{yz}/Z_0$. By the constant mode and the exponentially small mass of bad pairs proved in PREFIX,
$$
 Z_0=\|W\mathbf1\|^2\ge (\mathbf1^\top W\mathbf1)^2/M
 \ge M T^{2k} e^{-o(k)}.
$$
The opposite bound $Z_0\le MT^{2k}$ follows from $0\le W\le K$ entrywise and $\|K\|\le T^k$. A two-step path has no exterior gap three. Write $D=D(x,z)$ for its set of exterior twos, $j=|D|$ and $i$ for the count of exterior ones.

## The midpoint inequality

For every feasible endpoint pair,
$$
 (W^2)_{xz}\le L u^{i+2j}. \tag{1}
$$
On a gap two the intermediate letter is forced to the midpoint. On a gap one it is one of the two endpoints. Where the endpoints agree choose independently one of the two incident edges uniformly. Together these choices give a product of cliques. Each eligible $y$ making $a$ changes on the agreement sites has inclusion probability $2^{-a}$ and contributes $u^{i+2j}u^{2a}$ to the square. As $u^2<1/2$, averaging the occupancy proves (1). Occupancy is at most $\alpha(S_x)$ because any two intermediate tails in the same box are confusable, hence their prefixes are distinct and independent in $S_x$.

For any specified $E$ in the exterior let $G_E$ retain only entries of $W^2$ with $D=E$. Then
$$
 \|G_E\|\le L T^k(2u^2)^{|E|}. \tag{2}
$$
Fix the signs of the twos on $E$. Partition words by their letters there. Each starting slice pairs with a unique translated slice, and these destination slices are disjoint. Off $E$ the majorant in (1) uses $J$ on the prefix and $P$ on the remaining exterior. On each fixed slice this PSD tensor restricts to norm at most $T^k$, since replacing $J$ with $T P$ gives $T^k I$ on that slice. Cauchy–Schwarz in the same Gram bounds every rectangular cross block by $T^k$ in operator norm. Take absolute values of test vectors before applying entrywise domination. Summing over the $2^{|E|}$ signs gives (2).

## Conditional entropy from agreement of predictions

For every pair of rules assigning subprobabilities $p_x(E),q_z(E)$ based on the respective endpoints,
$$
 \mathbb E\!\left[(2u^2)^{-j}\sqrt{p_X(D) q_Z(D)}\right]
 \le L T^{-k} e^{o(k)} . \tag{3}
$$
Here capital $X,Z$ in expectations denote the endpoints. For each $E$ apply (2) to the vectors of square roots. Each family has total squared norm at most $M$. Cauchy–Schwarz over $E$ and division by the triple normalization prove (3).

Take the rules to be the true conditional laws. By symmetry and Jensen,
$$
 H(D\mid X)\ \ge\ k\log T-\log L+\mathbb E j\log(1/(2u^2))-o(k).
$$
This also bounds the sum of the two realized conditional surprisals from below with exponentially small exceptions for any fixed positive slack per $k$, by Markov in (3). In particular two endpoint lists of size at most $h$, however chosen, both cover the realized $D$ with probability at most $h L T^{-k}e^{o(k)}$. This does not preclude one endpoint alone predicting $D$ on a positive fraction. If a list at one end uses a common menu of $m$ possibilities, the corresponding bound is $\sqrt{hm} L T^{-k}e^{o(k)}$. All these conclusions survive conditioning both endpoints to lie in the same set of marginal probability $e^{-o(k)}$. Its joint probability is at least the square of that marginal by PSD of $W^2$.

## A better bound on localized twos

For exterior weights $0\le t_s\le1$,
$$
 \mathbb E\prod_{s\in D} t_s\le L T^{-k} e^{o(k)}
 \prod_{s\ {\rm exterior}}(1+2u(1-u)t_s). \tag{4}
$$
Write $A_2$ for distance-two adjacency and $Q=P^2/w$. The needed direct comparison is
$$
 0\preceq P+t u^2 A_2\preceq
 (1+2u(1-u)t) I+(u+(2u-1)u t) A .
$$
For the lower inequality check the four frequencies at $t=1$ and use convexity. For the upper inequality the difference equals $tw(P-Q)$ since $w(P-Q)=2u(1-u)I+(2u-1)u A-u^2 A_2$. Thus the tensor of upper comparators on the exterior with $TP$ on the prefix restricts to the scalar $T^k$ times the indicated product. Apply (1) entrywise before this PSD comparison. This proves (4) and improves the product factor from summing (2). Taking $t_s=1$ on a prescribed region and zero elsewhere bounds the probability that all twos lie there.

## What these estimates can decide

For $L=2.8^k$ the entropy has linear term $k\log(T/2.8)$. For a fixed bound on actual box occupancy the term improves to $k\log T-O(1)$. [Translated suffixes](SUFFIX.md) show that the latter case is compatible with almost full independent selection. It can also be imposed on any hypothesized failing family. The common boxes capture only some of the compatible prefix assignments.
