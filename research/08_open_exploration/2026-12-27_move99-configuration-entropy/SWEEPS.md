# Replacing each word once recovers the configuration exponent

B58 and [B62](COVERS.md) warn against treating individual alternatives as independent moves. Instead recompute the legal moves after **each** replacement. [M99.5](SWITCHING.md) ordered the physical coordinates. Here we order the **words** and allow a different displacement on every axis, in either direction, in one update. No partition into cliques is assumed.

## A finite matching identity

In a graph power with closed confusability $\sim$, let $U$ be an independent $m$-set. Write
$$
 P_x(U)=\{y:N(y)\cap U=\{x\}\}.
$$
Fix any order $x_1,\ldots,x_m$. A sweep replaces each $x_i$ once with a member $y_i$ of its **current** private set, including the possibility of staying. Every intermediate set is a code.

Between the initial and final sets form the bipartite graph of closed confusability using separate copies even for shared words. Each $y_i$ is adjacent to $x_i$ and to no $x_j$ with $j>i$. Consequently the matching is unique, by successively matching $y_1,y_2,\ldots$. Given the initial set and the unordered final set, this matching recovers every assignment. Fixed order then recovers every intermediate code. The same applies to an adaptive deterministic order given by the history, padding early termination with stays.

Conversely if two codes have a unique perfect matching in this graph then **some** sweep connects them. Label the matching $x_i y_i$ and insert $j\to i$ for each off-diagonal incidence $x_j\sim y_i$. A directed cycle would give a second matching. In a topological order the earlier outputs are independent by final legality and every later input is separated from the new output. This proves the converse. Existence of an unordered match without uniqueness would be insufficient.

## Stationary updates

Let $\mathcal F$ be any nonempty family of independent $m$-sets. Consider a probability law on orderings of its codes and $m$ Markov kernels $K_i$ on these ordered states. Each kernel changes only slot $i$ to a private replacement and preserves the law. Let $h_i$ be its mean output entropy given the current state, in nats. Then
$$
 \boxed{\sum_{i=1}^m h_i \le \log|\mathcal F|.}
$$
Start in the given law and apply each kernel once in fixed order. Stationarity and the entropy chain rule give the left side for the path conditional on the initial ordered state. The matching identity equates it to the entropy of the final **unordered** code given that state. This removes the potentially extensive $\log m!$ cost. The fixed-order inequality also holds without stationarity if the entropy at each step uses the actual evolving distribution.

For maximum codes each $P_x$ is a clique, since two separated private options would replace one word by two. Removing one word leaves a set to which **every** legal addition is confusable with the removed word by maximality. Thus, for any family of maxima, use its uniform law with uniform ordering and conditionally resample the slot among completions in the family. In particular in any connected component $\mathcal F$ of the graph of maxima linked by single replacements,
$$
 \mathbb E_{U\in\mathcal F}\frac1m\sum_{x\in U}\log |P_x(U)|
 \le \frac{\log|\mathcal F|}m.
$$
All completions then belong to the component. No mixing estimate is needed.

## Sharp asymptotic statement

Let $P=\log\Theta(G)>0$ and $C(G)$ be the [endpoint configuration entropy](PROFILE.md). Take the supremum of limsups of $\sum_i h_i/(nm)$ over such stationary systems with $\log m=nP-o(n)$. Its value is **exactly $C(G)$**. One can require uniform laws on all ordered independent $m$-sets in a regular induced set $S$ and the following simple updates.

The upper bound follows immediately by counting. For the lower bound choose the regular sets in the [profile formula](PROFILE.md#an-equivalent-test-using-regular-induced-graphs) with common closed degree $D$, $|S|/D=e^{nP-o(n)}$, $\log D/n\to C(G)$. Take $m=\lfloor e^{-\sqrt n}|S|/D\rfloor$. Greedy selection ensures such codes exist. At a slot propose a uniform closed neighbor in $S$ of its current word. Stay if the proposal conflicts with another slot. The kernel is symmetric since forward and reverse legal changes have probability $1/D$, so it preserves the uniform law.

Given the other slots, the old word is uniform on $R=S\setminus\bigcup_{j\ne i}N(x_j)$, of size at least $|S|-(m-1)D$. At most $D|S\setminus R|$ ordered edges can leave $R$. Hence mean rejection probability is at most
$$
 \frac{(m-1)D}{|S|-(m-1)D}=o(1).
$$
Every accepted non-stay output contributes $(\log D)/D$ to the entropy of its row. Thus $h_i\ge(1-o(1)-1/D)\log D$. This proves equality, also trivial at zero. The choice of $m$ preserves the limiting rate and need not give exact maxima.

For the heptagon positive entropy here would imply strictness by [PROFILE](PROFILE.md). The same proof works on the pentagon, where it gives zero at the endpoint, including on nonlinear keyed codes. No complement or Haemers identity is used.

## An adversarial formulation

Fix $b>0$. Starting from a code, at each turn choose one unprocessed original word and offer at least $e^{bn}$ distinct currently private replacements. An adversary chooses the replacement. Only the chosen word becomes processed. A strategy guaranteeing $\delta m$ turns for fixed $\delta>0$ on a sequence at rate $P$ gives $C(G)\ge b\delta$ by the matching identity and the number of leaves, with integer rounding understood. Require distinct offered words within the turn only. Decisions of the strategy must be deterministic from earlier choices.

Conversely, if $C(G)>0$, for **any** $0<b<C(G)$ and $0<\delta<1$ there is a rate-$P$ sequence permitting this guarantee. Use the same regular $S,D,m$ as above. Draw $m$ independent uniform initial centers $X_i$. Give each its $D$ neighbors as a candidate list. For each center the expected number of other confusable centers is at most $\epsilon=(m-1)D/|S|=o(1)$. The expected fraction of options per list conflicting with some other center is also at most $\epsilon$. Finally the expected total number of ordered other-list conflicts divided by $mD$ is at most $\epsilon D$, since uniform neighbors of independent uniform centers are independent uniform points of $S$.

Discard centers involved in a center conflict. Remove options conflicting with another center or having other-list degree greater than $\sqrt\epsilon D$. These steps have expected discarded center fraction $O(\epsilon)$ and expected removed option fraction $O(\sqrt\epsilon)$ before whole-list discards. Choose a realization with both fractions tending to zero and discard lists losing over half. Keep the remaining $(1-o(1))m$ centers as the new initial code. The retained options are private against these centers. Lists need not be cliques or contain their centers.

Every adversarial choice now blocks at most $\sqrt\epsilon D$ options across all remaining lists. Until a fraction $\delta$ is processed, some unprocessed list retains at least $D/2-\sqrt\epsilon D/(1-\delta)$ choices, by averaging. This exceeds $e^{bn}$ eventually. Pick such a list by fixed ties. Consequently the supremum of zero and all attainable $b\delta$ equals $C(G)$.

In particular if Lovász equality holds on the heptagon, **from every initial code at that rate**, for every fixed $b>0$, there is a path of $o(m)$ updates after which only $o(m)$ labels have $e^{bn}$ or more private options. Indeed have the strategy offer all such options at any eligible unprocessed word until none exists. A shortest terminating path has length at most $\log N_n(m)/(bn)=o(m)$ by counting leaves. Processed words account for at most that many exceptions. This forces rapid loss of alternatives in some legal history even if every starting word has exponentially many. It gives no such assertion about a typical history.

This criterion uses whole-word replacements and does not require the signed clique condition. A positive limsup of entropy divided by $nm$ on a family of maxima, on a family at the limiting rate, or via a guaranteed sweep would suffice. Existence of any of them on the heptagon remains open.
