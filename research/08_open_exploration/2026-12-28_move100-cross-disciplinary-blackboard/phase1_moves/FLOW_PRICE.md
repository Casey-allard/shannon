# A one-letter test with opposite prices on entry and exit

[Stage 18](../../../02_discovery_stages/stage18/round4/trellis_r4b.md) found large counts flowing only one way. [Binomial](BINOMIAL.md) prices target multiplicities. Here one state price occurs on both sides, in opposite powers. Even a different table for every price vector suffices to construct actual codes.

Let G be a finite nonempty vertex-transitive channel graph, here the seven-cycle. For any finite nonempty state graph H take tables E independent in $H\boxtimes G\boxtimes\overline H$. Distinct triples starting at equal or adjacent states and emitting confusable letters must end at distinct adjacent states. Write $M_{ij}=\#\{x:(i,x,j)\in E\}$, counting **all** letters in one table, and let $\mathcal M_H$ contain all such matrices. Then
$$
 \boxed{\Theta(G)=\sup_H\min_{z>0}\max_{M\in\mathcal M_H}
 \frac1{|H|}\sum_{ij}M_{ij} z_j/z_i
 =\sup_H\max_{M\in\mathrm{conv}\mathcal M_H}\rho(M).}
$$
An upper bound requires a price vector for each H controlling every table. A lower bound requires one H and a response to every vector. The minimum exists since singleton transitions bound the largest price ratio on sublevel sets. On transitive H constant prices minimize by averaging log prices.

## Why the table can depend on prices

Replace the finite maximum by one over its compact convex hull. The payoff is convex in log prices and linear in the matrix. Minimax interchanges the two optimizations with an infimum inside. One can first use compact log-price boxes and take a convergent subsequence of maximizing matrices as the boxes expand. Each fixed price eventually belongs to every box. For $s>\rho(M)$ the positive vector $z=(sI-M)^{-1}\mathbf1$ satisfies $Mz<sz$. This proves the first expression is at most the second.

Draw tables independently with mean M, one shared table at each time for all paths. The expected total path count in k steps is $\mathbf1^t M^k\mathbf1\ge\rho(M)^k$. Keep a realization attaining at least the mean and the most frequent pair of endpoints. Distinct paths with confusable outputs from the same start have distinct adjacent states from first divergence onward. Thus at least $\rho(M)^k/|H|^2$ ordinary words separate. No table choices are sent.

## One prescribed family suffices

Write $a=|G|$. Use disjoint levels $i=0,\ldots,n-1$ of all words of length i with strong-power adjacency. Replace each word by $a^{n-1-i}$ mutually nonadjacent copies, retaining complete adjacency across edges. Each level has the same size. By convexity and symmetry take one log price per level.

Below the last level append any letter, emit it and enter a designated copy of the new prefix. At the last level allow exactly the completions of a given n-letter code C, emitting the final letter and returning to a designated empty prefix. These form **one** legal table. Distinct clones of the same source are nonadjacent. Appending propagates confusability and the return is safe by separation. The n average row costs are
$$
 a z_{i+1}/z_i\ (i<n-1),\qquad
 (|C|/a^{n-1})z_0/z_{n-1}.
$$
Their arithmetic mean is at least $|C|^{1/n}$. This proves both equalities. The pentagon diagonal gives $\sqrt5$ on two levels. Nonlinear codes work unchanged. No theta equality assumption is made on W32.3 or Haemers.

The census of states is exponential. [Mixed lengths](BINOMIAL.md#mixed-lengths-with-one-common-price) already gives geometric prices on these levels when the capacity is known. This reduction supplies no new estimate by itself.

## Exact entropy formulation and a test on the order of quantifiers

[F19-C2](../../2026-12-18_pan-math-synthesis/wave1/LEDGER.md#f19-c2--stationary-zero-error-sources-collapse-to-alphag) required separation already at length one. Impose stationarity only on the hidden states. Write U for a random triple $(I,X,J)$ and D for a random legal table containing U. Then
$$
 \log\Theta(G)=\sup_{H,U,D:\ I\sim J}
 [H(U\mid D)-H(I)]
 =\sup_{H,q:\ p_I=p_J}[H(q)-H(p_I)-L_{H\boxtimes G\boxtimes\bar H}(q)] .
$$
Here $I\sim J$ means equality **of laws**, q is the law of U and L is [graph entropy](RESET_COST.md). The first score is also $H(X,J\mid I,D)-I(I;D)$, with mutual information charging the choice of table. A constant D suffices in the unrestricted supremum.

For the graph entropy identity take D with marginal law m and inclusion vector f. The divergence of its conditional law given $U=u$ against m is at least $-\log f_u$ by restriction to tables containing u. Conversely condition a minimizing m on containing each u. The resulting mutual information is at most the average of these divergences, since changing the reference to the true marginal subtracts a divergence.

For any such m let M be its average transition matrix. Against the conditional law q given source i use reference weights $f_{ixj}z_j/(s z_i)$, of sum at most one for the resolvent choice above. Nonnegative relative entropy and stationarity yield $H(q)-H(p_I)+\mathbb E\log f_U\le\log s$. Let s decrease to the spectral radius. Conversely use the single layered table above without clones. Take a uniform codeword and a uniform phase in its n-step path. The state marginals agree including at the boundary. The conditional entropy given the source averages the chain rule terms for the word, giving $\log|C|/n$.

## Equal histograms of probabilities can still fake the answer

Take the open append example of [Reset cost](RESET_COST.md) and a disjoint second chain on the same levels with **no** within-level edges in the second chain. In the second chain drop the last letter of a nonempty prefix and emit any of three separated letters. This is legal since different sources there are nonadjacent. Choose either chain with probability half, a uniform source level among the m allowed in that direction, a uniform prefix, and uniform choices. Use a single table.

The two state marginals have exactly the same multiset of probabilities, their total variation is $1/m$, and all scalar entropy differences vanish. Yet the uncorrected rate is $\sqrt{21}>T$. No arbitrarily long path exists. Even allowing an arbitrary permutation of the state names on one side changes the problem. The last level of the append chain cannot be mapped into the edgeless last level of the other chain while preserving distinct adjacent states. A stationary construction has to match actual states or pay for the repair.

## What must be supplied beyond three letters

The stationary formulation isolates a test that does not count all legal triples. Take a single table and run the Markov chain of a balanced law q, drawing transitions independently given each successive state. Write $R=H(q)-H(p_I)$, states $S_t$ and letters $X_t$. Draw a random clique K containing the initial state and a random independent set D containing the final state by any fixed kernels on states, using independent private randomness. Denote the results by $K_0,D_k$ at distance k. Then
$$
 kR=H(X_1,\ldots,X_k\mid K_0,D_k)+I(K_0;D_0)-I(K_0;D_k).
$$
Indeed the full path has entropy $H(p_I)+kR$. Given the two observations the possible paths have pairwise separating output words. Distinct paths start in a clique and if their outputs are confusable they end in distinct adjacent states, impossible in the independent set. The conditional path entropy is therefore exactly the first term. The observations are conditionally independent given the path and their marginal information costs are invariant in k by stationarity. At distance zero the intersection determines the state. Subtract the chain rules at zero and k to obtain the formula.

In particular **every** such pair of observation kernels must lose at least $R-\log 3$ nats of mutual information in a single step. With graph-entropy minimizing kernels the initial mutual information is $L_H(p)+L_{\bar H}(p)-H(p)$. Keeping the final mutual information sharpens the imperfection-only test. Taking both observations to reveal the exact state can be very wasteful.

As a control use the pentagon two-step encoder with one root and five first-letter states arranged in a pentagon, returning on twice the first letter. Reveal the level and independently use a uniform incident edge and a uniform containing independent pair on the pentagon level. The phase bit is shared at both lags. At lag zero the extra information is $\frac12\log(5/4)$, at lag one it vanishes. The conditional letter entropy is $\log2$. This attains the precise excess over the one-letter maximum. A general assertion of zero loss would therefore fail. For the heptagon a universal upper bound on the minimum one-step loss strictly below $\log(T/3)$ would give strictness. If loss is larger, one must also control the conditional letter entropy in the **same** experiment.

### The loss alone already fails on the heptagon

Keep that same state graph and the same uniform five paths. Replace the physical letters on both steps by a proper three-coloring of the **distinguishable** pentagon pairs, with colors $0,2,4$ on the heptagon. Explicitly use $(0,0,2,2,4)$ in pentagon order. This preserves all required separations. There is one root and five states with no cross edges between the two levels. A clique reveals the starting level. On the outward step at most two paths are possible given the destination independent set, and on the return step at most two given the source clique. The conditional entropy never exceeds $\log2$, which the preceding kernels attain. Thus the minimum drop is exactly $\tfrac12\log(5/4)>\log(T/3)$ even for a valid heptagon encoder. This rules out bounding that term alone. Its large value here is paid for by the conditional entropy deficit $\log(3/2)$.
