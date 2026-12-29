# A finite horizon criterion for Shannon capacity

[CLUES entropy contraction](CLUES.md) · [Local neighbor redraw](LOCAL_TREES.md)

The local handoff loses a hidden code and can create conflicts after three steps. Optimize the memory along the walk. Unlike a test of decoder uncertainty at one center (B94), this uses agreement between two branches originating at the same state. It gives a necessary and sufficient condition for equality with Lovász. It does not yet decide it.

## Experiment

Use a finite stationary Markov chain of states $S_j$ with label $X_j=x(S_j)\in\mathbb Z_7^n$. Transitions have a mark $Z_j$. Given the current state, sample a mark and next state independently of the past, with mark law $W_n(\cdot-X_{j-1})$, where $W=K/s$ and $w=(u,1,u)/s$. Require reversible marked flows (swapping states leaves the joint law with mark unchanged), so the backward channel is also exact. Define in nats
$$
 \delta=n[H(w)-\log s]-H(X_1\mid S_0,Z_1),\qquad \rho=14/15.
$$
The benchmark $H(w)-\log s=(2u/s)\log(1/u)$ is the mask threshold of LOCAL_TREES.

For horizon $k$ require that every positive probability walk of length $2k$ has end labels equal or separated. Equivalently from each state the possible labels at any one fixed time $j\le k$ are a code. Reverse one path and concatenate the other, adding backtracks to reach length $2k$. Conversely split at the midpoint. Ignore states of stationary mass zero.

Let $D_k(n)$ be the minimum of $\delta$. With $A_n$ the maximum code size,
$$
 \frac{1-\rho}{1-\rho^k}\left(\log T-\frac{\log A_n}{n}-\rho^k\log T\right)
 \ \le\ \frac{D_k(n)}n\ \le\ \log T-\frac{\log A_n}{n}.
$$
Thus **strictness is equivalent to a fixed finite horizon with a positive per-note deficit uniformly over all lengths**.

## Proof and extraction

For the upper estimate use a uniform word of an optimal code as state, draw the mark, then draw the next word independently from the posterior given that mark. The two states are exchangeable given the mark. Here $\delta=n\log T-\log A_n-(n\log7-H(Z_1))$.

For the lower estimate let $d_j=n\log T-H(X_j\mid S_0)$. By the all-input inequality of CLUES conditional on each starting state, since the input support is separated and the channel exact,
$$
 n\log7-H(Z_j\mid S_0)\le\rho d_{j-1}.
$$
The entropy chain rule gives
$$
 H(X_j\mid S_0)\ge H(Z_j\mid S_0)
 +H(X_j\mid Z_j,S_{j-1})-H(Z_j\mid X_j).
$$
Indeed further conditioning on $S_{j-1}$ removes any dependence on the initial state in the middle term. The last term is $nH(w)$. Hence $d_j\le\rho d_{j-1}+\delta$ with $d_0=n\log T$. Some starting state has at least $\exp(n\log T-d_k)$ possible labels at step $k$, proving the estimate.

## Finite optimization

Record the type of a state as its label and its sets of reachable labels at each time $1,\ldots,k$. Allow every type with separated sets, with set zero the singleton label. Allow edges precisely when for each $1\le j\le k$ the time $j-1$ set at either end is contained in the time $j$ set at the other. These inclusions suffice by induction. Aggregating the marked flow to types respects them and the channel constraints. Forgetting the original state can only increase conditional entropy of the next label. Thus optimizing over symmetric nonnegative marked flows of total mass one on this finite graph with linear mark marginals is exact. Conditional entropy is concave and continuous. Products give subadditivity of $D_k(n)$ in length. The limiting normalized minima increase weakly with horizon and their supremum lies between $\log(T/\Theta)/15$ and $\log(T/\Theta)$.

## A single probability suffices

Allow any reversible marked walk as above without support restrictions. Let $c_k$ be the probability that $X_0$ and $X_{2k}$ are **distinct** and confusable. Equivalently use two independent $k$-step branches from a common stationary state, by reversing the first half.

Then $\Theta=T$ iff for every fixed $k$ there exist walks along unbounded lengths with
$$
 \limsup \delta/n\le0,\qquad c_k\le T^{-n}\exp(o(n)).
$$
The necessity uses optimal codes as before. For sufficiency the following argument also quantifies the loss.

Fix a root and write $p$ for its terminal label law at step $k$, $b(x)$ for the mass of other labels conflicting with $x$, and $c=\sum p(x)b(x)$. Give each positive-mass label an independent exponential clock of rate $p(x)$. Select it when it rings before all conflicting neighbors. This is a separated set with expected size $\sum p/(p+b)\le A_n$. Its expected missed mass satisfies
$$
 \sum_x\frac{p b}{p+b}
 \le\sqrt{c\sum_x\frac{p b}{(p+b)^2}}\le\sqrt{c A_n}.
$$
Choose a best deterministic code for each root. The mean missed mass is at most $\epsilon=\sqrt{A_n c_k}$ by Jensen. The same bound holds at every earlier time $j$. Indeed given $S_{k-j}$ the terminal label is independent of the original root, so a best code based on this state does at least as well on average as the old root-dependent choice. Apply stationarity.

At time $j$ disclose a constant on the chosen code and the label itself outside it. The conditional disclosure entropy given the root is at most $L=\log 2+\epsilon n\log7$. Given root and disclosure the input is separated and the next mark still follows the channel. Hence $n\log7-H(Z_{j+1}\mid S_0)\le\rho(d_j+L)$ by conditioning and CLUES. Also $H(X_k\mid S_0)\le\log A_n+L$. Iteration gives
$$
 n\log T-\log A_n\le\rho^k n\log T+
 \frac{1-\rho^k}{1-\rho}(\delta+\rho L)+L.
$$
Under a strict gap, $A_n\le\Theta^n$ makes $\epsilon$ exponentially small under the stated hypothesis. Divide by $n$ and then let $k$ grow to contradict strictness. The proof needs no joint distribution of separated families at multiple times.

## Controls and missing implication

The LOCAL_TREES redraw is feasible at horizon one with mark the intermediate center. Its entropy is $nr+E_{\rm plant}\log F$, where $r=H(w)-\log s$, directly from the posterior. Jensen gives $\delta\le-\log\mu$ for relative density $\mu$. Its four-step conflicts need a separate check. A physical posterior has zero conflicts at all horizons, even after thinning or padding. The per-note deficit upper bound changes by at most the corresponding per-note rate loss. Exact theta codes on the pentagon, including keyed codes, have the analogous zero-deficit posterior using the pentagon theta channel (uniform output follows from equality in the second moment bound). No heptagon contraction constant is inferred for the pentagon, W32.3 or Haemers. The walk and clock arguments were independently reviewed. The unresolved part is to produce the stated laws at all fixed horizons or prove a uniform deficit at one horizon.

## The first horizon fails and the second costs entropy in one coordinate

Set $a=u/s$, $t=2a$, $v=1-t$. Use a uniform label as state, sample $Z=x+U$ with noise law $w$, and independently in each coordinate stay or jump by $2U$ equiprobably. Reflection about the mark gives reversibility. The next support is a product of translates of $\{0,\pm2\}$, separated. But $\delta/n=t\log(1/(2u))<0$. Four repeats of a nonzero scalar jump give $\pm1$ modulo seven. This also excludes every nontrivial translation-invariant walk on the labels alone with increments restricted to products of these even jumps.

Here is a scalar bound for arbitrary hidden states at exact horizon two. At a given state list the possible next labels relative to the present one. They are separated, contained in $[-2,2]$, and meet the three windows centered at $-1,0,1$. The only possibilities are

* even sets containing zero and any subset of $\{\pm2\}$,
* the pair $\{-1,1\}$, or a reflection of $\{1,-2\}$.

Write $P,O$ for stationary masses of the last two classes respectively. Reversing a unit jump exchanges a central mark with a side mark. Thus $v(P+O)=a(2P+O)$ and $P/(P+O)=v/a-1$ when nonempty. Only the pair contributes entropy, at most $v\log 2$ per state, at the central mark.

Even states with both jumps are centers. Split them into class A with no center reached by a jump and class B with at least one such jump. Call all other even states E. If a center at 0 jumps to a center at 2, then 4 is reachable in two steps. Hence every neighbor at $-2=5$ must lack a stay, since 4 and 5 conflict. That neighbor is necessarily of class O as it can jump back by 2. Reflect for the other orientation. Thus B has only one side which can jump to centers, and its other side always jumps into O when it jumps.

For each even side mark with jump probability $q$ use
$$
 h(q)\le -\log(1-p)+q\log((1-p)/p).
$$
Use $p=.40$ on both sides of A, $.38$ on the side of B jumping into O, and the trivial $\log2$ on the other side of B and the one possible jump side of E. The central mark is deterministic. Charge each linear term to its destination by reversing the flow. E and O each have at most one side mark of mass $a$ available for reverse jumps. Hence the total entropy is bounded by the stationary average of the following costs per state:
$$
 A:\ -2a\log .60,\qquad B:\ a\log(2/.62),\qquad
 E:\ a\log 3,\qquad P:\ v\log2,\qquad O:\ a\log(.62/.38).
$$
The first three are below $.309$. The last two averaged in their forced proportions are below $.290$. These inequalities and $r>.3097$ follow for $.9009688<\cos(\pi/7)<.9009690$ by monotonicity, for example using the log series $2\sum_{j\ge0}z^{2j+1}/(2j+1)$ at $z=(x-1)/(x+1)$ through $j=12$ with geometric tail bound. Thus $D_2(1)>0$. The estimate applies to independent products of scalar solutions. Coordinate projection of a general solution can destroy separation, so no uniform deficit follows yet.
