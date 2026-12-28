# Allowing selective deletions at every step

The [guard example](ACTIVATION.md) distinguishes random deletion from a single well-chosen class. Can a code survive a succession of deliberately chosen cuts? Instead of discarding words, keep **all** children of each partition, evolve them separately and count all final codes. Unlike the feedback trees of B54 the branches here are chosen *after* inspecting the current constraints. No independence or validity between sibling codes is required.

## A necessary condition at the Lovász rate

Write $u=1/(2\cos(\pi/7))$, $b=-\log u$, $T=7/(1+2u)$ and $h$ for binary entropy in nats. Let $F_J(U)$ count all choices of a binary mask on $J$ for each word of $U$ that leave a code after adding the masks modulo seven. Only the final configuration must be legal. This includes all distinct-axis trajectories on $J$ in any fixed order. For a code $D$ on the same $n$ axes let $L_i(D)$ count its legal positive slides on axis $i$, including the empty slide. Put $L_i(\varnothing)=1$. Let $\Delta(D)=\log T-(\log|D|)/n$ for nonempty codes.

Suppose $C$ ranges over a sequence of codes of size $M=T^{n+o(n)}$. Fix $0<\tau<1/2$ and put
$$
\lambda=2\log(1/\tau),\quad A=1+(\lambda+\log2)/b.
$$
Eventually there is a nonempty state $D$ reached from $C$ in fewer than $\lceil\tau n\rceil$ steps. A step counts one used coordinate. They may be used in batches, each time retaining a subset and applying a valid binary reassignment on previously unused coordinates. With $m=|D|$,
$$
\Delta(D)\le 3\tau^2,\qquad
\frac{\log L_i(U)+\log L_i(D\setminus U)}m
\le A h(|U|/m)+3\tau
$$
**simultaneously** for every untouched axis $i$ and every $U\subseteq D$. The same inequality holds for negative slides by complementing the bits.

In fact, at this very state, for **every partition** into nonempty parts $U_j$ with $p_j=|U_j|/m$, **every** $1\le r\le\lceil\tau n\rceil$, and arbitrary $r$-sets $J_j$ of untouched axes chosen separately per part,
$$
\boxed{\frac{1}{m}\sum_j\log F_{J_j}(U_j)
\le A H((p_j)_j)+3\tau r.}
$$
Here $H$ is Shannon entropy in nats. The one-axis statement is the binary partition case. No condition is imposed between different parts after moving. In particular any subset of fraction $\beta>0$ has normalized log count per word per axis at most $3\tau/\beta+A h(\beta)/(r\beta)$. This is useful even for **fixed** $r$ large compared to $A/\beta$, without taking $r$ proportional to $n$.

In particular, deleting any $\le\tau m$ words leaves at most $m[A h(\tau)+3\tau]/\log2$ sinks and the same bound for sources in the remaining graph. These are $O(\tau\log^2(1/\tau))m$. For $\tau$ sufficiently small every untouched graph must contain a matching of size greater than $\tau m/2$ in its undirected version. Otherwise the endpoints of a maximal matching would cover all edges and their deletion would leave at least $(1-\tau)m$ sinks.

The small **logarithmic rate deficit** still permits an exponentially small retained fraction of the original words at fixed $\tau$. All remaining words have their original letters on untouched axes. The estimate is simultaneous within a state chosen for the given $\tau$. There is no assertion that one state works for all parameters.

## Counting at a prescribed deficit

Let $N_n(m)$ count the independent $m$-sets. Uniformly in feasible $m\ge1$ for fixed $\lambda\ge0$,
$$
\frac{\log N_n(m)}{nm}
\le \frac{\lambda+\log2}{b}\Delta +\log(1+e^{-\lambda})+o(1),
\qquad \Delta=\log T-\frac{\log m}n.
$$

To prove this take any subsequence on which $\Delta\to z$. Put $f(v)=h(v)+v\log(2u)$ and $v_*=2u/(1+2u)$. The limsup is at most
$$
z+f\big(\min(z/b,v_*)\big).
$$
At zero this is [M99.1](COUNTING.md). For $0<z<b v_*$ take fixed $z/b<v<v_*$, $f(v)<\eta<\log(7/T)$. The short row of the endpoint kernel through distance $vn$ is at most $(n+1)e^{nf(v)}$ by monotonicity of $f$ up to $v_*$. As in M99.1, keep the long part, stop at container size $(Te^\eta)^n$ and allow zero off-diagonal budget. There are at most $O(nT^n u^{vn})$ recorded vertices, exponentially fewer than $m$. The binomial count gives the limsup at most $z+\eta$. Send $\eta$ to $f(v)$ and $v$ down to $z/b$. At $z\ge b v_*$ use the unrestricted binomial estimate since $f(v_*)=\log(7/T)$.

Apply $h(v)\le\lambda v+\log(1+e^{-\lambda})$ and $v\le z/b$ in this expression. The coefficient simplifies since $b+\log(2u)=\log2$. Compactness of the deficit interval gives uniformity by contradiction along subsequences. The same bound can be used in [the anchored estimate](ANCHORS.md).

## Adaptive tree proof

Let $k=\lceil\tau n\rceil$. Process each branch until its cumulative number of used axes first reaches or exceeds $k$. At an internal node $V$ with $s$ words and depth $d<k$ in used axes, choose an ordered partition into nonempty parts $U_j$, a batch length $1\le r_V\le k$ and a set $J_j$ of $r_V$ unused axes per child maximizing
$$
g(V)=\frac{1}{r_V}\left[\frac{1}{s}\sum_j\log F_{J_j}(U_j)-A H((|U_j|/s)_j)\right].
$$
There are enough axes since $2k-1\le n$ eventually. Use deterministic tie breaking. One part with the zero mask available shows $g(V)\ge0$. For each child independently select a uniform valid reassignment counted by $F_{J_j}(U_j)$. Descend with those axes marked as used on that branch. Write $H_V$ for the entropy of the split.

By the chain rule the entropy of the entire history is
$$
\mathbb E\sum_{\text{internal }V}|V|\big(r_V g(V)+A H_V\big).
$$
Each path uses each axis at most once. A final word lies in exactly one original box $x+\{0,1\}^n$ among the boxes of $C$. It thus identifies the original word and all bits. The ordered leaf sets recover every decision by deterministic replay from the root, even on a zero mask. No bits are charged to a discarded word without also encoding that word.

List the leaf sets in depth-first order. Their positive sizes sum to $M$, so the list of sizes can be encoded by cuts in the $M-1$ gaps at cost at most $M\log2=o(nM)$. No tree shape is needed. Even the union of the leaf sets identifies the masks, after which the deterministic policy reconstructs the tree. For a fixed list the number of records is at most the product of $N_n(m)$ over leaves. Their deficits telescope exactly:
$$
\sum_{\text{leaves }W} n|W|\Delta(W)=nM\Delta(C)+\sum_{\text{internal }V}|V| H_V.
$$
The uniform counting bound and $A-1=(\lambda+\log2)/b$ give
$$
\frac1{nM}\mathbb E\sum_{\text{internal }V}|V|\big(r_V g(V)+H_V\big)
\le (A-1)\Delta(C)+\log(1+e^{-\lambda})+o(1)
\le \tau^2+o(1).
$$
Choose a uniform original word and a uniform index from $0,\ldots,k-1$ independently. Take the node $D$ whose batch contains this index along the word's path. Each node gets at most $r_V$ indices, so $\mathbb E g(D)\le\tau+o(1)$. The deficit is nondecreasing along each path. Its expectation at the sampled node is at most the final expected deficit along a uniform word, hence at most $\tau^2+o(1)$ by telescoping. Some realization therefore has $g(D)/\tau+\Delta(D)/\tau^2\le3$ eventually. This proves the simultaneous estimates.

## A concrete test at fixed block size

Take $\tau=1/1000$. Then $A<26$, $\Delta(D)\le 0.000003$ and fewer than $n/1000$ axes have been used. Two necessary properties of the **same** state follow.

1. On each untouched axis, removing at most $m/1000$ words leaves fewer than $0.31m$ sinks and fewer than $0.31m$ sources. In particular each original directed contact graph on these axes has an undirected matching larger than $m/2000$.
2. For **any** binary partition $D=U\sqcup V$, and **any** two blocks $J,K$ each of 256 untouched axes (possibly identical),
$$
\frac{\log F_J(U)+\log F_K(V)}{256m}
\le 0.003+\frac{26\log2}{256}<0.074 .
$$
This uses $h(.001)<.008$ and $.69<\log2<.694$. The [rational checks](checks/activation.py) verify the constants. The number 256 is just an example of a fixed block size where the entropy cost of one split is small. The theorem ranges over all admissible sizes.

A sufficient test of strictness is therefore to prove that every code of deficit at most $0.000003$, with fewer than $n/1000$ axes set aside, violates at least one of these properties for all large $n$. Equivalently one can use the full family of inequalities with another fixed parameter. Unlike [B53](../2026-12-27_move97-localized-extraction/AVOIDANCE.md), the second test allows all original mixed contacts to remain. It asks for many **jointly valid** changes within the two parts. Counting the same common translation once per word would give a false positive.

## How to try to contradict equality

For a set $Y$ of deleted words on one axis, count the remaining words whose outgoing neighbors **all** belong to $Y$. Each is a sink after deletion. Thus a sufficiently small set of common blockers cannot account for a large fraction of words. Apply the same test to incoming neighbors, or use an antichain in the remaining reachability order. A proof forcing one such violation on some untouched axis of every candidate state at a fixed $\tau$ would imply strictness. It would not identify the exact value.

The proof also works for the pentagon with its own $T,u$. Consequently a contradiction must use additional geometry. A single prescribed schedule or a test on one low-rate control cannot supply it. The [guard construction](ACTIVATION.md) shows why repeating the test at new states matters. Its checksum cut destroys current contacts, but later shifts may restore constraints. No new multiplicative functional or assertion about $G_{27}$ is used.
