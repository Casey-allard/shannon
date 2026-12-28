# Expansion and the cost of long odd cycles

The [vertex deletion bound](TRIANGLES.md) is global. Here we select **one** subcode and **one** law on it for all selected positions. Within each remaining nonbipartite component even a small bipartite set must have a boundary of comparable mass.

The weighted ball method of [Axenovich, Cames van Batenburg, Janzer, Michel and Rundström, Lemma 2.1](https://people.maths.ox.ac.uk/michel/Papers/multicolour-ramsey-number-odd-cycles.pdf#page=3) uses a complete graph. Our selected colors cover only certain pairs. We use a gain in squared handle overlap to pay for removing the boundary. Unlike the volume bound B1, the payment can depend on the actual assigned component.

## A gain confined to bipartite components

Fix a heptagon code of size $M$, one separating coordinate assigned to each pair, $k$ selected axes and **one** triple $A_i=\{a_i,a_i+2,a_i+4\}$ per selected site. For every nonempty subcode $D$ restrict the assignments to it. Let $H_i(D)$ have the vertices whose letters lie in $A_i$, with exactly the edges assigned there between them. Let $m_D(x)$ count the sites at which $x$ is in a bipartite component (isolated vertices count). A word outside the three slices earns nothing there. With $b=1.0006$,
$$
 \sum_{x\in D} b^{2m_D(x)}\le T^n. \tag{1}
$$
In fact the right side can be $T^k$ if each summand is multiplied by $p_x=|\langle z,v_{t_x}\rangle|^2$ for **any** fixed unit vector $z$ on the remaining axes, where $v_{t_x}$ is the ordinary exterior tensor. The ordinary handle gives $p_x=T^{-(n-k)}$.

Use the [full four-letter dual basis](BALANCE_COMPONENTS.md) and $t=1/125$. For a counted occurrence with letter $a$, let $\sigma_x=\pm1$ be a proper two-coloring on its component. Put
$$
 d=\sqrt T\,t\sum_{j\in A_i\setminus\{a\}}c_{aj}d_{aj},\qquad
 U=(v_a\otimes h+d\otimes v_a)\oplus\sqrt t\,\sigma_x .
$$
Use coefficients $3/5$ toward the middle letter, $2/5$ from the middle and $1/2$ between the outer letters, an improvement from independent review. Normalize $U$ and extend the ordinary handle $h\otimes h$ by zero. Elsewhere use $(v_a\otimes h)\oplus0$. If both endpoints on an assigned edge are counted, the mixed terms contribute $t(c_{aj}+c_{ja})=t$, canceled by the sign term. If just one is counted the other letter must be outside the triple, making the single mixed term zero. Hence the word tensors are orthonormal. The relative squared overlap at a counted occurrence is at least
$$
 \frac{(1+t\sum_j c_{aj}R_{aj})^2}{1+t+Tt^2\sum_j c_{aj}^2/\lambda_0}\ge b^2
$$
by the dual norm estimate and [rational enclosures](checks/balls.py). Bessel gives both statements. This construction only uses actual assigned edges for orthogonality.

## One law for all graphs

Allow positive vertex weights $p_x$ from the exterior test, dropping zeros. Write $P_0=\sum_C p_x>0$, $\delta=\log(T^k/P_0)\ge0$, $\nu_x=p_x/P_0$. For the ordinary handle $\delta=\Delta$. Maximize
$$
 Z(D)=\sum_{x\in D}\nu_x b^{m_D(x)}
$$
over subsets and let $\mu$ normalize the maximizing weights on $D$. Then $Z\ge1$ and
$$
 \sum_x\mu_x^2/\nu_x\le e^\delta,\quad
 \nu(D)\ge e^{-\delta},\quad
 \mathbb E_\mu m_D\le\delta/\log b .
$$
The first two follow from (1) and Cauchy–Schwarz. For the last apply Jensen to $\mathbb E_\mu b^{m_D}\le e^\delta$. In particular under ordinary weights $H(\mu)\ge\log M-\Delta$. The law can depend on the assignment, subcode and choice of triples.

Write $F_i$ for the union of the nonbipartite components of $H_i(D)$. For any $U\subseteq F_i$ inducing a bipartite graph, let $\partial_i U$ denote its external vertex boundary within $F_i$. Then
$$
 \boxed{\mu(\partial_i U)\ \ge\ (b-1)\mu(U).} \tag{2}
$$
Indeed deleting that boundary from $D$ counts every vertex of $U$ at site $i$, preserving every previously counted occurrence on all remaining words. Maximality gives (2). More generally choose such $U_i$ simultaneously and set $B=\bigcup_i\partial_i U_i$. Then
$$
 \sum_{x\notin B}\mu_x(b^{|\{i:x\in U_i\}|}-1)\le\mu(B).
$$
This permits overlaps between the proposed deletions and accounts for gains only on survivors.

## Consequences for odd girth

If the shortest odd cycle of $F_i$ is longer than $2L+1$, every ball of radius $L$ in it is bipartite. A same-layer edge in breadth-first search would give an odd closed walk of length at most $2L+1$, hence an odd cycle. Thus (2) gives
$$
 \mu(B_i(x,j))\le b^{-(L+1-j)}\mu(F_i),\qquad 0\le j\le L+1. \tag{3}
$$
Use empty balls for centers outside $F_i$. This strengthens a cardinality estimate to a restriction under one common law. For example any two independent draws from $\mu$ have probability at most $k b^{-L}$ of an assigned edge in any of these residual graphs. If a different joint law $\pi$ always gives such an edge, the chain rule and binary data processing give
$$
 I_\pi(X;Y)+D(\pi_X\Vert\mu)+D(\pi_Y\Vert\mu)\ge L\log b-\log k .
$$
A joint law with second marginal $\mu$ even gives $I_\pi(X;Y)\ge L\log b-\log k$ directly by conditioning on its first word. The estimate also works with different centers chosen from a message, one per axis. It does not say all eligible edges are unlikely when sampled using a correlated exterior kernel.

For ordinary weights, $\Delta=o(k)$ implies that these residual graphs cover a positive fraction of words on typical axes. Indeed (1) and the entropy bound give $\mathbb E_\mu m_D=o(k)$, and [component balance](BALANCE_COMPONENTS.md) on $D$ for $\mu$ has right side at most $2\Delta$. Merging components by letter pair only decreases squared imbalance divided by mass by Cauchy–Schwarz. Connectivity via displacement two then gives $\mu(F_i)=3/7+o(1)$ for all but $o(k)$ axes.

## Keeping the graphs sparse while retaining rate

Suppose all selected graphs have no odd cycle of length through $2L+1$. For $\delta=o(k)$ there is a subcode $U$ with $\nu(U)=e^{-o(k)}$ on which, after discarding $o(k)$ selected sites, the following estimate holds at every remaining site and every word, relative to the original law,
$$
 \nu\{y\in U:xy\in H_i(U)\}\ \le\ e^{O(\delta)} b^{-L}.
$$
To see this, retain first the words with $m_D(x)\le 2\delta/\log b$. They have $\mu$-mass at least $1/2$ and hence $\nu$-mass at least $e^{-\delta}/4$. But the marked sites can differ from word to word. We give two ways to remove that dependence.

For any fixed $0<\eta<1$ choose a uniform set of $\lfloor\eta k\rfloor$ sites to discard. Provided $\delta=o(k)$, each retained candidate passes with probability at least $(\eta/2)^{2\delta/\log b}$ for large $k$, by sampling without replacement. Some choice therefore gives
$$
 \nu(U)\ge \tfrac14 e^{-\delta}(\eta/2)^{2\delta/\log b}.
$$
All remaining assigned triple edges have both endpoints in $F_i$. Since $\nu\le Z\mu$ on $D$ and $Z\le e^{\delta/2}$, (3) gives the claimed degree estimate with factor $e^{\delta/2}$. Alternatively, to discard only $o(k)$ sites choose a most frequent counted-site pattern among the candidates. Its mass is at least $\tfrac14 e^{-\delta}/\sum_{j\le2\delta/\log b}\binom{k}{j}=e^{-o(k)}$, costing a possibly larger log loss.

For $E$ omitted pairs start with an independent set of their graph of size at least $M/(1+2E/M)$ by random priorities and apply the ordinary result there. Thus the extra log loss is at most $\log(1+2E/M)$, which is $o(k)$ under the [deletion allowance](FLOWS.md). A bound on degree does not imply few partners in absolute number when $M$ is very large. The [Ramsey test](RAMSEY.md) identifies when density can be recovered.
