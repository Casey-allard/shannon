# A finite moment cannot give the exact value in the strict case

Use [shared masks](SHARED_MASK.md) notation. Put $c=\Theta(C_7)$ and $\delta=\log(T/c)$. The guard construction for [hard scores](GUARD_SCORE.md) only fools a statistic. Here the guards carry genuine independent messages and choose the **positions** at which all seven notes are used. We drop the assumption that a fixed moment could certify a smaller exact capacity by matching a construction.

For every finite integer q and every integer $b\ge2$,
$$
 \log(U_q/c)\ge
 \frac{\delta-\log(\|X\|_q/(1+2u))}{b+\log b/\log c},
 \qquad X=1+2\operatorname{Bin}(b,u)/b.
$$
The same statement holds replacing the guard overhead $\log b/\log c$ by $\log(3/(1+2u))/\log c$. For the first formula the proof also works for real $1\le q<\infty$.

**Consequence.** If $c<T$ then $c<U_q$ at every finite q. Indeed $\|X\|_q\to 1+2u$ by bounded convergence in probability. Quantitatively
$$
 \log(\|X\|_q/(1+2u))\le q/[2b(1+2u)^2]
$$
by $\log(1+x)\le x$ and the exponential moment bound for a sum of b independent centered variables of range length $2/b$. Thus any certified upper bound on a finite moment also bounds c via the displayed inequality. No such new numerical bound is claimed. If $c=T$, all levels equal c.

## Construction

For m groups of b sites choose one free position in each group. Encode this schedule by a distinct guard word in a separated code of length l, the least length with $A_l\ge b^m$. Each branch uses the same maximum code on the remaining $(b-1)m$ ordered sites, and permits all $7^m$ strings on its free positions. This **is not a zero-error code**. Its role is a test input to the moment minimization. Use the uniform law on the entire set. Distinct guards cannot collide even at full overlap. Within the same branch the two data words must be identical. Each free site contributes $(1+2\mathbf1[i\in S])/7$. Consequently averaging the branches gives the exact norm
$$
 \|Z\|_q=\frac{(\|X\|_q/7)^m}{b^m A_{(b-1)m}}.
$$
Product supermultiplicativity gives $\log A_j/j\to\log c$, hence $l/m\to\log b/\log c$. Taking inverse roots over $bm+l$ proves the claim.

## Fewer schedules suffice

Use $N=\lceil(3/(1+2u))^m\rceil$ distinct guards instead. Assign each an independent uniform schedule with replacement. For fixed masks, let R be the average over guards of the product of the m factors $1+2\mathbf1[i\in S]$ at their selected sites. Expand the qth power by sampling q labels with replacement. Each equality partition with h blocks has probability at most $N^{h-q}$. Conditional on that partition and one group's mask, block multiplicity k contributes at most $3^{k-1}X$, since the selected factor is at most three. Independent schedules on distinct labels and groups give total expected contribution at most
$$
 N^{h-q}(3^{q-h}\mathbb E X^h)^m\le(\mathbb E X^q)^m.
$$
The inequality uses $\mathbb E X^q\ge\mathbb E X^h(\mathbb E X)^{q-h}$ by positive correlation of increasing powers and Jensen. Summing over the fixed number of partitions and selecting one realization costs only a constant factor. The norm is now $\|R\|_q/(7^m N A_{(b-1)m})$. Use the least guard length with $A_l\ge N$ as before.

## An ordinary-set characterization at every level

For a set W write $d_S(W)$ for the number of ordered **distinct** pairs in W that collide under S, divided by $|W|$. For every fixed integer q and all sufficiently large n there are sets
$$
 |W_n|=U_q^{n+o(n)},\qquad \|d_S(W_n)\|_q=o(1).
$$
Conversely any such vanishing condition forces the limsup size root to be at most $U_q$, by testing the uniform law. This extends the flat-set reduction to all rates and makes the excess go to zero.

Take a minimizing law P at length n and sample N independent words, with N the largest even integer at most $1/(n b_{q,n})$. This grows exponentially by the three-letter code. Count collisions between distinct sample indices, including equal words. Divide by N to obtain D. Given sample and mask, D is $(N-1)$ times the expected fraction of colliding pairs in a uniform perfect matching on indices. Given just the mask, the count in that matching has law $\operatorname{Bin}(N/2,Z_S)$. Jensen and expansion by equal indices yield
$$
 \mathbb E_{\rm sample,S} D^q\le C_q\sum_{j=1}^q N^j\mathbb E_S Z_S^j
 \le C_q\sum_{j=1}^q (N b_{q,n})^j=o(1).
$$
Fix a sample achieving this bound. Repeated words collide for every mask, so deduplication removes $o(N)$ indices and the normalized remaining count increases by at most a factor $1+o(1)$. This argument does not supply a separated set under the full mask. On the pentagon the optimal diagonal code has zero excess for every mask, as required. The proof uses only the independent code rate and the stated endpoint, with no new claim on W32.3 or Haemers.
