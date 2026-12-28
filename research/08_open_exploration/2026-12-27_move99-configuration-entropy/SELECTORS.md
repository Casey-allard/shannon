# Nonlinear prediction with shared choices

[PARITY_EXCLUSION](PARITY_EXCLUSION.md) uses parity to bound the number of genuinely random tests at a fixed word. For individual report bits, we can drop all restrictions on how they are combined if this randomness budget is supplied. The input locations themselves can depend on both the word and the reports.

Use the same hypothetical $g_+=o(m)$ and sampled sets. Let $J=J(X,U)$ be any finite selector with
$$
 H(J\mid X)+H(J\mid U)=o(k).
$$
Its own entropy can be large. For each value of $J$ choose arbitrary subsets $A_i(J)$ of positions in $U$, with any overlap. Suppose
$$
 \mathbb E\sum_{i=1}^k |\{a\in A_i(J):X_a\text{ is an endpoint}\}|=O(k). \tag{1}
$$
An endpoint is a letter adjacent to the distinguished zero at that position. Count repeated uses across rows. Then for **every** choice of $[-1,1]$-valued functions $f_i$,
$$
 \frac1k\sum_i\left|\mathbb E[(F_i-\rho)f_i(J,U_{A_i(J)})]\right|=o(1). \tag{2}
$$
Take expectations conditional on the sampled sets and then average the absolute values. In particular no such family predicts the flags with vanishing Hamming error. The selector need not be a legal decoder available from the reports alone. This is a necessary restriction on descriptions of the flags even with access to the word.

## Adaptive singleton charge

Let $Y$ contain all reports, including $U$. For any side variable $L$ the chain rule for the general slack $G$ of [SILENCE](SILENCE.md) gives
$$
 \mathbb E G_L=G+I(X;L\mid Y)+I(Y;L\mid X).
$$
Indeed the channel cost increases on average by $I(Y;L\mid X)$ and its coefficient is two. Conditional laws are allowed to change.

For a set of positions selected by $J$, let $N$ be the expected number of selected interiors and $M$ the expected number of selected endpoints. Append to $J$ the list of selected interiors to make $L$. This costs nothing further given $X,J$. Given $Y,J$ the list is a subset of the observed selected silences with at most $M$ excess elements in expectation. The entropy bound in [GATE_COST](GATE_COST.md) applies unchanged. Conditioned on $L$ use the two-clique representation on these known interiors and the original factors elsewhere. The tilted Jensen argument applies to each changed law, yielding
$$
 N\log(s/2)\le G+H(J\mid X)+H(J\mid U)+\Phi(N,M). \tag{3}
$$
This uses no conditional independence after selection. In particular the cost of choosing among two forced pairs in GATE_COST is not needed here.

## Proof of (2)

Choose $B\to\infty$ so slowly that $B[g_++H(J\mid X)+H(J\mid U)+\Delta]=o(k)$ with $\Delta$ as in PARITY_EXCLUSION. Call a position heavy if used in more than $B$ of the selected sets. Record all heavy report values as $D$. At fixed $X,J$ the only positions with undetermined values are endpoints, even though their reports may now be correlated. By (1) the expected number of heavy endpoints is $O(k/B)$. Thus $H(D\mid X,J)=o(k)$.

Put $Z=(V,J,D)$ with $V$ the true marks. The two bounds needed in the connected-support argument of THINNING are
$$
 \begin{aligned}
 I(F;Z\mid C)&\le I(F;X,V\mid C)+H(J\mid X)+H(D\mid X,J),\\
 I(C;Z\mid F)&\le I(C;U,V\mid F)+H(J\mid U).
 \end{aligned}
$$
They follow by adjoining $X$ or $U$, respectively, since $D$ depends only on $U,J$. Both are $o(k)$. Therefore $I(C,F;Z)=o(k)$, exactly as in THINNING (2).

Color light occurrences by row order at each position. Each color is a set selected by $J$ with no repetitions. Sum (3) over colors and average over sampled sets. By homogeneity and concavity of $\Phi$ the total expected interior count $N_*$ satisfies
$$
 N_*\log(s/2)\le o(k)+\Phi(N_*,O(k)).
$$
This gives $N_*=O(k)$ and hence tightness of the number of light silences per uniform row by (1). All heavy bits are already in $Z$.

Finally the divergence of the true marks given $U,J$ from ideal thinning is at most $\Delta+H(J\mid U)$. Light supports reuse each position at most $B$ times. Apply [sparse inversion](PARITY_EXCLUSION.md#4-inverting-a-sparse-random-sample) on the light silences with $J,D$ supplied. The proof there establishes vanishing average signed correlation for any bounded score on their identities. Choose signs before thinning to align each original correlation, giving (2).

## Remaining issue

This permits genuinely nonlinear decisions on unbounded sets, including sets carrying many fixed reports. It does not supply the selector. For example a parity on many noisy positions would violate (1) but also lose its required wordwise bias. For more general functions a persistent bias alone need not force a small effective set. A next target is to exploit **both** conditional product laws to construct a selector or to prove that its description cost is unavoidable on the actual exterior.
