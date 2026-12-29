# A collision gap for random encoders with bounded memory

**Written proof for review, conditional on the [continuation theorem](SWITCH.md#most-cuts-of-a-theta-rate-code-must-have-unbounded-width).** [G137](../G137.md) asks if sampling with occasional conflicts evades the stationary trellis barrier B91. The old argument needs a separated output family. Here even full support is permitted. We use the conditional updates of [Move 99](../../2026-12-27_move99-configuration-entropy/SWEEPS.md) to recover separation on bounded intervals in the limit.

Fix $W<\infty$ and $\delta>0$. Let $\pi$ be a law on $n$ letters of $C_7$. Suppose in some order at least $\delta n$ prefix/suffix probability matrices are mixtures of at most $W$ product laws (nonnegative rank at most $W$). The mixtures need not be consistent across cuts. With [these energies and coupling maxima](THREE_ENERGIES.md), for some $\epsilon(W,\delta)>0$ and all sufficiently large $n$,
$$
 T^n E_C(\pi)\ge e^{\epsilon n},\qquad
 g_C(\pi)-g_Q(\pi)\ge\epsilon n,\qquad
 E_Q(\pi)/E_C(\pi)\le e^{-\epsilon n}.
$$
This includes variable transition rules with a bounded hidden state at fixed block boundaries, by conditioning on that state when past and future are independent given it. It excludes attaining theta by the inverse collision probability or the full energy objective at any nonnegative exponent in this class. It does not exclude improving the lower bound.

## What near equality forces

Write $P=I+uA_1$, $C=I+A_1$, $T=7/(1+2u)$ as in [G129](../G129.md). Set $G=g_C+n\log T-H(\pi)$. We prove $G$ is uniformly positive per site. Indeed
$$
 0\le G\le\log(T^n E_C),\qquad
 G\le(p+1)(g_C-g_Q)+n\log(1+2u\gamma^p).
$$
For the first assertion $g_C\ge g_P\ge H(\pi)-n\log T$ by entrywise comparison and the constant Fourier term of $P$. Also $\log E_C\ge g_C-H(\pi)$ by relative entropy against the independent pair conditioned on confusability. For the second use the Fourier interpolation of (1) there with $P$ in place of $S$ and $\gamma<1$ in place of $\lambda$,
$$
 E_Q^{p+1}\le E_P^p T^{-n}(1+2u\gamma^p)^n,\quad E_P\le E_C.
$$
All transfers from energy inequalities to $g_K-H(\pi)$ use uniform empirical types over repeated words as in (4), approximating joint tables for $P,Q,C$ simultaneously for real margins. Once $G\ge cn$, choose fixed $p$ with $\log(1+2u\gamma^p)<c/2$. Both the coupling gap and the actual energy ratio then follow, the latter by dividing the display by $E_C^{p+1}$.

Suppose instead $G=o(n)$ along a sequence. In an optimizing $P$ coupling let $m$ be the expected number of different coordinates. Its support is confusable, hence
$$
 m\log(1/u)\le g_C-g_P\le G.
$$
So $m=o(n)$ and $0\le g_P\le H(Y|X)\le n h(m/n)+m\log 2=o(n)$ by encoding changed positions and signs, with $h$ binary entropy. Thus $g_C=o(n)$ and $H(\pi)=n\log T+o(n)$.

## Localizing the contradiction

For any partition into blocks,
$$
 g_C(\pi)\ge\sum_B\mathbb E\,g_C(\pi_{B|B^c}).
$$
Starting at $\pi$, update each block once using an optimal conditional self-coupling given its current exterior, with fresh randomness. Every step preserves the law. Endpoints are confusable and determine the path, since each coordinate changes at most once. The chain rule conditional on the starting point gives exactly the sum displayed for the endpoint conditional entropy.

Partition into chunks of a fixed large length $L$, assigning each marked cut to the site just before it. Discard an incomplete chunk. At least $\delta n/(3L)$ chunks contain at least $\delta L/2$ marks for large $n$, by counting. In each take the interval $B$ between first and last marks. Both its length and number of internal marks are at least $\delta L/3$ for large $L$. Use these disjoint intervals and one remainder $R$ as the partition.

Condition on any positive-probability exterior of an interval. All internal marked matrices still have nonnegative rank at most $W$ by restriction and normalization. If its support is separated then it has size at most $\exp((\log T-\eta)|B|)$ for $\eta>0$ depending only on $W,\delta$, by SWITCH with width $2^W$ and density $\delta/3$. Indeed each row support is a union of a subset of $W$ suffix sets. Choose $L$ large enough for this theorem and $2\log W\le\eta\delta L/12$.

For this fixed $L$ there is a uniform $\tau>0$ such that conditional $g_C\le\tau$ implies conditional entropy at most $(\log T-\eta/2)|B|$ pointwise. Otherwise take a convergent subsequence at fixed length and marks with $g_C\to0$. Mixtures of $W$ product laws form a compact set. The limit support is separated, since two distinct confusable atoms of positive limiting mass would allow moving a fixed small mass from both diagonal positions to the two off-diagonal positions, giving positive conditional entropy bounded away from zero. Entropy continuity gives the contradiction.

The update inequality bounds the expected number of exceptions by $g_C/\tau=o(n)$, each costing at most $L\log7$. Removing exterior conditioning costs at most $2\log W$ per interval. Indeed for left and right exteriors $A,D$,
$$
 I(B;A,D)\le I(BD;A)+I(AB;D)\le2\log W
$$
by the chain rule and the latent mixture indices. For the remainder the constant Fourier bound and updates give $H(R|\text{all intervals})\le |R|\log T+o(n)$. Therefore
$$
 H(\pi)\le n\log T-(\eta/4)\sum_B |B|+o(n)
$$
where the sum covers the selected intervals only. Their total length is at least $\delta^2 n/9$, a contradiction.

The graph-specific input is SWITCH. Repeated optimal pentagon diagonals or keyed optimal four-letter pentagon blocks have width one at block boundaries and no collision gap. No continuation theorem for W32.3 or Haemers' graph is assumed. Growing width remains open and arbitrary slow divergence is compatible with theta attainment if $\Theta=T$, by repeating progressively better finite codes.
