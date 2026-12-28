# Sparse exterior boxes preserving the original prefix neighborhoods

B70 used translations to control prescribed contacts on finite trees. The [earlier feedback construction](../2026-12-27_move97-localized-extraction/REPLACEMENT.md) sought high occupancy after expanding axes. Here we make **every** exterior edge box sparse while preserving all projected neighborhoods. The new translations depend on the erased prefix, even for original labels that already have the same prefix. This tests precisely the premise that the box estimates of [MIDPOINT](MIDPOINT.md) can bound independent selection across many boxes.

## Statement

Assume $\Theta(C_7)=T$. Take any code $C$ of length $n$ and any prescribed $k$ prefix axes, $k\to\infty$, $k=o(n)$. For each original word append a suffix from a code depending only on its prefix. There is a choice with the following properties.

1. All original labels have the same number $N$ of copies. The new coordinates are exterior. Their number $l$ satisfies $k\ll l\ll n$ in the sense of little-oh ratios and $\log(T^l/N)=o(k)$. Thus the extension preserves a deficit $o(k)$ if the base has it.
2. Every exterior product of edges contains the tails of at most **36** extended labels, counting repetitions. For every copy of every original start, the set of original labels it can reach via confusable exterior words is **exactly** its old set. Consequently every $S_x$ in [PREFIX](PREFIX.md) is preserved, including after any test on the two prefix words.
3. Let $K'$ denote the extended tail Gram and $V$ the isometry sending each old label to the normalized sum over its copies. For a number $\delta=e^{-o(k)}$ independent of the two labels, uniformly for $x\ne y$,
$$
 (V^\top K' V)_{xy}=K_{xy}\delta(1+o(1)),\qquad
 (V^\top K' V)_{xx}=1 .
$$
This is an entrywise statement. No relative comparison for signed cancellations is asserted.
4. Alternatively, with at most **13** labels per box we can retain 1 and 3, with the reachable sets in 2 possibly shrinking. With at most **14** we can retain 1 and 3 and preserve the reachable sets for a $1-e^{-\Omega(l)}$ fraction of the copies of **each** old label. In the 13 variant every remaining contact between distinct original labels can be forced to have more than $l/6$ exterior changes.

## The all-start construction

Write $A_m$ for the maximum length-$m$ code size. Choose $m/k\to\infty$ slowly enough that $m=o(n)$ and $d_m=\log(T^m/A_m)=o(k)$. This is possible since $\sup_{j\ge k}d_j/j\to0$. Let $F$ be a maximum $m$-code. Independently for every possible prefix $b$ translate $F$ uniformly in $\mathbb Z_7^m$, giving $F_b$. Each is maximal, so every length-$m$ word has a confusable word in every $F_b$.

A fixed product of edges meets $F_b$ in at most one word, with hit probability $2^m A_m/7^m\le(2/w)^m$. The probability that any box hits at least 37 prefixes is bounded by
$$
 7^{37k}\,[7(2/w)^{37}]^m=e^{-\Omega(m)}.
$$
At most one extended label for a given prefix can lie in an exterior box, since all the labels form a code. Indeed different originals were already separated, and copies of one label are separated by the appended code. Reachability after extension follows from maximality in the destination fiber. These statements hold for every realization avoiding the exceptional event.

To add conclusion 3, make $H$ independent realizations, distinguished by pairwise separated headers of length $\lceil\log_2 H\rceil$ over $\{0,2\}$. Each label now has $N=H A_m$ copies. Every exterior box meets at most one header. Within a header and for $b\ne c$,
$$
 X_{bc}=A_m^{-1}\mathbf1_{F_b}^{\top}P^{\otimes m}\mathbf1_{F_c}
 \in[0,1],\qquad \mathbb E X_{bc}=A_m/T^m=\delta .
$$
The upper bound is Gram Cauchy–Schwarz and the mean follows by translation. For $b=c$ the value is one. Choose $H=\lceil k^4/\delta^2\rceil$. Its log is $o(k)$. The bounded independent mean inequality gives error at most $\delta/k$ simultaneously for all $7^{2k}$ ordered pairs except with probability at most $2\cdot7^{2k}e^{-2k^2}$. By the earlier bound all headers also satisfy the occupancy property with probability tending to one. Write $l=m+\lceil\log_2 H\rceil$. The extra deficit from using binary headers is $o(k)$. Cross-header interactions vanish. If two distinct originals have the same prefix then $K_{xy}=0$, so this proves 3 in every case.

## Reducing the occupancy

For 13, in each header delete each suffix occurrence participating in any box meeting at least 14 prefixes. Conditional on a specified occurrence, it lies in $2^m$ boxes. The probability of deletion is at most
$$
 7^{13k}\,[2(2/w)^{13}]^m=e^{-\Omega(m)}.
$$
The margin is small but strictly positive. For the 13 variant also delete any occurrence at confusable distance at most $m/5$ from another prefix's suffix. Its probability is bounded by
$$
 7^k w^{-m}\sum_{j\le m/5}\binom mj 2^j
 \le 7^k\left(\frac{(1+2/8)8^{1/5}}{w}\right)^m
 = e^{-\Omega(m)}
$$
by the generating function at $1/8$. The resulting contact distance for distinct originals exceeds $l/6$ for large $k$, since a nonzero original off-diagonal entry requires different prefixes and the same header.

For 14 use the occupancy deletion threshold 15. For each occurrence and each different destination prefix, preselect a confusable destination witness in the same header by maximality, depending only on the two translations. Conditional on these translations, the witness can be deleted for occupancy only if at least 13 further prefixes hit a box through it. This has the same upper bound as before. We do not impose the distance deletion at 14, since the conditioned source family may itself trigger it at the chosen witness.

For either occupancy threshold the expected fraction of deleted words in each family is exponentially small. In the 14 variant the expected fraction of starts losing any preselected witness is also exponentially small, by the union bound over $7^k$ destinations. Markov and a union bound over all headers and prefixes give these bounds simultaneously with a reduced positive exponent. To equalize the sizes without concentrating extra witness losses, in each family keep the same deterministic fraction $1-e^{-\Omega(m)}$ of the original size rounded down, choosing uniformly without replacement among the survivors. Choose the loss larger than the preceding deletion fraction. Each surviving witness has exponentially small probability of this additional deletion. Another union bound and Markov on the fraction of affected starts prove the assertion for every label. This equalization also works at 13, where no witness guarantee is required. Each normalized pairing changes by $e^{-\Omega(m)}$ by Gram Cauchy–Schwarz on the removed vectors and the negligible relative change of normalization. This is $o(\delta/k)$.

## Consequences

If a positive fraction of starts fail the proposed $2.8^k$ selection bound, the same is possible with at most 13 labels per exterior box. Conversely take the product of a maximum prefix code and a maximum exterior code with deficits $o(k)$, choosing the exterior length by the slow diagonal argument. After the 13 construction, every projected support remains inside the original independent prefix code. By PREFIX almost every start therefore has independent selection $T^k e^{-o(k)}$. Both examples, the former conditional on existence, satisfy all the midpoint estimates with $L=13$, on every subcode where the rate assumptions still hold.

This also gives a conditional realization of a graph with clique number at most 13 on the exterior labels and fractional chromatic number at least $T^k e^{-o(k)}$. Each independent class there projects injectively to an exterior code of size at most $T^{n-k+l}$. Divide the total size by that bound. Hence a bounded clique number by itself cannot control the exterior coloring cost in [G12](G12-REVIEW.md) at the required scale.
