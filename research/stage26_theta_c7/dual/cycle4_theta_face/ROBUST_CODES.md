# Codes with uniform local observations and many separating coordinates

For every $1<R<\Theta(C_7)$ there are constants $\delta,\beta>0$ and arbitrarily long physical codes $C\subseteq\mathbb Z_7^n$ of rate $|C|^{1/n}>R$ with both properties below.

1. A uniform random codeword projects to the uniform law on every set of at most $\lfloor\delta n\rfloor$ coordinates.
2. Every two distinct words are distinguishable in at least $\beta n$ coordinates. Equivalently, the popcount of their physical separation mask is at least $\beta n$. Erasing any fewer than $\beta n$ symbols still permits zero-error decoding.

The constants depend on the desired rate. The earlier construction obtained sublinear strength and minimum Hamming distance at vanishing rate cost while controlling additive energy. Here a fixed rate margin allows linear strength and a linear number of **physically distinguishing** letters on every pair. The following proof also gives an obstruction involving observations made after a codeword is chosen. [Earlier keyed construction](../CYCLE3_KEYED_SELECTION.md) · [Physical separation mask](../../primal/cycle3_bits/README.md)

## Construction

Choose a physical $d$-code with $M^{1/d}>R$. Use its $M$ words as the alphabet for $l$ independent blocks. Greedily selecting a word and removing all words within Hamming distance $\lceil\gamma l\rceil-1$ gives an outer code with minimum distance at least $\gamma l$ and cardinality at least

$$M^l\bigg/\sum_{i<\gamma l}\binom li(M-1)^i.$$

For $0<\gamma<1-1/M$ the log of the denominator divided by $l$ is at most $h(\gamma)+\gamma\log(M-1)+o(1)$, where $h$ is binary entropy in nats. Thus at sufficiently small fixed $\gamma>0$ the bulk of length $N=ld$ still has rate strictly above $R$. Every differing block supplies at least one genuinely distinguishable letter.

Take $r=\lfloor\eta N\rfloor$, $s=3r$, $n=N+s$, and pick an $r\times n$ matrix over $\mathbb F_7$ with independent uniform entries. A key $u\in\mathbb F_7^r$ adds $u$ times the first $N$ columns to the physical bulk word coordinatewise. Append $u$ times the last $s$ columns as a tag. Choose $\eta>0$ small enough that appending the $s$ symbols still leaves the desired rate for all sufficiently large $l$. Counting the $7^r$ keys will only increase the code size.

For a nonzero key difference, each tag coordinate is uniform, independently. Four of its seven values are distinguishing. Write $t=\lfloor\delta n\rfloor$. The probability that either some nonzero key has fewer than $\kappa s$ distinguishing tag coordinates or that some $t$ columns are dependent is at most

$$ (7^r-1)7^{-s}\sum_{i<\kappa s}\binom si4^i3^{s-i}
  +7^{-r}\sum_{i=1}^{t}\binom ni6^i.$$

In the second term each fixed nonzero relation has zero image with probability $7^{-r}$. For the first term an upper bound on its exponent per tag symbol is $(\log7)/3+\log(3/7)+h(\kappa)+\kappa\log(4/3)+o(1)$ for small $\kappa>0$. Its limit as $\kappa\downarrow0$ is $\tfrac13\log(27/49)<0$. Choose $\kappa$ small enough to keep it negative. Similarly take $\delta>0$ so small that $h(\delta)+\delta\log6<\eta\log7/(1+3\eta)$. Then the total probability tends to zero. This proves existence for all sufficiently large $l$.

For different keys the tags distinguish at least $\kappa s$ positions. For equal keys the common translation preserves all distances and at least $\gamma l$ bulk positions distinguish. A sufficiently small fixed $\beta>0$ satisfies $\beta n\le\min(\kappa s,\gamma l)$ for all large $l$. The message map is injective. For each fixed bulk message and each set of at most $t$ columns, the uniform key maps onto a uniform vector there. This proves both assertions simultaneously.

## Even a data-dependent observer can see little bias

Let $X$ be uniform on one of these codes and let $Z$ be any finite observation jointly distributed with $X$. Write $b_j(z)=\max_{k=1,2,3}|\mathbb E[e^{2\pi i kX_j/7}\mid Z=z]|$. Each unconditional marginal is uniform. Pinsker's inequality and the unit modulus of a character give $\mathbb E b_j(Z)^2\le2I(X_j;Z)$. For every $t$-element set $A$ the $X_j$ in $A$ are independent, so $\sum_{j\in A}I(X_j;Z)\le I(X_A;Z)\le I(X;Z)$. Averaging over $A$ gives

$$\sum_{j=1}^n\mathbb E b_j(Z)^2\le\frac{2n}{t}\,I(X;Z).$$

Thus, at **every fixed subcapacity rate**, there are physical codes on which every observation revealing $o(n)$ nats leaves mean squared one-letter bias tending to zero. Counting nearby pairs or demanding a positive density of biased coordinates after such an observation would miss these codes. The cost of a converse based on revealing more information can be compared directly with the gain in the [conditional bias inequality](STABILITY.md).

Conversely, independent ternary perturbations bound the largest separating fraction possible at a given rate and force exponentially many partners with few separators. [Separator populations in genuine codes](SEPARATOR_COUNTS.md)
