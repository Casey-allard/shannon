# How much is free in a harmonic?

[Complete spherical degrees](PINNED_SQUARE.md#what-one-spherical-degree-recovers)
treat arbitrary real ring weights. The partial-phase obstruction assumes
no discrete prior. For integer counts the distinction is exact.

Let $a_j$ be counts on the seven equatorial points, with known total N.
Write $z=\exp(2\pi i/7)$. A single exact complex number
$h=\sum_j a_j z^{mj}$ with $7\nmid m$ determines every count.
Indeed the difference polynomial for identical readings vanishes at
a primitive seventh root. Its minimal polynomial is
$1+x+\cdots+x^6$ by Eisenstein after translating by one.
Thus the differences are all equal, and their sum is zero.
Even without N, a binary subset is determined except for the empty
versus full ambiguity. Complementing negates h. On the equator the
degree-seven order-seven component by itself gives only N, while
order five in that same degree works by the argument above.

## Precision and message count

For distinct histograms of total N at least one, the distance between
their complex readings is at least $(2N)^{-2}$. Multiply the difference
over all six conjugates. This is a nonzero integer, with two factors
of the desired modulus and four of modulus at most $2N$.
The order is sharp. There are $\binom{N+6}6$ distinct points in a disk
of radius N, so packing disks of half the minimum distance gives
minimum distance $O(N^{-2})$. Thus the precision in one complex
reading matters even in the absence of channel noise.

This recovers the histogram, never the time order in general.
As a stringent control let a receiver measure this sum exactly for
each of b predetermined disjoint time blocks covering n uses, even
on the transmitted word before channel noise. If the sums are its
only data, its message count is at most
$$
 \prod_i\binom{n_i+6}{6}\le(1+n/b)^{6b}
$$
by recording six counts and using concavity. This has root tending
to one for $b=o(n)$. The same count upper bound holds if the receiver
can also read every harmonic of those histograms. Position-dependent
weights or joint measurements fall outside this argument.

For the physical channel, use the equivalent output sets
$\{j,j+1\}$ modulo seven. Inputs 0 and 1 can both produce 1, hence
all functions of that reading coincide on this event. Conversely
a noiseless extra reading of the transmitted phase would reveal
the input and change the channel. The arithmetic recovery above
adds no independent symbol to the original problem.

Even supplying all b noiseless input histograms **alongside** the
usual channel outputs cannot improve the asymptotic rate for
$b=o(n)$. Partition a proposed code by the advice. Within each class
the ordinary outputs must already separate every pair. Thus its total
size is at most the displayed factor times the ordinary independence
number. This argument works for every confusability graph, including
the pentagon controls, W32.3 and the Haemers control.
