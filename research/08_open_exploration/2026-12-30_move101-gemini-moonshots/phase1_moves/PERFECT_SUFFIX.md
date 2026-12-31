# How many components does the positive repair need?

Keep the [guarded spectrum](HARD_PHASES.md#an-exact-positive-correlation-law-nearby)
of $R_+$ with $k=\lceil an/2\rceil$. Let $A_n(D)$ minimize closed
collision probability for $\|h(x)\|^2$ over real D-component fields
whose summed autocorrelation equals $R_+$. This prescribes the
squared unitary Fourier norms. Call a scalar perfect when its
unnormalized Fourier modulus is one everywhere. Let $P_n$ minimize
collision over complex perfect scalars and $P_n^{\rm real}$ over
real ones. For $L=\Theta(C_7)$,
$$
 1/L=\inf_{D\ge1}\limsup_n A_n(D)^{1/n}
 \le\lim_n A_n(1)^{1/n}
 =\lim_n(P_n^{\rm real})^{1/n}=\lim_n P_n^{1/n}=:p .
$$
Both perfect limits equal their infima by tensor products. All
minima exist by compactness and are at least $1/\alpha_n\ge T^{-n}$
by [simplex elimination](PHASE_LOSS.md). Unlike the pairwise
model, dimension stays bounded as n grows at any fixed accuracy.
Whether $p=1/L$ remains open. Even proving this would leave p
to evaluate.

## Scalar extraction

The first digit u permits only frequencies $0,\pm3$. Write
$\sqrt7 h(u,x)=c_x+\zeta^{3u}v_x+\zeta^{-3u}\bar v_x$.
The prescribed first layer forces $v=\sqrt{(1-q)/2}\,g$ with g
perfect on the suffix. In $h(u,x)h(u+t,y)$ frequency $-1$
comes only from the two positive 3 terms, giving ordinary series
coefficient $\zeta^{3t}v_xv_y/7$. Keep this and its conjugate
in Parseval and sum over $t=0,\pm1$ and all closed suffix pairs.
Thus $A_n(1)\ge3(1-q)^2 P_{n-1}/14$.

## Common assembly estimate

Fix block length r. In layer i through k use the unit constant
prefix of length $i-1$ and on digit u and suffix x use
$$
 (\zeta^{3u}g_i(x)+\zeta^{-3u}\overline{g_i(x)})/\sqrt{14}.
$$
Allow vector $g_i$ with total unnormalized Fourier power one
at every frequency. Summing squared norms over u gives
$\|g_i(x)\|^2$. Use weights $w_i=(1-q)q^{i-1}$ and terminal
weight $q^k$ as in the guarded proof, combining with square roots
of weights. Embed its terminal field in the first component.
The disjoint first nonzero frequency slices give exactly $R_+$.

Fix the guard to zero in early layers and align r-blocks from
the right on the other digits. Pad incomplete suffix fragments by
point masses. Suppose the suffix distributions are products of
the same block distribution of collision probability B. For
$i\le j\le k$, discard digit j and the partial block. In draw j
the first $j-1$ digits are uniform independently of its suffix.
The remaining complete blocks have the stated product marginals
after summing over the modulation digits. Thus
$$
 E_{ij}\le(3/7)^{j-1}B^{\lfloor(n-1-j)/r\rfloor}.
$$
Since $B^{-1/r}\le T$ and $3qT/7<1$, each weighted term is
$O_r(B^{n/r})$. The guarded terminal estimates apply unchanged
because the early guard is still fixed. The weighted mixed terms
are at most $T^{-n}\mathrm{poly}(n)(.923)^n$ and the terminal
self term at most $\mathrm{poly}(n)q^{2k}(3/7)^n\le
\mathrm{poly}(n)T^{-n}$. Pointwise Cauchy costs at most $(k+1)^2$
in energy. This proves a limsup bound $B^{1/r}$.

Use tensor copies of a complex perfect minimizer for $g_i$, so
$B=P_r$. Taking the infimum proves the scalar equality.
For the real perfect limit use all n layers, no guard, weights
$6\cdot7^{-i}$ and a final unit constant with weight $7^{-n}$.
Replace the displayed digit waveform by the sum over frequencies
1,2,3 and their conjugates with denominator $\sqrt{42}$.
Every frequency now has unitary power $7^{-n}$, and the digit
marginal identity persists. Use the same estimate with $q=1/7$,
$n-j$ suffix digits and terminal mixed probabilities $(3/7)^n$.
This gives the reverse inequality to $P_n\le P_n^{\rm real}$.

## Bounded dimension at any fixed accuracy

Adapt the [Hadamard matrix method for complementary sets](https://arxiv.org/abs/1910.10302)
to arbitrary block labels. Choose m the largest power of two
at most $\alpha_r$, label m independent words by binary indices,
and take the normalized Walsh matrix H of order m. At a block
frequency use the diagonal matrix of the m characters evaluated
on those words. Start with the uniform unit column. Apply the
diagonals for the successive complete blocks with one H between
consecutive diagonals. The output has norm one at every frequency
by unitarity. Its physical coefficients are real. Each b-block
word in the product has one path ending at its last index, with
amplitude of magnitude $m^{-b/2}$. For zero blocks use a fixed
unit column. This gives the required suffixes in dimension m
with $B=1/m$. Since $m>\alpha_r/2$, letting r grow proves the
first equality. A scalar projection can destroy the spectrum.
On a subset of $\{0,2,4\}^b$ with at least two points the
lexicographic maximum minus minimum is a unique displacement
(the five possible integer differences stay distinct modulo seven).
Its autocorrelation cannot vanish for a scalar with that support.

## What would change the answer?

A dimension-independent energy inequality $E\ge c_D U^{-n}$
for every fixed D with $c_D>0$ and common $U<T$ proves $L\le U$.
It suffices even to have an $e^{-o_D(n)}$ prefactor. Conversely a
sequence at energy $T^{-n}e^{o(n)}$ gives equality by elimination,
even with growing dimension. The Walsh construction starts with
good codes, so it cannot supply this estimate without new input.

[Exact checks](../checks/perfect_suffix.py) · [Review and limitations](../phase3_audit/REVIEW.md#g277--scalar-and-vector-suffixes)
