# G04 review · Shared phases and a conditional counting trap

Gemini Neon High completed [G04](G04.md) through agy from [a8620a1e2](https://github.com/Casey-allard/shannon/commit/a8620a1e2). Codex checked the following construction and corrected the quantifiers. The [separate matrix construction](ACTIVATION.md) handles general data blocks, random thinning and persistence.

## A direct explicit family

Take $\ell$ divisible by 20 and $K=7\ell$. Each $r\in(\mathbb Z/7)^K$ gives data pairs $(r_i,4r_i)$ and a phase $s=\sum_i r_i$. Each different letter separates in its pair, and adding two changes the pair by $(2,1)$. Take seven guard blocks of length $\ell$. Let $w$ range over strings in $\{0,2\}^{7\ell}$ with $11\ell/20$ zeros on block $s$ and $9\ell/20$ zeros on every other block. Finally append seven slots of length $7\ell$ each. Put $w$ on slot $s$ and all ones elsewhere. This is a translation of the signed tag convention up to reflection.

The length is $70\ell$ and the size is $7^K\binom{\ell}{9\ell/20}^7$. Distinct words separate outside the guards, hence the uniform legal guard updates are iid fair bits. An outgoing contact on a first data coordinate requires $r'=r+2e_i$ and the incoming case uses $r-2e_i$. For either sign the two phases differ and all slots are compatible. The two affected guard blocks require at least $\ell/10$ flips each. No initial contacts exist there.

Fix a source word. Among its $11\ell/20$ zeros on the first affected block, take those that shift forward. Among its $11\ell/20$ twos on the other, take those that stay. Each count is at least $\ell/4$ except with exponentially small probability. This works simultaneously for both signs. Choose $\ell/10$ positions from each pool and exchange the letters there to obtain a candidate target. Conditional on the source bits, the candidates on each signed axis succeed independently with probability $2^{-\ell/5}$ because each target has its own guard bits. The conditional mean for this subfamily is at least
$$
\binom{\ell/4}{\ell/10}^{2}2^{-\ell/5}
\ \ge\ (5/2)^{\ell/5} 2^{-\ell/5}.
$$
A binomial tail bound and union bound over the axes give exponentially many active contacts on every designated axis for a fixed source with high probability. The expected exceptional **fraction** is exponentially small, hence so is that fraction with high probability by Markov. One may multiply by untouched powers of any finite code to approach its root from below at a fixed rate cost while retaining a positive density of designated axes.

**Correction.** The brief asked for a typical source. The opening summary of the answer asserted simultaneous success for every word. A source that shifts none of the zeros on its high-zero block cannot reach any target phase. Its failure probability is at least $2^{-11\ell/20}$ independently across source words, and there are at least $7^{7\ell}$ sources. With high probability some words fail. A per-source tail does not prove a uniform claim.

## A false positive even with independent guard bits

For one pool of $a$ possible source positions and $b$ required flips, test candidates using distinct target masks, one per $b$-subset. Let $F\sim\mathrm{Bin}(a,1/2)$ be the number of usable source positions. The unconditional mean is $\binom ab4^{-b}$. Conditional on the source the mean is $\binom Fb 2^{-b}$. At $b=2a/5$ the two base-two exponents per position are
$$
h_2(2/5)-4/5>0,\qquad \tfrac12 h_2(4/5)-2/5<0
$$
on typical sources for the second expression. Thus almost every source gets no successful candidate in this test despite exponential mean. This is a statement about the specified subset of candidates. Other guard strings can contribute to the full degree. It does not prove a threshold for all contacts.
