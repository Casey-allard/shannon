# A fractional converse with spectral exceptions

[Average phase](AVERAGE_PHASE.md) used a hard subset and a linear-rank Gram correction. Now allow arbitrary fractional weights and **any** exceptional directions, even exponentially many at a vanishing exponent. No mask, angle choice or triangle-free hypothesis is needed. The matrix being scaled is fixed before the weights are chosen.

Let $C=I+A(C_7)$ be the looped confusability matrix. For weights $0\le w_x\le1$ on ordinary words, put $W=\operatorname{diag}(w)$ and
$$
 R(w)=W^{1/2} C^{\otimes n} W^{1/2}.
$$
Let $L_n(k)$ be the maximum total weight for which R has at most k eigenvalues strictly above one. For $s=\lceil\log_2(k+1)\rceil$ a basic uniform bound is
$$
 A_n\le L_n(k)\le 100^s A_n .
$$
Thus even for arbitrary $k_n=\exp(o(n))$ the nth roots converge to the exact capacity. For $k=0$ this specializes to an exact finite equality. The top eigenvalues may be arbitrarily large within the weight constraints.

## Proof and extraction

Indicators of genuine codes are feasible. In any restriction of mass M, test the vector of square roots of the weights. Its Rayleigh quotient is $M p^t C^{\otimes n}p$ for normalized weights p. If the quotient is at most one, we can extract at least M independent vertices. Indeed merge the masses of a confusable pair onto one endpoint choosing the better of the two. The diagonal and pair contribution stays constant, all remaining dependence is affine. Iterating gives an independent support of size at least $1/(p^t C^{\otimes n}p)$ by Cauchy.

Every restriction with mass greater than $A_n\ge3^n$ has a coordinate with two nonconfusable letter slices each of at least $M/100$. Otherwise the letters of probability at least $.01$ at each site fit inside one adjacent pair. The entropy there is at most
$$
 h(.05)+.95\log 2+.05\log 5<\log3
$$
in nats, by grouping the five outside letters. But the joint entropy is at least $\log M$ since weights are capped at one. This contradicts subadditivity.

If total weight exceeds $100^s A_n$, perform s such splits. Different leaves have identically zero cross entries by the first split separating them. Each supplies a vector of quotient greater than one, and so does their entire span. This contradicts the eigenvalue count by min-max. The proof also constructs a genuine code of size at least total weight divided by $100^s$: split while mass exceeds $3^n$ and depth is below s. If a leaf is too small use the ordinary product code on letters 0,2,4. Otherwise test the leaf vectors and merge on a successful one.

For the average phase application one may allow weights with $W^{1/2}FW^{1/2}\succeq-I/2$. The nonnegative weighted adjacency on conflicts with entries $(1+U_{xy})\sqrt{w_xw_y}$ then has at most $2n$ eigenvalues above $1/2$ by rank. It dominates the weighted conflict adjacency entrywise. This comparison holds on nonnegative vectors, not in PSD order. The same leaf argument using nonnegative test vectors gives a genuine code of size at least total weight divided by $1.5\cdot100^{\lceil\log_2(2n+1)\rceil}$: the missing diagonal costs at most one in the quotient. For the unweighted test the additive bound is much stronger.

## Decision criterion

It suffices for equality to construct weights of mass $T^{n-o(n)}$ on a subsequence with only $\exp(o(n))$ exceptions. For strictness one must find a fixed rate below T at which every weight assignment eventually has exponentially many exceptions. Indeed if capacity is smaller, pick any intermediate rate and apply the bound. Neither implication estimates this threshold. The scaling variable still ranges over all words. The statement gives no new upper bound by itself.

The entropy comparison uses the gap between a clique and the product code for this graph. It should not be applied verbatim to the pentagon. There one can split above $(2+\delta)^n$ for any fixed $0<\delta<\sqrt5-2$ using a sufficiently small constant slice threshold, since the pentagon diagonal product beats that rate eventually, including after keyed changes preserving its size. No universal claim about Haemers or W32.3 follows.
