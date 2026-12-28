# G25 · Balancing fixed blocks while hiding the active one

[Assignment](G25.md) and independent review. Gemini found the five-bit downset below and a way to force failure on the other blocks. Its proposed growing auxiliary block can veto success even in class 1. Positive failure probability there gives infinite divergence against the uncorrected law, however rare. Also, mixing class-dependent mark laws to match the marginal mark law does not guarantee the stronger class-conditioned test. A fixed slot containing a mandatory silent endpoint cannot have all sites marked in class 2, while the reference gives that event fixed positive probability.

This replacement uses growing slots, no auxiliary veto, and uniform heptagon letters at unforced background sites. It needs none of the proposed signed mixture estimates. It establishes **B85**. Even testing arbitrary disjoint blocks of growing size on the path and body can miss the imbalance. The conditional test sees it when a block fires. The claim concerns the specified marginal tests, with the guards excluded from those tests. The actual code pays large projection loss.

## A downward closed decision

Use $k$ independent rows with one uniform path letter each. In a row there are $M=2^{r^2}$ blocks, each with seven slots of $r$ positions indexed by $-1,0,1,\ldots,5$, with $r\to\infty$. A slot is occupied when any of its bits reports. A block fires if the first two slots are empty and the occupied set of the last five belongs to
$$
 \mathcal D=\downarrow\{1234,125,135,45\}.
$$
Digits denote sets. The layer counts are $1,5,10,6,1,0$. Under iid Bernoulli $u$ occupancies its probability is
$$
 1-4u^3+4u^4-u^5=(2u-u^2)^2=\pi_3
$$
by reduction modulo $u^3-2u^2-u+1$. The row flag is the OR over all blocks.

Choose one special block uniformly. In every other block force zero at one uniform site of each slot in a uniformly chosen member of
$$
 \{\{-1\},\{0\},145,235,245,345\}.
$$
These are precisely the minimal violations, so these backgrounds never fire. Fill all remaining positions independently and uniformly on the seven letters.

In the special block start with interior letters independently drawn from the rounded [G23 law](G23-REVIEW.md) with denominator $r$, giving marginal mark probability $p_r=u+O(1/r)$. Apply the following replacements at uniform independent sites within the named slots.

- In class 3 place one endpoint in each of slots 1 through 5.
- In classes 1 and 2 draw a set from the Bernoulli $u$ occupancy law conditioned on $\mathcal D$, rounded on its finite support to denominator $r$ within $O(1/r)$ per atom. Put a zero in each selected slot.
- In class 2 also place one endpoint in each of slots $-1,0$.

Thus the success probabilities given the word are exactly $\pi_c$ and the marginal flags are exact. The special index is known on success.

Use the [G23 guards](G23-REVIEW.md) per row to give a genuine uniform code. Use a uniform list of $N$ input labels including the path choice, special index, background modes, positions and letters, and special sampler. Dummy independent draws for unused choices give $\log N=\Theta(Mr)$ since backgrounds require only $O(r)$ nats each and special sampling takes $O(r\log r)$. The guard identifies the label, has length $L=\lceil\log N/\log1.08\rceil$, and has equal bins of size $(1-o(1))1.6^L$ up to rounding as in G23. The guard reports are silent and its marks are exponentially close in conditional divergence given the label.

## Reports and marks

On success the special report law given class agrees across classes up to rounding of the common downset distribution. Uniform positions within slots give the same law conditional on occupancy. On failure each possible special report vector is a violating pattern. Its probability in a background block is at least $e^{-O(r)}$ by choosing an appropriate minimal violation, choosing the forced sites among its reports and using full support of the iid remaining report bits. The likelihood ratio for the class-conditioned failed special block against the background is therefore bounded by $e^{O(r)}$. Under the background product the average of the $M$ ratios has mean one and variance at most $e^{O(r)}/M$. As in [B84](G24-REVIEW.md) this proves $I(C;U\mid F)=o(1)$ per row. On failure the posterior mass of any one index is at most $2e^{O(r)}/M$ with probability tending to one, since the average likelihood tends to one also under the failure law. This is a bound on the largest atom. It does not assert convergence in variation of the index posterior to uniform.

Given forced locations, the background marks on silences are iid with probability $u$. Indeed at a nonforced silence the conditional mark probability is $(1+u/(1+u))/(3-u)=u$. This law is unchanged on forgetting the locations. Given the special index, reports and class, the special slots each have at most one uniformly placed silent endpoint among $r$ otherwise silent sites, or only ordinary interior silences. In the former case the chi-squared cost against the rounded mark product is $p_r/[r(1-p_r)]$ by the intersection calculation of B84. Changing the reference to $u$ costs $O(1/r)$ per slot. Thus even given class the conditional mark divergence is $o(1)$ per row, adding the guard term by conditioning on the label for that term alone.

For the marks alone condition on class and flag. With probability $1-o(1)$ the special slot $-1$ has at least one unmarked site, by the independent interior draws. Every such mark string has background probability at least $e^{-O(r)}$ by forcing one zero there and using the iid remaining sites. Condition the special law on this typical event and repeat the average-likelihood argument. The exceptional mass vanishes, so the full body mark law approaches the background product in variation. Guards add vanishing variation. Entropy continuity on the fixed class and flag alphabet gives $I(C,F;V)=o(1)$ per row. Taking independent products gives all five requested laws.

## Why predetermined projection changes can miss the cost

Partition any part of the path and body into predetermined disjoint groups of size $l\le r/2$. On each group one may replace the letter vectors jointly by unit vectors orthogonal on separated pairs with arbitrary common orthonormal test directions indexed by report patterns. Assume the new overlaps are positive on the old support and nonnegative elsewhere. The total expected log-amplitude gain from all such changes is $o(k)$, uniformly. This includes the fixed [joint tilt](JOINT_TILT.md) on the body. We do not allow the replacements to depend on the word, outside reports or auxiliary labels.

For one group let $P$ be its letter law and $Q$ the comparison with every block a background, keeping independent uniform path letters. A coupling gives variation at most $l/M$. Each feasible pattern has $Q$-mass at least $84^{-l}$. In each touched block choose the singleton $-1$ mode and place the forced zero outside the queried sites, at probability at least $1/12$. The rest are iid uniform. Hence
$$
 D(P\Vert Q)\le 4l^2\,84^l/M^2.
$$
Summing over the disjoint groups gives $O(kr^2\,84^{r/2}/M)=o(k)$.

To check that this controls the log gain, condition $Q$ on all zero positions. The remaining letters are independent uniform on the six nonzeros. On the $n$ allowed words write $V$ for the original projected matrix, with entries $W(y\mid x)/s^{(\#\text{silences})/2}$, and $V'$ for its replacement. Here $W$ is the report channel and $s=T-1$. Tensor the six-letter complementary matrices $J$ from JOINT_TILT with scalar $1$ on forced zeros to obtain $J_*$. It is PSD, has trace $n$, and vanishes on distinct confusable pairs. The single-site identities give
$$
 J_* V\ge0 \text{ entrywise},\qquad (J_*V)_{xy}V_{xy}=W(y\mid x).
$$
For example the path report column after multiplication is $1-R_{a0}=\pi_c$, including the unsupported entries, and the silence column is $\sqrt s$. The replacement Gram $G'$ has $\mathrm{tr}(J_*G')=n$ by separation and dominates $V'V'^\top$. Thus by Cauchy–Schwarz
$$
 \mathbb E_{QW}\frac{V'_{xy}}{V_{xy}}
 \ \le\ n^{-1}\mathrm{tr}(V^\top J_*V')\ \le\ 1
$$
within each fixed zero pattern. Average over the patterns, then apply the entropy inequality to bound the expected log ratio under $PW$ by $D(P\Vert Q)$. Squared amplitudes cost twice this bound. This establishes the claimed limitation of the predetermined tests.

## Adaptive exposure and the actual loss

Record the firing index on success and a null symbol otherwise. This costs zero given $U$ and at most $k\log2$ given $X$. Each recorded block has at least $7r-5$ nonzero letters and at most five endpoints. The [conditional tilt](SELECTORS.md#adaptive-singleton-charge) therefore charges $\Omega(kr)$ by grouping these marginal endpoint frequencies, since expected successes total $\rho k$. This still works with redesigned guards preserving the body and the identifiable index. The failure of the fixed tests does not extend to conditional changes.

With the stated guards the actual loss is $\Theta(kMr)$. Per row it is at least
$$
 L\log((T-1)/1.6)-\log N-o(1)
$$
since the remaining output budget is nonnegative. The coefficient of $\log N$ is positive by the G23 rate inequalities. The total length gives the matching order upper bound. The construction preserves the small conditional errors and unconditional body balance. It supplies no small-loss example.
