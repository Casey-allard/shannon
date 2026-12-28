# Hiding the tag imbalance on small projections

The raw [B87 tags](TAGGED_GROUPS.md) fail a [conditional letter test](TAG_COST.md). The premise that the imbalance is forced by singleton prediction fails too. Here is a signed correction with **positive final input probabilities**. It preserves prediction on every singleton, exact conditional thinning in ordinary groups, and the entropy comparison for the exceptional address at all report probabilities.

## Subtracting only where two interiors are available

Use the notation of TAGGED_GROUPS. Take $l=\lfloor m/20\rfloor$. Expand each product $B_j$ of mass $D=(1-p)d^{m-1}$ as
$$
 B_j=D\bigotimes_i(\Pi+E_{ji}),\qquad
 E_{jj}=\eta/(1-p)-\Pi,\quad E_{ji}=R/d-\Pi\quad(i\ne j).
$$
Every $E$ has zero mass, $|E|\le 2\Pi$ pointwise, and its signed joint outputs obey the reference mark kernel. Retain terms indexed by sets $S$ of at most $l$ centered factors. On their $r=m-|S|$ other sites replace $\Pi^{\otimes r}$ by
$$
 Z_r=\Pi^{\otimes r}-\delta^{\otimes r}
       -\sum_{a=1}^r\eta_a\otimes\delta^{\otimes(r-1)}_{-a}.
$$
Call the resulting signed sum $C_j$, including $D$. Each term still obeys the mark kernel. Moreover $Z_r$ vanishes on every word with at most one interior by $\eta=\Pi-\delta$, so $C_j$ vanishes there too.

Set
$$
 \widehat P_j=P/m+(B_j-C_j)-\frac1m\sum_i(B_i-C_i).
$$
These measures sum to $P$ and have equal masses by permutation symmetry. They coincide with the original parts on words with at most one interior. They are nonnegative for all sufficiently large $m$. Indeed the proof of (1) in TAGGED_GROUPS gives a uniform positive lower bound on $(P-\sum B_i)/\Pi^{\otimes m}$ when there are at least two interiors. In the three cases one can use $1-c^2$, $1-(1+c)u$, and $(1-b_*)(1+b_*-2u)$ respectively. On the other hand $|Z_r|\le(2+2r)\Pi^{\otimes r}$, and
$$
 |C_j|/\Pi^{\otimes m}
 \le (2+2m) D\sum_{a\le l}{m\choose a}2^a
 \le O(m)\,[d(1+2/40)40^{1/20}]^m
 =O(m)(0.8)^m
$$
by weighting the binomial sum at $1/40$. This is negligible against the available margin divided by $m$.

## Small marginals

For any query on at most $l$ letters, every omitted high-order centered term vanishes upon taking the marginal. In a retained term at least $m-2l$ unqueried factors belong to $Z_r$. In the difference from $\Pi^{\otimes r}$ each contributes total mass $p$ except possibly one $\eta$ factor. On queried sites use $|\delta|\le\Pi$ and $\eta\le2\Pi$. Thus on each queried pattern, relative to its product uniform mass,
$$
 |(B_j-C_j)_{\rm query}|/\Pi_{\rm query}
 \le O(m)(0.8)^m p^{m-2l-1}.
$$
After conditioning on the tag, the free input marginal differs from product uniform by relative error at most
$$
 \epsilon_m=O(p^{m-l}+m^2(0.8)^m p^{m-2l-1}).
$$
The first term comes from the original signed subtraction in $P$. The bounds are uniform over tags and queries. In particular $nm\,14^l\epsilon_m^2=o(1)$.

## Even the announced sum can be used

Use the **random bit** experiment of TAGGED_GROUPS. Condition on its full vector of tags and sum of forced residues, then let the observer pick disjoint body queries of size at most $l$. For any fixed such announcement and any query, compare with the original fair-mask mixture of forced zeros and uniform inputs, independently by group. The exceptional index conditional on the announcement is nearly uniform, and ordinary mask bits on the touched groups are nearly fair product, with errors exponentially small in $n$.

Here is the check. Tags marginally are independent uniform at every mask and exceptional index. For a fixed exceptional index exclude that index and all queried groups. The remaining independent fair bits, before parity conditioning, contribute their parity and the sum in the cyclic group of bucket residues. For a nontrivial character $(a,b)$ of this product the absolute Fourier coefficient is the product over remaining indices of
$$
 |1+(-1)^a\exp(2\pi\mathrm i b c_i/M)|/2,
$$
where $M$ is the bucket count. Over all $M$ residues the mean **square** of these factors is $1/2$ if $b\ne0$, and zero if $b=0,a=1$. Bucket sizes have ratio tending to one, and removing $l+1$ entries is negligible. Thus the product is exponentially small by the geometric mean bound. Summing over the $2M-1$ characters still gives exponentially small relative error to uniform. Conditioning on parity and sum therefore has the stated uniform effect by Bayes.

The queried input law is consequently within $O(l/n+l\epsilon_m+\exp(-\Omega(n)))$ in variation of the comparison mixture, allowing the worst case whenever the exceptional index is touched. Minimum comparison atom is at least $14^{-l}$. As in [B85](G25-REVIEW.md) the summed KL over even $O(nm)$ queries is $o(1)$, using $14<T^3$ and the preceding exponential margins. The same holds for independent copies with a total $o(k)$ bound on queries made within each body.

**Interpretation.** If announcements are common labels, conditioning costs zero. The comparison mixture given its zero pattern is uniform on all remaining path letters. Hence the B85 Gram proof bounds the gain of the specified nonnegative projection changes even if the disjoint groups and replacements depend on both announcements. The changed tags retain the singleton and mark identities exactly, so the likelihood and entropy arguments in TAGGED_GROUPS are unchanged. These are probabilistic tests on the body. No realization of the announcements at small physical cost is asserted. The estimates do not allow queries chosen using the realized body reports, or projection changes on whole groups.
