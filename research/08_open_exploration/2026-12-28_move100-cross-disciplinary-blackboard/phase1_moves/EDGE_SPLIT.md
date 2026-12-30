# From exceptional eigenvalues to an additive soft bound

[Vertex splitting](SPECTRAL_EXCEPTIONS.md) loses a factor depending on the number of exceptional eigenvalues. [G173](../G173.md) points out a serious obstacle to improving this via entrywise comparison. A binary clique can have exponentially many soft exceptions but just one hard exception. Here we split a measure on **edges**. A far pair pays for further splitting through its distance. Near pairs use random projections. Both arguments require cross terms to vanish exactly.

Write $x\sim y$ for distinct confusable heptagon words of length n, $d$ for Hamming distance,
$$
 K_s=(I+sA(C_7))^{\otimes n},\quad R_s(w)=W^{1/2}K_sW^{1/2},
 \quad k(w)=\#\{\lambda(R_1(w))>1\},\quad W=\operatorname{diag}(w).
$$
Let $0\le w\le1$, $k(w)=e^{o(n)}$ or zero. Fix $0<s<1$. All bounds of form $2^{n+o(n)}$ below mean upper bounds with limsup nth root at most two. The results hold along arbitrary subsequences.

1. For **any** such weights, one can decrease them to $w'$ losing at most $2^{n+o(n)}$ mass so that $R_s(w')\preceq I$. The exponential base two is sharp. In particular $L_n(k)\le 1/m_n(s)+2^{n+o(n)}$, for $m_n(s)=\min_{p\text{ probability}}p^tK_s p$.
2. If $K_sw=1$ on the support, then $\sum_x w_x(1-w_x)\le2^{n+o(n)}$. One can recover a genuine code with cardinality at least $\sum w_x-2^{n+o(n)}$. This includes a global soft optimizer scaled by its own energy, without any rescaling slack.

[Scaling and extraction](ODDS_CLIP.md) proves both consequences of the following lemma. No assumption of a numerical gap is used.

## Four consecutive letters

Every product B of four consecutive letters per site has w-mass at most $2^{n+o(n)}$, uniformly. Indeed $\alpha(B)\le 2^n$ by a two-clique cover per coordinate. For any fixed $\epsilon>0$ use the [vertex splitting proof](SPECTRAL_EXCEPTIONS.md) on B with threshold $(2+\epsilon)^n$ and a sufficiently small constant slice fraction. If no two heavy letters separate at any site then the single-site entropies are at most $\log2+o_{\rm fraction}(1)$, contrary to the cap on weights above this threshold. After $\lceil\log_2(k+1)\rceil=o(n)$ splits, if the starting mass exceeded the threshold times the inverse slice fraction to this power, every leaf would have mass above $2^n$. Its square-root weight vector would then have hard quotient above one by pair merging, and different leaves have zero cross entries. This violates min-max. Let $\epsilon$ decrease to zero.

## Edge lemma

Let R be any symmetric nonnegative matrix supported on $x\sim y$, with at most $e^{o(n)}$ eigenvalues above one. Suppose $f\ge0$, $f_x^2\le w_x$, and
$$
 y_{xz}= f_x f_z R_{xz}s^{d(x,z)},\qquad \sum_z y_{xz}= f_x^2 .
$$
Then $M=\sum f_x^2\le 2^{n+o(n)}$. The only use of w is the four-letter bound. The matrix R in this lemma has **zero diagonal**.

Suppose to the contrary $M\ge(2+\epsilon)^n$ along a subsequence. Normalize $Y=y/M$ and $\nu=f^2/M$. Every four-letter box has $\nu$-mass at most $e^{-an}$ for some fixed $a>0$. Choose $0<\eta<1/2$ with $h(\eta)+\eta\log7<a/2$, h binary entropy in nats. Every such box allowing at most $\eta n$ exceptional coordinates has mass at most $e^{-an/2}$ by a union bound over the exceptional coordinates and letters. This also holds for products of consecutive triples.

### Near pairs

Select a coordinate set J independently at rate $0<p<1-s$. Call a projection value bad when R restricted to that fiber has largest eigenvalue above one. Any set of pairwise nonconfusable bad values has size at most the exception count, because their fibers have zero cross terms. A maximal such set therefore covers the bad values by at most $k'=e^{o(n)}$ products of consecutive triples on J, taking $k'$ at least one.

Write $B_J$ for the $\nu$-mass of bad fibers. Then $\mathbb E B_J\le e^{-bn}$ for some $b>0$. Indeed draw r independent words of law $\nu$, with fixed $r>2\log 7/a$. The chance that the r words fit a common triple at each of at least $(1-\eta)n$ coordinates is at most $7^n e^{-ran/2}$ by extending to a full triple box with errors. Otherwise the probability that they fit a triple at every selected coordinate is at most $(1-p)^{\eta n}$. For fixed J, assign each bad fiber to one covering box. The probability all samples go to the same box is at least $B_J^r/(k')^{r-1}$ by convexity. Averaging proves the estimate.

Take $\delta>0$ with $\delta\log(1/s)<b$. Let L be Y-mass at distances from 1 through $\delta n$. Sum the R quadratic forms on f restricted to each good fiber and divide by M. The sum is at most one. Its expectation satisfies
$$
 1\ge \sum_{1\le d(x,z)\le\delta n}Y_{xz}((1-p)/s)^{d(x,z)}
          -s^{-\delta n}\mathbb E B_J
 \ge ((1-p)/s)L-o(1).
$$
Here an edge survives projection with probability $(1-p)^d$, and in omitted bad fibers its first endpoint already lies in the bad set. Thus **a positive fraction must be far**.

### Far pairs

Start with those far ordered pairs. At any node of Y-mass above $2e^{-an/2}$ there is a coordinate with two local types, each of conditional mass at least $\tau=\eta/100$, such that **every endpoint of one is nonconfusable with every endpoint of the other** in that coordinate.

To see this, the types are loops and oriented cycle edges. If no two heavy types separate in this sense, all endpoints of the heavy types fit in four consecutive letters. For each nonloop write the edge as $\{j,j+1\}$. Its starts have pairwise cyclic distance at most two, so fit in three consecutive starts on $C_7$ (translate one to zero and inspect $0,\pm1,\pm2$). If the extreme starts differ by two, compatible loops must be in the middle two positions. For two consecutive starts their common closed reach is the three covered letters. For one start its closed reach has size four. Loops alone fit a pair. The [checker](../checks/edge_split.py) also tests every collection of unoriented types. Thus absent a split, the expected number of coordinates outside one four-letter box for the first endpoint is at most $49\tau n$. At least half the node lies in its error enlargement, contradicting the marginal bound.

Keep the two types in separate children. For any fixed $0<c<\min(a/2,\delta\log(1/s))$, we can split to depth $\lfloor cn/\log(1/\tau)\rfloor$, keeping Y-mass at least a fixed constant times $e^{-cn}$ per leaf. Restrict f to all endpoints of each leaf. Its squared norm is at most M and its R quotient is at least the leaf mass times $s^{-\delta n}$, above one eventually. Different leaves have disjoint supports and zero R cross terms by the first separating split. Min-max contradicts the exception bound.

The far argument alone works if the Y-mass of far edges is $e^{-o(n)}$ and R has only subexponentially many eigenvalues above a threshold $e^{o(n)}$. It uses only the upper bound on the first marginal, not equality. This is useful when the original weights can be rescaled.
