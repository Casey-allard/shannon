# A polynomial scalar partition with exponential genuine cost

[Cut law](CUT_LAW.md) asks for one probability law on **all** cuts including the empty atom. The [shifted tilt](CUT_TABLE.md) failed the ceiling. Here separate groups transfer mass between product laws so the intermediate terms cancel.

**Result.** For every sufficiently large n there is one fixed output table on the entire [schedule cube](FULL_SCHEDULES.md) with a polynomial partition passing all scalar tests. Any genuine partition of those same labeled schedules needs at least $(T/3)^{n-o(n)}$ tags. The construction fails the matrix test. Relabeling is a different question. Minimizing scalar tag count over labelings always gives zero exponential cost independently of the unknown capacity.

[Arithmetic checks](../checks/cut_transport.py) · [review](../G171.md)

## Pair vectors

Reserve $l=\lceil\log_2(2n+1)\rceil$ header sites and fix their addresses in the tag. Write m for remaining length and $N=\prod q_i$ for the tail schedule count. In any interval the number of four-slot sites differs by at most one from its length times $\log_2 T-1$. Thus $Z=N/T^m\in[1/2,2]$.

Write $h=H(0)=\rho$, $r=1-h$, $w=H(1)$, $g=H(2)$ by cyclic distance. For each ordered pair tensor the following two-component vectors indexed by exclusion or inclusion in the atom. Kill the entire product if no common slot separates, except on the diagonal.

| Comparison | Vector |
|---|---|
| Different addresses | $(1/T,0)$ |
| Same address, equal letters | $(h,r)$ |
| Gap one at same address | $(w,u-w)$ |
| Gap two at same address | $(g,-g)$ |
| Gap three at same address | $(0,0)$ |

Write $\mu_b$ for product probabilities with inclusion parameters $b_i$, using a scalar for a constant vector. Write $e=\mu_0$. Sum **without dividing by tag size**.

For independent uniform label words given addresses the unmasked expectation is $T^{-m}e$. The omitted nonseparating part has expectation $T^{-m}\mu_v$, where $v_i=2gT/7$ at common addresses and zero otherwise, by replacing the gap-two vector by zero at every site (gap three already gives zero). Averaging also over independent uniform schedules gives $T^{-m}(e-\mu_a)$ for the difference with $a_i=2gT/(7q_i)$. For equal schedules this calculation uses fictitious independent draws.

## Transfers

Use distinct binary header words on letters 0 and 3 for the bulk and each transfer group. Between groups all atoms vanish. Within each group the header multiplies by $\mu_r$ on the header sites. Work on the tail until the endpoint check.

Define
$$
 C_q(t)=(q-1)/T+u+(1-u)t,\quad
 b_q(t)=\frac{u-w+(r-u+w)t}{C_q(t)},\quad b_i^*=b_{q_i}(1).
$$
The solution $t_q$ of $b_q(t_q)=a_i$ lies in $(0,1)$ for both sizes. Start at $\mu_a$.

1. In site order raise each parameter from $a_i$ to $b_i^*$.
2. Again in site order raise each $b_i^*$ to r, leaving the last 50 sites at $b_i^*$.

The final $\mu_{\rm end}$ is bounded entrywise by a constant times $\mu_r$. Each step changes site i by $\Delta>0$. Let p be the length of the prefix already raised to r, zero throughout part 1. Call sites after p free. At every free j other than i choose $t_j$ equal to 1 or $t_{q_j}$ according to the current law. For this step set
$$
 A=\prod_{j>p,\ j\ne i} C_{q_j}(t_j),\qquad d^2=8\Delta/(g A).
$$
In part 1 the sum of d is exponentially small since $C_2(t_2)>.93$, $C_4(t_4)>1.50$ and $C_q(1)\ge C_q(t_q)$, with the floor proportions and one omitted witness. In part 2, $A\ge1.30^{m-p-1}$, so $\sum d=O(1)$ and $\sum d^2<.1$ over the whole path eventually. Leaving 50 free sites makes this geometric tail small.

For each schedule independently choose one of m colors and a group. Record header addresses and color only in the tag. For each color use probability $c=1/[m(1+\sum d)]$ for the bulk and $cd$ for each corresponding group. Give bulk members independent uniform labels. In each transfer group use two equiprobable types independently per member.

* U has zero tail labels before shifting.
* V has letter 2 at i, zero on the prefix and independent letters 0 or 1 with probability $t_j$ of zero at every other free site.
* Add uniform shifts modulo seven, independent for each group, color, prefix address string, site and local address. Members with the same prefix using the same address share the shift there.

For identical prefix addresses the shifts cancel on common slots. Only opposite types sharing address i contribute. They have one separator. Summing over possible partners at any other free site gives $C_q(t)(1-b_q(t),b_q(t))$ in expectation. The prefix supplies $(h,r)$ per site. Including fictitious equal schedules the expected contribution for these pairs is
$$
 N(cd)^2 g A (\mu_{\rm before}-\mu_{\rm after})/(2\Delta)
 =4Nc^2(\mu_{\rm before}-\mu_{\rm after}).
$$
One half counts opposite types. Removing the fictitious equal schedules costs at most $O(Nc^2d^2)\mu_r$ in absolute value, since $w\le h$, $u-w\le r$ and only the witness has a signed entry. Summing telescopes to $4Nc^2(\mu_a-\mu_{\rm end})$ up to $O(Nc^2)\mu_r$.

## Budget and endpoint

Let M count **all** members of one color, including the transfer groups. Each schedule enters this color with probability $c(1+\sum d)=1/m$. Its bulk alone has mean $Nc$, which need only be $\Theta(N/m)$. The diagonal contributes $M\mu_r$. The bulk off-diagonal expectation is $Nc^2 Z(e-\mu_a)$ up to $O(Nc^2)\mu_r$, since $1/T<h$ and $2gT/7<r$. For distinct prefix strings within a group the shifted words are independent uniform given their types and schedules. Drop the positive unmasked mean and extend the negative term to all address pairs. This gives a lower bound $-Nc^2d^2 Z\mu_a$ per group.

The concentration proof below bounds combined off-diagonal deviations by $o(Nc^2)\mu_r$ entrywise with high probability simultaneously in all colors. Thus the tail sums dominate
$$
 (M-O(Nc^2))\mu_r +Nc^2[Ze+(4-Z(1+\sum d^2))\mu_a].
$$
Both coefficients are positive since $M=(1+o(1))N/m$ by concentration. Restoring the header the empty atom before normalization is at least $h^l Nc^2 Z$. This exceeds $M^2/T^n$ eventually since $(hT)^l=B^l\to\infty$ and $M/(Nc)=O(1)$. Divide by M. Total mass is one by the masked identity. Repeat the same table for each header address choice, using at most $m4^l$ tags.

The bulk has $\Omega(N)$ schedules over all colors at a fixed header, with independent uniform labels and the same header letters. By [three-code recovery](SCHEDULE_COUNT.md) no $3^m$ bulk rows can share a genuine tag whp. The count only uses at most two bits per site. Extend independent labels to all N schedules first. Even across bulk colors fixing the header leaves this obstruction.

## Simultaneous concentration

For each off-diagonal sum divide by N, then divide each entry by the corresponding entry of $\mu_r$. We bound the sum of variances of these normalized entries by $e^{-\Omega(m)}$. This gives the claimed accuracy by Markov and a union bound over polynomially many sums. For identical-prefix transfers omit the prefix from the variance sum because after normalization all prefix entries are identical. All constants below are enclosed by the checker. Products with respective upper bounds x,y on two- and four-slot sites decay exponentially on long intervals whenever $x^{.27}y^{.73}<1$ for $x\ge y$, using the floor proportions (the reverse ordering uses .269 and .731).

### Same-prefix transfers

Here there is no shift randomness. Pairs on disjoint vertices are independent. All contributing pairs have fixed sign for a given atom, so joint second moments bound covariances. Write $G=\prod_{j\le p}q_j$. The prefix contributes $1/G$ because both pairs must have the same prefix. The witness contributes a bounded constant. For other free sites use normalized vectors
$$
 v_0=(1,1),\quad v_1=(w/h,(u-w)/r),\quad v_*=(1/(Th),0).
$$
Let v equal $v_0$ with probability t, else $v_1$. For two distinct vertices and three distinct vertices respectively the per-site bounds are
$$
 \frac{\mathbb E\|v\|^2+(q-1)\|v_*\|^2}{q C_q(t)},\qquad
 \frac{\mathbb E\|v+(q-1)v_*\|^2}{q C_q(t)^{3/2}}.
$$
Indeed sum over the common vertex and either one partner or two partners. In the latter case the shared V letter may serve both comparisons. For a shared U the two V letters are independent, giving the square of a mean instead. Extend these positive sums to all partner addresses using independent draws for distinct roles. The denominator q is from $q/q^2$, and the C powers come from $(cd)^2$ or $(cd)^3$. The respective bounds for q=2,4 are $(.86,.36)$ and $(1.08,.71)$. Both products decay. The prefix factor covers short free tails.

### Different prefixes and the bulk

Treat the unmasked tensor and its nonseparating truncation separately. The latter just replaces the gap-two vector by zero. Conditional on membership and types the mean over shifts is the fixed-address mean above. For the bulk use independent shifts per vertex instead. The remaining randomness of this mean comes from membership. Each normalized pair mean before division by N has magnitude at most $B^{-m}$ at every entry. In fact the sum of **squared** normalized entries is also at most $B^{-2m}$: locally
$$
 T^{-2}[(1-v)^2/h^2+v^2/r^2]\le B^{-2}
$$
for $v=0,2gT/7$. Only $O(N^3)$ overlapping choices can covary. Cauchy gives $O(N B^{-2m})$ after division, exponentially small.

For the conditional shift noise, pairs using different unordered pairs of prefix strings have zero covariance. If one prefix is shared, condition on its shifts. The other two endpoints still each give independent uniform differences, so the conditional means do not depend on the shared shifts. This holds for both truncations. For bulk only repeated or reversed pairs survive.

For one site let V be its vector at a common address under uniform label difference, normalized by $(h,r)$ entrywise, truncated or not as appropriate. Set
$$
 F=q^{-1}\mathbb E\|V\|^2+(1-1/q)\|v_*\|^2,\qquad
 K=\|q^{-1}\mathbb EV+(1-1/q)v_*\|^2+
 q^{-3}\mathbb E\|V-\mathbb EV\|^2 .
$$
Bound conditional variances by the second moment of each unordered prefix-pair sum. At a pinned site the factor averaged over the two prefix strings is F. For repeated pairs on free sites also use F. With three vertices use Cauchy on the two free-site vectors averaged over addresses and shifts, giving at most F. For four distinct vertices the factor is at most K. Indeed conditional on four local addresses the two differences use independent uniform shifts unless both endpoint keys agree between the comparisons. For covariance both comparisons must also use a common address. All four addresses must then coincide, of probability $q^{-3}$. Fixed letter offsets only translate the uniform difference, so Cauchy bounds that correction by the displayed variance.

These product bounds may extend sums over distinct address strings to unrestricted sums: first bound each local expected inner product above by the nonnegative inner product of conditional means plus the variance correction on coincident keys (or use Cauchy for three vertices). Treat different vertex roles as independent local address draws in the extension, with the same original type pattern, and keep the two prefix shift arrays formally independent even on added coincident prefixes. Offsets before shifting are fixed given letters, and the bounds are uniform in them.

After division by $N^2$, the prefix factor is a product of F, at most .43 per site. For $j=2,3,4$ distinct vertices the free-site factors respectively are
$$
 F/C,\qquad qF/C^{3/2},\qquad q^2 K/C^2,\qquad C=C_q(1).
$$
Here different prefixes occur only in part 2, with $q^j$ choices and the powers of C supplied by $(cd)^j$. The omitted witness costs a bounded factor. The first two factors are below .60, the last is below .65 and 1.02 for q=2,4 respectively, again giving exponential decay. Bulk repeated pairs use the product of F. This completes concentration.

## Matrix rejection

Restrict to the first transfer group of a color and the single cut consisting of its witness. Summing the atom estimate for this group over all subsets avoiding the witness gives off-diagonal mass $4Nc^2\Delta+o(Nc^2)$ on this cut. Here there is no pinned prefix, the header sums to one and the fictitious correction is exponentially small since d is. Yet the group has $o(Nc^2)$ vertices whp by its expected size. The indicator vector therefore violates $L_{\{i\}}\preceq I$. This also rules out scalar validity on all induced subsets. The genuine full-bin construction continues to satisfy every matrix comparison by unmasked positivity. The estimates use the heptagon constants and its two address sizes, with no new bound on W32.3, pentagons (including keyed powers), or Haemers.
