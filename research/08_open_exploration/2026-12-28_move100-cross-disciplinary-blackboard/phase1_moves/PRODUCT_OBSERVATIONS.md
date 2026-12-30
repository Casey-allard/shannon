# Every static product observation on one covering code

[Branch order](BRANCH_ORDER.md) already changes the next set of sites at
each node. Its binary mask calculation charges a common likelihood to
every compatible word. Drop that assumption by comparing the true path
with the **average** likelihood after the first split. Combine this with
[Safe centers](SAFE_CENTERS.md) so even the actual covering reader works.

Write $R=\Theta(C_7)$, $r=\log R$, $G=\log7$ and
$f(a)=h_2(a)+a\log2$ in nats. Let $f(\delta)=G-r$, $0<\delta<2/3$.

There exist separated codes of rate tending to r covering every target
within $(\delta+o(1))n$ unit changes, such that **every** input law X
on these codes with $H(X)=nr-o(n)$ satisfies
$$
 I(X;Y)=\min\{H(X),\sum_i I(U;W_i)\}+o(n).
$$
Here U is uniform on seven symbols and the observer applies arbitrary
independent channels $W_i$ with finite output alphabets. The observer
can inspect the code before choosing the schedule. For bounded alphabet
size also $H(Y|X)=\sum_i H(W_i|U)+o(n)$, where the summands are
uniform averages of row entropies. This includes any deterministic
covering selection from uniform targets by the volume estimate in Safe
centers. The result holds along a single sequence. It does not identify R.

## Proof

At each node independently choose a uniform ordered d-tuple of remaining
sites and an independent uniform translate of a maximal d-block code B
from Safe centers. Use m levels, $n=md$, $b=|B|>1$. Siblings use the
same sites, so first divergence gives separation. For a fixed target
the whole process of block distances and confusability has the old law.
Condition on all site choices first. Each target block minus its node's
translation is independently uniform, even when cousins reuse sites.
Thus the one-target tail and union bound in Safe centers still apply.
In particular iterating the squaring bound until the failure probability
is below $7^{-2n}$ costs only a polynomial factor in the field.
For any fixed radius tolerance choose s small, then d and B as there.
The desired covering holds with probability tending to one as m grows.

Fix a finite list of strictly positive channels with common finite output
alphabet and a schedule drawn from that list. First work on a fresh
tree of N sites, $N=md$, at fixed d, with a uniform path. Write
$L=m\log b$, $\pi_i=UW_i$, $J=\sum_i I(U;W_i)$ and
$$
 t_i=\log(W_i(Y_i|X_i)/\pi_i(Y_i)).
$$
Let Q be the output law for uniform paths on the realized tree.
Except with probability $\exp(-\Omega(N))$ over design, path and
noise, for fixed $\epsilon>0$ and large N,

* the sum of the t terms on each path-order suffix of length l differs
  from $lJ/N$ by at most $2\epsilon N$,
* the total of the row entropies differs from its uniform-input mean
  by at most $\epsilon N$,
* $\log(W(Y|X)/Q(Y))\ge\min(L,J)-4\epsilon N$.

Indeed the visited order is a uniform permutation. Given this order
the true letters are independent uniform by translation. Bounded
independent sums concentrate, as do sums of the permuted means.
For the latter, revealing each next site changes the conditional
expectation by at most G by swapping two sites. For either martingale,
a centered increment bounded in magnitude by A has conditional
exponential moment at most $\cosh(tA)\le e^{t^2A^2/2}$ by convexity.
Optimize the exponential tail and union over suffixes.

Expose only the transmitted path, its node data and output. A competitor
sharing k whole blocks before diverging agrees on those sites. Its
split-block likelihood is at most $7^d$ times the product of the
corresponding $\pi_i(Y_i)$. After that block its unexposed subtree
averages to the product of the remaining marginals, regardless of order.
Consequently the conditional mean of $Q(Y)/W(Y|X)$ is at most
$$
 e^{-L}+7^d\sum_{k=0}^{m-1} b^{-k}
 \exp(-\sum_{i\text{ after }kd} t_i).
$$
Here the suffix starts **with** the split block. Since
$k\log b+(1-k/m)J\ge\min(L,J)$, Markov gives the third assertion.
No independence among competitors was used.

### Uniformity over observers and readers

In the full tree expose the first $k=\lceil\epsilon m\rceil$ levels
for $0<\epsilon<1/2$. Given this information the $B_0=b^k$ suffix
trees are independent. Each inherits the schedule on its own remaining
sites. By Markov, with probability at least $1-e^{-cn}$ a given subtree
has uniform-path failure probability at most $e^{-cn}$ for the three
tests above, with c positive independent of schedule. Choose
$0<a<\min(c/2,\epsilon\log b/(2d))$. The probability that at least
$h=\lceil B_0 e^{-an}\rceil$ subtrees fail is at most
$(eB_0 e^{-cn}/h)^h$. This beats the exponential number of schedules.
So we can require covering and, for every schedule, exponentially small
joint failure under uniform path and noise, using the suffix tests
conditional on the cut path P.

For any other input law the divergence of path and output from that
reference is $D=n\log(b)/d-H(X)$. Binary grouping bounds its failure
probability by $(D+\log2)/(c'n)$ for some fixed $c'>0$.
All net log ratios have magnitude bounded by a constant times n.
The expected suffix log likelihood relative to the reference Q given P
equals $I(X;Y_{remaining}|P)$ plus the average output divergence given
P, at most D for the latter by data processing. Thus it gives the
claimed lower bound up to the test errors, D, and $O(kdG)$ for omitted
sites. For the upper bound compare instead to the product of the
$\pi_i$ on remaining sites, using the first test. This expected log
ratio dominates the conditional information. Given P the omitted inputs
are fixed and their noise independent, and revealing P costs at most
$k\log b$. Also $I\le H(X)$. The row test gives the entropy assertion.

For each fixed output size use finite positive row nets of total
variation mesh u. Coupling changes each output with probability at
most u, changing either joint entropy or entropy given input by at
most $n(h_2(u)+u\log q)$ for q outputs and small u. Take a diagonal
sequence meeting the first j fixed tests (including their separate
cuts) for increasing j, with radius and rate errors tending to zero.
For each fixed test the exponential constants can be taken uniform
as d varies once $\log b/d$ stays bounded below and m is sufficiently
large, since the split cost is $dG+\log(m+1)$ and $kd/n\to\epsilon$.
Hence $D=o(n)$ suffices even for arbitrarily slow convergence. Take
the limit for each test before sending tolerances to zero.

Finally the average input marginal distance to uniform tends to zero.
Otherwise choose at each site a most overrepresented letter and test
its indicator as the noisy output probability (say 3/4 versus 1/2).
The row entropy assertion contradicts a positive average excess.
This gives the MI upper bound for arbitrary finite output sizes by
subadditivity and uniform continuity in the input law. Indeed mixing
a common input part with residual mass u changes MI between the two
laws by at most $uG+h_2(u)$ by exposing the mixture bit.
For the lower bound quantize each uniform-prior posterior on seven
letters into cells of TV diameter u. The degraded channel has bounded
output size depending only on u. Each posterior differs from its cell
average by at most u so the uniform MI loss is at most $h_2(u)+uG$.
Use data processing and send u to zero.

## What the entropy test misses

At **any** $\log(7/3)<r'<\log(7/2)$, including strictly above log
Lovász, replace the leaves by $M=\lceil e^{nr'}\rceil$ independent
uniform words indexed with multiplicity. Use $f(\delta')=G-r'$
on the smaller branch. For fixed $\delta'<a<2/3$ each target has
expected shell count $M7^{-n}\binom n{\lfloor an\rfloor}2^{\lfloor an\rfloor}$
exponential in n. Independence makes missing any target doubly
exponentially unlikely. A deterministic first covering index has
maximum probability at most $7^{-n}\sum_{j\le an}\binom nj2^j$,
so along a diagonal $a\downarrow\delta'$ its entropy is $nr'-o(n)$.
The same holds for its word by the same ball bound.

All product tests above still hold. Partition the indices into
$\lceil e^{\epsilon nr'}\rceil$ independent groups of nearly equal
size. Within each group the likelihood ratio estimate simplifies to
inverse group size plus $\exp(-\sum_i t_i)$ in conditional expectation.
Repeat the subtree argument revealing the group instead of P. Unequal
group weights differ by at most a factor two. The reference is uniform
on indices and the channel depends only on the word. For any high
entropy word law one may choose one index per word. The same argument
also works directly on the covering index.

Even binary decoding error can vanish. Under a uniform index the
expected probability of another compatible index after adding fair
bits is at most $M(2/7)^n$. Markov and the same divergence transfer
give vanishing error under the covering index. In fact **every word has exponentially many distinct rivals even
when every possible binary output has a constant list**. This drops
the affine structure of [Distance](DISTANCE.md) and checks the whole
covering reader at once. For any fixed integer K with
$7(2e^{r'}/7)^K<1$, a union bound over outputs and K indices bounds
the probability of a list of size K by $7^n M^K (2/7)^{nK}=o(1)$.
Consequently even for arbitrary input-dependent binary noise,
$H(X|Y)\le\log(K-1)$, since each output is compatible with at most
that many words. Yet conditional on any sampled word, its number of
distinct-from-it confusable indices is binomial of mean
$\mu=(M-1)((3/7)^n-7^{-n})$. The chance of fewer than $\mu/2$ is at
most $\exp(-(1/2-e^{-1})\mu)$ by applying Markov to the negative
exponential. Union over all indices. Each word occurs at most K−1
times by the list bound, giving at least $\mu/(2(K-1))$ distinct
rivals everywhere. All high probability requirements intersect.

For example take $e^{r'}=10/3>T$ and K=40. The local list never
exceeds 39 while every word has at least $(10/7)^{n+o(n)}$ rivals.
Different corners of the same binary box can meet different rivals.
The separated construction and this example agree on the form of
the normalized entropy law at their respective rates. They differ
at the exact support level. This does not exclude using entropy
together with a new constraint on that support.

## Scope and controls

The pentagon works by the same tree argument with its diagonal base,
including translated trees for covering. A fixed repeated diagonal
alone need not cover optimally. The keyed pentagon tests separation
without linearity. No complement trade is asserted (W32.3). The rate
is actual capacity throughout the separated argument, with no inference
of theta attainment for Haemers G27 or any graph.

A reader with feedback can follow the first half of the tree by
reading each assigned block noiselessly. For uniform leaves this gives
about $nr/2$ nats versus $nG/2$ on any static half. This is a visible
defect of this construction. A converse must explain why **all**
near-theta separated codes would have a detectable defect or why the
exact support precludes such codes. The static entropy curve by itself
cannot do this.
