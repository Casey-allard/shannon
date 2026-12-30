# When later positions can carry the earlier choice

[Deepest hole](DEEPEST_HOLE.md) loses the capacity interpretation
for unrestricted causal pairs. Change the causal requests to single
letters while retaining block requests for pairs. This separates
the effect of order from any regularity assumption on the adversary.
The encoder still selects a separated set before any requests.
Feedback here describes the **test**, never the physical channel.

Use a fixed finite schedule of stages of lengths $l_i/n\to a_i>0$
summing to one in proportion. At each stage the adversary knows
the entire earlier input prefix, and either

* S requests one letter per site, seeing all previous input letters
  even within the stage, or
* P fixes all two-letter lists for the stage at its start.
  Adjacent lists alone give the same limit.

Count misses along each word. Minimize over nonempty separated
codes the worst strategy's minimum count over the words. Write
$C=\log\Theta(C_7), G=\log7, L=\log(7/2)$ and f as in Deepest
hole. The limiting normalized value is
$$
 \min\sum_i a_i x_i,\qquad
 \sum_{i\ge j}a_i c_i(x_i)\le C\sum_{i\ge j}a_i
 \quad\text{for every j},
$$
where $c_S(x)=G(1-x)$ on $[0,1]$ and $c_P(x)=L-f(x)$ on
$[0,5/7]$. In particular multiple P stages alone give the same
radius by convexity. This formula still contains the unknown C.

## Necessity

At each prefix the continuation value is the worst minimum loss.
Different children can face their own worst continuation at once.
For S the recursion on child values v (infinity if absent) is
$\min(\max v,1+\min v)$. Indeed request a child of highest value.
Starting at budget r, keep all seven children at unchanged budget
if possible, otherwise keep one with budget reduced by one.
The seven branches count distinct existing prefixes under seven
**different possible requests**. Each child matches its own request
and has continuation value at most r. We never count them as seven
responses meeting a single fixed request. On a reduction the chosen
child can absorb even a mismatch.
Give equal conditional probabilities to kept children. At stage end
a path with b reductions has probability $7^{-(l-b)}$. Some b
therefore gives at least $7^{l-b}/(l+1)$ prefixes with continuation
value at most r minus b.

For P, choose independent uniform adjacent lists. A prefix with
continuation value j succeeds with probability
$B_l(r-j)/7^l$, with B the Deepest hole volume (zero for negative
radius, saturated at l). The sum is at least one, since every list
must succeed somewhere. Group by j to get at least
$7^l/((n+1)B_l(r-j))$ prefixes for one j. Charge r minus j
misses. Truncate this fraction at 5/7 for the exponent, which is
then zero if truncated.

Iterate from the root with its actual value as budget. At each
depth retain a common choice of stage charge across parents by
keeping at least a $1/(n+1)$ fraction of them, discarding other
subtrees. More explicitly, for each node recursively produce a
vector of charges for the remaining stages, retaining children
with the same remaining vector by pigeonhole among at most
$(n+1)^{\#\text{stages}}$ vectors. This latter pruning alone
suffices and preserves branching at **each** retained node up
to polynomial factors. At every retained prefix the suffix words
are separated, hence at most $\exp(C\sum_{i\ge j}l_i)$.
Multiply the branching bounds, use the binomial exponent with
polynomial error and take a converging subsequence. The charges
sum to at most the original budget. This proves all suffix cuts.

## Sufficiency

Perturb each x toward its maximum to make all cuts strict, then
remove the perturbation in the limit. Work backwards. On each
suffix build a separated set partitioned into disjoint classes,
each independently meeting every suffix strategy within the stated
budgets. The achievable log class count is at least the sum of
$l_i(C-c_i)$ there up to arbitrarily small linear losses. Start
with one empty class. Fix losses small relative to the finitely
many strict surpluses. Write M for the class count already built.

For S leave $h=l-\lfloor lx\rfloor$ initial letters unrestricted.
Color these strings by separated sets as in [Systematic](SYSTEMATIC.md).
Uniform translates of a largest h-code cover all strings with at
most $\lceil(1+hG)7^h/A_h\rceil$ translates by the union bound,
where A denotes maximum packing size. Assign each string its first
translate. There are at most $\exp(h(G-C)+o(n))$ colors. Each
new class needs one distinct pair (word of a separated $(l-h)$-code,
old class) per color. There are $A_{l-h}M$ such pairs. Reuse within
a color is safe by prefix separation. Match the h requests in order,
pay for all remaining sites of this stage and use the assigned tail.
The log count gain is at least $lC-hG-o(n)$.

For P put $c=c_P(x)$. For any fixed small positive $\epsilon$,
use the translated trees of Deepest hole with fixed block d,
$j=\lfloor dx\rfloor$ and
$\nu=A_d B_d(j)/7^d$, so $\log\nu/d>C-c-\epsilon$.
For each fixed list the number Z of successful paths in m blocks
has mean $\nu^m$. Independent node translations give offspring
mean $\nu$ and variance at most $A_d^2$, even when the list
varies by block. Thus
$$
 \mathbb E Z^2/(\mathbb E Z)^2\le
 1+A_d^2\nu^{-2}\sum_{s=0}^{m-1}\nu^{-s}.
$$
By Cauchy-Schwarz the probability of at least half the mean is
at least a quarter of the reciprocal of this bound.
Ignore fewer than d leftover sites at bounded cost.

If $C>c$, choose epsilon smaller than the difference. Use O(l)
independent trees with distinct separated binary tags on
$O(\log l)$ final sites of this stage, counted as misses.
The probability bound is constant, so a union bound over at most
$21^l$ lists gives exponentially many hits for each, at least
$\exp(l(C-c-2\epsilon))$. Independently color each leaf into
$\lfloor\exp(l(C-c-3\epsilon))\rfloor$ groups for sufficiently
small epsilon. The chance of missing any given color on a given
list is at most $\exp(-\exp(l\epsilon))$. Thus all groups cover.
Take their product with the old classes.

If $C\le c$, each tree succeeds with probability at least
$\exp(-l(c-C+2\epsilon))$ for large l. Allocate
$\lceil\exp(l(c-C+3\epsilon))\rceil$ distinct old classes per
new class, using an independent prefix tree per old class.
All lists are covered for some choice by the same union bound,
and the successful tree's tail handles any subsequent strategy.
Different trees are separated by their tails. Strict surplus
absorbs flooring and losses. This proves sufficiency in both
cases, allowing vanishing normalized overhead.

## A measurable order effect

For S proportion $a=2/3$ followed by P, the total cut binds.
The optimal P charge solves $f'(x)=G$, giving $x=5/19$.
The S charge determined by equality lies strictly between zero
and one throughout the live corridor, and the P cut is slack.
The result is
$$
 a+(1-a)\log(49/19)/G-C/G.
$$
In reverse order the S cut forces its charge to be at least
$1-C/G$. The optimum is the product value
$a(1-C/G)+(1-a)r_*$, strictly larger since
$f'(r_*)>G$. Indeed along total equality the objective as a
function of P charge has derivative $(1-a)(1-f'(x)/G)$.
The same proof with alphabet five, pair size two and its own
capacity applies to the pentagon including nonlinear keyed codes.
No strict capacity conclusion or analogous translation geometry
for W32.3 or G27 is presumed.
