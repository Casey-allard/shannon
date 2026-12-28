# Cyclic cover choices and the cost of closing the loop

**Result for a restricted family.** Suppose the five-letter blocks of a separated partial code are arranged on disjoint directed cycles. Each occupied block must fit a translate of the [cost-372 alphabet](../checks/cover.py) chosen from the previous block's output, as specified below. If all cycles have at least 466 blocks, then the partial-code root is at most $401^{1/5}<3.317$. For fully occupied words the same conclusion holds from length 44. This allows different choices around each cycle and unbounded word lengths. It gives no unrestricted bound.

B7 permits fractional edge-cover entropy profiles. B34 rules out assuming a convergent cluster expansion at high activity. Here the measure is calculated on complete, disjoint output sets and a periodic transfer matrix retains the full loop, including cost that a one-way entropy calculation may miss. In contrast with [Stage 28's ring integrals](../../../05_exact_theta_stages/stage28_direct_c7_attack/attack3_exact_mechanism/ATTACK3_EXACT_MECHANISM.md), each word restricts its own transfer matrices.

## Exact inequality

At site $i$ the finite output alphabet $Y_i$ indexes cliques. For a fixed input $x$, let $A_i(x)$ be the nonempty set of cliques containing it. A star accepts all outputs. Any two messages in the code must have some jointly occupied site with distinct nonadjacent letters. Hence their transcript boxes $\prod_i A_i(x_i)$ are disjoint. Write $K(x)$ for the number of occupied sites.

On each cycle choose row-stochastic matrices $P_i$ from $Y_{i-1}$ to $Y_i$, fixed across messages. The cyclic weight of $y$ is $\prod_i P_i(y_{i-1},y_i)$. Its sum on cycle $c$ is
$$Z_c=\operatorname{tr}\left(\prod_{i\in c}P_i\right)$$
in traversal order. For a message $x$, restrict each row and column to $A_{i-1}(x_{i-1})$ and $A_i(x_i)$ respectively. Suppose every remaining row sums to at least $1/B$ for occupied $i$, and thus to one for stars. Call the row-normalized restriction $R_i(x)$. Expanding the traces over closed paths gives
$$
\sum_x B^{-K(x)}\prod_c \operatorname{tr}\left(\prod_{i\in c}R_i(x)\right)
\ \le\ \prod_c Z_c.
$$
This includes zero traces. Row lower bounds alone do not imply a positive trace since a deterministic swap can have no fixed point. A single rank-one restricted transition makes the stochastic product around that cycle have trace one. More generally let $\tau(P)$ be the maximum total variation distance between two rows. A square stochastic product on $a$ states has trace within $(a-1)\prod_i\tau(P_i)$ of one. Compare its diagonal with a fixed row and use contraction on signed zero-sum measures, obtained by splitting into positive and negative parts. The same applies to restricted products.

## A certificate for switches using the previous output

Take $Y=\mathbb Z_7^5$. An output $y$ accepts the clique $y-\{0,1\}^5$. Let $q$ be the integer center weights from [the certificate](../data/cover372.txt) divided by $372D$ where $D$ is its first line. Let $H$ contain all 6163 blocks $b$ with $q(A(b))\ge1/372$. At each site choose a shift function $s_i:Y\to Y$. Require that for every message and every occupied $i$, **one common shift** $s_i(y)$ applies for all $y\in A_{i-1}(x_{i-1})$ and that $x_i$ belongs to that translate of $H$. A predecessor star requires the shift to be constant on all $Y$. Different messages may use different shifts. It suffices to have this common-shift property at one occupied site of each occupied cycle per word if every other occupied site's translate contains its input for every compatible predecessor output.

Use $P_i(y,z)=q(z-s_i(y))$. The row bound holds with $B=372$. Each occupied cycle has a rank-one restricted transition. For a cycle with $Z_c>0$, normalize its reference weight by $Z_c$. An all-star restriction then has mass one, while a restriction with $k>0$ occupied sites has mass at least $372^{-k}/Z_c$. If $Z_c=0$ no message occupies that cycle and it can be omitted. Thus for any $b\ge372$ with $Z_c\le(b/372)^k$ for each occurring positive $k$,
$$\sum_x b^{-K(x)}\le1.$$
In particular a partial code fixing five letters at each occupied site cannot certify a rate above $b^{1/5}$ by the partial-word sum. Fully occupied words give an ordinary code size bound directly.

The minimum overlap of $q$ and any translate exceeds $17/1250$. Hence $\tau(P_i)\le1233/1250$. For a cycle of length $l$ cut just before the last transition. All rows of the first $l-1$ factors differ from one chosen row by total variation at most $(1233/1250)^{l-1}$. Every entry of the last factor is at most $1/372$. Comparing each diagonal entry to the image of the chosen row yields
$$
 Z_c\le1+\frac{16807}{372}(1233/1250)^{l-1}.
$$
For $l\ge466$ the right side is below $401/372$. For $l\ge44$ it is below $(401/372)^l$. These are sufficient lengths from exact inequalities, with no assertion of optimality. Reproduce in the campaign directory with the project's CPU settings after running the cover check.

See [exact checker](../checks/trace_cover.py).

## Controls and a falsifiable extension

The loop factor is essential. On the pentagon diagonal $(u,2u)$ take the two coordinates as a two-cycle. For the [nonlinear keyed control](../../../../scripts/calibration_suite.py) $(u,2u,v+u^2,2v)$ use odd and even positions as two sites. In both cases each site of width $d=1,2$ projects bijectively onto $\mathbb Z_5^d$. An output on the first site is compatible with $2^d$ messages, whose output sets on the other site are disjoint by separation. Send a uniformly random compatible other output in each direction. Each transition has $4^d$ equal nonzero entries per row. Restricted rows are identical and hit their target with mass $2^{-d}$. The trace is $5^d4^d/16^d=(5/4)^d$ from the compatible pairs. It cancels the apparent gain exactly. Taking products makes the discarded cost exponential. The same two-site construction with uniform conditional rows on arbitrary boxes risks recovering only the original word count.

The one-site unrestricted clique baseline on the calibration graph $G_{27}$ costs at least nine since all cliques have at most three vertices. It misses the rank-seven upper bound. This conditional calculation produces no multiplicative graph functional, so W32.3 supplies no complement inference.

**Next test.** For specified block positions, try each predecessor edge $j\to i$. For each predecessor output $y$, intersect all sets $x_i-H$ over messages with $i$ occupied and $y\in A_j(x_j)$. Empty intersection forbids this edge. Otherwise identify outputs that must share a shift for a message, intersect again on each equivalence class and select any surviving shift. This decides the common-shift condition for the edge exactly. A cycle cover of passing edges meeting the lengths above rules out a rate above $401^{1/5}$ for that family. A failed test can motivate retaining the restricted traces instead of requiring common shifts.

## Why even a subexponential partition cannot make it universal

The [translated-tree argument](../../2026-12-27_move99-configuration-entropy/RADIUS.md) can hide the code from every such test on the same realization. There exist full codes approaching capacity for which a subset admitting the above shifted-alphabet rule on cycles of lengths at least 44 contains at most $2e^{-0.04n}$ of all words. Here $n$ counts single letters and is divisible by five. This holds under arbitrary regroupings into blocks. It also applies when the common-shift condition is relaxed to membership for all compatible predecessor outputs.

Take a fixed length-$d$ code with $M\ge3^d$ words. At each tree node append a fresh uniform translate of this code, independently at every node. Use $n/d$ levels. The first differing branch separates any two paths. A uniform path averaged over translates has uniform letters. Work along multiples of $40d$.

A test specifies the grouping, cycles and functions $s_i$. On each edge it necessarily implies $x_i\in H+s_i(x_{i-1})$, by choosing the output equal to the predecessor block itself. Drop one edge per cycle and any edge with either end touching the first $3n/40$ letters. At least
$$
 n/5-n/220-2(3n/40)=n/22
$$
edges survive, forming disjoint paths entirely in the suffix. For independent uniform suffix letters the probability of all surviving constraints is at most $(6163/16807)^{n/22}<e^{-0.04n}$. Reveal each path from its start.

The fraction of leaves passing those surviving constraints is an average of $M^{3n/(40d)}$ independent numbers in $[0,1]$, one per suffix subtree, each with the stated expectation bound. Hoeffding gives probability at most
$$
\exp\left(-2\exp\left[n\left(\tfrac{3}{40}\log 3-0.08\right)\right]\right)
$$
of exceeding $2e^{-0.04n}$. The inner coefficient is positive. For rational checks, $6163/16807<3/8$, $\log(8/3)>10/11$ and $\log3>1+1/12$ by the positive odd-power series for twice the inverse hyperbolic tangent. There are at most $\exp(O(n\log n))$ tests since the alphabet of functions is fixed. A union bound proves simultaneous avoidance, and taking a diagonal sequence of base codes gives the rate assertion. In particular even a cover by subexponentially many classes, each choosing its own ordering and shifts, cannot capture this sequence. If equality with Lovász holds the same obstruction applies at that rate.

**Remaining test.** Allow each switch to depend on two or more previous outputs and compute the periodic transfer on their joint states. For a fixed memory $m$ the state update drops the oldest symbol and appends a fresh output. The one-step contraction can be zero in strength because the retained symbols are deterministic. Measure contraction of the $m$-step product and compute the restricted trace on at least one cycle with genuine ambiguity. Compare its gain against replacing the cycle by a revealed initial state. This can improve a ceiling for an explicit feedback construction. For unrestricted strictness a fixed memory with an acyclic ordering after cutting few edges still faces the translated-tree obstruction. An extension would need a quantitative handle on dependencies that grow with dimension.
