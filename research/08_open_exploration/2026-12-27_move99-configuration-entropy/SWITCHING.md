# Sequential switches as a contradiction test

Assume $\Theta(C_7)=T=\vartheta(C_7)$. Then there are codes $C_n$ of size $M=T^{n+o(n)}$. We derive a restriction on their dynamics. [Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) could not retain enough words while deleting mixed contacts. Keep the contacts and ask how many changes they allow. Unlike the older [weighted contact operator](../../01_spectral_and_upper_atlas/c7_new_math/cycle11/packing/cycle11_packing.md#L10), we keep the orientation, reachability and history of the individual constraints.

## One-axis rule

Use the [Stage 26 directed slide criterion](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_deformation/README.md#which-centers-must-move-together). The new step is the entropy bound on a sequence of moves, including after thinning. For a current code $C$, distinct words $x,y$ and a coordinate $i$, put an arc $x\to y$ when $y_i-x_i=2$ modulo seven and every other coordinate differs by at most one step. Assign a bit $e_x$ to each word and add it on axis $i$. The new words form a code of the same size **exactly when**
$$
e_x\le e_y\quad\text{on every arc}.
$$
Indeed only a two-step separation can be lost, and only the change from two to one in its oriented order is dangerous. If another axis already separates the pair, it remains separated. The same rule works at five. Opposite signs reverse all arcs.

The allowed bits are constant on strongly connected components. On the resulting partial order by reachability, their ones are an upward closed set. Write $L_i(C)$ for the number of such sets and $w_i(C)$ for the largest antichain size. Choosing the upward closure of any subset of a fixed antichain gives distinct choices, so $\log L_i(C)\ge w_i(C)\log 2$. The number of words with no outgoing arc is also a lower bound for $w_i(C)$.

## Hereditary restriction under the equality hypothesis

Retain any subcode $C'$ of size $m=M e^{-o(n)}$. Pick an order of distinct axes, possibly adaptive from earlier moves. At each step choose uniformly among the $L_i$ current legal bit assignments. A fixed deterministic policy may choose the order based on earlier assignments. For the following entropy bound use positive shifts on all axes, or fix the sign for each axis in advance. Take a fixed number $k\le n$ of steps and write $C_j$ for the code before step $j$.

Then, uniformly over these choices,
$$
\sum_{j=1}^k\mathbb E \log L_{i_j}(C_j)=o(nm),
\qquad
\sum_{j=1}^k\mathbb E w_{i_j}(C_j)=o(nm).
$$
Indeed each final set identifies its bit masks word by word because the original signed binary boxes were disjoint. The deterministic policy can be replayed from the masks, including any axes on which every bit was zero. Therefore the chain-rule entropy on the left equals the entropy of the final code. The [configuration count](COUNTING.md) bounds this by $o(nm)$. The estimate is uniform since a failing subsequence would itself be a theta-rate sequence. In particular any positive fraction of axes must on average allow only subexponentially many choices in the number of messages, measured by mean log count.

**Sufficient contradiction.** Show that for every putative theta-rate sequence some subexponential thinning and order admit a positive lower limit for this normalized entropy, even along a subsequence. A lower bound on the normalized sum of expected widths suffices. This would contradict equality and prove strictness. It would still leave the exact value to determine. The theorem gives the necessary small-entropy statement only.

## Simultaneous restriction after a short sequence

There is a state reached after changing only $o(n)$ different axes where **every untouched axis** has $\log L_i=o(m)$ and therefore $w_i=o(m)$, simultaneously. This applies separately to every near-rate subcode above. It preserves exact maximal cardinality if we start at a maximum and use no thinning.

To see it, at every step choose an unused axis with largest current $\log L_i$, breaking ties deterministically. Continue for all $n$ steps. The expected sum of these maxima is $o(nm)$, so some realization has sum $\varepsilon_n nm$ with $\varepsilon_n\to0$. Among the first $\lceil n\sqrt{\varepsilon_n}\rceil$ steps some maximum is at most $\sqrt{\varepsilon_n}m$. Use the state just before that step. In particular all but $o(m)$ words on each untouched axis have both a predecessor and a successor. Sources, as well as sinks, form an antichain. Small width does not imply one strongly connected component.

This has a deterministic consequence for the **original** word set. Erase those $o(n)$ modified axes and retain message identities even when projections collide. Draw the same directed contacts on the remaining positions. Each such graph contains the final state's corresponding arcs, since an erased condition can only have removed constraints. Extra reachability can only decrease the number of upward closed sets. Thus a single small erasure set suffices to impose the same bounds on all other axes of the original projection. The converse is not asserted. Restoring coordinates while keeping all the required contacts and preserving a code is a further constraint.

The [Stage 26 erasure construction](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_deformation/CHIRAL_DENSITY.md#exact-erasure-robustness-via-an-ordinary-outer-code) rules out a prescribed universal sublinear deadline. For any specified sublinear erasure budget, an outer code can hide every initial contact through that budget without changing the limiting capacity. Our conclusion permits the number of changed axes to depend on the actual rate deficit and the sequence.

## The first shortcuts fail

1. **Static freedom.** On the repository's [367-word code](../../../external/c7_proof_bundle/certificates/witness_k5_367.json) the five directed graphs have respectively 977, 978, 972, 977 and 974 arcs and each is strongly connected. Hence only a common shift is possible on any one axis. A common shift changes none of the graphs. This differs from the [Stage 12 seed](../../02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt) of the same size. Its smallest nonempty legal positive slides have sizes 367, 367, 1, 1 and 367, confirming Stage 26. The [direct check](checks/contacts.py) verifies both inputs and tests the pentagon diagonal, where each graph is a directed five-cycle. On products of $a$ copies of the 367-word code, each axis initially has $367^{a-1}$ separate strongly connected components, one for each fixed choice of all other blocks. Thus its initial log count per word is $(\log2)/367$. One must follow what earlier moves do to later components.
2. **Independent choices at every site.** Suppose each word $x$ has a set of $k_x$ free axes, and *every* simultaneous choice from these individual subcubes still gives a code. The $K_u$-entries between distinct subcubes are zero. A uniform probability vector on one subcube has energy $((1+u)/2)^{k_x}$. Weight these vectors by reciprocal energy, sum and apply $K_u\succeq J/T^n$. This gives $\sum_x(2/(1+u))^{k_x}\le T^n$. Hence the mean $k_x$ is at most $\log(T^n/M)/\log(2/(1+u))$. A lower proof based entirely on such a product of choices already needs a theta gap. Sequential choices can be correlated.
3. **High entropy for the individual masks.** One common random binary shift has $n\log2$ entropy at every word but only $n\log2$ joint entropy. Only a genuine count of compatible choices, or a conditional entropy argument, can work.

## A first step after thinning

An axis with small average outdegree can be unlocked in isolation. If $A$ is a set of axes with mean outdegree $D$ across words and axes, retain words independently with probability $p$. The expected number of retained source-axis pairs with no remaining outgoing arc is
$$
p\sum_{i\in A,x\in C}(1-p)^{d_i^+(x)}
\ \ge\ p M |A|(1-p)^D.
$$
This is Jensen's inequality. For $D=e^{o(n)}$ take $p=1/(2+2D)$. For $D\ge1$ we have $(1-p)^D\ge1-Dp\ge1/2$. For $0\le D\le1$ use $(1-p)^D\ge1-p\ge1/2$. With positive probability the size is between $pM/2$ and $2pM$ and at least $pM|A|/4$ such pairs survive. Indeed the size-failure probability is $O(1/(pM))$ by Chebyshev, so even bounding the number of pairs by $M|A|$ there loses $o(pM|A|)$ for exponentially large $M$. This opens the axes **at the initial state**, including for the product example.

The missing step is persistence. A pair without an initial arc can gain one when a shift removes an earlier two-step separation. Before updating axis $i$, every newly appearing arc must come from a pair with a two-step difference on $i$, all its other original two-step differences on previously updated axes, and no original three-step difference. This follows because each previous change modifies pair differences by at most one. A pair with an original one-step difference on a previously updated axis may also lose eligibility by becoming separated there. The [localized contact sets](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#localizing-all-two-step-differences) track only part of this information. The next problem is to bound **which contacts become active together** under the legal update law. Treating previous shifts as independent can give an incorrect answer.
