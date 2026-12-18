# Seven-way gluing cannot be inferred from proper layer intersections

The [cyclic gluing identity](README.md) evaluates an atlas of seven inclusion-maximal suffix codes $Y_i$ by $F(Y)=\sum_x\nu(J_x)$, where $J_x=\{i:x\in Y_i\}$ and $\nu$ counts the maximum disjoint adjacent pairs in the cyclic membership pattern. Here two realizable atlases of actual strong powers have the same complete intersection data on every proper subset of layers, yet their one-step gluing values differ by a positive fraction of the true suffix independence number in arbitrarily large dimensions. This obstructs a point estimate from such summaries. An upper bound optimizing over all compatible realizations or a proof relating consecutive optimal atlases is still possible.

## Which incidences the objective uses

For $J\ne\mathbb Z_7$, decompose $J$ into runs of consecutive sites. A run of length $\ell$ contributes $\lfloor\ell/2\rfloor$ dominoes. It contains $\ell-k+1$ windows of length $k\le\ell$, and $\sum_{k=2}^\ell(-1)^k(\ell-k+1)=\lfloor\ell/2\rfloor$. For the full seven-cycle the alternating sums over lengths $2$ through $6$ give seven, while only three dominoes fit. Thus

$$F(Y)=\sum_{k=2}^{6}(-1)^k\sum_{i\in\mathbb Z_7}\left|\bigcap_{j=0}^{k-1}Y_{i+j}\right|-4\left|\bigcap_{i\in\mathbb Z_7}Y_i\right|.$$

The [exact checker](check_contextual_ambiguity.py) confirms the identity on all 128 signatures without solving an LP.

## A six-wise parity trade in true heptagon powers

Let $W$ be a maximum code of $C_7^{\boxtimes m}$ with $a_m=|W|\ge64$. Partition it into groups of 64 words and a remainder. Over each group, label its words by the 64 even-parity seven-bit strings for the first atlas and by the 64 odd-parity strings for the second. In the added suffix coordinate put $A=\{0,2,4\}$, $B=\{1,3,5\}$ and $D=\{2,4,6\}$, all maximal independent. For a base word $w$ and layer $i$, use the fiber $A$ when bit $i$ is zero. At a one-bit use $B$ in layers $0,\ldots,5$ and $D$ in layer 6. On the remainder use $A$ in every layer in both atlases.

Each $Y_i\subseteq C_7^{\boxtimes(m+1)}$ is independent and inclusion-maximal: $W$ dominates the base and the three-point fiber at a dominating base word dominates the last coordinate. Every bag has size $3a_m$. This is at least $(6/7)a_{m+1}$, since summing the independent projections of the seven adjacent heptagon-layer pairs gives $2a_{m+1}\le7a_m$.

Restricted to any proper subset of the seven bits, even and odd strings have the same multiplicities. The sizes of all proper bag intersections therefore agree, as do all exact membership-pattern distributions within at most six selected layers. On a full group of 64 base words, the all-layer intersection has sizes 3 and 2 respectively. Indeed, if bits $0$ through $5$ are mixed then $A\cap B$ is empty. For their two constant patterns the seventh bit is fixed by parity and one checks the two remaining intersections. The exact lifted sizes per group are 430 and 434. Consequently the difference is $4\lfloor a_m/64\rfloor$, at least $(1/56-o(1))a_{m+1}$ as $m\to\infty$. Both atlases are physical, and the sizes of their bags and their lifted codes have $m$th roots tending to $\Theta(C_7)$. This does not make them exact maximizers of the one-step lift.

## A pair-summary test for the monodromy lower bound

There are also two atlases on $C_7^{\boxtimes2}$ with ordered layers $(A,A,A,A,A,B,C)$ and all layer sizes exactly ten. The checker encodes each bag by the integer bitmask whose $7x+y$ bit marks $(x,y)$. In each atlas $|A\cap B|=2$, $|A\cap C|=2$, $|B\cap C|=6$. The triple intersections are zero and two. Thus the lift sizes are 30 and 26 despite identical ordered pair-intersection matrices. The remaining three nonidentity layer transitions admit respectively two, one and two confusable bijections. Across all four combinations the seven-step monodromy has the following numbers of odd cycles.

| Lift size | Odd cycles, one count per matching system | Maximum odd cycles | Actual loss $70-2F$ |
|---|---|---:|---:|
| 30 | 4, 4, 10, 10 | 10 | 10 |
| 26 | 4, 4, 8, 10 | 10 | 18 |

In each case one monodromy is the identity. Replacing each layer by $Y_i\times W$ for any maximum suffix code $W\subseteq C_7^{\boxtimes m}$ preserves maximality and scales all intersections and $F$ by $a_m$. Matching the fibers identically and fixing identical padded dummies still permits the identity monodromy. Thus the maximum possible number of odd cycles is the full padded size $a_{m+2}$ for both atlases, despite a difference of $8a_m$ in their losses. Complete pair-intersection sizes and the maximum odd-cycle count together do not determine the actual loss. This example supports the monodromy lower bound and shows the size of its possible slack.
