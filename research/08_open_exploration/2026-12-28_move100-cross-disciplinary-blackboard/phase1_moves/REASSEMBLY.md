# Reassigning the coordinates of a smallest witness

[RECORD](RECORD.md) minimized length first. That choice obstructs splitting a site into private copies. We now minimize **number of words first**, then total fixed incidences, then length. This can change the witness. The [filling equivalence](EXTERNAL.md#why-the-verification-works) still gives such a finite witness precisely when $\Theta(C_7)>r$. Throughout take $3<r<T$, $M$ words, $w_x=r^{-d(x)}$, total weight above one.

Any replacement on fewer words must have weight at most one in **any** length. Any replacement on the same number with fewer fixed incidences must also have weight at most one. In particular [both selective inequalities](RECORD.md#selective-erasure-gives-a-local-constraint) hold. We can use separate copies of coordinates freely so long as the final comparison saves words or incidences. This uses the actual assignments on a code beyond the [component averaging](../../2026-12-27_move99-configuration-entropy/BALLS.md) and [two-point tests](../../../05_exact_theta_stages/stage26_theta_c7/integration/CYCLE8_BLACKBOARD.md).

## The two sides of any cut

Fix a nonempty proper set $J$ of sites. All sites are used by length minimality. On words with $f_x=|\operatorname{fix}(x)\cap J|>0$, let $H$ join pairs with no separation outside $J$. Choose any component $C$ of $H$. On $C$ allow **any** graph $G$ which includes every edge of $H[C]$ and uses only pairs separating somewhere in $J$. Thus a pair separating on both sides is optional.

Put $p_x=r^{-f_x}$ and $v_x=w_x/p_x$. For a nonempty $U\subseteq C$ define $q_U$ as the largest sum of $p_x$ in a clique of $G[U]$. Then
$$
 \begin{array}{ll}
 \displaystyle\sum_{x\in I}v_x < w(C) &\text{for each independent set }I\text{ in }G,\\[3pt]
 q_U\le1, &\qquad
 \boxed{w(U)<q_U\,w(C)\quad\text{if }G[U]\text{ is perfect}.}
 \end{array} \tag{1}
$$

For the first inequality keep $I$, erase its fixed letters in $J$ and discard $C\setminus I$. A word outside $C$ must separate from every retained member outside $J$, including when it is blank throughout $J$. Minimality gives the strict inequality. For the second, a clique projects to a separated partial code on $J$. A proper subfamily has fewer than $M$ words. Even if the clique were the whole code, some fixed incidence is lost on projection, so the same bound applies.

For the boxed conclusion use a distribution on independent sets of $G[U]$ covering each $x$ with probability at least $p_x/q_U$. Averaging the first inequality gives (1). To check existence, recall that in a perfect graph every induced subgraph has chromatic number equal to clique number. Replicating one vertex by an adjacent twin preserves perfection. In a tested induced subgraph containing both twins remove the copy first, obtaining clique number $h$. If some maximum clique contains the original, use one extra color. Otherwise take an $h$-coloring before replication. Keep the color class containing the original, then color the remaining graph in $h-1$ colors. Indeed the remainder is isomorphic to an induced subgraph before replication, and every old maximum clique avoided the original and met its color class. This proves the replication claim. Now replicate each vertex to a clique of $\lfloor Lp_x/q_U\rfloor$ copies, deleting zeros. The largest clique has size at most $L$. Choose one of $L$ colors uniformly, then take a subsequential limit as $L\to\infty$.

Thus **no allowed graph on any component is perfect**. In particular some pair in that component separates only on the exterior, or the complete graph would be allowed. Also if a proper subfamily of at least two words separates internally using only sites private to that subfamily, the construction is impossible. Take those sites as $J$. Every active word is in that subfamily and the complete graph is allowed on each component. This excludes the private branching example at the end of [SPARSE](SPARSE.md) as a smallest witness.

For one site we have $q_U\le3/r$. For two sites we have $q_U\le10/r^2$. To see the latter, a full two-letter family has size at most ten by summing adjacent slices, each containing at most three words. All singleton words must occupy the same coordinate and use separated letters there. With one singleton the other words are limited to a four-letter path in that coordinate, hence at most six by an edge cover. With two singletons their common allowed letters form at most one edge or one vertex, giving at most three other words. With three singletons there is no room left. The possible weight numerators after multiplying by $r^2$ are bounded by $10,r+6,2r+3,3r$, all at most ten in this range. Therefore any deletion making **any** allowed two-site graph perfect removes more than a fraction $1-10/r^2$ of the component weight. At the Lovász limit this fraction approaches $0.0914\ldots$.

## Components that meet cannot be identified cheaply

Assign each unordered pair to any one of its separating sites. At each site split the assigned graph into connected components, and give each component its own copy of the site. Every occupied occurrence has an assigned edge because (1) of [RECORD](RECORD.md#selective-erasure-gives-a-local-constraint) forbids isolated vertices in the graph of exclusive pairs. Each word keeps exactly its cost. All assigned separations survive.

Take two such components at different sites, with nonempty intersection $U$. Even allowing any relabeling on each component that keeps its assigned edges separated, every cycle symmetry $\phi$ satisfies
$$
 r\sum_{x\in U:\,a_x=\phi(b_x)}w_x < w(U), \tag{2}
$$
where $a_x,b_x$ are the resulting labels on the two sites. Delete the disagreeing words in $U$ and merge these two site copies, applying $\phi$ on the second. This preserves every remaining assigned separation. An agreeing word loses a fixed incidence. If the inequality failed, at least one word would agree, and the result would contradict the first or second minimality condition. In particular every intersection has at least four words and no one word weighs as much as $1/r$ of it.

For the original **unsplit** coordinates the same comparison applies. In this case every two sites intersect, since otherwise merging reduces length at no other cost. For private copies the nonempty-intersection qualification is essential.

## How much direct overlap can buy

[The ten-word square](RECORD.md#selective-erasure-gives-a-local-constraint) passes the single-site test. Its products also pass even when each selected word chooses its own **one** erasure. Group erasures by the affected factor and the untouched surrounding words. Within a group the selected words must erase the same coordinate, since otherwise no separation is left. Apply the single-site inequality there. Closed neighborhoods from different groups are disjoint. Indeed an intersection across two distinct factors would give a common word equal to each selected word off its affected factor and confusable with each surviving letter in that factor. The selected words could not separate after erasure. This is the obstruction faced by [G40](../G40.md).

One erasure **per factor** already defeats the product test. On two copies of the square $B$ select $(a,f(a),b,f(b))$ for $(a,b)\in B$, where $f=(0,4,0,4,1,3,5)$. Erase letters two and four. The remaining pairs are exactly $B$, so they separate. Even discarding every unselected word costs at most 100 in total including the selected words, against a replacement weight $10r^2$ in original word units. For $r>\sqrt{10}$ this improves the weight. Thus no inference from single-site expansion to the unrestricted erasure inequality is justified by taking products.

## Orbit patterns inside a component

For a completely fixed reference on $J$ let $S_d(y)$ be the set of positions of distance $d$ from it, ignoring blanks. For either $d=2,3$ and any specified pattern $A\subseteq J$, component-normalized weights satisfy
$$
 \boxed{\mathbb E_C[\mathbf1_{\{S_d=A\}}(r/3)^{f_y}(3/c_d)^{|A|}]\le1,\qquad c_2=2,\quad c_3=1.} \tag{3}
$$
Indeed at a prescribed position cover the two allowed symbols with $c_d$ cliques. Elsewhere cover the other five letters with three cliques. Choose a covering clique independently and uniformly at each position. Keep words of this pattern whose fixed letters belong to the chosen cliques, with blanks always passing. The kept words cannot separate on $J$, so the first inequality in (1) applies to their **joint** erasure. Average and use the product coverage probabilities. For $S_2\cup S_3$ each side admits two cliques, giving the bound $\mathbb E_C[\mathbf1_{\{S_2\cup S_3=A\}}(r/2)^{f_y}]\le1$.

If $k=|J|\to\infty$, $r$ stays above three by a constant, and $\Pr_C(f_y\ge\beta k)\ge e^{-o(k)}$ for fixed $\beta>0$, both kinds of supports are simultaneously large and diverse. Indeed for each orbit, each Hamming ball of radius $\epsilon k$ on this event has mass at most $\exp(k[h(\epsilon)-\beta\log(r/3)])$, with $h$ binary entropy and $\epsilon<1/2$. Choose $\epsilon$ to make this exponentially small. First remove the two balls about zero, then greedily choose words, removing both balls about each chosen pattern. This gives exponentially many words separated in **both** support metrics. For $J$ equal to the fixed sites of a reference word $x$ in the component, these are actual separations from $x$. They need not be the only separations from $x$ when a different block is used.

The occupancy assumption is automatic for a full code. For a partial code with shortest word $x$ of cost $k$, a sufficient condition at that reference is $k/n>1/2$ by a fixed margin, since every word then has $f_y\ge2k-n$. Neither (1) nor (2) yet forces linear overlap in the sparse case. On the pentagon the single separating orbit and $r<3$ preclude this two-orbit argument.

## A local form and a simultaneous merger

The computer science review sharpened (1) and (2). In (1) replace $w(C)$ on the right of the boxed inequality by $w(N_H[U])$, using the closed neighborhood. Indeed for an independent $I\subseteq U$ erase on $I$ and discard only $N_H[I]\setminus I$. Thus $\sum_{I}v_x<w(N_H[U])$. More generally, even without perfection any fractional cover of $U$ by independent sets of $G[U]$ with demands $p_x$ must have total coefficient strictly greater than $w(U)/w(N_H[U])$ by summation.

In the component argument merge **any number** of chosen components, each with its own cycle symmetry. Let $l_y$ count chosen components containing $y$, $D=\{y:l_y\ge2\}$. Whenever $D$ is nonempty,
$$
 \sum_{y\in D:\ \mathrm{all\ transformed\ labels\ agree}} r^{l_y-1} w_y < w(D). \tag{4}
$$
Keep words with at most one chosen occurrence as well. The same proof works since any assigned edge on a merged site still has its separated labels after transformation. For two components this forces each atom of both the sum and difference of their labels modulo seven to have normalized mass below $1/r$ on the intersection. For $t\ge2$ components containing a shortest word $x$, align $x$. Then $|D|>r^{t-1}$ because no word weighs more than $x$.

### Distance diversity at every word

Fix **any** word $x$ of cost at least two, and take all the split components containing it. For every $y\ne x$ one of these components contains the assigned edge $xy$. Hence $l_y\ge1$ and among the $l_y$ distances to $x$ is a two or three. Use the original labels and call $y$ diverse if at least two of its distances on these components are different. Write $V_x$ for that set. Align $x$ to zero independently at each site, choosing the orientation uniformly. For $y\ne x$ with $l_y\ge2$, the probability of agreement after the merger is zero if diverse, and $2^{1-l_y}$ otherwise. Averaging (4) gives
$$
 \boxed{
 w(V_x)>
 \frac1r-w_x+
 \sum_{\substack{y\ne x,\ l_y\ge2\\ y\notin V_x}}
 \left[(r/2)^{l_y-1}-1\right]w_y .
 } \tag{5}
$$
The $1/r$ comes from $x$ itself, since $l_x=d(x)$. The same reasoning on any subcollection containing $x$ gives a term $(r^{t-1}-1)w_x$ when using $t\ge2$ sites. There a nondiverse word may have distance zero throughout, which increases its agreement probability to one.

For every $x$ in this code, $d(x)\ge2$. Indeed by (1) of [RECORD](RECORD.md#selective-erasure-gives-a-local-constraint), every component of an exclusive site graph contains all seven letters. If $x$ occupied just that one site, no other word there could use either adjacent letter. Moreover $W=\sum w_x\le 1+\min_x w_x$ by deleting a lightest word. Thus (5) gives a uniform positive fraction even for short words, at least $(1/r-1/r^2)/(1+1/r^2)$, and for $d(x)\to\infty$, $r\uparrow T$ it gives at least $1/T-o(1)=0.301416\ldots$ of the whole law. It holds for **each assignment** with its own components.

Distance diversity can include zero. For example the pair of distances $(0,2)$ qualifies. The bound is on genuine common occupied coordinates, but does not by itself force a one-step difference or both separating distances. Identifying this distinction is necessary before using (5) for mixed extraction.

### Forcing real adjacent letters in the common components

Take the same components through $x$, keeping their original letters. There is a stronger test tailored separately to each distance. Sample an independent clique of letters at each of these sites, relative to $x$ (subtract the reference letter). Select every word passing the clique tests where occupied, then erase all those sites on the selected words. Distinct selected words separated somewhere else. The cost comparison gives
$$
 \sum_y w_y r^{l_y}\Pr(y\text{ passes}) \le W.
$$
Indeed each nonempty selection would save incidences or words, and every word has $l_y\ge1$. For $d=1,2,3$ let $E_d(x)$ consist of the other words with at least one distance $d$ in the common components. Here are three laws. In each row take the displayed probabilities in order.

| distance to force | cliques relative to $x$ | probabilities | lower bound $g$ on $r^{l_y}\Pr(y\text{ passes})$ for $y\ne x$ avoiding this distance |
|---|---|---|---|
| 1 | $\{0\},\{2,3\},\{-2,-3\}$ | $1/r,(1-1/r)/2,(1-1/r)/2$ | $(r-1)/2$ |
| 2 | $\{0,1\},\{0,-1\},\{3,-3\}$ | $1/r,1/r,1-2/r$ | $r-2$ |
| 3 | $\{0\},\{1,2\},\{-1,-2\}$ | $1/r,(1-1/r)/2,(1-1/r)/2$ | $(r-1)/2$ |

Every allowed fixed letter pays a factor at least one. The assigned edge to $x$ gives a separating letter and hence a factor at least $g$. The reference itself pays at least one. Therefore
$$
 \boxed{\quad w(E_d(x))\ge (1-1/g)\,(W-w_x).\quad} \tag{6}
$$
This forbids explaining all the diversity in (5) by zero differences. It puts a lower bound approaching $0.137$ of the other weight on actual adjacency, and $0.241$ on twos, uniformly in the assignment. The three assertions are separate. In particular [Move 97](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) needs a **single** pair with a one and a two and no three, including outside the selected components. The sum of these three fractional lower bounds does not imply that event.
