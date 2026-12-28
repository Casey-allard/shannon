# Full assignment entropy from choices on coordinate lines

B60 separated pairwise rigidity from joint freedom. B61 prevented a test chosen in advance on all near-rate codes. We now work with an **arbitrary fixed** alphabet of alternatives and all Cartesian powers of that alphabet. This keeps every pairwise constraint across the power. The [cover obstruction](COVERS.md) shows why giving independent lists to individual words is too strong a requirement for an efficient cover. The following limit instead lets choices interact within an entire coordinate line.

## Setup and theorem

Let $H$ be a finite confusability graph partitioned into $q\ge2$ cliques $V_1,\ldots,V_q$, with a nonempty finite set $\mathcal P$ of independent transversals. Use closed confusability throughout. A full array assigns to every $x\in[q]^k$ a vector in $\prod_i V_{x_i}$, so that different labels get nonconfusable vectors in the strong power. Let $F_k$ count these arrays.

Each axis line $L$ in $[q]^k$ has $q$ labels. Read the output in its varying coordinate at each of these labels. The resulting pattern is in $\mathcal P$ because all other output coordinates belong to common cliques. The $N_k=kq^{k-1}$ line patterns determine the array. Across a pair of labels differing in $d\ge2$ coordinates, validity requires separation somewhere among those $d$ coordinates.

Give each line a nonempty menu $A_L\subseteq\mathcal P$. Call the menus valid if **every** independent selection of one pattern per line is a full array. Put
$$
B_k=\max_{\text{valid menus}}\prod_L |A_L|.
$$
Then
$$
\boxed{\lim_{k\to\infty}\frac{\log F_k}{kq^k}
=\lim_{k\to\infty}\frac{\log B_k}{kq^k}
=\inf_{t\ge1}\frac{\log B_t}{tq^t}.}
$$
The logarithms are natural. No claim about partial transversals or varying $H$ is implicit. This is an internal derivation using a published container theorem.

## Proof

A dimension-$t$ face fixes all but $t$ coordinates of the label cube. Project to the $t$ free outputs there. All validity constraints within that face still apply since the discarded labels agree. The normalized log of $B_k$ is nonincreasing by averaging the log menu sizes over uniform $t$-faces. Also $F_k\ge B_k$.

Fix $t\ge2$. For each $2\le d\le t$ form a $2d$-uniform hypergraph on the $N_k|\mathcal P|$ line-pattern pairs. For two labels differing on exactly $d$ axes the $d$ lines through each endpoint in these axes are all distinct. Take a hyperedge for each choice of patterns on those $2d$ lines that makes the two outputs confusable in every differing coordinate. The other coordinates are automatically confusable. Remove duplicate hyperedges. A full array is independent in all these hypergraphs.

If the distance-$d$ hypergraph is nonempty, it has $\Theta_{H,d}(\binom{k}{d}q^{k-d})$ edges. Each $d$-face has the same finite number of such edges, and the $2d$ lines recover the unique face by their directions and common fixed labels. The average degree is therefore of order $k^{d-1}$. Any two vertices have codegree $O_{H,d}(k^{d-2})$. Distinct directions fix at least two free coordinates. Parallel distinct lines have different fixed labels in at least one further position, also forcing at least two free coordinates. Different patterns of a single line never occur together. This pair estimate bounds all higher codegrees.

Apply [Saxton and Thomason, *Hypergraph containers*, Corollary 3.6](https://arxiv.org/pdf/1204.6595#page=14) to each nonempty hypergraph, with fixed error $0<\epsilon<1/2$ and $\tau=k^{-1/(4d)}$. For each $2\le j\le2d$ the maximum $j$-codegree divided by the average degree times $\tau^{j-1}$ is $O_{H,d}(k^{-1+(j-1)/(4d)})=o(1)$. Thus the corollary's codegree hypothesis holds eventually. We obtain $\exp(o(N_k))$ containers, each spanning at most an $\epsilon$ fraction of edges, covering all independent sets. Intersect the families over the finitely many $d$, taking one container from each. Keep intersections admitting at least one full array. Such an intersection gives nonempty menus, possibly with unresolved conflicts.

In a uniform $t$-face the expected number of surviving distance-$d$ edges is at most $\epsilon e_{t,d}$, where $e_{t,d}$ is the total edge count of the dimension-$t$ hypergraph. Indeed every edge belongs to the same number of $t$-faces by its unique $d$-face. With probability at least $1-\epsilon\sum_{d=2}^t e_{t,d}$, the restricted menus are valid. On a good face their average log size is at most $\log B_t/N_t$, and on a bad face at most $\log|\mathcal P|$. Every line has the same probability of appearing. Thus the log number of arrays per line is bounded above by
$$
o(1)+\frac{\log B_t}{N_t}+
\epsilon\log|\mathcal P|\sum_{d=2}^t e_{t,d}.
$$
Take $k\to\infty$, then $\epsilon\downarrow0$ with $t$ fixed, then $t\to\infty$. Divide by $q$ to obtain the claimed normalization. This proves equality of exponential rates. It need not give a small cover by valid products.

## From menus to lists on a large subset

For a valid menu family, let $L_{x,i}$ be the set of values possible at label $x_i$ in the menu on the $i$-line through $x$. Give $x$ the product list $\prod_i L_{x,i}$. For labels $x,y$ differing in at least two coordinates, every pair of such options is separated. Otherwise one could realize their conflicting choices on the $2d$ distinct lines simultaneously. When the distance is one, both endpoints read the same line and this inference fails.

Partition the labels into $q$ equal classes according to the sum of their indices modulo $q$. Within a class all lists are compatible across distinct labels. Moreover
$$
\sum_{x,i}\log |L_{x,i}|\ \ge\ \sum_L\log|A_L|
$$
by projection onto the $q$ positions of each pattern. For maximizing menus some class therefore has mean log list size at least $\log B_k/q^k$. Thus any positive limiting full assignment entropy survives as compatible-list entropy per axis on at least a $1/q$ fraction of the labels. The discarded factor is constant for fixed $H$.

## An observer bound on menu projections

At each base label $a$ mark some options $S_a\subseteq V_a$. Let $G$ be any graph on the $q$ labels such that for each edge $ab$ all of $S_a$ is confusable with all of $S_b$. Write $p_a$ for the fraction of lines whose menu permits some marked option at position $a$. Then
$$
\limsup_{k\to\infty}\sum_a p_a\le\Theta(G).
$$
For each $x$ let $M(x)$ count the axes with an available marked option there. A uniform label has $\mathbb E M=k\sum_a p_a/q$. For each $l$-face consider vertices fully marked on its free axes. In any checksum class of that face, those vertices form a code in $G^{\boxtimes l}$ by the preceding paragraph. Hence at most $q\alpha(G^{\boxtimes l})$ vertices qualify. Double counting gives
$$
\mathbb E\binom M l\le \binom k l q^{1-l}\alpha(G^{\boxtimes l}).
$$
By $(M-l+1)_+^l\le l!\binom M l$ and Jensen,
$$
\sum_a p_a\le (q\alpha(G^{\boxtimes l}))^{1/l}+\frac{q(l-1)}k.
$$
Let $k$ and then $l$ tend to infinity. For just two marked labels with all cross choices conflicting one has the sharper $p_a+p_b\le2^{1/l}+q(l-1)/k$. In a face of dimension $l$ every fully marked vertex then lies in a binary cube and any two are at distance at most one, so at most two qualify. The double count uses uniform labels in the original $q$-ary cube.

## Exact answer for two alternatives

Suppose each $V_a$ has two choices called 0 and 1, with both constant assignments legal. Draw $a\to b$ for distinct labels when choice 1 at $a$ conflicts with choice 0 at $b$. Thus legal patterns satisfy exactly the implications $t_a\le t_b$ on arcs. Let $w$ be the maximum number of vertices in a set such that no member lies on a nontrivial directed cycle and no two are comparable by reachability. Then
$$
\boxed{\lim_k\frac{\log F_k}{kq^k}=\frac{w\log2}{q}.}
$$

To prove the upper bound take maximizing menus and pass to a subsequence on which all frequencies converge. Let $u_a$ be the limiting fraction of lines where 1 is possible and $l_a$ the limiting fraction where 1 is mandatory. The two-label observer bound applied to 1 at $a$ and 0 at $b$ gives $u_a+(1-l_b)\le1$ on every arc. Thus $u_a\le l_b$. Each pattern set has size at most two to the number of positions where both bits are possible. The limiting mean log size per line is at most $\log2\sum_a(u_a-l_a)$.

For a threshold $t$ uniform on $[0,1]$ allow both bits at labels with $l_a<t<u_a$, force 1 below the interval and 0 above it, ignoring the finitely many endpoints. All resulting choices are legal by the arc inequalities. The flexible labels form an antichain outside cycles, and their expected number is $\sum_a(u_a-l_a)\le w$. Conversely, for a maximizing antichain, force all strict successors to 1 and all remaining nonmembers to 0. Both bits are free independently at the antichain. Use those options in each coordinate of every label in every power. This gives the matching lower bound. It recovers the zero-entropy criterion of [M99.12](MASKS.md) and also gives the positive value whenever it fails.

For the directed path on two labels the answer is $\log2/2$. For a single allowed axis of the ten-word heptagon square, the directed contacts contain a spanning directed path and have no directed cycle. The answer is $\log2/10$ per word per square on either axis. For two masks anywhere on orbit 467 every such graph is strongly connected and the answer is zero. [Finite checks](checks/lines.py) include the pentagon controls. These are statements about products of the named base codes. Optimality of the square in its own dimension does not make its powers optimal.

## A projection inequality for arbitrary alphabets

Independent review supplied this strengthening. Give the vertices of $H$ any finite-dimensional unit-vector representation with orthogonality on distinct nonconfusable vertices. For a line $L$ and position $a$, let $P_{L,a}$ project onto the span of the possible output vectors at $a$. For valid menus,
$$
\limsup_{k\to\infty}\lambda_{\max}\left(\sum_a\mathbb E_L P_{L,a}\right)\le1.
$$
To see this fix a unit vector $v$ and put $w_{x,i}=\|P_{L_i(x),x_i}v\|^2$. On an $l$-face, the tensor subspaces from the free axes for vertices of one checksum class are mutually orthogonal. Indeed two labels differing in at least two positions must have an axis where **all** projected choices separate, since otherwise we could choose conflicting values on the distinct lines. Bessel applied to $v^{\otimes l}$ bounds the sum of products of the weights by one per class. Thus for a uniform vertex and uniform $l$-subset of axes the expected product is at most $q^{1-l}$. Replacing sampling without replacement by iid sampling changes this by at most $\binom l2/k$. With replacement Jensen bounds the expectation below by $(\mathbb E_{x,i}w_{x,i})^l$. Multiply the resulting bound on the mean by $q$ and take $k$ then $l$ to infinity. The estimates hold uniformly for $v$, including a maximizing eigenvector.

In particular, in any saturated Gram representation with a common unit handle of inner product $1/\sqrt q$, each projected weight is at least $1/q$. Two different unit vectors in a single span make it strictly larger, since equality in Cauchy–Schwarz would force both to equal the same normalized projection. Finiteness shows that all but a vanishing fraction of incidences have just one vector value. This constrains variation inside menus even when some pairs of alternatives are forced to share a vector. The [collapse at orbit 467](MASKS.md) explains why this last statement alone cannot prove rigidity.

## A test for the actual heptagon

Take the physical mask alphabet of [M99.17](LOCAL.md) for a length-$n$ code $B$ of size $q$, with $r$ selected axes and exterior graph $Y$. Put $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$. For a nonempty list $D$ of masks let
$$
R(D)=\left(\min_{\mu\ \mathrm{probability\ on}\ D}
\sum_{a,b}\mu(a)\mu(b)u^{d_H(a,b)}\right)^{-1}.
$$
Use the physical Gram vectors on the inside and a theta representation of $Y$ on the outside. At one incidence the Gram matrix within its possible mask list is $u^{d_H(a,b)}$, and the handle has inner product $1/\sqrt{T^r\vartheta(Y)}$ with each vector. A minimizing convex combination has squared norm $1/R(D)$. The handle's projection onto the span therefore has squared length at least $R(D)/(T^r\vartheta(Y))$. Consequently, for any valid line menus,
$$
\limsup_{k\to\infty}\mathbb E_{L,a} R(D_{L,a})\le \frac{T^r\vartheta(Y)}q.
$$
Here $L$ and the position $a$ are uniform and $D_{L,a}$ denotes the projected list at that incidence.

For any $0<\delta<1/2$ a row of the kernel on $D$ has at most $\exp(rh_2(\delta))$ entries of distance at most $\delta r$, with $h_2$ binary entropy in nats. All other entries are at most $u^{\delta r}$. Using the uniform law in the minimum gives
$$
1/R(D)\le e^{rh_2(\delta)}/|D|+u^{\delta r}.
$$
For a sequence of exact maximizers of sizes $q=A_n$ with $r\to\infty$ and $\log(\vartheta(Y)/A_{n-r})\le o(r)$, equality would give $T^r\vartheta(Y)/q\le e^{o(r)}$. For any fixed $c>0$ choose $h_2(\delta)<c$. The limiting fraction of menu incidences with $|D|\ge e^{cr}$ must then be exponentially small in $r$. This conclusion concerns each fixed base taken through its powers first. A positive fraction with such large lists would itself suffice for strictness even if the lists come from highly correlated patterns. Independent growth of the number of patterns is unnecessary for this implication.

## A one-copy formulation of the large-list question

The previous test has a useful finite form. Let $P$ be the set of legal one-copy patterns. A nonempty menu $A\subseteq P$ projects to lists $D_a$ at the labels. Build a graph on labels by joining distinct labels when some cross pair from these lists is confusable. If a partition into independent classes has entropy $o(r)$ under the uniform label, then the lists within each class are mutually compatible. For each class the minimizing vectors used above are orthogonal after normalization, giving $\sum_{a\text{ in class}}R(D_a)\le T^r\vartheta(Y)$ by Bessel. Jensen on each class gives
$$
\frac1q\sum_a \log R(D_a)
\le\log(T^r\vartheta(Y)/q)+H(\text{classes}).
$$
This makes a direct target on exact optimizers. Find many large lists whose **actual** conflicts admit a low-entropy coloring, with a controlled exterior support. The graph depends on the selected alternatives. Coloring all potential mixed contacts would revisit [B53](../2026-12-27_move97-localized-extraction/AVOIDANCE.md). An entropy bound for a single mask pair cannot suffice because $|D_a|\le2$ there.
