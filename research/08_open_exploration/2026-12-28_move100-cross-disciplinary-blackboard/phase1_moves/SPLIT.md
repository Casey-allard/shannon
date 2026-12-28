# The first separating coordinate does not tell the whole story

[Move 99](../../2026-12-27_move99-configuration-entropy/FLOWS.md) assigns each pair of full words to a separating coordinate and seeks a PSD matrix on the assigned edges with prescribed row sums. In a fixed order, assign the **first** separation. The Gram of $d_v$ in [TRANSPORT](TRANSPORT.md) has this support on new prefixes. The distinction is that it must factor through a representation before the step and a complementary one after it. Here is an exact separation at one step. It makes no claim about optimizing over other assignments or the full Move 99 method.

## A usable bound without optimizing matrices

Use [FACTOR](FACTOR.md) notation. On the child support let $R$ join separated parents, and $B$ join distinct confusable children. The remaining pairs are precisely those first separated here. Suppose on a subset $A$ of children both $R[A]$ and $B[A]$ are bipartite. Then
$$
 \sum_{v\in A} z_{u(v)}w_v\le3
 \quad (z\in\mathcal T(G),\ w\in\mathcal T(\overline{G'})).
$$
Indeed $z$ pulled back to children has sum at most one on each $R$ edge by orthogonality, as does $w$ on each $B$ edge. Each such vector on a bipartite graph is a mixture of independent sets. With a uniform random threshold $h$ in $[0,1]$, take the left vertices of weight above $h$ and the right vertices of weight above $1-h$. Draw the two sets independently. Their intersection has no edge of either kind, so its letters are pairwise separating, with at most three possibilities. Take expectations.

For $A$ the whole support this proves $M_*\le3$ by Cauchy–Schwarz for **any** law. More generally put $a=p(A)$, $b=3/T$. When $a>b$,
$$
 L\ge a\log(a/b)+(1-a)\log((1-a)/(1-b)).
$$
Indeed for optimal $x,y$ of FACTOR the subprobability $q_v=x_u y_v/T$ has $q(A)\le b$ and $L=\sum p_v\log(p_v/q_v)$. Group the two regions by the log-sum inequality, appending unused mass outside $A$. The proof works whenever both overlap vectors on $A$ are mixtures of independent sets of their respective graphs. Bipartiteness is sufficient and can be quite restrictive.

## Seven words and all 126 splits

Choose any nonempty proper subset $E$ of the seven cycle edges. For each label $i$ make a distinct old prefix as follows.

1. Give each edge in $E$ its own coordinate. Its endpoints take 0 and 2, all other vertices take 1.
2. Append the three binary digits of $i$ to the prefix, making all prefixes distinct without separating any more pairs.
3. Emit $i$, then $2i$ modulo 7. This suffix alone guarantees a code.

At the step emitting $i$, $R=E$ and $B=C_7\setminus E$ on the seven vertices. Each is a union of paths, so the loss is at least $\log(T/3)$ for every law. Yet **all 126 splits have the very same assigned graph** $\overline{C_7}$. For the uniform law the old row test has zero error, witnessed by
$$
 X_{ij}=\frac{\cos(\pi/7)+\cos(6\pi(i-j)/7)}{1+\cos(\pi/7)} .
$$
This is a nonnegative combination of a constant Gram and a planar unit circle Gram, normalized to unit diagonal. The entries at distances 1, 2 and 3 are respectively $0,c_2,c_3$. The unsplit case $E=\varnothing$ has the same assigned graph and zero step loss for uniform inputs. Its old graph is complete and the new one is the cycle.

For $E=\{\{0,6\}\}$ a rational certificate in (1) of FACTOR is particularly short. Put $s=(1/4,1/3,1/4,1/3,1/4,1/3,1/4)$ by mixing the six consecutive path edges with probabilities $(3,1,2,2,1,3)/12$. Put $t_i=1/(21s_i)$ by mixing the old complementary edge $\{0,6\}$ with probability $4/21$ and the five internal singletons with probabilities $t_i$. Clique indicators belong to the respective bodies. Then $p_i/s_i=3t_i$. [Reproduction](../checks/transport.py) checks the actual words and rational certificate.

## Scope and the next obstruction

The seven-word example persists with an arbitrary common graph factor $H$ before and after and an independent law on it. Tensor $s$ with an optimal primal vector of $H$ and $t$ with its complementary vector. Their coordinatewise product is the law on $H$, keeping (1) unchanged. The first separation matrix on copies can be block diagonal. A large common factor can destroy bipartiteness of the full graphs even though the product certificate survives.

For the pentagon the split argument gives 2 in place of 3 on split steps. On the capacity-attaining diagonal the second step has $R$ a five-cycle and $B$ empty, outside the premise. This test cannot be applied to every step just because some seven-label subgraph admits it. A global witness needs control of the masses and cross terms. At present no theorem forces a positive density of such losses.

## Correlated side information can erase the gain

Take **any subset** of the earlier coordinates as the local prefix $U$, the others as $H$, and write $V=(U,i)$. Use the actual marginal laws. With no independence or full product support assumed,
$$
 L_{\rm full}\ge L_{\rm local}-I(V;H).
$$
Indeed $F(V,H)\ge F(V)+F(H)$ by tensoring primal vectors and restricting to occupied pairs. In the opposite direction use optimal complementary vectors for $U$ and $H$. Their tensor product is feasible on the complement of the joint prefix graph, giving $F(U,H)\le F(U)+F(H)+I(U;H)$ by the dual inequality. Subtracting proves the stronger estimate with **$I(U;H)$** alone. Thus a local split as above costs at least $\log(T/3)-I(U;H)$ even inside an arbitrarily large prefix. A sharper price is the exact nonnegative excess $F(U,H)-F(U)-F(H)$, computable before the letter is known.

Dropping this price fails. Append old coordinates separating precisely the remaining cycle edges, by the same 0, 1, 2 construction. The uniform seven labels now have old graph $\overline{C_7}$ and new graph edgeless. The step has loss $\log T-\log7+\log(7/T)=0$. Here the old shared information is substantial. This rules out summing local split gains across correlated pieces without a compensating bound. It leaves open whether the **change** of the excess across many steps can be controlled collectively.

## Charging disjoint blocks, and the limitation of a prescribed scale (B92)

There is one way to remove the correlation cost completely. For a coordinate block $J$ use only its projected prefixes and their true marginal probabilities. Put
$$
 d(J)=|J|\log T+F(X_J).
$$
This is the sum of all local step losses inside $J$ in any internal order, even if the projection is not a code. For disjoint blocks $\sum_J d(J)\le\Delta$ by tensoring primal representations, adding omitted coordinates as singletons and using full separation at the endpoint. Thus all local split steps can be charged inside each block, independently of correlations **between** blocks. This does not permit using the same old coordinates in several blocks.

As in [Move 99's guard examples](../../2026-12-27_move99-configuration-entropy/TAGS.md), the scale matters. Here the tests are all the projected potentials, with exact uniformity on the data sites. Fix **any** prescribed scale $k(N)=o(N)$. From any sequence of codes one can construct one of the same limiting rate on lengths $N$ such that even the best disjoint packing of blocks of size at most $k(N)$ has total $d$ at most $o(N)$.

Start at length $n$ and let $l$ be the maximum of 1 and $\lceil k(j)\rceil$ over $n\le j\le2n$. This is $o(n)$. Take $d$ least with
$$
 7^d>\sum_{j=1}^{l}\binom nj6^j.
$$
Then $d=o(n)$ by the binomial bound $(6en/j)^j$. Some linear map from $d$ uniform heptagon symbols to $n$ symbols has every projection of size at most $l$ uniform. For a random matrix each nonzero combination of at most $l$ rows vanishes with probability $7^{-d}$, so use a union bound. Translate the original code by the image of the seed and append the seed encoded injectively in $\lceil d\log_3 7\rceil$ letters from $\{0,2,4\}$. Equal seeds preserve separation and unequal seeds separate in the appended coordinates. The new length $N$ lies between $n$ and $2n$ eventually.

Every tested data projection is uniform under uniform message and seed, hence has $d(J)=0$ by the cycle product representations. A block containing $g$ appended sites has $d(J)\le g\log T$ by reading those sites last and using $F'\le F$. Summing gives the obstruction even for fractional packings with total incidence weight at most one per site. The construction allows grouping after seeing the code. It does not defeat a scale selected from the code itself, conditioning on the seed at entropy cost $o(N)$, or using the full correlated prefix. The uniform projection argument works also on the pentagon and proves no universal gap.
