# What can all linear observations reveal at once?

[G181](../G181.md#adjudication) and [B92](SPLIT.md) hide from sublinear probes. [CEILING](CEILING.md) treats a fixed memoryless channel below threshold. Drop both restrictions by permuting a translated tree and retaining polynomially many trees with separated tags. Unlike ordinary [soft covering](https://arxiv.org/abs/1508.01602), all messages must remain separated. We ask only for sublinear information error.

## Result

For every sequence of length-d codes of size B there are codes of length $N=d^2+O(\log d)$ with $\log M=d\log B+O(\log d)$ such that a uniform word X satisfies simultaneously for **every** linear map L over $\mathbb F_7$
$$
 H(LX)=\min(\log M,\operatorname{rank}(L)\log7)+o(N).
$$
This includes every ordering of positions, every choice of relative phases $b\pm3a$ on disjoint pairs and every combination of them. For any attainable rate above $\sqrt7$, all m such residues in length $2m$ can thus carry nearly $m\log7$ entropy, even well below capacity. An entropy calculation on those residues alone cannot certify the rate. This is Shannon entropy, not a claim of uniform probabilities or resilience to taking arbitrary subcodes.

More generally put $n=d^2$ and prescribe at most $\exp(n^a)$ finite observation channels W on the n body symbols for any fixed positive a. With $U$ uniform on all body strings, $Y\sim W(\cdot|U)$ and $i=\log(W(Y|U)/P_Y(Y))$, the same construction gives
$$
 I(X;W(X_{\rm body}))=\mathbb E\min(d\log B,i)+o(n)
$$
simultaneously on the menu. In particular observing either endpoint report $x$ or $x+1$ equiprobably at each of any t specified sites yields conditional message entropy $(\log M-t\log(7/2))_++o(n)$. Above the threshold only sublinear **average** uncertainty remains. [Sphere lists](SPHERE_LISTS.md) explains why the worst-case issue persists.

## Proof

Use [CAUSAL](CAUSAL.md) with d consecutive blocks of length d and independent uniform translations at each tree node. Permute the n output positions uniformly. There are $M_0=B^d$ body leaves. First divergence separates, and averaging the tree gives uniform inputs even conditional on the permutation. Fix W and write P for the reference output law and $P_C$ for the output law of one tree. Under a random leaf and real observation define $L=\log(P_C(Y)/P(Y))$. Its expectation subtracts from $\mathbb E i$ to give the ensemble mean mutual information. Since $L\ge i-\log M_0$ and $\mathbb E L_-\le 1/e$ by the likelihood ratio under $P_C$, the desired upper bound follows.

Condition on the path, its translations, permutation and output. For a set S write $i_S=\log(7^{|S|}\Pr(U_S|Y))$, evaluated at this leaf. Group other leaves by j shared blocks. They have relative weight at most $B^{-j}$. After the first differing block their translations are fresh, so the remaining coordinates are uniform. Bound the fixed differing block by summing over its $7^d$ alternatives. More explicitly the likelihood averaged over the fresh suffix with a specified prefix of j blocks and a specified next block is at most $7^d$ times its average over that next block. Thus with $S_j$ the first j permuted blocks, conditional Jensen gives
$$
 \mathbb E[L\mid\text{path data}]\le
 \log\left(e^{i-\log M_0}+7^d\sum_{j=0}^{d-1}e^{i_{S_j}-j\log B}\right).
$$

We need an upper bridge estimate $\mathbb E\max_j(i_{S_j}-(j/d)i)=o(n)$. In the original coordinate order write $g_l=\log(7\Pr(U_l|U_{<l},Y))$. They sum to i and $\mathbb E\sum g_l^2=O(n)$ by boundedness of $p\log^2 p$ on $[0,1]$. For fixed S,
$$
 \mathbb E\exp(i_S-\sum_{l\in S}g_l)\le1.
$$
Indeed, conditional on Y, replace each successive posterior conditional at selected positions by the one using only previous selected coordinates and Y. Keep the original conditionals elsewhere. The ratio of this normalized probability to the original posterior is the displayed exponential on its support. Thus the expected positive maximum discrepancy over the d+1 sets is at most $\log(d+1)+1$ by a union bound. The random permutation is independent of the leaf value and observation in the ensemble.

For fixed increments subtract their mean and let $R_k$ be the partial sums in permutation order. $R_k/(n-k)$ is a martingale for $k<n$. At $h=\lfloor n/2\rfloor$, the variance of $R_h$ is $h(n-h)/(n(n-1))$ times the sum of squared centered increments by sampling without replacement. The maximal $L^2$ inequality through h and the reversed permutation on the other half give $\mathbb E\max_k|R_k|=O(\sqrt n)$ after averaging. This proves the bridge estimate with error $O(\sqrt n+\log n)$. Maximizing the linear interpolation between zero and $i-\log M_0$ proves the lower bound on information.

Each tree information lies in $[0,n\log7]$. Average $\lceil n^{a+3}\rceil$ independent trees. Hoeffding and a union bound give simultaneous error at most $\sqrt n$ from the ensemble mean. Append the tree index in separated ternary letters $0,2,4$. Mixing changes the conditional mean information by between zero and the tag entropy, by the chain rule. Arbitrary channels inspecting the tag are excluded. Include all body linear maps by increasing a if needed, since a basis of at most n rows suffices. Their i is constant equal to rank times $\log7$. For full linear maps, restricting columns to the body changes rank by at most tag length and adding the tag contribution changes entropy by at most tag entropy. This proves the first assertion.

## Consequence for the seven-phase chain

For any order of pairs assign each edge to the **first** separation. After k pairs, the graph is the blowup of the prefix confusability graph. For the graph potential F in [Seven phases](SEVEN_PHASES.md), with prefix P,
$$
 0\le F_k+k\log Q\le 2k\log7-H(P).
$$
The lower bound uses the product representation. For the upper, choose for each occupied prefix the copy with largest overlap square z. Their sum is at most $(7/T)^{2k}$ by the theta bound on the complementary graph (or tensor the complementary handle representation with these vectors and apply Bessel). Jensen applied to z divided by prefix probability gives the claim.

Take $k=\lfloor\log M/(2\log7)\rfloor$. The right side is $o(N)$ simultaneously over **all** pairings and orders. By telescoping the first k local losses, the total cheap trace there is $o(N)$ for every allowed split. Hence any limiting rate, including one with a strict deficit, can look tight throughout that fraction of the first-separation chain. At the same cut $H(X|P)=o(N)$, so later symbols have very little new Shannon entropy while still bearing the outstanding zero-error burden. The claim does not cover witness assignments that defer an available separation. A proof through the remaining cuts may assume this normalization without loss of asymptotic rate.
