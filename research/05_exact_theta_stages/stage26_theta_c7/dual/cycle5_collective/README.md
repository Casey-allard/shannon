# Exact capacity under an observer-load constraint

Let $C$ be a physically independent code in $\mathbb Z_7^n$. A location $y$ observes a word $x$ if every circular coordinate distance is at most one. With $h$ the ordinary Hamming distance, assign the reading

$$K_a(y,x)=a^{h(x,y)}\,\mathbf1\{x\text{ is observed at }y\},\qquad L_C(y)=\sum_{x\in C}K_a(y,x).$$

Call $C$ *quiet* when $L_C(y)\le1$ at every location, and write $Q(a)$ for the supremum over $n$ of the $n$th root of the largest quiet code size. Products of quiet codes are quiet, so the supremum is also the asymptotic limit. For $a>0$ the load condition itself ensures physical independence: two distinct confusable selected words would give a reading greater than one at either selected word.

**The exact answer for every $0<a<1$ is**

$$\boxed{Q(a)=\min\!\left(\Theta(C_7),\frac7{1+2a}\right).}$$

The weight $a_*=1/(2\cos(\pi/7))$ gives the standard Lovász Gram matrix. At this weight, quiet codes retain the full unknown capacity $\Theta(C_7)$ even though the quiet constraint excludes some finite physical packings. The proof uses nonnegative weights and translations; it still applies when $a>a_*$ and the weight matrix has a negative eigenvalue. At $a=3/5$, for example, **$Q(3/5)=35/11$ exactly**, since the known 33-word cube gives $\Theta(C_7)\ge33^{1/3}>35/11$. [Cube witness](../../../../../external/c7_proof_bundle/certificates/witness_k3_33.json)

A physically sampled observer still sees an extensive mean separating distance between two posterior draws at rate $16/5$. At any attainable fractional ceiling with $1/2<a<1$, one can also realize the exact minimum limiting sign-information profile for every independent sign-error probability on the same quiet sequence. [Posterior separation and sign information](POSTERIOR.md)

At $a=1$, quietness requires that the ternary neighborhoods of distinct words be disjoint. Two such neighborhoods intersect exactly when every coordinate distance is at most two. The graph on one coordinate with edges at distance one or two is isomorphic to the complementary heptagon (its nonedges at distance three form a seven-cycle). Consequently $Q(1)=\Theta(\overline{C_7})\le7/\vartheta(C_7)<7/3$, a strict drop from the left limit $7/3$. At $a=0$ the convention matters: retaining the physical-code requirement gives $Q(0)=\Theta(C_7)$, while a load-only definition accepts the entire $7^n$-word space and gives 7. [Complement bound](../../../../../ShannonC7/LovaszC7.lean)

For $0<a\le1/2$ the quiet constraint is already automatic at each finite power. At a fixed observer, each visible root fixes the signs of its $h$ nonzero ternary offsets. The resulting faces of the binary sign cube are disjoint by independence, whence $\sum 2^{-h}\le1$. Summing all loads over observers yields $|C|(1+2a)^n\le7^n$. Uniform fractional mass $(1+2a)^{-n}$ at every word attains this fractional packing bound. The theorem identifies when the fractional value is also attained at the exponential rate by actual physical codes.

## How to disperse the readings of a finite base code

Fix a target $1<R<\min(\Theta(C_7),7/(1+2a))$. Choose a finite physical base $A$ of length $d$ and size $M$ with $R^d<M<(7/(1+2a))^d$. This is possible by taking products of a base beating $R$ and retaining an appropriate integer number of words. Write $q=M((1+2a)/7)^d<1$, the mean of $L_A(Y)$ for a uniform block location $Y$.

Use all $M^t$ message sequences of length $t$ over $A$. At each node of their prefix tree, shift the next copy of $A$ by its own independent uniform element of $\mathbb Z_7^d$. The two message paths of any distinct pair use the same shift in their first differing block; that block ensures physical independence. No header or coordinate is added at this stage.

For a fixed observer prefix of $j-1$ blocks, let $w_u\in[0,1]$ be the individual readings of the message prefixes and $S=\sum_u w_u$ their total. For any next observer block $y$ the new total is $S'=\sum_u w_u L_A(y-g_u)$, where the shifts $g_u$ at these nodes are independent conditional on earlier levels. Choose $q<q'<1$ and then a sufficiently small $\lambda>0$ such that $\log\mathbb E e^{\lambda L_A(Y)}\le\lambda q'$. This follows by differentiation at zero, since the base law is finite. Concavity of $z^w$ for $0\le w\le1$ then gives

$$\mathbb E[e^{\lambda S'}\mid \text{earlier levels}]\le e^{\lambda q' S}.$$

There are $7^{dj}$ observer prefixes at depth $j$. Choose a fixed $B$ with $\lambda B\ge d\log7+\log4$. The probability that any node of the observer grid at any depth $1\le j\le t$ violates $S'\le q'S+Bj$ is at most $\sum_{j=1}^t4^{-j}<1$. Hence there is a physically independent $M^t$-word code with **maximum observer load at most $Kt$** for a constant $K$ depending only on $A,a$. This uses $S_0=1$ and the geometric sum of the successive errors $Bj$.

## From linear maximum load to quietness

In ambient dimension $dt$, greedily thin this code to ordinary Hamming distance greater than $D=\lceil8\log(t)/(-\log a)\rceil$. Each greedy removal deletes at most $\sum_{i=0}^D\binom{dt}{i}6^i=\exp(O_A(\log^2 t))$ words for large $t$. The resulting pool has $M^t\exp(-O_A(\log^2t))$ or more words and total load at most $Kt$ per observer.

At any observer, at most one pool word lies within ordinary Hamming distance $D/2$. Every other weight is at most $t^{-4}$. Retain each pool word independently with probability $p=1/(4(K+1)t^2)$. The expected sum $W$ of these light weights at any observer is at most $1/(4t)$. For each light weight $u\le t^{-4}$, convexity gives $e^{t^4u}-1\le(e-1)t^4u$. Independence of retention therefore gives

$$\Pr(W>1/t)\le\exp[-t^3+(e-1)t^3/4]\le e^{-t^3/2}.$$

A union bound suffices for all $7^{dt}$ observers. At the same time the retained cardinality is at least half its exponentially growing expectation with probability tending to one, by the binomial variance bound. Choose an outcome satisfying both estimates. At a center of the retained code the total load is exactly one. Elsewhere the single possible heavy retained word has weight at most $a$, so the load is at most $a+1/t<1$ for large $t$. The retained cardinality is $M^{t-o(t)}$. In fact, **at every location the load left after removing its largest individual term is at most $1/t$**. Since the original target $R$ was arbitrary and both reverse upper bounds hold, this proves the stated capacity formula.

## Linear physical separation and exponentially small secondary readings

At each fixed $1<R<Q(a)$ one can obtain both properties in the same codes. Choose a rate margin $R_1>R$ below $Q(a)$. The preceding construction gives arbitrarily long quiet bases $A$ with root rate at least $R_1$ and uniform secondary reading $\varepsilon\to0$. Choose a sufficiently small $\gamma>0$, independent of the base length, with $(1-\gamma)\log R_1>\log R$. On a fixed sufficiently long base of length $d$, use a Gilbert outer code on $A^k$ with block Hamming distance at least $\gamma k$. Its asymptotic logarithmic rate per physical position is at least $(1-\gamma)\log R_1-h(\gamma)/d>\log R$, where $h$ is binary entropy in nats. Each unequal block supplies at least one genuinely distinguishing coordinate.

At a product observer, pick one base center of largest individual weight in each block, forming a reference sequence $w$. If all weights in a block vanish the whole product has zero load. Otherwise, at most one outer word is strictly within $\gamma k/2$ of $w$. The sum of all other readings is bounded above by $\sum_{j\ge\gamma k/2}\binom kj\varepsilon^j\le(2\varepsilon^{\gamma/2})^k$. This follows by first specifying the blocks where a word differs from $w$, since the sum of off-winner weights in one block is at most $\varepsilon$, and each winner weight is at most one. Choose the base sufficiently long that $2\varepsilon^{\gamma/2}<1$. Thus the total after removing the largest contributor is exponentially small at **every** observer, while the minimum number of physical separators is at least $(\gamma/d)\,dk$. The constants may shrink as $R$ approaches the endpoint.

The next question for the heptagon is which information survives this selection. For example, a strict gap might still follow from a loss in a joint observable evaluated at extensive groups of coordinates, or on exact maximizers whose surplus over a chosen rate is quantitatively controlled. Counts of projected visible partners remain large in some regimes, even on codes with uniformly tiny shared readings. [Visible-partner theorem and sharp finite check](VISIBLE_PARTNERS.md)

## An exact rational discriminator inside the open interval

At $a=9/16$ the fractional packing rate is $56/17\approx3.29411765$, strictly between the current unrestricted lower and upper bounds. If integer quiet packings attain this fractional rate asymptotically, then $\Theta(C_7)\ge56/17$. If their asymptotic rate is strictly smaller, the phase law gives $\Theta(C_7)=Q(9/16)<56/17$. Every finite feasibility condition has the integer form $\sum_{x\text{ observed at }y}9^{h(x,y)}16^{n-h(x,y)}\le16^n$. In the square the integer optimum is eight at this weight, as it is at the Lovász weight. An upper argument at one finite power alone cannot settle the asymptotic alternative. More generally equality $\Theta(C_7)=\vartheta(C_7)$ holds precisely when every weight $a_*<a<1$ has zero exponential integrality gap. [Exact finite verifier](check.py) · [Current unrestricted interval](../../../../../README.md)

The limit also depends on how fast the weight can approach one with block length. The radius-two graph controls the regime $a_n=e^{-c_n/n}$ with $c_n\le\log2+o(1)$. The fractional rate $7/3$ is achievable for every $c_n\to\infty$ with $c_n=o(n)$. Earlier work on zero-error list decoding studies a cap on the number of messages consistent with an observation, or moments of that number under the channel law. Here the inequality is a pointwise weighted sum with a distinguished unit contribution at the word itself. The proofs use these weights and give the exact value for this channel. [Weight approaching one](../cycle5_observers/BOUNDARY.md) · [Elias on bounded lists](https://doi.org/10.1109/18.21233) · [Telatar on list moments](https://doi.org/10.1109/18.641560)

At the rational gate every translated pair constraint still permits at least $1+(238/243)[(56/17)^n-1]$ relaxed mass in dimension $n$. This supplies an all-power control for a higher-order converse. [Positive pair arrays and exact rational proof](../cycle5_observers/PAIR_LP.md)
