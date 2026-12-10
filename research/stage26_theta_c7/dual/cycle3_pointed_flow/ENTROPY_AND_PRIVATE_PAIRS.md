# Occupied-cell entropy and private distinguishing coordinates

Let $X$ be a uniform codeword of a physical code $C\subseteq\mathbb Z_7^n$, $B$ independent and uniform on $\{0,1\}^n$, and $Y=X+B$. Disjointness of the physical footprints makes $Y$ uniform on exactly $2^n|C|$ cells. All logarithms here are natural. For independent product torus noise $Z_t$ evolving by a convolution semigroup (or a discrete random walk), define

$$D_C(t)=n\log7-H(Y+Z_t).$$

This entropy deficit decreases with time by data processing relative to the uniform law and adds exactly on independent block products. Its initial value is $n\log(7/2)-\log|C|$. It survives the sublinear keyed-extension test at the scale of $n$. Conditional on the key $U$, the bulk occupied-cell and noise law is a translate of the original law. Averaging over $U$ increases its bulk entropy by between zero and $H(U)$. Appending $h$ header coordinates can add at most $h\log7$ more entropy. The change in total deficit lies between $-H(U)$ and $h\log7$, uniformly in time.

The natural one-step temperature need not retain even the Lovász-scale deficit. On the explicit ten-word square in the [twistor note](../cycle3_twistor/README.md), add independent lazy steps with probabilities $(1/4,1/2,1/4)$ at offsets $(-1,0,1)$ on each axis. The collision factor $49\sum_z\Pr(Y+Z_1=z)^2$ is exactly $210357/204800$. Jensen's inequality gives

$$D_C(1)/2\le\tfrac12\log(210357/204800)<0.01339,$$

whereas $\log((7/2)/\vartheta(C_7))>0.05350$. Products reproduce this separation in unbounded dimensions. A putative bound at a later temperature for every packing must also account for the loss during the initial diffusion.

## What combining the coordinate directions costs

Write $W=Y+Z$, where $Z$ has independent components. Let $g_i=H(Y+e_i Z_i)-H(Y)$. Since $I(Z_i;W\mid Z_{-i})=g_i$ and $I(Z;W)=H(W)-H(Y)$, their exact difference is

$$\sum_i g_i-[H(W)-H(Y)]=H(Z\mid W)-\sum_i H(Z_i\mid W,Z_{-i})\ge0.$$

The last inequality is the conditional chain rule and conditioning reduces entropy. This difference is the conditional dual total correlation. Under uniform coordinate refresh, $g_i=\log7-H(Y_i\mid Y_{-i})\ge\log(7/6)$, since every nonempty line of occupied cells consists of disjoint dominoes and contains at most six cells. On the archived 367-word five-dimensional code, simultaneous full refresh gains $0.35845299\ldots$ nats while the five single gains total $1.54640423\ldots$ nats. Their ratio is $0.23179773\ldots<1/4$, as verified by an integer comparison. Hence even a recovery fraction of one quarter fails for all products of that code. Recovering the Lovász-scale deficit from the worst-case line gain alone would require a fraction greater than one third. [Exact fiber counts and checks](check_entropy.py)

More generally fix a partition $\mathcal P$ of the coordinates into blocks $S$. In a given nonempty occupied section conditional on $Y_{-S}=y$, all compatible centers have complement in the elementary clique $y-\{0,1\}^{S^c}$. Their $S$-projections form an independent code, and the conditioned cells are uniform on its disjoint footprints. Write $\alpha_k=\alpha(C_7^{\boxtimes k})$. The sectional entropy is at most $|S|\log2+\log\alpha_{|S|}$. Consequently

$$\log|C|\le\sum_{S\in\mathcal P}\log\alpha_{|S|}+D_{\mathcal P}(Y),\quad D_{\mathcal P}(Y)=H(Y)-\sum_{S\in\mathcal P}H(Y_S\mid Y_{-S}).$$

For pairings of even $n$, any class admitting some pairing with $D_{\mathcal P}(Y)\le\epsilon n$ has root rate at most $\sqrt{10}e^\epsilon$. The inequality distinguishes a structural hypothesis from an unrestricted upper bound. If every distinct pair of codewords has more than $b$ physically distinguishing coordinates, all nonempty sections on at most $b$ coordinates consist of exactly one footprint. Then $D_{\mathcal P}(Y)=\log|C|$ for **every** partition into blocks of size at most $b$. The lab's sublinear-guard construction gives this obstruction on selected families approaching the actual capacity with $b=o(n)$. An all-code small-correlation lemma on such partitions is false.

## Exact optimizers after a puncture

For any $k$-subset $S$ of axes, let $G_S(C)$ have the codewords as vertices, with an edge between distinct words when their complements outside $S$ are confusable, including equality. An independent family in this graph punctures injectively to a physical $(n-k)$-code. Therefore $\alpha(G_S(C))\le\alpha_{n-k}$. For an exact optimizer $M=\alpha_n\ge\alpha_k\alpha_{n-k}$, the Caro–Wei bound gives

$$\mathbb E_{x\in C}\frac1{1+\deg_{G_S}(x)}\le\frac{\alpha_{n-k}}M\le\frac1{\alpha_k}.$$

The first inequality follows by taking independent local minima of a uniform random ordering. In particular the average degree is at least $\alpha_k-1$ by Jensen, and the proportion of isolated vertices is at most $1/\alpha_k$. For $k=1$ there are at least $M$ unordered private pairs for each axis, distinguished only on that axis. These pair sets are disjoint across axes. Thus **every exact optimizer has at least $nM$ such pairs**. The conclusion requires optimizer-level cardinality. Distinct near-rate sequences can eliminate all private pairs by adding sublinear redundancy.

## A feedback concatenation separates unweighted and thermally weighted contacts

Fix an alphabet cycle $C_q$ with $q=5$ or $7$ and a physical $d$-code $A$, $m=|A|$. For $v\in(0,1]$ let $J_v(C)$ be the sum over ordered private pairs $(x,y)$ divided by $|C|$, with weight $v^h$ where $h$ is the number of unequal coordinates **outside** the unique distinguishing coordinate. For $v=1/2$ this is exactly the probability that both complementary words fit in a uniformly chosen elementary suffix clique incident to $x$, summed over its private partners and axes. The Lovász one-step product kernel restricted to the complementary coordinates assigns a weight proportional to $v^h$ with $v=(2\cos(\pi/q))^{-1}$.

Use the $m^t$ message sequences from $A^t$. At block $j$, add a uniform translation of $\mathbb Z_q^d$ indexed by the preceding $j-1$ message symbols, independently at every node of this finite tree. At the first differing block the two histories use the same translation, so the resulting code is independent and still has exactly $m^t$ words in $dt$ coordinates. For a private pair its first differing block must itself be a private pair, and all later blocks must have coordinate differences in $\{0,\pm1\}$. After the first divergence, a fixed pair of message paths uses distinct independent node translations at each later level. For each such block the expected indicator of confusability times its weight equals $((1+2v)/q)^d$. Summing over the $m^2$ later ordered symbols and normalizing the total by $m^t$ yields the exact identity

$$\mathbb E J_v(C_t)=J_v(A)\sum_{j=0}^{t-1}\left[m\left(\frac{1+2v}{q}\right)^d\right]^j.$$

When the bracket is strictly below one, some sequence of these physical codes has $J_v(C_t)/(dt)\to0$ without any loss of word count or additional header coordinates. For $C_7$ the bracket is less than one at $v=1/2$ by Lovász, and at $v=(2\cos(\pi/7))^{-1}$ it is $m/\vartheta(C_7)^d<1$. Indeed $\cos(\pi/7)$ has a conjugate $\cos(3\pi/7)$, giving two distinct positive magnitudes for the conjugates of $\vartheta(C_7)$. No positive integer power of $\vartheta(C_7)$ can be an integer. Since the larger $v$ dominates the smaller, one may choose the same codes for both weights. Take base codes whose roots approach $\Theta(C_7)$, then choose a sufficiently large finite repetition count for each. This yields capacity-approaching families with vanishing mean weighted private-partner count per site. They need not be exact finite optimizers. The [independent finite replay](check_entropy.py) averages over all second-block linear shears of the slope-two examples in both $C_5$ and $C_7$, giving the predicted two-block mean loads $18/5$ and $22/7$.

For $C_5$ take the optimal two-dimensional five-word code $\{(i,2i)\}$. The resulting $5^t$ words are **exact maximizers** in dimension $2t$ by Lovász. Here $J_{1/2}(A)=2$ and the bracket is $4/5$, giving $\mathbb E J_{1/2}(C_t)<10$ in every dimension. Thus even exact optimizer status across all even lengths cannot, by itself, force a positive mean geometric clique-contact density per site. At the pentagon Lovász weight the bracket is one, and this estimate gives no such vanishing. The two weights address different observables. A converse could still exploit multicoordinate conflicts, unweighted partner distances, a per-dimension choice of special maximizers, or a mechanism specific to the heptagon's exact maximizers.

**Physical shared faces.** Give each unit cell its Euclidean volume in the real torus, so a physical packing uses closed cubes of side two with disjoint interiors. A codimension-one shared face occurs exactly when the sole distinguishing coordinate has difference $\pm2$, and has area $2^{n-1-h}$ with the same $h$ as above. Intersections of three packed cubes have zero area in a face interior except on lower-dimensional boundaries: disjoint interiors allow at most one cube on each side. If $J^{\rm face}_{1/2}$ restricts the ordered sum to these pairs, the exposed perimeter of the union divided by the sum of the individual cube perimeters is

$$1-\frac{J^{\rm face}_{1/2}(C)}{2n}.$$

Thus the same capacity-approaching heptagon packings above can have exposed perimeter fraction tending to **one**. Penalizing the presence or absence of a macroscopic amount of shared area alone cannot force them to have a smaller root rate. [Physical surface model](../cycle3_energy/COATING.md)
