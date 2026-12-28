# Sharp small-cut bounds inside every query fiber still miss zero error

[The adaptive transcript inequality](TRANSCRIPT.md) would give an exponential count gain from a sufficiently cheap decision tree. [B100](SHUFFLED.md) allowed an adaptive observer to discover exactly separated blocks, which [strict records](RECORD.md) cannot contain. Could the record matching and independence constraints force a cheap tree? Here is a limit on what can be deduced from those constraints, even if granted anew inside **every** short query fiber. The key distinction is between protecting pairs that have a separator and guaranteeing that **every pair has one**.

## The control

Let $3.25\le R_n\le T=\vartheta(C_7)$ and $M=R_n^n$ be integral. There are sets $F\subset\mathbb Z_7^n$ of size exactly $M$ with the following properties. These are **not separated codes**. No attainability assumption is required.

1. For a uniform word of $F$, every deterministic adaptive query of $l\le .03n$ distinct sites has every transcript probability $(1+o(1))7^{-l}$. In particular $H_5=l\log 7+o(1)$, simultaneously for all decision trees.
2. In every such fiber $D$ of words and for every fresh $k$-set $J$, $1\le k\le .03n$, let $H_J$ join pairs with **at least one separation in $J$ and none outside**. Then
$$
 \alpha(H_J)=(1+o(1))(2/7)^k |D|,\qquad
 \omega(H_J)\le A_k=\alpha(C_7^{\boxtimes k}).
$$
For a singleton, between any two slices at cyclic distance two or three there is a matching of size $(1/7-o(1))|D|$. All edges are physical contacts in the heptagon metric. The exterior-confusability graph alone could include extra pairs with no separator anywhere. We use the narrower graph just defined. On actual codes they coincide.
3. All distinct words have Hamming distance above $.14n$. Every confusable pair differs in more than $.22n$ positions. Thus deleting any 14% of sites is injective. Every matched distance-two pair has a genuine one elsewhere, and in fact more than $.14n-1$ of them.
4. Given any input word of $F$, report independently at every site one of its two incident cycle edges uniformly. The probability that **any other word** is compatible with all reports is at most $e^{-.053n}$. This bound is per word. Even restricting the noise to any event of probability at least $e^{-.03n}$ keeps the error at most $e^{-.023n}$.
5. Yet every separated subfamily has size at most $M e^{-.137n}$. The small-error family is exponentially far in size from being repairable by expurgation at the same rate.

All asymptotic errors above are uniform. The bound in item 2 is sharp by averaging over products of adjacent pairs. It is strictly smaller than $|D|/R_n^k$ for all sufficiently large $n$. One can also meet the literal $\alpha(H_J)\le A_{n-l-k}$ simultaneously if one uses size $\lfloor(1-n^{-1/2})A_n\rfloor$ at lengths with $A_n^{1/n}$ tending to $T$. Indeed
$$
 A_{n-l-k}\ge (2/7)^{l+k} A_n
$$
by restricting an actual maximum code to an adjacent box and puncturing. The estimates below have relative errors $O(1/n)$ for the independence upper bound and $o(1/n)$ for fiber sizes, which is enough even at $l=0$. This second version does not match the exact cardinality of a record.

## Random restriction and the greedy container estimate

Retain each ambient word independently with probability $p=(1+n^{-3})M/7^n$. First work on this sample. All cylinder sizes fixing up to $.06n$ sites simultaneously have relative error at most $n^{-5}$ from their expectations by the binomial tail and a union bound over at most $8^n$ cylinders. A specific adaptive transcript fixes exactly one such cylinder, since its letters determine the sites.

Use this elementary argument on a graph with $V$ ambient vertices. While the remaining set has size above $bV$, choose a maximum-degree pivot with fixed ties. If in a target independent set record it and remove its closed neighborhood. Otherwise just remove the pivot. The unordered record determines all decisions, so the independent set lies in the union of that record and the remaining vertices. If we bound the record length by $L$, the log number of these containers is $O(nL)$ and each has size at most $bV+L$.

Whenever $nL=o(pbV/n^2)$ with exponential slack and $pbV$ grows exponentially, with high probability every container retains at most $(1+2/n)pbV$ vertices. Indeed $L=o(bV/n)$, so use the binomial upper tail at relative deviation at least $1/n$ and union bound. This holds simultaneously for exponentially many graphs. The containers are deterministic before sampling.

## Inside a small cut

Fix $l$ sites and values, then a disjoint set $J$ of size $k$. On all $V=7^{n-l}$ possibilities let $N=n-l-k\ge .94n$. Construct a random array with one row per $J$-label, $7^k$ rows. On each of the $N$ outside sites choose a common uniform adjacent pair, and let each row independently take a fair endpoint. Condition the binary rows to be at mutual distance at least $N/4$. This event has probability above $1/2$ eventually by the union bound, since
$$
 .94(\log2-h(.25))>.06\log7
$$
with $h$ binary entropy in nats. Every row still has uniform exterior by rotation. Before conditioning, given the first row of a specified pair, the second has probability $1/2$ of the same letter and $1/4$ of each neighbor per site independently. Thus any two specified row images after conditioning have probability at most $2\cdot7^{-N}2^{-1.25N}$.

In the array the exteriors are mutually confusable, so every independent subfamily has size at most $2^k$ by projecting to $J$. For $U$ of density above $b=(1+1/n)(2/7)^k$, the expected number of sampled rows in $U$ exceeds $(1+1/n)2^k$. The expected number of induced edges is at least the expected number of rows minus $2^k$, by deleting one endpoint per edge. This is at least $|U|7^{-N}/(n+1)$. Each possible edge in $U$ has only one possible pair of row labels. Comparing with the pointwise upper bound gives maximum degree at least
$$
 D_0=2^{1.25N}/(4n).
$$
Take $L=V/D_0$. Here $.94\cdot1.25\log2>\log(7/3.25)+.03\log(7/2)$, as required for the container estimate. This proves the upper bound in item 2 on the original sample. Any clique projects injectively to a separated $k$-code. For the matching assertion at a singleton of **either** separated distance, use the array argument with just the two labels, $V=2\cdot7^N$, independent row bound one and $b=(1+1/n)/2$. It bounds independence by $(1/7+o(1))|D|$ on those slices, yielding the matching by bipartite cover duality.

## A global test that distinguishes real codes

Here is the stronger property of genuine separated codes used to prove item 5. Every such code lies in one of a deterministic family of subsets of density at most $2e^{-.1371n}$ whose log cardinality is $o(3.25^n e^{-.1371n})$. The description consists of words in the code itself. This test uses **unseparated** pairs, exactly the ones omitted in the small-cut graphs.

On $V=7^n$ vertices take the ambient confusability graph, excluding loops. Use the normalized Lovász kernel $P=(I+uA)/(1+2u)$ with $u=1/(2\cos(\pi/7))$ and $A$ the cycle adjacency. It is symmetric stochastic and PSD by its Fourier eigenvalues. Take $X$ uniform and generate $Y$ through its product channel. For any set $U$ of density $\rho\ge b=e^{-.1371n}$ the constant eigenvector gives
$$
 \Pr(X,Y\in U)\ge\rho^2 .
$$
Given $X$, the Hamming distance has binomial parameter $v=2u/(1+2u)$. Discard distances at most $\delta n$ with $\delta=.268$. This costs at most $\rho e^{-nD_{\rm KL}(\delta\Vert v)}=o(\rho^2)$, since the binary divergence exceeds .1374. Every remaining directed pair has conditional probability at most $e^{-cn}$ with $c=\log(1+2u)-\delta\log u$. Thus the maximum degree in $U$ is at least $\rho e^{cn}/2$.

Every recorded pivot removes at least the fraction $e^{cn}/(2V)$ of the **current** set. Hence $L=O(nV e^{-cn})$ suffices before reaching $bV$. The strict inequality
$$
 c-\log(7/3.25)>.1372
$$
pays for the record and yields the claimed family. Applying the random restriction estimate gives item 5, absorbing the polynomial slack in the difference between .1371 and .137. No universal rate bound follows from these containers alone, since their individual sizes still exceed $T^n$.

## Removing close pairs without losing the fiber conclusions

Delete both endpoints of all distinct pairs at Hamming distance at most $.14n$, and all confusable pairs at distance at most $.22n$. The expected deleted fraction measured against $pV$ for $V=7^n$ is at most
$$
 p\left(e^{n(h(.14)+.14\log6)}+e^{n(h(.22)+.22\log2)}\right)
 \le e^{-(.03\log7+.007)n}
$$
eventually by the binomial volume bounds. With high probability the loss is $o(7^{-.03n}/n^5)$ by Markov, negligible even relative to the smallest queried fiber. The remaining size exceeds $M$. Retain a uniform subset of exactly $M$ words. The hypergeometric tail and a union bound preserve all query fiber sizes to relative error $o(1/n)$. Upper bounds on independent sets persist by containment and the lower bound follows by averaging adjacent boxes. For singleton matchings the two slices together retain $(2/7+o(1))|D|$ by the same concentration applied before the purge and after thinning, since at most $.03n+1$ coordinates are fixed.

For item 4, first fix any ambient $x$ and sum the independent contributions $2^{-d(x,y)}\mathbf1_{\{y\ {\rm retained}\}}$ over confusable $y$ at Hamming distance $d(x,y)>.22n$ in the initial sample. The expectation is at most $p2^n=o(e^{-.053n})$, since $\log(7/T)-\log2>.0535$. Each contribution is bounded by $2^{-.22n}$. Dividing by that bound and applying the exponential moment inequality for bounded independent variables gives failure probability at most $\exp(-e^{.098 n})$ for the claimed threshold, uniformly by union bound over $x$. After the purge every other compatible word for a retained $x$ is in this sum, and each is compatible on exactly the fraction $2^{-d(x,y)}$ of reports. This proves the assertion.

[Interval checks](../checks/fibers.py) verify the strict margins. The result obstructs the use of the stated cut constraints, injectivity and small list error as substitutes for global separation. It does not refute a low-entropy theorem on strict records.
