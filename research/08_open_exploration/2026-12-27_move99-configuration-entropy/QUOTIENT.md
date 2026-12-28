# A near-rate control for the support graph question

Let $Q$ be the [49-letter quotient](../2026-12-27_move98-quotient-fibers/FIBERS.md), $F$ its [edge kernel](../2026-12-27_move98-quotient-fibers/FACE.md), $t=\vartheta(Q)=T^3/7$, and $\nu$ its unique confusable shift applied coordinatewise. These are actual sets of quotient words. They are **not** assumed to lift to codes.

## No large selectable support for diffuse sampling

Let $\mu$ be any probability law on $Q^n$ of maximum atom at most $40^{-n}$, and $R$ a sample with joint inclusion probabilities bounded by $\prod_{x\in A}M\mu(x)$ for every set $A$, where $M=t^{n+o(n)}$. This holds for the distinct observations of $M$ independent draws by assigning different indices to the required words.

For any fixed $0\le\rho\le1/20$, simultaneously for all full-row-rank maps $L:\mathbb F_7^n\to\mathbb F_7^r$ with $r\le\rho n$ and every choice of phase $b(x)\in\mathbb F_7^r$ per selected word, consider $S\subseteq R$ satisfying
$$
b(y)-b(x)\ne L\nu(y-x)
\quad\text{on every distinct confusable pair in }S.
$$
These are precisely the supports with one whole affine kernel coset retained at each word. With probability tending to one the largest such $S$ has root at most $t7^\rho u^{13/20}+o(1)$. This gives less than $3.922$ for $\rho=1/20$ and less than $3.558$ in the limit for sublinear rank.

**Proof.** Work on vertices $(x,b)$ using $\mu$ on its support and an independent uniform phase. Use the kernel $F^{\otimes n}(x,y)$ when $b'-b=L\nu(y-x)$ and zero otherwise. It dominates $J/(7^r t^n)$ in PSD order. Compress the physical kernel $K_u$ on $3n$ letters to normalized indicators of the phase fibers of size $7^{n-r}$. Between two such fibers the entries on confusable pairs form the unique shifted matching exactly under the given phase condition, and the compressed constant matrix is $7^{n-r}J$. This is the [shift compression](../2026-12-27_move98-quotient-fibers/BALANCE.md#what-actual-support-matrices-give) without assuming the input support is admissible.

Set $\delta=13/20$. At any vertex the weighted short row through $\delta n$ physical changes is at most
$$
7^{-r}40^{-n}\sum_{j\le\delta n}\binom{3n}j(2u)^j
\le 7^{-r}40^{-n}\exp\{n[3h(\delta/3)+\delta\log(2u)]\}.
$$
Each ternary shift determines just one target letter sequence and phase. The sum estimate follows by multiplying by $z^j$ at $z=\delta/((3-\delta)2u)<1$ and dividing by $z^{\delta n}$. The [arithmetic check](checks/constants.py) verifies $t\exp(3h(\delta/3))2^\delta<40$. Thus the short row is $o(u^{\delta n}/(7^r t^n))$.

For every remaining set of mass $x>u^{\delta n}$ the long part has a row of weighted mass at least $x/(2\cdot7^r t^n)$ by testing the PSD inequality on the restricted mass vector. Its entries are at most $u^{\delta n}$. Apply the [recording lemma](COUNTING.md#a-weighted-encoding-lemma) to independent sets with zero budget. At most $O(n7^r t^n u^{\delta n})$ vertices are recorded. The remaining phase set projects to $\mu$-mass at most $7^r u^{\delta n}$. The sample inclusion hypothesis bounds the probability of $j$ or more hits by $(eM7^ru^{\delta n}/j)^j$ using the elementary symmetric sum. The union bound in [the sampling proof](SAMPLING.md#uniform-control-over-all-selected-subsets) works unchanged, even with the additional $e^{O(n^2)}$ possible linear maps and dimensions. The phase choices are already included in the recording argument.

## Small weighted rows and bounded cliques do not suffice

Let $B$ be the 32 quotient frequencies with a lifted component equal to $\pm3$. Put
$$
p(x)=\frac1{49}\left(1-\frac1{32}\sum_{k\in B}\exp(2\pi i k\cdot x/7)\right).
$$
Conjugate pairing gives real values and character orthogonality gives total one. The [exact check](checks/constants.py) certifies that $p(0)=0$, all other masses lie in $(0,1/40)$ and every clique has mass less than $0.17$. Since the frequencies in $B$ are null for $F$, we have $Fp=\mathbf1/t$.

Draw $M=\lfloor t^n/n^2\rfloor$ independent words from $p^{\otimes n}$. With probability tending to one the following hold together.

* No pair is within Hamming distance $n/100$. The union bound is at most $M^2 40^{-n}\sum_{j\le n/100}\binom nj48^j=o(1)$. In particular there are $M$ distinct words.
* The induced graph $G$ has clique size at most 63. Every clique lies in a product of maximal cliques. There are 1379 maximal one-letter cliques. The probability of 64 draws hitting a common product is at most $1379^n M^{64}(0.17)^{64n}=o(1)$.
* Every off-diagonal row of $F^{\otimes n}$ on the sample has sum at most $1/n$. Conditional on a source word, discard entries at distance at most $n/100$. Each remaining independent summand lies in $[0,L]$, $L=u^{n/100}$, and the total mean is at most $Mt^{-n}\le n^{-2}$. The exponential moment at $1/L$ is at most $\exp((e-1)/(Ln^2))$ by convexity. The resulting tail $\exp((-1/n+(e-1)/n^2)/L)$ beats the union over all sources. Restore the discarded entries using the first event.
* Nevertheless $\vartheta(\overline G)\ge M(140/729)^n$ grows exponentially by the [deletion inequality](../2026-12-27_move98-quotient-fibers/SUPPORT.md), since zero is omitted on every axis. And even after seeing the sample and choosing linear checks and affine phases, the preceding theorem bounds the size of a selectable support.

The nonedge biclique cover has size at most $539n$ by the quotient coordinates. This separates the small clique, small weighted row and short nonedge cover conditions from control of complement theta. It does **not** settle the general alternating rank problem. Alternate encodings of the induced graph may realize edge labels unrelated to these shifts. For the native encoding, near-perfect weighted orthogonality leaves a large gap to exact exclusion of zero-shift conflicts.
