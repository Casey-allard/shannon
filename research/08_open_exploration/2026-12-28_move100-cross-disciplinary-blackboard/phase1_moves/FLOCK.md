# Seven neighbors and global compliance

[Try the two rounds](../checks/flock.html) · [Exact certificate](../checks/seven_rows.py) · [Adaptive prediction](CAUSAL.md)

Casey's starling question distinguishes how many neighbors a node sees at once from how far information travels. [Stage 14](../../../02_discovery_stages/stage14/seminar/pos1_ub_sifter.md) divided a local charge among nearby words. Here each node is a pitch position. We test fixed equations and repeated exchanges separately. The [seven-site checksum](../../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/CHECKSUM_THETA.md) considered disjoint layers. The proof below allows arbitrary overlaps, cycles and reuse of the same helper at any number of sites.

## Fixed signed sums

Let $C$ be a separated code in $\mathbb Z_7^n$. Suppose that on all its words a fixed collection of sums with coefficients $\pm1$ has prescribed residues. Each row involves at most eight distinct positions, and their union has size $m$. For example, a node can be required to equal a constant plus or minus the values of up to seven other nodes. No assumption of linearity of $C$ is made.

With $T,b_1,b_2$ as in [OCTAVE](OCTAVE.md), put $\rho=1+2b_1^8+2b_2^8$. Then
$$
 \boxed{|C|\le T^n \rho^{-m/8}.}
$$
Full coverage gives root at most $3.19770468\ldots$ (approximately $3.197705$), and even half coverage gives root strictly below $3.25885$. This excludes these fixed checks as a route past the audited checkpoint. More generally the vector of sums on a uniform codeword has min-entropy at least $(m/8)\log\rho-\log(T^n/|C|)$ since the bound applies separately to every fiber. If the nodes choose from several joint systems, one must count the systems or the information selecting them.

## Why overlap still costs

Set $b=(1,b_1,b_2,0,0,b_2,b_1)$. This is a nonnegative positive definite function since its Fourier transform is proportional to the nonnegative kernel $K$. For any subspace $V$ of the span of the check rows, Fourier characters in $V$ are constant on $C$. Therefore
$$
 \frac{T^n}{|C|}=\sum_k|\widehat P(k)|^2\prod_i b(k_i)
 \ge \sum_{k\in V}\prod_i b(k_i)=F(V)
$$
by the exact wave identity for uniform $P$.

Add rows in any order, skipping those covering no new position. Suppose a row has $h\ge1$ fresh and $r$ previously covered positions. Reflect the old touched coordinates to make all their signs positive. Let $\beta(x)$ be the sum over the old span with this restriction $x\in\mathbb Z_7^r$ of the product of $b$ on **other** coordinates. It is nonnegative and positive definite. Indeed the old subgroup indicator has nonnegative Fourier transform, products preserve this property, and summing out coordinates restricts the transform to zero frequency there. In particular $\beta(x)\le\beta(0)$.

For $A(x)=\prod_i b(x_i)$ and $L_h(x)=\sum_{t=\pm1,\pm2} b(t)^h\prod_i b(x_i+t)$, the old sum is $\sum_x\beta(x)A(x)$ and the increment is $\sum_x\beta(x)L_h(x)$. The seven cosets are distinct because a new site is present. Shifts by three vanish. For $r=0$ the ratio of new to old is at least $\rho$. For $1\le r\le7$ we certify
$$
 \sum_x\beta(x)\big[L_{8-r}(x)-(1.0376^{8-r}-1)A(x)\big]\ge0.
$$
Since $h\le8-r$ and $0\le b\le1$, the ratio is at least $1.0376^{8-r}\ge\rho^{h/8}$. Multiplication proves the result. The collection of constraints need not be independent at the outset. The rows retained by this argument always are.

## Exact replay

The [checker](../checks/seven_rows.py) stores a nonnegative combination of permutation averages of $\cos(2\pi j\cdot x/7)$ for each $r$. A row $(a,b,c,d,w)$ gives the counts of $1,-1,2,-2$ in $j$, all remaining entries zero, and weight $w/10^{12}$. Each such average has nonnegative pairing with $\beta$. Linear programming on Wick found the coefficients. Replay requires only integer and rational arithmetic.

Subtract this combination from the bracket above. Symmetry reduces verification to 3,431 multisets over all seven overlap sizes. A recursion counts the dot products modulo seven for all placements of the character. The residual at nonzero $x$ is at least $-10^{-9}$. At zero it exceeds $(7^r-1)10^{-9}$. Thus even the aggregate error is covered. The bracket for $\cos(\pi/7)$ refines the monotone cubic interval of OCTAVE. Upper cosines are rounded toward positive infinity. The inequalities for $\rho$, full coverage and half coverage use integer powers and rational outward bounds. The proof and replay were independently reviewed.

This is specific to signed checks on the heptagon. For instance rows with coefficients $1,2,3$ encounter a zero multiplier at every nonzero multiple. The certificate does not cover arbitrary update functions or establish the same bounds for keyed pentagons, W32.3 or the Haemers graph.

## Repeated exchanges preserve the exact asymptotic objective

For any separated length-$n$ code group the sites into blocks of at most $8^r$. Retain a largest fiber of their sums. This leaves at least $|C|7^{-\lceil n/8^r\rceil}$ words, still separated. Translate one site per block to make the required sums zero. For full blocks give each site an address of $r$ base-eight digits. At step $j$ exchange running sums among the eight addresses differing only in digit $j$. Every node hears exactly seven peers. By induction the new state is the sum over all addresses free in the processed digits. Thus every node knows its block sum after $r$ rounds. With one erased pitch in a block, enter zero there and negate the reported sum to recover it. An incomplete block may use known zeros in spare addresses, or use lengths divisible by $8^r$ by taking products of codes first.

For $r\to\infty$ the loss in log rate vanishes, however slowly $r$ grows. This works at every attainable rate and needs no theta equality. It can also be applied to the CAUSAL trees. Their subcodes inherit (2), and a loss of $o(n)$ in log size preserves $g=o(n)$ under sharpness with uniform amplitudes. Consequently [bounded-round prediction](CAUSAL.md#seven-neighbors-with-overlapping-queries) can fail on the very families where a growing number of rounds recovers every single erasure.

A sum constraint alone does not guarantee zero error. The words $(0,0)$ and $(1,-1)$ have the same sum and are confusable. The example uses the [ten separated squares](../checks/clues.py) in each consecutive pair for separation and the sum for recovery. All 64 nodes can also verify membership on a complete input. Each row checks its four pairs in the first round. The second round combines the eight flags and sums down each column.

## When all three harmonic classes occur

The [diamond](DIAMOND.md) handles a case invisible to the preceding Fourier argument. Allow **all** nonzero coefficients modulo seven, but now each check touches at most three positions. If their union has size $m>0$, then
$$
 |C| < T^{n-m} 3.088^m .
$$
This uses genuine separation inside each fiber. A Fourier lower bound counting only frequencies constant on the fiber misses the row $(1,2,3)$ entirely.

Take a maximal disjoint selection of three-position checks, of size $t$. Each selected affine plane has 49 points. Its linear form maps eight binary corners to seven residues, so some difference $v\ne0$ with entries in $\{0,\pm1\}$ is in the kernel. Partition the plane into seven lines parallel to $v$. Along each line the confusability graph is exactly $C_7$, since some component is a unit step. For the diamond weights $(1,2,4)$ the colliding corners are precisely 000 and 111. For fixed choices of lines the code embeds as a separated code on $n-2t$ notes, one per line and one per untouched site. Thus
$$
 |C|\le 7^t T^{n-2t}.
$$
Independently, pin all selected triples in at most $49^t$ ways. By maximality all remaining equations now have width at most two. They still cover all $m-3t$ remaining constrained sites. Each connected component of binary equations is determined by one pitch since every coefficient is invertible. Isolated sites are pinned by unary equations. Hence there are at most $7^{(m-3t)/2}$ completions on the constrained sites. For each completion the rest is separated, so
$$
 |C|\le T^{n-m} 7^{(m+t)/2}.
$$
If $t\ge10m/63$ use the first estimate and $T^2>7$. Otherwise use the second. The two per-covered-site bounds are $(7^{10}T^{43})^{1/63}$ and $7^{73/126}$, both below 3.088 by [rational replay](../checks/seven_rows.py). The proof does not use disjointness of the original equations or linearity of the code. With four sites the same collision gives 49 lines, too many to force a loss by this argument alone.
