# The counting bound localizes to the moved block

The [global count](SPLITTING.md#counting-at-a-prescribed-deficit) paid for $n$ axes even when only $r$ moved. B53 excluded extracting an inexpensive subcode that loses its mixed pairs. Instead retain all contacts and use the fact that once the *output* on $J$ is fixed, all possible input words lie in a clique on $J$. This is a different use of the [shell polynomial inequality](../../01_spectral_and_upper_atlas/c7_new_math/cycle3/algebra/cycle3_algebra.md) and [sparse interpolation](SPARSE.md). The bound holds on the original state, with no policy or assumption of exact optimality.

## Statement and proof

Let $U$ be any nonempty code of $\ell$ words in $n$ axes. Put $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$ and $b=-\log u$. For every fixed real $p\ge(\log2)/b$ and $r=|J|\to\infty$,
$$
\boxed{\frac{\log F_J(U)}{\ell}\le
p\log(T^n/\ell)+r\log(1+2u^p)+o(r).}
$$
The error is uniform in the other parameters, including the choice of $U,J,n$.

**The row bound.** Put $s=u^p\le1/2$. The options $x+a$ for $x\in U$ and binary masks on $J$ are distinct since their original boxes are disjoint. Fix an output $y$ on $J$. All origins in this fiber have projections in $y-\{0,1\}^J$, a clique. Their outside projections therefore form an independent set without repetitions. Each origin determines its mask uniquely in the fiber.

Write $K_t=(I+tA_{C_7})^{\otimes n}$. At an outside observer $z$ choose independent fair signs and the product clique of pairs $\{z_i,z_i\pm1\}$ on the outside axes. Each near word at Hamming distance $j$ belongs to this clique with probability $2^{-j}$. At most one member of the outside code belongs. Thus the sum of the outside $s$-weights is at most one. Summing over the inside outputs shows the $K_s$ row through **any** observer into all options is at most $(1+2s)^r$.

**From weight to degree.** For a nonempty set $S$ of options let $E_t$ be the ordered mean entry on $S\times S$. The endpoint constant mode, Hölder and the row bound give
$$
T^{-np}\le E_u^p\le E_1^{p-1}E_s\le E_1^{p-1}(1+2s)^r/|S|.
$$
Here $E_1$ counts closed confusability. If
$$
|S|>B=\ell(T^n/\ell)^p(1+2s)^r\exp((p-1)\sqrt r),
$$
the maximum closed degree in $S$ exceeds $|S|e^{\sqrt r}/\ell$.

**Recording.** Start with $\ell 2^r$ options and a target assignment. While above $B$, choose a maximum-degree pivot with fixed ties. Record a selected pivot and delete its closed neighborhood, otherwise discard just the pivot. The record as an unordered subset reconstructs the residual set. If the loop runs, $e^{\sqrt r}/\ell<1$ by the degree estimate. Every recording shrinks the set by at least that fraction. Since $B\ge\ell$, the record has size at most $1+r(\log2)\ell e^{-\sqrt r}\le(1+r\log2)\ell e^{-\sqrt r}$. The same upper bound holds for an empty record. Its log encoding cost is $O(\ell r^2 e^{-\sqrt r})$ by the binomial sum bound. For each record the remaining choices, including the record itself, are bounded by the product of the label list sizes and hence by $((B+\ell)/\ell)^\ell$. Taking logs proves the statement. The error per word can be taken as $(p-1)\sqrt r+\log2+O(r^2 e^{-\sqrt r})$.

**Finite refinement from the independent review.** For $r\ge2p$ replace $\exp((p-1)\sqrt r)$ in $B$ by $r^{p-1}$ and denote the new threshold by $B'$. A selected pivot at size $S>B'$ now removes at least
$$
g(S)=\frac{Sr}{\ell}(S/B')^{1/(p-1)}
$$
options. Except possibly the last such pivot, each deletion consumes at least one unit of the integral of $1/g$ over the corresponding size interval by monotonicity. The integral from $B'$ to infinity is $(p-1)\ell/r$. Again a pivot requires $\ell>r$, so there are at most $p\ell/r$ records. Applying the same binomial and list bounds replaces $o(r)$ by
$$
(p-1)\log r+\frac p r\log(e2^r r/p)+\log(1+p/r).
$$

## Where to look for a contradiction

Let $D$ have $m$ words, $d_0=\log(T^n/m)$ its **total** deficit, and $\pi$ the proportions of any partition. The blocks $J_j$ may be chosen separately, all of size $r$. Then
$$
\frac1m\sum_j\log F_{J_j}(U_j)\le
p\big(H(\pi)+d_0\big)+r\log(1+2u^p)+o(r).
$$
At $p=A-1=(2\log(1/\tau)+\log2)/b$, the last logarithm is $\log(1+\tau^2)$. Thus any violation of [M99.10](SPLITTING.md) with growing $r$ requires
$$
(A-1)d_0 > H(\pi)+[3\tau-\log(1+\tau^2)-o(1)]r .
$$
For a sequence with vanishing per-axis deficit, **every** fixed positive linear fraction is therefore already controlled on the original sequence. Even $d_0=o(r)$ suffices. In contrast the intermediate state of M99.10 may have fixed positive per-axis deficit.

More generally, if $H(\pi)+d_0=o(r)$, first let $r\to\infty$ and then $p\to\infty$. The normalized log count per word per moved axis vanishes. Conversely a positive lower bound $c$ on this normalized count on a linear block with $H(\pi)=o(n)$ forces a positive rate gap. For $r/n\ge\gamma>0$ its liminf deficit per axis is at least $\gamma(c-\log(1+2u^p))/p$ for each fixed admissible $p$. This gives a quantitative target independent of the intermediate state.

**Quantifiers.** The [grid construction](GRIDS.md) defeats any *preassigned* sublinear range at the true rate. The inequality above does not supply a common sublinear upper scale for all equality sequences. For the exact optimizers, one sufficient additional input would be a noncircular estimate of their deficit growth under equality and a mechanism forcing many simultaneous masks on a larger block. Passing a test at fixed deficit, or simply plugging an unknown deficit into this inequality, does not supply that input. The [larger-block cut](TAGS.md#what-this-excludes-and-what-survives) of the grids demonstrates why the order matters.

The same proof works on the pentagon with its own parameters and yields no contradiction for the diagonal square or keyed product. This is an estimate on actual physical options, with no spectral point or assumption on the Haemers graph.


## Replacing the ambient outside bound

For $p\ge2$ the entire estimate, including the finite refinement, holds with $T^n$ replaced by $T^r\vartheta(Y)$, where $Y$ is the graph induced by the outside projections of $U$. Use a theta Gram matrix $K$ of unit vectors on $Y$, vanishing on nonedges with $K\succeq\mathbf1\mathbf1^\top/\vartheta(Y)$. Tensor it with the physical endpoint on the $r$ inside axes. This gives the new constant-mode lower bound. Use absolute entries in Hölder. Within any one inside-output fiber the exterior vectors are orthonormal, so their $p$th powers of absolute inner products with a unit query sum to at most one by Bessel. This proves the required row bound and avoids B13's invalid use of Bessel below two.

For a maximum code of size $A_n$ write $Y_J$ for its full exterior support. Since $A_n\ge A_r A_{n-r}$,
$$
\log\frac{T^r\vartheta(Y_J)}{A_n}
\le \log(T^r/A_r)+\log(\vartheta(Y_J)/A_{n-r}).
$$
If Lovász equality holds, the first term is $o(r)$ for growing $r$. Thus positive normalized movement entropy on a growing block of exact optimizers requires an exponential excess of $\vartheta(Y_J)$ above $A_{n-r}$ on that block. The same applies to a partition with a common block and $H(\pi)=o(r)$ by monotonicity under restriction. With separately chosen blocks the corresponding weighted average of the log excesses must be positive on the scale of $r$. This distinction is invisible to a per-axis deficit computed on the full code alone.

## A direct ceiling for independently compatible lists

Suppose each word $x$ in a part $U$ gets a nonempty list $L_x$ of binary masks on $J$ such that **all** choices across distinct words are compatible. Write $\beta=\log(3/2)/\log 2$. Then
$$
2^r\sum_{x\in U}|L_x|^\beta\le7^r A_{n-r}.
$$
Indeed, a binary set $L$ satisfies $|L+\{0,1\}^r|\ge2^r|L|^\beta$. Split by the first bit into sets of sizes $a\ge b'$. The outside two slices of the sum use the two smaller sumsets, and the middle uses their union. Induction gives at least $2^{r-1}(2a^\beta+(b')^\beta)$. For $0\le t\le1$, $2+t^\beta\ge2(1+t)^\beta$ since the difference vanishes at both ends and its derivative changes sign once from positive to negative. This gives the induction including an empty slice. Translating by the original word does not change the count modulo seven.

At any inside observer covered by these translated sumsets, pick one witnessing mask per covering label. All selected inside outputs belong to a common clique. Therefore the outside projections of these labels give an independent code of size at most $A_{n-r}$. Sum over observers. Unlike the occupancy test in B54, this double count retains the labels and uses simultaneous compatibility.

On an exact optimizer, summing over parts and applying the arithmetic-geometric mean gives
$$
\frac1{A_n}\sum_x\log |L_x|
\le\frac{H(\pi)+\log((7/2)^r/A_r)}{\beta}.
$$
In particular a class with every binary assignment legal costs at least $\log(A_r/(7/3)^r)$ in negative log fraction. The cheap partition of the grids is unavailable for exact optimizers on growing blocks. General assignments need not form one product of lists, as [orbit 467](MASKS.md) illustrates. The [cover obstruction](COVERS.md) shows that describing the union by valid products can have positive cost even at the correct entropy.
