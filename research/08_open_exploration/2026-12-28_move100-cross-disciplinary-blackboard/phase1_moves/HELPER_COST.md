# Supports with vanishing complementary cost

[Overlap rank](OVERLAP_RANK.md) shows that exact minimum overlap forces a classical solution. A varying-graph example rules out rounding on the strength of three exponents alone. Here we use **induced subsets of powers of the same graph**. We can characterize exactly the best tradeoff from translating such subsets. This does not require extracting a subset from an arbitrary oblique fit.

## A penalty on every external graph

Let $X$ be a fixed finite nonempty graph of order $N$, and $h$ a graph spectral point. Write $B(S)=\overline{X^n[S]}$ for a nonempty set of words $S\subseteq V(X)^n$, with strong powers throughout. For real $L\ge1$ put
$$
 D_L=\min\{g(X):g\text{ spectral},\quad g(W)\le h(W)^L\text{ for every nonempty graph }W\},
 \qquad
 C_L=\sup_{n,S}\left(\frac{|S|}{h(B(S))^L}\right)^{1/n}.
$$
The constraint is pointwise. We do not treat $h^L$ as a spectral point. The minimum exists by compactness and feasibility of $h$.

**Theorem.** $D_{L+1}\le C_L\le D_L$. If $h$ scales exactly under replacing each vertex by $t$ independent clones, in particular for fractional Haemers over any field, then
$$
 \boxed{D_L=C_L\quad(L\ge1).} \tag{1}
$$
For every spectral $h$, define $Z_h(X)$ as the supremum of limiting upper roots of $|S|$ along lengths tending to infinity with $\log h(B(S))=o(n)$. Then
$$
 \boxed{\Theta(X)\le Z_h(X)=\lim_{L\to\infty}D_L
 =\inf_{g\text{ spectral},\ g\le h^L\text{ for some finite }L\ge1}g(X).} \tag{2}
$$
In particular $Z_h(X)<T$ iff a single spectral point pricing $X$ below $T$ is polynomially bounded by $h$ on every graph. The infimum at infinite penalty need not be assumed attained.

### Proof

The separation argument in [Domination](DOMINATION.md) gives
$$
 D_L=\sup_{n,W}\left(\frac{\alpha(X^n W)}{h(W)^L}\right)^{1/n}. \tag{3}
$$
For clarity, any feasible point bounds the right side. For $0<r<D_L$, compactness gives finitely many constraints $W_j$ that together exclude $g(X)\le r$. The convex hull of vectors of log values on this list and $X$ misses the closed lower orthant with corner $(\log r,L\log h(W_j))$. Indeed by [Vrana interpolation](https://arxiv.org/abs/1903.01857) each finite mixture dominates a realized vector. Strict separation and rational approximation give nonnegative integer coefficients with a strict gap. The coefficient $a$ on $X$ is positive by testing $h$. With $W$ the product of the other graphs to those powers, [Zuiddam duality](https://arxiv.org/abs/1807.00169) gives $\Theta(X^aW)>r^a h(W)^L$. Taking a suitable power proves (3).

The diagonal on $S$ in $X^n B(S)$ gives $C_L\le D_L$. Conversely project an independent set of size $M$ in $X^nW$ to its support $S$ on the first factor. Each fiber has at most $h(W)$ words. Choosing one second label per support word gives a separation-preserving map $B(S)\to W$, so $|S|/h(B(S))^L\ge M/h(W)^{L+1}$. Apply (3).

Independent review supplied the exact clone argument. Repeat the independent set $k$ times. Among the projected multiplicities in $[1,h(W)^k]$ choose a dyadic class $[t,2t)$ carrying at least $M^k/(1+k\log_2 h(W))$ occurrences. On its support $S$ of length $nk$ the independent $t$-clone blowup of $B(S)$ maps into $W^k$ preserving separation by selecting $t$ witnesses per word. Thus $t h(B(S))\le h(W)^k$ and
$$
 \frac{|S|}{h(B(S))^L}
 \ge \frac{M^k t^{L-1}}{2(1+k\log_2 h(W))h(W)^{kL}}.
$$
Taking $nk$-th roots proves (1) since $t^{L-1}\ge1$. Fractional Haemers has clone scaling by grouping fitting blocks, as checked in Domination.

Independent sets have complementary cost one. Any eligible sequence in (2) has upper root at most $C_L$ for each fixed $L$. Conversely choose witnesses approaching $C_L$ as integers $L$ grow, with score at least one, using a singleton if necessary. Then $\log h(B(S))/n\le\log N/L$. Repeat a witness on disjoint blocks as often as needed to make lengths grow. The complement of the product support maps by identity into the strong product of the complements preserving separation, so repetition cannot decrease the score per letter. This proves (2) by the sandwich.

## What this says about arbitrary clique additions

Now take transitive $X$, $h$ fractional Haemers in a fixed field, and $J_n$ formed as in [Joint colors](JOINT_COLORS.md) with subexponential load and added set sizes at most $\exp(n\delta+o(n))$, $\delta\ge0$. Then
$$
 \boxed{\limsup_n h(\overline{J_n})^{1/n}
 \le \sup_{1\le L<\infty}(N/D_L)^{1/L} e^{\delta(1-1/L)}.} \tag{4}
$$

For a fixed length $b$ support $S$ let $s=b^{-1}\log |S|$, $z=b^{-1}\log h(B(S))$. Take a fit on $S$ of ratio $h'$ approaching $h(B(S))$, use zero projectors elsewhere and take the direct sum over automorphisms of $X^b$. The new common rank is the original block size times the number of copies times $|S|/N^b$, so $H=N^b h'/|S|$. Average pair rank per block satisfies $p\le |S|/N^b$, since within one copy both words must be in the support. Hence $Hp\le h'$. The [overlap transfer](OVERLAP_RANK.md) uses only transitivity for independent uniform block relabelings. Applying it and taking $h'$ down to its infimum yields the log upper bound
$$
 \max(\log N+z-s,\delta+z).
$$
The same bound may be minimized over the closed convex hull of all $(s,z)$. Indeed concatenating supports approximates convex mixtures of the sizes in logs with cost **at most** the mixed log cost, which suffices by monotonicity. The hull is compact. Writing the maximum as a mixture with weight $u\in[0,1]$ on the first term and using bilinear minimax, the resulting optimum is
$$
 \max_{0\le u\le1}\big[u\log N+(1-u)\delta-\sup_{s,z}(us-z)\big].
$$
The inner supremum is $u\log D_{1/u}$ for $u>0$ by (1), and zero at zero by the singleton. This proves (4) including its limiting endpoint. It is an exact evaluation of this upper estimate, with no equality claimed for the actual augmented ranks.

## Decision for the seven-cycle

Put $T=\vartheta(C_7)$, $R=7/T$ and $\delta=\log R$. The right side of (4) is
$$
 R\sup_{L\ge1}(T/D_L)^{1/L}.
$$
It exceeds $R$ exactly when $Z_h(C_7)<T$. Thus any successful augmented lower bound along an unbounded sequence must already imply a strict spectral price under some polynomial power of the same $h$. More quantitatively, a limsup at least $R+\eta$ forces
$$
 D_L\le T(1+\eta/R)^{-L},\qquad
 L\le\frac{\log(T/\Theta(C_7))}{\log(1+\eta/R)}
$$
for some finite $L\ge1$ by attainment away from $u=0$. This differs from requiring $D_1<T$. Conversely, finding supports at root $T$ with vanishing complementary cost would defeat **every** such augmentation in that field. It would not by itself produce ordinary codes.

For the pentagon ordinary and nonlinear keyed codes already force $Z_h\ge\sqrt5$. Fractional clique cover as $h$ gives $D_L=\Theta(X)$ at all penalties by pointwise maximality. On the Schläfli complement the rank-seven bound forces $D_L\le7<9$, so the formula does not impose theta equality. It makes no extra assumption on the W32.3 product.

## Several costs on the same support

For a fixed finite family $h_1,\ldots,h_m$ of spectral points require $\log h_i(B(S))=o(n)$ for every $i$ on **the same** supports. Its best root is
$$
 \inf\{g(X):g\text{ spectral},\quad g(W)\le(\prod_i h_i(W))^L\text{ on all }W\text{ for some finite }L\ge1\}.
$$
Indeed use $h=\prod_i h_i$ in the proof of (2). Only multiplicativity on strong products, separation monotonicity, domination of independence and feasibility of one spectral point (use $h_1$) enter that proof. Each factor is at least one, so zero log rate of the product is simultaneous zero log rate. The finite-penalty identity (1) also holds if each factor scales on independent clones, since gaining $t^m$ in the denominator estimate is at least as strong as gaining $t$. No assertion that the product is spectral is needed.

Equivalently this simultaneous rate equals $Z_{h_*}(X)$ for **any** Vrana interpolation $h_*$ of the family with all weights $a_i>0$. Indeed on every graph
$$
 \max_i h_i(W)^{a_i}\le h_*(W)\le\prod_i h_i(W)^{a_i}.
$$
The upper inequality maximizes each log refinement separately. For the lower one use a maximizing law for $h_i$ and nonnegativity of every other log refinement. Thus at infinite penalty the set of positive weights matters only through its support. At penalty one the exact geometric interpolation in [Domination](DOMINATION.md) for transitive inputs behaves differently.

For example any positive weight on fractional clique cover gives simultaneous rate exactly $\Theta(X)$. Combinatorially, fractional clique cover of $B(S)$ is fractional coloring of $X^n[S]$, which is at least $|S|/\alpha(X^n[S])$. This supplies an ordinary independent set of size $|S|e^{-o(n)}$. In contrast, demanding just theta and a field rank at zero log rate leaves a genuine question about simultaneous extraction.

## A simultaneous control and its precise failure on word powers

The [Move 98 controls](../../2026-12-27_move98-quotient-fibers/G03-REVIEW.md) separated low rank from a short biclique cover of nonedges. Test the stronger premise that **both** complementary theta and fractional Haemers in **all fields** being subexponential suffice for extraction on arbitrary graphs.

Choose $m=4pq$ with distinct odd primes $p<q$ and $p\to\infty$. On the $2^{m-1}$ even binary strings let $Y_m$ join words at distance $m/2$. By the Frankl–Rödl forbidden intersection bound on the full orthogonality graph, [as stated by Godsil and Newman, page 3](https://arxiv.org/pdf/math/0509151#page=3), $\alpha(Y_m)\le(2-\epsilon)^m$ for some fixed $\epsilon>0$ and all sufficiently large $m$ in this sequence.

Yet $\vartheta(\overline{Y_m})\le m$: use the Gram matrix of normalized sign vectors tensored with themselves. It has diagonal one, zeros on edges of $Y_m$, and dominates $J/m$ since each tensor has inner product $1/\sqrt m$ with the normalized vectorized identity.

Write $a=m/2=2pq$. In characteristic zero or characteristic not dividing $a$, use the fit $1-d(x,y)/a$ of $\overline{Y_m}$ where $d$ is Hamming distance. It has rank at most $m+1$ as a multilinear function of $x$ for each fixed $y$. In characteristic $\ell\mid a$, use instead
$$
 1-\binom{d(x,y)}{\ell}/\binom{a}{\ell}.
$$
Compute the integer binomials before reducing. The denominator is nonzero because $(1+z)^a=(1+z^\ell)^{a/\ell}$ in the field and $\ell^2\nmid a$. The numerator is the elementary symmetric function of degree $\ell$ in the mismatch bits, each affine in $x_i$ for fixed $y$. Thus even the **maximum over fields** of the scalar fitting ranks needed is at most $\sum_{j=0}^q\binom mj=e^{o(m)}$, since $q/m=1/(4p)$. These simultaneous small costs do not force a large independent set on unrestricted graphs.

To see the exact obstruction to using these graphs here, normalize adjacency to row sum one. Its eigenfunctions are parity characters, indexed by subsets modulo complementation on the even group. The eigenvalue on a subset of size $j$ is zero for odd $j$ and
$$
 (-1)^i\binom{m/2}{i}/\binom m{2i}\quad(j=2i)
$$
otherwise. Indeed average the character over steps of weight $m/2$, equivalently sample $j$ positions in a fixed balanced sign vector and take the product, using $(1-z^2)^{m/2}$. Consecutive absolute ratios are $(2i+1)/(m-2i-1)$, so the nonconstant absolute eigenvalues are at most $1/(m-1)$. For two sides of a nonedge biclique with density fractions $u,v$, centering indicators gives $uv\le\sqrt{uv}/(m-1)$. Since $\binom m{m/2}/2^{m-1}=o(1)$, covering all nonedges needs $\Omega(m^2)$ bicliques.

In contrast every induced subset of $X^n$ for fixed $X$ has a cover by at most $n\binom N2$ such bicliques, one per coordinate and separated letter pair. Thus these controls cannot occur as induced supports of length $O(m)$. Longer embeddings with $n=\Omega(m^2)$ have subexponential size in $n$. The remaining question is whether the short cover, together with the two small costs, permits extraction at the actual heptagon rate.
