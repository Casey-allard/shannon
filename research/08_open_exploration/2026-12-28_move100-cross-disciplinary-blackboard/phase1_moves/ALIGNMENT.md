# Most of the shifted clique sum can come from forbidden pairs

The [G133 inequality](../G133.md#the-extra-disclosure) discards pairs at the last step. Does its full alignment $\Gamma$ nevertheless detect scarcity of the required partners? B94 and [CAUSAL](CAUSAL.md) use random translations to spread a one-word law. Here two reflected copies have matching forecasts. We join their **induced** graphs while retaining the cross terms that the inequality discards.

## Statement

Use [AMBIENT](AMBIENT.md) notation, $q=.15$, $s=\beta+q\alpha$, $I=h(s)+s\log2-\alpha h(q)$ and
$$
 \Psi=\alpha[q\log2+(1-q)\log(1/u)]+I-R.
$$
Let separated block alphabets have limiting log rate $r=\log T-\Delta$, $0\le\Delta\le .019$. In lengths tending to infinity, use $i=\lfloor\alpha n\rfloor$, $j=\lfloor\beta n\rfloor$, $k=\lfloor qi\rfloor$. There exist separated sets of log size $rn+o(n)$ with **connected induced** type graph, every degree $\exp((R-\Delta)n+o(n))$, and
$$
 \Gamma_{\rm three}\ge\exp[-(\Delta+s\log(w/2))n-o(n)].
$$
Here $\Gamma_{\rm three}$ retains only terms of $\Gamma$ with at least $sn/8$ distance-three positions between endpoints. None is a type edge.

The 367-word alphabet in five sites gives $\Delta<.0182$. Thus a decay exponent at most $.034$ occurs unconditionally, whereas $\Psi>.106$. In particular the proposed uniform estimate $\Gamma\le e^{-\Psi n+o(n)}(\omega D)^{-2}$ fails even allowing this degree loss. If theta is attainable, the construction also works at $\Delta=0$. This conditional statement does not refute a theorem restricted to theta witnesses without resolving equality. It shows the discarded terms can be abundant even there. The numerical checks are in [directions.py](../checks/directions.py).

## Distributing the letters

Use suffix length $N=d^2$ with $d$ blocks of length $d$, and a constant guard length specified below. Take $d$ along available block lengths, using products when needed. Let $B$ be the alphabet size and $M=B^d=e^{rN+o(N)}$. In a tree independently translate the alphabet at every node as in CAUSAL. We need two simultaneous upper estimates, both uniform in all queries.

For block weights in $[0,1]$ with uniform means $m_l$ satisfying $B m_l\ge1$, the sum of product weights over the leaves is at most
$$
 e^{o(N)}\prod_l Bm_l
$$
simultaneously for a prescribed family of $e^{O(N)}$ tests on some tree. Indeed divide each weight by $Bm_l$. In the path moment expansion of CAUSAL each factor is now at most one with mean $1/B$. For the $p$th moment, when adding path number $v$ with longest shared prefix $h$, at most $vB^{d-h}$ choices contribute at most $B^{-(d-h-1)_+}$ each after conditioning on earlier paths. Sum out the last path first. This gives $[p(d+1)B]^p$, so take $p=N$ and sum over tests.

1. For $Q'=(P+Q)/2$ use the product row at each query divided per letter by $(B^{1/d}/T)$. Its mean per block is $1/B$ and the normalized entries are below one eventually since $(1+a)/2<e^{-.019}$. Thus each unnormalized row sum into the tree is at most $e^{-\Delta N+o(N)}$. This works for all translated or reflected copies. We may include the same tests for $Q$.
2. Use block counts $i_l,j_l,k_l$ within a constant of $\alpha d,\beta d,q\alpha d$ respectively, summing to $i-1,j-1,k$. The first two deficits reserve a one and a two for the guard. For a fixed center and fixed signed mask on each block of size $j_l+k_l$, count leaves whose displacement has precisely the block type and permits that mask. Each weight is an indicator. Put
$$
 C=\prod_l\binom{i_l}{k_l},\qquad
 L=\prod_l\binom d{j_l+k_l}2^{j_l+k_l}.
$$
If $F_l$ is the number of displacements of the block type, the uniform mean is $7^{-d}F_l\binom{i_l}{k_l}/[\binom d{j_l+k_l}2^{j_l+k_l}]$ by signed permutation symmetry. Thus $\log(Bm_l)/d\to R-\Delta-I>0$ uniformly by Stirling. The resulting count is at most $e^{(R-\Delta)N+o(N)}C/L$. Again translations and reflections preserve this assertion.

## A connected pair of parts

Take two parts from this tree, translating the second globally. Keep cross edges with the specified block counts of ones and twos and no threes. Some translation gives average degree at least $M\prod_l(F_l/7^d)=e^{(R-\Delta)N+o(N)}$. Prune below half that average and take any connected component with parts $A,B_0$ (suffixes). The first row estimate for $Q$ bounds every degree by the same exponential rate.

Both parts have size $e^{rN+o(N)}$. To see this, prefix by 0 and 2 and use the normalized indicator of the component of order $v$. Its $Q$ energy is at least $e^{-\Delta N-o(N)}$ from the retained edges. Its $Q'$ energy is at most $e^{-\Delta N+o(N)}$ by the uniform row estimate on each part. As in [G129](../G129.md#one-distance-type-and-a-minimum-degree), on frequencies with more than $\epsilon(N+1)$ active sites, $Q$ contributes at most $(2\gamma/(1+\gamma))^{\epsilon(N+1)}$ times the $Q'$ energy, with $\gamma<1$ the first Fourier ratio there. On the rest it contributes at most
$$
 v T^{-(N+1)}\sum_{h\le\epsilon(N+1)}\binom{N+1}h(2u)^h .
$$
Letting $\epsilon$ decrease proves the order claim. Summing the degrees separately over each side proves the same for both parts.

## Joining copies without losing the prescribed type

Use sixteen steps and seventeen copies of this connected bipartite graph. The first and last copies use respectively the original suffixes and their reflection $y\mapsto z-y$ for an arbitrary common translation $z$. Each intermediate copy may be translated independently. In every copy the two part guards differ by one one-step and one two-step.

Use two initial guard positions, eight flag positions and fifteen private positions, so $n=N+25$. For the first copy the initial positions are $(0,0)$ on $A$ and $(2,-1)$ on $B_0$. For the last they are $(3,1)$ and $(1,2)$. All other entries on these copies are zero. Along the seventeen $A$ guards walk from $(0,0)$ to $(3,1)$ by changing one letter by one per step (three positive first steps, one positive second step, then six cancelling pairs). Use flag entries 2 on the successive sets
$$
 \varnothing,1,12,2,23,3,34,4,45,5,56,6,67,7,78,8,\varnothing
$$
and zero elsewhere. For each intermediate $B_0$ guard copy its $A$ guard, increase the first letter by one and set its own private entry to 2. These guards are pairwise separated by private positions, different flags or direct inspection of the four endpoint guards. Consecutive $A$ guards have the required one and two.

Fix a representative of $A$ in the first and last copies. Their suffix difference is a sum of sixteen steps each of suffix type $(i-1,j-1)$. Indeed every residue is a sum of at most three signed twos. Assign these tasks to eight batches of capacity $i-1$ with no coordinate repeated within a batch. Cycle through the batches while issuing each coordinate's tasks consecutively. Each load is at most $\lceil 3N/8\rceil\le i-1$ eventually. In a batch use two equal signed ones on the tasked coordinates. Fill out the one-step and two-step counts by opposite pairs on other coordinates. Translate each intermediate copy to put its representative at the corresponding partial sum. Thus actual type edges connect the copies. Include all other type edges as well. Every vertex has degree at least the retained cross degree, and at most $e^{(R-\Delta)N+o(N)}$ by the uniform $Q$ row estimate into each of the constantly many parts. These bounds are independent of $z$.

## A contribution that never sees the edge set

For $x\in A$ let $c_x(m)$ count retained partners in $B_0$ permitting suffix mask $m$ of the prescribed block sizes. The full mark includes the first guard site with positive sign and omits the second. Its forecast probability at $x$ is at least
$$
 f_x(m)=c_x(m)/(D_+\binom ik)
$$
where $D_+=e^{(R-\Delta)N+o(N)}$ is a uniform upper degree bound. At the reflected copy of $x$ the opposite mark has the same lower bound. We have $\sum_m f_x(m)\ge e^{-o(N)}$ by $\sum_m c_x(m)=C\deg_{\rm retained}(x)$ and $C/\binom ik=e^{-o(N)}$. The second tree test gives $\max f_x(m)\le e^{o(N)}/L$. Hence
$$
 \sum_m\left(\sum_{x\in A}\sqrt{f_x(m)}\right)^2\ge |A|^2 e^{-o(N)}
$$
by summing the square roots first and applying Cauchy–Schwarz over the $L$ marks.

In $\Gamma$ the normalized clique count per marked site equals 1 at signed displacement 2 and $1/2$ at signed displacements 1 and 3, zero elsewhere. Unmarked sites contribute $P$. From the first $A$ to the last $A$ the guard contributes $u/2$. Averaging the translation $z$ uniformly gives independent uniform suffix differences for each endpoint pair. The mean product for each mask is
$$
 (2/7)^{j-1+k}(w/7)^{N-j+1-k}.
$$
Under this product weighting each marked suffix site has probability $1/4$ of a three, independently. Restricting to at least $sn/8$ threes retains a fraction tending to one. Multiply by the sum-of-squares bound and divide by the full order $e^{rN+o(N)}$. Some translation therefore achieves the claimed lower bound. The potentially translation-dependent intermediate copies cause no bias because the forecast lower bounds hold for every translation.

The construction uses the heptagon guard, the specific positive Fourier ratio and a separated alphabet above the mask information threshold. It asserts no new bound for W32.3, the pentagon controls or Haemers' graph. A useful replacement must control the contribution on the prescribed pairs themselves or suppress the other displacements at a price smaller than the desired gain.

## The actual type contributes exponentially less

We can impose one additional family of tests when selecting the tree. For every suffix query and every signed mark, at marked sites give weight one to the two allowed displacements (signed 1 and 2), zero elsewhere. At unmarked sites give weights $.42,.29,.29$ to zero and the two one-steps. Write $c=7/B^{1/d}\to we^\Delta$. Multiply each unmarked site's weights by $c$. Every entry is at most one eventually. Uniform means are $2/7$ and $c/7$, each at most $B^{-1/d}$. The same moment proof for normalized weights bounds the total by $e^{o(N)}$, simultaneously for all these tests. This also holds in translated and reflected parts.

Let $U$ be the maximum number of actual neighbors compatible with any one prescribed signed mark at any vertex. The guard changes all counts by bounded amounts. Applying the preceding tests to each part gives
$$
 n^{-1}\log U\le -(1-s)(\log w+\Delta)
 -(1-\alpha-\beta)\log .42-\alpha(1-q)\log .29+o(1).
$$
No blockwise balancing is assumed in this bound. Each actual forecast is at most $U/(D\binom ik)$. In the clique sum every nonzero term on an actual edge marks all two-steps and exactly $k$ one-steps, with uniquely determined signs. The normalized entry per choice is $2^{-k}u^{i-k}$. Thus
$$
 \Gamma_{\rm type}\le (D_+/D)U2^{-k}u^{i-k}.
$$
Consequently $\Gamma_{\rm type}/\Gamma_{\rm three}\le e^{-.033n+o(n)}$ for the 367-word construction and for all $\Delta\le .019$. In fact the lower bound on the exponent of this ratio's reciprocal is
$$
 (1-2s)\log w-s\Delta+(1-\alpha-\beta)\log .42+
 \alpha(1-q)\log(.29/u)+(q\alpha+s)\log2 .
$$
This compares the original, unmodified forecasts on the same connected induced graph. Merely capping exceptionally large forecasts is unnecessary for the example.
