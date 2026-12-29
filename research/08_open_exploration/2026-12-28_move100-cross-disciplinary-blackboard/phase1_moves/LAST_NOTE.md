# A fixed exponent by charging the last active harmonic

[Three energies](THREE_ENERGIES.md) uses an exponent growing with length to suppress the multiplicity of low frequencies. B17 warns that even a small number of active frequencies can hide a large contribution. Here a frequency with its last active coordinate at position $k$ pays for that position, even when all earlier coordinates are zero. The translated tree can afford this charge because averaging over independent continuations kills the expected contribution from pairs which have already split. This differs from [CAUSAL](CAUSAL.md), which bounded sums against prescribed one-word tests.

## Two equivalent limits

Use $T,w,u,Q$ from [G129](../G129.md#one-distance-type-and-a-minimum-degree), the floored type, its weighted pair probability $J$, and closed confusability probability $E_C$ from [Three energies](THREE_ENERGIES.md). Draw independent words $X,Y$ from an arbitrary law $f$. Define
$$
 H(s)=TQ_{0s}=1+2u\cos(2\pi s/7),\qquad
 M_k=\mathbb E\prod_{i=1}^k H(Y_i-X_i),\qquad M_0=1.
$$
Let $B=T^n J$ (thus $0\le B\le M_n$). Define
$$
 d_k=\frac{w^{3k/2}-w^{3(k-1)/2}}{w^k-w^{k-1}},\qquad
 D=1+\sum_{k=1}^n d_k(M_k-M_{k-1}).
$$
Both of these expressions give the capacity:
$$
 \boxed{
 \Theta(C_7)=\lim_n\left[\max_f\frac{B^3}{D^2 E_C}\right]^{1/n}
 =\lim_n\left[\max_f\frac{(B-D/n^2)_+}{E_C}\right]^{1/n}.}
$$
In either formula $B$ may be replaced by $M_n$ throughout. Using $B$ restricts the reward to the qualifying pairs. The second version asks only for one inequality between quadratic forms. In particular $\Theta\le L$ iff for every $\epsilon>0$ and all sufficiently large $n$,
$$
 B\le D/n^2+(L+\epsilon)^n E_C
$$
on all probability laws. Both sides can be homogenized to arbitrary nonnegative vectors by replacing each constant 1 in $D,M_0$ by the squared total mass. The cost $D$ is positive semidefinite but need not be entrywise positive. There is no tensorization claim about this inequality.

## Finite upper checks

Expand $H$ in characters. Writing $\widehat f$ for the unnormalized transform, $M_k-M_{k-1}$ is the sum of
$$
 u^{|\operatorname{supp}\xi|}|\widehat f(\xi)|^2
$$
over $\xi\in\{0,\pm1\}^n$ whose last nonzero coordinate is $k$. Hence $1\le M_{k-1}\le M_k\le w^k$. A secant slope of $x^{3/2}$ increases in both endpoints. Since $M_{k-1}\le w^{k-1}$ and $M_k\le w^k$, we have
$$
 M_k^{3/2}-M_{k-1}^{3/2}\le d_k(M_k-M_{k-1}).
$$
Summing gives $M_n^{3/2}\le D$. Thus the first maximum is at most $A_n$ by $1/E_C\le A_n$, and the second is at most $4n^4 A_n/27$ by maximizing $x-x^{3/2}/n^2$ over $x\ge0$. The upper proofs alone yield no improvement over collision counting.

## A bounded cost over an unbounded melody

Take a separated alphabet of length $d$, size $b$ with $b>w^{3d/2}$. Such rates are available since $w^{3/2}<\sqrt{10}$ and the two-letter code has ten words. Use $h=n-1-md$ fixed letters followed by $m=\lfloor(n-1)/d\rfloor$ independently translated tree blocks as in [Three energies](THREE_ENERGIES.md#lower-comparison-with-explicit-losses). For now omit the guard and write $D'$ for the suffix cost. The distribution on leaves is uniform.

At suffix position $k=h+ld+j$, $1\le j\le d$, the paired leaves have shared their first $l$ choices with probability $b^{-l}$. On that event the contribution to the difference of products is at most $w^{k-1}(w-1)$. Otherwise the translations of the current block are independent on the two branches. Their difference is uniform with independent coordinates, so the final factor $H-1$ has mean zero even with earlier coordinates exposed. At the initial $h$ slots the increments telescope to cost $w^{3h/2}$. Consequently
$$
 \mathbb E_{\rm tree} D'
 \le w^{3h/2}\left(1+(w^{3d/2}-1)\sum_{l=0}^{m-1}(w^{3d/2}/b)^l\right)=O_d(1).
$$
Select a tree at or below the mean. Prefix two copies by 0 and 2 and globally translate the second suffix. Each single copy including the guard has cost $w^{3/2}D'$ by the geometric coefficients. The union has cost no larger by convexity of the squared Fourier coefficients. This bound is simultaneous for every translation.

As in AMBIENT, some translation gives $B\ge (Tt/2)\pi_n$ where $\pi_n$ is the multinomial probability of $i$ ones and $j-1$ twos in $n-1$ iid draws from $Q_{0,\cdot}/w$ and $t=Q_{0,2}$. For the floors $\pi_n$ is of order $1/n$. Also $1/E_C=2b^m$ by separation. Thus for fixed $d$ the first objective reaches at least $c_d b^m/n^3$ and the second at least $c'_d b^m/n$ eventually, for positive constants depending only on the alphabet. Taking roots and then taking the supremum over available $d$ proves both limits.

This proof needs a strict inequality on the branching rate. The ten-word heptagon control and the 367-word control clear it. In the pentagon analogue with constant $H=1$, the harmonic increments vanish and the full-reward objective reduces to ordinary collision counting, also on keyed alphabets. No strict gap follows on W32.3 or Haemers' graph.

## Which time direction matters?

If even one deterministic final letter is appended to a distribution, the last increment is $(w-1)M_{n-1}\ge w-1$. Thus $D$ costs at least a constant times $w^{n/2}$. With the same deterministic letter at the start the multiplier on $D$ is only $w^{3/2}$. A coordinate permutation preserves separation and the exact pair counts. The two costs can be exponentially different. No proof may assume that bounded cost holds for all orders of a given code.

## A local imitation with consistent projections

The signed inequality requires global nonnegative masses. The following obstruction checks what happens if we test only small projections. It goes beyond using entrywise positivity and positive Fourier coefficients separately. A **single random signed law** will have nonnegative, mutually consistent projections almost surely, and its averaged pair matrix will be entrywise nonnegative, including on full words.

Fix any sequence $k=k(n)=o(n)$. Allow the measurements above to be computed linearly on a pair matrix $A=\mathbb E[f f^\top]$ where each signed $f$ has total mass one and **all projections onto at most $k$ sites are genuine probability laws**. Require also $A\ge0$ entrywise. This includes compatibility of the projected second moments across all subsets through one common ensemble. In this relaxation both maxima still have a well-defined exponential base, exactly $T$.

For the upper bound, $M_k$ increments are nonnegative by the character expansion for signed laws. The upper bound $M_k\le w^k$ follows from entrywise positivity of $A$ and its unit mass. Also $E_C\ge E_P\ge T^{-n}$ by entrywise comparison and the constant Fourier mode on each signed law. Thus the same finite upper checks apply with $T^n$ in place of $A_n$.

### A short separated prefix

Choose a multiple $m$ of two with $k+\log n=o(m)$ and $m=o(n)$. Take a length-$m$ translated tree over the ten-word alphabet of length two with bounded cost, as proved above without a guard. Its $M=10^{m/2}$ words form a separated set. Delete every nonempty cylinder containing fewer than $M^{1/4}$ remaining words, iterating to exhaustion. Here a cylinder fixes any at most $k$ prefix sites. There are $\sum_{j\le k}\binom mj 7^j=e^{o(m)}$ such cylinders and each can be emptied only once. The removed fraction is at most $M^{-3/4}e^{o(m)}$. The uniform law on the survivors still has bounded cost. Indeed $\sqrt D$ is a Euclidean norm of the weighted Fourier data, at most $w^{3m/4}$ times the mass for a positive measure by the point-mass calculation. Thus the deleted contribution in norm is $o(1)$, and renormalization costs $1+o(1)$. Write $L$ for the surviving order and index these words by $j=0,\ldots,L-1$.

### Filling the hidden suffix

On the remaining $b=n-1-m$ letters use the probability
$$
 b_0(s)=\frac{1+2u\cos(6\pi s/7)}7.
$$
It vanishes at $\pm1$, has $b_0(0)=1/T$ and $\mathbb E_{b_0} H=1$. Its Fourier multipliers are 1 at zero, $u$ at $\pm3$ and zero elsewhere. We construct a signed law with uniform prefix index and, conditional on $j$, random signed suffix mass $F_j(y)$ having
$$
 \mathbb E F_j(y)=7^{-b},\qquad
 \mathbb E F_j(y)F_l(y')=
 \begin{cases}
 7^{-b} b_0^{\otimes b}(y'-y)&j=l,\\
 7^{-2b}&j\ne l .
 \end{cases}
$$

Fix signs $\epsilon_j$ for which every prefix cylinder with index set $I$ and every integer $t$ modulo $L$ satisfy
$$
 \left|\sum_{j\in I}\epsilon_j e^{2\pi i jt/L}\right|\le 5\sqrt{m |I|}.
$$
Such signs exist for large $m$. Independent signs violate one estimate with probability at most $4e^{-25m/4}$ by the real and imaginary Hoeffding bounds, and $L e^{o(m)}$ tests suffice. Take $t$ uniform modulo $L$, $V_j=\epsilon_j e^{2\pi i jt/L}$. Then $\mathbb E V_j\overline{V_l}=\mathbf1_{j=l}$. For one representative $\xi$ from each nonzero opposite pair of frequencies in $\{0,\pm3\}^b$, independently draw a uniform fourth root $Z_\xi$ independent of $t$. Set
$$
 F_j(y)=7^{-b}\left[1+2\Re\sum_{\xi}
 u^{|\operatorname{supp}\xi|/2}V_jZ_\xi e^{2\pi i\xi\cdot y/7}\right].
$$
The constant coefficient gives mass one. Orthogonality of the random phases, including $\mathbb E Z_\xi^2=0$, gives precisely the two moments above. For any prefix cylinder with nonempty $I$, project its conditional suffix law onto at most $k$ letters. Only frequencies supported there remain. Relative to the uniform density its absolute deviation is at most
$$
 5\sqrt{m/|I|}\,(1+2\sqrt u)^k=o(1),
$$
since $|I|\ge M^{1/4}$ and $k=o(m)$. This holds for every realization, simultaneously on every requested projection. Empty cylinders carry zero mass. In particular one can choose which sites to inspect sequentially from earlier answers.

### Evaluation and the missing global condition

For the averaged pair matrix of this prefix and suffix, closed confusability requires equal prefixes, then exact equality in the suffix. Its probability is $L^{-1}T^{-b}$. All harmonic increments after the prefix vanish, since the suffix difference conditional on the indices has either independent uniform letters or law $b_0^{\otimes b}$. Both give mean one per $H$ factor. Hence the cost remains bounded.

Finally take two independent realizations with guards 0 and 2 and mass half each. Translate the whole second branch after the guard by an independent uniform word. All projection properties survive. The averaged pair matrix is entrywise nonnegative by the moment formulas and the nonnegative first moments. Guarded cross pairs are separated with uniform suffix difference. Thus $E_C=1/(2LT^b)=T^{-n}e^{o(n)}$, $D=O(1)$ by convexity, and $B\ge(Tt/2)\pi_n$ just as above. Both ratios reach base $T$.

This construction has no global representation as a mixture of squares of nonnegative laws for large $n$. Condition both endpoints on the first guard and a common fixed prefix index, then project to one suffix letter. In a nonnegative representation the conditional pair matrix would still be a mixture of squares of probability laws, by reweighting with squared cell mass. Its zero adjacent entries force every such law to live on at most three letters, giving diagonal probability at least $1/3$. The actual diagonal probability is $1/T<1/3$. Thus the obstruction is visible after exposing the prefix, which here is longer than the allowed query budget. This is a failure of the specified relaxation, not evidence for a strict gap.

### Two strengthenings

The hidden suffix may be queried by arbitrary linear maps over $\mathbb F_7$ of rank through $k$. Indeed restrict to independent output rows. The output Fourier coefficients pull back via the transpose, so at most $7^k$ terms of magnitude at most $5\sqrt{m/|I|}$ remain apart from the constant. This is still $o(1)$ in total. Adaptive choices are allowed since each transcript fixes a system of linear equations. The guard and short prefix still use coordinate queries. This is not a claim about unrestricted linear probes mixing the two regions.

The imitation can also pass the earlier [three-energy tests](THREE_ENERGIES.md#formula) simultaneously. Choose $m$ divisible by five and the 367-word alphabet in place of the ten-word one, $M=367^{m/5}$. Require also bounded normalized energy $T^m E_S$ on the prefix. Before pruning this has bounded expectation by the same split argument: replace $H$ by $TS$, use unit mean and diagonal $c=T(15+a)/16<367^{1/5}$, and sum the geometric bound with ratio $c^5/367$. Minimize the sum of the two costs to bound both. Deleting cells and renormalizing preserves this estimate by entrywise nonnegativity of $S$. The hidden suffix adds a factor one since $S$ kills modes $\pm3$. The guard adds at most $c$ by positive semidefiniteness and convexity. Hence $T^n E_S=O(1)$ while $T^n J\gtrsim 1/n$ and $T^n E_C=e^{o(n)}$ on the same averaged pair matrix. Consequently $J^{p+1}/(E_S^p E_C)\ge e^{-o(n)}$ for $p\log(n+1)=o(n)$. The inequality $J\le E_Q\le E_S\le E_C$ still holds on this matrix. The analogous last comparison uses $S\preceq P$ and entrywise $P\le C$.

The failure of global positivity can also be read directly in the differences. Write $E$ for equality on the guard and all short prefix letters, and $C_1$ for confusability on one fixed hidden letter. A mixture of genuine independent draws must satisfy $\Pr(E\cap C_1)\ge\Pr(E)/3$ by conditioning on each common value and applying the one-letter collision bound. The constructed matrix has $\Pr(E\cap C_1)=\Pr(E)/T$. Thus averaging it over simultaneous global translations cannot repair the defect.
