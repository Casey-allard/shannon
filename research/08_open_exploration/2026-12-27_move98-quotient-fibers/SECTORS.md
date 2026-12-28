# Exact projection under shared checks

Write $V_n=(\mathbb F_7^3)^n$, with the strong-power seven-cycle graph, and $h=(1,2,3)$. The group $\mathbb F_7^n$ acts by adding $a_i h$ on triple $i$. The [quotient letter](FIBERS.md) is $q_i=\pi(x_i)$. Let $K\le\mathbb F_7^n$. A $K$-fixed primal is a [theta primal](FACE.md) whose columns and rows are separately invariant under $K$, equivalently whose range lies in the fixed subspace. Conjugation invariance alone would be weaker. The rank-one primal of a code consisting of whole $K$-orbits is $K$-fixed.

Write $T=\vartheta(C_7)$. Every $K$-fixed program attains $T^{3n}$. Indeed an optimum for $Q^n$ lifts by the isometry that sends a quotient basis vector to the normalized indicator of its fiber. The diagonal trace is preserved, the objective is multiplied by $7^n$, and edges project to edges because the kernel contains no nonzero ternary word.

## Projection theorem

For a set of positions $I$, call these positions the head and the others the tail. Write $m=n-|I|$, $K_0=K\cap\mathbb F_7^I$ (extend by zero outside $I$), and $R=\operatorname{proj}_I K$. Let $\mathcal D(K)$ be the physical diagonals of optimal $K$-fixed primals. Then
$$
\operatorname{marg}_I \mathcal D(K)
=\{p\in\mathcal D(K_0):p\text{ is invariant under } R\}.
$$
After pushing to the **quotient letters** on the head the extra invariance disappears, since averaging under all head translations preserves those letters.

More strongly, for any real head vector $v$ invariant under $R$, maximizing the objective associated with $v\otimes\mathbf1$ gives exactly $T^{3m}$ times the optimum for $v$ on the $K_0$-fixed head. This holds even at a prescribed feasible $R$-invariant head diagonal. The objective associated with $v$ means $v^TXv$.

**Compression.** Let $A=T^{3m}(I+uA_{C_7})^{\otimes3m}$, where $u$ is as in [the quotient proof](FACE.md). Then $A\succeq J$ has diagonal $T^{3m}$ and vanishes on distinct nonconfusable tail pairs. Form
$$
Y_{ij}=T^{-3m}\sum_{a,b} X_{ia,jb}A_{ab}.
$$
It is PSD by a Gram factorization. Terms off the tail diagonal vanish in $Y_{ii}$ by the edge equations, so the head diagonal is the marginal. On a head edge every term vanishes. Row and column invariance under $K_0$ follow directly, and the marginal is $R$-invariant by changing tail indices. Positivity of $vv^T\otimes(A-J)$ proves the required upper bound.

**Extension.** Average a feasible head primal $Y$ under conjugation by $R$. This keeps the objective and any prescribed invariant diagonal. Decompose the result into PSD blocks $Y_t$ on character sectors $t$ of $R$. Only characters trivial on $K_0$ occur. For each such $t$, choose a tail character $b(t)$ satisfying
$$
t(a_I)+b(t)(a_{I^c})=0\quad\text{in }\mathbb F_7\quad(a\in K).
$$
The prescription on the tail projection of $K$ is well defined since $t$ kills $K_0$. Extend linearly, choosing $b(-t)=-b(t)$.

For $t=0$ use as tail matrix $L_0$ a fully fixed optimal lift from $Q^m$. For $t\ne0$ use $L_t$ equal to the orthogonal projector on the tail translation sector $b(t)$ divided by its trace, even if $b(t)=0$. Its entries vanish between different tail orbits. Within one orbit no distinct words are confusable. All $L_t$ have trace one and uniform diagonal (choose the translation-invariant quotient optimum). Then
$$
X=\sum_t Y_t\otimes L_t
$$
is PSD, separately $K$-fixed, and real by conjugate pairing. On a distinct confusable tail pair every term vanishes. On equal tails the common diagonal makes the sum proportional to the averaged $Y$, hence zero on head edges. The prescribed head diagonal survives. Only $t=0$ contributes to the weighted objective since $v$ is invariant, so the factor $T^{3m}$ is exact. Empty tails use the scalar one.

## Consequences for one parity and beyond

Let $K=\ker L$ for any linear check matrix, and call letter $i$ active when $Le_i\ne0$. The affine dimension of the quotient-letter distributions of optimal $K$-fixed primals is exactly
$$
49^n-17^n-32\#\{i:Le_i=0\}.
$$

* All nonconstant projected frequencies require at least one letter in $B$ by the physical slack kernel at lifted frequencies $(-2r-3s,r,s)$. Every allowed frequency on two or more positions is realized by a fully fixed lift from [the quotient face](FACE.md#higher-powers-and-the-affine-hull).
* At an inactive position $K_0$ contains the whole local line. Compression and the isometry identify its fixed optimum with the ordinary quotient optimum. Its marginal is uniform.
* At an active position $K_0=0$. Every $k\in B$ lifts to a triple with a $\pm3$ and at least two nonzero components, since the triple is orthogonal to $h$. [Stage 26](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md#constructing-every-surviving-direction) gives sine and cosine perturbations on exactly such physical frequencies. They are constant along the local line, so the projection theorem extends them. The possible amplitude at this **one** position need not shrink as the number of tail positions grows.

For a concrete contrast, all full cosets force uniform quotient marginals. The single check $\sum_i a_i=0$ allows each individual quotient marginal to vary in all 32 directions of $B$. This concerns the SDP. The extension uses PSD projectors that need not be code matrices. Affine dimension also does not give a simultaneous perturbation of fixed amplitude on a positive fraction of positions.

**Current limit.** The [ordinary deletion certificate](FACE.md#a-numerical-constant-for-an-omitted-letter) applies to inactive letters by compression. On an active letter the weighted one-position optimum is the one for the physical cube, with the tail factor above. The [numerical search](deletion.py) on the physical cube with one coset deleted found a value near $36.51728$ using the trivial and nontrivial translation sectors. That calculation is exploratory. It neither proves equality nor supplies a strict bound. The exact affine statement requires no numerical output.

## A necessary all-length test for biased parity codes

Here is a rate-level implication that the affine dimension alone cannot give. Suppose a sequence of actual one-check supports $S_n$ has $|S_n|^{1/n}\to\vartheta(Q)$ and its uniform-word quotient-letter marginals do **not** approach uniform in mean $\ell^1$. Then there is one probability law $p\ne U$ on $Q$ such that **for every fixed $d$**, $p^{\otimes d}$ is the quotient diagonal of an optimal primal fixed by
$$
K_d=\{a\in\mathbb F_7^d:\sum_j a_j=0\}.
$$
Here a quotient diagonal means the pushforward of a physical primal diagonal. For $d=1$ the subgroup is trivial. For larger $d$ the same single sum is shared across the block.

**Proof.** The corresponding full kernel lifts have physical rate $T$. Inactive positions have negligible average deviation by the [weighted proof](FACE.md#a-rate-consequence-for-actual-independent-sets) applied to those ordinary quotient factors, leaving the other positions as physical cubes. Indeed the lift descends on these factors by dividing out the full independent orbits, with both the code size and theta benchmark divided by seven per factor. Thus some positive fraction of positions share a common nonzero check coefficient and one fixed sign vector witnessing a fixed positive average bias, along a subsequence. This follows by the finite number of coefficients and signs and the bound two on deviation.

Call these positions $I$. The average signed bias on a random word is bounded and positive, so a positive fraction of words has bias bounded away from zero on $I$. Retain a largest empirical type class among them. There are at most $(|I|+1)^{49}$ types. This costs $o(n)$ in the logarithm, preserves the lift, and gives a common empirical distribution $p_n$ on $I$. Pass to a subsequence with $p_n\to p\ne U$.

Partition $I$ into ordered groups of size $d$, leaving fewer than $d$ positions unused. In each full group the lift is invariant under $K_d$, independently across groups. Divide out those internal orbits. Each new factor is the graph on the orbits with adjacency given by existence of a confusable pair. The normalized orbit isometry identifies its theta program with the fixed program, with objectives divided by $|K_d|$. Each retained orbit is independent, so the descended words form a code. Overall code size and product theta are divided by the same factor. The remaining positions can be left physical.

For a fixed finite factor graph, the average marginal over the groups must approach the convex set of optimal primal diagonals. This applies also after mapping to the quotient letters. Indeed if the mapped mean lay a fixed distance away, pass to a convergent subsequence and separate its limit by a linear functional $h$. With $v=\exp(sh/2)$ pulled back to the factor, the right derivative at zero of the log weighted optimum is the maximum of $h\cdot p'$ over these mapped optimal diagonals. This follows by compactness, uniform Taylor expansion and the optimal row-sum identity. A fixed small positive $s$ and tensorization as in [the weighted proof](FACE.md#a-rate-consequence-for-actual-independent-sets) would cost a positive constant per group. There are linearly many groups. This contradicts vanishing log deficit per position.

The conclusion holds uniformly over the partitions, since an offending sequence of partitions would give the same contradiction. Average over uniform permutations of $I$ and use convexity. For each retained word the expected group law is sampling $d$ letters without replacement from its fixed type. This tends to $p^{\otimes d}$ since the probability of a repeated sampled index with replacement is at most $\binom d2/|I|$. Closedness gives the result. The type subsequence was chosen independently of $d$.

This changes the quantifiers in [the earlier exchangeability question](../../07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md#L104). A separate small perturbation at each length is insufficient. The same biased product distribution must work for all lengths under the shared check. Even such feasibility would only establish a property of theta relaxations. Uniform marginals alone would not exclude equality.

## Six one-mode tests and a finite-length trap

The [Phase 56 warning](../2026-12-21_shannon-c7-first-principles-program/PHASE56_SYNTHESIS.md#L7) concerns a scalar Fourier support condition. We require actual PSD primal diagonals, simultaneously for all lengths. If a nonuniform $p$ works at every length, a nonzero Fourier coefficient occurs at some $h\in B$. Average over independent quotient translations with density $1+\cos(2\pi h\cdot x/7+\phi)$ relative to uniform. Translations preserve adjacency and commute with $K_d$. Convolution kills the unwanted modes, and choosing $\phi$ appropriately makes the remaining coefficient positive real. Thus it suffices to test
$$
p_{h,c}(x)=\tfrac1{49}(1+c\cos(2\pi h\cdot x/7)),\qquad 0<c\le1.
$$
The signed permutation $(a,b,c)\mapsto(c,-a,b)$ multiplies the kernel generator by three. Applied identically to every triple it preserves the shared check. Its dual action $(r,s)\mapsto(s,-2r-3s)$ splits $B$ into six orbits with representatives $(0,1),(0,3),(1,3),(1,5),(2,2),(3,4)$.

Let $c_d(h)$ be the largest $c\in[0,1]$ for which $p_{h,c}^{\otimes d}$ is an optimal quotient diagonal for the physical program fixed by $K_d$. This is a closed interval of possibilities by compactness and independent mixing with uniform translations. By the projection theorem $c_{d+1}(h)\le c_d(h)$. A surviving biased product law exists exactly when some orbit has $\inf_d c_d(h)>0$.

**Every fixed length admits some positive bias.** In fact $c_d(h)\ge c_*/d$ for an absolute $c_*>0$. Write $f(x)=\cos(2\pi h\cdot x/7)$. The singleton extension gives both biases $1\pm a_1 f$ relative to uniform. For ordinary quotient blocks of lengths two and three the affine-hull proof gives both $1\pm a_j f^{\otimes j}$ for some $a_j>0$ by convexly mixing finitely many pure modes. For $s\ge2$ partition the selected positions into pairs and triples. Tensor the corresponding ordinary quotient optima, then average their signs uniformly subject to fixed product sign. Only the constant term and full interaction survive. Pad by uniform letters and lift. Thus each nonempty subset of size $s$ admits either sign of a pure interaction with amplitude at least $a^s$, where $a=\min(1,a_1,\sqrt{a_2},\sqrt[3]{a_3})$. The singleton uses the shared-check extension directly. Mix these distributions with uniform, spending weight $(c/a)^s$ per subset after reducing each amplitude to $a^s$. The total weight is $(1+c/a)^d-1\le1$ for $c=a\log(2)/d$. The resulting distribution is exactly $p_{h,c}^{\otimes d}$. Minimize the constant over the six representatives.

Thus a finite feasibility sweep cannot decide the asymptotic issue. An upper bound tending to zero or a construction at fixed positive bias is needed. The projection theorem alone separates the two one-letter models but gives no such upper bound.
