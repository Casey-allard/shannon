# Move 96. Tilted activity, energy and induced subgraphs

Started December 27, 2026 local time. Written arguments, with independent review and finite arithmetic controls below. **The value of the C₇ gap is still unknown.**

[Move 78](../2026-12-26_move78-wiles-fekete-functional-jn-beta-and-u1-face-s0580-floor/PROOF_NOTE_M78.md) defined the activity objective. [Move 80](../2026-12-26_move80-wiles-jn-cop-sandwich-exact-cubic-p2-and-c7n8-spinodal/PROOF_NOTE_M80.md) sandwiched the energy by two such objectives. [Move 86](../2026-12-26_move86-wiles-phi1-analytic-nogo-and-supercritical-log-supersaturation-c7n8/PROOF_NOTE_M86.md) introduced constrained supersaturation. [Cycle 25](../../01_spectral_and_upper_atlas/c7_new_math/cycle25/sift/cycle25_sift.md) already related unweighted sparsity to capacity.

**Assumption tested.** B45 and the fixed-slack tests lose information at the endpoint. Instead of extrapolating endpoint activity, perturb a true minimizer at the target weight and price the collision constraint by adding coordinates. B07's marginal entropy relaxations are absent. The rounding below retains the full weighted graph on distinct words.

**Result for classical codes.** The [mixed-pair theorem](MIXED_PAIRS.md) uses the distance-one and distance-two graphs simultaneously. Avoiding the specified pairs limits the root rate to 3.174848 or less. A theta-rate sequence would require at least $1.5905^n$ of those partners at linear distance around almost every word.

## 1. Common notation

Let $A$ be the adjacency of a simple regular graph with $v$ vertices and degree $d$. Assume $0<u<1$, $I+uA$ is positive semidefinite and $1<\theta=v/(1+du)<v$. For C₇ take $u=1/(2\cos(\pi/7))$, $\theta=\vartheta(C_7)$. For $u\le s\le1$, write

$$K_s=(I+sA)^{\otimes n},\quad E_s(p)=p^T K_s p,\quad m_n(s)=\min_{p\in\Delta} E_s(p),\quad F_n(s)=n^{-1}\log(\theta^n m_n(s)).$$

Use natural logs. The uniform law minimizes $E_u$ by the constant row sums and positivity on the orthogonal complement. Hence $m_n(u)=\theta^{-n}$. At $1$ the minimum is $1/\alpha_n$ by Motzkin–Straus. Tensor products and entrywise monotonicity give

$$0\le F(s)=\lim_n F_n(s)=\inf_n F_n(s)\le F(1)=\log(\theta/\Theta).$$

Each $F_n$ is 1-Lipschitz in $\log s$ because all powers of $s$ occurring in the energy have degrees between zero and $n$. So is $F$. In particular strictness at 1 is equivalent to strictness at some interior weight.

## 2. The tilted sandwich is sharp on the right

Set $r_s(p)=s\partial_s\log E_s(p)/n$ with $p$ fixed. Define $J_n(\beta;s)=\min_p[r_s(p)+\beta\log(\theta^n E_u(p))/n]$ for fixed $\beta>0$. The limit is the infimum by the product rule. Write $l=\log(s/u)$ and interpret $1/l=+\infty$ at $u$. For any $t\ge0$,

$$\min(\beta,1/l) F_n(s)\le J_n(\beta;s)\le
\beta F_n(s)+\frac{1}{1+t}+\frac{\beta\log(1+t)}{n}.$$

**Lower estimate.** Convexity of $\log E_s(p)$ in $\log s$ follows from its nonnegative polynomial coefficients. With $z=\log(\theta^n E_u(p))/n\ge0$, we have $F_n(s)\le z+l r_s(p)$. Compare coefficients using $r_s\ge0$.

**Upper estimate.** Choose a minimizer $q$ at $s$, write $m=m_n(s)$, and take $x$ in its support. Moving mass between support points shows $(K_s q)_x=m$. Put $p=(1-a)q+a\delta_x$ with $a^2=tm/(1+tm)$. Then
$$E_s(p)=(1-a^2)m+a^2=\frac{(1+t)m}{1+tm}.$$
The derivative of the atom's self-term vanishes. Since $0\le s\partial_s K_s\le n K_s$ entrywise, the remaining contribution to $s\partial_s E_s(p)/n$ is at most $(1-a^2)m$. Thus $r_s(p)\le 1/(1+t)$ and $E_u(p)\le E_s(p)\le(1+t)m$. The derivative never acts on the chosen $q$ or $a$.

Taking $t=n$ yields

$$\boxed{J_\infty(\beta;s)=\beta F(s)\qquad (\beta\log(s/u)\le1).}$$

For larger fixed $\beta$, positivity remains equivalent to $F(s)>0$. In particular **every** fixed penalty gives zero at the endpoint, even on a graph with a strict gap. At the Move 80 choice $\beta=1/l$, the right inequality becomes equality in the limit. Finite random samples cannot establish a uniform positive minimum. The perturbed law need not be a minimizer, which is why this does not refute the entropy condition on global minimizers.

### A stronger statement for uniform sets

Write $A_n(t)$ for the largest size of a set on which **every** off-diagonal row sum of $K_s$ is strictly below $t$. For $0<t\le1$,
$$\left\lceil t/m_n(s)\right\rceil\le A_n(t)\le (1+t)/m_n(s).$$

For the lower bound, minimize total off-diagonal interaction over tuples of length $M=\lceil t/m\rceil$ in the support of $q$, allowing repeats. Replacing one position by a fresh draw from $q$ costs $(M-1)m$ for that row in expectation. By symmetry a strict row improvement would lower the total twice as much. Hence every row costs at most $(M-1)m<t$. Repeats would cost at least one, so the tuple consists of distinct words. For the upper bound, the uniform law on any such set has energy at most $(1+t)/|S|$.

Take $t=1/n$. For the uniform law on the resulting set, $r_s\le t/(1+t)$ since only off-diagonal mass contributes. Also $E_u\le(1+t)/M\le(n+1)m$. Therefore the same limiting identity for $J$ holds **even when restricting to uniform laws on sets of arbitrary size**. At $u$ one may take $M=\lceil\theta^n/n\rceil$. Testing only sets of size $\lceil\theta^n\rceil$ misses this obstruction despite identical exponential size. The perturbation proof above instead keeps the law arbitrarily close in total variation to a global minimizer when $t=n$ there and $m$ decays exponentially.

## 3. How much does the collision cap cost?

Fix $0\le\delta\le\log\theta$, $b=\theta e^{-\delta}$, $D=b^{-n}$. Let $h_n$ be the minimum of $E_s$ under $\|p\|_2^2\le D$. Define

$$H_n=n^{-1}\log(\theta^n h_n),\qquad G_n=\min_{\|p\|_2^2\le D}\frac1n\log\frac{E_s(p)}{\|p\|_2^2},$$

always over the probability simplex. Products give limits $H,G$ equal to the respective infima. Put $L=\log(v/\theta)$, $R=\log(\theta(1+ds)/v)$. Then $F\le R$ and

$$\boxed{G=(H-\delta)_+,\qquad (F-\delta)_+\le G\le(F-\delta)_+\frac{L+R}{L+F}.}$$

**First equality.** The lower bound $G_n\ge(H_n-\delta)_+$ follows from $E_s(p)\ge\|p\|_2^2$ and the cap. For a constrained minimizer $q$ choose $x$ with $(K_sq)_x\le h_n$ by averaging. Add an atom as above until the squared norm equals $D$, possible by continuity. Now $a^2\le D$ and the new energy is at most $(1-a^2)h_n+a^2\le h_n+D$. The error above the positive part is at most $(\log 2)/n$.

**Upper bound.** A true unconstrained minimizer has squared norm at most $m_n$. Append
$$k=\left\lceil n\,(F_n-\delta)_+/(L+\delta)\right\rceil$$
independent uniform coordinates. Its squared norm is at most $m_n v^{-k}\le b^{-(n+k)}$. This gives $H\le H_{n+k}\le(nF_n+kR)/(n+k)$. Take limits and subtract $\delta$ to obtain the claim. The lower estimate follows from $H\ge F$.

**Consequence.** $G(s;\delta)>0$ exactly when $F(s)>\delta$. In particular, if a uniform estimate $G(s;\delta)\ge g>0$ is proved, then
$$\Theta\le\theta\exp\left(-\delta-\frac{g(L+\delta)}{L+R-g}\right).$$
Indeed $g\le R-\delta$ since $F\le R$ and the displayed upper estimate increases with $F$, so the denominator is positive. The extra factor matters. The lower estimate $G\ge F-\delta$ by itself cannot turn a lower bound on $G$ into the same lower bound on $F$. This corrects the inference in Move 86 §5. No $g>0$ for C₇ is assumed here.

### Activity with a collision constraint

Let $A_n$ now denote the minimum of $r_s$ over the same capped simplex used for $G_n$. Its limit exists by subadditivity of $nA_n$. Then
$$\lim_n A_n=0\quad\Longleftrightarrow\quad G=0\quad\Longleftrightarrow\quad F(s)\le\delta.$$

For the forward implication write $E_s(p)=\sum_j c_j s^j$. The degree-$j$ coefficient matrix has row sum $\binom nj d^j$, so $c_j\le\binom nj d^j\|p\|_2^2$. The probability weights $c_j s^j/E_s(p)$ have mean $nr_s$. Nonnegative relative entropy against the binomial law with parameter $r_s$ yields
$$\frac1n\log(E_s(p)/\|p\|_2^2)\le h_2(r_s)+r_s\log(ds),$$
where $h_2$ is binary entropy in nats, including the limiting endpoint convention. Apply this to capped activity minimizers. Conversely, if $F(s)\le\delta$, use the uniform sets of section 2 with $t=1/n$. They have squared norm at most $n m_n$. Append $\lceil[n(F_n-\delta)+\log n]_+/(L+\delta)\rceil=o(n)$ uniform coordinates so the cap holds exactly. The normalized activity tends to zero by additivity before normalization. At $s=1,\delta=0$ this is an equality criterion for the original capacity.

This is a different quantifier from the excess on global minimizers. Outside the tuned range there is no general identity $J_\infty=\beta F$. The uniform law gives $J_\infty\le ds/(1+ds)$ for every penalty. Thus equality for every $\beta>0$ is equivalent to $F(s)=0$ in the present setting.

## 4. Exact reduction to distinct words with bounded weighted degrees

Let $B_n$ be the minimum, over sets of exactly $\lceil b^n\rceil$ words, of the maximum row sum of the restriction of $K_s$ to the set, diagonal included. Then

$$\boxed{\lim_n n^{-1}\log B_n=G(s;\delta).}$$

The same limit holds if maximum row sum is replaced by spectral radius or average row sum. These quantities are ordered by the constant-vector Rayleigh quotient and the maximum row sum bound. The uniform law on the set satisfies the cap, and its energy divided by its squared norm equals the average row sum. This gives the lower bound for every $n$.

For the reverse, choose a **fixed** integer $k$ with $(v/b)^k\ge64$. For any feasible law $p$ on $n$ coordinates, append $k$ independent uniform letters. Write $M=\lceil b^{n+k}\rceil$ and $w=(1+ds)/v$. Sample $4M$ independent words from this law.

* The expected number of unordered equal pairs of distinct indices is at most $8M^2 D/v^k\le M/4$.
* The expected total weight of all ordered pairs, including the diagonal, is at most $4M+16M^2 E_s(p)w^k$.

By Markov's inequality and a union bound some sample has fewer than $M$ collisions and total weight at most four times the latter upper bound. Discard repeated copies, losing at most one index per collision. Discard rows of sum above $16+64M E_s(p)w^k$, losing at most $M$ more. Taking any $M$ survivors cannot increase a row sum. Using $M\le2b^{n+k}$ and $\|p\|_2^2\le D$ gives

$$B_{n+k}\le [16+128(bw)^k]\,E_s(p)/\|p\|_2^2.$$

Minimize and pass to the limit. The overhead is independent of $n$ and the shifted index covers every sufficiently large dimension. The result applies to every law under the cap, including ones with heavy atoms.

## 5. Extracting a C₇ code by nonnegative trigonometric weights

B03 rules out improving the upper bound by a contractive Hilbert-space projection. Here we use a positive weight to construct an independent subset of a **given** support. The direction is a lower bound. In particular this gives a way to use a law at an interior weight without treating it as a code.

Let $u\le s\le t\le1$, $c=\cos(\pi/7)$, $z=s/t$, $a=(z+c)/(1+c)$. For $Z$ uniform on the seven rotations put
$$f_Z(i)=\sqrt a+\sqrt{2(1-a)}\cos(6\pi(i+Z)/7).$$
This is positive since $a>2/3$ (equivalently $3z+c>2$, using $z\ge1/(2c)$). Averaging the characters gives $\mathbb E f_Z(i)^2=1$ and $\mathbb E f_Z(i) f_Z(i+1)=a-(1-a)c=z$. Multiply independent copies across coordinates to get $g(x)$. For the unnormalized weights $w_x=p_x g(x)$, define $B(p)=\mathbb E(\sum_x w_x)^2$. Entrywise on confusable pairs the factors change the weight from $t$ to $s$, so
$$E_s(p)=\mathbb E[w^T K_t w]\ge m_n(t)B(p),\qquad
B(p)=\sum_{\xi\in\{0,3,-3\}^n} a^{n-|\xi|}\left(\frac{1-a}{2}\right)^{|\xi|}|\widehat p(\xi)|^2\ge a^n.$$
Here $|\xi|$ counts nonzero coordinates and $\widehat p$ is the unnormalized Fourier sum. The formula follows by expanding the product of $a+(1-a)\cos(6\pi(x_i-y_i)/7)$. Consequently
$$F_n(t)-F_n(s)\le -\log a,\qquad
\alpha_n\ge B(p)/E_s(p)\quad(t=1).$$

**Constructive form.** For $t=1$, fix rotations one coordinate at a time, never increasing the conditional expectation of
$$B(p) w^T K_1 w-E_s(p)(\sum_x w_x)^2.$$
The initial mean is zero. Normalize after the last choice. If two distinct adjacent words have positive mass, move their combined mass onto one of them. Their mutual block consists of ones, so the objective is affine in the split. Keep the better endpoint. Repeat until the support is independent. Its collision probability is at most $E_s(p)/B(p)$, forcing at least $\lceil B(p)/E_s(p)\rceil$ surviving words. The computational cost depends on the input support. There is no claim of an efficient search over supports.

**Exact limit of the universal constant.** Even correlated nonnegative random masks obeying $\mathbb E[g(x)g(y)]=z^{d_H(x,y)}$ on all confusable pairs including the diagonal cannot increase the worst-case $B(p)$ above $a^n$. For uniform $U$, positivity of the endpoint kernel gives
$$\theta^{-n} B(U)\le\mathbb E[(Ug)^T K_u(Ug)]=((1+2uz)/7)^n=\theta^{-n}a^n.$$
The product construction attains this value. Any improvement within this scheme has to exploit the actual law or weaken the pointwise requirements. In particular the generic estimate is strictly sharper than replacing $s^j$ by $s^n$ when $t=1$ and $s<1$, but it still pays an exponential cost at a fixed interior weight.

### Strict finite comparison and its limitation

For $u\le s<t\le1$, one actually has $m_n(s)>a^n m_n(t)$ at every finite $n$.

At $s=u$, take a small nonzero perturbation of the uniform law by a frequency-three cosine on the first coordinate. Its nonconstant part belongs to the endpoint nullspace, so the energy stays minimal and $B(p)>a^n$. At $s>u$ that same perturbation strictly lowers uniform energy because the one-site eigenvalue $1-2sc$ is negative. A minimizer must then have a Fourier coefficient at some $k$ containing a $\pm3$, since every eigenvalue on $\{0,\pm1,\pm2\}^n$ is positive. If any such coefficient is supported on $\{0,\pm3\}^n$, the previous formula suffices.

Otherwise fix one such mixed $k$. Let $P$ be the law of its independent coordinate sign flips. Let $Q$ have independent coordinates which take the pair $\pm3$ with total probability
$$b_i=\frac{1-\cos(2\pi k_i/7)}{1+c},$$
split equally, and take zero otherwise. These probabilities lie in $[0,1]$. The two characteristic functions agree on $\{0,\pm1\}^n$ by multiplication of the one-letter identities. Neither law charges zero since some $b_i=1$.

The product mask has spectral weights $\nu$ given by $a$ at zero and $(1-a)/2$ at each of $\pm3$ independently per coordinate. Set $\nu'=\nu+\epsilon(P-Q)$ for sufficiently small positive $\epsilon$. This stays nonnegative since $Q$ is supported where $\nu>0$. The random translate of
$$x\longmapsto\sum_\xi\sqrt{\nu'(\xi)}\exp(2\pi i\,\xi\cdot x/7)$$
is real by symmetry, and positive by continuity on a finite set, starting at the strictly positive product mask. Character orthogonality gives the unchanged required pair correlations. Retained mass squared increases by $\epsilon\,\mathbb E_P |\widehat p|^2>0$ since the $Q$ term vanishes. This proves strictness. Neither the admissible perturbation size nor its gain is uniform in dimension. Taking roots can erase the entire improvement.

### Exact implementation

[extract.py](extract.py) implements the product construction with positive integer input weights on distinct words. For integer $D\ge3$ it uses $D+2\cos(6\pi(i+Z)/7)$, omitting the common normalization $\sqrt{D^2+2}$. This fixes $t=1$, $s=(D^2-2c)/(D^2+2)$. Rotation choices maximize the ratio of the two conditional expectations, which preserves the target above. Signs use rational root isolation in the real cubic field. The code does not optimize over correlated masks.

From the campaign folder, for example,

```python
from extract import extract

out = extract({(0,): 2, (1,): 1, (3,): 3, (5,): 1}, shift=4)
print(out["code"])
```

The returned numerator and denominator represent $B(p)/E_s(p)$ as a ratio in the basis $1,x,x^2$ for $x=2\cos(2\pi/7)$. The size guarantee is the ceiling of that ratio. The example returns the three words 0, 3 and 5. The mixed-frequency refinement below is a separate existence argument.

## 6. Why fixed-size mask factors cannot prove equality at a fixed interior weight

This result combines the [finite unattainability theorem](../../../ShannonC7/CubicBounds.lean#L227) with row bounds on **entrywise powers** of the mask's second moment. The issue here is the certificate $B(p)/E_s(p)$, irrespective of how well an implementation happens to perform.

Fix $u\le s<1$ and a block-size bound $b_0$. Let $h(x,y)=\mathbb E[g(x)g(y)]$ for a nonnegative random mask, with $h(x,x)=1$ and $h(x,y)=s^{d_H(x,y)}$ on confusable pairs. Assume $h$ factors over $r$ disjoint nonempty blocks of lengths $k_i\le b_0$ and an arbitrary remaining block. Each factor is normalized to diagonal one. The remaining block can contain unbounded correlations. Set $B_h=p^Thp$.

**Claim.** There exist an integer $q\ge1$ and $0<\lambda<1$ depending only on $s,b_0$ such that for all input laws
$$\frac{B_h}{E_s(p)}\le\theta^n\lambda^{r/q}.$$
Thus the guaranteed ratio loses an exponential factor if $r$ grows at least linearly in $n$, even for input-dependent factors and arbitrary block partitions.

**Proof.** By fixing the other coordinates, each factor $h_i$ is a nonnegative Gram matrix of unit vectors, with entries at most $s$ on distinct confusable words in its block. Let $\gamma=\sqrt{(1+s)/2}$. In any row the indices with entry strictly greater than $\gamma$ form an independent set. Indeed their unit vectors have angles less than half $\arccos s$ from the row vector and hence mutual inner products greater than $s$.

For a block of length $k$, the maximum row sum after entrywise powering by $q$ is therefore at most $\alpha_k+7^k\gamma^q$. Since $\alpha_k<\theta^k$ for every positive $k$ on C₇, choose $q$ large enough that
$$\lambda=\max_{1\le k\le b_0}(\alpha_k+7^k\gamma^q)/\theta^k<1.$$
Let $U$ be the union of the selected blocks, of total length $m$, and $H$ their product kernel. Omit the remaining factor using $0\le h_{\rm rest}\le1$. Jensen, the row sums and $2ab\le a^2+b^2$ give
$$B_h^q\le p_U^T H^{\circ q}p_U\le\theta^m\lambda^r\|p_U\|_2^2.$$
Keeping only pairs agreeing on $U$ in $E_s(p)$ and applying the endpoint bound on each remaining fiber gives $E_s(p)\ge\theta^{-(n-m)}\|p_U\|_2^2$. Thus $B_h^q\le\theta^n\lambda^r E_s(p)$. Divide by $E_s(p)^q$ and use $\theta^n E_s(p)\ge1$ to finish.

**Consequences.** The bound persists for mixtures satisfying the same factor count and for pointwise domination by such a mixture up to a subexponential factor. For the implemented product rule $r=n$. A route to equality through this ratio must escape this loss, for example by correlating growing blocks or taking $s\to1$. Neither change by itself proves equality. The result imposes no upper bound on the size of an actual independent set. On C₅ the strict inequality fails already for $k=2$ and for the nonlinear fourth-power control. The proof cannot exclude equality there.

## 7. Interpretation and controls

* At $\delta=0$, any proof forcing some word of every $\lceil\theta^n\rceil$-set to have exponentially large weighted row sum for all large $n$ would imply strictness. At $s=1$ a sequence with subexponential maximum row sum gives equality by greedy independent-set extraction. For $s<1$ a zero exponent at a single weight does not give equality at 1.
* **Pentagon.** Both the five-word square and nonlinear keyed 25-word fourth power have identity restrictions at every weight. Their products force zero rate at $\delta=0$.
* **Haemers graph.** Here $v=27,d=10,u=1/5,\theta=9$. For $s=1$, $I-A$ has rank seven. Restrict its tensor power to $M$ words. The trace is $M$ and the squared Frobenius norm is the total weight. Cauchy–Schwarz on the nonzero eigenvalues forces average row sum at least $M/7^n$. Even at $s<1$, every surviving entry has weight at least $s^n$, giving a positive rate at $b=9$ for $s>7/9$. Endpoint $J_\infty$ still vanishes. This rank witness is specific to the control. B02 obstructs simply exporting that method to C₇.
* **W32.3.** These are per-graph variational identities. They do not furnish a multiplicative spectral point or prescribe a complement value. The baseline theta pair has product seven.
* **Next mathematical question.** For each exact-size subset, study the weighted row sum by Hamming distance at its busiest word. Summing over distances loses at most a factor $n+1$ relative to the largest weighted shell. A C₇ proof must force an extensive shell after the $s^j$ cost, or construct sets for which every shell is subexponential at $s=1$. An edge count followed by the worst-case weight repeats Cycle 25. The reduction makes no claim that such a shell is forced.

## Reproduction

Run `python3 -B -W error checks/verify_move96.py`, `python3 -B -W error checks/verify_extraction.py` and `python3 -B -W error checks/verify_mixed.py` from this directory. The finite checks exercise the algebra and controls. The limiting arguments above are written proofs, outside the Lean library.

### Evidence and checks

- The Codex proof reviewer checked the activity and collision-cap arguments and supplied the uniform-set replacement proof. A separate review verified sampling, the index shift, the spectral-radius comparison and the quantitative transfer. The mask argument was checked separately, including the distinction between uniform and input-specific retention. The endpoint strictness proof uses a perturbed endpoint law. The proof reviewer independently checked the bounded-block obstruction and sharpened its counting proof using entrywise powers.
- The exact arithmetic checks cover the atom identities, support swaps, padding inequalities, both pentagon witnesses and rational rank on the 27-vertex graph. The W32.3 check is a baseline comparison. A separate cyclotomic implementation verifies returned ratios and cardinality on 127 weighted one-letter supports, the full square, a plane and a large-integer weighted example. These are regression inputs, with no assertion of optimality or of a new finite-record code.
- Prior-art queries covered activity, mixtures, constrained supersaturation, uniform padding, high frequencies, Schur modulation, induced spectral radius and single-position replacement. [Stage 26](../../05_exact_theta_stages/stage26_theta_c7/integration/RESEARCH_DECISION.md) warns that a subexponential defect may diverge. We take normalized logarithms throughout.
- Gemini G-03 via `agy` independently confirmed the tuned activity identity at the baseline definitions, identified why the penalty range matters, and proposed the capped activity argument. Codex checked it and used the uniform-set version for the reverse implication.
