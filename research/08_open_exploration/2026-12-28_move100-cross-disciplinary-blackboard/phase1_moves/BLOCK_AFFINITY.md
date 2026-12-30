# What bounded groups of harmonics cannot produce

[Trimming](TRIMMING.md) left open even correlated pairs. [The physical theta face](../../../../research/05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md) permits pair biases. We drop the need to eliminate any of them. Instead of the mean-normalized list in [Peak masks](PEAK_MASKS.md), use **every simultaneous cylinder bound**, then optimize a clipped square root. The result applies to every partition into arbitrary disjoint blocks, without stationarity or an order on the sites. [Review](../G198.md#adjudication) · [checks](../checks/block_affinity.py).

## Deterministic bound for every code

Take a separated code C on n heptagon sites, size M. Let L be any upper bound on capacity up to 7/2, including capacity itself. Use either of the following sets D with its corresponding parameter A.

* Inputs $D=C$, $A=L$.
* Outputs $D=C+\{0,1\}^n$, $A=2L$. Here $|D|=2^n M$.

For any partition into blocks of sizes $b_i$, put
$$
 K_i=A^{b_i},\qquad r_i=K_i-\lfloor K_i\rfloor,\qquad
 h(K_i)=\sqrt{1-r_i(1-r_i)/K_i}.
$$
For arbitrary complex unit vectors $v_i$ indexed by the possible block words,
$$
 \boxed{\quad A^{-n/2}\sum_{x\in D}\prod_i |v_i(x_i)|\le\prod_i h(K_i).\quad} \tag{1}
$$
Consequently the affinity $\sum_x\sqrt{U_D(x)p(x)}$ of the uniform law on D with any product p over these blocks is at most $\sqrt{L^n/M}\prod_i h(K_i)$. This also bounds the absolute inner product of the normalized indicator with any such product of wave amplitudes. Phases cannot improve this bound.

**Projection proof.** Give each point of D mass $A^{-n}$. Any assignment on s sites has mass at most $A^{-s}$. For inputs delete the fixed sites. For outputs fix one common output on those sites. All compatible input prefixes, even different ones, are mutually confusable there. Hence **across all prefixes together**, compatible codewords project injectively to a separated code on the other sites. At most $L^{n-s}$ words contribute, each with $2^{n-s}$ remaining outputs. Counting the possible prefixes separately would lose exactly the factor needed here.

Write $f_i=|v_i|$ and bound it by $t_i+(f_i-t_i)_+$ for any $t_i\ge0$. Expand the product and use the cylinder bound for each assignment to the selected blocks, including the empty selection. The integral under this mass is at most
$$
 \prod_i\left(t_i+K_i^{-1}\sum_a(f_i(a)-t_i)_+\right).
$$
For each block sort f decreasingly and choose t the $(m+1)$-st entry for $m=\lfloor K\rfloor$, padding by zero. The factor equals $(\sum_{j\le m}f_j+r f_{m+1})/K\le\sqrt{m+r^2}/K$ by Cauchy. Multiply by $A^{n/2}$ to get (1). The constant per factor is sharp using only cylinder inequalities, by taking a product of laws with m atoms of size $1/K$ and one of size $r/K$, and vectors proportional to those laws. Such laws need not arise from codes.

**Why the loss is strict.** At $L=T$ both choices of A have irrational positive integer powers. Indeed the conjugates of $2\cos(\pi/7)$ include $2\cos(3\pi/7)$ by the irreducible cubic $z^3-z^2-2z+1$ (no rational root). The map $7z/(2+z)$ takes these two positive roots to distinct positive values. For bounded block sizes $b_i\le B$,
$$
 \kappa=\min_{A\in\{T,2T\},\ 1\le b\le B} -\log h(A^b)/b>0.
$$
The right side of (1) is at most $e^{-\kappa n}$. For an arbitrary mixture of N products, even using different partitions, subadditivity of square roots and Cauchy cost at most $\sqrt N$ in affinity. Thus any theta-rate code requires exponentially many such components even for constant affinity on either set. In particular a sum of unit product waves with coefficients of subexponential total absolute value cannot have constant overlap with the normalized indicator.

More generally at true capacity any sequence with subexponential product descriptions of nonvanishing affinity at a fixed B requires $A^b$ integral for some $b\le B$. This is conditional on the description. For $C_5$ at $L=\sqrt5$ the two-site factors cost nothing. The code $(i,2i)$ modulo five and its output union attain equality under repetition. The argument uses no induced line assumption on Haemers or W32.3.

## Repacking after the draws

Fix B. There are positive $\gamma,\eta$ depending on B such that the following holds. Take at most $(Te^\gamma)^n$ draws of origins. Given any past, the next law may be dominated pointwise by $e^{\gamma n}$ times an arbitrary mixture from a **preassigned** library of at most $e^{\gamma n}$ block products, each with blocks of at most B sites. With probability tending to one, even after seeing all draws, no separated family of more than $(T e^{-\eta})^n$ arbitrary new boxes is covered by their union. This is a strict bound on this way of generating candidates. There is no assertion of a uniform gap as B grows.

Take $0<\delta<\kappa$ small, then $0<\gamma<\delta/10$. For either D at $L=T$, any allowed product p has
$$
 \#\{x\in D:p(x)>A^{-n}e^{-\delta n}\}
 \le A^n e^{-(\kappa-\delta/2)n}
$$
by (1). Call such points exceptional for p. Apply this to the following profiles.

* For outputs take each library law convolved with uniform binary noise. This preserves the blocks. Outside the union of exceptional sets the conditional probability that a new box contains y is at most $T^{-n}e^{-(\delta-\gamma)n}$, since probability of covering y is $2^n$ times its noisy output probability. Define good outputs by these profile thresholds on the ambient space, independently of the draws.
* For inputs take every library law shifted by any vector of Hamming weight at most d, for a fixed constant d chosen below. These are still products. Good starts x have every such nearby word of conditional probability at most $T^{-n}e^{-(\delta-\gamma)n}$. The extra number of shifts is polynomial.

For **every** separated family, discard starts failing the input test or having fewer than half their outputs good. The number discarded is at most $T^n e^{-\Omega(n)}$ by the two union bounds and output disjointness. The surviving starts need a nearby draw, as follows.

For a fixed start take the fraction of its whole box both good and covered by draw j. Its conditional expectation is at most the output bound above. Truncate at $2^{-d}$ and scale by $2^d$. The resulting [0,1] variables have summed conditional expectations at most $2^d e^{-(\delta-2\gamma)n}$. If all draws are farther than d and the box is covered with at least half its points good, the sum must reach $2^{d-1}$. Exponential Markov with parameter $(\delta-2\gamma)n$ as in [alignment](TRIMMING.md#rate-obstruction-even-after-arbitrary-reassignment) gives probability at most
$$
 \exp(2^d-2^{d-1}(\delta-2\gamma)n).
$$
Choose d so this beats $7^n$ in the union bound.

To bound surviving starts, use the [ambient container argument](AMBIENT_SAMPLE.md) with a smaller distance fraction a. Choose $a>0$ so small that $H(a)+a\log(2u)<\delta/4$, where $u=1/(2\cos(\pi/7))$. As there, in every pool above $(Te^{\delta/4})^n$ the PSD row sum lower bound $|U|/T^n$ exceeds twice the short-distance contribution for large n. A maximum-degree step deletes a fraction at least $1/(2(Tu^a)^n)$ when recording a vertex. Hence containers have size at most $(Te^{\delta/4})^n+O(n(Tu^a)^n)$ and log count $O(n^2(Tu^a)^n)$.

For each fixed container count draws within d of any good start in it. The sum of conditional probabilities is at most $T^n e^{-\delta n/2}$ for large n by the input bound, container size and polynomial volume. Choose $\max(Tu^a,Te^{-\delta/2})<s<T$. Iterating the Bernoulli exponential moment at one gives tail at $s^n$ bounded by $\exp((e-1)T^n e^{-\delta n/2}-s^n)$, enough for all containers. Each such draw accounts for only polynomially many possible starts. The surviving code lies in one container. Adding the discarded starts proves the theorem.

The result allows arbitrary internal harmonics and arbitrary regroupings among the profiles. It does not treat a sequence of overlapping conditional transitions as independent blocks, and does not require a theta-rate code to have any short description.

The [output rank extension](OUTPUT_RANK.md) also handles overlapping nonstationary models under a nonnegative rank condition on inputs.

## Overlapping memory without a prescribed library

[Switch](SWITCH.md) treats exact continuation sets. [Soft cuts](SOFT_CUTS.md) treats small weighted conflict energy. Neither is assumed here. For any fixed d the repacking theorem still holds when each draw is allowed **any time-homogeneous d-state hidden Markov law** in a common coordinate order, with probabilities chosen afresh after all previous draws. Arbitrary mixtures are allowed. A state chooses a joint pair of next state and emitted letter. The initial law is arbitrary. This covers fixed finite order Markov processes and fixed-period transitions with phase in the state. Hidden paths can merge.

### Likelihood lemma

For either D with $L=T$ and every fixed d there is $\delta>0$ such that uniformly over these laws Q and codes, for all sufficiently large n
$$
 |\{x\in D:Q(x)\ge A^{-n}e^{-\delta n}\}|\le A^n e^{-\delta n}.
$$
Otherwise along a sequence there are sets E of size $A^n e^{-o(n)}$ on which $Q_n(x)\ge A^{-n}e^{-o(n)}$. Lift the uniform law on E to full paths by the model's conditional distribution given x. Its relative entropy to the original path law is $o(n)$ by cancellation of the posterior.

Average the lifted law on windows about a uniform site, ignoring endpoints for each fixed length. By subsequences the kernels converge and every fixed window has a limit. The limit is stationary since shifting the average costs only endpoints. It is a hidden Markov process with the limiting kernel. Indeed the sum of expected divergences of next-state and letter given the whole past including the current state from the model row is bounded by the path divergence by the chain rule. Conditioning only on any fixed past length and averaging over sites decreases the average divergence by convexity. Lower semicontinuity gives zero divergence in the limit for each such length. Denote the emitted law by $\mu$.

For every fixed b-letter word w, $\mu(w)\le A^{-b}$. For m disjoint b-windows let N count matches. Expand $e^{tN}$ for $t>0$ in match indicators and use the projection bound to obtain
$$
 \mathbb E_E e^{tN}\le(A^n/|E|)(1+(e^t-1)A^{-b})^m.
$$
Split consecutive starts into b residue classes. Apply Jensen on each class, take the length limit then $t\downarrow0$.

Also $H(\mu_b)\le b\log A+\log d$. For any partition into consecutive b-windows ignoring two boundary fragments, $Q_n(x)$ is at most the product over complete windows of d times the word probability starting from a uniform state. Indeed the conditional start law is bounded by d times uniform and boundary probabilities are at most one. Thus the sum of negative log uniform-start likelihoods is at most $-\log Q_n(x)+m\log d$. Average over E and all b offsets, normalize by the number of windows and use that cross entropy with the same reference dominates the entropy of the averaged window law. Pass to the limit. Hence the entropy rate is exactly $\log A$.

### Rigidity of the support

Take any positive-weight irreducible component of the stationary hidden chain, with emitted law $\nu$ and reciprocal component weight C. Then $\nu(w)\le C A^{-|w|}$, so its entropy rate is at least $\log A$. All rates equal $\log A$ since the finite component label changes entropy by at most $\log d$. Moreover $H(\nu_n)\le n\log A+\log d$. Adjacent blocks share at most $\log d$ mutual information by conditional independence given their boundary state. Apply this to many consecutive n-blocks and take the rate limit.

Write F for the inverse smallest stationary state probability within the component. Conditioning on the state between words gives $\nu(uv)\le F\nu(u)\nu(v)$. If a supported b-word w had $r=CF^2 A^b\nu(w)<1$, split a length n word at all occurrences on the disjoint b-grid. With j occurrences there are at most j+1 intervening pieces and at most 2j cuts. Applying the upper bounds gives probability at most $CA^{-n}r^j$. Taking expected negative logs contradicts the entropy upper bound since $\mathbb E j=\lfloor n/b\rfloor\nu(w)$. Thus every supported word has probability between $A^{-n}/(CF^2)$ and $CA^{-n}$.

The number of supported words has growth root A. Starting from all component states, update a subset by all positive transitions emitting the requested letter, omitting empty destinations. On reachable subsets the integer adjacency matrix counting letters has spectral radius A, since paths from the initial subset count words and every state is reachable. But the third root of the cubic above lies between $-3/2$ and $-1$, giving a negative conjugate of A with absolute value larger than A. This is impossible for an integer matrix of spectral radius A.

### Transfer to sampling

For fixed d all length n laws are dominated up to a constant by a polynomial library. Round each probability in each row and initial law up to a multiple of $1/n$ then normalize. The likelihood ratio per step is at most $1+7d/n$ and there are constantly many entries. Adding independent binary noise keeps the same state count. Thus the output tests apply with polynomial overhead. For inputs use translated tests at the polynomially many shifts. The lemma still holds on shifting a profile because translating the code back is an isometry, even though the shifted law need not itself be homogeneous. The same container and alignment argument proves the stated repacking bound. No gap is asserted for growing state counts or arbitrary time-varying transitions.

## Input likelihood even with time-varying transitions

For inputs alone, the likelihood lemma also holds with arbitrary changes of the d-state kernel at each step. This uses the [Switch continuation theorem](SWITCH.md#most-cuts-of-a-theta-rate-code-must-have-unbounded-width). It does not assume that the target code or a subcode has a small trellis.

Choose b so large that every separated support of a d-state bridge (the emitted b-word law given both endpoint states) has size at most $s=(Te^{-\epsilon})^b$ for some fixed $\epsilon>0$, and $\log d/b<\epsilon/4$. This also holds for limits of bridge laws. Indeed at every cut the joint table is a mixture of at most d products by conditioning on the state there. This property is closed by compactness, and gives at most $2^d$ distinct row supports. Apply Switch.

Fix small $0<\rho<1/4$ with $2\rho\log7<\epsilon/4$. There exists $\tau>0$ such that every bridge either puts mass at least $1-\rho/2$ on at most s words, or has two distinct confusable words of probability at least $\tau$ each. Otherwise a convergent subsequence as $\tau\downarrow0$ gives a separated limit violating the size bound. Call bridges of the first kind good, choosing one such small set for each.

Split into $m=\lfloor n/b\rfloor$ blocks with a short remainder. Given the boundary states the bridge words are independent. If at least $\rho m$ bridges are bad, the conditional chance of landing in **any fixed code** is at most $(1-\tau)^{\rho m}$. In each bad bridge merge the two confusable symbols to one label. Given all labels and the remainder at most one compatible word is in the code. Summing the larger probability per merged pair gives the product bound.

Otherwise, except with exponentially small probability by independent Bernoulli tails, at most $2\rho m$ blocks are bad or miss their chosen set. Even taking the union over all boundary sequences, the number of strings this permits is at most
$$
 d^{m+1}2^m s^m 7^{2\rho bm+b}.
$$
Choose b initially also with $\log2/b<\epsilon/4$. This count loses a fixed exponential factor from $T^n$. Outside it the total code probability is exponentially small after averaging the conditional estimates, proving the input likelihood lemma by dividing by the likelihood threshold. This proof does not handle the output case, since the union of output boxes need not be separated.
