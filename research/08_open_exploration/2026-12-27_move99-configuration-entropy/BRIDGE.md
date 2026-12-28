# A mixed operator test and the cost of choosing a different code per pair

Use $t=0.2269$, $Q=Q(t)$ from [PARTNERS](PARTNERS.md), and $w=1+2u=7/T$. Put $F=Q^{\otimes n}$. Form $H$ by retaining only the following entries of $F$ with positive weight.

- At least $0.012n$ ones and between $0.080n$ and $0.365n$ twos.
- The [slope test](BALANCE.md) at $t$ on the full block with fixed $\epsilon>0$. Require $|j/t-d(n-i-j)/a_t-ei/c_t|\le\epsilon n$ for $i$ ones and $j$ twos.

These tests depend only on the endpoints. No three occurs. We ask how much weighted mass one **common code** can carry between centers. B64 showed a single observer can see many separated options. Now both endpoints and the intermediate word are original codewords.

## Exact equivalence at the exponential scale

Write $b_n=\max_C\|H[C,C]\|_{2\to2}$ over actual codes. Then $b_n\le1$, and
$$
 \Theta(C_7)<T\quad\Longleftrightarrow\quad
 \limsup_n b_n^{1/n}<1 .
$$
The same equivalence holds maximizing $\|H[C,D]\|$ over two arbitrary codes, possibly different, and requiring no cross-independence.

Indeed $0\le H\le F$ entrywise, so take absolute values of test vectors. Cauchy–Schwarz for $F\succeq0$ bounds the two-code norm by the maximum one-code norm of $F$. This is at most one by $F\preceq P^{\otimes n}$. At equality take codes with $\Delta=o(n)$. PARTNERS shows the mean row retained on these codes is at least $e^{-\Delta}-e^{-\Omega(n)}$.

Conversely suppose $|C|\le T^n e^{-\delta n}$ for some fixed $\delta>0$ uniformly for large $n$. In the orthonormal Fourier basis each squared coefficient of a unit vector supported on $C$ is at most $|C|/7^n$. At frequencies of weight at most $\rho n$ the total contribution to $F$ is bounded by
$$
 w^n |C|7^{-n}\sum_{j\le\rho n}\binom nj6^j
$$
which decays exponentially for sufficiently small fixed $\rho>0$. At higher weights compare to $P^{\otimes n}$, whose quadratic form equals one on this vector. Each nonconstant surviving factor incurs a ratio at most $1-t(2-2\cos(2\pi/7))/u<1$. The killed frequencies contribute zero. This proves the converse without a hypercontractive estimate or a hypothesized code-size deficit in the forward argument from an operator gap to strictness.

## Why optimizing intermediate sets separately fails

For $x,y\in C$ consider the common-neighbor sum $\sum_{z\in C} H(x,z)H(z,y)$ in the square of the restricted matrix. Relax it to
$$
 B(x,y)=\max_{D\ \mathrm{code}}\sum_{z\in D} H(x,z)H(z,y),
$$
allowing a different $D$ for each pair. Even requiring every chosen middle word to be independent of both endpoints does not help. The row tests enforce this automatically on positive summands.

For fixed $x$, each eligible $z$ uses only five consecutive letters per axis. Each path of five splits into two independent sets by parity. Thus at most $2^n$ product codes partition this box. Intersect a heaviest one with the allowed middle words. Consequently
$$
 B(x,y)\ge 2^{-n}(H^2)(x,y),
$$
where the square on the right uses **all** intermediate words. Each candidate product has at most $3^n$ words.

The ambient row sum of $H$ is $(1-e^{-\Omega(n)})w^n$. Indeed under the normalized row of $F$ the gap probabilities are $(a_t,2c_t,2t)/w$. They satisfy the slope identity since $d+2e=2$ and are strictly inside both count constraints. Independent-coordinate concentration applies. Since $H$ is symmetric with constant row sum, $H^2$ is PSD and its constant mode gives
$$
 \frac1{|C|}\sum_{x,y\in C}B(x,y)
 \ge (1-o(1)) e^{-\Delta}(w/2)^n .
$$
This grows exponentially even for root rates at least $3.25884$, since $\log(w/2)>0.05$. Yet using a common $C$ gives at most one by the operator estimate. This is a quantitative failure of exchanging summation and maximization. For any symmetric translation-invariant screening $0\le H^\prime\le F$ retaining $e^{-o(n)}w^n$ row mass, first discard entries with no two. They cost at most $(w-2t)^n$ per row. Then the same argument replaces $1-o(1)$ by $e^{-o(n)}$ and again enforces independence of the middle words from the two endpoints on each positive triple.

**Decision.** An improvement must use consistency between endpoint pairs. One specific place to look is the cost of assigning middle words to many distinct endpoint pairs when the union of assigned words must remain independent. Bounds for a single pair, even optimal ones using the full gap profile, lose an exponential factor here. This test concerns strictness only. On the pentagon the equality code is a control against inferring strictness just from a loss on pure pairs. The proof uses cycle-specific operators, with no W32.3 complement or Haemers claim.

## Sharing the middle code across one endpoint

In fact optimizing once per **first** endpoint still fails. For each fixed $x$, use the same parity partition on its five-letter box, then select the heaviest class for the weights $H(x,z)\sum_{y\in C}H(z,y)$. This keeps the same factor $2^{-n}$ after summing over $y$. Each positive triple is compatible with both endpoints. We only impose independence within the chosen class, with no compatibility required between a middle word and endpoint words on other triples.

Conversely suppose the middle sets $D_x$ are drawn from a family of $m$ codes. With $C_l$ the first endpoints using $D_l$, the normalized total is bounded by
$$
 |C|^{-1}\sum_l\mathbf1_{C_l}^\top H[C_l,D_l]H[D_l,C]\mathbf1_C
 \le\sum_l\sqrt{|C_l|/|C|}\le\sqrt m.
$$
This uses only the rectangular norm bound. Thus even the preceding relaxed mass at deficit $o(n)$ requires at least $(w/2)^{2n}e^{-o(n)}$ different choices of middle code. This separates a pointwise obstacle from a common assignment. It does not yet force exponential decay at $m=1$.
