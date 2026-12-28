# Exact size with localized mixed pairs forbidden

Write $A_m=\alpha(C_7^{\boxtimes m})$, with $A_0=1$. Fix $J\subseteq[n]$ of size $k$. For a classical code $C$, join two words in $G_J(C)$ if they have at least one Lee distance one, at least one distance two, no distance three, and **every** distance two is in $J$. Ones can occur anywhere. The graph is the one in [Move 96](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#localizing-all-two-step-differences).

**Theorem.**
$$\max_{C\text{ a code}}\alpha(G_J(C))=3^k A_{n-k}.$$
This maximizes over the ambient code. A prescribed code can have a much smaller avoiding subset.

## A neighborhood inequality

Write $N(F)=F+\{-1,0,1\}^d$ in $\mathbb Z_7^d$. For any code $F$ avoiding mixed pairs in all $d$ coordinates,
$$|N(F)|\ge (7/3)^d |F|.$$
Induct from dimension zero, including the empty family. Let $F_i$ be the tails with first letter $i$. For each tail observer $z$ put $I_z=\{i:z\in N(F_i)\}$. If two adjacent letters occur, choose a witnessing word for each. The tails have all distances at most two because they share an observer. Without a two the words are confusable. With a two the words are mixed. Both are impossible. Thus $I_z$ is independent in the cycle.

For independent letter sets of sizes $0,1,2,3$, the minimum neighborhood sizes are $0,3,5,7$. In the last case the cyclic gaps are $2,2,3$. Consequently
$$|N(F)|=\sum_z |N(I_z)|\ge(7/3)\sum_i |N(F_i)|\ge (7/3)^d |F|.$$
The induction applies since each exact first-letter fiber inherits both requirements.

## Double counting and sharpness

Let $S$ be independent in $G_J(C)$. Group its words by their complementary word $y$, with $J$-fiber $F_y$. Each $F_y$ satisfies the neighborhood inequality. If distinct $y,y'$ are confusable, then $N(F_y)$ and $N(F_{y'})$ are disjoint. Indeed, a common observer would leave no three-step difference. Classical independence requires a two in $J$, while distinct confusable tails supply a one outside $J$, a forbidden edge. Thus for each $z$ the set of $y$ with $z\in N(F_y)$ has size at most $A_{n-k}$. Counting incidences yields
$$(7/3)^k|S|\le\sum_y |N(F_y)|\le 7^k A_{n-k}.$$
Take $\{0,2,4\}^k$ on $J$ times an optimal complementary code for equality. Different complementary words already have a two outside $J$ or a three. Identical complementary words cannot introduce a one.

The [Stage 26 visible-partner graph](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle5_collective/VISIBLE_PARTNERS.md) also forbids pure two-step contacts. Keeping those contacts here requires the extra within-fiber expansion argument. B51's pair statistics do not furnish these simultaneous observer sets.

## Decision on the original extraction target

Take **any** optimizer $C$ in dimension $n$. The product lower bound $A_n\ge A_k A_{n-k}$ implies for **every** choice of block
$$\frac{\alpha(G_J(C))}{|C|}\le\frac{3^k}{A_k}.$$
Already $A_k\ge 33^{\lfloor k/3\rfloor}3^{k\bmod 3}$ suffices. The per-coordinate cost is asymptotically at least $\log(33/27)/3>\log(t/R)$, where $t=\vartheta(C_7)$ and $R$ is the Move 96 constant. The strict comparison even follows from $t<10/3$ and $R>3.17$.

For any proposed rate threshold below the true capacity, optimizers eventually exceed that threshold. No choice of a linear block can then give the requested retention $\exp[-(\log(t/R)-\eta)k]$ with fixed $\eta>0$. A threshold at or above capacity makes that statement vacuous. The implication to strictness in Move 96 is logically valid. Its premise cannot provide a nonvacuous extraction theorem. Replacing $R$ by $3$ changes the target to one that already requires a capacity gap on optimizers. Neither calculation determines the unrestricted capacity.

## Independent product check

The 367-word code $B$ admits disjoint matchings of sizes $155,179,171,180,180$ in its five respective singleton graphs. For any $J$ in $B^m$, select one marked axis in every touched block. Partition $B$ there into matched pairs and remaining singletons. Use singletons elsewhere. Product cells are cliques in $G_J$ since any differing block provides both a one and a selected two, with no three anywhere. Hence the fraction retained is at most $(212/367)^{k/5}$. This refutes rate-free extraction even for arbitrary adaptive block choice. The optimizer proof above removes this construction's rate restriction.

## Controls and scope

Run `python3 -B -W error checks/verify_avoidance.py` in this directory. It checks the one-letter cases, the two squares by exhaustive search, the nonlinear keyed pentagon fourth power for each block, the matching witnesses and strict rational comparisons. On the pentagon the analogous formula is $2^k\alpha(C_5^{\boxtimes(n-k)})$, using neighborhood sizes $0,3,5$. It allows the full unrestricted pentagon rate. This argument uses cycle geometry. It proposes no multiplicative functional subject to W32.3 and no universal bound for the Haemers graph. The [existing controls](../2026-12-27_move96-tilted-activity/README.md#7-interpretation-and-controls) retain those distinctions. These are deterministic inequalities, with no empirical inference from a random null.
