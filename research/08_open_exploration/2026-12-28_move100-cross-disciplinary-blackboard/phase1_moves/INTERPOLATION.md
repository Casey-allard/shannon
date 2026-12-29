# Exponential loss for arbitrary physical selections

**B162.** On the sequence selected in [B160](LINEAR_REPAIR.md) there is a constant $\kappa>0$ such that eventually every independent set in the physical conflict graph has size at most
$$7^{3m}\exp(-\kappa m).$$
Neither selecting inputs at subexponential loss nor appending $o(m)$ letters can repair these maps. This redirects [B131](POOLS.md). It gives no upper improvement for arbitrary seven-cycle codes or even every wiring.

B160 and [B161](POLARIZATION.md) sought a collision for a prescribed measurement family. Drop that assumption. We use only the **zero patches** of B160, without switches, matroid matching, additive bases or tensor rank. The [Step 21 characteristic-seven filtration](../../../06_socratic_steps/socratic_step21_breakthrough/char7_d1/README.md) concerned a different graph and rank target. Here any exponential saving relative to the full physical space suffices.

## Closure

Fix the [tree sequence](FLEXIBLE.md), a sufficiently large fixed odd $D$, and a missed difference $x$ with bad set $B$ of size at most $b_Dm$. Use $L_0,\eta,\tau_\eta,\delta_*$ from [the closure estimate](LINEAR_REPAIR.md#closing-a-set-of-boards). A row is touched if it meets the marked boards. Close by completing twice-hit triples and adding outside paths between distinct touched rows as there.

At termination **every** simple incidence path with distinct touched endpoint rows and at most $L_0$ boards has all its boards marked. Split at each intermediate touched row. A segment containing a marked board consists of that board between two touched rows. Every remaining segment would trigger the path rule. Conversely this stronger condition implies the original one. It is preserved by intersection since rows touched in an intersection are touched in each member. Triple completion also has this property. Hence there is a least closed superset $\mathrm{cl}(S)$, obtained by the original operations since the stronger condition forces every addition in every closed superset.

Choose $D$ then $s>0$ so that
$$4(L_0+1)(b_D+s)<\min(\tau_\eta/2,\delta_*11^{-5(D+2)}).$$
This is possible by the doubly exponential bad fraction and exponential costs in B160. Every $C_F=\mathrm{cl}(B\cup F)$ with $|F|\le sm$ has at most $4(L_0+1)(b_D+s)m$ boards.

## One local rule for all patches

For each closed $U$ containing $B$, set boards in $U$ to zero. On each partially touched row exactly one board belongs to $U$. At each outside neighbor choose the depth-$D$ message witness sending port zero toward that row with leaves fixed to $x$. **Preselect once** a witness for every good directed board and parent row, independently of $U$. Leave all other boards as in $x$.

These witnesses coexist. A branch reentering $U$ through another touched row or intersecting a branch from a different touched row would connect distinct touched rows within $L_0$ through outside boards. The path condition forbids this. Returns to the same row and intersections within its tree violate growing girth. Every changed interior board has its rows covered, the frontier stays fixed, and all touched rows sum to zero. Thus $x(U)$ is feasible. For $U=C_F$ as above it is nonzero by distance, since at most $11^{5(D+2)}|U|<\delta_*m$ boards change. For the full board set $M$, $x(M)=0$.

The value at a board depends only on membership bits of $U$ within $D+3$ board steps. All possible overwrites come from branches of partially touched rows in that radius, whose status and choice of outside root are local. Their witnesses were fixed in advance. This concerns membership **after closure**. Computing closure itself need not be local.

## Interpolation at the missing point

Put $R=11^{D+4}$ and $h=\lfloor sm/R\rfloor$. Over any field let $P$ be a sum of functions each reading at most $h$ physical boards. If it vanishes on all nonzero missed differences, then $P(0)=0$.

Each term evaluated at $x(U)$ reads at most $Rh$ membership bits. Extend the local truth table arbitrarily on unattained patterns and expand as a multilinear polynomial in these bits. Its monomials are $1_{F\subseteq U}$, $|F|\le sm$. For our closed sets these equal $1_{C_F\subseteq U}$. Grouping equal closures gives
$$P(x(U))=\sum_{C\in\mathcal C,\ C\subseteq U} a_C,\qquad
\mathcal C=\{C_F: |F|\le sm\}.$$
Evaluate at each $U\in\mathcal C$ in increasing cardinality. Every left side is zero, forcing every $a_C=0$. Now take $U=M$. In particular over $\mathbb F_7$ every nonempty fiber of polynomials of summed degree at most $h/6$ contains a conflict. Translate a point of the fiber to zero and use the product of one minus each discrepancy to the sixth power.

## Two proofs of exponential loss

Let $X=\mathbb F_7^{3m}$ and $N=7^{3m}$. Functions on $X$ have the reduced monomial basis with individual degrees zero through six. Put $q=\lfloor 9m+h/2\rfloor$. The space of degree at most $q$ has codimension
$$b=N\Pr(S>q),\qquad S=\sum_{i=1}^{3m} U_i,$$
with independent uniforms on $\{0,\ldots,6\}$. Its mean degree is $9m$, so $b/N\le\exp(-h^2/(216m))$ by Hoeffding.

If $|I|>2b$, functions of degree at most $q$ supported on $I$ form a space of dimension greater than $|I|/2$. The coordinate pairing on $\mathbb F_7^I$ is nondegenerate, so two such functions $f,g$ have nonzero pairing. Then
$$P(d)=\sum_{z\in X}f(z)g(z+d)$$
is nonzero at zero and vanishes on missed differences if $I$ is independent. But summation kills every monomial unless every $z_i$ has positive exponent divisible by six, consuming at least $18m$ degrees. Thus $\deg P\le 2q-18m\le h$, contradicting interpolation. Hence $|I|\le2b$.

Equivalently interpolation implies by linear duality that evaluation at zero on the test space is a linear combination of evaluations at missed differences. Subtract that combination from the unit in $\mathbb F_7[X]$. Under $e_d\mapsto\prod_i(1+t_i)^{d_i}$ this algebra is the truncated polynomial ring with $t_i^7=0$ (the coordinate generators minus one give the inverse). Every coefficient through degree $h$ vanishes since the binomial products read at most $h$ boards. Multiplication increases degree by at least $h+1$. Inputs below degree $18m-q$ number $b$ by reflection, and all other images lie above $q$, of dimension $b$. The resulting matrix has rank at most $2b$ and restricts to the identity on $I$. This also bounds independent sets in strong powers by tensoring.

**Checks and limits.** Independent Codex review checked closure, patches, triangular inversion and the group algebra proof. No formalization is claimed. Perfect pentagon and nonlinear keyed-flat codes lack the starting nonzero difference. W32.3 and G27 supply no such family of local patches by the hypotheses alone. The argument survives arbitrary selection and sublinear padding since some padding fiber would have size at least $N7^{-o(m)}$ on a selection of size $Ne^{-o(m)}$. A different encoder needs its own interpolation proof.

## Exponentially rare exceptions in the full random ensemble

The deterministic conclusion amplifies. For the original [B131 independent permutations and signs](POOLS.md#wiring-and-sizes), before any selection, there exist $a,c>0$ such that
$$\Pr(\alpha_{\rm phys}>7^{3m}e^{-am})\le e^{-cm}.$$

First the proof above succeeds with probability bounded below. We need only fixed $D$ and fixed girth large enough for its branch geometry and the sampling argument. [B131](POOLS.md#girth-and-the-actual-number-of-collisions) gives positive probability uniformly for this fixed girth and high probability for the two fixed expansion requirements including distance. [Tree transfer](FLEXIBLE.md#transfer-to-a-selected-sequence) bounds expected bad mass on the intersection exponentially, while every realization there has off-zero mass at least $T^{3(\rho-5/3)}-1>0$. Hence a suitable $x$ exists except on a vanishing part of that event. All constants in interpolation are fixed there.

Now $Y=\log(N/\alpha_{\rm phys})$ changes by at most $j\log7$ on replacing any $j$ output rows. Keep the largest fiber of the old values on those rows in an old independent set. Every distinction survives on unchanged positions. Reverse roles for the other inequality. Reveal the at most $5m$ permutation images and $5m$ signs one at a time. Conditional completions for two possible next images couple by a transposition changing at most two rows, and a sign changes one. Thus the conditional expectation martingale has increments bounded by $2\log7$. Azuma gives exponentially small tails on either side at every fixed linear deviation. Since $Y\ge\kappa m$ with probability bounded below, eventually $\mathbb EY\ge\kappa m/2$. Take $a=\kappa/4$.

Consequently even conditioning on an event of probability $e^{-o(m)}$, searching a subexponential list of such samples, or changing $o(m)$ output rows adaptively cannot typically restore equality. An adversarial choice among exponentially rare maps remains possible.

## Consequence for unrestricted codes

Fix any encoder $F$ satisfying the exponential conclusion with exponent $a$, and write a word as $(x,y,z)$ on $3m,k,j$ positions respectively. For an arbitrary separated code $C$ in these coordinates and every syndrome $b$,
$$
|{(x,y,z)in C:y-F(x)=b}|le (7/2)^j7^{3m}e^{-am}.
$$
Indeed choose a uniform translate of the binary cube on the last $j$ positions. Among retained words of one syndrome, all distinctions must survive in the first two blocks. Translation by $b$ preserves separation in the output. The surviving inputs thus form an independent set, and expected retention is $(2/7)^j$.

Since $7^{3m}=T^{3m+k+O(1)}$, if $j=O(m)$ and $|C|=T^{3m+k+j}e^{-o(m)}$, the syndrome of a uniform codeword has min-entropy at least
$$am-jlog(7/(2T))-o(m)$$
in nats. The estimate holds for every ordering of the coordinates and every coordinatewise cycle symmetry, even chosen after seeing $C$. It permits an arbitrary nonlinear encoder on the code side. In particular, at $j=o(m)$ no subexponential menu of corrections with subexponential image can work. A linear correction of rank $o(m)$ is included even if it changes every row. The same holds for a correction within $o(m)$ output positions of such a menu per word, by the subexponential volume of each Hamming ball. This is a necessary dispersion condition. No general upper estimate on syndrome entropy follows.
