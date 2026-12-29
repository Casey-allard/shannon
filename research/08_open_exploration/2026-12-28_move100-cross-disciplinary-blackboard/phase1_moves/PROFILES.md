# Finite input dimension at fixed output length

The [mixed-kernel dual](HARDENING.md#changing-the-labels) quantifies over every input dimension $m$. The paired Gram argument there used identical symbols. Here we remove repetitions of **sets** of possible symbols despite arbitrary correlations within fibers.

Use $3\le r<7/2$, $D=aI+bA(C_7)$ with $a+b=2$, $a+2b=7/r$. Allow occurrences $(x,z)$ of an input of length $m$ with a label of length $j$. Confusable labels require confusable inputs. Test for every nonnegative mass vector
$$
 E(p)=\sum_{(x,z),(y,w)}p(x,z)p(y,w)D^{\otimes m}(x,y)Q^{\otimes j}(z,w)\ge r^{-j}(\sum p)^2.
$$

**Theorem.** Validity for deterministic labels in every input dimension is equivalent to validity allowing multiple labels per input through dimension $3^{7^j-1}$, including zero. This finite bound is large and gives no bound on $j$.

### Multiple labels are legitimate

Assign each used label a distinct string of $q$ parity bits. Append $q$ length-$d$ binary blocks to each input, uniform subject to the assigned parities. The label becomes deterministic and every pair of appended strings is confusable. The expected extra factor per block between independent draws is $1\pm(a-1)^d$ by the binary eigenvalues $2,2(a-1)$, with plus for equal parities. For fixed $q$ the product converges uniformly to one. Every strict violation therefore yields a deterministic one. The converse is inclusion.

### Removing two coordinates

For each input coordinate record its projection at each used label. This is a singleton or an edge. Record $i$ for either $\{i\}$ or $\{i,i+1\}$ in cyclic order. Call this map its profile. If two coordinates have the same profile, their ordered symbol pairs over any two confusable labels all lie together in some $\{i,i+1\}^2$. For equal profile values this is immediate. For distinct values orient them as $i,i+1$. The second label must use singleton $i+1$ in both coordinates since $i+2$ would conflict with $i$ at the first.

Construct nonnegative random multipliers $W_{xy}$ on the seven squares, with mean one and joint moments within each square
$$
 \mathbb E W_{xy}W_{x'y'}=D(x,x')D(y,y').
$$
The diagonal corners must agree across squares. Set $L=(a^2-b^2)/(1-b^2)=4/(1+b)\in[3,4]$. With probability $b^2$ set all $U_i=W_{ii}=1$. Otherwise choose a uniform cyclic translate of $\{0,2,4\}$ and retain each member with probability $7/(3L)$. Set $U_i=L$ on retained symbols and zero elsewhere. Thus
$$
 \mathbb E U_i=1,\quad \mathbb E U_i^2=a^2,\quad \mathbb E U_iU_{i+1}=b^2.
$$
Adjacent symbols cannot both be retained, so $S=4-U_i-U_{i+1}\ge0$. Split $S$ between the two off-diagonal cells of that square. With probability $2b^2/(a^2+b^2)$ split equally, otherwise give everything to a uniformly chosen one. Since
$$
 \mathbb E S=2,\quad \mathbb E S^2=2(a^2+b^2),\quad \mathbb E U_i S=2ab,
$$
each cell has mean one, second moment $a^2$, cross moment $b^2$ with the other new cell and $ab$ with either endpoint. The splits can be made independently given the diagonal since each off-diagonal cell belongs to only one square.

Multiply each occurrence mass by the multiplier on its two symbols, delete those coordinates and pool identical occurrences. The resulting energy averages to the original energy because only confusable labels matter. Total mass averages to the original mass. By Jensen a strict violation persists for some realization in dimension $m-2$.

### Counting and decision

In a violation of least dimension, rotate each input coordinate independently within each connected component of the used label graph. This preserves energy and constraints. With $N$ used labels and $s$ components choose a rooted spanning forest and normalize each profile to zero at every root. Along tree edges values change by $0,1,-1$. At most $3^{N-s}$ distinct profiles remain, proving the claim. The independent reviewer checked the moments and supplied this count.

More finely partition used labels into $t$ cliques by products of the four parts $01,23,45,6$. Traverse a spanning forest of the contracted graph. A first label in each new block has at most three choices from the parent edge or one by rotation at a root. In a block of size $l$ all values lie in an edge through the first, giving at most $2^l-1$ choices after it is fixed. Thus another bound is $3^{t-s}\prod_B(2^{|B|}-1)$ with $t\le4^j$.

For algebraic $r$ enumerate admissible supports in the resulting finite dimensions. At a minimum on the unit simplex, on the positive support the energy matrix times the mass vector is constant by varying mass between each pair. This constant is the energy. Hence a violation exists exactly when some support admits positive masses of sum one solving that linear system with constant below $r^{-j}$. No invertibility is needed.

At $r=7/2$ parity padding need not converge. Instead sum over all $7^j$ products of output edges. On each, the input lies in a clique so the energy dominates the squared mass. Each occurrence is covered $2^j$ times, each confusable pair at most that often and separated pairs never. Cauchy gives the claimed $(2/7)^j$ bound for unit mass.

## What quantity does this finite test compute?

For a nonempty finite graph $G$ use its vertices as labels, confusable for equality or adjacency. Let $F_r(G)$ be the reciprocal minimum of $E$ over unit mass laws with arbitrary input lengths. The preceding profile reduction works verbatim, replacing $7^j$ by the number of vertices. Thus a minimum exists. It is positive since each single label costs at least its squared mass. We have
$$
 \alpha(G)\le F_r(G)\le \overline\chi_f(G).
$$
Use zero input length for the lower bound. For the upper bound every clique costs at least its squared mass internally. To justify the fractional cover bound without overcounting, let $K$ be the energy matrix on an optimal positive support. It is PSD there. Indeed its restriction to zero-sum variations is PSD by second variation, and $Kp=E(p)\mathbf1$ handles the remaining direction. For a clique with restricted mass vector $v$ one has $v^\top Kv\le v^\top Kp=E(p)\|v\|_1$ by entrywise nonnegativity, hence its mass is at most $E(p)$. Sum with the fractional cover. This last argument only needs stationarity.

The quantity is monotone for separation-preserving maps since relabeling can only remove tested pairs. It adds on disjoint unions by optimizing the component masses, padding shorter inputs with independent uniform edge symbols at energy one. It is supermultiplicative under strong product by independent laws.

If $G$ has no induced cycle of length at least seven, then $F_r(G)=\alpha(G)$. Indeed on the used labels select one representative each. Every closed walk splits by chords and repeated vertices into backtracks and induced cycles of length at most six. In each input coordinate the total signed increment thus vanishes, as it is a multiple of seven on every cycle. Other occurrences attach by triangles as in the [full-range proof](HARDENING.md#a-complete-test-for-full-label-range). Fold all inputs to binary and expand the nonnegative factors. For each reweighted label law use Motzkin–Straus. The sum of squared masses is at least one by the cube minimum.

In particular $F_r(C_5)=F_r(\overline{C_7})=2$. Yet $F_r(C_7)=r$ by the one-letter result (use the uniform identity for attainment). The diagonal in $C_7\boxtimes\overline{C_7}$ gives at least seven, strictly greater than $2r$. This rules out treating $F_r$ itself as a spectral point. The actual objective of the dual test is narrower, namely multiplicativity on powers of $C_7$ alone. No analogous claim is used on the pentagon, its keyed codes, or G27.

## A necessary law for a better assignment

At an optimum of least dimension on a fixed graph, normalize
$$
 \mu_{uv}=p_u K_{uv}p_v/E(p).
$$
It is a symmetric coupling with marginal $p$ by stationarity, and is PSD by the second variation. On positive occurrences assign any symbols $h_u$ such that confusable labels have equal or adjacent symbols. Appending this coordinate multiplies energy by $a-(a-b)\Pr_\mu(h_u\ne h_v)$. Therefore every such assignment cuts at most half the mass. Conversely removing an existing coordinate $i$ multiplies energy by
$$
 (1-P_i)/a+P_i/b,\qquad P_i=\Pr_\mu(x_{ui}\ne x_{vi}).
$$
This must strictly exceed one by minimality of dimension. Hence $b/2<P_i\le1/2$. Each coordinate must also have a nonbipartite changed-edge graph, since otherwise it folds to a binary factor and can be removed by the same averaging argument as above.

More precisely, after dividing the coupling entries by the existing $D$ factor in coordinate $i$, the current assignment maximizes the cut weight of this new measure among **all** permitted symbol assignments. Otherwise its replacement lowers energy at the same masses. These are necessary tests only. The upper cut bound alone does not distinguish the uniform diagonal on $C_7$ from an ordinary independent set.

### Opposite pressure on the output

Suppose $j$ is the first output length violating the inequality on $C_7$ powers. At any violating unit law with energy $E$, let $\mu$ be the same normalized pair law, without requiring stationarity. For every nonempty subset $S$ of output positions and any subset $I$ of input coordinates,
$$
 \mathbb E_\mu\left[2^{-d_S(z,w)}\prod_{i\in I}D(x_i,y_i)^{-1}\right]
 \ge \frac{(2r/7)^{|S|}}{E r^j}.
$$
The inverse is only evaluated on positive pairs. Delete the inputs in $I$ and restrict the output on $S$ to a product of edges. Erase $S$ on that restriction. Confusable surviving labels were confusable before erasure, so the shorter problem applies to the whole restricted mass. Sum over edge products. A tested pair is counted $2^{|S|-d_S}$ times, while the sum of squared masses is at least $4^{|S|}/7^{|S|}$ by Cauchy. This proves the inequality, including when all labels are erased by the clique minimum.

In particular every output coordinate changes with probability strictly below $2-4r/7=2b/(a+2b)$ on tested pairs. The uniform identity law at equality attains that value and makes the empty-$I$ bound exact on every subset. Thus potential improvements have to shift the output pair law while the previous argument forces each indispensable input coordinate to change with probability above $b/2$. There is no proved coupling of these two budgets.

### Global replacement pressure at a first failure

Take an optimal violating law at that first length, using the finite reduction. For any selection of its occurrences mapped to $t<j$ new letters such that confusable new outputs still imply confusable **old outputs**, the mass $w$ selected obeys
$$
 w\le E r^t<r^{t-j}.
$$
Under this hypothesis the new energy is at most the selected principal energy, at most $w E$ by stationarity. It is at least $w^2r^{-t}$ by first failure, proving the bound.

In particular every cylinder specifying a product of edges on $s>0$ positions has mass below $r^{-s}$ by erasing those positions. Each single symbol has marginal mass above $1-3/r$ since the other six split into three edges. More generally the supported projection on any $s$ positions must have fractional clique cover strictly larger than $r^s$. This deduction uses the actual optimal law. It need not hold on an arbitrary violating assignment.

For example if one tuple is absent from the projection its fractional cover costs at most $(7^s-1)/2^s$. Starting from weight $2^{-s}$ on every product of edges, subtract $2^{-s}$ times the product sign vector having signs $+,-,+,-,+,-,+$ around the incident edge list beginning with the edge from each missing symbol to its successor. The incident sign sum is two at that symbol and zero elsewhere. The correction thus removes coverage only at the missing tuple, preserves nonnegativity and reduces cost by $2^{-s}$. Hence $(2r)^j\ge7^j-1$ forces full range at a first failure. In that case any ordinary independent set, being proper, has size at most $(7^j-1)/2^j\le r^j$ by this cover. The shorter bounds hold by first failure. The full-range proof therefore rules out a failure here too.
