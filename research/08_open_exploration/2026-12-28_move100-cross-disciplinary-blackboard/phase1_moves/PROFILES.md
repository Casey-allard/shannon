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
