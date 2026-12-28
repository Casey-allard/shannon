# A common PSD matrix on the assigned edges of each axis

The [balance identity](BALANCE_COMPONENTS.md) tests scalar corrections that sum to zero on each assigned edge. We now let a new Gram matrix cancel the error. This gives a dual certificate on **each actual assignment**, with all seven slices coupled. A symmetric correction using a vertex cover first led to a weaker matching bound. Independent review suggested the signed contraction formulation and the sparse deletion argument below.

Fix an assignment as in [ALLOCATION](ALLOCATION.md), and a set $J$ of $k$ axes. For each $i$ let $E_i$ be its assigned pairs. A matrix $X_i$ is feasible if it is positive semidefinite with unit diagonal and zero off-diagonal except on $E_i$. Its off-diagonal entries may have either sign. Define
$$
 D_i=\min_{X_i}\sum_x\sum_{b:\ d(x_i,b)\ge 2}
 \left|R_{x_i b}-\sum_{y:\ y_i=b}X_i(x,y)\right|.
$$
Then for any $0<\delta\le1/4$,
$$
 \boxed{\displaystyle
 \frac{2\delta}{\sqrt T}\sum_{i\in J}D_i
 \le M\Delta+4C_0\delta^2 kM .} \tag{1}
$$
Here $C_0=2+1/\lambda_0$ from BALANCE_COMPONENTS. In particular $\sum_{i\in J} D_i=O(M\sqrt{k\Delta})$ by optimization when $\Delta/k$ is small, and by the identity matrices when it is large. For $\Delta=0$ take $\delta$ down to zero.

## Corrections and duality

Fix one axis, suppress its index and write $a=x_i$, $b=y_i$. Choose scalars $|t_{xb}|\le1$ for the four possible opposite letters of each $x$. Let $G\succeq0$ be indexed by words, with
$$
 G_{xy}=-t_{xb}-t_{ya}\quad(\{x,y\}\in E_i).
$$
Writing $z_x$ for vectors with Gram $G$ and $d_x=\sum_b t_{xb} d_{ab}$ in the dual basis of BALANCE_COMPONENTS, use the local vector
$$
 \left(v_a\otimes h+\delta d_x\otimes v_a\right)
   \ \oplus\ \sqrt{\delta/\sqrt T}\ z_x
$$
normalized to unit length, extending the handle by zero. On each assigned edge the inner product is zero by the constraint on $G$. Relative to $1/T$ the log of the local squared overlap is at least
$$
 \frac{\delta}{\sqrt T}\left(2\sum_b R_{ab} t_{xb}-G_{xx}\right)
 - C_0\delta^2\sum_b t_{xb}^2.
$$
Indeed $|\delta\langle h,d_x\rangle|\le2\delta$ as before. Use $\log(1+s)\le s$ on the denominator, which requires no bound on correction diagonals.

The maximum of $2\sum_{x,b} R_{x_i b}t_{xb}-\operatorname{tr}G$ under these constraints is $2D_i$. To see this subtract the edge equations times $2W_{xy}$ from the objective, with $W$ symmetric, supported on assigned edges, zero diagonal. Supremum over $G\succeq0$ is finite precisely when $I+W\succeq0$. Supremum over the scalar box then gives twice the sum of absolute deviations defining $D_i$ at $X_i=I+W$. Finite-dimensional SDP strong duality applies since $t=0,G=I$ is strictly feasible and the primal is bounded above. Applying the optimal corrections on $J$ and using $v_a$ elsewhere makes the full word tensors orthonormal. The uniform mean of the sum of log gains is at most $\Delta$ by Bessel and Jensen, proving (1).

## Surviving deletions with small individual entries

Suppose $k\to\infty$, $\Delta=o(k)$. Across the $k$ assigned graphs delete arbitrarily $E\le Mk e^{o(k)}$ edges in total. There are feasible matrices on the remaining edges with total deviation $o(kM)$ and with all off-diagonal entries bounded in absolute value by $p$, where $p$ may be taken smaller than the reciprocal of any prescribed $e^{o(k)}$ factor.

Choose $p$ with $\log(1/p)=o(k)$ and $pE/M=o(1)$, satisfying the extra entry requirement. Thin the words independently with probability $p$ and discard both endpoints of each deleted edge surviving the thinning. The cleaned size $m$ has mean $\bar m=(1-o(1))pM$ by counting surviving edges. Inherit the assignment on the cleaned code. By (1), Cauchy–Schwarz and concavity,
$$
 \mathbb E\sum_{i\in J} D_i^{\rm clean}\le
 O\left(\bar m\sqrt{k\log(T^n/\bar m)}\right)=o(kpM).
$$
Here use $\mathbb E[m\log(T^n/m)]\le\bar m\log(T^n/\bar m)$ and take zero cost on empty outcomes. Average the cleaned optimal matrices extended by zero, dividing by $p$. The resulting PSD matrices have diagonals at most one, with total diagonal deficit $o(M)$ per axis. Top up the diagonal to one. The lost target row sums contribute only $o(kM)$ to the deviation by the diagonal deficit. Each off-diagonal entry has magnitude at most $p^2/p=p$ since both endpoints must have survived and any correlation entry has magnitude at most one.

## A matching bound with no positivity assumption on the entries

Fix one separated letter pair on an axis. On these two slices the feasible matrix is $I+W$ with $W$ supported across the bipartition. The spectrum of $W$ is symmetric about zero, so $\|W\|\le1$. Let $s$ be the number of vertices in the slices, $r=R_{ab}$ and $e=\|W\mathbf1-r\mathbf1\|_1$. For a vertex cover of size $m$, let $f$ indicate the uncovered vertices, $q=1-m/s$ for $s>0$. Then $f^\top W f=0$. Expand at $f=q\mathbf1+g$ with $\|g\|^2=sq(1-q)$, $\sum g=0$, $\|g\|_\infty\le1$. Thus
$$
 0\ge q^2rs-sq(1-q)-3qe,\qquad
 m\ge\frac{rs-3e}{1+r}.
$$
The bound also holds at $q=0$ or $s=0$. By bipartite matching duality it holds for the maximum number of disjoint edges. Summing over the seven pairs of each gap, the sum of $s$ is $2M$ for each gap and axis. Without deletions we get
$$
 \sum_{i\in J}\sum_{\{a,b\}} \operatorname{match}(E_i[a,b])
 \ge \kappa kM-O(M\sqrt{k\Delta}),\qquad
 \kappa=\frac{2R_{02}}{1+R_{02}}+\frac{2R_{03}}{1+R_{03}}>1.41 .
$$
The same leading coefficient survives the stated deletions. Matchings here are separate for each letter pair. A word may participate four times per axis.

## A covering target

At word $x$ a mark $(i,b)$ covers its pairs with words having $b$ at $i$, provided the letters are separated. Use a prescribed block $J$ and require coverage only for pairs with **every** separation in $J$. The minimum total marks equals the minimum sum of the matching numbers above over assignments that use the exterior whenever possible. Indeed covers on the assigned graphs cover every required pair. Conversely assign each required pair to an axis where one of its covering marks works. The marks then give vertex covers of those graphs.

This is a lower bound on the cost of covering the pairs, even allowing $Mk e^{o(k)}$ uncovered pairs when $\Delta=o(k)$. The trivial upper bound is $2kM$ by always marking the two positive gaps. A universal cheaper covering construction below $\kappa$ by a fixed margin on some linear block of optimizers would imply strictness. Such a construction has **not** been established. Test its feasibility on product codes and across overlapping blocks before attempting a general proof. The pentagon gives one positive gap and $\kappa=2u_5/(1+u_5)<1$ with $u_5=1/(2\cos(\pi/5))$, consistent with its exact codes. No graph invariant or multiplicativity beyond the explicit orthogonal representations is needed.
