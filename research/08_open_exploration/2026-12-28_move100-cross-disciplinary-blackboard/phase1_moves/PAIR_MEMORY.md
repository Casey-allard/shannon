# Pricing incompatible histories with pairs of states

[Branch overlap](BRANCH_OVERLAP.md) · [bounded memory](SOFT_CUTS.md) · [G186](../G186.md) · [checks](../checks/pair_memory.py)

The single-step threshold fails even on a resliced product. This time charge the entire recurrent process. Unlike [separated state tables](FLOW_PRICE.md), paths may remain confusable or merge. The result is an exact test for both weighted designs and capacity plus a quantitative memory alternative. No uniform separation from theta is established.

## Check of G185

Slice two copies of the 367 code into the first three symbols of copy one plus the first two of copy two, then the remaining five. Prefix counts factor as two histograms. Raise them to $20/17$ and evaluate the closed energy q of that vector. With $M=367$ the successive normalized cross means are $q/M^{40/17}$ and $M^2$ divided by the first mean. They lie in (515.63,515.64) and (261.20,261.21). The geometric mean is exactly 367.

## Exact transfer

Each state i emits letter a with nonnegative weight $x_i(a)$, $\sum_a x_i(a)^p=1$, then goes to $d(i,a)$ deterministically. Here $0<p\le1$, $1-t=p/(2-p)$. Use ordered state pairs reachable from some diagonal via positive weights and confusable outputs. For $K=I+A(C_7)$ and D supported on K write
$$
 B_D(P)_{ij}=\sum_{a,b} x_i(a)x_j(b)D_{ab}P_{d(i,a),d(j,b)}.
$$
Ignore zero summands. For $\rho=\rho(B_K)$, over all finite machines,
$$
 \boxed{\inf\rho=\exp(-b(t)/(1-t)),\qquad \inf\rho\big|_{p=1}=1/\Theta(C_7).}
$$
Use [the pressure formula](PRODUCT_TRAP.md). At $p=1$ minimize collision on the simplex by merging adjacent masses to the endpoint of smaller external cost. The remaining independent support gives inverse independence number by Cauchy.

Path products from i give a unit p-mass vector on length n words, with closed energy $(B_K^n{\bf1})_{ii}$. Apply the pressure bound and spectral radius formula. Conversely use any unit p-mass block vector with prefix states, ratios of child and parent p-quasi-norms and return to the root after the block. Only same-phase pairs are reachable. Every surviving pair reaches the root pair within one block. The total root return weight in one block is the block energy, giving the reverse bound.

Including all pairs gives the same infimum but requires synchronization. In a period of length $h^2$ fix 0 at positions $0,\ldots,h-1$ and 2 at $h,2h,\ldots,(h-1)h$. Fill remaining slots with as many copies of the fixed block as fit and pad leftovers. The two orders of marker differences cover all nonzero shifts modulo $h^2$, killing unequal phases within one period. Equal phases reset. Overhead vanishes as h grows.

For $\lambda>\rho$ a symmetric entrywise positive price P satisfying $B_K(P)\le\lambda P$ exists by summing $\sum_{j\ge0}\lambda^{-j}B_K^j{\bf1}$. Conversely this inequality implies $\rho\le\lambda$ by iteration. These prices measure future cost.

## Quantitative alternative for actual capacity

Now $p=1$. Put $u=1/(2\cos(\pi/7))$, $D=I+uA$, $T=7/(1+2u)$. Fourier diagonalization gives $D\succeq{\bf1}{\bf1}^\top/T$. Hence $\rho\ge1/T$ by applying the tensor inequality to each word law. Let L be a symmetric left Perron probability law on pairs, $B_K^*L=\rho L$, extended by zero outside the reachable pairs. It exists by nonnegative matrix theory and symmetrization. If a nonnegative PSD matrix $S\le L$ entrywise has mass $m>0$, then for N states and any positive integer k
$$
 \boxed{(T\rho)^k/m\le 1+10^{-6}\quad\Longrightarrow\quad \log N>0.07k.} \tag{1}
$$
Thus with $k=\lfloor\log N/0.07\rfloor+1$ one has $\rho>T^{-1}[m(1+10^{-6})]^{1/k}$. The improvement needs essentially all of L to be retained. No such condition enters the exact formula.

**Proof.** Put $\delta=10^{-6}$, $R=S/m$, $s=R{\bf1}$. Start two copies from R and run independently conditional on their starting states. For $j\le k$ closed survival is at most $\rho^j/m\le(1+\delta)T^{-j}$ by domination. Mean soft weight $D^{\otimes j}$ is at least $T^{-j}$ by positivity of R and of the soft kernel minus the constant kernel in PSD order. Also $R\succeq ss^\top$ by Cauchy. Thus the ordinary output from s has iid soft energy at most $(1+\delta)T^{-k}$ at length k. This bounds collision probability from above, giving Shannon entropy at least $k\log T-\delta$.

Index a matrix by paths (initial state and emitted word) on both sides. Its entries are the initial R entry times both conditional path probabilities times $T^jD^{\otimes j}(w,w')-1$. It is PSD by tensoring and diagonal scaling, with total sum at most $\delta$. Its quadratic form on the indicator of any endpoint event is at most $1+\delta$ by dropping the negative term and summing all nonnegative soft weights. Cauchy with the all-ones vector bounds the difference between ordinary endpoint probability and scaled soft endpoint mass by $\sqrt{\delta(1+\delta)}$. The scaled soft pair mass is entrywise bounded by $(T\rho)^jL/m$. Hence ordinary endpoint probabilities exceed those of the marginal of L by at most $\sqrt{\delta(1+\delta)}+\delta$. Taking all events and using $1-m\le\delta$, the ordinary state law is within $\sqrt{\delta(1+\delta)}+2\delta$ of s in total variation.

Let a be the probability of adjacent **distinct** emissions from R. Then $(1-u)a\le\delta/T$ by the one-step hard minus soft comparison. At each state i remove the smaller endpoint of every edge according to $x_i$, resolving ties consistently. Let $e_i$ be the removed probability. The remaining support has size at most three. With $v_b(i)=\min(x_i(b),x_i(b+1))$,
$$
 a\ge2\sum_b v_b^\top Rv_b\ge2\sum_b(s^\top v_b)^2,\qquad
 \mathbb E_s e_i\le\sqrt{7a/2}<0.0016.
$$
Thus the mean removed probability is below 0.003 at every step. By conditioning on the initial state, deterministic updates, the chain rule and concavity, word entropy is at most
$$
 \log N+k(\log3+h(0.003)+0.003\log(7/3))
$$
with binary entropy h in nats. Comparison proves (1). The checker encloses the numerical slack rationally.

## What follows without a PSD hypothesis on L

There is a PSD pair law R with $B_D^*R=\tau R$, $1/T\le\tau\le\rho$. The soft update preserves PSD by a Gram factorization of D, preserves nonnegativity and reachable support, and has mass at least $1/T$ on the compact convex set of such pair laws. Normalize and apply Brouwer. Compare with the hard transfer for the upper bound.

Choose k as after (1). If $(T\rho)^k\le1+\delta$, the adjacent probability a from this R must exceed $\delta/[T(1-u)]$. Otherwise the same entropy proof gives a contradiction. Here soft mass is $\tau^j$, the normalized soft endpoint is R itself and the assumed small a replaces the hard minus soft comparison. Pairing any positive right price with R gives
$$
 \frac{\mathbb E_R[P_{\rm next}\mid\text{adjacent distinct}]}{\langle R,P\rangle}
 \le\frac{\lambda-\tau}{(1-u)a}\le\frac{T(\lambda-1/T)}{\delta}.
$$
A small gap and modest memory force the newly confusable transitions to go to low future prices on average. This is a necessary condition. No lower bound on those prices is known here.

## Control

On the pentagon take a root, emit i uniformly, then emit $2i$ from state i and reset. On reachable pairs the root return weighs $1/5$, giving $\rho=1/\sqrt5$. The left law normalized by its root entry has intermediate block $(I+A(C_5))/(25\rho)$, indefinite. A dominated PSD block averaged over rotations has diagonal at most one and adjacent entry at most $(\sqrt5-1)/2$ in units of the same factor by the least Fourier mode. Thus one cannot simply declare the left law PSD. Adjacent branches can have vanishing relative price as they never return. On all pairs without the clock guard the out-of-phase class has constant row sum $3/5$, exceeding the reachable radius. The exact transfer includes nonlinear keyed codes by prefix states. Numerical entropy constants are specific to C7, with no claim for W32.3 or Haemers graphs.

## Which transitions can pay back a loss?

[G186](../G186.md) suggested the equivalent stationary dual. On reachable pairs take a stationary law Q with conditional symbol pair probabilities r supported on positive closed transitions. Then
$$
 \log\rho=\max_{Q,r}\{H(a,b\mid i,j)+\mathbb E\log(x_i(a)x_j(b))\}.
$$
Indeed compare r by relative entropy to transition weights multiplied by next price and divided by $\lambda$ times present price. This reference has mass at most one. Stationarity cancels both log prices. Let $\lambda$ decrease to $\rho$. In a strongly connected component attaining the spectral radius, keep only internal edges and use its strictly positive right eigenvector as price. At $\lambda=\rho$ the resulting probabilities sum to one and their stationary law attains equality. This law generally differs from L in (1).

At $p=1$ the score is minus the mean relative entropy of r against the unconditioned independent emissions. For a reset machine of a separated block code, every closed pair cycle from the root must emit identical words. No off-diagonal recurrent flow exists on reachable pairs, even though the one-step adjacency probability may be high. Any proposed universal improvement by adding stationary off-diagonal mass must therefore have a second argument for the diagonal component itself.

For comparison, an all-pairs **completely positive** price $P=\sum_l v_lv_l^\top$ with $v_l\ge0$ forces $\lambda\ge1/3$ at $p=1$. Minimize $z^\top Pz$ over probability vectors. For each l apply the one-letter collision bound to weights $\sum_i z_i x_i(a)v_l(d(i,a))$. Summing yields $z^\top B_K(P)z\ge y^\top Py/3$ for the successor law y. Minimality and price positivity finish. This argument needs price inequalities on all pairs. Restricting prices to be PSD is also unsafe. On the pentagon example, for **all in-phase pairs**, averaging a PSD price over rotations and scaling its intermediate block by $\lambda/P_{00}$ gives diagonal d, gap-one e and gap-two f with $f\ge1$, $e\ge0$. The constant root is indexed separately. Fourier positivity gives $d+e/\phi\ge\phi f$ for $\phi=(1+\sqrt5)/2$, and the root gives $5\lambda^2\ge d+2e\ge\phi$. This already exceeds the unrestricted in-phase value. The right-price restriction and the left-law condition (1) are different.
