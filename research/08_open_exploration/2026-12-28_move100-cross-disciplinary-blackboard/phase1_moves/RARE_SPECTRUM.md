# Vanishing entropy can hide exponentially many large modes

The [G173 pentagon control](../G173.md) needs just a constant adjustment of scale. Here **every** subexponential adjustment fails on one heptagon support. Unlike the [independent-label control](SCHEDULE_COUNT.md), we solve the soft support equations exactly and keep a positive definite restricted Hessian. We test the missing global hypothesis by checking the potential outside the support.

Fix $u=1/(2\cos(\pi/7))$. Choose either
* $s=3/5$ and $R=3.1$, or
* $s=u+1/n$ and $R=T e^{-1/\sqrt n}$ with $T=7/(1+2u)$.

For all sufficiently large n there are weights of mass $(1+o(1))R^n$ with $K_s w=1$ on the positive support, uniquely minimizing the soft simplex energy on that face after normalization. The **total** entropy excess tends to zero. Nevertheless the hard matrix has $e^{\Omega(n)}$ eigenvalues each at least $e^{\Omega(n)}$. This does not assume equality or strictness.

## Soft rows

Take each of the $7^n$ words independently with probability $(R/7)^n$. Write
$$
 \epsilon=[R(1+2s)/7]^n=o(1),\qquad D=(3R/7)^n.
$$
Here D grows exponentially and $\epsilon$ decays at least as fast as $e^{-\Omega(\sqrt n)}$. The count is $(1+o(1))R^n$. The expected total off-diagonal soft mass is at most $R^n\epsilon$. By Markov we can require at most $R^n\epsilon^{2/3}$. Remove every selected row with off-diagonal soft sum above $\epsilon^{1/3}$, costing at most $R^n\epsilon^{1/3}$ vertices.

On the remainder the restricted matrix is $I+E$ with $\|E\|_\infty\le\epsilon^{1/3}$ in row norm. It is positive definite by symmetry. The Neumann series gives $w=(I+E)^{-1}\mathbf1=\mathbf1+O(\epsilon^{1/3})$ entrywise, positive and at most one by the equation. Normalizing w yields the unique face minimum and average $-\log w_x=O(\epsilon^{1/3})$. The mean over **all** words of $K_sw$ is at most $(1+o(1))\epsilon$. Thus some external potential is below one. The global first-order condition fails even though in the second example the nth-root soft mass tends to theta.

## Hard modes

Take $j=\lfloor n/10\rfloor$ and use prefixes in $\{0,2,4\}^j$. To avoid losing all these cells to pruning, allow a common translate of this prefix set. Each vertex has $(1+o(1))D/3^j$ selected closed neighbors sharing its exact prefix before deletion, simultaneously by binomial concentration and a union bound over $7^n$ vertices. Each of the $7^j$ prefix cells has $(1+o(1))R^n/7^j$ selected vertices by the same argument. Both means are exponentially large. These conditions hold together with the soft estimates.

All but a vanishing fraction of prefix cells lose at most $\epsilon^{1/6}$ times their expected size. In each such cell deleting vertices removes at most twice their number times the maximum internal closed degree in ordered pairs. Hence the retained weighted hard matrix has quotient at least $(1-o(1))D/3^j$ on the constant vector in that cell. Averaging over translations gives $(1-o(1))3^j$ good cells in one translate. Distinct cells there have zero hard cross entries. Min-max proves the claim.

Even deleting an arbitrary vanishing fraction of the retained vertices does not remove this conclusion, by the same counting argument with the square root of the new loss fraction. Thus rare soft interactions genuinely matter. The construction says nothing about the converse for **global** minimizers. [Edge splitting](EDGE_SPLIT.md) and [odds clipping](ODDS_CLIP.md) only require that large hard eigenvalues be scarce for their extraction direction.
