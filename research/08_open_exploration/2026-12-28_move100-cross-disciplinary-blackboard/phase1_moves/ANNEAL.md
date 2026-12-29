# B129 · Subexponential weighted mass on sparse covers

[Original wiring](FEED.md) · [Subset obstruction](BALANCE.md) · [Norm certificate](NORM.md)

**Theorem.** There are signed four-level covers with growing girth, output ratio $k/m\to\rho=3\log_T7-3$, and
$$
 1\le Z=\sum_{d\in D^m}\prod_b K(d_b)\prod_e L((Hd)_e)=\exp(o(m)).
$$
Here $T=\vartheta(C_7)$, $L(0)=1$, $L(\pm1)=1/(2\cos(\pi/7))$, $L=0$ elsewhere, and $K$ sums the threefold product of $L$ over fibers of $\pi(u,v,w)=(v+w,u+v-w)$. The zero fiber has only one ternary lift. $Z$ is the product kernel row sum on the residual graph. Positivity of its Fourier transform gives $\alpha/49^m\le1/Z$ by retaining the constant mode in the energy of an independent set. **This particular upper test has no uniform exponential deficit here.** It gives no independent set.

B128 showed that a contiguous group of long paths forces a loss. We test the assumption that even after balancing all cuts a surplus at frequency zero must remain exponential. We use a different redistribution from B128's root permutation.

## Wiring

Use the original root rows and original $U\to V$ rows. Write $r=t/p$, $a_r=1/(4+r)$, and $w_i=\lfloor(i+1)r\rfloor-\lfloor ir\rfloor$. Replace $V[:t]$ by the ordered list with $w_i=1$ and $V[t:]$ by its complement. Keep the original port 1 and 2 triples. Choose multiples of three with $r\to 1/a-4$, where $a=\rho-5/3$.

Each row splits a unit among incident boards. Ports 1 and 2 receive a third each. These are the remaining shares in port order 3,4,5.

| Board | Shares |
|---|---|
| R | $1/2,1/2,a_r$ |
| U at $i$ | $1-2a_r,x_i,3a_r-x_i$ |
| V at $i$ | $(1+w_i)a_r,(1-w_i a_r)/2,(1-w_i a_r)/2$ |
| W | $a_r,1/2,1/2$ |

Here $x_i=a_r(2-\{ir\})$. Since $x_{i+1}-x_i=(4+w_i)a_r-1$, the U to V rows sum to one. The other rows do so directly. Every board receives $5/3+a_r$, so every cut passes B128 at the actual ratio. Any consecutive base triple entirely in the long list still gives the [middle collision](MIDDLE.md) using just that triple, since its active first and second V positions remain consecutive downstream. At most $p-t$ triples are spoiled.

## Exact sign average

Use independent uniform incidence signs. Define
$$
 w(s)=\frac T7\left(1+\frac{\cos(2\pi s/7)}{\cos(\pi/7)}\right),\quad
 P=(1,2w(1),2w(2))/T,\qquad
 \lambda(x,y)=w(y)w(x+y)w(x-y).
$$
Here $w(0)=1$, $w(\pm3)=0$. The Fourier probability of $L$ at $s$ is $w(s)/T$, with magnitude law $P$. The unnormalized Fourier transform of $K$ is $(7/T)^3\lambda$ by composition with $\pi$. For the five forms $h_i=22,25,31,36,13$ set
$$
 B(z)=(7/T)^3\,\mathbb E_\sigma\lambda\left(\sum_{i=1}^5\sigma_i z_i h_i\right),\quad
 \mu(z)=B(z)\prod_i P(z_i),\qquad z\in\{0,1,2\}^5 .
$$
Every one-port marginal is $P$. Summing four other signed frequencies inserts their four $L$ factors on the primal board. Every nonzero difference in $D$ has at least two hard evaluations, so only zero survives even with one port omitted. This also normalizes $\mu$.

Expand the output factors in $Z$ in characters and sum over board differences. Each row uses one magnitude $z_e$, and its sign is absorbed by the independent incidence signs. For fixed wiring,
$$
 \mathbb E_\sigma Z=\sum_{(z_e)}\prod_e P(z_e)\prod_b B(z_{\partial b}).
$$

## Permutations and types

Fix any finite base of this wiring or a cover thereof. Take independent uniform permutations of $n$ sheets on every incidence. For each base row $e$ fix the empirical law $q_e$ of its magnitudes. Each board $b$ has an empirical joint law $Q_b$ with those incident marginals. Conditional on the row sequences, the five sequences arriving at a board are independent uniform arrangements of their types, independently across boards. Write $N(q)$ for the multinomial count. The contribution per coherent type tuple is exactly
$$
 \prod_e N(q_e)P^{nq_e}\ \prod_b
 \frac{N(Q_b)\, B^{nQ_b}}{\prod_{e\sim b}N(q_e)} .
$$
Powers of arrays denote products over symbols. Taking logs, dividing by $n$ and absorbing polynomial factors for fixed base gives
$$
 \sum_e(\deg e-1)D(q_e\Vert P)-\sum_b D(Q_b\Vert\mu)+o(1).
$$
There are polynomially many tuples for fixed base. Incompatible supports contribute zero.

For an incidence with share $s_i$ put $c_i=1-s_i$. At a board replace $a_r$ by $a$ throughout the shares, keeping fractional parts fixed. The [norm certificate](NORM.md) proves
$$
 D(Q\Vert\mu)\ge\sum_i c_i D(Q_i\Vert P)
$$
for the resulting coefficients. These differ from the finite wiring coefficients by $O(|a_r-a|)$ uniformly. Since $D(q\Vert P)\le\log(1/\min P)$ and the actual $c_i$ sum to $\deg e-1$ on each row, the expected $Z$ has log per lifted board at most $O(|a_r-a|)+o_n(1)$.

Take finite connected base covers of increasing girth as in [B120](REGULAR.md), then sufficiently large random lifts at each step. Markov's inequality gives the claim with probability tending to one, allowing a vanishing slack with diverging total. Girth cannot decrease. The [binary clique](LIFT_ENTROPY.md) and [distance](DISTANCE.md) arguments use the same row types and fan-out counts and can hold simultaneously, with distance constants depending on the fixed base.

## Why the earlier split alone was insufficient

For a long root pair in [B128](BALANCE.md), the shares on 3 and 4 sum to more than one at the target ($5a>1$). Consequently $c_3+c_4<1$. In the norm test take $x_3=x_4=(1-\epsilon,\epsilon,0)$ and the others concentrated at zero. The origin loses $O(\epsilon)$ but the positive label $(0,0,1,1,0)$ gains order $\epsilon^{c_3+c_4}$ (opposite signs give frequency $(0,2)$). Thus that local certificate fails. This says nothing conclusive about all global laws on the root permutation.

The new wiring removes that problem. Small weighted mass can still hide exponentially many differences with many nonzero physical coordinates. The live question is [independent density](DISTANCE.md#exact-remaining-target) for the actual unweighted support.
