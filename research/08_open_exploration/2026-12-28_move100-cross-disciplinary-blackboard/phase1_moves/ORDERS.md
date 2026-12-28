# One order hides an extensive loss, another recovers it exactly

For $m\ge1$ take independent uniform letters $a,b_1,\dots,b_m$ in $\mathbb Z_7$, set $c_i=3a+2b_i$ and append $y=2a$. This is a separated code: confusability in $a,y$ forces equal $a$, then each $b_i,c_i$ forces equal $b_i$. The [49-word test](../checks/prediction.py) is $m=1$. Its three-letter projection suggested the family below.

Write $s=T^2/7-1>0.57$. For the one-letter summands of [PREDICTION](PREDICTION.md), the **same** uniform code of length $2m+2$ gives

| Order | Sum of scores | Total log deficit |
|---|---:|---:|
| $a,b_1,c_1,\ldots,b_m,c_m,y$ | $s$ | $(m+1)\log(1+s)$ |
| $a,y,b_1,c_1,\ldots,b_m,c_m$ | $(m+1)s$ | $(m+1)\log(1+s)$ |

These hold for every maximizing representation at each prefix. The construction escapes the single-cut inference even after summing over a predetermined ordering. The rate is only $\sqrt7$. It leaves the favorable-order and near-theta problems open.

## Prefix geometry

Before $y$, a completed pair $b_i,c_i$ and the shared $a$ are confusable exactly when $\delta a\in\{-1,0,1\}$ and $\delta(a+b_i)=0$. Thus after $j$ pairs, prefixes form $7^j$ disjoint copies of $C_7$ indexed by the completed sums $a+b_i$. Reading one more $b$ makes each copy a strong square. After $a,y$ the key $a$ itself is determined by the component. Every completed pair then creates seven isolated choices within each old component, and a free $b$ multiplies by a cycle.

For a uniform distribution on $N$ disjoint copies of $C_7^{\boxtimes d}$, $d=0,1,2$, the maximizing overlaps are $1/(NT^d)$ by vertex transitivity and orthogonal allocation among components. On each component the Gram of $A$ from PREDICTION equals $NT^d K^{\otimes d}$. Here is why the optimizer has no hidden freedom. Projecting the handle onto that component gives norm squared $1/N$ by optimality. Normalize it and write $Q$ for the corresponding scaled Gram within one copy, so $Q-J\succeq0$ for the all-ones matrix $J$. Put
$$
 P_{ij}=\frac{\cos(\pi/7)+\cos(6\pi(i-j)/7)}{1+\cos(\pi/7)} .
$$
This PSD matrix has diagonal one, row sum $T$, Fourier support $\{0,\pm3\}$ and zeros at adjacent pairs. Since $Q$ is supported on confusable pairs with diagonal $T^d$, $\operatorname{tr}((Q-J)P^{\otimes d})=0$. Thus $Q-J$ kills all modes in $\{0,\pm3\}^d$. Each row of $Q$ is determined by those equations on its translated box $\{-1,0,1\}^d$ via an invertible tensor Vandermonde matrix. $T^d K^{\otimes d}$ satisfies them. This also proves optimality of the uniform overlap by the same trace inequality applied to constant overlaps.

## Scores

An independent fresh uniform letter gives zero. In the first order, conditional on the completed sums, $a,b$ are independent uniform and $c=3a+2b$. Each visible nonconstant mode $s'\in\{\pm1,\pm2\}$ of $c$ pulls back to $(3s',2s')$, with at least one coordinate equal to $\pm3$ modulo seven. The prefix Gram kills it, so the score at **every** $c$ is zero despite complete predictability. Each such jump has loss $\log(T^2/7)$ by the overlaps above.

When an emitted letter separates all confusable distinct prefixes inside a component that was a cycle, the pair formula keeps only equal prefixes. For $N$ cycles the result is $T(NT)/(7N)-1=s$. This applies to $y$ in both orders and to every $c$ in the second order. This proves the table. The final cut is particularly rigid in general: the last product vectors are mutually orthogonal, so score plus one equals $\sum_w p_w^2 T^{k_{\rm fixed}(w)}/x_{U(w)}\ge e^L$ by Jensen. This last-step lower bound cannot simply be repeated backwards.

**What changed.** The missing information at many sites can all depend on one shared letter. Moving one coordinate exposes all of it. Any lower estimate for the sum has to address how these dependencies can be exposed together or how to rule out mutually inconsistent ordering requirements.
