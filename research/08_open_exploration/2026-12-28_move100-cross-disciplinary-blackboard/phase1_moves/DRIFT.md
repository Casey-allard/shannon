# The cost of directional bias in coupled reflections

[Walk criterion](HORIZON.md) · [Rational checks](../checks/drift.py) · [Sign entropy](RESISTANCE.md)

The scalar projection in HORIZON can lose separation. Here we keep the full endpoint code, allow arbitrary memory and pitch couplings, and charge a biased jump by two different inequalities. The [physical pair bound](NEIGHBORS.md) used a global code with a particular weighting. Neither is available for an arbitrary local walk.

## Result

For any exact horizon-five walk of HORIZON (compatibility of two five-step branches from a common state), put $h=H(X_1\mid S_0,Z_1)/n$. Let $E$ be the signed vector of adjacent jumps in a stationary transition, zero elsewhere. Then
$$
 h < .30686 + H(E)/n.
$$
The target $r=t\log(1/u)>.30976$ uses $t=2u/s$. In particular arbitrary coupled reflections, even with an additional deterministic signed adjacent displacement pattern, cannot meet the target. More generally the entropy of that pattern must exceed $.00290$ nats per site to reach $r$. An average fraction of adjacent jumps at most $.00028$ cannot suffice, since binary entropy plus that fraction times $\log2$ is below $.00281$.

This excludes one class across all dimensions. It leaves unrestricted walks, the two-step question and capacity open. An actual near-target code could use many adjacent jumps. There is no conflict with the stronger adjacency estimates for the specific sampling in NEIGHBORS.

## Two bounds on the same drift

Write each step as $2A_j+E_j$ in physical pitches. The mark noise $U_j=Z_j-X_{j-1}$ is a fresh product of signed notes with probabilities $t/2,1-t,t/2$. By reversibility both labels fit the mark's triple box. Thus each component of $A_j$ is zero or the corresponding noise, and reversals negate $A_j$. Let
$$
 b(S_0)=\mathbb E[A_1\mid S_0],\qquad B=\mathbb E\|b(S_0)\|^2/n,\qquad e=H(E)/n.
$$
At a fixed state and site let $\alpha_\pm$ be the conditional jump probabilities for $A$ given noise $\pm1$. Then $b_i=t(\alpha_+-\alpha_-)/2$. Subadditivity, conditioning only on that site's noise and $\log2-h_2(x)\ge2(x-1/2)^2$ give
$$
 h-e\le t\log2-2B/t < .36463-3.801B.
$$

For a bound in the opposite direction use the ordinary integer displacement $D=\sum_{j=1}^5 A_j$ before wrapping. At lag $l\ge1$ the jump correlation is $-\langle b,P^{l-1}b\rangle$ for the state transition $P$ in stationary inner product. Condition at the end of the earlier jump, using reversal for its conditional mean and the Markov property for the future. Stochastic contraction therefore gives
$$
 \mathbb E\|D\|^2\ge5\mathbb E\|A_1\|^2-20nB.
$$

## Reference paths and endpoint charge

Given the start, use a reference law on the five arrays of $(U,A,E)$. Use fresh product noise. Given a nonzero noise, independently take $A_i=U_i$ with probability $p=.426$, otherwise stay. On the first step alone use $p\pm d_i$ for the two signs, where $d_i=b_i/(2t)$ and $|d_i|\le1/4$. Independently sample each $E_j$ from the stationary one-step vector law. Inconsistent reference paths are allowed. Multiply the law by $\exp(\gamma\|D\|^2)$ for $\gamma=\log((1-p)/p)$.

For fixed start and fixed adjacent arrays the possible terminal labels in the true law form a separated set. Their displacement residues are translated and multiplied by two to give those labels. Hence in displacement coordinates the forbidden differences are $0,\pm3$ in each position. For a single coordinate let $w_y$ be the tilted reference mass of $D_i=y\bmod7$. At every allowed first tilt
$$
 w_0\ge w_3+w_{-3},\quad w_1\ge w_{-2},\quad w_{-1}\ge w_2,\qquad
 w_0+w_1+w_{-1}<M=1.01831.
$$
The weights are affine in $d_i$, so the endpoint checks in drift.py suffice. Cover by cliques $\{0,3\},\{0,-3\}$ splitting weight $w_0$ to dominate the two neighbors, and $\{1,-2\},\{-1,2\}$ of weights $w_1,w_{-1}$. Product cliques meet the displacement set at most once. Integrating back over adjacent arrays gives total tilted reference mass on true paths at most $M^n$.

## Paying for drift

The first-step change in expected log reference probability, relative to the untilted jump probabilities, gains at least $G b_i^2$ at each state and site. Indeed with $z=b_i/t$, $d=z/2$ and $m=(\alpha_++\alpha_-)/2$, the gain divided by $t$ is
$$
 \frac m2\log(1-d^2/p^2)+\frac{1-m}2\log(1-d^2/(1-p)^2)
 +z[\operatorname{atanh}(d/p)+\operatorname{atanh}(d/(1-p))].
$$
Minorize both logs by the first, then by its chord in $z^2$ on $[0,1/4]$. Using $|\operatorname{atanh} x|\ge|x|$ gives
$$
 G=\left[2\log(1-1/(16p^2))+1/(2p(1-p))\right]/t>2.281.
$$

Conditional on the initial state, the true path entropy averaged over starts is at least $5n(H(w)+h)$ with $w$ here denoting the one-note noise law. This follows by additionally revealing the current state before each step in the chain rule. The expected log tilted reference mass of an individual true path is at least
$$
 -5n H(w)+5nt\log(1-p)-5ne
 -5\gamma\mathbb E\|A_1\|^2 +GnB+\gamma\mathbb E\|D\|^2 .
$$
Add these bounds. The log sum inequality bounds their sum by $n\log M$. The squared-jump terms cancel after applying the displacement estimate. Consequently
$$
 h-e\le -t\log(1-p)+\log M/5+(4\gamma-G/5)B
 < .295652+.737B .
$$
Intersect with the decreasing line above to obtain the result. The unmodified first step would give slope $4\gamma$, too large for this argument. Independent review checked the path proof and strengthened the first-step correction. The constants are rationally enclosed by running the linked script with Python -B. The translation and cover use the heptagon specifically. There is no inferred deficit for pentagon products, keyed pentagons, W32.3 or Haemers.

## Exact one-step optimum and a uniform two-step loss

There is a second constraint on adjacent jumps, independent of the previous argument. Write $v=1-t$ and let $\lambda$ be the expected fraction of adjacent jumps. For every exact horizon of at least one,
$$
 h\le t\log2+\tfrac{\lambda}{2}\log(4vt).
$$
In particular pure independent reflections are optimal at horizon one in every dimension, and the bound charges adjacent jumps since $t\ne1/2$.

To see this put $V=Z-Y$ with $Y$ the next label, so $U-V$ is the jump and both noises have the same unconditional law. Give a local pair $(U_i,V_i)$ weight $v$ if both zero, $t/4$ if both nonzero, and $1/4$ otherwise. Summing over pairs at fixed jump gives weights
$$
 (t/4,\ 1/2,\ 1-t/2,\ 1/2,\ t/4)
$$
on the five successive possible jumps from $-2$ to $2$. Cover these by the four consecutive edges with respective weights $t/4,1/2-t/4,1/2-t/4,t/4$. Their total is one. For fixed state the possible jumps are separated, so product weights of all allowed noise pairs sum to at most one by the product cover. The entropy of the two noises given the state is $n(H(w)+h)$. The fractions in the three weight classes average to $v-\lambda/2,t-\lambda/2,\lambda$ by reversal. The log sum inequality now gives the claim. Equality at $t\log2$ requires zero adjacent jumps, then equality in the fair independent jump entropy bound forces independent reflection choices given state and mark.

At horizon two the optimum per site drops uniformly, including for arbitrary hidden states and coupled coordinates. Repeat the reference argument at two steps with $p=1/2$, zero first tilt, and $\gamma=0$. In scaled coordinates the two-step displacement has weights $(t/4)^2$ at each of $\pm2$, dominated by those at $\mp1$. Cover these pairs and zero for total weight $1-t^2/8$. Consequently
$$
 h\le t\log2+\tfrac12\log(1-t^2/8)+h_2(\lambda)+\lambda\log2.
$$
If $\lambda\le.001$, the last two terms are below $.009$ while the log contribution is below $-.017$. Otherwise the one-step estimate loses more than $.000001$ since $4vt=1-(2t-1)^2$ and $t>.526$. This first uniform loss falls short of the roughly $.05486$ needed for strictness. It rules out tensorizing the one-step optimum through horizon two. It does not rule out reaching $r$ there.
