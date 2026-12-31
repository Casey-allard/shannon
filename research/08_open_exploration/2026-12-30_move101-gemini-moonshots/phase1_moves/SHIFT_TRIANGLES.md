# Separated Confusable Triangles in Near-Theta Codes over $C_7^{\boxtimes n}$

## Setup

Let $C \subset \mathbb{Z}_7^n$ be an independent set in the $n$-th strong power $C_7^{\boxtimes n}$ of cardinality
$$M = |C| = \vartheta(C_7)^n \exp(-\Delta), \qquad \Delta = o(n),$$
where $u = (2 \cos(\pi/7))^{-1}$, $\vartheta(C_7) = 7/(1+2u)$, and $a = \sqrt{1+6u^2}/(1+2u)$. Let $P$ be the $7 \times 7$ circulant positive semidefinite matrix with $P_{j,j} = 1$, $P_{j,j \pm 1} = u$, and $P_{j,k} = 0$ for $j - k \notin \{0, \pm 1\} \pmod 7$. Let $\{v_z \mid z \in \mathbb{Z}_7^n\}$ be unit vectors with Gram matrix $\langle v_z, v_w \rangle = (P^{\otimes n})_{z,w} = \prod_{i=1}^n P_{z_i, w_i}$, and let $U_g$ be the unitary shift representation satisfying $U_g v_z = v_{z+g}$ for $g \in \mathbb{Z}_7^n$.

Let $\mu$ be an arbitrary probability distribution on $\mathbb{Z}_7^n$ with possibly dependent coordinates. Define
$$W_x = \mathbb{E}_{s \sim \mu}[v_{x+s} v_{x+s}^\top], \qquad \Pi_s = \sum_{x \in C} v_{x+s} v_{x+s}^\top, \qquad W = \sum_{x \in C} W_x = \mathbb{E}_{s \sim \mu}[\Pi_s].$$
Because $C$ is an independent set in $C_7^{\boxtimes n}$, for distinct $x, y \in C$ there is a coordinate $i$ with $(x_i + s_i) - (y_i + s_i) \notin \{0, \pm 1\} \pmod 7$, so $\langle v_{x+s}, v_{y+s} \rangle = 0$. Hence $\Pi_s$ is an orthogonal projection of rank $M$ for every $s \in \mathbb{Z}_7^n$, which implies $0 \preceq W \preceq I$, $\operatorname{tr}(W) = M$, and $\operatorname{tr}(W^2) \le M$. By unitary shift invariance, $\|W_x\| = \|W_0\|$ for all $x \in C$.

Set $T_3 = \operatorname{tr}(W^3)$. Expanding $W$ gives
$$T_3 = \sum_{x,y,z \in C} \mathbb{E}_{s,t,r \sim \mu^{\otimes 3}} \left[ \langle v_{x+s}, v_{y+t} \rangle \langle v_{y+t}, v_{z+r} \rangle \langle v_{z+r}, v_{x+s} \rangle \right].$$
Since $P$ is entrywise nonnegative, every triangle weight $\langle v_{x+s}, v_{y+t} \rangle \langle v_{y+t}, v_{z+r} \rangle \langle v_{z+r}, v_{x+s} \rangle$ is nonnegative and vanishes unless $x+s$, $y+t$, and $z+r$ are pairwise confusable in $C_7^{\boxtimes n}$. Thus $T_3$ defines a probability measure $\mathbb{P}_3$ on $(C \times \mathbb{Z}_7^n)^3$ with
$$\mathbb{P}_3((x,s),(y,t),(z,r)) = \frac{\mu(s)\mu(t)\mu(r)}{T_3} \langle v_{x+s}, v_{y+t} \rangle \langle v_{y+t}, v_{z+r} \rangle \langle v_{z+r}, v_{x+s} \rangle.$$
For $q \in (0, 1/2)$, let $B_q(z) = \{w \in \mathbb{Z}_7^n \mid d_H(z,w) \le qn\}$, $V_7(n,q) = |B_q(0)| = \sum_{k=0}^{\lfloor qn \rfloor} \binom{n}{k} 6^k$, and $p_{\max}(q) = \max_{s \in \mathbb{Z}_7^n} \mu(B_q(s))$.

---

## Theorem

Let $C \subset \mathbb{Z}_7^n$ be an independent set of size $M = \vartheta(C_7)^n \exp(-\Delta)$ and let $\mu$ be any probability distribution on $\mathbb{Z}_7^n$.

1. **Twirl lower bound.**
   $$T_3 \ge M^3 \left(\frac{1 + 6u^2}{49}\right)^n = M a^{2n} \exp(-2\Delta).$$

2. **Near-word and near-shift bounds.** For every $q \in (0, 1/2)$,
   $$\mathbb{P}_3(d_H(x,y) \le qn) \le \left(\max_{x \in C} \|W_x\|\right) V_7(n,q) \sqrt{\frac{M}{T_3}} \le \|W_0\| V_7(n,q) \frac{\exp(\Delta)}{a^n},$$
   $$\mathbb{P}_3(d_H(s,t) \le qn) \le p_{\max}(q) \sqrt{\frac{M}{T_3}} \le p_{\max}(q) \frac{\exp(\Delta)}{a^n}.$$

3. **Uniform binary shift verification.** For $\mu = \mathrm{Unif}(\{0,1\}^n)$ and $q = 0.002$, setting $b = (1+u)/2$, we have $\|W_0\| = b^n$ and $p_{\max}(q) \le 2^{-n} V_2(n,q)$, where $V_2(n,q) = \sum_{k=0}^{\lfloor qn \rfloor} \binom{n}{k}$. Both upper bounds in part 2 decay exponentially in $n$ when $\Delta = o(n)$.

4. **Separated-triangle catalogue and finite converse.** For any $\mu$ and $q \in (0, 1/2)$,
   $$\mathbb{P}_3\left(\min(d_H(x,y),d_H(y,z),d_H(z,x)) > qn \text{ and } \min(d_H(s,t),d_H(t,r),d_H(r,s)) > qn\right) \ge 1 - 3\left(\|W_0\| V_7(n,q) + p_{\max}(q)\right) \sqrt{\frac{M}{T_3}}.$$
   Consequently, if there is no triple $((x,s),(y,t),(z,r))$ in the support of $\mathbb{P}_3$ whose codewords are pairwise at Hamming distance greater than $qn$ and whose shifts are pairwise at Hamming distance greater than $qn$, then
   $$M \le 3\left(\|W_0\| V_7(n,q) + p_{\max}(q)\right) \left(\frac{7}{\sqrt{1+6u^2}}\right)^n = 3\left(\|W_0\| V_7(n,q) + p_{\max}(q)\right) a^{-n} \vartheta(C_7)^n.$$

---

## Proof

### Part 1 (Twirl lower bound)

Define the group twirl
$$\overline{W} = \frac{1}{7^n} \sum_{g \in \mathbb{Z}_7^n} U_g W U_g^\top = \frac{M}{7^n} H, \qquad H = \sum_{z \in \mathbb{Z}_7^n} v_z v_z^\top.$$
The nonzero eigenvalues of $H$ coincide with those of the Gram matrix $P^{\otimes n}$, so $\operatorname{tr}(H^3) = \operatorname{tr}((P^{\otimes n})^3) = (\operatorname{tr}(P^3))^n$. A closed walk of length $3$ in $\mathbb{Z}_7$ with steps in $\{0, \pm 1\}$ either takes $(0,0,0)$ with weight $1$ or permutes $(0, +1, -1)$ in $6$ ways each of weight $u^2$, since $\pm 3 \not\equiv 0 \pmod 7$. Hence $(P^3)_{j,j} = 1 + 6u^2$ for every $j \in \mathbb{Z}_7$, giving $\operatorname{tr}(P^3) = 7(1 + 6u^2)$.

Because $A \mapsto \operatorname{tr}(A^3)$ is convex on positive semidefinite matrices and invariant under unitary conjugation,
$$T_3 = \frac{1}{7^n} \sum_{g \in \mathbb{Z}_7^n} \operatorname{tr}((U_g W U_g^\top)^3) \ge \operatorname{tr}(\overline{W}^3) = \frac{M^3}{7^{3n}} \cdot 7^n (1+6u^2)^n = M^3 \left(\frac{1+6u^2}{49}\right)^n.$$
Substituting $M = (7/(1+2u))^n \exp(-\Delta)$ yields
$$M^3 \left(\frac{1+6u^2}{49}\right)^n = M \left(\frac{1+6u^2}{(1+2u)^2}\right)^n \exp(-2\Delta) = M a^{2n} \exp(-2\Delta).$$

### Part 2 (Near-word and near-shift bounds)

For each $x \in C$, let $N_x = \sum_{y \in C \cap B_q(x)} W_y$. Then
$$\mathbb{P}_3(d_H(x,y) \le qn) = \frac{1}{T_3} \sum_{x \in C} \operatorname{tr}(W_x N_x W) = \frac{1}{T_3} \sum_{x \in C} \operatorname{tr}\left((W_x^{1/2} N_x)(W W_x^{1/2})\right).$$
Applying the Cauchy-Schwarz inequality to the Hilbert-Schmidt inner product and the sum over $x \in C$ gives
$$\sum_{x \in C} \operatorname{tr}(W_x N_x W) \le \left(\sum_{x \in C} \operatorname{tr}(W_x N_x^2)\right)^{1/2} \left(\sum_{x \in C} \operatorname{tr}(W_x W^2)\right)^{1/2}.$$
The second factor equals $(\operatorname{tr}(W^3))^{1/2} = \sqrt{T_3}$. For the first factor, $|C \cap B_q(x)| \le V_7(n,q)$ implies $\|N_x\| \le V_7(n,q) \max_{y \in C} \|W_y\| = V_7(n,q)\|W_0\|$. Since $W_x \succeq 0$ and $\operatorname{tr}(W_x) = 1$,
$$\sum_{x \in C} \operatorname{tr}(W_x N_x^2) \le \sum_{x \in C} \|N_x\|^2 \operatorname{tr}(W_x) \le M V_7(n,q)^2 \|W_0\|^2.$$
$$\mathbb{P}_3(d_H(x,y) \le qn) \le \|W_0\| V_7(n,q) \sqrt{\frac{M}{T_3}} \le \|W_0\| V_7(n,q) \frac{\exp(\Delta)}{a^n}.$$

For near shifts, define $Q_s = \sum_{t \in B_q(s)} \mu(t) \Pi_t$. Since $0 \preceq \Pi_t \preceq I$, we have $0 \preceq Q_s \preceq \mu(B_q(s)) I \preceq p_{\max}(q) I$. Because $\Pi_s^2 = \Pi_s$,
$$\mathbb{P}_3(d_H(s,t) \le qn) = \frac{1}{T_3} \mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s Q_s W)] = \frac{1}{T_3} \mathbb{E}_{s \sim \mu}[\operatorname{tr}((\Pi_s Q_s)(W \Pi_s))].$$
By Cauchy-Schwarz,
$$\mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s Q_s W)] \le \left(\mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s Q_s^2)]\right)^{1/2} \left(\mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s W^2)]\right)^{1/2}.$$
Here $\mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s W^2)] = \operatorname{tr}(W^3) = T_3$ and $\mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s Q_s^2)] \le p_{\max}(q)^2 \mathbb{E}_{s \sim \mu}[\operatorname{tr}(\Pi_s)] = p_{\max}(q)^2 M$. Dividing by $T_3$ yields
$$\mathbb{P}_3(d_H(s,t) \le qn) \le p_{\max}(q) \sqrt{\frac{M}{T_3}} \le p_{\max}(q) \frac{\exp(\Delta)}{a^n}.$$

### Part 3 (Uniform binary shift verification)

For $\mu = \mathrm{Unif}(\{0,1\}^n)$, we have $W_0 = \left(\frac{1}{2}(v_0 v_0^\top + v_1 v_1^\top)\right)^{\otimes n}$. The $2 \times 2$ Gram matrix of $\{v_0, v_1\}$ divided by $2$ has eigenvalues $(1 \pm u)/2$, so $\|W_0\| = b^n$ with $b = (1+u)/2$.

A ball centered outside the binary cube can only gain binary words
when the nonbinary coordinates of its center are changed to zero.
The [rational checker](../checks/shift_cycles.py) verifies
$b\exp(h(q)+q\log 6)<a$ and $\exp(h(q))/2<a$ at $q=1/500$
using binary entropy h in nats. The standard binomial bound follows
by weighting terms of the volume sum with powers of
$q/((1-q)(m-1))$ for alphabet size m. This gives exponential decay.

### Part 4 (Catalogue and explicit finite converse)

By symmetry of $\mathbb{P}_3$ under permutations of the three vertices and a union bound over the $3$ word pairs and $3$ shift pairs, the probability that a $\mathbb{P}_3$-random triple fails to be $qn$-separated in both words and shifts is at most $3(\|W_0\| V_7(n,q) + p_{\max}(q))\sqrt{M/T_3}$. This proves the catalogue lower bound.

If no such separated triple lies in the support of $\mathbb{P}_3$, then the left-hand side is $0$, so
$$1 \le 3\left(\|W_0\| V_7(n,q) + p_{\max}(q)\right) \sqrt{\frac{M}{T_3}}.$$
By Part 1, $\sqrt{M/T_3} \le M^{-1} (7/\sqrt{1+6u^2})^n = M^{-1} a^{-n} \vartheta(C_7)^n$. Rearranging yields the stated finite upper bound on $M$. $\blacksquare$

A simpler unweighted check is to count ternary boxes containing
codewords. Their average occupancy is $M(3/7)^n$. Three words
in one box can shift by bits into a common binary box. Thus
existence alone is weak. See [long cycles](SHIFT_CYCLES.md)
for a test involving all nonconsecutive pairs.
