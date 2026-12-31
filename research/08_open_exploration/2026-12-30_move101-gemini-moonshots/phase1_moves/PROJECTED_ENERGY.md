# Exact Path Colorings and Projected Lovász Energy

See [ordered parity trees](TRIANGULAR_COLORS.md) for the exact packing problem and [color energy](COLOR_ENERGY.md) for the unprojected test. Here all graph powers are strong and $P_q$ is obtained by deleting the wrap edge of $C_q$.

## 1. Main Theorem

Fix an odd integer $q = 2b + 1 \ge 5$, let $K = I + \frac{1}{2\cos(\pi/q)} A(C_q)$, and let $T = \vartheta(C_q) = \frac{q\cos(\pi/q)}{1+\cos(\pi/q)}$. Set $c_1 = \frac{q-3}{q-2}$ and $B = \frac{3}{2}\bigl(\ln(q(q-1)) + 2\bigr)$.

For every integer $n \ge 1$, there exists a proper $2^n$-coloring of $P_q^n$ such that every color class $S \subseteq \{0, \dots, q-1\}^n$ satisfies all of the following properties simultaneously.

1. **Class size.** $|S| \ge c_1 (q/2)^n$.
2. **Pair-product intersection.** For every $d \in \{1, \dots, n\}$, every depth-$d$ prefix class $S_d$, and every product of $d$ arbitrary $2$-element sets $P = P_1 \times \dots \times P_d \subseteq \{0, \dots, q-1\}^d$, we have $|S_d \cap P| \le B d^2$. In particular, $|S \cap P| \le B n^2$ for every product of $n$ arbitrary pairs.
3. **Clique LP at rate $q/2$.** The vector $w = \frac{1}{B n^2} \mathbf{1}_S$ satisfies $\sum_{v \in P} w_v \le 1$ for every product of $n$ pairs $P$ (hence every clique of $C_q^n$) and $\sum_{v \in S} w_v \ge \frac{c_1}{B n^2} (q/2)^n$.
4. **Projected energy with pinned isolated vertices.** Let $I_S \subseteq S$ be the set of isolated vertices of $C_q^n[S]$, and define $\hat{x} \in [0, 1]^S$ by $\hat{x}_v = 1$ for $v \in I_S$ and $\hat{x}_v = \frac{1}{B n^2} (2T/q)^n$ for $v \in S \setminus I_S$. Then $\sum_{v \in S} \hat{x}_v \ge \frac{c_1}{B n^2} T^n$. Moreover, for every subset $D \subseteq \{1, \dots, n\}$ with complement $R = \{1, \dots, n\} \setminus D$, every fixed product of cycle edges $E_D = \prod_{j \in D} e_j$, and every vector $y'$ obtained by restricting the projected vector
   $$y_u = \sum_{z \in E_D} \hat{x}_{(z, u)} \qquad \bigl(u \in \{0, \dots, q-1\}^R\bigr)$$
   to any subset of coordinates (zeroing arbitrary entries), we have
   $$\bigl(K^{\otimes R} y'\bigr)_v \le 1 \quad \text{for all } v \in \operatorname{supp}(y'), \qquad (y')^\top K^{\otimes R} y' \le \sum_v y'_v.$$

---

## 2. Normalized Kernel as a Convex Mixture of Uniform Pairs

Each row $u$ of $K$ has diagonal entry $1$, two neighbor entries $\frac{1}{2\cos(\pi/q)}$ at $u \pm 1 \pmod q$, and row sum $1 + \frac{1}{\cos(\pi/q)} = \frac{q}{T}$. The normalized row $\tilde{K}_{u,\cdot} = \frac{T}{q} K_{u,\cdot}$ is a probability distribution supported on $\{u-1, u, u+1\}$ with
$$\alpha = \tilde{K}_{u,u} = \frac{T}{q} = \frac{\cos(\pi/q)}{1+\cos(\pi/q)} < \frac{1}{2}, \qquad \tilde{K}_{u, u-1} = \tilde{K}_{u, u+1} = \frac{1-\alpha}{2}.$$
Because $0 < \alpha < \frac{1}{2}$, the weights $\alpha$, $\alpha$, and $1 - 2\alpha$ are strictly positive and sum to $1$, giving the explicit convex decomposition
$$\tilde{K}_{u,\cdot} = \alpha\, \mathrm{Unif}\{u-1, u\} + \alpha\, \mathrm{Unif}\{u, u+1\} + (1-2\alpha)\, \mathrm{Unif}\{u-1, u+1\}.$$
Taking tensor products, for any coordinate set $R$ of size $m$, every row of $\tilde{K}^{\otimes R} = (T/q)^m K^{\otimes R}$ is a convex mixture of uniform distributions on products of $m$ pairs $P_R = \prod_{j \in R} P_j$, each of cardinality $2^m$.

---

## 3. Balanced-Sign Coloring and Pair-Product Bound

Let $E$ and $O$ denote the even and odd symbols. Construct the ordered-tree parity coloring inductively for $d = 0, 1, \dots, n$. Start with $S_\emptyset = \{\emptyset\}$. Given a depth-$d$ class $S$ of size $N$, if $N$ is odd adjoin a dummy element to form a set $S'$ of even size $2m$ (with $S' = S$ if $N$ is even). Draw $\sigma$ uniformly from all balanced sign assignments on $S'$ having exactly $m$ entries $+1$ and $m$ entries $-1$, and restrict $\sigma$ to $S$. Split $S \times \{0, \dots, q-1\}$ into $S^+$ and $S^-$ by placing $(u, a)$ in $S^+$ when $\sigma(u) = +1$ and $a \in E$, or when $\sigma(u) = -1$ and $a \in O$, and placing the complement in $S^-$.

**Properness and class sizes.** Adjacent words in $P_q^n$ differ in a first coordinate $d+1$ by letters of opposite parity, so they share the same prefix $u$ and sign $\sigma(u)$ and enter opposite children. Since $|\sum_{u \in S} \sigma(u)| \le 1$, we have $|S^\pm| \in \{\lfloor qN/2 \rfloor, \lceil qN/2 \rceil\}$, and summing the rounding errors after dividing by $(q/2)^d$ costs at most $\sum_{j\ge1} (2/q)^j/2=1/(q-2)$. Thus $c_1 (q/2)^d \le |S| \le C_1 (q/2)^d$ with $c_1 = \frac{q-3}{q-2}$ and $C_1 = \frac{q-1}{q-2}$.

**MGF recursion by joint inclusion.** Fix a depth-$d$ class $S$ and a product of pairs $P = P_1 \times \dots \times P_n$. Let $X_d = |S \cap P_{\le d}|$ and $A = S \cap P_{\le d}$.
- If $P_{d+1}$ contains one even and one odd letter, then every $u \in A$ extends uniquely into $S^+$ and uniquely into $S^-$, so $X_{d+1} = X_d$ deterministically.
- If $P_{d+1}$ is monochromatic in parity, then $X_{d+1} = 2 Z$, where $Z = \sum_{u \in A} I_u$ and $I_u = \mathbf{1}_{\sigma(u) = \tau}$ for a fixed sign $\tau \in \{-1, +1\}$.

For any $r$ distinct elements $u_1, \dots, u_r \in A$, the joint inclusion probability satisfies
$$\mathbb{P}(I_{u_1} = \dots = I_{u_r} = 1) = \prod_{j=0}^{r-1} \frac{m - j}{2m - j} \le \left(\frac{1}{2}\right)^r = \mathbb{E}[\tilde{I}_{u_1} \cdots \tilde{I}_{u_r}],$$
where $\tilde{I}_u$ are i.i.d. $\mathrm{Bernoulli}(1/2)$ variables. Expanding $Z^k = \sum_{(u_1, \dots, u_k) \in A^k} I_{u_1} \cdots I_{u_k}$ and reducing repeated factors via $I_u^t = I_u$, every moment satisfies $\mathbb{E}[Z^k \mid \mathcal{F}_d] \le \mathbb{E}[\tilde{Z}^k \mid \mathcal{F}_d]$. Hence, for every $\lambda \ge 0$,
$$\mathbb{E}\bigl[e^{\lambda X_{d+1}} \mid \mathcal{F}_d\bigr] \le \mathbb{E}\bigl[e^{2\lambda \tilde{Z}} \mid \mathcal{F}_d\bigr] = \left(\frac{1 + e^{2\lambda}}{2}\right)^{X_d} = \bigl(e^\lambda \cosh \lambda\bigr)^{X_d} \le \exp\bigl(X_d (\lambda + \lambda^2/2)\bigr).$$
The same inequality holds trivially in the mixed-parity case.

**Iteration and union bound.** Fix any depth $d \in \{1, \dots, n\}$ and define $\lambda_d = \frac{2}{d+2}$ and $\lambda_{t-1} = \lambda_t + \lambda_t^2/2$ backwards for $t = d, \dots, 1$. Because $\frac{1}{a + a^2/2} = \frac{1}{a} - \frac{1}{2+a} > \frac{1}{a} - \frac{1}{2}$ for all $a > 0$, we obtain $\frac{1}{\lambda_0} > \frac{1}{\lambda_d} - \frac{d}{2} = 1$, so $\lambda_0 < 1$. By the tower property and $X_0 = 1$,
$$\mathbb{E}\bigl[e^{\lambda_d X_d}\bigr] \le e^{\lambda_0} < e.$$
Set $M_d = \frac{d+2}{2}\bigl(d \ln(q(q-1)) + d + 1\bigr) \le B d^2$. Markov's inequality gives
$$\mathbb{P}(X_d > M_d) < \exp\bigl(1 - \lambda_d M_d\bigr) = \bigl(q(q-1)\bigr)^{-d} e^{-d}.$$
At depth $d$ there are $2^d$ color classes and $\binom{q}{2}^d$ products of $d$ pairs, for a total of $\bigl(2\binom{q}{2}\bigr)^d = \bigl(q(q-1)\bigr)^d$ events. Summing over all $d \in \{1, \dots, n\}$ gives total failure probability strictly less than $\sum_{d=1}^\infty e^{-d} = \frac{1}{e-1} < 1$. Thus a single coloring satisfies all prefix and full-length pair-product bounds simultaneously.

---

## 4. Projected Energy, Pinned Isolated Vertices, and Adaptive Chains

First take the unpinned vector $x = (2T/q)^n w = \frac{1}{B n^2} (2T/q)^n \mathbf{1}_S$. For any $D \subseteq \{1, \dots, n\}$ with complement $R$ of size $m = n - |D|$ and any fixed product of cycle edges $E_D = \prod_{j \in D} e_j$, let $y_u = \sum_{z \in E_D} x_{(z, u)}$. By Section 2, for every row $v \in \{0, \dots, q-1\}^R$,
$$\bigl(K^{\otimes R} y\bigr)_v = \left(\frac{q}{T}\right)^m \bigl(\tilde{K}^{\otimes R} y\bigr)_v = \left(\frac{q}{2T}\right)^m \mathbb{E}_{P_R}\!\left[\sum_{(z, u) \in E_D \times P_R} x_{(z, u)}\right].$$
Since $E_D \times P_R$ is a product of $n$ pairs, $\sum_{(z, u) \in E_D \times P_R} w_{(z, u)} \le 1$, and therefore
$$\bigl(K^{\otimes R} y\bigr)_v \le \left(\frac{q}{2T}\right)^m \left(\frac{2T}{q}\right)^n = \left(\frac{2T}{q}\right)^{|D|} \le 1.$$

Since $(2T/q)^n/(Bn^2)<1$, we can form $\hat{x}$ by raising $\hat{x}_v = 1$ for all $v \in I_S$, and let $\hat{y}_u = \sum_{z \in E_D} \hat{x}_{(z, u)}$. If $w^* = (z^*, u^*) \in I_S$ has $z^* \in E_D$, then no other word $w' = (z', u') \in S$ with $z' \in E_D$ can satisfy $(K^{\otimes R})_{u^*, u'} > 0$. Indeed, $z^*, z' \in E_D$ are equal or adjacent in every coordinate of $D$, and $(K^{\otimes R})_{u^*, u'} > 0$ implies $u^*, u'$ are equal or adjacent in every coordinate of $R$, which would make $w^*$ and $w'$ adjacent in $C_q^n$, contradicting $w^* \in I_S$. Consequently, in the projected vector $\hat{y}$, every pinned coordinate $u^*$ satisfies $\hat{y}_{u^*} = 1$ and has zero contribution from all other coordinates in $\operatorname{supp}(\hat{y})$, giving $(K^{\otimes R} \hat{y})_{u^*} = 1$. Every non-pinned coordinate $v \in \operatorname{supp}(\hat{y})$ has $(K^{\otimes R})_{v, u^*} = 0$ for every pinned $u^*$, so $(K^{\otimes R} \hat{y})_v = (K^{\otimes R} y)_v \le 1$.

Because $K^{\otimes R}$ is entrywise nonnegative, any restriction $0 \le y' \le \hat{y}$ preserves $(K^{\otimes R} y')_v \le 1$ on $\operatorname{supp}(y')$, and multiplying by $y'_v$ and summing yields $(y')^\top K^{\otimes R} y' \le \sum_v y'_v$. More generally, any adaptive chain alternating arbitrary word restrictions (zeroing surviving entries) and projections of chosen coordinate subsets along fixed products of cycle edges produces a final vector $y'$ bounded pointwise by the single-step projection $\hat{y}$ along the combined fixed edge product $E_D$, so all row and energy bounds remain valid on $\operatorname{supp}(y')$.

---

## 5. Exact Constants for $q = 5$ and $q = 7$, and Scope

| Parameter | $q = 5$ | $q = 7$ |
| :--- | :--- | :--- |
| $c_1 = (q-3)/(q-2)$ | $2/3$ | $4/5$ |
| $T = \vartheta(C_q)$ | $\sqrt{5} \approx 2.2361$ | $\frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3177$ |
| $\alpha = T/q$ | $1/\sqrt{5} \approx 0.4472$ | $\frac{\cos(\pi/7)}{1+\cos(\pi/7)} \approx 0.4740$ |
| $q(q-1)$ | $20$ | $42$ |
| $B = \frac{3}{2}(\ln(q(q-1)) + 2)$ | $\frac{3}{2}(\ln 20 + 2) < 7.50$ | $\frac{3}{2}(\ln 42 + 2) < 8.61$ |

**Scope and limitations.**
- **Fixed vs. branch-dependent projections.** The argument requires each projected coordinate $j \in D$ to use a fixed cycle edge $e_j$ independent of the remaining coordinates $u \in \{0, \dots, q-1\}^R$. Branch-dependent edge choices $e_j(u)$ break the product-of-pairs structure $E_D \times P_R$ and are not covered.
- **Comparison with the full theta SDP.** This theorem rules out exponential separation from $T^n$ using the clique LP, the scalar Lovász energy inequality with pinned isolated vertices, or any adaptive chain of word restrictions and fixed-edge-product projections evaluated against the ambient kernel $K^{\otimes R}$. It does not rule out separation by the full Lovász theta SDP on the induced subgraph $C_q^n[S]$, which optimizes over all positive semidefinite matrices supported on non-edges of $C_q^n[S]$ rather than fixing $K^{\otimes n}$.

## 6. Impossibility of Fixed-Depth Clique-Only Induction Below Rate $q/2$

Fix an odd integer $q \ge 5$, a depth $d \ge 1$, a base $0<c < q/2$, and any positive function $w(k) > 0$ for $k \ge 1$ with no monotonicity or growth restriction. Set $w(0)=0$ and allow empty trees. The tuple containing just one nonempty singleton path forces $w(1)\le c^d w(k)$ for every k by the check below. We show that no fixed-depth clique-only linear-programming induction can prove an asymptotic upper bound $F_n(k) \le c^n w(k)$ for $k$-tree codes.

Define $P_n^*(0)=0$. For every $k \ge 1$ and every depth-$d$ tuple $T = (T_1, \dots, T_k)$ of $k$ parity trees, let $m_T(u)$ denote the prefix multiplicity of $u \in \{0, \dots, q-1\}^d$, meaning the number of trees in $T$ containing $u$. Define the depth-$d$ clique-only LP check on $T$ as the condition that every real prefix weight vector $y \in \mathbb{R}_{\ge 0}^{\{0, \dots, q-1\}^d}$ satisfying
$$\sum_{u \in C} y_u \le w\!\left(\sum_{u \in C} m_T(u)\right)$$
for every clique $C$ of $C_q^d$ must also satisfy $\sum_u y_u \le c^d w(k)$.

For any length $n \ge 0$ and $k \ge 1$, let $P_n^*(k)$ be the maximum total weight $\sum_v x_v$ over all $k$-tuples of length-$n$ parity trees and all fractional clique packings $x \ge 0$ supported on their union such that $\sum_{v \in K} x_v \le 1$ for every clique $K$ of $C_q^n$. The class of fractional clique packings is closed under clique projection, because if $x$ is feasible on a length-$(n+d)$ tuple and $C$ is a clique of $C_q^d$, then the projected vector $x'_z = \sum_{u \in C} x_{(u,z)}$ satisfies $\sum_{z \in K'} x'_z \le 1$ on every clique $K'$ of $C_q^n$ (since $C \times K'$ is a clique of $C_q^{n+d}$) and after padding with empty trees is covered by exactly $\sum_{u \in C} m_T(u)$ length-$n$ parity trees.

Assume the depth-$d$ LP check holds for all $k \ge 1$ and all depth-$d$ tuples $T$. At $n = 0$ we have $P_0^*(k) = 1$, so the induction base requires $w(k) \ge 1$ for all $k \ge 1$. Alternatively, if one starts the induction at length $d$ without assuming $w(k) \ge 1$ at $n = 0$, the case $\inf_{k \ge 1} w(k) = 0$ is ruled out immediately by a singleton witness (take one singleton tree and $k-1$ empty trees. Weight $w(1)$ on that word passes every clique check and forces $w(1)\le c^d w(k)$), and if $\inf_{k \ge 1} w(k) > 0$ we may rescale $w$ by a positive constant so that $w(k) \ge 1$ everywhere without altering the homogeneous LP check.

We now induct on $n = r d$ for integers $r \ge 0$ to prove $P_{rd}^*(k) \le c^{rd} w(k)$ for all $k \ge 1$. The base $r = 0$ holds because $P_0^*(k) = 1 \le w(k)$. For the step from $n$ to $n+d$, take any $k$-tuple of length-$(n+d)$ parity trees with depth-$d$ prefix tuple $T$ and any feasible fractional clique packing $x$, and set $y_u = \sum_z x_{(u,z)}$. For every clique $C$ of $C_q^d$, clique-projection closure and the induction hypothesis at length $n$ give
$$\sum_{u \in C} y_u \le P_n^*\!\left(\sum_{u \in C} m_T(u)\right) \le c^n w\!\left(\sum_{u \in C} m_T(u)\right).$$
Therefore $c^{-n} y$ satisfies every constraint of the depth-$d$ LP check on $T$, yielding $\sum_u y_u \le c^{n+d} w(k)$ and completing the induction.

Setting $k = 1$ gives $P_{rd}^*(1) \le c^{rd} w(1)$ for every $r \ge 0$. However, Section 3 constructs a single parity tree $S$ of length $n = rd$ carrying a fractional clique packing $\frac{1}{B n^2} \mathbf{1}_S$ of total weight at least $\frac{c_1}{B n^2} (q/2)^n$. Since $c < q/2$, this strictly exceeds $c^{rd} w(1)$ for sufficiently large $r$, a contradiction.

This barrier applies to any fixed-depth induction whose invariant is valid for fractional clique packings. It does not rule out integer-program bounds, integral-code invariants, or semidefinite relaxations such as the full Lovász theta SDP on $C_q^n[S]$, which can strictly separate integral parity-tree codes from fractional clique packings.
