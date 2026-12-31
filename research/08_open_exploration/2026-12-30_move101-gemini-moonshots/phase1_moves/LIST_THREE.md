# Three words per box cannot attain capacity

Use the [fixed list test](FIXED_SPLIT.md#fixed-list-sizes).
The four-letter argument below is the classical
[Fredman–Komlós perfect hashing bound](https://arxiv.org/abs/1805.04151).
The random restriction lets us use it on each seven-letter fiber.
Both estimates here concern the list condition alone.

### Theorem 1 (Exponential Gap for $L = 3$)
Let $A \subseteq [7]^t$ satisfy $|A \cap S| \le 3$ for every Cartesian product of triples $S = S_1 \times \dots \times S_t$ ($S_i \in \binom{[7]}{3}$). Then
$$|A| \le \left(\frac{7}{4} \cdot 2^{3/8} + o(1)\right)^t, \qquad \frac{7}{4}\cdot 2^{3/8} \approx 2.26947 < \frac{7}{3} \approx 2.3333333.$$

#### Proof
Note that $|A \cap S| \le 3$ for all $S \in \binom{[7]}{3}^t$ is equivalent to: every $4$ distinct words in $A$ take $4$ distinct values in at least one coordinate $i \in [t]$.

**1. Random $4$-letter restriction.**
Independently for each $i \in [t]$, choose $U_i \in \binom{[7]}{4}$ uniformly at random, and set $U = U_1 \times \dots \times U_t$. Each $x \in A$ lies in $U$ with probability $(4/7)^t$, so $\mathbb{E}[|A \cap U|] = (4/7)^t |A|$. Fix a realization $U$ with $|B| \ge (4/7)^t |A|$, where $B = A \cap U$. Relabeling each $U_i$ to $[4]$, we obtain $B \subseteq [4]^t$ in which every $4$ distinct words take all $4$ values in some coordinate.

**2. Hansel-type bound via two frozen words and a random side.**
Let $M = |B|$ (assuming $M \ge 4$, else the theorem is trivial). Fix any ordered pair of distinct words $(x, y) \in B^2$, and set $E(x, y) = \{i \in [t] : x_i \ne y_i\}$. For each $z \in B \setminus \{x, y\}$, define
$$m_{x,y}(z) = \big|\{i \in E(x, y) : z_i \notin \{x_i, y_i\}\}\big|.$$
Independently for each $i \in E(x, y)$, choose one symbol $c_i \in [4] \setminus \{x_i, y_i\}$ uniformly at random (two choices, probability $1/2$ each). Call $z \in B \setminus \{x, y\}$ *captured* if $z_i \in \{x_i, y_i, c_i\}$ for all $i \in E(x, y)$.

No two distinct $z, w \in B \setminus \{x, y\}$ can be simultaneously captured. For $i \in E(x, y)$ we would have $\{x_i, y_i, z_i, w_i\} \subseteq \{x_i, y_i, c_i\}$ (size $\le 3$), and for $i \notin E(x, y)$ we have $x_i = y_i$ (size $\le 3$), contradicting the $4$-distinctness property of $B$.

Thus the capture events for $z \in B \setminus \{x, y\}$ are pairwise disjoint. Each $z$ is captured with probability $2^{-m_{x,y}(z)}$, so
$$\sum_{z \in B \setminus \{x, y\}} 2^{-m_{x,y}(z)} \le 1.$$
By Jensen's inequality on the convex function $u \mapsto 2^{-u}$,
$$(M - 2) \cdot 2^{-\bar{m}(x,y)} \le 1 \implies \log_2(M - 2) \le \bar{m}(x,y) := \frac{1}{M - 2}\sum_{z \in B \setminus \{x,y\}} m_{x,y}(z).$$

**3. Uniform marginal maximum via elementary symmetric polynomials.**
Averaging $\bar{m}(x, y)$ over all $M(M - 1)$ ordered distinct pairs $(x, y) \in B^2$ gives
$$\min_{x \ne y} \bar{m}(x, y) \le \frac{1}{M(M-1)(M-2)} \sum_{i=1}^t N_i,$$
where $N_i$ is the number of ordered triples $(x, y, z) \in B^3$ of distinct words with $x_i, y_i, z_i$ all distinct. Since $x_i, y_i, z_i$ being all distinct already forces $x, y, z$ to be distinct, letting $p_{i,a} = |\{x \in B : x_i = a\}| / M$ ($a \in [4]$), we have
$$N_i = 6 M^3 e_3(p_{i,1}, p_{i,2}, p_{i,3}, p_{i,4}), \qquad e_3(p_1, p_2, p_3, p_4) = \sum_{1 \le a < b < c \le 4} p_a p_b p_c.$$
On the simplex $\Delta_3 = \{p \in [0,1]^4 : \sum_{a=1}^4 p_a = 1\}$, replacing any unequal pair $(p_a, p_b)$ by their average $(\bar{p}, \bar{p})$ with $\bar{p} = (p_a + p_b)/2$ changes $e_3$ by
$$\Delta e_3 = (\bar{p}^2 - p_a p_b)(p_c + p_d) = \frac{(p_a - p_b)^2}{4}(p_c + p_d) \ge 0.$$
Hence $e_3$ is maximized on $\Delta_3$ at the uniform vector $(1/4, 1/4, 1/4, 1/4)$, giving
$$6 e_3(p_{i,1}, p_{i,2}, p_{i,3}, p_{i,4}) \le 6 \binom{4}{3} \left(\frac{1}{4}\right)^3 = \frac{3}{8}.$$
Summing over $i = 1, \dots, t$,
$$\log_2(M - 2) \le \frac{M^2}{(M - 1)(M - 2)} \cdot \frac{3}{8} t.$$
For $M \ge 2t$ (with $t$ large), $\frac{M^2}{(M-1)(M-2)} = 1 + O(1/t)$, so $M = |B| \le O(2^{3t/8})$. For smaller M the same bound follows from $2t=O(2^{3t/8})$. Combining with $|A| \le (7/4)^t |B|$ yields
$$|A| \le O\!\left(\left(\frac{7}{4}\cdot 2^{3/8}\right)^t\right). \qquad \square$$

## Critical split

At $T=\vartheta(C_7)$ and $\lambda=\log_3(3T/7)$ take
$\ell=\lfloor\lambda n\rfloor$ and $t=n-\ell$.
Applying Theorem 1 to every suffix fiber gives
$$|C| = \sum_{y \in [7]^\ell} |A_y| \le O\!\left(\left(7^\lambda \left(\frac{7}{4}\cdot 2^{3/8}\right)^{1-\lambda}\right)^n\right) = O\!\left(\left(T \cdot \left(\frac{3}{4}\cdot 2^{3/8}\right)^{1-\lambda}\right)^n\right).$$

The base is $7\cdot 2^{-13(1-\lambda)/8}\approx3.2556792$.
For an exact comparison $x=\cos(\pi/7)$ is the root of
$8x^3-4x^2-4x+1$ above $\sqrt{3}/2$ by the triple and quadruple
angle formulas. The polynomial is increasing there and positive
at $901/1000$, so $3T/7<2703/1901$. Integer powers give
$(2703/1901)^{2000}<3^{641}$, hence $\lambda<641/2000$, and
$7^{16000}1000^{16000}<3257^{16000}2^{13\cdot1359}$.
The base is therefore below 3.257. This excludes $L\le3$ for
attainment of the [known lower rate](OCEAN_HULL.md). It places
no upper bound on unrestricted capacity.

## Why a uniform list loss needs additional information

The next example imposes no separation. Taking a Cartesian
product with the full suffix alphabet shows why a bound valid
for arbitrary sets on each fiber cannot yield a loss uniform in L.

### Theorem 2 (General-$L$ Random Alteration Lower Bound with Duplicates Addressed)
For every fixed integer $L \ge 3$ and all sufficiently large $t$, there exists a code $A \subseteq [7]^t$ of distinct words with $|A \cap S| \le L$ for all $S \in \binom{[7]}{3}^t$ and
$$|A| \ge \frac{1}{2}\left\lfloor \left(\frac{(L+1)!}{4}\right)^{1/L} p_L^{-t/L} \right\rfloor = \Omega_L\!\left(\left(\frac{7}{3}\cdot 15^{-1/L}\right)^t\right),$$
so the rate loss below $\ln(7/3)$ is at most $\frac{\ln 15}{L} = O(1/L)$.

#### Proof
Draw $X^{(1)}, \dots, X^{(N)} \in [7]^t$ i.i.d. uniformly. For a fixed $(L+1)$-tuple of indices, the probability that in one coordinate they take $\le 3$ distinct values is, by inclusion-exclusion,
$$p_L = \frac{35 \cdot 3^{L+1} - 84 \cdot 2^{L+1} + 70}{7^{L+1}} < 35 \left(\frac{3}{7}\right)^{L+1},$$
and since $L \ge 3$, $p_L > (3/7)^{L+1}$, so $p_L^{-1/L} < (7/3)^{1 + 1/L} \le (7/3)^{4/3} < 3.1 < 7$.

Form $A \subseteq [7]^t$ by deleting the following words.

1. one word from every duplicate pair $1 \le u < v \le N$ with $X^{(u)} = X^{(v)}$, and
2. one word from every bad $(L+1)$-tuple $1 \le u_1 < \dots < u_{L+1} \le N$ satisfying $|\{X^{(u_1)}_i, \dots, X^{(u_{L+1})}_i\}| \le 3$ for all $i \in [t]$.

The surviving words are pairwise distinct and satisfy $|A \cap S| \le L$ for every $S \in \binom{[7]}{3}^t$. Set $N = \left\lfloor \left(\frac{(L+1)!}{4}\right)^{1/L} p_L^{-t/L} \right\rfloor$. The two deletion counts have the following bounds.

- $\mathbb{E}[\text{bad }(L+1)\text{-tuples}] = \binom{N}{L+1} p_L^t \le \frac{N^{L+1}}{(L+1)!} p_L^t \le \frac{N}{4}$,
- $\mathbb{E}[\text{duplicate pairs}] = \binom{N}{2} 7^{-t} \le \frac{N}{2} \cdot \left(N \cdot 7^{-t}\right) = O_L\!\left(N \cdot (3.1/7)^t\right) \le \frac{N}{4}$ for all sufficiently large $t$.

Hence $\mathbb{E}[|A|] \ge N - \frac{N}{4} - \frac{N}{4} = \frac{N}{2}$, and there exists a realization $A$ with $|A| \ge N/2$. Finally, $p_L^{-1/L} > 35^{-1/L}(7/3)^{1 + 1/L} = \frac{7}{3} \cdot 15^{-1/L}$. $\square$
