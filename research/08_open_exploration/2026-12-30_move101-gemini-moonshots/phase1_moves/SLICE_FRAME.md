# Projection constraints without common word phases

The diagonal counterexample in [G285](TERNARY_FILTERS.md) fails
idempotence. We now impose exact inverse projections with the
correct integer ranks and Fourier diagonals, including all clique
unions across a linear number of exposed coordinates. Even adding
the two diagonal bounds from G285 still permits a model of size
$(1-o(1))T^{m+k}$. This is a relaxation at one fixed split.
We do not assert consistency over all coordinate splits.

Use the Fourier basis $S_5=\{-2,-1,0,1,2\}$, weights $w_j$, matrix H and filter
diagonal D from G285. All estimates below hold for sufficiently
large m. The [checker](../checks/slice_frame.py) bounds the
numerical margins by rational intervals. All logarithms are natural.

### Setup and Statement

Let $\theta = 2\pi/7$, $\zeta = e^{i\theta}$, and $T = \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$. Set
$$c = \frac{T}{7} = \frac{\cos(\pi/7)}{1+\cos(\pi/7)}, \qquad d = \frac{1-c}{2} = \frac{1}{2(1+\cos(\pi/7))},$$
so that $c + 2d = 1$ and $0 < d < c < 1/2$. Numerically $c \in (0.473, 0.474)$, $d \in (0.263, 0.264)$, and $T \in (3.317, 3.318)$. For each $i \in \mathbb{Z}_7$, define the unit vector
$$q_i = \big(\sqrt{c},\, \sqrt{d}\,\zeta^{3i},\, \sqrt{d}\,\zeta^{-3i}\big)^T \in \mathbb{C}^3.$$
For any $i, j \in \mathbb{Z}_7$,
$$\langle q_i, q_j \rangle = c + 2d\cos\!\left(\frac{6\pi(j-i)}{7}\right),$$
which equals $1$ when $i = j$ and vanishes when $j - i \equiv \pm 1 \pmod 7$ because $\cos(6\pi/7) = -\cos(\pi/7)$. For a prefix $a = (a_1, \dots, a_k) \in \mathbb{Z}_7^k$, form the tensor product
$$q_a = \bigotimes_{r=1}^k q_{a_r} \in (\mathbb{C}^3)^{\otimes k}.$$
Index the standard basis of $(\mathbb{C}^3)^{\otimes k}$ by umbrella frequency patterns $\omega \in \Omega = \{0, +1, -1\}^k$, with pattern weight
$$p_\omega = c^{z(\omega)} d^{k - z(\omega)}, \qquad z(\omega) = |\{r \in [k] \mid \omega_r = 0\}|.$$
Every prefix $a \in \mathbb{Z}_7^k$ satisfies $|(q_a)_\omega|^2 = p_\omega$ for all $\omega \in \Omega$. Moreover, if $a, b \in \mathbb{Z}_7^k$ are distinct and confusable (adjacent in $C_7^{\boxtimes k}$), then $a_r - b_r \equiv \pm 1 \pmod 7$ in some coordinate $r$, so $\langle q_a, q_b \rangle = 0$.

**Theorem.** Let m be sufficiently large, $k = \lfloor 0.001 m \rfloor$, and $L = \lfloor (1-e^{-0.001m}) c^k T^m \rfloor$. There exists an isometry $U \in \mathbb{C}^{S_5^m \times (L \cdot 3^k)}$ with $U^* U = I_{L \cdot 3^k}$ such that the operators
$$Y_a = U (q_a q_a^* \otimes I_L) U^*, \qquad a \in \mathbb{Z}_7^k,$$
satisfy three properties.
1. Each $Y_a$ is an orthogonal projection of rank $L$ on $\mathbb{C}^{S_5^m}$.
2. For all distinct confusable prefixes $a, b \in \mathbb{Z}_7^k$, we have $Y_a Y_b = 0$.
3. For every $a \in \mathbb{Z}_7^k$ and every suffix frequency $\xi \in S_5^m$, the diagonal entry is
$$(Y_a)_{\xi,\xi} = b_\xi = L \prod_{r=1}^m w_{\xi_r}.$$

---

### Reduction to a Weighted Frame Matrix

Index the $L \cdot 3^k$ columns of $U$ by pairs $(\omega, \ell) \in \Omega \times \{1, \dots, L\}$, grouped by pattern $\omega$ with $\omega = 0^k$ first and ordered by copy index $\ell = 1, \dots, L$ within each pattern. Define the rescaled matrix $V \in \mathbb{R}^{S_5^m \times (L \cdot 3^k)}$ by
$$v_{\xi, (\omega, \ell)} = \sqrt{p_\omega}\, u_{\xi, (\omega, \ell)}.$$
Then $U^* U = I$ is equivalent to the columns of $V$ being mutually orthogonal with squared Euclidean norm $\|v_{\cdot, (\omega, \ell)}\|_2^2 = p_\omega$ (the capacity of column $(\omega, \ell)$). The diagonal of $Y_a$ is
$$(Y_a)_{\xi,\xi} = \sum_{\ell=1}^L \left|\sum_{\omega \in \Omega} u_{\xi, (\omega, \ell)} (q_a)_\omega\right|^2.$$
If every row $\xi \in S_5^m$ has at most one nonzero entry in each copy $\ell \in \{1, \dots, L\}$, all cross terms vanish identically and
$$(Y_a)_{\xi,\xi} = \sum_{\omega \in \Omega} \sum_{\ell=1}^L |u_{\xi, (\omega, \ell)}|^2 |(q_a)_\omega|^2 = \sum_{\omega \in \Omega} \sum_{\ell=1}^L v_{\xi, (\omega, \ell)}^2 = \|v_{\xi, \cdot}\|_2^2$$
holds simultaneously for every $a \in \mathbb{Z}_7^k$. Total desired row energy and total column capacity match identically, since
$$\sum_{\xi \in S_5^m} b_\xi = L \left(\sum_{j \in S_5} w_j\right)^m = L = L (c + 2d)^k = \sum_{\omega \in \Omega} \sum_{\ell=1}^L p_\omega.$$
Note also that $L \cdot 3^k \le (3c)^k T^m < 5^m$ for all $m \ge 1$.

---

### Choosing which rows to separate

Partition the suffix frequencies by their counts of each of the
five letters. A row belongs to R if its type contains fewer than
$e^{1.12m}$ rows or it belongs to a prescribed set of at most
$e^m$ exceptional rows. All other rows belong to S.
Each nonempty type within S retains at least $e^{1.12m}/2$
rows. There are at most
$(m+1)^5e^{1.12m}+e^m=o(L)$ rows in R. Call these rows large for the
construction below regardless of their energy. In particular
$2N_{\text{large}}<L$. Each has energy at most $c^k$.

Every row i of weight at most $0.30m$ is in R by the binomial
volume bound $h(0.30)+0.30\log4<1.12$ with binary entropy h.
Hence every remaining row i satisfies
$$
 b_i\le c^k(0.803)^{0.30m}<d^k/4,
 \qquad b_i/D_i\le(0.803/0.956)^{0.30m}< e^{-0.05m},
 \quad D_i=\prod_r d_{i_r}.
$$
Here $d_j$ with a subscript denotes the filter coefficient, and
$d$ without a subscript denotes the umbrella weight.
### Spectral Tetris Construction

List the large rows as $\xi^{(1)}, \dots, \xi^{(N_{\text{large}})}$ and list all tiny rows in non-decreasing order of energy, $0 < b_1 \le b_2 \le \dots \le b_{|S|} \le d^k / 4$.

**Stage 1 (Prefilling and draining large-row columns).** For each $j = 1, \dots, N_{\text{large}}$, place $\sqrt{b_{\xi^{(j)}}}$ in entry $(\xi^{(j)}, (0^k, j))$ of $V$. Since $b_{\xi^{(j)}} \le c^k$, column $(0^k, j)$ has nonnegative residual capacity $t_j = c^k - b_{\xi^{(j)}}$. Process $j = 1, \dots, N_{\text{large}}$ in order. If $t_j = 0$, column $(0^k, j)$ is already full. If $t_j > 0$, assign the next available tiny rows one by one exclusively to column $(0^k, j)$, putting $\sqrt{b_i}$ in entry $(\xi_i, (0^k, j))$ and subtracting $b_i$ from the residual $t$, until either $t = 0$ or the next tiny row $b_i$ satisfies $0 < t < b_i$. In the overflow case, take $b_i$ and the following tiny row $b_{i+1} \ge b_i$ and place a $2 \times 2$ block across columns $A = (0^k, j)$ and $B = (0^k, N_{\text{large}} + j)$ in rows $(i, i+1)$ given by
$$M = \begin{pmatrix} \sqrt{t}\cos\phi & -\sqrt{b_i + b_{i+1} - t}\sin\phi \\ \sqrt{t}\sin\phi & \sqrt{b_i + b_{i+1} - t}\cos\phi \end{pmatrix}, \qquad \sin^2\phi = \frac{b_i - t}{b_i + b_{i+1} - 2t}.$$
Because $0 < t < b_i \le b_{i+1}$, we have $0 < b_i - t < b_i + b_{i+1} - 2t$, so $\phi \in (0, \pi/2)$ is well defined. Direct inspection verifies that the two columns of $M$ are orthogonal with squared norms $t$ and $b_i + b_{i+1} - t$, and the two rows of $M$ have squared norms $b_i$ and $b_{i+1}$. Column $A$ is now full, while column $B$ loses $b_i + b_{i+1} - t < 2(d^k/4) = d^k/2 < c^k$ of its capacity. Thus column $B$ never overflows, retains remaining capacity at least $c^k - d^k/2 > d^k/2$, and has copy index $N_{\text{large}} + j \ne j$.

**Stage 2 (Sequential fill of remaining columns).** After Stage 1, columns $(0^k, 1), \dots, (0^k, N_{\text{large}})$ are completely full and never touched again. Order all remaining columns by taking $(0^k, N_{\text{large}} + 1), \dots, (0^k, L)$ followed by all patterns $\omega \ne 0^k$ in copy order $1, \dots, L$. Every column in this list has remaining capacity at least $\min(c^k - d^k/2, d^k) > d^k/2$. Moreover, every pair of consecutive columns in this list has distinct copy indices (consecutive copies $\ell, \ell+1$ within a pattern, and copy $L$ followed by copy $1$ across a pattern boundary, where $L \ge 2$).

Fill these remaining columns sequentially with the remaining tiny rows. Whenever a tiny row $b_i$ fits within the current column's residual $t$, place $\sqrt{b_i}$ in that column alone and reduce $t$ by $b_i$. Whenever $0 < t < b_i$ in a non-final column, place the same $2 \times 2$ block $M$ across the current column and the next column using $b_i$ and $b_{i+1} \ge b_i$. Because the next column has remaining capacity exceeding $d^k/2$ while $b_i + b_{i+1} - t < d^k/2$, no overflow into a third column can occur.

**Availability of $b_{i+1}$ and the final column.** At any step before the final column, total remaining row energy equals total remaining column capacity. Before the final column first receives a split block, it has remaining capacity exceeding $d^k/2 > b_i$. Thus at least one more tiny row $b_{i+1}$ remains whenever $0 < t < b_i$ occurs in a non-final column. Once the final column is reached, all prior columns are full, so the remaining tiny rows sum to the final column's remaining capacity exactly and fill it one by one with zero overflow.

Every row is supported on either one column or two columns with distinct copy indices, and the columns of $V$ are mutually orthogonal with squared norms $p_\omega$ (each large row is supported on a single column, so it does not affect orthogonality). Scaling column $(\omega, \ell)$ by $p_\omega^{-1/2}$ yields the desired isometry $U$, proving the theorem. $\blacksquare$


Let $\mathcal L(i)$ be the copy labels of columns used by row i.
Two rows with disjoint labels have zero cross entry in every
$Y_a$. For each label the total energy of rows using it is at
most 3. Indeed its own columns have total capacity one. Each
column is incident to at most three split blocks (one in the
first stage and two in the second). Each such block can add
at most $d^k/2$ from other columns, so the bound follows
from $1+3\cdot3^k d^k/2<3$.

## Controlling all off-diagonal entries after averaging

Set $X_a=H^{\otimes m}\circ Y_a$. Positive semidefiniteness gives
$|(Y_a)_{ij}|\le\sqrt{b_i b_j}$. Also $|H_{jt}|<0.75$ for
different letters, and $b_i/D_i\le 1$ on all rows.

Let $X_B = \sum_{a \in B} X_a$ and decompose $X_B = \operatorname{diag}(X_B) + E_B$ into its diagonal and off-diagonal parts. Define the nonnegative symmetric matrix $M$ on $S_5^m$ by $M_{i,i} = 0$ and, for $i \ne j$,
$$
M_{i,j} = \frac{|H^{\otimes m}_{i,j}| \sqrt{b_i b_j}}{\sqrt{D_i D_j}}\,\mathbf{1}_{\mathcal{L}(i) \cap \mathcal{L}(j) \ne \emptyset}.
$$
Because $|(D^{\otimes m})^{-1/2} (X_a - \operatorname{diag}(X_a)) (D^{\otimes m})^{-1/2}| \le M$ entrywise for every $a$, and every prefix clique $B$ has size $|B| \le 2^k$, we have
$$
\left\|(D^{\otimes m})^{-1/2} E_B (D^{\otimes m})^{-1/2}\right\| \le |B|\,\|M\| \le 2^k \|M\|.
$$
Split $M = M_{\mathrm{far}} + M_{RR} + M_{SS} + M_{RS} + M_{SR}$, where $M_{\mathrm{far}}$ retains pairs with $d_H(i,j) > 0.20 m$, and the remaining four blocks partition pairs with $1 \le d_H(i,j) \le 0.20 m$ according to $R$ and $S$.

#### Far pairs

For $d_H(i,j) > 0.20 m$, we have $|H^{\otimes m}_{i,j}| \le 0.75^{0.20 m}$ and $\sqrt{D_i D_j} \ge 0.956^m$. Applying the symmetric weighted Schur test with weights $u_i = \sqrt{b_i}$ gives, for every $i \in S_5^m$,
$$
\sum_{j} (M_{\mathrm{far}})_{i,j} \frac{\sqrt{b_j}}{\sqrt{b_i}}
\le \frac{0.75^{0.20 m}}{0.956^m} \sum_{j \mid \mathcal{L}(i) \cap \mathcal{L}(j) \ne \emptyset} b_j
\le 6 \left(\frac{0.75^{0.20}}{0.956}\right)^m,
$$
since $|\mathcal{L}(i)| \le 2$ and each label contributes at most $3$ to the sum of $b_j$. Hence $\|M_{\mathrm{far}}\| \le 6 (0.75^{0.20} / 0.956)^m$.

#### Rare-to-rare near pairs

Distinct rare rows have disjoint single labels, so $M_{RR} = 0$.

#### Permuting rows within types

Independently permute whole rows of U uniformly within each type
of S. This keeps all column inner products and required diagonals.
For every row i and every possible copy label $\ell$ let
$$
 Z_{i,\ell}=\sum_{j\in S:\ d_H(i,j)\le0.20m,\ \ell\in\mathcal L(j)} b_j/D_j .
$$
A ball has at most $\exp(0.79m)$ points since
$h(0.20)+0.20\log4<0.79$. Therefore each row in S lands
inside a given ball with probability at most $2e^{-0.33m}$.
The expectation of Z is at most $6e^{-0.33m}0.956^{-m}$.

After scaling by $e^{0.05m}$ each individual weight lies in
$[0,1]$. Within a type, the probability that any t specified rows
all land inside the ball is at most the product of the individual
probabilities by sampling without replacement. Expand the exponential
moment of the scaled sum as a product of factors
$1+(e^w-1)1_{\text{hit}}$ with scaled weight w. All coefficients
are nonnegative, so the moment is at most the independent bound
$\exp((e-1)e^{0.05m}\mathbb E Z)$, using $e^w-1\le(e-1)w$.
Thus the probability that $Z_{i,\ell}>e^{-0.045m}$ is at most
$\exp(-e^{0.005m}+o(1))$. A union bound over all $5^m L$ choices
suffices, even though the labels of i may themselves be random.

#### Near small-to-small and rare-to-small blocks

Fix this permutation. On $M_{SS}$, the symmetric weighted Schur test with weights $u_i = \sqrt{b_i / D_i}$ and $|H^{\otimes m}_{i,j}| \le 1$ gives, for every $i \in S$,
$$
\sum_{j \in S} (M_{SS})_{i,j} \frac{\sqrt{b_j / D_j}}{\sqrt{b_i / D_i}}
\le \sum_{\ell \in \mathcal{L}(i)} Z_{i,\ell} \le 2 e^{-0.045 m},
$$
so $\|M_{SS}\| \le 2 e^{-0.045 m}$.

On the rectangular block $M_{RS}$, apply the weighted Schur test with $u_i = \sqrt{b_i / D_i}$ for $i \in R$ and $v_j = \sqrt{b_j / D_j}$ for $j \in S$. For each $i \in R$, its single label $\ell(i)$ gives
$$
\frac{1}{u_i} \sum_{j \in S} (M_{RS})_{i,j} v_j \le Z_{i,\ell(i)} \le e^{-0.045 m}.
$$
For each $j \in S$, its label set $\mathcal{L}(j)$ has size at most $2$, and since rare rows have separate single labels, at most $2$ rare rows $i \in R$ satisfy $\mathcal{L}(i) \cap \mathcal{L}(j) \ne \emptyset$. Using $|H^{\otimes m}_{i,j}| \le 1$ and $b_i / D_i \le 1$ for every $i \in R$, we obtain
$$
\frac{1}{v_j} \sum_{i \in R} (M_{RS})_{i,j} u_i
= \sum_{i \in R \cap B(j, 0.20 m)} |H^{\otimes m}_{i,j}| \frac{b_i}{D_i}\,\mathbf{1}_{\mathcal{L}(i) \cap \mathcal{L}(j) \ne \emptyset}
\le 2.
$$
Hence $\|M_{RS}\| = \|M_{SR}\| \le \sqrt{2 e^{-0.045 m}} = \sqrt{2}\, e^{-0.0225 m}$.

Adding the blocks yields $\|M\|<e^{-0.005m}$ for large m.
This bound controls every prefix at once. Here M denotes the
entrywise majorant, independently of the earlier two-row blocks.

## Full projection and simultaneous tests

Let $n=m+k$, $F=\operatorname{diag}(w_j)$, $b=L F^{\otimes m}$,
$r_j=w_j/w_0$ and $r_\xi=\prod_i r_{\xi_i}$. Use
$K=4(1+r_1)$, $q=199/200$ and $d_j$ as in G285.
The preceding construction gives
$$
\|(D^{\otimes m})^{-1/2}(X_a-b)(D^{\otimes m})^{-1/2}\|
 \le e^{-0.005m}. \tag{A1}
$$
Write $\mathcal L$ for suffix weight at most $0.30m$.
The principal block of $Y_a$ there equals the diagonal matrix
$b_{\mathcal L}$ since these rows have distinct copy labels.
Here $v_x=(\sqrt{w_j}\zeta^{jx})_{j\in S_5}$ on one letter
and $v_a=\bigotimes_i v_{a_i}$ on words.

### 1. Assembled Projection $Y$ and Post-Shift Norm

Define $Y = \sum_{a \in \mathbb{Z}_7^k} v_a v_a^* \otimes Y_a$ on $(\mathbb{C}^{S_5})^{\otimes n}$.

* **Projection.** Each summand $v_a v_a^* \otimes Y_a$ is an orthogonal projection since $\|v_a\| = 1$ and $Y_a^2 = Y_a$. For $a \ne a'$, either $a, a'$ are separated in $C_7^{\boxtimes k}$ (so $\langle v_a, v_{a'} \rangle = 0$) or confusable (so $Y_a Y_{a'} = 0$). Hence the summands are mutually orthogonal, and $Y^2 = Y = Y^*$.
* **Rank.** $\operatorname{rank}(Y) = \operatorname{tr}(Y) = \sum_{a \in \mathbb{Z}_7^k} \operatorname{tr}(v_a v_a^*)\operatorname{tr}(Y_a) = 7^k L$. Set $M_{\mathrm{eff}} = 7^k L$ and $e^{-\Delta} = M_{\mathrm{eff}}/T^n = 7^k L / T^{m+k}$.
* **Diagonal.** Since $(v_a v_a^*)_{\eta,\eta} = (F^{\otimes k})_{\eta,\eta}$ for every $a$,
  $$\operatorname{diag}(Y) = \sum_{a \in \mathbb{Z}_7^k} F^{\otimes k} \otimes \operatorname{diag}(Y_a) = 7^k L F^{\otimes n} = M_{\mathrm{eff}} F^{\otimes n}.$$
* **Ternary-shift norm.** Let $W = Y \circ H^{\otimes n} = \sum_{a \in \mathbb{Z}_7^k} A_a \otimes X_a$, where $A_a = (v_a v_a^*) \circ H^{\otimes k} = \bigotimes_{i=1}^k A_{a_i}$. Testing the constant Fourier vector $e_0$ (using $H_{0,0} = 1$) gives
  $$\|W\| \ge W_{0,0} = Y_{0,0} = \frac{7^k L}{T^{m+k}} = \frac{L}{c^k T^m} \ge 1 - e^{-0.001 m} - c^{-k} T^{-m} \xrightarrow[m\to\infty]{} 1,$$
  since $c^{-k} T^{-m} = (7/T)^k T^{-m} \le \exp\!\big(m(0.001\log(7/T) - \log T)\big) \ll e^{-0.001 m}$.

---

### 2. Full Diagonal Bounds on $W$

Hypothesis (A1) implies $X_a \preceq b + e^{-0.005 m} D^{\otimes m}$. Since $A_a \succeq 0$ and $\sum_{a \in \mathbb{Z}_7^k} A_a = (7F)^{\otimes k} = T^k \operatorname{diag}(r_\eta)$,
$$W = \sum_{a \in \mathbb{Z}_7^k} A_a \otimes X_a \preceq (7F)^{\otimes k} \otimes \big(b + e^{-0.005 m} D^{\otimes m}\big) = e^{-\Delta}\operatorname{diag}_{\zeta \in S_5^n}(r_\zeta) + T^k e^{-0.005 m} \operatorname{diag}(r_\eta) \otimes D^{\otimes m}. \tag{B}$$
Because $k \le 0.001 m$ and $\log T < 1.2$,
$$T^k e^{-0.005 m} \le e^{(0.001\log T - 0.005)m} \le e^{-0.0038 m} \ll e^{-0.001 m}.$$
From $e^{-\Delta} = L/(c^k T^m) \le 1 - e^{-0.001 m}$:

1. **High-frequency bound ($W \preceq D^{\otimes n} \preceq \operatorname{diag}(q^{|\zeta|})$).** Since $r_j \le d_j$ for all $j \in S_5$, both $\operatorname{diag}(r_\zeta) \preceq D^{\otimes n}$ and $\operatorname{diag}(r_\eta) \otimes D^{\otimes m} \preceq D^{\otimes n}$. By (B),
   $$W \preceq \big(1 - e^{-0.001 m} + T^k e^{-0.005 m}\big) D^{\otimes n} \preceq D^{\otimes n}$$
   for all sufficiently large $m$.
2. **Fourth-moment bound (4) on $W$.** Since $r_j, d_j \le 1 \le K^{\mathbf{1}_{j\ne 0}}$ ($K = 4(1+r_1) > 7$), (B) gives
   $$W \preceq \big(e^{-\Delta} + T^k e^{-0.005 m}\big) \operatorname{diag}(K^{|\zeta|}).$$
   For $p = e^{-\Delta} \in [\tfrac{1}{2}, 1 - e^{-0.001 m}]$, the slack is $\sqrt{p} - p = \frac{p(1-p)}{\sqrt{p}+p} \ge \frac{1}{4} e^{-0.001 m} \gg T^k e^{-0.005 m}$, so $W \preceq e^{-\Delta/2}\operatorname{diag}(K^{|\zeta|})$ for all sufficiently large $m$.

---

### 3. Pre-Shift Fourth-Moment Bound (4) on $Y$

Split $S_5^m = \mathcal{L} \sqcup \mathcal{H}$ with $\mathcal{H} = \{\xi \in S_5^m : |\xi| > 0.30 m\}$, and let $P_{\mathcal{L}}, P_{\mathcal{H}}$ project onto $\mathbb{C}^{S_5^k} \otimes \mathbb{C}^{\mathcal{L}}$ and $\mathbb{C}^{S_5^k} \otimes \mathbb{C}^{\mathcal{H}}$.

Since $\sum_{x \in \mathbb{Z}_7} v_x v_x^* = 7F$ by character orthogonality on $\mathbb{Z}_7$, we have $\sum_{a \in \mathbb{Z}_7^k} v_a v_a^* = (7F)^{\otimes k}$. By the distinct labels on low weights, $(Y_a)_{\mathcal{L},\mathcal{L}} = b_{\mathcal{L}}$ is independent of $a$, so
$$P_{\mathcal{L}} Y P_{\mathcal{L}} = (7F)^{\otimes k} \otimes b_{\mathcal{L}} = 7^k L (F^{\otimes n})_{\mathcal{L}} = e^{-\Delta} \operatorname{diag}_{\mathcal{L}}(r_\zeta).$$
Because $0 \preceq Y \preceq I$, the block PSD Cauchy–Schwarz inequality gives, for any $\varepsilon > 0$,
$$Y \preceq (1 + \varepsilon) P_{\mathcal{L}} Y P_{\mathcal{L}} + (1 + \varepsilon^{-1}) P_{\mathcal{H}} Y P_{\mathcal{H}} \preceq (1 + \varepsilon) e^{-\Delta} \operatorname{diag}_{\mathcal{L}}(r_\zeta) + (1 + \varepsilon^{-1}) P_{\mathcal{H}}.$$
Choose $\varepsilon = e^{\Delta/2} - 1$. Then:
* On $\mathcal{L}$: $(1 + \varepsilon) e^{-\Delta} \operatorname{diag}_{\mathcal{L}}(r_\zeta) = e^{-\Delta/2}\operatorname{diag}_{\mathcal{L}}(r_\zeta) \preceq e^{-\Delta/2}\operatorname{diag}_{\mathcal{L}}(K^{|\zeta|})$.
* On $\mathcal{H}$: Since $e^{-\Delta} \le 1 - e^{-0.001 m}$, we have $\Delta \ge e^{-0.001 m}$ and $\varepsilon \ge \Delta/2 \ge \frac{1}{2} e^{-0.001 m}$, so $1 + \varepsilon^{-1} \le 3 e^{0.001 m}$. Meanwhile, for every $\zeta = (\eta,\xi)$ with $\xi \in \mathcal{H}$, $|\zeta| \ge |\xi| > 0.30 m$ and $K > 7$, so for large $m$ (with $e^{-\Delta/2} \ge \frac{1}{2}$),
  $$e^{-\Delta/2} K^{|\zeta|} \ge \tfrac{1}{2} \cdot 7^{0.30 m} > \tfrac{1}{2} e^{0.58 m} \gg 3 e^{0.001 m} \ge 1 + \varepsilon^{-1}.$$

Thus $Y \preceq e^{-\Delta/2} \operatorname{diag}_{\zeta \in S_5^n}(K^{|\zeta|})$ for all sufficiently large $m$.

---

### 4. Analogous Clique Sums

Let $B \subseteq \mathbb{Z}_7^k$ be any nonempty clique of confusable prefixes ($1 \le |B| \le 2^k$), and set $Y_B = \sum_{a \in B} Y_a$, $X_B = \sum_{a \in B} X_a = Y_B \circ H^{\otimes m}$, $M_B = |B| L$, and $e^{-\Delta_B} = M_B / T^m$.

* **Projection & mass.** Pairwise orthogonality on confusable prefixes makes $Y_B$ an orthogonal projection of rank $M_B$ with $\operatorname{diag}(Y_B) = |B| b = M_B F^{\otimes m}$ and
  $$\tfrac{1}{2} c^k \le e^{-\Delta_B} = \frac{|B| L}{T^m} \le (1 - e^{-0.001 m})\left(\frac{2T}{7}\right)^k \le 1 - e^{-0.001 m}$$
  for large $m$ (since $2T/7 < 0.95 < 1$).
* **Post-shift diagonal bounds on $X_B$.** Summing (A1) over $a \in B$ yields
  $$X_B \preceq |B| b + |B| e^{-0.005 m} D^{\otimes m} = e^{-\Delta_B}\operatorname{diag}_{\xi \in S_5^m}(r_\xi) + |B| e^{-0.005 m} D^{\otimes m}.$$
  Since $|B| e^{-0.005 m} \le 2^k e^{-0.005 m} \le e^{-0.0043 m}$:
  * High-frequency slack is $1 - e^{-\Delta_B} \ge e^{-0.001 m} \gg e^{-0.0043 m}$, giving $X_B \preceq D^{\otimes m} \preceq \operatorname{diag}(q^{|\xi|})$.
  * Fourth-moment slack is $e^{-\Delta_B/2} - e^{-\Delta_B} \ge \frac{1}{2} e^{-\Delta_B}(1 - e^{-\Delta_B}) \ge \frac{1}{4} c^k e^{-0.001 m} \ge \frac{1}{4} e^{-0.0018 m} \gg e^{-0.0043 m}$, giving $X_B \preceq e^{-\Delta_B/2}\operatorname{diag}(K^{|\xi|})$.
  * Combining the two bounds by Hölder's inequality (as in G285) yields $\|X_B\| \le (M_B / T^m)^{1/800}$.
* **Pre-shift fourth-moment bound on $Y_B$.** On $\mathcal{L}$, $(Y_B)_{\mathcal{L},\mathcal{L}} = |B| b_{\mathcal{L}} = e^{-\Delta_B}\operatorname{diag}_{\mathcal{L}}(r_\xi)$. The same $2 \times 2$ block argument with $\varepsilon = e^{\Delta_B/2} - 1 \ge \frac{1}{2} e^{-0.001 m}$ compares $1 + \varepsilon^{-1} \le 3 e^{0.001 m}$ against $e^{-\Delta_B/2} K^{|\xi|} \ge \sqrt{c^k/2}\, 7^{0.30 m} \ge \frac{1}{\sqrt{2}} e^{(0.58 - 0.0004)m}$, proving $Y_B \preceq e^{-\Delta_B/2}\operatorname{diag}_{\xi \in S_5^m}(K^{|\xi|})$ for all sufficiently large $m$.


## A test that detects every member of this family

In this section S denotes the five frequencies and U,V denote
letter sets, independently of the frame notation. Set
$\theta=2\pi/7$. The test uses one chosen pair per difference.
## 1. Difference-Covering Pair Set

Let $S = \{-2, -1, 0, 1, 2\} \subset \mathbb{Z}_7$, $U = \{0, 1, 2\} \subset S$, and $V = \{-2, 0, 2\} \subset S$.
Every residue $d \in \mathbb{Z}_7$ is realized as $u - v \pmod 7$ for some $(u, v) \in U \times V$, via the canonical choice
$$
\begin{aligned}
0 &\mapsto (0, 0), & 1 &\mapsto (1, 0), & 2 &\mapsto (2, 0), & 3 &\mapsto (1, -2), \\
4 &\mapsto (2, -2), & 5 &\mapsto (0, 2), & 6 &\mapsto (1, 2).
\end{aligned}
$$
Applying this map coordinatewise to $d \in \mathbb{Z}_7^m$ produces a set $\mathcal{P} = \{(i(d), j(d)) \mid d \in \mathbb{Z}_7^m\} \subseteq U^m \times V^m$ containing exactly one pair per difference $i(d) - j(d) \equiv d \pmod 7$.
Let $\mathcal{P}^* = \mathcal{P} \setminus \{(i(0), j(0))\}$ denote the $7^m - 1$ pairs with nonzero difference.

## 2. Exact Parseval Identity for Codes and Clique Unions

For any positive semidefinite matrix $X \in \mathbb{C}^{S^m \times S^m}$ with strictly positive diagonals on $U^m \cup V^m$, define the positive test functional
$$
\Phi(X) = \sum_{(i, j) \in \mathcal{P}^*} \frac{|X_{i, j}|^2}{|H^{\otimes m}_{i, j}|^2\, X_{i, i} X_{j, j}}.
$$
Because $H_{a, b} = \frac{1}{3}\sum_{t=0}^2 e^{i\theta(a-b)t}$ never vanishes on $S \times S$ (a nontrivial seventh root of unity is not a cube root of unity) and satisfies $H_{a, a} = 1$, every denominator is strictly positive.

Let $C \subset \mathbb{Z}_7^m$ be a separated code of size $L = |C| > 0$, with projection $Y = \Pi_C = \sum_{x \in C} v_x v_x^*$ of rank $L$ and ternary average $X = W(C) = Y \circ H^{\otimes m}$.
For all $i, j \in S^m$,
$$
Y_{i, j} = \sqrt{w_i w_j}\sum_{x \in C} e^{i\theta \langle i - j, x \rangle}, \qquad X_{i, i} = Y_{i, i} = L w_i > 0,
$$
where $w_i = \prod_{r=1}^m w_{i_r} > 0$.
Dividing out $H^{\otimes m}_{i, j}$ and normalizing by $\sqrt{X_{i, i} X_{j, j}} = L\sqrt{w_i w_j}$ gives
$$
\frac{X_{i, j}}{H^{\otimes m}_{i, j}\sqrt{X_{i, i} X_{j, j}}} = \frac{Y_{i, j}}{\sqrt{Y_{i, i} Y_{j, j}}} = \frac{1}{L}\sum_{x \in C} e^{i\theta \langle i - j, x \rangle}.
$$
As $(i, j)$ ranges over $\mathcal{P}^*$, the difference $d = i - j$ ranges once over $\mathbb{Z}_7^m \setminus \{0\}$.
By Parseval's identity on $\mathbb{Z}_7^m$,
$$
\sum_{d \in \mathbb{Z}_7^m} \left|\sum_{x \in C} e^{i\theta \langle d, x \rangle}\right|^2 = 7^m \sum_{x \in \mathbb{Z}_7^m} \mathbf{1}_C(x)^2 = 7^m L.
$$
Subtracting the $d = 0$ term $L^2$ and dividing by $L^2$ yields
$$
\Phi(X) = \frac{7^m L - L^2}{L^2} = \frac{7^m}{L} - 1.
$$
For any prefix clique $B$, the suffix codes $\{C_a \mid a \in B\}$ are pairwise disjoint and their union $C_B = \bigcup_{a \in B} C_a$ is a separated code of size $L_B = \sum_{a \in B} |C_a|$.
By linearity of the Schur product, $X_B = \sum_{a \in B} X_a = \Pi_{C_B} \circ H^{\otimes m} = W(C_B)$, so whenever $L_B > 0$,
$$
\Phi\!\left(\sum_{a \in B} X_a\right) = \frac{7^m}{L_B} - 1.
$$

## 3. Vanishing on Rare-Row Fake Projections

The type size of a row $i \in S^m$ is the size of its coordinate-permutation orbit (the multinomial coefficient of its symbol counts).
Every row $i \in U^m$ uses at most three symbols, so its type size is at most $3^m = e^{(\log 3)m} < e^{1.12 m}$ since $\log 3 \approx 1.0986 < 1.12$.
The same bound holds for every row $j \in V^m$.
Thus every row in $U^m \cup V^m$ is rare (type size $< e^{1.12 m}$).

Suppose $Y_a$ is a fake projection with $(Y_a)_{i, j} = 0$ whenever $i \neq j$ and both $i, j$ are rare, and let $X_a = Y_a \circ H^{\otimes m}$.
For every $(i, j) \in \mathcal{P}^*$, we have $i \in U^m$, $j \in V^m$, and $i - j \equiv d \neq 0 \pmod 7$, so $i \neq j$.
Hence $(Y_a)_{i, j} = 0$ and $(X_a)_{i, j} = 0$ on all of $\mathcal{P}^*$, giving
$$
\Phi(X_a) = 0, \qquad \Phi\!\left(\sum_{a \in B} X_a\right) = 0.
$$
By contrast, every actual code or nonempty clique union has $L \le \vartheta(C_7)^m < 3.32^m$, so $\Phi \ge (7/\vartheta(C_7))^m - 1 > 2.1^m - 1$.

The test reads the original projections or divides by the
nonzero shift factors. Tiny errors in the averaged matrices can
be amplified exponentially. We have no dimension-free stability
estimate. [Phase loss](PHASE_LOSS.md) already proves that full
difference consistency together with idempotence recovers a code.
The smaller test is necessary. Its sufficiency is open here.

## Balanced rectangles for exact recovery

There exist $A_m,B_m\subseteq S_5^m$ of size $O(m7^{m/2})$ each
with $A_m-B_m=\mathbb Z_7^m$. Thus for actual word sets a single
rectangle of the averaged matrix determines every entry. Divide
one entry per difference by $H^{\otimes m}_{ij}\sqrt{w_i w_j}$
to obtain the unnormalized Fourier transform, then invert to
recover the indicator. The exponent for the larger side is best
possible among difference covers since $|A_m||B_m|\ge7^m$.
This does not lower the number of differences read.

Take the first letter law $p=w$. For the second law put
$x=\cos(2\pi/7)$, $y=\cos(4\pi/7)$ and
$$
 q_0=0,\qquad q_{\pm1}=-y/(2(x-y)),\qquad q_{\pm2}=x/(2(x-y)).
$$
Its Fourier transform vanishes at $\pm1$, and that of p
vanishes outside $0,\pm1$ by the cosine formula for w.
The difference of independent letters is therefore uniform.
The checker verifies $\rho=\max(\|p\|_\infty,\|q\|_\infty)<7^{-1/2}$.

Draw two independent lists of $N=\lceil7^{m/2}\rceil$ independent
words with respective product laws. For a fixed difference let Z
count matching ordered index pairs and put $\mu=N^2/7^m$.
Then $\mathbb E Z=\mu$ and
$$
 \mathbb E Z^2\le \mu^2+\mu+2N^3 7^{-m}\rho^m.
$$
Disjoint index pairs are independent. For pairs sharing exactly
one index, condition on the first hit and its two words. The new
word has one required value of probability at most $\rho^m$.
The last term tends to zero. Cauchy–Schwarz gives hit probability
at least $\mu^2/\mathbb E Z^2>1/3$ eventually. In $6m$ independent
batches the probability of any missing difference is at most
$7^m(2/3)^{6m}<1$. Take the unions of the lists on each side.

Their combined size is below $e^m$ eventually. Prescribe their
union as exceptional rows before building the frame. Then all
nonzero differences on this rectangle again give zero entries in
every slice and clique sum. The frame thus violates even this
smaller version of the Parseval test. Exact recovery uses the
complex entries and the promise of a word set. The scalar sum
alone gives no such recovery.
