# Handle-Projection Obstruction for Single-Input Parity Predictions on $C_7$

## 1. Spectral Setup and Real Vandermonde Support Lemma

Identify $V(C_7) = \mathbb{Z}_7$ with edges $x \sim y \iff x - y \equiv \pm 1 \pmod 7$. The adjacency matrix $A$ has eigenvalues $2\cos(2\pi k/7)$ for $k \in \{0, \pm 1, \pm 2, \pm 3\}$, with minimum eigenvalue $\lambda_{\min}(A) = -2\cos(\pi/7)$ at $k = \pm 3$. The Lovász theta number is
$$
\vartheta(C_7) = \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \approx 3.31767.
$$
Define the positive semidefinite matrix
$$
K = \frac{\vartheta(C_7)}{7}\left(I + \frac{1}{2\cos(\pi/7)} A\right).
$$
Then $K \succeq 0$ has rank $5$, $K_{xx} = \vartheta(C_7)/7$, $K_{xy} = 0$ for all distinct nonadjacent symbols, and $K\mathbf{1} = \mathbf{1}$. Its range $\mathrm{ran}(K) \subset \mathbb{R}^{\mathbb{Z}_7}$ is the $5$-dimensional real subspace spanned by Fourier modes $k \in \{0, \pm 1, \pm 2\}$, and $\ker(K)$ is the $2$-dimensional subspace spanned by $k = \pm 3$.

Factor $K = M^\top M$ with $M \in \mathbb{R}^{5 \times 7}$ and columns $w_x = M e_x \in \mathbb{R}^5$. Setting
$$
v_x = \sqrt{\frac{7}{\vartheta(C_7)}}\, w_x \in \mathbb{R}^5 \qquad (x \in \mathbb{Z}_7)
$$
gives an orthonormal representation of $C_7$, since $\|v_x\|^2 = 1$ and $\langle v_x, v_y \rangle = 0$ whenever $x \neq y$ and $x \not\sim y$. The usual unit handle $c = 7^{-1/2} M\mathbf{1} \in \mathbb{R}^5$ satisfies $\|c\|^2 = 7^{-1}\mathbf{1}^\top K \mathbf{1} = 1$ and $\langle c, v_x \rangle = \vartheta(C_7)^{-1/2}$ for every $x \in \mathbb{Z}_7$.

**Lemma 1 (Real Vandermonde Support).** *For every $3$-element subset $A = \{a_1, a_2, a_3\} \subseteq \mathbb{Z}_7$, there exists a unique real vector $f_A \in \mathrm{ran}(K)$ with $\mathrm{supp}(f_A) \subseteq A$ and $\mathbf{1}^\top f_A = 1$.*

*Proof.* Set $\omega = e^{2\pi i/7}$ and $\zeta_j = \omega^{3a_j}$ for $j \in \{1,2,3\}$. Because $\gcd(3,7) = 1$, the $\zeta_j$ are distinct nonzero $7$th roots of unity. The conditions $f_A \perp \ker(K)$ and $\mathbf{1}^\top f_A = 1$ form the $3 \times 3$ linear system
$$
\begin{pmatrix}
1 & 1 & 1 \\
\zeta_1 & \zeta_2 & \zeta_3 \\
\zeta_1^{-1} & \zeta_2^{-1} & \zeta_3^{-1}
\end{pmatrix}
\begin{pmatrix} f_A(a_1) \\ f_A(a_2) \\ f_A(a_3) \end{pmatrix}
= \begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix}.
$$
Multiplying column $j$ by $\zeta_j$ yields a Vandermonde matrix with determinant $\pm \prod_{1 \le j < \ell \le 3}(\zeta_\ell - \zeta_j) \neq 0$, so the solution is unique. Complex conjugation swaps rows 2 and 3 while fixing the right-hand side, hence $f_A \in \mathbb{R}^{\mathbb{Z}_7}$. $\square$

For each $3$-element subset $A \subseteq \mathbb{Z}_7$, define $p_A = M K^+ f_A \in \mathbb{R}^5$, where $K^+$ is the Moore–Penrose pseudoinverse of $K$. Since $f_A \in \mathrm{ran}(K)$, we have $M^\top p_A = K K^+ f_A = f_A$, and therefore
$$
\langle p_A, v_x \rangle = \sqrt{\frac{7}{\vartheta(C_7)}}\, f_A(x) = 0 \quad (x \notin A), \qquad \langle p_A, c \rangle = \frac{1}{\sqrt{7}}, \qquad \|p_A\|^2 = f_A^\top K^+ f_A > 0.
$$
Let $\hat{p}_A = p_A / \|p_A\|$. Because there are only $\binom{7}{3} = 35$ triples, the single-coordinate handle loss
$$
\gamma_7 = \min_{|A|=3} \langle c, \hat{p}_A \rangle^2 = \min_{|A|=3} \frac{1}{7\, f_A^\top K^+ f_A} > 0
$$
is a strictly positive universal constant.

---

## 2. Disjoint Forbidden Rectangles and Induced Lovász Theta

Write $V_x=\bigotimes_{j=1}^n v_{x_j}$ for a word x. On the strong power $C_7^n$, the tensor product $\{V_x\}_{x \in \mathbb{Z}_7^n}$ in $(\mathbb{R}^5)^{\otimes n}$ is an orthonormal representation with unit handle $c^{\otimes n}$ and equal overlaps $\langle c^{\otimes n}, V_x \rangle = \vartheta(C_7)^{-n/2}$. For any subset $U \subseteq \mathbb{Z}_7^n$, the Lovász theta number of the induced subgraph $C_7^n[U]$ satisfies
$$
\alpha(C_7^n[U]) \le \vartheta(C_7^n[U]) \le \max_{x \in U} \frac{1}{\langle \hat{h}, V_x \rangle^2}
$$
for every unit vector $\hat{h} \in (\mathbb{R}^5)^{\otimes n}$.

**Lemma 2 (Disjoint Forbidden Blocks).** *Suppose $U \subseteq \mathbb{Z}_7^n$ avoids $m_1$ disjoint $1$-coordinate sets $B_t$ ($|B_t| \ge 3$) and $m_2$ disjoint $2$-coordinate rectangles $A_s \times B_s$ ($|A_s|, |B_s| \ge 3$), all on pairwise disjoint coordinates. Then*
$$
\alpha(C_7^n[U]) \le \vartheta(C_7^n[U]) \le \vartheta(C_7)^n (1 - \gamma_7)^{m_1} (1 - \gamma_7^2)^{m_2}.
$$

*Proof.* Shrink each forbidden set to size $3$. On each $1$-coordinate block $t$, project $c$ off $\hat{p}_{B_t}$ by setting $c_t = c - \langle c, \hat{p}_{B_t} \rangle \hat{p}_{B_t}$. Then $\|c_t\|^2 = 1 - \langle c, \hat{p}_{B_t} \rangle^2 \le 1 - \gamma_7$, and $\langle c_t, v_x \rangle = \langle c, v_x \rangle = \vartheta(C_7)^{-1/2}$ for all $x \notin B_t$.

On each $2$-coordinate block $s$, project $c^{\otimes 2}$ off $\hat{p}_{A_s} \otimes \hat{p}_{B_s}$ by setting
$$
c_s = c^{\otimes 2} - \langle c^{\otimes 2}, \hat{p}_{A_s} \otimes \hat{p}_{B_s} \rangle (\hat{p}_{A_s} \otimes \hat{p}_{B_s}).
$$
Then $\|c_s\|^2 = 1 - \langle c, \hat{p}_{A_s} \rangle^2 \langle c, \hat{p}_{B_s} \rangle^2 \le 1 - \gamma_7^2$. For every $(x, y) \notin A_s \times B_s$, either $x \notin A_s$ or $y \notin B_s$, so $\langle \hat{p}_{A_s} \otimes \hat{p}_{B_s}, v_x \otimes v_y \rangle = \langle \hat{p}_{A_s}, v_x \rangle \langle \hat{p}_{B_s}, v_y \rangle = 0$, and hence $\langle c_s, v_x \otimes v_y \rangle = \langle c^{\otimes 2}, v_x \otimes v_y \rangle = \vartheta(C_7)^{-1}$.

On every remaining coordinate $r$ outside these blocks, set $c_r = c$. Form the tensor handle
$$
h' = \bigotimes_t c_t \otimes \bigotimes_s c_s \otimes \bigotimes_r c_r \in (\mathbb{R}^5)^{\otimes n}.
$$
Because the blocks lie on pairwise disjoint coordinates, $\|h'\|^2 \le (1 - \gamma_7)^{m_1}(1 - \gamma_7^2)^{m_2}$, and every allowed vertex $x \in U$ has the equal overlap $\langle h', V_x \rangle = \vartheta(C_7)^{-n/2}$. Normalizing $\hat{h} = h' / \|h'\|$ gives
$$
\vartheta(C_7^n[U]) \le \max_{x \in U} \frac{1}{\langle \hat{h}, V_x \rangle^2} = \vartheta(C_7)^n \|h'\|^2 \le \vartheta(C_7)^n (1 - \gamma_7)^{m_1} (1 - \gamma_7^2)^{m_2}. \quad \square
$$

Let $\pi(x) \in \{0,1\}$ denote the parity of $x \in \{0,1,\dots,6\} = \mathbb{Z}_7$.

**Corollary (1-Input Parity Prediction).** *If $\pi(x_j) = h(x_i)$ for $i\ne j$ on $U \subseteq \mathbb{Z}_7^n$ for some map $h \colon \mathbb{Z}_7 \to \{0,1\}$, then $U$ avoids a $3 \times 3$ rectangle on $(i, j)$.*

*Proof.* By pigeonhole, some parity $p \in \{0,1\}$ has $|h^{-1}(p)| \ge \lceil 7/2 \rceil = 4 \ge 3$. The complementary parity class $\pi^{-1}(1-p)$ has size $3$ (odds $\{1,3,5\}$) or $4$ (evens $\{0,2,4,6\}$), so $h^{-1}(p) \times \pi^{-1}(1-p)$ contains a $3 \times 3$ forbidden rectangle. $\square$

---

## 3. Positive Density with Arbitrarily Shared Predictors

**Theorem 1 (Exponential Bound).** *Let $U \subseteq \mathbb{Z}_7^n$, and suppose there is a set $T \subseteq [n]$ of size $|T| = \delta n$ ($\delta > 0$) such that for each $j \in T$, $\pi(x_j)$ is either constant on $U$ or determined on $U$ by a single other coordinate $\sigma(j) \in [n] \setminus \{j\}$. Fix any integer*
$$
D > 1 + \frac{\log(7/\vartheta(C_7))}{\log\frac{1}{1-\gamma_7}}.
$$
*Then for $C_7^n[U]$ and for every independent set $S \subseteq U$,*
$$
|S| \le \vartheta(C_7^n[U]) \le \vartheta(C_7)^n \exp(-c(\delta, D)\, n),
$$
*where*
$$
c(\delta, D) = \frac{\delta}{2} \min\!\left\{ \left(1 - \frac{1}{D}\right)\log\frac{1}{1-\gamma_7} - \frac{1}{D}\log\frac{7}{\vartheta(C_7)},\ \frac{1}{2D-1}\log\frac{1}{1-\gamma_7^2} \right\} > 0.
$$

*Proof.* Let $T_0 \subseteq T$ be the coordinates whose parity is constant on $U$, and let $T_1 = T \setminus T_0$. Form the directed graph $G = ([n], E)$ with directed edges $e_j = (\sigma(j) \to j)$ for $j \in T_1$, so $|E| = |T_1|$ and $\deg^-(v) \le 1$ for every $v \in [n]$. Identify every edge with its target index. Let $H = \{i \in [n] \mid \deg^+(i) \ge D\}$ and $E_H = \{j \in T_1 \mid \sigma(j) \in H\}$.

**Case 1 ($|T_0| + |E_H| \ge \frac{1}{2}\delta n$).** Since $\sum_{i \in H} \deg^+(i) = |E_H|$, we have $|H| \le |E_H|/D \le (|T_0| + |E_H|)/D$. Partition $U = \bigsqcup_{a \in \mathbb{Z}_7^{|H|}} U_a$ according to the restriction $x_H = a$. On each fiber $U_a$, every coordinate $j \in T_H = (T_0 \cup E_H) \setminus H$ has constant parity, forbidding a $1$-coordinate set of size at least $3$. Moreover,
$$
m_1 = |T_H| \ge |T_0| + |E_H| - |H| \ge \left(1 - \frac{1}{D}\right)(|T_0| + |E_H|).
$$
Lovász theta is subadditive over vertex partitions. Indeed, discarding empty fibers and given optimal orthonormal representations $\{v_x^{(a)}\}$ with unit handles $c^{(a)}$ achieving $\vartheta_a = \vartheta(C_7^n[U_a])$, taking their orthogonal direct sum with unit handle $\sum_a \sqrt{\vartheta_a / \sum_b \vartheta_b}\, c^{(a)}$ yields $\vartheta(C_7^n[U]) \le \sum_a \vartheta(C_7^n[U_a])$. Applying Lemma 2 to each fiber $U_a$ in $C_7^{n-|H|}$ and summing over the at most $7^{|H|}$ fibers gives
$$
\vartheta(C_7^n[U]) \le 7^{|H|} \vartheta(C_7)^{n-|H|} (1 - \gamma_7)^{m_1}
\le \vartheta(C_7)^n \left[\left(\frac{7}{\vartheta(C_7)}\right)^{1/D} (1 - \gamma_7)^{1 - 1/D}\right]^{|T_0| + |E_H|}.
$$
By the choice of $D$, the bracket is strictly less than $1$, yielding the first term in $c(\delta, D)$.

**Case 2 ($|E \setminus E_H| \ge \frac{1}{2}\delta n$).** Work directly with the directed edge set $E' = E \setminus E_H$ without collapsing antiparallel pairs. Every vertex $v \in [n]$ has $\deg_{E'}^-(v) \le 1$ and $\deg_{E'}^+(v) \le D - 1$, so at most $D$ directed edges in $E'$ are incident to $v$. Greedily selecting a directed edge $e = (u \to v) \in E'$ and deleting all directed edges in $E'$ incident to $u$ or $v$ removes at most $D + D - 1 = 2D - 1$ directed edges per step (and at most $2D - 2$ when the antiparallel edge $v \to u$ is also present). This produces a set of
$$
m_2 \ge \frac{|E'|}{2D - 1} \ge \frac{\delta n}{2(2D - 1)}
$$
pairwise vertex-disjoint directed edges $(\sigma(j), j)$. By the Corollary and Lemma 2,
$$
\vartheta(C_7^n[U]) \le \vartheta(C_7)^n (1 - \gamma_7^2)^{m_2},
$$
yielding the second term in $c(\delta, D)$. $\square$

---

## 4. Two-Tree Mixed Root, Scope, and Contrast with $C_5$

**Two-Tree Mixed Root.** For $n\ge2$ in a [two-tree code](TRIANGULAR_COLORS.md#two-roots) on $C_7^n$ with a mixed root (one even root and one odd root), conditioning on the first prefix letter $x_1 \in \mathbb{Z}_7$ fixes the parity $\pi(x_2)$ of the second coordinate. By the Corollary and Lemma 2 with $m_1 = 0$ and $m_2 = 1$, this yields a single strict Lovász theta factor $(1 - \gamma_7^2)$ on the induced subgraph and hence on the code size. This gives the strict factor once and does not by itself imply repeated multiplicative losses from the root or along a single path.

**Several inputs.** The argument above does not automatically extend to $k$-input parity predictors $h \colon \mathbb{Z}_7^k \to \{0,1\}$ for $k \ge 2$, because a monochromatic $3 \times 3$ rectangle is not forced even for two inputs.

**Contrast with $C_5$.** On $C_5$, $\ker(K)$ still has dimension $2$ and Lemma 1 still holds for every triple $A \subseteq \mathbb{Z}_5$, but the Corollary fails because $5 = 3 + 2$. The odd parity class $\{1,3\}$ has size $2$, and no nonzero vector in $\mathrm{ran}(K)$ is supported on a $2$-element set. Thus the optimal code $\{(i, 2i \bmod 5)\} \subset C_5^2$ achieves $\alpha(C_5^2) = 5 = \vartheta(C_5)^2$ with zero handle loss despite $1$-input parity prediction, whereas on $C_7$ the split $7 = 4 + 3$ forces $\min(4, 3) = 3$.

A predictor of k other letters that is constant on a product of
triples forbids a product of $k+1$ triples after adjoining three
symbols of the wrong parity. The same tensor projection gives
a factor at most $1-\gamma_7^{k+1}$ for that block.

The [finite checks](../checks/single_prediction.py) exhaust
the 128 single-input masks, the pentagon code and the triple
rectangles of the cyclic-sum example. Floating-point calculations
of the loss constant are diagnostics. Positivity follows from
the finite Vandermonde argument.
