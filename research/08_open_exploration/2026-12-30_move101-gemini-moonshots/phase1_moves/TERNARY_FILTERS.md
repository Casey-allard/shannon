# Three translates detect the exponential loss from theta

Write $T=\vartheta(C_7)$, $M=|C|>0$ and
$\Delta=n\log T-\log M$ for a separated length-n code.
For the uniform average W of the projections onto its translates
by independent digits 0, 1, 2 we have
$$
 \boxed{M/T^n\le \|W\|\le (M/T^n)^{1/800}}.
$$
The name refers to the three choices per coordinate, hence $3^n$ translates.
The lower bound follows by testing the constant Fourier vector.
[Two shifts](SHIFT_CYCLES.md) fail even on a product of triples.
Here the third shift permits two quadratic polynomials. We use
a different orthogonal representation for each. This avoids
assuming that a law supported on three digits has a uniform
component on all seven.

## High frequencies via two filters

### 1. Fourier Representation and Ternary Shift Average

Let $\theta = 2\pi/7$, $u = \frac{1}{2\cos(\pi/7)}$, and $S_5 = \{-2, -1, 0, 1, 2\} \subset \mathbb{Z}_7$. Define
$$w_j = \frac{1 + 2u\cos(j\theta)}{7}, \qquad j \in \mathbb{Z}_7.$$
Since $\cos(3\theta) = -\cos(\pi/7)$, we have $w_3 = w_{-3} = 0$, $w_0 > w_{\pm 1} > w_{\pm 2} > 0$, $\sum_{j \in \mathbb{Z}_7} w_j = 1$, and $w_0 = \vartheta(C_7)^{-1}$.

In the Fourier basis $\mathbb{C}^{S_5}$, the Lovász umbrella Gram matrix $P = I + u A(C_7)$ is realized by the unit vectors $v_x \in \mathbb{C}^{S_5}$ ($x \in \mathbb{Z}_7$) with entries
$$(v_x)_j = \sqrt{w_j}\, e^{i\theta j x}, \qquad j \in S_5.$$
For $x \in \mathbb{Z}_7^n$, set $v_x = \bigotimes_{r=1}^n v_{x_r} \in (\mathbb{C}^{S_5})^{\otimes n}$. If $C \subset \mathbb{Z}_7^n$ is an independent set of size $M = |C|$ in $C_7^{\boxtimes n}$, then distinct $x, y \in C$ differ by a non-neighbor in at least one coordinate $r$, where $\langle v_{x_r}, v_{y_r}\rangle = P_{x_r, y_r} = 0$. Hence $\{v_x \mid x \in C\}$ is orthonormal and $\Pi_C = \sum_{x \in C} v_x v_x^*$ is an orthogonal projection.

For any shift $s \in \{0, 1, 2\}^n$, we have $(v_{x+s})_j = e^{i\theta \langle j, s\rangle} (v_x)_j$ for $j \in S_5^n$, so $(\Pi_{C+s})_{j, k} = e^{i\theta \langle j - k, s\rangle} (\Pi_C)_{j, k}$. Averaging uniformly over $s \in \{0, 1, 2\}^n$ gives the entrywise (Schur) product
$$W = \mathbb{E}_{s \in \{0,1,2\}^n}[\Pi_{C+s}] = \Pi_C \circ H^{\otimes n},$$
where $H \in \mathbb{C}^{S_5 \times S_5}$ has entries
$$H_{j, k} = \frac{1}{3}\sum_{t=0}^2 e^{i\theta (j - k) t} = \psi_j^* \psi_k, \qquad \psi_j = \frac{1}{\sqrt{3}}(1, \bar{z}_j, \bar{z}_j^2)^T, \qquad z_j = e^{i\theta j}.$$
Thus $H = \Psi^* \Psi \succeq 0$ with $H_{j, j} = 1$, where $\Psi \in \mathbb{C}^{3 \times S_5}$ has columns $\psi_j$.

### 2. Positive Semidefinite Splitting of $H$

Define the degree-two polynomials $p(z) = (z - 1)(z - e^{-i\theta})$ and $\tilde{p}(z) = (z - 1)(z - e^{i\theta})$, and identify $p, \tilde{p} \in \mathbb{C}^{S_5}$ with their evaluations at $z_j$ ($j \in S_5$). Letting
$$b = \sqrt{3}\big(e^{-i\theta}, -(1 + e^{-i\theta}), 1\big)^T, \qquad \tilde{b} = \bar{b} = \sqrt{3}\big(e^{i\theta}, -(1 + e^{i\theta}), 1\big)^T,$$
we have $p = \Psi^* b$ and $\tilde{p} = \Psi^* \tilde{b}$. Moreover,
$$\|b\|^2 = \|\tilde{b}\|^2 = 3\big(1 + |1 + e^{-i\theta}|^2 + 1\big) = 12 + 6\cos\theta < 18,$$
so $\|b b^* + \tilde{b}\tilde{b}^*\| \le 2\|b\|^2 < 36$. Setting $c = 1/40$, we obtain
$$I_3 - c(b b^* + \tilde{b}\tilde{b}^*) \succeq \frac{1}{10} I_3 \succeq 0,$$
and therefore
$$H = c p p^* + c \tilde{p}\tilde{p}^* + R, \qquad R = \Psi^*\big(I_3 - c(b b^* + \tilde{b}\tilde{b}^*)\big)\Psi \succeq 0.$$
The diagonal entries of $R$ are $R_{j, j} = 1 - c|p(z_j)|^2 - c|\tilde{p}(z_j)|^2$.

### 3. Alternative Gram Systems and Mixed Tensorization

Define two alternative weight distributions on all of $\mathbb{Z}_7$ by
$$w'_j = \frac{w_j + w_{j-1}}{2}, \qquad w''_j = \frac{w_j + w_{j+1}}{2}, \qquad j \in \mathbb{Z}_7.$$
Both $w'_j$ and $w''_j$ are nonnegative on $\mathbb{Z}_7$, sum to $1$, and are strictly positive on $S_5$. Define $v'_x, v''_x \in \mathbb{C}^{\mathbb{Z}_7}$ by $(v'_x)_j = \sqrt{w'_j}\, e^{i\theta j x}$ and $(v''_x)_j = \sqrt{w''_j}\, e^{i\theta j x}$. Their Gram matrices are
$$\langle v'_x, v'_y\rangle = \frac{1 + e^{i\theta(y - x)}}{2}\, P_{x, y}, \qquad \langle v''_x, v''_y\rangle = \frac{1 + e^{-i\theta(y - x)}}{2}\, P_{x, y}.$$
In particular, both equal $1$ when $x = y$ and vanish whenever $x - y \notin \{-1, 0, 1\} \pmod 7$.

Write $H^{(1)} = c p p^*$, $H^{(2)} = c \tilde{p}\tilde{p}^*$, and $H^{(3)} = R$, so that
$$W = \sum_{\tau \in \{1, 2, 3\}^n} \Pi_C \circ \left(\bigotimes_{r=1}^n H^{(\tau_r)}\right).$$
For a fixed $\tau \in \{1, 2, 3\}^n$ and each $x \in C$, form the mixed tensor vector
$$v^{(\tau)}_x = \bigotimes_{r=1}^n v^{(\tau_r)}_{x_r},$$
where $v^{(1)}_{x_r} = v'_{x_r} \in \mathbb{C}^{\mathbb{Z}_7}$, $v^{(2)}_{x_r} = v''_{x_r} \in \mathbb{C}^{\mathbb{Z}_7}$, and $v^{(3)}_{x_r} = v_{x_r} \in \mathbb{C}^{S_5}$. Because $C$ is an independent set, distinct $x, y \in C$ are separated in some coordinate $r$, where $\langle v^{(\tau_r)}_{x_r}, v^{(\tau_r)}_{y_r}\rangle = 0$ in all three cases. Hence $\{v^{(\tau)}_x \mid x \in C\}$ is orthonormal and $\Pi^{(\tau)}_C = \sum_{x \in C} v^{(\tau)}_x (v^{(\tau)}_x)^* \preceq I$.

Define linear operators $T_1, T_2 \in \mathbb{C}^{S_5 \times \mathbb{Z}_7}$ and $T_3 = I_{S_5}$ by
$$(T_1 \xi)_j = \sqrt{c}\, p(z_j)\sqrt{\frac{w_j}{w'_j}}\, \xi_j, \qquad (T_2 \xi)_j = \sqrt{c}\, \tilde{p}(z_j)\sqrt{\frac{w_j}{w''_j}}\, \xi_j, \qquad j \in S_5.$$
Then $T_1 v'_{x_r} = \sqrt{c}\,\operatorname{diag}(p) v_{x_r}$ and $T_2 v''_{x_r} = \sqrt{c}\,\operatorname{diag}(\tilde{p}) v_{x_r}$. Setting $T_\tau = \bigotimes_{r=1}^n T_{\tau_r}$, we have $T_\tau \Pi^{(\tau)}_C T_\tau^* \preceq T_\tau T_\tau^*$. Letting $J_{S_5}$ denote the all-ones matrix on $S_5$, retaining the original order of the factors, the Schur product with the positive semidefinite matrix $\bigotimes_{r \mid \tau_r \in \{1, 2\}} J_{S_5} \otimes \bigotimes_{r \mid \tau_r = 3} R$ preserves the Loewner order and yields
$$\Pi_C \circ \left(\bigotimes_{r=1}^n H^{(\tau_r)}\right) \preceq \bigotimes_{r=1}^n D^{(\tau_r)},$$
where
$$D^{(1)} = \operatorname{diag}_{j \in S_5}\!\left(c|p(z_j)|^2\frac{w_j}{w'_j}\right), \qquad D^{(2)} = \operatorname{diag}_{j \in S_5}\!\left(c|\tilde{p}(z_j)|^2\frac{w_j}{w''_j}\right), \qquad D^{(3)} = \operatorname{diag}_{j \in S_5}(R_{j, j}).$$
Summing over $\tau \in \{1, 2, 3\}^n$ gives $W \preceq D^{\otimes n}$, where $D = \operatorname{diag}_{j \in S_5}(d_j)$ has entries
$$d_j = 1 + c|p(z_j)|^2\frac{w_j - w_{j-1}}{w_j + w_{j-1}} + c|\tilde{p}(z_j)|^2\frac{w_j - w_{j+1}}{w_j + w_{j+1}}.$$

### 4. Checking the five entries

We have $d_0=1$ and $d_{-j}=d_j$. The
[rational interval calculation](../checks/ternary_filters.py)
gives $d_1<0.995$ and $d_2<0.99$. It uses
$u^3-2u^2-u+1=0$ and $2\cos(2\pi/7)=1/u^2-2$,
then the double-angle formula. The coefficient norm tested there
is for the polynomial before the factor $\sqrt3$.
Thus for $q=199/200$ we have
$$
 W\preceq\operatorname{diag}_{\xi\in S_5^n}
  q^{|\xi|},\qquad |\xi|=\#\{i:\xi_i\ne0\}.
$$
This inequality alone is weak on frequencies supported on few sites.

## Low frequencies via fourth moments

Use $\lambda_j=7w_j$ and the Fourier convention
$f(x)=\sum_\xi\hat f(\xi)\chi_\xi(x)$. In the bilinear lemma
u and v are arbitrary functions.
Let $S = \{0, \pm 1, \pm 2\}$, $S^* = S \setminus \{0\}$, and $r_j = \lambda_j / \lambda_0$ for $j \in S$, with $r_0 = 1$, $r_{-j} = r_j$, and $r_{\min} = r_2 \approx 0.3569 < r_1 \approx 0.8019 < 1$. For $\xi \in S^n$, set $r_\xi = \prod_{i=1}^n r_{\xi_i}$ and $\mathrm{wt}(\xi) = |\{i \in [n] \mid \xi_i \ne 0\}|$. Let $\chi_\xi(x) = e^{2\pi i \langle \xi, x \rangle / 7}$.

In the Fourier basis of $P^{\otimes n}$, the Gram vectors $v_x \in \mathbb{C}^{S^n}$ have coordinates $(v_x)_\xi = T^{-n/2}\sqrt{r_\xi}\,\chi_\xi(x)$, where $T = \vartheta(C_7) = 7/\lambda_0$. Because $C \subset \mathbb{Z}_7^n$ is an independent set of size $M = e^{-\Delta} T^n$, $\{v_c \mid c \in C\}$ is orthonormal and $\Pi_C = \sum_{c \in C} v_c v_c^* \preceq I$. For any polynomial $f$ with $\operatorname{supp}(\hat{f}) \subseteq S^n$, taking $\psi_\xi = \overline{\hat{f}(\xi)}/\sqrt{r_\xi}$ gives $\langle \psi, v_c \rangle = T^{-n/2} f(c)$ and
$$\mathbb{E}_{c \in C}|f(c)|^2 = \frac{T^n}{M}\langle \psi, \Pi_C \psi \rangle \le e^{\Delta}\|\psi\|_2^2 = e^{\Delta}\sum_{\xi \in S^n}\frac{|\hat{f}(\xi)|^2}{r_\xi}. \tag{1}$$

---

### Lemma 1 (Bilinear Weighted $\ell^2$ Product Bound)

Fix $J = (j_1, \dots, j_n) \in (S^*)^n$ and let $\Omega_J = \prod_{i=1}^n \{0, j_i\}$. For any polynomials $u, v$ with Fourier supports in $\Omega_J$,
$$\sum_{\xi \in S^n}\frac{|\widehat{\overline{u}v}(\xi)|^2}{r_\xi} \le \left(\sum_{\eta \in \Omega_J} w_J(\eta)|\hat{u}(\eta)|^2\right)\left(\sum_{\eta \in \Omega_J} w_J(\eta)|\hat{v}(\eta)|^2\right), \tag{2}$$
where $w_J(\eta) = \prod_{i \in [n],\, \eta_i \ne 0}\left(1 + r_{j_i}^{-1}\right)$.

**Proof.** We induct on $n$, writing $\|h\|_{r^{-1}}^2 = \sum_{\xi} r_\xi^{-1}|\hat{h}(\xi)|^2$ and $\|h\|_w^2 = \sum_{\eta} w_J(\eta)|\hat{h}(\eta)|^2$. The base case $n = 0$ is $|\bar{u}v|^2 = |u|^2|v|^2$. For $n \ge 1$, decompose $u = u_0 + \chi_{j_n} u_1$ and $v = v_0 + \chi_{j_n} v_1$ along the $n$-th coordinate. Then
$$\overline{u}v = (\overline{u_0}v_0 + \overline{u_1}v_1) + \chi_{j_n}\overline{u_0}v_1 + \chi_{-j_n}\overline{u_1}v_0.$$
Because $\{0, j_n, -j_n\} \subseteq S$ are distinct and $r_{-j_n} = r_{j_n}$, orthogonality of the three slices gives
$$\|\overline{u}v\|_{r^{-1}}^2 = \|\overline{u_0}v_0 + \overline{u_1}v_1\|_{r^{-1}}^2 + r_{j_n}^{-1}\|\overline{u_0}v_1\|_{r^{-1}}^2 + r_{j_n}^{-1}\|\overline{u_1}v_0\|_{r^{-1}}^2.$$
Applying the triangle inequality to the first term and the induction hypothesis on $n-1$ coordinates to each pair $(u_a, v_b)$,
$$\|\overline{u}v\|_{r^{-1}}^2 \le \left(\|u_0\|_w\|v_0\|_w + \|u_1\|_w\|v_1\|_w\right)^2 + r_{j_n}^{-1}\left(\|u_0\|_w^2\|v_1\|_w^2 + \|u_1\|_w^2\|v_0\|_w^2\right).$$
Expanding the square and using $2\|u_0\|_w\|v_0\|_w\|u_1\|_w\|v_1\|_w \le \|u_0\|_w^2\|v_1\|_w^2 + \|u_1\|_w^2\|v_0\|_w^2$ yields
$$\|\overline{u}v\|_{r^{-1}}^2 \le \|u_0\|_w^2\|v_0\|_w^2 + c_n\left(\|u_0\|_w^2\|v_1\|_w^2 + \|u_1\|_w^2\|v_0\|_w^2\right) + \|u_1\|_w^2\|v_1\|_w^2,$$
with $c_n = 1 + r_{j_n}^{-1} > 1$. Since $c_n^2 > 1$, the right-hand side is at most $(\|u_0\|_w^2 + c_n\|u_1\|_w^2)(\|v_0\|_w^2 + c_n\|v_1\|_w^2) = \|u\|_w^2\|v\|_w^2$. $\blacksquare$

### Theorem 2 (Improved $e^{\Delta/2}$ Polynomial and Operator Bounds)

For every polynomial $f$ with $\operatorname{supp}(\hat{f}) \subseteq S^n$,
$$\mathbb{E}_{c \in C}|f(c)|^2 \le e^{\Delta/2}\sum_{\xi \in S^n}\left(\prod_{i \in [n],\, \xi_i \ne 0} 4\left(1 + r_{\xi_i}^{-1}\right)\right)|\hat{f}(\xi)|^2 \le e^{\Delta/2}\sum_{\xi \in S^n}\left(4 + \frac{4}{r_{\min}}\right)^{\mathrm{wt}(\xi)}|\hat{f}(\xi)|^2. \tag{3}$$
Consequently, on $\mathbb{C}^{S^n}$,
$$\Pi_C \preceq e^{-\Delta/2}\operatorname{diag}\!\left(K^{\mathrm{wt}(\xi)}\right), \qquad K = 4(1 + r_1) < 8. \tag{4}$$

**Proof.** Draw $J = (j_1, \dots, j_n) \in (S^*)^n$ uniformly at random and define $g_J$ by $\widehat{g_J}(\xi) = 4^{\mathrm{wt}(\xi)}\hat{f}(\xi)\mathbf{1}_{\xi \in \Omega_J}$. Because $\Pr[\xi \in \Omega_J] = 4^{-\mathrm{wt}(\xi)}$, we have $\mathbb{E}_J[g_J] = f$. By Jensen's inequality and Cauchy-Schwarz,
$$\mathbb{E}_{c \in C}|f(c)|^2 \le \mathbb{E}_J\left[\mathbb{E}_{c \in C}|g_J(c)|^2\right] \le \mathbb{E}_J\left[\left(\mathbb{E}_{c \in C}|g_J(c)|^4\right)^{1/2}\right].$$
For each $J$, the frequencies of $|g_J|^2$ lie in $\prod_{i=1}^n \{0, j_i, -j_i\} \subseteq S^n$. Applying (1) to $|g_J|^2$ and then Lemma 1 with $u = v = g_J$ gives
$$\left(\mathbb{E}_{c \in C}|g_J(c)|^4\right)^{1/2} \le e^{\Delta/2}\||g_J|^2\|_{r^{-1}} \le e^{\Delta/2}\|g_J\|_w^2 = e^{\Delta/2}\sum_{\xi \in \Omega_J} w_J(\xi)\,16^{\mathrm{wt}(\xi)}|\hat{f}(\xi)|^2.$$
Whenever $\xi \in \Omega_J$ and $\xi_i \ne 0$, we have $j_i = \xi_i$, so $w_J(\xi) = \prod_{\xi_i \ne 0}(1 + r_{\xi_i}^{-1})$ depends only on $\xi$. Taking $\mathbb{E}_J$ multiplies each $\xi$-term by $\Pr[\xi \in \Omega_J] = 4^{-\mathrm{wt}(\xi)}$, yielding (3).

For (4), let $\psi \in \mathbb{C}^{S^n}$ and set $\hat{f}(\xi) = \sqrt{r_\xi}\,\overline{\psi_\xi}$. Then
$$\langle \psi, \Pi_C \psi \rangle = e^{-\Delta}\mathbb{E}_{c \in C}|f(c)|^2 \le e^{-\Delta/2}\sum_{\xi \in S^n}\left(\prod_{\xi_i \ne 0} 4(1 + r_{\xi_i}^{-1})r_{\xi_i}\right)|\psi_\xi|^2.$$
Since $4(1 + r_{\xi_i}^{-1})r_{\xi_i} = 4(1 + r_{\xi_i}) \le 4(1 + r_1) \approx 7.208 < 8$, (4) follows. $\blacksquare$

### Combining the two estimates

The checker gives $K<29/4$ and $(29/4)q^{399}<1$.
Averaging (4) on translates preserves the bound.
Let $m=\|W\|$ and let a be a corresponding unit eigenvector.
For any positive diagonal upper bound $W\preceq D$ we have
$m aa^*\preceq D$, so $m\sum_\xi |a_\xi|^2/D_\xi\le1$
by conjugating with $D^{-1/2}$. Apply this to the bounds
$A_\xi=e^{-\Delta/2}K^{|\xi|}$ and $B_\xi=q^{|\xi|}$.
Hölder with weights $1/400,399/400$ gives
$$
 1/m\ \ge\sum_\xi |a_\xi|^2 A_\xi^{-1/400} B_\xi^{-399/400}
 \ \ge\ e^{\Delta/800}.
$$
This proves the claimed comparison without a dimension-dependent
prefactor or a commutation assumption on W.

Put $\lambda(C)=\|W\|$. Define the rate parameter $R = \sup_{n \ge 1} \sup_{C} \lambda(C)^{1/n}$. Taking $n$-th roots and suprema over all $C$ and $n$, with $\Theta(C_7) = \sup_{C,n} M^{1/n}$, yields

$$\frac{\Theta(C_7)}{T} \le R \le \left(\frac{\Theta(C_7)}{T}\right)^{1/800}.$$

Hence $R < 1$ if and only if $\Theta(C_7) < T$. For upper bounds, any uniform exponential decay $R < 1$ proves strictness $\Theta(C_7) < \vartheta(C_7)$. For constructions, any sequence with $\lambda(C)^{1/n} \to 1$ forces $M^{1/n} \to T$.

## One-Site Exterior Projection Obstruction

Any proof relying solely on one-site arbitrary exterior projections $Q_i$ with $Q_i Q_{i+1} = 0$ hits an obstruction. Set $c = \frac{\cos(\pi/7)}{1+\cos(\pi/7)} = T/7$ and form the explicit normalized rank-one complementary umbrella $Q_i = q_i q_i^*$ with

$$q_i = \left(\sqrt{c},\, \sqrt{1-c}\cos\!\frac{6\pi i}{7},\, \sqrt{1-c}\sin\!\frac{6\pi i}{7}\right).$$

Since $c+(1-c)\cos(6\pi/7)=0$, consecutive ranges are orthogonal.
For every s, the sum
$\sum_i v_{i+s}v_{i+s}^*\otimes Q_i$ is a projection.
Its expectation on the product of the Fourier handle with
$(1,0,0)$ is $7(1/T)c=1$. Thus even averaging all shifts
preserves this direction. An upper bound needs restrictions
on the exterior projections that come from actual word slices.

## A fixed moment would suffice

Let $A_i=\tfrac13\sum_{s=0}^2v_{i+s}v_{i+s}^*$ on one site.
For each positive integer k the moment has the local expansion
$$
 Z_k(C)=\operatorname{tr}(W^k)=
 \sum_{x^1,\ldots,x^k\in C}
 \prod_{j=1}^n\operatorname{tr}(A_{x^1_j}\cdots A_{x^k_j}).
$$
Each local trace is nonnegative by expanding into products of
entries of P around a closed walk. This expansion handles duplicate
shifted outputs automatically. Every row of the array must belong
to the same separated code.

Strictness is equivalent to the existence of **one** fixed k
such that $Z_k(C)\le e^{-n}$ for every n and every C.
Indeed
$$
 (M/T^n)^k\le \lambda(C)^k\le Z_k(C)
 \le M\lambda(C)^{k-1}\le T^n R^{n(k-1)}.
$$
If $R<1$, take k large enough that $TR^{k-1}\le e^{-1}$.
Conversely the moment ceiling gives $\Theta(C_7)\le Te^{-1/k}$.
It suffices to establish the ceiling for all large n since
moments multiply on Cartesian powers.

For equality one can instead seek a constant b and codes with
$Z_k(C)\ge e^{-bn}$ for unbounded k, allowing n to depend on k.
For $k>1$ this forces
$$
 M^{1/n}\ge T\exp\left(-\frac{800(b+\log T)}{k-1}\right).
$$
If equality holds, such codes exist even for b equal to one
by the first inequality. The binary path example in G284
passes this moment test at rate three. The reverse estimate
proved here for ternary shifts is essential.

## What is lost on replacing slices by arbitrary positive matrices?

Split off k letters, leaving m. For a prefix a let $C_a$ be
its suffix code, $M_a=|C_a|$ and $X_a=W(C_a)$, using zero
for an empty slice. Each clique B of prefixes gives a disjoint
separated union of suffix codes. Consequently, writing
$M_B=\sum_{a\in B}M_a$,
$$
 W(C)=\sum_a (\bigotimes_i A_{a_i})\otimes X_a,
 \qquad
 \sum_{a\in B} X_a\preceq (M_B/T^m)^{1/800} I .
$$
These constraints rule out some arbitrary projections. Enforcing
all of them together still permits the following relaxed solution.
Let $F=\operatorname{diag}(w_j:j\in S)$ and use the same
$M_a=T^{m+k}/7^k$ and $X_a=M_a F^{\otimes m}$ for all a.
This gives the correct trace and every required Fourier diagonal.
A clique has at most $2^k$ words, so $M_B/T^m\le(2T/7)^k<1$
for positive k. The norm of its sum is exactly $M_B/T^m$, even
smaller than the required ceiling. It also satisfies the frequency
estimate since every nonconstant ratio $r_j<q$. The fourth moment
diagonal bound holds since $M_B/T^m\le (M_B/T^m)^{1/2}$.
Yet $\sum_i A_i=7F$, so the assembled operator is
$T^{m+k} F^{\otimes(m+k)}$ of norm one. Rounding each $M_a$
down to an integer preserves the local inequalities and gives
norm tending to one for fixed k as m increases.

The omitted condition can be written exactly. All entries of H
are nonzero since a nontrivial seventh root cannot be a cube root.
Undoing the Schur product entry by entry must recover projections
$Y_a=\Pi_{C_a}$ with $Y_aY_b=0$ on distinct adjacent prefixes.
For the example the inverse gives the same diagonal matrices,
which fail idempotence for positive masses. Even idempotence
alone need not force the required word representation.
