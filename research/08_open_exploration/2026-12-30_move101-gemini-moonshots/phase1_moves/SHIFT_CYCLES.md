# Induced Cycles in Binary Thickenings of Near-Theta Codes for $C_7$

[Shift](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHIFT.md)
used translated orthogonality with independent partners.
[Triangles](SHIFT_TRIANGLES.md) enforce a return. Here we impose
both a return and the absence of every chord.

## Setup and Notation

Let $C_7$ be the $7$-cycle on $\mathbb{Z}_7$ with closed confusability $u \sim_c v$ whenever $u - v \in \{-1, 0, 1\} \pmod 7$. In the $n$-th strong power $C_7^{\boxtimes n}$ on $\mathbb{Z}_7^n$, write $x \sim_c y$ if $x_i \sim_c y_i$ for all $i \in [n]$, and define the separation count
$$d_{\mathrm{sep}}(x, y) = \big|\{i \in [n] \mid x_i - y_i \notin \{-1, 0, 1\} \pmod 7\}\big|.$$
Two vertices $x, y \in \mathbb{Z}_7^n$ form a nonedge iff $d_{\mathrm{sep}}(x, y) \ge 1$.

Let $C \subset \mathbb{Z}_7^n$ be an independent set (zero-error code) of size $M = |C|$ in $C_7^{\boxtimes n}$, and define its logarithmic deficit from the Lovász theta bound $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ by
$$\Delta = n \ln \vartheta(C_7) - \ln M \ge 0.$$
Define the binary thickening
$$D = C + \{0,1\}^n \subset \mathbb{Z}_7^n.$$
Because $C$ is an independent set, $c - c' \notin \{-1,0,1\}^n$ for distinct $c, c' \in C$, so the $2^n$ translates $C + \epsilon$ ($\epsilon \in \{0,1\}^n$) are pairwise disjoint and $|D| = 2^n M$.

Let $P \in \mathbb{R}^{7 \times 7}$ be the Lovász umbrella Gram matrix of $C_7$, the symmetric circulant matrix with first row $(1, \alpha, 0, 0, 0, 0, \alpha)$ where $\alpha = \frac{1}{2\cos(\pi/7)}$. Its eigenvalues are
$$\mu_0 = 1 + 2\alpha \quad (\text{mult. } 1), \qquad \mu_1 = 1 + 2\alpha\cos\!\left(\tfrac{2\pi}{7}\right) \quad (\text{mult. } 2),$$
$$\mu_2 = 1 + 2\alpha\cos\!\left(\tfrac{4\pi}{7}\right) \quad (\text{mult. } 2), \qquad \mu_3 = 0 \quad (\text{mult. } 2).$$
Thus $P = U^T U$ for a $5 \times 7$ matrix $U$ with unit columns $u_0, \dots, u_6 \in \mathbb{R}^5$ and a unit handle $h \in \mathbb{R}^5$ satisfying $(h^T u_j)^2 = \mu_0 / 7 = \vartheta(C_7)^{-1}$ for all $j \in \mathbb{Z}_7$.

Define the principal submatrix
$$B = \frac{1}{2^n} P^{\otimes n}[D, D] \in \mathbb{R}^{D \times D}.$$

---

## Theorem

Fix an integer $r\ge200$ and set $\eta=\delta=1/1000$.
Suppose $Z=\operatorname{tr}(B^r)\ge e^{-r\delta n}$.
All but an exponentially small fraction of Z comes from induced
r-cycles in D whose every nonconsecutive pair has more than
$\eta n$ separating coordinates. In particular, if D has no
such cycle then $M<(\vartheta(C_7)e^{-\delta})^n$ for all
sufficiently large n at this fixed r. The trace hypothesis holds
when $\Delta\le\delta n$.

## Proof

### 1. Contraction, Trace, and Handle Lower Bound

Write $U_D$ for the $5^n \times |D|$ matrix with columns $u^{\otimes n}_x$ ($x \in D$). Then $B = 2^{-n} U_D^T U_D$ is PSD and has the same nonzero eigenvalues as
$$\tilde{B} = \frac{1}{2^n} U_D U_D^T = \frac{1}{2^n} \sum_{\epsilon \in \{0,1\}^n} \Pi_\epsilon, \qquad \Pi_\epsilon = \sum_{x \in C + \epsilon} u^{\otimes n}_x (u^{\otimes n}_x)^T.$$
For each $\epsilon \in \{0,1\}^n$, the translate $C + \epsilon$ is an independent set in $C_7^{\boxtimes n}$, so $P^{\otimes n}[C+\epsilon, C+\epsilon] = I_M$ and $\Pi_\epsilon$ is a rank-$M$ orthogonal projection ($0 \preceq \Pi_\epsilon \preceq I$). Averaging over $\epsilon$ gives $0 \preceq \tilde{B} \preceq I$, hence $0 \preceq B \preceq I$, and
$$\operatorname{tr}(B) = \operatorname{tr}(\tilde{B}) = \frac{1}{2^n} \sum_{\epsilon \in \{0,1\}^n} \operatorname{tr}(\Pi_\epsilon) = M.$$

Let $H = h^{\otimes n} \in (\mathbb{R}^5)^{\otimes n}$, so $\|H\|_2 = 1$. For each $\epsilon \in \{0,1\}^n$,
$$H^T \Pi_\epsilon H = \sum_{x \in C + \epsilon} (H^T u^{\otimes n}_x)^2 = M \cdot \vartheta(C_7)^{-n} = e^{-\Delta}.$$
Averaging over $\epsilon$ yields $H^T \tilde{B} H = e^{-\Delta}$. Since $\tilde{B} \succeq 0$ and $\|H\|_2 = 1$,
$$Z = \operatorname{tr}(B^r) = \operatorname{tr}(\tilde{B}^r) \ge \lambda_{\max}(\tilde{B})^r \ge (H^T \tilde{B} H)^r = e^{-r\Delta}.$$

### 2. Closed Walk Law and Separation Mask

Since $P$ is entrywise nonnegative with $P_{uv} > 0$ iff $u \sim_c v$, the matrix $B$ is entrywise nonnegative with $B_{xy} > 0$ iff $x \sim_c y$. Define a probability distribution on $D^r$ by
$$\mathbb{P}(x_0, \dots, x_{r-1}) = \frac{1}{Z} \prod_{t=0}^{r-1} B_{x_t, x_{t+1}} \qquad (\text{indices mod } r).$$
Every walk in the support has $x_t \sim_c x_{t+1}$ for all $t \in \mathbb{Z}_r$. If $d_{\mathrm{sep}}(x_s, x_t) > \eta n$ for every pair $(s, t)$ at cyclic lag $2 \le d_{\mathbb{Z}_r}(s, t) \le \lfloor r/2 \rfloor$ (with $\eta \ge 0$), then no lazy step $x_t = x_{t+1}$ can occur (otherwise $x_{t-1} \sim_c x_{t+1}$ at lag $2$), all $r$ vertices are distinct, and $(x_0, \dots, x_{r-1})$ is an induced $r$-cycle with more than $\eta n$ separating sites on every nonedge.

Let $K_\eta \in \{0,1\}^{D \times D}$ be the mask $(K_\eta)_{xy} = \mathbf{1}_{d_{\mathrm{sep}}(x,y) \le \eta n}$. By cyclic symmetry and the union bound, the failure probability is at most
$$r \sum_{l=2}^{\lfloor r/2 \rfloor} p_l(\eta), \qquad p_l(\eta) = \frac{1}{Z} \sum_{\substack{x, y \in D \\ d_{\mathrm{sep}}(x,y) \le \eta n}} (B^l)_{xy} (B^{r-l})_{yx} = \frac{1}{Z} \operatorname{tr}\!\big((B^l \odot K_\eta) B^{r-l}\big).$$

### 3. Short Lags ($2 \le l < 8$)

For $A_l = B^l \odot K_\eta$, entrywise nonnegativity of $P$ gives $(B^l)_{xy} \le (P^l / 2^l)^{\otimes n}_{xy}$. Define the single-coordinate confusable and separating sums
$$\rho_l = \frac{(P^l)_{00} + 2(P^l)_{01}}{2^l}, \qquad \sigma_l = \frac{2(P^l)_{02} + 2(P^l)_{03}}{2^l}.$$
Every row sum of $A_l$ is bounded by
$$\sum_{\substack{y \in \mathbb{Z}_7^n \\ d_{\mathrm{sep}}(x,y) \le \eta n}} \left(\frac{P^l}{2^l}\right)^{\otimes n}_{xy} = \sum_{k=0}^{\lfloor \eta n \rfloor} \binom{n}{k} \sigma_l^k \rho_l^{n-k} \le \rho_l^n \, e^{n \psi_l(\eta)},$$
where $\psi_l(\eta)=h(\eta)+\eta l\log 2$ for binary entropy
h in nats. Indeed $\sigma_l/\rho_l\le2^l$ since the total
is at most $(1.055)^l$ and $\rho_l\ge 1/2$ as checked below.
Use the binomial volume bound and the maximum row sum bound for
the norm of a symmetric nonnegative matrix. Since $B^{r-l}$ is PSD,
$$\operatorname{tr}(A_l B^{r-l}) \le \|A_l\|_{\mathrm{op}} \operatorname{tr}(B^{r-l}) \le \rho_l^n \, e^{n \psi_l(\eta)} \operatorname{tr}(B^{r-l}).$$

Let $\lambda_1, \dots, \lambda_{|D|} \ge 0$ be the eigenvalues of $B$. Writing $r - l = \frac{l}{r-1} \cdot 1 + \left(1 - \frac{l}{r-1}\right) r$, Hölder's inequality gives
$$\operatorname{tr}(B^{r-l}) = \sum_i \lambda_i^{\frac{l}{r-1}} (\lambda_i^r)^{1 - \frac{l}{r-1}} \le \operatorname{tr}(B)^{\frac{l}{r-1}} \operatorname{tr}(B^r)^{1 - \frac{l}{r-1}} = M^{\frac{l}{r-1}} Z^{1 - \frac{l}{r-1}}.$$
Therefore
$$
p_l(\eta)\le[\rho_l e^{\psi_l(\eta)} (4e^{r\delta})^{l/(r-1)}]^n
$$
by $M\le4^n$ and the trace hypothesis.

### 4. Long Lags ($8 \le l \le \lfloor r/2 \rfloor$)

Since $B^l \succeq 0$ and $B^{r-l} \succeq 0$, Cauchy-Schwarz gives $(B^l)_{xy} \le \sqrt{(B^l)_{xx}(B^l)_{yy}}$ and $(B^{r-l})_{yx} \le \sqrt{(B^{r-l})_{xx}(B^{r-l})_{yy}}$. For each fixed $x \in D$, the map $m \mapsto (B^m)_{xx}$ is log-convex on $[0, \infty)$. Interpolating both $m = l$ and $m = r - l$ between $8$ and $r$ gives
$$(B^l)_{xx} \le (B^8)_{xx}^{\frac{r-l}{r-8}} (B^r)_{xx}^{\frac{l-8}{r-8}}, \qquad (B^{r-l})_{xx} \le (B^8)_{xx}^{\frac{l}{r-8}} (B^r)_{xx}^{\frac{r-l-8}{r-8}}.$$
Multiplying the two bounds yields
$$(B^l)_{xx}(B^{r-l})_{xx} \le (B^8)_{xx}^{\frac{r}{r-8}} (B^r)_{xx}^{\frac{r-16}{r-8}}.$$
Set $\beta_8 = (P^8)_{00} / 256$, so $(B^8)_{xx} \le \beta_8^n$ for all $x \in D$. Using $\sqrt{ab} \le (a+b)/2$ on the symmetric mask $K_\eta$,
$$\sum_{\substack{x, y \in D \\ d_{\mathrm{sep}}(x,y) \le \eta n}} (B^l)_{xy} (B^{r-l})_{yx} \le \beta_8^{\frac{rn}{r-8}} \sum_{\substack{x, y \in D \\ d_{\mathrm{sep}}(x,y) \le \eta n}} \frac{(B^r)_{xx}^{\frac{r-16}{r-8}} + (B^r)_{yy}^{\frac{r-16}{r-8}}}{2}.$$
Each $x \in D$ has at most $\sum_{k=0}^{\lfloor \eta n \rfloor} \binom{n}{k} 4^k 3^{n-k} \le 3^n e^{n \phi(\eta)}$ neighbors $y \in \mathbb{Z}_7^n$ with $d_{\mathrm{sep}}(x, y) \le \eta n$, where $\phi(0) = 0$ and $\phi(\eta) = h(\eta) + \eta \ln(4/3)$ for $0 < \eta \le 4/7$. Since $\frac{r-16}{r-8} = 1 - \frac{8}{r-8} \in (0, 1)$, Jensen's inequality (concavity of $t \mapsto t^{1 - 8/(r-8)}$) yields
$$\sum_{x \in D} (B^r)_{xx}^{1 - \frac{8}{r-8}} \le |D|^{\frac{8}{r-8}} \left(\sum_{x \in D} (B^r)_{xx}\right)^{1 - \frac{8}{r-8}} = (2^n M)^{\frac{8}{r-8}} Z^{1 - \frac{8}{r-8}}.$$
Dividing by Z and using $|D|\le8^n$ gives
$$
p_l(\eta)\le[3e^{\phi(\eta)}\beta_8^{r/(r-8)}
 (8e^{r\delta})^{8/(r-8)}]^n.
$$

### 5. Uniform numerical bounds

The [rational checks](../checks/shift_cycles.py) establish that both
bracketed bases are strictly below one at r equal to 200, even
replacing $4/3$ by 7 in the volume factor, and increasing
$\alpha$ to 0.555 in the upper estimates for walk entries.
Both estimates decrease with r. For the second, group the
r-dependent factors as
$\beta_8 e^{8\delta}(8\beta_8 e^{8\delta})^{8/(r-8)}$
and note $8\beta_8>1$ from the walks with at most four
nonstationary steps. The checker verifies both lower estimates by scaling each upper polynomial by the lower-to-upper endpoint ratio raised to its degree. Thus the finite union over lags gives
exponential decay for each fixed r.

## A control that also passes the weighted test

**Setup.** Let $P = I + u A(C_7)$ with $u = \frac{1}{2\cos(\pi/7)}$. Its eigenvalues are $\lambda_k = 1 + 2u\cos(2\pi k/7)$ for $k \in \mathbb{Z}_7$. $\lambda_3 = \lambda_4 = 0$ and $\lambda_k > 0$ for $k \in \{-2,-1,0,1,2\}$. Thus $P \succeq 0$ has rank $5$ with Gram vectors $v_0,\dots,v_6 \in \mathbb{R}^5$ ($\langle v_i,v_j\rangle = P_{ij}$) and Lovász theta $T = \frac{7}{1+2u} = \frac{7}{\lambda_0}$. For any independent set $S \subset C_7$, let $\Pi_S = \sum_{i \in S} v_i v_i^*$.

**1. Binary shifts ($s \in \{0,1\}^n$ i.i.d. uniform).** For $C = \{0,2,4\}^n$, $\Pi_{C+s} = \bigotimes_{j=1}^n \Pi_{\{0,2,4\}+s_j}$, so $W = \mathbb{E}_s[\Pi_{C+s}] = W_1^{\otimes n}$ with $W_1 = \frac{1}{2}(\Pi_{\{0,2,4\}} + \Pi_{\{1,3,5\}}) = \frac{1}{2}\sum_{i=0}^5 v_i v_i^*$. The nonzero spectrum of $2W_1$ matches $P|_{0..5} = I_6 + u A(P_6)$. Since $\lambda_{\max}(A(P_6)) = 2\cos(\pi/7) = 1/u$, $\lambda_{\max}(W_1) = \frac{1+1}{2} = 1$, giving $\|W\| = 1^n = 1$.

**2. Ternary shifts ($s \in \{0,1,2\}^n$ i.i.d. uniform).** Here $W' = W_1'^{\otimes n}$ with $W_1' = \frac{1}{3}(\Pi_{\{0,2,4\}} + \Pi_{\{1,3,5\}} + \Pi_{\{2,4,6\}})$. Because the $5$ nonzero Fourier frequencies $\{-2,-1,0,1,2\}$ are contiguous, any $5$ vectors $v_j$ form a scaled Vandermonde matrix and are linearly independent. Thus $\operatorname{span}\{v_0,v_2,v_4\} \cap \operatorname{span}\{v_2,v_4,v_6\} = \operatorname{span}\{v_2,v_4\}$, which is disjoint from $\operatorname{span}\{v_1,v_3,v_5\}$ (as $|\{1,2,3,4,5\}|=5$). The three ranges have trivial intersection, so $\rho := \|W_1'\| < 1$ and $\|W'\| = \rho^n < 1$.

**3. General lower bound.** Let $h = \frac{1}{\sqrt{7(1+2u)}}\sum_{i=0}^6 v_i$ ($\|h\|=1$, $\langle h,v_i\rangle = T^{-1/2}$) and $H = h^{\otimes n}$. For any $M$-word separated code $C$ and shift $s$, $\langle H, \Pi_{C+s} H\rangle = \sum_{x \in C} |\langle H, v_{x+s}\rangle|^2 = M/T^n$. Averaging over $s$ yields $\|\mathbb{E}_s[\Pi_{C+s}]\| \ge M/T^n$.


Consequently in the binary case even this product code of size
$3^n$ has $Z\ge1$ and contributes at least $1-e^{-\Omega(n)}$
weight on the required induced cycles. The third translate
removes this particular obstruction. A uniform exponential
norm bound for the ternary average on arbitrary separated codes
would imply strictness. A large norm alone need not give
a large code, as the binary example illustrates.
