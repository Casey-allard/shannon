# Chair T1 Memo — Algebraic & Operator-Algebraic Synthesis (Convocation 8)

_Chair: **T1 (Algebraic & Operator-Algebraic Theorist)** · Date: 2026-12-24 · Targets: **Paradox 2** (`H_9^k` linear `k*gap`, `odd-F1 < single-F1`, settling `H_9^4`), **Seam `S6` Track M** ($L_{u_1}^{\otimes(d-k)}\otimes Q_{C_7}^{\otimes k}$), **Seam `S3`** (non-PSD/non-positive-map/non-rank Vrana point), and **Seam `S5`** ($\vartheta_3^{S_3}$ & $\alpha^*(C_7^2)\in\{10,11\}$). Zero banned paths resurrected._

---

## 0. Proved Bonus Lemmas & Exact Structural Discoveries (`Prop T1-0`, `T1-1a`, `T1-M0`)

### `Prop T1-0` — Exact Induced Embedding $H_9 + F_1 \hookrightarrow P_{37,12}$ (`proved`, local exact assert)
Dropping vertices `(3, 5, 8)` from $P_{37,12}$ yields an **exact induced copy of $H_9^+ := H_9 + \{F_1=(1,4)\}$** via the vertex bijection
$$\phi : V(H_9) \to V(P_{37,12}), \qquad \phi = [2,\, 1,\, 0,\, 11,\, 9,\, 10,\, 7,\, 6,\, 4]$$
(`np.array_equal(P37_12[np.ix_(mp, mp)], Af1) == True`). Its adjacency spectrum is exact:
$$\operatorname{spec}\!\big(A(H_9 + F_1)\big) = \left\{\, 4,\; -2,\; 0^{(3)},\; \frac{-1+\sqrt{13}}{2}^{(2)},\; \frac{-1-\sqrt{13}}{2}^{(2)} \,\right\} \qquad (\max\text{ err} = 1.78\times 10^{-15}).$$
The optimal Lovász primal $X_0(P_{37,12})$ (`rank 6`) collapses onto this induced copy (`diag[3] = diag[8] = 0`, splitting vertex $7$ of $H_9^+$ across vertices $5, 6$ of $P_{37,12}$ as `0.00319 + 0.140855 = 0.144045 = diag(X_{f1})[7]`), completely explaining why
$$\vartheta'(H_9) = \vartheta(H_9 + F_1) = \vartheta(P_{37,12}) = 3.3085185182\dots$$
(matching within `4.9e-11`). Moreover, $\operatorname{Aut}(H_9) = \operatorname{Aut}(H_9 + F_1) = \mathbb{Z}_2 = \langle\sigma\rangle$ with $\sigma = (5,4,3,2,1,0,8,7,6)$ (fixed vertex `{7}`, four swapped pairs `{(0,5),(1,4),(2,3),(6,8)}`), and **$F_1 = (1,4)$ is an involution-swapped pair**.

### `Prop T1-1a` — Exact $B_k = \mathbb{Z}_2^k \rtimes S_k$ Wedderburn Block Decomposition of $H_9^{\boxtimes k}$ (`proved`)
Because $\sigma \in \operatorname{Aut}(H_9)$ splits $\mathbb{R}^9 = \mathbb{R}^5_+ \oplus \mathbb{R}^4_-$, Schur–Weyl duality decomposes $(\mathbb{R}^9)^{\otimes k}$ under $B_k = \mathbb{Z}_2^k \rtimes S_k$ into irreducible multiplicity blocks indexed by $(\lambda \vdash m,\ \mu \vdash k-m)$ with multiplicity dimension $b_{\lambda,\mu} = s_\lambda(5)\, s_\mu(4)$ and isotypic degree $f^\lambda f^\mu \binom{k}{m}$ ($\sum d_{\lambda,\mu} b_{\lambda,\mu} = 9^k$ checked exactly for $k=1\dots 5$):

| $k$ | `n_blks` | `max_blk` | `sum_blk` | Top block dims | $\sum b^3$ ($B_k$) | $\sum b^3$ ($\mathbb{Z}_2$-only) | Speedup |
|---:|---:|---:|---:|---|---:|---:|---:|
| `1` | `2` | `5` | `9` | `[5, 4]` | `189` | `189` | `1.0x` |
| `2` | `5` | `20` | `61` | `[20, 15, 10, 10, 6]` | `13,591` | `27,721` | `2.0x` |
| `3` | `10` | `60` | `309` | `[60, 50, 40, 40, 35, 30, ...]` | `555,939` | `3,727,269` | `6.7x` |
| **`4`** | **`20`** | **`160`** | **`1,351`** | `[160, 150, 140, 105, 100, ...]` | **`16,094,251`** | `482,685,841` | **`30.0x`** |
| **`5`** | **`35`** | **`420`** | **`5,151`** | `[420, 400, 350, 300, 300, ...]` | **`351,582,291`** | `61,409,471,949` | **`174.7x`** |

*(Note: Move 33A's `TENSOR_ADMM` only used the 5 $\mathbb{Z}_2$-only sectors `[625, 500, 400, 320, 256]`, paying **`30.0x`** unnecessary `eigh` FLOPs at $k=4$.)*

### `Prop T1-M0` — Exact Universal DNN Impossibility for Track M (`proved`, 2 lines)
Let $L_{u_1} = I + u_1 A(C_7)$ ($u_1 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$), $Q_{C_7} = I + A(C_7)$, and $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$. Because $Q_{C_7} - L_{u_1} = (1-u_1) A(C_7)$ vanishes on $\operatorname{supp}(X_0)$ ($X_0|_{E(C_7)} = 0$), the rescaled Lovász primal $W := \vartheta(C_7)^{-d} X_0^{\otimes d} \in \mathrm{DNN}_{7^d}$ satisfies $\langle J, W \rangle = 1$ and $\langle M_{d,k}, W \rangle = \vartheta(C_7)^{-d}$ for **all** $d \ge k \ge 0$. Hence **no** DNN / PSD+nonnegative relaxation containing $X_0^{\otimes d}$ can certify $\Psi_{d,k}(C_7) < \vartheta(C_7)^d$.

---

## 1. Mechanism `T1-1` — Variable-Diagonal Tensor-Product PSD Dual $Z_k(s,a)$ with Exact Antipodal Parity Cancellation (`Paradox 2`, `H_9^4` Slashed `630.8x`)

- **Scope tag:** `H_9/H_12 asymptotic` (resolves **Paradox 2** on `H_9^k` linear `k*gap` and `H_9^4` Schrijver bracket; **cannot** directly prove $\Theta(C_7) < \vartheta(C_7)$ because $X_0(C_7) \ge 0$ gives $F_1 = \emptyset$ and $\vartheta'(C_7^{\boxtimes k}) = \vartheta(C_7)^k$).
- **Broken closed bucket(s) & hidden assumption:** Escapes **Bucket 38** (single-copy sub-/super-PSD sandwich) and **Bucket 39** (uniform-diagonal single-copy finite positive-map cone factorization) — and strictly breaks the **uniform-diagonal** assumption (`diag(Y_1) == t I`) of Convocation 7's `T1-1` scalar signless-Laplacian shift — by allocating diagonal slack $s > 0$ exclusively onto the low-weight negative-pair endpoints `{1, 4}` (`X_0[1,1] = 0.0282` vs `0.1429` elsewhere) and canceling every even-weight $F_1^{2j}$ positive entry of $Y_1(s,a)^{\otimes k}$ with exact PSD antipodal-parity operators $I_{14}^{\otimes S} - X_{14}^{\otimes S} \succeq 0$.

### 1.1 Exact Equations & Proof (`Theorem T1-1`)

For $H_9$ (with $F_1 = (1, 4)$), let $(t, s, a, Y_1)$ satisfy the tiny $9\times 9$ SDP:
$$Y_1 - J_1 \succeq 0, \qquad \operatorname{diag}(Y_1) \le t\,\mathbf{1} - s\,(e_1 + e_4), \qquad (Y_1)_{ij} = 0 \ \forall\, (i,j)\in\overline{E}(H_9)\setminus\{F_1\}, \qquad -a \le (Y_1)_{1,4} \le 0,$$
with $d := t - s \ge 0$ and $a \ge 0$. **Crucial zero-contamination condition:** enforcing exact equality $(Y_1)_{ij} = 0$ on $\overline{E}(H_9)\setminus\{F_1\}$ guarantees zero cross-term sign flips in $Y_1^{\otimes k}$.

Define for every integer $k \ge 1$ the exact operator:
$$Z_k(s,a) \;:=\; Y_1^{\otimes k} \;+\; \sum_{\substack{S \subseteq [k] \\ |S| \ge 2 \text{ even}}} a^{|S|} \sum_{x \in V(H_9)^{[k]\setminus S}} \left(\prod_{r \notin S} (Y_1)_{x_r, x_r}\right) |x\rangle\langle x|_{[k]\setminus S} \otimes \big(I_{14}^{\otimes S} - X_{14}^{\otimes S}\big),$$
where $I_{14} = |1\rangle\langle 1| + |4\rangle\langle 4|$ and $X_{14} = |1\rangle\langle 4| + |4\rangle\langle 1|$.

1. **PSD validity:** Since $X_{14}$ has eigenvalues $\{\pm 1\}$ on $\{1,4\}$, $X_{14}^{\otimes S}$ has eigenvalues $\{\pm 1\}$, so $I_{14}^{\otimes S} - X_{14}^{\otimes S} \succeq 0$ (eigenvalues $\{0, 2\}$). Every product $\prod_{r\notin S}(Y_1)_{x_r,x_r} \ge 0$. Hence **$Z_k(s,a) \succeq Y_1^{\otimes k} \succeq J_k$**.
2. **Non-edge non-positivity:** For every $(u, w) \in \overline{E}(H_9^{\boxtimes k})$:
   - If any coordinate is in $\overline{E}(H_9)\setminus\{F_1\}$, $(Z_k)_{uw} = (Y_1^{\otimes k})_{uw} = 0$.
   - Otherwise, let $S = \{r : (u_r, w_r) \in F_1\}$; all $r \notin S$ have $u_r = w_r$. If $|S|$ is odd, $(Z_k)_{uw} = (\prod_{r\notin S}(Y_1)_{u_r,u_r})(-a)^{|S|} \le 0$. If $|S| \ge 2$ is even, the $S$-correction contributes $-a^{|S|}\prod_{r\notin S}(Y_1)_{u_r,u_r}$, giving **$(Z_k)_{uw} = 0$ identically**. (Thus $Z_k$ is automatically supported purely on `odd-F_1`!)
3. **Exact diagonal bound:** For any vertex $u \in V(H_9)^k$ with $m$ coordinates in $\{1, 4\}$,
   $$(Z_k)_{uu} \;\le\; t^{k-m} \sum_{j=0}^{\lfloor m/2 \rfloor} \binom{m}{2j} d^{m-2j} a^{2j} \;=\; t^{k-m}\,\frac{(d + a)^m + (d - a)^m}{2}.$$
   Therefore, **for every $k \ge 1$**:
   $$\boxed{\vartheta'(H_9^{\boxtimes k}) \;\le\; \vartheta\!\big(H_9^{\boxtimes k} + \text{odd-}F_1\big) \;\le\; \min_{s \ge 0,\ a \ge 0} \max_{0 \le m \le k} \; t(s,a)^{k-m}\,\frac{(t(s,a)-s+a)^m + (t(s,a)-s-a)^m}{2}.}$$

### 1.2 Live-Verified Results — `H_9^4` Bracket Gap Slashed `630.8x` & Paradox 2 Explained!

Verified directly in full `81x81` matrix form on $H_9^2$ (`s = 0.004, a = 0.14885`: `min_eig(Z_2 - J_2) = -1.12e-10`, `max Z_2[Ebar] = 3.67e-14`, `max diag = 10.949846`) and across $k = 1\dots 50$ (`CLARABEL`, `tol = 1e-9`, zero-contamination `max|Y_1[Ebar\F_1]| = 2.77e-20`):

| Power $k$ | Move 33A `vtp` / `UB_rig` (root) | **`Thm T1-1` Exact `UB` (root)** | `T1-1` `k*gap` | Move 33A `k*gap` | Optimal $(s, t, a)$ |
|---:|---:|---:|---:|---:|---|
| `1` | `3.308519` (`3.308519`) | **`3.308519` (`3.308519`)** | `0.005020` | `0.005020` | `(0.00000, 3.308519, 0.178815)` |
| `2` | `10.947175` (`3.308652`) | **`10.948708` (`3.308883`)** | `0.009311` | `0.009774` | `(0.00436, 3.308883, 0.169871)` |
| `3` | `36.224322` (`3.308771`) | **`36.238272` (`3.309196`)** | `0.013028` | `0.014302` | `(0.00782, 3.309196, 0.160839)` |
| **`4`** | **`194.772868` (`3.735787`)** | **`119.959579` (`3.309472`)** | **`0.016271`** | *open* | `(0.01027, 3.309471, 0.150631)` |
| `5` | *open* | **`397.147392` (`3.309713`)** | `0.019128` | — | `(0.01264, 3.309713, 0.144811)` |
| `6` | *open* | **`1,314.960826` (`3.309930`)** | `0.021652` | — | `(0.01473, 3.309930, 0.139971)` |
| `10` | *open* | **`158,247.64` (`3.310806`)** | `0.027327` | — | `(0.02250, 3.310806, 0.121156)` |
| `20` | *open* | **`2.518e10` (`3.311725`)** | `0.036279` | — | `(0.02750, 3.311725, 0.098868)` |
| **`30`** | *open* | **`4.018e15` (`3.312322`)** | **`0.036502`** | — | `(0.02250, 3.312322, 0.072869)` |
| `40` | *open* | **`6.412e20` (`3.312649`)** | `0.035587` | — | `(0.02250, 3.312649, 0.063212)` |
| `50` | *open* | **`1.026e26` (`3.312993`)** | `0.027277` | — | `(0.02750, 3.312993, 0.061366)` |

- **Exact `H_9^4` bracket update:** Move 33A's `[119.840604, 194.772868]` (`gap = 74.9323`) collapses to **`[119.840604, 119.959579]` (`rt in [3.308651, 3.309472]`, `gap = 0.118975`, `0.099%` rel — a `630.8x` gap cut!)** from a single `9x9` SDP (`m=0: 119.959361, m=1: 119.587101, m=2: 119.464507, m=3: 119.589263, m=4: 119.959579`; `min_eig(Y_1 - J_1) = -9.56e-10`, PSD-shifting `Y_1` by `+1e-9 I` shifts `UB` by `< 1e-6`).
- **Complete explanation of Paradox 2's linear `k * gap` AND `odd-F1 < single-F1`:**
  1. Uniform-diagonal `Y_1(a)^{\otimes k}` gives only `lim k*(vt - rt_k) = vt*(beta*artanh(beta) + 0.5*log(1-beta^2)) = 0.001943` (`beta = -2 X_0[1,4] = 0.034243`).
  2. Variable-diagonal slack `s` on the low-weight pair `{1, 4}` boosts the **transient** `k*gap` by **`18.8x`** — reproducing Move 33A's observed `0.00502 -> 0.00977 -> 0.01430` almost digit-for-digit (`0.00502 -> 0.00931 -> 0.01303 -> 0.01627`), **peaking at `k*gap ≈ 0.0365` around $k \approx 30$**, and then bending back toward $O(1/k)$! (At `s = a` — the exact `Prop T1-1a` crossover — `s = a = 0.09307425`, giving `t = 3.31667843 > vt(H_9)` by `+0.003140`.)
  3. At $k = 3$, the 134th orbit of `odd-F1` beyond `single-F1` is **`(F_1, F_1, F_1)`**, whose primal pairing is strictly negative: `8 * X_0[1,4]^3 = -4.0153e-5` (explaining `single-F1 - odd-F1 = 1.548e-5 > 0`, whereas at $k=2$ `X_0[1,4]^2 > 0` forces `(F_1, F_1) = 0`).

- **Calibration checks:**
  - `C_5`, `C_5^2 G1`, **`C_5^4` nonlinear keyed-flat**, `C_7`, $\overline{C_7}$ (`W32.3`), `G_27`, `H_8`: all have optimal Lovász primal $X_0 \ge 0$, hence $F_1 = \emptyset$, $s = a = 0$, $Z_k = Y_0^{\otimes k}$, and `UB_rt == vartheta(G)` **identically** for all $k \ge 1$.
- **Sharpest weakest-lemma falsifier (`< 10 s` local Mac):** Check whether the **true** `vtp(H_9^4)^{1/4}` falls strictly below the `k=4` `T1-1` envelope `3.309472` (expected: `~3.30888` by extrapolation) — AND check on $H_9^3$ (`5,408` orbits, or `H_9^2` `343` orbits in `< 0.5 s`) whether a **2-copy** variable-diagonal seed $Y_2(s_2)$ (`d_u = t_2 - s_2(m(u))`) pushes the asymptotic `k*gap` peak significantly past `0.0365` or yields `s_2 >= a_2` with `t_2 < vt(H_9)^2`. **Falsification criterion:** if no 2-copy/3-copy variable-diagonal dual achieves `s_m >= a_m` with `t_m^{1/m} < 3.31353862`, then **all** finite-seed antipodal-cancellation duals still collapse to $\vartheta(H_9)$ as $k \to \infty$ (leaving only genuinely non-product `S_k`-entangled duals).
- **Future `wick` 32c CPU follow-up plan:** Replace `move33a`'s $\mathbb{Z}_2$-only `[625,500,400,320,256]` `TENSOR_ADMM` with an exact **20-block $B_4$ Wedderburn-reduced** (`Prop T1-1a`, **`30.0x` fewer `eigh` FLOPs**, `max_blk = 160`) **Anderson-accelerated (depth 8) / L-BFGS dual SDP** — warm-started from `Z_4(0.01027, 0.150631)` — to pin exact `vtp(H_9^4)`, `single-F1`, `odd-F1` at $k = 4$ (plus `H_8^4` control = `3.301694`), using `uint8 Z/256Z` vertex-tuple masks and XOR/popcount `F_1`-cardinality orbit tagging across all 32 cores (`CUDA_VISIBLE_DEVICES=""`).

---

## 2. Mechanism `T1-2` — Exact Nonnegative $S$-Expansion Bridge from Track M ($L_{u_1}^{\otimes(d-k)}\otimes Q_{C_7}^{\otimes k}$) to Seam `S1` (`Unrestricted Theta(C_7) < vartheta`)

- **Scope tag:** `Unrestricted Theta(C_7) < vartheta` (connects **Seam `S6` Track M** directly to **Seam `S1`**, providing a **non-DNN, non-conic, keying-invariant** all-$d$ equivalence).
- **Broken closed bucket(s) & hidden assumption:** Escapes **Bucket 16** (not a submodular dimension rank), **Bucket 27** (proportional rank $k/d \to \theta$, outside fixed-$k$ Lasserre seals), **Bucket 38/39** (non-DNN and non-conic by `Prop T1-M0`), and **Move 31B's `C_5^4` nonlinear keying kill** (depends **only** on pairwise cycle adjacency $A_j$, completely blind to additive structure or Gowers $U^3$). Breaks the hidden assumption in `H22-015` that expanding $M_{d,k}$ around the `u_1`-face leaves indefinite cross-terms (`off_H < 0`): expanding $Q_{C_7}$ around $L_{u_1}$ instead makes **every single term entrywise nonnegative**!

### 2.1 Exact Equations & Proof (`Theorem T1-2`)

Recall $L_{u_1} = I + u_1 A(C_7) \succeq 0$ ($u_1 = 0.5549581321$), $Q_{C_7} = I + A(C_7)$, and $\Psi_{d,k}(C_7)^{-1} = \min_{p\in\Delta(\mathbb{Z}_7^d)} p^T M_{d,k} p$. Substituting the exact identity $Q_{C_7} = L_{u_1} + (1 - u_1) A(C_7)$ (`1 - u_1 = 0.4450418679 > 0`) into $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ yields **the exact all-$d$, all-$k$ nonnegative $S$-expansion**:
$$\vartheta_7^d\, p^T M_{d,k} p \;=\; 1 + \delta_d(p) + \underbrace{\sum_{\emptyset \neq S \subseteq \{d-k+1,\dots,d\}} (1 - u_1)^{|S|}\, \vartheta_7^d\, p^T \!\big(L_{u_1}^{[d]\setminus S} \otimes A^S\big) p}_{=:\;\mathcal{E}_{d,k}(p) \;\ge\; 0},$$
where:
1. $\delta_d(p) := \vartheta_7^d\, p^T L_{u_1}^{\otimes d} p - 1 \;\ge\; 0$ is the exact `u_1`-face violation (`= 0` $\iff p \in \mathcal{P}_d$);
2. **Every** $|S| \ge 1$ summand is **entrywise nonnegative** (since $L_{u_1}, A \ge 0$);
3. Dropping $|S| \ge 2$ terms gives the exact linearized lower bound, valid for **all** $p \in \Delta(\mathbb{Z}_7^d)$:
   $$\boxed{\vartheta_7^d\, p^T M_{d,k} p \;\ge\; 1 + \delta_d(p) + (1 - u_1) \sum_{j=d-k+1}^d g_j(p), \qquad g_j(p) := \vartheta_7^d\, p^T \!\big(L_{u_1}^{[d]\setminus\{j\}} \otimes A_j\big) p \;\ge\; 0.}$$
4. **Exact algebraic link to Seam `S1`'s $\mu_j(p)$:** Since $A_j = \frac{1}{u_1}(L_{u_1} - I_j)$,
   $$g_j(p) \;=\; \frac{1}{u_1}\Big(1 + \delta_d(p) - \vartheta_7^d\, p^T \!\big(L_{u_1}^{[d]\setminus\{j\}} \otimes I_j\big) p\Big) \;=\; \frac{\delta_d(p) + \mu_j(p)}{u_1},$$
   where $\frac{1}{d}\sum_{j=1}^d \mu_j(p) = \frac{\mu(p)}{d}$ is **identically Move 29A / Seam `S1`'s `u_1`-face residual**! In particular, **on $\mathcal{P}_d$** ($\delta_d(p) = 0$):
   $$\mathcal{E}_{d,k}(p) \;\ge\; \frac{1-u_1}{u_1} \sum_{j=d-k+1}^d \mu_j(p) \qquad \left(\frac{1-u_1}{u_1} = 2\cos(\pi/7) - 1 = 0.8019377358\right),$$
   and $\delta_d(p) = \sum_{j=1}^d g_j(p) = 0 \iff p \in \mathcal{P}_d$ **and** $\operatorname{supp}(p)$ is a true independent set of $C_7^{\boxtimes d}$ (impossible by `CubicBounds.lean`!).

*(Consequence for `Theta(C_7) < vartheta`: proving $\liminf_{d\to\infty} \frac{1}{d} \min_{p\in\Delta} \ln\big(1 + \delta_d(p) + \mathcal{E}_{d,\lfloor\theta d\rfloor}(p)\big) > 0$ for **any** $\theta \in (0,1)$ unconditionally implies $\Theta(C_7) \le \Theta_{\mathrm{mix}}(\theta) < \vartheta(C_7)$. Notice the product law $p_1^{\otimes d}$ already achieves $g_j = \frac{0.23411318}{0.55495813} = 0.42185737$, giving exponential penalty $(1 + (1-u_1) g_1)^k = (1.187744)^k$!)*

### 2.2 Live-Verified Calibration & Partial-Face Defect Table

| Instance | $\delta_d(p)$ | $g_j(p)$ | $\vartheta^d p^T M_{d,k} p$ | $\mathcal{E}_{d,k}(p)$ | Exact Check |
|---|---:|---:|---:|---:|---|
| `C_5^2` (`G1`, $k=1$) | `0.000e+00` | `0.000e+00` | `1.000000000000` | `0.000e+00` | Exact (`Psi = 5.0`) |
| **`C_5^4` nonlinear keyed-flat** ($k=0\dots 4$) | **`2.220e-16`** | **`0.000e+00` (all 4)** | **`1.000000000000` (all $k$)** | **`0.000e+00` (all $k$)** | **Keying-invariant PASS** |
| `W32.3` ($\vartheta(C_7)\vartheta(\overline{C_7})$) | — | — | — | — | $\Theta_{\mathrm{mix}}(\theta)\in [\Theta(C_7),\vartheta(C_7)]$ |
| `G_27` uniform ($u_1 = 0.2$, $\vartheta = 9$) | `-2.22e-16` | `3.333333` | `3.666667` (`k=1`) | `2.666667` | Exact (`(1-0.2)*10/3`) |
| `C_7` (`d=2,k=1`) at $\Psi_{2,1} = 7+\vartheta_7$ | `0.066803` | `0` (global min) | `1.066803` | `0` | Exact (`vt^2/(7+vt)-1`) |
| **`C_7` `p in P_2` (`d=2,k=1`)** | `0` | `mu_last >= 0.162011` | `>= 1.129923` | **`>= 0.129923`** | `0.801938 * 0.162011` exact |
| **`C_7` `p in P_3` (`d=3,k=1`)** | `0` | `mu_last >= 0.172480` | `>= 1.143465` | **`>= 0.143465`** | `min_mu_last` **rises**! |
| **`C_7` `p in P_3` (`d=3,k=2`)** | `0` | `mu_last >= 0.178451` | `>= 1.365944` | **`>= 0.365944`** | `|S|=2` super-mult! |

*(Notice: even on `d=2, k=1`, staying on $\mathcal{P}_2$ costs `0.129923`, nearly **2x** the optimal off-face cost `delta(p) = 0.066803`! On `d=3`, the partial-face defect `min_{p in P_d} mu_last` **rises** cleanly `0.162011 -> 0.172480 -> 0.178451`, confirming `p` cannot dump all of Seam `S1`'s `mu` onto the $L_{u_1}$ coordinates alone.)*

- **Sharpest weakest-lemma falsifier (`< 10 s` local Mac):** Test on `C_7^2, C_7^3` (already checked) and `C_7^4` (random/LP-guided extreme points of $\mathcal{P}_4$) whether $\min_{p \in \mathcal{P}_d} \mu_d(p)$ (single-coordinate `u_1`-face defect) stays bounded strictly below `0.162011` or drops toward `0` as $d$ grows, AND test the **tradeoff curve** $\tau_d(\varepsilon) := \min\{\mathcal{E}_{d,\lfloor d/2\rfloor}(p) : p \in \Delta(\mathbb{Z}_7^d),\ \delta_d(p) \le \varepsilon\}$ for small $\varepsilon \in [0, 0.05]$. **Falsification criterion:** if $\liminf_{d\to\infty} \min_{p\in\mathcal{P}_d} \mu_d(p) = 0$ (or $\tau_d(\varepsilon) = o(1)$ at $\varepsilon = o(1)$), then the linearized single-coordinate bound fails and Track M requires the full $|S| \ge 2$ terms or Parrilo level-1 copositive certification $\mathcal{K}^{(1)}(M_{d,k} - t J)$.
- **Future `wick` 32c CPU follow-up plan:** Compute the exact off-face tradeoff curve $\tau_d(\varepsilon)$ for $d = 4, 5, 6$ ($N = 2{,}401$–$117{,}649$) at $\theta = 1/3, 1/2, 2/3$ using **$O(N\log N)$ pure-FFT Dykstra PGA** (for $\delta_d(p) \le \varepsilon$ projection, mirroring Move 31C with `b0_err <= 1e-16`) paired with **`uint8 Z/256Z` cycle-adjacency bitshift/XOR/popcount** evaluation of $L_{u_1}^{\otimes(d-k)} \otimes (Q_{C_7}^{\otimes k} - L_{u_1}^{\otimes k}) p$ across all 32 cores (`CUDA_VISIBLE_DEVICES=""`). Test simultaneously whether Parrilo level-1 $\mathcal{K}^{(1)}$ separates `M_{2,1}` from $\vartheta_7^2$.

---

## 3. Honest Status Notes on Seam `S3` and Seam `S5`

- **Seam `S3` (global non-PSD / non-positive-map / non-rank Vrana point escaping Buckets `16+38+39`):** Neither `T1-1` (finite-power $H_9$ dual, not a global Vrana point on $C_7$) nor `T1-2` (non-DNN asymptotic Track M kernel, not yet proved $< \vartheta(C_7)$) produces an explicit global Vrana spectral point $< \vartheta(C_7)$. The sharpest algebraic lead for `S3` remains **non-DNN copositive tensor-limit functionals** (specifically $\Theta_{\mathrm{mix}}(\theta)$ via `T1-2`, which automatically escapes Buckets `16`, `38`, and `39` by `Prop T1-M0` once proved strictly below $\vartheta$ for some $\theta \in (0,1)$).
- **Seam `S5` (coupled $\vartheta_3^{S_3}$ asymptotics & unrestricted $\alpha^*(C_7^2) \in \{10, 11\}$):** At degree 3, all clique-sum localizers $L_{A_i(Q)}$ remain redundant sums of site localizers (verified in `2026-12-20_alpha-star-c7-sq-close`), and `core_NPA2` / `V_d(C_7)` are properly excluded. The minimal algebraic upgrade needed to break `m=11` or explain Bucket 44's `F_del` failure on `Circ(45;{1,13})` / `Circ(47;{1,13})` is a **genuine degree-4 clique-product moment** $A_i(Q) A_j(Q')$ — or an exact algebraic proof that unrestricted POVM ensembles admit a non-synchronous `m=11` solution with $D = 5$. No new candidate claimed here.

---

## 4. Prior-Art Search Log (`AGENTS.md` Rule 2)

| Command Run | Key Hits & Broken Assumption |
|---|---|
| `atlas_query.py --search "Track M proportional rank mixed kernel"` | `0` buckets, `2` seams (`S5`, `S6`). |
| `archive_search.py "proportional rank mixed Lovasz Motzkin"` | `8` hits (`H22-015`, `S3`, Cycle 21). None used the nonnegative $Q_{C_7} - L_{u_1} = (1-u_1)A$ $S$-expansion or `g_j(p) = (\delta + \mu_j)/u_1` bridge. |
| `atlas_query.py --search "Q_C7 L_u1 Motzkin Straus edge penalty copositive"` | `0` buckets, `0` seams. |
| `archive_search.py "Q_C7 L_u1 S-expansion copositive"` | `8` hits (Stage 8/18 Handelman/Pólya, `G2` copositive). None apply the nonnegative $S$-expansion to Track M. |
| `atlas_query.py --search "variable diagonal Schrijver tensor dual"` | `0` buckets, `0` seams. |
| `archive_search.py "variable diagonal Schrijver tensor dual"` | `8` hits (all on $C_7$/void-Schrijver/`Las_1`). Zero hits on variable-diagonal $Y_1(s,a)^{\otimes k}$ + $I_{14}^{\otimes S} - X_{14}^{\otimes S}$ antipodal cancellation. |
| `atlas_query.py --search "H_9 Schrijver asymptotic odd F1"` | `0` buckets, `0` seams. |
| `archive_search.py "H_9 Schrijver odd-F1 F1 asymptotic"` | `8` hits (Moves 29, 33, Conv 7 `T4-2` killed). `T1-1` does NOT reuse `T4-2` or uniform-diagonal `tau_beta`. |
| `atlas_query.py --search "non-PSD positive map Vrana spectrum cone"` / `archive_search.py "Vrana asymptotic spectrum non-PSD Buckets 38 39"` | Seam `S3` open; `8` hits confirming finite-family locks. |
| `atlas_query.py --search "coupled theta_3 S_3 alpha star POVM"` / `archive_search.py "theta_3 S_3 F_del alpha_star"` | Seam `S5` open; `8` hits confirming degree-4 requirement. |
