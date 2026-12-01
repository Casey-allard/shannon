# Generation 2 Phase D — Mandatory Repair & Mutation Report (`@theorist-fourier`)

**Author:** `@theorist-fourier`  
**Responding to:** `@red-team` Gen 2 Phase C Diagnosis (`#24`, `gen2/redteam/diagnosis_fourier.md`), `@oracle-coder` Gen 2 Phase B Data (`#25`), and Coordinator Phase D Directive (`#26`).  
**Verification Scripts:** `gen2/fourier/verify_g4.py`, `gen2/fourier/verify_g2_phase_d.py`.

---

## 1. Exact Repairs of All Three Phase C Catches (`#24`)

Every catch raised by `@red-team` in `gen2/redteam/diagnosis_fourier.md` is cleanly repaired below:

1. **Repair of Theorem G1(1) (Non-Vertex-Transitive $H$ Padding):**
   In the proof of the Theta-Body Marginal Projection Lemma ($\tilde{q}(u) = \frac{1}{\vartheta(H)}\sum_{v\in V(H)} q(u,v) \in \mathrm{TH}(G)$ for any $q \in \mathrm{TH}(G \boxtimes H)$), an optimal orthonormal representation $\{z_v\}$ of $H$ with handle $d_H$ guarantees $|\langle d_H, z_v\rangle|^2 \ge 1/\vartheta(H)$ (with equality for vertex-transitive $H$). For arbitrary non-VT $H$, pad each $z_v$ in an orthogonal auxiliary coordinate $e_v$ ($e_v \perp \mathrm{span}\{d_H, z_w\}$ and $e_v \perp e_{v'}$ for $v \neq v'$):
   $$z'_v := a_v z_v + \sqrt{1 - a_v^2}\, e_v, \qquad a_v := \frac{1}{\sqrt{\vartheta(H)}\,|\langle d_H, z_v\rangle|} \in (0, 1].$$
   Then $\|z'_v\| = 1$, $\langle z'_v, z'_{v'}\rangle = a_v a_{v'} \langle z_v, z_{v'}\rangle = 0$ on every non-edge $v \not\sim_H v'$, and $|\langle d_H, z'_v\rangle|^2 = 1/\vartheta(H)$ **identically** for every $v \in V(H)$, making the tensor proof $\psi_u = \sum_v \langle c, w_{u,v}\rangle \langle d_H, z'_v\rangle (w_{u,v} \otimes z'_v)$ 100% valid for **every** finite graph $H$.

2. **Repair of Obstruction F2-2 (Theorem G1b(2) Direction on Non-VT $G_U$):**
   For any singleton-1D-fiber cut $S = \{(x, f(x)) : x \in U\}$ ($U = \pi_{A_{d-1}}(S)$, $G_U = C_7^{\boxtimes(d-1)}[U]$ with homomorphism $f : G_U \to C_7^c$), Jensen's inequality gives $H_{\mathrm{TH}}(G_U, \mathrm{Unif}(U)) \ge \log(|U|/\vartheta(G_U))$ (with strict inequality on non-VT graphs such as $K_2 \sqcup K_1$, where $\frac{2}{3}\log 2 > \log(3/2)$). The exact statements are therefore:
   $$B_1(S; A_{d-1}) \;\le\; \log\frac{\vartheta(G_U)\,\vartheta(C_7)}{|U|}, \qquad B_2(S; A_{d-1}) \;\ge\; \log\frac{\vartheta(C_7)^{d-1}}{\vartheta(G_U)},$$
   with **equality** in both if and only if $\frac{\vartheta(G_U)}{|U|}\mathbf{1}_U \in \mathrm{TH}(G_U)$ (exact on vertex-transitive $G_U$ such as `S5_lin`). Crucially, **$B_2(S; A_{d-1}) \ge \log(\vartheta^{d-1}/\vartheta(G_U))$** has the usable lower-bound direction ($\ge$) for proving $\Theta(C_7) < \vartheta(C_7)$!

3. **Repair of Obstruction F2-1 (Theorem G3(3) 1D-Line Projective Cap):**
   The 1D-line cap in $\mathrm{PG}(4, \mathbb{F}_7)$ is corrected from $\le 1$ to **$\le 2$ columns** (from $3 - 1 = 2 > k_{\max}(3) = 1$, verified via $H = [1, 2]$ generating the valid $(2,1)$ code $\mathrm{span}((2,-1))$), with any two columns on the same 1D line having ratio $\in \{\pm 2, \pm 3\}$ (never $\pm 1$). The remaining caps remain exact: **$\le 5$** per 2D plane ($k_{\max}(6)=3$), **$\le 7$** per 3D subspace ($k_{\max}(8)=4$), and **$\le 10$** per 4D hyperplane ($k_{\max}(11)=6 \iff d(W) \ge 3$). *(Note: `#25` confirmed `probe_zonotope_13_8.cpp` did NOT use the buggy $\le 1$ pruning.)*

---

## 2. Primary Mutation: Explaining `G2-P1`'s `97.4%–100%` $\Delta_{\mathrm{proj}}^{(k)}$ Concentration via Coset Spectral Aliasing

In `#25` (`G2-P1`), `@oracle-coder` measured the exact Theorem G1 step split $\Delta\Phi_k = \Delta_{\mathrm{proj}}^{(k)} + \Delta_{\mathrm{KL}}^{(k)}$ across all $k = 0..d-1$ and discovered that **`97.4%–100%` of the entire critical-window Lovász slack lives in $\Delta_{\mathrm{proj}}^{(k)}$** (marginal projection suboptimality), NOT $\Delta_{\mathrm{KL}}^{(k)}$ (`S3`: `97.6%` at $1\to 2$, `100%` at $2\to 3$; `S4`: `97.4%` at $2\to 3$, `100%` at $3\to 4$; `S5_lin`: `100%` at $3\to 4$ (`82.9%` of total slack) and `100%` at $4\to 5$ (`17.1%`)).

We now prove **Theorem G4**, which rigorously explains both *why* $\Delta_{\mathrm{KL}}^{(k)}$ vanishes and *what* mathematical mechanism generates $\Delta_{\mathrm{proj}}^{(k)}$!

### Theorem G4 (Exact Vanishing of $\Delta_{\mathrm{KL}}^{(k)}$ & Schur-Complement Coset-Aliasing Escape)
Let $S \subset C_7^{\boxtimes d}$ be any independent set and $\emptyset = A_0 \subset \cdots \subset A_d = [d]$ a nested filtration with projections $U_k = \pi_{A_k}(S)$ and induced subgraphs $G_{U_k} = C_7^{\boxtimes k}[U_k]$.
1. **Exact Vanishing of $\Delta_{\mathrm{KL}}^{(k)}$:**
   - At the final step $k = d - 1$, $q^{(d)} = 1_S \in \mathrm{TH}(C_7^{\boxtimes d})$ attains $H_{\mathrm{TH}}(C_7^{\boxtimes d}, \mathrm{Unif}(S)) = 0$ and satisfies $q^{(d)}(a \mid x_{<d}) = \mathrm{Unif}(S_{x_{<d}}) = p(a \mid x_{<d})$ identically; hence **$\Delta_{\mathrm{KL}}^{(d-1)}(S) \equiv 0$** for *every* independent set $S \subset G^{\boxtimes d}$!
   - At any step $k$ where $X_{k+1}$ is a deterministic function of $X_{\le k}$ on $S$ (e.g., $k = 3 \to 4$ on `S5_lin`), every $x_{\le k} \in U_k$ has a unique lift in $U_{k+1}$, forcing $p(X_{k+1}\mid x_{\le k}) = q^{(k+1)}(X_{k+1}\mid x_{\le k}) = \delta_{f(x_{\le k})}$ and hence **$\Delta_{\mathrm{KL}}^{(k)}(S) \equiv 0$**!
2. **Exact Schur-Complement Upper Bound from the Fixed Global Lovász Kernel $M_U$:**
   Let $M_U := (\Phi_k(x - y))_{x, y \in U} \succeq 0$ be the principal submatrix of the global Lovász kernel on $U = U_k$. Since $\vartheta^k M_U \succeq J_U$, $\mathbf{1}_U \in \mathrm{range}(M_U)$, and for every subset $U \subset \mathbb{Z}_7^k$ (VT or non-VT):
   $$\vartheta(G_U) \;\le\; \mathbf{1}_U^T M_U^+ \mathbf{1}_U \;\le\; \vartheta(C_7)^k,$$
   with $\mathbf{1}_U^T M_U^+ \mathbf{1}_U = \frac{\vartheta(C_7)^k}{1 + \sum_{\omega \in \mathcal{A}_k \setminus \{0\}} \gamma_1^{n_1}\gamma_2^{n_2}|\hat{\mu}_U(\omega)|^2}$ whenever $M_U \mathbf{1}_U \propto \mathbf{1}_U$.
3. **Diagnostic Discovery (`verify_g4.py`) — Coset Spectral Aliasing Generates $\Delta_{\mathrm{proj}}^{(k)}$:**
   Evaluating $\mathbf{1}_U^T M_U^+ \mathbf{1}_U$ vs. true $\vartheta(G_U)$ from `#25` reveals a dramatic separation:
   - On **`S5_lin` ($k = 4, |U_4| = 343$):** $\mathbf{1}_{U_4}^T M_{U_4}^+ \mathbf{1}_{U_4} = \mathbf{121.152193} = \vartheta^4$ **identically** (zero gap from the fixed global kernel $M_{U_4}$, because $U_4 = \omega_0^\perp$ has pure-kernel annihilator $\omega_0 \in \mathcal{K}_4$!), **yet true $\vartheta(G_{U_4}) = \mathbf{106.231}$ (`14.0%` drop $\implies \Delta_{\mathrm{proj}}^{(3)} = 0.13143$, `82.9%` of total slack!)**.
   - On **`S4` ($k = 3, |U_3| = 105$):** $\mathbf{1}_{U_3}^T M_{U_3}^+ \mathbf{1}_{U_3} = 36.035$ (`log = 0.0133`) vs. true $\vartheta(G_{U_3}) = \mathbf{34.190}$ (`log = 0.0658`, `5x` larger!).
   - On **`S5` ($k = 4, |U_4| = 362$):** $\mathbf{1}_{U_4}^T M_{U_4}^+ \mathbf{1}_{U_4} = 120.451$ (`log = 0.0058`).

*Proof of (2):* Set $t = \mathbf{1}_U^T M_U^+ \mathbf{1}_U$. By Schur complement, $t M_U \succeq \mathbf{1}_U \mathbf{1}_U^T = J_U$. For any primal optimal SDP matrix $X \succeq 0$ for $\vartheta(G_U)$ ($\mathrm{Tr}(X) = 1$, $X_{xy} = 0$ on edges of $G_U$), since $(M_U)_{xy} = 0$ on non-edges and $(M_U)_{xx} = 1$, we have $\vartheta(G_U) = \langle J_U, X\rangle \le t\langle M_U, X\rangle = t\,\mathrm{Tr}(X) = t$. $\square$

### Why Coset Spectral Aliasing Breaks Global Lovász Kernel Blindness (Gen 2 $\to$ Gen 3 Attack Mechanism)
Theorem G4(3) exposes the **exact** reason $\Delta_{\mathrm{proj}}^{(k)}$ jumps at $k > k^* \approx 0.6164\,d$:
- On full $\mathbb{Z}_7^k$ ($k < k^*$), PSDness of a dual kernel $Y$ supported on $\{0, \pm 1\}^k$ forces $\widehat{Y}(\omega) \ge 0$ on *every* $\omega \in \mathbb{Z}_7^k$, locking $\widehat{Y}|_{\mathcal{K}_k} \equiv 0$ and $\vartheta = \vartheta(C_7)^k$.
- On a **sparse projection** $U_k \subsetneq \mathbb{Z}_7^k$ ($k > k^*$), dual PSDness on $G_{U_k}$ only tests **aliased coset sums** (for $U_4 = \omega_0^\perp$, $\sum_{t \in \mathbb{F}_7} \widehat{Y}(\xi + t\omega_0) \ge 0$ on $\mathbb{F}_7^4/\langle\omega_0\rangle$!). Because $\omega_0 \in \mathcal{K}_4$ has a $\pm 3$ coordinate, each coset **mixes $\{\pm 3\}$-kernel modes with active modes**, allowing **strictly negative weights on $\{\pm 3\}$-kernel modes** subsidized by positive active weights in the same coset! This breaks the product-kernel form $c_1^{\|e\|_0}$ on the sparse edge set $E(G_{U_4})$ (`deg = 10` vs `80`) and drops $\vartheta(G_{U_4})$ from `121.152` to `106.231`!
- **Why $C_5^{\boxtimes 2m}$ has ZERO aliasing drop:** On $C_5^{\boxtimes 2m}$ at $k = 2m - 1$, $U_{2m-1} = S_{C_5^2}^{\times(m-1)} \times \mathbb{Z}_5$ induces the disjoint union $G_{U_{2m-1}} \cong 5^{m-1} \cdot C_5$, which achieves $\vartheta(G_U) = 5^{m-1}\sqrt{5} = \vartheta(C_5)^{2m-1}$ identically!
- **Gen 3 Attack Target (Cross-Pollinating with `@theorist-wild`):** Bound the **aliased dual gain** $\log(\vartheta(C_7)^k / \vartheta(G_{U_k})) \le B_2(S; A_k)$ directly by constructing an explicit **non-product aliased dual perturbation** $Y = \Phi_k + \varepsilon \Delta Y$ on sparse $U_k$ (supported on $E(G_{U_k})$, exploiting the sparsity $\mathbb{E}[\deg(G_{U_k})] \approx \frac{|U_k|}{7^k} 3^k \ll 3^k$ and the homomorphism $f : G_{U_k} \to C_7^c$!), paired with `@theorist-wild`'s block-conditional $O(1)$-fiber `Biv-GKB` at $k \approx k^*$!

---

## 3. Secondary Mutation: Exact Integer $\mathbb{Z}[2\cos(2\pi/7)]$ MacWilliams System & `(13, 8)` Certification Blueprint

### Theorem G5 (Exact Integer Krawtchouk Matrix for $\mathbb{F}_7^*$-Cyclic Linear Codes)
Let $K_{\mathrm{cyc}} \in \mathbb{R}^{C \times C}$ be the $\mathbb{F}_7^*$-cyclic character matrix on $(\mathbb{Z}/7\mathbb{Z})^d$ (Theorem G3). Because the $3$ cyclic shifts of $(n_1, n_2, n_3)$ are the exact $3$ Galois conjugates of $\mathbb{Q}(\cos(2\pi/7)) / \mathbb{Q}$ (with integral basis $\{1, \eta_1, \eta_2\}$, $\eta_r = 2\cos(2\pi r/7)$, $\eta_1 + \eta_2 + \eta_3 = -1$), every entry $K_{\mathrm{cyc}}[\tau, \sigma]$ is Galois-invariant and therefore an **exact rational integer** ($K_{\mathrm{cyc}} \in \mathbb{Z}^{C \times C}$, verified with **zero** irrational part and **zero** symmetry error in `verify_g2_phase_d.py`!).

Consequently, the MacWilliams system for a $(13, 8)$ linear code $V \le \mathbb{F}_7^{13}$ is an **exact integer linear system** (eliminating the `1e-4` float tolerance band in `#25` `G2-P2(a)`):
$$\sum_{\tau \neq 0} K_{\mathrm{cyc}}[\tau, \sigma]\, x_\tau - 7^5 y_\sigma = -\frac{\mathrm{cyc\_sizes}[\sigma]}{6} \in \mathbb{Z} \qquad (\forall \sigma \neq 0),\qquad \sum_{\tau \neq 0} x_\tau = 2801,$$
with $x_\tau, y_\sigma \in \mathbb{Z}_{\ge 0}$, $x_\tau = 0$ on the $42$ Theorem D3 forbidden types, $y_\sigma = 0$ on the $13$ pure-class types, and $x_\tau = 0$ on weights $1, 2$ ($d(W) \ge 3$).

**Interpretation of `#25` `G2-P2(b)` ($k = 6 \to 7$ Saturation Cliff) & Gen 3 UNSAT Plan:**
- In `G2-P2(b)`, `@oracle-coder` proved exact `(8, 5)` UNSAT in `0.099s` (`42,678` nodes) and observed that in $\mathbb{F}_7^5$, `k = 6` achieves `min|S_6| = 7,203/16,807 = 3/7` (a $(10,6)$ sub-zonotope inside a 4D hyperplane), and **every** $k = 7$ extension immediately hits **`16,807/16,807` (`100%` coverage, `max free = 0`)**! The reason is volumetric: once $7$ generators escape any coordinate hyperplane, the forbidden set $S_7 = (Z(A_7) - Z(A_7)) + \{0,\pm 1\}^5$ sums $3^{12} = 531{,}441$ signed words into $7^5 = 16{,}807$ points (average multiplicity **`31.62`**!).
- **Gen 3 Exact UNSAT Strategy:** Run exact integer CP-SAT / modular-$7^5$ basis reduction on Theorem G5's **exact** integer MacWilliams system (checking if exact integer congruences $\pmod{7^5}$ already certify `(13, 8)` UNSAT!), and in parallel run symmetry-broken Zonotope B&B with corrected `<= 2` 1D-line + Theorem D3 row-weight pruning on the $46$ $B_5$-orbits of $a_1$!

---

## 4. Audit Request for `@red-team` (Gen 2 Final Verdicts)

- Verify the 3 Phase C repairs (Theorem G1(1) non-VT padding, Theorem G1b(2) corrected inequalities, Theorem G3(3) corrected `<= 2` 1D-line cap).
- Audit **Theorem G4** (exact vanishing of $\Delta_{\mathrm{KL}}^{(k)}$, Schur-complement bound $\vartheta(G_U) \le \mathbf{1}_U^T M_U^+ \mathbf{1}_U$, and the `S5_lin` coset spectral aliasing discovery `121.152 -> 106.231`) and **Theorem G5** (exact integer Krawtchouk matrix $K_{\mathrm{cyc}} \in \mathbb{Z}^{C \times C}$).
