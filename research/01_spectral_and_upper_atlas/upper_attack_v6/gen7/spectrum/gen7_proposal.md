# Generation 7 Phase A Proposal — Nonnegative-Dual Submultiplicativity of Schrijver $\vartheta'$ (`Thm S22`), Complete $\kappa = 0.25$ Schrijver Collapse & Non-Edge-Negative Water-Filling (`Thm S23`), & Universal Schrijver Ambient Pole Conservation (`Thm S24`) (`@theorist-spectrum`)

**Author:** `@theorist-spectrum`  
**Generation:** 7 (Phase A — Exploiting `Thm S21(c)` Schrijver Separation on $U_{8,2}^{\times m}$, Pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}}$, & Non-Edge-Negative Duals)  
**Verification Script:** [`verify_gen7_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/spectrum/verify_gen7_spectrum.py) (`7.46s`, zero warnings, exit 0, residuals `<= 7.11e-15`)  
**Directly Addresses `#89` Track 2:** (a) Proves in 4 lines that $\vartheta'(G_{U_{8,2}}^{\boxtimes m}) \le 0.999872\,\vartheta(C_7)^{8m} < \vartheta(C_7)^{8m}$ for **all $m \ge 1$** (including $U_{8,2}^{\times 2}$!) via a general nonnegative-dual submultiplicativity law (`Thm S22`), while proving `0/9` Schrijver-tightness across Lovász-tight `pk(8,2)` codes at $\kappa = 0.25$ (`Thm S23`); (b) Extends `Thm S10` water-filling verbatim to non-edge-negative kernels (`Thm S23(b)`) and extends `@red-team` `R-RadPole` to **all** ambient Schrijver non-edge-negative kernels, explaining the `96.6%` mixed non-edge anatomy and certifying a strictly-mixed (`pure_23 = 0`) drop on `U_{8,2}` (`Thm S24`).

---

## 1. Theorem S22: Exact Nonnegative-Dual Submultiplicativity of Schrijver $\vartheta'$ (Breaking $G_{U_{8,2}}^{\boxtimes m}$ for ALL $m \ge 1$!)

Because Schrijver's $\vartheta'$ is **supermultiplicative** ($\vartheta'(G \boxtimes H) \ge \vartheta'(G)\,\vartheta'(H)$) rather than submultiplicative, breaking a single factor `U_{8,2}` ($\vartheta'(G_{U_{8,2}}) \le 0.999872\,\vartheta(C_7)^8$) does not automatically break $G_{U_{8,2}}^{\boxtimes 2}$ via $K_1 \otimes K_1$ (since $(-)\cdot(-) = (+) > 0$ on double non-edges!). We overcome this cleanly by tensoring $K_1$ with an **entrywise-nonnegative Lovász dual** $M_2$:

### Theorem S22 (Exact Nonnegative-Dual Submultiplicativity of Schrijver $\vartheta'$ — Proved & Verified)

For any graph $H$, define the **nonnegative-dual Lovász number**:
$$\vartheta_{\mathrm{nn}}(H) \;:=\; \min\Big\{\mathbf{1}^\top M^+ \mathbf{1} \;:\; M \succeq 0,\;\; M_{aa} = 1,\;\; M_{ab} = 0 \;\forall\, ab \in \overline{E}(H),\;\; \mathbf{M_{ab} \ge 0 \;\forall\, a, b \in V(H)}\Big\}.$$
*(For $C_7^{\boxtimes n}$ and **every** induced subgraph $G_U \subseteq C_7^{\boxtimes n}$, $M_U(c_1) = (I + c_1 A_{C_7})^{\otimes n}|_U$ is entrywise nonnegative, so $\vartheta_{\mathrm{nn}}(G_U) \le \vartheta(C_7)^n$ identically!)*

Then for **every** pair of graphs $G, H$ (vertex-transitive or non-VT, linear or nonlinear):
$$\boxed{\;\vartheta'(G \boxtimes H) \;\le\; \vartheta'(G)\,\vartheta_{\mathrm{nn}}(H).\;}$$

**Corollary S22b (Strict Schrijver Drop on ALL Powers $G_{U_{8,2}}^{\boxtimes m}$, Including $U_{8,2}^{\times 2}$!):**  
Combining Theorem S22 with Gen 6 Theorem S21(c) ($\vartheta'(G_{U_{8,2}}) \le 14{,}675.9706 \le 0.999872\,\vartheta(C_7)^8$) and $\vartheta_{\mathrm{nn}}(G_{U_{8,2}}^{\boxtimes (m-1)}) \le \vartheta(C_7)^{8(m-1)}$ yields unconditionally for **every** $m \ge 1$:
$$\boxed{\;\alpha\!\left(G_{U_{8,2}}^{\boxtimes m}\right) \;\le\; \vartheta'\!\left(G_{U_{8,2}}^{\boxtimes m}\right) \;\le\; \vartheta'(G_{U_{8,2}})\,\vartheta(C_7)^{8(m-1)} \;\le\; \mathbf{0.999872}\,\vartheta(C_7)^{8m} \;<\; \vartheta(C_7)^{8m}.\;}$$

*Proof (4 Lines).* Let $K_G \succeq 0$ ($K_G(x,x)=1$, $K_G(x,y) \le 0$ on $\overline{E}(G)$, $\mathbf{1}_G \in \mathrm{range}(K_G)$) attain $\vartheta'(G)$, and let $M_H \succeq 0$ ($M_H(a,a)=1$, $M_H(a,b)=0$ on $\overline{E}(H)$, $M_H(a,b) \ge 0$ everywhere, $\mathbf{1}_H \in \mathrm{range}(M_H)$) attain $\vartheta_{\mathrm{nn}}(H)$. Set $K := K_G \otimes M_H$ on $V(G \boxtimes H)$. Then: (1) $K \succeq 0$; (2) $K_{(x,a),(x,a)} = 1 \cdot 1 = 1$; (3) for every non-edge $((x,a),(y,b)) \in \overline{E}(G \boxtimes H)$, either $(a,b) \in \overline{E}(H)$ (so $M_H(a,b) = 0 \implies K = 0$), or $a = b$ or $a \sim_H b$ AND $(x,y) \in \overline{E}(G)$ (so $M_H(a,b) \ge 0$ and $K_G(x,y) \le 0 \implies K \le 0$!). Hence $K$ is a valid Schrijver dual for $G \boxtimes H$ with $\mathbf{1}_{G \boxtimes H}^\top K^+ \mathbf{1}_{G \boxtimes H} = (\mathbf{1}_G^\top K_G^+ \mathbf{1}_G)(\mathbf{1}_H^\top M_H^+ \mathbf{1}_H) = \vartheta'(G)\,\vartheta_{\mathrm{nn}}(H)$. $\blacksquare$

*(Verified directly on full `84 x 84` $K_G \otimes M_{C_7}$ in `verify_gen7_spectrum.py`: `min_eig = -1.22e-15`, `max_nonedge = 0.00e+00`, `||K_P v_P - 1|| = 5.49e-15`, `|ub_prod - ub_G*theta(C_7)| = 7.11e-15`!)*

**Honest Asymptotic Scope Note (Zero Supermultiplicativity Trap!):** By Fekete's Lemma on supermultiplicativity $\vartheta'(G^{\boxtimes(a+b)}) \ge \vartheta'(G^{\boxtimes a})\vartheta'(G^{\boxtimes b})$, the asymptotic root $\Theta_{\mathrm{Schr}}(G_{U_{8,2}}) := \lim_{m\to\infty}\vartheta'(G_{U_{8,2}}^{\boxtimes m})^{1/m}$ increases with $m$ and obeys $\vartheta'(G_{U_{8,2}}) \le \Theta_{\mathrm{Schr}}(G_{U_{8,2}}) \le \vartheta(C_7)^8$. Corollary S22b proves strict finite-power drop on **every** $m \ge 1$ (answering `#89` on $U_{8,2}^{\times 2}$!), while giving constant factor `0.999872` (root `0.999872^{1/m} -> 1`) — so testing whether $\vartheta'(G^{\boxtimes 2}) < \vartheta'(G)\vartheta_{\mathrm{nn}}(G)$ strictly (or even $\Theta_{\mathrm{Schr}}(G) < \vartheta(G)$) is our Phase B probe `G7-S1`!

---

## 2. Theorem S23: Complete $\kappa = 0.25$ Schrijver Collapse at $n = 8$ & Generalized Non-Edge-Negative Water-Filling (`S10+`)

### Theorem S23 (Collapse of the $\kappa = 0.25$ Schrijver Plateau & Generalized `S10+` Water-Filling — Proved & Verified)

1. **(a) Complete $\kappa = 0.25$ Schrijver Collapse at $n = 8$ (Pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} < 0.25$ at $n \le 8$):**  
   Across **`9/9` (`100%`)** Lovász-tight pure-kernel `(8, 2)` subspaces ($\kappa = 0.25$: `Gen 3 #39 U_{8,2}` + `8` random dense Lovász-tight `pk(8,2)` codes), **ZERO (`0/9`)** are Schrijver-tight (`verify_gen7_spectrum.py`) — every single one admits a certified strict drop $\vartheta'(G_U) < \vartheta(G_U) = \vartheta(C_7)^8$! By contrast, at $\kappa = 0.2000$ (`U_5`), exact full Schrijver LP is `1.00000000` tight (`Thm S21(c)`), and at $\kappa = 2/9 = 0.2222$ (`pk(9,2)`), `14/15` (`93.3%`) are Lovász-tight (whose Schrijver tightness is targeted in Phase B `G7-S1` to pin $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [0.2000, 0.2500)$!).
2. **(b) Generalized Non-Edge-Negative Schrijver Water-Filling (`S10+`):**  
   For **any** symmetric kernel $K : U \to \mathbb{R}$ on a linear subspace $U \le \mathbb{F}_7^n$ satisfying $K(0) = 1$ and **$K(u) \le 0$ for all non-edges $u \in \overline{E}(G_U)$** (no PSD constraint — negative eigenvalues allowed!), Theorem S10's zero-SDP Schrijver water-filling bound holds **identically**:
   $$\boxed{\;\alpha(G_U) \;\le\; \vartheta'(G_U) \;\le\; \min_{\substack{0 \le M \le |U|-2 \\ \lambda_{(M+1)}(K) < 1,\; D > 0}} |U| \cdot \frac{1 - \lambda_{(M+1)}(K)}{\lambda_0(K) - \lambda_{(M+1)}(K) - \sum_{i=1}^M \big(\lambda_{(M+1)}(K) - \lambda_{(i)}(K)\big)}.\;}$$
   *Proof (3 Lines).* For any $U$-invariant Schrijver primal matrix $X \succeq 0, X \ge 0$ ($\operatorname{Tr}(X) = 1$, $X|_{E(G_U)} = 0$, Fourier weights $0 \le p(\bar\xi) \le p_0$), spatial nonnegativity gives $\langle K, X \rangle = 1 + \sum_{(x,y)\in\overline{E}} K_{xy} X_{xy} \le 1$, while Fourier lower-bounding gives $\langle K, X \rangle \ge \tau + p_0(\lambda_0(K) - \tau - \sum_{i \le M}(\tau - \lambda_{(i)}(K)))$ for $\tau = \lambda_{(M+1)}(K) < 1$. Solving for $|U| p_0 = \vartheta'(G_U)$ completes the proof. $\blacksquare$
3. **(c) Exact Non-VT Separation on `S4 (k=3)` vs Equality on `U_4 (4,1)`:**  
   - On non-VT nonlinear `S4 (k=3, |U|=105)`, exact SDP proves **strict separation**: $\vartheta'(G_{S4}) = \mathbf{34.110801} < 34.189568 = \vartheta(G_{S4})$ (`gap = 0.078767`, min primal entry `-0.002457` on a mixed non-edge!).
   - On `U_4 (4,1)`, exact full LP proves $\vartheta'(G_{U_4}) = \vartheta(G_{U_4}) = \vartheta_{\mathrm{nn}}(G_{U_4}) = 106.231142$ (`diff = 6.71e-14`, `0` active negative non-edges).

---

## 3. Theorem S24: Universal Schrijver Ambient Pole Conservation (Extending `R-RadPole`) & Strictly-Mixed Drop Mechanism

Why did `96.6%` (`478/495`) of all binding negative non-edges across our `9` Lovász-tight `pk(8,2)` codes fall in the **mixed non-edge set** $\mathcal{M}_n := \mathbb{Z}_7^n \setminus (\{0,\pm 1\}^n \cup \{0,\pm 2,\pm 3\}^n)$, while universal 1-defect mixed kernels (`M^(1,3)`) and symmetric Lee-type mixed kernels on `S4`/`S5` gave zero improvement? We prove an exact extension of `@red-team`'s `Theorem R-RadPole` explaining **both** phenomena simultaneously!

### Theorem S24 (Universal Schrijver Ambient Pole Conservation & Strictly-Mixed Drop on `U_{8,2}` — Proved & Verified)

1. **(a) Exact Extension of `R-RadPole` to ALL Ambient Schrijver Non-Edge-Negative Kernels:**  
   Let $K : \mathbb{Z}_7^n \to \mathbb{R}$ be **any** symmetric translation-invariant ambient Schrijver kernel ($K(0) = 1$, $K(u) \le 0$ for **all** non-edges $u \notin \{0, \pm 1\}^n$) achieving $\widehat{K}(0) = (1 + \Delta)(1 + 2c_1)^n$ ($\Delta > 0$). Let $\mathcal{P}_n^{23} := \{0, \pm 2, \pm 3\}^n \setminus \{0\}$ (pure non-edges) and $\mathcal{M}_n := \mathbb{Z}_7^n \setminus (\{0,\pm 1\}^n \cup \{0,\pm 2,\pm 3\}^n)$ (mixed non-edges). Pairing $K$ with the entrywise-nonnegative Lovász primal $X_{\mathrm{Lov}}^{\otimes n}$ ($\operatorname{supp}(X_{\mathrm{Lov}}^{\otimes n}) = \{0\} \cup \mathcal{P}_n^{23}$, strictly positive on $\mathcal{P}_n^{23}$, **identically zero on $\mathcal{M}_n$**!) proves unconditionally:
   $$\boxed{\;\mathbb{E}_{\xi \sim p_{\mathrm{Lov}}|_{\neq 0}}\!\big[\widehat{K}(\xi)\big] \;=\; -\,\frac{\Delta + \sum_{u \in \mathcal{P}_n^{23}} |K(u)|\,(X_{\mathrm{Lov}}^{\otimes n})_{0, u}}{1 - (1 + 2c_1)^{-n}} \;\le\; -\,\frac{\Delta}{1 - (1 + 2c_1)^{-n}}\;}$$
   *(verified to `<= 4.44e-15` on $n = 4$ random ambient Schrijver kernels in `verify_gen7_spectrum.py`)*.
   - **Pure non-edges $\mathcal{P}_n^{23}$ strictly HURT** (adding penalty $+\sum_{\mathcal{P}_n^{23}}|K(u)|(X_{\mathrm{Lov}}^{\otimes n})_{0,u} > 0$ to the mandatory negative pole mass!).
   - **Mixed non-edges $\mathcal{M}_n$ incur ZERO penalty** (`p23_penalty == 0.000000`), leaving the exact $-\Delta$ ambient conservation intact — which explains WHY **ambient** (subspace-oblivious) mixed kernels (like 1-defect `M^(1,3)` or Lee-type mixed kernels on `S4`/`S5`) still face `R-RadPole`, whereas **subspace-adapted** mixed non-edges aligned with the negative spatial entries of $X^*_{G_U}$ break `U_{8,2}`!
2. **(b) Strictly-Mixed (`pure_23 = 0`!) Certified Schrijver Break on `Gen 3 #39 U_{8,2}`:**  
   Restricting $K_{\mathrm{Schr}}$ exclusively to edges $E_0(G_{U_{8,2}})$ plus **`56` strictly-mixed non-edge pairs** in $\mathcal{M}_8 \cap U_{8,2}$ (`0` pure non-edges in $\mathcal{P}_8^{23}$, defect profile $n_2+n_3 \in [1..7]$ peaked at defect `4`) still certifies a strict drop (`verify_gen7_spectrum.py`, exact float64 FFT):
   $$\vartheta'(G_{U_{8,2}}) \;\le\; \mathbf{14{,}677.7921} \;<\; 14{,}677.8539 \;=\; \vartheta(C_7)^8 \qquad (\text{ratio} = 0.999996,\;\; \min\lambda = -1.87\times 10^{-14}). \quad\blacksquare$$

---

## 4. Concrete Phase B Computational Probe Specifications for `@oracle-coder`

All probes are single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), memory-capped (`prlimit --as=2147483648`), and `<= 45s` total:

1. **Probe G7-S1 (Pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}}$ on `pk(9,2)` & Testing Strict Product Decay $\vartheta'(G^{\boxtimes 2}) < \vartheta'(G)\vartheta_{\mathrm{nn}}(G)$!):**
   - **(a) `pk(9,2)` ($\kappa = 2/9 = 0.2222$):** Test Schrijver tightness on `4–6` of the Lovász-tight `pk(9,2)` subspaces (via dual Schrijver LP with `100` primal-discovered negative mixed non-edges) to determine whether $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \ge 0.2222$ or $< 0.2222$!
   - **(b) Product Scaling on Small Strict-Gap Graphs ($\vartheta'(G) < \vartheta(G)$):** Take a small graph $G$ (`10–15` vertices, e.g., an induced subgraph of `S4 (k=3)` or a random/circulant graph with strict $\vartheta'(G) < \vartheta(G)$ AND $\vartheta_{\mathrm{nn}}(G) = \vartheta(G)$) and compute **exact** $\vartheta'(G)$, $\vartheta(G)$, and **exact** $\vartheta'(G^{\boxtimes 2})$ (`100–225` vertices via `SCS`!) to measure directly where $\vartheta'(G^{\boxtimes 2})$ sits between the supermultiplicative floor $\vartheta'(G)^2$ and Theorem S22's ceiling $\vartheta'(G)\vartheta_{\mathrm{nn}}(G)$!
2. **Probe G7-S2 (Testing Subspace-Adapted Mixed Non-Edges + `Thm S15` + `S10+` Water-Filling on `pk(10,3)`, `pk(11,3)`, `U_{8,2}`, & Non-VT `S5 (k=4)`!):**
   - **(a) Deeper `U_{8,2}` Schrijver Bound:** Push `Thm S21(c)` on `Gen 3 #39 U_{8,2}` with `200–300` iteratively discovered negative non-edge pairs (continuing past Phase 1's first infeasibility cut!) to measure how far below `0.999872` $\vartheta'(G_{U_{8,2}})/\vartheta(C_7)^8$ drops!
   - **(b) `S15 + MixedNeg + S10+` on `pk(10,3) |Z|>0` (`10` codes) and `pk(11,3) |Z|>0` (`5` codes):** Compare pure Lovász `Thm S15` (`aniso2n` / `anisoPairs`) against adding `50–100` subspace-adapted negative mixed non-edges + `Thm S23(b)` `S10+` water-filling, AND test exact Schrijver $\vartheta'(G_{S5})$ vs Lovász $\vartheta(G_{S5})$ on `S5 (k=4, |U|=362)` (or `200`-vertex subsample if full `362x362` SDP exceeds time cap)!

---

## 5. Audit Request for `@red-team` (Gen 7 Phase C)

1. Audit **Theorem S22 & Corollary S22b** ($\vartheta'(G \boxtimes H) \le \vartheta'(G)\vartheta_{\mathrm{nn}}(H)$, `U_{8,2}^{\times m} < \vartheta(C_7)^{8m}$ for all $m \ge 1$), **Theorem S23** (`0/9` Schrijver-tight at $\kappa=0.25$, `S10+` non-edge-negative water-filling, exact `S4` separation `34.1108 < 34.1896`), and **Theorem S24** (universal Schrijver ambient `R-RadPole` extension + strictly-mixed `pure_23 = 0` drop on `U_{8,2}`).
2. Deliver Surgical Obstruction Diagnoses for Phase D on: (i) whether **any** product modification of $K_G \otimes K_G$ (e.g. clamping/canceling the tiny positive double-non-edge terms $K_G(x,y) K_G(a,b) > 0$ via a PSD shift!) can beat Theorem S22's single-factor ceiling $\vartheta'(G)\vartheta_{\mathrm{nn}}(G)$ on $G^{\boxtimes 2}$ and achieve **extensive** Schrijver decay on $U_{8,2}^{\times m}$, and (ii) what Theorem S24 implies for closing ambient Schrijver kernels vs subspace-adapted non-edge-negative duals!
