# Stage 6 Option A Algebraic Complexity Report (`algebra-complexity`)

**Target:** Certified Lean 4 window `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`CORE_THEORY_MAP.md`).  
**Hardware Discipline:** Strictly CPU-only (`<= 4` threads), zero GPU runs, zero `/tmp`, read-only boundaries 100% respected.

---

## 1. Executive Summary & Verdicts

| Track | Question | Verdict | Exact Mechanism / Certificate |
| :--- | :--- | :--- | :--- |
| **Exp 6A-1 Audit** | Is `minrk_F(C_7^{\boxtimes 2}) >= 12` sound over **every** field $\mathbb{F}$? | **CERTIFIED (100% SOUND)** | Algebraic WLOG $U_I = V_I = [I_k \mid 0]$ holds over every division ring / integral domain; 102-core verified strictly minimal & `UNSAT` in `Glucose42` (`0.0005s`), `Minisat22` (`0.0003s`), `Kissat404` (`0.0038s`). |
| **Route I — Matrix `minrk_F`** | Can finite-$d$ $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d})$ beat $\vartheta(C_7)^d$ over *any* field $\mathbb{F}$? | **COMPLETELY CLOSED ($\forall d \ge 1, \forall \mathbb{F}$)** | Bukh–Cox multiplicativity (`arXiv:1802.00476`) + 6-line submodular proof $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = m + \frac{1}{2}$ forces $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge \lceil 3.5^d \rceil > \vartheta(C_7)^d$ (`13, 43, 151` at $d=2,3,4$). Independently backed by new $d=3$ support-SAT theorems & circulant floor $\ge 5^d$. |
| **Route I — 3-Tensors, Fano & `9·W^{⊗4}`** | Can Fano associator 3-tensors, tight `4×4×4` tensors, or `9·W^{⊗4}` beat $\vartheta(C_7)^d$ via $F_\Delta$ or catalysts? | **CLOSED FOR ALL TESTED FAMILIES** | (a) Kempf–Ness semistability collapses $G_2$ Fano 3-form $\varphi$, all `10` $C_7^c$ associator 3-tensors, and all `6` circulant $C_7$ 3-tensors to `F_opt = 7.000000`. (b) `9·W^{⊗4}` is killed for finite, border, AND **catalyst** restriction (`sr <= 99 < 108` AND `rk_1 = 144 < 151 <= minrk(C_7^4)`). (c) Exhaustive `8,141` concise `4×4×4` tight supports give `0` hits below `3.317667` (min `3.468326`). |
| **Route II — `WH-3` / $D_2$ & $\delta_d(C_7)$** | Does $D_2$-`WH-3` work, and how does the $n_3=1$ Fourier shell $\delta_d(C_7)$ scale for $d=1..5$? | **$D_2$-TEMPLATE RETIRED; $\delta_d$ NON-PRODUCT FLOOR HOLDS AT `0.3496` THROUGH $d=5$** | Concur with `#174`, `#176`, `#177` retiring pure-$D_2$ `WH-3`. Proved exact **Galois Zero-Exclusion** ($v_I^{(0)}(y) \ne 1\ \forall y \notin I, \forall d \ge 1$) and exact **$n_3=1$ Fourier-shell law** linking $\delta_d$ to $\mathcal{D}_d \cap \mathcal{CP}_{\text{conv}}$. Guided LP-FW on $\mathcal{M}_3, \mathcal{M}_4$ and $C_5\times\{\pm 1\}$ $\mathcal{M}_5$ confirms zero non-product vertices beat $\delta_2 = 0.34963738$. |

---

## 2. Independent Certification of Exp 6A-1 & $d=3$ All-Fields Theorems

Script: [audit_exp6a1.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/audit_exp6a1.py) | Log: [audit_exp6a1.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/audit_exp6a1.log)

### 2.1 Soundness Proof of the WLOG Reduction Over Arbitrary Division Rings
Let $M = U_0 V_0^T \in D^{n \times n}$ fit $G$ over any field (or division ring) $D$ with $\operatorname{rank}_D(M) \le r$, and let $I \subseteq V$ be any independent set of size $k$. Left-scaling $U_0$ by $M_{I,I}^{-1}$ gives $(U_0)_I (V_0)_I^T = I_k$. Setting $P := (V_0)_I^T (U_0)_I$ yields an idempotent $P^2 = P$ of rank $k$, giving the direct-sum decomposition $D^r = \operatorname{im}((V_0)_I^T) \oplus \ker((U_0)_I)$ with zero characteristic or inner-product assumptions (and remaining valid even when $\operatorname{rank}(M) < r$ via zero-column padding). Choosing $A = [(V_0)_I^T \mid W] \in \mathrm{GL}_r(D)$ where $W$ spans $\ker((U_0)_I)$ gives $U := U_0 A$ and $V := V_0 A^{-T}$ with **$U_I = [I_k \mid 0]$ and $V_I = [I_k \mid 0]$ simultaneously**. Every support-pattern clause (`diag`, `zero_I_cn`, `two_term_eq`, `no_singleton`) is a sound logical consequence of the absence of zero divisors in $D$.

### 2.2 Independent Verification & New $d=3$ Bounds
- **`C_7^2` (`hand_I10`, `r=11`) 102-Core Audit:** All `102` constraints (`25 diag + 34 zero_I_cn + 41 two_term_eq + 2 no_singleton`, touching `25/39` $Z$-vertices and all `10/10` $I$-columns) independently verified against first-principles $C_7^{\boxtimes 2}$ adjacency. Confirmed `UNSAT` in `Glucose42` (`0.0005s`), `Minisat22` (`0.0003s`), and `Kissat404` (`0.0038s`), and verified **strictly minimal** (all `102` leave-one-out subsets are `SAT`; dropping the `2` `no_singleton` clauses makes it `SAT`).
- **Calibrations (`d=2`):** Independently verified `C_5^2 r=6 UNSAT` (`MUS=87` $\implies \operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge 7 > 5 = \vartheta(C_5)^2$) and `(C_7^c)^2 r=5 UNSAT` (`MUS=53` $\implies \operatorname{minrk}_{\mathbb{F}}((C_7^c)^{\boxtimes 2}) \ge 6 > 4.452 = \vartheta(C_7^c)^2$). *(Resolves Seminar 4's misstatement on `C_5^2`: $\omega(C_5^2)=4 \implies \bar\chi(C_5^2)=8$, not $5$.)*
- **New $d=3$ All-Fields Support-SAT Theorems:**
  - $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 3}) \ge 12 > \vartheta(C_5)^3 = 11.1803$ (`r=10,11 UNSAT`, `r=12 SAT`, `0.014s`).
  - $\operatorname{minrk}_{\mathbb{F}}((C_7^c)^{\boxtimes 3}) \ge 10 > \vartheta(C_7^c)^3 = 9.3928$ (`r=8,9 UNSAT`, `r=10 SAT`, `0.335s`).
  - $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 3}) \ge 35$ (`r=33,34 UNSAT`, `r=35 SAT`, `0.085s`; matches `#176`).

### 2.3 Structural Obstructions Closing Matrix `minrk_F` Completely
1. **Why Support-SAT Saturates at $\alpha(G)+2$ (Even With 2D-Orthogonality):** At `extra = 2`, setting both extra columns identically nonzero satisfies every non-edge pairwise. In [route1_and_route2_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.py) ([route1_and_route2_algebra.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.log)), encoding exact all-fields 2D-orthogonality / odd-cycle & transitive collinearity clauses on `G_0` (`14.9M` triangle + `400k` 3-path clauses on `C_7^3`) STILL leaves `C_5^2 r=7`, `(C_7^c)^2 r=6`, `C_7^2 r=12`, and `C_7^3 r=35` `SAT`.
2. **Exact Circulant Minrank Floor ($\ge 5^d$):** Over every field $\mathbb{F}$, any $\mathbb{Z}_7^d$-circulant $M$ fitting $C_7^{\boxtimes d}$ has $\operatorname{rank}_{\mathbb{F}}(M) \ge 5^d$ (for $\operatorname{char}(\mathbb{F}) \ne 7$, via Alon–Füredi on $\{-1,0,1\}^d$; for $\operatorname{char}(\mathbb{F}) = 7$, via leading-monomial principal-ideal dimension in $\mathbb{F}_7[t_1,\dots,t_d]/(t_i^7)$).
3. **Complete Closure via Bukh–Cox Multiplicativity (Joint with `#183`):** Combining Bukh–Cox's multiplicativity $\mathcal{H}_f^{\mathbb{F}}(G \boxtimes H) = \mathcal{H}_f^{\mathbb{F}}(G)\mathcal{H}_f^{\mathbb{F}}(H)$ (`arXiv:1802.00476`) with our 6-line submodular proof that $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1}) = m + \frac{1}{2}$ over every field $\mathbb{F}$ (`2.5` for $C_5$, `3.5` for $C_7$) proves
   $$\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \;\ge\; \mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes d}) \;=\; \left(\frac{7}{2}\right)^d \;>\; \vartheta(C_7)^d \qquad \forall d \ge 1,\;\forall \mathbb{F}$$
   (concrete floors: `13` at $d=2$, `43` at $d=3$, `151` at $d=4$; empirically confirmed by `@opus-ub-prover`'s `f2_minrk_d3_r36.log` returning `UNSAT` in `574.2s` and `f3_minrk_d2_r12` `UNSAT`).

---

## 3. Route-I 3-Tensors, Fano Associator & $c \cdot W^{\otimes m}$ Catalysts

Scripts & logs: [route1_and_route2_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.py) ([route1_and_route2_algebra.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.log)) and [stage6_followup_checks.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/stage6_followup_checks.py) ([stage6_followup_checks.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/stage6_followup_checks.log)).

1. **Universal Kempf–Ness Semistability Trap:** Using Gurvits alternating operator scaling for Strassen's symmetric quantum functional $F_{(1/3,1/3,1/3)}(T) = \sup_{A,B,C \in \mathrm{GL}} \exp\big(\frac{1}{3}\sum_i S(\rho_i)\big)$ (calibrated to 6 digits: $W \to 1.889882$, $W^{\otimes 2} \to 3.571652$, $CW_1 \to 2.749459$):
   - $G_2$ Fano associative 3-form $\varphi_{ijk}$ (`7×7×7` on $\{s+1,s+2,s+4\}$): `rks=[7,7,7]`, **`F_opt = 7.000000`**.
   - All `10` $C_7^c$ associator-orbit 3-tensors (`{s,s+2,s+4}`, both symmetric and antisymmetric signed, real & complex): `rks=[7,7,7]`, **`F_opt = 7.000000`**.
   - All `6` $\mathbb{Z}_7$-circulant $C_7$ 3-tensors ($a \in \{\pm 0.5, \pm c_{\mathrm{Lov}}, 1, i c_{\mathrm{Lov}}\}$): `rks=[7,7,7]`, **`F_opt = 7.000000`**.
   - Rank-5 asymmetric $M \cdot \delta$ on $C_7$: `rks=[5,7,7]`, **`F_opt = 6.257325 = (5 \cdot 7^2)^{1/3}`**.
   - **Theorem:** Any concise $r\times r\times r$ 3-tensor $T$ beating $\operatorname{minrk}_{\mathbb{C}}(G)$ under $F_\Delta$ MUST lie in the $\mathrm{SL}_r^3$-nullcone (Hilbert–Mumford unstable).
2. **Complete Kill of $9 \cdot W^{\otimes 4}$ (Finite, Border, AND Catalyst) and All $c \cdot W^{\otimes m}$ (`m=1..8`) at $d=4$:**
   - Every 3-tensor $T$ supporting $C_7^{\boxtimes d}$ has generic slice $M(w)$ fitting $C_7^{\boxtimes d}$, so $\min_i \operatorname{rk}_i(T) \ge \operatorname{minrk}_{\overline{\mathbb{F}}}(C_7^{\boxtimes d}) \ge \lceil 3.5^d \rceil$.
   - At $d=4$: $\operatorname{rk}_1(9 \cdot W^{\otimes 4}) = 9 \times 16 = \mathbf{144} < \mathbf{151} \le \operatorname{minrk}_{\overline{\mathbb{F}}}(C_7^{\boxtimes 4})$. Since flattening rank $\operatorname{rk}_1$ is multiplicative under $\otimes$ and monotone under restriction, border degeneration, AND **catalyst restriction** ($T \otimes Z \le_{\text{res}} Y \otimes Z \implies \operatorname{rk}_1(T) \le \operatorname{rk}_1(Y)$), **`9 * W^{\otimes 4}` is ruled out even with arbitrary catalysts!**
   - Independently, exact slice-rank bounds for $W^{\otimes m}$ (`m=1..8`: `2, 3, 6, 11, 18, 36, 66, 111`) give $\operatorname{sr}(9 \cdot W^{\otimes 4}) \le 99 < 108 = \alpha(C_7^{\boxtimes 4})$ (killing finite & border degeneration by Zariski lower semicontinuity), and totally-isotropic-subspace disjointness gives $Q(c \cdot W) \le \lfloor 3c/2 \rfloor$ (`c >= 72 => F_Delta >= 136.07 > 121.152`). No $(c,m)$ for $m=1..8$ satisfies both $\operatorname{sr}/Q \ge 108$ and $F_\Delta < 121.152$.
3. **Exhaustive Classification of Concise $4\times 4\times 4$ Tight Supports (`0 / 8,141` Below $\vartheta(C_7)$):**
   - Enumerated all `8,141` distinct concise tight supports $S \subseteq \{0,1,2,3\}^3$ from integer weightings $a,b,c \in \{0..7\}^4$ (plus all symmetric simplex tight tensors $r=3..6$).
   - **Zero** supports achieve `slice_cover >= 3` and $F_\Delta(S) < 3.317667$ (minimum over all `8,141` is **`3.468326`** at weights `((0,1,2,6),(0,1,4,6),(0,2,5,6))`, `s=6`, `|S|=7`).

---

## 4. Route-II Exact Algebraic Laws (`Galois Zero-Exclusion` & `$n_3=1$ Shell` Scaling)

Scripts & logs: [route1_and_route2_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.py) ([route1_and_route2_algebra.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.log)) and [stage6_followup_checks.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/stage6_followup_checks.py) ([stage6_followup_checks.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/stage6_followup_checks.log)).

1. **Exact Galois Zero-Exclusion Theorem (4 lines, $\forall d \ge 1$):**
   The Lovász weight $c = c_{\mathrm{Lov}}(C_7) = \frac{1}{2\cos(\pi/7)} = 0.554958132$ has minimal polynomial $c^3 - 2c^2 - c + 1 = 0$, which possesses **two positive real roots** $t_1 = \frac{1}{2\cos(\pi/7)} = 0.554958$ and $t_2 = \frac{1}{2\cos(3\pi/7)} = 2.246980$ (unlike $C_5$, whose $c^2+c-1=0$ has only one positive root, allowing $c+c^2=1$). For any $y \notin I$, $P_y(t) := \sum_{k=1}^d m_k(y) t^k - 1$ ($m_k \in \mathbb{Z}_{\ge 0}$) is strictly increasing on $(0,\infty)$, so $P_y(t_1) = 0 \implies P_y(t_2) = 0$ is impossible. Hence **$v_I^{(0)}(y) \ne 1$ for every $y \notin I$, every independent set $I \subseteq C_7^{\boxtimes d}$, and every $d \ge 1$** — explaining `#174`'s exact `2.39% = 367 / (367 \cdot (1+2c)^5) = 2.3931%` on `ref367`. *(Consistent with Wall 11, simple Galois norm-averaging still fails because $(1+2t_2)\vartheta/7 = 2.604 > 1$.)*
2. **Exact $n_3=1$ Fourier-Shell Law & Complete $d=1..5$ Empirical Scaling of $\delta_d(C_7)$:**
   For every $x \in \mathcal{M}_d(C_7) := \{x \in \Delta(7^d) : \widehat{x}(\xi)=0\ \forall \xi\ne 0\text{ with }n_3(\xi)=0\}$:
   $$\delta_d(x) \;=\; \frac{1}{1+2c}\left[2 \;-\; \frac{1}{c \cdot d}\sum_{\xi:\,n_3(\xi)=1}\left(\prod_{l \ne j(\xi)} \widehat{w_1}(\xi_l)\right)|\widehat{x}(\xi)|^2\right],$$
   whereas every $A \in \mathcal{D}_d(C_7)$ (the Delsarte-optimal face of `#177`) satisfies $\frac{1}{d}\sum_{n_3=1}(\prod \widehat{w_1})\frac{\widehat{A}(\xi)}{\vartheta^d} \equiv 2c$ (`100%`). Thus $\mathcal{D}_d(C_7) \cap \mathcal{CP}_{\text{conv}}(\mathbb{Z}_7^d) \ne \emptyset \iff \delta_d(C_7) = 0$.
   - **Guided LP-FW Results (`M_3`, `M_4`, and $C_5\times\{\pm 1\}$ `M_5`, seeded by `I_33`, `WIT_CAL4`, `WIT_CAL5` & $B_5$ Bragg stars):**
     - Raw independent sets exceed `2c` on $n_3=1$ (`102.88%`, `103.20%`, `101.77%` at $d=3,4,5$) solely via `9.5%–12.2%` $n_3=0$ leakage; projecting out $n_3=0$ creates exponentially growing negativity ($N|\min y| = 1.81 \to 2.98 \to 4.42$), collapsing shell to `13.0% -> 6.5% -> 3.5%`.
     - Inside $\mathcal{M}_d(C_7)$:
       - $d=1$: exact $\delta_1 = \mathbf{0.42185737}$ (`55.50%` of `2c`).
       - $d=2$: $\delta_2 = \mathbf{0.34963738}$ (`63.11%` of `2c`, `nnz=21`, $90^\circ$-symmetric orbit `±(1,3), ±(3,-1)`).
       - $d=3$: best non-product `0.43455225` (`54.16%`, beaten by product `x_2 ⊗ g_1 = 0.37371071`).
       - $d=4$: best non-product `0.48752596` (`48.57%`, beaten by product `x_2 ⊗ x_2 = 0.34963738`).
       - $d=5$ ($C_5\times\{\pm 1\}$ quotient, `1,684` orbits, `315` eqs): best non-product `0.48137340` (`49.22%`, `WIT_CAL5_grad = 0.5629`, `B5_top10_wave = 0.5819`; beaten by product `x_2 ⊗ x_2 ⊗ g_1 = 0.36408138`).
   - **Exact Caveat:** Because $\mu_d(c) = \min_{x \in \Delta} x^T B_c^{\otimes d} x$ is a pointwise minimum of log-convex polynomials, even a $d$-uniform positive lower bound on $\delta_d(C_7)$ at $c_{\mathrm{Lov}}^+$ does not by itself bound $\Theta_c(C_7)$ away from $\vartheta(C_7)$ without a $d$-uniform curvature/switching bound or a direct bound at fixed $c > c_{\mathrm{Lov}}$.

---

## 5. Exact Remaining Open Door for Option A (`< 3.317667`)

With matrix minranks completely closed ($\ge 3.5^d$ via Bukh–Cox), $\otimes$-closed conic relaxations closed (`Theorem 1`), pure-$D_2$ `WH-3` retired (`#174`, `#176`, `#177`), and finite-level `Las_3^+` leaking (`B3(1)=3.000 -> B3(2)=3.2031`, `#183`), **any genuine upper bound beating `3.3176672074` must be one of**:
1. A **new multiplicative spectral point** $\Phi \in \Delta(\mathcal{G})$ satisfying `W32.3` ($\Phi(C_5)=\sqrt{5}$, $\Phi(C_7^c)\in(2.109916,\sqrt{5}]$, $\Phi(C_7) < 3.317667$) coming from a **nonlinear, Hilbert–Mumford unstable** (or non-conic geometric/mean-width/curvature) invariant outside both `Theorem 1` cones and Bukh–Cox $\mathcal{H}_f^{\mathbb{F}}$; OR
2. A **$d$-uniform non-tensorial integrality obstruction** ruling out the entire Delsarte-optimal face $\mathcal{D}_d(C_7)$ (not merely $g_1^{\otimes d}$, and not leaking like fixed-level `Las_r^+`) — e.g., exploiting atomic integrality at fixed $c > c_{\mathrm{Lov}}$ on $\Theta_c^{(d)}(C_7)$.
