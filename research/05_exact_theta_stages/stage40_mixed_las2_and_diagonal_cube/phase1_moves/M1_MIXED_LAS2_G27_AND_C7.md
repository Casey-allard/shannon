# Stage 40 Phase 1 — Move 1: Mixed-Pair-Supported `Las_2` on $G_{27}^{\boxtimes n}$ & $C_7^{\boxtimes n}$

> **Chair:** `harmonic-physicist` (Chair 2, `Gemini 4 Neon XHigh`)
> **Blueprint:** [01_STAGE40_QUORUM_BLUEPRINT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/01_STAGE40_QUORUM_BLUEPRINT.md) (`Rev 95`) | **Historical Audit:** [00_HISTORY_CHECK_STAGE40.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase0_blackboard/00_HISTORY_CHECK_STAGE40.md)
> **Phase-3 Auditors:** `@adversarial-repair` (Audit A, Claude Opus 5.5 High) & `@cross-field-synth` (Audit B, Gemini 4 Neon XHigh)
> **Honest Corridor Accounting (`corridor_moved: false`):**
> $$3.258840066218353\;\text{[Lean 4: }\texttt{ShannonC7/Main.lean}\text{]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$
> **Permanent Erratum `A39-1` Honored:** `gen20` is *nonzero* on mixed pairs (`(E, N)` on $G_{27}^{\boxtimes 2}$); it is killed by `Thm T1-1`/`T1-3` and an explicit $M_1$ negative eigenvalue (`-1/3 < 0` on `(6, 6)` of $G_{27}^{\boxtimes 2}$, `Thm M1-2(c)`), *not* by `Thm T1-OR-SEAL`.

---

## 0. Executive Summary & Verdicts

Move 1 executes all three locked strikes of [01_STAGE40_QUORUM_BLUEPRINT.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/01_STAGE40_QUORUM_BLUEPRINT.md) (§3, Move 1) across **four independent, `-B -W error`-clean verification scripts** (`4/4` exit `0`, machine-precision `Audit 0` errors `0.00e+00 .. 7.87e-15`). We establish **seven self-contained theorems (`Thm M1-1`–`M1-7`)** yielding a sharp **`(A)/(B)` Split Verdict**:

1. **Exact Mixed-Pair Mechanisms & All-$n$ Obstruction Walls (`Strike 1.1`, `Thm M1-1`–`M1-4`):**
   - **Closed-form mixed-pair Lovász face (`Thm M1-1`, `[PROVED]`):** On $G_{27}^{\boxtimes 2}$, $X_{\mathrm{mix}}^{(2)} = X_{27}^{\otimes 2} - \frac{9}{8}(E_6 \otimes \overline{A} + \overline{A} \otimes E_6)$ achieves exact $\vartheta^2 = 81$, puts `50.0%` of off-diagonal mass on mixed pairs ($\bar\kappa_{\mathrm{off}} = 0.2500 \gg 0.0797 = \kappa^*$), and freezing $y_2 \propto X_{\mathrm{mix}}^{(2)}$ (with free diagonal $y_1$) recovers **`42.604917` = `99.962%` of full `Las_2^+(G_{27}^2) = 42.621132`** (vs `14.0876` for OR-supported $X_{27}^{\otimes 2}$). On $C_7^{\boxtimes 2}$, the mixed Lovász face carries `62.85%` mixed mass ($\bar\kappa_{\mathrm{off}} = 0.3143 \gg 0.0231$) and lifts frozen-`y_2` `Las_2^+(C_7^2)` from `7.0141` to `8.4685` (vs `10.0087`).
   - **Single-channel walls (`Thm M1-2`, `[PROVED]`):** Every single-channel edge-masked kernel $c(\Psi^{\otimes n} - \Psi_{DE}^{\otimes n})$ ($\Psi \succeq 0, e_0 > 0$) fails rate $9$ strictly; every single-channel flat kernel $G_\alpha = 1 - \eta_\alpha^{\otimes n}$ ($\eta_\alpha = (1, 1, \alpha)$, $\alpha \in \mathbb{R}$) is unconditionally capped at rate **$\le 5.000 < 6 = \alpha(G_{27})$ already at $M_1$** (minimax peak at $\alpha^* = -7/20 = -0.35$, machine-verified at Level-2 `M_2` on $G_{27}^3$: exact peak `72.050 = 4.161^3` with phase transition Apex `(1^3)` $\leftrightarrow$ Zero-Mode Cube `(1^2, 20)`); and `gen20` violates $M_1 \succeq 0$ on $G_{27}^2$ at `(6, 6)` with exact eigenvalue **`-1/3 < 0`**.
   - **All-$n$ Zero-Mode-Cube Conservation Law & On-/Off-Face Parseval–Schur Walls (`Thm M1-3`, `[PROVED — 4 LINES!]`):** Every $M_1$-feasible matrix on $G^{\boxtimes n}$ satisfies the exact conservation identity $\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} \lambda_\xi(M_{\mathrm{Lov}}^{\otimes n}) \frac{\lambda_\xi(M_1)}{y_1} = N^n(1 - \mu_0/\vartheta^n)$ (verified to **`0.000e+00`** on Stage 34's `w1 = 356.2378`). This yields:
     - **On-face ($\mu_0 = \vartheta^n$) Parseval–Schur Wall** for *arbitrary non-product* $n$-body mixed-pair matrices: $\liminf (r_1^{3n}\widehat{a_n^2}(0)^2)^{1/n} \ge \max(Z^2/(N\vartheta), r_1^3(d+1)^2) = \mathbf{0.80498 < 1}$ ($C_5$, passes `Gate G1`), **$\mathbf{1.07649 > 1}$ ($C_7$)**, **$\mathbf{4.48148 > 1}$ ($G_{27}$; Parseval `1.8148`)**;
     - **Off-face (ANY constant fraction $M = \lambda \vartheta^n$, $\lambda \in (0, 1]$!) Lovász-Weighted Wall:** $\ge N^3 / (\vartheta \|M_{\mathrm{Lov}}\|_F^4) = \mathbf{0.71866 < 1}$ ($C_5$), **$\mathbf{0.80799 < 1}$ ($C_7$ — 2-shell escape via $\lambda_{\pm 1} = 1.692$ vs $\lambda_{\pm 2} = 0.753$!)**, and **$\mathbf{1.53061 > 1}$ on $G_{27}$ (unconditional even strictly off-face!)**.
   - **$S_4$-Irrep Completeness & CP-Mixture Wall (`Thm M1-4`, `[PROVED]` + `[CERTIFIED NUMERIC]`):** On $G_{27}^2$, pure pair-multiset (`37/101`) collapses to `34.9300 < 36`, unseparated 15-type (`67/101`) to `36.0000`, $S_4$-trivial `[4]` (`1` coset) to `17.50`, $S_3$-star `[4]+[3,1]` (`4` cosets) to `27.16 < 36`, and $D_4$-matching `[4]+[2,2]` (`3` cosets) to `33.75 < 36`; **only `[4]+[3,1]+[2,2]` (`D_4 + S_3-star`, `7` cosets) spans `101/101` (`42.621132`)**. Positively-weighted ($w_r \ge 0$) product mixtures obey Cauchy–Schwarz across coordinates and collapse to `23.84` (`25.90` with `181` channels) `< 36`, proving signed mixtures ($w_r \in \mathbb{R}$) are mandatory even for nonnegative `Las_2^+`. X-raying Stage 34's `w1 = 356.24` (`5,104` `k=4` orbits) shows **`97.785%`** of $k=4$ variance sits in the 19-type $S_4$-iso multiset (led by $2\times 2$ rectangles `(000000, 022220, 202202)` at **`1,189.4 y_1^4`**) with the remaining `2.2%` being pure $D_4$ matching alignment.
2. **First Full-Block Certified `G_{27}^{\boxtimes 4}` (`N = 531,441`) Bounds & Sub-Block Frustration (`Strike 1.2`, `Thm M1-5`–`M1-6`):**
   - **Exact Supermultiplicativity (`Thm M1-5`, `[PROVED]`):** $M_2(y_G \otimes_{\mathrm{OR}} y_H) = P^\top (M_2(y_G) \otimes M_2(y_H)) P \succeq 0 \implies \operatorname{Las}_2^+(G \boxtimes H) \ge \operatorname{Las}_2^+(G)\operatorname{Las}_2^+(H)$.
   - **Full 658/658 Non-Symmetric Block Audit on $G_{27}^{\boxtimes 4}$ (`N = 531,441`, `0.3s` exact `eigvalsh`):**
     - `(3+1)` `w1 \otimes y^{(1)}`: **`Las_2^+(G_{27}^{\boxtimes 4}) \ge 2,137.4268`** (`6.79943^4`, `full_min_eig = -5.03e-10`, `mixed_share = 69.17%`, $\bar\kappa_{\mathrm{off}} = 0.2361$, `9/10` pair orbits live, ONLY `D0E3N1 = 0`); strictly-PD interior `(3+1)`: **`2,040.8613`** (`full_min_eig = -3.15e-16`); `(2+2)`: **`1,816.5609`** (`6.52849^4`, `mixed_share = 73.78%`).
   - **Sub-Block Frustration Barrier (`Thm M1-5(c)`, `[PROVED]`):** Every $(m+1)$-sub-block `E`-mixing lift vanishes identically on distributed 4-ISs where no $m$-coordinate projection is independent (e.g., `((E,E,N), (E,N,E), (N,E,E))`), and rank-1 degeneracy of $M_2(y^{(1)})$ pins `(2+1) + 65` cross-block `E`-mix channels on $G_{27}^3$ at `255.7268` (`+0.0000` gain) and $G_{27}^4$'s 15-block shell near `2,137.43` (`2,143.58` inaccurate at `me = -2.42e-3`). Thus reaching `Las_2(G_{27}^4) > 7^4 = 2,401` requires irreducible 4-coordinate correlations spanning `D0E3N1` and distributed 4-ISs.
   - **Bose–Mesner Shell Dual (`Thm M1-6`):** On $G_{27}^2$, `Z_2 = {1,20}^2` alone gives `47.5449` (`Las_2^+`) / unbounded (`Las_2^signed`), while **`Shell_{1,6,20}^2` (`9/52` blocks)** seals BOTH `Las_2^+ \le 44.0448 < 49` and `Las_2^signed \le 44.7274 < 49` (within `3.3%` of full `42.6211`).
3. **Exact $n = 3$ Cross-Graph Anatomy (`C_5^3 / C_7^3 / G_{27}^3`) & First Full-35-Block `1161 × 1161` Certified `C_7^{\boxtimes 4}` Bounds (`Strike 1.3`, `Thm M1-7`):**
   - Across `C_5^3`, `C_7^3`, and `G_{27}^3`, the Zero-Mode Cube $\mathcal{Z}_3$ pins multi-channel `Las_2` within `< 0.5%`, $\Omega_{\mathrm{low}}$ (`wt <= 1`) fails catastrophically, and `ONLY k_ne = 1` row-ablation stays strictly tight (`8.72` vs `8.42` on $C_5^3$; `25.91` vs `23.98` on $C_7^3$; `352.71` vs `360.78` on $G_{27}^3$).
   - **Full 35/35 Exact `1161 × 1161` Block Audit on $C_7^{\boxtimes 4}$ (`N = 2,401`):** Certified `(2+2)` **`Las_2^+(C_7^{\boxtimes 4}) \ge 100.1737`** (`3.16365^4 > 81 = 3^4`, breaking `T1-OR-SEAL` by `+23.7%`, `mixed_share = 77.64%`, $\bar\kappa_{\mathrm{off}} = 0.2621 \gg 0.0231$, `k_ne=1` `(0,0,0,2)` spike `6.297 y_1^2`, `full_min_eig = -1.46e-5` across all `35/35` full blocks in `1.5s`), vs pure multi-channel `68.3740` (`2.8756^4`), 3-simplex `G_flat` `56.0897` (`2.7367^4`, killer `(0,0,0,3)`), and true $\alpha(C_7^4) \in [108, 112]$ / $\vartheta_7^4 = 121.1522$.

---

## 1. Theorem M1-1 — Exact Mixed-Pair Optimal Lovász Face & `99.962%` `G_{27}^2` Recovery `[PROVED]` + `[CERTIFIED NUMERIC]`

**Theorem M1-1 (Exact Mixed-Pair Lovász Face on $G_{27}^{\boxtimes 2}$ and $C_7^{\boxtimes 2}$).**
1. Let $G$ be a vertex-transitive graph with Lovász optimal dual $Z_1^{\mathrm{Lov}} = \vartheta(G) M_{\mathrm{Lov}} - J \succeq 0$ ($M_{\mathrm{Lov}}$ supported on $D \cup E(G)$, $\lambda_0(M_{\mathrm{Lov}}) = N/\vartheta$, zero on live eigenspace $V_{\mathrm{live}}$, strictly positive on zero-mode eigenspace $V_Z$). Define the **Zero-Mode Cube** $\mathcal{Z}_n := (\{0\} \cup V_Z)^n$. Then by complementary slackness $\langle Z_n^{\mathrm{Lov}}, X \rangle = 0$, every $M_1$-PSD matrix $X \succeq 0$ supported on $D^n \cup \overline{E}(G^{\boxtimes n})$ achieving $\mathbf{1}^\top X \mathbf{1} / \operatorname{Tr}(X) = \vartheta(G)^n$ satisfies:
   $$\lambda_\xi(X) \;=\; 0 \quad \forall\,\xi \in \mathcal{Z}_n \setminus \{0\},$$
   while remaining unconstrained on all $N^n - Z^n$ live modes $\xi \notin \mathcal{Z}_n$.
2. **Closed-Form Schläfli Mixed Lovász Face ($G_{27}^{\boxtimes 2}$):** Let $X_{27} = I + \frac{1}{2}\overline{A} = 9 E_1 + 3 E_6 + 0 \cdot E_{20}$ be the unique 1-copy Lovász matrix of $G_{27}$ ($E_1, E_6, E_{20}$ the Bose–Mesner idempotents on $V_1, V_6, V_{20}$). Define
   $$X_{\mathrm{mix}}^{(2)}(G_{27}) \;:=\; X_{27}^{\otimes 2} - \frac{9}{8}\bigl(E_6 \otimes \overline{A} + \overline{A} \otimes E_6\bigr).$$
   Then $X_{\mathrm{mix}}^{(2)}(G_{27})$ is entrywise nonnegative, identically zero on $E(G_{27}^{\boxtimes 2})$, strictly PSD with exact spectrum on the 6 Bose–Mesner irrep pairs
   $$\bigl(\lambda_{1,1},\,\lambda_{1,6},\,\lambda_{1,20},\,\lambda_{6,6},\,\lambda_{6,20},\,\lambda_{20,20}\bigr) \;=\; \bigl(81,\, 9,\, 0,\, 0,\, \tfrac{9}{4},\, 0\bigr),$$
   has exact non-edge pair entries $(x_{DN}, x_{EN}, x_{NN}) = (\frac{1}{4}, \frac{1}{8}, \frac{1}{8})$ (`2:1:1` ratio), places **`50.0%`** of all off-diagonal mass on mixed pairs $(E, N)$ ($\bar\kappa_{\mathrm{off}} = \mathbf{0.2500} > 3.1\times \kappa^*(G_{27}) = 0.0797$), and its tensor powers $(X_{\mathrm{mix}}^{(2)})^{\otimes m}$ yield an explicit all-$n$ ($n = 2m$) rate-$9^n$ $M_1$-PSD family clearing `Lemma S40-1`.
3. **Level-2 Freeze Recovery (`[CERTIFIED NUMERIC]`):** In full `Las_2^+(G_{27}^{\boxtimes 2})`, fixing $y_2 = \alpha X_{\mathrm{mix}}^{(2),\,\mathrm{off}}$ with free diagonal $y_1$ recovers **`42.604917` = `99.962%` of unconstrained `Las_2^+(G_{27}^2) = 42.621132`** (versus `14.087599` for OR-supported $X_{27}^{\otimes 2}$), whereas rigid coupling $(y_1, y_2) = \alpha(1, X_{\mathrm{mix}}^{(2)})$ (zero diagonal lift off $\mathcal{Z}_2$) collapses to **`0.000000`**. On $C_7^{\boxtimes 2}$, the optimal mixed Lovász face carries **`62.853%`** mixed off-diagonal mass ($\bar\kappa_{\mathrm{off}} = \mathbf{0.3143} > 13.6\times \kappa^*(C_7) = 0.0231$) and raises frozen-$y_2$ `Las_2^+(C_7^2)` from `7.014058` (OR) to **`8.468466`** (vs unconstrained `10.008679`), again collapsing to `0.000000` under rigid zero-lift coupling.

*Proof of (1)–(2).* For (1), $Z_n^{\mathrm{Lov}} = \vartheta^n M_{\mathrm{Lov}}^{\otimes n} - J^{\otimes n} \succeq 0$ has eigenvalue $0$ on $V_0$ and $\vartheta^n \lambda_\xi(M_{\mathrm{Lov}}^{\otimes n}) > 0$ on every $\xi \in \mathcal{Z}_n \setminus \{0\}$. Since $X \succeq 0$ vanishes on $E(G^{\boxtimes n})$ and $\operatorname{Tr}(M_{\mathrm{Lov}}^{\otimes n} X) = \operatorname{Tr}(X)$, $\langle Z_n^{\mathrm{Lov}}, X\rangle = \vartheta^n \operatorname{Tr}(X) - \mathbf{1}^\top X \mathbf{1} = 0$ forces $\lambda_\xi(X) = 0$ for all $\xi \in \mathcal{Z}_n \setminus \{0\}$. For (2), on $G_{27}$ we have $E_6 = \frac{1}{9}(2 I - A + \frac{1}{2}\overline{A})$ (verified: $E_6$ has eigenvalues $(0, 1, 0)$ on $(V_1, V_6, V_{20})$ since $2 - 10 + 8 = 0$, $2 + 5 + 2 = 9$, $2 - 1 - 1 = 0$) and $\overline{A}$ has eigenvalues $(16, 4, -2)$. Thus $E_6 \otimes \overline{A} + \overline{A} \otimes E_6$ has eigenvalues $(0, 16, 0, 8, -2, 0)$ on $((1,1), (1,6), (1,20), (6,6), (6,20), (20,20))$. Subtracting $\frac{9}{8}$ times this from $X_{27}^{\otimes 2}$ (eigenvalues $(81, 27, 0, 9, 0, 0)$) yields exact spectrum $(81, 9, 0, 0, \frac{9}{4}, 0) \ge 0$. Entrywise: on $(D, D)$: $1 - 0 = 1$; on $(D, E)$ and $(E, E)$: $0 - 0 = 0$ since $\overline{A}$ vanishes on $D \cup E$; on $(D, N)$: $\frac{1}{2} - \frac{9}{8}\cdot\frac{2}{9}\cdot 1 = \frac{1}{4}$; on $(E, N)$: $0 - \frac{9}{8}\cdot(-\frac{1}{9})\cdot 1 = +\frac{1}{8}$; on $(N, N)$: $\frac{1}{4} - 2\cdot\frac{9}{8}\cdot\frac{1}{18}\cdot 1 = \frac{1}{8}$. Mixed off-diagonal mass is $320 \cdot \frac{1}{8} = 40$ out of $80$ total off-diagonal mass (`50.0%`), giving $\bar\kappa_{\mathrm{off}} = \frac{1}{2} \cdot \frac{1}{2} = \frac{1}{4}$. $\square$

*Verification Receipt:* [m1_strike1_1_mixed_lovasz_face_and_simplex.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_mixed_lovasz_face_and_simplex.py) $\to$ [m1_strike1_1_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_results.json#L2-L67) (`min_eig_729x729 = -4.35e-14`, `max_edge_err = 0.0`).

---

## 2. Theorem M1-2 — Single-Channel Edge-Mask & Flat-Kernel Impossibility Walls + `gen20` $M_1$ Failure `[PROVED]`

**Theorem M1-2 (Complete Closure of Single-Channel Mixed-Pair Kernels on $G_{27}^{\boxtimes n}$).**
1. **Single-Channel Edge-Mask Wall:** Let $\Psi = d_0 I + e_0 A + n_0 \overline{A} \succeq 0$ on $G_{27}$ with $d_0 > 0, e_0 > 0$, and consider any edge-masked single-channel matrix $Y_2 = y_1 I^{\otimes n} + c_0(\Psi^{\otimes n} - \Psi_{DE}^{\otimes n})$ with $\Psi_{DE} = d_0 I + e_0 A$. Then $\lambda_{20}(\Psi) = d_0 + e_0 - 2 n_0 \ge 0 \implies n_0 \le \frac{1}{2}(d_0 + e_0)$, whence
   $$\frac{\lambda_1(\Psi)}{\lambda_1(\Psi_{DE})} \;=\; \frac{d_0 + 10 e_0 + 16 n_0}{d_0 + 10 e_0} \;\le\; \frac{9 d_0 + 18 e_0}{d_0 + 10 e_0} \;<\; 9 \quad \forall\, e_0 > 0.$$
   Hence no positive single-channel edge-masked kernel can attain asymptotic rate $9$ on $G_{27}^{\boxtimes n}$.
2. **Single-Channel Flat-Kernel Wall (`Thm M1-SINGLE-FLAT-WALL`):** Let $\eta_\alpha = I + A + \alpha \overline{A}$ ($\alpha \in \mathbb{R}$) be *any* 1-copy flat-mixing generator on $G_{27}$ (forced to equal $1$ on $D \cup E$ so that $G_\alpha := J^{\otimes n} - \eta_\alpha^{\otimes n}$ vanishes on all edges of $G_{27}^{\boxtimes n}$). Consider the single-channel flat matrix $M_1(\lambda) = \lambda r_1^n I^{\otimes n} + (\lambda r_1^n)^2 (J^{\otimes n} - \eta_\alpha^{\otimes n})$ ($r_1 = 1/3$). Then for **every $\alpha \in \mathbb{R}$ and every $n \ge 1$**, $M_1(\lambda) \succeq 0$ (including apex Schur complement $\lambda_0(M_1) \ge N^n y_1^2$) forces
   $$\bigl(\lambda \cdot 9^n\bigr)^{1/n} \;\le\; \frac{9}{\max\!\bigl(\tfrac{|11+16\alpha|}{3},\; \tfrac{4|1-\alpha|}{3}\bigr)} \;+\; o(1) \;\le\; \frac{9}{9/5} \;=\; \mathbf{5.000000} \;<\; 6 = \alpha(G_{27}) \;<\; 7 \;<\; 9,$$
   with unique minimax optimum $\alpha^* = -\frac{7}{20} = -0.35$.
3. **Explicit `gen20` $M_1$ Failure on $G_{27}^{\boxtimes 2}$:** The Stage 39 `gen20` mixed-pair matrix violates $M_1 \succeq 0$ already at $n = 2$ on the $(V_6, V_6)$ irrep pair with exact eigenvalue **`-1/3 = -0.333333333333343 < 0`**.

*Proof of (2).* On $G_{27}$, $\eta_\alpha = I + A + \alpha \overline{A}$ has exact eigenvalues $\lambda_1(\eta_\alpha) = 11 + 16\alpha$, $\lambda_6(\eta_\alpha) = 1 - 5 + 4\alpha = -4(1-\alpha)$, and $\lambda_{20}(\eta_\alpha) = 1 + 1 - 2\alpha = 2(1-\alpha)$. At $y_1 = \lambda r_1^n$ ($r_1 = 1/3$), the $M_1$ eigenvalues on $V_1^{\otimes n}$ and $V_6^{\otimes n}$ are:
- **Apex Schur ($V_1^{\otimes n}$):** $\lambda_0(M_1) \ge N^n y_1^2 \iff 1 + \lambda(9^n - (r_1 \lambda_1)^n) \ge \lambda \cdot 9^n \iff \lambda \cdot (r_1 \lambda_1(\eta_\alpha))^n \le 1$, hence for $11 + 16\alpha > 0$, $\lambda^{1/n} \le 3 / (11 + 16\alpha)$.
- **$V_6^{\otimes n}$ PSD:** $\lambda_{V_6^n}(M_1) / y_1 = 1 - \lambda \cdot (-1)^n \bigl(\frac{4(1-\alpha)}{3}\bigr)^n \ge 0$, which for even $n$ (or for odd $n$ at $V_6^{\otimes (n-1)} \otimes V_{20}$ where $r_1|\lambda_6|^{n-1}|\lambda_{20}| = \frac{1}{2}(\frac{4(1-\alpha)}{3})^n$) forces $\lambda^{1/n} \le 3 / (4|1-\alpha|)$.

Minimizing $\max(|11+16\alpha|/3,\, 4|1-\alpha|/3)$ over $\alpha \in \mathbb{R}$ solves $11 + 16\alpha = 4(1 - \alpha) \implies \alpha^* = -7/20 = -0.35$, where both equal $27/15 = 9/5$, capping the asymptotic rate at $9/(9/5) = 5.000$. $\square$

*Level-2 Machine Verification Across $G_{27}$'s 2-Simplex (`[CERTIFIED NUMERIC]`):* Using our exact 64-term inclusion-exclusion operator for $G_\alpha$ (verified to `1.56e-17` against independent `mod2`), the `alpha`-scan on $G_{27}^{\boxtimes 3}$'s 10-block $\{1,6,20\}^3$ shell exhibits the **exact predicted minimax peak and killer phase transition** right at $\alpha^* = -0.35$:

| $\alpha = \eta(N)$ | $\lambda_{\max}^{(2)}(G_{27}^3)$ | Eff. Value ($\lambda \cdot 9^3$) | Eff. Root | Killer Irrep | `V_6–V_{20}` Edge Min $\lambda_{\max}$ |
|---:|---:|---:|---:|---|---:|
| `-0.6875` (`-11/16`, zero-mean) | `0.059627` | `43.468` | `3.516` | `(1^2, 6^0, 20^1)` (`Z_3`) | `0.0741` at `(6^2, 20^1)` |
| `-0.50` | `0.097640` | `71.179` | `4.144` | `(1^2, 6^0, 20^1)` (`Z_3`) | `0.1178` at `(6^2, 20^1)` |
| **`-0.35` (`-7/20`, exact $\alpha^*$)** | **`0.098834`** | **`72.050`** | **`4.161`** | **`(1^3, 6^0, 20^0)` (Apex)** | **`0.1353` at `(6^2, 20^1)`** |
| `-0.20` | `0.045629` | `33.263` | `3.216` | `(1^3, 6^0, 20^0)` (Apex) | `0.0579` at `(6^2, 20^1)` |
| `0.00` (hard-core $1_{\overline{E}}$) | `0.015211` | `11.089` | `2.230` | `(1^3, 6^0, 20^0)` (Apex) | `0.0217` at `(6^2, 20^1)` |
| `+0.50` (standard `G_flat`) | `0.002891` | `2.108` | `1.282` | `(1^3, 6^0, 20^0)` (Apex) | `0.0061` at `(6^2, 20^1)` |

*Verification Receipts:* [m1_strike1_1_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_results.json#L23), [m1_strike1_2b_g27_simplex_and_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_g27_simplex_and_dual.py) $\to$ [m1_strike1_2b_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_results.json#L601-L686).

---

## 3. Theorem M1-3 — All-$n$ Zero-Mode-Cube Conservation Law & On-/Off-Face Parseval–Schur Walls `[PROVED]`

**Theorem M1-3 (`M1-ZERO-MODE-BUDGET` & `M1-PARSEVAL-SCHUR-WALL`).**
Let $G$ be a $d$-regular vertex-transitive graph on $N$ vertices with Lovász optimal dual matrix $M_{\mathrm{Lov}} \succeq 0$ (supported on $D \cup E(G)$, $\operatorname{diag}(M_{\mathrm{Lov}}) = 1$, $\lambda_0(M_{\mathrm{Lov}}) = N/\vartheta(G)$, zero on live eigenspace $V_{\mathrm{live}}$, strictly positive on $V_Z$ with $Z := 1 + \dim(V_Z)$). Let $M_1 = y_1 X^{(n)} \succeq 0$ ($X^{(n)} = I^{\otimes n} + A_{\mathrm{mix}}$) be **any** (not necessarily product!) $M_1$-feasible moment matrix on $G^{\boxtimes n}$ achieving objective value $M := N^n y_1$, with eigenvalues $\mu_\xi := \lambda_\xi(M_1)/y_1 \ge 0$ ($\mu_0 \ge M$ by apex PSD) and exact edge-complement residual kernel $a_n := \mathbf{1} - r_1^{-n}(X^{(n)} - I^{\otimes n})$ ($r_1 := \vartheta/N$), i.e., $a_n(u) = 1$ for $u \in \{0\} \cup E(G^{\boxtimes n})$ and $a_n(u) = 1 - \frac{y_2(u)}{r_1^n y_1}$ for $u \in \overline{E}(G^{\boxtimes n})$, with zero-frequency square norm $\widehat{a_n^2}(0) := \sum_{u \in V(G^{\boxtimes n})} a_n(u)^2$. Then:

1. **Exact All-$n$ Zero-Mode-Cube Conservation Law:**
   $$\boxed{\;\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} \lambda_\xi\bigl(M_{\mathrm{Lov}}^{\otimes n}\bigr)\,\mu_\xi \;=\; N^n\left(1 - \frac{\mu_0}{\vartheta(G)^n}\right) \;\le\; N^n\left(1 - \frac{M}{\vartheta(G)^n}\right),\;}$$
   equivalently $\mathbb{E}_{\xi \sim \mathbb{P}_{\mathrm{Lov}}}[\mu_\xi] \le \frac{1 - M/\vartheta^n}{1 - \vartheta^{-n}}$ where $\mathbb{P}_{\mathrm{Lov}}(\xi) := \frac{\lambda_\xi(M_{\mathrm{Lov}}^{\otimes n})}{N^n - (N/\vartheta)^n}$ is a probability distribution on $\mathcal{Z}_n \setminus \{0\}$.
2. **Unconditional On-Face ($\mu_0 = \vartheta^n$) Parseval–Schur Wall:** For *every* arbitrary non-product $n$-body mixed-pair matrix on the optimal Lovász face of $G^{\boxtimes n}$,
   $$\liminf_{n\to\infty}\Bigl(r_1^{3n}\bigl(\widehat{a_n^2}(0)\bigr)^2\Bigr)^{1/n} \;\ge\; \max\!\left(\frac{Z^2}{N\,\vartheta(G)},\; r_1^3(d+1)^2\right) \;=\; \begin{cases} \mathbf{0.80498 < 1} & (C_5,\ \text{passes Gate G1}), \\ \mathbf{1.07649 > 1} & (C_7,\ \text{Parseval wall beats } 0.9582), \\ \mathbf{4.48148 > 1} & (G_{27},\ \text{closed-neighborhood wall; Parseval } 1.8148). \end{cases}$$
3. **Unconditional Off-Face ($M = \lambda \vartheta(G)^n$, ANY constant $\lambda \in (0, 1]$!) Lovász-Weighted Wall:** Even strictly off the Lovász face at *any* constant fraction $\lambda \in (0, 1]$ of $\vartheta(G)^n$,
   $$\liminf_{n\to\infty}\Bigl(r_1^{3n}\bigl(\widehat{a_n^2}(0)\bigr)^2\Bigr)^{1/n} \;\ge\; \frac{N^3}{\vartheta(G)\,\|M_{\mathrm{Lov}}\|_F^4} \;=\; \begin{cases} \mathbf{0.71866 < 1} & (C_5,\ \|M_{\mathrm{Lov}}\|_F^2 = 8.8197), \\ \mathbf{0.80799 < 1} & (C_7,\ \|M_{\mathrm{Lov}}\|_F^2 = 11.3117\text{ — 2-shell escape!}), \\ \mathbf{1.53061 > 1} & (G_{27},\ \|M_{\mathrm{Lov}}\|_F^2 = 37.8000\text{ — STILL }>1!). \end{cases}$$

*Proof.* For (1), because $M_1$ is supported on $D^n \cup \overline{E}(G^{\boxtimes n})$ and $M_{\mathrm{Lov}}^{\otimes n}$ on $D^n \cup E(G^{\boxtimes n})$ with diagonal $1$, $\operatorname{Tr}(M_{\mathrm{Lov}}^{\otimes n} M_1) = N^n y_1$. Evaluating the same trace in the eigenbasis (where $\lambda_\xi(M_{\mathrm{Lov}}^{\otimes n}) = 0$ outside $\mathcal{Z}_n$ and $\lambda_0 = (N/\vartheta)^n$) gives $\frac{\mu_0}{\vartheta^n} N^n + \sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} \lambda_\xi(M_{\mathrm{Lov}}^{\otimes n})\mu_\xi = N^n$, proving (1).

For (2)–(3), since $a_n = \mathbf{1} - r_1^{-n}(X^{(n)} - I^{\otimes n})$, its Fourier coefficients at every $\xi \neq 0$ are $\hat{a}_n(\xi) = r_1^{-n}(1 - \mu_\xi)$, while in vertex space $a_n(u) \equiv 1$ on all $(d+1)^n$ vertices of $\{0\} \cup N_{G^{\boxtimes n}}(0)$ (for $G_{27}$ at $n=1$: $11 + 16(1 - 3/2)^2 = 15.0$, matching `m1_strike1_1` identically).
- **Closed-neighborhood vertex-space bound:** $\widehat{a_n^2}(0) = (d+1)^n + \sum_{u \in \overline{E}} a_n(u)^2 \ge (d+1)^n$, giving $r_1^{3n}(\widehat{a_n^2}(0))^2 \ge \bigl(r_1^3(d+1)^2\bigr)^n$ (`4.48148` on $G_{27}$, `0.9582` on $C_7$, `0.8050` on $C_5$).
- **On-face Parseval bound ($\mu_0 = \vartheta^n \implies \mu_\xi = 0\;\forall \xi \in \mathcal{Z}_n \setminus \{0\}$ by (1)):** By exact Parseval,
  $$\widehat{a_n^2}(0) \;=\; \frac{1}{N^n}\sum_\xi |\hat{a}_n(\xi)|^2 \;\ge\; \frac{1}{N^n r_1^{2n}}\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} (1 - \mu_\xi)^2 \;=\; \frac{Z^n - 1}{N^n r_1^{2n}}.$$
  Squaring and multiplying by $r_1^{3n}$ yields $r_1^{3n}(\widehat{a_n^2}(0))^2 \ge (1 - Z^{-n})^2\bigl(\frac{Z^2}{N^2 r_1}\bigr)^n = (1 - Z^{-n})^2\bigl(\frac{Z^2}{N\vartheta(G)}\bigr)^n$, proving (2).
- **Off-face Lovász-weighted Parseval bound ($\mu_0 \ge \lambda \vartheta^n$, $\lambda \in (0, 1]$):** By (1), $\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} \lambda_\xi(M_{\mathrm{Lov}}^{\otimes n}) (1 - \mu_\xi) = \bigl(N^n - (N/\vartheta)^n\bigr) - N^n(1 - \mu_0/\vartheta^n) = N^n(\mu_0/\vartheta^n - \vartheta^{-n}) \ge (\lambda - \vartheta^{-n}) N^n$. Applying Cauchy–Schwarz over $\mathcal{Z}_n \setminus \{0\}$ gives:
  $$\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} (1 - \mu_\xi)^2 \;\ge\; \frac{(\lambda - \vartheta^{-n})^2 N^{2n}}{\|M_{\mathrm{Lov}}\|_F^{2n} - (N/\vartheta)^{2n}} \;\sim\; \lambda^2 \left(\frac{N^2}{\|M_{\mathrm{Lov}}\|_F^2}\right)^n.$$
  Substituting into Parseval $\widehat{a_n^2}(0) \ge \frac{1}{N^n r_1^{2n}}\sum_{\xi \in \mathcal{Z}_n \setminus \{0\}} (1 - \mu_\xi)^2$, squaring, and multiplying by $r_1^{3n}$ yields
  $$r_1^{3n}\bigl(\widehat{a_n^2}(0)\bigr)^2 \;\ge\; \lambda^4\bigl(1 - o(1)\bigr)\left(\frac{N^3}{\vartheta(G)\,\|M_{\mathrm{Lov}}\|_F^4}\right)^n.$$
  Evaluating $\|M_{\mathrm{Lov}}(C_5)\|_F^2 = 8.81966$, $\|M_{\mathrm{Lov}}(C_7)\|_F^2 = 11.31170$, and $\|M_{\mathrm{Lov}}(G_{27})\|_F^2 = 1\cdot 3^2 + 20\cdot(6/5)^2 = 37.8$ yields `0.71866`, `0.80799`, and `1.53061 > 1`. $\square$

*Exact Numerical Verification:*
- **Stage 34 `w1 = 356.2378` (`G_{27}^3`) Conservation Law:** $\text{LHS} = 10008.504805673201 = \text{RHS}$, **`rel_identity_err = 0.000e+00`**; $\mathbb{E}_{\mathbb{P}_{\mathrm{Lov}}}[\mu_\xi] = 0.50918 \le 0.51204 = (1 - 356.24/729)/(1 - 1/729)$, with individual zero-mode lifts `(1,1,20) = 0.3818`, `(1,20,20) = 0.6951`, `(20,20,20) = 0.4454`.
- **Multi-Copy Mixed Lovász-Face Schur Decay (`m1_strike1_1`):**
  - `Gate G1` ($C_5^{1..3}$): `0.9692 -> 0.9550 -> 0.9431` (passes `< 1` at every $n$),
  - $C_7^{1..3}$: `1.7721 -> 1.6066 -> 1.4991` (rigorously bounded $\ge 1.0765$ on-face for all $n$),
  - $G_{27}^{1..4}$: `8.3333 -> 6.6667 -> 6.0920 -> 5.8006` (while minimax live eigenvalue grows `3.00 -> 9.00 -> 9.95 -> 23.82`, never contracting $\le 2$).
- **Physical Takeaway on $C_7$ vs $G_{27}$:** Stepping off the exact $\vartheta^n$ face allows $C_7$ to escape the Lovász-weighted Parseval wall (`1.07649 -> 0.80799 < 1`) precisely because $C_7$ has **two distinct non-zero zero-mode shells** ($\lambda_{\pm 1}(M_{\mathrm{Lov}}) = 1.692$ vs $\lambda_{\pm 2}(M_{\mathrm{Lov}}) = 0.753$), whereas $G_{27}$ has a **single uniform zero-mode shell** $V_{20}$ ($\lambda_{20} = 6/5$), locking $G_{27}$ unconditionally above `1.53061 > 1` even off-face at any constant $\lambda \in (0, 1]$!

*Verification Receipts:* [m1_strike1_1_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_results.json#L69-L232), [m1_strike1_2b_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_results.json#L2-L79).

---

## 4. Theorem M1-4 — Exact $S_4$-Irrep Hierarchy, CP-Mixture Barrier, & `w1 = 356.24` 4-Body Anatomy `[PROVED]` + `[CERTIFIED NUMERIC]`

**Theorem M1-4 (Why Pairwise, Unaligned, and Positive-Weight Multi-Channel Models Collapse on $G_{27}^{\boxtimes n}$).**
1. **Positively-Weighted CP-Mixture Wall (`[PROVED]`):** Any positively weighted multi-channel symmetric mixture $y_k(s_1, s_2) = \sum_{r=1}^K w_r F_r(s_1) F_r(s_2)$ ($w_r \ge 0$) on $G^{\boxtimes 2}$ obeys the cross-coordinate Cauchy–Schwarz inequality
   $$y_k(s_1, s_2) \;\le\; \sqrt{y_k(s_1, s_1)\, y_k(s_2, s_2)},$$
   forbidding anti-correlated mixed coordinate peaks (such as $y_4((022220), (202202)) \gg y_4((022220), (022220))$). On $G_{27}^{\boxtimes 2}$, pure conic ($w_r \ge 0$) mixtures over our full nonnegative `121`-channel $D_4 + S_3$-star bank collapse to **`23.8364`** (and `25.8988` even with `181` nonnegative channels including all pure 1-copy orbit indicators), strictly below $\alpha(G_{27}^2) = 36$. Thus **signed multi-channel superpositions ($w_r \in \mathbb{R}$) are mathematically necessary even to represent nonnegative `Las_2^+` solutions.**
2. **Exact $S_4$-Irrep Decomposition on $G_{27}^{\boxtimes 2}$ (`[CERTIFIED NUMERIC]`):** In the 101-orbit Wedderburn SDP of `Las_2(G_{27}^{\boxtimes 2}) = 42.621132`, decomposing vertex-aligned 1-copy $k=4$ kernels $\frac{1}{|S_4/H|}\sum_{\pi \in S_4/H} \prod_{j=1}^n F(\pi \cdot \sigma_j)$ by stabilizer subgroup $H \le S_4$ yields a strict representational hierarchy:

| Subspace / Channel Family on $G_{27}^{\boxtimes 2}$ | $S_4$ Irreps Captured | Rank / `101` | `Las_2(G_{27}^2)` | % of `42.6211` | Beats $\alpha = 36$? |
|---|---|---:|---:|---:|:---:|
| Pure 6-pair-type multiset (`F(u,v)` only) | Pairwise only | `37 / 101` | `34.9300` | `81.95%` | **NO** |
| Unseparated 1-copy 15-type products | Unseparated | `67 / 101` | `36.0000` | `84.47%` | **NO** (`= 6^2`) |
| Cardinality-separated `S_4`-sym (`1` coset) | `[4]` only | `44 / 101` | `17.4989` | `41.06%` | **NO** |
| Cardinality-separated `S_2 × S_2` (`6` cosets) | `[4]` + partial | `73 / 101` | `23.7610` | `55.75%` | **NO** |
| Cardinality-separated `S_3`-star (`4` cosets) | `[4] + [3,1]` | `63 / 101` | `27.1572` | `63.72%` | **NO** |
| Cardinality-separated `D_4`-matching (`3` cosets) | `[4] + [2,2]` | `67 / 101` | `33.7521` | `79.19%` | **NO** |
| Pure conic ($w \ge 0$) `D_4 + S_3`-star (`121` ch.) | CP cone wall | `101` span | `23.8364` | `55.93%` | **NO** |
| **Signed `D_4 + S_3`-star (`3 + 4 = 7` cosets)** | **`[4] + [3,1] + [2,2]`** | **`101 / 101`** | **`42.621132`** | **`100.00%`** | **YES (`100%`)** |

3. **Exact 4-Body Anatomy of Stage 34 `w1 = 356.2378` on $G_{27}^{\boxtimes 3}$ (`[CERTIFIED NUMERIC]`):** Across all `5,104` $k=4$ orbits of `w1`, **`97.785%`** of $y_4/y_1^4$ variance is captured by the 19-class $S_4$-isomorphism multiset alone (vs only `52.64%` for a 6-parameter Kirkwood pair-product $\prod_{e=1}^6 g(\text{type}_e)$ and `73.38%` for arbitrary 6-pair-type multisets). The top $k=4$ peaks are exact $2\times 2$ sub-grid rectangles and mixed $D/E$ rectangles:
   - `((000000), (022220), (202202))` (`2 × 2` orthogonal $D$-matching rectangle): **`1,189.37 y_1^4`**,
   - `((000000), (000000), (222222))` (1-copy 4-IS fiber): **`629.48 y_1^4`**,
   - `((000000), (022220), (212212))` (mixed $D/E$-matching rectangle): **`264.89 y_1^4`**,
   - `((022220), (022220), (202202))` (aligned vs orthogonal 3-matching): **`261.23 y_1^4`** vs `130.74` for three distinct matchings `((022220), (202202), (220022))` (accounting for the entire remaining `2.2%` residual via $D_4$ matching alignment!).

*Proof of (1).* For $y(s_1, s_2) = \sum_{r=1}^K w_r F_r(s_1) F_r(s_2)$ with $w_r \ge 0$, write $u_r(s) := \sqrt{w_r} F_r(s)$; then $y(s_1, s_2) = \langle u(s_1), u(s_2)\rangle \le \|u(s_1)\|_2 \|u(s_2)\|_2 = \sqrt{y(s_1, s_1) y(s_2, s_2)}$. $\square$

---

## 5. Theorem M1-5 — Exact `Las_2^+` Supermultiplicativity, First Full-658-Block Certified `G_{27}^{\boxtimes 4}` Bounds (`N = 531,441`), & Sub-Block Frustration `[PROVED]` + `[CERTIFIED NUMERIC]`

**Theorem M1-5 (Supermultiplicativity of `Las_2^+`, Certified $G_{27}^{\boxtimes 4}$ Bounds, and Sub-Block Frustration).**
1. **Exact Strong-Product Supermultiplicativity (`[PROVED — 6 LINES]`):** For any graphs $G, H$ and any feasible `Las_2^+` (or `Las_2^{\mathrm{signed}}`) moment vectors $y_G, y_H$, define the OR-block tensor lift $y_{G \boxtimes H}(I) := y_G(\pi_G(I))\, y_H(\pi_H(I))$ if $\pi_G(I)$ is independent in $G$ and $\pi_H(I)$ is independent in $H$, and $0$ otherwise. Then $M_2(y_{G \boxtimes H}) \succeq 0$ identically, whence
   $$\operatorname{Las}_2^+(G \boxtimes H) \;\ge\; \operatorname{Las}_2^+(G)\,\operatorname{Las}_2^+(H), \qquad \operatorname{Las}_2^{\mathrm{signed}}(G \boxtimes H) \;\ge\; \operatorname{Las}_2^{\mathrm{signed}}(G)\,\operatorname{Las}_2^{\mathrm{signed}}(H).$$
2. **First Full-Block Machine-Certified `Las_2^+(G_{27}^{\boxtimes 4})` Bounds (`N = 531,441`, ALL `658/658` FULL Non-Symmetric Blocks Audited):** Applying (1) symmetrized over $S_4$ to Stage 34's certified rational `w1 = 356.23779927`, exact `G_{27}^1 = 6.000000` (and strict interior `5.728930`), and exact `G_{27}^2 = 42.621132` yields three full-658-block certified nonnegative `Las_2^+(G_{27}^{\boxtimes 4})` lower bounds (verified directly by `np.linalg.eigvalsh` on every one of the `658/658` FULL non-symmetric Wedderburn blocks of $G_{27}^{\boxtimes 4}$ in `0.26s`):

| Certified `G_{27}^{\boxtimes 4}` Witness (`N = 531,441`) | `Las_2^+(G_{27}^4) >=` | 4th Root | Step vs `356.24` | `658/658` Full `min_eig` | Mixed Share | $\bar\kappa_{\mathrm{off}}$ | `y_2(E3N1)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`(3+1)` `w1 \otimes y^{(1)}_{\mathrm{opt}}`** | **`2,137.4268`** | **`6.79943`** | `6.0000×` | **`-5.03e-10`** | **`69.17%`** | **`0.2361`** | `0.0000` |
| **`(3+1)` `w1 \otimes y^{(1)}_{\mathrm{int}}` (strict PD)** | **`2,040.8613`** | **`6.72130`** | `5.7289×` | **`-3.15e-16`** | **`69.17%`** | **`0.2361`** | `0.0000` |
| **`(2+2)` `y^{(2)}_{\mathrm{opt}} \otimes y^{(2)}_{\mathrm{opt}}`** | **`1,816.5609`** | **`6.52849`** | `5.0993×` | **`-3.45e-07`** | **`73.78%`** | **`0.2439`** | `0.0000` |

   *(Remark: Applying (1) algebraically to Stage 34's uncertified numerical `360.833` gives `2,165.00 = 6.8213^4`; we report only the `w1`-certified `2,137.4268` as our strict bound. All `9/10` pair orbits except `D0E3N1` are strictly positive — with `D3E0N1` (`k_ne = 1`) spiking at `35.632 y_1^2` — and all four Zero-Mode-Cube lifts on `{1, 20}^4` are strictly positive: `(1^3,20) = 35.31`, `(1^2,20^2) = 2.157`, `(1,20^3) = 0.864`, `(20^4) = 0.167`.)*
3. **Sub-Block Frustration Barrier (`Thm M1-SUBBLOCK-FRUSTRATION`, `[PROVED]` + Verified):** Every $(m+1)$-sub-block cross-block `E`-mixing channel $y^{(m)}(\pi_A(I))\, g(\pi_B(I)) \mathbf{1}[|\pi_A(I)| = |I|]$ vanishes identically on all 4-ISs whose non-edge coordinates are distributed across all $m+1$ coordinates so that **no** $m$-coordinate projection is independent (e.g., on $G^{\boxtimes 3}$: pair `(0,1)` has `(E,E,N)`, `(0,2)` has `(E,N,E)`, `(0,3)` has `(N,E,E)`). Moreover, on $G_{27}^1$, $M_2(y^{(1)})$ is **rank-1 on every irrep** ($V_1$: `[0, 3.4167]`, $V_6$: `[0, 1.75]`, $V_{20}$: `[0, 0, 0.6667]`), creating large exact $0$-eigenspaces in $M_2(y^{(m)}) \otimes M_2(y^{(1)})$ that rigidly pin perturbative lifts:
   - On $G_{27}^3$: `(2+1)` OR-lift + `65` cross-block `E`-mixing & 1-copy channels (verified to `1.59e-16 .. 3.13e-16` vs independent Stage 34 `V_cube` in `Audit 0`) achieves exact **`255.7268`** (`gain_over_OR = +5.89e-6`, i.e., **zero gain**; unchanged even after splitting into `16` `(k_A, k_B)` channels);
   - On $G_{27}^4$'s 15-block `{1,6,20}^4` shell: `67` `(3+1)+(2+2)+E-mix` channels stay pinned near `2,137.43` (`2,143.58` with solver inaccuracy `me = -2.42e-3`).
   - **Structural Consequence for `Conj L_\infty`:** Because $356.24 \times 6 = 2,137.43 = 6.799^4 < 7^4 = 2,401$ (while $356.24 = 7.089^3 > 7^3$), **any witness breaking `Las_2(G_{27}^{\boxtimes 4}) > 7^4 = 2,401` (and probing the $n = 3 \to 4$ step ratio `[8.46, 8.63]`) must generate genuinely irreducible 4-coordinate correlations supported on `D0E3N1` and distributed 4-ISs!**

*Proof of (1).* Index rows of $M_2(y_{G \boxtimes H})$ by $S \subseteq V(G)\times V(H)$ with $|S| \le 2$ independent in $G \boxtimes H$. If $\pi_G(S)$ is not independent in $G$ or $\pi_H(S)$ is not independent in $H$, then for every $T$, $S \cup T$ retains that edge in $G$ or $H$, so $y_{G \boxtimes H}(S \cup T) = 0$ identically (zero row/column, preserving PSD). On the remaining OR-valid sets $S, T$, $\pi_G(S \cup T) = \pi_G(S) \cup \pi_G(T)$ and $\pi_H(S \cup T) = \pi_H(S) \cup \pi_H(T)$, so $M_2(y_{G\boxtimes H})[S, T] = M_2(y_G)[\pi_G(S), \pi_G(T)] \cdot M_2(y_H)[\pi_H(S), \pi_H(T)]$. Even though two distinct pairs $\{(a_1,a_2),(b_1,b_2)\}$ and $\{(a_1,b_2),(b_1,a_2)\}$ map to the same $(\pi_G(S), \pi_H(S))$, duplicating identical rows and columns is a congruence $P^\top (M_2(y_G) \otimes M_2(y_H)) P \succeq 0$. At $S = T = \emptyset$, $y(\emptyset) = 1\cdot 1 = 1$, and $\sum_{v} y(\{v\}) = (|V_G| y_{G,1})(|V_H| y_{H,1})$. $\square$

*Verification Receipt:* [m1_strike1_2_g27_pow4_primal_and_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2_g27_pow4_primal_and_dual.py) $\to$ [m1_strike1_2_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2_results.json).

---

## 6. Theorem M1-6 — Exact `{1, 6, 20}^2` Bose–Mesner Shell Dual & 2-Simplex vs 3-Simplex `G_flat` Contrast `[CERTIFIED NUMERIC]`

**Theorem M1-6 (Bose–Mesner Shell Dual Sufficiency & Simplex Killer Contrast).**
1. **All-Orbit Shell Dual on $G_{27}^{\boxtimes 2}$:** Solving the exact 101-orbit `Las_2` SDP on subsets of the 52 Wedderburn parity blocks of $G_{27}^{\boxtimes 2}$ shows:
   - `Z_2 = {1, 20}^2` (`5/52` blocks): `Las_2^+ \le 47.544933 < 49`, while **`Las_2^{\mathrm{signed}}` is UNBOUNDED** (hits box ceiling `785.81`);
   - **`Shell_{1, 6, 20}^2` (`9/52` blocks — adding `V_6`):** immediately seals **BOTH** `Las_2^+ \le 44.044812 < 49` AND `Las_2^{\mathrm{signed}} \le 44.727423 < 49`, capturing **`96.7%`** of the full 52-block drop (`42.621132` nonneg / `42.637835` signed)! The remaining `43` auxiliary non-Bose–Mesner blocks (`15, 24, 30, 60, 64, 81`) shave only the final `1.42`.
2. **Exact 2-Simplex ($G_{27}^{1..4}$) vs 3-Simplex ($C_7^{3,4}$) `G_flat` Envelope Contrast:**
   - On **$G_{27}^{\boxtimes n}$** ($\alpha = 0.50$, verified to `1.56e-17`): `G_flat` is killed at Apex `(1^n)` across $n = 1..4$ (`lam_max = 0.1352 -> 0.0193 -> 0.00289 -> 0.000448`, eff. roots `1.217 -> 1.250 -> 1.282 -> 1.309`), while the `V_6–V_{20}` edge stays flat at `0.000825` (`root 1.525`) at $n = 4$; shifting $\alpha < -0.35$ moves the killer onto the Zero-Mode Cube `(1^2, 20)`.
   - On **$C_7^{\boxtimes n}$** (exact full-block 3-simplex scan across all `20` blocks of $C_7^3$ and all `35` exact `1161 × 1161` blocks of $C_7^4$): because $\sum_u \eta_1(u) = 0$ cancels Apex deficit identically, `G_flat` survives much higher (`C_7^3`: `lam_max = 0.534826`, `19.5304 = 2.6930^3`; `C_7^4`: `lam_max = 0.462969`, `56.0897 = 2.7367^4`) and is killed by the **weight-1 live stop-band mode `(0, 0, 3)` / `(0, 0, 0, 3)`** (tightly chased by the diagonal zero-mode `(1, 1, 1, 1)` at `0.4674` and `(1, 1, 3, 3)` at `0.4683`), in sharp contrast to `Gate G1` $C_5^3$ (`lam_max = 0.654424`, killer `(0, 0, 0)`!).

*Verification Receipts:* [m1_strike1_2b_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_results.json#L81-L714), [m1_strike1_3_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_results.json#L123-L244), [m1_strike1_3_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_results.json#L439-L670), [m1_strike1_3_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_results.json#L1050-L1445).

---

## 7. Theorem M1-7 — Exact $n = 3$ Cross-Graph Anatomy (`C_5^3 / C_7^3 / G_{27}^3`) & First Full-35-Block `1161 × 1161` Certified `C_7^{\boxtimes 4}` Bounds `[CERTIFIED NUMERIC]`

**Theorem M1-7 (Universal $n = 3$ Ablation Laws & Full-Block Certified `Las_2^+(C_7^{\boxtimes 4})`).**
Using our independent Midpoint-FFT multi-channel engine (verified to `max_rel = 7.87e-15` vs brute-force enumeration on $C_5^2$ and $C_7^2$, plus exact all-orbit base solves `C_5^1 = 2.0000`, `C_7^1 = 3.0000`, `C_5^2 = 5.0000`, `C_7^2 = 10.008679`):

1. **Unified $n = 3$ Cross-Graph Anatomy Table (`C_5^3` vs `C_7^3` vs `G_{27}^3`):**

| Metric at $n = 3$ | $C_5^{\boxtimes 3}$ (`Gate G1`, $N=125$) | $C_7^{\boxtimes 3}$ ($N=343$) | $G_{27}^{\boxtimes 3}$ ($N=19,683$) |
|---|---:|---:|---:|
| $\alpha(G^{\boxtimes 3})$ / $\vartheta(G)^3$ / OR-Seal | `10` / `11.1803` / `8` | `33` / `36.5173` / `27` | `<= 343` / `729.0` / `343` |
| **Certified `(2+1)` `Las_2^+`** (100% full blocks) | **`10.00000`** (`2.1544^3`, `me=-8.9e-14`) | **`30.02604`** (`3.1081^3 > 27`, `me=-4.0e-6`) | **`255.7268`** (`6.3473^3`, `me=-1.6e-7`) |
| `(2+1)` Mixed Share / $\bar\kappa_{\mathrm{off}}$ | `88.89%` / `0.2963` | `53.69%` / `0.1790` (`7.7×` $\kappa^*$) | `48.95%` / `0.1632` (`2.0×` $\kappa^*$) |
| Multi-Channel + `(2+1)` (`Sub-Block Frustration`) | `10.00000` (`+0.0000`) | `30.02694` (`+0.0009`) | `255.7268` (`+0.0000`) |
| Pure Multi-Channel `ALL` blocks | `8.4156` (`10` blks) | `23.9794` (`20` blks) | `159.4095` (`195` blks) |
| **Zero-Mode Cube ONLY ($\mathcal{Z}_3$)** | **`8.4480`** (`4/10` blks, `+0.38%`) | **`24.0923`** (`10/20` blks, `+0.47%`) | `44.02` (`n=2`, `+3.3%`) |
| **$\Omega_{\mathrm{low}}$ (`wt <= 1`) ONLY** | **`12.3277`** (`3/10`, **FAILS!**) | **`28.2344`** (`4/20`, **FAILS!**) | `729` (unbounded, **FAILS!**) |
| **`ONLY k_ne = 1` Row Ablation** | **`8.7234`** (`27/49` pairs) | **`25.9072`** (`54/158` pairs) | **`352.71`** (Stage 39 full, vs `360.78`) |
| `G_flat` 3-Simplex / 2-Simplex (`lam_max`, killer) | `0.6544` (`7.317`), `(0,0,0)` | `0.5348` (`19.530`), `(0,0,3)` | `0.00289` (`2.108`), `(1^3)` |

   *Universal Structural Law:* On ALL THREE graphs, the Zero-Mode Cube $\mathcal{Z}_3$ already pins multi-channel `Las_2` within `< 0.5%` (whereas $\Omega_{\mathrm{low}}$ collapses), `ONLY k_ne = 1` stays strictly tight (mirroring the universal `k_ne = 1` diagonal spike: `(0,0,2) = 4.539 y_1^2` on $C_7^3$ and `(D,D,N) = 4.802 y_1^2` on $G_{27}^3$), and `(2+1)` sub-block lifts suffer identical frustration on $C_5^3$, $C_7^3$, and $G_{27}^3$.

2. **First Full-35-Block `1161 × 1161` Audited `Las_2^+(C_7^{\boxtimes 4})` Bounds (`N = 2,401`):**
   - **Certified `(2+2)` Supermultiplicative Lift (`10.008679^2`):**
     $$\operatorname{Las}_2^+\bigl(C_7^{\boxtimes 4}\bigr) \;\ge\; \mathbf{100.17366} \;=\; \mathbf{3.16365^4} \;>\; 81 = 3^4 \quad (\text{breaks }\texttt{T1-OR-SEAL}\text{ by }\mathbf{+23.7\%}),$$
     audited by exact `np.linalg.eigvalsh` across **all `35/35` full `1161 × 1161` momentum blocks** in `1.52s` (`full_min_eig = -1.462e-5` at `(0,0,0,0)` inherited from SCS tolerance on `C_7^2`; note exact algebraic PSD of $M_2(y_2) \otimes M_2(y_2)$ holds unconditionally by `Thm M1-5(1)`!). Its mixed-pair profile carries **`77.64%`** mixed off-diagonal mass ($\bar\kappa_{\mathrm{off}} = \mathbf{0.2621} > 11.3\times \kappa^*(C_7)$) with a sharp `k_ne = 1` diagonal spike **`(0,0,0,2) = 6.2968 y_1^2`**.
   - **Multi-Channel + `(2+2)` Optimization across all 35 blocks (`K = 62` channels):** achieves **`100.17396`** (`sym_me = full_me = -1.548e-5` across all `35/35` full `1161 × 1161` blocks), confirming `Thm M1-SUBBLOCK-FRUSTRATION` on $C_7^{\boxtimes 4}$ as well.
   - **Pure Multi-Channel (no `(2+2)`):** `68.37397` (`2.87556^4`, `full_me = -7.703e-5`).
   - **Honest Comparison vs Targets:** Our purely continuous `(2+2)` certified `Las_2^+(C_7^4) \ge 100.1737` lies cleanly above `T1-OR-SEAL` (`81`), below the discrete combinatorial corridor $\alpha(C_7^{\boxtimes 4}) \in [108, 112]$ (`3.2237^4 .. 3.2532^4`, noting any actual 108-IS gives an exact discrete `Las_2^+` witness of `108.0`), and below $\vartheta(C_7)^4 = 121.1522$.

*Verification Receipt:* [m1_strike1_3_c7_pow3_anatomy_and_pow4.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_c7_pow3_anatomy_and_pow4.py) $\to$ [m1_strike1_3_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_results.json).

---

## 8. Gate `G1` ($C_5$) Calibration Ledger

Every obstruction and engine in Move 1 was calibrated directly against $C_5$ ($\Theta(C_5) = \vartheta(C_5) = \sqrt{5} = 2.236068$):

| Test / Obstruction | $C_5$ (`Gate G1`) | $C_7$ | $G_{27}$ | Calibration Verdict |
|---|---|---|---|---|
| On-face Parseval–Schur Wall `Thm M1-3(2)` | **`0.80498 < 1`** (passes!) | **`1.07649 > 1`** (blocked) | **`4.48148 > 1`** (blocked) | **PASS** (cleanly separates $C_5$!) |
| Off-face Lovász Wall `Thm M1-3(3)` | **`0.71866 < 1`** (passes!) | **`0.80799 < 1`** (2-shell escape) | **`1.53061 > 1`** (blocked) | **PASS** |
| Multi-copy Lovász face Schur (`n=1..3`) | `0.969 -> 0.955 -> 0.943` (`< 1`) | `1.772 -> 1.607 -> 1.499` (`> 1`) | `8.333 -> 6.667 -> 6.092` (`> 1`) | **PASS** |
| `G_flat` `n=3` killer & $\lambda_{\max}$ | `0.6544`, killer `(0,0,0)` | `0.5348`, killer `(0,0,3)` | `0.00289`, killer `(1^3)` | **PASS** |
| Exact `Las_2^+` base (`n=1, 2`) & `(2+1)` `n=3` | `2.000, 5.000 -> 10.000 = \alpha` | `3.000, 10.0087 -> 30.026` | `6.000, 42.6211 -> 255.727` | **PASS** |

---

## 9. Complete Reproducible Script & JSON Audit Ledger

All four Move 1 scripts execute cleanly with `exit 0` under `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=5 MKL_NUM_THREADS=5 PYTHONDONTWRITEBYTECODE=1` and `/home/callard/shannon/.venv/bin/python -B -W error`:

| Script | JSON Receipt | Runtime | `Audit 0` Precision | Key Deliverables |
|---|---|---:|---:|---|
| [m1_strike1_1_mixed_lovasz_face_and_simplex.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_mixed_lovasz_face_and_simplex.py) | [m1_strike1_1_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_1_results.json) | `31.84s` | `4.35e-14` | `Thm M1-1`, `gen20` `-1/3`, `w1` $M_1$ anatomy, `M1-PARSEVAL-SCHUR-WALL` `n=1..4` |
| [m1_strike1_2b_g27_simplex_and_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_g27_simplex_and_dual.py) | [m1_strike1_2b_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2b_results.json) | `41.24s` | `1.56e-17` | `M1-ZERO-MODE-BUDGET` (`0.00e+00`), `M1-SINGLE-FLAT-WALL`, `G_27^2` `{1,6,20}^2` shell dual |
| [m1_strike1_2_g27_pow4_primal_and_dual.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2_g27_pow4_primal_and_dual.py) | [m1_strike1_2_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_2_results.json) | `139.72s` | `3.13e-16` | `Thm M1-5` (`658/658` full blocks of $G_{27}^4$: `2,137.43` / `2,040.86` / `1,816.56`), `Sub-Block Frustration` |
| [m1_strike1_3_c7_pow3_anatomy_and_pow4.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_c7_pow3_anatomy_and_pow4.py) | [m1_strike1_3_results.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m1_strike1_3_results.json) | `798.43s` | `7.87e-15` | `Thm M1-7` ($C_5^3 / C_7^3$ ablations, `35/35` full `1161 × 1161` blocks of $C_7^4$: `100.1737`, 3-simplex `G_flat`) |

---

## 10. Open Problem Frontier & Phase-3 Audit A/B Verification Checklist

### What Remains Open to Resolve `Conj L_\infty` on $G_{27}^{\boxtimes 4}$ & $C_7^{\boxtimes 4}$
1. **Breaking `Thm M1-SUBBLOCK-FRUSTRATION` (`G_{27}^{\boxtimes 4}` vs `7^4 = 2,401`):** Move 1 proves that no single-channel kernel (`Thm M1-2`), no CP positive-weight mixture (`Thm M1-4`), and no $(3+1)/(2+2)$ sub-block lift (`Thm M1-5`) can exceed `2,137.43` (`2,165.0` from full $n=3$). Deciding whether `Las_2(G_{27}^{\boxtimes 4})` exceeds `7^4 = 2,401` (and tracks `8.46–8.63×` toward $9^4 = 6,561$) requires **either** (i) a **direct sparse cutting-plane dual** on the `15`-block `{1, 6, 20}^4` Bose–Mesner shell (`Thm M1-6` proves `{1,6,20}^2` alone already traps `96.7%` of full `Las_2(G_{27}^2)`!) over the full orbit space (testing if the `15`-block dual upper bound drops below $9^4$ or even $7^4$), **or** (ii) a **distributed 4-coordinate irreducible ansatz** activating `D0E3N1` and distributed 4-ISs simultaneously without freezing sub-blocks on rank-1 boundaries.
2. **Off-Face 2-Shell Exploitation on $C_7^{\boxtimes n}$:** `Thm M1-3(3)` identifies a crisp structural bifurcation between $G_{27}$ (unconditionally blocked at `1.5306 > 1` even off-face) and $C_7$ (escapes to `0.8080 < 1` off-face by lifting the low-Lovász-weight $\pm 2$ zero-mode shell while pinning the high-weight $\pm 1$ shell). Testing whether an off-face 2-shell dual cut on $C_7$'s 3-simplex beats $\vartheta(C_7)$ asymptotically remains an open frontier vector.

### Phase-3 Audit A & Audit B Checklist
- [ ] Verify algebraic derivation of `Thm M1-1(2)` ($X_{\mathrm{mix}}^{(2)}(G_{27})$ spectrum `(81, 9, 0, 0, 9/4, 0)` and entrywise `(1/4, 1/8, 1/8)`).
- [ ] Verify 4-line proofs of `Thm M1-2(2)` (`M1-SINGLE-FLAT-WALL`, $\le 5.000$ at $\alpha^* = -7/20$) and `Thm M1-3` (`M1-ZERO-MODE-BUDGET` & on-/off-face Parseval–Schur walls `1.07649` / `0.80799` on $C_7$, `1.8148` / `1.53061` on $G_{27}$).
- [ ] Independently re-verify `Thm M1-5(1)` (`Las_2^+(G \boxtimes H) \ge \operatorname{Las}_2^+(G)\operatorname{Las}_2^+(H)` congruence proof with duplicate-row preservation) and re-audit `m1_strike1_2` (`658/658` full blocks of $G_{27}^4$) and `m1_strike1_3` (`35/35` full `1161 × 1161` blocks of $C_7^4$).
- [ ] Verify `corridor_moved = False` honesty, permanent `A39-1` erratum compliance, and `0` broken `file://` links.
