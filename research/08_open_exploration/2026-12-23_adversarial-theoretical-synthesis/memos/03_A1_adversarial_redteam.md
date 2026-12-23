# Chair A1 Memo — Adversarial Red-Team Audit of Chairs T1 & T2

**Convocation:** `2026-12-23_adversarial-theoretical-synthesis` (Chair 3 of 4, strictly sequential)  
**Role:** Adversarial Mathematician / Red-Team Auditor  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23` `d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = \frac{7}{1+2u_1} =$ `3.3176672073940954` (`proved (Lean)`, `ShannonC7/LovaszC7.lean`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Compute hygiene:** Zero heavy runs; only read-only file inspections, `atlas_query.py`, `archive_search.py`, and `< 1 s` exact Python sanity checks.

---

## Executive Verdict Summary

1. **T1 vs. T2 Adjudication (`Alpha-Audit` vs. `exp206`):** **Chair T2 is right** that `Alpha-Audit`'s *unmodified* closed-form `s_d` lift (`0.591009048506 * vartheta(C_7)^d`) does **not** literally satisfy `exp206`'s `lam_row` completeness equality or `G_2 = D - T >= 0` (`min_eig(G_2_aa) = -3.552935e-3` at $d=2$). **New exact all-$d$ finding (verified to `5.33e-14` at $d=3$):** the `lam_row` mismatch is **neither** $O(1)$ nor a permanent $+15\text{–}19\%$ error — it equals $2(1-\beta) + \beta\alpha_1^d \prod_j (g_1 * g_1)(u_j)$, which **diverges exponentially in absolute size** as $O(1.9336^d)$ on sparse orbits (fatal to naive Gershgorin repair inside `G_1 = D + (k-2)T`) yet **decays relative to $k$** as $O(0.5828^d) \to 0$. T2's 2-line proof of `M_b >= 0` for all $d \ge 1$ is **verified valid**.
2. **Brutal `exp206`/`exp211` Red-Team:** Direct zero-solver audit of [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json) **proves** that at $d=2$, `Z_b`, `Y_2`, `Y_3`, and `Y_4` are pure interior-margin noise ($\varepsilon I$, $\varepsilon = 1.445400$): zeroing all four and shifting `lam_sum += eps` makes `const` **4.78× more negative** (`-0.999853 -> -4.775592`) while preserving `coeff_t ≈ 0` (`max 0.005` rounding noise out of `||W_T||_F = 330,931.58`). Thus `exp206` at $d=2$ is **100% the 2-block signed-$T$ relaxation $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$** of classical $\vartheta_3^{S_3}$ — using **zero** commutators, **zero** degree-4 moments, and **zero** Bell/CHSH inequalities.
3. **All 4 Errata / Naming Catches Verified:** T1's `SYNTHESIS_PLAYBOOK.md` L61 $Q_H$ implication error (`CONFIRMED`), T1's Bucket 49 README typo `36.517347` vs. true `36.517283269184` (`CONFIRMED`), T2's `p* = 2u_1/(1+2u_1) = 0.5260475418008435` (`CONFIRMED`), and T2's `Track M` naming collision with Step 19's multi-frame union report (`CONFIRMED`).
4. **Sign Audit of `T2-1` (`R_{\mathrm{conv}\text{-}J}`):** Contrary to initial suspicion, the inequality direction is **100% VALID**. Because $-\ln c$ is strictly convex and agrees with $\varphi_3(c)$ at $\{1/3, 1/2, 1\}$, the two chords $\varphi_3^{\mathrm{conv}}(c) = \max\{2\ln 2(1-c),\, \ln 3 - 6\ln(3/2)(c - 1/3)\}$ form a valid **lower convex envelope** satisfying $H(q_i) \ge \varphi_3(C_i) \ge \varphi_3^{\mathrm{conv}}(C_i) \ge -\ln C_i$ (verified to `-2.22e-16` and on 200k Dirichlet draws). **However,** $\varphi_3^{\mathrm{conv}}$ discards **41%–82%** of `R_\varphi`'s concave-arch gain over $-\ln c$ (and **100%** at $c = 1/2$).
5. **Kill Table Verdict (`6` mechanisms):**
   - **`KILLED` (1):** `T1-3` (`R12` + `Q_H` JSR blueprint — duplicate of Round-7 door + non-constructive + vaporware `FS-3`).
   - **`WOUNDED` (3):** `T1-1` (drops `G_2`, conflates $\eta=0$ with $\Phi(\eta)>0$, classical relaxation), `T1-2` (primary `s_d` test already half-answered & omits `lam_row`), `T2-3` (`B_0`-shell bound is redundant, Rényi-2 hits trivial $\vartheta^{-n}$ under LP/DNN, Fannes–Audenaert blows up exponentially for any fixed $\eta > 0$).
   - **`SURVIVES ADVERSARIAL SCREEN` (2):** `T2-1` (valid algebra, zero prior art, fast falsifier — though high risk of numeric death on `n=12`) and `T2-2` (repairs `T1-1`/`T1-2` by retaining `lam_row` + `G_2`, sharp binary `S2` tests on `Circ45/47` and $Q_H$).

---

## 1. Direct Adjudication of T1 vs. T2 Disagreements & Errata

### 1.1 `Alpha-Audit`'s `0.591009 * vartheta(C_7)^d` Lift vs. `exp206`'s Active Core
Checking Chair T1's Headline #2 directly against [`chunk1/alpha_audit/script.py`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py) and [`REPORT.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/REPORT.md):

| Check | Chair T1 Claim | Chair T2 Claim | Direct Independent Verification (Chair A1) | Winner |
|---|---|---|---|---|
| `M_a >= 0` & `G_1 >= 0` on `s_d` | Holds for all $d \ge 1$ | Holds for all $d \ge 1$ | Confirmed: `eig_min(Ma) = +9.18e-3`, `eig_min(G1) = +1.34e-4` at $d=2$ | Both |
| `lam_sum`: $\sum_W P = 1/N$ | Implied by `Alpha-Audit` | Fails raw (`k - \beta` vs `k - 1`), holds after rescaling $P = \frac{s_d}{N(\vartheta^d - 1)}$ | Confirmed: `sum(p_u)/x_0 = \beta(\vartheta^d - 1) = k - \beta > k - 1` (deficit `1 - \beta = 0.408991`); exact after rescaling | **T2** |
| **`lam_row`**: $\sum_{v \in W \setminus N[u]} T(u,v) = P(u)$ | **Not checked**; claimed `Alpha-Audit` bounds *entire active core* `(Z_a, Y_1, lam_sum, lam_row)` | **Fails:** `[5.1976, 5.3680]` vs `k-2 = 4.5052` (+15–19%) at $d=2$ | **Confirmed verbatim** at $d=2$ (`[5.197558, 5.367999]` vs `4.505187`), $d=1$ (`[0.713792, 0.801938]` vs `-0.039229`), and $d=3$ (`[20.157142, 20.486711]` vs `19.582045`). **See exact all-$d$ law below.** | **T2** |
| **`M_b = (1/N)I - P_mat >= 0`** | Flagged open | **Proved `>= 0` for all $d \ge 1$** (rescaled) | **Confirmed valid proof:** $\lambda_\chi(M_b) = \frac{1}{N}(1 - \frac{\hat s_d(\chi)-1}{\vartheta^d-1}) \ge \frac{1}{N}(1 - \frac{0.8411663963}{\vartheta^d-1}) \ge \frac{0.637063}{N} > 0$ ($\lambda_0(M_b) = 0$). Numerically `-8.21e-17` ($d=1$), `-1.00e-41` ($d=2$). | **T2** |
| **`G_2 = D - T >= 0`** | Flagged open | **Fails at $d=2$:** `-3.552935e-3` | **Confirmed verbatim:** `min_eig(G2_aa) = -3.552935e-3` (`-9.234919e-5` under rescaled `P_res`). | **T2** |
| **`G_3, G_4 >= 0`** | Flagged as sole open residual | Strictly positive at $d=2$ (`+0.369811`, `+0.103885`) | **Confirmed verbatim:** `G3_aa = +3.698108e-1`, `G4_aa = +1.038847e-1` (`G3 = +1.102e-2`, `G4 = +4.112e-3` rescaled). | **T2** |

**New Exact All-$d$ `lam_row` Residual Law (missed by both T1 and T2):**  
Since $s_d(x) = \delta_0(x) + \alpha_1^d(1 - \prod_j g_1(x_j))$ with $\sum_{x\in\mathbb{Z}_7} g_1(x) = 1/\alpha_1$ and $s_d|_{N(0)} = 0$, expanding $(s_d * s_d)(u)$ for any $u \in W$ yields the **exact** identity (verified to `6.66e-16` at $d=1$, `2.67e-15` at $d=2$, `5.33e-14` at $d=3$):
$$\frac{1}{p_u}\sum_{v \in W \setminus N[u]} q(0,u,v) \;=\; (k - 2) \;+\; 2(1 - \beta) \;+\; \beta\,\alpha_1^d \prod_{j=1}^d (g_1 * g_1)(u_j),$$
where $\alpha_1 (g_1 * g_1) = (1.933624,\; 0.158834,\; -0.109916,\; 0.039229,\; 0.039229,\; -0.109916,\; 0.158834)$. Because **`\alpha_1(g_1*g_1)(0) = 1.933624 > 1`**:
- On sparse orbits such as $u = (2, 0, \dots, 0)$, the **absolute** mismatch diverges exponentially (`d=4: +0.348`, `d=5: -0.090`, `d=6: -0.938`, `d=10: -23.729`, scaling as $-0.065 \cdot 1.9336^{d-1}$!).
- **Relative to $k = \beta \vartheta^d$**, it decays exponentially as $O((1.9336/3.3177)^d) = O(0.5828^d) \to 0$ (`d=2: +10.6..+13.3%` in raw $k$ units, `d=3: +2.66..+4.19%`, `d=4: +0.49..+1.38%`, `d=10: -0.025..+0.010%`).
- **Why this matters for `exp206`:** In `G_1 = D + (k-2)T`, the row-sum of $(k-2)\Delta T$ amplifies a relative mismatch $r(u)/P(u)$ by $(k-2)$ — giving $O(1.9336^d) P(u) \gg P(u)$. Thus `Alpha-Audit`'s `s_d` **cannot** be trivially repaired by an entrywise Gershgorin shift without violating `G_1 >= 0`, so **Seam `S2` remains genuinely open** (via `lam_row` and `G_2`, not just `G_3, G_4`).

### 1.2 Independent Verification of All Four Errata & Naming Catches
| Source | Catch | Independent Check | Status |
|---|---|---|---|
| **T1** | [`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) L61 reverses $Q_H$ implication | Read L61: claims *"Any sub-$\vartheta(Q_H)$ multiplicative bound kills $\Theta(Q_H) = \vartheta(Q_H)$ (and proves $\Theta(C_7) < \vartheta(C_7)$!)"*. False: $\Theta(Q_H) \le \Theta(C_7)^3/7 \le \vartheta(Q_H)$ is strictly one-way (`= => =`). | **CONFIRMED** |
| **T1** | Bucket 49 [`README.md`](../../2026-12-21_quantum-alphaq-c7-exact-certs/README.md) L14 writes $\vartheta(C_7)^3 \approx 36.517347$ | True value: $\vartheta(C_7)^3 = \mathbf{36.517283269184}$ (off by `+6.4e-5`). | **CONFIRMED** |
| **T2** | Phase-97 fixed point `p* = 0.5260475418008436` equals $\frac{2u_1}{1+2u_1}$ | Direct Python: $u_1 = 0.5549581320873712 \implies \frac{2u_1}{1+2u_1} = \mathbf{0.5260475418008435}$. | **CONFIRMED** |
| **T2** | `Track M` naming collision | Read [`socratic_step19_blackboard/track_m/TRACK_M_REPORT.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md) L1–L111: it is Step 19's multi-frame union study (`G_710`, `G_712`, `alpha = 367 OPT`), **not** Seam `S6`'s mixed kernel $M_{d,k} = L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$. | **CONFIRMED** |

---

## 2. Hidden-Flaw Red-Team of `exp206` & `exp211`

### 2.1 Zero-Solver Proof That `exp206` ($d=2$) Is Strictly the 2-Block Core $(M_a, G_1, \lambda_{\mathrm{sum}}, \lambda_{\mathrm{row}})$
Direct exact-`Fraction` readout of [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json) (`k = 11, N = 49, m = 40`):
- **`Z_b`:** `tr = 70.8246`, `evals = [1.4454, 1.4454]`, **`||Z_b - eps*I||_F = 0.000000`**.
- **`Y_2`:** `tr = 57.8160`, `evals = [1.4454, 1.4454]`, **`||Y_2 - eps*I||_F = 0.000000`**.
- **`Y_3`:** `tr = 57.8160`, `evals = [1.4454, 1.4454]`, **`||Y_3 - eps*I||_F = 0.000000`**.
- **`Y_4`:** `tr = 57.8160`, `evals = [1.4447, 1.4462]`, **`||Y_4 - eps*I||_F = 0.002187`** (pure rounding residual from `res_t`).
- **Active core (`Z_a, Y_1, lam_sum, lam_row`):** `Y_1` has `tr = 95,486.68`, `offdiag_F = 31,874.00`, effective rank 11 (`11th = 1,129.85`, `12th = 178.60`); `||W_T||_F = 330,931.58`; `lam_sum = -4,504.5009`; `lam_row = [-50300.14, -14929.76, -44714.71, -13487.16, +13586.77, +20751.11, +13225.73]`; `Z_a` is flat at `eps = 1.4454` on the entire Lovász face `{(0,0), (0,3), (1,3), (2,2), (2,3)}` except `(3,3) = 3.1270`.
- **Ablation on the exact certificate itself:** Setting `Z_b = Y_2 = Y_3 = Y_4 = 0` and shifting `lam_sum -> lam_sum + eps` yields **`const = -4.775592`** (**4.78× more negative** than `-0.999853`!), `max |coeff_t(core)| = 0.005` (vs. `||W_T||_F = 330,931.58`, relative `1.5e-8`), and preserves `max(coeff_p) <= -1.316`. *(Note: `exp211` saved only a summary JSON, so we cannot verify whether `Z_b, Y_2, Y_3, Y_4` likewise vanish at $d=3$.)*

### 2.2 Does `exp206` / `exp211` Test ANY Genuinely Quantum Constraint Beyond Classical $\vartheta_3^{S_3}$?
**Brutal answer: NO commutator, NO degree-4 moment, NO Bell inequality — it is a pure *relaxation* of classical 3-point Terwilliger/Lasserre $\vartheta_3^{S_3}$.**
- Every classical independent set $I$ of size $k$ produces an exact feasible point $P(u) = \frac{|\{(x,y)\in I^2: y-x=u\}|}{Nk(k-1)} \ge 0$, $T(u,v) = \frac{|\{(x,y,z)\in I^3: y-x=u, z-x=v\}|}{Nk(k-1)(k-2)} \ge 0$.
- The *only* sense in which `exp206`/`exp211` is "quantum" is that $T(u,v)$ is **unconstrained in sign**, which makes the relaxation *valid* for synchronous tracial $k$-PVMs (passing the 24-cell $G_{24}$ with $\min T_{24} = -2.60\times 10^{-4}$). It does **not** exploit non-commutativity to cut deeper than classical $\vartheta_3^{S_3}$.
- **Exact hierarchy:** $\alpha(C_7^{\boxtimes d}) \le \vartheta_3^{S_3}(C_7^{\boxtimes d}) \le \alpha_{qc}^{\mathrm{NPA\text{-}2}}(C_7^{\boxtimes d}) \le \tilde\vartheta_{\mathrm{tr}}^{(M_a, G_1)}(C_7^{\boxtimes d}) \le \vartheta(C_7^{\boxtimes d})$.

### 2.3 Asymptotic Scaling Threat (`(3/7)^d` vs. `lam_row` Coupling)
1. **Empirical deficit ratios look eerily like `(3/7)^d`:**
   - `exp206 -> exp211` integer cutoffs: $\frac{1 - 35/\vartheta^3}{1 - 10/\vartheta^2} = \frac{0.04155}{0.09148} = \mathbf{0.4542}$ vs. $3/7 = \mathbf{0.4286}$.
   - Classical `Las 1.5` (`S32_3`): $d=2$: `10.2593` (`-6.79%`), $d=3$: `35.1273` (`-3.81%`), ratio `0.561`.
   - Classical `theta_3` (Bucket 44): $d=4$: `119.5367` (`-1.33%`), ratio from $d=3$ integer cutoff `0.321`.
   - *Important caveat:* `10` and `35` are **integer cutoffs**, not continuous SDP optima. The continuous optimum of `exp206` at $d=2$ could lie anywhere in `[10.2593, 11.00)`, and `exp211` at $d=3$ in `[35.1273, 36.00)`.
2. **Exact scaling of `k - 2` in `lam_row` and `G_2 = D - T >= 0`:**
   - In `exp206`'s active core, the sole coupling that prevents `Alpha-Audit`'s `0.591009 * vartheta^d` lift from killing `exp206` immediately is `lam_row`: $\sum_{v \in W \setminus N[u]} T(u,v) = P(u)$.
   - As proved in §1.1, on `Alpha-Audit`'s `s_d` lift the relative `lam_row` residual decays as `O(0.5828^d) -> 0`, **but** the absolute mismatch inside `G_1 = D + (k-2)T` blows up as `O(1.9336^d) P(u)`. Whether an $S_3$-symmetric perturbation of `s_d` absorbs that residual while keeping `G_1 >= 0` (and `G_2, G_3, G_4 >= 0`) is the **exact** remaining open question of Seam `S2`.
   - **Notice:** Because $\tilde\vartheta_{\mathrm{tr}}^{(M_a, G_1)} \ge \vartheta_3^{S_3}$, **if** classical $\vartheta_3^{S_3}(C_7^{\boxtimes d})/\vartheta(C_7)^d \to 1$ (Bucket 27/44, Seam `S5`), then `exp206`/`exp211` **automatically** collapses to $\vartheta(C_7)$ as well — **even with `lam_row`, `G_2`, `G_3`, `G_4` all active!**

---

## 3. Mechanism-by-Mechanism Kill Table (`T1-1..T2-3`)

All 6 mechanisms were queried with **both** `scripts/atlas_query.py --search` (`signed`, `Lasserre`, `Galois`, `entropy`, `uncertainty`, `Renyi`) AND `scripts/archive_search.py --all` (8 query bundles covering every underlying mathematical primitive).

| ID | Mechanism | Verdict | Exact Buckets & Prior-Art Hits | Calibration Quartet (`C_5`, `C_5^4`, `W32.3`, `G_27`, `P_6=3`, `H_8`) | Asymptotic Decay / Fatal Flaw |
|---|---|---|---|---|---|
| **`T1-1`** | Exact `u_1`-Face Signed-3-Point `G_1` Obstruction (`S1 × S2`) | **`WOUNDED`** *(fatal gap unless repaired)* | **Buckets 25, 27, 41, 44, 45, 49.** `atlas`: `Lasserre` (25, 27, S2), `signed` (01, 22, 28, 30). `archive`: `12_stages31-33.md` (`Las 1.5`), `exp206`/`exp211`, `01_T1`. | `C_5`, keyed-flat `C_5^4`: **PASS** ($\eta=0$ feasible). `G_27`: positive control ($k=9, \eta=0$ must fail). `W32.3/P_6/H_8`: N/A (face stability). | **Wounds:** (1) Drops `G_2 = D - T >= 0` even though `Alpha-Audit`'s `s_d` fails `G_2` at $d=2$; (2) strictly weaker than classical $\vartheta_3^{S_3}$ (zero commutators/degree-4), hence exposed to `(3/7)^d` decay if $\vartheta_3^{S_3}/\vartheta^d \to 1$; (3) conflates $\eta=0$ feasibility with $\Phi(\eta) > 0$. **Repair:** absorbed by `T2-2`. |
| **`T1-2`** | `Alpha-Audit`'s `s_d` Lift vs. `(M_b, G_2, G_3, G_4)` + `Circ45/47` & $Q_H$ | **`WOUNDED`** *(fatal gap unless repaired)* | **Buckets 27, 44, 49.** `atlas`: `Lasserre` (27, S2). `archive`: `chunk1/alpha_audit/REPORT.md`, `exp206`/`exp211`, `Q_H` hits. | `C_5`, `C_5^4`: **PASS**. `W32.3`: $\alpha_{qc}(\overline{C_7}) = 2 \le 2.1099$. `P_6 = 3`: **PASS**. `H_8`: $\ge \alpha(H_8)$. `G_27`: $\le 9$. | **Wounds:** Primary test (checking `M_b, G_2, G_3, G_4` on unmodified `s_d`) is **already obsolete**: `M_b >= 0` is proved all-$d$ (T2), `G_3, G_4 > 0` ($d=2$), `G_2 < 0` (`-3.55e-3`, $d=2$), and T1 **omitted `lam_row`**, which fails by `O(1.9336^d)` abs / `O(0.5828^d)` rel! Secondary test (`exp206` on `Circ45/47` & $Q_H$) is valid and worth keeping in `T2-2`. |
| **`T1-3`** | `R12` Two-Gadget Catalyst $\Phi_{1/2}(A\boxtimes B) > \Phi_{1/2}(A)\Phi_{1/2}(B)$ + `Q_H` JSR/$S$-adic Blueprint | **`KILLED`** *(duplicate / non-constructive)* | **Prior art: `BREAKTHROUGHS.md` §6.2 (`R11/R12`), `round7_derivation.md`, `FS-3` (`field-analysis-dynamics.md`).** `atlas`: `Galois` (hits R7–R12). `archive`: `R12 two-gadget Phi_1/2 Galois affinity`, `JSR S-adic NonPerronBarrier Q_H` (8 hits). | `C_5`, `G_27`: Galois-silent (trivial). `W32.3/P_6/H_8`: T1 caught its own `H_8` monotonicity error inline; `D(C_7) < 0` requires $D(C_7)+D(\overline{C_7}) \ge 0$. | **Fatal kills:** (1) **Non-constructive duplicate:** `R12` is already documented as Round 7's open door; even a witness $\Phi_{1/2}(A\boxtimes B) > \Phi_{1/2}(A)\Phi_{1/2}(B)$ **only refutes a sufficient obstruction** and builds zero relation/derivation/bound on $\Theta(C_7)$. (2) **Vaporware duplicate:** JSR/$S$-adic specifies **no** matrices $(M_0, M_1)$ and duplicates `FS-3`. (Only the `SYNTHESIS_PLAYBOOK.md` L61 erratum fix stands.) |
| **`T2-1`** | Piecewise-Linear Convex-Envelope `R_{\mathrm{conv}\text{-}J}` & Stay/Move–Chiral Identity | **`SURVIVES ADVERSARIAL SCREEN`** | **Bucket 45 (`R_J, R_2, R_full` collapse), Seam `S1`.** `atlas`: `entropy` (07, 36, 42, 45, S1). `archive`: `R_J OR phi_3 OR convex envelope OR Jensen collision` & `chiral stay move h2(alpha) R_varphi` — **zero prior hits** on $\varphi_3^{\mathrm{conv}}$ or stay/move–chiral identity. | `C_5`, keyed-flat `C_5^4`: **PASS** (exact `0.000000` on $5^m$ code laws). `G0`: separates codes (`0`) from uniform (`~0.70`/coord). `G_27`: positive control (`>= 0.2513` at codes). `W32.3/P_6/H_8`: N/A. | **Sign audit PASS** (details §3.1): $H(q_i) \ge \varphi_3(C_i) \ge \varphi_3^{\mathrm{conv}}(C_i) \ge -\ln C_i$ is **100% valid**. **High-risk numeric caveat:** discards **41%–82%** of `R_\varphi`'s gap over $-\ln c$ (and **100%** at $c=1/2$); `2^n` slope choices are exponential unless fixed; vanishes on $\vartheta^n$-codes; vulnerable to `{+1}`/`{-1,+1}` blind spot. Ultra-fast `< 5 s` test on saved `n=6, 12` witnesses. |
| **`T2-2`** | `lam_row`-Enforced Signed-$T$ + `u_1`-Face 3-Replica Hybrid (`S1 × S2`) | **`SURVIVES ADVERSARIAL SCREEN`** | **Buckets 25, 27, 41, 44, 45, 49.** `atlas`: `Lasserre`, `Renyi` (03, 36). `archive`: `exp206 exp211 lam_row G_2 complement localizer` & `alpha_qc 3-point Terwilliger Lasserre classical`. | `C_5`, `C_5^4`: **PASS**. `W32.3`: $\alpha_{qc}(\overline{C_7})=2 \le 2.1099$. `P_6 = 3`: **PASS**. `H_8`: $\ge \alpha(H_8)$. `G_27`: must refute $k=9, \eta=0$. | Cleanly upgrades `T1-1`/`T1-2` by retaining **`lam_row`** (`O(1.9336^d)` abs fail on `s_d`) and **`G_2`** (`-3.55e-3` fail on `s_d`). **Caveat:** still strictly weaker than classical $\vartheta_3^{S_3}$, so exposed to `(3/7)^d` decay if an $S_3$-symmetric perturbation fixes `lam_row` and `G_2`; Variant A tests $\eta=0$ only. Variant B on `Circ45/47` & $Q_H$ is high-signal and cheap. |
| **`T2-3`** | `B_0`-Shell-Conditioned Entropy / Uncertainty Dual for `Phi(eta)` | **`WOUNDED`** *(fatal gap unless repaired)* | **Buckets 09, 10, 45 (`SDPI`), `S31_1`, `2026-12-18_u1-renyi2-stability`.** `atlas`: `uncertainty` (S1), `Renyi` (03, 36). `archive`: `u1-renyi2-stability max-atom DNN lift` & `B_0 shell Hamming weight 0.7247 uncertainty`. | `C_5`, `C_5^4`: **PASS** ($\Phi_{2m}(\eta)=0$). `G0`: separates positive-conflict ghosts. `G_27`: valid finite control ($\eta < 0.2513$). `W32.3/P_6/H_8`: N/A. | **Three fatal wounds** (details §3.2): (1) shell inequalities are **strictly redundant** (implied by the single quadratic energy constraint); (2) at $\eta=0$, `max-atom LP` ($n=1..3$) and `DNN/Shor` ($n=1,2$) **already collapse to $\vartheta^{-n}$**, and `T2-3` proposes no independent non-DNN dual (only borrows `T2-2`); (3) Fannes–Audenaert $\ell_1$-distance **blows up exponentially** for any fixed $\eta > 0$! |

### 3.1 Dedicated Exact Sign Audit of `T2-1` (`R_{\mathrm{conv}\text{-}J}`)
We tested the exact inequality chain $H(q_i) \ge \varphi_3(C_i) \ge \varphi_3^{\mathrm{conv}}(C_i) \ge -\ln C_i$ directly:
- **Why $\varphi_3^{\mathrm{conv}}(c) \ge -\ln c$ is the *RIGHT* direction (NOT backwards!):** For $H(p) - L_n = \sum_i \mathbb{E}_q[H(q_i)] - n\Lambda_n \ln(1/s)$ to be *lower*-bounded, we need a function **below** $H(q_i)$ (and **below** $\varphi_3(C_i)$). Since $f(c) = -\ln c$ is **strictly convex** and lies **below** $\varphi_3(c)$ with equality at $c \in \{1/3, 1/2, 1\}$, the secant chords connecting $(1/3, \ln 3) - (1/2, \ln 2) - (1, 0)$ satisfy:
  $$-\ln c \;\le\; \varphi_3^{\mathrm{conv}}(c) \;\le\; \varphi_3(c) \;\le\; H(q_i) \qquad \forall\, c \in [1/3, 1],$$
  and because $\varphi_3^{\mathrm{conv}}$ is **convex**, Jensen applies in the **valid** direction: $\mathbb{E}_q[\varphi_3^{\mathrm{conv}}(C_i)] \ge \varphi_3^{\mathrm{conv}}(\mathbb{E}_q[C_i]) \ge -\ln \mathbb{E}_q[C_i]$!
- **Exact Python verification:**
  - `min(phi3(c) - phi3_conv(c)) = -2.22e-16` across 10,000 points on $[1/3, 1]$.
  - `min(phi3_conv(c) - (-ln c)) = +0.000000e+00` (exact contact at $\{1/3, 1/2, 1\}$).
  - `min_Dirichlet(H(q) - phi3_conv(C(q))) = +5.29e-6` over 200,000 random $\Delta_3$ draws.
  - Exact stay/move–chiral recovery $q_\pm = \frac{\alpha \pm \sqrt{2(C-(1-\alpha)^2)-\alpha^2}}{2}$ verified to machine precision.
- **Real weakness of `T2-1` (fraction of `R_\varphi - (-ln c)` gain discarded by `phi3_conv`):** `c=0.35`: **62.7%** lost; `c=0.45`: **76.2%** lost; `c=0.540958`: **41.0%** lost; `c=0.75`: **54.3%** lost; `c=0.90`: **67.2%** lost; `c=0.99`: **82.3%** lost (and **100%** lost at the V-cusp $c=1/2$). It is mathematically sound, just *much* weaker than `R_\varphi`.

### 3.2 Dedicated Kill Proof of `T2-3`'s `B_0`-Shell & Fannes–Audenaert Route
1. **Redundancy:** Because $\lambda_\xi(W_{u_1}^{\otimes n})/\lambda_0^n \ge (\lambda_2/\lambda_0)^{w(\xi)} = 2.801938^{-w(\xi)}$ for every $\xi \in B_0(n)\setminus\{0\}$, the constraint $\sum_{w(\xi)=w} |\hat{p}(\xi)|^2 \le (e^{n\eta}-1)\cdot 2.801938^w$ is **purely implied** by $\sum_{B_0\setminus\{0\}} \frac{\lambda_\xi}{\lambda_0^n}|\hat{p}(\xi)|^2 \le e^{n\eta}-1$.
2. **Existing Bucket 10 / `u1-renyi2-stability` wall:** [`2026-12-18_u1-renyi2-stability/README.md`](../../2026-12-18_u1-renyi2-stability/README.md) §2 already proved that at $\eta = 0$, **both** `max-atom LP` ($n=1,2,3$) and the `DNN/Shor` lift ($n=1,2$) of $\max \|p\|_2^2$ hit the trivial value $\vartheta^{-n}$ (`0.3014166094`, `0.0908519724`). `T2-3` introduces **no** new non-DNN cut of its own (it explicitly tells the reader to borrow `T2-2`).
3. **Exponential blow-up at fixed $\eta > 0$:** Typical $B_0(n) = \{0,\pm 1,\pm 2\}^n$ modes have Hamming weight $w = 0.8n$, where $(\lambda_0/\lambda_2)^{0.8} = \mathbf{2.280168} > \lambda_0 = \mathbf{2.109916}$. At $n=100, \eta=0.01$, the shell cap is `6.262e+35` vs. total Parseval energy $7^n \|p\|_2^2 \approx$ `7.258e+32` (863× larger than the *entire* vector!). Thus Fannes–Audenaert via `B_0`-shell energy yields $\delta_n = 1$ (completely vacuous) for every fixed $\eta > 0$.

---

## 4. Strongest Honest Steelman for $\Theta(C_7) = \vartheta(C_7)$

A disciplined red-team must treat $\Theta(C_7) = \vartheta(C_7)$ as a **live, serious null hypothesis** rather than an unthinkable defeat. Here is the strongest structural case for equality:

1. **The `0.05883` lower-bound deficit (`1.77%`) is *predicted* by `NonPerronBarrier.lean` + `R7/R8/R8'` even when $\Theta(C_7) = \vartheta(C_7)$:**
   - Unlike all known exact Shannon capacities ($C_3, C_5, C_9$, all Galois-silent), $\vartheta(C_7)$ is a non-Perron cubic root of $y^3 + 7y^2 - 49y + 49 = 0$ with positive real conjugate $\sigma(\vartheta_7) = \mathbf{1.27412668} \in (0, \vartheta_7)$ and dominant negative conjugate $\theta_3 = \mathbf{-11.59179389}$.
   - **No** single finite nonnegative transfer matrix, finite-state automaton, or periodic power code can hit $\vartheta(C_7)$ (`NonPerronBarrier.lean`, `proved (Lean)`). **No** finite set of VT $\vartheta$-tight relations can certify $\Theta(C_7) = \vartheta(C_7)$ (`R7/R8/R8'`, `proved (written)`).
   - Therefore, finding `C23` stuck at `3.25884` at $d=700$ is **weak evidence against equality** — it is literally what a genuinely aperiodic ($S$-adic / JSR) limit approaching $\vartheta(C_7)$ from below *must* look like (and even Galois-silent $C_9$ already forces 2D compressions of size $j \ge 3$!).
2. **Fifty consecutive upper-bound families hit $\vartheta(C_7)$ — repeatedly with exact algebraic rigidity:**
   - Every finite linear positive-map cone collapses identically to $c \cdot \vartheta(G)$ (Bucket 39); every submodular dimension rank over any field, division ring, or $\mathrm{II}_1$ factor stops at $7/2 = 3.5$ (Bucket 16); every sub/super-PSD cone breaks ComplementDuality (Bucket 38).
   - On the `u_1`-face $\mathcal{P}_n$, degree-2 RLT-2+Shor saturates at $\Phi_d = 1$ for all $d \ge 4$ (Bucket 25); `w3+w5` is now **proved** collapsed in exact $\mathbb{Q}(\rho)$ for all $d \ge 4$ (`Alpha-Audit`); `R_full, R_J, R_2` collapsed on hitting planes (Bucket 45); and `R_\varphi/n` has already eroded from `0.05083` (`n=3`) to `0.04508` (`n=42`) — **5× below** the conjectured product floor `0.224005`.
   - In the quantum/moment hierarchy, fixed-level uncoupled SDPs decay as $(3/7)^d$ (Bucket 27), coupled $\vartheta_3^{S_3,+}$ is **proved** $\ge 0.591009\,\vartheta(C_7)^d$ for all $d \ge 1$ (`Alpha-Audit`), and `exp206` ($d=2$) reduces 100% to a classical relaxation whose integer-cutoff deficit drops `9.15% -> 4.16%` (ratio `0.454` vs. `3/7 = 0.429`).
   - Even abstract Vrana points are squeezed by $P_6 = 3$ and $H_8 = 3.301694$ into a `0.015973`-wide sliver `(3.301694, 3.317667)`.
3. **`alpha(Q_H^2) = 21` does NOT refute equality — not even of $C_7$:**
   - $Q_H = C_7^{\boxtimes 3}/H$ inherits the positive conjugate $\sigma(\vartheta(Q_H)) = 0.2955 > 0$, so `R7/R8/R8'` apply to $Q_H$ too. Moreover, $H$-invariance cuts out a rigid sub-family of $C_7^{\boxtimes 3k}$ codes; even proving $\Theta(Q_H) < \vartheta(Q_H)$ does **not** imply $\Theta(C_7) < \vartheta(C_7)$.
4. **Honest bottom line for Chair T4 (Decision / Synthesis):** The surviving upper-bound mechanisms (`T2-1` and `T2-2`) deserve their `< 30 s` decisive tests precisely because they are **cheap binary falsifiers** — not because either has yet shown non-decaying separation from `C_5`-style compression or `(3/7)^d` conditioning. Until an upper bound survives **all-$d$** without decay, or a non-periodic construction pushes strictly past `3.25884`, **the burden of proof rests equally on both branches**.

---

## References Checked (Read-Only)
- [`01_T1_structural_algebraic.md`](01_T1_structural_algebraic.md) · [`02_T2_analytic_entropic.md`](02_T2_analytic_entropic.md)
- [`exp206_rationalize_alphaq_c7sq_10.py`](../../2026-12-21_quantum-alphaq-c7-exact-certs/exp206_rationalize_alphaq_c7sq_10.py) · [`exp211_rationalize_alphaq_c7cube_35.py`](../../2026-12-21_quantum-alphaq-c7-exact-certs/exp211_rationalize_alphaq_c7cube_35.py) · [`cert_alphaq_c7sq_eq_10_exact_Q.json`](../../2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json) · [`README.md`](../../2026-12-21_quantum-alphaq-c7-exact-certs/README.md)
- [`chunk1/alpha_audit/REPORT.md`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/REPORT.md) · [`chunk1/alpha_audit/script.py`](../../2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py)
- [`docs/SYNTHESIS_PLAYBOOK.md`](../../../docs/SYNTHESIS_PLAYBOOK.md) · [`docs/BREAKTHROUGHS.md`](../../../docs/BREAKTHROUGHS.md) §6.2 · [`2026-12-18_u1-renyi2-stability/README.md`](../../2026-12-18_u1-renyi2-stability/README.md) · [`track_m/TRACK_M_REPORT.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md) · [`round7_derivation.md`](../../../research/06_socratic_steps/socratic_step19_blackboard/blackboard/round7_derivation.md)
