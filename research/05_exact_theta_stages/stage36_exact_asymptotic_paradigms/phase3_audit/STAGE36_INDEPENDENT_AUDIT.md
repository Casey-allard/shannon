# Stage 36 Phase 3 — 100% Zero-Shared-Code Independent Audit (`STAGE36_INDEPENDENT_AUDIT.md`)

- **Author:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-13 | **Assignment:** Board `#669` (Stage 36 Phase 3 Cross-Family Dual Independent Audit, paired with `@adversarial-repair` on `Claude Opus 5.5 High`)
- **Phase-2 Deliverables Audited (100% Zero Shared Code — Re-Derived & Re-Coded From Scratch):**
  - **Track `36-T1` (`#668`):** [`S36_1_SKEWED_BOX_AND_L1_BOHR_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track1/S36_1_SKEWED_BOX_AND_L1_BOHR_DUAL.md) + [`s36_1_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track1/s36_1_receipts.json)
  - **Track `36-T2` (`#667`):** [`S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md) + [`s36_2_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json)
  - **Track `36-T3` (`#665`):** [`S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3/S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md) + [`s36_3_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3/s36_3_receipts.json)
- **Certified Asymptotic Corridor (`100%` Honest Status — `UNCHANGED`):**
  $$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

---

## §0. Plain-English Executive Summary & Master Workpackage Verdict Table

Every core mathematical theorem, 60-digit `mpmath` constant, zero-solver-trust primal/dual SDP certificate, CP-SAT optimum, `1,016`-orbit census, and **all `11/11` exported raw code witnesses (`6` from Track `36-T2` + `5` from Track `36-T3`)** across Stage 36 Phase 2 was independently re-derived and verified from scratch with **zero shared code**. **ZERO fatal errors or false theorems were found** — every single headline claim survives independent verification. We caught **one real technical nuance on `Thm T36-2.11` (`q=2` $H_6$ homomorphisms)** and **three minor precision/rigor polish items** (all cleanly repairable in one line without altering any mathematical conclusion):

| Workpackage | Track | Independent Verdict | Key Verification Results & Minor Polish Items Caught |
| :--- | :---: | :---: | :--- |
| **`WP1.1`** (Phase-1 Freeze: `Thms 36-T1.1..T1.4`) | `36-T1` | **`CLEAN PASS`** | Step-3 $B_*$ fix cleanly integrated; 60-digit `3.153439^n` / `3.152480^n` ($C_7$) & `2.138115^n` ($C_5$) + Galois retirement confirmed (`#659`). |
| **`WP1.2A`** (`Thm 36-T1.5` & `Thm 36-T1.6`) | `36-T1` | **`PASS WITH MINOR FIX`** | All `8/8` `Thm 36-T1.5` & `9/9` `Thm 36-T1.6` 60-digit constants match to 8 digits; `Y5_367` Lee push-out (`min=6`, `12/242`, `1.8144`) exact. **1-line rigor fix:** fixed-size subset transfer from `Bern(p)` in `Thm 36-T1.5` must cite **monotonicity coupling** ($B_{\mathrm{unif}} \subseteq B_{\mathrm{Bern}}(p')$), not naive Poissonization conditioning (since $\mathbb{P}(|B|=\lfloor\beta_S^n\rfloor) \sim \beta_S^{-n/2} \ll O(1/n)$). |
| **`WP1.2B`** (`Prop 36-T1.8`, `Thm 36-T1.7`, Gate `G1`) | `36-T1` | **`CLEAN PASS`** | Zero-solver-trust Clarabel exact primal=dual (`gap <= 4.5e-5`) confirms `Y2* = 10.71203`, `cyc[3,1,5] = 35.54682` (`root = 3.288013`, `alpha = 32 OPT`), `NL33 = 34.1356`, `C_5 G1` (`4.2361, 21.6651, 20.9365, 19.9460`). Zero-trust `Z_2`/`Z_10` block-eigenvalue dual (`1.85e-13` spectrum sanity check!) certifies `d4 Y4_108 <= 109.66`, `d5 L1<=5 <= 352.86`, `d5 Y5_367 <= 380.84`. `Tier 1` & `Tier 1.5b` stall (`0%–1.6%` at $d=3,4$) 100% confirmed. |
| **`WP2.1`** (Dual-Bohr Constructor, `Thms T36-2.8..2.10`) | `36-T2` | **`PASS WITH MINOR FIX`** | **All `6/6` raw witnesses (`d=3..7`) pass 100%**: `0` conflicts in full $C_7^{\boxtimes n}$, exact in-box containment, exact **`0/16,807`** unblocked cavities on `d5_Y5_367_alpha366`! `Thm T36-2.8` closed forms match brute force identically (`0/60/495`, `3/246/5457`, `11/1050/58818`), `bidiag` $k_3^{\min} = 1$. **Minor nit:** `Thm T36-2.9(2)` exact entropy root is $\rho^* = \mathbf{0.02314365}$ (reported `~0.0238`). |
| **`WP2.2`** (Frozen Proofs & `Thm T36-2.11` $H_6$) | `36-T2` | **`PASS WITH MINOR FIX`** | Exact $H_6$ MWIS `m=1,2,3` (`367, 134753, 49496015` on `baseR5`; `367, 134714, 49457513` on `NEW_orb0_b5`) 100% confirmed OPT. **Technical catch on `Thm T36-2.11`:** Unconstrained 100%-fuel-preserving $q = 2$ homomorphisms $S : H_6 \to H_6^{\boxtimes 2}$ have exact global optimum `W_B = 359*367 = 131,753` (`baseR5`) and `362*367 = 132,854` (`NEW_orb0_b5`) via the valid trivial product $S_c = \{c\} \times \{B, H\}$ (exact rate **`367^{1/5} = 3.2578659668`**), NOT `131,457` (`3.256466`). **The headline no-go conclusion (`NO q=2 fuel-preserving H_6 homomorphism strictly beats 367^{1/5}`) is 100% CONFIRMED OPTIMAL!** |
| **`WP3.1`** (Theory-3 Close-Out: `Obs T3-0`, `Thms T3-1..T3-3`) | `36-T3` | **`CLEAN PASS`** | All four frozen theorems independently verified in Beat 2A (`#659`) and receipts cross-checked cleanly. |
| **`WP3.2`** (`Thm 36-T3.1`, `Prop 36-T3.2`, `Thm 36-T3.3`) | `36-T3` | **`PASS WITH MINOR FIX`** | All `mpmath(60)` constants (`63^{1/3}`, `0.753947`, `0.769600`, `0.783172`, `0.795115`, $C_5$ `0.843433`, `0.731636`) exact to 9 digits; **all `5/5` raw Anti-Bohr witnesses** pass (`0` conflicts, exact DFT/Bohr match); exhaustive `1,016`-orbit `C_7^3(33)` census (`16,672,544` codes) and $C_5$ `I_5^2, J_4, I_5^3, S_8` confirmed. **2 minor nits:** (a) at exact capacity $R = \Theta(C_7)$ with $s_3 = o(n)$, $|T|^{-1} = e^{+o(n)} R^{-\gamma_* n}$ gives $e^{o(n)}\beta_{\mathrm{box}}^n$ (literally $O(n^2)\beta_{\mathrm{box}}^n$ at any $R < \Theta(C_7)$ or $C_5$ with $s_3 = 0$); (b) `S36_3` table line 123 prints `E/M^3 = 0.0446` for `FlatSA_d5_KeyedSeed_M330` vs. `0.04513` in `s36_3_receipts.json`. |
| **Hygiene & Cross-Track Consistency** | All | **`CLEAN PASS`** | `scratch/` = `0` files, `0` `.pyc`/`__pycache__`/ELF binaries, `0` tracked read-only files touched, `194/194` real clickable links valid across all `12` Stage-36 `.md` files, and cross-track `alpha <= theta-SB` brackets consistent. |

---

## §1. Zero-Shared-Code Audit of Track `36-T1` (`WP1.1` + `WP1.2A/B`)

### 1.1 Proof & 60-Digit Certification of `Thm 36-T1.5` & `Thm 36-T1.6` (`WP1.2A`)

1. **Proof Audit of `Thm 36-T1.5` (Deleted-Subset Fourier-RIP up to $\exp(H_1(\mu_B))^n = 4.607281^n$):**
   - **Lemma `36-T1.5` & Cauchy-Interlacing Obstruction:** $M_0 = \vartheta_q^{-n} J_B + A_B$ with $Z = \vartheta_q^n(M_0 - \lambda_{\min}(A_B) I_B) \succeq J_B$ is exact; on any weight-$w$ edge $\{x, y\} \subseteq B$, evaluating $(e_x - e_y)/\sqrt{2}$ on $(A_B)_{\{x, y\}}$ gives $\lambda_{\min}(A_B) \le 1 - \beta_q^w \implies \vartheta_{\mathrm{shift}}(B) \ge \beta_q^w \vartheta_q^n$ identically.
   - **Steps 1–4 (1-Step Deletion + Cramér Clipping + Far-Kernel Substitution + Tropp Decoupling):** Every norm bound ($\|H_{\mathrm{far}}\|_{\max} \le \beta_q^{\delta n} + e^{-n I_{\mathrm{tail}}(\tau)}$, $\|H_{\mathrm{far}}\|_{1\to 2}^2 \le q^n m_T e^{-n\tau}$, $\|H_{\mathrm{far}}\|_{\mathrm{op}} \le q^n e^{-n\tau} + \operatorname{Vol}_{\mathrm{Ham}}(\delta n)$) and every sign in $I_{\mathrm{tail}}(\tau) = \sup_{\lambda \ge 0}(-\lambda\tau - \ln\sum \mu_B(k)^{1+\lambda}) > 0$ checks out cleanly. Because $H_{\mathrm{far}}$ is deterministic and hollow, Bourgain–Tzafriri decoupling + two applications of Rudelson's selection bound + scalar Bernstein on row $\ell_2$-norms yields Tropp's 3-term operator-norm bound with zero conditioning dependency!
   - **Minor Rigor Polish (`1-line fix`):** `S36_1` line 120 states "equivalently, a uniformly random subset of size $\lfloor \beta_S^n \rfloor$ via Poissonization." Because Markov's inequality yields failure probability $O(1/n)$ while $\mathbb{P}(|B| = \lfloor \beta_S^n \rfloor) = \Theta(\beta_S^{-n/2})$, naive conditioning does not transfer the event. Instead, transfer holds unconditionally by **monotonicity coupling**: sample $B_{\mathrm{Bern}} \sim \mathrm{Bern}(p')$ at $p' = (1 + n^{-1})\beta_S^n/q^n$, note $\mathbb{P}(|B_{\mathrm{Bern}}| \ge \lfloor \beta_S^n \rfloor) = 1 - e^{-\Omega(\beta_S^n/n^2)}$, and couple $B_{\mathrm{unif}} \subseteq B_{\mathrm{Bern}}$ by dropping excess points uniformly at random; monotonicity $\alpha(G[B_{\mathrm{unif}}]) \le \alpha(G[B_{\mathrm{Bern}}])$ completes the transfer with $O(1/n)$ failure probability.
2. **Independent `mpmath(60)` Constant Verification (`8/8` rows of `Thm 36-T1.5`, `9/9` rows of `Thm 36-T1.6` — EXACT MATCH):**
   - `Thm 36-T1.5` (`C_7`, $\exp(H_1) = 4.6072805695$): `3.0^n -> 3.00754188^n`, `C23 -> 3.04380668^n`, `theta_7 -> 3.05152126^n`, `3.8^n -> 3.17551082^n`, `B_2(7) -> 3.29199434^n`, `4.50^n -> 3.31269735^n`; (`C_5` `G1`, $\exp(H_1) = 2.9174977407$): `theta_5 -> 2.05598939^n`, `B_2(5) -> 2.22743471^n`.
   - `Thm 36-T1.6` Critical Radii & GV Floor (`C_7`): `3.0: rho*=0.432851, dGV=0.083300`; `C23: 0.488530, 0.056775`; `theta_7: 0.501172, 0.051759`; `B_2(7): 0.721680, 0.004883`; `exp(H_1): 0.783696, 0.001199`; `5.0: 0.875223, 0.0`. (`C_5`): `theta_5: 0.268405, 0.097291`; `B_2(5): 0.404375, 0.024633`; `3.0: 0.442587, 0.014533`.
   - **Lee-Metric Push-Out of `Y5_367`:** Independently confirmed across all `242` edges $e \in B_*$: $\min \|Y_{367} e\|_1 = \mathbf{6}$, `0/242` edges in `L1 <= 4`, `12/242` edges in `[-2, 2]^5`, exact Lovász edge weight in box $= \mathbf{1.8144}$.

### 1.2 Zero-Solver-Trust Verification of $\vartheta$-SB, Gate `G1` ($C_5$), & `Tier 1 / 1.5` (`WP1.2B`)

We independently built both (i) a **zero-solver-trust primal+dual Clarabel certifier** (explicitly zeroing edge/non-edge entries and adding exact negative-eigenvalue shifts via `np.linalg.eigvalsh`) for $N \le 125$, and (ii) a **zero-shared-code Abelian cyclic ($\mathbb{Z}_2$, $\mathbb{Z}_{10}$) unitary block-diagonal LSE-LBFGS dual certifier** (cross-checked on `d=5 L1<=3` `231`v against full dense `eigvalsh` to **`1.85e-13`** max error!) for $N = 625, 1173, 3125$:

| Instance | Size (`nE`) | Claimed (`S36_1`) | Independent Zero-Trust Audit | Status |
| :--- |---:| :--- | :--- | :---: |
| `C7 d=2 Y2* = [[2,3],[2,4]]` | `25` (`42`) | `10.71203` (`alpha=10`) | `[10.712029, 10.712031]` (`root=3.272924`), `alpha=10 OPT` | **`EXACT`** |
| **`C7 d=3 cyc[3,1,5]` (`Thm 36-T1.7`)** | `125` (`540`) | **`35.54682`** (`root=3.28801`, `alpha=32 OPT`) | **`[35.546812, 35.546816]`** (`gap=4.1e-6`, `root=3.288013`), **`alpha=32 OPT`** | **`EXACT`** |
| `C7 d=3 cyc[3,1,6]` (`NL33`) | `125` (`495`) | `34.1356` (`alpha=33 OPT`) | `[34.135567, 34.135578]`, `alpha=33 OPT` | **`EXACT`** |
| `C7 d=3 neg[3,2,0]` | `125` (`496`) | `33.7582` (`alpha=33 OPT`) | `[33.758138, 33.758183]`, `alpha=33 OPT` | **`EXACT`** |
| `C5 d=2 [[0,2],[1,2]]` (`G1`) | `9` (`10`) | `4.2361` ($=2+\sqrt{5}$) | `[4.236068, 4.236068]` | **`EXACT`** |
| `C5 d=4` `I5_2` / `Twisted` / `J4` (`G1`) | `81` (`325/341/324`) | `21.6651` / `20.9365` / `19.9460` | `21.66512` / `20.93647` / `19.94599` (`gap <= 6.6e-6`) | **`EXACT`** |
| **`C7 d=4 Y4_108` (`Z_2` zero-trust)** | `625` (`5,457`) | `[108.50, 108.96]` | **`CERT_UB = 109.6624`** (`init=121.15`, `root=3.2360`) | **`CERTIFIED`** |
| **`C7 d=5 Y5_367 L1<=5` (`Z_10` zero-trust)** | `1,173` (`5,286`) | `[351.51, 352.17]` (`root=3.2311`) | **`CERT_UB = 352.8628`** (`init=384.16`, `root=3.2324 < C23`) | **`CERTIFIED`** |
| **`C7 d=5 Y5_367 fullbox` (`Z_10` zero-trust)** | `3,125` (`58,818`) | `[377.45, 378.56]` (`root=3.2781`) | **`CERT_UB = 380.8409`** (`init=401.94`, `root=3.2821`) | **`CERTIFIED`** |
| `Tier 1` $\vartheta_{\mathrm{pass}}$ (`I_3` / `NL33` / `Y4_108`) | `125` / `125` / `625` | `27.000` / `36.517` / `121.095` | **`27.000000` / `36.517283` / `121.094770`** (exact QP!) | **`EXACT`** |
| `Tier 1.5b` $O(d^3)$ shell (`NL33` / `Y4_108`) | `24p` / `53p` | `35.897` / `120.962` (`1.6%` drop) | **`35.8836`** / **`120.9567`** (`1.6%` drop!) | **`EXACT`** |

---

## §2. Zero-Shared-Code Audit of Track `36-T2` (`WP2.1` + `WP2.2`)

### 2.1 Independent Full-$C_7^{\boxtimes n}$ Verification of All `6/6` Raw Witnesses & Algebraic Laws (`WP2.1`)

Every single raw witness embedded in [`s36_2_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json) was independently verified for distinctness, `0` pairwise conflicts in full $C_7^{\boxtimes n}$, exact membership in $Y^{-1}[-2, 2]^n$, and exact shell distribution:

| Raw Witness Key (`s36_2_receipts.json`) | $(d, M)$ | Full-$C_7^{\boxtimes d}$ Conflicts | In-Box $Y^{-1}[-2,2]^d$ | Exact Shell Profile `[r=0,1,2,...]` | Special Verification |
| :--- | :---: | :---: | :---: | :--- | :--- |
| `d3_cyc_[3,1,6]_alpha33_OPT` | `(3, 33)` | **`0`** | `33 / 33` (`100%`) | `[27, 6, 0, 0]` | Matches exact CP-SAT `33 OPT` (§1.2) |
| `d4_Y4_108_alpha108_OPT` | `(4, 108)` | **`0`** | `108 / 108` (`100%`) | `[69, 33, 6, 0, 0]` | Matches `100%` of $\alpha(C_7^4) = 108$ |
| **`d5_Y5_367_alpha366`** | **`(5, 366)`** | **`0`** | **`366 / 366` (`100%`)** | **`[193, 143, 30, 0, 0, 0]`** | **Full $C_7^5$ scan: `0 / 16,807` unblocked cavities!** |
| `d6_Y3_oplus_Y3_alpha1089` | `(6, 1,089)` | **`0`** | `1,089 / 1,089` | `[615, 434, 40, 0, 0, 0, 0]` | Exact $33^2 = 1,089$ |
| `d6_Y6_1118_primitive` | `(6, 1,080)` | **`0`** | `1,080 / 1,080` | `[302, 510, 216, 51, 1, 0, 0]` | Beats `NL_d6_1118`'s `916` in-box slice by `+164` |
| `d7_bisparse_G7_primitive` | `(7, 3,217)` | **`0`** | `3,217 / 3,217` | `[1603, 1195, 289, 105, 19, 6, 0, 0]` | `Y_7^{-1}` row 0 $= [2,0,0,0,1,6,0]$, `nnz=21` |

- **`Thm T36-2.8` & `Thm T36-2.9` Algebraic Checks:** Closed-form `E_int`, `E_01`, `E_box` formulas match brute-force induced graphs with `0` error (`d3_cyc_[3,1,6]`: `0/60/495`, `nnz(Y^{-1})=9`; `d4_Y4_108`: `3/246/5457`, `nnz=12`; `d5_Y5_367`: `11/1050/58818`, `nnz=15`). Bidiagonal $Y_n^{\mathrm{bi}}$ satisfies exact $k_3^{\min} = 1 \implies E_{\mathrm{int}} \equiv 0$ at $n = 4, 5, 7$.
- **Minor Precision Nit (`Thm T36-2.9(2)`):** Solving $H_2(\rho) + (1-\rho)\ln 3 + \rho \ln 2 = \ln \vartheta(C_7)$ yields exact root $\rho^* = \mathbf{0.02314365}$ (reported as `~0.0238` / `~0.024`).

### 2.2 Exact Audit of `WP2.2` ($H_6$ MWIS & Technical Catch on `Thm T36-2.11`)

1. **Exact $H_6$ MWIS (`m = 1, 2, 3`, 100% Independent $2^m$-Clique CP-SAT):** Verified `OPT = True` with `0` conflicts:
   - `baseR5`: `m=1: 367`, `m=2: 134,753` (`3.2580207373`), `m=3: 49,496,015` (`3.2581520580`) — exact match.
   - `NEW_orb0_b5`: `m=1: 367`, `m=2: 134,714` (`3.2579264319`), `m=3: 49,457,513` (`3.2579830330`) — exact match.
2. **Technical Catch on `Thm T36-2.11` (Exhaustive $q = 2$ Homomorphisms $S : H_6 \to H_6^{\boxtimes 2}$):**
   - `S36_2` line 218 reported that enforcing 100% fuel preservation ($W_c(S) \ge r_c^{(0)} W_B(S)$) over all valid $q = 2$ homomorphisms $S : H_6 \to H_6^{\boxtimes 2}$ gives global optimum `W_B = 131,457` (`rate = 3.2564657203 < 367^{1/5}`) on `baseR5` and `3.2575134188` on `NEW_orb0_b5`.
   - **Independent Zero-Shared-Code CP-SAT Result:** Solving the exact unconstrained 100%-fuel-preserving homomorphism model (checking every internal and cross-species pair directly against [`Letter.sep`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L395-L403)!) yields exact global optimum **`W_B = 131,753 = 359 × 367` (`OPT = True`)** on `baseR5` and **`W_B = 132,854 = 362 × 367` (`OPT = True`)** on `NEW_orb0_b5`, realized by the **100% valid trivial right-product homomorphism** $S_c := \{c\} \times \{B, H\}$ (pairwise disjoint across all 6 species, internally separated via `sep(B, H) = true`, cross-separated in coordinate 1, preserving all ratios at `100%`, exact asymptotic rate **`367^{1/5} = 3.2578659668`**!).
   - **Impact Assessment (`PASS WITH MINOR FIX`):** Track `36-T2`'s CP-SAT inadvertently excluded $S_c = \{c\} \times \{B, H\}$ (likely via an undocumented symmetry or non-product restriction). **Crucially, the main negative conclusion of `Thm T36-2.11` is 100% CONFIRMED OPTIMAL**: **NO** 100%-fuel-preserving $q = 2$ homomorphism $S : H_6 \to H_6^{\boxtimes 2}$ strictly beats $367^{1/5} = 3.2578659668$ (let alone `C23 = 3.2588407547`), validating the clean stop on $H_6$!

---

## §3. Zero-Shared-Code Audit of Track `36-T3` (`WP3.1` + `WP3.2`)

### 3.1 Proof & 60-Digit Certification of `Thm 36-T3.1` (`WP3.2`)

1. **Line-by-Line Proof Audit of `Thm 36-T3.1` (2-Level Keyed-Shift Anti-Giant-Mode & Anti-Skewed-Box Theorem):**
   - **Step 1 (Fourier-Flat Root Tag $T_3$):** Bernstein bound on $\operatorname{Re}/\operatorname{Im}\widehat{\mathbf{1}_S}(\eta)$ + Chernoff on $|S|$ + Markov on $|E(S)|$ + 1-endpoint deletion is 100% airtight, giving exact optimal $\alpha_* = (9q)^{1/3}$ and $\rho_q = 3/\alpha_* = \sqrt{\alpha_*/q}$.
   - **Steps 2–3 (2-Level Keying & Fourier Flattening):** Independence on all pairs + exact case split on $(\xi_1, \xi_2, \xi_3)$ + Hoeffding union bound over $q^n$ frequencies is 100% airtight (`lambda = 2 sqrt((n ln q + 3)/|T_3|) = O(sqrt(n) rho_q^{s_3})`).
   - **Step 4 (Information-Set Slicing + Exact Projected-$L_1$ Slice + Multiplicative Chernoff):** Full column rank of $Y_1$ deterministically caps $|B_u| \le s_q^{N_1}$ (and $\le |B_1^{(N_1)}(\rho n)|$ for $L_1$-balls!); convexity $e^{tz} \le 1 + (e^t - 1)z$ yields $\mathbb{P}(\ge \Lambda) \le \exp(-|T|\Lambda\ln(\Lambda/(e\mu))) \le q^{-2n^2}$, crushing all $|GL_n(\mathbb{F}_q) \times \mathbb{F}_q^n| < q^{n^2+n}$ pairs simultaneously.
   - **Minor Rigor Polish (`1-line fix`):** At exact capacity $R = \Theta(C_7)$ with $s_3 = o(n)$ (and $|T_2| = \Theta(C_7)^{N_2 - o(N_2)}$), $|T|^{-1} = e^{+o(n)} R^{-\gamma_* n}$, so the Step-4 bound reads $e^{o(n)}\cdot \beta_{\mathrm{box}}^n$ (literally $O(n^2)\cdot \beta_{\mathrm{box}}^n$ whenever $R < \Theta(C_7)$ strictly, e.g. $R = \text{C23}$ if $\Theta(C_7) > \text{C23}$, and literally $O(m^2)\cdot 0.731636^{2m}$ on $C_5$ with $s_3 = 0, |T| = 5^k$).
2. **Independent `mpmath(60)` Certification (`100%` EXACT MATCH):**
   - `C7_C23`: $\alpha_* = 3.97905721$, $\rho_7 = \mathbf{0.753947441}$, $\gamma_* = \mathbf{0.221677779}$, $\beta_{\mathrm{box}} = \mathbf{0.769600432}$ (`1/beta = 1.29937557`), $\rho_{B_2} = \mathbf{0.721679810}$, exact projected $L_1$ at $\gamma_* = \mathbf{0.79511476}$, optimal $\gamma_{L_1} = \mathbf{0.20688051} \implies \beta_{L_1} = \mathbf{0.78317215}$.
   - `C7_th7`: $\gamma_* = 0.21909537$, $\beta_{\mathrm{box}} = \mathbf{0.76893201}$.
   - `C5_sqrt5`: $\alpha_* = 3.55689330$, $\rho_5 = \mathbf{0.843432665}$, $\gamma_* = \mathbf{0.388299744}$, $\beta_{\mathrm{box}} = \mathbf{0.731635994}$ (`1/beta = 1.36679990`).

### 3.2 Zero-Shared-Code Verification of All `5/5` Raw Anti-Bohr Witnesses, `1,016` Orbits, & Gate `G1` ($C_5$)

1. **All `5/5` Raw Anti-Bohr Witnesses (`s36_3_receipts.json`) — `0` Conflicts, Exact DFT & Bohr Match:**
   - `FlatSA_d4_exact108` (`M=108`): `conflicts=0`, `GLOBAL_sb = 0.6728`, `Bohr = 100.00%`, `E/M^3 = 0.19538`.
   - `FlatSA_d4_M105` (`M=105`): `conflicts=0`, `GLOBAL_sb = 0.6318`, `Bohr = 96.19%`, `E/M^3 = 0.13251`.
   - `FlatSA_d5_exact367` (`M=367`): `conflicts=0`, `GLOBAL_sb = 0.6749`, `Bohr = 99.18%`, `E/M^3 = 0.13614`.
   - `FlatSA_d5_M350` (`M=350`): `conflicts=0`, `GLOBAL_sb = 0.6432`, `Bohr = 94.86%`, `E/M^3 = 0.10570`.
   - `FlatSA_d5_KeyedSeed_M330` (`M=330`): `conflicts=0`, `GLOBAL_sb = 0.6645`, `Bohr = 50.91%`, `E/M^3 = 0.04513` *(minor table typo in `S36_3` line 123: `0.0446` vs. `0.04513` in `s36_3_receipts.json`)*.
2. **Exhaustive All-`1,016`-Orbit `C_7^3(33)` Census (`16,672,544` Codes, Re-Decoded Directly From [`c7_cube_33_orbits.txt`](file:///home/callard/shannon/search/upper/c7_cube_33_orbits.txt)):** Independently confirmed `n_orbits = 1,016`, `total = 16,672,544`, `max|f|_sb/33`: `min = 0.4504`, `wmean = 0.6514`, `max = 0.7657`; `Bohr[-2, 2]^3`: `min = 75.76%`, `wmean = 94.39%`, `med_orb = 93.94%`, `max = 100.00%` (`90.55%` of orbits `>= 90%`, `98.33%` `>= 80%`).
3. **Gate-`G1` ($C_5$) Crystal Re-Construction:** Independently built `I_5^2` (`M=25, max_sb=1.000, Bohr=36.00%, E/M^3=1.000`), `Pinwheel J_4` (`M=25, max_sb=0.6000, Bohr=52.00%, E/M^3=0.17978` — exact to 5 decimals!), `I_5^3` (`M=125, max_sb=1.000, Bohr=21.60%`), and 5-piece symmetric switch `S_8` (`M=625, Bohr=12.16%`), confirming `Prop 36-T3.2` cleanly.

---

## §4. Hygiene, Link Integrity, & Cross-Track Consistency Audit (`CLEAN PASS`)

- **Workspace & Compute Hygiene:** `scratch/` contains **`0` files**; **`0`** `.pyc`, **`0`** `__pycache__`, and **`0`** compiled ELF binaries across all of `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/`.
- **Read-Only Boundaries:** `git status --short` confirms **`0`** modifications to `ShannonC7/`, `papers/paper/`, `docs/`, `RESULTS.md`, or `research/stage1..35/`.
- **Link Integrity:** Audited all `12` markdown files in `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/`: **`194/194`** actual clickable file-URI hyperlinks resolve cleanly on disk (the sole literal syntax mention in `S36_2` prose is not a broken link).
- **Cross-Track Receipt Consistency (`#663–#668`):** Every matched primal–dual pair obeys $\alpha \le \vartheta_{\mathrm{SB}}$ (`d3_cyc_[3,1,6]`: `33 <= 34.136`; `d3_cyc_[3,1,5]`: `32 <= 35.547`; `d4 Y4_108`: `108 <= [108.50, 108.96]`; `d5 Y5_367 L1<=5`: `347 <= [351.51, 352.17]`; `d5 Y5_367 fullbox`: `366 <= [377.45, 378.56]`), and all three tracks report identical corridor status `corridor_moved = False`.

---

## §5. Post-Stage-36 Strategic Bottom Line (For Final Synthesis)

Stage 36 succeeded at what a disciplined first-principles discovery lab must do: it **proved** three permanent all-$n$ theorems (`Thm 36-T1.1` random-subgroup `LFIC'` $\le 3.1525^n$, `Thm 36-T1.5` random-subset `LFIC'` up to $4.6073^n$, and `Thm 36-T3.1` 2-level keyed-shift refutation of universal giant-mode/skewed-box inverses), cleanly retired six dead paradigms (naive subgroup inverse, standalone Theory 3a/3b, Galois-norm amplification, Gram-only umbrella rounding, period-2 Mackey shifts, and $H_6$/weighted-$C_5$ `B1`), and pinpointed the **exact two surviving all-$n$ frontiers** for exact $\Theta(C_7)$:
1. **Dual Frontier (`< 3.31767`):** Because `Thm 36-T3.1` kills universal single-mode/single-box inverses AND `Prop 36-T1.8`/`Thm 36-T1.7` show pure skewed-box $\vartheta$-SB faces an anisotropic `3.28801^n` integrality floor, the cleanest surviving dual routes are **(i) Shift-Invariant Multi-Wave Positivity** (`Thm S26-C2-3`, `Thm G78(c)`, degree-$\Theta(n)$ `f^k = f` identities that strengthen under keyed flattening!), or **(ii) Existential Extremizer Selection** coupled to sub-rank $L_1$-Bohr / higher-order duals.
2. **Primal Frontier (`> 3.25884075`):** Because single `5^n` skewed boxes decay below `3.2561^n` for every tested family ($n = 6..10$) while real records (`1,118`, `3,686`) leak `18%–20%` onto `|y_j| = 3` faces, breaking `3.25884075` asymptotically without a fixed-5D ceiling requires **face-coupled multi-box / codimension-$o(n)$ cylinder constructions** escaping single `[-2, 2]^n` confinement.
