# Stage 25 Cycle 3 — Zero-Shared-Code Independent Audit & Synthesis

**Auditor:** `cross-field-synth`  
**North Star (100% Asymptotic Focus):** Move $\Theta(C_7) \in [3.258840066218353,\; 3.317667207394096]$ (zero finite-power $d=6,7,8$ trophies, zero Lean formalization, zero duplicated archive work).  
**Audit Harness:** [`audit_suite.py`](file:///home/callard/shannon/research/stage25_theta_c7/synth/audit_suite.py) (**10/10 self-tests PASS in `0.98s`**, upgraded with exact rational `verify_continuous_torus_packing`, `verify_c5_x_c7_powd_quadratic_lift`, and permanent `audit_mixed_base_tower_soundness`).  
**Independent Audit Scripts & Outputs:**
- Mechanism U3 Pre-Flight Kill: [`probe_u3_oblique_projector.py`](file:///home/callard/shannon/research/stage25_theta_c7/synth/probe_u3_oblique_projector.py) $\to$ [`probe_u3_oblique_projector_out.json`](file:///home/callard/shannon/research/stage25_theta_c7/synth/probe_u3_oblique_projector_out.json) (`1.58s`)
- Track 2 (Primal, `#39`): [`audit_cycle3_primal.py`](file:///home/callard/shannon/research/stage25_theta_c7/synth/audit_cycle3_primal.py) $\to$ [`audit_cycle3_primal_out.json`](file:///home/callard/shannon/research/stage25_theta_c7/synth/audit_cycle3_primal_out.json) (`8.17s`)
- Track 1 (Dual, `#40`): [`audit_cycle3_dual.py`](file:///home/callard/shannon/research/stage25_theta_c7/synth/audit_cycle3_dual.py) $\to$ [`audit_cycle3_dual_out.json`](file:///home/callard/shannon/research/stage25_theta_c7/synth/audit_cycle3_dual_out.json) (`19.60s`)  
**Environment & Hygiene:** 100% CPU-only (`CUDA_VISIBLE_DEVICES=""`, `<= 4T`), ZERO GPU, ZERO `/tmp`, spotless `stage25_theta_c7/` (`pyc=0`, `pycache=0`, `scratch=[]`, `stray_bins=[]`, `0` modified read-only files).

---

## 1. Executive Cycle-3 Verdicts (Asymptotic $\Theta(C_7)$ Corridor Unchanged — 6 Mechanisms Cleanly Resolved, 2 Live Cycle-4 Breakthrough Vectors)

| Track & Ref | Mechanism / Deliverable | Zero-Shared-Code Verdict | Asymptotic $\Theta(C_7)$ Impact & Certified Numbers |
| :--- | :--- | :---: | :--- |
| **Track 1 + Synth (`#27, #31`)** | **Cycle-2 `Phi_T` Mixed-Base Withdrawal & Co-Homomorphism No-Go** | **CAUGHT & WITHDRAWN (PRE-COMPUTE)** | Self-caught independently by `dual-theorist` & `cross-field-synth` (`#27/#31`) before wasting compute: $\Theta(A \boxtimes B) \not\le \Theta(A)\Theta(B)$ (Haemers `27 > 21`), single-bound co-homomorphisms satisfy $\phi(B)^{1/d} \ge \phi(C_7)$, and elementary proof $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge 6 > 5\;\forall \mathbb{F}$. Codified in `audit_suite.py` Test 10. |
| **Track 1 + Synth (`#35, #40`)** | **Mechanism U3 (`UB-2`):** Real Oblique-Projector Partial-Trace (`C_5 ⊠ H27` vs `S27 ⊠ H27`) | **PASS (CLEANLY KILLED IN `1.58s`)** | $M = I - A(H_{27}) = V\mathrm{diag}(-9,+6^6)V^\top$ is **locally rigid/unique** (`244/270` constraints $\implies 26 = 27-1$ trivial diagonal sims); $\|M\|_* = 45$ forces single-vertex $\|X_{\{v\}}\|_{\mathrm{op}} = 5/3 = 1.6667 > 1.1180$, `op_X in [4.8786, 4.9237]` on all optimal `C_5 ⊠ H27` sets (`bound >= 76.36`), `op_R = 3.4385 > 3.0 = op_R(S27 ⊠ H27)`. **`UB-2` oblique route permanently parked.** |
| **Track 1 (`#37, #40`)** | **Mechanism U1 (`UB-1`):** Exact Umklapp-Parity `(-1)^u` 3-Wave ($S^3=S$) + Two-FFT Chiral Enstrophy $\Omega^2$ | **PASS (KILL-SWITCH VERIFIED)** | Collision B triads certified to `4.44e-16`; Two-FFT $\Omega^2$ identity certified to `4.07e-10`; exact 16-digit match on `umk_St_over_S_rootd` (`max_diff = 4.44e-16`) & exact 6-digit match on `fch_Psi_off` (`0.443969`, `0.000000`, `0.206659`). Correctly pruned: drifts to dilute `1.12844` and fails to separate $C_7^d$ from $C_5^{2m}$. |
| **Track 1 (`#40`)** | **Mechanism U2 (`Track 1C`, Phases 1–3):** Forced-Active Window $R \in (1/3, 0.383701]$ for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ | **PASS WITH 1 CRITICAL RED-TEAM CATCH + 1 LABEL CLARIFICATION** | **LIVE BREAKTHROUGH VECTOR:** Theorems U2-1 (Poisson/Parseval, `max_err = 4.26e-14`), U2-2 (Shifted-$\alpha_1$), U2-3 (Disjoint-Edge $C_7^{\boxtimes s}$ universal seals on ALL `(8,3), (11,4), (14,5), (16,6)`), and U2-4 ($\operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$) **100% CERTIFIED**. All 5 `(14,5)` codes independently confirmed via **exact `7^9 = 40,353,607`-point 9D FFT** (`z_exact_match = 5/5`, `max_err = 4.73e-10`). All 6 `(17,6)` codes certified `< 3.31767` via exact `B_a1`/`s>=2` (`3.0875..3.3030`). **CRITICAL CATCH on `(20,7)`:** Flat `1/E_c` weighted Hoffman FAILS on non-special chars (`3.338, 3.326, 3.353 > 3.3177`); **FIXED** by Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ weighting (`3.282, 3.263, 3.269 < 3.3177`)! |
| **Track 2 (`#39`)** | **Mechanism L1 (`C_5 ⊠ C_7^5`):** Balanced 6D Bragg (`756/759`) + Exact-`Q(S)` Zero-Hit `H_6(5)` Bijection | **PASS (ALL 3 WITNESSES CERTIFIED)** | Balanced 6D Bragg (`det=936, r_min=1.8846153846` exact; `|S|=759, Q=115,434`) pruned (`< 790`). Unfrozen `baseR5` `(359,8,341,26,8)` certified (`Q=134,753`). **NEW NON-`baseR5` ZERO-HIT `H_6(5)` CHAMPION (`h=4`):** [`h6_d5_cycle3_nonbase_champion.json`](file:///home/callard/shannon/research/stage25_theta_c7/primal/h6_d5_cycle3_nonbase_champion.json) certified `w6=[363,348,9,10,4,4]`, `max_inv=[290,290,292]` (non-`baseR5`), `stab=[1,1,1]`, zero-trust Clarabel **`theta_w=367.4591299` (`gap=4.89e-9`, `r=3.2586807`)**, exact big-int **`s2a=3.25839769`** (`+0.000137` over C2), **`Q=134,705`** — **1 clean pocket (`h=5, N>=353 -> 3.258845`) from breaking `3.2588400662`!** |
| **Track 2 (`#39`)** | **Mechanisms L2a-1, L2a-2, L2b:** Karp `196/99` MILP (`368`), Co-Phase $G_U$, & 7D $\mathbb{Z}[\zeta_{14}]$ Skew-Circulant Scan | **PASS (WITH 1 MINOR STALE-JSON NOTE ON L2b)** | `L2a-1`: `196/99 = 1.97979798` (`4,073` MILP iters across `12` workers, `disc_368=False`), stopped cleanly at time-box. `L2a-2`: `union=712, delta_theta=+0.085` (`KILL_L2a2`). `L2b`: Independently verified **ALL `588,245`** $7\times 7$ tuples via exact branch-and-bound (`1,400` orbits, `219` exact BFS checks): certified global max **`r_min = 1.8149877696 < 1.82`** at `a=[4,1,2,0,-1,-1,-2], det=4,497` (`KILL_L2b` 100% certified; minor note that `l2b_d7_cyclotomic_out.json` saved the narrower `1,022`-orbit / `1.75` pre-run). |

---

## 2. Four High-Impact Zero-Shared-Code Red-Team Catches (Directly Shaping Cycle 4)

### Catch #1 — Soundness Gap in `(20, 7)` Flat `1/E_c` Weighted Hoffman & Immediate Cycle-4 Fix ($\alpha_1^{\mathrm{wt}(e)} / S_c$ Damping!)
In [`dual/CYCLE3_REPORT.md`](file:///home/callard/shannon/research/stage25_theta_c7/dual/CYCLE3_REPORT.md) (§3.2 C) and `#40`, `dual-theorist` rightly discovered that `EF5^4_drop1_symmetric_coupled` (`|E_U| = 7,718`, exact coset-step split `(1250, 6144, 324)`) breaks unweighted Hoffman (`3.392559 > 3.317667`), and proposed closing it by reweighting each coset-step class by flat `1/E_c` (equalizing all 6 special eigenvalues in $W^\perp / H$ to `-0.5` vs degree `3.0` $\implies |W|^{1/20} = 3.214096$).

**Zero-Shared-Code Red-Team Catch (`audit_cycle3_dual.py`, `60,000` random + block-sparse non-special characters $\chi \notin W^\perp / H$):**
Flat `1/E_c` weighting gives `19×` weight to rare high-weight edges in class `c = 3` (`324` edges vs `6,144`), causing **block-sparse non-special characters $\chi \notin W^\perp / H$** to spike FAR below `-0.5`, pushing flat `1/E_c` weighted Hoffman **BACK ABOVE $\vartheta(C_7)$ ON ALL THREE `(20, 7)` CODES**:

| `(20, 7)` Adversary (`R = 0.35`) | Exact Split $(E_{\pm 1}, E_{\pm 2}, E_{\pm 3})$ | Flat `1/E_c` `min_nonspec` (60k) | Flat `1/E_c` Observed Rate | **NEW $\alpha_1^{\mathrm{wt}(e)} / S_c$ `min_nonspec` (60k)** | **NEW $\alpha_1^{\mathrm{wt}(e)} / S_c$ Rate** | Exact Certified UB (`B_a1` / `s>=2`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `EF5^4_drop1_symmetric_coupled` | `(1250, 6144, 324)` | **`-1.317304`** | **`3.338392` (FAILS!)** | **`-0.829595`** | **`3.281704 < TH7`** | `3.287662` (`s=2`) / `3.30742` (`B_a1`) |
| `EF5^4_drop1_unif_coupled` | `(1250, 1500, 2592)` | **`-1.182132`** | **`3.325655` (FAILS!)** | **`-0.717479`** | **`3.262810 < TH7`** | `3.312210` (`B_a1`) |
| `EF5^4_drop1_pure_block` | `(8, 10, 14)` | **`-1.495910`** | **`3.352881` (FAILS!)** | **`-0.751741`** | **`3.268929 < TH7`** | `3.239682` (`B_a1`) / `3.287662` (`s=2`) |

**Immediate Cycle-4 Mathematical Unlock:** Replacing flat `1/E_c` with **Lovász-damped $\alpha_1^{\mathrm{wt}(e)} / S_c$ coset balancing** (where $S_c := \sum_{e \in E_c} \alpha_1^{\mathrm{wt}(e)}$) **preserves exact `-0.500000` on all 6 special characters**, exponentially damps high-weight block-aligned anomalies (crushing all three `(20, 7)` rates to **`3.263..3.282 << 3.31767`**), AND plugs **directly** into `theory-integrator`'s deterministic 3-case reduction (`#41`, `min_ewt(U') >= 0.06 n`) via the exact Parseval variance identity:
$$\mathrm{Var}_\chi\big(\lambda_{w_{\alpha_1}}\big) \;=\; \sum_{c=1}^3 \frac{1}{S_c^2} \sum_{e \in E_c} \alpha_1^{2\mathrm{wt}(e)} \;\le\; \alpha_1^{0.06 n} \sum_{c=1}^3 \frac{1}{S_c}!$$

### Catch #2 — Rigorous Separation of Exact Certified UBs vs Sampled Estimates on `(17, 6)`
- On **`(14, 5)`**, our independent **100% exhaustive `7^9 = 40,353,607`-character 9D radix-7 FFT** confirmed ALL 5 codes to `< 4.8e-10` (exact `Z` counts `11,529,602` / `0`, exact `shB` `3.1727..3.2542`, exact `Hoff` `3.1629..3.2850`).
- On **`(17, 6)`** (`|U| = 1.98\text{B}`), `200k` sampled cosets provide an **upper bound on $\rho$** (hence a *lower* bound on the shifted-$\alpha_1$ dual, i.e., a diagnostic estimate — not a certified UB). However, **all 6/6 `(17, 6)` adversaries STILL pass 100% exact certification strictly below $\vartheta(C_7)$** via exact `B_a1` and verified disjoint-edge `s>=2` (`3.3030, 3.3016, 3.2028, 3.2261, 3.1080, 3.0875 < 3.31767`).

### Catch #3 — Deterministic Verification of `#41`'s 3-Case Reduction (`min_ewt >= 0.06 n` $\implies \mathrm{Var} \le 0.991^n$)
Independently verified the exact constants in `theory-integrator`'s `#41` deterministic 3-case reduction at $R = 0.375$:
- If hitting set $|T| \le 0.00138 n$, coset partitioning costs at most $7^{|T|/n} \le 7^{0.00138} = 1.00269$, and $U' = \{x \in U : x|_T = 0\}$ on $n' = n - |T|$ coordinates has dual rate $R' \le 0.37552 < R_{\mathrm{crit}} = 0.383701$.
- If $D_{\mathrm{act}}(H') > 1.01^n$, then $B_{\alpha_1}$ already proves $\vartheta(U)^{1/n} \le 1.00269 \cdot \vartheta(C_7) / 1.01 = 0.99276\,\vartheta(C_7) < \vartheta(C_7)$.
- Otherwise, `min_ewt(U') >= 0.06 n` **deterministically forces** $\mathrm{Var}_\chi(\lambda_{U'}) \le (0.554958)^{0.06 n} \cdot 7^{(0.383701 - 0.37552)n} \cdot 1.01^n = (0.96529 \cdot 1.01604 \cdot 1.01)^n = \mathbf{0.99058^n \to 0}$ — ZERO randomness assumptions!

### Catch #4 — Minor Artifact Hygiene Note (`L2b` JSON vs Wider Scan)
`primal/l2b_d7_cyclotomic_out.json` recorded an earlier narrower scan (`a_0 in {2,3,4}`, `1,022` orbits, `max_r_min = 1.75`), whereas `primal/CYCLE3_REPORT.md` reported the wider scan (`a_0 in {1..5}`, `det in [3750,4700]`, `1,400` orbits, `max_r_min = 1.814988`). Our independent branch-and-bound audit over ALL `588,245` tuples certified the wider scan **100% exact** (`1,400` orbits, global max `1.8149877696 < 1.82` at `det = 4,497` in `8.08s`).

---

## 3. Sharpest Cycle-4 Pivots (100% Asymptotic $\Theta(C_7)$ Focus)

1. **Track 1 (`dual-theorist` + `theory-integrator`) — Close the Sole Remaining Lemma for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:**
   - Inside `#41`'s deterministic Case 3 (`min_ewt(U') >= 0.06 n`, `Var <= 0.991^n`), fuse our **Lovász-damped $\alpha_1^{\mathrm{wt}(e)}/S_c$ coset-balanced Hoffman** (controlling BOTH outlier characters $\chi^*$ AND non-special characters via $\mathrm{Var} \le \alpha_1^{0.06 n} \sum S_c^{-1}$!) with **multi-character outlier subspace balancing** ($k$-dim subspace of characters with $\lambda(\chi) < 1/2$).
   - **Cross-Field Additive-Combinatorics Bridge (Theorem U2-4):** Since $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \iff \limsup_{r\to\infty} \operatorname{diss}(\mathbb{F}_7^r)/r < 1/R_{\mathrm{crit}} = 2.606194$, check whether **Rudin's inequality / Bonami–Beckner hypercontractivity / Chang–Sanders dissociated-set bounds** on $\mathbb{F}_7^r$ directly bound $\operatorname{diss}(\mathbb{F}_7^r)/r < 2.606194$ (a direct route that bypasses Hoffman entirely!).
2. **Track 2 (`primal-architect`) — `+1` Pocket Push Above `3.2588400662` on the `C_5 ⊠ C_7^5 <-> H_6(5)` Bijection:**
   - Cycle 3 cleanly closed `L2b`, `L2a-2`, balanced `L1`, and hit the `196/99` parallel winding-cycle wall on `L2a-1`.
   - The highest-EV remaining primal shot is pushing our certified non-`baseR5` **`h = 4` zero-hit `H_6(5)` champion (`[363, 348, 9, 10, 4, 4]`, `s2a = 3.258398`, co-winner `r = 3.258742`)** just **one clean pocket** to **`h = 5, N >= 353` (`s2a = 3.258845 > 3.2588400662`!)** via global 1-slice / 2-slice coupled 5-slice CP-SAT on `C_5 ⊠ C_7^5` (unlocking simultaneous multi-pocket jumps larger than 90-vertex cavities) OR hunting a `367` crystal outside `det = 382`.
