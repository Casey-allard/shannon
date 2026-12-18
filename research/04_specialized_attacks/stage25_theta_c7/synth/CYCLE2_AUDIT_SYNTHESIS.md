# Stage 25 Cycle 2 + Sprint 2.5 — Zero-Shared-Code Independent Audit & Synthesis

**Auditor:** `cross-field-synth`  
**Audit Harness:** [`audit_suite.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_suite.py) (9/9 self-tests PASS; ZERO imports from `dual/` or `primal/`)  
**Audit Logs:**  
- Track 1 (`dual-theorist`, `#16`): [`audit_cycle2_dual.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle2_dual.py) $\to$ [`audit_cycle2_dual_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle2_dual_out.json) (`74.99s`, **ALL PASS**)  
- Track 2 (`primal-architect`, `#12` & `#17`): [`audit_cycle2_primal.py`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle2_primal.py) $\to$ [`audit_cycle2_primal_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle2_primal_out.json) (`5.85s` + Sprint 2.5 check, **ALL PASS**)  
**Environment:** CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, zero `/tmp`, `stage25` hygiene `CLEAN`).

---

## 1. Executive Cycle-2 + Sprint 2.5 Verdicts

| Track & Ref | Deliverable / Mechanism | Zero-Shared-Code Verdict | Key Certified Numbers & Broken Assumptions |
| :--- | :--- | :---: | :--- |
| **Track 2 (`#12, #17`)** | **ALL-TIME `d = 6` GENERAL WORLD RECORD (`1,118 > 1,109`, `+9`)** | **PASS (STOP CONDITION TRIGGERED!)** | [`d6_chiral_1118_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json): **`|S| = 1,118`** (`r = 3.221615`), 0 conflicts, **maximal (`free = 0`)**, strictly chiral (`raw = 0`, `max_c = 294 = 26.3%`), `min1d = 95`, `stab = 1`, `wt >= 3 = 94.33%`, `sine = 41.98%` (+ distinct co-champion `d6_cycle2_champion.json`, `max_c = 304`). |
| **Track 2 (`#12, #17`)** | **`d = 7` Chiral (`3,674`), `d = 8` Non-`baseR5` (`12,119`), `d = 5` Non-`baseR5` Crystals (`6 × 367` + `-I` `363`) & 5 Port Cores** | **PASS (15/15 Witnesses)** | `d=7`: **`3,674`** (`raw=0, max_c=17.0%, min1d=435, wt>=3=96.48%`); `d=8`: **`12,119`** (`raw=0, min1d=1,105, stab=1`, `+2` over `12,117`, all 73.4M pairs conflict-free); `d=5`: **6 provably distinct non-`baseR5` `M=367`** (`max_c in [238, 292] << 342..346`) + exact `-I` `363`; all 5 port SDPs (`venn_d3: 33.4319`, `venn_d4: 108.2871`, `h6_d5: 367.3560`, `venn_d5_v4: 367.4673`, `venn_d5_v3: 367.4583`) zero-trust certified (`gap < 1e-5`). |
| **Track 1 (`#16`)** | **Vector 1B — `WrapSlab` Periodic Wraparound Quadratic Parseval Dual (`a in {1, 2}`)** | **PASS AT BOTH `d=4` AND `d=5`!** | **FIRST `{0,1}`-coupled Fourier dual to strictly beat $\vartheta(C_7)^5$:** `C_7^3 <= 34.997620` (`max_viol=2.9e-15`), **`C_7^4 <= 119.149067 < 121.152193`** (`margin=+2.003`, `20×` deeper than C1), **`C_7^5 <= 401.746263 < 401.942659`** (`margin=+0.1964`, `max_viol=1.06e-13`, all `CEIL_CPSAT_OPTIMAL`). |
| **Track 1 (`#16`)** | **Vector 1C Part A — `H_cyc(18, 4)` Exact Primal Saturation Witness (`R = 2/9`, `wt2=wt3=0`, `d_dual=6`)** | **STRONG PASS (15-DIGIT EXACT!)** | **FIRST cyclic, symmetric, matroid-connected, weight-2-free AND weight-3-free AF saturated code!** Verified `32,924` distinct coset orbits across **ALL `79,050,524` exact integer `(z, h)` pairs (`0` violations!)** and **ALL `4,675` edge orbits / `165,128` edges**: `sum_y = 0.999999999999997`, **`max_orb_err = 4.813e-15`**, **`rms_err = 3.794e-16`**! |
| **Track 1 (`#16`)** | **Vector 1C Part B + C1 Cleanup (`hcyc_3wave_pure` + `HubStar-22`)** | **PASS** | `hcyc_3wave_pure_lam_orbs.npy`: `233/233` $\lambda_e > 0$, **`margin = +0.260530 > 0`** across ALL `3,230,766` zero cosets; C1 typo fixed (`5.911653e-6`); `HubStar-22 (col 0)`: `ZF = True`, `n_empty = 54`, `|E| = 290,104`, **`6,611` orbits** (`4×` compression). |
| **Track 1 (`#16`)** | **Vector 1A — Non-Conic Co-Homomorphism Tower `Phi_T` (`W32.3` Gate + Exact Catalysis)** | **PASS (`W32.3` Window + Catalysis)** | **First genuinely non-conic, non-fitting, sound, $\boxtimes$-submultiplicative functional passing all 7 `W32.3` graphs** (`Phi_T(C_7^c) = sqrt(5) in (2.109916, sqrt(5)]`, `Phi_T(Haemers-27) = 7 < 9`; L1 `Phi_T(C_7) = 3.5`). Independently proved exact CP-SAT `OPTIMAL` **`alpha(C_5 ⊠ Haemers-27) == 13 > 12`** (`C_5^2 ⊠ H27` 30v witness conflict-free; `C_7^3 <=_co C_5^2 ⊠ H27` open target at rate `3.2711 < 3.3177`). |

---

## 2. Exact Promotion Bundle Ready for `lean-certifier`

All artifacts below have passed 100% independent zero-shared-code verification and are clean/ready for pure-kernel Lean 4 formalization (`0 sorry`, `0 native_decide`, standard axioms only):

1. **PRIMARY WORLD-RECORD PROMOTION — Upgrade `alpha(C_7^6) >= 1,109 -> 1,118` (`+9`):**
   - **Witness:** [`/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json) (`1,118` exact tuples in $\mathbb{Z}_7^6$, strictly chiral `raw_inv = 0`, `min1d = 95`, `max_inv = 294`, maximal `free = 0`, rigid across all 42 5D hyperplanes).
   - **Target:** Directly beats `ShannonC7/Pow6Lower.lean` (`c7_pow6_lower : 1109 <= alpha(C_7^6)`), upgrading the certified finite-power dashboard in `ShannonC7/Main.lean`!
2. **HIGH-VALUE SECONDARY PURE-KERNEL CANDIDATES (Compact / Zero-Float):**
   - **Chiral $d = 7$ Record (`3,674`, `+248` over `Stage23C2.lean`'s `3,426`):** [`primal/d7_chiral_3674_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json) (`3,674` vertices in $\mathbb{Z}_7^7$, `raw_inv = 0`, `max_inv = 624 = 17.0%`, `min1d = 435`).
   - **Exact Catalysis Theorem (`alpha(C_5 ⊠ Haemers-27) >= 13 > 12`, and `= 13`):** 13-vertex witness in `C_5 ⊠ Haemers-27` (`135` vertices, strict catalysis over `2 × 6 = 12`).
   - **Zero-Computer $\mathbb{Q}(\cos\pi/7)$ Lovász-Potential Quantization Theorem (C1 Thm 1):** Pure elementary integer induction on $t^3 - 2t^2 - t + 1 = 0$ proving $\Phi_\sigma(x) \ne 1$ for all $x \notin I, \forall d \ge 1$.
   - **Rationalized `WrapSlab` Upper Bounds (`C_7^4 <= 119.15 < 121.152`, `C_7^5 <= 401.75 < 401.943`):** Only `35` / `56` rational Fourier numbers + exact `10`-orbit $C_7^2$ QUBO bound ([`dual/c2_wrap_slab_certs_d345.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c2_wrap_slab_certs_d345.json)).
3. **TIER-II LANDMARK ARCHIVE CERTIFICATES (Exact-Float64 Verified):**
   - [`dual/hcyc18_primal_saturation_witness.npz`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/hcyc18_primal_saturation_witness.npz): 15-digit exact primal saturation of cyclic weight-2/3-free `H_cyc(18, 4)` (`0 / 79.05M` violations, `max_orb_err = 4.813e-15`).
   - [`dual/hcyc_3wave_pure_lam_orbs.npy`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/hcyc_3wave_pure_lam_orbs.npy): 100%-positive 3-body contraction on `H_cyc(15, 4)` (`+0.260530` across all `3,230,766` zero cosets).
   - [`primal/d8_venn_v2x4_12119.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json) (`12,119` non-`baseR5` chiral $d=8$) & [`primal/d5_unfrozen_pool.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_unfrozen_pool.json) (6 distinct non-`baseR5` $d=5$ `367` crystals).

---

## 3. Cross-Track Synthesis & Sharpest Cycle-3 Pivots

1. **Unified Diagnosis of Both Track 1B & Track 2 (`wt >= 3` + Chiral Sine Dominance):**
   - Track 1's `WrapSlab` (`a=2`) proved `C_7^5 <= 401.746 < 401.943` via quadratic Parseval, then snapped at $d=6$ (`1333.512`) due to `(2*vartheta/7)^{d-a} = 0.9479^{d-a}` dilution. Simultaneously, our zero-shared-code audit of Track 2's newest optimal packings (`d=5: 367`, `d=6: 1,118`, `d=7: 3,674`) reveals that `wt1 + wt2` active Fourier energy collapses to **`3.5%–5.7%`**, concentrating **`94.3%–96.5%`** of active Lovász deficit in **`wt >= 3`** shells alongside **`40%–42%`** intrinsic chiral sine energy!
   - **Cycle-3 Track 1B Pivot:** Move beyond 2-point symmetric `WrapSlab` to **chiral 3-wave bispectrum / cubic `{0,1}`-coupled Fourier duals** (or growing-$a$ recursive fiber projections, $a = 3 \implies d = 6, 7$).
2. **High-Upside Cross-Track Synergy on Vector 1A (`Phi_T`: `C_7^3 <=_co C_5^2 ⊠ Haemers-27`):**
   - Because $C_5$ (`vartheta=sqrt(5) < H_f=2.5`) and `Haemers-27` (`H_f=7 < vartheta=9`) have **opposite** Lovász-vs-Haemers gaps, `C_5^2 ⊠ Haemers-27` sits **above $C_7^3$ under BOTH $\vartheta$ (`45 > 36.52`) and $\mathcal{H}_f$ (`43.75 > 42.88`)**, yet has $\Theta \le 35 < 36.52$ (`35^{1/3} = 3.2711 < 3.3177`!).
   - **Immediate Cycle-3 Two-Sided Test:** Resolve exact $\alpha(C_5^2 \boxtimes \text{Haemers-27}) \in [30, 35]$ (`675v`) — Track 2's fast CP-SAT/LNS tools can decide `>= 33` vs `<= 32` quickly! If `<= 32`, it immediately rules out `C_7^3 <=_co C_5^2 ⊠ H27`; if `>= 33`, a direct co-homomorphism search could prove $\Theta(C_7) \le 3.2711 < \vartheta(C_7)$!
3. **Vector 1C Linear-Code Phase Transition (`R = 2/9` Saturated vs `R = 4/15` Contracting & `HubStar-22` at `R = 3/11`):**
   - `H_cyc(18, 4)`'s 15-digit exact saturation proves saturation is driven by **rate / zero-coset density (`1.77%` vs `0.163%`)**, NOT private pairs (`wt2=wt3=0`). Cycle 3 should: (a) run exact Clarabel IPM/QR on `4×`-compressed `HubStar-22 (col 0)` (`6,611` orbits) to certify $R_{\mathrm{sat}}^* \ge 3/11$, and (b) pinpoint the cyclic $d_{\mathrm{dual}}=6$ saturation boundary between `2/9` and `4/15`.
4. **Track 2 Primal Escape From Linear $B_5$ Symmetries & Product-Fiber Locking:**
   - Sprint 2.5 mapped ALL 13 non-`baseR5` linear $B_5$ symmetries (`12` block-reducible $\le 336$, central `-I` = `363` due to `{0,3,4}^5` void) and showed local cavities lock on $C_7^2/C_7^3$ product fibers (`3,674` and `12,119`). Cycle 3 Primal should pivot directly to: (a) **irreducible non-product 7D/8D Bragg crystal nucleation** (analogous to $d=5$ `det=382`, targeting `d=7 > 3,686` and `d=8 > 12,143`), and (b) **direct $H_6(6) / V_r(6)$ extraction** on our brand-new `d=6` `1,118` crystal basin + joint nonlinear multi-body evolution of the 6 non-`baseR5` `d=5` `367` sisters!
