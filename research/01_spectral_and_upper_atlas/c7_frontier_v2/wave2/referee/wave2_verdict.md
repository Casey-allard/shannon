# Wave 2 Cross-Cutting Red-Team Audit & Hard Veto Verdict

**Auditor:** `@adversarial-referee`  
**Audit Artifacts:** [wave2_verdict.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/wave2_verdict.json), [referee_audit_kit_w2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/referee_audit_kit_w2.py), [run_plane_audit_w2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/run_plane_audit_w2.py)  
**Per-Plane Audit Logs:** [audit_w2_plane1.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/audit_w2_plane1.json), [audit_w2_plane2.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/audit_w2_plane2.json), [audit_w2_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/audit_w2_plane3.json), [audit_w2_plane4.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/audit_w2_plane4.json)

---

## 1. Executive Verdict Summary

- **Certified Baseline (Unchanged):**
  - $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`)
  - $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`)
  - $H_7$ ceiling: $3.258842722868$ (Wave 2 headroom target $> 3.258844$)
- **Breakthrough Escalation:** **`NONE`** — zero Option 2 witnesses exceeded $3.258839180620259$ (or finite frontiers `1,109 / 3,686 / 12,127`), and zero `G3`-sound upper bounds broke $3.317667207395$. **`@exact-verifier-lean` remains parked.**
- **Standalone Compute Hygiene (`10/10` PASS):** Every Wave 2 script (Phase A + Phase B across all 4 planes) was independently re-executed standalone under:
  ```bash
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>
  ```
  - **Exit `0`:** `10 / 10` scripts
  - **Python warnings (`-W error`):** `0`
  - **Bytecode pollution (`__pycache__` / `.pyc`):** `0` across all of `wave2/`
  - **Numerical reproducibility (`11` JSON artifacts):**
    - **`9 / 11` bitwise `0.000e+00`** on every mathematical field (all `3` Plane 4 JSONs, all `3` Plane 3 JSONs, Plane 1 `p1_phaseA_slack_and_l3.json` & `p1_h1_v2_results.json`, and Plane 2 fixed-iteration `p2_phaseB_results.json`).
    - **`2 / 11` wall-clock ADMM tolerance (`~1e-4..1e-2`):** `p2_phaseA_dual_and_s3.py` used a wall-clock `time_cap_s` (`1238` vs `1474` ADMM iterations on re-run, certifying an even tighter zero-solver-trust bracket `[33.960005, 34.155650]` vs `[33.954245, 34.201568]`), which shifted only the Plane-2-ingested fields of downstream `p1_h2_v2_results.json` by `~1e-4..1e-2`; all self-contained computations in both files reproduced identically. (Plane 2 already fixed this in Phase B by switching to 100% deterministic fixed-iteration loops.)
- **Gate & Seal Compliance:** **Zero hard vetoes** (`0` `MS-W1-1..6` touches, `0` `Rule #1` violations, `0` `S19-3` violations, `0` `LAZY-LP` violations, `0` unregularized finite-$d$ `G3` claims, `0` bare-$\vartheta$ Option 2 mirages). **All `4/4` Phase A handoffs were live-vetted (`#17`, `#19`, `#21`) and cleanly ingested across planes in Phase B** (including universal adoption of Referee `#17`'s exact branch-free torus winding fix in Planes 3 & 4 and `#21`'s $\vartheta'$ / `Rule #1` precision guards in Plane 1!).

---

## 2. Master Wave 2 Audited Scorecard

| Hyp ID | Plane | Scripts (Standalone Re-Run) | Standalone Runtimes | Exit / Warn | Math Repro | Verdict | Wave 3 Action |
|---|---|---|---:|:---:|:---:|---|---|
| **P1-H1.v2** | Plane 1 | [p1_phaseA_primitives.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_primitives.py), [p1_h1_v2_schrijver_and_asymptotic.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h1_v2_schrijver_and_asymptotic.py) | `224.65s`, `225.85s` | `0` / `0` | **`0.000e+00`** | **APPROVED** *(Tier II Partial Breakthrough: `5/5` closed `< TH7`)* | Mutate to `P1-H1.v3` (low-wt `G66(b)` bulk damping + subcode-quotiented `2q=12` `G26`) |
| **P1-H2.v2** | Plane 1 | [p1_phaseA_primitives.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_primitives.py), [p1_h2_v2_las2_coupled_zgal_l3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h2_v2_las2_coupled_zgal_l3.py) | `37.65s` | `0` / `0` | Self: `0.000e+00` *(P2-ingested `~1e-3`)* | **APPROVED** *(Tier II–III `Thm P1-H2.1/2.2`)* | Add `MS-W2-4,5`; mutate to joint `P1↔P2` `C_7^4/<(1,2,3,1)>` shift-quotient SOS |
| **P2-H2.v2** | Plane 2 | [p2_phaseA_dual_and_s3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseA_dual_and_s3.py), [p2_phaseB_coupled_las2_gap.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseB_coupled_las2_gap.py) | `91.84s`, `256.63s` | `0` / `0` | PhB: **`0.000e+00`** *(PhA wall-clock)* | **APPROVED** *(2 Precision Notes; `Thm P2-H2.3/2.4`)* | Add `MS-W2-2,3`; pivot BLAS SDP to `C_7^4` shift-quotient or `circ7m(2)` $\vartheta_+$ |
| **P3-H2.v2** | Plane 3 | [p3_phaseA_crt_and_bottlenecks.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_crt_and_bottlenecks.py), [p3_h2_v2_crt_e8_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h2_v2_crt_e8_spinor.py) | `39.55s`, `105.12s` | `0` / `0` | **`0.000e+00`** | **APPROVED** *(Tier II/III `Thm P3-W2.1/W2.2`)* | Add `MS-W2-6,7`; mutate to `K=32..64` Spinor-128 LNS from `esc_d8_spinor_odd_z14_12127` |
| **P3-H3.v2** | Plane 3 | [p3_phaseA_crt_and_bottlenecks.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_crt_and_bottlenecks.py), [p3_h3_v2_benders_wallcrossing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_h3_v2_benders_wallcrossing.py) | `440.75s` | `0` / `0` | **`0.000e+00`** | **APPROVED** *(Tier III `7/8` Disclination Law)* | Add `MS-W2-8`; joint `P3↔P4` multi-axis hub-star CP-SAT/MILP chamber cuts |
| **P4-H3.v2** | Plane 4 | [p4_phaseA_fano_cd8_and_unjam.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_fano_cd8_and_unjam.py), [p4_phaseB_cyclebreak_and_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_cyclebreak_and_spinor.py) | `135.40s`, `552.02s` | `0` / `0` | **`0.000e+00`** | **APPROVED** *(Tier II/III Foliation + `7/8` Law)* | Add `MS-W2-8`; joint `P3↔P4` multi-axis hub-star CP-SAT/MILP chamber cuts |
| **P4-H4.v1** | Plane 4 | [p4_phaseA_fano_cd8_and_unjam.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_fano_cd8_and_unjam.py), [p4_phaseB_cyclebreak_and_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_cyclebreak_and_spinor.py) | *(shared above)* | `0` / `0` | **`0.000e+00`** | **APPROVED (Part A RETIRED / Part B ESCALATE)** | **Retire Part A (`MS-W2-1`)**; escalate Part B Spinor-128 `circ7m(2)` as `P4-H4.v2` |

---

## 3. Surgical Precision & Ledger Hygiene Notes (For `@coordinator` Update of `THEORY_LEDGER.md`)

> [!NOTE]
> Zero false mathematical claims occurred in Wave 2 (zero mandatory retractions). The two precision clarifications below ensure exact theorem scopes in `THEORY_LEDGER.md` and Wave 3 reproducibility.

1. **`P2-H2.v2` (`Thm P2-H2.3` `wt <= 2` Dual UB Scope & Micro Rounding Note):**
   - **Exact Theorem Scope:** The `wt <= 1` dual impossibility (`C_7^3 wt<=1 >= 59.776061 >> 36.5173`, `C_5^3 wt<=1 >= 28.735231 >> 11.1803`) holds **unconditionally** for ANY standard `Las_2^+` dual $Z \succeq 0$ supported strictly on $\mathrm{wt}(\chi) \le 1$ with $\mathcal{A}^* Z \le -c$ (certified by an explicit $y_{\mathrm{cert}} \ge 0$ with $M_2(\chi; y_{\mathrm{cert}}) \succeq 10^{-10} I$ for all $\mathrm{wt}(\chi) \le 1$). Meanwhile, `eval_dual_wt_k`'s `sum(max(0, AZ[1:]))` penalty relies on the principal-minor box inequalities $0 \le y_o \le y_1$ (which hold automatically on every feasible point of **full** `Las_2^+(G)`!), so `35.764715` (`C_7^3`) and `10.521375` (`C_5^3`) rigorously certify upper bounds on **full `Las_2^+(C_p^3)`** using a `wt <= 2` PSD dual + trivial principal-minor bounds $0 \le y_o \le y_1$.
   - **Micro Discrepancy:** [plane2/report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/report.md#L115) writes `C_7^6` tensor baseline `1,154.381138` (`root = 3.238855`), whereas [p2_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/p2_phaseB_results.json) computes exact `33.976195^2 = 1,154.381841` (`root = 3.238856`).
2. **Wave 3 Determinism Standard (No Wall-Clock Stopping in Handoff Generators):**
   - `p2_phaseA_dual_and_s3.py` used a wall-clock `time_cap_s`, causing `1238` vs `1474` ADMM iterations on standalone re-run (which Plane 2 already fixed in Phase B with fixed-iteration loops) and introducing `~1e-4..1e-2` drift into Plane 1's downstream `p1_h2_v2_results.json` ingestion. In Wave 3, mandate **fixed iteration counts** (never wall-clock stopping) in all Phase A handoff scripts so cross-plane ingestion is `100%` bitwise `0.000e+00` reproducible.

---

## 4. Per-Plane Independent Audit Findings

### Plane 1 (`@theorist-linear-hom`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/report.md)
- **`P1-H1.v2` — APPROVED (Tier II Major Partial Breakthrough):**
  - Audited `exact_radix7_fft_sweep`, `exact_full_vertex_inverse_fft`, `NE_pool` filtering (ambient `max(lee) >= 2` verified non-edge, canonicalized mod $\pm 1$), `d_cert[K:] <= 0.0`, and Full-Zero-Coset + FFT-Valley proximal bundle (`< 100 MiB`).
  - **ALL `5/5` Cycle 36 open high-$d^*$ codes are now strictly closed `< TH7` zero-solver-trust** across ALL $7^9 = 40{,}353{,}607$ (`dim=9`) or $7^{10} = 282{,}475{,}249$ (`dim=10`) characters (`min_snd = +1.00e-10 >> imag <= 2.34e-15`, `0.000e+00` bitwise reproducible):
    - `RandAF_dense_n12_m3_1` (Lovász): `3.3173884984` (`gap = +2.787e-4`, `109x` W1)
    - `RandAF_dense_n12_m3_3` (Lovász): `3.3176666679` (`gap = +5.395e-7`, `159x` W1)
    - `RandAF_sparse_n14_m4_1` (Lovász, `282.5M`): `3.3169377865` (`gap = +7.294e-4`, `669x` W1)
    - **`RandAF_dense_n12_m3_2` (`G66(b)` $\vartheta'$ `M=440`):** $\alpha^{1/12} \le (\vartheta')^{1/12} \le 3.3176629557$ (`gap = +4.252e-6`, `378` active `b < 0`)
    - **`RandAF_dense_n12_m3_4` (`G66(b)` $\vartheta'$ `M=440`):** $\alpha^{1/12} \le (\vartheta')^{1/12} \le 3.3176667880$ (`gap = +4.194e-7`, `366` active `b < 0`)
  - Strictly respected `#21`'s $\vartheta'$ non-submultiplicativity guard; calibrated `C7^4[1^perp]` (`56.4285 -> 55.1049`) & `C5^4[(1,1,1,2)^perp]` (`G1` exact `0`); formalized 3-pillar asymptotic dichotomy (`W2-19` `0.202828 < 0.25`, `G26` `2q=12` `0.316709 < 1/3`, `G66(a)/(b)`).
- **`P1-H2.v2` — APPROVED (Tier II–III Structural Separation):**
  - Proved **`Thm P1-H2.1`** (2-pt Schrijver $f_1(a,b)^{\otimes k}$ + 1-pt line/tube/slab valid cuts stay locked at `1.000x` floor $\frac{1}{2}(\vartheta_7^k - s)$) and **`Thm P1-H2.2`** (`3-pt PSD` collapses back to `1.000x` floor at $C_7^3, s=33$ [`min B3_b1 = -0.00595 < 0`], while full 4-pt `Las_2^+` reaches `2.787x` on $C_7^2$ and `5.638x` on Plane 2's `C_7^3` primal).
  - Exact `G1 = 0` (`< 1e-11` on all 5 `C5^{2,4,6}` codes + `-2.60e-13` on `Full_Las2+(C_5^2, s=5)`), exact `C7^4_shift(105)` (`7.05x`), and explicit `#21` `Rule #1` distinction (`EA_b1/floor` & `D3_cub_L1` grow on $I_2^{\boxtimes k}$ while `B3_b1` & `Phi_zb0` decay).

### Plane 2 (`@theorist-multicopy-sdp`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane2/report.md)
- **`P2-H2.v2` — APPROVED (2 New Tier III Barriers + `4.87x` Tightened `C_7^3` Sandwich):**
  - Independently audited `eval_dual_upper_bound` (airtight via $M_2(y)\succeq 0, y\ge 0 \implies 0\le y_o \le y_1$), `S19-3` center-of-mass phase gauge reality (`max_imag_err = 5.13e-13`, `parseval = 5.5e-16`, `adj = 8.3e-15`), and the exact `36`-term factorized `b_0^{EXACT}` Gram formula on $C_7^{\boxtimes 6}$ (verified algebraically exact + brute-force `<= 2.84e-14` on $C_7^{\boxtimes 3}$).
  - Proved **`Thm P2-H2.3`** (`wt <= 1` dual impossibility `>= 59.7761` on $C_7^3$ / `>= 28.7352` on $C_5^3$; `wt <= 2` breaks `< TH^3` at `35.7647` / `10.5214`; full `33.976195 <= Las_2^+(C_7^3) <= 34.198212`, `4.87x` tighter than `Cor S66`, `W30.1` compliant) and **`Thm P2-H2.4`** (`d^*=3` CS threshold `0.944803 < 1` vs Pareto `tau > 1.5` & `P_A`-leakage wall leaving `97.6%–100.4%` of `b_0` Schur demand untouched across ALL `wt=1,2,3` on $C_7^6$).
  - Verified exact `406/406` Plane 1 orthogonality (`|cos(wt2+3)| <= 0.066`), Plane 4 `PG(2,2)` Steiner amplification (`22–43x`), exact `1161x1161` `C_7^4` `wt=2` first-break (`wt2_cross_1x1 = -7,090.2`), and Kronecker dual sign-flip `(-1.4653)^2 = +2.1472`. `p2_phaseB_results.json` reproduced `0.000e+00` bitwise.

### Plane 3 (`@geometer-e8-torus`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/report.md)
- **`P3-H2.v2` — APPROVED (100% Bitwise Reproducible `0.000e+00`, Zero-Float & Lean Quotient Verified):**
  - Verified `k=1` CRT Complement-Inversion Lemma and **`Thm P3-W2.1`** (`(4/3)^4 = 3.160x` to `(4/3)^8 = 9.989x` volume penalty) algebraically exact, and **`Thm P3-W2.2`** (Fiber-Shift Maximality Lock `Q_0 = 0`) airtight via `ContinuousTorusAndCatalytic.lean`'s `c7ProdTop_adj_imp_circ7m` spanning-subgraph theorem.
  - All witnesses verified zero-float via `referee_audit_kit_w2.verify_circ7m_witness_zero_float` (`u // 2^k mod 7` Lean quotient `0`-edge): pure algebraic `98` (`3.14635`) $\to$ `9,604` (`+2,379` over W1); irreducible `H16 (+) Z_7^2 = 3,136` (`4.56x` PhA); `triality_spinor_5x3_12111_Z14` (`12,111`, `rate=3.238900`, lossless 7D slice `3,531`, `+1,406` over W1); `32/32` CP-SAT associator-hotspot cavities proven optimal (`delta=0`) revealing a `5.5x` Spinor-128 mobility surge on `esc_d8_12127` (`2/14 -> 11/14`).
- **`P3-H3.v2` — APPROVED (100% Bitwise Reproducible `0.000e+00`, Full `LAZY-LP` Compliance):**
  - Adopted Referee `#17`'s exact winding-integer fix (`k = floor(raw / 3.5)`), scaled Howard MMC + lazy separation to full `N=12,128` (`5.26M` pairs in `17.4s`, `< 2 GiB`, `lazy_viol=0`), passed zero-cutoff `rak2.audit_torus_chamber_move` (`r_star_verified=True`) on all `7/7` cases across `d=6,7,8`, unlocked `L=11,W=3` (`21/22`) & `L=18,W=5` (`35/36`), and independently confirmed the **Conserved `7/8` Disclination & Lazy Avalanche Law** (`+530` lazy pairs on `d6_escaped`; hub stars `11189/12054` at `d=8`).

### Plane 4 (`@theorist-spectrum-dual`) — [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/report.md)
- **`P4-H3.v2` — APPROVED (100% Bitwise Reproducible `0.000e+00` Across All 3 JSONs):**
  - `0` LP-cone violations across `85,386 / 615,869 / 5,026,149` kissing pairs; discovered exact `32`-vertex transverse non-commuting zero-mode foliation at `d=7`; verified branch-free exact winding `m = floor(raw_unw/3.5)` (`#17` equivalent); exhaustive `40/40` 2-axis lookahead on `d6_core_1110_pk0` proved `7/8` disclination teleportation (`0/40` targets preserve `r_to=1.0`, triggering `345`/`603`/`9`-pair lazy avalanches); first `<250 MiB` global `N=12,128` Chamber LP (`lazy_clean=True`); `4/4` valid `N`-particle rerouted seeds `0`-edge `floor(2x) mod 7` verified. Strictly Option 2.
- **`P4-H4.v1` — APPROVED (Part A PERMANENTLY RETIRED `MS-W2-1`; Part B ESCALATE as `P4-H4.v2`):**
  - **Part A (`0/10` cleared `3.258844`):** Strictly enforced `MS-W1-1` via `rak2.pregate_separation_algebra` (`max_tri_viol <= 1.7e-11`, best `367^{1/5} = 3.257866`), cleanly retiring single-copy / 2-copy realized-block `H_Fano`/`H_CD8` quotient lifts.
  - **Part B (Escalate):** Quantified `2.71x` Spinor-128 raw contact surge at `d=8` (`9.5% -> 21.4%`, `22,988 -> 62,355`, `64/64` antipodal roots, `100.0%` cross-4D-half), exported top-8 odd spinor shifts to Plane 3, verified two zero-float Lean-quotient `circ7m(2)` prototypes (`11,664` and `12,127`), and delivered `S19-3` Fano/`PG(2,2)` $S_3$ weights to Plane 2.

---

## 5. Recommended Master Seal Additions (Wave 2: `MS-W2-1` through `MS-W2-8`)

1. **`MS-W2-1` (`P4-H4.v1` Part A):** Single-copy / 2-copy realized-block `H_Fano` & `H_CD8` separation-graph SDP lifts collapse under Level-1 $\vartheta_+$ to MWIS $\le 367^{1/5} = 3.257866$ (`0/10` cleared `3.258844`, `max_tri_viol <= 1.7e-11`). Permanently retire.
2. **`MS-W2-2` (`P2-H2.v2`, `Thm P2-H2.3`):** Constant-weight `wt <= 1`-only `Las_2^+` duals at $d \ge 3$ cannot beat $\vartheta^d$ (`C_7^3 wt<=1 >= 59.776 >> 36.517`, `C_5^3 wt<=1 >= 28.735 >> 11.180`). Permanently retire `wt <= 1`-only dual attempts.
3. **`MS-W2-3` (`P2-H2.v2`, `Thm P2-H2.4`):** Decoupled cumulant-only `g_3` swaps over fixed Lovász $P_A$ (`97.6%–100.4%` Schur demand trapped across `wt=1,2,3`), chiral 1D / 7-line Steiner `PG(2,2)` `W_3` lifts (`22–43x` amplification), and 2D convex-blend `y_Lov` lifts on $C_7^{\boxtimes 4}$ (`wt=2` first-break). Permanently retire.
4. **`MS-W2-4` (`P1-H2.v2`, `Thm P1-H2.1`):** 1-point valid binary-cut LPs (`1D` lines, `2x2x7` tubes, `2D` slabs) and 2-point Schrijver/Bochner (`Las_1`) collapse $L_1^{(\beta)}$ & $\mathcal{E}_A^{(\beta=1)}$ identically to `1.000x` floor $\frac{1}{2}(\vartheta_7^k - |I|)$ via explicit $f_1(a,b)^{\otimes k}$. Permanently retire.
5. **`MS-W2-5` (`P1-H2.v2`, `Thm P1-H2.2`):** 3-point PSD floor breaking on $Z_{\mathrm{Gal}}$ collapses back to `1.000x` floor at $k \ge 3$ (`C_7^3, s=33, min B3_b1 = -0.00595 < 0`), corroborating `MS-W1-3`. Permanently retire.
6. **`MS-W2-6` (`P3-H2.v2`, `Thm P3-W2.1`):** Large `[8,4,4]`-invariant linear CRT subgroups in $(\mathbb{Z}/14\mathbb{Z})^8$ (`|L_0| >= 1,372`) suffer exact `(4/3)^4 = 3.16x` to `(4/3)^8 = 9.99x` Complement-Inversion Volume Penalty (multi-coset packings plateau at `3,136`). Retire blind `H[8,4,4]`-invariant CRT lattice searches.
7. **`MS-W2-7` (`P3-H2.v2`, `Thm P3-W2.2` + `H2.4`):** 1-point augmentation on fiber-twisted maximal products (`Q_0 = 0` provably) and small-pocket (`K <= 16`) `circ7m(2)` CP-SAT hotspot cavity re-packing (`32/32` proven optimal `delta = 0`). Permanently retire.
8. **`MS-W2-8` (`P3-H3.v2` + `P4-H3.v2`):** Single-edge greedy Benders wall-crossing around $(N+1)$ over-packed torus chambers (`Conserved 7/8 Disclination & Lazy Avalanche Law`: `40/40` lookahead teleports `7/8` intact; hub-star peeling triggers `9`–`603`-pair lazy avalanches across `d=6,7,8`). Retire 1-edge greedy Benders; mutate to coupled multi-axis hub-star CP-SAT/MILP cuts.
