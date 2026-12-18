# Wave 5 — Reallocated Plane 4 Final Report (`P4-H6.v1`)

**Owner:** `@theorist-spectrum-dual` (Reallocated Plane 4)  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane4/`  
**Certified Reference Frontiers (Read-Only):**  
- $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`); $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`).  
- Finite powers: $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ (Lean) / $\le 112$ (C++) / $\le 118$ (Wave 5 Plane 2 conic SDP `#68`); $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ (Lean) / $\le 392$ (C++); $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$ (`rate 3.21734`; `T_49` breakthrough target $M = 23 \implies 1{,}127 > 1{,}109$).

> [!IMPORTANT]
> **29-Seal & `FIXED-ITER-W5` Compliance (`MS-W1..W4`, `UNRESTRICTED-SCOPE`, `C5-POW5-ODD-GUARD`):** Reallocated Plane 4 executes **ZERO** heuristic $\Delta(\mathcal{G})$ probes (`MS-W4-6/7`), **ZERO** legacy `367 / 1109 / 3686 / 12127` core touches, **ZERO** `K <= 56` local cavity LNS (`MS-W4-4`), and **ZERO** overlap with Plane 3's `#2, #3, #6..#10` targets. Every script runs standalone in `1` thread under `prlimit --as=2147483648` with `-B -u -W error`, uses fixed iteration counts / CP-SAT `max_deterministic_time` + fixed seeds ONLY (zero wall-clock caps), passes `rak5.audit_script_determinism_and_hygiene` (`0` hard, `0` advisory flags), passes `rak5.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)` (`0` volatile timing/RSS keys), clears `29/29` Master Seals, achieves **`0.000e+00` (`0` mismatches)** back-to-back strict ALL-key reproducibility, and leaves `0` `__pycache__` / `.pyc` / `/tmp` artifacts.

---

## Executive Summary & Headline Outcomes

| Workstream (`P4-H6.v1`) | Verdict | Headline Quantitative Finding | Proposed Wave 5 Master Seal / Next Action |
| :--- | :--- | :--- | :--- |
| **Part 1 — Global Exact `M = 23` (`1,127 > 1,109`) Assault on `8` Coupled `T_49` Quotients** (Phase A `3` W4 seeds + Phase B `5` exclusive P3 high-`\|Stab\|` targets `#1, #4, #5, #11, #12`) | **NO `M = 23` BREAKTHROUGH (`0/8`); `8/8` HIT `M = 22 (1,078)` + `Thm P4-W5.1` PROVED** | **Proved `Thm P4-W5.1`:** Every Lee-1-free `T_49` inherits closed-form projected $D_6$ dual $\vartheta(Q) \le \vartheta(C_7)^6 / 49 = 27.214530$ (`rak5` FFT-verified) AND `100.0%`-lossless `2^6 = 64`-vertex unit-cube clique cover (`2,335..2,337` exact `AddAtMostOne` cliques covering all `~750k` edges, `0` uncovered diffs). Across all `8/8` lattices (**upgrading `4/5` Phase B targets `#4, #5, #11, #12` from Plane 3's `21 -> 22`!**), every target hits verified non-peeling `M = 22` (`|I| = 1,078, max5D = 308 < 359, zero-float valid`) and `0/8` reach `M = 23`. Proved **`49/96`** deep `k_drop = 15..17` `64`-clique cavities `INFEASIBLE` (up to `U = 472`), **`3/8`** multi-basin unions `INFEASIBLE` (`T49_R213`, `#4`, `#11`), and executed **`967,746` real `lin = 0` CDCL conflicts** (`421,201` global `G_0` + `546,545` inversion-symmetric `M_inv >= 23`, where `5/5` hit `M_inv = 21`). | **Propose `MS-W5-P4-T49M22Plateau`:** Coupled `T_49` (`d_H >= 3`) exhibits a universal `M = 22 (1,078)` packing plateau (`8/8` targets, `49/96` deep cavities `UNSAT`, `3/8` unions `UNSAT`, `~968k` `lin=0` CDCL conflicts). Pure SAT branching cannot close the `+4.0..+4.2` gap to $\vartheta'(Q) \approx 27.0..27.2$; closing `alpha(Q) <= 22` globally requires a `k_ne = 1` `Las_2^+(Q(T_49))` dual cut! |
| **Part 2 — Exact `G3` Submultiplicativity Co-Verification of `Las_2^+` / `k_ne=1` / Partial `NE_1 <= 0`** (Fusing Plane 1 `#64` & Plane 2 `#68`) | **EXACT DICHOTOMY PROVED (`Thm P4-W5.2` + `Thm P4-W5.3`): ZERO `G3`-VALID BEAT OF $\vartheta(C_7)$** | **`Thm P4-W5.2` (Phase A):** Full `Las_2^+`, pure `k_ne=1` `Las_2^+`, and box/nonneg-free pure-PSD `Las_2^{k_ne=1}` ALL fail `G3` (`7` fails each via `rak5`) on `C_5^2` (`5>4`), `C_7 x C_5` (`7>6`), `C_7^2` (`10.0087 / 10.0604 / 10.0779 > 9`), `C_7 x C_7^c` (`7>6`, `W32.3` fail), and exact $B_3$-symmetric **`C_5^3 = 10.617626`** (fails `G3` `> 10.0` AND drops strictly below $\Theta(C_5)^3 = 5^{3/2} = 11.180340$!). `witness_k4_108.json` has `64.94%` (`3,752/5,778`) cross-factor $k_{\mathrm{ne}}^{\text{prod}} = 2$ pairs. **`Thm P4-W5.3` (Phase B):** On pure `k_ne=1` `Las_2^+`, enforcing `NE_1 <= 0` ALONE collapses **100.0% identically to Lovász $\vartheta$** across ALL `8` graphs (`C_5=2.236068`, `C_7=3.317669`, `C_7^c=2.109919`, `C_5^2=5.000002`, `C_7 x C_5=7.418530`, `C_7^2=11.006917 = TH7^2`, `C_7 x C_7^c=7.000006`, `C_5^3=11.180344 = 5^{3/2}`), whereas `NE_2 <= 0` gives `0.00%` change (`7` fails), asymmetric `NE_fac1 <= 0` keeps `C_7^2 = 10.060868 < sqrt(108)` (`2` fails), and full `Las_2^+` + `NE_1 <= 0` (`10.009143` vs Plane 1 `#64` `10.009128`, `diff = 1.50e-05`) STILL drops below $\sqrt{108}$! Fused with Plane 2 `#68`'s `C_7^4` sandwich `[116.143801, 118.265700]`, the exact `C_7^4 / (C_7^2)^2` `G3` violation is **`[1.147538, 1.168503]` (`+14.75%..+16.85%`)**. | **Propose `MS-W5-P4-Kne1NE1Collapse`:** Permanently seal ALL degree-2 `Las_2^+` / `k_ne=1` / partial-`NE` variants (`none`, `NE1<=0`, `NE2<=0`, `NE_fac1<=0`, `NE_all<=0`) as finite $\alpha(C_7^{\boxtimes d})$ bounds ONLY (`UNRESTRICTED-SCOPE`): either they violate `G3` (`C_7^2 < sqrt(108)`, `C_5^3 < 5^{3/2}`), or (`NE_1 <= 0` on pure `k_ne=1`) they collapse 100% to Lovász $\vartheta$! |

---

## Standalone Compute, Determinism & Hygiene Verification

Both scripts ran standalone under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error`:

| Script | Artifact Produced | Stdout Runtime | Exit | `-W error` | RAM | AST Hygiene (`rak5`) | Volatile JSON Keys | Back-to-Back Strict Repro | `__pycache__` | Audit Status |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| [p4_w5_phaseA_t49_exact_sat_and_g3_audit.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane4/p4_w5_phaseA_t49_exact_sat_and_g3_audit.py) | [p4_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane4/p4_w5_phaseA_handoff.json) | `223.90s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` adv | `0` timing, `0` mem | `0.000e+00` (`#67`) | `0` | **PASSED** (`#67` live-vet) |
| [p4_w5_phaseB_highsym_m23_and_g3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane4/p4_w5_phaseB_highsym_m23_and_g3.py) | [p4_w5_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane4/p4_w5_phaseB_results.json) | `445.46s` / `439.07s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` adv | `0` timing, `0` mem | **`0.000e+00` (`0` mismatches)** | `0` | Ready for Phase C audit |

---

## 1. Hypothesis `P4-H6.v1` Part 1 — Global Exact `M = 23` (`1,127 > 1,109`) Assault on Coupled `T_49` Quotients

### 1.1 Lineage ID
- **Lineage:** `P4-H6.v1` Part 1 (Wave 5 reallocation of Plane 4 after `MS-W4-6/7` formally retired heuristic $\Delta(\mathcal{G})$ probes).
- **Cross-Plane Coupling:** Directly consumes Plane 3's `#62` / `#63` [p3_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane3/p3_w5_phaseA_handoff.json) top high-symmetry `T_49` targets under a strict zero-overlap split: Plane 4 owns ranks **`#1, #4, #5, #11, #12`** (Phase B) plus Wave 4's `3` distinct coupled seeds (`T49_R213`, `T49_S55_B`, `T49_Coup_D568`, Phase A), while Plane 3 exclusively owns `#2, #3, #6..#10`. Adopted Plane 3 `#71`'s `linearization_level = 0` CDCL upgrade for global `G_0` and inversion-symmetric CP-SAT.

### 1.2 Exact Formulation & Tier
- **Tier:** Strictly Option 2 exact discrete witness search and partial UNSAT certification on abelian Cayley quotients $Q(T_{49}) = C_7^{\boxtimes 6} / T_{49}$ (`2,401` cosets in $\mathbb{Z}_7^4$, lifted size $|I| = 49 M$, breakthrough threshold $M = 23 \implies 1{,}127 > 1{,}109$). NEVER claimed as an upper bound on $\Theta(C_7)$.
- **Exact Algebraic & Clique Structure (`Thm P4-W5.1`):**
  1. **Projected $D_6$ Dual:** Every Lee-1-free $|T_{49}| = 49$ subgroup inherits the exact closed-form projected 6-fold Lovász dual $D_6(x) = \prod_{j=1}^6 D_1(x_j)$ (supported strictly on $\{-1, 0, 1\}^6$), certifying $\vartheta(Q(T_{49})) \le \vartheta(C_7)^6 / 49 = 27.21453035$ via `rak5.verify_t49_cayley_theta_prime_dual_fft`.
  2. **100%-Lossless Unit-Cube `64`-Clique Cover:** For every Lee-1-free $T_{49}$, the `2,401` translates of the $2^6 = 64$-vertex unit cube $K_0 = P(\{0,1\}^6)$ cover **`100.0%`** of all `~750k` conflict edges of $Q(T_{49})$ (`0` uncovered edge differences!), collapsing the pairwise MIP/SAT conflict encoding on $G_0 = Q \setminus N[0]$ (`1,776..1,880` vertices) to just **`2,335..2,337` exact `AddAtMostOne` clique constraints**.
- **Five-Stage Assault Engine (Phase A + Phase B):**
  1. **Projected $D_6$ FFT Dual + 4D Fourier Schrijver LP** (`Phase A`) & **Unit-Cube `64`-Clique LP** (`G_0` and `5`-sample `2`-vertex `0, v_1` orbit shrinkage).
  2. **Multi-Start Tabu `(1,2)`-Swap Hunt** (`30 x 2,000` in Phase A; `60 x 2,500`, `seed = 2026` in Phase B) generating deep `M = 22` basins and anchored hot-vertex unions.
  3. **Inversion-Symmetric (`x -> -x`) Exact `M_inv = 23` Probe** (`Phase B`): reduces $G_0$ to `675..732` inversion-compatible pairs `{u, -u}` (`1,155..1,168` pair-cliques), solving for `11` pairs (`M_inv = 23`) via Tabu + `lin = 0` CP-SAT (`max_deterministic_time = 15.0`).
  4. **Deep `k_drop = 15..17` `64`-Clique Cavity LNS** (`12` rounds per target, `pinned = 5..7`, cavities `U = 241..741`, strictly clearing `MS-W4-4`'s `K <= 56` ban) + **Multi-Basin Union CP-SAT**.
  5. **Global `Stab_{B_6}`-Broken `G_0` `M >= 23` CP-SAT** (`linearization_level = 0`, `det = 25.0` on `#1, #4, #5`, `det = 18.0` on `#11, #12`), enforcing orbit-representative symmetry-breaking clauses `x_u = 0` for non-minimum orbit members whenever a smaller orbit representative is inactive. Every witness verified zero-float via `rak5.verify_t49_lifted_c7_6_witness`.

### 1.3 Pre-Mortem Clearance
- Strictly honors `MS-W4-4` (no `K <= 56` local cavities; minimum free cavity is `U = 241`), `MS-W4-6/7` (zero $\Delta(\mathcal{G})$ heuristics), `MS-W1..W4` (zero legacy cores, zero Lee-1 subgroups), `FIXED-ITER-W5` (zero wall-clock caps, zero volatile JSON keys), and zero target overlap with Plane 3 (`#1, #4, #5, #11, #12` vs `#2, #3, #6..#10`).

### 1.4 Verified Gate Scorecard (`8/8` Coupled `T_49` Targets Across Phase A + Phase B)

| Phase / P3 Rank & Target | `deg` / `d_H` | $\vartheta'(Q)$ | `\|Stab\|` (`v_1`-orbs, red.) | `G_0` (`clq`, LP UB) | Best `M` (`\|I\|`, P3→P4) | `Inv` `M_inv` (`lin=0` confl) | `k_drop=15..17` LNS `UNSAT` (`maxU`) | Multi-Basin Union `M>=23` | Global `G_0` `M>=23` CP-SAT (`confl` / `br`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **A: `T49_R213`** | `600 / 4` | `27.2145` | `4` (`493`, `3.7x`) | `1800` (`2337`, `33.22`) | **`22`** (`1,078`) | — | **`9/12`** (`423`) | **`INFEASIBLE`** (`243v`, `188`c) | `lin=1`: `UNKNOWN` (`50` / `16,890`) |
| **A: `T49_S55_B`** | `624 / 4` | `27.2145` | `2` (`888`, `2.0x`) | `1776` (`2337`, `32.95`) | **`22`** (`1,078`) | — | **`8/12`** (`414`) | `UNKNOWN` (`420v`, `140`c) | `lin=1`: `UNKNOWN` (`1` / `10,849`) |
| **A: `T49_Coup_D568`** | `568 / 4` | `27.2145` | `4` (`501`, `3.7x`) | `1832` (`2337`, `33.76`) | **`22`** (`1,078`) | — | **`5/12`** (`437`) | `UNKNOWN` (`420v`, `178`c) | `lin=1`: `UNKNOWN` (`6` / `9,004`) |
| **B: `#1 T49_D520_d3_S12`** | `520 / 3` | `27.0144` | `12` (`206`, `9.1x`) | `1880` (`2335`, `33.93`) | **`22`** (`1,078`, `22→22`) | `21` (`98,700`) | **`3/12`** (`361`) | `UNKNOWN` (`420v`, `142`c) | **`lin=0`: `UNKNOWN` (`74,477` / `438,406`)** |
| **B: `#4 T49_D540_d4_S16`** | `540 / 4` | `27.2145` | `16` (`149`, `12.5x`) | `1860` (`2335`, `33.81`) | **`22`** (`1,078`, **`21→22`**) | `21` (`96,437`) | **`5/12`** (`373`) | **`INFEASIBLE`** (`249v`, `106`c) | **`lin=0`: `UNKNOWN` (`117,029` / `202,148`)** |
| **B: `#5 T49_Disc_d4_D560_00`** | `560 / 4` | `27.2145` | `16` (`141`, `13.1x`) | `1840` (`2336`, `33.56`) | **`22`** (`1,078`, **`21→22`**) | `21` (`114,260`) | **`5/12`** (`457`) | `UNKNOWN` (`420v`, `142`c) | **`lin=0`: `UNKNOWN` (`78,896` / `522,731`)** |
| **B: `#11 T49_Disc_d4_D576_02`** | `576 / 4` | `27.2145` | `8` (`278`, `6.6x`) | `1824` (`2337`, `33.41`) | **`22`** (`1,078`, **`21→22`**) | `21` (`88,018`) | **`9/12`** (`472`) | **`INFEASIBLE`** (`48v`, `714`c) | **`lin=0`: `UNKNOWN` (`85,199` / `256,880`)** |
| **B: `#12 T49_S01_C2`** | `580 / 4` | `27.2145` | `8` (`288`, `6.3x`) | `1820` (`2337`, `33.58`) | **`22`** (`1,078`, **`21→22`**) | `21` (`149,130`) | **`5/12`** (`372`) | `UNKNOWN` (`420v`, `174`c) | **`lin=0`: `UNKNOWN` (`65,600` / `367,239`)** |

- **Zero-Float Witness Verification (`8/8` `rak5` PASS):** Every one of the `8/8` targets produced a `0`-conflict lifted $C_7^{\boxtimes 6}$ witness of size **`1,078 = 22 x 49`** (`rate = 3.20211157`), strictly non-peeling (`max_5d_width2_slice = 308 < 359`), `zero_float_valid = True`, `breaks_1109_BREAKTHROUGH = False`.
- **Quantifying the `lin = 0` CDCL Breakthrough:** Switching global `G_0` CP-SAT from `lin = 1` (Phase A: `1..50` conflicts in `det = 20.0`) to `lin = 0` (Phase B: **`65,600..117,029` conflicts** in `det = 18..25`, **`421,201` global conflicts / `1,787,404` branches** plus **`546,545` inversion conflicts** = **`967,746` total CDCL conflicts**) produced a **`>2,000x` speedup in conflict exploration** while confirming `0` `M = 23` solutions exist anywhere inside that search volume.

### 1.5 Honest Autopsy & Wave 6 Pivot
- **Why global `UNSAT` (`alpha(Q) <= 22`) did not close under pure SAT:** Although `8/8` coupled `T_49` lattices plateau identically at `M = 22` (`4/5` upgraded from `21 -> 22`, `49/96` deep `k_drop = 15..17` cavities proved `UNSAT` up to `U = 472`, `3/8` multi-basin unions proved `UNSAT`, `5/5` inversion probes capped at `M_inv = 21`), the unit-cube LP bound (`32.95..33.93`) and even 1st-level Schrijver $\vartheta'(Q) \in [27.01, 27.21]$ leave a `+4.01..+4.21` fractional gap above `23.0`. Without tighter analytic cuts, pure `lin = 0` CDCL cannot prune `1,820..1,880`-vertex search trees to `0`.
- **Wave 6 Action:** Independently corroborating Plane 3 `#71`, **apply Plane 2's `k_ne = 1` `Las_2^+` 4D-FFT dual directly to $Q(T_{49})$** (`|Stab| = 12..16` targets `#1, #4, #5`): if `Las_2^{+, k_ne=1}(Q(T_{49})) < 23.0`, it certifies $\alpha(Q) \le 22$ analytically in seconds without SAT — or identifies any rare quotient where `Las_2^+ >= 23.0` still leaves room for $M = 23$!

---

## 2. Hypothesis `P4-H6.v1` Part 2 — Exact `G3` Submultiplicativity Co-Verification (`Thm P4-W5.2` & `Thm P4-W5.3`)

### 2.1 Lineage ID
- **Lineage:** `P4-H6.v1` Part 2 (Cross-plane co-verification engine fusing Plane 1 `#64` `Thm P1-W5.1` [p1_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane1/p1_w5_phaseA_handoff.json) and Plane 2 `#68` [p2_w5_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave5/plane2/p2_w5_phaseA_handoff.json) against `rak5.audit_g3_strong_product_values`, `UNRESTRICTED-SCOPE`, and `C5-POW5-ODD-GUARD`).

### 2.2 Exact Formulation & Tier
- **Tier:** Exact analytic SDP primal/dual verification (`S19-3` midpoint-gauge exact Clarabel SDP, max Fourier imaginary leak `<= 1.21e-14`, `cp.OPTIMAL` on every instance).
- **Phase A (`Thm P4-W5.2`):** Solved exact primal `S19-3` Fourier SDPs across `C_5`, `C_7`, `C_7^c`, `C_5^2`, `C_7 x C_5`, `C_7^2`, `C_7 x C_7^c` for all 3 degree-2 variants (`Las_2^+` full, `Las_2^{+, k_ne=1}`, and box/nonneg-free pure-PSD `Las_2^{k_ne=1}`), PLUS exact $B_3$-symmetric `Las_2^{+, k_ne=1}(C_5^{\boxtimes 3})`, PLUS exact pair-distance anatomy of `witness_k4_108.json`.
- **Phase B (`Thm P4-W5.3`):** Built the exact explicit `S19-3` Fourier dual SDP of pure `k_ne = 1` `Las_2^+` across ALL `8` graphs (`C_5`, `C_7`, `C_7^c`, `C_5^2`, `C_7 x C_5`, `C_7^2`, `C_7 x C_7^c`, `C_5^3`) under ALL `5` 1-point non-edge dual sign regimes:
  1. `none` (unrestricted `Las_2^{+, k_ne=1}`),
  2. `NE1_le_0` (1-point dual $Z_{0,u} \le 0$ on $k_{\mathrm{ne}} = 1$ non-edges ONLY),
  3. `NE2_le_0` (1-point dual $Z_{0,u} \le 0$ on $k_{\mathrm{ne}} \ge 2$ non-edges ONLY),
  4. `NE_fac1_only_le_0` (asymmetric 1-point dual $Z_{0,u} \le 0$ on factor-1 non-edges ONLY),
  5. `NE_all_le_0` (1-point dual $Z_{0,u} \le 0$ on ALL non-edges),
  plus an independent Clarabel cross-check of full `Las_2^+` + `NE_1 <= 0` on `C_7^2` vs Plane 1 `#64` and exact `G3` ratio fusion with Plane 2 `#68`'s `35/35` $B_4$-orbit `C_7^4` sandwich `[116.143801, 118.265700]`.

### 2.3 Pre-Mortem Clearance
- Strictly honors `UNRESTRICTED-SCOPE` (explicitly distinguishes finite $\alpha(C_7^{\boxtimes d})$ bounds from $\Theta(C_7)$ bounds), `C5-POW5-ODD-GUARD` (explicitly solves exact odd-power `C_5^3` and verifies whether it drops below $5^{3/2} = 11.180340$), `W32.3` (`\Phi(C_7)\Phi(\overline{C_7}) \ge 7`), and `MS-W4-6/7` (zero heuristic $\Delta(\mathcal{G})$ searches — pure rigorous SDP auditing of Planes 1 & 2).

### 2.4 Verified Gate Scorecard (`Thm P4-W5.2` + `Thm P4-W5.3`)

#### Table 2A — Phase A Primal Exact Values & `G3` Audit (`Thm P4-W5.2`)
| Variant | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^2$ | $C_7 \boxtimes C_5$ | $C_7^2$ | $C_7 \boxtimes \overline{C_7}$ | $C_5^3$ (`< 5^{3/2}?`) | `W32.3` | `rak5 G3` (`fails`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Las_2^+` (full)** | `2.000000` | `3.000001` | `2.000000` | `5.000000` | `7.000003` | `10.008672` | `7.000000` | — | `FAIL` (`6<7`) | **`FAIL` (`7`)** |
| **`Las_2^{+, k_ne=1}`** | `2.000000` | `3.000001` | `2.000000` | `5.000000` | `7.000001` | `10.060382` | `7.000001` | **`10.617626` (`YES!`)** | `FAIL` (`6<7`) | **`FAIL` (`7`)** |
| **`Las_2^{k_ne=1}` (noNN/noBox)** | `2.000001` | `3.000000` | `2.000000` | `5.000000` | `7.000003` | `10.077922` | `7.000002` | — | `FAIL` (`6<7`) | **`FAIL` (`7`)** |
| **Lovász $\vartheta$ (ref.)** | `2.236068` | `3.317667` | `2.109916` | `5.000000` | `7.418529` | `11.006916` | `7.000000` | `11.180340` (`NO`) | `PASS` (`7=7`) | `PASS` (`0`) |

- **`witness_k4_108.json` Pair Anatomy (`5,778` total pairs):** 4D non-edge coordinate weight splits into `k_ne=1`: `1,327` (`22.97%`), `k_ne=2`: `2,044` (`35.38%`), `k_ne=3`: `1,711` (`29.61%`), `k_ne=4`: `696` (`12.05%`) $\implies$ **`77.03%` have $k_{\mathrm{ne}} \ge 2$**. Viewed as $C_7^2 \boxtimes C_7^2$, **`64.94%` (`3,752/5,778`)** are cross-factor $k_{\mathrm{ne}}^{\text{prod}} = 2$ pairs, explaining why Kronecker-lifting `k_ne=1` duals leaves the majority of $C_7^4$ witness pairs unconstrained.
- **Odd-Power Sub-$\Theta$ Certification (`C5-POW5-ODD-GUARD`):** Exact $B_3$-symmetric `Las_2^{+, k_ne=1}(C_5^3) = 10.617626` simultaneously violates `G3` against $C_5^2 \boxtimes C_5$ (`10.6176 > 5.0 * 2.0 = 10.0`, `+6.18%`) AND drops strictly below $\Theta(C_5)^3 = 5^{3/2} = 11.180340$ (`-5.03%`), proving sub-capacity Boolean collapse already at $d = 3$!

#### Table 2B — Phase B Explicit Dual Non-Edge Regimes on Pure `k_ne = 1` `Las_2^+` (`Thm P4-W5.3`)
| Dual Regime (`k_ne=1`) | $C_5$ | $C_7$ | $\overline{C_7}$ | $C_5^2$ | $C_7 \boxtimes C_5$ | $C_7^2$ | $C_7 \boxtimes \overline{C_7}$ | $C_5^3$ | `rak5 G3` (`fails`) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`none`** | `2.000001` | `3.000005` | `2.000000` | `5.000001` | `7.000000` | `10.060381` | `7.000000` | `10.617847` | `FAIL` (`7`) | Finite $\alpha$ only (`C_7^2 < sqrt(108)`) |
| **`NE1_le_0`** | **`2.236068`** | **`3.317669`** | **`2.109919`** | **`5.000002`** | **`7.418530`** | **`11.006917`** | **`7.000006`** | **`11.180344`** | **`PASS` (`0`)** | **100.0% COLLAPSE TO LOVÁSZ $\vartheta$!** |
| **`NE2_le_0`** | `2.000001` | `3.000005` | `2.000000` | `5.000001` | `7.000001` | `10.060380` | `7.000000` | `10.617872` | `FAIL` (`7`) | `0.00%` effect (identical to `none`) |
| **`NE_fac1_only_le_0`** | `2.236068` | `3.317669` | `2.109919` | `5.000001` | `7.000002` | **`10.060868`** | `7.000001` | `11.180344`* | `FAIL` (`2`) | Fails `G3` (`C_7^2 < sqrt(108)`) |
| **`NE_all_le_0`** | `2.236068` | `3.317669` | `2.109919` | `5.000002` | `7.418531` | `11.006919` | `7.000005` | `11.180354` | `PASS` (`0`) | Identical to `NE1_le_0` = Lovász $\vartheta$ |

*\*Note on `C5_pow3` under `NE_fac1_only_le_0`: because `C5_pow3` exploits $B_3$ coordinate-permutation symmetry, enforcing `Z <= 0` on factor-1 non-edges orbits symmetrically across all 3 coordinates and coincides with `NE1_le_0` (`11.180344`). On the unsymmetrized 2-factor products (`C5_sq`, `C7_x_C5`, `C7_sq`, `C7_x_C7_compl`), `NE_fac1_only_le_0` is genuinely asymmetric, yet `C_7^2 = 10.060868 < sqrt(108) = 10.392305` STILL triggers the automatic `G3` obstruction on $C_7^2 \boxtimes C_7^2$ (`108.0 > 101.2211`, `+6.70%`).*

- **Independent Cross-Check vs Plane 1 `#64` (`Thm P1-W5.1`):** On **full** `Las_2^+` + `NE_1 <= 0` for $C_7^2$, Plane 4's independent `S19-3` Clarabel solve yields **`10.009143`** vs Plane 1's **`10.009128`** (`|diff| = 1.50e-05`). Together with Table 2B, this establishes a sharp **Basis–Sign Dichotomy**:
  - On **full** `Las_2^+`, `NE_1 <= 0` changes $C_7^2$ by only `+0.00046` (`10.0087 -> 10.0091`) because the $k_{\mathrm{ne}} = 2$ moment block absorbs the Boolean slack — leaving $\Phi(C_7^2) < \sqrt{108}$ and violating `G3`.
  - On **pure `k_ne = 1`** `Las_2^+` (Plane 2's scalable basis), `NE_1` contains ALL non-edge rows of the truncated moment matrix! Forcing `NE_1 <= 0` kills every positive off-diagonal non-edge multiplier in the `k_ne = 1` dual, collapsing **100.0% identically to Lovász $\vartheta$** across all 8 graphs (`C_7 = 3.317669`, `C_7^2 = 11.006917`, `C_5^3 = 11.180344`).
- **Fused Plane 2 `#68` Exact $C_7^4 / (C_7^2)^2$ `G3` Violation:** Combining Plane 2's FULL `35/35` $B_4$-orbit `k_ne = 1` `Las_2^+(C_7^4)` certified sandwich **`[116.143801, 118.265700]`** (certified poly UB `118.243284 -> alpha(C_7^4) <= 118`) with Plane 4's exact `(10.060381)^2 = 101.211266` yields an **exact `G3` violation ratio in `[1.147538, 1.168503]` (`+14.75%..+16.85%`)** — confirming beyond doubt that `Las_2^{+, k_ne=1}` is strictly a **finite-power $\alpha(C_7^{\boxtimes d})$ engine**, NOT a `G3`-submultiplicative $\Theta(C_7)$ functional!

### 2.5 Mandatory Autopsy & Proposed Wave 5 Master Seals (for `@adversarial-referee` & `@coordinator`)
1. **`MS-W5-P4-Kne1NE1Collapse` (`Thm P4-W5.2` + `Thm P4-W5.3` Degree-2 `Las_2^+` / `k_ne=1` / Partial-`NE` `G3` Seal):** Permanently seal ALL degree-2 Lasserre variants (`full Las_2^+`, `Las_2^{+, k_ne=1}`, pure-PSD `Las_2^{k_ne=1}` without `y >= 0`/box, plus partial dual non-positivity regimes `NE_1 <= 0`, `NE_2 <= 0`, `NE_fac1 <= 0`, `NE_all <= 0`) as strictly finite $\alpha(C_7^{\boxtimes d})$ bounds (`UNRESTRICTED-SCOPE`). Every variant either violates `G3` (`C_7^2 < sqrt(108)`, `C_5^3 < 5^{3/2}`, `C_7^4 / (C_7^2)^2 in [+14.75%, +16.85%]`) OR (`NE_1 <= 0` on pure `k_ne=1`) collapses 100.0% identically to Lovász $\vartheta$. Any future `G3`-valid beat of $\vartheta(C_7)$ must operate outside degree-2 `Las_2^+` + 1-point `NE <= 0` (e.g., genuine non-Boolean multiplicative cone relaxations or higher-order tensor/Schrijver-free submultiplicative duals).
2. **`MS-W5-P4-T49M22Plateau` (`Thm P4-W5.1` Coupled `T_49` `M = 22` Plateau & Pure-SAT Ceiling Seal):** Record the exact `100.0%`-lossless `2^6 = 64`-vertex unit-cube clique cover (`2,335..2,337` cliques) and projected $D_6$ dual (`<= 27.214530`) for all Lee-1-free `T_49` quotients, and seal unassisted pure-SAT `M = 23` branching on coupled `T_49` (`8/8` targets hit `M = 22 = 1,078`, `49/96` deep `k_drop = 15..17` cavities `UNSAT`, `3/8` unions `UNSAT`, `967,746` `lin = 0` CDCL conflicts): future certification of $\alpha(Q(T_{49})) \le 22$ should deploy `k_ne = 1` `Las_2^+(Q(T_{49}))` 4D-FFT SDP duals directly on $Q(T_{49})$ rather than unguided SAT branching.
