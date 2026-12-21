# `r2_p2_w15` — Gate v8 Candidate Validator & Pod 2 Impossibility Consolidator

**Pod:** `pod2_vrana` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` | **Gate:** `N/A` (validator & consolidator, no candidate proposed)  
**Environment:** `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (`CUDA_VISIBLE_DEVICES=""`), zero shared code, zero hardcoded lookup tables.  
**Reproduce:**
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w15/script.py
```
Runtime: `13.63 s`, zero warnings under `-W error`. Output: [output.json](output.json).

---

## 1. Pod 2 Candidate & Gate v8 Audit

- **Sibling worker scan (`r2_p2_w01`–`r2_p2_w14`):** `14` sibling directories, **`0` `manifest.json` files**, **`0` candidate proposals**.
  - `r2_p2_w01`–`r2_p2_w12` (12/12 completed): all report `is_candidate: false`, `gate_passed: false`.
  - `r2_p2_w13`, `r2_p2_w14`: in progress during scan (`script.py` only, no `submission.json` or `manifest.json`).
  - Reported `solver_receipt`s in `w01`, `w04`, `w10` all pass Gate v8 receipt thresholds (`CLARABEL`, `optimal`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`).
- **Live Gate v8 suite (`checks/verify_candidate.py`, `GATE_VERSION = "2026-12-20-v8"`, Python 3.15):**
  - `--selftest`: **`GATE SELFTEST: 27/27 PASS`**.
  - `NEG-CTRL-HARDCODED`: properly rejected on `code_audit.not_hardcoded_table`.
  - `NEG-CTRL-MISSING-RECEIPT`: properly rejected on `solver.clarabel_certified_receipt`.
  - `NEG-CTRL-SCS-RECEIPT`: properly rejected on `solver.clarabel_certified_receipt`.
  - **Live unrounded `CLARABEL` Lovász-$\vartheta$ baseline** (15 direct primal/dual SDPs + 4 deduplicated $\mathbb{Z}_{n_a}\times\mathbb{Z}_{n_b}$ DFT LPs, `3.19 s`, `ast_hardcoded: false`, zero warnings):
    - **Key Gate v8 calibration catch:** default `CLARABEL` tolerances (`~1e-8`) produced `C7 = 3.317667154130` (`5.3e-8` *below* $\vartheta(C_7)$) and `Cbar7 = 2.109916275200` (`1.1e-8` *above* $\vartheta(\overline{C_7})$), so raw unrounded solver drift **inadvertently cleared `STRICT_MARGIN = 1e-9` on Gate 3** while failing `solver.clarabel_certified_receipt` (`min_dual_eig = -1.99e-8`, `duality_gap = 2.34e-7`, `max_eq_residual = 1.57e-11`), `LOWER_BOUND_EPS = 1e-14` (`K_2, C5_sq, P3, C4, P6, Pet`), `1e-12` submultiplicativity (`C5_sq, C7_sq, C9_sq, C7_x_Cbar7`), `gate2.C5`, and `complement_duality` (`C7_Cbar7, Pet_Petbar`).
    - All 4 products reproduced exact values to `<= 4.4e-9` (`C5_sq=4.999999999918`, `C7_sq=11.006915698677`, `C9_sq=19.010381150889`, `C7_x_Cbar7=7.000000004421`).

---

## 2. Independent Reconciliation of `Paley(17)` Inside Pod 2

Two independent audit catches clarify `r2_p2_w01`, `r2_p2_w02`, `r2_p2_w04`, `r2_p2_w07`, and `r2_p2_w10`:

1. **`r2_p2_w01` printed 7-set complement flip:**
   - `w01`'s printed set `[(0,6),(2,6),(0,0),(2,1),(4,10),(4,4),(4,7)]` is 0-conflict in $C_7 \boxtimes \mathrm{Paley}(17)$, **but** puts $C_5+$pendant in $\mathrm{Paley}(17)$ (`6` edges, $\vartheta(\mathrm{Paley}(17), m) = 3.236067958230$, `SCS` diff `1.93e-8`) rather than $\overline{\mathrm{Paley}(17)}$ (`9` edges, $\vartheta(\overline{\mathrm{Paley}(17)}, m) = 2.999999969207$, dual `3.000000034108`, `SCS` diff `3.08e-8`).
   - By contrast, `r2_p2_w07`'s 7-set `f = [0,10,13,8,14,0,12]` is 0-conflict in $C_7 \boxtimes \mathrm{Paley}(17)$ and **genuinely hits `1 + sqrt(5)`** on $\overline{\mathrm{Paley}(17)}$ (`primal=3.236067958216`, `dual=3.236067986523`, `SCS` diff `1.93e-8`).
2. **Superseding Bucket 37's `Petbar` runner-up — Vertex-Critical `H_8` (`3.30169435 > Theta_LB`):**
   - Verified `Paley(17)` is self-complementary via $x \mapsto 3x \bmod 17$ and has **NO** induced $C_7$ or $\overline{C_7}$ (exhaustive backtracking).
   - Both `r2_p2_w04`'s size-8 IS `I_1 = [(0,0),(1,3),(2,8),(2,13),(3,1),(4,4),(5,16),(6,5)]` (`S_8 = {0,1,3,4,5,8,13,16}`, `12` edges in $\overline{\mathrm{Paley}(17)}$, fibers `[1,1,2,1,1,1,1]`) and `r2_p2_w10`'s size-10 IS `I_10 = [(0,5),(1,0),(1,11),(2,6),(3,1),(3,13),(4,7),(5,4),(5,10),(6,15)]` (`S_10`, `24` edges, fibers `[1,2,1,2,1,2,1]`) are **0-conflict** in $C_7 \boxtimes \mathrm{Paley}(17)$ with verified $\pi_1$ co-homomorphisms $H_8, H_{10} \le C_7$.
   - **`S_8` embeds into `S_10` under `Aut(Paley(17))`** (`x -> 8x+15` and `x -> 9x+13 mod 17`, both mapping `S_8` to `{0,4,5,6,7,11,13,15}`).
   - **Independent dual-solver verification:**
     - `H_8`: `CLARABEL` primal `3.301694319543`, dual `3.301694350617`, `gap=3.11e-8`, `min_dual_eig=-2.37e-9`, `max_eq_res=1.81e-18`, `SCS=3.301694342415` (`diff=2.29e-8`).
     - `H_10`: `CLARABEL` primal `3.301694284698`, dual `3.301694364747`, `gap=8.00e-8`, `min_dual_eig=-4.16e-9`, `max_eq_res=9.25e-11`, `SCS=3.301694343584` (`diff=5.89e-8`).
   - **`H_8` is vertex-critical for `3.30169435`:** dropping any of `{0,1,3,4,5,16}` gives `3.000000`; dropping `8` or `13` gives `3.236068` (`1 + sqrt(5)`).
   - Beats Lean $\Theta_{\mathrm{LB}}(C_7) = 3.258840066218353$ by **`+0.04285425`** (`72.85%` of the open corridor if $C(\mathrm{Paley}(17)) \supseteq \operatorname{TH}(\overline{\mathrm{Paley}(17)})$; min shrink `1.298%` at $\Theta_{\mathrm{LB}}$, `0.051%` at `3.30`). **Does not move the global $\Theta(C_7)$ corridor.**

---

## 3. Consolidated Minimal Counterexamples (Zero Shared Code)

### Proved / Exact (`Fraction` / integer / exact algebra)
- **All 11 Gate v8 co-homomorphisms verified:** `P3<=Kbar2`, `C4<=Kbar2`, `P6<=Kbar3`, `Kbar3<=P6`, `P6<=C7`, `K2<=Cbar9`, `Cbar9<=Cbar7`, `Cbar7<=C5`, `C5<=C7`, `C7<=C9`, and `C7<=Pet` (`[0,0,2,2,8,6,9]` in standard pentagon-pentagram ordering).
- **80-step `Fraction` $\mathbb{Q}(\rho)$ certificate ($\rho^3-\rho^2-2\rho+1=0$, width `8.27e-27`):**
  - $\vartheta(C_7) \in [3.3176672073940954,\; 3.3176672073940954]$, $\vartheta(\overline{C_7}) \in [2.109916264174742,\; 2.109916264174742]$.
  - **New Exclusion 1 (`POD1C-FINITE-POSET-ANSATZ` on $\overline{C_7}\sqcup K_1$, 8 vertices):** 0-conflict 10-set `I_10` verified; $c_{\mathrm{LB}}\vartheta(C_7) \ge 1.0180515582 > 1$ (sep hyperplane $\ge 1.0122470424$); at $c=6137/20000$, $c\vartheta(C_7) \ge 1.0180261826 > 1$ (sep hyperplane $\ge 1.0122298263$).
  - **`r2_p2_w08` Theorem 2 precondition:** $\vartheta(C_7)^2 - 21/2 \ge 0.506915699018 > 0$, unconditionally killing all positively-homogeneous convex 4D $(\vartheta, \bar\vartheta, \bar\chi_f, \chi_f)$ functionals.
- **`P2-W22-MS-QUAD-47` (`M_G = I + (4/7) A_G`, 6 vertices `P_6`):** exact `Fraction` KKT witness $x^* = (61,0,49,21,21,49)/201$ gives $q(P_6)=61/201$, $\phi(P_6)=201/61=3.295081967213 > 3$ (exact excess `18/61`, dual slack at vertex `1` = `13/1407 > 0`).
- **`r2_p2_w01/w02/w09`:** `STAB(C_7)^o` (`16` vertices) vs `QSTAB(C_7)` (`30` vertices) exact `Delta_0` violation `7/6 > 1`; 0-conflict `w01` $C_7^{\boxtimes 2}$ 10-set verified.
- **`r2_p2_w02` `Petbar` `1+sqrt(5)` exact rank-3 umbrella:** `h = [5,7,9,4,9,6,8]` verified $\overline{C_7}\le \overline{\mathrm{Pet}}$ (`0` conflicts), umbrella `abs_err = 0.00e+00`.
- **`r2_p2_w03` pure-DC orthogonality:** $S_1 \cap (-S_2) = \{0\}$ verified for $n=5,7,9$ (`norm_sq = 1/5, 1/7, 1/9`).
- **`r2_p2_w05` asymmetric bilinear killers:** `2b` `R(0.3)` on $\overline{K}_2$ (`1.910673 > 1`), `2c` rank-1 nilpotent on $\overline{K}_2$ (`sqrt(2) = 1.414214 > 1`), `2d` Jordan $J_2$ on $\overline{K}_1$ (`1.118034 > 1`), `2e` $\Omega\otimes\Omega$ symmetric indefinite (`eigs=[-1,-1,1,1]`), $\rho(A)$ on $P_3$ (`1.000000 < 2`).
- **`r2_p2_w08` `deg1_asym` on $C_5\boxtimes K_2$ (10 vertices, $\gamma=0.05$):** base-2 gives `2.268612 > 2.236068` (`excess = +0.032544`; base-$e$ gives `+0.047101` in `w08`).
- **`r2_p2_w12` C3/P3 disjoint-union killers:** `P2-W01-BUDGETRAY` on $C_5\sqcup K_1$ (`0.456106` bits mode-a, `0.076389` bits tuned KL), `LP-DIRECT-SUM` ($p=2$, `-0.786578`), `LQ-INDEP` ($q=2$, `-0.682163`), `P2-W17-BULGE-THRESH` ($r=38/125$ on $C_7\sqcup K_1$: `3.289474 < 4`, `-0.710526`), `P2-W22-LOGLIN` ($t=0.4$ on $C_5\sqcup K_1$, `+0.004183`).

### Numerical (Dual-Solver `CLARABEL` + `SCS`)
- **`r2_p2_w01/w09` frustum exit:** $\vartheta(\overline{C_7}, v_0(\Theta_{\mathrm{LB}})) = 1.02058536 > 1$ (`dual=1.02058535`, `SCS` diff `9.53e-9`).
- **`r2_p2_w03` `S_1`-dual breakdown:** `S_1(Cbar_9) = 2.15697317 > 2.10991626 = vartheta(Cbar_7)` (`+0.047057`, breaks Gate v8 `Cbar9<=Cbar7`); `S_1(C_5^2) = 7.72542485` (closed form `25(cos(pi/5)-1/2) = 7.72542486`).
- **`r2_p2_w06` Universal Positive-Map Factorization (`k=2` `PPT*`, non-scalar `(D,W)`):** `min_eig(M_0) < 0` on all 4 graphs, yet `val / vartheta(G) / c_K1` = `[1.0, 1.00000002, 1.00000001, 1.00000002]` on `K_1, C_5, C_7, Cbar_7`.
- **`r2_p2_w11` `Pet x Petbar` `O_1` orbit gap (30 vertices):** exact MILP $\alpha(O_1) = 7$ vs `CLARABEL` $\vartheta(O_1) = 7.50000001$ (`dual=7.50000001`, `gap=5.16e-9`, `SCS` diff `8.64e-9`).
- **`r2_p2_w02` `Petbar` `1+sqrt(5)` SDP:** `3.236067958223` (`SCS` diff `1.93e-8`).

### Killed / Not Re-Proposed
- **New Exclusions 1–3 & retired `p2_w11` (`T_7(1.75)`):** Exclusion 1 independently re-verified above; Exclusions 2 (`T4-SHEARER-TC-1118`) and 3 (`P_3^d` local $\Phi_I(x)$) and `p2_w11` (`P_6=3.266140>3`, `Cbar_7>C_5`, `Cbar_9>Cbar_7`, Bucket 37 / brief) are outside Pod 2 corner formulations and remain retired/excluded (not re-derived here).
