# Plane 2 — Wave 3 Final Report (`P2-H2.v3` & Preserved Open Quotient SDP Hook)

**Owner:** `@theorist-multicopy-sdp`
**Certified Baseline (Unchanged):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `Theta(C_7^c) >= 2.036699207167477`.
**Artifacts Produced (100% Fixed-Iteration, Zero Wall-Clock Caps, `< 80 MiB` Working Set, `< 2 GiB` RAM, `-B -u -W error`, `0` `__pycache__`, `0` `/tmp`):**
- Phase A (`#36`, live-vetted PASS `#37`): [p2_w3_phaseA_shift_las2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseA_shift_las2.py) $\to$ [p2_w3_phaseA_shift_las2.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseA_shift_las2.json) (`235.82s`, `VmHWM=405.4 MiB`, `VmPeak=864.1 MiB`, `ws=71.63 MiB`, AST `hard_flags=[]`, `advisory_flags=[]`).
- Phase B (coupled with Plane 1 [p1_w3_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1/p1_w3_phaseA_handoff.json)): [p2_w3_phaseB_coupled_quotient_sos.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseB_coupled_quotient_sos.py) $\to$ [p2_w3_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2/p2_w3_phaseB_results.json) (`549.79s` under shared swarm CPU load, `VmHWM=356.0 MiB`, `VmPeak=687.4 MiB`, `ws=71.63 / 54.02 MiB`, AST `hard_flags=[]`, `advisory_flags=[]`).

> **Scope & Compliance Guard (`QUOTIENT-SCOPE`, Wave 2 Note 1, `S19-3`, `FIXED-ITER-W3`, `MS-W1-1..6`, `MS-W2-1..8`):**
> - Every shift-quotient `Las_2^+` bound obeys **`7 * Las_2^+(Q_343) <= Las_2^+(C_7^4)`** (a certified **LOWER** bound on full `Las_2^+(C_7^4)`, **NEVER** a global upper bound on `alpha(C_7^4) = 108` or `Theta(C_7)`).
> - Every `wt_4 <= k` dual-restriction bound explicitly includes full principal-minor box bounds `0 <= y_o <= y_1` (Wave 2 Note 1), and our `wt_4 <= 2` impossibility primal certificate `y_cert` explicitly satisfies `0 <= y_o <= y_1` on all `79,798` orbits.
> - All Fourier moment blocks are verified purely real in center-of-mass phase gauge (`S19-3`: max imaginary residual `<= 6.9e-13`, Parseval error `<= 5.9e-16`, adjoint error `<= 5.5e-15`).
> - Zero wall-clock stopping (`time_cap_s` / `elapsed >=` absent); `14/14` Master Seals clean.

---

## 1. Executive Summary & Certified Theorems

Wave 3 Plane 2 built the first `< 80 MiB` working-set, 100% fixed-iteration BLAS Parseval-ADMM `Las_2^+` solver on the `343`-coset shift quotients $Q_{343}^{(1)} = C_7^{\boxtimes 4}/\langle(1,2,3,1)\rangle$ and $Q_{343}^{(2)} = C_7^{\boxtimes 4}/\langle(1,1,2,2)\rangle$ (calibrated to exact `G1 = 0` on $Q_{125} = C_5^{\boxtimes 4}/\langle(1,2,1,2)\rangle$), derived an exact real center-of-mass algebraic embedding `W_zgal_chi` linking Plane 1's quartic binary-idempotence SOS (`Q_idem`, `Q_spill_A^(beta=1)`) directly into `Las_2^+` moment blocks (`< 1e-10` cross-verified), closed `@adversarial-referee`'s `#37` `wt_4 <= 2` impossibility proof catch, and resolved the joint Wave 2–3 `P1-H2.v3 <-> P2-H2.v3` floor-breaking question. Four zero-solver-trust theorems are proved:

1. **`Thm P2-W3.1` (Universal `Las_2^+` Collapse on `S27(b)`-Tight 4D Shift Quotients & Exact $\alpha(Q_{343}^{(2)}) = 14$):**
   Even though BOTH $Q_{343}^{(1)}$ and $Q_{343}^{(2)}$ saturate Lovász and Schrijver identically ($\vartheta = \vartheta' = \vartheta(C_7)^4/7 = 17.307456$, lifted $121.152193 = 100\%\,\vartheta(C_7)^4$), full 4-point `Las_2^+` crashes `-12.24%` to `-13.84%` below Lovász on BOTH:
   - **$Q_{343}^{(1)} = C_7^{\boxtimes 4}/\langle(1,2,3,1)\rangle$:** `15.000000 = alpha <= Las_2^+(Q_{343}^{(1)}) <= 15.189274 << 17.307456` (lifted `QUOTIENT-SCOPE`: `Las_2^+(C_7^4) >= 105.000000`, `root4 >= 3.201086`; shift-sym UB `106.324917`, `root4 <= 3.211136`).
   - **$Q_{343}^{(2)} = C_7^{\boxtimes 4}/\langle(1,1,2,2)\rangle$ (`#30` order-8 cross-check):** `14.000000 <= alpha <= Las_2^+(Q_{343}^{(2)}) <= 14.912074 < 15.0 << 17.307456`, proving **exact $\alpha(C_7^{\boxtimes 4}/\langle(1,1,2,2)\rangle) = 14$** (`7 * 14 = 98` words) zero-solver-trust where clique-cover CP-SAT (`ub = 18.0`, `> 120s` unproved) could not close the gap.
   - **Exact `G1 = 0` Control ($Q_{125} = C_5^{\boxtimes 4}/\langle(1,2,1,2)\rangle$):** `[5.000000, 5.000000]` (`5x = 25.0 = TH5^4`), `Q_idem = 0.00e+00`, `Q_spill_A^(beta=1) = 0.00e+00`, `EA_b1 = 0.00e+00`.
2. **`Thm P2-W3.2` (Zero-Solver-Trust `wt_4 <= 2` Impossibility & Exact `wt_4 = d-1 = 3` Threshold on $Q_{343}^{(1)}$ — Closes `#37`):**
   On $Q_{343}^{(1)}$ (where `wt_4 = 1` is empty in $s^\perp$), we certify an explicit strictly feasible primal moment vector `y_cert >= 0` satisfying **BOTH** $M_2(\chi; y_{\mathrm{cert}}) \succeq +7.511\times 10^{-6}\,I \succ 0$ across all `37` `wt_4 <= 2` characters **AND** full Wave 2 Note 1 principal-minor box bounds `0 <= y_o <= y_1` (`max(y_o - y_1) = -4.5e-2 <= 0`) at **`N * y_1 = 20.000000`** (`7x = 140.0000`):
   $$20.000000 \;\le\; \mathrm{Las}_2^{+, \mathrm{wt}_4 \le 2}(Q_{343}^{(1)}) \;\le\; 22.733873 \quad \text{(strictly } > \vartheta(C_7)^4/7 = 17.307456,\; +15.6\%\text{ margin!)}$$
   whereas adding `wt_4 = 3` (`157/343` chars) crashes the dual UB to **`15.393878 << 17.307456`** (`90.3%` of the full gap). Together with Wave 2 `MS-W2-2` ($C_7^{\boxtimes 3}$: `wt_3 <= 1` fails `>= 59.776 >> 36.517`, `wt_3 <= 2` first breaks at `35.765`), this establishes the **`wt <= d-2` impossibility / `wt = d-1` threshold law** through `d = 4` shift quotients.
3. **`Thm P2-W3.3` (First-Ever Certified Full-`Las_2^+` Breaking of the `1.000x` `EA_b1` & `0` Quartic `Q_idem` Floors — Joint `P1-H2.v3 <-> P2-H2.v3` Breakthrough):**
   In sharp contrast to Wave 2 `MS-W2-4` (2-pt `Las_1` collapses `EA_b1/floor -> 1.000x`), `MS-W2-5` (3-pt PSD at $C_7^3, s=33$ collapses `EA_b1/floor -> 1.000x`, `B3_b1 < 0`), and `G1 = 0` on $Q_{125}$ (`0.00e+00` across all three), full 4-point `Las_2^+` **provably enforces strictly positive quartic binary-idempotence AND `~4x` active-energy floor breaking** via zero-solver-trust PSD dual certificates (`min_eig(Z) >= 0` independently verified):
   - On $Q_{343}^{(1)}$ (`s = 15.0`): **`min Q_idem in [+0.037599, 0.061650]`** (`>= 61.0%` of witness), **`min Q_spill_A^(beta=1) in [+0.020039, 0.031976]`** (`>= 62.7%`), and **`min EA_b1 / floor in [3.8084x, 7.0478x]`** (`> 3.8x` above the `1.000x` Schrijver/3-pt-PSD collapse!).
   - On $Q_{343}^{(2)}$ (`s = 14.0`): **`min Q_idem in [+0.041048, 0.083478]`** (`> 0` proved across BOTH shifts!).
4. **`Thm P2-W3.4` (Universal Low-`n_2` `Active A_4` 4-Point Dominance & `~5%` Rank-1 Quartic SOS Capture Law):**
   Across BOTH shift quotients, `Active A_4` (`~26%` of characters) carries **`96.9%`** ($Q_{343}^{(1)}$) to **`98.8%`** ($Q_{343}^{(2)}$) of all non-DC 4-point dual cancellation `AZ_4pt`, with the tiny **`n_2 = 0` active shell (`2.9%–3.5%` of chars!)** alone carrying **`52.8%–62.6%`** and **`n_2 <= 1` (`10.5%–12.8%` of chars)** carrying **`85.5%–87.2%`**. Conversely, Plane 1's rank-1 quartic SOS templates `(e_0 - w_chi)(e_0 - w_chi)^T` (on $Z_0$) and `w_chi w_chi^T` (on $A$) capture only **`4.84%`** ($Q_{343}^{(1)}$) and **`5.02%`** ($Q_{343}^{(2)}$) of `Z*`'s core trace (`2.83%–3.14%` on $A$). Thus full `Las_2^+` enforces `Q_idem >= +0.0376 > 0` *through* the `95%` higher-rank `Active A_4` (`n_2 <= 1`, `wt_4 = 2, 3`) `b0_3pt`/`M_4` channels.

---

## 2. Exact Quantitative Tables

### Table 1 — Certified Shift-Quotient `Las_2^+` Sandwiches & `wt_4` Ladder (`G1 = 0` Calibrated)

| Quotient Graph $Q_N$ | `deg`, `K`, `C`, `\|Aut\|` | Vars (`2pt/3pt/4pt`), WS | Restriction | Certified `[Primal LB, Dual UB]` | Lifted `p * [LB, UB]` (vs $\vartheta^4$) | Witness / Scope Note |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $Q_{125} = C_5^4/\langle(1,2,1,2)\rangle$ | `72, 26, 15, 16` | `28 (5/12/10)`, `1.03 MiB` | Full `wt_4<=4` | **`[5.000000, 5.000000]`** | `[25.0000, 25.0000]` (`= 25.0`) | Exact `G1=0` (`C5^4_lin25`) |
| $Q_{343}^{(1)} = C_7^4/\langle(1,2,3,1)\rangle$ | `80, 131, 100, 4` | `79,798 (72/2202/77523)`, `71.63 MiB` | **`wt_4 <= 2`** (`37/343`) | **`[20.000000, 22.733873]`** | `[140.000, 159.137]` (`>> 121.152`) | **Proves `wt_4<=2` impossible** (`min_eig=+7.51e-6`, `0<=y_o<=y_1`) |
| $Q_{343}^{(1)} = C_7^4/\langle(1,2,3,1)\rangle$ | `80, 131, 100, 4` | `79,798`, `71.63 MiB` | **`wt_4 <= 3`** (`157/343`) | `[15.000000, 15.393878]` | `[105.000, 107.757]` (`<< 121.152`) | **First Lovász break** (`90.3%` of full drop; Wave 2 Note 1 box-bound) |
| $Q_{343}^{(1)} = C_7^4/\langle(1,2,3,1)\rangle$ | `80, 131, 100, 4` | `79,798`, `71.63 MiB` | **Full `wt_4<=4`** (`343`) | **`[15.000000, 15.189274]`** | `LB: 105.000`, `shift-UB: 106.325` | `alpha=15`; `QUOTIENT-SCOPE`: `Las_2^+(C_7^4) >= 105.0` |
| $Q_{343}^{(2)} = C_7^4/\langle(1,1,2,2)\rangle$ | `76, 133, 64, 8` | `43,994 (45/1209/42739)`, `54.02 MiB` | **Full `wt_4<=4`** (`343`) | **`[14.000000, 14.912074]`** | `LB: 98.000`, `shift-UB: 104.385` | **Proves exact `alpha(Q_{343}^{(2)}) = 14`** (`< 15.0`!) |

*Zero-float dual witness checks (`<Z*, M_2(1_S)> >= 0`):* $Q_{343}^{(1)}$ Plane 1 `P1_15` (`7.048x`, `Q_idem=0.06165`) eval `= +0.1346`; CP-SAT `CPSAT_15` (`8.906x`, `Q_idem=0.07403`) eval `= +0.1349`; $Q_{343}^{(2)}$ `14`-coset witness (`6.680x`, `Q_idem=0.08348`) eval `= +0.7931`.

### Table 2 — Joint `P1-H2.v3 <-> P2-H2.v3` Fixed-`s` Quartic SOS & Active-Energy Minimizations over Full `Las_2^+`

| Quotient & Fixed `s` | Objective Functional | Scaling / Iters | Certified Dual LB (`Z>=0`) | Raw ADMM (`p_res`) | Certified Primal UB (Witness) | Floor-Breaking Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $Q_{125}$, `s = 5.0` (`G1`) | `Q_idem` / `Q_spill_b1` / `EA_b1` | `100x / 200x / 1x`, `250` | `0.00e+00` (all 3) | `0.00e+00` | `0.00e+00` (`C5^4_lin25`) | **Exact `G1 = 0` PASS** |
| $Q_{343}^{(1)}$, `s = 15.0` | **`Q_idem` (quartic SOS)** | `100x`, `400` | **`+0.037599`** | `0.035589` (`9.8e-3`) | `0.061650` (`P1_15`) | **`> 0` PROVED** (`>= 61.0%` of witness) |
| $Q_{343}^{(1)}$, `s = 15.0` | **`Q_spill_A^(beta=1)`** | `200x`, `400` | **`+0.020039`** | `0.019071` (`1.1e-2`) | `0.031976` (`P1_15`) | **`> 0` PROVED** (`>= 62.7%` of witness) |
| $Q_{343}^{(1)}$, `s = 15.0` | **`EA_b1 / floor`** (`fl=1.1537`) | `1x`, `400` | **`3.8084x`** (`4.3938`) | `3.2950x` (`1.2e-2`) | `7.0478x` (`8.1313`) | **`> 1.000x` PROVED** (breaks `MS-W2-4/5`!) |
| $Q_{343}^{(2)}$, `s = 14.0` | **`Q_idem` (quartic SOS)** | `100x`, `360` | **`+0.041048`** | `0.040406` (`4.9e-3`) | `0.083478` (`W_14`) | **`> 0` PROVED** (universal across shifts!) |

### Table 3 — Exact `Z_Gal` vs `Active A_4` (Split by `n_2`) Dual Decomposition & Rank-1 Quartic SOS Alignment

| Sector (`n_chars`: $Q^{(1)}$ / $Q^{(2)}$) | Trace Share ($Q^{(1)}$ / $Q^{(2)}$) | `b0_3pt_frob2` ($Q^{(1)}$ / $Q^{(2)}$) | `sum_AZ_3pt` ($Q^{(1)}$ / $Q^{(2)}$) | `sum_AZ_4pt` ($Q^{(1)}$ / $Q^{(2)}$) | Share of Non-DC `AZ_4pt` |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `DC` (`1` / `1`) | `1.76%` / `1.88%` | `38.79` / `43.11` | `+21,796` / `+23,670` | `+100,123` / `+111,240` | (DC balancing) |
| **`Active_A4_all` (`88` / `90`)** | `34.03%` / `35.94%` | **`321.77` / `380.46`** | **`-16,275` / `-19,344`** | **`-165,375` / `-178,851`** | **`96.9%` / `98.8%`** |
| $\hookrightarrow$ `Active_A4_n2_0` (`10` / `12`) | `5.37%` / `6.94%` | `161.14` / `216.39` | `-10,294` / `-13,348` | `-90,180` / `-113,215` | **`52.8%` / `62.6%`** |
| $\hookrightarrow$ `Active_A4_n2_1` (`34` / `24`) | `14.37%` / `10.59%` | `128.51` / `108.90` | `-3,925` / `-3,106` | `-58,541` / `-41,540` | **`34.3%` / `23.0%`** |
| $\hookrightarrow$ `Active_A4_n2>=2` (`44` / `54`) | `14.30%` / `18.41%` | `32.12` / `55.17` | `-2,057` / `-2,889` | `-16,654` / `-24,096` | `9.8%` / `13.3%` |
| `Z_Gal_all` (`254` / `252`) | `64.21%` / `62.19%` | `72.42` / `69.83` | `-5,669` / `-4,677` | `-5,260` / `-2,145` | **`3.1%` / `1.2%`** |
| **Rank-1 `Q_idem` Trace Capture** | **`4.84%` / `5.02%`** | — | `Z_0`: `5.88%` / `6.09%` | `A`: **`2.83%` / `3.14%`** | **`~95%` orthogonal higher-rank!** |

---

## 3. Preserved Open Quotient SDP Hook Status

- **Self-Test Calibration (`p2_w3_phaseA_shift_las2.py [4/4]`):** `< 80 MiB` Level-1 Shor/Lasserre $\vartheta_+$ screener (`screen_circ7m_quotient_theta_plus`, delegating directly to `referee_audit_kit_w3.pregate_separation_algebra`) verified zero-violation on $C_5$ (`2.000000`, viol `0.0e+00`), $C_7$ (`3.000000`, viol `9.1e-14`), and $C_5^{\boxtimes 2}$ (`5.000000`, viol `0.0e+00`).
- **Wave 3 Cross-Plane Intake (`#34`, `#39`, `#40`):** Planes 3 and 4 proved `0` $Q_0 > 0$ escapes across all `K = 33..64` free-fiber and rigid-core-straddling `circ7m(2)/(4)` LNS cavities around the `1109/3686/12127` cores (`Thm P3-W3.2`), so no new non-maximal alphabet was emitted in Wave 3. The hook stays calibrated and ready for Wave 4's de novo non-maximal `d = 4, 5` `circ7m(2)` discovery outside the `367`/`1109` basin.

---

## 4. Honest Failures, Autopsies & Boundaries

1. **Why Phase A `wt_4 <= 2` Failed to Prove Impossibility (`#37` Catch) & How Phase B Fixed It:**
   In Phase A, keeping `alpha_relax = 1.65` on inactive blocks (`wt_4 > 2`) injected over-relaxation drift across `87` unconstrained blocks, leaving `min_eig < 0` and forcing `lam_b = 0.9978` (`13.66 < 17.31`). Replacing the `y`-update with the exact active-only Parseval residual `D_diag * y + A_active^*(X_active - A_active(y) - U_active)` (so inactive blocks satisfy `Xr[c] == Ar[c], Ur[c] == 0` identically) immediately certified **`s = 20.000000`** (`min_eig = +7.511e-6 >> 0`, `0 <= y_o <= y_1`, `lam_b = 0`) in `19.5s` on $Q_{343}^{(1)}$.
2. **`Q_343(1,1,2,2)` `wt_4 <= 2` @ `s = 20.0` Not Yet Strictly Certified:**
   On $Q_{343}^{(2)}$, `certify_primal_at_target_s(target_s=20.0, feas_iters=360)` finished at `min_eig = -9.96e-4` (`cert = False`). Accordingly, **`Thm P2-W3.2` (`wt_4 <= 2` impossibility) is claimed strictly on $Q_{343}^{(1)}$ (`s >= 20.0`)** and NOT on $Q_{343}^{(2)}$ (testing `s = 18.5..19.0` or `feas_iters = 600` on $Q_{343}^{(2)}$ is trivial in Wave 4 if needed).
3. **Why Unscaled `min Q_idem` Had Negative Dual LB & Why `100x`/`200x` Scaling Worked:**
   Initial unscaled `min Q_idem` (`~0.06`) with `rho = 15` stalled at `dual_LB = -0.24` (`d_res > 3.6 * p_res` prevented `rho` rescaling). Scaling objectives to `O(5)` (`100x` for `Q_idem`, `200x` for `Q_spill_A^(beta=1)`) balanced ADMM primal/dual residuals and immediately certified strictly positive dual LBs (`+0.037599`, `+0.020039`, `+0.041048`) in `360–400` fixed iterations.
4. **Finite-Quotient Scope Boundary (`QUOTIENT-SCOPE` & `W30.1`):**
   While `Thm P2-W3.3` proves full 4-point `Las_2^+(Q_343)` breaks `1.000x` `EA_b1` and `0` `Q_idem` on `343`-coset shift quotients, this does **NOT** yet prove `lim_{n->inf} Las_2^+(C_7^n)^{1/n} < TH7` or a `G3`-sound upper bound on `Theta(C_7)`. Lifting `Las_2^+` duals off the shift quotient onto unrestricted $C_7^{\boxtimes 4}$ (`2,401` vertices) and checking all-$d$ submultiplicativity remains the core open problem.

---

## 5. Proposed Wave 3 Seals & Wave 4 Mutation Proposals

- **Proposed Wave 3 Master Seal (`MS-W3-P2-1` — Extending `MS-W2-2` to `d = 4` Shift Quotient):**
  Constant-weight `wt_4 <= 2`-only `Las_2^+` duals on $Q_{343}^{(1)} = C_7^{\boxtimes 4}/\langle(1,2,3,1)\rangle$ (even with full principal-minor box bounds `0 <= y_o <= y_1`) cannot beat $\vartheta(C_7)^4/7 = 17.307456$ (`>= 20.000000 >> 17.307456`, zero-solver-trust certified). Combined with `MS-W2-2` (`C_7^3` `wt_3 <= 1 >= 59.776`), **`wt <= d-2` duals are retired**; any `Las_2^+` dual attack at dimension $d$ MUST retain `wt >= d-1` channels.
- **Wave 4 Mutation Proposal 1 (`P2-H2.v4` — Low-`n_2` Active-Shell Sparse `Las_2^+` Lift to Unrestricted $C_7^{\boxtimes 4}$ (`2,401` Vertices)):**
  Exploiting `Thm P2-W3.4` (`Active_A4_{n2<=1}` = `~11%` of characters carries `85.5%–87.2%` of all non-DC `AZ_4pt`!) and full $B_4$-symmetry (`|B_4| = 384`, only `~70` character orbits on unrestricted $C_7^{\boxtimes 4}$!), test a **memory-safe (`< 1.2 GiB`) sparse/shell-restricted `Las_2^+` dual on UNRESTRICTED $C_7^{\boxtimes 4}$** targeting the `Active_A4_{n2<=1}` (`wt_4 = 2, 3`) + minimal `Z_Gal` boundary blocks to measure whether unrestricted `Las_2^+(C_7^4)^{1/4}` drops below `TH7 = 3.317667` (and beats `C_7^3`'s `34.198^{1/3} = 3.2459` or rebounds toward `TH7`!).
- **Wave 4 Mutation Proposal 2 (`P2-H3.v4` — Higher-Rank `Active_A4_{n2=0}` Coupled Quartic SOS Extraction for Plane 1):**
  Extract the top-`k` (`k = 2..4`) principal eigenvectors of $Z^*(\chi)$ on the `10–12` `Active_A4_{n2=0}` characters (where `53%–63%` of `AZ_4pt` lives) and test whether a **compact rank-`k` algebraic template** (surviving `G1 = 0` on $C_5^{\boxtimes 4}$) captures `> 50%` of the `17.307 -> 15.189` gap and scales cleanly to general $d$.
- **Wave 4 Mutation Proposal 3 (Open Hook Deployment):**
  Keep `screen_circ7m_quotient_theta_plus` (`< 80 MiB` Level-1 $\vartheta_+$) online for Wave 4's de novo non-maximal (`Q_0 > 0`) `d = 4, 5` `circ7m(2)` alphabets from Planes 3–4.
