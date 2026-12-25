# Move 42 — `B49 W32.3` Complement Gate & `B46`, `M40A-1` Track M & Tropical Karp `M_1`, Two-Scale `Rader-7` & Sanitized `T4-2/T4-3A`

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 13/13`, zero-shared-code zero-matmul verifier [`checks/verify_move42.py`](checks/verify_move42.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Question | Execute Convocation 10 Move 42 (`M42-A/B/C`) strictly zero-matmul (`AST: 4 files / 12,159 nodes / 0 violations`; `[EXT-CONIC]` calls use `chordal_decomposition_enable=False`): (A) `B49` `W32.3` check on `Cbar_7^{1,2}`, `H_9^1`, `H_8^1` + `B46` `p*` crossing; (B) `M40A-1`-corrected `Track M` `(6,5)..(8,5)` + exact Karp/Bellman–Ford `M_1` on `Q_H` & `Q_H^+`; (C) two-scale `Rader-7` `E_1/E_2` split + sanitized `T4-2`/`T4-3A` census on `I_367..I_12143`. |
| Builds on | [`Move 41`](../2026-12-24_move41-frey-first-strike/README.md) · [`Convocation 10 Blueprint`](../2026-12-24_convocation10-flt-contradiction-frey-object-review-board/memos/06_A2_conv10_flt_blueprint.md) |

## Track Verdicts & Key Results

### 1. `M42-A` — `B49 W32.3` Complement Gate & `B46` Exact Crossing (`PASS` on `W32.3` finite-`d` check)
- **3-color tracial `NPA-2` (`m42a_tracial_w323_b49_out.json`, `chordal_decomposition_enable=False`):**
  - `Cbar_7^1`: `[2.000000, 2.000021]` (`alpha = 2`) · `Cbar_7^2`: **`[4.240021, 4.240088]`** (**`root = [2.059131, 2.059147] < vt(Cbar_7) = 2.109916`**, `r_{1->2} = 0.538`).
  - `C_7^2` ctrl: `[10.450702, 10.450769]` (`root = [3.232755, 3.232765]`).
  - `H_9^1`: **`[3.000021, 3.000043]`** · `H_8^1`: **`[3.000000, 3.000021]`**.
  - *(Finite-`d=2` note: `2.059147 × 3.232765 = 6.6567 < 7.0` reflects the fixed-`d=2` relaxation gap, matching `alpha(C_7)·alpha(Cbar_7)=6<7`, not a violation of asymptotic `W32.3`.)*
- **`B46` open interval `0 < p < 0.1238182`:** exact crossing verified **`p* = 0.1238182`** (`2^{p*-1}(5+2^{p*}) = 3.31766721 = vt(C_7)`; at `p=0`, `floor_C7(0) = 3.0`, `floor_C5(0) = 2.0`).

### 2. `M42-B` — `M40A-1` Multi-Fiber `Track M` (`KILLED`) & Tropical Karp `M_1` (`KILLED` at `w<=2`)
- **`Track M` (`m42b_trackm_multifiber_and_karp_out.json`, seeded with both `I_367` & `I_1120`):**
  - `beta = 1.0`: `(6,5) = 1217.5839`, `(7,5) = 4039.5381`, `(8,5) = 13401.8430` — **ratio `= [1.000000, 1.000000, 1.000000]`** (`E = -5..-7e-14`) vs `max_{k<=m<=d} alpha_m·vt_7^{d-m}`!
  - `beta = 100.0`: ratio `= [1.000052, 1.000053, 1.000053]` (flat `E = -5.8e-5` penalty residual, not growing).
  - **Verdict: `KILLED`** — non-product multi-fiber coupling (`Conj T2-M3`) collapses onto the `I_367 × Unif(Z_7^{d-5})` product floor.
- **Tropical Karp `M_1` (`T4-3B`, all 1- and 2-vertex fiber states):**
  - **`Q_H` (`588` states, `13,720` edges, `4,410` `w2→w2`):** **`lam_max = 2.000000`, `bf_viol = 0.00e+00`**.
  - **`Q_H^+` (`441` states, `6,370` edges, `1,764` `w2→w2`):** **`lam_max = 2.000000`, `bf_viol = 0.00e+00`**.
  - **Verdict: `KILLED` (sealed at weight-2 depth).**

### 3. `M42-C` — Two-Scale `Rader-7` Split & Sanitized `T4-2` / `T4-3A` (`KILLED` as Frey signatures)
- `C_5` controls (`KF`, `KF_chiral`, `I_3(f)`): exact **`Q_orth(0.5) = 2.47e-33` (`= 0`)** and **`IS3_w = 0`**.
- `E_1` slow-shell fraction: `I_367 = 0.1109`, `I_1120 = 0.1201` vs `rand_maxIS_C7_5 = 0.1287` — **only suboptimal `I_1109` spikes at `0.2286`**.
- `M_{U^2}(0.5)` decays `I_1120 = 0.7000 → I_3686 = 0.6131 → I_12143 = 0.6023` toward `rand = 0.5000`; `IS3_w` winding matches random (`I_367 = 122,402` vs `rand = 124,958`). *(Note: `d8_M12143.txt` contains `12,144` rows — recorded faithfully.)*
- **Verdict: `T4-2` slice-descent and `T4-3A` winding retired as Frey-object signatures.**
