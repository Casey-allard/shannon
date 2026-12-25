# Move 43 — FLT Frey-Object Dual Certification, `H_9^{2,3,4}` Analytic Kronecker `odd-F_1`, Tight `B49` `Cbar_7^2`, Scorecard & Lean-4 Specs

| Field | Value |
| :--- | :--- |
| Status | **closed** (`PASS 23/23, 0 FAIL`, zero-shared-code zero-matmul verifier [`checks/verify_move43.py`](checks/verify_move43.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Question | Execute Convocation 10 Move 43 (`M43-A/B/C`) strictly zero-matmul (`AST: 4 files / 13,246 nodes / 0 violations`; `[EXT-CONIC]` solver calls labeled): (A) exact HiGHS dual supporting-hyperplane certs on `I_5`/`H_3`, `B_n` `p(0)` ceiling, and exact `T2-Ribet-1 A3` defect table `I_10..I_1120` vs `C_5` controls; (B) matrix-free C99/OpenMP Kronecker `odd-F_1` dual & analytic `M_k(1/k) >= J_{9^k}` theorem on `H_9^{2,3,4}` + tight `B49` `Cbar_7^2` (`chordal_decomposition_enable=False`); (C) cross-move unification scorecard & copy-ready Lean-4 theorem specs (`ShannonC7/` untouched). |
| Builds on | [`Move 41`](../2026-12-24_move41-frey-first-strike/README.md) · [`Move 42`](../2026-12-24_move42-frey-contradiction-sharpening/README.md) · [`Convocation 10 Blueprint`](../2026-12-24_convocation10-flt-contradiction-frey-object-review-board/memos/06_A2_conv10_flt_blueprint.md) |
| Assumption it breaks | Replaces heuristic/unconstrained fixed-`k` arguments with exact HiGHS supporting-hyperplane dual certificates, exact `H_0[diag+E] > 0` Kronecker tensor monotonicity, and `chordal_decomposition_enable=False` `B49` brackets strictly verified against `C_5`, `C_5^4 KF_chiral`, and `C_5^6 I_3(f)`. |

## Track Verdicts & Key Results

### 1. `M43-A` — Branch A Dual Supporting Hyperplanes & `T2-Ribet-1 A3` (`PASS`, `0.21 s` on `wick`)
Receipt: [`m43a_branch_a_dual_cert_out.json`](m43a_branch_a_dual_cert_out.json) · Script: [`m43a_branch_a_dual_cert_wick.py`](m43a_branch_a_dual_cert_wick.py)
- **`B_n` exact `p(0)` maximum (HiGHS):**
  - `C_5`: `n=2: 0.200000`, `n=3: 0.089443`, `n=4: 0.040000` (all `ratio_vs_vt^-n = 1.000000`).
  - `C_7`: `n=2: 0.090852`, `n=3: 0.027384`, `n=4: 0.008254` (all `ratio_vs_vt^-n = 1.000000`).
- **Exact supporting-hyperplane dual certs (`min t` s.t. `t - sum lam_k A_{k,x} >= 1_S(x)`):**
  - `I_5` (`C_5^2`, `5v`, `8` real `B_0\{0}` chars): **`max_p(S) = 1.000000000000`** (`exact = True`, `l2 = 0.2`, `1.7100×` above `5^{-4/3}`).
  - `H_3` (`C_7^3`, `49v`, `124` real `B_0\{0}` chars): **`max_p(S) = 1.000000000000`** (`exact = True`, `l2 = 1/49 = 7^{-2}`, **`ratio = 1.0000`**).
- **Exact `T2-Ribet-1 A3` disjoint-slice defect (`K_{u1}(0)=1, K_{u1}(±1)=u_1, else 0`):**
  - `C_5` controls: `C5_I5: 5.55e-17`, `C5_4_KF: 5.55e-17`, `C5_4_KF_chiral: 5.55e-17`, `C5_6_I3f: 8.33e-17` (`res/bnd <= 5.91e-9`).
  - `C_7` witnesses (all strictly `<= 1.0`): `I_10: 0.118055`, `I_33: 0.088214`, `I_108: 0.063259`, `I_367: 0.072239`, `I_1109: 0.145813`, `I_1120: 0.087974`.

### 2. `M43-B` — `H_9^{2,3,4}` Kronecker `odd-F_1` Dual & Tight `B49` `Cbar_7^2` (`PASS` analytic + `B49`; `k=4` Lanczos residual disclosed, `186.73 s` on `wick`)
Receipt: [`m43b_h9_pow4_oddf1_and_b49_out.json`](m43b_h9_pow4_oddf1_and_b49_out.json) · Script: [`m43b_h9_pow4_oddf1_and_b49_wick.py`](m43b_h9_pow4_oddf1_and_b49_wick.py)
- **`H_9` exact Lovász/Schrijver handle duals (`[EXT-CONIC] CLARABEL`, `chordal_decomposition_enable=False`):**
  - `vt(H_9) = 3.31353862`, `vt'(H_9) = 3.30851852`, `H_1'[1,4] = -0.178818`, `max_other_ebar = 7.81e-11`.
  - **Key exact sign result:** `H_0[diag ∪ E]` lies in **`[0.065580, 3.313539]`** (strictly positive!), guaranteeing `odd_F1_nonpos_auto = True` identically for ALL `k >= 1`.
- **Analytic theorem `M_k(1/k) = (1/k) sum_j H_0^{ox j} ox H_1' ox H_0^{ox (k-1-j)} >= J_{9^k}`:**
  - `k=2` (`81v`, `m=120`): `diag = 10.962904`, `rt = 3.31102762`, `k*gap = 0.005022`, Lanczos `a1=0: min_eig=-4.86e-10 (res=3.05e-14)`, `a1=1/2: min_eig=-5.57e-11 (res=2.84e-14)`, `a1_max = 0.500244 (min_eig=-8.60e-6, res=2.40e-14)`.
  - `k=3` (`729v`, `m=200`): `diag = 36.326005`, `rt = 3.31186441`, `k*gap = 0.005023`, Lanczos `a1=0: min_eig=-5.90e-10 (res=2.02e-8)`, `a1=1/3: min_eig=7.21e-6 (res=3.56e-4)`.
  - `k=4` (`6,561v`, `m=240`): exact analytic `diag = 120.367622`, `rt = 3.31228288`, `k*gap = 0.005023` *(disclosure: `k=4` Lanczos at `m=240` remained unconverged with `res = 0.181 / 0.257`, so only the exact analytic `M_4(1/4)` bound is claimed, not a numerical `a1_max > 1/4`)*.
  - 2-factor `D_E` coupling probe (`b2 in {-0.5,-0.25,-0.1,0.1,0.25,0.5}`): **`b2 = 0.0` optimal at every `k`**.
- **Tight `B49` `Cbar_7^2` (`chordal_decomposition_enable=False`):**
  - **`[4.2400638, 4.2400639]`** (`width = 6.10e-8`), **`root = [2.0591415, 2.0591415] < vt(Cbar_7) = 2.1099163`**.
  - Certificates: `lb_cert = SCS_1e-7:optimal_inaccurate`, `ub_cert = CLARABEL_1e-8:infeasible`.

### 3. `M43-C` — Unification Scorecard & Lean-4 Theorem Specs (`PASS 18/18` internal consistency, `0.005 s` local)
Receipt: [`m43c_scorecard_out.json`](m43c_scorecard_out.json) · Script: [`m43c_unification_audit.py`](m43c_unification_audit.py) · Specs: [`LEAN4_SPECS.md`](LEAN4_SPECS.md) (`ShannonC7/` untouched)
- Consolidates Moves 40–43 exact JSON receipts into a 12-row post-Move-43 Distance-to-Proof Scorecard (`18/18` cross-move consistency checks `PASS`).
- Packages 9 proved / exact landmark theorems into copy-ready Lean-4 specifications strictly inside this campaign folder.

## Closing Summary

Corridor unchanged (`3.258840066218353 <= 3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`; both `<` and `=` remain open). Moves 41–43 cleanly retired `RLT-3 A2`, `Cay(S_7)` shift-gap universality, `Track M` multi-fiber coupling, `Karp M_1` (`w <= 2`), `T4-2`, and `T4-3A`, leaving two concrete live frontiers:
1. **Branch A:** `Rader-7` `||p||_2^2 <= 7^{-2n/3}` (survives through `P_5 / P_5^stat`, `H_3` exact hyperplane `t*=1.0`) and `T2-Ribet-1 A3` disjoint-slice descent (`res/bnd <= 0.1458`).
2. **Branch B:** Full `Z_2^4` `H_9^4` `odd-F_1` (`966`-var) joint SDP (since the full `Z_2^k` SDP beats the 1-parameter `M_k(1/k)` family by `2×–3×`: `k*gap` `0.009775 -> 0.014306` vs `0.005023`), plus higher-level `B49`/tracial `NPA` checks beyond `Cbar_7^2 = 2.0591415`.
