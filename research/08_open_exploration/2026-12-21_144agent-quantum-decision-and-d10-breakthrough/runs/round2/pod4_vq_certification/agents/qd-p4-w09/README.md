# qd-p4-w09 — Round-2 independent primal/dual verification ledger for the V_Q-strengthened m=11 SDP

**Agent:** `qd-pod4/qd-p4-w09` (Round-2 task-44, Pod 4 `pod4_vq_certification`)
**Write dir:** `runs/round2/pod4_vq_certification/agents/qd-p4-w09/` (only writes here)
**Model audited:** `runs/round2/pod1_quantum_upper_vq/model/` (sign-corrected re-export, `VQ_MODEL_SHA256.json` exported_utc `2026-12-21T16:23:35Z`, file sha256 `ab7f1a54…`)
**Snapshot generated:** `2026-12-21T16:41:01Z`
**Verdict: NO certificate. No m=11 exclusion is certified by any candidate; the sign-corrected export passes the structural/hash audit and now carries the valid V_Q sign (A_vq = −R), but no dual candidate is dual-feasible with bᵀy ≤ 0 and no non-zero primal candidate is feasible on the valid model at 1e-5.**

---

## 1. Sign-convention audit (critical; pre-fix erratum + post-fix check)

Declared convention (`VQ_MODEL_INTERFACE.md` §4): in `A x + s = b, s ∈ K`, PSD rows store `A = −R` where `R x = svec(B(x))`, so the slack `s = b − A x = svec(B(x)) ⪰ 0`.

- **Pre-fix export (16:11:21Z, sha `d31132f7…`) — INVALID sign:** VQ rows `19496:33048` stored `A_vq = +R` (verified: `max|A_vq − R| = 0`, `max|A_vq + R| = 1.4e3`), while old rows follow `A = −R` (at the Round-1 no-VQ candidate `b − A x` is PSD up to SCS tolerance, min eig `−6.0e−5`). With `b_vq = 0` this made the exported VQ slack `−R x = −svec(K_V(x))`, i.e. the exported model enforced **K_V(x) ⪯ 0**, the opposite of the valid localizer `K_V(x) ⪰ 0`. The Round-1 `scs_vq_probe.py` had the same `+R` sign. **Recorded as erratum** in `outputs/verification_ledger.json` (`sign_convention_audit.history`).
- **Post-fix export (16:23:35Z, current files) — VALID sign:** `A_vq = −R` exactly (`max|A_vq + R| = 0`, `max|A_vq − R| = 1.4e3`; VQ rows equal `−R_stack` from `VQ_blocks_rowmajor.npz`). Therefore the exported slack `b − A x` on VQ rows is `+R x = svec(K_V(x))`, and the exported model enforces the valid `K_V(x) ⪰ 0`. This ledger's sign check is **dynamic** (it reports which orientation the on-disk files have).
- **At the Round-1 VQ candidate x (superseded, sign-independent check):** `K_V(x) = R x` has min eig `−2.126×10⁻⁶` (`VQ:A1_triv`, max `+5.773×10⁻⁶`), so the *valid* VQ violation is `−2.13e−6`; the *as-superseded-exported* slack `−R x` had min eig `−5.773e−6`. At the older non-VQ candidate `scs_aug_x`, `K_V(x)` min eig is `−2.399e−2` (`VQ:A1_triv`) — the V_Q localizer really does cut that point.
- **No claim/certificate from the superseded export is accepted.** All numbers in this ledger are recomputed from the current corrected files; dual candidates are evaluated against **both** row-sign orientations.

## 2. Certificate semantics (what would count)

Conic model (canonical 749-equality export): `min cᵀx s.t. A x + s = b, s ∈ K`, with `K = {0}^749 × R_+^44 × PSD(32 blocks)`, `c = q = −e_0`, `p := x[0]`.
- Objective sign: `qᵀx = −p` (verified exactly; `obj = −p`, optimal `p = −pobj`). `p` is capped by `49 p ≤ 1` (ineq row 1; `b_ineq` nonzero only at row 1 = 1). `b_psd` nonzero only at row 3444 = 1 (`old:M2_triv` constant).
- Dual: `max −bᵀy s.t. Aᵀy + c = 0, y ∈ K*` (`y_eq` free, `y_ineq ≥ 0`, each dual PSD block `⪰ 0`). Weak duality: for dual-feasible `y`, `p ≤ bᵀy`.
- **Exclusion certificate for m=11 (valid model only):** dual-feasible `y` with `bᵀy ≤ 0` (strict `< 0` for margin) ⇒ `max p ≤ 0` ⇒ no feasible point with `p = 1` ⇒ homogeneous cone `C_VQ ∩ {p=1} = ∅`; equivalently a Farkas ray `y ∈ K*, Aᵀy = 0, bᵀy < 0`. A small positive `p` (e.g. `1.7e−4`) or a positive dual bound `bᵀy > 0` is **not** an exclusion certificate.
- A primal point with `p = 1` and zero residuals on the valid model would *refute* the strengthened exclusion. None exists in the ledger.
- Thresholds used here: float64 residual/eigen tolerance `1e-8` (and `1e-5`/`1e-6` noted explicitly); these are numerical checks, **not exact/rational certificates**.

## 3. Explicit candidate ledger

Full per-block tables are in `outputs/verification_ledger.json`; captured narrative in `outputs/ledger_summary.txt` / `outputs/ledger_captured.txt`.

### 3.1 Primal candidates
| candidate (sha256 prefix) | p = x₀ | eq max‖A₇₄₉x‖∞ | ineq max viol. | old-block min eig | valid K_V min eig | feasible @1e-5? |
|---|---:|---:|---:|---:|---:|---|
| `r1_pod1_scs_vq_x` (`fd2f5cf5…`) | 1.697388e−4 | 4.965e−8 | 1.624e−8 | −1.277e−5 (`old:M2_triv`) | −2.126e−6 (`VQ:A1_triv`) | no |
| `r1_pod1_scs_aug_x` (`9f2f74ff…`) | 2.040780e−2 | 1.356e−2 | 3.655e−9 | −6.025e−5 (`old:E_triv`) | −2.399e−2 (`VQ:A1_triv`) | no |
| `r1_pod1_scs_probe_x` (`aef2fbd5…`, reduced 4378→4957 via old `reduction_map T`) | 2.040545e−2 | 4.272e+0 | 0 | −5.306e−5 (`old:E_triv`) | −4.262e−2 (`VQ:A1_triv`) | no |
| `r2_pod4_w06_maxp_block22_x` (`705de003…`) | 0 | 0 | 0 | 0 | 0 | trivial zero vector (solver `NumericalError`; **not a candidate**) |
| `r2_pod4_w06_maxp_block10_22_x` (`7e6e2b4d…`) | 0 | 0 | 0 | 0 | 0 | trivial zero vector (solver `NumericalError`; **not a candidate**) |

- The Round-1 VQ candidate is a **non-converged SCS iterate**: it violates `old:M2_triv` at `−1.277e−5`, `clique_K:A1_triv` at `−3.95e−8`, and the valid VQ block by `−2.13e−6`; it is neither a primal-feasible point nor a certificate. Its `p = 1.697e−4` is the reported SCS `pobj = −1.697e−4` in magnitude (objective sign consistent).
- `r1_pod1_scs_aug_x` was solved on the 746-equality tightened basis (no sum-rule augmentation), so it violates the 793/749 augmented equality system (`1.36e−2`); it also violates the VQ localizer (`K_V` min eig `−2.399e−2`). `r1_pod1_scs_probe_x` is the older cleaned-model iterate (would need the old 4378-col map; violates augmented equalities by 4.27 and VQ by `−4.26e−2`).

### 3.2 Dual candidates
| candidate | len y | bᵀy (bound p ≤ bᵀy) | y_ineq min | dual-PSD min eig | stationarity ‖Aᵀy+c‖∞ (valid orientation) | stationarity (superseded +R orientation) | conclusion |
|---|---:|---:|---:|---:|---:|---:|---|
| round-1 saved y in `r1_pod1_scs_vq_x` (probe-746 model) | 33838 | **+8.491003e−5** | −7.1e−21 | −8.74e−16 | 3.134e−5 (only on superseded probe orientation; on current valid orientation 8.773e+2) | 3.134e−5 | not dual feasible at 1e-8/1e-6; not exclusion (`bᵀy > 0`) |
| `r2_pod4_w07_dual_y` | — | — | — | — | — | — | file **withdrawn/renamed** by w07 during the audit (was sha `f50af585…` = now `dual_candidate_legacy_wrong_sign.npz`) |
| `auto: …/qd-p4-w07/outputs/dual_candidate_legacy_wrong_sign.npz` | 33841 | **+8.491003e−5** | 0.0 | −2.59e−16 | 8.773e+2 (fails) | 9.786e−11 (passes) | dual feasible only for the superseded +R orientation; NOT feasible for the valid model; `bᵀy > 0` so not exclusion even there |

- **The legacy w07 dual y** is dual-feasible (within float64) only for the **superseded +R export**; on the valid (corrected, `−R`) model its stationarity residual is `8.77e+2` (VQ-block dual contributions change sign), so it cannot be used for the valid relaxation. Its objective gives `p ≤ +8.491e−5`, far from the `bᵀy ≤ 0` exclusion threshold.
- **No dual candidate in the ledger is an exclusion certificate** (`bᵀy ≤ 0`) for either orientation.

## 4. Auto-discovered candidate iterations (snapshot, not official claims)

`verify_vq_ledger.py` also scans round-2 pod1/pod2/pod4/pod6 outputs for `.npz` arrays shaped like primal `x` (4957 or 4208) or dual `y` (33841/33838) and evaluates them on the current model. At snapshot time 20 files were found (13 non-zero primals + 7 zero/smoke + 1 dual legacy); full table in the JSON. Key rows (all **not feasible** on the valid model at strict tolerance; listed for cross-team visibility, provenance is the producing agent's):

| auto-discovered file (relative to `runs/round2/`) | p | eq max | ineq viol | old min eig | valid K_V min eig |
|---|---:|---:|---:|---:|---:|
| `pod1_quantum_upper_vq/agents/qd-pod1/outputs/scs_longF1_xy.npz` | 1.846066e−4 | 5.83e−8 | 2.00e−8 | −1.503e−5 | −3.193e−6 |
| `pod1_quantum_upper_vq/agents/qd-pod1/outputs/scs_long1_xy.npz` | 3.888005e−4 | 1.6e−22 | 7.30e−8 | −6.004e−5 | −5.476e−5 |
| `pod1_quantum_upper_vq/agents/qd-p1-w17/outputs/scs_vq_feas_p_1e-3_x.npz` | 1.000000e−3 | 3.4e−20 | 3.11e−9 | −2.646e−7 | −1.02e−14 (near-feasible within 1e-5; **not** exact feasible, p>0) |
| `pod1_quantum_upper_vq/agents/qd-p1-w17/outputs/scs_vq_feas_p_cap_x.npz` | 2.040816e−2 | 3.2e−16 | 0 | −4.054e−4 | −3.781e−5 |
| `pod1_quantum_upper_vq/agents/qd-p1-w17/outputs/scs_vq_elastic_cap_x.npz` | 2.040817e−2 | 7.3e−16 | 5.62e−5 | −1.853e−4 | −5.64e−5 |
| `pod1_quantum_upper_vq/agents/qd-p1-w07/outputs/smoke_maxp_xy.npz` | 2.828885e−2 | 3.5e−18 | 3.86e−1 | −3.465e−2 | −1.436e−4 |
| `pod2_vq_model_cert/agents/qd-pod2/outputs/lead_scs_corrected_x.npz` | 2.040828e−2 | 1.65e−7 | 5.83e−6 | −1.184e−4 | −1.056e−6 |
| `pod4_vq_certification/agents/qd-p4-w07/outputs/scs_corrected_xy.npz` | 2.040302e−2 | 6.33e−8 | 1.74e−7 | −2.124e−4 | −2.643e−9 |
| `pod4_vq_certification/agents/qd-p4-w12/out/scs_corrected_sign_x.npz` | 2.041013e−2 | 3.71e−8 | 9.62e−5 | −9.671e−5 | −2.685e−10 |
| `pod4_vq_certification/agents/qd-p4-w06/outputs/maxp_block22_VQ_A1triv_signfix_clean_solution.npz` | 2.040772e−2 | 6.9e−10 | 6.91e−8 | −95.97 | −39.34 |
| `pod4_vq_certification/agents/qd-p4-w16/outputs/lp_highs_x.npz` | 2.040816e−2 | 0 | 0 | −0.1888 | 0 |

Zero vectors (trivial, `p=0`, not candidates): w06/w07 `homog_red_long_*_BADZERO`, w08 bench arrays, `clarabel_feas_p1_full*_solution` and `direct_clarabel_x`, etc. The snapshot is time-stamped; later teammate files may appear after it.

## 5. Model integrity checks (all independent recomputations)

- **Hash manifest:** all 21 files listed in `VQ_MODEL_SHA256.json` match their on-disk sha256 (`all_match=True`, `exported_utc=2026-12-21T16:23:35Z`).
- **Structure:** `A_psd` shape (33048, 4957), 32 blocks, dims `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`, `Σ d(d+1)/2 = 33048`; labels 22 old/K + 10 VQ; `A_eq749` shape (749,4957) (int64 on disk), `A_eq793_all` (793,4957), `A_ineq44` (44,4957); `b_psd` nonzero only row 3444 = 1; `b_ineq` nonzero only row 1 = 1; `q` nonzero only row 0 = −1.
- **svec convention:** fixture round-trip max err `0.0`; column-major permutation equals the blockwise formula `(j outer, i≤j)`; `A_psd_col == A_psd_rowmajor[perm]` (max abs diff 0) and same for the reduced matrices.
- **Reduced parameterization `VQ_T_4208_float.npz` (4957×4208):** `A_eq793·T = 0` exactly, `A_eq749·T = 0`; `A_psd_red = A_psd·T`, `A_ineq_red = A_ineq·T`, `q_red = Tᵀq` (all max abs diff 0).
- **Equality basis:** `A_eq749` is exactly the row subset `A_eq793_all[keep]` (`keep = VQ_eq749_row_indices.npy`, 749 rows).

## 6. Files and reproduction

| file | contents |
|---|---|
| `verify_vq_ledger.py` | main ledger generator: model hash/structure/sign audit, certificate semantics, primal/dual evaluation of explicit candidates, auto-discovery; writes `outputs/verification_ledger.json`, `outputs/ledger_summary.txt` |
| `scs_crosscheck.py` | optional bounded SCS cross-check script (row-major; valid vs superseded orientation); **delivered but NOT executed** because the finalize-now order arrived before launching it |
| `outputs/verification_ledger.json` | full machine-readable ledger (per-block eigenvalues, dual residuals, hashes, semantics) |
| `outputs/ledger_summary.txt`, `outputs/ledger_captured.txt` | readable ledger + captured stdout |
| `outputs/ledger_captured.err` | captured stderr (empty) |
| `README.md`, `submission.json` | this report and structured submission |

Reproduce (from any cwd; paths are derived from `__file__`):
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_vq_ledger.py
```
(No `__pycache__`, no binaries; only writes under this agent's directory.)

## 7. Limitations / honest scope

- Float64 verification only; no exact rational/interval certificate exists or is claimed.
- No fresh CLARABEL/SCS solve was launched (finalize-now order: "stop new runs"); the SCS cross-check script is provided unexecuted. The numerical evidence audited here is residual/eigen recomputation on the candidates that exist on disk.
- Auto-discovered candidates are other agents' in-progress files; they are reported for visibility, not endorsed, and their provenance is not audited here (w18 owns provenance).
- The Round-1 VQ candidate was produced on the superseded (invalid-sign) probe model; it is near-zero on `K_V` in both directions (`−2.13e−6 … +5.77e−6`), so the sign fix changes only its `O(1e−6)` violation but invalidates its dual attribution.
- The corrected model's optimisation behaviour (whether `max p` actually drops below `~0.02` / reaching `bᵀy ≤ 0`) is **not established** by the candidates in this ledger: all corrected-sign SCS iterates found at snapshot have `p ≈ 0.02` (≤1e-3 only for one near-feasible point with `p=0.001` and residual `−2.6e−7`), and no dual has `bᵀy ≤ 0`.
