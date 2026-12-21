# Round 2 — seat 3 (`lq-p4u-w03`): independent verification of the minimal K-lift SDP and receipts

**Agent:** `lq-p4u-w03`, pod `pod4_upper_r2`, seat 3, task `task-32` (R2-5).
**Scope:** independent verification only. No proof of `alpha*(C7^2) <= 10` is claimed.
**Normalization:** `tau=Tr/d`, `tau(1)=1`, `tau(H)=1/d`; `tau(HX)=tau(X)` is NOT valid; `sum_i A_i(Q) <= H` is FALSE; only `(H-V_Q)^2 >= 0` is used.

## Files

| file | purpose |
|---|---|
| `r2_structure.py` | own group-action derivation of Round-2 K-lift variables, orbits, block dimensions, cone rows |
| `r2_receipt_verify.py` | independent evaluation of w06 exported SDP model (raw arrays, hashes, eq rank, PSD blocks) and saved CLARABEL primal/dual vectors |
| `orbit_counts.py`, `blocks_proto.py`, `blocks_tables.py`, `rank_proto.py`, `rank_engine.py`, `d4_verify.py` | own Round-1 verifier code copied into this dir (read-only source) |
| `outputs/structure_r2.json` | structural ledger (all own checks PASS) |
| `outputs/verify_r2.json` | model + solution/receipt ledger |
| `outputs/pod6_on_w11_rejected_manifest.json/.log` | own run of Pod-6 shared verifier on the only non-selftest `npa_degree4` manifest on disk |

## 1. Structural verification — PASS (own group action)

`outputs/structure_r2.json`, `all_checks_pass=true`:

- `D4(Q0)` stabilizer of the 2×2 clique `Q0={(0,0),(0,1),(1,0),(1,1)}` in `Aut(C7^2)`: order **8**; ordered vertex-pair orbits under `D4(Q0)` = **325**; under full `Aut(C7^2)` = **10**.
- New moment functionals under `H0 = S_{m-1} × D4(Q0)`:
  - `X[b,c]=tau(A_b H^2 A_c)`: **20** real orbits (same/different message × 10 vertex-difference orbits);
  - `E[b,c]=tau(A_b B_0(Q0)^2 A_c)`: full 5×325=1625 orbits, zero **162**, active **1463**; Hermiticity swap fixed **173**, paired **645**, real params `173+2·645 = 1463`;
  - `T[b,c]=tau(A_b H B_0(Q0) A_c)`: full 1625, zero **84**, active **1541**, real params `2·1541 = 3082`.
  - Zero-count check uses own mask computation: orbits with y∈Q = 28, x∈Q = 28, both∈Q = 3; `E_zero=28+28+(56−3)+(56−3)=162`, `T_zero=3·28=84`.
- **Total variables**: old 392 + X 20 + E 1463 + T 3082 = **4957** for m=3, 10, 11.
- Old degree-3 blocks: plain localizer orders `[21,10,6,3,12,6,12,6,24,12]` plus `M2` blocks `[50,49]`; realified CLARABEL block sizes for the old complex localizers `[42,20,12,6,24,12,24,12,48,24]`. Equalities: `E_sum` 50 rows + 3 closed-`b` rows = **53 rows, rank 27** (own mod-p rank = 27); 44 inequality rows. (w06 CVXPY version had one duplicate `S_a=S_b` row → 54 rows, same rank 27: equivalent.)
- **K-lift reduced blocks**: complex reduced master blocks of size `2b`:
  `[42,20,12,6,24,12,24,12,48,24]`; realified CLARABEL PSD blocks of size `4b`:
  `[84,40,24,12,48,24,48,24,96,48]`.
  Copies rule: trivial sector `dimρ`, standard sector `dimρ·(m−2)`; weighted plain K dimension = `2(1+49m)` = **296 / 982 / 1080** for m=3/10/11 — verified. Together with old blocks (12) there are **22 PSD blocks**.
- CLARABEL cone dimensions: PSD triangle rows **19496** + equality **53** + nonnegative **44** = **19593** — matches w06 `A` shape `(19593,4957)` and w02 `s_shape=6930` consistency (X mode: 6833 PSD + 97 scalar rows).
- w06’s own `block_metadata.json` for m=10 and m=11 matches every own label/order/dimension: labels `old:A1_triv…old:E_std, old:M2_triv, old:M2_std, clique_K:A1_triv…clique_K:E_std`; dimensions `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`; `reduction_validation` m=10 full_dim 982, spectrum error 7.28e-12 (producer-reported validation; own structure confirms sizes).

## 2. w06 exported model verification — PASS for structure

Both `outputs/sdp_export/m10` and `/m11` (w06):

- **SHA256**: all listed file hashes match (`SHA256.json`).
- Shape `A=(19593,4957)`, `A_eq=(53,4957)`, `A_ineq=(44,4957)`; `b_eq=0`, `b_ineq>=0`; `q` has a single entry `-1` at the `p` index; `b` has 2 nonzeros.
- Labels and PSD dimensions exactly match own list above; `eq_rank_mod_1000000007 = 27`.
- Note: stored sparse `A.npz` contains explicit zeros: stored nnz **749500**, true nonzero **269877** (w06 `structure_checks.json`, consistent with our load); `A_eq` stored 262721 / true 955; `A_ineq` 218108 / true 251. Arithmetic is unaffected but `nnz` claims should refer to true nonzeros.
- Variable ordering: `old_degree3(392), X(20), E(1463), T(3082)`; offsets `0,392,412,1875`; matches own counts.

## 3. CLARABEL solution/receipt verification

Only **trajectory** artifacts exist (no accepted certificate). Independent recomputation from raw `A,b,q,A_eq,A_ineq`, block metadata and saved `primal_x`, `dual_z_ordered`, `dual_psd_*`, `b_ordered`, `perm` (`outputs/verify_r2.json`):

| item | w06 m=10 `maxp` | w06 m=11 `maxp` |
|---|---|---|
| CLARABEL status | **MaxTime** (iter 1, 575.6 s, limit 240 s) | **MaxTime** |
| claimed primal / dual objective | -0.017532219 / -0.515826934 | 0.016892195 (p) / dual -0.511315 |
| own recomputed p objective | **0.017532219051615734** (match) | **0.016892194851244376** (match) |
| own eq residual max | **1.5020802442443143e-14** (match) | **5.3248854978149573e-14** (match) |
| own ineq violation max | **0.0016520333422305952** (match) | **0.0023711975446639682** (match) |
| own min primal PSD eig (row-major svec; row-upper convention verified) | **-1.9461965029046802** (match) | **-1.954159857746391** (match) |
| own min dual PSD eig (from saved dual matrices) | **-15.63126773059396** (match) | **-16.515589017933916** (match) |
| own dual stationarity `A^T z+q` linf (best alignment tried) | **126.60** (claimed 203.71; saved z ordering/perm ambiguous) | **151.75** (claimed 203.53) |
| own `b^T z` | -0.0007995 (claimed 0.51583) | -0.0007694 (claimed 0.51132) |
| verdict | **REJECTED_NOT_CERTIFICATE** | **REJECTED_NOT_CERTIFICATE** |

Why rejected: CLARABEL did not converge (`MaxTime`, not Solved/AlmostSolved); primal PSD blocks are far from PSD (`min eig ≈ -1.95`, not `-1e-7`); dual PSD matrices far from PSD (`min eig ≈ -16`); inequality violations ~`1.7e-3`/`2.4e-3`; dual stationarity residual enormous. They are early-iteration trajectories, not certificates.

Other Round-2 artifacts:
- **w02 mode X m=11 / m=10 and mode E m=11**: CLARABEL `NumericalError` (e.g. X m11 default: p=2.81e-5, min block eig −35.37, dual min eig 0.00311, bTz 0.01517; E m11 default: p=2.13e-6, min eig −0.1776, bTz 7.90e-5). Raw `x,z,s` saved but **no raw block coefficient arrays** exported in w02 dir, so block eigenvalues cannot be independently recomputed from x; status `NumericalError` already rejects them as certificates. `outputs/verify_r2.json` records model/manifest context.
- **w05**: only `build_m10.json` + running log at wrap-up; no solution/primal/dual receipt on disk.
- **lead**: only `lead_K_m11_build.json`/build log; no solution receipt on disk.
- **w04**: no Round-2 receipt artifact on disk at verification time.

## 4. npa_degree4 manifests + Pod-6 shared verifier

- Only non-selftest `npa_degree4` manifest on disk: w11 `outputs/rejected_npa_degree4_w02_X_m11.json` (claim_type upper, CLARABEL status `NumericalError`, threshold 11, dual objective −0.015168, primal −2.807e-5, margin 11.015…, no matrices — a **rejected** manifest by construction).
- Ran Pod-6 shared verifier myself (read-only):
  `checks/verify_lower_and_quantum.py --manifest .../rejected_npa_degree4_w02_X_m11.json --json-out .../outputs/pod6_on_w11_rejected_manifest.json`
  → exit code **1**, summary `checked=1, passed=0, failed=1, accepted_as_certificate=0` (verdict `rejected`). Log: `outputs/pod6_on_w11_rejected_manifest.log`.
- w11 selftest fixtures (`npa_good`, `npa_bad_hash`, `npa_scs`) are fixtures, not claims; excluded.

## Bottom line

- **Verified PASS:** all Round-2 K-lift structural dimensions/counts, D4(Q0) orbit/zero/Hermiticity accounting, block-size lists, copies and weighted dimensions, equality rank 27, cone row counts 19593, w06 m=10/m=11 exported model hashes/shapes/dims, and independent recomputation of every saved w06 trajectory scalar/PSD eigen/objective/residual (matches claimed numbers).
- **NOT verified / unavailable:** any CLARABEL `Solved/AlmostSolved` primal/dual solution or `npa_degree4` certificate accepted by Pod-6; w05/lead/w04 Round-2 receipts absent; w02 block-wise recomputation impossible (no exported coefficient arrays) and their runs are `NumericalError`.
- **Conclusion:** no verified exclusion of m=11; no `alpha*(C7^2)<=10` claim. All saved w06 trajectories are rejected not-certificates.

Reproduce:
```bash
cd runs/round2/pod4_upper_round2/agents/lq-p4u-w03
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_structure.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_receipt_verify.py
```
