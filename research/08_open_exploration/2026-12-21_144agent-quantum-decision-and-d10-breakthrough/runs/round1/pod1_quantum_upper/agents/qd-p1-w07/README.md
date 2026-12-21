# qd-p1-w07 — primary CLARABEL solver seat (cleaned symmetry-reduced m=10/m=11 K-lift)

| field | value |
|---|---|
| pod / tree | `pod1_quantum_upper` / `tree-a7e8c2de89848c9d` |
| shared task | `task-35` |
| campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| role | primary CLARABEL seat for the cleaned, symmetry-reduced, explicit-zero-free, feasibility/Farkas m=10/m=11 degree-4 clique-localizer SDP |
| status | **honest negative: NO certificate; cleaned reduced m=11 K-lift appears FEASIBLE near p=1/49 (SCS diagnostic only); CLARABEL did not complete an iteration on the cleaned model** |
| solver discipline | CLARABEL only for any certificate (none produced); SCS used only as labelled diagnostic; `CUDA_VISIBLE_DEVICES=""`, pinned Python `-B -W error`, single-threaded BLAS |

## Bottom line

**`alpha*(C7 ⊠ C7) ∈ {10,11}` remains undecided; this seat proves no upper bound.**
The cleaned, symmetry-reduced degree-4 clique-localizer `K`-lift at `m=11` does
**not** appear to produce a Farkas infeasibility certificate: SCS diagnostics on
both the lead's 4,378-variable cleaned model and the 746-equality augmented
model reach `p ≈ 0.020408 ≈ 1/49` with matching primal/dual objectives and
`min PSD eig ≈ -5e-5 … -6e-5` (inaccurate, time-limited solves — **not**
certificates). CLARABEL on the cleaned reduced model did not finish one
interior-point iteration in the finalize window under the heavily loaded host
(load average 80–186 on 8 cores). No CLARABEL `x/z/s` arrays or solver receipts
exist for the cleaned model from this seat.

## What I did

### 1. Identity derivation (exact, reproducible)

Read-only inputs: prior `lq-p4u-w06/outputs/sdp_export/m{10,11}/` (A, b, q,
block_metadata; 4,957 variables = 392 old + 20 X + 1,463 E + 3,082 T; 22 PSD
blocks with realified dims
`[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`;
A `19593×4957`, stored nnz 749,500 vs **true nnz 269,877** after dropping
explicit zeros; 19,496 svec PSD rows + 53 zero rows + 44 nonneg rows).

Derived and verified with `scripts/identities.py` / `scripts/explore_identities.py`:

* **552 missing exact-zero rows** — for `M[b,c]=τ(A_b W A_c)` (`W∈{H², H B_0, B_0²}`),
  if `b,c` have different messages and confusable vertices then `A_b A_c=0`
  gives `M[b,c]=τ(W A_c A_b)=0`. This gives **X 3** (`orbits [0,1,4]`, columns
  `[392,393,396]`), **E 177**, **T 372** scalar zero rows. This matches
  w01's and the lead's `reduction_summary.json` zero columns exactly.
* **Degree-4 sum rules** — `Σ_u A_{i,u}=H` implies for fixed `b=(i,u)` that
  `Σ_{c∈message k} M[b,c]` is independent of `k` for `M∈{X,T,E}` (and
  first-index sums for `T`; complex identities split into real+imag rows).
* **Cross rules (w04)** — `Σ_{s,t} E[s,t] = Σ_{w,w'∈Q0} X[(0,w),(0,w')]`
  (`=τ(H B_0² H)=τ(B_0 H² B_0)`) and `Σ_{s,t} T[s,t] = 4 Σ_u X[(0,u),(0,0)]`
  (`=τ(H³ B_0)=4τ(H³ A_0^0)`), valid by trace cyclicity and symmetry.

Modular ranks (prime `2147483647`; `outputs/identity_counts_summary.json`):

| family | rows m=10 | rank m=10 | rows m=11 | rank m=11 |
|---|---:|---:|---:|---:|
| old (closed b + E_sum) | 35 | 27 | 35 | 27 |
| X (3 zeros + 1 sum rule) | 103 | 4 | 113 | 4 |
| E (177 zeros + 54 sum rules) | 1023 | 231 | 1099 | 231 |
| T (372 zeros + 112 sum rules) | 1074 | 484 | 1152 | 484 |
| **total** | | **746** | | **746** |

So the tightened equality system has rank **746** and **4,211** free variables
(`4,957 − 746 = 4,211`). This matches the lead's independently built augmented
basis (`A_aug_labels.json`: `old 27 + zero 552 + SX 1 + SE 54 + ST 60 + ST2 52 = 746`).

Adding w04's 188 sum-rule candidate rows adds **3** independent cross dimensions
(w04 rows 173 `cross_E(i=0,j=0)`, 178/179 `cross_T(i=0,j=0)`): w07 rank 719,
w04 rank 170, union rank **722**; with the 27 old equalities total **749**,
free **4,208**.

**Sanity check that the extra equalities are not vacuous:** the lead's SCS
candidate for the weaker 4,378-variable model (no sum rules; `scs_probe_x.npz`)
violates the valid w07 degree-4 identities by up to `0.0381` (X), `0.1484` (E),
`0.0154` (T) — so it lies outside the tightened model's affine space. A
separate SCS run by the lead on the 746-equality augmented model
(`scs_aug_probe.json`) satisfies those equalities to `1.24e-8` while still
reaching `p≈0.020408` with `min PSD eig≈-6.0e-5`, i.e. the tightened model
also appears feasible.

### 2. Cleaned reduced model (lead, read-only) and CLARABEL timing diagnosis

Lead's cleaned reduced m=11 data: `agents/qd-pod1/outputs/Ared.npz`
(`19593×4378`, nnz **276,629**, zero eq rows after T-substitution; rows = 44
nonneg + 22 PSD blocks; 552 zero columns and 27 old equality pivots eliminated),
`bord.npy`, `qred.npy` (`qred=-e_p`), `reduction_map.npz` (`T` 4957×4378),
verified independently by w17 (`reduction_verification.json`).

CLARABEL (`0.11.1`, direct Python API) timing diagnosis on the cleaned model
(as measured by the lead and relayed to this seat; no JSON/log file was saved
in `qd-pod1/outputs` at finalize time):

* setup **15.5 s**; **no iteration completed within 75–90 s**;
* CLARABEL chordal decomposition **22 → 40 PSD cones**;
* solver-internal **7,386 variables, 22,221 constraints, 282,645 nnz**;
* prior unreduced full-K reference: `MaxTime` after 1 iteration at **577/589 s**
  wall (m=10/m=11), primal min eig −1.954, dual min eig −16.52.

**Diagnosis:** explicit-zero removal (749,500 → 269,877 stored nnz) and
eliminating 579 columns are structurally clean but do not reduce the dense
svec PSD row block (19,496 rows; largest realified block 96×96 = 4,656 svec
rows), which dominates the KKT factorization. On this host (8 cores, load avg
80–186 from the concurrent campaign) one iteration costs minutes, so direct
CLARABEL on the cleaned model cannot converge within the finalize window. No
CLARABEL run was started after the lead's FINALIZE instruction.

### 3. SCS diagnostic evidence (NOT certificates)

All values below are SCS 3.4.0 runs by the lead or w17, or raw checks thereof
(read-only files in `qd-pod1/outputs/` and `qd-p1-w17/outputs/`):

| run | model | iters / time | status | p | dual obj | eq/ineq viol | min PSD eig |
|---|---|---|---:|---|---:|---|---:|
| lead `scs_probe.json` | weak 4378-var | 8828 / 200.3 s | inaccurate, time limit | 0.020405447 | −0.020402964 | 0 / 0 | −5.306e-5 |
| lead `scs_candidate_raw_check.json` | raw w06 export re-eval | — | diagnostic | 0.020405447 | — | eq 7.4e-18, ineq 0 | −5.306e-5 |
| w17 `scs17_maxp180.json` | weak 4378-var | 6324 / 180.5 s | inaccurate, time limit | 0.020405946 | −0.020403919 | eq 0, ineq 0 | −5.261e-5 |
| lead `scs_aug_probe.json` | tightened, 746 eq | 2861 / 181.6 s | inaccurate, time limit | 0.020407797 | −0.020407202 | eq 1.24e-8, ineq 3.7e-9 | −6.025e-5 |
| lead `homog_feas_probe.json` | homogeneous cone ∩ {p=1} | 1850 / 46.2 s | solved (inaccurate) | 1.0 | — | p resid 7.3e-9, ineq 4.8e-4 | −6.343e-4 |

`p ≈ 1/49 = 0.020408163…` minus `O(1e-7)`, primal≈dual, and min eigen `O(1e-5)`
on blocks with max eig `~1.45`. **Interpretation:** the `m=11` degree-4
clique-localizer `K`-lift is most likely **feasible at p=1/49**, so it cannot
exclude `m=11`; no Farkas infeasibility certificate exists for this relaxation.
This is a diagnostic inference, not a proof; SCS status is inaccurate and
time-limited, and no rational/interval dual or exact primal was obtained.

## Files

| file | contents |
|---|---|
| `scripts/explore_identities.py` | initial derivation + modular rank counts for m=10/11 |
| `scripts/identities.py` | reusable zero-row + sum-rule row generator (imports prior w06 `clique_localizers.py` read-only) |
| `scripts/build_clean_model.py` | **unexecuted prototype** for exact rational RREF/nullspace clean model (superseded by lead's clean/augmented exports; not used for claims) |
| `scripts/finalize_receipt.py` | cheap reproducible finalizer: modular ranks, union with w04, SCS-candidate residual check, receipt assembly |
| `outputs/identity_counts_m10.json`, `outputs/identity_counts_m11.json` | per-family rank counts |
| `outputs/identity_counts_summary.json` | m10/m11 ranks, w04 union rank (+3), lead augmented basis match, SCS weak-candidate identity residuals |
| `outputs/clean_model_receipt.json` | complete receipt: model counts, identity counts, CLARABEL timing diagnosis, SCS diagnostic evidence (clearly labelled NOT certificate), conclusion, file SHA-256s, reproduce commands |
| `notes/` | empty |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/explore_identities.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_receipt.py
```

## Honest limitations / next steps

* No CLARABEL certificate or solution on the cleaned model; CLARABEL per-iteration
  timing on this loaded host prevents a direct solve. A run on an unloaded host
  (or a much smaller valid submodel) would be needed to get a CLARABEL receipt.
* SCS evidence is diagnostic only and cannot be used as an upper-bound claim;
  `p≈1/49` feasibility implies the degree-4 clique `K`-lift alone is too weak to
  decide `m=11`. Stronger valid constraints (e.g. the full degree-4 NPA moment
  matrix or additional clique/site localizers) would be needed to attempt an
  exclusion.
* The tightened sum-rule model (746 or 749 equalities) is if anything *stronger*
  than the lead's 4,378-var model; its SCS diagnostic still appears feasible at
  `p≈1/49`, so the honest conclusion (no exclusion from this relaxation) holds
  for both.
* `alpha*(C7⊠²)∈{10,11}` unchanged; no Theta(C7) corridor move.
