# qd-p2-w21 — Round-2 Pod-2 independent audit harness + final census

- **Agent:** `qd-p2-w21`
- **Pod:** `pod2_vq_model_cert` (Round 2, task-42)
- **Assignment:** Independent audit harness + final census for Pod-2 round 2
- **Status:** audit complete; **no certificate claim; no m=11 code; SCS diagnostics only**
- **Final census timestamp:** `2026-12-21T16:49:06Z` (`outputs/census.json`, `outputs/leaderboard.json`)

## 1. Corrected V_Q model audit (`scripts/kv_audit.py` → `outputs/kv_model_audit.json`)

Audited Pod-1's corrected model under
`runs/round2/pod1_quantum_upper_vq/model/` against `VQ_MODEL_SHA256.json` and the
(errata-updated) `VQ_MODEL_INTERFACE.md`.

**PASS (final corrected 11:22–11:23 ET export):**

- **Hashes:** 21/21 model files match manifest SHA-256 and byte sizes; 21/21
  interface table entries match on-disk bytes.
- **Structure:** 32 PSD blocks = 22 old + 10 `VQ:*`; total svec rows **33,048**
  (19,496 old + 13,552 VQ); block dims `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`;
  all 10 VQ blocks have `nreal = 4b` and `rows = nreal(nreal+1)/2`; sparse
  `Apsd_rowmajor`/`colmajor` nnz 3,463,538, colmajor = rowmajor[perm] exactly
  (perm a permutation, max diff 0.0); `A_red = A_full @ T` exactly (max diff 0.0),
  `Aeq793 @ T = 0` exactly, `Aeq749` is the selected 749-row subset of `Aeq793`
  (diff 0), `Aineq_red = Aineq @ T` exactly, `q_red = T^T q`, `b` vectors identical,
  `b_psd` nonzero only at row 3444 (=1), `b_ineq` row 1 (=1), `q=-e_0`;
  T entries are multiples of 1/8 (`max|T|=48`).
- **Sign/slack convention (corrected):** all 10 VQ tail row blocks satisfy
  `A_vq = -R` (max `|A+R| = 0.0`; `|A-R|` = 1400.82 for A1_triv etc.);
  reduced VQ tail satisfies `Ared_vq = -R T` (max `|Ared + R T| = 0.0`),
  colmajor tail is `-R` permuted; slack `s = b - A x` at the Round-1 SCS point
  reconstructs `+svec(K_V)` and matches `R x` to 2.22e-16. The 22 old blocks also
  follow `A=-R` and give the expected small solver-tolerance negative eigs.
- **Independent full-space rebuild** (our own code from prior w06 definitions,
  no Pod-1 scripts imported): `K_V` 1080×1080 Hermiticity error 0.0,
  **min eig = -0.042622297477293514**, max eig 2.6737433987330474, 14 eigs < -1e-6;
  `K_0` min eig **-1.6185921796222306e-17** at `p=0.020405447160986193`.
  Exported 10 float32 blocks at the same point give union min eig
  **-0.042622297525739844** (difference 4.84e-11 from float32 block rounding);
  all 10 block spectra agree with the intended `R x` (max svec diff 2.22e-16).
- **Mathematical validity:** `K_V = [[L_H2,L_HVQ],[L_VQH,L_VQ2]]` is the Gram matrix
  of `{H w}`, `{V_Q w}` in the `τ(·)` inner product, hence `K_V ⪰ 0` for every
  protocol; it uses only H², HV_Q, V_Q² and does not impose the invalid
  `L_{R_Q}`/`R_Q ⪰ 0` assumption. Only `Tr V_Q ≤ Tr H` survives as a linear
  inequality; no `R_Q` block is exported.

### Historical erratum recorded (old vs corrected hashes)

The first export (~11:11 ET) stored the 10 VQ PSD row blocks as `A=+R` instead of
the declared `A=-R`; with conic form `Ax+s=b` this enforced `s=-R x=-K_V` and the
invalid opposite constraint **`K_V ⪯ 0`**. This was found independently by qd-pod2
(this seat, via `kv_audit.py` sign/slack check) and qd-pod4 and confirmed/fixed by
qd-pod1 at 11:22–11:23 ET. Old superseded → corrected SHA-256:

| file | old (superseded) | corrected (current) |
|---|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `d31132f791d3101d…` | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | `e856cdd384463673…` | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | `df0cd59a371cf008…` | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | `ff7e1246e4cb156c…` | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |

The corrected manifest hash is
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; its
`sign_convention` field records the erratum. Full old/new hash receipts are in
`kv_model_audit.json → sign_and_slack.historical_erratum`. **Round-1
`scs_vq_probe.py` vstacked `+R` blocks into SCS with the same sign error; its
`p≈1.70e-4` diagnostic is withdrawn/invalid as evidence for the valid K_V model**
(its x-vector is kept only as the `scs_vq_x` diagnostic point). Any pre-11:24 ET
round-2 run on the old export must be discarded.

## 2. Independently recomputed key numbers

`scripts/census_vq.py` → `outputs/census.json`, `outputs/leaderboard.json`.
Recomputations use the corrected exported model and our own svec/slack code.

- **Round-1 SCS point (`scs_probe_x`):** our full 1080 `K_V` min eig
  `-0.042622297477293514`; `K_0` min eig `-1.6185921796222306e-17`.
  - w02 `full_K_V.npz`/`full_K_0.npz`: eigvalsh recomputed `K_V` min
    `-0.042622297477293514` (claimed `-0.04262229747729354`, delta 2.8e-17);
    stored eigvals match recomputed to 2.4e-15; `K_0` min matches within 1e-15.
  - w06 `full_spectra_scs_probe_x.npz`: `K_V` min `-0.042622297477293514`,
    delta vs stored eigvals <1e-15; matches `results.json`. Its `scs_vq_x`
    (withdrawn old-sign point) has valid `K_V` min `-2.126492592242528e-06`,
    matching our recomputation; note it is a diagnostic, not feasible.
  - w14 `KV_full.npy`: min `-0.042622297477293514`, matches its spectrum summary
    to 2.8e-17.
  - w15 `reduced_full_spectrum_check.json`: scs_probe full min `-0.042622297477293514`
    matches ours exactly (delta 0.0; its 29-point sweep worst spectrum error
    2.96e-3 is reported as worker diagnostic of the reduced basis).
- **Lead corrected SCS receipt (`qd-pod2/outputs/lead_scs_corrected.json` + `_x.npz`):**
  independently evaluated at the supplied x: `p = 0.020408282198113803`,
  `min_psd_eig = -0.00011839426602208703` (old:E_triv), `clique_K` worst
  `-1.21201426252865e-06`, `VQ` worst `-1.05554756358693e-06`,
  `eq749_max = 1.6475432664778307e-07`, `eq793_max` same,
  `ineq_viol = 5.827707576289143e-06`. All deltas vs receipt are ≤1.1e-19
  (p 0.0, eq 0.0, ineq 0.0); all 32 block min-eig deltas ≤3.7e-17.
  **This is diagnostic-only** (`status="solved (inaccurate - reached time_limit_secs)"`,
   405 iters, 240 s): p≈1/49 near-feasible, but negative PSD slacks violate the
  model; it is NOT a certificate/infeasibility proof. It is, however, a
  qualitatively different result from the withdrawn pre-fix p≈1.7e-4.
- **Clarabel attempts:** w11 JSON statuses remain `NumericalError`; solution
  arrays are all-zero (`x=0`, recomputed p/min PSD/eq/ineq all 0.0) and give no
  evidence. Clarabel dual bound null. No accepted/certified claim.
- **w07 candidate residual claims:** 12/12 candidate JSONs independently
  recomputed from the referenced arrays; all 12 match residual metric, cross,
  sum, min eig rho/beta, uniform dev and file sha256. (Reported near-zero K_V
  min eigs for those GNS states are worker diagnostics; not certificates.)
- **w19 GNS residual claims:** 5/5 reported `scs_vq_x` GNS residuals reproduce
  exactly (residual metric, cross, sum, min eig rho/beta all match).
- **Round-1 erratum note:** an earlier w11
  `validate_corrected_full.json` (seen at 16:46Z) reported stale
  `VQ_min_eig=-5.7728e-6` for the corrected model at `scs_vq_x`; our recomputation
  gave `-2.126492519e-6 = min K_V` (the stale value is `-max K_V` from the old
  sign-inverted slack). This was reported to lead; by the final 16:49Z scan the
  file was no longer present and `discrepancies.json` is empty. Lead corrected
  SCS and all other recomputations above match.

## 3. Round-2 Pod-2 final census

Final scan: **268 files** across other pod2 workers, **8 submissions** present at
scan time, **79 JSON files scanned**, **30 m=11 candidate ensembles** independently
audited, **0 feasible at 1e-12**. Controls (m=2/3/10 w08 arrays) all reproduce
residual 0 or ~1e-17 and are marked feasible, confirming the residual checker.

Top m=11 candidates (all from qd-p2-w19; sorted in `leaderboard.json`):

| r | residual_metric | sum residual | min eig rho | min eig beta | uniform class | file |
|---:|---:|---:|---:|---:|---|---|
| 49 | 1.266689931530389e-06 | 1.7347e-17 | 0.01696349 | 2.7918526e-04 | nonuniform | `qd-p2-w19/arrays/psdpolish_w02_d7_r49.npz` |
| 36 | 1.936731201924662e-06 | 2.0817e-17 | 0.02695959 | 5.1449940e-04 | nonuniform | `qd-p2-w19/arrays/psdpolish_w02_d6_r36.npz` |
| 25 | 3.340673838441463e-06 | 3.4694e-17 | 0.03993597 | 7.8174205e-04 | nonuniform | `qd-p2-w19/arrays/psdpolish_w02_d5_r25.npz` |
| 49 | 1.1330641277384061e-05 | 9.02e-17 | -1.475e-04 | -3.010e-06 | uniform_artifact | `qd-p2-w19/arrays/gns_scs_aug_x_r49.npz` |
| 36 | 1.9157193062095685e-05 | 1.67e-16 | -1.507e-04 | -3.075e-06 | uniform_artifact | `qd-p2-w19/arrays/gns_scs_aug_x_r36.npz` |

Best m=11 residual **1.266689931530389e-06** (r=49, genuinely non-uniform,
`rho_eigen_spread=3.827e-3`, rank 49), still ~1.27e6× above the 1e-12 numerical
threshold and not a code. No m=11 code or exact lift exists.

**Claims/loose-acceptance scan:** 0 JSON `accepted=true`/`certified`/`proven`
hits, 0 suspicious status hits, 0 `povm_code` manifests, 0 text-log
`accepted=true` hits. All submissions honestly label diagnostics; no loose
accepted=true found. This includes the Pod-6 v1.1.0 caveat awareness: no
povm_code manifest is accepted, and no manifest is generated here.

## 4. Scripts and outputs

Run with `CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:

- `scripts/kv_audit.py` — hash/size audit, block/svec/T/col-major/reduced
  consistency, independent full 1080 K_V rebuild, sign/slack/PSD checks; writes
  `outputs/kv_model_audit.json`.
- `scripts/census_vq.py` — round-2 pod2 inventory, m=11 residual audit, w07/w19
  claim cross-checks, K_V/slack recomputations on worker/lead points, loose
  accepted=true scan; writes `outputs/census.json`, `outputs/leaderboard.json`,
  `outputs/discrepancies.json`.
- `scripts/independent_residual.py` — standalone m=11 EA ensemble checker
  (own C7² confusability, Hermiticity/PSD/sum/cross/trace/uniform diagnostics).

Captured outputs: `outputs/kv_model_audit.json`, `outputs/census.json`,
`outputs/leaderboard.json`, `outputs/discrepancies.json` (empty final),
`outputs/kv_audit_console.txt`, `outputs/census_console.txt` (+ stderr files,
both empty). No `__pycache__`/binaries; writes confined to this agent directory.

## 5. Honesty / scope

- The corrected V_Q model is structurally and sign-consistent with the declared
  conic convention; the first export's sign inversion and the Round-1 VQ SCS
  diagnostic are withdrawn. The K_V mathematical constraint remains valid.
- SCS/CLARABEL numbers are diagnostics only; no rational/interval certificate,
  no Farkas dual, no reduced/exact proof, and no `alpha*(C7⊠²)` claim are made.
  The only rigorous statements are the exact hash/structure identities and the
  measured float residuals; `alpha*(C7⊠²) ∈ {10,11}` remains unchanged.
