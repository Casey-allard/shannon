# Pod 4 Upper — Round-2 Report (`ROUPER_REPORT_R2`)

| Field | Value |
| :--- | :--- |
| Tree / tasks | `tree-cf3b9aaf4be9b9c1` / `lq-pod4,lq-reallocate`; shared task **`task-32`** |
| Order | **SYNC_01.md §R2-5** (Pod 4 upper, `alpha*<=10` route) |
| Round | 2 (2026-12-21 campaign) |
| Lead | `lq-pod4-upper`; existing 12-seat roster reactivated (**no new workers**) |
| Write scope | only `runs/round2/pod4_upper_round2/`; Round-1 read-only; no git; no protected/old paths |
| Solver discipline | **CLARABEL only** for SDP certificates; **zero SCS-only claims**; `CUDA_VISIBLE_DEVICES=""`; `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` |

## 0. Bottom line (honest outcome)

**No verified `alpha*(C7⊠²) ≤ 10` certificate was obtained in Round 2.**
`alpha*(C7⊠²) ∈ {10,11}` remains open.

- The **exact minimal 4,957-variable degree-4 K-lift SDP was built, exported
  (sparse matrices + SHA-256 manifest) and independently verified** (w01, w03,
  w06, w09). Structure: 4,957 real variables (old 392 + X 20 + E 1,463 +
  T 3,082), **22 realified PSD blocks**
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`
  (12 old + 10 doubled K master blocks), A shape `19593×4957`, 53 equality rows
  (rank **27**), 44 inequality rows (rank 21), conic svec nnz **1,523,393**.
- **No CLARABEL solution or certificate was obtained.** Full-K direct CLARABEL
  runs (`w06`, m=10 and m=11) ended `MaxTime` after **1 iteration** (~577 s /
  ~589 s) with garbage points (primal PSD min eig **−1.946 / −1.954**, dual PSD
  min eig **−15.63 / −16.52**, dual stationarity **~203**, r_prim ≈0.475,
  r_dual ≈7.9). `w05`'s scaled m=10 run and the lead's m=11 run were stopped at
  wrap-up with no solution captured. Smaller valid lifts (mode `X`: 412 vars;
  mode `E`: 1,855 vars) returned `NumericalError`/non-PSD points (primal min
  eig −26 … −173) or an `AlmostSolved` phase-I point with primal min eig
  **−0.176** — none are certificates.
- **No exact/interval dual certificate**: w04's exact-rational/interval
  pipeline (Q(√2) LDLᵀ, PSD shift, stationarity/interval accounting, exact
  fixture) was implemented but no valid numeric dual existed to certify.
- **No official `npa_degree4` manifest.** w11 built a *complete test manifest*
  from the best saved w02 mode-X m=11 point and submitted it to Pod 6's shared
  verifier: **`ok=false`, `accepted=false`, `status=rejected`** (failed
  `solver.status_decisive`, `objectives.primal_dual_agreement`,
  `residuals.bounded`, `psd.min_eigenvalues_bounded`). This is the honest
  failure record; 0 valid certificates, 0 SCS-only claims.
- **Gap strip inequality remains open**: no proof of `Tr V_{P_a} ≤ 3` /
  `S_a ≥ 1` for general noncommuting protocols and **no exact counterexample**.
  Round 2 proved commuting/diagonal cases, uniform-H reduction to subspace
  dimensions, projection-rank `≤3d` for d≤3, and sharpened numerical evidence.

## 1. Why CLARABEL failed (concrete diagnostics for Round 3)

These are the main new Round-2 findings beyond the honest failure:

1. **Explicit zeros bloat the exported sparse matrix** (w06/w03): A stored nnz
   **749,500** vs **269,877 true nonzeros**; equality block stored 262,721 vs
   **955 true**; inequality block 218,108 vs **251 true**. Dropping explicit
   zeros should materially reduce solver work.
2. **552 valid exact zero rows are missing from the as-built equality system**
   (w01): X 3 orbits (columns 392,393,396), E +177 extra zero orbits, T +186
   orbits (=372 columns). New X/E/T variables are otherwise unconstrained by
   the equalities (all 53 built rows are supported on the old 392 columns).
   Adding these zeros and the derived sum-rule equalities gives a tighter
   **4,954-variable / 17-X** lift.
3. **Equalities: 53 rows, exact rank 27, nullspace 4,930** (w01, exact RREF
   over Q saved); **23/44 inequality rows are rank-redundant** (w09).
4. **Cost of one iteration**: 4,957 vars + 19,496 svec PSD rows makes the
   dense KKT factorization ~minutes per iteration under the loaded host
   (load ~300–435, 1 thread). Full K cannot converge without a cleaner/faster
   formulation or much longer dedicated time.
5. **Objective semantics**: the natural NPA SDP maximizes `p=τ(A_a)` (~1/49 at
   m=10), not `alpha*`; Pod 6's `dual_receipt.threshold=11` margin is
   bookkeeping unless the objective is mapped to `m`/`alpha*` (w04/w09). A
   genuine m=11 exclusion needs an exact infeasibility/Farkas certificate or
   `D≤0`; document the mapping in any future manifest.
6. **Resolved flag**: w05 suspected `Mo = Qs[ws,:].T @ Qs[wt,:]` in w06's
   reduced-block builder; this is **not a scalar-broadcast bug**: `pair_list`
   returns index arrays and `Mo` is the orbit sum matching `full_K_matrices`
   (w06 m=3 full-vs-reduced check 7.73e-12; w03 structure PASS).

## 2. Seats / deliverables (12 total)

| seat | agent | status | Round-2 result | dir |
|---:|---|---|---|---|
| 1 | `lq-p4u-w01` | computer-assisted (exact arithmetic) | K lift 4,957 vars; 53 eq rows rank **27**, nullspace **4,930**, 44 ineq, 22 blocks; exact RREF/pivot parameterization (`K_m11_nullspace_basis.npz`); **552 missing zero rows + sum-rule equalities**; 3 X orbits identically zero → tighter 4,954-var/17-X lift. No solver claim. | `agents/lq-p4u-w01/` |
| 2 | `lq-p4u-w02` | numerical | Direct CLARABEL on smaller valid lifts: mode X (412 vars) m=11 → NumericalError, primal min eig −35.37/−26.24; phase1 AlmostSolved p≈2.98e-9, primal eig −0.176; m=10 → −59.36/−173.3. Mode E (1,855 vars) m=11 → NumericalError, min eig −0.1776/−0.0439. No certificate. | `agents/lq-p4u-w02/` |
| 3 | `lq-p4u-w03` | numerical | Independent structure verification PASS: 4,957 vars, blocks complex `[42,20,12,6,24,12,24,12,48,24]` / realified `[84,40,24,12,48,24,48,24,96,48]`, 22 blocks, 19,496 svec rows + 53 eq (rank 27) + 44 ineq = 19,593; w06 m10/m11 exports/hashes match; receipts **rejected** (MaxTime trajectories, min primal eig −1.946/−1.954, stationarity ≥126); Pod-6 on w11 rejected manifest: exit 1, checked 1, failed 1, accepted 0. | `agents/lq-p4u-w03/` |
| 4 | `lq-p4u-w04` | numerical | Exact/interval dual pipeline implemented (`exact_certificate.py`, Q(√2) exact LDLᵀ, rational rounding, PSD shift, stationarity/interval accounting, hand-verified 3×3 fixture D=3/2); **not executed on any valid Round-2 dual**; no exact certificate; semantics correction on `threshold=11` vs `D≤0`. | `agents/lq-p4u-w04/` |
| 5 | `lq-p4u-w05` | numerical | Primary direct-CLARABEL solver: built full K m=10 (4,957 vars, 22 blocks, 1,528,868 svec nnz, build 187.2 s); scaled max_p still running after ~16 min (~2.37 GB RSS) at finalize → **no output**; m=11 not attempted; no certificate. | `agents/lq-p4u-w05/` |
| 6 | `lq-p4u-w06` | numerical | Exact sparse SDP export for m=10/m=11 (`outputs/sdp_export/m{10,11}/`: A,A_eq,A_ineq,b,q,block coefficients, metadata, SHA256); direct CLARABEL full K m=10/m=11: both **MaxTime, 1 iteration**, wall 577.15/589.23 s, p 0.017532/0.016892, dual −0.515827/−0.511315, r_prim 0.4756/0.4753, r_dual 7.860/7.907, min primal eig −1.9462/−1.9542, min dual eig −15.631/−16.516, stationarity 203.7/203.5; raw arrays + MANIFEST_SHA256 saved; no certificate. | `agents/lq-p4u-w06/` |
| 7 | `lq-p4u-w07` | proved (written proof) — special cases only | **R2-A**: strip inequality holds for every commuting/diagonal protocol. **R2-B**: uniform H=I_d/d ⇒ `Tr V_{P_a} ≤ (1/d)Σ_i dim V_i`; sufficient lemma `Σ_i dim V_i ≤ 3d`. Exact checks: `S_a=7−2TrV_{P_a}`, `D=49−4m≡1 mod4`; Hales n=7 strip masses `[3,3,3,3,3,2,3]`, S_a `[1,1,1,1,1,3,1]`, D=9. General strip inequality **open**. | `agents/lq-p4u-w07/` |
| 8 | `lq-p4u-w08` | numerical + partial rigorous proofs | No strip-local `>3` found. Multi-message PSD-effect searches (d=2,3,4, m=11) only infeasible points (classical-start T=3.22–3.45 with violations 0.016–0.151; random T=8.2–11.0 with orth violations 0.073–0.206). **Proved** commuting/diagonal strip-local effects T≤3 (via α(C7)=3); projection `Σ rank ≤3d` exact for d=1,2,3; d=3 unique excess pattern impossible; explicit d=4 equality `[1,2,2,2,1,2,2]` with `ΣP_b=3I` (eigs 3,3,3,3 to 5e-9). Conjecture `ΣP_b≤3I` unproved; d=5–9 numerical only. | `agents/lq-p4u-w08/` |
| 9 | `lq-p4u-w09` | numerical (audit) | K lift is a valid degree-4 clique-localizer subcone relaxation; 0 official `npa_degree4` manifests, 0 certificates, 0 SCS-only/overclaim/scope violations in snapshot; schema checklist; tightness finding 3/20 X orbits identically zero left free; 23 redundant inequalities; objective `max p` ≠ alpha* mapping caveat; prior-art brief (no prior published strip theorem located). | `agents/lq-p4u-w09/` |
| 10 | `lq-p4u-w10` | numerical (partial exact) | Projection-rank: `Σ rank = 3d` **attained for every d≥1** (`V0=C^d,V1=V6=0,V2=V4=X,V3=V5=X⊥`); trivial upper bound `7d/2`; theorem `Σrank≤3d` **proved for d≤3**; d=4/5/6 have 29/91/239 excess patterns, saturation kills 8/14/15; projected-gradient min penalty 0.34661 vs ~1e-14 feasible (no realization) → numerical evidence only, no proof/counterexample d≥4. Restricted dual ansatz not obtained. | `agents/lq-p4u-w10/` |
| 11 | `lq-p4u-w11` | numerical (red team) | No valid certificate. Independently rechecked w02 mode-X/E arrays (hashes match, metrics reproduce; primal eig −35.37/−26.24/−0.176, rejected). Full K runs rejected as `MaxTime` trajectories. Built complete `npa_degree4` manifest from best w02 mode-X m=11 point; Pod-6 shared verifier → **rejected** (`ok=false`, `accepted=false`; failed `solver.status_decisive`, `objectives.primal_dual_agreement`, `residuals.bounded`, `psd.min_eigenvalues_bounded`). 0 valid certificates, no overclaim. | `agents/lq-p4u-w11/` |
| 12 | `lq-pod4-upper` | numerical (lead) | Independent K-lift build m=11: 4,957 vars, 22 blocks `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`, conic svec nnz 1,523,393, build 97.9 s; CLARABEL max_p column-scaled made no progress by wrap-up → cancelled; no certificate. | `agents/lq-pod4-upper/` |

## 3. Detailed evidence

### 3.1 Full K-lift model (exact, verified)

Variables: old 392 (`p`, 10 `a`, 10 `b`, 371 real T3) + new X 20 + E 1,463 +
T 3,082 = **4,957**. Blocks (CLARABEL realified): 12 old
`[42,20,12,6,24,12,24,12,48,24,50,49]` + 10 doubled K master
`[84,40,24,12,48,24,48,24,96,48]` = 22 blocks, 19,496 svec rows. Equalities
53 (50 E_sum rows + 3 closed b=0), exact rank **27** over Q, nullspace
**4,930**; inequalities 44 (rank 21). A shape `19593×4957`; stored nnz 749,500
vs true nonzeros 269,877. Exports and hashes:
`agents/lq-p4u-w06/outputs/sdp_export/m10/` and `m11/` + `SHA256.json`;
`outputs/MANIFEST_SHA256.json`.

### 3.2 CLARABEL receipts (all non-certificates)

| run | solver status | iters | wall (s) | p | dual obj | r_prim / r_dual | min primal eig | min dual eig | stationarity | verdict |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| w06 full K m=10 | MaxTime | 1 | 577.15 | 0.017532 | −0.515827 | 0.476 / 7.860 | −1.9462 | −15.6313 | 203.71 | rejected |
| w06 full K m=11 | MaxTime | 1 | 589.23 | 0.016892 | −0.511315 | 0.475 / 7.907 | −1.9542 | −16.5156 | 203.53 | rejected |
| w05 full K m=10 | incomplete (stopped) | — | ~16 min | — | — | — | — | — | — | no result |
| lead full K m=11 | cancelled at wrap-up | — | build 97.9 s | — | — | — | — | — | — | no result |
| w02 mode X m=11 (default) | NumericalError | 12 | 76.0 | 2.81e−5 | −0.015168 | ineq 1.38e−5 | −35.369 | +0.003112 | 0.408 | rejected |
| w02 mode X m=11 (tight) | NumericalError | — | 77.5 | 9.75e−6 | −6.53e−5 | eq 1.38e−12 | −26.240 | +5.90e−6 | 0.766 | rejected |
| w02 mode X m=11 (phase1) | AlmostSolved | — | 152.0 | 2.98e−9 | −1.20e−12 | eq 3.78e−15 | −0.1761 | +8.47e−12 | 5.22e−6 | rejected (primal non-PSD) |
| w02 mode X m=10 | NumericalError / AlmostSolved | — | 139.7 / 199.2 | 1.25e−5 / 4.87e−8 | — | — | −59.36 / −173.30 | — | — | rejected |
| w02 mode E m=11 | NumericalError ×2 | — | 357 / 378 | 2.13e−6 / 4.55e−7 | — | — | −0.1776 / −0.0439 | — | 0.037 / 0.132 | rejected |

w11 independently recomputed all saved w02 mode-X m=11 metrics from the saved
`x/z/s` arrays (hashes match). w03 independently verified the w06 structure
and raw-array metrics. **No row is a valid primal or dual solution.**

### 3.3 Semantic caution for any future `npa_degree4` manifest

The natural NPA relaxation here maximizes `p=τ(A_a)` (a moment, ~1/49 at
m=10), **not** `alpha*(C7²)`. Pod 6's shared verifier checks format, CLARABEL
status, objectives agreement, residuals, PSD eigenvalues and a
`dual_receipt.threshold=11` margin, but does not itself verify the SDP binding
or the `alpha*` semantics. A future accepted certificate must additionally
establish the exact mapping from the dual objective to `alpha* ≤ 10` (e.g.
infeasibility/Farkas for m=11, or `D≤0`), not merely `11 − D` bookkeeping.
No manifest here claims an upper exclusion.

## 4. Gap strip-inequality thrust

- Exact reduction unchanged and re-verified: `S_a=Σ_b d(Q_{a,b})=7−2Tr V_{P_a}`,
  `D=Σ_a S_a=49−4m≡1 (mod 4)`; `S_a≥1` for every row-pair ⇒ `D≥9` ⇒ `m≤10`.
- Proved special cases: (w07 R2-A) all commuting/diagonal protocols satisfy
  `Tr V_{P_a}≤3`; (w07 R2-B) uniform `H=I_d/d` reduces to
  `Tr V_{P_a}≤(1/d)Σ_i dim V_i`, so the subspace-dimension bound
  `Σ_i dim V_i ≤ 3d` for C7-cyclic cross-orthogonal ranges is sufficient;
  (w08) commuting/diagonal strip-local effects obey `T≤3` via `α(C7)=3`;
  (w08/w10) `Σ rank P_b=3d` attained for all `d≥1` and `Σ rank P_b≤3d` proved
  for `d≤3`.
- Numerical evidence (not proof): w10 projected-gradient min orthogonality
  penalty `0.34661` for all tested excess patterns `Σ rank>3d` at d=3/4,
  vs `~1e-14` for feasible patterns; w08 multi-message PSD-effect searches
  (d=2,3,4, m=11) reached only infeasible points (classical-start T=3.22–3.45
  with violations 0.016–0.151; random-start T=8.2–11.0 with orthogonality
  violations 0.073–0.206). **No strip-local configuration with Tr V_P>3.**
- Explicit d=4 equality projections `[1,2,2,2,1,2,2]` have `Σ P_b=3I`
  (eigenvalues 3,3,3,3 to 5e-9) — recorded as a conjecture `ΣP_b≤3I` (unproved,
  d=5–9 numerical only).
- **Open:** general noncommuting strip inequality and the projection-rank
  theorem for `d≥4`; the projection subfamily does not cover general positive
  strip operators. No `alpha*≤10` claim.

## 5. Proof-status ledger

| Claim | Status |
|---|---|
| `alpha*(C7⊠²) ∈ {10,11}` | open; unchanged |
| `alpha*(C7⊠²) ≤ 10` | **not proved**; no valid degree-4 CLARABEL/exact certificate |
| 4,957-var K-lift structure / 22 blocks / eq rank 27 / nullspace 4,930 | exact arithmetic + independent verification (w01, w03, w06, w09) |
| SDP export hashes / block dims | verified (w03, w06) |
| CLARABEL solution/certificate for K lift | **none**; full K `MaxTime` 1 iter; modes X/E NumericalError/non-PSD |
| Exact/interval dual certificate | **none**; pipeline implemented, no valid numeric dual |
| Official `npa_degree4` manifest | **0**; one test manifest rejected by Pod-6 verifier |
| Gap strip inequality (general) | **open**; commuting/diagonal + uniform-H reduction proved; no counterexample |
| Projection `Σrank≤3d` | proved d≤3; attained 3d all d; d≥4 open; `ΣP_b≤3I` conjecture |
| 552 missing zero rows / 23 redundant inequalities / explicit-zero bloat | exact structural diagnostics (w01/w09/w06/w03) |

## 6. What is needed next (Round 3 / post-sync)

1. **Clean SDP assembly**: drop explicit zeros; add the 552 missing exact zero
   rows and derived sum-rule equalities; eliminate the 27 equality rows
   (fix 27 pivot variables, 4,930 free); drop 23 redundant inequalities; zero
   the 3 zero X orbits → ~4,954-var/17-X model. Rebuild K blocks with the
   exact orbit-sum formula (already consistent).
2. **Run direct CLARABEL on the cleaned, equality-eliminated SDP** on an
   unloaded CPU with a long budget (or a scalable interior-point/warm-start
   path), m=10 calibration then m=11. Save raw x/z and dual slack matrices.
3. **Certify**: if a numeric dual is obtained, feed w04's exact/interval
   pipeline (Q(√2) LDLᵀ, rational PSD shift, stationarity residual, interval
   margin) and resolve the `max p` vs `alpha*` mapping; only then build an
   `npa_degree4` manifest and run Pod-6 verifier.
4. **Gap**: prove strip inequality / `Σ_i dim V_i ≤3d` (or exact
   counterexample); prove projection `Σrank≤3d` for d≥4 or find a projection
   counterexample; note projections alone are not general protocols.
5. Independent verification (w03/w11) of any new certificate and fresh Pod-6
   `SYNC_02` audit.

## 7. File map / reproduction

Root: `runs/round2/pod4_upper_round2/`

- `ROSTER.json` (12), `COORDINATION_R2.md`, `ROUPER_REPORT_R2.md`, `ROUPER_REPORT_R2.json`
- `agents/lq-pod4-upper/`: `scripts/solve_lead_K.py`, copied `direct_sdp.py`,
  `clique_data.py`, `npa3_data.py`, `d4_conditioning.py`,
  `scripts/assemble_report_r2.py`, `outputs/lead_K_m11_maxp_col.log`,
  `outputs/lead_K_m11_build.json`, `README.md`, `submission.json`
- `agents/lq-p4u-w01/`: `scripts/analyze_k_lift.py`, `scripts/build_save_k.py`,
  `outputs/reduction_r2.json`, `outputs/K_m11_nullspace_basis.npz`
- `agents/lq-p4u-w02/`: `scripts/run_one.py`, `outputs/run_{X,E}_m*.json`,
  `*_arrays.npz`, logs
- `agents/lq-p4u-w03/`: `r2_structure.py`, `r2_receipt_verify.py`,
  `outputs/{structure_r2,verify_r2}.json`, `outputs/pod6_on_w11_rejected_manifest.*`
- `agents/lq-p4u-w04/`: `exact_certificate.py`, `explicit_sdp.py`,
  `exact_rational.py`, `dual_receipt.py`, `outputs/r2_status.json`
- `agents/lq-p4u-w05/`: `r2_solve.py`, copied `direct_sdp.py`, `clique_data.py`,
  `outputs/build_m10.json`, `outputs/r2_solve.log`
- `agents/lq-p4u-w06/`: `scripts/clique_localizers.py`, `scripts/r2_direct_k.py`,
  `outputs/sdp_export/m10,m11/*`, `outputs/direct_m{10,11}_maxp*.json/npz`,
  `outputs/MANIFEST_SHA256.json`, `outputs/structure_checks.json`
- `agents/lq-p4u-w07/`: `gap_strip_r2.py`, `subspace_search.py`, `outputs/subspace_search_d3m4.log`
- `agents/lq-p4u-w08/`: `scripts/strip_search_r2.py`, `scripts/strip_penalty_r2.py`,
  `outputs/strip_multimessage_{search,refined}.json`, `outputs/strip_matrices_d4_from_round1.npz`
- `agents/lq-p4u-w09/`: `README.md`, `prior_art_r2.md`, `outputs/schema_checklist.json`, `outputs/evidence_ledger.json`
- `agents/lq-p4u-w10/`: `projection_rank.py`, `search_rank_patterns_recorded.py`,
  `outputs/projection_rank.json`
- `agents/lq-p4u-w11/`: `receipt_checker.py`, `AUDIT_R2.md`, `outputs/monitor_r2.json`,
  `outputs/w02_X_m11_independent_recheck.json`, `outputs/rejected_npa_degree4_w02_X_m11.json`,
  `outputs/pod6_verifier_on_rejected_w02_manifest.json`

Assembly and shared verifier commands:

```bash
cd runs/round2/pod4_upper_round2/agents/lq-pod4-upper
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/assemble_report_r2.py
cd runs/round2/pod4_upper_round2/agents/lq-p4u-w11
# shared verifier on the rejected test manifest (expected rejected):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py --manifest outputs/rejected_npa_degree4_w02_X_m11.json
```

No valid `npa_degree4` manifest was produced because no valid CLARABEL
degree-4 certificate exists.
