# Pod 1 independent blocker audit & red team (`qd-p1-w16`)

- **Generated:** 2026-12-21T10:25:22.970665-05:00 by `qd-p1-w16` (agent dir `runs/round1/pod1_quantum_upper/agents/qd-p1-w16/`)
- **Timeline:** tree `tree-a7e8c2de89848c9d`, shared task `task-35`, pod `runs/round1/pod1_quantum_upper`
- **Scope:** final/reduced model artifacts under `pod1_quantum_upper/agents/`, the read-only prior w06 m=11 export, solver receipts/manifests, symmetry data, hygiene/protected paths. No other new pod's Round-1 outputs were read.
- **Verdict on the scientific question:** no `alpha*(C7⊠²) ≤ 10` certificate exists in this pod; the honest outcome is **open / no certificate** (K-lift m=11 not excluded).

## 0. Pass/fail per assigned blocker

| # | Blocker | Status | One-line evidence |
|---|---|---|---|
| (i) | No explicit zeros in sparse A | **PASS** | Ared stored nnz 276,629 == true 276,629 (0 explicit zeros); Aord_clean 269,877 == true; prior export had 479,623 explicit zeros out of 749,500 stored. |
| (ii) | 552 missing zero rows restored or eliminated | **PASS** | Independently regenerated 552 = X 3 / E 177 / T 372; reduction_map zero_cols identical set; partition 4957=552+27+4378; exact RREF rank 27 pivots match T; pivot relation verified on all 9855 entries (max err 0.0e+00). |
| (iii) | 23 redundant inequalities removed with nonnegative-combination witnesses | **CORRECTED — ORIGINAL CLAIM UNSOUND; SOUND REDUCTION VERIFIED** | rank 21 only gives 23 linear dependencies; greedy rank-complement contains 18 essential rows. Sound: 25 implied mod equalities (leaving 19 essential) and 12 implied inequality-only (leaving 32); exact rational witnesses all verified. Delivered reduced model keeps all 44 rows (no invalid removal). |
| (iv) | Objective truly direct m=11 feasibility/Farkas (no max-p) | **FAIL — NO CERTIFICATE, HONEST OPEN** | qred = -e_p (max-p) still; no zero-objective feasibility model and no Farkas dual delivered. SCS diagnostic p=0.02040545 (~1/49), eq resid 7.4e-18, ineq viol 0.0, but min PSD eig **-5.306e-05** (not feasible at 1e-6/1e-7; 5 substantive negative blocks). Purification attempts did not reach feasibility. |
| (v) | Symmetry reduction validity; reduced→full reconstruction | **PARTIAL PASS** | Aut(C7⊠C7)=D7 wr S2: 392 distinct adjacency-preserving affine maps, orbits vertices 1 / ordered pairs 10 / unordered pairs 10, Q0 stabilizer 8 — PASS. Reconstruction T: Ared=Aord@T exact, qred=T^T q exact — PASS. Full Aut×S_m quotient SDP with generator invariance NOT delivered (model is variable elimination, not a quotient); full S11 is not a symmetry of a fixed labelled 11-site configuration (w02 counterexample; alpha=10/omega=4) — NOT VALID as fixed-site claim. |
| (vi) | Solver receipts decisive+valid if certificate; else honest negative | **PASS — HONEST NEGATIVE** | manifests 0; certificate-eligible receipts 0 of 16 (all 15 decisive-status ones are SCS/cvxpy diagnostics); overclaim hits 0. Every alpha*≤10 statement is absent or explicitly negated; w07 receipt says NO CERTIFICATE. |

Mapping to the lead's 4-blocker framing (message of 2026-12-21): (i) explicit zeros + 552 zero vars → PASS/PASS; (ii) 23-redundancy claim unsound, 19 essential / 25 implied mod equalities / 12 inequality-only → CONFIRMED; (iii) direct homogeneous-cone Farkas `C∩{p=1}=∅` not obtained; SCS diagnostics near p≈1/49 but no verified feasible point and no Farkas certificate → FAIL/honest open; (iv) max-p semantics still present in qred (diagnostic scaffold) → recorded.

## 1. Prior export (read-only baseline) audit

- Directory: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11`; SHA-256 manifest check: **OK** (declared 10).
- Dimensions: A [19593, 4957]; A_eq [53, 4957]; A_ineq [44, 4957]; 22 PSD blocks / 19496 svec rows.
- Stored vs true nnz: A 749,500 / 269,877 (explicit zeros **479,623**); A_eq 262,721 / 955; A_ineq 218,108 / 251.
- Exact structure: A_eq 35 nonzero rows, 18 identically-zero rows, 35 distinct nonzero rows, rank over Q **27**; A_ineq rank over Q **21**.
- Objective q: support [0] value [-1.0] → `min q^T x = -p  <=>  max p = tau(A_a) (max-p, NOT alpha*; not direct feasibility/Farkas)`.
- A_eq zero rows are expressed only via explicit zeros: prior export stored zeros bloat masks the true 18-zero-row structure.

## 2. Blockers (i)–(ii): explicit zeros and 552 structural zero variables

- **Final reduced artifacts (qd-pod1):** `Aord_clean.npz` (19593×4957) and `Ared.npz` (19593×4378).
  - `Aord_clean`: stored 269,877, explicit zeros 0, true nnz 269,877.
  - `Ared`: stored 276,629, explicit zeros 0, true nnz 276,629.
- **552 zero columns** regenerated independently from the prior orbit definitions: X 3, E 177, T 372 (total 552); exact same set as `reduction_map.zero_cols` = True.
- **Reduction map T** (4957×4378): free block identity True; zero rows nnz 0; T nnz 5346. Partition covers 4957 disjointly: True.
- **Reconstruction:** max |Aord@T − Ared| = 0.0; max |T^T q − qred| = 0.0; `ok=True`.
- **Independent RREF** of prior A_eq: rank 27, pivots match T's True; pivot relation x_piv = −RREF_free x_free verified on 9855 entries, bad 0, max error 0.0e+00.
- **Zero-variable identities are sound** (X: different-message confusable pairs; E/T: generic confusable pairs) and eliminating them is equivalent to adding 552 scalar zero rows. They are *eliminated as variables*, not restored as rows.
- **Residual bloat (minor defect, not blocker failure):** `Ared` keeps all 53 original equality rows, which become identically zero after substitution, plus zero PSD rows: 3533 zero rows among 19593 (eq rows zero: 53). Solver scripts drop the zero eq rows; recommend physically removing them in any exported final model.
- Note: w14/w07 found 746 independent augmented equality rows when zero rows + sum-rule identities are added (nullspace 4957→4211); the delivered Ared uses only the 27 old equality pivots + 552 zero-variable eliminations (free 4378). Sum rules are a further tightening not included.

## 3. Blocker (iii): the '23 redundant inequalities' claim is rank-only and UNSOUND

- Exact rank of A_ineq over Q: **21** of 44 rows; a greedy exact row basis keeps rows [0, 2, 3, 5, 8, 9, 12, 13, 16, 17, 20, 21, 24, 25, 28, 29, 32, 33, 36, 37, 41] and leaves 23 linearly dependent rows [1, 4, 6, 7, 10, 11, 14, 15, 18, 19, 22, 23, 26, 27, 30, 31, 34, 35, 38, 39, 40, 42, 43].
- Of those 23 dependent rows, **18 are essential** (not implied by the other inequalities + model equalities): [1, 6, 10, 14, 15, 18, 19, 22, 26, 27, 30, 31, 34, 35, 38, 39, 42, 43]. Removing this rank-complement would delete `Np<=1` and 17 nonnegativity rows → unbounded/collapsed feasible set. **Any artifact claiming to remove these 23 rows without individual implication witnesses is wrong.**
- **Inequality-only sound reduction:** 12 rows implied by the other 43 using nonnegative inequality combinations only (rows [0, 3, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40]); 32 essential; all rational witnesses exact: True. Kept set (32): [1, 2, 5, 6, 7, 9, 10, 11, 13, 14, 15, 17, 18, 19, 21, 22, 23, 25, 26, 27, 29, 30, 31, 33, 34, 35, 37, 38, 39, 41, 42, 43].
- **Modulo model equalities (standard Farkas with free equality multipliers):** 25 rows implied; 19 essential rows: [1, 2, 6, 10, 14, 15, 18, 19, 22, 26, 27, 30, 31, 34, 35, 38, 39, 42, 43] = ['Np<=1', 'S<=p', 'a0>=0', 'a1>=0', 'a2>=0', 'b2>=0', 'a3>=0', 'b3>=0', 'a4>=0', 'a5>=0', 'b5>=0', 'a6>=0', 'b6>=0', 'a7>=0', 'b7>=0', 'a8>=0', 'b8>=0', 'a9>=0', 'b9>=0'].
- Every one of the 25 implied rows has an **exact rational nonnegative-combination witness** using only the 19 essential rows + equalities eq rows [0,1,2,27]: witnesses_exact_all_ok = True; essential-only implication = True. Full witness table with string Fractions is in `outputs/blocker_audit.json → inequality_redundancy.modulo_equalities.witnesses` and `inequality_only.witnesses`.
- **Delivered model:** still has all 44 inequalities (true nnz 202 after pivot substitution); no invalid removal was performed. A sound cleanup would keep the 19 essential rows and drop 25 (or drop any 23 with witnesses).
- **Cross-checks:** w01 inequality report matches counts ({'exists': True, 'essential_count_reported': 19, 'redundant_count_reported': 25, 'matches': True}); w05 exact-rational report matches the 19-row kept set and 32-row inequality-only kept set ({'exists': True, 'kept_row_indices_reported': [1, 2, 6, 10, 14, 15, 18, 19, 22, 26, 27, 30, 31, 34, 35, 38, 39, 42, 43], 'matches_essential': True, 'minimal32_matches': True, 'rank_conflation_warning_present': True}).

## 4. Blocker (iv): direct m=11 feasibility/Farkas and the SCS iterate

- **Objective status:** `qred` has a single nonzero −1 at variable 0 (p): still max-p. Prior `q` identical. No direct feasibility (zero objective) or Farkas-ray model exists in the pod. Correct exclusion semantics require the homogeneous cone slice `C ∩ {p=1}` to be infeasible (equivalently no feasible point with p>0 / normalized Np=1) with an exact Farkas dual, or a verified rational primal witness on the other side.
- **SCS iterate independent audit (raw prior export, not reduced Ared):** p = **0.020405447161**, 1/49 = 0.020408163265 (diff -2.716e-06); raw eq max|res| = 7.373e-18; raw ineq max violation = 0.0; all 22 PSD blocks reconstructed: min eig = **-5.305954e-05**, 13 blocks with negative eigenvalues, 102 negative eigenvalues total; substantive negative blocks:
  - `old:A1_triv` (nreal 42): min eig -4.135949e-05, max eig 4.906472e-02, #neg 23
  - `old:A2_triv` (nreal 12): min eig -1.434354e-05, max eig 3.509686e-03, #neg 8
  - `old:B1_triv` (nreal 24): min eig -2.698011e-05, max eig 8.275388e-04, #neg 12
  - `old:B2_triv` (nreal 24): min eig -4.064194e-05, max eig 1.264930e-03, #neg 14
  - `old:E_triv` (nreal 48): min eig -5.305954e-05, max eig 2.157703e-03, #neg 34
- My reconstruction matches the lead's `scs_candidate_raw_check.json` block eigenvalues to max diff 1.21e-18. **Verdict: NOT a verified feasible point at 1e-6 or the verifier PSD threshold 1e-7** (feasible only at loose 1e-4 tolerance).
- Purification attempts from the SCS iterate: penalty L-BFGS (min eig -5.305954199673008e-05), log-det barrier homotopy (min eig -5.3059541996730064e-05), semismooth Gauss-Newton (min eig -6.181232926387571e-05, ineq viol 1.950941175071102e-06). **None reached PSD feasibility.**
- **Other diagnostics (quoted; all labelled diagnostic_only / not certificates):**
  - `w17_primal_maxp180_crosscheck`: {"p": 0.020405945778044325, "eq_max_abs": 2.6020852139652106e-18, "ineq_viol_max": 0.0, "min_psd_eig": -5.260682868199236e-05, "note": "independent raw-export verification; SCS diagnostic only, not a certificate"}
  - `w17_scs17_fixedcap180`: {"status": "solved (inaccurate - reached time_limit_secs)", "diagnostic_only": true, "p": 0.020408163261266, "eq_max_abs": 0.0, "ineq_viol_max": 0.0, "min_psd_eig": -5.01629939060489e-05, "pobj": 0.0, "dobj": 4.073213241013217e-06}
  - `w17_scs17_maxp180`: {"status": "solved (inaccurate - reached time_limit_secs)", "diagnostic_only": true, "p": 0.020405945778044325, "eq_max_abs": 0.0, "ineq_viol_max": 0.0, "min_psd_eig": -5.260682868199238e-05, "pobj": -0.02040594577804433, "dobj": -0.020403919035546413}
  - `w12_old_degree3_scs`: {"keys": ["agent", "model", "p_normalization_slice", "solver", "runs"]}
  - `lead_scs_aug_probe_tightened`: {"status": "solved (inaccurate - reached time_limit_secs)", "diagnostic_only": true, "model": "tightened K-lift: 746 augmented eq (old 53+552 zero+sum rules) + 44 ineq + 22 PSD, 4957 vars", "p": 0.020407797316860394, "pobj": -0.020407797316860394, "dobj": -0.020407201805509877, "aug_eq_max": 1.2393485345624233e-08, "ineq_viol": 3.655045982950869e-09, "min_psd_eig": -6.0253954618970414e-05, "iters": 2861}
  - `lead_homogeneous_cone_probe`: {"status": "solved", "diagnostic_only": true, "problem": "homogeneous cone C \u2229 {p=1}", "p": 0.9999999927289585, "t": 505.94167511647623, "eq_p_resid": 7.271041546630386e-09, "ineq_viol": 0.0004758737237613821, "min_psd_eig": -0.000634326393146668, "iters": 1850}
- **Conclusion:** neither a genuine feasible point at p=1/49 nor a Farkas infeasibility certificate is available. The SCS evidence (p≈1/49, dual ≈ −0.020407) suggests the K-lift is close to feasible at p≈1/49 and therefore unlikely to yield a Farkas certificate, but a near-feasible pseudo-point with min PSD eig −5.3e-5 is **not** proof of feasibility. Honest status: blocker (iv) unresolved / open.

## 5. Blocker (v): symmetry reduction audit

- **Aut(C7⊠C7) = D7 wr S2:** independently enumerated all affine maps `(sw,s1,s2,c1,c2)`: order 392, distinct 392, all preserve adjacency True; orbits vertices 1, ordered pairs 10, unordered pairs 10; stabilizer of Q0 order 8 → expected {'order': 392, 'vertex_orbits': 1, 'ordered_pair_orbits': 10, 'unordered_pair_orbits': 10, 'stabilizer_Q0_order': 8} → **PASS**.
- **S11:** full S_11 is NOT a symmetry of a fixed labelled 11-site configuration. w02's explicit counterexample (confusability changes under a transposition) is present; independently, α=10 and ω=4 for C7⊠C7 imply every 11 distinct vertices contains both a confusable and a non-confusable pair, so the confusability relation is non-constant and no transposition of arbitrary sites preserves the zero-product/orthogonality constraints. S_m symmetry acts on message labels *before* choosing a vertex configuration (or over configuration orbits); it must not be claimed as site-permutation invariance of the labelled moment SDP.
- **Reduced→full reconstruction:** PASS (see §2; T, Ared=Aord@T, qred=T^T q, RREF pivots).
- **Generator invariance of delivered reduced SDP:** NOT DELIVERED / NOT AUDITABLE. The delivered reduced model is variable elimination (552 zero columns + 27 pivots), not a group quotient; no symmetry-adapted generator action on the 4378 variables/blocks was delivered. w01's `reduction_spec.json` documents the group + orbit counts (4957 as-built; 4405 after zero identities); w03's `reduced_core.py` is a builder script with no model output at snapshot.

## 6. Blocker (vi): receipts, manifests, overclaim scan

- Scanned 16 solver-like JSON receipts: 15 report decisive statuses, but all are SCS/cvxpy calibration or small numerical QP diagnostics (solver SCS or None; `diagnostic_only` flags where present; not CLARABEL npa_degree4/Farkas certificates). **certificate-eligible receipts: 0.**
- `npa_degree4` / rational Farkas manifests: **0**. No `alpha*<=10` certificate claim found (overclaim hits 0; regex scans ignore negated 'no/not' statements).
- w07 `clean_model_receipt.json` explicitly states NO CERTIFICATE — honest negative; no CLARABEL receipt on the cleaned reduced model (host load/time); SCS results are diagnostic only. Pod 6 verifier was not run on any manifest (none exists).

## 7. Hygiene, protected paths, kill-list

- Pod tree: 325 files, 41.0 MB; per-agent file counts in JSON.
- `__pycache__` dirs: 0; `.pyc` files: 0; ELF/Mach-O/PE binaries: 0; archives: 0. **Clean.**
- Model-scale sparse npz artifacts under pod1: 12 (each with explicit-zero counts in JSON; the final Ared/Aord_clean are zero-free).
- **Protected paths:** no new files above T0 in ShannonC7, papers, RESULTS.md, 02_discovery_stages, 05_exact_theta_stages, prior 2026-12-21 campaign. The read-only old 2026-12-20 tournament dir has 8 files newer than T0 (SYNC_02_AGY etc., max mtime 03:18) from concurrent activity of that campaign; no pod1 script writes or references those paths for writing. 02/05 README mtimes 23:45:18 predate T0.
- **Kill-list scan:** 0 substantive keyword hits in pod1 scripts; no pip/git commands, no unreduced 4,957-var CLARABEL max-p run, no d5/d6 polishing, no circulant/Haemers/CLP work. SCS/CLARABEL runs target the cleaned reduced model or the old degree-3 diagnostic.

## 8. Red-team findings and defects
1. Blocker iii: the prior '23 redundant inequalities' claim is rank-only and UNSOUND as a removal recipe. Greedy basis-complement has 23 rows but 18 are essential (nonnegativity + Np<=1); true reductions are 25-implied mod equalities (19 essential) or 12-implied inequality-only (32 essential), with exact rational witnesses.
2. Full S11 is not a symmetry of a fixed labelled 11-site configuration (w02 counterexample; alpha=10/omega=4 logic). Only S_m on message labels before vertex fixing is valid; do not claim S11 invariance of the labelled site SDP.
3. SCS max-p iterate at m=11 on reduced K-lift is NOT a verified feasible point: min PSD eig -5.31e-5 (13/22 blocks negative, 5 substantive), though eq/ineq residuals are ~0 and p=0.02040545 ~ 1/49. Do not report 'K-lift feasible at p=1/49' as verified; it is diagnostic/near-feasible only. Conversely no Farkas certificate exists either.
4. Ared keeps 53 identically-zero equality rows (and 3367 zero rows total from PSD realification) after substitution - cosmetic bloat; drop zero rows in solvers. w01 reduction_spec also notes 746 augmented equality rows rank 746 (zero rows + sum rules, nullspace 4211) not added to delivered reduced model; adding valid sum rules would tighten further.
5. Prior export equalities: 53 rows, 18 identically zero, 35 distinct nonzero rows, rank 27. Explicit zeros bloat equality/inequality blocks (261,766/217,857 explicit zeros).

## 9. Files and reproduction
- Audit script: `scripts/audit_blockers.py` → writes `outputs/blocker_audit.json` (this report is rendered by `scripts/render_report.py`).
- Supporting scripts: `scripts/verify_scs_iterate.py`, `scripts/purify_scs_point.py`, `scripts/purify_barrier.py`, `scripts/purify_gn.py`, `scripts/probe_ineq.py`, `scripts/probe_ineq_eq.py`, `scripts/probe_ineq_min.py`, `scripts/probe_recon.py`.
- Outputs: `outputs/blocker_audit.json`, `outputs/scs_iterate_independent_check.json`, `outputs/purified_point_check.json`, `outputs/barrier_purified_check.json`, `outputs/purified_gn_check.json`, `outputs/audit_run.log`.
- Reproduce:
```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w16
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_blockers.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/render_report.py
```

_Audit run elapsed 52.2s. All numeric claims above are computed by the audit script from on-disk artifacts; solver diagnostic JSONs are quoted and labelled diagnostic_only._
