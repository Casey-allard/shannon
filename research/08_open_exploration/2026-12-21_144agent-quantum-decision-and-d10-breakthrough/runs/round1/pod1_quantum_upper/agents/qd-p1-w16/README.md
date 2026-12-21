# `qd-p1-w16` — Pod 1 independent blocker audit & red team

**Agent:** `qd-p1-w16` (worker on Pod 1 / `qd-pod1`)
**Timeline:** tree `tree-a7e8c2de89848c9d`, shared task `task-35`
**Campaign:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Write scope:** only `runs/round1/pod1_quantum_upper/agents/qd-p1-w16/`
**Scientific outcome:** no `alpha*(C7⊠²) ≤ 10` certificate; `alpha*(C7⊠²) ∈ {10,11}` remains open. Honest negative.

## Deliverables

| File | Content |
|---|---|
| `AUDIT_REPORT.md` | Human-readable audit report rendered from the JSON (pass/fail per blocker + evidence). |
| `outputs/blocker_audit.json` | Machine-readable audit: prior export stats, independent 552 zero-column regeneration, exact rational inequality-redundancy witnesses, reduced-model reconstruction checks, SCS iterate residuals/eigenvalues, symmetry checks, receipts/overclaims, hygiene/protected paths. |
| `scripts/audit_blockers.py` | Re-runnable audit driver (~60 s; reads pod artifacts + prior export read-only). |
| `scripts/render_report.py` | Renders `AUDIT_REPORT.md` from `outputs/blocker_audit.json`. |
| `scripts/verify_scs_iterate.py` | Independent reconstruction of the lead SCS iterate on the raw prior export (22 PSD blocks). |
| `scripts/purify_scs_point.py`, `scripts/purify_barrier.py`, `scripts/purify_gn.py` | Attempts to purify the SCS iterate to PSD feasibility (penalty L-BFGS, log-det barrier, semismooth Gauss-Newton). |
| `scripts/probe_ineq.py`, `scripts/probe_ineq_eq.py`, `scripts/probe_ineq_min.py`, `scripts/probe_recon.py` | Early probes (inequality redundancy LP, reduction reconstruction). |
| `outputs/scs_iterate_independent_check.json`, `outputs/purified_point_check.json`, `outputs/barrier_purified_check.json`, `outputs/purified_gn_check.json`, `outputs/audit_run.log` | Captured intermediate evidence. |

## Pass/fail per assigned blocker

| Blocker | Verdict |
|---|---|
| (i) no explicit zeros in sparse A | **PASS** — cleaned `Aord_clean` (269,877 nnz) and reduced `Ared` (276,629 nnz) have **0** explicit zeros; prior export had 749,500 stored / 269,877 true (479,623 explicit zeros). |
| (ii) 552 missing zero rows restored or provably eliminated | **PASS** — independently regenerated 552 = X 3 + E 177 + T 372; identical to `reduction_map.zero_cols`; partition 4,957 = 552 + 27 + 4,378; exact RREF rank 27 pivots match T; pivot relation verified on 9,855 entries (max err 0). They are eliminated as variables (not restored as equality rows). |
| (iii) 23 redundant inequalities removed with valid witnesses | **CORRECTED — ORIGINAL CLAIM UNSOUND.** rank(A_ineq)=21 over Q only gives 23 *linear dependencies*; the greedy rank-complement contains **18 essential rows** (incl. `Np<=1` and 17 nonnegativity rows) whose removal collapses the model. Sound exact reductions: **12** implied inequality-only (32 essential) and **25** implied modulo model equalities (**19 essential** rows: `09Np<=1` → `Np<=1`, `S<=p`, 10×`a_d>=0`, 7×`b_d>=0`), with **exact rational nonnegative-combination witnesses** all verified. Delivered reduced model keeps all 44 rows → no invalid removal happened. |
| (iv) objective truly direct m=11 feasibility/Farkas (no max-p) | **FAIL — NO CERTIFICATE / HONEST OPEN.** `qred` is still `-e_p` (max-p); no zero-objective feasibility or Farkas model delivered. SCS diagnostic on reduced model: p = 0.020405447 (= 1/49 − 2.72e-6), eq residual 7.4e-18, ineq violation 0, but **min PSD eig = −5.31e-5** (13/22 blocks negative, 5 substantive: old:A1_triv, A2_triv, B1_triv, B2_triv, E_triv). Not a verified feasible point at 1e-6/1e-7. Purification attempts (penalty L-BFGS, log-det barrier, semismooth GN) failed to reach PSD feasibility (min eig stayed ≈ −5e-5…−6e-5). Neither feasible point nor Farkas certificate ⇒ open. |
| (v) symmetry reduction validity; reduced→full reconstruction | **PARTIAL PASS.** Aut(C7⊠C7)=D7 wr S2: independently enumerated 392 distinct affine maps, all preserve adjacency; orbits vertices 1 / ordered pairs 10 / unordered pairs 10; Q0 stabilizer 8 → PASS. Reconstruction T: `Ared = Aord@T` exact, `qred = T^T q` exact, free identity, zero rows zero → PASS. Full Aut×S_m quotient SDP with generator action invariance **not delivered** (reduced model is variable elimination). Full **S11 is not a symmetry of a fixed labelled 11-site configuration** (w02 counterexample; α=10, ω=4 ⇒ any 11 distinct vertices have both confusable and non-confusable pairs). S_m acts on message labels before fixing vertices only. |
| (vi) solver receipts decisive+valid if certificate, else honest negative | **PASS — HONEST NEGATIVE.** 0 manifests; 0 certificate-eligible receipts (15 decisive-status receipts are all SCS/cvxpy calibration or small numerical QP diagnostics); 0 overclaim hits after negation-aware scan. w07 receipt explicitly says NO CERTIFICATE. |

Mapping to the lead's 4-blocker framing: (i) explicit zeros + 552 zero vars → PASS/PASS; (ii) 23-redundancy claim unsound, 19 essential / 25 implied mod equalities / 12 inequality-only → confirmed and independently re-derived; (iii) direct homogeneous-cone Farkas `C∩{p=1}=∅` not obtained; SCS diagnostics near p≈1/49, no verified feasible point, no Farkas certificate → honest open; (iv) max-p semantics still in qred (diagnostic scaffold) → recorded.

## Key red-team findings

1. **Do not remove the 23 rank-dependent inequality rows.** The rank-21 fact is not a redundancy certificate. 18 of the 23 greedy basis-complement rows are essential. Use the witness-backed reductions (19 essential modulo equalities, or 32 inequality-only) in `outputs/blocker_audit.json`.
2. **Do not claim full S11 invariance of the labelled site SDP.** Full S11 fails already on the confusability relation for 11 distinct vertices. Only message-label permutations before vertex assignment (or configuration-orbit symmetrization) are valid.
3. **The SCS iterate is not a verified feasible point** (min PSD eig −5.31e-5). It is near-feasible at p≈1/49, so the K-lift likely cannot yield a Farkas infeasibility certificate, but this is diagnostic evidence only — not a feasible point and not a certificate. Neither direction is proved.
4. **Cosmetic bloat remains:** `Ared` keeps 53 identically-zero equality rows (3,533 zero rows of 19,593 total). Drop zero rows before solving. The 746-row augmented equality system (552 zeros + sum rules, rank 746, nullspace 4,211) is not included in Ared; adding valid sum rules would tighten the model further.
5. **Hygiene clean:** 0 `__pycache__`, 0 `.pyc`, 0 ELF/Mach-O/PE binaries in the pod tree. No pod1 writes to protected paths. The 8 newer files in the read-only old 2026-12-20 tournament dir are concurrent-campaign activity (SYNC_02_AGY etc.), not pod1. No kill-list operations found in pod1 scripts (only SCS/CLARABEL diagnostics on the cleaned reduced model or old degree-3).

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w16
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_blockers.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/render_report.py
```

The audit is read-only with respect to all other agent dirs and the prior export; all writes stay inside `agents/qd-p1-w16/`. No git commands, no installs, no CUDA.
