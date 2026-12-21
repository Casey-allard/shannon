# c7-v-w3 — Phase-5 independent adversarial audit: Pod L exact α(Q²)/θ-tightness + Pod S H3 constant for ρ₂

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-77`.
**Write scope:** `runs/phase5/pod_v_verify/c7-v-w3/` only (phase0–4 read-only). **Env:** pinned Python.

## Final status at lead close
Audited Pod S root `PHASE5_RESULTS.md` (15:19), all Pod S worker READMEs/outputs, and Pod L phase-5 outputs/state (root docs not yet present at close; w3 enumeration running).

**No complete proof; corridor unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

### Pod L
- Rigorous bounds remain **`21 ≤ α(Q²) ≤ 22`; exact value OPEN in `{21,22}`.** No 22-set found.
- Phase-5 exhaustive size-22 integer row-pattern enumeration **NOT completed**: w3 snapshot 66 Aut-orbits, all lift=False, `completed=None`; w1 m012 enumeration 44 orbits; old empty `size22_orbits_m012.json` placeholder not evidence. **Do NOT claim exact α(Q²)=21**; only if w3 completes with found_22_set=false would upper21 follow.
- Phase-4 upper-22 chain independently re-audited **VALID** (`scripts/audit_phase4_upper22.py`): ILP opt23; m0≥2 max22 ⇒ 0/1; orbit147 all binary size23 supports; no-good MILP infeasible; hom Q[S0]→Q̄ UNSAT in23 nodes. Combined with verified 21-set ⇒ [21,22].
- No θ-tightness result; no multiplicative upper bound below θ(Q); θ′=Delsarte=θ(Q) from phase3/4; fractional Haemers only `[√21,49/8=6.125]`; no F2(Q)<θ proof.

### Pod S (H3 constant for ρ₂)
- H3 `ρ₂(G⊠H)≤C ρ₂(G)ρ₂(H)` remains **OPEN**; no unbounded-ratio family.
- Valid size-dependent theorem (w3, proof checked): `ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))ρ₂(G)ρ₂(H)≤min(|G|,|H|)ρ₂(G)ρ₂(H)`; not a universal constant.
- Small-C separation route dead **conditionally on numerical** `ρ₂(Q)≤4.0065661058`: `C≥21/ρ₂(Q)²≥1.3082015799 > θ(Q)/4=1.3041886882` (gap0.00401289), so `C=5/4` dead. Exact disjunction `[ρ₂(Q)≥4.0987803] OR [H3 C≤5/4 fails]`; ρ₂(Q) upper is rounded-dual numeric (PSD min eig8.24e-6, residual sum0.006556), not exact rational certificate — root PHASE5_RESULTS states this correctly.
- Paley13 `C≥1.4444` (conservative1.43486) is w2-reported, NOT independently certified; root labels unaudited. No F2(Q)<θ or Θ bound.
- w1/w4 α-ratio census small graphs max1.25; calibration only.

## Deliverables
- `submission.json` — 8 candidates, 8 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_phase4_upper22.py`, `audit_h3_incompatibility.py` + inherited `qh_core.py`, `qh_fourier_indep.py`, `qh_delsarte_q2.py`, `audit_fiber_bound.py`, `audit_alpha_q2.py`, `verify_exact_theta.py`, `build_submission.py`.
- `outputs/` — `audit_phase4_upper22.{json,out}`, `audit_h3_incompatibility.{json,out}`, inherited phase3/4 receipts, `phase5_pods_poll.log`.

**Bottom line:** no exact α(Q²), no θ-tightness, no strict multiplicative H3 constant; H3 small-C route only numerically/conditionally dead; no all-n Theta improvement or corridor movement.
