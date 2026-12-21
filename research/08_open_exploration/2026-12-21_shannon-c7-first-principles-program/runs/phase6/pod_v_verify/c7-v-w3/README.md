# c7-v-w3 — Phase-6 independent adversarial audit: Pod L exact α(Q²)/θ-tightness + Pod S H3 constant / ρ₂(Q) certificates

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-83`.
**Write scope:** `runs/phase6/pod_v_verify/c7-v-w3/` only (phase0–5 read-only). **Env:** pinned Python.

## Final status at lead close
Audited Pod S root `PHASE6_RESULTS.md` (15:33) + worker outputs, and Pod L phase-6 state (root docs not yet present at close; orbit enumerations still running).

**No complete proof; corridor unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.

### Pod L
- Rigorous bounds remain **`21 ≤ α(Q²) ≤ 22`; exact value OPEN in `{21,22}`**; no 22-set.
- **w3 `completed:true` was a scripting bug** (treated HiGHS status1 Time limit as completion); w3 retracted/corrected to `completed:false`, `last_status status1 timeout NOT infeasibility`, only 76 orbits tested. w1 stopped_by_lead_deadline known_total86/global union88/lead reported91; w4 snapshot known90 `completed:false`; union known orbits≈88–91 all lift-UNSAT. Enumeration **incomplete**; no upper21 proof.
- Lead `dfs_m22` "sols0 nodes3 time0" trivial/buggy; `dfs_count_log` incomplete sols0; not evidence.
- Phase-4 upper22 chain independently re-audited valid; lower21-set valid.
- θ-tightness/fractional Haemers unchanged: no strict bound below θ(Q), no F2(Q)<θ proof.

### Pod S
- **Two exact rational/interval dual certificates for ρ₂(Q)**, both with exact rational LDL PD all 25 blocks independently re-verified by me:
  * w1: `U1=4.0628815876049171`; `(5/4)U1²=20.63375849<21`; `C≥1.272187>5/4`.
  * w4: `U2=4.012217591308461`; exact `C≥21/U2² = 1.3045187909715739 > θ(Q)/4 = 1.3041886881851337` (gap 0.0003301).
- With exact 21-set: **H3 with C≤5/4 rigorously FALSE**; and since any H3 constant C≥1.30451879 and ρ₂(Q)≥4, `Cρ₂(Q)≥4C≥5.21807516>θ(Q)`, so the **n=1 separation route `F2(Q)≤Cρ₂(Q)<θ(Q)` is rigorously dead for every H3 constant**. **H3 constant itself remains OPEN**; no F2(Q)<θ via n≥2.
- Paley13: reported exact w2 certificate `ρ₂(P13)≤3.000053`, α(P13²)=13, ⇒ rigorous `C≥1.4443934087598571`; root labels w2 exact; I did not rerun 53×53 LDL/MILP. Paley37 numeric R≈2.290852 pending rational cert; H3 open; no unbounded-ratio family.
- w4 README decimal typo `1.304476` vs exact `1.3045187909715739`; root §2 correct.

## Deliverables
- `submission.json` — 8 candidates, 9 errata/scope notes.
- `submission.md` — full report.
- `scripts/` — `audit_h3_rigorous_cert.py`, `audit_h3_w4_rigorous_cert.py`, `audit_phase4_upper22.py`, `audit_h3_incompatibility.py`, inherited core, `build_submission.py`.
- `outputs/` — `audit_h3_rigorous_cert.{json,out}`, `audit_h3_w4_rigorous_cert.{json,out}`, `w4_C_vs_threshold.out`, `audit_phase4_upper22.{json,out}`, `audit_h3_incompatibility.{json,out}`, `phase6_pods_poll.log`.

**Bottom line:** no exact α(Q²); no θ-tightness; H3 constant open but C≤5/4 rigorously refuted and n=1 separation dead for every H3 constant; Paley13 exact lower 1.4443934, Paley37 numeric2.29; no Θ(C7) improvement or corridor movement.
