# 144agent quantum decision and d10 breakthrough

| Field | Value |
| :--- | :--- |
| Status | closed — two hard-sync audits complete; no corridor or quantum-bracket movement |
| Started | 2026-12-21 |
| Question | Can 144 agents in six pods decide alpha*(C7 strong-square) via symmetry-reduced degree-4 Farkas certificates or exact m=11 POVM codes and break the certified Theta(C7) lower bound via d=10 and high-d non-product constructions? |
| Builds on | Base `a5a45703`; prior campaign `2026-12-21_144agent-lower-and-quantum-breakthrough`; `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–37); `PRIOR_STATE.md` |
| Assumption it breaks | Re-opens only explicit SYNC_02 quantum blockers and unclosed upper-bound frontiers; attacks the lower bound at d=10 / non-K5 high-d, not the forbidden rigid d5/d6 K5 basins |

## Plan

Six pods × 24 agents, two hard-sync rounds:

- Pod 1 — α*(C7⊠²) ≤ 10: symmetry-reduced degree-4 localizer/NPA, direct m=11
  feasibility/Farkas, exact rational dual; six-agent Gap Lemma sub-track.
- Pod 2 — α*(C7⊠²) ≥ 11: GNS Gc polishing, d=7..11 local dimensions,
  Z7²-covariant and projective POVM searches with exact lift.
- Pod 3 — lower bound: d=10 from M=134705 toward ≥135093; non-K5 twisted
  multi-domain constructions in d=7,8,9,11,12.
- Pod 4 — unclosed upper-bound frontiers: asymptotic spectrum, higher-order
  Lasserre/Schrijver on C7⊠3, asymmetric rank methods.
- Pod 5 — Lean 4.32.2 O(M) bucket checkers and exact rational Farkas verifier.
- Pod 6 — independent verifier, rational Farkas verifier, hard syncs
  `SYNC_01` and `SYNC_02`.

Hard guardrails and the explicit kill-list are in `COMMON_BRIEF.md`; exact
thresholds are in `TARGETS.md` (notably the brief's d8 12566 and d9 40948 do
not beat the certified baseline; the true thresholds are 12721 and 41455).

## Log

Dated entries, newest last. Record negative results too.

- **2026-12-21 04:45 UTC / 2026-12-20 23:45 EST** — Campaign created from
  base `a5a45703`. Pinned verifier copied (v1.1.0, selftest 64/64), seeds
  copied for d5 M367, d6 M1120, d8 M12143, d10 M134705; protocol, prior state,
  target correction and certificate format written. Six pods launched.
- **2026-12-21 11:08 EST / 16:08 UTC (SYNC_01)** — Round 1 audited by Pod 6 after a
  harness-restart recovery. No corridor movement; no accepted
  alpha*<=10 certificate and no accepted m11 POVM code. Pod 1 fixed the four
  upper blockers and reported a new V_Q Gram-localizer lead. (That preliminary
  120× SCS drop was later withdrawn by SYNC_02: the exported PSD rows had the
  wrong sign and constrained the invalid K_V≤0 cone.)
  Pod 2 found best nonuniform residual 1.6388e-6 (still not a code) and
  exact d7 covariance no-gos. Pod 3 best valid d10 remains 134753 (equal to
  the prior BPZ record); new exact intermediates d9 39652, d11 411232,
  d12 1352762; the earlier M=135002/M=135036 claims were retracted as 2-D
  mask artifacts and quarantined. Pod 4 closed fractional-Haemers/quantum-
  functional frontiers and found theta'(C7^3)=theta(C7)^3 exactly. Pod 5
  kernel-certified d5 367, d6 1120, d8 12143, d10 134705; 24/24 manifests
  replay-valid. Round 2 reallocated to the V_Q model and an all-24 d10 push.
- **2026-12-21 12:12 EST / 17:12 UTC (SYNC_02)** — Final Pod-6 audit. The corrected
  V_Q-strengthened degree-4 model was independently shown valid but
  numerically feasible at p≈1/49, giving no exclusion. A second independent
  audit found a HiGHS 1.16.1 partial-MIP-start artifact and retracted some
  Round-1 "exact alpha" claims (witness coordinates remain valid). No new
  baseline-beating witness; d10 best remains 134753. Pod 5 produced a full
  Lean kernel certificate for d10 M=134753 (and 24/24 strict manifests pass
  fresh replay). A new valid stronger M3 Gram localizer was built but not
  solved, and is the primary next lead. Final corridor:
  `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`; quantum bracket
  `10 <= alpha*(C7⊠²) <= 11` still open.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `Theta(C7)` corridor and quantum bracket unchanged by both rounds | verified negative campaign result | `SYNC_01.md`, `SYNC_02.md`, all pod reports | Pod 6 fresh exact checks; 0 baseline beats; 0 accepted quantum certificates | lower bound 3.2588407547461085; upper 3.3176672073940954; alpha* in {10,11} |
| Corrected `V_Q`-strengthened degree-4 model is numerically feasible at m=11, p≈1/49 | numerical (diagnostic; not a certificate) | Pod1/Pod2/Pod4 Round-2 reports; `VQ_MODEL_INTERFACE.md` | independent Pod2/Pod4 SCS at p≈0.020407–0.020408 | no rational Farkas dual; previous 1.697e-4 was caused by a sign-flipped invalid export |
| d10 M=134753 exists and has a full Lean kernel certificate | proved (Lean) + computer-assisted (exact arithmetic) | `runs/round2/pod5_lean_round2/Pod5LeadR2Master.lean`; witness sha `661c3bf2…` | Pod6 fresh `--rerun-lean`; also independent w03/w06/w07 modules | 340 short of d10 baseline threshold 135093; equals prior BPZ recovery, not a new record |
| `V_Q` Gram localizer is valid; M3 Gram localizer is stronger and violated at the corrected SCS point | computer-assisted / numerical | Pod1 `model/VQM3_*`; Pod2/Pod4 validity audits | Pod2 exact Q(ζ7) protocol checks; Pod4 independent rebuild | M3 has 10 blocks, 30,324 rows; violated 8/10 up to −2.48e-4; NOT solved, Round-3 lead only |
| New rational Farkas verifier v1.1.0 | computer-assisted (exact arithmetic) | `checks/verify_rational_farkas.py` | selftest 50/50; sparse 4,958-equation VQ diagnostic parsed; 0 substantive accepted certs | no exclusion manifest accepted in Round 2 |
| Supplied preprint “Arithmetic tensor geometry” does not directly apply | assessed, no mechanism used | `runs/round2/pod4_vq_certification/agents/qd-pod4/preprint_assessment/` | keyword/theorem-level review | tensor-rank lower bounds in wrong direction; no C7, Shannon capacity, or SDP/localizer machinery |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

**No corridor or quantum-bracket movement.** Final certified state:
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` and
`10 <= alpha*(C7⊠2) <= 11` remains open.

What this campaign established:

- Zeros of 24/24 rosters across six pods and two hard-sync audits; no accepted
  alpha*≤10 certificate and no accepted m=11 POVM code.
- Full Lean 4.32.2 kernel certificates for d5 M367, d6 M1120, d8 M12143,
  d10 M134705, and now the stronger d10 M=134753 (24/24 strict manifests
  replay-valid; allowed axioms only).
- A new exact rational PSD/Cholesky/Farkas verifier, including sparse support,
  and exact rational VQ model / Q(zeta7) arithmetic packages ready for the
  next actual certificate.
- Important negative exact results: fractional Haemers and examined
  non-Lovász quantum-functionals are dead ends; theta'(C7^3)=theta(C7)^3
  exactly; corrected VQ model alone does not exclude m=11; no d10 witness
  above 134753.
- Two significant retractions kept explicit: the sign-flipped pre-fix VQ
  export (invalid K_V≤0) and the HiGHS partial-MIP-start “exact alpha”
  artifact. Witness validity and bounded negative results are unaffected.

Next campaign: solve the **M3-augmented corrected VQ model** (valid stronger
Gram of three channel vectors), rationalize any dual, and send it through
Pod5/Pod6. For d10, the only missing object is a d5 367-code/gadget with
≥21 compatible private pairs (or auxiliary size ≥366 at t=10 / ≥367 at t≥9);
M=134789 is only an unmaterialized arithmetic ceiling. Repeating the d5/d6
K5-Bragg basin, pretraining the unreduced 4957-variable max-p model, or
trusting partial-MIP-start “Optimal” lines is forbidden by the recorded
kill-list/errata. The supplied arXiv-style “Arithmetic tensor geometry”
preprint was assessed as not directly applicable (tensor-rank lower bounds,
no C7/Shannon-capacity/SDP-localizer content); retain as a remote asymptotic-
spectrum reading lead only.
