# 144agent lower and quantum breakthrough

| Field | Value |
| :--- | :--- |
| Status | closed — two hard-sync audits complete; no corridor movement |
| Started | 2026-12-21 |
| Question | Can 144 agents in six isolated pods break the certified Theta(C7) lower bound via exact discrete/continuous packings and decide alpha*(C7^2) in {10,11}? |
| Builds on | `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–37); `2026-12-20_alpha-star-c7-sq-close` degree-3 NPA/Gap Lemma state; `seeds/` verified records |
| Assumption it breaks | Constructive lower bounds via exact discrete/continuous-torus packings and the entanglement-assisted α* question, not revived classical upper-bound buckets |

## Plan

Two hard-sync rounds with 144 official agents in six pods:

- Pod 1 — direct discrete record assault, d=5..8, 24 agents.
- Pod 2 — high-d quotients, Bragg/circulant, exact rational torus packings, 24 agents.
- Pod 3 — composition/blow-up/asymptotic lift engine, 24 agents.
- Pod 4 — `α*(C7⊠²) ∈ {10,11}`: 12 upper + 12 lower agents.
- Pod 5 — pure Lean 4.32.2 lower-bound & torus-blow-up formalizer, 24 agents.
- Pod 6 — standalone exact verifier, red team, `SYNC_01` then `SYNC_02`, 24 agents.

The protocol, exact witness contract, closed-list context, environment lock,
and target thresholds are in `COMMON_BRIEF.md`, `WITNESS_FORMAT.md`,
`TARGETS.md`, and `seeds/README.md`. Candidate witnesses are data-only and
must pass `checks/verify_lower_and_quantum.py`.

## Log

Dated entries, newest last. Record negative results too.

- **2026-12-21 (UTC date) / 2026-12-20 20:52 EST** — Campaign created with
  the new isolated directory. Seeded verified record coordinates in `seeds/`;
  full protocol, witness format, and target-threshold audit written.
- **2026-12-20 22:29 EST (SYNC_01)** — Round 1 audited by Pod 6 after a harness
  restart recovery. 144 official agents, six pods × 24 (Pod 4 = 12 upper +
  12 lower). Verifier v1.1.0, selftest 64/64. **0 baseline-beating records**;
  two new intermediate d6 records (M=1119, M=1120) exact-verified; no quantum
  decision; 24/24 primary Lean modules kernel-clean.
- **2026-12-20 23:31 EST (SYNC_02)** — After reallocation, d6 push stayed at
  M=1120, d5 push stayed at M=367, quantum bracket stayed `{10,11}`, and no
  baseline-beating witness appeared. Round-2 accepted witnesses 28/28 exact;
  all were baseline/alias copies or sub-baseline controls. Lean cleanup:
  24/24 strict manifests accepted, 391 declarations, allowed axioms only,
  zero forbidden static tokens / primary `#eval` / non-Init imports.
  **Final corridor unchanged; campaign closed.**

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| New intermediate d=6 records M=1119 and M=1120 in `C7^⊠6` | computer-assisted (exact arithmetic) | `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json`, `...M1120.json`; `SYNC_01.md` | Pod 6 fresh two-method exact zero-conflict verification; `SYNC_02.md` retained | both < baseline threshold M=1198; 1120^(1/6)=3.22257478; no corridor move |
| `M_torus(d) = alpha(C7^⊠d)` via half-grid rounding | proved (written proof, independently reviewed) | `runs/round1/pod2_torus_highd/ROUNDING_LEMMA.md`; `SYNC_01.md` | Pod 6 algebra + 6,216 rational grid cases and 6,132 pair cases, 0 violations | exact torus route gives no finite-d advantage; d4=108,d5=367,d6=1118 verified |
| Lower-bound corridor still `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` | verified negative campaign result | `SYNC_01.md`, `SYNC_02.md`, all pod reports | independent exact verifier reruns on every candidate; 0 baseline beats | no witness in d=5..16 reached `M > B^d`; no corridor movement |
| Entanglement-assisted bracket remains `10 <= alpha*(C7^2) <= 11` | numerical / open | Pod 4 upper/lower reports; `SYNC_02.md` §Pod4 | 0 accepted degree-4 CLARABEL certificates, 0 accepted m=11 POVM codes | best m=11 POVM residual 2.5093e-6 >> 1e-12; no SCS-only claim |
| Master continuous-torus → Θ lower-bound blow-up theorem | proved (Lean) | `runs/round1/pod5_lean/agents/lq-pod5/Pod5Master.lean` (`p5Master_torus_to_thetaGe`, `_Rat`); `SYNC_01.md` | Pod 6 kernel replay with Lean 4.32.2, allowed axioms only | 24/24 strict lean manifests accepted in R2; 391 declarations; zero sorry/admit/axiom/native_decide |
| Exact verifier `checks/verify_lower_and_quantum.py` v1.1.0 | computer-assisted (exact arithmetic) | `checks/verify_lower_and_quantum.py`; `runs/round1/pod6_verifier/selftest_report.json` | selftest 64/64; adversarial worker probes; fresh independent ledger | covers discrete double-method, Fraction torus, CLARABEL NPA, POVM Gram, Lean kernel |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

**No certified lower-bound or quantum improvement was obtained.** The
certified corridor remains
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`, and
`10 <= alpha*(C7⊠²) <= 11` remains open.

What the campaign did establish is still substantial:

- exact verification of new intermediate d6 records **M=1119 and M=1120**
  (seed was 1118; certified baseline needs **M=1198**);
- a proof of the **half-grid rounding lemma** `M_torus(d)=alpha(C7^⊠d)`,
  eliminating the continuous-torus route as a source of finite-d advantage;
- exact sub-baseline lift/bridge results: pure strong products cannot beat the
  best factor, best saved lift d10 M=134,705 is below the 135,093 threshold,
  and BPZ/Tandon d500 reconstructions remain below B;
- a **pure Lean 4.32.2** formalization of rational torus-packing → Θ lower-bound
  blow-up and 24 kernel-clean modules (391 declarations, allowed axioms only);
- an independent exact verifier and 64/64 selftest suite, with all 28 Round-2
  candidate witnesses freshly rechecked (no false survivor).

Next campaign should attack the last-unit gaps directly: **d5 367→368** and
**d6 1120→1198** with multi-slice/nonlocal methods; formalize the d6 M=1120
witness in Lean; and fix the Pod-4 degree-4 SDP reduction (missing zero rows,
redundant inequalities, objective semantics) or polish the corrected GNS lead
below 1e-12. The torus, broad lift sweeps, and sub-baseline search capacity are
closed as independent paths.
