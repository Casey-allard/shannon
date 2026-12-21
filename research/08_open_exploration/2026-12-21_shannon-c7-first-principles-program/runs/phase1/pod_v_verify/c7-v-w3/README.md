# c7-v-w3 — Phase 1 independent adversarial audit of Pod T (sparse sound tensors, Q~, 77-support families)

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-57`.
**Write scope:** `runs/phase1/pod_v_verify/c7-v-w3/` only (phase-0 dirs read-only).
**Pinned env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Status (final, 2026-12-21 ~18:40Z)

Pod T phase-1 deliverables audited: `runs/phase1/pod_t_tensor/{COMMON_BRIEF_P1.md, PHASE1_RESULTS.md,
BLOCKER.md, LEDGER.md, ROSTER.json}` and all worker/lead `README.md`, `submission.json`, `scripts/`,
`outputs/`. Poll log: `outputs/pod_t_phase1_poll.log`.

**Verdict: no complete proof; no corridor movement; no `Q~(T)<theta`, no `H(T)<theta`, no `Q(T)=3` witness.**

## Deliverables

- `submission.json` — 11 per-candidate verdicts, 9 errata/scope notes, receipts.
- `submission.md` — full human-readable report (verdict table + independently reproduced checks).
- `scripts/` — standalone checkers and independent reproductions (no Pod T code copied; w3/p1_candidates
  and w2 JSON imported read-only for tensor reconstruction only).
- `outputs/` — captured stdout/JSON of every audit check.

## Scripts

| script | purpose | receipt |
|---|---|---|
| `auditlib_w3.py` / `lawcheck.py` / `fitting_implication.py` / `calibrate.py` | inherited phase-0 exact core (copied into phase-1 scope): rational brackets, graphs, α, ranks, spectral-point law suite, fitting checks | (phase-0 outputs referenced) |
| `phase1_audit.py` | pattern-fitting P3/K3/77 supports, exact subrank certificates over Fp/Q, monomial weight checks | self-test |
| `check_dominance_cert.py` | exact D4 restriction + **maps-only vs full** Jacobian ranks; correct dominance criterion | `outputs/check_dominance_selftest.out` |
| `verify_w5_dominance.py` | rational lift and exact audit of w5 F567 witness | `outputs/verify_w5_dominance.out` |
| `audit_enum77.py` | independent 77-support matching/hyperedge/hitting-set audit | `outputs/audit_enum77.{out,json}` |
| `verify_w3_certs.py` | independent verification of all 16 w3 rational D4 certificates + T_Q4/T_cover singular-rank check | `outputs/verify_w3_certs.{out,json}` |
| `build_submission.py` | builds `submission.json` | — |

Additional inline receipts: `outputs/audit_p0_late_Q4.out` (phase-0 late T_Q4 re-verified),
`outputs/audit_lead_dominance.out` (lead F357 witness maps-only rank 64), `outputs/audit_w3_d4_certs.out`.
Phase-0 audit remains at `runs/phase0/pod_v_verify/c7-v-w3/` (read-only; its late-arriving T_Q4 result
was also re-audited here).

## Key conclusions

1. **Three maximal 77-support sound families** `{3,5,7},{3,6,7},{5,6,7}`, each 77 = 49 clique + 14+14
   non-clique, mode-permutation isomorphic; P3-star 63 not maximal — **VALID exact**.
2. **77 monomial classification**: 90,727 matchings, 3,346 orbits, 139 feasible orbit reps / 3,864 D,
   3,752 hyperedges, min hitting set **36/70** (independent MILP), max escape offdiag **34**;
   all 139 weight certificates exact integer (0 violations). ⇒ any 77-fitting tensor with ≥35 nonzero
   off-diagonal triples has `⟨4⟩≤_deg T` (`H(T)≥4` for degeneration-monotone points); escape needs
   ≤34 nonzero offdiag. **VALID computer-assisted exact** (LP-filtered infeasible reps caveat).
3. **Generic plain-subrank dominance `Q(T)≥4`** on a nonempty Zariski-open dense subset of each
   77-support space — **VALID**, after correcting the criterion to **maps-only Jacobian rank 64**
   (independently verified for both lead F357 and w5 F567 rational points; mode permutations give all
   three families). Caveats: sparse/singular tensors excluded (T_cover, T_Q4 have maps-only rank 40);
   P3/K3 and finite fields not covered; gives Q≥4 not Q~≥7/2.
4. **16 exact rational `D4≤T` certificates** (w3: 13 + 3 `O20_extraheavy`) — independently verified
   16/16 over Q, including lead minimal `O20` all-ones; hence `Q(T)≥4`, and by the **all-H seal theorem**
   `H(T)≥Q~(T)≥Q(T)` every admissible `H` gives `H(T)≥4>theta`. **VALID exact**.
5. **`T_Q4`**: `Q(T)=Q~(T)=4` exact, ranks (7,7,4); support is clique mask7 (not non-clique P3).
6. **No `Q(T)=3` witness; no `Q~<theta`; no `H<theta`; ML-P1 remains open.**

## Errata recorded (see `submission.json` for full text)

- `dominance_d4.py` docstring: full Jacobian rank 64 is insufficient; only maps-only rank 64 suffices
  (actual lead/w5 witnesses pass the stronger test; theorem valid).
- `PHASE1_RESULTS.md` §1.7 "All tested sparse candidates have exact Q≥4" is false/contradicts §1.4/1.6:
  three `O34_allones` are numeric-only.
- w2/w4 READMEs stale saying no exact D4 maps for lead O20 etc (w3 exact certificates supersede).
- w3 P1-W3-7 should not cite generic dominance for all-ones dense tensors (sealed by monomial theorem).
- `O34` rank profiles differ because different maximal escape supports are chosen per family.
- LP-filter caveat for 3,207 infeasible orbit reps; `T_Q4`/size-7 orbit tensors are clique-supported;
  w5 early maximality `False` was fixed at 13:33.
