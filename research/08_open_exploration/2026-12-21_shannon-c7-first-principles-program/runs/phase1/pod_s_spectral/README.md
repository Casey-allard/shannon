# Pod S — Phase 1 (`c7-pod-s`, task-55, tree-6be26c8968d658d3)

Phase-1 focus: decide whether the Phase-0 candidate `F_2` (Fekete closure of
the level-2 Lasserre bound `ρ_2`) is a valid spectral point; test/prove/refute
H2 and H3; assess `liminf_n ρ_2(C7^{⊠n})^{1/n}<θ`; seek one different concrete
closure/spectral point from a locally defined monotone `ρ`.

**Read in this order:**

1. `PHASE1_RESULTS.md` — full Phase-1 report: H2 proved, supermultiplicativity
   proved, H3 open (C≥5/4; observed ratio sup 1.25), asymptotics strongly
   θ-tight, alternative closures all killed, exact calibration/verification.
2. `BLOCKER.md` — remaining open lemmas (H3; asymptotic strict drop; VSC
   exponential deficit) and falsifiers.
3. `LEDGER.md` — every item P1..P21 with status/evidence.
4. `ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json`.
5. `lead/` (lead scripts/outputs + `SUPERMULTIPLICATIVITY.md`),
   `w1_h2_monotonicity/`, `w2_h3_submultiplicativity/`,
   `w3_asymptotics_theta/`, `w4_alternative_closure/`, `w5_certification/`.

**Headline:** no corridor movement (`3.2588407547461085 ≤ Θ(C7) ≤
3.3176672073940954`). `F_2` is θ-tight and not a spectral point; no new
strict closure/spectral point below θ survived. All numerical data labelled;
no unproved all-`n` claim promoted to a Θ bound.

All Python via `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git, no installs, no
protected/other-pod writes, no `__pycache__`.
