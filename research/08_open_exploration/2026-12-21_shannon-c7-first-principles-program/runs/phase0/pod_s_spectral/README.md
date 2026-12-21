# Pod S — `c7-pod-s` (Phase 0, task-46, tree-6be26c8968d658d3)

Pod S track: invent/develop a new all-`n` multiplicative upper-bound mechanism
(graph spectral point / type-adaptive / graph-limit / entropy functional) that
could evaluate below `theta(C7)=3.3176672073940954`.

**Phase-0 deliverables (read in this order):**

1. `OBJECT.md` — the formal candidate (`F_2` = Fekete/asymptotic-spectrum
   closure of the level-2 Lasserre bound `rho_2`; general `F_rho` Closure
   Theorem), domain, normalization, monotonicity, multiplicativity, evaluation
   target, exact missing lemma.
2. `CALIBRATION.md` — exact anchors: C5 `sqrt5`, G27 `7` vs `9`, C7 finite
   ladder `3,10,33`, W32.3 window, weighted-C5 constants.
3. `BLOCKER.md` — program-level audit (weighted-C5 reduction not established as
   recorded) and the exact missing lemmas / falsifiers.
4. `LEDGER.md` — status of every idea tried (live / open / killed / prior-closed).
5. `ROSTER.json`, `POD_REPORT.md`, `POD_REPORT.json` — roster, phase report.
6. `lead/`, `w1_weighted_c5/`, `w2_graphlimit_corner/`, `w3_entropy_type/`,
   `w4_beyond_closed/`, `w5_calibration/` — each member's README, submission,
   scripts, outputs.

**Headline:** no all-n upper bound below `theta(C7)` obtained; corridor
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged. New formal
candidate + Closure Theorem, new proved collapses (Theorem W3-1 on entangled
test-state entropy -> Marton lambda; free-skew-field rank = ordinary minrank),
exact calibration, and an audit finding: the recorded weighted-C5 implication
`C(C5,P)<lambda(C5,P) => Theta(C7)<theta` is not established as written
(Step-19 letter inequality/Thm D2 have the opposite direction). Root has
acknowledged and is correcting the program diagnosis.

All scripts: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git, no installs,
no protected paths touched.
