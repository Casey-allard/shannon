# c7-t-w2 — Phase 4: exact screening/certificates for the 26 hard sparse P3/77 candidates

Write scope: only `runs/phase4/pod_t_tensor/agents/c7-t-w2/`.
Scripts: `scripts/screen_phase4.py`. Outputs:
`outputs/coord_screen_phase4.json`, `outputs/hard_ls_partial_phase4.json`,
`outputs/block_ansatz_phase4_partial.json`.

All certificate checks are exact over Q. LS residuals are numerical diagnostics
only and never used as proofs.

## 1. Hard candidate set (26)

From w4 phase-2 catalogs:
* P3 (11): `escape_search_p3.json` rank-drop records with no coordinate and no
  known block certificate: indices 0,1,2,3 (ranks `(7,7,7)`), 6,8,9,10,11,13,15
  (ranks `(7,6,7)`).
* 77 (15): `escape77_milp.json` supports with no coordinate/block certificate:
  indices 0,2,6,7,8,9,10,11,13,16,17,20,24,28,30 (including the four
  rank-`(7,7,5)` supports 6,13,16,28).

The exact hard list is loaded programmatically from the two w4 JSON files in
`screen_phase4.py:load_hard()`.

## 2. Exact coordinate-projection certificates (new, complete for all 26)

Checked all 35 four-subsets `W` for each hard tensor and verified exact
contraction `(A⊗A⊗A)T = <4>` with `A` the coordinate projection onto `W`
(diagonal entries 1, all off-diagonal entries 0 over Q):

* **P3 rec0** (size 20, ranks `(7,7,7)`): `W = [1,3,4,6]` — **exact D4
  certificate**; full A rows persisted in `outputs/coord_screen_phase4.json`.
* **P3 rec1** (size 20, ranks `(7,7,7)`): `W = [1,3,5,6]` — **exact D4
  certificate**; full A rows persisted.
* All other 24 hard candidates: no coordinate 4-subset gives a diagonal
  restriction (`coordinate_certificates = []`).

These two certificates are exact rational `Q(T) ≥ 4` proofs for P3 rec0/rec1
(previously listed among the hard rank-`(7,7,7)` candidates without
coordinate certificates).

## 3. Block ansatz and general A,B partition pairs

`screen_phase4.py` exhaustively scans all 8,400 ordered 4-block partitions for
`A=B` and solves for C linearly over Q using modular consistency filtering +
exact rational verification. It also tests 60 random independently chosen
ordered-partition pairs `(A,B)` per candidate, with C solved linearly.

Completed (before lead-requested stop/timeout): P3 rec0,1,2,3,6.
* All five: **no** A=B ordered-block certificate among all 8,400 partitions.
* All five: **no** certificate among 60 random general distinct `(A,B)`
  ordered-partition pairs each.
* Combined with the complete coordinate screen: P3 rec0 and rec1 are sealed by
  coordinate certificates; P3 rec2, rec3, rec6 have no coordinate/A=B-block/
  random-general-AB certificate in the completed scan.

Not completed: P3 rec8–15, all 15 hard 77 candidates, and the remainder of the
6,600 other general A,B pairs. The earlier phase-2 run also completed random
general-AB scans for 17 of 26 hard candidates (350 pairs each) with no
certificate found; that output is in
`runs/phase2/pod_t_tensor/agents/c7-t-w2/outputs/hard_candidates_phase2_partial.json`
and was not repeated here.

## 4. LS D4 residual screening

Complete for all 11 hard P3 candidates and 7 of 15 hard 77 candidates
(`outputs/hard_ls_partial_phase4.json`):
* P3 residuals: `7.18e-16` to `2.02e-13`.
* Tested 77 residuals: `1.68e-14` to `2.89e-11`.
* All are tiny, giving **no numerical flag of failure of `<4>` restriction** and
  no `Q(T)=3` candidate signal. The remaining 8 hard 77 candidates were not
  reached before the stop; recorded open. These residuals are diagnostics only.

## 5. Status summary (exact certificates known after this phase)

* Exact Q≥4 from this phase's coordinate certificates: **P3 rec0, P3 rec1**
  (full maps in `outputs/coord_screen_phase4.json`).
* No new exact certificate for the other 9 hard P3 candidates or for the 15
  hard 77 candidates in this phase. Their status remains as carried from
  phase 1/2: `O34_allones` F567 numeric-only; F357/F367 accepted via Pod V
  Krawczyk; hard P3/77 remain without persisted exact rational maps here.
* No exact `Q(T)=3` witness and no `Q~(T)<theta` certificate was obtained.
* No covering theorem proved; coordinate/block ansatz is already known not to
  cover all sparse escape supports (O7 and F567 O34).

## 6. Limitations

* Exhaustive A=B block scan and random general-AB scans are partial due to
  phase stop (completed only P3 rec0,1,2,3,6; LS only 18/26; no exhaustive
  8,400² general A,B pair scan).
* Rational reconstruction/homotopy from high-precision solutions was not
  completed; all residual values are numerical.
* Coordinate certificates for P3 rec0/rec1 are exact and suffice as `Q(T)≥4`
  proofs for those two tensors only.
