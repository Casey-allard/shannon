# c7-l-w5 — Phase 7: exhaustive lift CSP over known-90 + new random size-22 patterns

Worker `c7-l-w5`, Pod L, Phase 7. Read `PHASE6_SYNTHESIS.md` and phase-6
outputs. Wrote only under this member directory; no git/installs/subagents/
binaries; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** Settle `α(Q²) ∈ {21,22}` using the lead's canonical union of 90
size-22 orbits plus any new phase-7 orbits. **Result:** no new orbits from
phase-7 siblings; all **171** collected unique patterns (including the 90,
phase-6 extras, and 20 fresh random feasible patterns) are **exhaustively
UNSAT** for lifts. No 22-set found; `21 ≤ α(Q²) ≤ 22` unchanged.

## 1. Collection from siblings / lead

`scripts/p7_csp.py`, `outputs/p7_csp.json`, `outputs/p7_csp.log`,
`outputs/p7_summary.txt`:

- Lead `known_union_all.json`: **90 distinct size-22 orbits** (`reps` length
  49, sum 22, entries 0/1/2; 90 verified).
- Phase-7 sibling outputs (read at run time): w1 `state_p7.json` (known 90,
  `new_count=0`, `completed=false`); w3 `progress.json` (known 90,
  `new_orbits=[]`, `completed=false`, `last_status=kTimeLimit`); w4
  `phase7_enum_final.json` (`initial_known=90`, `final_known=90`,
  `new_count=0`, `new_orbits=[]`, `completed=false`, `last_status=kTimeLimit`);
  lead `p7_run.txt`/`p7_test.txt` (seed 90, cuts 10691, no solutions,
  time-limit statuses). **No new phase-7 orbits were discovered by any
  sibling.**
- Our loader also collected phase-6 sources: w1 `size22_orbits_m012.json`
  adds 36 new patterns, w1 `sample_orbits22.json` adds 25 new patterns, plus
  **20 fresh random feasible patterns** from random-objective MILPs
  (`outputs/p7_random_patterns.json`): 20 patterns from 26 trials with
  `Σm=22` over the 1379 maximal-clique constraints, some forcing `m_v≥2`.
  Total **171 unique patterns**.

## 2. Exhaustive AC-3 + MRV lift CSP (no node cap)

- Every pattern `m` expands to the 22-vertex graph `H_m` (copies of row `x`;
  edges between distinct copies iff same row or Q-adjacent rows). A lift is
  exactly a graph homomorphism **`H_m → complement(Q)`**: assign labels in
  `Z7²` with every edge difference outside `T=S_H∪{0}`.
- Solver: 49-bit domain arc-consistency propagation + MRV backtracking,
  maximum-degree vertex fixed to label 0 by translation symmetry, **no node
  cap** (only time-recorded).
- **All 171 patterns UNSAT (exhaustive):** 23.7 s, total 335,601 nodes, max
  45,497 nodes. Shape distribution: 142 binary `{1:22}`; 6 `{1:20,2:1}`;
  6 `{2:3,1:16}`; 8 `{1:18,2:2}`; 9 `{1:16,2:3}`.
- **No SAT lift, no 22-set witness, no 231-pair verification, no 1078-word
  C7⁶ lift.**
- **Coverage caveat.** Sibling orbit enumeration was not exhausted (their
  MILP runs hit time limits with no new orbits). Hence this certifies the 171
  collected patterns only, not all feasible size-22 orbits; not a proof of
  `α(Q²)≤21`. `21 ≤ α(Q²) ≤ 22` remains the certified interval.

## 3. Theta / rates context (concise)

- If `α(Q²)=21`: pure Q²-product rate `√21=4.582575695`; if 22:
  `√22=4.690415760`; both `<θ(Q)=5.216754753`; product families capped at
  `√22`. `θ(Q²)=27.214530` remains far above finite bounds.
- **H3 route closed (Phase-6 synthesis):** exact rational/interval PSD
  certificates `U1=4.06288159`, `U2=4.01221759` bound `ρ₂(Q)`; with
  `α(Q²)≥21`, any H3 constant forces `C≥21/U²` (`>5/4` with U1,
  `≥1.30451879>θ(Q)/4` with U2) and `Cρ₂(Q)≥21/U2=5.234013>θ(Q)`. Thus the
  entire `H3 ⇒ F₂(Q)<θ(Q)` route is dead; universal finite H3 remains open.
  The earlier conditional note in phase 5 is superseded by this Phase-6
  closure.
- `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` one-way remains the open equality target.

## 4. Files / reproduce

- `scripts/p7_csp.py` → `outputs/p7_csp.{json,log}`
- `outputs/p7_random_patterns.json`, `outputs/p7_summary.txt`
- `README.md`, `submission.json`

Run with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/p7_csp.py`.
