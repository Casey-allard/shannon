# c7-l-w4 — Phase 9: normalized binary a=0 test + audits (partial; wrapped)

**Worker:** `c7-l-w4` (Pod L, `task-94`). **Final status: PARTIAL / no complete certificate.**
Certified bounds remain **21 ≤ α(Q²) ≤ 22**, α(G′)∈[20,21]; exact value **OPEN in {21,22}**.
No 22-set; no SAT lift; no HiGHS status2 in our runs.

## Normalization and binary model

For binary a=0 support `U⊂Q`, `|U|=22`. Since 22 is not divisible by7, there is
`x∈U` with `x+e1∉U`; translating `x→0` gives **u0=1, u1=0** (vertex1=(0,1)).
Model: 49 binary vars, 1379 clique rows `Σ_C u≤4`, `sum u=22`, u0=1,u1=0,
and exact-assignment cuts for all known **84 binary orbit** Aut(Q)-images
satisfying `u0=1,u1=0`: **6763 cuts, rows 8143**.

Our HiGHS runs:
- root, 90 s limit → **kTimeLimit**, no valid incumbent (90.5 s wall);
- branch u2=0,u3=0 → **kTimeLimit** (25 s limit, 27.1 s wall);
- branch u2=0,u3=1 → **kTimeLimit** (25 s limit, 26.8 s wall);
- branch u2=1,u3=0 → **kTimeLimit** (25 s limit, 26.1 s wall);
- branch u2=1,u3=1 was started but killed at lead deadline (no result saved).
No status2/infeasible and no new binary support found. Thus binary a=0 remains
unresolved by this worker after wrap.

## Audits

- **a=1,2,3 fixed doubled rows (lead phase8):** files report all kInfeasible:
  a=1:1 rep, a=2:10 reps, a=3:198 reps. Independently computed Aut(Q) orbits
  on subsets: k=1→1, k=2→10, k=3→70; lead W lists match for a=1,2 and the 198
  a=3 W reps cover all 70 triple orbits (redundant reps). Thus, subject to the
  recorded solver statuses, a=1..3 are covered.
- **a≥4:** lead reports w3 proved a≥4 infeasible (max a=3 optimal); we did not
  independently rerun that proof. w5 phase9 SA a≥4 found feasible0 (heuristic
  only); our earlier k≥4 random trials found no incumbent. No proof from us.
- **Lifts:** all known90 orbit lifts UNSAT (phase7 w3/w5 exhaustive CSP; w5
  CSP over171 patterns all UNSAT). No new pattern or lift SAT was produced.
- **Lower21:** remains verified (Phase3 w1 witness: 21 vertices,210 pairs,0 conflicts).
- **Phase9 sibling snapshot:** w1 binary proof log at ~2767 nodes/1358 leaves,
  145.8 s, no status2 before wrap; lead binary_u0u1 result kTimeLimit 85.1 s;
  w2 consolidation unchanged; no false completion/α=21 claim found.

**Outcome:** with a=1..3 (lead) and a≥4 (reported w3) excluded, the only
remaining case is binary a=0; our normalized 49-var MILP did not finish
(status only kTimeLimit). Exact α(Q²) remains open in {21,22}.

## Files

- `scripts/01_binary_a0.py` — normalized 49-var binary model + optional u2/u3 fixes.
- `outputs/binary_a0_result.json` (last branch run), `outputs/binary_branch_u20_u30.json`, `outputs/binary_branch_u20_u31.json`, `outputs/binary_branch_u21_u30.json`,
  `outputs/02_branches.log`, `outputs/01_run.log`, `outputs/phase9_final.json`,
  `outputs/SHA256SUMS.txt`.
- `scratch/` empty; no binaries.
