# c7-l-w4 — Phase 8: stronger formulations/case splits (partial; wrapped at deadline)

**Worker:** `c7-l-w4` (Pod L, `task-90`). **Final status: PARTIAL / no complete certificate.**
Certified bounds remain **21 ≤ α(Q²) ≤ 22**, α(G′)∈[20,21]; exact value **OPEN in {21,22}**.
No 22-set was found; no SAT lift; no global HiGHS status2/infeasible.

## What was tried (from canonical known90 orbits)

1. **Strong normalization m0=1** (`w0=0`): every non-all-2 pattern has a single row;
   all-2 is infeasible. Model with only m0=1 Aut(Q) image cuts: **cuts10646, rows12075**.
   Result: 60s **kTimeLimit**, no valid incumbent (65.4s wall). Not proof.
2. **Split by number of double rows k=Σw** (known: k0=84 orbits, k1=3, k2=1, k3=2):
   - k=0: cuts10142, 25s kTimeLimit no incumbent
   - k=1: cuts300, 25s kTimeLimit no incumbent
   - k=2: cuts108, 25s kTimeLimit no incumbent
   - k=3: cuts96, 25s kTimeLimit no incumbent
   - random-objective search for k=0..3 found only known orbits; k≥4 no valid incumbent in12s (not proof).
3. **Variable branch tests** (m0=1 plus fixed m_v):
   - v=1,val=0: 20s kTimeLimit
   - v=1,val=1: 20s kTimeLimit
   - **v=1,val=2: kInfeasible in3.2s** (valid isolated subcase proof only)
4. **Recursive variable-branching MILP** with all known90 cuts, 4s node limit,
   static co-clique variable order: launched, but killed at the lead deadline
   before saving node stats/result (no feasible/new solution printed). Incomplete; no certificate.

**No new orbit, no lift SAT.** All known90 orbit lifts remain UNSAT (phase7 w3/w5
independent audits; w5 CSP over171 patterns all UNSAT). The isolated infeasible branch
`m0=1,m1=2` does not cover the remaining cases, so it is not a proof of α≤21.

## Phase8 sibling audit snapshot

- **w2:** consolidation; theta/rho2/alpha bounds unchanged; no new strict bound.
- **w3:** C++ B&B sources `m22_bb.cpp`/`binary_bb.cpp` present; outputs
  `bb_stderr.txt`, `binary_solutions.txt`, `raw_solutions_test.txt` were empty at
  inspection; no completion claim found.
- **Lead:** SA MCMC log ~10.22M steps, bestP=0, `sa_new.txt` empty; no new orbit/completion.
- **w1/w5:** no phase8 completion artefacts inspected; no false α=21 claim found.

## Files

- `scripts/01_m0eq1_test.py`, `02_split_k.py`, `03_branch_mv.py`, `04_recursive_branch.py`.
- `outputs/phase8_final.json`, `m0eq1_test.json`, `split_k.json`, `branch_v1.json`,
  `01_run.log`..`04_run.log`, `SHA256SUMS.txt`.
- `scratch/` empty; no binaries.

## Status rule

Completion requires a genuine global HiGHS status2 (or equivalent exhaustive proof)
with all orbits covered and all lifts UNSAT. Not achieved here. Lead's continued
symmetry/branching run may supply it; otherwise α(Q²) remains open in {21,22}.
