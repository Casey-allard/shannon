# c7-l-w4 — Phase 5: independent audit of alpha(Q²) ∈ {21,22}

**Worker:** `c7-l-w4` (Pod L, task `task-73`). **Certified status remains**

```
21 <= alpha(Q^2) <= 22,      20 <= alpha(G') <= 21.
```

The exact value is **not settled** by the phase-5 work completed/audited here:
no 22-set was found, but full size-22 row-fibre pattern coverage is still
pending (w3 orbit enumeration was at 36 orbits and running when this report
was finalized). No 22-set candidate was supplied by any worker.

## Files

- `scripts/01_phase5_audit.py` — independent audit: 21-set lower, lead's
  non-extendable size-22 support, expanded-domain AC-3/MAC lift tester,
  independent random size-22 pattern samples, independent re-test of w3
  representative orbits, sibling summary.
- `outputs/phase5_audit.json/.txt`, `outputs/01_run.log`.
- No binaries/scratch files; `scratch/` is empty.

## 1. Size-22 row-fibre patterns and expanded-domain lift test

For a size-22 independent set in Q², row counts m_x=|S_x| satisfy the
maximal-clique constraints Σ_{x∈C} m_x≤4. Independently/earlier we verified
m_x≤2 for sum22 (max sum with m_0≥3 is 19<22; vertex-transitivity covers
every x). Observed pattern histograms include
`{0:27,1:22}`, `{0:28,1:20,2:1}`, `{0:29,1:18,2:2}`, `{0:30,1:16,2:3}`.

**Lift equivalence.** If row x has m_x=1 put a vertex y_x∈Q; if m_x=2 put an
unordered non-edge pair {a,b} in Q (difference in T=Z7²\S0, |T|=22, i.e. an
edge of complement(Q)); for adjacent rows x~x' all cross pairs must be
T-adjacent in complement(Q). This is a graph homomorphism
`H_m -> complement(Q)` where H_m replaces a row of multiplicity m by m twins
(making a clique K_m), and edges between adjacent rows are complete bipartite.
Our `lift_feasible(m)` implements exhaustive AC-3 arc-consistency + MRV
backtracking over domains: 49 vertices for m=1, 539 T-pairs for m=2; one
m=1 variable is fixed to image 0 using vertex-transitivity of complement(Q).

**Independent samples (all UNSAT):** 10 independent random-objective size-22
integer solutions (6 binary, 1 with one double, 3 with three doubles) all
have no lift (23/9/21/101 search nodes). **36 logged representative orbits**
parsed from w3's running enumeration were re-tested independently with our
expanded-domain CSP: all clique-feasible, all lift-UNSAT, and their orbit
sizes match our independent Aut(Q)-orbit computation. w1's random pattern
samples (`hist {0:27,1:22}`, `{0:28,1:20,2:1}`, `{0:30,1:16,2:3}`) are UNSAT too.

## 2. Lead's non-extendable size-22 support — independently verified

Support
`[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]`
(size 22):

- clique-feasible: every maximal clique C of Q has |S∩C|≤4 (1379 cliques);
- **not** a subset of any of the 147 size-23 optimal supports;
- `Q[S] -> complement(Q)` homomorphism is **UNSAT** (exhaustive MAC,
  search tree 23 nodes in our implementation; lead's C++ reported
  feasible0/nodes1128 with a different ordering — consistent).

So this support is a genuine size-22 row-fibre pattern outside the
removable-from-23 family, and it is not realizable. It demonstrates that
checking only subsets/removals of the 147 size-23 supports is insufficient.

## 3. Lower bound 21 re-verified

Phase-3 w1 `q2_ils_cpp.json` decoded through the matching G′ ordering plus
origin gives 21 vertices, **210 pairs, 0 conflicts**: independent 21-set in
Q². Hence α(Q²)≥21 and α(G′)≥20.

## 4. Phase-5 sibling audit

- **w3 `enumerate_m22.py`:** Aut(Q)-orbit enumeration of integer row-fibre
  solutions of sum22 using nested binary (u,w) variables (m=u+w, w≤u) and
  no-good cuts. At finalization its log had **36 orbits**, every one
  `lift False` (mostly 23 nodes), with `completed=false` still running;
  `m22_enumerate.json` was mid-write/partial. **No exhaustive size-22
  coverage or α(Q²)=21 proof is claimed yet.** The 36 reps available were
  independently re-tested UNSAT by us (above). Our separate audit
  (`scripts/02_audit_w3_enum.py`, `outputs/w3_enum_audit.json`) independently
  verifies: max sum with m_0≥3 is 19 (<22) and m_0≥4 is 16 (<22), so the
  m∈{0,1,2} restriction is complete; the (u,w) nested-binary encoding, u0=1
  translation normalization, full 294-image no-good cuts, and expanded twin
  lift model (same-row twins made adjacent, target = complement(Q)) are sound.
  w3 was still running (~36 orbits logged) at snapshot; completion status not
  yet available.
- **w5 phase5:** `search22` / `lift_orbits22` tested only 12 Aut-orbits of
  the 3381 removable-from-23 candidates, all lift-False; no 22-set found;
  heuristic/MILP searches no22. Its output does not cover all size-22
  row-fibre patterns; no false bound claimed.
- **w1 phase5:** random size-22 pattern probe and sample lifts all UNSAT;
  ILS runs seeded at 20 had not produced any 22-set at inspection; no
  completion/false bound claimed.
- **w2 phase5:** consolidation only: no new strict multiplicative bound;
  `theta(G')` SDP unsolved; bounds `[21,22]`; theta(Q)=5.216754752740535,
  theta(Q)²=27.214530150240957, fractional Haemers bracket `[√21,49/8]`.
- **Lead:** non-extendable example independently verified; `test22_subsets`
  UNSAT results consistent.

## 5. Final status of this worker

- Certified phase-4 chain stands: `α(Q²)≤22` (row-fibre ILP max23; no
  m_x≥2 at sum23; unique 147-support orbit; Q[S]→complement(Q) unsat) and
  `α(Q²)≥21`; `α(G')∈[20,21]`.
- Phase-5 attempts found **no 22-set**; all tested size-22 pattern classes
  (binary and nonbinary with 1–3 double rows, including the lead's
  non-removable example) are lift-UNSAT.
- **Exact α(Q²) remains open in {21,22}** pending completion of exhaustive
  size-22 orbit coverage (w3) or an exact proof/refutation; no all-n capacity
  claim.
