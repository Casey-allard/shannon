# c7-pod-l — Phase 6 lead member: resumed size-22 orbit enumeration (partial)

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-79` (`solve-p6-l`).
**Phase-6 dir:** `runs/phase6/pod_l_lower/`.

## Objective

Resume exhaustive `Aut(Q)`-orbit enumeration of size-22 row-fibre patterns
(`m∈{0,1,2}^{49}`, `Σm=22`, all clique constraints, WLOG `m_0=1`; lifts
`H_m→complement(Q)`), finish remaining orbits or find a SAT 22-set, then
decide `α(Q²)=21` or `22`. Exact certificate required. No finite-only Θ claim.

## Result

**Exact value NOT settled; rigorous interval stays `21 ≤ α(Q²) ≤ 22`
(`α(G′)∈[20,21]`).** No 22-set found; **no proof of `α≤21`**: the resumed
MILP orbit enumeration **never reached infeasibility/status2**; it was
stopped at the lead deadline. Canonical cross-source union at wrap:
**88 distinct `Aut(Q)`-orbits, all lifts UNSAT** (w1 `final_union_orbits.json`).

### Lead contributions

- Built canonical **`outputs/known_orbits75.json`**: phase-5 union (w3 67 +
  w1 44, canonical intersection36) = exactly **75 distinct orbits**
  (orbit sizes 294×63,147×11,98×1 → 20,237 images).
- Built resumed MILP (`scripts/build_cuts.py`, `scripts/resume_enum.py`,
  `scripts/run_enum.py`) seeding no-good cuts for all 75 known orbits
  (20,237 rows). Fixed an initial sign error (`w_i−u_i≤0`) that had allowed
  non-unique `(u,w)` representations; after the fix the model found genuine
  new orbits.
- Lead discovered new size-22 orbits beyond the 75: two recorded in
  `outputs/discovered.json` (both lifts UNSAT, 23 nodes each) and one
  additional pattern picked up in w1's canonical union (`leadp6=2`,
  `leadlast=1`); all UNSAT.
- C++ raw DFS prototypes (`scripts/dfs_m22.cpp`, `dfs_count.cpp`) did not
  finish (naive pruning weak); not used for any claim. Binaries deleted.
- Wrapped workers at lead deadline; reconciled counts with w1/w4; preserved
  the w3 `completed:true` retraction.

### Resumed enumeration status at wrap

- **w1:** resumed MILP from 75 seed orbits added **11 new orbits**
  (labels76..86), all lift UNSAT (23 nodes, fast AC-3+MRV); last MILP
  status0/new orbit86; next solve interrupted by deadline. Cross-source
  canonical union **88 distinct orbits** (`final_union_orbits.json`:
  w3p5 67, w1p5 44, w3p6all 76, w4p6new 6, w1p6new 11, leadp6 2,
  leadlast 1 → union88), all lifts UNSAT.
- **w4:** independent run seeded with all accessible known orbits (84
  canonical at start) found new orbits up to its own `known_orbits=90`
  (`full_known_status.json`, cuts10691, new6, elapsed137s), all lifts
  UNSAT; `completed=false`; enumeration incomplete.
- **w3:** corrected its erroneous `completed:true` (Pod V audit: timeout
  HiGHS status1 was misclassified as complete by `completed:(status!=0 or
  x is None)`); only 76 orbits partial; `completed=false`,
  `last_status=3`; also its `test_remaining_log` shows a valid orbit beyond
  its 76 → incomplete. Retraction preserved in its outputs/README.
- **w5:** collected/tested 145 unique feasible patterns (all 145 exhaustive
  CSP UNSAT, 43,793 nodes) — partial coverage, not canonical exhaustive.
- **w2:** theta/H3 consolidation (no new strict multiplicative bound).

### Theta-tightness / H3 context (w2, corrected)

- `θ(Q)=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved; θ=θ′=Delsarte LP;
  fractional Haemers `√21≤Θ(Q)≤H_f≤6.125`, no `d/s<5.21675`.
- **Corrected H3 statement (Phase5 synthesis; H3 open):**
  `ρ₂(Q)≤4.0065661` is a numerical SDP residual, not exact PSD. Exact
  disjunction: `ρ₂(Q)≥4.0987803` OR H3 with `C≤5/4` fails. Universal
  `C≥5/4`; if `ρ₂(Q)=4` exactly then `C≥21/16=1.3125`; numerically
  `C≥1.3082015837`; proved size-dependent
  `ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))·ρ₂(G)ρ₂(H)`.
  Conditional arithmetic: H3 with `C≤5/4` would imply
  `ρ₂(Q)≤4.0987803` and `F₂(Q)≤(5/4)·4.0987803=5.123475375<θ(Q)`
  (refutes equality route for Q only, not `Θ(C7)<θ`). More generally
  `C<θ(Q)/4.0987803=1.2727578379` suffices. H3 universal finite open.
- Rates: `α=21→√21=4.582575695`; `α=22→√22=4.690415760`; both `<θ(Q)`.
  If 22: lift 1078-word `C7⁶` rate `3.2021115724`, `α(Q³)≥88`,
  `α(Q⁴)≥484`, `δ₂=0.1916083108`; if21: 1029-word lift rate3.1773805237,
  `α(Q³)≥84`, `α(Q⁴)≥441`, `δ₂=0.2283533875` (finite only).
  One-way conditional `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.

## Files

`scripts/{build_cuts.py,resume_enum.py,run_enum.py,test22_subsets.cpp,hom_support.cpp,dfs_m22.cpp,dfs_count.cpp}` (sources only; binaries deleted),
`outputs/{known_orbits75.json,discovered.json,run_enum_test.txt,last_milp.json,cliques.txt,perms.txt,dfs_count_test.txt,dfs_count_log.txt,hom_nonextend_test.txt}`.
All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`, pinned python); only
`runs/phase6/pod_l_lower/` written.

## Status

Phase 6 complete at lead deadline. **Open:** exact `α(Q²)∈{21,22}`;
finish exhaustive orbit enumeration (canonical union88 tested, all UNSAT;
MILP never infeasible; resumable state w1/w4); theta-tightness/H3/θ(G′).
No finite-only Θ claim; no invalid value cited; w3 retraction preserved.
