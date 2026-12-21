# c7-l-w4 — Phase 13: exact alpha for deg68 and deg74 quotient graphs

**Worker:** `c7-l-w4` (Pod L, `task-109`). **Wrapped with partial exact result.**

- **H=(0,1,1,3), deg74: α=14 exact** — HiGHS `kOptimal` at 120.3 s;
  witness size14 independently verified pairwise independent.
- **H=(0,1,1,2), deg68: 14 ≤ α ≤ 15** — HiGHS max-MIS timed out at300 s
  with incumbent14 (verified) and final dual bound −14 (objective
  minimized = −#chosen other vertices, x0 fixed1), giving total α≤15.
  A separate feasibility model requiring a 15-set (`x0=1` + ≥14 others)
  timed out at180 s with no feasible witness; did **not** prove infeasible.
  So exact deg68 remains **{14,15}**.

**No `α(C7^4)=108` assumption was used**; the deg68 upper15 is a HiGHS
dual bound from the optimization run.

## Model / graph

Quotient of strong product C7^⊠4 by H: 343 cosets F7^4/H, adjacency classes
of D4={0,±1}^4. Fix vertex0=1 by translation transitivity; exclude its
neighbors; choose max binary independent set among remaining allowed vertices
(275 for deg68, 269 for deg74) with edge constraints x_u+x_v≤1. HiGHS 1.16.1,
threads4, mip_rel_gap0.

- **deg74 (0,1,1,3):** status `HighsModelStatus.kOptimal`, α=14, elapsed
  120.3s. Witness `[0,12,81,86,111,116,182,194,211,223,245,289,320,325]`,
  valid. Log `outputs/deg74.log`.
- **deg68 (0,1,1,2):** status `kTimeLimit`, incumbent14, elapsed300.3s.
  Witness `[0,31,68,93,105,130,149,184,210,221,283,288,306,320]`, valid.
  Final HiGHS stats: Primal bound −13, Dual bound −14, Gap 7.69%. Since the
  objective is integral and equals −(number selected besides0), dual bound
  −14 ⇒ total α ≤15. Log `outputs/deg68.log`.
- **deg68 no-15 feasibility:** variables allowed, x0=1, edge constraints,
  row sum_{others}x ≥14 (total≥15), zero objective; 180.9s → `kTimeLimit`,
  no feasible incumbent (`outputs/deg68_feas_ge15.json/.log`). Inconclusive:
  did not prove infeasibility, so α=14 not certified for deg68.
- Triangle-enhanced MILP (all 77,500 triangles) was started then stopped
  before result; log `outputs/deg68_tri.log`. C++ complement max-clique B&B
  attempted; no result in ~30 s; source `scripts/02_maxclique.cpp`, binary
  deleted.

## Files

- `scripts/01_exact_alpha.py` (long MILP both types),
  `scripts/02_maxclique.cpp`, `scripts/03_tri_deg68.py`,
  `scripts/04_feas_deg68.py`.
- `outputs/phase13_final.json`, `deg74_result.json`, `deg68_result.json`,
  `deg68_feas_ge15.json`, `deg74.log`, `deg68.log`, `deg68_feas_ge15.log`,
  `deg68_tri.log`, `deg68_maxclique.log`, `deg74_maxclique.log`,
  `SHA256SUMS.txt`.
- `scratch/` empty; no binaries.
