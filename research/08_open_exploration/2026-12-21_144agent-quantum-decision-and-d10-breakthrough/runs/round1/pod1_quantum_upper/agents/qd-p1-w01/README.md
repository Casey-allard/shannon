# qd-p1-w01 — clean-room degree-4 clique-localizer reduction specification

- Agent: `qd-p1-w01` (Pod 1, `pod1_quantum_upper`; lead `qd-pod1`)
- Shared task: `task-35`; tree `/` campaign tree `tree-a7e8c2de89848c9d`
- Scope: read-only reconstruction from definitions; writes only in this
  directory. No git, no installs, no protected paths, CPU only.
- Status: **complete specification / structural reconstruction**; no new
  `alpha*(C7^2)` upper-bound certificate claimed (this seat's assignment is the
  formulation/reduction spec, not a solver run).

## Results (all independently recomputed here)

1. **Automorphism group.** `Aut(C7 (strong) C7) = D7 wr S2`, order **392**.
   Five explicit affine generators (rot_x, refl_x, rot_y, refl_y, swap)
   generate exactly the 392 affine maps by permutation closure; all are graph
   automorphisms.  An independent 4-clique + 1-WL stabilizer count also gives
   `49 * 8 = 392` (pointwise `Q0` stabilizer trivial, `Q0` setwise stabilizer
   `D4` of order 8), so there are no extra automorphisms.
2. **Aut orbits / stabilizers.**
   - vertices: 1 orbit, size 49, stabilizer 8;
   - unordered pairs: 10 orbits, sizes `49^1, 98^6, 196^3`, stabilizers
     `8^1, 4^6, 2^3`;
   - ordered pairs: 10 orbits, sizes `49^1, 196^6, 392^3`, stabilizers
     `8^1, 2^6, 1^3`;
   - maximal 4-cliques (the 49 `2x2` squares): 1 orbit, size 49, stabilizer 8.
   All reps and stabilizer elements (as affine 5-tuples) are in the JSON.
   `D4(Q0)` on ordered vertex pairs has 325 orbits; `Aut` on ordered vertex
   triples has `VO=325` orbits, and with cyclic trace rotation `CY=109`.
3. **Old degree-3 parameters** (`m=11`): `p` (1) + `a_d,b_d` (10+10) +
   third moments (371 real) = **392**.  Third-moment nonzero trace-cyclic
   orbits: same 109, two-message 208, distinct-message 54 (=371); zeros
   0/117/55 respectively.
4. **Degree-4 extension** (as built): X **20**, E **1463**, T **3082**;
   total **4957** real variables.  Under `H0 = S_{m-1} x D4(Q0)` the site-pair
   index set has `5 * 325 = 1625` orbits each for E,T.
5. **Zero-product identities missing from the as-built equalities: 552 scalar
   rows** = X 3 + E 177 + T 186 orbits (T has 372 real columns).  Conditions:
   `M[b,c]=0` when messages differ and vertices are confusable, plus the
   Q0-specific zeros (`T`: `msg(c)!=0, vertex(c) in Q0`; `E`: left or right
   message nonzero with vertex in Q0).  Counts: T hard 84 / additional new
   186 (198 total condition overlaps 12 hard); E hard 162 / additional 177
   (198 total overlaps 21 hard); X 3.  All missing columns are `>=392`, hence
   independent modulo the 27 existing equalities: augmented rank `27+552=579`,
   nullity `4378`; the tightened space is **4405** variables
   (`392+17+1286+2710`).
6. **Equalities:** 53 rows (50 real/imag split of 25 complex sum-identity rows
   + 3 closed-b zero rows), exact rank **27** over Q (sum rows rank 24 +
   closed b rank 3), 955 nonzero integer entries, 18 zero rows, 36 distinct
   rows (35 distinct nonzero).  All rows supported on old 392 columns.
7. **Inequalities:** 44 rows (p>=0, 49p<=1, S<=p, a0<=S, and per 10 orbits
   a_d<=S, b_d<=S, a_d>=0, b_d>=0), exact rank **21** over Q, 251 nonzero
   entries.  Rank excess is 23 (`44-21`).  **This is not 23 removable
   inequalities**: there is one exact duplicate (`a0<=S`), and an LP-based
   literal redundancy test finds **25 rows implied by the others and 19
   essential** (the 19 essential rows alone imply all 44).  This independently
   agrees with and is superseded by the w16 finding (rank-21 != 23 removable;
   19 essential).
8. **Block structure:** 22 realified PSD blocks:
   old `[42,20,12,6,24,12,24,12,48,24,50,49]` plus K-doubled
   `[84,40,24,12,48,24,48,24,96,48]`; svec rows 19,496; `A` shape
   19,593 x 4,957.  D4 multiplicities on `C^49`: `(A1,A2,B1,B2,E) =
   (10,3,6,6,12)`; old complex sizes `[21,10,6,3,12,6,12,6,24,12]` and M2
   `[50,49]`; K doubles each complex size.

## Four prior blockers as they appear in the formulation

- **Explicit-zero bloat:** eq block stored `53*4957=262,721` vs 955 true;
  ineq block `44*4957=218,108` vs 251 true.  With prior PSD nnz 268,671 this
  is stored 749,500 vs true 269,877 (479,623 explicit zeros).
- **Missing 552 zero rows:** see item 5; exact conditions and counts above.
- **Redundant inequalities:** rank excess 23; LP literal split 25 implied /
  19 essential; exact duplicate present.  Use LP/essential rows, not rank
  excess.  Superseded by w16.
- **max-p objective:** natural objective max `p=tau(A_a)` is a moment, not
  `alpha*`.  Correct route is direct `m=11` feasibility (zero objective) and
  an exact rational/interval Farkas dual `Y>=0` for infeasibility; the model
  and dual inequality are written explicitly in `FORMULATION.md` §8.
- **Gap strip inequality:** recorded from prior `ROUPER_REPORT_R2.md` §4
  (`S_a=7-2TrV_{P_a}`, `D=49-4m`, strip `TrV_{P_a}<=3`, `S_a>=1`, `d>=4`);
  open in general, not a linear SDP constraint.

## Deliverables

- `FORMULATION.md` — mathematical definitions: graph/group, protocol/moments,
  full degree-4 moment matrix and localizers, X/T/E, equalities/inequalities,
  zero rows, symmetry reduction/invariant subspace, block structure, four
  blockers, provenance and honest gaps.
- `outputs/reduction_spec.json` — deterministic machine-readable spec: group
  generators/order/392 elements, orbit reps+stabilizers, orbit-size histograms,
  raw index orbit counts, old parameterization reps/masks, all 1625 H0 orbit
  reps with zero flags, exact 53 equality rows and 44 inequality rows, block
  structure, 4,957 and 4,405 variable counts, prior cross-checks.
- `outputs/inequality_redundancy.json` / `.log` — LP classification (25
  implied, 19 essential).
- `scripts/build_reduction_spec.py` — standalone stdlib-only builder
  (~11 s, deterministic; no prior-campaign imports).
- `scripts/analyze_inequality_redundancy.py` — scipy/HiGHS LP analysis.
- `submission.json` — machine-readable status/claims/evidence/honest gaps.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_reduction_spec.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/analyze_inequality_redundancy.py
```

## Honest gaps / limitations

- The PSD coefficient nnz 268,671 (and therefore total stored/true nnz
  749,500/269,877) is inherited from the prior export; this clean-room script
  did not rebuild the 268,671 PSD-matrix coefficients.  Equality/inequality
  nnz, ranks, zero counts, variable/orbit counts and block sizes are all
  independently recomputed here.
- The 25/19 inequality redundancy classification is float64 LP with a wide
  gap to zero; only the duplicate pair is an exact literal identity.  w16 is
  authoritative for the essential (19) count.
- No CLARABEL solve, no Farkas/rational dual certificate, no POVM m=11 code,
  and no new `alpha*(C7^2)` bound were produced by this seat.  `alpha*(C7^2)
  in {10,11}` remains open.
- The clique-localizer SDP is a valid subcone of the full degree-4 NPA SDP;
  feasibility at m=11 would not prove existence of an m=11 POVM code.
