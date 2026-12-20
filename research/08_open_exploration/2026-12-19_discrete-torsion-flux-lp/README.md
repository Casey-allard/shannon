# Discrete torsion-flux LP ascent + d=8 H49 quotient push

**CLOSED 2026-12-20 — non-liftable / superseded.** The C7^3 torsion-flux
column-generation LP is closed: its restricted value climbed past 34.5514 with
max_gain ~2e-2 (never a dual certificate) on a power where AlphaC7Cube.lean
already certifies exact alpha(C7^{boxtimes 3})=33, and no submultiplicative
tensor lift was obtained. All dependent subtasks (cube/strip closure,
C5^4/C7^4 torsion LP, asymptotic tensor-lift test, plaquette-torsion
Lasserre/SDP cut) are dropped.

**Final archived d=8 |H|=49 linear-quotient best:** M=10,633 (217 cosets,
|H|=49, 0 conflicts, 0 duplicates, 10633^(1/8)=3.18663247). This is final for
the |H|=49 linear-quotient family and remains below Pow8Lower.lean's pure-kernel
record M=12,119 (3.2392). No further linear |H|=49 quotient searches.

Status: active, first round in progress.

## Verified starting point copied from wick

- `checks/trackb_d3_fast_sym_cg.py` (baseline coupled m-ring + 2x2 plaquette Kraft LP, D4xZ2/B3 symmetry).
- `search/d8_h49_search.cpp` (d8 |H|=49 quotient classifier/ILS).
- `results/best_d8_h49_cosets.txt`: 215 cosets, M=10535, deg=3320, v1=[0,6,0,6,0,2,0,6], v2=[0,6,0,5,0,1,0,1].
- Exact C7^3 M=33 witness extracted from Stage36 receipts to `checks/seed_C7_d3_M33.txt`.

## Baseline reproduction (wick, CPU-only)

Copied baseline LP re-run reproduced:
- C5^3 <=10.6372 (max_gain=1.25e-16)
- (The copied script's built-in make_seed_packing(7) gave only 21 seed points, so its
  C7^3 run was not the certified M=33 seed run; it was stopped and replaced.)

## Exact-M33 seeded C7^3 LP (in progress)

`checks/run_d3_seed33.py` monkeypatches the baseline so seed_pts are the exact
Stage36 M=33 witness. Current captured log `results/seed33_lp_partial.log`:
iteration 1 p=0.096210 (|S|<=33.0000), then LP optimum rises to
**p=0.098652, |S|<=33.8377 at iter140**, max_gain still 4.73e-02. Not yet
converged to max_gain<=1e-7; no certificate exported yet. The run continues on
wick in background.

## d=8 H49 push (in progress)

`/tmp/shannon_dual_strike/d8_h49_search 900 32` running. Scan ranks unchanged:
1 deg3320 (current best), 2 deg3806, 3-4 deg3968, 5-8 deg4184. Phase2 is
running 900 s per top quotient; partial log `results/d8_push_partial.log`.
No new witness beyond baseline M10535 yet.

## Not yet completed

- LP convergence to max_gain<=1e-7 and dual-certificate export.
- 2x2x2 cube / 2xm strip closure tests; d=4 C5/C7 compressed LP.
- Asymptotic tensor lift test 3A and plaquette-torsion Lasserre/SDP cut 3B.
- d8 search past baseline; lower-degree structured search.

### First d=8 push result (after baseline)

The 900 s 32-thread run on the degree-3320 v1=[0,6,0,6,0,2,0,6],
v2=[0,6,0,5,0,1,0,1] quotient improved from 215 to **217 cosets = M=10,633**
(M^(1/8)=3.18663247), recorded by the search's exact verifier and independently
unwrapped to `checks/d8_M10633.txt` and checked: **10633 unique, 0 conflicts,
0 duplicates** (`checks/d8_M10633_verification.json`).  This is a new best for
this campaign but still below 248 cosets=12152 and 260 cosets=12740.

## Seeded M33 LP finished (200-iteration cap)

The exact M33-seeded C7^3 LP completed its 200-iteration budget at
**p=0.098840, |S|<=33.9020, theta^3=36.5173**, in 1432.1 s. The last logged
iteration was iter195 with max_gain=1.711e-02; the loop stopped because 200
iterations were exhausted, not because max_gain reached 1e-7. So this is a
valid LP upper bound (provided pricing is exact) but **not** the requested
converged 33.0 certificate and no dual certificate export has been produced.
Full log: `results/seed33_lp_final.log`.

### d8 second target

Target 2 (degree 3806) reached only 212 cosets = M=10388, below both baseline
215 and the new best 217 (M10633). The remaining lower-ranked targets were
stopped for this round; log in `results/d8_push_after_target2.log`.

## Dual-export rerun

`checks/trackb_d3_seed33_export.py` is the exact-M33 harness with dual-state export
(`p_val`, edge-orbit weights y_e, mu0, B3 site-orbit multipliers and active
cycle signatures) appended at the end. Running on wick in background; at
iteration20 p=33.0000, max_gain=2.33e2, runtime77.6s. Result file on wick:
`/tmp/shannon_dual_strike/dual_d3_m7_200.pkl` when finished.

### d8 target 3 and final global best

Target 3 (degree 3968) reached only 104 cosets = M=5096. The 2700 s three-target
run then terminated: **global best remains 217 cosets = M=10633**. Final log:
`results/d8_push_final.log`.

## Dual certificate exported (unconverged)

The export rerun completed its 200-iteration loop and wrote
`checks/dual_d3_m7_200.pkl` with:
- p_val=0.0988395470042914 (|S|<=33.9020)
- y length2266, eo_w length2119, mu0=0.2880714655
- n_sorb=205, sorb_size and site_to_sorb, 2481 active cycle signatures.
The log is `results/seed33_export_firstrun.log`. This records the dual state at
the 200-iteration stopping point; max_gain was still ~1.7e-2, so it is not the
requested 1e-7 converged certificate.

## Warm continuation from exported 2481-column dual state

`checks/trackb_d3_seed33_continue.py` loads dual_d3_m7_200.pkl's seen_sigs,
rebuilds all 2481 columns, re-solves (p=33.9020, max_gain=2.12e-2 at iter1) and
continues pricing from there with max_iters=400. This avoids repeating the
first 200 iterations. Running on wick in background at time of writing.

### Correction on certification status

Until max_gain <= 0, the restricted-column LP value is not a certified
upper bound. The warm continuation indeed raised p from 33.9020 to 34.0273 by
iter20 (cols 2673, max_gain 2.44e-2), confirming the earlier 33.9020 value was
only a non-converged restricted value, not a certified bound. The target
max_gain<=1e-7 remains unmet.

Continuation update: iter65, cols3128, p=0.099328 -> |S|<=34.0694, max_gain=2.02e-2. Still uncertified; run continues.

Continuation update: iter145, cols3924, p=0.100137 -> |S|<=34.3470, max_gain=1.25e-2. Still uncertified and climbing; run continues.

Continuation update: iter230, cols4736, p=0.100209 -> |S|<=34.3716, max_gain=2.35e-2. Not converged; run continues.

Continuation update: iter270, cols5110, p=0.100337 -> |S|<=34.4157, max_gain=1.95e-2. Still uncertified; run continues.

## Second continuation completed (400-iteration cap)

The warm continuation ended at p_max=0.100733 -> |S|<=34.5514 after 400
iterations (2888 s), last logged max_gain=2.16e-2. Despite the script's
history-based "CERTIFIED" print at loop end, this is **not** pricing-converged
(max_gain is not <=1e-7) and is not a valid upper-bound certificate. Full log:
`results/seed33_continue_final.log`. Further continuation would need a new
checkpoint/column export, since this run did not append its newly priced
columns to a saved dual file.
