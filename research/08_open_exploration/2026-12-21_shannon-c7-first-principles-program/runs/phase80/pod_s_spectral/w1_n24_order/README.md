# Phase 80 / Pod S / worker `c7-s-w1` — frozen partial ORDER/GAUGE search on n24 D23163

**Write scope:** only `runs/phase80/pod_s_spectral/w1_n24_order/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. **No factor-optimal assumption / no D-slicing:** D rebuilt by full-kernel n24 MITM split12+12 and independent split13+11; every candidate uses the full D set (permuted columns), and seed hitting was checked directly over all5764800 nonzero coefficient tuples.

## Bottom line (frozen at wrap; no validated lower)

Current n24 seed = n21(D7721) rows padded3 zeros + line [0^21|1,2,3], rank8,D23163, order identity.
- Full-kernel MITM **split12+12 D=23163**, independent **split13+11 D=23163**, Z=10.509473441956603/604; direct full hitting **all7^8=5764801 tuples good5764800 bad_all1 bad_nonzero0** (16.19s).
- Direct p36 stats seed: **Rphi=1.0993884731217918**, **R2=.6848302182853816**, **R_J=.497420078379311** (matches current range 1.0993884731214152–.121775); safe vectorized stats: Rphi1.0993884731213397,R2=.6848302182847448,RJ=.4974200783804106 (differences ≤1.1e−12 vs p36, used for search ranking).
- **Completed order moves found NO meaningful lower R_phi than baseline.** Best R_phi remains baseline/rounding: all276 single swaps min = baseline value (swap9,10 tie; Rphi1.0993884731213397 safe), 276 contiguous reversals min = baseline value, 250 sampled insertions min=1.099388473121338 (only −1.7e−15 vs baseline, within numerical noise and far smaller than safe-vs-p36 offset ~4.5e−13; not a validated lower candidate). Identity is single-swap local optimum for Rphi (hillclimb iter0).
- **Secondary objectives:** best R2 and best RJ found by swap(5,12) order `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23]`: R2=**.42583261191938515** (vs baseline .6848302183), RJ=**.2728802519069857** (vs .4974200784), but its Rphi=**1.1940698233532805** > baseline, so not a lower-Rphi n24 record; report secondary minima separately. (Task requested bestRphi/bestR2/bestRJ; w2-style secondary R2 lower tested—swap5↔12 mixed n21 positions 5 and12, line coords stay last3; no line-mixed move lowered Rphi.)

## 1. Completed coverage / timings

| stage | evals | best Rphi (safe) | notes |
| :--- | ---: | ---: | :--- |
| baseline |1|1.0993884731213397|identity; p36 .1217918|
| all C(24,2) single swaps |276|1.0993884731213397|best tie swap9,10; baseline local optimum|
| multi-step Rphi swap hillclimb |0 extra|1.0993884731213397|local optimum at iter0 (no swap lowers)|
| all contiguous block reversals |276|1.0993884731213397|best tie swap9,10|
| insertion moves sampled |250 of529 unique|1.099388473121338|−1.7e−15 noise; not validated lower|
| **completed raw evals** |**803**|**baseline/rounding**|baseline first pass ~15.1s; reversals10.1s; insertions11.4s|

- Random full24 permutations + SA random-transposition/insertion stage was **running when frozen; no result file completed**; not counted/no lower claim from it.
- Gauge/sign-flip stage not reached before freeze; no lower claim. No structural K edits performed; this phase completed only order moves.
- All candidate K are coordinate permutations of same K24; hitting is invariant bijectively under coordinate permutation (seed direct full hitting bad0); D(K[:,order]) is exact column permutation of full-kernel D23163 (not factor slicing). No lower candidate validated.

## 2. Seed validation (`01_seed_validation.json`)

K24 rows identity in file; rank8; D split12+12=23163 and split13+11=23163; Z10.509473441956603; p36 stats Rphi1.0993884731217918,R2 .6848302182853816,RJ .497420078379311,Rfull -.38692410805...,Ea8.259498469962...,target4.8637097913066...,Cfull.01136990094457..., EC length24 in output; direct hitting bad0. Safe stats implementation uses contiguous remapped prefix ids avoiding int64 base7 overflow; validated against p36 with max diff~1.1e−12.

## 3. Limits

Frozen partial: no random/SA/gauge/structural completion; no global optimum over24! order claim; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `n24_lib.py`, `01_seed_validation.py`, `02_order_search.py`.
- `outputs/01_seed_validation.json`, `02_single_swaps.json`, `03_hillclimb_rphi.json`, `04_reverse_insertion.json`, **`02_order_search.json`** (consolidated), `order_search.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
