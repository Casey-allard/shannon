# Stage 16 Wedge 3 (`brick-forge`) — Cycle 3 Peak-Mutation Report

## Hygiene & Self-Check
- Mutated `c3_brick_forge.cu` (`sm_89`, 256-thread blocks, `d=5..8` up to `5,764,801` verts, `s_twice_E` differential conflict repair, 512-probe `(1,2)/(2,2)/(2,3)/(3,6)` multi-swap, `__syncthreads_or` chunk kick refill).
- `--self-check` after final edit **PASSED** all 5 checks: `d=5_strict (367->328)`, `d=6_strict (942->840)`, `d=6_conflict_repair (943 E=6 -> 845 E=0)`, `d=7_strict (2558->2378)`, `d=8_strict (7674->7278)`; `64/64` XPOP exact == CPU. (`compute-sanitizer --tool synccheck`: `0` errors prior to final 2-line `h_wE` schedule patch.)
- Fixed `audit_c3_bricks.py` `box(B_d^T S)` audit (calibrated exact `bench_d4_108 = (5,16)` and `bench_d5_367 = (5,32)`); verified **0 edge failures across all `96` exported sets** (`16 x 6`).
- Binary & scratch deleted (`0` executables, `0` `.pyc`, `0` `__pycache__`, `0` `_nvcc_tmp` verified via `find`).

## Track 3A — RTX 4090 `d=6,7,8` Strike + Exact CP-SAT Pocket Surgery
- **Final GPU strike on `@phase-engine` `phase_c3_seeds.json` (`15s d=6 + 15s d=7 + 20s d=8`):**
  - `d=6` (`5.233e7` moves, `3.48e6 m/s`): `16` best (`top=1,109`, `#1..5 maxF/M=0.5292 ac1d2d=0.4808..0.4872 effMult=4.1540..4.1549 box=(6..8,64)`), `16` iso (`top=997 h705=0.057 slVar=[5.7,652.5]`).
  - `d=7` (`1.056e7` moves, `7.03e5 m/s`): `16` best (`top=3,686`, `#1..5 M=3,670 h705=0.050 box=(10,128)`), `16` iso (`top=3,668`, `#2 M=3,646 maxF/M=0.5300 ac1d2d=0.3797 h705=0.048`; earlier `50s` pre-final-json pass hit `iso=3,677`, `d=6 iso=998`).
  - `d=8` (`7.616e5` moves, `5.76M` verts): `16` best & `16` iso (`top=12,111`; flattened non-product `#1/#3` hit `ac1d2d=0.0562..0.0572`, `slVar=[89.0,7641.3]`, `effMult=4.438`, `box=(12..14,256)` vs product `#0` `ac1d2d=0.4239`).
- **Exact CP-SAT Pocket Surgery (`surgical_repair_c3.py`):** Solved all low-edge pockets (`<= 66` edges) in `phase_c3_seeds.json` to exact **`OPTIMAL`**: `d6_minedge (E=6) -> OPT=1,109` (`0.10s`), `d6_iso (E=8) -> OPT=1,107` (`0.11s`), `d7_iso (E=66) -> OPT=3,635` (`+4` over `pur=3,631`), `d7_minedge (E=30) -> OPT=3,670` (`1.03s`), `d8_sym/tw367x33 (E=24) -> OPT=12,111` (`8.62–8.80s`). Proves `cnt<=2..3` pockets around these matching edges are strictly locked at `1,109 / 3,670 / 12,111`.
- **$S_6$ Cross-Set Scan (`c3_audit.log`, `81.78s`, `50` hits -> `c3_aut_pairs.npz`):** `#0 B=1042 N=189 A=251 D=236 H=V=67 |X|=676`; `#4 B=1069 N=374 A=167 D=176 H=V=40 |X|=717`.

## Track 3B — `Wave 27` `Sep18` LNS & Brick Injection (`c3_wave27.py`, `133.09s`)
- **`S3b_18` LNS (`5,832/5,832` nonzero triples, 18-block shadow `grad18`):** Expanded `C2(18)` support from `7 -> 9` words (`S3b18_LNS_0..2`), holding **`3.258840066218353`** (`D=340`). `R170xR170_warm(words=14)` `D=680` matched **`3.258840066218353`**.
- **Warm-started `Subst18(R170, brick)`:** Tested `c2_d5_0/6/7/10`, `d6_pair_0/2`, `c3_d6_pair_0..2`, `d6_1109_flip5`, `c3_d7_best_0` -> rates locked at `3.258804383635126` (`D=350`), `3.257406578001094` (`D=352`), `3.257777461299620` (`D=354`).
