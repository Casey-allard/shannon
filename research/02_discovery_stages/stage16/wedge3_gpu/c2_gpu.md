# Stage 16 Wedge 3 (`brick-forge`) — Cycle 2 Report

## Hygiene & Self-Check
- Compiled `c2_brick_forge.cu` (`sm_89`, local `_nvcc_tmp`), ran `--self-check` after final edit: **PASSED** (`d=5: 367->318`, `d=6: 942->844`, `d=7: 2558->2372`). (`synccheck`: `0` errors prior to final 2-line `s_best_c`/`-2.5` patch.)
- `audit_c2_bricks.py`: **0 edge failures** across all `32` `d=5` triples, `32` `d=6` sets, and `27` `d=7` sets.
- Binary deleted (`0` executables, `0` `.pyc`, `0` `__pycache__`, `0` `_nvcc_tmp` verified via `find`).

## Track 3A — Mutated RTX 4090 Brick Forge (`c2_brick_forge.cu`)
- **Warm-start + Drifting Mod-7 Rotations (`c2_d6.log`, `60.0s`, `1.728e8` moves, `2.88e6 m/s`):** Recovered `M=1,109` (`#0 maxF/M=0.5292 ac1d2d=0.4872 effMult=4.1549 ov2=(9.6,258) h705=0.998`), non-`H705` `M=1,107` (`#3 h705=0.047 ov2=(8.6,134)`), and `16` `iso` sets up to **`M=996`** (`#0 slVar=[7.9,703.6] ov2=(10.3,26) h705=0.056`, vs C1 `M=990`).
- **Recalibrated `D/M` `iso` Gate (`c2_d7.log`, `60.0s`, `2.360e7` moves, `3.93e5 m/s`):** `16` best sets up to **`M=3,670`** (`#0 h705=0.050 effMult=4.2036 ov2=(5.0,20)`), and **`11` `iso` sets up to `M=3,633`** (`#0 maxF/M=0.5594 slVar=[174.0,14440.0] h705=0.045`, up from `0` in C1!).
- **Mutated `forge5` (`c2_forge5.log`, `45.9s`, `6.605e7` moves, `H,V>=4, A,D>0`, `U_X` sweep):** Found `32` non-`baseR5` triples (`inH705=12`), led by `t0`: `B=363 N=209 A=27 D=23 H=4 V=4 F=0 effMult=3.5923 ov2=(0.571,4)`, `t6`/`t7`: `B=362 N=181 A=42/40 D=41/42 H=5 V=5`, and `t10`: `w=(361,163,53,53,6,6,6)`. *(Audit note: `box` counter summed `in_I` instead of `N[I]`, printing `(0,1)`; fix in C3.)*
- **$S_6 \ltimes \mathbb{Z}_2^6$ + Cross-Set FFT Scan (`246.86s`, `5,813` hits -> `c2_aut_pairs.npz`):** `#0 d6_best_0->d6_1109`: `B=890 N=39 A=335 D=252 H=219 V=219 |X|=626`; `#2 d6_best_1->d6_best_0`: `B=774 N=21 A=250 D=260 H=334 V=335 |X|=531`.

## Track 3B — `Wave 27` (`c2_wave27.py`, `c2_wave27.log`)
- **Axis 1 & 2 (`opt7` CP-SAT `Subst(7^2 -> 7)` on C2 `d=5,6,7` bricks):** Best tree `S3b(opt7(R170,c2_d5_0,S3b2),R75,R55)->C2 (D=610)` reached **`3.258819100444951`** (`beats_W26=False`).
- **Axis 3 (Warm-Started `Sep18` & `S3b_18`, `82.11s`):** Verified exact `rep18=[0,5,8,10,12,14,16]` isomorphism (`S3b_lifted D=340 = 3.258840066218353`). Found `186` compatible unused `(t,l)` additions around `S3b_18` (`S3b_18_aug(+62)` stays `words=7`, `3.258840066218353`). Warm-started `Sep18`: `R75xR75_warm_fw2(114)` `D=300` jumped from C1 `3.25881663` to **`3.258835393611744`** (`words=17`), `R40xR55_warm` `D=190` hit `3.258823424629102`, `R95xR75_warm_fw0` `D=340` hit `3.258819880051296`.

## Cycle 3 Ready Targets
- Ingest `@phase-engine` `phase_c2_seeds.json` (`d=6` `14`-edge `1115`, `d=8` `11010`/`raw=12140`) & `@d4-anatomist` `d4_c2_cuts.json`; mutate `c3_brick_forge.cu` to repair near-miss `d=6,7,8` (`5.76M` verts) + `(2,2)/(2,3)` swaps + fixed `N[I]` `B_d^T S>=5` audit.
