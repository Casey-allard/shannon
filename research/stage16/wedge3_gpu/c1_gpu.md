# Wedge 3 — Cycle 1 Report (`brick-forge`)

**Direct-Hit Relevance:** Bit-sliced balanced-ternary `XOR+POPCOUNT mod Z/256Z` (`__popcll`) CUDA polishing + non-`baseR5` 5D/6D/7D brick forging directly targets new `C_7^6`/`C_7^7` packings (`>1109`/`>3686`) and catalytic `Realisation`/`Sep18` Wave 27 substitutions beating `3.258840066218353`.

## 1. Track 3A — RTX 4090 Bit-Sliced `XOR+POPCOUNT mod Z/256Z` Engine (`c1_brick_forge.cu`)
- **Verification & Sanitizer Certification:** `nvcc -O3 -arch=sm_89` passed `--self-check` across `d=5,6,7` (64/64 `XOR+POPCOUNT` exact & `mod Z/256Z == CPU`, 900 moves + 2 twisted-coset kicks exact vs CPU), `compute-sanitizer --tool synccheck` (`0 errors`), and `--tool racecheck` (`0 hazards, 0 warnings`).
- **`C_7^6` Polish (`55s`, `128` replicas, `1.290e8` moves, `2.34e6 m/s`, `0` GUARDs):**
  - `c1_out_d6_best.bin` (16 sets, Python-verified `0` edges): top `M=1,107` achieves **`maxF/M=0.5259`**, `ac1d2d=0.4477`, `effMult=4.1504`, **`h705_max=0.058`** (vs `seed_d6_1109`: `0.6792` / `4.2458` / `1.000`); `#5` (`M=1,103`) hits `maxF/M=0.5167`, `effMult=4.1426`.
  - `c1_out_d6_iso.bin` (16 sets, `0` edges): top `M=990` achieves **`slVar=[3.7, 430.5]`** (`60.8x` lower max slice variance than `d6_1109`'s `[20.0, 26186.5]`), `h705_max=0.052`.
- **`C_7^7` Polish (`55.1s`, `64` replicas, `2.135e7` moves, `3.88e5 m/s`, `0` GUARDs):**
  - `c1_out_d7_best.bin` (16 sets, `0` edges): top `M=3,670` (`h705_max=0.046`, `effMult=4.2110`); `#1` (`M=3,633`) achieves `maxF/M=0.5592`, `effMult=4.3294` (vs `seed_d7_3686`: `0.6925` / `4.4803` / `0.999`). `c1_out_d7_iso.bin` returned `0` sets because the `d=6` `np_new > -1.2` gate filtered all `d=7` slice variances (`[12.5, 32985]`).
- **`d=5` Non-`baseR5` Forge (`45.1s`, `5.368e8` moves):** Exported 32 verified `0`-edge triples (`c1_out_d5.bin`, e.g., `t2/t3` with `inH705=12/367`, `effMult=3.5872..3.5923`), but joint `B` co-moves + `+0.06*(B+N)` collapsed `I0 == I1` (`B=367, H=V=0, N=225..251`).

## 2. Track 3B — Exact `Wave 27` Automaton & Higher-`d` Gluing (`wave27_explorer.py`)
- **Anchor Verified:** `Wave26 J20 = 18,184,849,857`, `d=340 rate = 3.258840066218353`.
- **Axis 1 & 2 (Higher-`d` & Non-`baseR5`):** Best mixed tree `C2(s2a(R170, forge5_4))` at `D=350`: **`3.258243685020000`** (`beats_W26=False`). `d6_1109_flip5` gave `(662, 662, 0, 0, 315, 447, 447)`; `aut_c1_out_d6_best_p0` gave `(503, 503, 0, 0, 411, 604, 604)`; `aut_c1_out_d7_best_p0` gave `(754, 754, 0, 0, 1702, 2916, 2916)`. Single/pair reflections left `A=D=0`.
- **Axis 3 (`Sep18` `18^2 -> 18` -> `C2(18)`):** Exact `S18` built (`21` conflict cliques, `61` sep cliques, `124/153` sep pairs). Best: `C2(18)[R75xR75]` (`D=150`: **`3.258816632553953`**) and `C2(18)[R40xR55_fw2]` (`D=190`: **`3.258814119562586`**); un-warm-started `R95xR75_d340` collapsed to `9` words (`3.258726160993926`) in `15s` CP-SAT timeouts.

## 3. Cycle 2 Mutation Plan
1. **Ingest Phase & D4 Handoffs:** Warm-start RTX 4090 `d=6,7` polishers from `@phase-engine`'s `shared_handoffs/phase_c1_seeds.json`, recalibrate `d=7` `iso` gate (`-var/(D*(M+1))` scaled by `D/M`), and mutate `allow_kicks` from 2D-band ruin to **mod-7 drifting slice-rotations** (`c_i -> c_i + delta_i mod 7` on a `2/7`-band, fixing `@d4-anatomist`'s `99.2%` L1-mobility freeze).
2. **Mutate `forge5` + `Aut(C_7^6)`:** Enforce `H>=4, V>=4` in `forge5` (no `I0==I1` collapse) and optimize `X` directly on `U_X = V \ (N[H] & N[V])`; scan full $S_6$ coordinate permutations for `d=6` non-zero `(A, D)` ports.
3. **Warm-Start `Sep18`:** Inject lifted `s2a` / `S3b` feasible solutions into `Subst(18^2 -> 18)` CP-SAT so `D=340` starts at `3.258840066218353` instead of timing out at `9` words.
