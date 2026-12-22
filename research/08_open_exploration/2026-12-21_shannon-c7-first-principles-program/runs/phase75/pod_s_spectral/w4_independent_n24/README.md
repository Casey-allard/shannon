# Phase 75 / W4 — independent full verification n24=n21new(D7633)⊕line (new record)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase75, tree-6be26c8968d658d3)
**Write scope:** `runs/phase75/pod_s_spectral/w4_independent_n24/` only.

## 0. Bottom line — new n24 record verified

- **n21new itself independently verified** via full MITM split10+11 D rebuild:
  D=**7633**, rank7, hitting all **823,542** nonzero bad0,
  Z=7.832192218161072, **Rphi `.9606797317418145`**
  (lead `.9606797317418057`, diff8.8e−15), R2 `.6198393001165226`,
  RJ `.4362342545391753`, Rfull `−.4941434901343835`,
  Ea=7.5394859840172535,target=4.439721362652061,
  Cfull=.019340037063971798.
- **n24 = K21new padded3 zeros + line row `[0^21|1,2,3]`**:
  full K24 8×24 in `outputs/01_n24_verify_D7633.json` (`K24`).
  D=7633×3=**22899**, **rank8**, **hitting all5,764,800 nonzero bad0**,
  Z=10.509473441956604.
  **All metrics direct D stats:**
  **Rphi `1.1131703946954827`** (additive prediction
  `.1.1131703946954562`, lead predicted `1.1131703946954562`),
  **R2 `.7010905112052228`**, RJ `.5174854656283356`,
  Rfull `−.412892279045729`, Ea=8.303733947128453,
  target=4.8897584096577775, Cfull=.01136898630289989.
- **New n24 record:** beats previous `1.1169961080013877` by
  **`.003825713306`**.
- **All8 projective hitting F7^3 lines evaluated:** every line gives
  identical Rphi `.1.1131703946954827` (same D22899,rank8,hittingbad0) —
  line choice does not lower further.
- **Order test:** 15 random permutations within first21 factor + fixed line
  block using fast_stats n24: **no improvement**; identity block order
  remains best `.1.1131703946954827`. No Rphi≤0/counterexample.
- No further lower candidate found; no finite-only Θ(C7) claim.

## 1. Method / verification evidence

- Own full-kernel MITM split10+11 for K21 (DL=59049,DR=177147,F7^7
  syndromes, vectorized match); D21=7633; hitting kco7 all823,542 bad0;
  rank7.
- Line D3 for each hitting line (27-filtered, D=3); D24=D21×D3=22899;
  weights product; own sequential24-prefix recursion gave all metrics/EC in
  JSON; K24 hitting kco8 all5,764,800 bad0; rank8.
- Factor/additivity: Rphi difference product−pred additive~2.6e−14;
  R2 .7010905112052228 vs r21.R2+.081251211088653~.7010905112051756
  (float roundoff); E=8.303733947128453; target=4.8897584096577775;
  Cfull=.019340037063971798×.5878471827791364=.01136898630289989.
- All8 lines Rphi same; order random15 no gain; identity best.
- Wall22.6s (MITM7.23s; D21 stats~1s; eight lines ~10s; hitting K24
  ~2s; order15~3s).

## 2. Files

- [scripts/01_n24_verify_D7633.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase75/pod_s_spectral/w4_independent_n24/scripts/01_n24_verify_D7633.py>)
- [outputs/01_n24_verify_D7633.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase75/pod_s_spectral/w4_independent_n24/outputs/01_n24_verify_D7633.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase75/pod_s_spectral/w4_independent_n24/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase75/pod_s_spectral/w4_independent_n24/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
