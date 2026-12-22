# Phase 73 / Pod S / worker `c7-s-w1` — NEW n21 order record `.967705039632` from D7317

**Write scope:** only `runs/phase73/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n21 R_phi record via order polish

Input current n21 D7317 canonical record was `.9694505041325705`. Full-kernel MITM split10+11 and independent split11+10 both rebuild **D=7317, Z=7.832192218161072** for the given K21; baseline validation `.9694505041328032`. Coordinate-order hillclimb (all210 single swaps per iteration, fast_stats_m3) found strictly lower orders:
- iter1 swap(4,5): Rphi **.9689125033622359**;
- iter2 swap(1,2): .9689124896512205;
- iter3 swap(2,3): **.9677050396323876**;
- local optimum after3 swaps: **order [0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]**, Rphi **.9677050396323876** (validated p36.stats **.967705039632162**).
**Improvement vs D7317 baseline .9694505041325705 = .0017454645004085.** This is the new n21 record. No SA chains were launched in this urgent window; no SA partial states.

## 1. Full validated witness (`02_order_record.json`)

**K21_ordered = K_original[:, best_order]** (columns reordered by best_order; identity order). Rows (7×21):
```
[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0]
[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3]
[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0]
[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0]
[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0]
[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]
```
Original K21 rows and best order are also in `02_order_record.json`/`01_order_hillclimb.json`.
- **rank mod7 = 7**; **hitting all823542 nonzero coefficients bad0** (full check on K21_ordered; also original K21 bad0); **D=7317**; **Z=7.832192218161072**.
- **R_phi=.967705039632162**; **R2=.6110491316828526**; **R_J=.4487898937190815**; **R_full=−.41908259929044966**; **E[a]=7.405797397545263**; **target=4.360997153261569**; **C_full=.01941101570975693**; EC per level in `02_order_record.json`.
- K21_ordered full-kernel MITM D rebuild gives same D7317/stats; Kperm identity matches ordered stats (`Kperm_identity_matches=true`). No factor-slicing/homogeneous assumption used: full syndrome matching over both coordinate halves10+11 (and independent11+10 seed check) includes cross-cancellation in F7^7.

## 2. Method / timings

- `n21_lib.py` full-kernel MITM split10+11: D10=3^10=59049,D11=3^11=177147 mapped to F7^7 by full K row halves, match cL+cR=0; D7317. Independent split11+10 rebuild also D7317 (0.225s).
- Full hitting check823542: two-stage sample2000 then full (full check ~0.2–0.4s); final validation full on K21_ordered bad0.
- Order hillclimb: 3 iterations ×210 swaps, **34.27s**; intermediate/best stats in `01_order_hillclimb.json`.
- Validation `02_validate_order_record.py` / `02_order_record.json`: ~7.4s including full hitting and repeated D stats.
- No deep SA/evolution chains run; no partial SA states to freeze (0 chains). Order polish alone produced improved record; target below `.9694505041325705` achieved.

## 3. Caveats

- Order hillclimb is single-swap local search, not exhaustive21! order proof; no claim global n21 minimum; no R_phi≤0 counterexample; stochastic/partial search not run; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `02_validate_order_record.py`; order hillclimb inline output `outputs/01_order_hillclimb.json` and seed/order check `outputs/01_order_and_validate_seed.json`.
- `outputs/02_order_record.json` (requested full witness validation), `02_validate_order_record.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
