# Phase 74 / Pod S / worker `c7-s-w1` — NEW n21 record `.964476623869` (D7633, variant b)

**Write scope:** only `runs/phase74/pod_s_spectral/w1_n21_deep/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n21 R_phi record

**R_phi = .9644766238689924** (raw log `.9644766238692446`), **D=7633**, **rank7**, **full hitting all823542 nonzero bad0**, order identity, Z=7.832192218161072.
Improves current ordered D7317 record `.967705039632162` by **.0032284157631697**. Variant b first found `.9650877001559088` at chain0 step80 (D7633, improvement .002617339476), then `.9644766238692446` at step155 (validated `.9644766238689924`).
- Full validated values: **R2=.6224871091423347**; **R_J=.4363896940487839**; **R_full=−.4941458586608447**; **E[a]=7.539488305285831**; **target=4.439722729560324**; **C_full=.019340056435314577**; EC in `final_candidate_validation.json`.

## 1. Full K21 witness (identity order)

```
[1,0,0,0,0,0,0,1,0,0,0,0,0,2,1,5,0,0,0,3,4]
[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0]
[0,0,1,0,0,0,0,0,0,0,0,3,0,5,0,0,0,5,0,0,0]
[0,0,0,1,0,0,0,0,3,2,6,3,0,0,6,0,3,0,6,0,0]
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0]
[0,0,0,0,0,1,0,0,2,0,4,2,0,0,0,0,0,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,1,0,5,0,0,0,3,0,0]
```

- **rank mod7=7**; full hitting check all823542 nonzero **bad0**.
- Full-kernel MITM **split10+11 gives D=7633**, independent **split11+10 also D=7633**, Z=7.832192218161072 both; no factor slicing/homogeneous assumptions (full F7^7 syndrome matching over both halves including cross-cancellation).
- Validation independent p36.stats: Rphi `.9644766238689924` vs log raw `.9644766238692446` (diff2.5e−13); R2 `.6224871091423347` vs log `.6224871091427246`; lower than baseline `.967705039632162` by `.0032284157631697`.
- Witness files: `outputs/final_candidate.json`, `outputs/final_candidate_validation.json`, `outputs/01_n21_state_b_best.json` (distinct filename for b best; includes K, metrics, provenance).

## 2. Search / coverage / timing

- Evaluator: `n21_lib.py` full-MITM split10+11 (D10=3^10,D11=3^11, full F7^7 syndromes), two-stage hitting (sample2000 then full823542), fast_stats_m3; optional assume_hit used only for coordinate-permutation/sign mutations that provably preserve hitting; unknown mutations full-checked before acceptance. Final candidate independently full-checked.
- Three distinct workers main/b/c seeded from ordered D7317 `.967705039632162`, base D7317 `.9694505041328032`, D6207 `.972639366614`, D6193 `.984332360392`, D6273 `.988771071439`. Mutation mix single/two-entry, column swap/perm, coordinate scalar, crossover,row replacement; sample hitting repair; SA T(0.002, 0.004, 0.008, 0.015); archive cap3 per (D,round Rphi).
- **Provenance:** best came from **variant b**, chain0 step155; first improvement step80 `.9650877001559088`, second step155 `.9644766238692446`. Main/c showed no IMPROVED lines before freeze; processes frozen before chain-end counters, so exact proposal/valid counters for this partial are not in a chain-end state; log timestamps: b improvement at **65.5 s**, first at43.2 s. `01_n21_state_b_best.json` records the validated best.
- Full-KERNEL MITM always used for D; no sliced/homogeneous shortcut.

## 3. Limits

- Partial stochastic search (variant b chain0 only reached step155; main/c no improvement logged). Not a global n21 minimum proof; no R_phi≤0 counterexample; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_anneal_n21.py`, `01_anneal_n21_b.py`, `01_anneal_n21_c.py`, `02_validate_final_candidate.py`.
- `outputs/final_candidate.json`, `final_candidate_validation.json`, `01_n21_state_b_best.json`, `summary.json`; logs `anneal_n21_main.log`, `anneal_n21_b.log`, `anneal_n21_c.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
