# lq-p1-w06 — d=6 Lovász-field variance minimization, deep-void insertion, and corrected LNS

**Final result (no new record):** best verified d=6 **M = 1118** (the read-only
seed only), exact 0-conflict by direct counting and independent FFT cross-check.
`1118^(1/6) = 3.221614964573… < 3.2588407547461085`; d=6 needs **M ≥ 1198** to
beat the certified baseline. **No M=1119+ witness exists from this work.**
No `witness_*.json` is written because no improvement was found.

> Note on finalization: the harness restart interrupted this agent after its
> outputs were written; the lead (`lq-pod1`) assembled this README and the final
> `submission.json` directly from the agent's on-disk scripts/outputs and
> `CORRECTION_NOTE.md`. All numeric claims below are from those captured outputs.

## Important correction (retracted false positive)

An earlier revision of `lns_phase1.py` used seed-array indices (0..1117) where
flat `Z_7^6` indices (0..117648) were required and falsely printed
`r=1 new size M=1119 (V_R size=2)`. This was a **bug / false positive** and is
**retracted**; see `CORRECTION_NOTE.md`. `construct_witness_1119.py`
independently failed with "no improving 1-for-2 move found". The corrected
scan (`output_lns_phase1.txt`, `output_lns_phase1_r1to8.txt`,
`output_lns_phase1.json`) gives `best gain = 0` for every r=1..8.
**M=1119 from this route is NOT a record and must not be cited.**

## Exact results on the d6 M=1118 seed (`analyze_phi.py` → `output_phi_analysis.*`)

Reconstructed observable from definition (exp143/exp144 absent from checkout):
`Phi_I = 1_I * K_1^{⊗6}`, `K_1 = 1_{{-1,0,1}}` on Z7.
- Direct shifted-copy count = FFT count = 815022 total; max difference 0; FFT max rounding residual 1.78e-14.
- Seed points all have `Phi=1`; ordered pairwise conflict hits = 0 → independent.
- Distribution over Z7^6: min=1, max=18, mean=815022/117649=6.927572695, variance=78294450300/13841287201=5.656587, std=2.378358.
- Histogram `{1:1337, 2:1524, 3:4713, 4:9873, 5:15307, 6:19023, 7:20202, 8:16927, 9:12462, 10:7982, 11:4568, 12:2161, 13:961, 14:399, 15:127, 16:55, 17:23, 18:5}`.
- Insertable points `Phi=0`: **0**. Raw deep voids `Phi<0.7` (= `Phi=0` for integer `K_1`): **0**.
- With the c1-weighted Lovász kernel (`K_1(0)=1, K_1(±1)=c1`, `c1=0.554958132087371`, `c1^6=0.029212001771830`), `c1-weighted Phi < 0.7` occurs at the 1337 `Phi=1` sites (seed 1118 + 219 non-seed tight points).
- Integer kernel sum 815022 = 1118·3^6 (sanity); `exp143/exp144` do not exist in this checkout.

## Exact tight-point / local-move obstructions

- `explore_tight.py` → `output_tight_analysis.*`: `Phi=1` points = 1337 (1118 seed + 219 tight non-seed); coverers with ≥1 tight point = 214; `|T_p|` histogram `{1:209, 2:5}`; max |T_p|=2; among the 5 double-tight coverers, **no compatible pair** exists → no 1-for-2 exchange (`0`).
- `lns_phase1.py` corrected → `output_lns_phase1.txt` and `output_lns_phase1_r1to8.txt`: exhaustive single-coverer-mask removals r=1..8: masks tested 214, 1371, 4205, 9220, 14615, 18272, 19548, 16474; **best gain = 0 for all r**.
- `variance_search.py` → `output_variance_90{1..5}.{txt,json}`: five fixed-cardinality variance SA / void-relocation runs (30,000 trials each for seeds 902–905, 1,500 for 901; E_final/best_E ~6.26–6.29M, `min_phi=1`): M stayed 1118, no insertion/improvement.
- `lns_general.py` → `output_lns_general_20261224.{txt,json}`: 8000 trials, M=1118, best VR=187, maxgain=0.
- `symmetry_orbits.py` → `output_symmetry_orbits.{txt,json}`: 46,080 signed permutations × coordinate permutations enumerated; automorphism group order **1** (trivial); 1337 `Phi=1` orbit count 1337 (all singleton); 219 tight nonseed orbits all singleton.

## Files / scripts (all in this dir)

- Scripts: `analyze_phi.py`, `explore_tight.py`, `construct_witness_1119.py` (failed negative control), `lns_phase1.py`, `lns_general.py`, `variance_search.py`, `symmetry_orbits.py`, `verify_witness.py`.
- Outputs: `output_phi_analysis.{json,txt}`, `phi_d6_seed.npz`, `output_tight_analysis.{json,txt}`, `output_lns_phase1.{json,txt}`, `output_lns_phase1_r1to8.txt`, `output_lns_general_2026122{1..4}.{json,txt}`, `output_lns_general_smoke.txt`, `output_variance_90{1..5}.{txt,json}` (901 has no separate txt beyond smoke), `output_variance_smoke.txt`, `output_symmetry_orbits.{json,txt}`, `CORRECTION_NOTE.md`.

## Status / falsifier / blocked items

- Status: `numerical` (exact Phi and finite local obstructions plus heuristic variance/LNS searches; no global impossibility claim).
- Falsifier: rerun `analyze_phi.py`/`verify_witness.py` — any nonzero conflict count or mismatch between direct and FFT Phi refutes the analysis; an explicit 0-conflict d6 set with M≥1119 would refute the "no improvement found" claim.
- Blockers: harness restart cut the intended longer variance/LNS campaign; only the listed runs are claimed. Reaching the certified-baseline threshold M≥1198 remains open.
