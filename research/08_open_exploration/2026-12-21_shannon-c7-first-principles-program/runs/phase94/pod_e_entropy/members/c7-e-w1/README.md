# c7-e-w1 (p94-w1) — Phase 94: NEW LOWER n30 RECORD via full n21 coset spectrum

**Status: FINALIZED on parent `FINALIZE NOW`. Strict lower n30 record found and exactly validated; propagation computed.**
Pinned env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All writes only under `runs/phase94/pod_e_entropy/members/c7-e-w1/`. Corridor unchanged; no all-n proof; EOH out of scope.

## 1. Result first — NEW n30 RECORD

| quantity | new record | old record |
|---|---|---|
| R_phi Decimal215 | **1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059** | 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774113145... |
| Delta | **0.00022987781738013277752772419536808760765086859990460511703973948542830970951640133294835170440452128948448501302019644912132613559814394325270945119460953528114407921565067062238670877096788309137741163896812664757080968504** | — |
| rank / pivots | 10 / `[0,2,4,5,9,10,11,12,13,20]` | 10 / `[0,1,2,3,4,7,11,21,23,25]` |
| hitting (full direct) | **bad 0 / 282,475,248** | bad 0 / 282,475,248 |
| D | **355,543** (11·7721 + 36·7517) | 362,887 |
| R2 | **0.756864098830163511350240949342598714724486... > 0** | 0.746335572989... > 0 |
| R_J / R_full | 0.506492382140259958... / −0.690798414387365405... | 0.503378321004... / −0.592698561976... |

No `R_phi <= 0`; R2 remained positive. Integer/half-integer corridor unchanged. Independent w2 audit: 28/28 checks (full direct hitting bad0/282,475,248 + Decimal180) PASS; w2 also reproduced the full D=355,543 candidate and its float/additive metrics.

### Construction

Take `K9 = KORDER` (3×9, D9 = 47, rank3) and `K21 = D7721` (7×21, D21 = 7721, rank7). Use **B-block-first column order** (columns 0..8 are the 9 y-coordinates of K9, columns 9..29 are the 21 x-coordinates of K21):

```
K_new = [[ U , K21 ],
         [ K9 ,  0  ]]        (10 x 30)
```

with `U` (7×9) supported only on free column 5 of K9: `U[:,5] = -t* = (0,0,4,0,0,1,0)^T`, where `t* = (0,0,3,0,0,6,0) ∈ F7^7` has base-7 code 100989 (`-t*` code 17003).

Rows (10×30, as stored; RREF rows in `work/candidate_rows.json` / `submission.json`):

```
[[0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
 [0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
 [0,0,0,0,0,4,0,0,0,0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0],
 [1,4,0,5,0,6,1,6,4,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
 [0,0,1,0,0,1,0,3,5,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
 [0,0,0,0,1,4,2,4,6,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]]
```

Then `D(K_new) = {(y,x): y ∈ D9, x ∈ A21(y_5 t*)}` because `U y = y_5(-t*)` so `K21 x = -U y = y_5 t*`. D9 rows have `y_5 ∈ {0,+1,-1}` with counts 11/18/18. Thus `|D| = 11·|D21| + 36·|A21(t*)| = 11·7721 + 36·7517 = 355543`.
Natural-order `R_phi` (y then x) factors exactly:
`R_phi = R_phi9 + p0 R_phi21(0) + p+ R_phi21(+t*) + p- R_phi21(-t*)`, with `p0=0.6138689462367647`, `p+=p-=0.1930655268816177`.
All 355543 rows were explicitly built, checked ternary kernel rows and unique; full `stats_D` float `R_phi=1.3656332195662886` differs from additive `1.3656332195674619` by `−1.17e-12`. `Z=18.92239902041133`, `C_full=0.0035759619795998777`, `Ea=10.739889757541885`.

### Key discovery: full n21 coset spectrum

For K21 (7×21 rank7 hitting) and t ∈ F7^7, `A21(t) = {d∈{-1,0,1}^21: K21 d = t}`. Computing all 7^7 = 823,543 coset `R_phi` values by FFT convolutions over F7^7 (`scripts/coset_spectrum21.py`, outputs in `work/R21_spec.npy`, summary `outputs/02_coset_spectrum21_summary.json`):

- unique minimum at the nonzero pair `±t* = ±(0,0,3,0,0,6,0)` (codes 100989 / 17003):
  **R_phi21(±t*) = 0.946302473908208... < R_phi21(0) = 0.946897810168...** (direct MITM independent validation: 0.9463024739082302 / 0.9463024739082311; coset size 7517 vs 7721; R2=0.63084572335 > 0; R_J=0.437972..., R_full=+0.0389638).
- next distinct targets are 1.00278..., far above baseline; only ±t* lie below.
- F1 mixing theorem generalizes to n30: `R_phi([[K21,0],[W,K9]]) = R_phi21 + Σ_s P_W(s) R_phi9(s)` and the n9 343-syndrome coset spectrum has unique min `R_phi9(0)=0.418965...` (recomputed in `n30_lib.Factor30`), so every non-gauge F1 mixing is strictly worse than the old baseline and can never explain the new record.

The n9 exact-tie plateau (345 distinct tie codes in Phase90 inventory, with their optimal orders) was scanned over all 7^6 linear functionals: every tie gives identical best F2 delta `-0.0002298778173809` with mass 0.386131 on ±t* (`outputs/06_n9_tieplateau_scan.json`); no additional gain from n9 ties.

## 2. Exact validation performed (fresh Phase94)

- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json`: **ALL PASS** (29 checks): old K30 rank10 RREF self, pivots `[0,1,2,3,4,7,11,21,23,25]`; D21=7721, D9=47, D30=362887 unique kernel rows equal Cartesian product; weight histogram convolution; full float metrics vs additive all <2e-12; factor hitting n21 bad0/823542, n9 bad0/342; **full direct n30 hitting scan over 7^10−1=282,475,248 bad=0** (C pthread helper `scripts/hitting_scan_n30.c`, ~1.3 s); D digest (sorted lex rows+weights) `feb9957d75affefb915e6ce516eab0d101061c647d621d24080cf7d51bb1f207`.
- `scripts/03_candidate_new_best.py` → `outputs/03_candidate_new_best.json`: rank10, pivots, explicit D_new 355543 unique kernel rows, full float stats, additive formula diff 1.17e-12, delta vs record `-0.0002298778185` (float).
- `outputs/04_hitting_scan_new_best.txt`: **`total_nonzero=282475248 bad_nonzero=0`** for K_new (C pthread exhaustive scan).
- `scripts/05_decimal_new_best.py` → `outputs/05_decimal_new_best.json/.txt`: prec=215 Decimal stats of cosets 0, +t*, −t* (7517/7517 rows) in 3 parallel workers (~128 s), plus D9; negation symmetry plus/minus agrees to 4e-224; combined exact Decimal R_phi/R2/R_J/R_full/Ea listed above; matches independent w2 Decimal180. Component files `05_comp_{zero,plus,minus}.json`.
- `scripts/07_propagation.py` → `outputs/07_propagation.json`: exact Decimal230 propagation, checks PASS:
  - **n51 new** = old 2.31276090755294939537313375949984... − Δ = **2.31253102973556926259560603530447869623510445954377454414804774496430975237751971991437770683621539273458084266640698974825082141796608061605121400282109928162106846630427506256879993318209765841816587049511206201656629**;
  - **n48 new** = old 2.18601180104485835274682174521658... − Δ = **2.18578192322747821996929402102121218748911250754504156427287613074202768750404525145499923452891282728446341812245189435356961217869088154817961010536328094189686573367768186765081010186773472855009766980248403742404662**;
  - periodic `n30+k·n21` (k≥0): old `R9+(k+1)R21(0)`, new = old − Δ (k=0 is n30; k=1 n51);
  - every n30-containing composition lowers by Δ; among known records n30, n51=n30+n21, n48=n30+n18 are lowered; n57/n60 best known forms do not contain n30 so unchanged.

## 3. Searches / status at FINALIZE

Completed before FINALIZE: baseline audit; full n21 coset spectrum; construction + full exact validation + Decimal215; n9 tie-plateau scan; propagation. An 8-candidate smoke of the hitting-preserving n21 column-shear sweep (`scripts/12_shear_waves.py n21`; 1251 valid shears of 2520 ordered, hitting logic exact) gave 0 lower (best 1.375316 > new record); the full 1251-candidate sweep was launched and outputs may appear as `outputs/12_shear_n21_sweep.json` but is **not claimed completed** before FINALIZE.

Not run to budget because parent issued `FINALIZE NOW` promptly: deep multi-worker SA/ILS/beam/evolution on F2 U (7×6), n21/n9 factor structural SA, exhaustive F1/F2 single-entry/single-column/two-entry/shear tables, exhaustive direct n30 single-column replacements/entry edits, natural-order x-first F2 search (same code in x-first order has float R_phi 1.659476 > record; y-first order is the record order), higher-order order optimization of the new record.

## 4. Files

Scripts: `n30_lib.py`, `coset_spectrum21.py`, `01_verify_baseline.py`, `03_candidate_new_best.py`, `05_decimal_new_best.py`, `07_propagation.py`, `12_shear_waves.py`, `hitting_scan_n30.c`, `09_finalize.py`.
Outputs: `01_verify_baseline.json`, `02_coset_spectrum21_summary.json`, `03_candidate_new_best.json`, `04_hitting_scan_new_best.txt`, `05_decimal_new_best.json/.txt`, `05_comp_{zero,plus,minus}.json`, `06_n9_tieplateau_scan.json`, `07_propagation.json`, `12_shear_n21_sweep.json` (8-candidate smoke), `submission.json`, `submission.md`.
Work: `R21_spec.npy` (823543 full n21 coset R_phi values), `Knew.npy`, `candidate_rows.json`, `Dnew.npy`, `Dnew_i8.bin`, `Dnew_wt16.bin`.

## 5. Honest limitations

The new best is finite/certified (rank, full direct hitting, D, float/Decimal metrics) but no global optimality or all-n proof; corridor unchanged; EOH out of scope. Decimal215 tails are working-precision rounding; compare prefix digits / tolerance 1e-180. Full search waves were cut short by the parent's FINALIZE NOW and are listed as not completed, not claimed.
