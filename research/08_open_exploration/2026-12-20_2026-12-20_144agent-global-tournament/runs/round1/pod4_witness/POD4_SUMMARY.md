# Pod 4 Extremal Witness Lab — Independent Verification & Synthesis (`p4_lead`)

**Date:** 2026-12-20  
**Scope:** Independent, zero-shared-code exact verification of every explicit witness produced by `p4_w01..p4_w23`, plus staged repository records and `pod4_witness/data/` benchmarks.  
**Nature of results:** Finite lower-bound independent-set witnesses in `C_7^{boxtimes d}` (`d=4..8`), exact rational continuous-torus packings in `(R/3.5Z)^d`, and counterexamples to universal structural conjectures. **Zero** all-`d` upper bounds on `Theta(C_7)` and **zero** `verify_candidate.py` upper-bound candidates (`is_candidate: false`, `gate_passed: false`).

---

## 1. Independent Verification Verdict

Verifier: [`p4_lead/script.py`](p4_lead/script.py) (standalone stdlib + `numpy`, zero imports from any worker). Executed with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` in `73.926s`.

- **Method A (exact Python big-int coordinate bitmasks):** `B[j][a]` bitmasks over `Z_q^d`, verifying `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]) == {u}` for every vertex.
- **Method B (exact vectorized NumPy chunked all-pairs Lee distance):** independent cross-check of exact uniqueness (base-`q` integer encoding) and all `M(M-1)/2` pairs having `max_j lee_q(u_j, v_j) >= 2`.
- **Additional exact checks:**
  - `p4_w13` (6 coset-union generator files): independently decoded to explicit `Z_7^8` vectors; confirmed `|H|`, `H ∩ B_1 \ {0} = ∅`, full coordinate support, and `M = |H|·K` (**6/6 PASS**).
  - `p4_w18` (5 achiral/mirror files): independently verified exact invariance under `tau_01` (`swap(x0, x1)`) and `R_0` (`x0 → -x0 mod 7`) with exact fixed-point counts (**5/5 PASS**).
  - `p4_w19` (continuous torus `(R/3.5Z)^d`): independently reconstructed and verified all pairs using exact `fractions.Fraction` (**3/3 PASS**).
  - `d=8` maximality in `Z_7^8`: exact `5,764,801`-cell boolean coverage check on top `d=8` witnesses (`12143`, `p4_w12:12127`, `p4_w15:12127`, `12119`, `p4_w11:12112`, `12111`, `p4_w14:11631`, `p4_w14:8154`): **all 8 are maximal (0 free vertices)**.

| Category | Count | Passed Both Exact Methods | Failures | Size Mismatches |
|---|---:|---:|---:|---:|
| Explicit `p4_w01..p4_w23` witnesses | 260 | **260** | 0 | 0 |
| Staged repo records + `pod4_witness/data/` benchmarks | 16 | **16** | 0 | 0 |
| **Total** | **276** | **276** | **0** | **0** |

Full catalog: [`witness_catalog.json`](witness_catalog.json) (mirrored in `p4_lead/witness_catalog.json`). Full per-witness audit log: [`p4_lead/output.json`](p4_lead/output.json).

---

## 2. Best Verified Sizes by Dimension (`d = 4..8`)

| `d` | `vartheta(C_7)^d` | Best Overall Verified `M` (`rate`) | Source | Best `p4_w01..p4_w23` Verified `M` (`rate`) | Worker Source |
|---:|---:|---:|---|---:|---|
| 4 | `121.152193` | **108** (`3.223710`) | `staged_d4_108` | **108** (`3.223710`) | `p4_w01`, `p4_w03`, `p4_w16`, `p4_w17` |
| 5 | `401.942659` | **367** (`3.257866`) | `staged_d5_367` | **367** (`3.257866`) | `p4_w02`, `p4_w03`, `p4_w16`, `p4_w17` |
| 6 | `1333.511977` | **1118** (`3.221615`) | `data_d6_stage25_1118` (2 distinct, `∩=718, ∪=1518`) | **1109** (`3.217278`) | `p4_w06`, `p4_w07` |
| 7 | `4424.148958` | **3686** (`3.232272`) | `staged_d7_3686` | **3686** (`3.232272`) | `p4_w05:witness_best_flat_3686` |
| 8 | `14677.853918` | **12143** (`3.239968`) | `data_d8_stage21_12143` (maximal) | **12127** (`3.239434`) | `p4_w12`, `p4_w15` (**2 non-isomorphic, maximal**) |

*Note on `d=6 M=1118`:* `data_d6_stage25_1118.txt` and `data_d6_stage25_sprint25_1118.txt` are identical (`∩=1118`); `data_d6_stage25_1118_cycle2.txt` is a distinct witness (`∩=718, ∪=1518`), confirming `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E3.  
*Note on `d=8 M=12127`:* Previously unaccepted in §6 E3 for lacking explicit coordinates. Pod 4 now supplies **two genuinely non-isomorphic, maximal, zero-conflict `M=12,127` witnesses** (`+8` above `Pow8Lower.lean = 12,119`, `-16` below `12,143`), with pairwise intersection **`463`** and **different sorted 1D-slice histogram multisets**:
- `p4_w12:witness_d8_12127`: `max|xhat|/M = 0.624493`, `L4 = 8.663858`, `b=1` share `0.165627`, `rk@0.50 = 8`, `stab = 1`, `uncovered = 0`, `slice = [1480, 2174]`, `∩ 12143 = 782`.
- `p4_w15:witness_d8_p4tail_12127`: `max|xhat|/M = 0.633365`, `L4 = 9.547840`, `b=1` share `0.155702`, `rk@0.50 = 7`, `stab = 1`, `uncovered = 0`, `slice = [1468, 2202]`, `∩ 12143 = 64`.

---

## 3. Best Flat-Spectrum / Anti-Bohr Frontier (Normalized: `xhat(0)=1`, `L4 = sum_{χ≠0} |xhat|^4`)

These witnesses push flat, non-Bohr spectra strictly past the earlier §6 R2 benchmarks at `d = 4, 5, 6` (`d=4 M=103: 0.34790`, `d=5 M=314: 0.27199`, `d=6 M=942: 0.15184`):

| Dim & Size Tier | Best `max|xhat|/M` Witness | `M` (`rate`) | `max|xhat|/M` | `L4` | `b=1` share | `rk@0.30` / `rk@0.50` | `E_add/rand` |
|---|---|---:|---:|---:|---:|---:|---:|
| `d=4, M≥95` | `p4_w01:M95_min_max` | 95 (`3.121986`) | **0.215962** | `0.474459` | `0.5806` | `0 / 0` | `0.9642` |
| `d=4, M≥100` | `p4_w01:M100_min_max` | 100 (`3.162278`) | **0.225708** | `0.474982` | `0.6059` | `0 / 0` | `0.9981` |
| `d=4, M≥100` (`min L4`) | `p4_w03:d4_M100_low_eadd` | 100 (`3.162278`) | `0.258393` | **0.451164** | `0.6014` | `0 / 0` | `0.9820` |
| `d=4, M≥103` | `p4_w01:M103_min_max` | 103 (`3.185733`) | **0.268954** | `0.514421` | `0.6111` | `0 / 0` | `1.0441` |
| `d=4, M=108` | `p4_w01:M108_min_max` | 108 (`3.223710`) | **0.670503** | `3.591039` | `0.6345` | `4 / 4` | `3.2565` |
| `d=5, M≥300` | `p4_w02:scratch_M300_min_max` | 300 (`3.129135`) | **0.160441** | `0.378108` | `0.4753` | `0 / 0` | `1.0038` |
| `d=5, M≥300` (`min L4`) | `p4_w03:d5_M310_low_eadd` | 310 (`3.149723`) | `0.218441` | **0.355372** | `0.4694` | `0 / 0` | `1.0046` |
| `d=5, M≥314` | `p4_w02:flat_grown_M315` | 315 (`3.159818`) | **0.190114** | `0.375797` | `0.4781` | `0 / 0` | `1.0281` |
| `d=5, M≥320` | `p4_w03:d5_M320_low_eadd` | 320 (`3.169786`) | `0.314388` | `0.379071` | `0.4736` | `1 / 0` | `1.0387` |
| `d=5, M≥340` | `p4_w02:W_M340_deep_joint` | 340 (`3.208454`) | `0.594388` | `2.944149` | `0.5136` | `5 / 5` | `3.0566` |
| `d=5, M=367` | `p4_w02:W_M367_min_max` | 367 (`3.257866`) | **0.679115** | `5.155337` | `0.5331` | `5 / 5` | `4.9273` |
| `d=6, M≥942` | `p4_w04:witness_flat_best_max` | 980 (`3.151648`) | **0.101817** | **0.263917** | `0.3727` | `0 / 0` | `1.0153` |
| `d=6, M≥1053` | `p4_w04:w_flat_kick550_1053` | 1053 (`3.189614`) | `0.414137` | `1.389136` | `0.3824` | `6 / 0` | `1.9711` |
| `d=6, M≥1090` | `p4_w04:w_flat_kick650_1090` | 1090 (`3.208025`) | `0.442868` | `1.802296` | `0.3857` | `6 / 0` | `2.3392` |
| `d=6, M=1109` | `p4_w07:best_chiral_witness` | 1109 (`3.217278`) | **0.527402** | `1.923326` | `0.3858` | `6 / 0` | `2.4540` |
| `d=7, M≥2400` | `p4_w05:witness_scratch_flat` | 2463 (`3.051370`) | **0.123664** | **0.280768** | `0.2881` | `0 / 0` | `1.0073` |
| `d=7, M≥3564` (`min L4`) | `p4_w05:witness_best_flat_3564` | 3564 (`3.216767`) | `0.589830` | **1.373900** | `0.2853` | `3 / 3` | `2.1014` |
| `d=7, M=3670` (`min L4`) | `p4_w05:witness_lowrank_twist_3670` | 3670 (`3.230264`) | `0.740581` | **1.696367** | `0.3069` | `2 / 2` | `2.4026` |
| `d=7, M=3686` | `p4_w05:witness_best_flat_3686` | 3686 (`3.232272`) | **0.526740** | `3.782517` | `0.2682` | `7 / 7` | `4.2655` |
| `d=8, M≥11600` | `data_d8_stage21_12143` | 12143 (`3.239968`) | **0.607904** | `9.089041` | `0.1551` | `8 / 8` | `9.3574` |
| `d=8, M≥11600` (`min L4`) | `p4_w12:witness_d8_12127` | 12127 (`3.239434`) | `0.624493` | **8.663858** | `0.1656` | `8 / 8` | `8.9613` |

---

## 4. Extreme Property-Breakers (All Independently Verified)

1. **Parseval `b=1` & `b≥2` extremes (`p4_w16`, `p4_w04`, `staged`):**
   - `d=4` min `s_1`: `p4_w16:d4_Iodd4_M40` (`M=40, s_1=0.145504, β_0=0.517050`); at `M≥81`: `d4_I1_pow4_M81` (`M=81, s_1=0.278518, s_{≥2}=0.681220`). Max `s_1`: `d4_M63_max_s1` (`M=63, s_1=0.780964`).
   - `d=5` min `s_1`: `p4_w16:d5_Ieven5_M121` (`M=121, s_1=0.101015, β_0=0.501251`); at `M≥243`: `d5_I1_pow5_M243` (`M=243, s_1=0.177206, s_{≥2}=0.799200`); at `M≥300`: `d5_I2sq_x_I1_M300` (`M=300, s_1=0.228926, s_{≥2}=0.750274`). Max `s_1`: `d5_M147_max_s1` (`M=147, s_1=0.678549`).
   - `d=6` min `s_1`: `p4_w04:w_d6_q1_1112` (`M=1050, s_1=0.223044, s_{≥2}=0.758688`).
   - `d=7` min `s_1`: `staged_d7_3670` (`M=3670, s_1=0.196750, s_{≥2}=0.785755`).
2. **`B_0`-leakage (`β_0`) extremes (`p4_w16`, `p4_w04`, `staged`):**
   - `d=4` min `β_0`: `p4_w16:d4_I2_sq_M100` (`M=100, β_0=0.033477 < (3/7)^4 = 0.033736`).
   - `d=5` min `β_0`: `p4_w16:d5_I2sq_x_I1_M300` (`M=300, β_0=0.020800`).
   - `d=6` min `β_0`: `p4_w04:w_d6_q1_1112` (`M=1050, β_0=0.018268`).
   - `d=7` min `β_0`: `staged_d7_3670` (`M=3670, β_0=0.017495`).
3. **`S_3` phase-efficiency (`eff_ndc`) extremes (`p4_w03`, `p4_w04`, `p4_w17`):**
   - Min `eff_ndc`: `d=4` `0.138226` (`p4_w03:d4_M95_low_eadd`); `d=5` `0.081319` (`p4_w03:d5_M300_low_eadd`); `d=6` `0.047246` (`p4_w04:witness_flat_best_max`, `M=980`).
   - Max `eff_ndc`: `1.000000` on linear subgroup codes `p4_w17:d4_lin49_min_b0` (`M=49`) and `p4_w17:d5_lin343_max_eff_high_b0` (`M=343`).
4. **Low all-nonzero `F_7`-rank & periodic codes (`p4_w04`, `p4_w10`, `p4_w13`, `p4_w17`):**
   - `d=6`: `M=1078` (`rk_all=4, stab=49`, `p4_w04`), `M=1050` (`rk_all=5, stab=7`, `p4_w04`), `M=1029` (`rk_all=3, stab=343`, `p4_w04`/`p4_w10`).
   - `d=7`: `M=3430` (`rk_all=4, stab=343`, `p4_w10:PartA_d7_k3`), `M=3171` (non-Toeplitz lattice, `stab=1`, `p4_w10:PartB_d7`).
   - `d=8` full-support linear quotients (`p4_w13`): `M=11,025` (`|H|=49, K=225`, decomposable, `stab=49, rk@0.50=6`, `+392` over non-full-support `data_d8_quotient_10633`), `M=10,388` (irreducible, `|H|=49, K=212, rk@0.50=3`), `M=8,064` (`|H|=7, K=1152`).
   - `d=7` low heavy-`b=1` rank (`p4_w05`): `M=3670` (`rk@0.50 = 2, rk@0.30 = 2, L4 = 1.696367`, non-function-graph), `M=3564` (`rk@0.50 = 3, L4 = 1.373900`).
5. **Achiral, mirror-slice, & aperiodic-chiral witnesses (`p4_w18`):**
   - Exact `tau_01` (`swap(x0,x1)`) invariant, all 1D slices positive: `d=4 M=96` (30 fixed), `d=5 M=290` (88 fixed), `d=6 M=842` (266 fixed).
   - Exact `R_0` (`x0 → -x0 mod 7`) mirror-slice invariant: `d=5 M=324` (108 fixed, `smin=0`), `d=6 M=1101` (367 fixed, `smin=0`).
   - Translation-aperiodic (`stab=1`) & strictly inversion-chiral (`max_t |I ∩ (t-I)| < M`): `d=4 M=104` (`invMax=29`), `d=5 M=340` (`invMax=120`), `d=6 M=1020` (`invMax=242`). (Full `AGL(d, F_7)` triviality is reported by `p4_w18`'s WL-refinement proof; not re-run by `p4_lead`.)
6. **Non-function-graph near-records (`p4_w05`, `p4_w07`, `p4_w12`, `p4_w14`, `p4_w15`):**
   - `d=6 M=1109` (`p4_w07:best_nonfunc_witness`, `best_chiral_witness`), `d=7 M=3686` (`p4_w05:witness_best_flat_3686`), `d=8 M=12,127` (`p4_w12`, `p4_w15`), `d=8 M=11,631` (`p4_w14:witness_d8_bohr`, non-product `stab=1`).
7. **Continuous torus `(R/3.5Z)^d` off-grid exact-`Fraction` packings (`p4_w19`):**
   - `d=4 M=108` along DAG axes `[1, 3]`: **108/108 vertices strictly off `(1/2)Z^4`**, `0` violations, exact `min d_∞ = 1`, `705` tight pairs.
   - `d=5 M=367` single-vertex sink slide (vertex `95 = [1,5,1,2,0]`, axis `3`, rational shifts `1/4` and `1/7`): **0 violations**, exact `min d_∞ = 1`, `12,539` tight pairs.

---

## 5. Per-Worker Audit Ledger (`p4_w01..p4_w23`)

| Worker | Role / Subteam | Explicit Saved Witnesses Verified | Passed | Max `M` by `d` | Key Discrepancies / Caveats |
|---|---|---:|---:|---|---|
| `p4_w01` | `flat_spectrum_synthesis` | 37 | 37 | `d4: 108` | None |
| `p4_w02` | `witness_synthesis` | 19 | 19 | `d5: 367` | None |
| `p4_w03` | `anti_bohr_witness_synthesis` | 26 | 26 | `d4: 108, d5: 367` | None |
| `p4_w04` | `witness_and_counterexample_lab` | 9 | 9 | `d6: 1098` | `w_d6_q1_1112.txt` contains `M=1050` (filename says `1112`; matches `output.json`). |
| `p4_w05` | `witness_bohr_flat_spectrum` | 6 | 6 | `d7: 3686` | Saved `witness_best_flat_3670.txt` has `L4=5.458421, max=0.669084, rk50=5`; `L4=1.696367, rk50=2` is in `witness_lowrank_twist_3670.txt` (submission prose `1.3632` is not a saved file). |
| `p4_w06` | `witness_lns_d6` | 1 | 1 | `d6: 1109` | Negative search for `M≥1110` (worker-reported LNS census not re-executed). |
| `p4_w07` | `witness_perturbation` | 3 | 3 | `d6: 1109` | None |
| `p4_w08` | `witness_push` | 0 | 0 | — | Audits staged `d7=3686` (verified here); worker LNS/local-rigidity census not re-executed. |
| `p4_w09` | `d7_perturbation_from_3670` | 0 | 0 | — | Claims `d=7 M=3674` lift without persisting explicit coordinates on disk; marked unpersisted. |
| `p4_w10` | `witness_generator_sweep` | 9 | 9 | `d6: 1101, d7: 3670` | None |
| `p4_w11` | `witness_construction` | 1 | 1 | `d8: 12112` | `d=8 M=12112` verified maximal. Bonus `d=7 M=3565` not persisted on disk. |
| `p4_w12` | `witness_lift` | 1 | 1 | `d8: 12127` | Verified maximal, distinct from `p4_w15` (`∩=463`). |
| `p4_w13` | `witness_quotient` | 6 | 6 | `d8: 11025` | All 6 coset-union generator files decoded & subgroup-verified. |
| `p4_w14` | `high_d_witness` | 2 | 2 | `d8: 11631` | Both verified maximal (`11631`, `8154`). |
| `p4_w15` | `d8_cross_product_augmentation` | 1 | 1 | `d8: 12127` | Verified maximal, non-isomorphic to `p4_w12`. |
| `p4_w16` | `witness_construction` | 80 | 80 | `d4: 108, d5: 367` | None |
| `p4_w17` | `witness_counterexample` | 46 | 46 | `d4: 108, d5: 367` | None |
| `p4_w18` | `counterexample_witnesses` | 13 | 13 | `d4: 104, d5: 340, d6: 1101` | All 5 involutions exact; `stab=1` & inversion chirality verified for all 8 Family A sets. |
| `p4_w19` | `continuous_torus_and_c5_controls` | 0* | 0* | — | *Reconstructed `d=4 M=108` DAG & `d=5 M=367` slides verified exact-`Fraction` (`3/3 PASS`). `C_5` fixtures not re-run. |
| `p4_w20` | `witness_verification` | 0 | 0 | — | Cross-audit of 5 staged records (all verified here). |
| `p4_w21` | `null_baselines` | 0 | 0 | — | Random greedy/MIS null baselines (numerical; no witness files). |
| `p4_w22` | `packing_density_rigidity` | 0 | 0 | — | Local-rigidity census on 5 staged records (not re-executed). |
| `p4_w23` | `witness_counterexample_harness` | 0 | 0 | — | Property-testing harness (28/28 worker self-test; not re-executed). |

---

## 6. Closed-Bucket Attestation & What Remains Open

Closest obstruction buckets (from `MASTER_OBSTRUCTION_MAP_2026-12-20.md`): **Buckets 1, 9, 12, 17, 18, 19, 20, 21, 22** (high-`d` empirical witness structure, Bohr dichotomy, additive energy, hole counting, `b=1` Parseval, `B_0`-leakage, `S_3` efficiency).  
None of the Pod 4 results breaks an upper-bound obstruction bucket or proposes a `Theta(C_7) < vartheta(C_7)` upper bound. Pod 4 supplies **exact verified lower-bound witnesses** (notably **two non-isomorphic maximal `d=8 M=12,127` sets**) and **stronger counterexamples** to universal structural assumptions (`R1`/`R2`/Parseval/`β_0`/chirality/function-graph/on-grid torus), sharpening what any future upper-bound proof (target: non-degree-2 / all-`d` certificate for `Φ_d(ϑ-ε) < 1` or asymmetric Vrana dual corner `C(G)`) cannot assume.

**Open / not re-executed by `p4_lead`:**
- `p4_w09`'s `d=7 M=3674` lift and `p4_w11`'s bonus `d=7 M=3565` lack persisted coordinate files.
- `p4_w06`/`p4_w08`/`p4_w22` exhaustive local-rigidity censuses, `p4_w18`'s full `AGL(d, F_7)` WL proofs, `p4_w19`'s `C_5^4`/`C_5^6` control tables, and `p4_w21` random null baselines were not re-executed inside `p4_lead/script.py`.
- No witness exceeded `d=6: 1118`, `d=7: 3686`, or `d=8: 12143`.
