# p4-w23 — Universal structural-property counterexample ledger

**Scope.** Independent exact-witness audit of the structural properties attached to the high-$d$ Fourier/Bohr diagnostics in `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 Target (a), Buckets 18 and 22, and §3. All coordinates were verified with this directory's own standalone big-int bitmask verifier; no other worker's output was used.

**Status of the package:** `computer-assisted (exact arithmetic)` for every refutation below (explicit witnesses, exact zero-conflict counts, exact ranks/stabilizers/slices/subgroup Fourier supports). `numerical` only for the explicit third-order phase proxy; `conjecture` for the surviving open Bohr/flat-spectrum statements. Nothing here claims an asymptotic upper bound, moves the certified corridor, or is a gate candidate.

## Conventions used (explicit, since the map leaves some implicit)

- Ambient group $\mathbb Z_7^d$; independence in $C_7^{\boxtimes d}$ means every distinct $u,v$ have some coordinate with $(u_j-v_j)\bmod 7\in\{2,3,4,5\}$.
- $\widehat x(\chi)=\sum_{v\in I}e^{-2\pi i\chi\cdot v/7}$, $r_I(\chi)=\widehat x(\chi)/M$, so $r_I(0)=1$ and $\sum_\chi |r_I(\chi)|^2=7^d/M$.
- **$b$ in the map is the stop-band coordinate count**, not ordinary Hamming weight: $n_3(\chi)=\#\{j:\chi_j\in\{3,4\}\}$. Equivalently $B_0=\{n_3=0\}$ has $5^d$ frequencies and $B_{\ge1}$ its complement. Under this convention $b=1$ Parseval share is exactly `63.424% -> 53.565% -> 35.336% -> 24.186%` on the staged $d=4,5,6,7$ records, matching the map's `63.4% -> 24.2%`; no convention based on ordinary Hamming weight reproduces it.
- Heavy $b=1$ modes: $n_3(\chi)=1$ and $|r_I(\chi)|\ge0.2$ (we also report thresholds 0.1 and 0.3).
- Additive energy: $E_{\rm add}=\sum_s(1_I*1_I)(s)^2=\frac1{7^d}\sum_\chi|\widehat x(\chi)|^4$, computed as an exact integer via circular convolution (and cross-checked against the FFT fourth moment). Random baseline is the exact expectation for a uniformly random $M$-subset of an odd-order group; see `random_expected_additive_energy` in `script.py`.
- Translation stabilizer: number of $t\in\mathbb Z_7^d$ with $I+t=I$. Slices: fiber counts of each coordinate over the seven residues.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w23
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
```

Runtime ≈45 s on CPU. The script also writes `counterexample_ledger.json` and all files under `witnesses/`. `output.json` is the exact captured machine-readable ledger; `counterexample_ledger.json` is the same object pretty-printed by the script.

## Staged-record exact verification

All **13** staged coordinate files pass: zero out-of-range rows, zero duplicates, zero conflicting pairs. This includes `d4=108`, `d5=367`, `d6=1109`, `d7=3686`, `d7=3670`, all nine $d=8$ coordinate files up to `12143`, including the lower secondary records `8060` and `9009`. SHA-256 hashes, parsed counts and rates are in `staged_record_verification`. The two legacy one-integer-per-line big-endian encoding files `d7_WIT_STRIKE3_3670.txt` and `d8_WIT_STRIKE3_12111.txt` are not coordinate files and were not verified as such; the staged `*_coords.txt` versions were.

### Staged record diagnostics (`d=4..7`)

| record | d | M | rate | max non-DC $\|r\|$ | b=1 share | B0 (excl DC) | $E_{\rm add}/M^3$ | $E_{\rm add}/E_{\rm rand}$ | rank heavy b=1 ($\tau=.2$) | affine rank | stab | slice min–max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `seed_d4_108` | 4 | 108 | 3.223710 | 0.684613 | 0.634240 | 0.069286 | 0.198442 | 2.794 | 4/4 (48) | 4 | 1 | 14–17 |
| `seed_d5_367` | 5 | 367 | 3.257866 | 0.674063 | 0.535650 | 0.059929 | 0.135022 | 4.536 | 5/5 (70) | 5 | 1 | 48–56 |
| `seed_d6_1109` | 6 | 1109 | 3.217278 | 0.679184 | 0.353363 | 0.038689 | 0.040406 | 3.340 | 6/6 (126) | 6 | 1 | **8–359** |
| `seed_d7_3686` | 7 | 3686 | 3.232272 | 0.692482 | 0.241865 | 0.020461 | 0.037369 | 7.071 | 7/7 (80) | 7 | 1 | 375–734 |
| `d7_WIT_STRIKE3_3670_coords` | 7 | 3670 | 3.230264 | **0.774094** | 0.209053 | 0.019250 | 0.067545 | 12.820 | 7/7 (120) | 7 | 1 | 367–734 |

Exact $d=8$ slice audit also matters: `d8_func_probe_8060` has a **zero slice** (`min=0, max=3685`, coordinate 0); `d8_chiral_10290` and `d8_top5404_9996` are perfectly balanced in all 8 coordinates; the others are imbalanced.

## Constructed witnesses (all exact zero conflicts)

| witness | d | M | rate | construction | key measured statistics |
|---|---:|---:|---:|---|---|
| `linear_d4_dim2_M49` | 4 | 49 | 2.645751 | $H=\langle(6,3,4,4),(0,6,0,5)\rangle_{\mathbb F_7}$ | heavy b=1 rank **2/4** (22 modes, all thresholds); b=1 share 22/48=**0.458333**; B0 excl DC 0.208333; max $\|r\|=1$; $E/M^3=1$; stabilizer 49; all slices balanced 7 |
| `linear_d5_dim3_M343` | 5 | 343 | 3.214096 | $H=\langle(3,5,4,4,5),(6,0,6,4,0),(0,1,5,2,6)\rangle_{\mathbb F_7}$ | heavy b=1 rank **2/5** (24 modes, all thresholds); b=1 share 24/48=**0.500000**; B0 excl DC 0.125; max $\|r\|=1$; $E/M^3=1$; stabilizer 343; all slices balanced 49 |
| `periodic_coset2_d4_M14` | 4 | 14 | 1.934336 | $P\cup(v+P)$, $P=\langle(1,1,1,2)\rangle$, $v=(0,0,1,4)$ | heaviest b=1 rank **3/4**; b=1 share 0.452015; B0 excl DC 0.252665; max $\|r\|=1$; $E/M^3=0.75$; affine rank 2; stabilizer 7 |
| `embedded_d7_in_d8_M3686` | 8 | 3686 | 2.791383 | $(0,v)$ for $v\in$ staged $d=7$ 3686 record | zero slice `[3686,0,0,0,0,0,0]` in coord 0; max $\|r\|=1$ at slice-frequency modes; slices imbalanced; affine rank 7/8; stabilizer 1 |
| `product_d4xd4_d8_M11664` | 8 | 11664 | 3.223710 | $I_{108}^{(4)}\times I_{108}^{(4)}$ | product-like; max $\|r\|=0.684613$ (not flat: one factor may be DC); b=1 share 0.134924; B0 excl DC 0.010352; $E/M^3=0.039379$, **17.273×** random; affine rank 8; stabilizer trivial (product of trivial-stabilizer factors); slices 1512–1836 |
| `flat_small_greedy_d5_M120` | 5 | 120 | 2.605171 | deterministic greedy conflict-free, seeds 1000..1019, smallest max $\|r\|$ | max non-DC $\|r\|=0.288417$; b=1 share 0.401189; B0 excl DC 0.158113; affine rank 5; stabilizer 1 |

The subgroup Fourier support is the annihilator $H^\perp$ of dimension $d-\dim H$: for both linear witnesses $|H^\perp|=49$, and the $n_3=1$ nonzero frequency counts are 22 and 24 respectively. Thus their heavy-mode ranks are bounded by 2 independently of FFT rounding, and exact enumeration of $H^\perp$ gives e.g. $22/48=0.458333$ and $24/48=0.500000$. Exact additive energy of any nonzero subgroup is $|H|^3$ because $r_{H-H}(s)=|H|$ on $s\in H$ and $0$ otherwise.

## Property verdict table

| ID | Map source / quote | Map classification | Universalized candidate tested | Verdict | Exact witnesses/evidence | Status |
|---|---|---|---|---|---|---:|---|
| **P1** | §5 line 97 / Bucket 18 line 37: “full $\mathbb F_7$-rank $d/d$ of heavy $b=1$ modes” | (b) record-specific empirical | For every independent set ($d\ge4$), the heavy $n_3=1$ modes ($|r|\ge0.2$) span $\mathbb F_7^d$ | **REFUTED as universal**; true for the five staged records (ranks 4,5,6,7,7 at $\tau=0.2$; also at .1/.3) | `linear_d4_dim2_M49` rank 2/4; `linear_d5_dim3_M343` rank 2/5; periodic rank 3/4. Structural: support $\subseteq H^\perp$, rank $\le d-\dim H$. | computer-assisted (exact arithmetic) |
| **P2** | §5 line 97 / Bucket 18: “$b=1$ Parseval share … 63.4% → 24.2%” | (b) record-specific trend | U2a: every independent set has b=1 share in the record band [0.241865,0.634240]; U2b: share never increases with $d$ | **REFUTED as universal.** Staged record sequence is strictly decreasing (matches map). | Exact H4 share 22/48=0.458333 at d=4 vs H5 share 24/48=0.500000 at d=5 (exact increase with d). Product d8 share 0.134924 and embedded d8 share 0.179200 lie below the record band. | computer-assisted (exact arithmetic) |
| **P3** | §5 line 97: “88–93% mass in 3 consecutive cosets” | (b) record-specific, **under-specified** | Cannot be uniquely formalized: no quotient/subgroup defining the cosets is stated | **SCOPE-ONLY; no refutation claimed** | Ledger records the ambiguity rather than inventing a straw-man quotient. | conjecture |
| **P4** | §5 line 97: “max$\|\hat x\|\approx0.65$–$0.71$” | (b) record-specific empirical | Every large/record-like code has max non-DC $\|r\|\in[0.65,0.71]$ | **REFUTED as universal.** | H4,H5,periodic,embedded have max $=1$; flat greedy d5 has 0.288417; staged d7 3670 itself reaches 0.774094. Staged 108/367/1109/3686 fall in the quoted band. | computer-assisted (exact arithmetic) |
| **P5** | Bucket 22 line 41: “actual codes still use 1.75–2.05% $B_0$ mass” | (b) record-specific, convention-dependent | Every large code has $B_0$ mass (excl DC, normalized by nontrivial Parseval) in [0.0175,0.0205] | **REFUTED as universal.** | Under our convention only the two d7 records fall in the band (0.020461, 0.019250); d4–6 records give .069286,.059929,.038689. H4 .208333; H5 .125; periodic .252665; product .010352. | computer-assisted (exact arithmetic) |
| **P6** | Bucket 12 line 31 / §5 line 97: ratios .704→.494→.246; 13.69× random at d7 | (b) finite-record empirical/numerical | U6a: $E_{\rm add}/M^3$ decreases with $d$ for every family; U6b: energy/random ratio bounded by 13.69 for all codes | **REFUTED as universal.** Record ratios d4–7: .198442,.135022,.040406,.037369 (3670: .067545 > d6). | H4/H5 have exact $E,M^3$ ratio **1.0** at d=4 and d=5 (not decreasing; 12.565× and 34.59× random). Periodic 0.75. Product M=11664 d=8 has ratio 0.039379 > d7-3686's 0.037369 and **17.273× random**. Exact random baseline gives 12.820× for 3670 (7.071× for 3686); map's 13.69 legend is not reproduced exactly and appears baseline/convention-dependent. | computer-assisted (exact arithmetic) |
| **P7** | Bucket 22 line 41: “hits 100% of $S_3$ with eff=0.1003” | (b) record-specific; normalization not fixed in map | No explicit universal assertion; map itself says raw phase-frustration bounds fail | **SCOPE-ONLY; no refutation claimed.** Explicit proxy reported: $C_3=\lvert\sum_{\chi\ne0}r(\chi)^3\rvert/\sum_{\chi\ne0}\lvert r(\chi)\rvert^3$. | Record proxy values d4–7: 0.130819, 0.041146, 0.006541, 0.031862 (3670 0.016728), far below 100%; linear subgroup codes give C3=1 exactly. This proxy is not asserted to equal exp122's unrecorded normalization. | numerical |
| **P8** | §5 line 98 / Bucket 18: blocked without an Inverse Theorem excluding flat-spectrum large sets | (c) open conjecture | Every sufficiently large independent set is heavy-mode/Bohr-structured | **OPEN; not refuted and not proved.** | Linear/periodic codes are maximally Bohr-concentrated (support annihilator); product is non-flat (max .684613); small greedy d5 M120 is flat-looking (max .288417) but not large. | conjecture |
| **P9** | Candidate slice/balance property (no universal assertion in map) | (b)/(c) record diagnostics | U9a every 1D slice is nonempty; U9b every coordinate is perfectly balanced $M/7$ | **REFUTED as universal.** | Embedded d8 has coordinate-0 slices `[3686,0,0,0,0,0,0]`; staged `d8_func_probe_8060` itself has min 0/max 3685; staged d6 has min 8/max 359; d4–7 seeds imbalanced. Balanced examples exist (the two linear codes; staged d8 `10290` and `9996` are balanced in all coords), so balance is not forced either. | computer-assisted (exact arithmetic) |
| **P10** | Candidate product/stabilizer property; no universal claim in map | (b) record-specific | Every large code has trivial translation stabilizer and/or is non-product-like | **REFUTED as universal.** Staged d4–7 records do have exact stabilizer size 1. | H4 stabilizer 49; H5 stabilizer 343; periodic union stabilizer 7; product code is explicitly product-like (M=11664, d=8). | computer-assisted (exact arithmetic) |
| **P11** | §5 line 98 / Bucket 18: inverse theorem for flat-spectrum sets | (c) open conjecture | No asymptotically large flat-spectrum independent set exists | **OPEN; not refuted.** | Small greedy d5 M=120 has max $\lvert r\rvert=0.288417$; no large flat construction found. Product is non-flat; linear codes have max 1. | conjecture |
| **P12** | Companion structural property (records' full affine span; compare §5 line 97) | (b) record-specific | Every code with $M>1$ has affine $\mathbb F_7$-rank $d$ | **REFUTED as universal.** All five staged records have affine rank $d$. | H4 affine rank 2 in d=4; H5 rank 3 in d=5; periodic rank 2 in d=4; embedded slice rank 7 in d=8. | computer-assisted (exact arithmetic) |

## Files and provenance

- `script.py` — standalone deterministic CPU script; stdlib + numpy only. Writes `counterexample_ledger.json`, `witnesses/*.txt`, `witnesses/generators.json`; prints the same ledger as JSON.
- `captured_output.txt`, `output.json` — exact stdout capture from the run above (identical bytes).
- `counterexample_ledger.json` — pretty-printed machine-readable ledger with all numbers, hashes, claims, thresholds and verdicts.
- `witnesses/` — explicit coordinates (`linear_*`, `periodic_*`, `embedded_*`, `product_*`, `flat_small_*`) and `generators.json`.
- Staged inputs were read only from `../data/`; no other pod directory was read or modified.

## Honest loose ends

1. The map does not define “3 consecutive cosets” or the exact $S_3/S_{3,\rm abs}$ normalization of exp122–123; P3 and P7 are therefore recorded as scope/convention gaps, not forced refutations. The P7 proxy numbers are numerical diagnostics only.
2. The map's `13.69× random` additive-energy value is not reproduced exactly by our exact uniform-subset expectation (12.820× for d7 3670, 7.071× for d7 3686); it is an empirical convention-dependent legend. The universal refutations of P6 do not depend on that legend.
3. P8 and P11 remain genuinely open, as the map states. The small flat-ish `M=120,d=5` code is not a counterexample to a large-set inverse theorem.
