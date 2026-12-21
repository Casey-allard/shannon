# Pod 4 — High-d Extremal Witness & Counterexample Lab (`pod4_witness`)

**Tree:** `c5f2cc0dd3e255de` · **Task:** `task-4` · **Pod lead:** `pod4-witness` · **Headcount:** 24 (lead + 23 direct workers `p4-w01`…`p4-w23`).

**Round 1 status:** all 24 members delivered `submission.json`, runnable `script.py`, exact captured output, and `README.md` in their own directory under
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/`.
No subagents were spawned by workers; no cross-pod reads; no protected path modified; no asymptotic upper bound claimed anywhere.
Status vocabulary counts: 19 × `computer-assisted (exact arithmetic)`, 5 × `numerical`; all `is_candidate=false`, `gate_passed=false`.

## 1. Verified high-d records (standalone exact zero-conflict verifiers)

Every number below was reproduced by an exact integer bitmask/bitset verifier (or independent second algorithm) on explicit coordinates; no prose M value was accepted without verification.

| d | M | rate M^(1/d) | witness (staged, under `data/`) | status |
|---:|---:|---:|---|---|
| 4 | 108 | 3.223709795471 | `data/seed_d4_108.txt` | verified 0 conflicts |
| 5 | 367 | 3.257865966784 | `data/seed_d5_367.txt` | verified 0 conflicts |
| 6 | 1109 | 3.217278013254 | `data/seed_d6_1109.txt` | verified 0 conflicts |
| 6 | 1118 | 3.221614964573 | `data/d6_stage25_1118.txt` | verified 0 conflicts (corrected d=6 record; = d6_chiral_1118_champion.json vertices = d6_sprint25_champion.json vertices) |
| 6 | 1118 | 3.221614964573 | `data/d6_stage25_1118_cycle2.txt` | verified 0 conflicts (second distinct d=6 M=1118 set = d6_cycle2_champion.json vertices; intersection 718, union 1518) |
| 7 | 3686 | 3.232272032089 | `data/seed_d7_3686.txt` | verified 0 conflicts (highest d=7 record) |
| 7 | 3670 | 3.230263938885 | `data/d7_WIT_STRIKE3_3670_coords.txt` | verified 0 conflicts (= pure product 367x10) |
| 8 | 12143 | 3.239968212767 | `data/d8_stage21_12143.txt` | verified 0 conflicts (highest verified d=8 record; Stage21C1 lift) |
| 8 | 12119 | 3.239167066444 | `data/d8_venn_12119.txt` | verified 0 conflicts (Pow8Lower block union; stage25 venn also 12119, intersection 8) |
| 8 | 12111 | 3.238899709160 | `data/d8_WIT_STRIKE3_12111_coords.txt` | verified 0 conflicts (= pure product 367x33) |
| 8 | 12117 | 3.239100241604 | `repo stage25 d8_h6_3x5_nonbase_12117.json / d8_column_lns_champion.json` | verified 0 conflicts (same set; extra d8 record) |
| 8 | 11668 | 3.223847965319 | `repo stage25 d8_venn_champion.json` | verified 0 conflicts |
| 8 | 11319 | 3.211633708330 | `repo stage12 decoded_coset_d8_k3_M11319.txt` | verified 0 conflicts |
| 8 | 10633 | 3.186632467738 | `data/d8_quotient_10633.txt` | verified 0 conflicts; translation period H=49 (217 cosets); Fourier support rank 6<8 |
| 8 | 10290 | 3.173598058981 | `data/d8_chiral_10290.txt` | verified 0 conflicts |
| 8 | 9996 | 3.162119518609 | `data/d8_top5404_9996.txt` | verified 0 conflicts |
| 8 | 9009 | 3.121293251366 | `data/d8_func_9009.txt` | verified 0 conflicts |
| 8 | 8849 | 3.114309527509 | `repo stage12 decoded_r2_d8_PSL2_7_8pt_s0_M8849.txt` | verified 0 conflicts |
| 8 | 8060 | 3.078164889863 | `data/d8_func_probe_8060.txt` | verified 0 conflicts |

### 1.1 d=6 record correction (important prose/staged mismatch)

The brief/map quote the d=6 record as ~M=1109, but the repository already contains **exact M=1118 d=6 independent sets** (two distinct sets, intersection 718, union 1518), verified independently by `p4-w02`, `p4-w13` and the lead:

- `research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json` `.vertices` (equals `d6_sprint25_champion.json` `.vertices`; staged `data/d6_stage25_1118.txt`) → **1118 unique, 0 conflicts, rate 1118^(1/6)=3.2216149645731527**;
- `research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json` `.vertices` (staged `data/d6_stage25_1118_cycle2.txt`) → **1118 unique, 0 conflicts**.

`p4-w02` scanned 171 d=6 candidate rows: **146 pass**, 25 fail (all non-independent cloud candidates, 1–611 conflicts); other verified d=6 sizes: 1117, 1116, 1114, 1113, 1110. Label-vs-size mismatches documented (`witness_wa_c2_d6_twoplane_1107.txt` verifies M=1102; `d6_Y6_1118_primitive` verifies M=1080).

### 1.2 d=8 record ladder and provenance

Highest verified d=8: **M=12143**, rate **3.2399682127669966**, sha256 `79e5decb…2aa59` of `data/d8_stage21_12143.txt` (0 conflicts over 73,720,153 pairs; independently checked by lead, p4-w04, p4-w06 with a second algorithm, p4-w09, p4-w11, p4-w19).

- 12143 = Stage21C1 heterogeneous lift: 70-vertex catalyst in C5⊠C7^3 (h-counts `[28,5,10,22,5]`, 0 conflicts / 2,415 pairs) lifted via τ(h)=2h mod 5 against baseR5 fibers `[359,8,341,26,8]` parsed from `ShannonC7/TandonDataLower.lean`; arithmetic `28·359+5·341+10·8+22·8+5·26 = 10052+1705+80+176+130 = 12143`; regenerated row-for-row; theorem lives in `ShannonC7/Stage21Records.lean` (not `Stage21C1.lean`).
- 12119 = `Pow8Lower.lean` 7-block union: `31·359+29·8+1·8+2·8+2·26+2·322+2·19 = 11129+232+8+16+52+644+38 = 12119`; regenerated block union 0 conflicts and stage25 venn witness 0 conflicts (they intersect in 8 points).
- 12111 = pure product 367×33 (WIT_STRIKE3 D8 decoded big-endian base-7; 0 conflicts / 73,332,105 pairs).
- Additional verified d=8: 12117 (two identical sources), 11668, 11319, 10633, 10290, 9996, 9009, 8849, 8060.
- **12127 is unverified prose/metadata only**: no explicit coordinates found in this checkout; the referenced `/mnt/nvme2tb/.../core_d8_12127.txt` is absent; superseded by 12143.
- Prior `d8_quotient_10633` claim confirmed (10633 unique, 0 conflicts, 217 H-orbits of size 49); note `results/best_d8_h49_cosets.txt` is a stale 215-coset baseline (M=10535).

### 1.3 d=7 and lower

`p4-w03` verified all **38/38** discovered d=7 witness files (36 coordinate + 2 integer base-7), 32 distinct vertex sets, 0 failures. Highest: **3686** (rate 3.2322720320894334, sha256 `a03c2231…f80c9a`, 0 conflicts / 6,791,455 pairs), then 3670 (rate 3.2302639388852024, 0 conflicts), 3684, 3674, 3673, 3564… `p4-w16` verified all bases and all 45 unordered product factorizations: 0 conflicts throughout.

## 2. Product lifts vs records

| d | best pure product | M | rate | best record M | gap |
|---:|---|---:|---:|---:|---:|
| 6 | 367×3 | 1101 | 3.213398252425 | 1109 (and repo 1118) | +8 (+9) |
| 7 | 367×10 | 3670 | 3.230263938885 | 3686 | +16 |
| 8 | 367×33 | 12111 | 3.238899709160 | 12143 | +32 |

Provenance (`p4-w07`): d7 3670 and d8 12111 are pure products of `CRYSTAL367` (= decoded `WIT_STRIKE2_D5_FINAL`, not the staged Stage12 seed) with explicit 10-pt / 33-pt factors; 3686, 12143 and 1109 are **not** products. No containment among records under exhaustive signed-dihedral + translation alignment (`p4-w08`); d7 3686 vs 3670 raw overlap 37, best aligned overlap 550; all unions have many cross-conflicts (d7 33,295; d8 144,932–168,470). Translation stabilizers: order 1 for six records, order 49 for 10633.

## 3. Structural counterexamples (exact verified witnesses)

### 3.1 Rank-deficient linear subgroup codes (refute universal full-rank / full-support Bohr claims)

| d | k=dim H | M=7^k | rate | ratio to record | Fourier support rank | zero conflicts |
|---:|---:|---:|---:|---:|---:|:---:|
| 4 | 2 | 49 | 2.645751311065 | 0.453704 | 2/4 | yes |
| 5 | 3 | 343 | 3.214095849716 | 0.934605 | 2/5 | yes |
| 6 | 3 | 343 | 2.645751311065 | 0.309288 | 3/6 | yes |
| 7 | 3 | 343 | 2.302421723940 | 0.093055 | 4/7 | yes |
| 7 | 4 | 2401 | 3.040277081829 | 0.651384 | 3/7 | yes |
| 8 | 4 | 2401 | 2.645751311065 | 0.197727 | 4/8 | yes |

Fourier transform of 1_H is flat on the annihilator H^⊥ (support 7^{d−k}, all coefficients = 7^k unnormalized, rank d−k<d; exact DFT cross-check max rel dev ≤3.4e−16, off-support ≤4.6e−13). Sources: `p4-w10/witnesses/`, `p4-lead/witnesses/`, `p4-w23/witnesses/`. Higher k killed by 7^k > θ^d; exhaustive hyperplane check closes (4,3),(5,4). Prior d4 `H4=(1,2,3,1)^⊥` is not independent (10 nonzero forbidden vectors).

### 3.2 Periodic / coset-union codes

- `d8 10633`: exact translation period |H|=49, rank 2, 217 occupied cosets, Fourier support = H^⊥ (117,649 modes), rank bound 6<8 (`p4-w11`, `p4-w08`).
- New periodic witnesses (`p4-w11`, all exact 0 conflicts, H-invariant): d4 M=70, 98; d5 M=224, 343; d6 M=756, 1029; d7 M=2569, 3430; d8 M=7763, **10976** (rate 3.199304024304, |H|=49, 224 cosets, Fourier rank ≤6). 10976 improves 10633 by +343, still below 12143.

### 3.3 Flat-spectrum witnesses (refute universal Bohr-concentration / heavy-peak structure)

| d | M | rate | max non-DC |hat|/M | record baseline | % of record |
|---:|---:|---:|---:|---:|---:|
| 4 | 103 | 3.18573 | 0.34790 | 0.68461 | 95.4% |
| 5 | 314 | 3.15781 | 0.27199 | 0.67406 | 85.6% |
| 6 | 942 | 3.13094 | 0.15184 | 0.67918 | 84.9% |
| 7 | 2746 | 3.09915 | 0.14908 | 0.69248 | 74.5% |

All exact 0 conflicts (`p4-w12`); zero Fourier modes above 0.5M (records have 16/22/4/16/48 heavy modes). d4 M=103 is 95.4% of the d4 record with half the peak ratio.

### 3.4 Slice / fiber counterexamples (`p4-w22`)

All nine records have every 1D slice nonempty; max/min ratios: d4 1.2143, d5 1.1667, d6 44.875 (coord5 `[19,40,327,8,359,8,348]`), d7 3686 1.9573, d7 3670 2.0, d8 12143 1.4877, d8 12119 1.9928, d8 12111 1.5, d8 10633 1.48. `d8_venn_12119.txt` metadata `min_1d_slice=1105` independently confirmed at column 1 value 1. Exact counterexamples to universal slice-balance: embedded d7 3686→d8 `{(0,v)}` M=3686 (6 empty 1D slices, 322/1372 empty 2D, 7316/19208 empty 3D); embedded d6 1109→d7 M=1109 (6 empty 1D slices); unequal slice stacks d8 M=7356 and 8465 (5/4 empty 1D slices); appended-label lift M=3686 all nonempty but min/max ratio 35.7143. (All smaller than smallest d8 record 10633.)

### 3.5 Local obstruction and bounded searches (not upper bounds)

- Around d6 M=1109 (`p4-w17`): 116,540 outside vertices, conflict degrees 1–21, **0 free vertices**, 620 private candidates, 620 1-for-1 swaps (no free vertex appears after any), 2 candidate pairs for 1-for-2, **0 compatible** ⇒ M=1110 not reachable by ≤1 removal + 2 additions.
- Around d7 M=3686: 819,857 outside, degrees 1–43, free=0, 1261 private candidates, 1261 1-for-1 swaps, 4 candidate pairs, **0 compatible** ⇒ 3687 not reachable by ≤1 removal + 2 additions.
- Searches from seeds (status `numerical`, no upper bound): d6 from 1109 — 4,000,000 SA proposals (8 runs) + 60,000 LNS iterations, best feasible stayed 1109, while the verified repo record is **1118**; d7 from 3686 — 190,000 neutral steps + 5,933 cavity trials, 0 improvements; d8 from 12143 — exact exhaustive LNS k=1 all centers, k=2 32,793/34,595 support pairs, k=3 70,961/82,307 support triples, plus stochastic walks, 0 improvements.

## 4. Diagnostics on record codes (all inputs exact-verified; Fourier floats)

### 4.1 Fourier / Bohr (`p4-w18` d4–d6, `p4-w19` d7–d8)

| record | max non-DC \|xhat\|/M | 3-consec signed-coset mass | B0 non-DC share | heavy-mode rank |
|---|---:|---:|---:|---|
| d4 108 | 0.684613 | 92.64% | 6.93% | 38 modes, 4/4 |
| d5 367 | 0.674063 | 91.77% | 5.99% | 76 modes, 5/5 |
| d6 1109 | 0.679184 | 88.92% | 3.87% | 46 modes, 6/6 |
| d7 3686 | 0.692482 | 89.28% | 2.046% | 17 modes, 7/7 |
| d7 3670 | 0.774094 | 100.00% | 1.925% | 49 modes, 7/7 |
| d8 12143 | 0.607904 | 83.98% | 1.200% | 19 modes, 8/8 |
| d8 12119 | 0.701608 | 92.57% | 1.232% | 25 modes, 8/8 |
| d8 12111 | 0.672183 | 88.01% | 1.019% | 91 modes at 0.4M, 8/8 |

Map §5 audit: max band 0.65–0.71 reproduces for d4–d7 seeds only (3670 0.774, 12143 0.608); '88–93% in 3 consecutive cosets' reproduces under signed-coset reading (not literal affine residues: 83.31/80.92/66.41% for d4–d6); full rank d/d reproduces at moderate thresholds. **'b=1 share 63.4%→24.2%' is NOT reproduced** under Hamming-weight-1 or tested coset definitions (definition prompt missing; nearby energy share at |hat|≥0.2M is 65.38/49.81/24.38/23.92%).

### 4.2 Exact additive energy and Gowers U3 (`p4-w20`)

| record | M | E_add (exact) | E_add/M³ | E_add/E_add(random) | P (exact) | U3 |
|---|---:|---:|---:|---:|---:|---:|
| d4 108 | 108 | 249,980 | 0.198442 | 3.21086 | 1,944,768 | 0.1247131920 |
| d5 367 | 367 | 6,674,267 | 0.135022 | 4.99275 | 87,734,725 | 0.0758841965 |
| d6 1109 | 1109 | 55,111,833 | 0.040406 | 3.60928 | 609,745,453 | 0.0365468080 |
| d7 3686 | 3686 | 1,871,432,138 | 0.037369 | 7.45368 | 53,205,914,928 | 0.0241491500 |
| d7 3670 | 3670 | 3,338,803,234 | 0.067545 | 13.51873 | — | — |
| d8 12143 | 12143 | 38,051,304,563 | 0.021252 | 9.36025 | — | — |

Identity Σ|hat x|⁴ = 7^d·E_add verified ≤1e−15 relative. Contrast: linear d5 M=343 has E_add=343³=40,353,607, ratio 38.47, P=343⁴, U3=1/7 (phase-coherent); random d5 M=367 ratio 0.99901, U3=0.0509250. Map U3 values 0.407→0.161→0.0273 are not the standard U3 (map E_add/M³=0.704 matches d=1 {0,2,4}); map 13.69× random not exact for staged d7 (7.45× 3686, 13.52× 3670 under vetted baseline).

### 4.3 B0 leakage and S3 phase coherence (`p4-w21`)

B0 non-DC share: d4 6.9286%, d5 5.9929%, d6 3.8689%, d7 3686 2.0461%, d7 3670 1.9250% (incl. DC: 11.1151/8.0457/4.7750/2.4845/2.3621%). Suppression vs (5/7)^d: 3.757×, 3.103×, 3.433×, 4.636×, 4.928×. S3 efficiency S3_tot/S3_abs: 0.351807, 0.240658, 0.110718, 0.094714 (10.558× surplus), 0.186239 (5.369×). Exact identity Re S3_tot = N²M for every 0-1 indicator. Map's 1.75–2.05% band holds only for d=7; claimed eff 0.1003 was not reproduced (0.094714 under explicit definition; original exp122/exp123 files absent). Universality killed: linear d5 M=343 has exact phase efficiency 1.0 and B0 exclDC 12.5% (d7 linear 7.0175%).

## 5. Structural-claim verdict ledger (`p4-w23` + pod synthesis)

| id | candidate universal claim | verdict | clean counterexample / evidence |
|---|---|---|---|
| P1 | Large independent sets have full F7-rank d/d of heavy b=1 modes | REFUTED as universal (survives for records only) | linear d5 M=343 rank 2/5 (93.46% of record); linear d7 M=2401 rank 3/7 (65.14%); periodic d8 M=10976 rank <=6/8; d8 10633 rank 6/8 |
| P2 | b=1 Parseval share lies in observed band / decreases monotonically with d | REFUTED as universal; map number not reproduced under tested definitions (definition ambiguity) | linear d5 M=343 b=1 share=0.5; records standard-basis b1 ~0.1-1% |
| P3 | 88-93% heavy mass in 3 consecutive cosets | under-specified; reproduces for d4-d7 seeds under signed-coset reading (92.64/91.77/88.92%) but not literal affine residues (83.31/80.92/66.41%); not universal | linear/periodic codes concentrate on a subspace |
| P4 | max|xhat| in [0.65,0.71] for record-like codes | REFUTED as universal; record-specific (d7 3670 0.774, d8 12143 0.608) | flat codes max/M 0.348 (d4 M=103), 0.272 (d5 314), 0.152 (d6 942), 0.149 (d7 2746); linear codes max/M=1.0 |
| P5 | B0 mass in 1.75-2.05% across d=4..7 | REFUTED across d=4..6 under explicit definition (6.93/5.99/3.87%); record-specific d=7; linear d5 12.5% | p4-w21 measurements |
| P6 | Additive energy ratios monotone / universal growth | REFUTED as universal | linear d5 M=343: E_add=M^3, ratio 38.47; random d5 M=367 ratio 0.999; w20 data non-monotone across records |
| P7 | S3 phase coherence ~100% / eff ~0.1003 | under-specified normalization; proxy eff 0.094714 for 3686 (10.558x surplus); NOT universal | linear codes eff=1.0 exactly; d4 0.3518, d6 0.1107 |
| P8 | All large independent sets are Bohr-structured (inverse theorem) | OPEN conjecture; flat-spectrum witnesses show large non-Bohr sets at 74.5-95.4% of record sizes (max/M 0.15-0.35) | p4-w12 flat codes |
| P9 | Balanced / positive 1D slices | REFUTED as universal | embedded d7 3686 in d8: 6 empty 1D slices; d6 1109 actual record has slice ratio 44.875; d8 unequal stacks 7356/8465 |
| P10 | Records have trivial translation stabilizer / are product-like | partly refuted: d8 10633 has period H of order 49 (217 cosets); new periodic witnesses up to M=10976; 3670/12111 are pure products; 3686/12143 not products | p4-w11 periodic codes; p4-w07 provenance |
| P11 | Large sets cannot be flat-spectrum | OPEN conjecture; flat witnesses up to 74.5% of record size (p4-w12) and linear codes flat on support | flat d7 M=2746 |
| P12 | Full affine rank | REFUTED as universal (embedded d7 in d8 has affine rank 7/8) | p4-w23 witnesses |

## 6. Roster — all 24 pod members and exact artifact paths

Root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/` (below paths relative to it).

| member | directory | status | key deliverable |
|---|---|---|---|
| `pod4-witness` (lead) | `p4-lead/` | computer-assisted (exact arithmetic) | verified record suite (15 files incl. d6 1118), 12143 reproducibility, 6 linear rank-deficient witnesses |
| `p4-w01` | `p4-w01/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w02` | `p4-w02/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w03` | `p4-w03/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w04` | `p4-w04/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w05` | `p4-w05/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w06` | `p4-w06/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w07` | `p4-w07/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w08` | `p4-w08/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w09` | `p4-w09/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w10` | `p4-w10/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w11` | `p4-w11/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w12` | `p4-w12/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w13` | `p4-w13/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w14` | `p4-w14/` | numerical | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w15` | `p4-w15/` | numerical | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w16` | `p4-w16/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w17` | `p4-w17/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w18` | `p4-w18/` | numerical | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w19` | `p4-w19/` | numerical | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w20` | `p4-w20/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w21` | `p4-w21/` | numerical | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w22` | `p4-w22/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |
| `p4-w23` | `p4-w23/` | computer-assisted (exact arithmetic) | `submission.json`, `script.py`, `output.json`/`captured_output.txt`, `README.md`, witnesses |

Per-member directories: `p4-lead/`, `p4-w01/`, `p4-w02/`, `p4-w03/`, `p4-w04/`, `p4-w05/`, `p4-w06/`, `p4-w07/`, `p4-w08/`, `p4-w09/`, `p4-w10/`, `p4-w11/`, `p4-w12/`, `p4-w13/`, `p4-w14/`, `p4-w15/`, `p4-w16/`, `p4-w17/`, `p4-w18/`, `p4-w19/`, `p4-w20/`, `p4-w21/`, `p4-w22/`, `p4-w23/`.
Aggregate machine-readable report: `POD_REPORT.json`; roster plan: `ROSTER.json`; worker rules: `POD_WORKER_GUIDE.md`; staged inputs/provenance: `data/` and `common/README_DATA.md`.

## 7. Caveats, definition ambiguities, blockers

- No asymptotic upper bound is claimed anywhere; all results are finite exact witnesses/diagnostics or numerical negatives.
- No candidate was entered into the gate: all submission.json have is_candidate=false, gate_passed=false.
- d=6 brief prose is stale: exact M=1118 witnesses exist and verify; 1118^(1/6)=3.2216149645731527.
- d=8 M=12127 is prose/metadata only in this checkout (no explicit coordinates; external /mnt/nvme2tb unavailable); unverified and superseded by 12143.
- Map B1-share 63.4%->24.2%, S3 eff 0.1003, and B0 band 1.75-2.05% across d=4..7 were not reproduced under natural explicit definitions; flagged as definition ambiguities (p4-w18/w19/w21).
- results/best_d8_h49_cosets.txt stores stale 215-coset baseline M=10535; final 217-coset M=10633 lives in checks/d8_M10633.txt (p4-w05).
- Local-search negatives (p4-w13/w14/w15) and local obstruction counts (p4-w17) are not global optimality or upper bounds.
- Random-baseline ratios for additive energy differ slightly between w20 (vetted exact Fraction formula) and w23 (alternative baseline); exact E_add values agree.

**Blockers:** none. All 24 members delivered runnable artifacts; all claimed witnesses have standalone exact verifiers and captured outputs.

