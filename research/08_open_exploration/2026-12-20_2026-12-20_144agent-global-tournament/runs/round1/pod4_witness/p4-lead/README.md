# Pod 4 lead — verified record suite and 12143 materialization

**Agent:** `pod4-witness` (Pod 4 lead). **Status:** computer-assisted (exact arithmetic).
**Verdict:** all 13 staged high-d witness coordinate files pass an exact integer
zero-conflict / uniqueness / range verifier. No asymptotic upper bound is claimed.

## Exact verified records (standalone verifier `script.py`, bitmask arithmetic)

| witness | d | M | duplicates | conflicting pairs | rate M^(1/d) |
|---|---:|---:|---:|---:|---:|
| `seed_d4_108.txt` | 4 | 108 | 0 | 0 | 3.223709795471 |
| `seed_d5_367.txt` | 5 | 367 | 0 | 0 | 3.257865966784 |
| `seed_d6_1109.txt` | 6 | 1109 | 0 | 0 | 3.217278013254 |
| `d6_stage25_1118.txt` | 6 | **1118** | 0 | 0 | **3.221614964573** |
| `d6_stage25_1118_cycle2.txt` | 6 | **1118** | 0 | 0 | **3.221614964573** |
| `seed_d7_3686.txt` | 7 | 3686 | 0 | 0 | 3.232272032089 |
| `d7_WIT_STRIKE3_3670_coords.txt` | 7 | 3670 | 0 | 0 | 3.230263938885 |
| `d8_stage21_12143.txt` | 8 | 12143 | 0 | 0 | 3.239968212767 |
| `d8_venn_12119.txt` | 8 | 12119 | 0 | 0 | 3.239167066444 |
| `d8_WIT_STRIKE3_12111_coords.txt` | 8 | 12111 | 0 | 0 | 3.238899709160 |
| `d8_quotient_10633.txt` | 8 | 10633 | 0 | 0 | 3.186632467738 |
| `d8_chiral_10290.txt` | 8 | 10290 | 0 | 0 | 3.173598058981 |
| `d8_top5404_9996.txt` | 8 | 9996 | 0 | 0 | 3.162119518609 |
| `d8_func_9009.txt` | 8 | 9009 | 0 | 0 | 3.121293251366 |
| `d8_func_probe_8060.txt` | 8 | 8060 | 0 | 0 | 3.078164889863 |

All pair counts are exact (`M(M-1)/2` pairs tested by the bitmask identity:
for each vertex u, `AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])` minus self must be empty).

## d=8 M=12143 materialization

`materialize_d8_12143.py` parses the read-only baseR5 tries (`tB5,tPH5,tXV5,tX05,tXH5,tPV5`)
from `ShannonC7/TandonDataLower.lean` (fiber sizes `[359,8,341,26,8]`) and lifts the
70-vertex independent set of the Stage21C1 catalyst JSON (`.../witness_wa_c1_c5_c7_d3_pow8_12143.json`,
h-counts `[28,5,10,22,5]`) via tau(h)=2h mod 5 into 12,143 base-7 8-tuples.
`script.py` reproduces the staged body byte-for-byte (`match_staged_body: true`).

## Reproduce
```
cd <campaign>/runs/round1/pod4_witness
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error p4-lead/script.py > p4-lead/output.json
```
Data provenance: see `../common/README_DATA.md` and `../data/`. No source repository file was modified.

## Bonus structural counterexamples: rank-deficient linear subgroup codes

`structural_probe.py` (exact zero-conflict verification + numeric DFT support cross-check)
finds linear subspaces H≤F7^d with H∩{−1,0,1}^d={0} at d=4..8. Their indicators are
independent sets whose Fourier transform is **flat on the annihilator H^⊥** (support
size 7^{d−k}, F7-rank d−k < d, all nonzero coefficients = 7^k unnormalized) —
refuting universal "full heavy-mode F7-rank / Bohr-structured" claims for large sets.

| d | k=dim H | M=7^k | rate | ratio M/record_d | Fourier support rank |
|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 49 | 2.645751311065 | 0.453704 | 2/4 |
| 5 | 3 | 343 | 3.214095849716 | 0.934605 | 2/5 |
| 6 | 3 | 343 | 2.645751311065 | 0.309288 | 3/6 |
| 7 | 3 | 343 | 2.302421723940 | 0.093055 | 4/7 |
| 7 | 4 | 2401 | 3.040277081829 | 0.651384 | 3/7 |
| 8 | 4 | 2401 | 2.645751311065 | 0.197727 | 4/8 |

All have exact `zero_conflicts = 0`; DFT cross-check: observed support count equals
7^{d−k} exactly, support magnitude relative deviation ≤ 3.4e−16, off-support ≤ 4.6e−13.
Generators and coordinate files are in `witnesses/linear_d*_M*.txt`,
`structural_probe_output.json`, output log `structural_probe_stdout.txt`.
The d=5 M=343 (93.5% of the M=367 record) has Fourier support rank only 2 of 5.


## IMPORTANT d=6 record correction (verified against repo, not the brief prose)

The brief/map quote the d=6 record as M=1109, but the repository contains exact
d=6 independent sets of size **1118** (two distinct sets, intersection 718, union 1518):
`research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`
and `d6_cycle2_champion.json` (also `d6_sprint25_champion.json` `.vertices` equals the
chiral set; `d6_cycle2_champion.json` top-level `.vertices` is the second set).
Both were staged as `data/d6_stage25_1118.txt` and `data/d6_stage25_1118_cycle2.txt`,
and independently verified by the lead exact bitmask verifier (1118 unique, 0 conflicts,
rate 1118^(1/6)=3.2216149645731527) and by worker p4-w02 (plus lower verified d6 sets
1117, 1116, 1114, 1113, 1110). All d=6 "1109 record" language in the brief is stale.
