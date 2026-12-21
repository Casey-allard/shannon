# p4_w13 — `d=8` `|H|=49` / `|H|=7` Full-Support Coset-Quotient Exploration

## Summary

Explored valid full-support linear-quotient independent sets $I = \pi^{-1}(C) \subseteq \mathbb{Z}_7^8$ for both $|H|=49$ ($|Q|=7^6=117{,}649$ cosets) and $|H|=7$ ($|Q|=7^7=823{,}543$ cosets) using exact classification, greedy initialization, and 8-thread multi-start simulated annealing (`h_quotient_engine.cpp`), with independent vectorized all-pairs zero-conflict verification in $\mathbb{Z}_7^8$ (`script.py`).

### Key Comparison vs. Archived Benchmarks

| Witness / Benchmark | $|H|$ | Full Support? | `nproj` | $\deg(Q(H))$ | Cosets $K$ | $M = |H|\cdot K$ | $M^{1/8}$ | $\Delta$ vs `10,633` | $\Delta$ vs `12,119` |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Archived `d8_M10633.txt`** (re-verified) | 49 | **No** (`{1,3,5,7}`) | 2* | 3320 | 217 | 10,633 | 3.186632 | 0 | -1,486 |
| **New `decomp_4p4_2223_2223`** (warm `15×15`+SA) | 49 | **Yes** | 2 | 5328 | **225** | **11,025** | **3.201086** | **+392** | -1,094 |
| New `decomp_4p4_2223_2223` (cold greedy+SA, 4s) | 49 | **Yes** | 2 | 5328 | 220 | 10,780 | 3.192106 | +147 | -1,339 |
| New `decomp_4p4_2223_1233` (warm `15×15`+SA) | 49 | **Yes** | 2 | 5912 | **225** | **11,025** | **3.201086** | **+392** | -1,094 |
| New `irred_4_2_1_1_nproj4` (cold SA, 5s) | 49 | **Yes** | 4 | 6110 | 212 | 10,388 | 3.177361 | -245 | -1,731 |
| New `irred_4_2_2_nproj4` (cold SA, 4s) | 49 | **Yes** | 4 | 5916 | 207 | 10,143 | 3.167895 | -490 | -1,976 |
| New `irred_reed_solomon_nproj8` (cold SA, 4s) | 49 | **Yes** | 8 | 6368 | 204 | 9,996 | 3.162120 | -637 | -2,123 |
| New `irred_3_3_2_nproj4` (cold SA, 4s) | 49 | **Yes** | 4 | 5880 | 194 | 9,506 | 3.142315 | -1,127 | -2,613 |
| New `decomp_5p3_11112_112` (cold SA, 3s) | 49 | **Yes** | 2 | 5220 | 197 | 9,653 | 3.148348 | -980 | -2,466 |
| New `decomp_6p2_111112_12` (cold SA, 3s) | 49 | **Yes** | 2 | 4878 | 148 | 7,252 | 3.037786 | -3,381 | -4,867 |
| New `irred_fs_deg4878_p3` (cold SA, 3s) | 49 | **Yes** | 3 | 4878 | 146 | 7,154 | 3.032624 | -3,479 | -4,965 |
| New `h7_fs_min_deg_7_1_0` (`[2,2,2,2,2,2,2,3]`) | 7 | **Yes** | — | 6432 | **1,152** | **8,064** | 3.078356 | -2,569 | -4,055 |
| New `h7_fs_6_2_0` / `h7_fs_5_3_0` | 7 | **Yes** | — | 6496 / 6528 | 1,131 | 7,917 | 3.071285 | -2,716 | -4,202 |
| New `h7_fs_chiral_2_3_3` (`[1,1,2,2,2,3,3,3]`) | 7 | **Yes** | — | 6560 | 1,123 | 7,861 | 3.068561 | -2,772 | -4,258 |
| `Pow8Lower.lean` (pure-kernel non-quotient) | — | — | — | — | — | 12,119 | 3.239167 | +1,486 | 0 |
| `Stage21Records.lean` | — | — | — | — | — | 12,143 | 3.239968 | +1,510 | +24 |
| Asymptotic threshold `3.2588400662^8` | — | — | — | — | — | 12,720.51 | 3.258840 | +2,088 | +602 |

*(The archived `M=10,633` generators `v1=[0,6,0,6,0,2,0,6]`, `v2=[0,6,0,5,0,1,0,1]` vanish identically on coordinates `{0,2,4,6}` — it is a 4D `|H|=49` quotient tensored with $\mathbb{Z}_7^4$, with exact $3321 = 41 \cdot 81$.)*

## What Is Proved vs. Computer-Assisted vs. Numerical vs. Killed

- **Proved / computer-assisted (exact arithmetic):**
  - Complete classification of all **14** $B_8 \times \mathbb{F}_7^\times$ isomorphism classes of full-support $|H|=7$ subgroups in $\mathbb{Z}_7^8$ with exact degree formula $\deg(Q) = 6560 - 2^{n_1}$ (when one cyclic profile coordinate is $0$) and $6560$ otherwise — verified `14/14` directly by projecting $B_1 \setminus \{0\}$.
  - All exported witnesses (`best_h49_witness.txt` `M=11,025`, `witness_decomp_4p4_2223_1233.txt` `M=11,025`, `best_h49_irred_witness.txt` `M=10,388`, `witness_irred_fs_deg4878_p3.txt` `M=7,154`, `best_h7_witness.txt` `M=8,064`) and the archived `d8_M10633.txt` (`M=10,633`) passed independent exact NumPy verification: exact $M = |H|\cdot K$, `H_unique = |H|`, `H ∩ (B_1 \ {0}) = ∅`, full support `[0..7]` on all new witnesses, `0` duplicates, and `0` conflicts across **all** $\binom{M}{2}$ vertex pairs in $\mathbb{Z}_7^8$.
  - `decomp_4p4_2223_2223` (`[2,2,2,3] ⊕ [2,2,2,3]`) strictly beats archived non-full-support `M=10,633` by **+392 vertices (+8 cosets)** (and **+147 vertices** even from cold-start SA without product warm-starting).
- **Numerical / heuristic (not optimality proofs):**
  - The SA maxima reported (`K=225` on `4+4`, `K=212` on `irred_4_2_1_1_nproj4`, `K=1,152` on `h7_fs_min_deg_7_1_0`) are lower bounds on $\alpha(Q(H))$, not certified upper bounds on those quotient graphs.
- **Structural finding & what was killed:**
  - **Minimum quotient degree is the wrong objective for full-support `|H|=49`:** Scanning `600,000` subspaces (`474,074` valid irreducible) showed the minimum degree `4878` (`nproj=3`, sheared `6+2`) embeds a $K_7$ bottleneck on 2 coordinates and collapses to `M=7,154` (`146` cosets), whereas balanced `nproj=4` subspaces with degree `6110` reach `M=10,388` (`212` cosets).
  - **Closed-bucket attestation:** This is a primal witness exploration (`is_candidate: false`, `gate_passed: false`), not an upper-bound functional candidate against Buckets 1–28. Closest map buckets are Bucket 1 (primal packing), Bucket 18 (Bohr dichotomy), and Bucket 19 ($2^d$ hole counting). No tested linear quotient approaches `Pow8Lower.lean` (`M=12,119`) or the asymptotic threshold (`12,721`).

## Reproducibility

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Compiles `h_quotient_engine.cpp` into a temporary directory (deleted immediately on exit, zero stray binaries), runs all searches, independently verifies every exported witness and `d8_M10633.txt` across all pairs in $\mathbb{Z}_7^8$, and writes `output.json` (~77s on 8 CPU cores).
