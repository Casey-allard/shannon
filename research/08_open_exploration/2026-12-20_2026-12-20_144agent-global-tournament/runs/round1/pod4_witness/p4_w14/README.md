# p4_w14 — d=8 Non-Product Nonlinear Bohr-Shell Construction

## Summary
Built and independently verified **strictly non-product, maximal independent sets** on $C_7^{\boxtimes 8}$ ($\mathbb{Z}_7^8$, $N = 7^8 = 5{,}764{,}801$ vertices) directly from **Bohr-slice / nonlinear Bohr-shell hyperplane layering + tabu + 1-for-2 ejection chains + ILS** — with **zero product code seeds** (`d5_367`, `d3_33`, `d4_108`, and `Pow8Lower.lean` are never loaded as seeds).

Best non-product witness (`witness_d8_bohr.txt`, `a53_shear_05m1_d13752_ils`):
- **Size:** `M = 11,631`, **`M^(1/8) = 3.22256831`** (`0` duplicates, `0` conflicts, `0` uncovered of `5,764,801`).
- **Non-productness:** `0 / 127` nontrivial coordinate bipartitions factor as $A \times B$ (closest split `10,856 × 7 = 75,992`, `6.53×` larger than `M`).
- **Benchmarking vs `12,119` and $d=8$ baselines:**
  - `Pow8Lower.lean` (`12,119`, `3.239167`): **`-488` (`95.97%`)** — does **not** beat `12,119`.
  - `33 × 367` (`12,111`, `3.238900`): `-480` (`96.04%`).
  - `108 × 108` (`11,664`, `3.223710`): `-33` (`99.72%`).
  - `10 × 1,109` (`11,090`, `3.203294`): **`+541` (`104.88%`)**.
  - `3 × 3,686` (`11,058`, `3.202138`): **`+573` (`105.18%`)**.
  - `33 × 33 × 10` (`10,890`, `3.196160`): **`+741` (`106.80%`)**.
  - Archived `|H|=49` (`10,633`, `3.186632`): **`+998` (`109.39%`)**.
  - `witness_chiral_d8` (`10,290`, `3.173598`): **`+1,341` (`113.03%`)**.
  - Unstructured greedy+tabu baseline (`7,385`, `3.044695`): **`+4,246` (`157.50%`)**.

Best pure irreducible circulant witness (`witness_d8_circ_bohr.txt`, `circ_311000m1m1_d22581`):
- **Size:** `M = 8,154`, **`M^(1/8) = 3.08262956`** (`0` duplicates, `0` conflicts, `0` uncovered, `0 / 127` product splits).

## Controlled Construction Comparison (`bohr_d8_builder.cpp` & `bohr_d8_builder_v2.cpp`)

| Construction | `mask_size` | Greedy | Shell Tabu | Full Release | Final `M` | `M^(1/8)` | Notes |
|---|---:|---:|---:|---:|---:|---:|---|
| `unstructured_baseline` | 5,764,801 | 6,750 | — | 6,750 | 7,385 | 3.044695 | Zero Bohr prior |
| `bohr_box_circ_311` | 65,536 | 6,675 | 6,675 | 6,675 | 7,559 | 3.053571 | `|det(A)| = 6,675` cap |
| `bohr_box_circ_3m11` | 65,536 | 6,675 | 6,675 | 6,675 | 7,793 | 3.065230 | `|det(A)| = 6,675` cap |
| `bohr_nl_shell_311` | 514,642 | 6,675 | 6,697 | 6,697 | 7,973 | 3.073992 | NL shell beats box `+414` |
| `bohr_nl_shell_3m11` | 514,642 | 6,675 | 6,753 | 6,753 | 7,726 | 3.061924 | `g=(3,-1,1,0,0,0,0,0)` |
| `bohr_nl_shell_3m1m101` | 514,642 | 6,586 | 7,028 | 7,030 | 7,490 | 3.050073 | `|det(A)| = 7,072` |
| `circ_3m1m100111_d24480` | 501,066 | 5,506 | 6,915 | 6,948 | 7,640 | 3.057642 | High-det circulant, `bad2=266` |
| `circ_3m1010011_d22035` | 501,066 | 5,833 | 7,198 | 7,220 | 7,654 | 3.058342 | High-det circulant, `bad2=302` |
| `circ_3m11000m11_d22581` | 501,066 | 6,757 | 7,899 | 7,903 | 8,086 | 3.079404 | High-det circulant, `bad2=212` |
| **`circ_311000m1m1_d22581`** | 501,066 | 6,826 | 7,972 | 7,977 | **8,154** | **3.082630** | Best pure circulant |
| `bohr_nl_shell_53_sheared1_ils` | 501,066 | 8,463 | 9,303 | 9,304 | 9,752 | 3.152367 | Heavy 6-entry shear + ILS |
| `a53_nl_rand_order` | 400,977 | 6,514 | 9,654 | 9,662 | 10,161 | 3.168597 | Random order ablation |
| `a53_shear_16_61_d14842` | 537,321 | 9,705 | 10,445 | 10,445 | 10,558 | 3.183814 | 2-entry shear (`bad2=68`) |
| `a53_nl_layered_strict` | 400,977 | 9,645 | 10,581 | 10,581 | 10,709 | 3.189471 | Strict coset layering |
| `a53_nl_tight_shell` | 246,948 | 10,616 | 11,244 | 11,244 | 11,346 | 3.212590 | Tighter threshold `0.44` |
| `a53_nl_pure_cos` | 361,984 | 10,715 | 11,325 | 11,325 | 11,392 | 3.214216 | Pure cosine (`beta=gamma=0`) |
| `a53_nl_exact_center` | 541,615 | 10,560 | 11,425 | 11,425 | 11,494 | 3.217799 | Unsheared frame + NL shell |
| `a53_shear_05m1_d13752` | 537,321 | 10,545 | 11,374 | 11,374 | 11,498 | 3.217939 | Single shear `A[0,5]=-1` |
| **`a53_shear_05m1_d13752_ils`** | 537,321 | 11,498 | — | 11,498 | **11,631** | **3.222568** | **Winner** (24-round ILS) |

Key structural mechanism uncovered:
- Every sparse `b1_pure` circulant frame `g=(3,±1,1,0,0,0,0,0)` has real `|det(A)| = 6,675`, matching the exact greedy plateau (`6,675`). Higher-`|det|` circulants (`22,035–24,480`) lift the final size to `8,154` but incur higher `bad2 = 212–302`.
- The sparse-sheared irreducible `A5+A3` frame with `A[0,5]=-1` keeps `|det(A)| = 13,752`, `bad1 = 0`, **`bad2 = 12`**, and nonlinear shell coupling `β=0.10, γ=0.08` (`cos(2π(y_k−y_{k+1})/7)` + `sin(2π y_k y_{k+1}/7)`). Its sheared mode `[1, 1, 0, 1, -3, -1, 0, 0]` survives all 24 ILS rounds at `|F| = 0.666808`.

## Exact $7^8$-Point FFT Fourier & Chirality Profile (`output.json`)

| Metric | `witness_d8_bohr.txt` (`M=11,631`) | `witness_d8_circ_bohr.txt` (`M=8,154`) |
|---|---:|---:|
| Parseval error | `5.68e-14` | `1.14e-13` |
| Closed-nb quad form (`== M`) | `11631.0` | `8154.0` |
| Diff-table edge sum (`== 0`) | `0` | `0` |
| `b34` share `b0 / b1 / b2 / b3` | `2.3% / 18.7% / 38.9% / 24.8%` | `4.6% / 22.7% / 31.0% / 25.1%` |
| `b_even / b_odd` | `53.17% / 46.83%` | `48.37% / 51.63%` |
| `effMult(1D+2D)` / `maxF(1D+2D)` | `2.5638 / 0.4387` | `1.1162 / 0.0341` |
| `max |F|` (`max pure-b1`) | `0.716671` (`0.716671`) | `0.6080` (`0.6080`) |
| Heavy rank (`|F|>0.4` / `b1_pure>0.2`) | `8/8` (122) / `8/8` (16) | `8/8` (32) / `8/8` (16) |
| `E_add / (M^4 / N)` (vs random) | `16.48×` (`15.81×` full) | `6.82×` (`6.28×` full) |
| `E_add / M^3` | `0.033246` | `0.00964` |
| `|S ∩ (-S)|` (`t = 0`) | **`0` (`0.00%`)** | **`0` (`0.00%`)** |
| `max_t |S ∩ (t - S)|` | `5,156` (`44.33%`) | `1,516` (`18.59%`) |
| `max_{t≠0} |S ∩ (t + S)|` | `5,260` (`45.22%`) | `1,111` (`13.63%`) |

Diagnostic link to `d=4..7` record codes (extending Bucket 18 / `exp111` to `d=8`):
- `b1` Parseval share continues shifting smoothly into `b2, b3`: `d=4 (63.7%) → d=5 (53.3%) → d=6 (38.7%) → d=7 (24.2%) → d=8 (18.7%)`.
- Full $\mathbb{F}_7$-rank `8/8` pure-`b1` heavy modes persist (`max|F| = 0.7167`, `83.5–89.1%` in 3 consecutive cosets, `96.7–99.7%` in 4 consecutive cosets).

## What Is Proved vs Numerical vs Killed
- **Computer-assisted (exact arithmetic):** Exact independence (`0` duplicates, `0` conflicts, `diff_table_edge_sum = 0`), exact discrete maximality (`0` uncovered of `5,764,801`), and exact non-productness (`0 / 127` bipartitions) of both `witness_d8_bohr.txt` (`M = 11,631`) and `witness_d8_circ_bohr.txt` (`M = 8,154`), plus exact `7^8`-point FFT profiles (Parseval error `<= 1.14e-13`).
- **Numerical / heuristic:** Greedy + tabu + ILS search trajectories; `M = 11,631` was still climbing on round 7 of 24 and is **not** claimed optimal for the `a53_shear_05m1_d13752` shell.
- **Killed / negative:**
  - Pure `nnz=3` circulant Bohr boxes (`g=(3,±1,1,0,0,0,0,0)`) saturate near `|det(A)| = 6,675` (`7,559–7,973` after full-torus release).
  - Heavy multi-entry cross-block shear (`bohr_nl_shell_53_sheared1`, `9,752`) and 2-entry shear (`a53_shear_16_61_d14842`, `10,558`) degrade `bad2` (`12 → 68`) and lose `~1,000–1,900` vertices vs single-entry shear (`11,631`).
  - Did **not** beat `Pow8Lower.lean` (`12,119`) from zero product seed (`-488`).
  - Closest obstruction buckets: **Bucket 18** (`Multi-Mode Bohr-Set Dichotomy`) and **Bucket 17**. This is a Pod 4 witness/diagnostic construction, not a Species-1/2 upper-bound candidate (`is_candidate: false`).

## Reproduction
```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w14"
clang++ -O3 -std=c++17 -Wall -Wextra "$DIR/bohr_d8_builder_v2.cpp" -o "$DIR/bohr_d8_builder_v2"
CUDA_VISIBLE_DEVICES="" "$DIR/bohr_d8_builder_v2" "$DIR" > "$DIR/builder_v2_results.json"
rm -f "$DIR/bohr_d8_builder_v2"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$DIR/script.py"
```
