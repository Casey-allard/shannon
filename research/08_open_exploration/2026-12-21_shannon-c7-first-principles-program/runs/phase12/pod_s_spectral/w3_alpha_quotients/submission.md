# W3 Phase-12 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-105, tree-6be26c8968d658d3). **Scope:** only `runs/phase12/pod_s_spectral/w3_alpha_quotients/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Heavy MILP stopped at wrap.

## 0. Theta-count resolution / six reps

Accepted lead/w1/w5 resolution: **six theta-tight reps** (0112,0123,1112,1113,1122,1123), θ=θ(C7)^4/7=17.307456172184565; non-tight 0012 θ=11.006915699, 0113 θ=16.576864043; five theta'-tight excluding0112. We did not recompute theta; our six alpha graphs match. The sixth **(0,1,1,2)** was missing from our original five and is now built/searched.

## 1. Graphs (verified)

\(Q_H=\mathrm{Cay}(\mathbb F_7^4/H,S)\), \(S=\pi(D_4\setminus\{0\})\), \(D_4=\{0,\pm1\}^4\). π not injective → degrees vary; no loops; symmetric; 343 vertices.

| rep h | label | degree | edges | inertia (n+,n−,n0) | distinct eigvals | λmin | Hoffman | ILS α lower | α upper |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| 0,1,1,2 | F_0112 | **68** | 11662 | (115,228,0) | 47 | -19.444568 | 76.27 | **14** | 17 |
| 0,1,2,3 | A_0123 | **80** | 13720 | (117,226,0) | 32 | -22.652319 | 75.69 | **14** | 17 |
| 1,1,1,2 | B_1112 | **72** | 12348 | (123,220,0) | 35 | -14.750627 | 58.32 | **15** | 17 |
| 1,1,1,3 | C_1113 | **78** | 13377 | (129,214,0) | 41 | -15.415502 | 56.60 | **15** | 17 |
| 1,1,2,2 | D_1122 | **76** | 13034 | (119,224,0) | 50 | -13.948690 | 53.19 | **14** | 17 |
| 1,1,2,3 | E_1123 | **80** | 13720 | (113,230,0) | 32 | -17.217440 | 60.75 | **15** | 17 |

Spectra/inertia corrected via eigvalsh of simple adjacency (early dual-product formula invalid for non-injective π). Hoffman/inertia weak; θ gives only α≤17.

## 2. Alpha results

- **Certified explicit independent sets:** A14, B15, C15, D14, E15, **F14**. Greedy gave13–14; ILS (remove1–3/refill) found15 in B,C,E; F ILS14. No independent set ≥16 found. All saved/verified (A[ix(ix)] max0).
- **Upper:** α≤⌊θ⌋=17 all six. No exact α certified.
- **MILP HiGHS 60s:** A_0123 time-limit status1 incumbent14 dual bound19 gap.3571 (support14 verified); B_1112 time-limit incumbent15 dual bound19 gap.2667 (support15 verified). C,D,E not completed before wrap; F not run. No optimal-status certificate; rigorous bounds are [14,17] A,D,E,F and [15,17] B,C.
- Clique ω, α(complement), exact chromatic/fractional clique cover not computed. Vertex-transitive formulas: χ_f=343/α∈[343/17=20.176,343/L]; fractional clique cover=343/ω; ordinary χ≥⌈343/17⌉=21. Exact open. Exploratory greedy clique search incomplete/omitted.

## 3. Structure

Normal Cayley on F7^4/H≅F7^3, order343, vertex-transitive; six line-orbit reps. Degrees68/72/76/78/80, edges11662–13720, full rank inertia; distinct eigenvalue counts47/32/35/41/50/32 (spectral adjacency algebra dimension). Full S-orbit association-scheme rank not computed. θ=17.307456 all six; floor17.

## 4. Files

`scripts/01_quotients.py` → `outputs/01_quotients.json` + `outputs/A_<name>.npy` (five reps; dual-eig routine caveat noted; JSON inertia corrected). `scripts/02_alpha_milp.py` → `outputs/02_alpha_milp.json` + `ind_*_milp.npy`. `scripts/03_sixth_rep.py` → `outputs/03_sixth_rep.json` + `outputs/A_F_0112.npy`. `outputs/ind_*_ils.npy`, `ind_*_greedy.npy`. `outputs/04_summary.json`. `README.md`, `submission.md`.

## 5. Verdict / gaps

**Verified:** six theta-tight quotient graphs, correct degrees68–80, spectra/inertia, explicit α lower14/15, α≤17, A/B MILP incumbents/time limit. **Open:** exact α (16/17 not ruled out; no optimal MILP); clique number, chromatic/fractional clique cover exact; α(complement), full association-scheme rank. No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
