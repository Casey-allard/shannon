# Pod S / W3 Phase 12 — independence number of the six theta-tight m=4 quotients

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-105, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase12/pod_s_spectral/w3_alpha_quotients/` only |
| status | phase-12 complete; **six theta-tight reps covered**; best certified α lower bounds **14/15**; α≤floor17; **no exact α certified**; MILP A/B time-limited |

## 0. Theta-count resolution and six reps

Lead/w1/w5 resolved the theta count: **six theta-tight reps** for m=4 independent lines:
\[
(0,1,1,2),\ (0,1,2,3),\ (1,1,1,2),\ (1,1,1,3),\ (1,1,2,2),\ (1,1,2,3),
\]
all with \(\vartheta(Q_H)=\vartheta(C_7)^4/7=17.307456172184565\). Non-tight: \((0,0,1,2)\) theta=11.006915699, \((0,1,1,3)\) theta=16.576864043. Five are theta'-tight (excluding (0,1,1,2)). We did not independently recompute theta; we accept this resolution from w1/w5/lead. Our alpha work originally covered five; the missing sixth **(0,1,1,2)** was added here (graph built, degree68, ILS lower14).

## 1. Graph construction and verification (all six)

\(Q_H=\mathrm{Cay}(\mathbb F_7^4/H,S)\), \(H=\langle h\rangle\), \(D_4=\{0,\pm1\}^4\), \(S=\{\pi(d):d\in D_4\setminus\{0\}\}\) with \(\pi\) canonical coset map (lex-min rep). Since \(\pi\) is **not injective**, degrees vary (verified); no loops since \(H\cap D_4=\{0\}\); adjacency symmetric; 343 vertices each.

| label | rep h | degree | edges | inertia (n+,n-,n0) | distinct eigenvalues | λmin | Hoffman | ILS α lower | α upper |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| F_0112 | (0,1,1,2) | **68** | 11662 | (115,228,0) | 47 | -19.444568 | 76.27 | **14** | 17 |
| A_0123 | (0,1,2,3) | **80** | 13720 | (117,226,0) | 32 | -22.652319 | 75.69 | **14** | 17 |
| B_1112 | (1,1,1,2) | **72** | 12348 | (123,220,0) | 35 | -14.750627 | 58.32 | **15** | 17 |
| C_1113 | (1,1,1,3) | **78** | 13377 | (129,214,0) | 41 | -15.415502 | 56.60 | **15** | 17 |
| D_1122 | (1,1,2,2) | **76** | 13034 | (119,224,0) | 50 | -13.948690 | 53.19 | **14** | 17 |
| E_1123 | (1,1,2,3) | **80** | 13720 | (113,230,0) | 32 | -17.217440 | 60.75 | **15** | 17 |

All spectral data from `eigvalsh` of the simple adjacency matrix (early dual-product formula was invalid for non-injective π and was corrected). Hoffman and inertia/Cvetković bounds (≥53 and ≥105–129) are far above θ; theta gives only α≤17.

## 2. Independence results

* **Certified lower witnesses (explicit, verified independent, saved):**
  A=14, B=15, C=15, D=14, E=15, F=14. Greedy alone gave13–14; iterated local search (random greedy + remove1–3/refill) found the listed 15s in B,C,E; F ILS quickly found14. No independent set ≥16 found.
* **Upper:** α≤⌊θ⌋=17 for all six (since vertex-transitive θ=17.307456172...). No exact α certified.
* **MILP (HiGHS via scipy, 60 s/repl):** A_0123: time-limit status1, incumbent **14**, dual bound19, gap.3571; B_1112: time-limit, incumbent **15**, dual bound19, gap.2667. Both supports verified independent. C,D,E not completed (job stopped at wrap); F not run. Thus no optimal-status α certificate; rigorous bounds are ILS lower and θ-floor upper17.
* **Clique/chromatic:** clique number ω and α(complement) not computed exactly; no certified clique upper. For vertex-transitive G, χ_f(G)=343/α(G), fractional clique cover =343/ω(G); with α∈[L,17]: χ_f∈[343/17=20.176,343/L] (e.g. L14 ⇒≤24.5, L15 ⇒≤22.867). Ordinary chromatic χ≥⌈343/17⌉=21. Exact values open. (Exploratory greedy clique search was not completed/verified for all six and is omitted.)

## 3. Structure

* Each graph is a normal Cayley graph on \(\mathbb F_7^4/H\cong\mathbb F_7^3\) (order343), vertex-transitive; 6 reps correspond to line orbits under signed coordinate permutations.
* Degrees: 68,80,72,78,76,80; edge counts11662–13720. Inertia computed above; full rank (n0=0) all six.
* Distinct eigenvalues counts (spectral/adjacency algebra dimension): 32,35,41,50,32,47. Full S-orbit association-scheme rank under the stabilizer/aut group not computed.
* θ=17.30745617218 for all six; floor17. α upper17 remains far from lower14/15; closing gap would need exact MILP/branch-and-bound or sharper SDP.

## 4. Files

* `scripts/01_quotients.py` → `outputs/01_quotients.json` + `outputs/A_<name>.npy` (five original reps; **note**: its dual-eigenvalue routine is invalid for non-injective π; corrected inertia/distinct eigenvalues are in the JSON as recomputed via eigvalsh).
* `scripts/02_alpha_milp.py` → `outputs/02_alpha_milp.json` (A/B time-limited incumbents) + `ind_*_milp.npy`.
* `scripts/03_sixth_rep.py` → `outputs/03_sixth_rep.json` + `outputs/A_F_0112.npy` (sixth rep degree68, ILS14 witness).
* `outputs/ind_*_ils.npy`, `ind_*_greedy.npy` — independent-set witnesses.
* `outputs/04_summary.json` — compact six-rep summary.

Pinned runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Proved/verified:** six theta-tight quotient graphs constructed (degrees68–80, all 343 vertices), spectra/inertia; explicit independent sets of sizes A14,B15,C15,D14,E15,F14; α≤17 by θ; A/B MILP time-limit statuses. **Open:** exact α for all six (16/17 not ruled out; no MILP optimal cert); clique number, chromatic/fractional clique cover exact; α(complement), full association-scheme rank; possible α=15/16/17. No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
