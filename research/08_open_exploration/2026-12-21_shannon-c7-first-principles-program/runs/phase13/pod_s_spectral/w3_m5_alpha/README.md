# Pod S / W3 Phase 13 — alpha lower/upper for the 14 m=5 line quotient graphs

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-110, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase13/pod_s_spectral/w3_m5_alpha/` only |
| status | phase-13 complete; explicit independent-set witnesses for all 14 reps (sizes 28–38); alpha upper = floor(theta_w2) (36/54/57); **actual ratio still far from certified near1**; no exact α/MILP |

## 0. One-screen answer

**Graphs.** 14 m=5 line quotient graphs \(Q_H=\mathrm{Cay}(\mathbb F_7^5/H,S)\), \(H=\langle h\rangle\), 2401 vertices; \(D_5=\{0,\pm1\}^5\); \(S=\pi(D_5\setminus\{0\})\) in \(Q_H\cong\mathbb F_7^4\). Projection \(\pi\) sets one pivot coordinate of \(h\) to zero via subtracting a multiple of h; kernel H. Distinct S sizes (degrees) vary 188–242 (verified); all symmetric/loopless. Spectra computed via Fourier eigenvalues \(\lambda_k=\sum_{s\in S}\cos(2\pi k\cdot s/7)\); all sets in `01_m5_quotients.json`/`03_summary.json`.

**Alpha bounds and ratios.** Lower = explicit ILS independent-set witnesses, all verified and saved (`ind_R##_ils.npy`). Upper = \(\lfloor\vartheta(Q_H)\rfloor\) using w2 theta values (read-only): 12 reps θ=57.420379785867 (floor57); R00 (00012) θ=36.5172832692 (floor36); R05 (00113) θ=54.9965182370 (floor54). Lift bound \(\alpha(Q_H)\le\alpha(C_7^{\boxtimes5})/7\) not applied because no authoritative finite upper for α(C7^5) was used; theta floors are the certified upper bounds here. No MILP/exact α.

| rank | index | h rep | degree | theta(w2) | α lower | α upper=⌊θ⌋ | α/θ lower | ratio gap |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | R00 | (0,0,0,1,2) | 188 | 36.517283 | **28** | 36 | **0.7668** | 0.2328 |
| 2 | R04 | (0,0,1,1,2) | 206 | 57.420380 | **38** | 57 | 0.6618 | 0.3381 |
| 3 | R08 | (1,1,1,2,2) | 234 | 57.420380 | **38** | 57 | 0.6618 | 0.3381 |
| 4 | R05 | (0,0,1,1,3) | 224 | 54.996518 | 36 | 54 | 0.6546 | 0.3453 |
| 5 | R11 | (1,1,1,2,3) | 242 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 6 | R01 | (0,0,1,2,3) | 242 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 7 | R06 | (0,1,1,1,2) | 218 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 8 | R02 | (1,1,1,1,2) | 226 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 9 | R12 | (0,1,1,2,3) | 242 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 10 | R13 | (1,1,2,2,3) | 242 | 57.420380 | 37 | 57 | 0.6444 | 0.3555 |
| 11 | R10 | (0,1,1,2,2) | 230 | 57.420380 | 36 | 57 | 0.6269 | 0.3726 |
| 12 | R07 | (0,1,1,1,3) | 236 | 57.420380 | 36 | 57 | 0.6269 | 0.3726 |
| 13 | R09 | (1,1,1,3,3) | 238 | 57.420380 | 36 | 57 | 0.6269 | 0.3726 |
| 14 | R03 | (1,1,1,1,3) | 240 | 57.420380 | 36 | 57 | 0.6269 | 0.3726 |

* **Closest candidate by certified lower ratio:** R00=(0,0,0,1,2), α≥28, θ=36.5173, lower ratio .7668. Next R04/R08 at .6618, R05 .6546.
* **None certified near1:** actual α/θ could be as high as floorθ/θ≈.986–.993, but certified lower ratios are only .627–.767; gaps to floor are 8–21. No exact α or upper better than θ floor obtained.
* Note R00 has much lower theta (36.52) due degree188 and is structurally distinct; R05 theta54.996 is slightly below the 57.420 tight group.

## 1. Methods / verification

* **Construction:** `scripts/01_m5_quotients.py`: reads `../../lead/outputs/m5_line_orbits.json` (14 reps), projects \(D_5\setminus0\) to S4 in \(\mathbb F_7^4\); verifies nonzero distinct S4, degree=|S4|, symmetric adjacency; computes Fourier spectrum, inertia, distinct eigenvalue count, Hoffman bound. Saved S4 arrays `S4_R##.npz`.
* **Lower bounds:** bitset masks of neighbors on 2401 vertices; randomized greedy + iterated local search (remove1–3 selected, random-order refill), 700 iterations/repl (plus extra R00 refinement same28); every witness verified independent (`independent_check=True`) and saved `ind_R##_ils.npy`. No exact MILP; ILS is heuristic but witnesses are certified feasible independent sets.
* **Upper bounds:** \(\alpha\le\lfloor\vartheta(Q_H)\rfloor\). theta values taken read-only from `runs/phase13/pod_s_spectral/w2_m5_theta/outputs/01_theta_m5.json` (HiGHS LPs); we did not recompute theta. Lift bound not used due lack of authoritative finite upper for α(C7^5); known lower codes do not upper-bound α.
* Spectra/inertia: degrees188,242,226,240,206,224,218,236,234,238,230,242,242,242; all full inertia? See JSON; Hoffman bounds huge (~366–516) and inertia bounds weak; alpha theta floors are best upper here.

## 2. Files

* `scripts/01_m5_quotients.py` → `outputs/01_m5_quotients.json`, `outputs/S4_R##.npz` — graph build, degrees, spectra, inertia, distinct eigs.
* `scripts/02_ils_m5.py` → `outputs/02_ils_m5.json`, `outputs/ind_R##_ils.npy` — greedy/ILS lower witnesses and checks.
* `outputs/03_summary.json` — all 14 rows with theta floor, alpha lower, ratios, ranking.

Pinned runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 3. Verdict / gaps

**Certified:** 14 quotient graphs constructed/verified (degrees188–242), degrees/spectra/inertia; explicit independent sets sizes R00 28, R01 37, R02 37, R03 36, R04 38, R05 36, R06 37, R07 36, R08 38, R09 36, R10 36, R11 37, R12 37, R13 37; α upper 36/54/57 by θ floor. **Open:** exact α for all14; any lower>38 or upper below θ floor; lift α(C7^5)/7 upper; MILP/branch-bound. No candidate certified close to1; R00 closest lower ratio .7668. No finite-only C7 claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
