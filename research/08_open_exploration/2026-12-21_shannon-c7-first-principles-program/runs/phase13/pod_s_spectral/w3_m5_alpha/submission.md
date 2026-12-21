# W3 Phase-13 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-110, tree-6be26c8968d658d3). **Scope:** only `runs/phase13/pod_s_spectral/w3_m5_alpha/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Extra ILS stopped at wrap.

## Alpha lower / upper for all 14 m=5 line quotients

Graphs \(Q_H=\mathrm{Cay}(\mathbb F_7^5/H,S)\), 2401 vertices, \(S=\pi(D_5\setminus\{0\})\subset\mathbb F_7^4\) distinct; degrees188–242 verified, symmetric loopless. Spectra via Fourier, inertia/distinct eigenvalues in output. Lower = verified explicit ILS independent sets saved; upper = floor(theta_w2) (theta read-only from w2 output; we did not recompute theta). Lift \(\alpha(Q_H)\le\alpha(C_7^5)/7\) not applied (no authoritative finite upper used); no MILP/exact α.

| rank | idx | rep h | deg | theta w2 | α lower | α upper | α/θ lower | gap to floor |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | R00 | 0,0,0,1,2 | 188 | 36.517283 | **28** | 36 | **0.7668** | 8 |
| 2 | R04 | 0,0,1,1,2 | 206 | 57.420380 | **38** | 57 | 0.6618 | 19 |
| 3 | R08 | 1,1,1,2,2 | 234 | 57.420380 | **38** | 57 | 0.6618 | 19 |
| 4 | R05 | 0,0,1,1,3 | 224 | 54.996518 | 36 | 54 | 0.6546 | 18 |
| 5 | R11 | 1,1,1,2,3 | 242 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 6 | R01 | 0,0,1,2,3 | 242 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 7 | R06 | 0,1,1,1,2 | 218 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 8 | R02 | 1,1,1,1,2 | 226 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 9 | R12 | 0,1,1,2,3 | 242 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 10 | R13 | 1,1,2,2,3 | 242 | 57.420380 | 37 | 57 | 0.6444 | 20 |
| 11 | R10 | 0,1,1,2,2 | 230 | 57.420380 | 36 | 57 | 0.6269 | 21 |
| 12 | R07 | 0,1,1,1,3 | 236 | 57.420380 | 36 | 57 | 0.6269 | 21 |
| 13 | R09 | 1,1,1,3,3 | 238 | 57.420380 | 36 | 57 | 0.6269 | 21 |
| 14 | R03 | 1,1,1,1,3 | 240 | 57.420380 | 36 | 57 | 0.6269 | 21 |

- **Closest certified candidate:** R00=(0,0,0,1,2), α≥28, θ=36.517283, lower ratio **0.7668**; next R04/R08 .6618, R05 .6546. R00 has structurally much lower theta (degree188); R05 theta54.996 slightly below tight57.42038.
- **None certified near1:** actual ratio could be up to floorθ/θ≈.986–.993, but certified lower ratios only .627–.767; gaps8–21. No exact α, no upper below θ floor, no MILP.
- All 14 witnesses verified independent (`independent_check=True`), saved `ind_R##_ils.npy`; ILS sizes R00..R13 = 28,37,37,36,38,36,37,36,38,36,36,37,37,37 match lead.

## Methods/verification

Bitset neighbor masks on2401 vertices; randomized greedy + iterated local search (remove1–3, random refill),700 iters/repl; extra R00 refinement same28. Fourier eigenvalues λk=Σ_{s∈S}cos(2πk·s/7); degree/inertia/distinct/Hoffman in JSON. Hoffman bounds ~366–516 and inertia bounds weak; theta floors are best upper here. Theta values read from `runs/phase13/pod_s_spectral/w2_m5_theta/outputs/01_theta_m5.json`.

## Files

- `scripts/01_m5_quotients.py` → `outputs/01_m5_quotients.json`, `outputs/S4_R##.npz`
- `scripts/02_ils_m5.py` → `outputs/02_ils_m5.json`, `outputs/ind_R##_ils.npy`
- `outputs/03_summary.json` — 14-row table/ranking
- `README.md` — full details

## Verdict / gaps

**Certified:** graph constructions/degrees188–242 and spectra/inertia for14 quotients; explicit independent sets sizes listed; α upper36/54/57 by θ floor; closest lower ratio R00 .7668. **Open:** exact α for all14; better lower/upper; lift α(C7^5)/7 upper; MILP/branch-bound. No candidate certified close to1. No finite-only C7 claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
