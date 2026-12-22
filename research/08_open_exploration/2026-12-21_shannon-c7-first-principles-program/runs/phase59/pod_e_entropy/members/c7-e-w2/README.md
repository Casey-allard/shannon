# c7-e-w2 — Phase 59: **COMPLETE independent full Base1 n21 scan (all 58,825 canonical / 117,649 shears)** — no improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-236`) |
| Target | COMPLETE full Base1 n21 F7^6 shear scan (58825 canonical via s↔−s, 117649 total); exact R_phi/R2/D; verify s=0; report full min/max/best/hist/count below n18 record `.859365582298`/n9 `.429682791149`/≤0; independent comparison with w1 |
| Status | **COMPLETE — all 58,825 canonical rows evaluated exactly and persisted**, covering all 117,649 shears by exact s↔−s symmetry. Runtime **442.08 s**; D 4723–9873 (268 distinct). **No shear below n18 record `.859365582298` or n9 `.429682791149`; no Rphi≤0; no R2≤0.** Rphi min **`1.0118562452519053`** at s=0 (D5043); R2 min **`.5397811456910526`** at s=[0,0,0,1,2,5] (D5945). Independent values match w1 full C++ scan to ≤4e−13. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_full_base1_scan.py`, `outputs/01_full_base1_scan.json` (all 58,825 rows), `outputs/checkpoint_rows.json`, `outputs/scan.log` |

---

## 0. Construction / baseline verification

Base1 K18 = n9C1² block diagonal (D1681, R2 `.522902975303`, Rphi `.859365582298`).
K21 rows `(K18_i | s_i w) i=1..6` plus `(0^18 | L)`, `L=(1,2,3)`,
`V=(1,1,6)`, `w=3^{-1}V=(5,5,2)`, `s∈F7^6` (117649 shears).
s↔−s symmetry exact (swap V↔−V / X_s↔X_{−s}); 58,825 canonical reps
(s=0 plus one of each ± pair). Rank7/hitting structural (triangular line
extension); D21 via K9 cube9 syndrome groups.

**s=0 baseline verified:**
- D=**5043**
- R2=`0.6041541863916184`
- **R_phi=`1.0118562452519053`**
- R_J=`0.4865103573639282`
- R_full=`−0.013037673952461581`
Matches expected n21 old record (D5043,Rphi1.011856245252,R2.604154186392).

## 1. FULL scan results (all 58,825 canonical rows)

Algorithm: independent optimized numpy prefix-DP (`stats` with unique/bincount
per level), 8 multiprocessing workers, chunks250, checkpoint every4 chunks to
`checkpoint_rows.json`; all rows persisted and final JSON written.
Progress: 2000 rows/32s, 10000/~?; 34000/311s; 58825 finished **442.08s**.

| statistic | value | s | D |
| :--- | ---: | :--- | ---: |
| **Rphi min** | **`1.0118562452519053`** | `[0,0,0,0,0,0]` | 5043 |
| **Rphi max** | **`1.469554021534278`** | see JSON | — |
| **R2 min** | **`0.5397811456910526`** | `[0,0,0,1,2,5]` | 5945 |
| **R2 max** | **`1.088406851538604`** | see JSON | — |
| D min | 4723 | — | — |
| D max | 9873 | — | — |

- **Best Rphi:** s=0 baseline, D5043, R2 `.6041541863916184`, R_J
  `.4865103573639282`, R_full `−.013037673952461581`. All nonzero shears
  have higher Rphi; **min occurs at s=0 product**.
- **Best R2:** s=`[0,0,0,1,2,5]`, D=**5945**, R2 **`.5397811456910526`**,
  R_phi `.1.0980035482350177` (higher than baseline), R_J
  `.40225492511843886`, R_full `−.1756282838946026`.
- **Counts over all 58,825 canonical reps (hence all117,649):
  - below n18 record `.859365582298`: **0**
  - below n9 `.429682791149`: **0**
  - Rphi≤0: **0**
  - R2≤0: **0**
- **D range 4723–9873**, distinct values **268**, matching Phase53 enumeration.
- **Histogram** bins `[.85,.9,1.0,1.1,1.2,1.3,1.5,2.0,3.0,10.0]`,
  counts **`[0,0,21,3714,23268,31822,0,0,0]`** (all values 1.0–1.5;
  21 below1.1, 3714 in[1.1,1.2), 23268 in[1.2,1.3), 31822 in[1.3,1.5)).
- All 58,825 rows saved (columns s0..s5,D,R2,R_phi,R_J,R_full);
  checkpoint rows identical count.

## 2. Independent comparison with Phase53 w1 full C++ scan

w1 reported (from lead/pod outputs): full58825; Rphi min
`1.0118562452516464` at s0, max `1.4695540215336331`; R2 min
`.5397811456906769` at s(1,2,5,0,0,0) D5945; zero below record/n9/≤0.
Our independent scan:
| quantity | w2 independent | w1 | difference |
| :--- | ---: | ---: | ---: |
| Rphi min | 1.0118562452519053 | 1.0118562452516464 | +2.6e−13 |
| Rphi max | 1.469554021534278 | 1.4695540215336331 | +6.4e−13 |
| R2 min | .5397811456910526 | .5397811456906769 | +3.8e−13 |
| best R2 s | [0,0,0,1,2,5] | (1,2,5,0,0,0) (same canonical) | same |
| D min/max | 4723/9873 | 4723/9873 | same |
All differences ≤7e−13 float64; **independent agreement complete**. Both
find s=0 Rphi minimum and no below-record/n9/≤0.

## 3. Coverage / limits

- COMPLETE over full fixed Base1 shear family: 58,825 canonical exact
  evaluations + exact symmetry covering all117,649 sh. Full rows persisted.
- Fixed K18=n9C1², line L, V, w, coordinate order; no Base2/other lines/
  order variants in this scan; no exact algebraic/rational interval
  certificate; no all-n proof; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase59/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/bin/python3 -B -W error scripts/01_full_base1_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_full_base1_scan.py` | checkpoint/resume 8-worker full Base1 scan; optimized numpy prefix DP; emits complete rows + summary |
| `outputs/01_full_base1_scan.json` | COMPLETE final: 58,825 rows, min/max/best, D stats, histogram, counts, baseline, timings |
| `outputs/checkpoint_rows.json` | persisted checkpoint rows (58,825 rows, identical coverage) |
| `outputs/scan.log` | progress log to completion |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff

- **FULL scan COMPLETE, no partial**: 58,825 canonical (117,649 full) exact
  rows; 442.08 s; D4723–9873 (268 distinct).
- **Rphi min `1.0118562452519053` at s=0 (D5043)**; Rphi max `1.469554021534278`;
  **R2 min `.5397811456910526` at s=[0,0,0,1,2,5] D5945**; R2 max
  `1.088406851538604`.
- **Counts below n18 record `.859365582298`: 0; below n9 `.429682791149`: 0;
  Rphi≤0: 0; R2≤0: 0.** No improvement/counterexample.
- Independent full agreement with w1 C++ scan ≤7e−13; no exact certificate;
  no unconditional Theta claim; EOH out of scope; corridor unchanged.
