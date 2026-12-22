# c7-e-w2 — Phase 38: exact M=3 mixture of n9 crystals — partial weight scan, all values well above n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-182`) |
| Target | use Phase37 12 crystals; M≥3 subset exact mixture via common-intersection coset classes; optimize weights (Dirichlet/SLSQP/projected/hillclimb); seek below n9 `.006290758767`/`.429682791149` or ≤0 |
| Status | **partial M=3 exact scan, no improvement** — subset `[n9best, n9Rphimin, n9scan_greedy_100]` has Ksum rank7, common L=∩H dim2 (|L|=49), **7057 coset classes**; 7 weight vectors evaluated exactly; all R2 ≥ `1.10503360`, R_phi ≥ `1.46486604`, far above n9 minima; `any_R2_le_0=false`, `any_Rphi_le_0=false`; no below-n9 value |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_m3_mix_search.py`, `outputs/01_m3_mix_search.json` |

---

## 0. Crystals / subset selection

Used Phase37 12-crystal set (`runs/phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json`).
All triples of 12 have Ksum rank ≥7 (9 triples rank7, others 8/9); minimum
coset count achieved by 4 triples with **7057** union cosets. Selected
minimal triple:

`[0,1,5] = [n9best, n9Rphimin, n9scan_greedy_100]`.

- Ksum rank **7**; common intersection `L=∩H_k` dimension 2, size49;
  `|L|/N=49/117649=1/2401`; union cosets **7057**.
- Exact evaluator: enumerate `H_k/L` cosets (2401 per block) via quotient
  basis; for each syndrome coset `y=(K_1x,K_2x,K_3x)`, row weights over
  `d∈D9` are `Σ_k λ_k W_d 1_{K_k d=−y_k}`; average row stats with class
  weight `(49/N) Σ_{k:y_k=0} λ_k`.
- **Pair-slice verification:** generic evaluator on `[n9best,n9Rphimin]`
  (rank5,97 cosets) at `(0.5,0.5)` gives
  R2 **`.939978155608`**, R_phi **`1.256519525908`** — exactly matches
  Phase37/38 brief reference (`.9399781556` / `1.2565195259`). Endpoint
  baselines match Phase37.
- Cost: 7057-coset triple evaluation ~13–16 s per weight (single CPU).

## 1. Exact triple weight evaluations (7 weights)

| weights `(n9best,n9Rphimin,greedy_100)` | R2 | R_phi |
| :--- | ---: | ---: |
| `(1/3,1/3,1/3)` | 1.414497618540 | 1.730881967120 |
| `(0.5,0.25,0.25)` | 1.265078873638 | 1.603820137007 |
| `(0.25,0.5,0.25)` | 1.361074768029 | 1.665752952528 |
| `(0.25,0.25,0.5)` | 1.383892139783 | 1.696147971561 |
| `(0.6,0.2,0.2)` | **1.105033601774** | **1.464866039325** |
| `(0.2,0.6,0.2)` | 1.256318640038 | 1.552498641600 |
| `(0.2,0.2,0.6)` | 1.299006931705 | 1.609497397440 |

- **Min R2 = `1.105033601774`**, **min R_phi = `1.464866039325`**, both at
  `(0.6,0.2,0.2)`.
- All values far above both vertex minima (R2 `.006290758767` at n9best,
  R_phi `.429682791149` at n9Rphimin); **no point below either baseline**;
  **no R2/Rphi≤0**.
- Triple interior weights raise both objectives strongly, consistent with
  pair curves; no evidence of a mixture drop.

## 2. Coverage limits — important

- Exact M≥3 work here is **one subset** (lowest-coset triple among 12) and
  **7 hand-chosen weights** (uniform, three 2:1:1 permutations, three 3:1:1
  permutations). **No SLSQP/projected/hillclimb continuous optimization was
  completed** because each 7057-coset evaluation costs ~13–16s; no
  Dirichlet random sweep beyond these seven planned vectors.
- Remaining 10 crystals (beyond the two pair-scanned in Phase37) are in the
  Phase37 set and included in subset selection/ranking, but only
  `n9scan_greedy_100` appears in this triple evaluation. No M≥4 subset
  evaluated.
- No approximate/MC result used for claims; no exact algebraic certificate;
  no all-subset/all-n theorem; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase38/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_m3_mix_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_m3_mix_search.py` → `outputs/01_m3_mix_search.json` | exact common-intersection coset M=3 evaluator; pair-slice verification; 7057-coset triple 7 weight evaluations |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **M=3 exact partial result:** triple `[n9best,n9Rphimin,n9scan_greedy_100]`
  (7057 cosets); 7 weights; min R2 `1.105033601774` / Rphi `1.464866039325`
  at `(0.6,0.2,0.2)`; all far above n9 minima; no R2/Rphi≤0; no below-n9.
- Pair-slice check matches `.939978155608/1.256519525908` at `.5/.5`.
- Coverage strictly one triple ×7 weights; no SLSQP/Dirichlet/hillclimb
  continuous optimization; no M≥4; no exact certificate; no unconditional
  Theta claim; EOH out of scope; corridor unchanged.
