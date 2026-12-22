# c7-e-w2 — Phase 47: R_phi SA/tabu/multistart around negative-R2 n12 witnesses — best `.587187059`, still above n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-209`) |
| Target | independent SA/tabu/multi-start R_phi optimization over permutations/edits/swaps around Witness A/B and D171 base; verify rank/hitting/D-trie/R2/Rphi; seek Rphi below n9 `.429682791149` or ≤0 |
| Status | **no Rphi drop below n9 or ≤0** — witnesses A/B/D171 verified; best Rphi **`.587187059249`** (D171, order `[0,1,3,2,8,5,6,7,4,9,10,11]`, R2 `.096356606308`); all candidates Rphi > `.429682791149`; no Rphi≤0. Best negative R2 remains Witness A `−.091654324888`. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_rphi_search.py`, `outputs/01_rphi_search.json` |

---

## 0. Witness verification (all rank4, hitting bad0/2400, D-trie exact)

| witness / seed | D | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| A (swap cols6↔11, negative R2) | 171 | **−.091654324888** | .631184166760 | −.154220326134 | −.200704186987 |
| B (edit row4 col7 0→5) | 149 | **−.012314902275** | .658238108061 | −.053207557049 | −.096185111771 |
| D171 base | 171 | +.013283064285 | .638258822395 | −.059821711058 | −.200704186987 |

Witness rows used:
- A `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`
- B `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`
- D171 `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`

## 1. R_phi search results

- **All 66 swaps per seed** (198 evaluations; D invariant by permutation):
  - A: best Rphi `.595788038085` at swap[4,8]; best R2 negative A remains.
  - B: best Rphi `.608158046014` at swap[4,6].
  - D171: best Rphi `.595788038085` at swap[4,6].
- **Swap hillclimb Rphi:** A 2 steps → **`.587187059249`**; B 2 steps → `.606524859952`; D171 2 steps → `.587187059249` (same best as A).
- **Swap SA (150 steps each):** A `.616648679988`, B `.622092210363`, D171 `.595852090601`; no improvement over hillclimb.
- **Single-entry edits (288 per A/B; rank4+hitting):** A 82 feasible, best Rphi `.631184166760` (no edit improvement); B 81 feasible, best Rphi `.626008880362`; edit hillclimb B 1 step to `.626008880362`, A 0 steps.
- **Combined SA edits+swaps (120 steps each, A/B):** A best Rphi `.592597002804` (R2 .169548168221); B `.635679449482` (R2 .223906820354); no improvement over `.587187059`.
- **Best overall Rphi = `+.5871870592492545`**, from A order `[0,1,3,2,8,5,6,7,4,9,10,11]` (equivalently D171 swap-hillclimb order `[0,1,3,2,6,5,4,7,8,9,10,11]`):
  - D=171; R2=`.096356606308`; R_J=`.006419260028`; R_full=`−.200704186987`; best candidate K RREF `[[1,0,4,1,0,1,0,1,2,2,0,6],[0,1,2,2,0,5,0,3,3,1,0,4],[0,0,0,0,1,0,0,3,0,3,0,5],[0,0,0,0,0,0,1,0,0,5,3,4]]`.

## 2. Coverage / limits

- 386 unique D-trie-evaluated subspaces plus 198 permuted swap orders; all 3 seeds; all66 swaps/seed; swap hillclimb+SA; all288 edits A/B; edit hillclimbs; combined SA120×2. Elapsed ~14.6s.
- **No Rphi below n9 `.429682791149` and no Rphi≤0**; best `.587187059249` remains above prior n12 best `.573899143626` too (R_phi record unchanged).
- Negative-R2 witnesses reproduced exactly (A `−.091654324888`, B `−.012314902275`); no new negative-R2 point beat A; R2 positivity already refuted at n12.
- Search nonexhaustive; no exact algebraic certificate; no all-n proof; no unconditional Theta claim; EOH out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase47/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rphi_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_rphi_search.py` → `outputs/01_rphi_search.json` | witnesses A/B/D171 verify; all66 swaps each; swap hillclimb/SA; 288 edits each; edit hillclimb; combined SA; best Rphi candidate/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Witnesses verified; **best Rphi `.587187059249`** (A/D171 order) still above n9 `.429682791149`; no Rphi≤0; Rphi record `.573899143626` unchanged.
- Best negative R2 remains Witness A `−.091654324888`; B `−.012314902275`; R2 positivity already refuted n12.
- Coverage 386 unique subspaces + permutation orders; nonexhaustive; no exact certificate; no all-n proof; no unconditional Theta claim; EOH out of scope; corridor unchanged.
