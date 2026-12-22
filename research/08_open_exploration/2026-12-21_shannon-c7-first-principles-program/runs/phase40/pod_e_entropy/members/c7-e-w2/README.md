# c7-e-w2 — Phase 40: local Grassmannian search around verified general n21 G — improves from seed, far above n9/n21 minima

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-188`) |
| Target | load verified general n21 `G=[I7|C14]`, verify rank/hitting/D-trie/Pod V values, local Grassmannian edits/permutations/restarts; evaluate R2/Rphi via MITM D-trie; seek drop toward/below n9 `.006290758767/.429682791149` or ≤0 |
| Status | **no drop to n9/n21 minima; local improvement found** — 12 n21 planes evaluated; seed G reproduces Pod V exactly (`D=9533`, R2 `1.082317860029`, Rphi `1.594580738673`); best after search **R2 `.917220074911`, Rphi `1.564869568628`** at a random column permutation (`colperm_0`, D9533). Still far above n21 direct min R2 `.050201623218`/Rphi `1.011856245252` and n9 minima; no R2/Rphi≤0 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n21_local_search.py`, `outputs/01_n21_local_search.json` |

---

## 0. Seed verification (matches Pod V)

Loaded `G=[I7|C14]` from read-only `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json`.
- Rank7; hitting checked on the **78,124 bad systematic vectors**
  (`badx∈{0,1,2,5,6}^7\{0}`; first7 identity coordinates cannot hit3/4),
  bitset mask of14 C columns covers all → hitting True.
- MITM split10+11 D-trie reproduces Pod V:
  **D=9533**, R2 **1.082317860029**, Rphi **1.594580738673**,
  R_J **.786685063193**, R_full **−.927891573025**; H−L `2.058242447593`.
- Evaluation cost ~1.1–1.6 s per n21 plane; hitting test for single edits
  ~0.001s each (column-mask cache).

## 1. Local moves / evaluated planes (12 total)

| tag | move | D | R2 | R_phi |
| :--- | :--- | ---: | ---: | ---: |
| seed_G | verified starting G | 9533 | 1.082317860029 | 1.594580738673 |
| edit_r0_c11_-1 | single C14 entry −1 | 9495 | 1.071351152245 | 1.599069140995 |
| edit_r0_c12_+1 | single C14 entry +1 | 9517 | 1.096353918190 | 1.572020932064 |
| edit_r0_c12_-1 | single C14 entry −1 | 9277 | 1.180197801743 | 1.692526024716 |
| edit_r0_c13_+1 | single C14 entry +1 | 9517 | 1.096353918190 | 1.572020932064 |
| edit_r0_c13_-1 | single C14 entry −1 | 9277 | 1.180197801743 | 1.692526024716 |
| edit_r1_c1_+1 | single C14 entry +1 | 9533 | 1.082317860029 | 1.594580738673 |
| edit_r1_c2_+1 | single C14 entry +1 | 9567 | 1.105302683013 | 1.592704022900 |
| edit_r1_c2_-1 | single C14 entry −1 | 9563 | 1.104279647979 | 1.605795930585 |
| **colperm_0** | random permutation of 21 columns, re-RREF systematic | 9533 | **.917220074911** | **1.564869568628** |
| colperm_1 | random permutation | 9533 | 1.109430310824 | 1.609030290793 |
| genreplace_0 | random generator row replacement, re-RREF systematic | 9561 | 1.109162713060 | 1.607186783109 |

Single-entry edits: 196 attempted, **94 hitting feasible**; 8 feasible
evaluated (first feasible entries). Column permutations (hitting preserved
by coordinate permutation) 2 evaluated; **`colperm_0` improves seed R2 by
.16510 and Rphi by .02971** but remains far above n21 direct minima.
Generator replacements: 40 attempted, 1 hitting feasible evaluated.

## 2. Minima / coverage

- **min R2 = `+.917220074911`** at `colperm_0`; **min R_phi =
  `+1.564869568628`** at `colperm_0`; D9533.
- `any_R2_le_0=false`, `any_Rphi_le_0=false`; no below-n9 or below-n21
  direct minima; no value near `.00629/.42968`.
- Coverage: 12 planes (seed +8 of94 feasible single edits +2 column
  permutations +1 feasible generator replacement); D range **9277–9567**.
  Local moves limited by high per-evaluation cost (~1–1.6s) and hitting
  sparsity; no full SA/tabu sweep, no multi-entry/restart exhaustive
  search; no approximate claims; no exact certificate; no unconditional
  Theta claim; EOH out of scope; corridor unchanged.
- Note: R_full is negative for the general seed (`−.927891573025`) and
  remains a known relaxation failure; actual H−L positive `2.0582424476`.
  General G has D9533 vs direct-sum D~4719–5043, consistent with higher R2.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase40/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n21_local_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n21_local_search.py` → `outputs/01_n21_local_search.json` | seed verify (bad systematic bitset hitting, D-trie); single-entry edits/column perms/generator replacement; 12 n21 plane evaluations; minima/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Seed G verified exactly against Pod V; 12 planes evaluated; local
  improvement `R2 .917220074911 / Rphi 1.564869568628` at `colperm_0`.
- Still no drop toward/below n9 `.006290758767/.429682791149` or n21 direct
  minima `.050201623218/1.011856245252`; no R2/Rphi≤0.
- Coverage 12 planes only; no SA/tabu/multi-entry full sweep; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
