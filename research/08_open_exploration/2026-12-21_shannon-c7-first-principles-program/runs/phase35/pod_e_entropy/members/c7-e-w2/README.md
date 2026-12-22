# c7-e-w2 — Phase 35: Grassmannian local search/SA over n9 3D hitting planes

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-173`) |
| Target | broad local search/SA/tabu/multistart over n9 3D hitting `K≤F7^9`; optimize R2/Rphi; seek R2≤0 or below `.006290758767` |
| Status | **no improvement** — 1,075 unique subspaces evaluated; best R2 remains **`+.006290758767103`** at n9best; best R_phi remains **`+.429682791149131`** at n9 Rphi-min seed; no R2/Rphi≤0, no R2 below baseline, no Rphi below global baseline |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_grassmann_search.py`, `outputs/01_grassmann_search.json` |

---

## 0. Setup / verified seeds

K is canonical RREF 3×9 over F7; hitting checked by syndrome-mask cover of
all 342 nonzero words; D=K⊥∩{0,±1}^9; R2/Rphi via prefix D-trie (39–? D
sizes for seeds; baseline D39). Verified seeds:

- **n9best** RREF rows
  `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`:
  D39, **R2=.006290758767103**, R_phi=.516431574789007,
  R_J=−.020822570099734, R_full=.003175784869.
- **n9 Rphi-min** RREF rows
  `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`:
  D41, R2=.261451487651482, **R_phi=.429682791149131**,
  R_J=.202629573137672, R_full=−.047144442520558.
- 20 random greedy hitting seeds (mask set cover over F7^3; padded to 9
  columns; rank3) for multistart.

## 1. Moves and search coverage

Implemented neighbor generators:
- **Single free-entry edits** of RREF ±1/±2;
- **RREF pivot-neighbor moves**: swap pivot/free column then re-RREF;
- **Column permutations** (coordinate swaps);
- **Generator replacements**: replace one row by random vector, re-RREF;
- **Ambient/functional shears** `c_i→c_i+λ c_j` then re-RREF (hitting
  tested for every candidate).

Run:
- Hillclimb from n9best and n9 Rphi-min for both objectives (8 iterations
  max per start/objective; each step evaluates all free-entry edits + all
  pivot swaps +10 random perms +30 generator replacements +10 shears);
- Simulated annealing (160 random-neighbor steps per start/objective,
  geometric cooling T .05→, best tracking);
- 20 random greedy multistarts baseline evaluated.

**Coverage: 1,075 unique RREF subspaces evaluated** (cache; repeated
neighbors not recounted). JSON stores full baseline seed rows/stats,
hillclimb curves, SA results, and full cache of evaluated subspaces
(`cache` dict).

## 2. Results

- **Best R2 unchanged:** `+.006290758767103` at n9best. Hillclimb for R2
  from n9best took **0 improving steps** (local optimum under tested
  neighborhood). n9 Rphi-min R2 hillclimb improved that seed from
  `.26145149` to `.016867747` (still far above n9best).
- **Best R_phi unchanged:** `+.429682791149` at n9 Rphi-min seed. Hillclimb
  from n9best for Rphi improved `.516431575 → .480238686` in 2 steps;
  SA from n9best reached `.464045191`; none below `.429682791`.
- **No `R2≤0` or `R_phi≤0`; no R2 below n9 `.006290758767`; no R_phi below
  `.429682791`.** Best R_J/R_full tracks are nonpositive relaxations already
  known; R2/Rphi remain positive.
- **Limitations:** only 22 seeds, 8 hillclimb iterations/start/objective,
  160 SA steps/start/objective; random neighbor subset for permutations/
  generators/shears; no exhaustive Grassmannian graph closure/tabu full
  neighborhood; no exact certificate; no unconditional Theta claim; EOH
  out of scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase35/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_grassmann_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_grassmann_search.py` → `outputs/01_grassmann_search.json` | RREF/hitting/D-trie; neighbor moves; hillclimb/SA/multistart; best rows, values, cache |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **No improvement found:** best R2 `.006290758767` (n9best) and best R_phi
  `.429682791149` (n9 Rphi-min) remain; 1,075 subspaces evaluated; no
  R2/Rphi≤0.
- n9best is a local R2 optimum under all tested free-entry/pivot/permutation/
  generator/shear moves (0 improving hillclimb steps); SA confirms no drop.
- Search non-exhaustive; no exact algebraic certificate; no unconditional
  Theta claim; EOH out of scope; corridor unchanged.
