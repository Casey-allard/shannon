# c7-e-w2 — Phase 45: n12 witness order optimization — big local drop (R2 .04043→.01939, Rphi .662→.5970), still above n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-203`) |
| Target | independent n12 coordinate-permutation order optimization from non-product witness K12; verify D149/values; SA/tabu/2-swap/random restarts/permutations optimizing R2/Rphi; seek further drop toward n9 `.006290758767/.429682791149` or ≤0 |
| Status | **witness verified; strong local order improvement found** — D=149 invariant for all permutations; seed `R2=.040428933615`, `Rphi=.661998980405`; best **R2=.019390791170** at order `[0,1,2,4,3,5,6,7,8,9,10,11]` (single swap [3,4]); best **Rphi=.597010956279** at order `[0,1,2,5,6,4,3,7,8,9,10,11]`; no R2/Rphi≤0 and still far above n9 baselines |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_order_search.py`, `outputs/01_order_search.json` |

---

## 0. Witness verification

Loaded K12 rows from Phase44 Pod S `outputs/02_verify_witness.json`:
```
[4,5,0,2,5,1,1,3,4,4,0,0]
[5,3,4,5,5,6,5,3,1,2,0,0]
[0,0,0,0,0,0,1,2,3,2,0,0]
[0,0,0,0,0,0,0,0,0,1,2,3]
```
Identity order evaluator: **D=149**, E[a]=3.843092806, C_full=.1110230223,
target=2.2630536436, **R2=.040428933615**, Rphi=.661998980405,
R_J=−.003234735524, R_full=−.065035952278. Matches witness/Phase44 to
~1e−14. D is invariant (149) under all coordinate permutations; weight
multiset unchanged; order affects sequential collision sequence only.

## 1. Order search results (2,200 unique permutations evaluated)

Convention: order `π` length12 means new coordinate `j` takes old
coordinate `π[j]`; D_new offsets permuted accordingly.

- **All 66 single swaps from identity:** best R2 **`.019390791170`** at
  swap **[3,4]** (order `[0,1,2,4,3,5,6,7,8,9,10,11]`); best Rphi
  **`.613381447428`** at swap **[3,6]**.
- **Greedy hillclimb R2:** 1 step to swap [3,4], local optimum
  **R2=.019390791170** (Rphi=.647015195134, R_J=−.020930932167,
  R_full=−.065035952278, D149).
- **Greedy hillclimb Rphi:** 3 steps to order
  **`[0,1,2,5,6,4,3,7,8,9,10,11]`**, local optimum
  **Rphi=.597010956279** (R2=.164495308787, R_J=.111944386256,
  R_full=−.065035952278, D149).
- SA (120 random swap steps per objective, 2 runs) and 3 random-restart
  hillclimbs (6 objectives) were also run; SA best R2 `.263144424`,
  best Rphi `.607360743`; random-restart R2 HC converged to the same
  `.019390791170` optimum once; Rphi random restarts `.6039–.6116`.
- **Best R2 improved by factor ~2.08** vs witness (`.04043→.01939`), but
  is still **3.08× above n9 R2 `.006290758767`**. Rphi best `.5970` is
  above witness `.662` but still above n9 `.429682791149`. No R2/Rphi≤0;
  no below-n9 values.
- Key mechanism: swap [3,4] changes R_J from −.0032347 to −.0209309 and
  R2 to .0193908 while E[a],C_full,target,D unchanged. Rphi-opt order
  raises R_J to .111944 and lowers Rphi to .597011 with R2 .164495.

## 2. Coverage and limits

- Evaluated **2,200 unique coordinate permutations** (out of12!);
  coverage: all66 single swaps; greedy R2/Rphi hillclimbs; 2 SA runs×120
  steps; 3 random starts×2 objectives×6 hillclimb steps. D-trie evaluation
  ~0.005–0.01s per permutation; total~18s.
- Not exhaustive over S12; no claim of global order minimum; no exact
  algebraic certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged. Non-product witness remains above n9 baseline.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase45/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/bin/python3 -B -W error scripts/01_order_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_order_search.py` → `outputs/01_order_search.json` | witness verify; D149 order evaluator; all66 swaps; R2/Rphi hillclimbs; SA; random restarts; best permutations/values/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- Witness verified exactly (D149, R2 .040428933615, Rphi .661998980405).
- Best order R2 `.019390791170` at `[0,1,2,4,3,5,6,7,8,9,10,11]`;
  best order Rphi `.597010956279` at `[0,1,2,5,6,4,3,7,8,9,10,11]`.
- Both still far above n9 `.006290758767/.429682791149`; no R2/Rphi≤0;
  coverage2,200 permutations, nonexhaustive; no exact certificate; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
