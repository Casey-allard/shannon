# Phase 39 / Pod S / worker `c7-s-w1` — general 7D hitting subspace K≤F7^21 via greedy cover

**Write scope:** only `runs/phase39/pod_s_spectral/w1_general_covers/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**FOUND a genuine general n21 7D hitting subspace.** Systematic generator `G=[I7 | C]` with 14 extra columns from a set-cover greedy over `B^7\{0}` (B={0,±1,±2}) gives **0 bad among all 823542 nonzero codewords**. First greedy trial reached residual0 exactly after 14 columns; no local-search fallback needed. MITM D21 size **9533**; D-trie evaluation:
```
R2=+1.082317860029, R_phi=+1.594580738673, R_J=+.786685063193,
R_full=-.927891573025, E[a]=8.334282935661, target=4.907747566648,
C_full=.018688330383, H−L21=2.058242447593>0.
```
No R2/Rphi drop below n9 .006290759 or direct minima .050201623; both positive (huge). R_full negative is an allowed relaxation failure only; actual H−L positive. No finite-only Θ claim.

## 1. Greedy cover construction (`outputs/01_explore_greedy.json`, ~69 s)

- Bad set after first7 columns I7: all nonzero a∈B^7, |A|=**78124**.
- Candidate pool 12000: 8000 uniform random F7^7 + 4000 sparse (support1–4, values1..6).
- Exact greedy: at each of 14 steps evaluate coverage of all candidates on remaining uncovered bad points; pick max; deterministic tie first. Residual counts after each step:
  `[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]`.
- Chosen extra columns (rows of C^T; each a·c must hit):
  `[[0,2,0,0,0,0,0],[0,3,0,0,0,0,0],[0,5,2,0,0,0,0],[0,0,3,0,0,0,0],[0,6,6,0,0,0,2],[0,5,1,0,0,0,4],[0,3,6,0,0,3,3],[0,3,3,0,0,5,0],[0,1,0,5,0,6,6],[0,6,3,4,0,2,1],[5,6,5,4,0,0,5],[4,5,0,1,0,2,3],[3,5,2,6,2,0,0],[6,3,5,3,4,1,3]]`.
- Greedy took ~36 s for first coverage matrix due 78124×12000 evaluation; remaining steps fast/shrinking; total69 s. No randomized restarts/local moves needed after first success (task local search not exercised).
- Note many early columns have zero entries; still full rank overall via I7 and hitting verified directly.

## 2. Exact verification (`outputs/02_verify_hitting_eval.json`, ~4.5 s)

- G is 7×21 `[I7 | C]`; enumerated all 7^7=823543 coefficient vectors a; exactly one zero (a=0), **823542 nonzero**, **hitting_bad=0** (every nonzero has some codeword coordinate in {3,4}).
- `K∩{0,±1}^21={0}` follows from hitting; K dim7 rank G=7; |K⊥|=7^14=678,223,072,849 exact P21.

## 3. D21 MITM and metrics

D21={d∈{0,±1}^21: G d=0}. MITM split10+11: 3^10=59049 left syndromes, 3^11=177147 right; match right syndrome = −left:
- **D size=9533**; max|G D^T mod7|=0; weight histogram in JSON; `Z/7^14=θ^-21` implied (weights u1^wt); E[a]=8.334282935661; target=4.907747566648; C_full=.018688330383.
- D-trie/prefix-DP stats (Phase36 evaluator): EC levels, R_J, R2, R_phi, R_full saved in JSON.
- **All quantities**: R2 **+1.082317860029**, R_phi **+1.594580738673**, R_J **+.786685063193**, R_full **−.927891573025**. R2/Rphi positive but far above n9 R2 .006290758767 / Rphi .429682791149 and above best direct n21 R2 .050201623218; no drop or counterexample. Rfull negative is already-refuted relaxation positivity; actual gap H−L21=14ln7−21lnθ=2.058242447593>0.
- D npz saved `outputs/n21_greedy_D.npz`.

## 4. Search/limits

One systematic greedy run with fixed pool succeeded; random/greedy non-systematic and local moves not separately run; coverage search over candidate pool not exhaustive optimality proof, but hitting property is **exact full 823542 check**. No R2/Rphi≤0; no all-n proof; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_explore_greedy.py` — greedy cover (~69 s; writes chosen columns).
- `scripts/02_verify_hitting_eval.py` — full hitting verify, MITM D21, stats (~4.5 s).
- `outputs/01_explore_greedy.json`, `02_verify_hitting_eval.json`, `n21_greedy_D.npz`, `summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no `__pycache__`.
