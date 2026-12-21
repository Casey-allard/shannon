# lq-p1-w01 — d=5 Lovász-field variance minimization and deep-void insertion

**Status: finished (Round 1).** **Best verified M at d=5: 367 (the read-only
seed, re-verified; NOT an improvement). No 368-point 0-conflict witness was
found; no `witness_d5_M368_*.json` was produced.**

## Assignment

Direct discrete lower-bound record assault for d=5, starting from
`seeds/d5_M367.txt` (M=367, read-only). Target: a verified 0-conflict
368-point set in `Z_7^5`, which would certify `Theta(C7) >= 368^(1/5) =
3.259639438693 > 3.2588407547461085`. Every intermediate M=367 object below
is labelled NOT beating the certified baseline.

## Result summary (exact numbers in the captured outputs)

1. **Seed verification (exact, two independent methods).**
   `verify_witness.py` passes: M=367 distinct integer points in `[0,6]^5`,
   0 conflicts by (A) big-integer bitmask over all 242 forbidden shifts and
   (B) direct pairwise cyclic Chebyshev test. `367^(1/5)=3.257865966784 <
   3.2588407547461085`: the seed itself does **not** beat the baseline.
   The seed is maximal: 0 insertable points.
2. **Observables** (exp143/exp144 **absent** from the checkout; only
   `COMMON_BRIEF.md` mentions them — observable reconstructed from definition):
   - `K_box = 1_{-1,0,1}` on `Z_7`; `B_I(x) = (1_I * K_box^{⊗5})(x)` = number
     of points of `I` in the cyclic box `x + {-1,0,1}^5` (exact integer).
   - `c1 = 1/(2 cos(pi/7)) = 0.5549581320873712`; weighted Lovász kernel
     `W = δ_0 + c1 (δ_1 + δ_{-1})` (same support `{-1,0,1}`, PSD with zero
     eigenvalue at frequency ±3); `L_I(x) = (1_I * W^{⊗5})(x)`.
     `L_I(x)=1` for every `x ∈ I`; mean `|I|/θ(C7)^5 = 0.913065563552`.
     (`exp143`/`exp144` might have normalised differently; both integer box
     count and c1-weighted field are reported so the evidence is unambiguous.)
3. **Field distribution for the M=367 seed over all 16807 points**:
   - `B_I`: min 1, max 10, mean 5.306181948, var 2.628213702,
     histogram `{1:374, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787,
     8:948, 9:205, 10:68}`; quantiles 0/1/5/25/50/75/95/99/100% =
     1,1,3,4,5,6,8,9,10.
   - `L_I`: min 0.223553397158, max 1.265765962764, mean 0.913065563552,
     var 0.009547939332, std 0.097713557565; counts below 0.7 = **512**,
     below 0.5 = 82, below 0.3 = 5; 2355 points have L >= 1-1e-9
     (367 of them are the seed points, where L=1 exactly).
4. **Insertable points** (`B=0 ⇔ L=0`): **0**.
   **Deep interstitial voids** (`L < 0.7`): **512**, including all insertable
   points (none). They form **one** connected component under Chebyshev
   adjacency; type histogram of `(n_1,...,n_5)` (numbers of seed points in
   the 3^5 box at each Hamming weight) and all 512 records are in
   `output_seed_analysis.json`. The seed stabilizer in `(D_7)^5 ⋊ S_5` is
   trivial (1 translation, 1 sign flip, 1 coordinate permutation, 1 affine
   map), so the 512 voids are 512 singleton orbits.
   The 374 points with `B=1` are the 367 seed points plus 7 external points
   with a unique conflicting seed point (listed in
   `output_structure_local.txt`).
5. **Local optimality of the seed (exact).** Every one-point removal admits
   max 1 independent insertion (no (1,2)-swap); exhaustive all-pairs removal
   max α(C)=|R| (no (2,3)-swap); freezing each void's neighbor set R=S(x)
   (502 distinct R) gives α(C)=|R| in every case (no improvement).
   `output_structure_local.json`.
6. **Variance-minimization single-relocation moves** (`variance_moves.py`):
   all admissible one-point relocations of the M=367 seed were evaluated
   exactly (only the 7 external B=1 candidates; any other vertex conflicts
   with at least two seed points). Greedy steepest descent on `Var(L_I)`:
   **2 moves**, `Var(L) 0.009547939332 -> 0.009117198603`,
   `Var(B) 2.628213702 -> 2.613576943869`, then no admissible variance-lowering
   relocation; no insertable point appeared. Descent on `Var(B_I)` reaches the
   same final field values after 2 moves and also stops. Final M=367 sets saved
   as `intermediate_descent_L_M367.txt` / `..._B_M367.txt` and re-verified
   0-conflict by both methods (still M=367, NOT a record).
   The integer-field variance floor for mean 5.306182 is 0.212435; the seed
   is far from it, but single relocations cannot move it materially.
7. **Other probes (no improvement)**:
   - `greedy_probe.py`: 60 randomized-greedy independent sets (random vertex
     order) have sizes 230..249, mean 239.38, max **249**; `greedy_best.txt`
     verified 0-conflict (M=249, not a record).
   - `subspace_probe.py`: 8 systematic 343-point linear subspaces
     `H={(a,b,c,f(a,b,c),g(a,b,c))}` avoiding `{-1,0,1}^5\{0}` were found
     (`H_bad_forbidden=0`); for each, 4 randomized greedy extensions added
     **0** points (H + box already covers the torus), so every one is a
     saturated M=343 independent set. `output_subspace_probe.json`.
8. **Blockers / what was not run**: the harness restart interrupted the
   search phase before a full swap/LNS variance-minimization campaign
   (e.g. iterative destroy-and-repair / simulated annealing) could be run.
   No `variance_search.py` was executed or saved; the only variance search
   that ran is the exact single-relocation descent in `variance_moves.py`.
   There is no proof that M=368 is impossible; this is negative search
   evidence only.

## Files (all paths relative to this directory)

Scripts (all runnable with the pinned interpreter):
- `seed_analysis.py` -> `output_seed_analysis.json`, `output_seed_analysis.txt`
- `structure_local.py` -> `output_structure_local.json`, `output_structure_local.txt`
- `variance_moves.py` -> `output_variance_moves.json`, `output_variance_moves.txt`,
  `intermediate_descent_L_M367.txt`, `intermediate_descent_B_M367.txt`
- `greedy_probe.py` -> `output_greedy_probe.json`, `greedy_best.txt`
- `subspace_probe.py` -> `output_subspace_probe.json`
- `verify_witness.py` -> `output_verify.txt`, `output_verify_intermediate.txt`
  (two-method exact verifier; `--selftest` fixture PASS in `output_verify.txt`)

Documentation / evidence contract:
- `README.md`, `submission.json`

No witness file is claimed: no `witness_d5_M368_*.json` exists.

## Reproduce

```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error seed_analysis.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error structure_local.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error variance_moves.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py \
  ../../../../../seeds/d5_M367.txt intermediate_descent_L_M367.txt \
  intermediate_descent_B_M367.txt greedy_best.txt
```
(`seed_analysis.py` is deterministic; `subspace_probe.py` is deterministic
except for the greedy RNG seed which is fixed to 777; `greedy_probe.py` uses
numpy default_rng(20261221).)
