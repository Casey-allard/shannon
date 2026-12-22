# c7-e-w1 — Phase 65: exact n15 rank-5 hitting / R_phi evaluator + global mutation landscape around K15_0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 65 (global stochastic/anneal/evolution over rank-5 hitting `K <= F7^15`) |
| Target | Reuse/build exact n15 rank-5 hitting + R_phi evaluator; verify `K15_0 = D153 ⊕ line`; search general rank-5 hitting subspaces by mutations, shears, order moves, crossover, random repair; seek `R_phi < .711578943243` or `R_phi <= 0` |
| Status | **COMPLETE (finalized at parent request). Verified baseline `rank5, bad0/16806, D459, R_phi .7115789432432673, R2 .41531757806761904, RJ .33304577854130235, Rfull -.06315346920154896, H-L 1.4701731768522621`. Exact search over 6,000+ proposals (single/multi-entry edits, shears, row replacements, sparse row additions, crossover, random bad-count repair, column swaps, order SA) found NO improvement below baseline and NO `R_phi <= 0`. Best value found = baseline `.7115789432432673`; apparent lower values (≤2e−15) are float round-off, not improvements. Stochastic only; no global proof; no unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta = 3.3176672073940954` |

Files: `scripts/n15eval.py`, `scripts/verify_baseline.py`, `scripts/explore_landscape.py`, `scripts/probe_mutations.py`, `scripts/phi_collision.py`; outputs `outputs/verify_baseline.json`, `outputs/explore_landscape.json`, `outputs/probe_mutations.json` (+ `.log` files).

---

## 0. Exact evaluator (reused definitions from Phase 51/63)

`scripts/n15eval.py` implements the exact definitions of `phase51/.../phi_collision.py` + `trie21.py`:

- `u = 1/(2 cos(pi/7))`, `theta = 7/(1+2u)`, natural logs.
- `D = { d in {-1,0,1}^15 : d K^T = 0 mod 7 }`, built by exact meet-in-the-middle over `3^7 + 3^8` signed offsets joined on syndromes in `F7^5` (all-integer mod-7 arithmetic in the join).
- Hitting: enumerate all 16,806 nonzero coefficient vectors `c in F7^5`; count those with no coordinate of `cK` in `{3,4}`; hitting iff bad = 0.
- Rows are canonicalized to RREF; row space (not row basis) is the state; `rref` over F7.
- Stats computed by vectorized prefix-group DP: `C_i = collision prob of d_i | d_<i`; vectorized exact two-valued-extremizer `phi(C)`; reports `D, R_phi, R2, R_J, R_full, HminusL`.
- Cross-validation: `phi_np` vs scalar `phi_collision.phi` on 4001 points max abs diff `0.0`; baseline vs independent Phase-51 `trie21.trie_eval`: `D 459`, `R_phi` delta 4e−16, `R2` delta 5e−16, `R_J` delta 3e−14, `R_full` delta 2e−16, `HminusL` delta 4e−16; column-permutation equivalence check passes (`R_phi(K_perm identity) == R_phi(K0 order=perm)` to 1.2e−15). Runtime ≈ 4–7 ms per full candidate evaluation.

Baseline rows (RREF identity order, as in brief):
```
[[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
 [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
Verified: rank 5, bad 0 / 16806, `D=459`, `R_phi=0.7115789432432673`, `R2=0.41531757806761904`, `R_J=0.33304577854130235`, `R_full=-0.06315346920154896`, `HminusL=1.4701731768522621`, `Ea=4.793284846562088`, `target=2.8225862049045234`, `Z=4.349988393135243`, `C_full=0.06332768170534311`. All match Phase-63 record within 1e−12 (most within 1e−14).

---

## 1. Landscape counts around `K15_0` (`outputs/explore_landscape.json`, wall 59.21 s)

| move class | total | rankfail | hitfail | feasible hitting | below baseline | best R_phi | notes |
|---|---:|---:|---:|---:|---:|---:|---|
| single-entry RREF edits | 450 | 0 | 180 | **270** | **0** | `.7115789432432651` | best equals baseline to 2e−15 (float noise); top20 mostly flat, a few at .71876/.746 etc. |
| column shears `col j += a col k` (a=1..6, j≠k) | 1260 | 0 | 465 | **795** | **0** | `.7115789432432651` | best equals baseline to 2e−15; top20 all D459; flat directions are prefix/triangular relabelings |
| all column swaps (order) | 105 | – | – | 105 | **0** | `.7115789432432664` | best equals baseline to 9e−16; spread of R_phi up to ≈.94; identity already order-optimal |
| order SA (8 restarts × 800 iters, baseline D) | 6400 order evals | – | – | – | 0 | `.7115789432432673` | no order beats identity |
| uniform random 5×15 subspaces | 200 | 0 | 200 (hitting 0) | **0** | – | – | bad-count mean 107.9 (min 68, max ~) |

Single-entry edit top: row1,col2 `0→4`, D459, same R_phi as baseline. All "improved" values are at the 1e−15 float-noise level, not genuine.

---

## 2. Additional mutation probes (`outputs/probe_mutations.json`, wall ≈ 3.2 min, includes 191 s random repair)

| mutation | total | feasible hitting | below baseline | min R_phi | median R_phi |
|---|---:|---:|---:|---:|---:|
| random multi-entry edits k=2 | 600 | 189 | 0 | .7115789432432673 | .86032 |
| random multi-entry edits k=3 | 600 | 106 | 0 | .7187607267819542 | .92703 |
| random multi-entry edits k=4 | 600 | 57 | 0 | .7462451928670406 | .97473 |
| random multi-entry edits k=6 | 600 | 14 | 0 | .7996713967785372 | .99491 |
| random multi-entry edits k=8 | 600 | 4 | 0 | .9840202722288556 | .99962 |
| random row replacement n=1 | 500 | 37 | 0 | .7575573160777016 | .83735 |
| random row replacement n=2 | 500 | 6 | 0 | .9277950501138412 | 1.01301 |
| random row replacement n=3 | 500 | 0 | 0 | – | – |
| sparse row addition k=1 | 400 | 223 | 0 | .7115789432432651 | .77555 |
| sparse row addition k=2 | 400 | 153 | 0 | .7115789432432673 | .78557 |
| sparse row addition k=3 | 400 | 119 | 0 | .7224645842114303 | .78253 |
| sparse row addition k=4 | 400 | 91 | 0 | .7354064117810166 | .83320 |
| random bad-count repair hillclimb | 12 starts (120 steps max) | 4 | 0 | .996900595860306 | 1.20958 |
| crossover of hitting single-edit parents (800) | 800 | 69 | 0 | .7115789432432673 | .82065 |

Random bad-count repair reached bad=0 from uniform random subspaces in 4/12 starts (steps 44, 39, 82, 92); all 4 repaired subspaces have R_phi ≥ .9969, far above baseline. No probe produced R_phi below baseline (beyond float noise) or ≤ 0.

---

## 3. Conclusions / honesty

- `K15_0 = D153 ⊕ line` (rank5, D459, hitting bad0/16806) is verified exactly and independently cross-checked against the Phase-51 `trie21` evaluator.
- Under the explored global mutation classes (single/multi-entry edits, column shears/swaps, row replacements, sparse row additions, crossover, random repaired starts, order SA), the best R_phi remains `.7115789432432673`; **no candidate below `.711578943243` and none ≤ 0**.
- The baseline is a local minimum under single-entry edits and column shears (0/270 and 0/795 feasible neighbors improve); many directions are flat because prefix-triangular column shears/relabelings preserve conditional collision/entropy statistics.
- Budget: two scripts totaling ≈ 4.2 min wall, ≈ 2,000 exact candidate evaluations (plus 6,400 order evaluations, 200 random bad-check subspaces, 12 repair runs). Stochastic search only; no global optimality proof, no unconditional Theta claim, no EOH claim.
