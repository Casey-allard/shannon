# c7-e-w2 submission — H_B research summary (Phase 100)

**Status:** finalizing; **no counterexample**. Scope correction enforced: `H_B` is over functionals nonzero on `W=span(D_B)`, NOT literal `V=ker K_B` (literal is 1 via annihilators).

## Certified facts

1. Independent D_B build: sizes 7721 / 22755 / 355543; rank K 7/8/10; dim W 13/14/19 (strictly below dim V 14/16/20).
2. Thresholds: `c12=0.068175732940405814250...`, `H_thr12=0.931824267059595949...`; `c21=0.01054039427658678866...`, `H_thr21=0.9894596057234132...`.
3. Search (hillclimb/ILS, seed 1000201) finds **Hmax = 0.909081019973525 for all three B**, attained by `a=e_i+e_j` on two A-block coordinates (physical (1,6) n21, (4,9) n24new, (10,15) n30new). Exact Decimal: `P_bad=0.09091898002647505 > c12` (margin 0.022743247086...). No counterexample.
4. Rigorous forced-zero branch-and-bound certificate for c12 (`closed_end=0`, no counterexample):
   - **n21: PROVED** (emax3, nodes 3205, closed_leaf 74, closed_end 0; 0.032 s C++).
   - **n24new: PROVED** (emax3, nodes 15239, closed_leaf 284, closed_end 0; 0.248 s C++).
   - **n30new: not closed** by this member at finalize (run reached >4M nodes, closed_end 0, no counterexample; not a proof).
5. For rank(U|_W)>=2, β-annihilator argument gives expected gain `<= δ_A(1−P_bad)−loss_min_A P_bad <0` if `P_bad>c_A`; hence certified B=n21,n24new exclude improvement for outer A=n21/n12. **n30new relies on heuristic Hmax only here.**
6. rank(U|_W)<=1 handled separately: rank0 exact additive; rank1 reduces to effective rank1 functional on W (p-raise/fixed-point analysis, not H_B). Pure annihilators a∈W^⊥ lie in this separated case. No rank1 p-raise claim asserted.

All scripts/outputs under `scripts/` and `outputs/`; see README.md and submission.json.
