# Phase 71 w1 final (STOP/FINALIZE on parent order)

- Baseline / final best: n18 rank 6, pivots [0,1,2,3,5,9], hitting bad 0/117648, D 2069
- R_phi = 0.8201487036600299 (Decimal70 0.820148703660028165857767889573380878146407734779547047446448609530295)
- R2 = 0.5210083565049737, R_J = 0.3715502260715797, R_full = -0.3661345472349429
- Improvement found below baseline (>1e-10) or R_phi<=0: NONE. Best remains baseline.
- Closest distinct valid candidate: R_phi 0.8201487036600281, delta -1.776e-15 (FP tie), D 2069, R2 0.5210083565049728.
- Secondary (not R_phi record): best-R2 candidate D2069 R_phi 0.8313728647252483, R2 0.4826573306572155, R_J 0.342945820921742, R_full -0.3661345472349442; independent lib66 rank6/bad0/D2069 verified.

## Wave-1 counts (stopped ~00:41:58; direct/order/lifter from last atomic checkpoints)
- direct roles 0-3: proposals 18319, valid evals 5779, repairs 1019 attempted/50 ok, rankfail 36, hitfail 12437, chains 42, accepted 1529, improvements 0; walls 281.37/269.83/269.12/280.89 s
- wide-kick role 6: complete 239.02 s; kick_trials 23, random_trials 15, random_hits 7, penalty_evals 7256, proposals 640, valid 173, improvements 0
- order SA w8+w10: order_evals 24026 (12025+12001), chains 24, accepted 5990, improvements 0; walls 281.74/281.84 s
- lifter w9: polls 251, candidates_seen 313, lifts_attempted 313, valid_lifts 313, improvements 0; wall 278.60 s
- polish w11: complete 98.08 s, 1 round, 612 order moves + 432 single-entry + 1836 shears, feasible 612/205/324, improvements 0
- sign scan w18: complete 36.04 s, tried 443, valid 371, hitfail 72, improvements 0
- distinct candidate subspaces across states: 211; recorded improvement milestones: 0

## Final best rows
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]

## Validation
06_validate_candidate: ALL checks true (rank6 RREF canonical/equal lib66, bad 0/117648 lib66 + pure-Python scalar, D set/weights equal 2069, fast vs lib66 R_phi/R2 1e-11, Decimal70 vs fast 1e-12).
