# Phase 60 submission — NEW n12 R_phi record .565016543059 via independent random/evolutionary search

**Worker:** c7-s-w2 (task-240, tree-6be26c8968d658d3).

## Verified new record
K12 RREF rows (4×12,F7):
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
**rank4, hitting True all2400 nonzero/0bad, D153.
Rphi=.5650165430592464 < D141 .5692533082091198 (Δ−.004236765150);
R2=.3432971489908172,RJ=.25736918678560894,Rfull−.14757344989641386,
Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124675.**
Independent direct3^12 enumeration+trie_lib.eval_D matches exactly. Provenance
anneal2 K6r2 lineage, RREF. EC=[.556706433843,.591846534834,.541617478245,
.924832076191,.547904651755,.794501520745,1,1,1,1,1,1]; D weight hist in
`02_witness_verified.json`.

## Search diversity/counts
Seeds D141,D149,D171,Kstar²,K6r²; 3500 random coordinate permutations;12 random
penalty-anneal trials→3 novel random hitting subspaces (best Rphi .749081256683,
worse); anneal hitting-rejection walks5 seeds×4 reps900 steps; single-entry/
column-swap mutations SA. **11,973 valid hitting subspaces evaluated (all
distinct RREF),52.4s**, best improved .565016543059. Also best sampled R2
.02766333635717766 at a separate K in `01_search.json`. No Rphi≤0.

## Caveats
Stochastic/evolutionary not exhaustive; no crossover/full order optimization
around new record/repair annealing beyond rejection; no counterexample claim;
all numeric double; no exact certificate; no finite-only Theta(C7) claim; no
all-n proof.

## Files
- `scripts/01_search.py`
- `outputs/01_search.json`, `02_witness_verified.json`, `03_summary.json`,
  `run.log`
