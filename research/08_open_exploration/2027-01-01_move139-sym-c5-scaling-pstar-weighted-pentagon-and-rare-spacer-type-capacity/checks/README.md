# Move 139 Independent Checks

All three scripts run strictly single-threaded locally with zero warnings under `-W error`:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move139-sym-c5-scaling-pstar-weighted-pentagon-and-rare-spacer-type-capacity/checks/<script>.py
```

- `check_track1_m4_nplus_dual_and_sym_m_scaling.py` (`71.12s`, `PASS`): Independent Lagrangian dual PSD audit of `m = 4` `N_+ + TH' + Galois` (`0.403046`, `gap = 2.05e-8`), parity-block ablation across `max_r = 0..4` and `{0,4},{0,1,4},{0,3,4}`, and exact collapsed `Sym^m(V_+) + Galois` (+ `PairCap`) scaling across `m = 2, 4, 6, 8, 10`. Outputs [`../data/track1_results.json`](../data/track1_results.json).
- `check_track2_pstar_weighted_pentagon_primal_and_dual.py` (`213.86s`, `PASS`): Exact `HiGHS` MILPs (`k = 1..4`), `S_k`-symmetric MILPs (`k = 4..8`), rare-spacer MILPs (`k = 4..12`), and weighted BLS (`k = 4, 5`) on $P^* = C_5[359,19,8,8,348]$, plus exact weighted `TH`/`TH'`/split-`TH'_3`/`N_+` duals at `k = 2` and `S_3`-reduced `k = 3`. Outputs [`../data/track2_results.json`](../data/track2_results.json).
- `check_track3_rare_spacer_fixed_type_capacity.py` (`31.89s`, `PASS`): Exact Marton $\lambda(C_5, p_{\mathrm{opt}})$ and spacer-injectivity bounds across $P^*$, $P_R$, and `eps = 0.01..1.0`, plus exact constant-type shell capacities $\alpha(C_5^{\boxtimes k}[T_k(t)])$ (`k = 4..8`, `40` shells). Outputs [`../data/track3_results.json`](../data/track3_results.json).
