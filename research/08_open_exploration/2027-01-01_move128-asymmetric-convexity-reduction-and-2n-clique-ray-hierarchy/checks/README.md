# Independent checks — Move 128

Run locally with single-threaded hygiene and zero warnings:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/checks/check_track1_convexity_and_clique_ray_hierarchy.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/checks/check_track2_full_ll_collapse_and_h2_lift.py
```

- `check_track1_convexity_and_clique_ray_hierarchy.py`: Verifies **Theorem 128.1** (asymmetric-to-symmetric convexity reduction across `100` random weights on `C_5..C_11` and `theta(C_p, R_j) = 1`) and **Theorem 128.2** (complete `2^n`-clique-ray hierarchy `CLQ_n(C_p)` on `C_5..C_13`, `PURE-CLQ` without PSD comparison, exact LP dual certificates, exact `Fraction` Baumert vertex-cover certificates, `0` violations across `8` real codes, and min-peak flat Delsarte decay). Outputs `../data/track1_convexity_and_clique_ray_hierarchy.json`.
- `check_track2_full_ll_collapse_and_h2_lift.py`: Verifies **Theorem 128.3** (1st-order uniform-marginal & 2nd-order Move 126 curvature bounds, exact alternating-SDP cutting-plane separation on `C_7^3`, `C_7^4`, `C_9^4`, Move 117 `H_2^{fiber}` LP lift at `n = 2, 3, 4`, and `0` induced `C_5` subgraphs in `C_7^2`). Outputs `../data/track2_full_ll_collapse_and_h2_lift.json`.
