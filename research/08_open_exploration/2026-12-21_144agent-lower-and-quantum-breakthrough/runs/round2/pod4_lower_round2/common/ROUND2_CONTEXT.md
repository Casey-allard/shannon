# Round-2 lower-half context (R2-6, task-33, tree-cf3b9aaf4be9b9c1)

Read `SYNC_01.md` §R2-6 at the campaign root first.  Campaign root (relative to
repo root):
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`.

## Hard rules (Round 2)

- **Write ONLY under**
  `runs/round2/pod4_lower_round2/agents/<your-agent-name>/`
  (for the lead: `.../agents/lq-pod4-lower/`).  The shared `common/c7sq.py` and
  context files in this round2 dir are read-only for workers.
- Round-1 artifacts are now read-only inputs (read anything you need; do not
  modify round1, old tournaments, protected paths, or other pods).
- No git, no GPU (`CUDA_VISIBLE_DEVICES=""`), no installs, exact Python
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- `alpha*(C7⊠²) in {10,11}` is still open.  **Manifest an m=11 `povm_code` only
  if an explicit rho/beta (or effects/vectors) ensemble is independently verified
  with all residuals `< 1e-12`** (Hermiticity/PSD 1e-9, completeness 1e-9,
  Gram/orthogonality 1e-12, trace 1; shared verifier
  `checks/verify_lower_and_quantum.py`, schema `povm_code`).  Anything weaker is
  a numerical near-candidate / control only.
- `povm_code` schema reminder: `effects` is the **beta ensemble**
  (`sum_u effects_i^u = rho`, `effects_i^u effects_j^v = 0` on confusable pairs
  `i≠j`); optional `vectors` (m,49,r) satisfy `effects = w w^H`; `sites` all 49
  vertices in effect-axis order (`c7sq.VERT`); `graph="C7 strong C7"`;
  `data.sha256` = sha256 of the `.npz` bytes; claim_type `povm_m11_code` only
  accepted for m=11, otherwise `povm_control`.

## Exact problem

`common/c7sq.py` (copied unchanged from round1): `VERT`, `M` (441 ordered
confusable pairs), `verify_ensemble(rho, betas)`, `save_candidate`,
`rank_one_objective`, `frame_to_betas`, `hash_array`, exact rational helpers.

Exact general PSD beta ensemble at rank r:
`rho` r×r PSD trace 1; `beta_i^u` r×r PSD for i=0..10, u=0..48;
`sum_u beta_i^u = rho` for every i; `beta_i^u beta_j^v = 0` for i≠j and
confusable u,v (u=v or edge of C7⊠²).
General block-frame form: `N=49K`, rows indexed (u,k), `W_i=Q_i diag(lam)`,
`Q_i^*Q_i=I_r`, `rho=diag(lam^2)`, `MK=M kron ones(K,K)`,
`Fo=2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2`.  `K=r` is complete for general PSD
beta; `K=1` is the restricted one-vector-per-site frame ansatz.

## Round-1 near-candidates to polish (read-only source paths)

Round-1 lower root: `runs/round1/pod4_quantum_alpha/lower/`.
- Best overall saved candidate: W05 general POVM r=5 complex
  `agents/lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz`
  (`rho`,`betas` 11×49×5×5), independent residual metric
  `cross_product_fro_max = 4.8617e-5` (far above 1e-12); also `povm_5_real_best`
  5.12e-5, `povm_4_real_best` 6.45e-5, `povm_3_cplx_best` 9.62e-5.
- W02 PGD general-PSD r=3:
  `agents/lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz` (cross max
  7.14e-4), `pgd_r3_free_s0_final.npz` (7.75e-4); PGD formulation in
  `.../scripts/ap_dr_general.py`.
- W07 factor-rank s=2 general PSD beta r=9..12:
  `agents/lq-p4l-w07/outputs/psd_best/best_psd_r{9..12}_s2.npz` with keys
  `Y` (11,49,r,2), `rho`; beta_i^u = Y_i^u Y_i^{u*}; cross residual
  2.86e-4..4.95e-4.
- W11 best general-K block frames: `agents/lq-p4l-w11/outputs/arrays/*.npz`
  (`rho`,`A`,`betas`); best Fo r3..8 = 0.44445..0.14135, best W11 r8 K4
  `blockframe_r8_K4_warm_seed20270121.npz`.
- W01 best frames r3..12: `agents/lq-p4l-w01/outputs/best_frames/r{03..12}_best.npz`
  (Q,lam,W,rho).
- W03/W10 SDP/spectral notes: theta=theta'=11.0069156990; m≤11 from HS-Gram;
  m=12 infeasible; no exclusion of m=11.

## Upper-half GNS rank-16 near-candidate (post-sync readable; read-only)

Round-1 upper W08: `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/`.
- `README.md` §1.1 and `falsifier.py` (`gns_extraction` block) describe the GNS
  multiplication-operator extraction from the degree-3 SCS m=11 p=0.0005
  pseudo-moment `outputs/baseline_m11_x_p0.0005.json`.
- For d=4 (r=d²=16): extracted 16×16 `G_a` are all PSD (min eig +1.63e-6), all
  message sums equal a single PSD `H0` (Tr=0.462238, `H0` min eig +8.0e-5,
  `max_i||H_i-H0||=8.7e-17`), but max confusable `||G_(0,u)G_(1,v)||_F = 4.895e-6`
  raw (2.29e-5 after rescaling Tr H0=1) -> NOT exact.  GNS matrices were NOT
  saved in round1; regenerate them from `falsifier.py` logic into your own
  round2 outputs and normalize `rho = H0/Tr(H0)` for `common.verify_ensemble`.
- d=5 (r=25) and d=6 (r=36) extractions have tiny negative eigs (~-2e-6) and
  cross ~8.8e-6; also near-feasible.

## Deliverables per worker (Round 2)

`README.md`, `submission.json` with keys `agent, pod="pod4_lower", claim,
status, scripts, outputs, files, falsifier, closed_bucket_avoidance`, runnable
`scripts/`, captured `outputs/` (JSON/logs/arrays+manifests as appropriate).
Report improved best residual per rank/method and explicit paths; if any
candidate reaches `< 1e-12`, verify with `common.verify_ensemble`, save explicit
arrays via `common.save_candidate`, message lead immediately, and prepare a
`povm_code` manifest for `checks/verify_lower_and_quantum.py`.
