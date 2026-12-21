# Round-2 Pod 2 context — independent V_Q model validation & m11 falsifier/support

**Task:** `task-42` (tree `tree-a7e8c2de89848c9d`), lead `qd-pod2`, existing roster
`qd-pod2` + `qd-p2-w01..w23` (24 agents; **no new agents**).  Write **only** under
`runs/round2/pod2_vq_model_cert/agents/<your-agent>/`.

**Campaign root** (paths contain spaces):
`/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough`

## Mission (from lead / `SYNC_01.md` §6)

Stop bulk GNS polishing (best residual `1.6388e-6`, ~6 orders from `1e-12`,
drifting to uniform floor).  Support Pod 1's **V_Q-strengthened degree-4 clique
localizer model** for `alpha*(C7⊠²) <= 10`:

1. **First read Pod1's `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md`**
   when it appears (currently absent; lead messaged `qd-pod1`).  Until then use
   the concrete round-1 artifacts listed below.
2. **Independently rebuild/validate the valid `V_Q` Gram localizer `K_V` from
   first principles** (definitions, operator inequalities, reduction/orbits,
   svec convention, signs/scales, hashes, full-space 1080×1080 vs 10 reduced
   blocks).  **Report immediately to lead `qd-pod2` if `K_V` is invalid or
   misindexed — critical.**
3. Test whether any current m=11 POVM candidate / pseudo-moment can satisfy all
   strengthened constraints; evaluate the new constraints on round-1 SCS points
   and Pod-2 candidates.
4. Try to find a genuine compatible m=11 POVM code (which would falsify an
   infeasibility claim for the strengthened model) or produce independent
   primal/dual verification / falsifier for the strengthened model.
5. Keep a small exact `Q(zeta7)` cell if useful.

No loose `accepted=true`: any claim requires exact arrays/hashes and independent
checks (shared verifiers `checks/verify_lower_and_quantum.py`,
`checks/verify_rational_farkas.py`; Pod6/Pod5 tooling).  No git, no installs,
`CUDA_VISIBLE_DEVICES=""`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`,
no `__pycache__`/binaries.  Do not modify protected/old paths or other pods'
outputs.  Round-2 coordination with `qd-pod1`/`qd-pod4`/`qd-pod5` is allowed for
the V_Q model interface; do not read unrelated new pods' results before sync.

## Model definitions (read-only sources)

- Prior upper definitions: `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06/`
  — `README.md`, `notes/DEFINITIONS.md`, `clique_localizers.py` (58 KB helper code
  `build_orbits`, `build_layout`, `build_old_functionals`, `build_group_bases`,
  `build_reduced_blocks`, `_svec_rows_complex_psd`, `eval_reduced_blocks`,
  `full_K_matrices`).
- Round-1 Pod1 lead V_Q probe:
  `runs/round1/pod1_quantum_upper/agents/qd-pod1/`
  — `scripts/{build_vq_blocks.py,test_vq_block.py,debug_vq.py,debug_vq2.py,scs_vq_probe.py}`,
  `outputs/{vq_blocks.npz,vq_blocks_meta.json,vq_blocks_at_scs.json,vq_block_probe.json,vq_build3.log,scs_vq_probe.json,scs_vq_x.npz,scs_probe_x.npz,reduction_map.npz,reduction_summary.json}`.
- Prior `SYNC_01.md` §6 and Pod1 section; task-42 description.

### Exact objects

- Sites `(i,u)`, `i=0..m-1` messages, `u∈Z7²` 49 vertices; `m=11`.  Protocol:
  `H⪰0`, `Tr H=1`; `A_i^u⪰0`; `Σ_u A_i^u = H` for every i; `A_i^u A_j^v=0` for
  `i≠j`, `u~v` (equal or edge of C7⊠C7).  `τ(X)=Tr(X)/d`, `τ(1)=1`, `τ(H)=1/d≤1`.
- Clique `Q0={(0,0),(0,1),(1,0),(1,1)}`; `B_i(Q0)=Σ_{u∈Q0} A_i^u`;
  `V_Q=Σ_i B_i(Q0)`; `R_Q=H−V_Q`.
- Word space `W=span{1}∪{A_{j,x}}`, dimension `1+49m = 540` at m=11.
  Localizing/Gram block `L_P[w,w']=τ(w† P w')`, Hermitian PSD for `P⪰0`.
- Valid localizers: `L_{B_i(Q)^2}`, `L_{(H−B_i(Q))^2}`, `L_{H^2}`,
  `K_0(Q0)=[[L_{H^2},L_{H B_0(Q0)}],[L_{B_0(Q0)H},L_{B_0(Q0)^2}]]⪰0` (ten doubled
  Hermitian blocks at m=11 sizes `[42,20,12,6,24,12,24,12,48,24]`).
- **V_Q Gram localizer**
  `K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] ⪰ 0`
  (2×540 = 1080 full-space).  It is the Gram matrix of vectors `{H w}` and
  `{V_Q w}` in `τ(·)` inner product, hence valid for every true protocol.
  Also valid: `L_{(H−V_Q)^2}` (square of Hermitian `R_Q`), `L_{V_Q^2}=Σ_i L_{B_i(Q)^2}`
  because `B_i B_j=0` for i≠j and all vertices in Q0 pairwise confusable.
  **INVALID / do not impose:** `L_{R_Q}` (i.e. `Σ_i B_i(Q)⪯H` / `R_Q⪰0` is false
  for non-uniform H; prior explicit m=2 counterexample in DEFINITIONS.md); only
  `Tr V_Q ≤ Tr H` survives.  Check none of the exported blocks secretly assume
  `R_Q⪰0`.
- At `m=11`: symmetry group `G=S_m×Aut(C7²)`; stabilizer `H0=S_{m−1}×D4(Q0)`,
  `D4(Q0)` order 8 with vertex multiplicities `(A1,A2,B1,B2,E)=(10,3,6,6,12)`.
  Copies: triv `(1,1,1,1,2)`, std `(m−2,m−2,m−2,m−2,2(m−2))`.  Full `K` dim
  `Σ copies·irrep dims = 1080`.
- Reduced block svec rows: total **13,552**; row-major `√2` realified svec,
  `A_row = −R` for SCS/Clarabel form `Ax+s=b` per `vq_blocks_meta.json`.
  `vq_blocks.npz` keys `R0..R9`, float32, each shape `(rows, 4957)`.

## Known numerical diagnostic (to be independently reproduced, NOT a claim)

At round-1 SCS candidate `scs_probe_x.npz` (x_full via `reduction_map.npz`):
`K_0` min eig ≈ `−1.6e-17`; `K_V` full 1080×1080 min eig ≈ `−0.0426222975`
(Pod1 union reduced min eig same to ~5e-11).  After adding the 10 `K_V` blocks to
the tightened K-lift, one bounded SCS run (158 s, 3875 iters, not converged)
gave `p≈1.6974e-4` (vs `0.0204078` without V_Q), dual bound `+8.49e-5`, min PSD
eig `−1.28e-5` — diagnostic only.  Round 2: validate whether the strengthened
model is actually infeasible at m=11 (high precision/dual/Farkas) or find a valid
primal/actual m=11 code.

## Deliverables per agent

`agents/<agent>/`: `README.md`, `submission.json` with keys `agent`, `pod="pod2_vq_model_cert"`,
`assignment`, `claim`, `status`, `best_residual` (or numeric key metric),
`scripts`, `outputs`, `files`, `notes`; runnable scripts/ and captured outputs.
Reply concisely with numeric result + evidence paths.  **No `<1e-12`/certificate
overclaim; label diagnostics honestly.**

## CRITICAL UPDATE (lead, 2026-12-21): exported VQ rows sign-inverted

Independently confirmed by qd-pod2, qd-p4-w12, qd-p2-w23: in the Pod1 round-2
export `VQ_full_Apsd_rowmajor.npz` (also colmajor and red4208 via A@T / row perm)
the last 13,552 rows (the 10 `VQ:*` blocks) equal **+R_k** where
`VQ_blocks_rowmajor.npz` has `R_k x = svec(K_V(x))`, while `b_psd = 0` on those
rows and the conic convention is `A x + s = b`, `s ∈ K` (old 22 blocks correctly
store `A=-R`).  Hence slack on VQ rows is `-R_k x = -svec(K_V(x))`, so the
exported system enforces **K_V(x) ⪯ 0** (invalid), NOT the valid K_V(x) ⪰ 0.
Round-1 `agents/qd-pod1/scripts/scs_vq_probe.py` stacked `Vrows=R` with b=0 too,
so its p≈1.70e-4 is a sign-flipped-model artifact and must not be used as
evidence.  Valid model: negate the VQ tail rows (`A_vq=-R`, b=0); old blocks
unchanged.  qd-pod1 notified to re-export corrected hashes.  Pod2 lead is running
an independent sign-corrected SCS diagnostic (`agents/qd-pod2/scripts/lead_corrected_scs.py`).
Do not cite pre-fix numbers as valid-model evidence.
