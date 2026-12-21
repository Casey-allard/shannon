# Phase 1 / Pod S / c7-s-w2 — H3 (bounded submultiplicativity) of rho_2

**Write scope:** this directory only (`runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/`).
**Status:** complete phase-1 submission (2026-12-21), no git, no writes elsewhere.
**Input read-only:** phase0 dir `runs/phase0/pod_s_spectral/w2_graphlimit_corner/`, campaign
`PHASE0_SYNTHESIS.md`, lead/w1 messages on supermultiplicativity.

## Bottom line

1. **rho_2 implemented independently** (generic + exact symmetry reduction under a
   subgroup of Aut(G) + an exact translation-Fourier block diagonalization for
   `C_n boxtimes C_n`).  Verified: `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(Kbar_n)=n`,
   `rho_2(K_n)=1`.
2. **Target values:** `rho_2(C5^2)=5` **exact** (sandwich `alpha=5 <= rho_2 <= theta=5`);
   `rho_2(C5 x C7)=7` (exact `alpha=7` by MILP; SCS `6.9999973`; `theta=7.418529`);
   `rho_2(C7^2) in [10, 11.0069157]` (alpha 10 exact MILP; theta exact squared);
   `rho_2(G27)=6=alpha(G27)` (theta 9), `rho_2(KG(n,2))=alpha` for n=5,6,7,
   `rho_2(complement of triangle-free Mycielski H_k)=2=alpha` for k=0..3.
3. **Supermultiplicativity is PROVED** (independently; agrees with lead/w1):
   `rho_2(G boxtimes H) >= rho_2(G) rho_2(H)` via the Schur/Hadamard product of the two
   product pseudoexpectation moment matrices.  Also **`rho_2 <= theta`** (level-1
   projection is the theta SDP).
   Hence `R(G,H)=rho_2(G boxtimes H)/(rho_2(G)rho_2(H)) >= 1`, and
   `R(G,H) <= d(G)d(H)` with `d(G)=theta(G)/rho_2(G)`.
4. **H3 with C=1 is FALSE**: `R(C5,C5)=5/4` exactly (rho_2(C5^2)=5>4=2*2).
   Data: `R(C5,C7)=7/6 ~ 1.1667`; `R(C7,C7) in [10/9, theta(C7)^2/9=1.2229]`;
   all pairs of graphs on <=4 vertices have `R=1` exactly (perfect graphs);
   `R(C5^2,C5^2)=1` exactly (`rho_2(C5^4)=alpha=theta=25`).
5. **Boundedness of R (H3 with finite C) is OPEN.**  In all computed cases
   `R <= 1.25`; the largest observed `d=theta/rho_2` is `1.5` (G27).  Some families have
   `rho_2=alpha` while `theta` grows (Mycielski complements: theta 2.236,2.400,2.529,2.639
   for 5,11,23,47 vertices, rho_2=2 throughout), so `d` is not obviously bounded by a
   small constant.  No explicit sequence with growing R was found; no proof of a finite
   constant C either.  The exact forced lower bound is `C >= 5/4`.
6. **Logical status for Theta(C7):** only `liminf_n rho_2(C7^n)^{1/n} < theta(C7)` is
   needed for an upper bound (then Zuiddam gives a spectral point in the window).  H3
   gives Fekete existence and a quasi-spectral point, but cannot be used with a constant
   C that violates `C >= 5/4`; finite-level thresholds are in `submission.md`.

## Files

- `submission.md` — full phase-1 write-up (proofs, tables, open lemma).
- `scripts/rho2_lib.py` — independent rho_2 (generic, invariant, utilities).
- `scripts/fourier_block.py` — exact translation-Fourier block diagonalization of the
  1030x1030 C7^2 moment SDP into 49 small blocks.
- `scripts/01_verify_small.py` — core verification.
- `scripts/02_targets_c5sq_c5xc7.py` — C5^2 and C5 x C7 targets (exact alpha + SDP).
- `scripts/02b_target_c7sq.py` — C7^2 target (MILP alpha + Fourier-block SDP).
- `scripts/03_small_and_ratios.py` — small-graph table and ratio table.
- `scripts/05_families.py` — cycles, complements, Kneser, G27, Mycielski complements,
  Paley families: `theta`, `rho_2`, `d=theta/rho_2`.
- `outputs/01_verify_small.json`, `02_targets_c5sq_c5xc7.json`,
  `02b_target_c7sq.json` (if the C7^2 SDP finishes; otherwise status/bounds in submission),
  `03_small_and_ratios.json`, `05_families.json`.

## Reproduce

```bash
cd runs/phase1/pod_s_spectral/w2_h3_submultiplicativity
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_small.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_targets_c5sq_c5xc7.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_small_and_ratios.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_families.py
# C7^2 (heavier; translation-Fourier block SDP):
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02b_target_c7sq.py
```
