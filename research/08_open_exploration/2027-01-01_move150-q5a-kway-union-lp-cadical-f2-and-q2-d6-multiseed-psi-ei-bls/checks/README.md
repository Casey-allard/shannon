# Move 150 Checks

- `check_track1a_q5a_kway_union_lp.py` — Unrestricted-$|N_\cup|$ $k$-way neighborhood-union intersection LP (`C_5^{*2} == 5.0` calibration, `U_5`/`U_49` realization verification, `K_4`/`V_14` containment links, `Z_P` virtual meets).
- `check_track1b_q5a_cadical_f2.py` — Lossless `K`-clamped Tseitin-XOR CNF encoder + single-threaded remote `/usr/bin/cadical` runner on `wick` (mandatory `5/5` calibrations, `warm_Sk4_K3` sanity check, `Hmin143_K3`/`Hmin194_K4` live targets, unconditional temp cleanup).
- `d6_psi_bls.c` — Single-threaded C99 `psi_bls` engine implementing exact $O(M)$ signed $\phi_1^{\otimes d}$ `E_I`-guided `1-1` plateau selection (`pg ∈ {-1, 0, +1}`). Compile transiently into `scratch/` and delete before commit.
- `check_track2_q2_d6_multiseed_and_psi_bls.py` — `d=4` `3×3` `psi_bls` calibration, `16 × 25s` multi-seed coprime sweep (`d6_v2_bls`), `5 × 45s` `d=6` signed `E_I`-guided A/B test, and `25` anisotropic 3D/4D slab-cavity `HiGHS` MILPs.
