# `r2_p4_w27` — Gate v8 Counterexample Library Validator & Manifest Index

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)  
**Primary output:** [`gate_v8_ce_index.json`](gate_v8_ce_index.json) (mirrors stdout captured in [`output.json`](output.json))

## Exact Command

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w27/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w27/output.json
```

Runtime: `0.9337 s` under Python `3.15.0` (exit code `0`, zero warnings).

## Dual Exact Verification Methods

1. **Method A (`bitmask_zq_d` / `bitmask_adj`):** Exact Python arbitrary-precision integer bitmasks checking coordinate bounds, uniqueness, and zero conflicts across $\mathbb{Z}_q^d$ strong-product neighborhoods (or general-graph adjacency bitmasks).
2. **Method B (`numpy_all_pairs_lee` / `numpy_adj_submatrix`):** Exact vectorized NumPy chunked all-pairs Lee distance $\min(|u_j - v_j|, q - |u_j - v_j|) \le 1$ with strict upper-triangle masking (or symmetric, loopless adjacency submatrix check).
3. **Self-tests (`7/7` PASS):** Positive and adversarially mutated cases (`pos_C5_sq_M5`, `neg_C5_sq_conflict`, `neg_C5_sq_duplicate`, `neg_C7_sq_out_of_range`, `pos_Cbar9_ind2`, `neg_Cbar9_edge`, `cohom_P6_le_Kbar3`).

## Verified Results (`r2_p4_w17..r2_p4_w26`)

- **Workers scanned:** `10/10` `present_with_artifacts` (`0` missing, `0` empty); all 10 have both `submission.json` and `output.json`.
- **Total verified entries:** `64/64` PASS (`0` failed, `0` method disagreements).
  - **28** independent-set / cycle-power witness entries (**27** unique canonical SHA-256 witnesses):
    - `r2_p4_w17`: `C9_sq` `M=18` (`02b695482b0b`), `C11_sq` `M=27` (`a82432e232dc`)
    - `r2_p4_w18`: `C13_sq` `M=39` (`19c4de497c48`), `C15_sq` `M=52` (`cbf434e9deb1`)
    - `r2_p4_w19`: all 15 graphs (`K_2`, `Kbar_2`, `Kbar_3`, `Kbar_4`, `P_3`, `C_4`, `P_6`, `C_5`, `C_7`, `Cbar_7`, `C_9`, `Cbar_9`, `C_13`, `Pet`, `Petbar`) with adjacency matrices matching first-principles constructors and independently recomputed maximum independent sets
    - `r2_p4_w20`: `Cbar7_sqcup_K1` (`M=3`), `C7_x_Cbar7_sqcup_K1` (`M=10`), and diagonal `Delta` (`M=7`)
    - `r2_p4_w21`: `Paley17` (`SRG(17,8,3,4)` exact match, `M=3`, `[0, 3, 6]`)
    - `r2_p4_w22`: `G27` (`SRG(27,10,1,5)` exact match, all `72/72` unique size-6 independent sets double-verified)
    - `r2_p4_w23`: `st70_k5_w5_3670_bfs.txt` (`C7_d5`, `M=367`), `witness_p4_w09_d7_3674.txt` (`C7_d7`, `M=3674`), and `witness_p4_w09_d7_3674_ids.txt` (`C7_d7`, `M=3674`, decoded big-endian base-7; canonical SHA-256 `e315b0b53999da66e81ff121b006c81fe765ae4efa871f308b90ff833c0abcc3` matches coords file identically)
    - `r2_p4_w24`: `witness_d7_3565.json` (`C7_d7`, `M=3565`, `3a83390acca8`)
  - **36/36** co-homomorphism maps $G \le H$ (`Gbar -> Hbar`) PASS across `r2_p4_w19`, `r2_p4_w20`, and `r2_p4_w21`.
  - **1/1** cross-check PASS (`coords_txt_equals_decoded_base7_ids_txt` on `r2_p4_w23` `d=7 M=3674`).
- **Gate v8 library coverage:** `22/26` expected graphs covered directly from `r2_p4_w17..r2_p4_w26`. Missing as explicit witness entries in this range: `C_11`, `C5_sq`, `C7_sq`, `C7_x_Cbar7`.

## Scope & Honest Limitations

- **Proved / exact (computer-assisted):** Zero-conflict verification of all 28 witness entries (including all 72 sixers of `G_27`), exact canonical graph adjacency matches, exact SRG parameter checks for `Paley(17)` and `G_27`, all 36 co-homomorphism checks, and exact base-7 ID-to-coordinate equivalence for `d=7 M=3674`.
- **Stats-only summaries not re-enumerated from disk coordinates:** `r2_p4_w25/output.json` (Shearer cube-injection audit on staged `d=4..8` records) and `r2_p4_w26/output.json` (Round-2 Exclusion 3 `P_3^d` local Lovász-field `Phi_I(x)` exact `Z[gamma]` audit) store summary/algebraic tables rather than standalone coordinate array files, and are recorded transparently in `skipped_files`.
- **Not a candidate:** This directory validates and indexes finite witnesses and counterexample graphs only; it makes no asymptotic $\Theta(C_7)$ upper-bound claim.
