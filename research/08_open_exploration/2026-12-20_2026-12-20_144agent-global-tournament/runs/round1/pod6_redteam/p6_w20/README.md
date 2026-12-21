# p6_w20 — Extended Species 2 Submultiplicativity & Independence Audit Protocol

**Pod:** `pod6_redteam` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` (`gate_passed: false`, red-team verifier)

## Scope

[script.py](script.py) extends the frozen 60-second baseline gate (`checks/verify_candidate.py`, v7) with exact `fractions.Fraction` adversarial checks beyond v7's three product pairs (`C5_sq`, `C7_sq`, `C7_x_Cbar7`), and can be run standalone (`--candidate <json>` accepting raw value dicts, `{"values": ...}`, or `verify_candidate.py` `gate_result.json` files).

### What is proved / exactly verified here
- **Exact small & cross-product independence numbers** (explicit 0-conflict witnesses **and** exhaustive branch-and-bound upper bounds inside [script.py](script.py)):
  - `alpha(C_5) = 2`, `alpha(C_7) = 3`, `alpha(Cbar_7) = 2`
  - `alpha(C_5^2) = 5` (witness `[(0,0),(1,2),(2,4),(3,1),(4,3)]`, 10 pairs, 0 conflicts)
  - `alpha(C_7 x C_5) = 7` (witness `[(0,0),(1,2),(2,0),(3,2),(4,4),(5,1),(6,3)]`, 21 pairs, 0 conflicts)
  - `alpha(C_5 x Cbar_7) = 4` (witness `[(0,0),(0,1),(2,0),(2,1)]`, 6 pairs, 0 conflicts)
  - `alpha(C_7 x Cbar_7) = 7` (diagonal witness, 21 pairs, 0 conflicts)
- **Exact zero-conflict lower-bound verification on `C_7^{boxtimes d}`** (read-only repository witnesses, all checked pairwise in [script.py](script.py)):
  - `d=2`: `10` (`45` pairs, 0 conflicts — `external/c7_proof_bundle/certificates/witness_k2_10.json`)
  - `d=3`: `33` (`528` pairs, 0 conflicts — `external/c7_proof_bundle/certificates/witness_k3_33.json`)
  - `d=4`: `108` (`5,778` pairs, 0 conflicts — staged `witness_REPAIRED_d4_108_from107_108v.json`)
  - `d=5`: `367` (`67,161` pairs, 0 conflicts — staged `witness_W55555_M367v.json`)
  - `d=6`: `1109` (`614,386` pairs, 0 conflicts — staged `witness_wa_d6_func_1109.txt`; `1109 > 33^2 = 1089`, excess `+20`)
  - `d=6`: `1118` (`624,403` pairs, 0 conflicts — `d6_chiral_1118_champion.json`; `1118 > 33^2 = 1089`, excess `+29`)
- **Verified co-homomorphisms** (`bar(G) -> bar(H)` checked directly): `Cbar_7 <= C_5 <= C_7` and the induced product lattice `C5_x_Cbar7 <= C5_sq <= C7_x_C5 <= C7_sq` and `C5_x_Cbar7 <= C7_x_Cbar7 <= C7_x_C5 <= C7_sq`.
- **Extended submultiplicativity & forced-product rules** (exact `Fraction` arithmetic):
  - Direct pairs: `C7_x_C5 <= C7 * C5`, `C5_x_Cbar7 <= C5 * Cbar7`, `C7_cube <= C7 * C7_sq`, `C7_cube <= C7^3`, `C7_pow4 <= C7_sq^2`, `C7_pow4 <= C7 * C7_cube`, `C7_pow5 <= C7_sq * C7_cube`, `C7_pow6 <= C7_cube^2`, `C7_pow6 <= C7_sq^3`, `C7_pow6 <= C7^6` (plus v7's three pairs).
  - Forced products (require **no** evaluation of the product graph): `C7 * C5 >= 7`, `C5 * Cbar7 >= 4`, `C7 * Cbar7 >= 7`, `C7^2 >= 10`, `C7^3 >= 33`, `C7 * C7_sq >= 33`, `C7^6 >= 1109` (`1118`), `C7_sq^3 >= 1109` (`1118`, forcing `C7_sq >= 10.378803`), and `C7_cube^2 >= 1109` (`1118`, forcing `C7_cube >= 33.436507`).

### What is cited (not re-proved here) and what is numerical
- Exact **upper** bounds `alpha(C_7^2) <= 10` and `alpha(C_7^3) <= 33` are cited from Baumert et al. (1971) / repository Lean certification; only the lower bounds `>= 10` and `>= 33` are re-verified inside [script.py](script.py).
- Lovasz `vartheta` positive control is cross-checked numerically against `cvxpy` + `CLARABEL` (`diff <= 3.42e-9`, edge residual `<= 2.50e-15` on `C_5`, `C_7`, `Cbar_7`).
- For the `9805c248` theta-controlled repair (`lambda=0.18, mu=0.01`), `0 <= a <= 1` entries use the `S=V(H)` lower bound (exact on `C_5, C_7, Cbar_7`); `a >= 1` entries (`C_7^3: a=1.203705`, `C_7^6: a=2.946237`) use exact `f = alpha` (with `1109`/`1118` lower bounds on `C_7^6`).

### What was killed / validated in the 8-case suite ([output.json](output.json), `0.0644s`)
- **2/2 positive controls passed all soundness checks** (47 checks each, failing only Gate 3): exact Lovasz `vartheta` and exact fractional Haemers `H_f^F` (Bucket 16).
- **6/6 adversarial cases caught:**
  1. `9805c248` rank homotopy (`a = 2/5`): killed by `C5_sq`, `C7_sq`, `C7_x_Cbar7`, and `C7_x_C5`.
  2. `9805c248` theta-controlled repair (`lambda=0.18, mu=0.01`): passes `n=1,2`, `C7_x_C5`, `C5_x_Cbar7`, and `C7_cube <= C7*C7_sq`; **killed** by `C7_pow6 <= C7_cube^2` (`1109 > 1089` and `1118 > 1089`) and forced-product checks.
  3. Same `9805c248` repair with `C7_pow6` omitted: **still killed** purely by `forced_product.C7cube_2_ge_1109` / `_1118` (`33^2 = 1089 < 1109 < 1118`).
  4. Synthetic deceptive case passing **100% of v7** (`v7_passed = true`): **killed solely** by `ext_submult.C7_x_C5` (`7.40 > 3.29 * sqrt(5) = 7.356664`).
  5. Synthetic deceptive case passing **100% of v7** and `C7_x_C5` (`v7_passed = true`): **killed** by `ext_submult.C5_x_Cbar7` (`4.80 > 4.762825`), `C7_sq^3 >= 1109/1118` (`10.2^3 = 1061.208`), and `C7_cube^2 >= 1109/1118` (`33^2 = 1089`).
  6. Synthetic sub-`alpha` case (including the erroneous `9805c248` extrapolation `31.52 < 33`): caught across 24 checks.

## Bucket Check
Not a `Theta(C_7)` candidate (closest referenced buckets for positive/killed controls: 1, 2, 3, 16, 25, 27).

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w20/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w20/output.json
```
