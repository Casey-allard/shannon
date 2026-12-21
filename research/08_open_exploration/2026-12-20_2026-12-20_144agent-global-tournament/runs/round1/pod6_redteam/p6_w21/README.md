# `p6_w21` — Species 1 Audit Protocol (Global-vs-Local & `C_5` Over-Kill)

**Pod:** `pod6_redteam` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` (audit infrastructure)

Standalone, zero-shared-code Species 1 audit checklist ([checklist.json](checklist.json)) and automated validator ([script.py](script.py)) closing three gaps left open by `checks/verify_candidate.py` v7.

## Files
- `checklist.json` — machine-readable 5-pillar protocol (A–E, 22 checks mapped to Buckets 1–28).
- `script.py` — standalone validator (does NOT import `verify_candidate.py`, `calibration_suite.py`, or any candidate evaluator).
- `output.json` — captured verification run (`9` `C_5` controls, `5` staged `C_7` records, exact GLS deletion table, `v7` bypass demo, `14/14` synthetic self-tests).
- `submission.json` — tournament submission record.

## Run
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --out output.json
# Audit an external Species 1 claim JSON:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --audit path/to/claim.json
```

## Summary of What Is Proved vs Exact Arithmetic vs Numerical

### 1. Proved (written proof) — Pillar A: `O(1)`-Vertex Deletion Kill (Bucket 27)
For vertex-transitive $G = C_7^{\boxtimes d}$, $y = (\vartheta(G)/7^d)\mathbf{1} \in \operatorname{TH}(G)$. Deleting any $D$ with $|D| \le (k-1)3^d$ and restricting the GLS PSD moment matrix to $S = V \setminus D$ gives $y|_S \in \operatorname{TH}(G[S])$, hence:
$$\vartheta(C_7^{\boxtimes d} \setminus D) \ge \left(1 - \frac{|D|}{7^d}\right)\vartheta(C_7)^d \ge \left(1 - (k-1)\left(\frac{3}{7}\right)^d\right)\vartheta(C_7)^d.$$
At $k-1=1$, exact GLS lower bounds at $d=2,3,4$ are `8.985237, 33.642745, 117.065010` — matching `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E1 exactly.

### 2. Computer-Assisted (exact arithmetic) — Pillar C: `(3/7)^d` Separation & `v7` Bypass
Exact `fractions.Fraction` baselines `(3/7)^d` and strict `v7` thresholds (`*(1 + Fraction(1e-9))`):
- `d=4`: `81/2401` (`0.033735943357`) — GLS `del_1` LB `117.065010`, `del_2` LB `112.977826`
- `d=5`: `243/16807` (`0.014458261439`) — GLS `del_1` LB `396.131266`, `del_2` LB `390.319874`
- `d=6`: `729/117649` (`0.006196397759`) — GLS `del_1` LB `1325.249007`, `del_2` LB `1316.986036`
- `d=7`: `2187/823543` (`0.002655599040`) — GLS `del_1` LB `4412.400192`, `del_2` LB `4400.651427`

**Gap caught in `verify_candidate.py` v7:** `m_d = 2*(3/7)^d` (e.g., conditioning on `k-1=2` vertices) **passes** `v7`'s inequality at `d=5,6,7` while still vanishing at rate `3/7`. Check `C3_anti_constant_multiple_scaling` flags flat `m_d / (3/7)^d` ratios, and `A2_no_o1_vertex_deletion` hard-kills `O(1)`-vertex deletion.

### 3. Computer-Assisted (exact 0-conflict + FFT diagnostics) — Pillar B: `C_5` Control Bank
All 9 `C_5^{2,4,6}` codes are exact integer 0-conflict independent sets achieving `M = sqrt(5)^d` (`Phi_d = Psi_d = 1.0`, `E_edge = 0.0`, `B_0` power `= 0.0`, `ham_wt1` share `= 0.0`):
| Code | `d` | `M` | Coset | `F_5` rk | Stab | `E_add/M^3` | `wt<=3` | `>0.5M` |
|---|---|---|---|---|---|---|---|---|
| `C5^2_linear` | 2 | 5 | True | 1/2 | 5 | 1.0000 | 1.000000 | 4 |
| `C5^4_linear` | 4 | 25 | True | 2/4 | 25 | 1.0000 | 0.333333 | 24 |
| `C5^4_keyed_flat_cal` | 4 | 25 | False | 3/4 | 5 | 0.3600 | 0.466667 | 4 |
| `C5^4_keyed_flat_double` | 4 | 25 | False | 3/4 | 5 | 0.4880 | 0.466667 | 24 |
| `C5^4_two_slope` | 4 | 25 | False | 3/4 | **1** | 0.5392 | 0.386667 | 24 |
| `C5^6_linear` | 6 | 125 | True | 3/6 | 125 | 1.0000 | **0.096774** | 124 |
| `C5^6_keyed_flat_prod` | 6 | 125 | False | 4/6 | 25 | 0.3600 | 0.122581 | 24 |
| `C5^6_keyed_flat_nested` | 6 | 125 | False | 5/6 | 5 | **0.1296** | 0.110968 | **4** |
| `C5^6_keyed_flat_full` | 6 | 125 | False | 5/6 | 5 | 0.1498 | 0.110968 | 24 |

### 4. Exact Verification of Staged `C_7` Record Codes
- `d4_108`: `M=108` (`rate=3.223709795471`, `M/vartheta^4=0.8914407337`)
- `d5_367`: `M=367` (`rate=3.257865966784`, `M/vartheta^5=0.9130655636`)
- `d6_1109`: `M=1109` (`rate=3.217278013254`, `M/vartheta^6=0.8316385746`; map §6 E3 records `M=1118` elsewhere, not staged in prompt list)
- `d7_3670`: `M=3670` (`rate=3.230263938885`, `M/vartheta^7=0.8295380727`)
- `d7_3686`: `M=3686` (`rate=3.232272032089`, `M/vartheta^7=0.8331545875`)

### 5. What Was Killed / Self-Tested (`14/14` PASS)
All 13 adversarial traps hard-failed on the exact expected checks: `trap_01` (`(3/7)^d` boundary), `trap_02` (`2*(3/7)^d` `v7` bypass — caught by `A2` + `C3` warning), `trap_03` (`1e-12` rounding cheat), `trap_04` (empirical record-only mislabel), `trap_05` (degree-2 RLT-2 saturation), `trap_06` (coset linearity), `trap_07` (`E_add/|I|^3 >= 0.25`), `trap_08` (nontrivial stabilizer), `trap_09` (`ham_wt1 > 0`), `trap_10` (refuted R1 full-rank premise), `trap_11` (`B_0` leakage > 0), `trap_12` (`alpha_ub(C_7^7) <= 3600 < 3686`), `trap_13` (heavy-mode fraction >= 0.2). One compliant synthetic schema passed with 0 failures and 0 warnings.

### 6. Honest Limits
- This tool does **not** prove or refute any new upper bound on $\Theta(C_7)$; `is_candidate=false`.
- FFT diagnostics (`add_energy_over_M3`, `b0_power`, `Phi_d`, `Psi_d`) use float64 (residuals `< 1e-10`), while zero-conflict checks, `F_5` affine rank, coset tests, stabilizer orders, and `(3/7)^d` thresholds are exact integer/rational arithmetic.
