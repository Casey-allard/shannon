# `r2_p6_w07` — Gate v8 Graph Harness (`K_2..Paley(17)` & `G_27`)

Reusable, self-verifying Python 3.15 graph harness for Pod 6 (`pod6_redteam`). **Not a candidate functional** (`is_candidate: false`, `gate_passed: false`).

## Run

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

Executed cleanly under Python 3.15.0 (`numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0`) with **zero warnings** in **5.7697 s**, writing [`output.json`](output.json).

## Exact / Discrete Results (`computer-assisted (exact arithmetic)`)

- **18 base graphs constructed and self-verified:** `K_2`, `Kbar_2`, `Kbar_3`, `Kbar_4`, `P_3`, `C_4`, `P_6`, `C_5`, `C_7`, `Cbar_7`, `C_9`, `Cbar_9`, `C_13`, `Pet` (`SRG(10,3,0,1)`), `Petbar` (`SRG(10,6,3,4)`), `Cbar_7 sqcup K_1` (isolated vertex `7`), `Paley(17)` (`SRG(17,8,3,4)`, self-complementary via `x -> 3x mod 17`), `G_27` (`SRG(27,10,1,5)` from the 27 lines).
- **4 Gate v8 strong products:** `C5_sq` (`n=25, m=100`), `C7_sq` (`n=49, m=196`), `C9_sq` (`n=81, m=324`), `C7_x_Cbar7` (`n=49, m=343`).
- **Exact `alpha(G)` and `omega(G)`** verified via bitmask branch-and-bound with explicit witnesses on all 18 base graphs (`G_27`: `alpha=6, omega=3`; `Paley(17)`: `alpha=3, omega=3`; `C_13`: `alpha=6, omega=2`; `Pet`: `alpha=4, omega=2`; `Petbar`: `alpha=2, omega=4`; `Cbar_7 sqcup K_1`: `alpha=3, omega=3`).
- **Exact Haemers certificate for `G_27`:** `M = I_27 - A(G_27)` is a valid zero-on-non-edges fitting matrix with exact rank **7** over `Q` (`fractions.Fraction` Gaussian elimination), `F_5`, and `F_7`.
- **33 verified co-homomorphisms `G <= H`** (homomorphisms `Gbar -> Hbar`), including all 10 Gate v8 mandatory monotonicities, all 3 equivalences (`P_3 <=> Kbar_2`, `C_4 <=> Kbar_2`, `P_6 <=> Kbar_3`), `C_5 <= Petbar` (`[0, 2, 7, 8, 6]`), `Cbar_7 <= Petbar`, `Cbar_9 <= Petbar`, `C_5 <= Paley(17)`, `Kbar_4 <= G_27`, and `Kbar_3 <= Cbar_7 sqcup K_1`.
- **14 proved non-co-homomorphisms `G </= H`** via complete backtracking search (`C_5 </= Cbar_7`, `C_7 </= C_5`, `C_9 </= C_7`, `Cbar_7 </= Cbar_9`, `Pet </= C_7`, `Petbar </= C_5`, `Kbar_3 </= Cbar_7`, `Kbar_3 </= Cbar_9`, `Kbar_3 </= Petbar`, `Kbar_4 </= C_7`, `Kbar_4 </= Paley(17)`, `Kbar_2 </= K_2`, `Cbar_7 sqcup K_1 </= Cbar_7`, `Cbar_7 sqcup K_1 </= C_5`).

## Numerical Results (`CLARABEL` KKT-Certified Lovasz `vartheta`)

All 22/22 primal-dual `CLARABEL` (`tol=1e-10`) solves returned `status="optimal"` with zero warnings, satisfying every Gate v8 receipt threshold (`min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`):

- Worst `min_dual_eig`: `-2.196e-10` (`C_9`)
- Worst `max_eq_residual`: `4.069e-10` (`C_9`)
- Worst `duality_gap`: `1.831e-10` (`Paley(17)`)
- Worst `|vartheta_clarabel - vartheta_analytic|`: `9.236e-10` (`G_27`)
- Additivity: `|vartheta(Cbar_7 sqcup K_1) - (vartheta(Cbar_7) + 1)| = 3.871e-11`
- Complement duality on `K_2*Kbar_2`, `C_5^2`, `C_7*Cbar_7`, `C_9*Cbar_9`, `Pet*Petbar`, `Paley(17)^2` all match `n` within `<= 1.0e-7`.

## Gate v8 Baseline & Pod 6 Tolerance Finding

- **Analytic Lovasz `vartheta`:** passes all Gate v8 lower bounds, monotonicities, submultiplicativity, and complement duality checks; intentionally **fails** both Gate 3 strict inequalities (`C7_below_vartheta: false`, `Cbar7_above_vartheta: false`).
- **Raw `CLARABEL` primal `vartheta` (`tol=1e-10`):** passes complement duality and fails Gate 3 as expected, but interior-point jitter (`~1e-11..1.77e-9`) trips Gate v8's tight `LOWER_BOUND_EPS=1e-14` (`Kbar_2, Kbar_3, Kbar_4, P3, C4`) and `mono_eps=1e-12` (`C4_le_Kbar_2`, `P6_le_Kbar_3`, `C7_sq`, `C9_sq`, `C7_x_Cbar7`). SDP-based candidate evaluators with exact tight anchors should supply exact/analytical values for elementary graphs or note numerical jitter.

## Files

- `graph_harness.py` — reusable graph constructor, SRG/Haemers, `alpha`/`omega`, co-homomorphism, and `CLARABEL` KKT Lovasz `vartheta` library.
- `script.py` — runnable verification suite producing `output.json`.
- `output.json` — full captured outputs, witnesses, and per-graph `solver_receipt` objects.
- `submission.json` — machine-readable tournament submission record.
- `README.md` — this summary.
