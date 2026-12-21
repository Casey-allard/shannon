# p6_w17 — Species 2 Co-Homomorphism & Monotonicity Audit Protocol

**Pod:** `pod6_redteam` | **Role:** Audit tool (`is_candidate: false`) | **Runtime:** `0.308s` (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`)

## Purpose

A runnable adversarial test checking any Species 2 functional $\phi$ against the exact Vrana (P4) **co-homomorphism monotonicity** preorder:
$$G \le H \iff \exists \text{ graph homomorphism } \varphi : \overline{G} \to \overline{H}$$
(distinct non-adjacent vertices of $G$ map to distinct non-adjacent vertices of $H$). Every Vrana spectral point must satisfy validity $\phi(G) \ge \alpha(G)$, normalization $\phi(K_1)=\phi(K_2)=1,\ \phi(\overline{K}_m)=m$, monotonicity $G \le H \implies \phi(G) \le \phi(H)$, and equivalence equality $G \equiv H \implies \phi(G)=\phi(H)$.

Because this is a diagnostic red-team audit protocol (not a proposed $\Theta(C_7)$ upper bound), it does not claim membership in or escape from Buckets 1–28 (closest reference buckets: `[1, 2, 3, 16, 24]`, plus pre-tournament `9805c248` and `E5_T3` kills).

## Files

- [`script.py`](script.py) — Exact co-homomorphism solver + independent witness verifier, preorder/Hasse builder, live LP/SDP benchmark suite, and reusable `--audit-json` / `--audit-manifest` CLI.
- [`output.json`](output.json) — Complete captured preorder matrices, verified witness maps, exact non-existence proofs, graph invariants, and all 10 benchmark audit reports.
- [`submission.json`](submission.json) — Tournament submission metadata matching `SUBMISSION_TEMPLATE.json`.

## Usage

```bash
# Full exact preorder build + 10-functional adversarial self-test suite (writes output.json)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

# Audit any external Species 2 values JSON ({graph: number_or_fraction} or {"values": {...}})
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
  --audit-json candidate_values.json [--tol 1e-12] [--json-out report.json]

# Audit a tournament candidate manifest.json (runs evaluator under 60s timeout)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
  --audit-manifest manifest.json [--tol 1e-12] [--json-out report.json]
```

Exit code is `0` when all validity/normalization/monotonicity/equivalence checks pass and `2` when any violation is found.

## What Is Proved / Exact (`computer-assisted (exact arithmetic)`)

1. **Exact graph invariants** ($\alpha, \omega, \text{odd girth}(\overline{G}), \chi(\overline{G})$) computed with verified witnesses for all 14 graphs (`K1, K2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P4, P6, C5, C7, Cbar7, C9, Pet`), plus supplemental complements (`Cbar5, Cbar9, Petbar`).
2. **Core-7 preorder `{K2, P6, C5, C7, Cbar7, C9, Pet}`:**
   - **20 / 42** distinct ordered pairs hold (all verified by `verify_cohom_witness` + transitivity composition check).
   - Equivalence classes: 7 singletons.
   - Hasse covering relations & verified maps $\varphi : \overline{G} \to \overline{H}$:
     - `K2 <= Cbar7`: `[0, 0]`
     - `Cbar7 <= C5`: `[0, 2, 0, 2, 4, 1, 3]`
     - `C5 <= P6`: `[0, 2, 2, 4, 0]`
     - `P6 <= C7`: `[0, 0, 4, 4, 2, 2]`
     - `C7 <= C9`: `[0, 0, 2, 2, 4, 4, 6]`
     - `C7 <= Pet`: `[0, 0, 1, 1, 2, 2, 3]`
   - **Exact incomparability:** `C9 <= Pet` is **false** (exhaustive backtrack, 671 nodes) and `Pet <= C9` is **false** (exhaustive backtrack, 2,476 nodes).
3. **Extended-14 preorder (`Core-7` $\cup$ `{K1, Kbar_2, Kbar_3, Kbar_4, P3, C4, P4}`):**
   - **98 / 182** distinct ordered pairs hold.
   - Equivalence classes: `{K1, K2}`, `{Kbar_2, P3, C4, P4}`, `{Kbar_3, P6}`, `{Kbar_4}`, `{C5}`, `{C7}`, `{Cbar7}`, `{C9}`, `{Pet}`.
   - Forced values for every spectral point: `K1 = K2 = 1`, `Kbar_2 = P3 = C4 = P4 = 2`, `Kbar_3 = P6 = 3`, `Kbar_4 = 4`.
   - Hasse covers: `K1 <= Kbar_2 <= Cbar7 <= C5 <= Kbar_3 <= C7 <= Kbar_4 <= {C9, Pet}` (exact witnesses in `output.json`).
   - Exact forced chain:
     $$1 = \phi(K_2) \le 2 = \phi(\overline{K_2}) = \phi(P_3) = \phi(C_4) = \phi(P_4) \le \phi(\overline{C_7}) \le \phi(C_5) \le 3 = \phi(\overline{K_3}) = \phi(P_6) \le \phi(C_7) \le 4 = \phi(\overline{K_4}) \le \phi(C_9), \phi(\text{Pet}).$$
4. **CLI exit-code self-check:** Verified `--audit-json` with exact rational strings on a `phi_rect` subset (exit `2`, 4 violations: `P4<=Kbar_2`, `P6<=Kbar_3`, `C5<=Kbar_3`, `Cbar7<=Kbar_3`) and exact `chi_bar_f` (exit `0`, 98 pairs checked, 0 violations).

## What Is Only Numerical (Solver-Verified)

- Lovász $\vartheta(G)$ SDP values via `cvxpy` + `CLARABEL` (primal and dual solved independently; max error against exact closed-form anchors across all 14 graphs is `1.40e-08`; positive-control tolerance `5e-8`).
- LP values via `scipy.optimize.linprog` (`highs`) for $\bar\chi_f$, $\phi_{\mathrm{rect}}$, and $\phi_{\mathrm{OH}}$ (tolerance `1e-9`).
- Complement-reflection mixture $F_t(G) = \vartheta(G)^{1-t}\vartheta(\overline{G})^t$ evaluated from CLARABEL $\vartheta$ values at `t = 0.01` and `t = 0.03` (tolerance `5e-8`).

## Benchmark Results — What Passed and What Was Killed

| Functional | Audit | Val | Nrm | Mono (14) | Mono (Core-7) | Eqv | Strict G2/G3? | Key Witness / Kill |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `lovasz_vartheta_sdp` | **PASS** | 0 | 0 | 0 | 0 | 0 | no | Control: `C7=3.31767`, `Pet=4.0` |
| `fractional_clique_cover_chi_bar_f` | **PASS** | 0 | 0 | 0 | 0 | 0 | no | Control: `C7=3.5`, `Pet=5.0` |
| `independence_number_alpha` | **PASS** | 0 | 0 | 0 | 0 | 0 | no | Monotone, but fails Gate 2 (`C5=2 < sqrt(5)`) |
| `phi_rect_9805c248_B` | **FAIL** | 0 | 0 | 11 | 0 | 2 | no | Killed: `P4<=Kbar_2 (3>2)`, `P6<=Kbar_3 (5>3)`, `Cbar7<=Kbar_3 (14/3>3)`, `C7<=Kbar_4 (7>4)` |
| `phi_OH_9805c248_A` | **FAIL** | 0 | 0 | 1 | 1 | 0 | no | Killed: `Cbar7<=C5 (7/3>2)` (also fails Gate 2) |
| `F_t_reflection_t0.01_9805c248_I` | **FAIL** | 5 | 4 | 5 | 0 | 3 | YES | Killed: `P6=2.987861<3`, `Kbar_2=1.986185<2`, `K2=1.006956>1=K1`, `Pet=3.981244<4` |
| `F_t_reflection_t0.03_9805c248_I` | **FAIL** | 5 | 4 | 5 | 0 | 3 | YES | Killed: same structural failures, larger gaps |
| `log2_hardcore_I_G_lam1_E5_T3` | **FAIL** | 0 | 1 | 13 | 1 | 3 | no | Killed: `Cbar7<=C5 (3.906891>3.459432)`, `P4<=Kbar_2 (3>2)`, `P6<=Kbar_3 (4.392317>3)` |
| `synthetic_v6_gate_spoof` | **FAIL** | 0 | 0 | 6 | 1 | 2 | YES | Killed: `P3=2.15>2`, `C4=2.05>2`, `P6=3.30>3` |
| `synthetic_core7_spoof` | **FAIL** | 0 | 0 | 6 | 4 | 0 | YES | Killed: `C5=4.20>P6=3.0, C7=3.29, C9=4.05, Pet=4.0` |

**Why both sets are needed:** `phi_rect` has `0` monotonicity violations inside Core-7 alone (`1 <= 14/3 <= 5 <= 5 <= 7 <= 9, 10`) yet fails **11** monotonicity and **2** equivalence checks once the `Kbar_m` anchors (`Kbar_2, Kbar_3, Kbar_4, P3, C4, P4`) are included. Conversely, `phi_OH` satisfies all `Kbar_m` anchor equalities yet is caught directly by the Core-7 edge `Cbar7 <= C5` (`7/3 > 2`).
