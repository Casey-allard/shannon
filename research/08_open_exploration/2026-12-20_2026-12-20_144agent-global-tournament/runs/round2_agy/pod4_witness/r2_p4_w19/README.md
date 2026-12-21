# `r2_p4_w19` — Gate v8 Exact Graph, Co-Homomorphism, and Lovász $\vartheta$ Reference Library

## Scope

Exact adjacency matrices, independence numbers, full independence polynomials, clique covers, vertex-transitivity checks, explicit verified co-homomorphism maps ($G \le H \iff \mathrm{Hom}(\overline{G}, \overline{H}) \ne \emptyset$), non-existence proofs, exact $\mathbb{Q}$ (`Fraction` $LDL^T$) primal+dual Lovász $\vartheta$ certificates, and dual-solver `CLARABEL` / `SCS` SDP receipts for:

- **Primary assigned graphs (7):** `K_2`, `P_3`, `C_4`, `P_6` ($\Leftrightarrow \overline{K}_3$), `Cbar_9`, `Pet` ($KG(5,2)$), `Petbar` ($J(5,2) = L(K_5)$)
- **Gate v8 companion graphs (8):** `Kbar_2`, `Kbar_3`, `Kbar_4`, `C_5`, `C_7`, `Cbar_7`, `C_9`, `C_13`

This is a **Gate v8 reference/counterexample library artifact** (`is_candidate: false`, `gate_passed: false`), not a candidate claiming $\Theta(C_7) < \vartheta(C_7)$.

## Files

- [script.py](script.py) — standalone verifier (runs in `0.446s` under Python 3.15 `-B -W error`)
- [output.json](output.json) — complete exact adjacency matrices, edge lists, independence polynomials, witnesses, co-homomorphisms, and SDP receipts
- [submission.json](submission.json) — structured submission record

## Summary Table

| Graph | $n$ | $m$ | VT | $\alpha(G)$ | $\omega(G)$ | $\bar{\chi}(G)$ | $\vartheta_{\text{exact}}$ | $\vartheta_{\text{CLARABEL}}$ | Abs err | Exact $\mathbb{Q}$ cert |
|---|---:|---:|:---:|---:|---:|---:|---|---:|---:|:---:|
| `K_2` | 2 | 1 | Yes | 1 | 2 | 1 | $1$ | `1.000000000014` | `1.42e-11` | Yes |
| `P_3` | 3 | 2 | No | 2 | 2 | 2 | $2$ | `2.000000000004` | `2.23e-11` | Yes |
| `C_4` | 4 | 4 | Yes | 2 | 2 | 2 | $2$ | `2.000000000016` | `1.60e-11` | Yes |
| `P_6` | 6 | 5 | No | 3 | 2 | 3 | $3$ | `3.000000000464` | `4.64e-10` | Yes |
| `Cbar_9` | 9 | 27 | Yes | 2 | 4 | 3 | $1+\sec(\pi/9)$ | `2.064177772731` | `2.55e-10` | No (cubic) |
| `Pet` | 10 | 15 | Yes | 4 | 2 | 5 | $4$ | `4.000000000170` | `1.70e-10` | Yes |
| `Petbar` | 10 | 30 | Yes | 2 | 4 | 3 | $5/2$ | `2.500000000207` | `2.07e-10` | Yes |
| `C_5` | 5 | 5 | Yes | 2 | 2 | 3 | $\sqrt{5}$ | `2.236067977549` | `4.94e-11` | No (quadratic) |
| `C_7` | 7 | 7 | Yes | 3 | 2 | 4 | $\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ | `3.317667207488` | `9.44e-11` | No (cubic) |
| `Cbar_7` | 7 | 14 | Yes | 2 | 3 | 3 | $1+\sec(\pi/7)$ | `2.109916264295` | `1.20e-10` | No (cubic) |
| `C_9` | 9 | 9 | Yes | 4 | 2 | 5 | $\frac{9\cos(\pi/9)}{1+\cos(\pi/9)}$ | `4.360089581655` | `2.21e-10` | No (cubic) |
| `C_13` | 13 | 13 | Yes | 6 | 2 | 7 | $\frac{13\cos(\pi/13)}{1+\cos(\pi/13)}$ | `6.404168562993` | `5.56e-11` | No (deg-6) |

Independence polynomials (primary graphs):
- `K_2`: `[1, 2]` (`MIS=[0]`, 2 total)
- `P_3`: `[1, 3, 1]` (`MIS=[0, 2]`, 1 total)
- `C_4`: `[1, 4, 2]` (`MIS=[0, 2]`, 2 total)
- `P_6`: `[1, 6, 10, 4]` (`MIS=[0, 2, 4]`, 4 total)
- `Cbar_9`: `[1, 9, 9]` (`MIS=[0, 1]`, 9 total)
- `Pet`: `[1, 10, 30, 30, 5]` (`MIS=[0, 1, 2, 3]`, 5 total; SRG $(10,3,0,1)$ spectrum `[-2^4, 1^5, 3^1]`; isomorphism to pentagon+star Petersen `[0,2,8,9,6,7,3,4,5,1]`)
- `Petbar`: `[1, 10, 15]` (`MIS=[0, 7]`, 15 total; SRG $(10,6,3,4)$ spectrum `[-2^5, 1^4, 6^1]`)

## Status Separation

### Computer-Assisted (Exact Arithmetic)
- All 15 adjacency matrices verified symmetric, binary, zero-diagonal; `Pet = KG(5,2)` explicitly verified isomorphic to pentagon+star Petersen; `Petbar = complement(Pet)`.
- Exact $\alpha(G)$, $\omega(G)$, $\bar{\chi}(G)$, and full independence polynomials by exhaustive enumeration.
- **21 explicit co-homomorphisms** (+4 alternates, +4 compositions) triple-verified (direct non-edge preservation, contrapositive, and homomorphism $\overline{G} \to \overline{H}$), including all 10 Gate v8 required monotonicities and the reverse maps establishing equivalences:
  - `K_2 <= Cbar_9`: `[0, 1]` (and `[0, 0]`; also `K_2 <=> K_1` vacuously, forcing $\phi(K_2)=1$)
  - `Cbar_9 <= Cbar_7`: `[0, 1, 2, 3, 4, 5, 6, 0, 1]`
  - `Cbar_7 <= C_5`: `[0, 2, 0, 2, 4, 1, 3]` (homomorphism $C_7 \to \overline{C_5}$)
  - `C_5 <= C_7`: `[0, 1, 2, 3, 4]`; `C_7 <= C_9`: `[0, 1, 2, 3, 4, 5, 6]`
  - `C_7 <= Pet`: `[0, 0, 1, 1, 2, 2, 3]`
  - `P_3 <= Kbar_2`: `[0, 0, 1]` and `Kbar_2 <= P_3`: `[0, 2]` (`P_3 <=> Kbar_2`, forcing $\phi(P_3)=2$)
  - `C_4 <= Kbar_2`: `[0, 0, 1, 1]` and `Kbar_2 <= C_4`: `[0, 2]` (`C_4 <=> Kbar_2`, forcing $\phi(C_4)=2$)
  - `P_6 <= Kbar_3`: `[0, 0, 1, 1, 2, 2]` (alt `[0, 0, 2, 2, 1, 1]`) and `Kbar_3 <= P_6`: `[0, 2, 4]` (alt `[1, 3, 5]`), establishing **`P_6 <=> Kbar_3`** and forcing $\phi(P_6)=3$
  - `P_6 <= C_7`: `[0, 0, 2, 2, 4, 4]` (alt `[0, 0, 4, 4, 2, 2]`), equal to the composition `P_6 -> Kbar_3 -> C_7`
  - Additional lower/cross anchors: `Kbar_2 <= Cbar_9` (`[0, 1]`), `Kbar_2 <= Petbar` (`[0, 7]`), `Kbar_4 <= Pet` (`[0, 1, 2, 3]`), `C_5 <= Petbar` (`[0, 1, 7, 9, 6]`), `Cbar_9 <= Petbar` (`[0, 7, 0, 7, 0, 7, 3, 4, 9]`), `C_5 <= Pet` (`[0, 0, 1, 1, 2]`)
- **11 exact non-existence checks** by exhaustive backtracking: `Cbar_7 </= Cbar_9`, `C_5 </= Cbar_7`, `C_7 </= C_5`, `Pet </= C_7`, `Petbar </= C_5`, `C_7 </= Petbar`, `P_6 </= Cbar_9`, `P_6 </= Petbar`, `C_9 </= Pet`, `Cbar_9 </= Kbar_2`, `C_7 </= Kbar_3`.
- **9 exact $\mathbb{Q}$ (`Fraction` $LDL^T$) primal+dual Lovász $\vartheta$ certificates** with exact $\mathrm{Tr}(BZ)=0$: `K_2, Kbar_2, Kbar_3, Kbar_4, P_3, C_4, P_6, Pet, Petbar`. In particular:
  - `Pet`: $B^* = \frac{1}{10}I + \frac{1}{20}A_{\overline{\mathrm{Pet}}}$, $Z^* = 3I - A_{\overline{\mathrm{Pet}}} + A_{\mathrm{Pet}}$ proving $\vartheta(\mathrm{Pet})=4$ exactly.
  - `Petbar`: $B^* = \frac{1}{10}I + \frac{1}{20}A_{\mathrm{Pet}}$, $Z^* = \frac{3}{2}I - A_{\mathrm{Pet}} + \frac{1}{4}A_{\overline{\mathrm{Pet}}}$ proving $\vartheta(\mathrm{Petbar})=5/2$ exactly.

### Numerical (Dual-Solver Certified SDPs)
- All 15 Lovász $\vartheta$ SDPs solved via `CLARABEL` (`tol_gap_abs = tol_gap_rel = tol_feas = 1e-10`, primal + dual PSD cone multiplier extraction, zero warnings under `-W error`) and cross-checked independently via both primal and explicit dual `SCS` solves:
  - Every `CLARABEL` status: `optimal`
  - Worst `min_dual_eig`: `+7.454e-13` (strictly positive on all 15 graphs; Gate v8 threshold `>= -1e-9`)
  - Worst `max_eq_residual`: `9.115e-13` (Gate v8 threshold `<= 1e-8`)
  - Worst `duality_gap`: `3.609e-10` (Gate v8 threshold `<= 1e-7`)
  - Worst vs exact analytic formula: `4.638e-10`
  - Worst `CLARABEL` vs `SCS` diff: `4.642e-10`
- Complement duality products verified: `C_5*C_5 = 5.000000000221`, `C_7*Cbar_7 = 7.000000000599`, `C_9*Cbar_9 = 9.000000001568`, `Pet*Petbar = 10.000000001253`.

### Killed / Not Applicable
- Not a candidate for $\Theta(C_7) < \vartheta(C_7)$ (Lovász $\vartheta$ is Bucket 3, locked at $\vartheta(C_7) = 3.317667207394$).
- Note on direct dual `CLARABEL` solve: CVXPY's explicit dual `Z` formulation triggers `optimal_inaccurate` (`AlmostSolved`, `gap=1.5e-9`) on `P_6` at `tol=1e-10` due to `CLARABEL` static regularization `1e-8`; solving the primal formulation and extracting its PSD cone multiplier `Z*` achieves `status='optimal'` with strictly positive `min_dual_eig` across all 15 graphs and zero warnings under `-W error`.
