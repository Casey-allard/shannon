# Move 11a (`T1-C4-2` Surviving Sliver, Seam `S4`) — Exact `GL(5, F)`-Pinned `minrk(Q_H) <= 5` Decision over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$

**Date:** 2026-12-23 · **Status:** closed (`PASS 24/24`, zero shared code)  
**Seam:** `S4` ($\vartheta$-tightness of the 49-vertex quotient $Q_H = C_7^{\boxtimes 3}/\langle(1,2,3)\rangle$, $\alpha=4, \alpha(Q_H^2)=21, \omega=8, \vartheta(Q_H) = 5.216755$)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (Lean LB `3.258840066218353`; **both branches open**)

## 1. Theorem Proved (`computer-assisted (exact)`, Dual-Solver Verified)

**Theorem (`minrk_{F_2, F_3}(Q_H) >= 6`).** Using WLOG $\mathrm{GL}(5, \mathbb{F})$ pinning on the 4-element independent set $I_4 = [0, 2, 15, 30]$ (non-adjacency histogram `(4, 15, 17, 9, 0)`), **no** rank-5 fitting matrix of $Q_H$ exists over $\mathbb{F}_2$ or $\mathbb{F}_3$ — already refuted on the **45-vertex induced subgraph** $Q_H[I_4 \cup \mathrm{na}_3 \cup \mathrm{na}_2 \cup \mathrm{na}_1]$:
- **$\mathbb{F}_2$:** `30v` is `SAT` (`5` nodes), `45v` is **`UNSAT`** (`42` AC-3 nodes / **`1,587` independent forward-checking nodes**; full `49v` also `UNSAT` in `33` AC-3 nodes).
- **$\mathbb{F}_3$:** `30v` is `SAT` (`5` nodes), `45v` is **`UNSAT`** (`80` AC-3 nodes / **`23,781` independent forward-checking nodes**).

*(Scope caveat: proves $\mathrm{minrk}_{\mathbb{F}_2}(Q_H) \ge 6$ and $\mathrm{minrk}_{\mathbb{F}_3}(Q_H) \ge 6$ strictly over the prime fields $\mathbb{F}_2, \mathbb{F}_3$ only; does **not** rule out extensions $\mathbb{F}_4, \mathbb{F}_9$, larger primes $\mathbb{F}_5, \mathbb{F}_7, \dots$, $\mathbb{R}/\mathbb{C}$, or fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(Q_H) \in [\sqrt{21}, 6.125]$.)*

## 2. Exact `GL(r, F_p)`-Pinned Solver Results (Engine 1)

All mandatory controls passed (`C_5 F_2 r=2/3`, `C_7 F_2 r=3/4`, `C_5 F_3 r=2/3`, and imperfect **`G_27 F_2 r=7`** `I_6=[5,11,15,19,22,24]` -> `SAT, rk=7, 27 nodes`).

| Instance | Field | `r` | `sat` | `exact` | AC-3 nodes | Indep. FC nodes | Time | Root dom `[min,max]` |
|---|---|---:|---|---|---:|---:|---:|---|
| `Q_H 13v` (`I4+na3`) | `F_2` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.0002 s` | `[6, 6]` |
| `Q_H 30v` (`+na2`) | `F_2` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.0032 s` | `[6, 28]` |
| **`Q_H 45v` (`+na1`)** | **`F_2`** | **`5`** | **`False`** | **`True`** | **`42`** | **`1,587`** | `0.090 s` | — |
| **`Q_H 49v` (full)** | **`F_2`** | **`5`** | **`False`** | **`True`** | **`33`** | implied by `45v` | `0.175 s` | — |
| `Q_H 13v` | `F_3` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.0003 s` | `[12, 12]` |
| `Q_H 30v` | `F_3` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.016 s` | `[12, 117]` |
| **`Q_H 45v`** | **`F_3`** | **`5`** | **`False`** | **`True`** | **`80`** | **`23,781`** | `1.245 s` | — |
| `Q_H 13v` | `F_5` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.0006 s` | `[30, 30]` |
| `Q_H 30v` | `F_5` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.196 s` | `[30, 775]` |
| `Q_H 13v` | `F_7` | `5` | `True` | `True` | `5` | n/a (witness checked) | `0.0010 s` | `[56, 56]` |

*(Also checked in diagnostic: `Q_H 49v F_2 r=5` is `UNSAT` on all 3 distinct `4-IS` histogram types: `(4,15,17,9,0)` `33` nodes, `(5,12,20,8,0)` `28` nodes, `(4,14,19,8,0)` `23` nodes.)*

## 3. Non-Linear Search Over `F_p` (Engine 2) & `R` (Engine 3, `numerical`)

- **Engine 2 (SA over `F_p`, calibrated on `G_27` hitting `7` on `F_2, F_3, F_7`):** `Q_H` best found rank: `F_2: 45`, `F_3: 30 (I+A)`, `F_5: 43 (2I+A)`, `F_7: 35 (2I+A)`.
- **Engine 3a (Fazel reweighted nuclear-norm SDP, `CLARABEL`, `98×98`):** `G_27: nuc=27.0000, eff_rk=20`; `Q_H: nuc=49.0000, eff_rk=27` (blind to indefinite Haemers matrices, as expected).
- **Engine 3b (Alternating SVD / eig-truncation projection, pure random starts):**
  - **`G_27 r=7 (sym)` control:** `best_max_err = 9.480e-13` (first random restart, `0.029 s`!), `G_27 r=6 (asym)`: `0.884`. *(Asym `G_27 r=7` random-only missed in 25 restarts at `0.739`, whereas `AltProjSym` nailed `9.48e-13` immediately.)*
  - **`Q_H` cliff:** `r=5 sym: 0.842`, `r=5 asym: 0.952`, `r=6 sym: 0.749`, `r=6 asym: 0.839`, **`r=7 asym: 1.171e-05`** (cleanly separates `r=5,6` from `r=7`, consistent with $\bar\chi_f(Q_H) = 6.125$).

## 4. Verification & Files
- [`move11a_qh_minrk.py`](move11a_qh_minrk.py) (`70.03 s`, `131.5 KB` JSON) -> [`checks/verify_move11a.py`](checks/verify_move11a.py): **`OVERALL: PASS | 24/24 checks passed | failed=0`** (completely independent non-bitmask, non-AC-3 forward-checking solver + modular Gaussian elimination).
- **Next:** Move 11b (exact `S_n`-symmetrized `C_5[q]` fixed-type gap at true `p*_Lov = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)`) — or escalate `minrk_{F_5}(Q_H)` (`45v`) / `d=7 I_{3686}` crossing to `wick`.
