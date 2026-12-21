# c7-e-w2 — Phase 19: three-step Bellman multiplier / max-product test — V=1 fails at many candidates, H/H×H saturate; no R_full≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-126`) |
| Target | compute three-step prefix multipliers `M(u)=E[∏_{j=1}^3 C_{i+j}|u]/exp(−3Λln(1/s)−3c)`, c=.02708374; max-product paths/cycles; test V=1, H/Hdef/products/s=.6 candidates/H×H/non-product n6 |
| Status | **negative for R_full≤0; V=1 contraction FAILS at many candidates** — H/H×(H) saturate ratio1; p1³, p1⊗p2, p2, p*, S20, S62, S65, non-product n6 mixture have ratio>1; worst ratio `1.64022` at p1³; max path C ratio `1.74768`, max path-K ratio `2.54648` (non-product n6); no cycle/product with `R_full≤0` |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_bellman.py`, `outputs/01_bellman.json` |

---

## 0. Conventions

For a prefix `u=(x,y_{<i})`, sequential row `q_j` and collisions `C_j=Σq_j²`:
`M_i(u)=E_q[∏_{j=1}^3 C_{i+j}|u]`. Block length `bl=min(3,n)`;
candidate threshold `Rblock=exp(−bl·Λln(1/s)−bl·c)`, `c=.02708374`;
lead's normalized multiplier `M(u)=raw M_i(u)/Rblock`. V=1 passes iff
`M(u)≤1` for every positive-probability prefix. Path/product tests:
max over positive paths of `∏ C_j / Rblock^{blocks}` (C-path),
and variant (B) max of path probabilities `∏ q_j = K_x(y)` over threshold
(K-path). `R_full` computed from `C_full=Σ_x p_xΣ_yK_x(y)²`.

## 1. Results (H, Hdef, products, s=.6, n6)

| point | n | bl | max normalized M (`V=1` test) | max C path ratio | max K path ratio | `R_full` | V=1 fail? |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| H u1 | 3 | 3 | **1.00000000** (saturates) | 1.00000000 | 1.26776261 | .08125121 | no (equality) |
| Hdef s=.6 | 3 | 3 | .91817264 | .91817264 | 1.20260568 | .16662106 | no |
| p1³ u1 | 3 | 3 | **1.64022381** | 1.64022381 | 1.64022381 | .615000 | **yes** |
| p1⊗p2 u1 | 3 | 3 | **1.35870064** | **1.48764834** | 1.45400271 | .46591458 | **yes** |
| uniform n3 | 3 | 3 | .13139503 | .13139503 | .29247257 | 2.11079823 | no |
| p2 n2 (2-step) | 2 | 2 | **1.15209797** | 1.26143800 | 1.23290849 | .26091468 | **yes** |
| p* s=.6 | 3 | 3 | **1.32298617** | 1.32298617 | 1.32298617 | .23834819 | **yes** |
| S62 s=.6 | 3 | 3 | **1.40364120** | 1.40364120 | 1.40364120 | .24157123 | **yes** |
| S65 s=.6 | 3 | 3 | **1.41869689** | 1.41869689 | 1.41869689 | .25948500 | **yes** |
| n2 S20 s=.6 | 2 | 2 | **1.17404093** | 1.20893555 | 1.20153624 | .21028498 | **yes** |
| H×H n6 | 6 | 3 | **1.00000000** (both blocks) | 1.00000000 | 1.60722204 | .16250242 | no (equality) |
| non-product n6 mixture `0.8 H×H+0.2 H2×H2` | 6 | 3 | **1.31286004** | **1.74767787** | **2.54647535** | .11489899 | **yes** |

- **V=1 contraction failures (lead's normalized `M(u)>1`):** p1³, p1⊗p2,
  p2, p*, S20, S62, S65, and the non-product n6 mixture. Thus `V≡1` does
  **not** satisfy the proposed three-step contraction on all candidates; a
  nontrivial Bellman potential `V` would be required.
- **H/Hdef/H×H:** H and H×H saturate `M=1` exactly (H `C2=C3=1`; H×H repeats
  the block); Hdef ratio `.91817<1`. `H×H` non-product-perturbed mixture
  exceeds 1 (`1.31286`), showing non-product n6 prefixes can exceed while
  `R_full` remains positive (.114899).
- **No `R_full≤0`:** minimum `R_full` remains H `.08125121`; H×H `.16250242`;
  non-product n6 mixture `.11489899>0`; all candidates positive.
- **Worst ratios:** normalized M `1.64022` at p1³; C-path `1.74768` at
  non-product n6 mixture; K-path `2.54648` at non-product n6 mixture.
- **Cycles/products:** H×H has block ratio product exactly1 (saturates, not
  violates); p1³ has single-block ratio1.640>1, hence repeated p1³^⊗m product
  ratio grows while `R_full(p1³^⊗m)=m·.615>0` — violates V=1/Bellman
  contraction but **does not** violate R_full. No positive-probability
  cycle/product with `R_full≤0` found.
- **Path-probability variant (B):** K-path ratio>1 already at H (1.26776),
  Hdef (1.20261), H×H (1.60722), non-product mixture (2.54648), etc.;
  this is the gap between `E Z` and `C_full` (e.g. p1⊗p2 `EZ=.438262` vs
  `C_full=.435050`; p2 `EZ=.617500` vs `C_full=.612974`; H equality
  `.587847`). The C_j-collision three-step route and path-probability route
  are distinct; lead's V=1 test fails even for C_j at many candidates.

## 2. Coverage / files

12 points: H, Hdef s=.6, p1³, p1⊗p2, uniform n3, p2 n2, p*, S62, S65, n2 S20,
H×H n6, non-product n6 mixture (`0.8 H×H+0.2 H2×H2`, H2=ker((1,2,4).x)).
Exact prefix-tree/DAG recursion; all prefix probabilities/multipliers stored.
Not all candidates/products (p1⁶, p2³, other n6 non-product points) computed;
Bellman potential V=Csuf / V=E remaining product not fitted here (V=1 only,
plus path/C-full tests). No exact rational negative R_full; no unconditional
Theta claim; EOH out of scope; corridor unchanged.

## 3. Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase19/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_bellman.py
```

| file | content |
| :--- | :--- |
| `scripts/01_bellman.py` → `outputs/01_bellman.json` | prefix tree, three-step M_i, max path C/K ratios, R_full, V=1 fail lists |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff to `c7-pod-e`

- **V=1 fails:** normalized three-step multiplier `M(u)>1` at p1³ (1.64022),
  p1⊗p2 (1.35870), p2 (1.15210), p* (1.32299), S20 (1.17404), S62 (1.40364),
  S65 (1.41870), non-product n6 mixture (1.31286). H/H×H saturate1; Hdef
  .91817; uniform .13140.
- **No R_full≤0 / no cycle counterexample:** min R_full H .08125121;
  non-product n6 mixture R_full .114899>0; H×H .16250242; all positive.
- **Non-product n6 prefix DOES exceed:** mixture `0.8H×H+0.2H2×H2` has
  M=1.31286>1, C-path1.74768, K-path2.54648; so non-product prefixes can
  exceed V=1 contraction, while R_full stays positive.
- **Path-prob variant B fails strongly** (K-path ratio>1 at H 1.26776,
  H×H1.60722, non-product2.54648); gap E Z vs C_full documented. A nontrivial
  potential V / different scaling or valid Bellman proof is required; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
