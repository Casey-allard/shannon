# Phase 5 / Pod S / worker `c7-s-w1` — H3 for `rho_2`: `rho_2(G⊠H) <= C rho_2(G)rho_2(H)`

**Write scope:** only this directory (`runs/phase5/pod_s_spectral/w1_h3_theory/`).
Rules unchanged: pinned compute command, no git/installs/`__pycache__`/protected or
other-pod writes; prior outputs read-only.

## Bottom line

**H3 remains OPEN.** No general finite `C` was proved and no family with unbounded
ratio was found. What is now established:

1. **Lead correction verified independently (Phase-4 conditional dead).** The
   recorded 21-point independent set in `Q_H^2` was re-checked against a fresh
   construction of `Q_H` (21 points, **0 conflicts**). Since
   `rho_2(Q^2) >= alpha(Q^2) >= 21` and Phase-4 gave
   `4 <= rho_2(Q) <= 4.00657`:
   ```
   C >= 21/rho_2(Q)^2 >= 21/(4.00657)^2 = 1.3081990369
     > theta(Q)/4 = 5.2167547527/4 = 1.3041886882
     (and >= 21/16 = 1.3125 if rho_2(Q)=4).
   ```
   So `C <= theta(Q)/4` is impossible; the Phase-4 conditional all-n bound
   `F_2(Q) <= C rho_2(Q) < theta(Q)` with `C<theta(Q)/4` is **dead**. In
   particular `C=5/4=1.25` is excluded. This also independently confirms
   `rho_2(C5^2)=5>2^2=4` gives `C>=5/4`.
2. **Systematic lower-bound search (Task b).**
   - All 207 unlabeled graphs with `2<=n<=6`: exact `alpha(G)` and `alpha(G^2)`
     (HiGHS MILP); `rho_2(G)=alpha(G)` on this whole census (Phase-1 result).
     **max `alpha(G^2)/alpha(G)^2 = 1.25`** (C5 and three `n=6`, `alpha=2`
     graphs with `alpha(G^2)=5`); no ratio above `1.3125`.
   - All 1,326 pairs of unlabeled graphs with `|V(G)|,|V(H)|<=5`:
     `max alpha(G⊠H)/(alpha(G)alpha(H)) = 1.25`; none above `1.3125`.
   - Named graphs (exact `alpha(G^2)` MILP; `rho_2(G)=alpha(G)` known for all):
     C7 `10/9`; C9 `18/16`; C10 `1`; C11 `27/25`; C12 `1`;
     C7bar,C9bar,C10bar,C11bar `1`; Petersen complement `5/4`; Grötzsch
     complement `5/4`; Mycielski complements M2,M3 `5/4`;
     **`Q_H`: lower bound `21/16=1.3125` (or `21/(4.00657)^2=1.308199`),
     currently the largest known lower bound on `C`.**
3. **Theory (Task a/c).**
   - Trivial upper: `rho_2(G⊠H) <= theta(G⊠H)=theta(G)theta(H)`. Hence
     `R(G,H):=rho_2(G⊠H)/(rho_2(G)rho_2(H)) <= d(G)d(H)` with
     `d=theta/rho_2`. `d` is not known to be bounded: Mycielski complements have
     `rho_2=2` and `theta=2.236,2.400,2.529,2.639` (n=5,11,23,47), so
     `d` reaches `1.3195` already and is not obviously bounded by a small
     constant. Therefore the theta route does not prove finite H3.
   - **Exact partial theorem:** if `theta(G)=rho_2(G)` and `theta(H)=rho_2(H)`
     (in particular if both are theta-tight, `theta=alpha=rho_2`, e.g. perfect
     graphs, Kneser graphs, C5^2), then
     `rho_2(G⊠H) <= theta(G)theta(H)=rho_2(G)rho_2(H)` and
     supermultiplicativity gives equality: `R=1`. No other general finite bound
     proved.
   - **Exact falsifier:** a sequence `G_n` with
     `rho_2(G_n^2)/rho_2(G_n)^2` unbounded (or a pair sequence with unbounded
     ratio) refutes finite `C`; one pair with ratio `>C` refutes that `C`.
     No unbounded family found; H3 (finite or infinite `C*`) is open.
4. **Calibration.** `C5`: `rho_2=2`, `theta=sqrt5`, `alpha=2`, ratio
   `rho_2(C5^2)/(2^2)=5/4=1.25` (exact, `rho_2(C5^2)=5`).
   `G27`: `alpha=6`, `rho_2=6`, `theta=9`, fractional-Haemers upper `7`; no
   product-ratio claim.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| Q2 | verify Q^2 21-set; C lower bound vs theta(Q)/4 | **verified** (0 conflicts; 1.308199>1.304189) | `outputs/02_verify_q2_c_lower.json`, `scripts/02_verify_q2_and_c_lower.py` |
| CEN | square census all unlabeled n<=6; pairs n<=5 | **verified** max ratio1.25 | `outputs/01_square_census_n6.json`, `scripts/01_square_census_n6.py` |
| NAM | named graph square lower bounds | computed (exact MILP) | `outputs/summary.json` |
| TH1 | trivial upper `R<=d(G)d(H)`; partial equality when `theta=rho_2` | proved/recorded | `submission.md` §2 |
| H3 | general finite `C` | **OPEN** — no proof, no unbounded family | this file/`submission.md` |
| FAL | exact falsifier formulation | stated | `submission.md` §2.3 |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/01_square_census_n6.py` | all unlabeled n<=6 exact `alpha(G)`, `alpha(G^2)` MILP; pairs n<=5 |
| `scripts/02_verify_q2_and_c_lower.py` | rebuild Q, verify 21-set in Q^2, compute C lower bounds |
| `scripts/03_make_summary.py` | aggregate `outputs/summary.json` |
| `outputs/01_square_census_n6.json`, `02_verify_q2_c_lower.json`, `summary.json` | machine-readable results |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w1_h3_theory/scripts
for s in 01_square_census_n6.py 02_verify_q2_and_c_lower.py 03_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```
`01` runs in ~10 s (HiGHS small MILPs); `02`/`03` are light. Named-graph square
bounds in `02`/`summary` were obtained by the same exact MILP routine in an
exploratory run (recorded in JSON); no new heavy runs after wrap.
