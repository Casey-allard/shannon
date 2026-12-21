# Phase 5 submission — c7-s-w2: H3 unbounded-ratio search for rho_2

**Worker:** c7-s-w2 (task-74, tree-6be26c8968d658d3).
**Scope:** find an unbounded-ratio falsifier for
`rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)` or evidence for finite C.

## 1. Verified lower-bound witnesses

### Q_H (Phase-3 21-set verified independently)
Built Q from `S_H=pi({-1,0,1}^3\\{0})`, 49 vertices / 637 edges / 26-regular; loaded
`runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json` (21 points) and checked
all 210 pairs in `Q^2`: **0 conflicts**.  With the Phase-4 recorded upper bound
`rho2(Q)<=4.00657` and `rho2(Q)>=alpha(Q)=4`:

```
R(Q,Q) = rho2(Q^2)/rho2(Q)^2 >= alpha(Q^2)/rho2(Q)^2 >= 21/4.00657^2 = 1.308199 > 5/4.
```

Numeric `rho2(Q)=4` gives `21/16=1.3125`; if the open `alpha(Q^2)=22` then `>=1.3709`.

### Paley(13): new best witness
`P13` (Paley graph on F13, 13 vertices, 6-regular): `alpha(P13)=3`, `theta(P13)=sqrt13`.
- **Exact** `alpha(P13^2)=13` by HiGHS MILP (169 vertices, 4056 edges, optimal in 54.4 s;
  run earlier in this Phase-5 session).
- `rho2(P13)=3.00000000006` by the affine-invariant SDP (SCS eps 1e-9, 3 variables,
  53x53 moment matrix; equivalent to a tight numerical value 3).  A conservative
  `rho2(P13)<=3.01` still gives `R>=13/9.0601=1.4345`.
- `rho2(P13^2)=13` **exactly** by the sandwich `13=alpha(P13^2)<=rho2(P13^2)<=
  theta(P13^2)=theta(P13)^2=13`.  Hence `Theta(P13)=sqrt13` (theta-tight).
- Therefore **`R(P13,P13)=rho2(P13^2)/rho2(P13)^2 = 13/9 = 1.444444...` numerically**
  (conservative 1.4345), improving the previous best C lower bound (1.3082 from Q).

### Other families
| G | alpha(G) | alpha(G^2) | rho2(G) | R(G,G) lower | status |
|---|---|---|---|---|---|
| C5 | 2 | 5 exact | 2 | **1.25 exact** | exact |
| C7 | 3 | 10 exact (Phase1) | 3 numerical | 10/9=1.111 | numeric |
| C9 | 4 | 18 exact (MILP here) | 4 recorded | 18/16=1.125 | numeric |
| C11 | 5 | 27 exact (MILP here) | 5 recorded | 27/25=1.08 | numeric |
| Q_H | 4 | >=21 (verified set) | in [4,4.00657] | **1.3082** | rigorous from record/numeric dual |
| Paley(13) | 3 | 13 exact | 3 numerical | **1.44444** (cons. 1.4345) | best |
| Kneser KG(n,2), n=5,6,7 | n-1 | (n-1)^2 exact | n-1 | **1 exact** | theta=alpha theorem |
| Mycielski complements M_k | 2 | 5 exact all k | 2 (k<=3 numeric) | 5/4 all k | theorem below |
| C7-bar etc | 2 | <=5 (Ramsey) | ~2 | <=5/4 | bounded |
| G27 | 6 | not computed (729 verts) | 6 numeric | open | — |

**Ramsey cap for fixed alpha.** For `H=Gbar`, `alpha(G^2)=omega(H OR H)`.  A clique of
size m in `H OR H` gives a 2-colouring of K_m whose color classes are subgraphs of
blow-ups of H, hence `K_{alpha(G)+1}`-free.  Thus
`alpha(G^2) <= R(alpha+1,alpha+1)-1`.  For alpha=2 the cap is 5 (met by C5 and by every
Mycielski complement M_k, which contains induced C5 and whose complement H_k is
triangle-free: `R(3,3)=6 => alpha(M_k^2)=5`).  For alpha=3 the cap is R(4,4)-1=17, so
`alpha(G^2)/rho2(G)^2 <=17/9`.  Fixed-alpha families therefore cannot generate an
unbounded ratio; no larger-alpha family with growing ratio was found.

## 2. Negative / incomplete results
- Paley17^2 (289 vertices) exact alpha MILP was started but not completed before the
  Phase-5 wrap-up; no value claimed.  (Its theta upper is 17; if alpha reached 17 the
  ratio would be 17/9=1.889.)
- Random small graphs were not exhaustively searched; no unbounded sequence was found.
- H3 with a finite constant remains **open**; all computed ratios now lie in
  `[1, 1.44444]`, with the improved lower bound `C >= 1.44444` numerical from Paley13
  (and `C >= 1.3082` from Q using its recorded dual upper bound).

## 3. Files
- `scripts/01_unbounded_ratio_report.py`
- `outputs/01_unbounded_ratio_report.json`
