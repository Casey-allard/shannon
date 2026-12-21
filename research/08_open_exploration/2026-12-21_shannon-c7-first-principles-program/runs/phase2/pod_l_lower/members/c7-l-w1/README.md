# c7-l-w1 — Phase 2: the 49-vertex quotient graphs Q_H

**Task task-58 (`solve-p2-l`), Pod L.** Direction: reconstruct the eight
49-vertex quotient graphs `Q_H` of Phase-1 w5, test isomorphism, compute
`alpha(Q_H^n)` bounds for `n=1,2,3`, and test algebraic/coset families.
Everything finite is labelled; no finite-only `Theta` claim.

## 1. Reconstruction and isomorphism (all 8 graphs)

For `H=< (1,b,c)>` with `(b,c) in {(2,3),(2,4),(3,2),(3,5),(4,2),(4,5),(5,3),(5,4)}`
(`bc=+-1 mod7`), use the quotient map
`reduce_line(x0,x1,x2) = (x1 - x0*b, x2 - x0*c) in Z7^2`.
Then `Q_H = Cay(Z7^2, S_H)` with `S_H = {reduce_line(x): x in {-1,0,1}^3\{0}}`:

* every `S_H` has size **26** (0 not included), so `Q_H` is **26-regular**
  on 49 vertices, connected, diameter 2;
* `alpha(Q_H)=4` exact (HiGHS MILP, optimal), spectrum min/max
  `-6.4058132074145 / 26`, and `theta(Q_H)=theta(C7)^3/7 =
  5.216754752740535` (SDP `5.21675475278`, Phase-1 w5 and re-checked);
* **all 8 are GL(2,7)-equivalent** (and hence isomorphic): for every pair
  `(i,j)` there are exactly 6 matrices `M in GL(2,7)` with `M S_i = S_j`;
  each `S_i` has linear stabilizer of order 6. The 8 `S_H` sets are 4
  distinct sets but one orbit. So there is a single isomorphism class;
  representative `H0=(1,2,3)`.
* `outputs/qh_isomorphism.txt/.json`, `outputs/qh_basic.txt/.json`.

## 2. Exact lower bound `alpha(Q_H^2) >= 20` (verified)

`Q_H^2` is the strong product `Q_H ⊠ Q_H`: 2401 vertices, Cayley on Z7^4
with connection set `(S_H∪{0})^2 \ {0}`, degree 728.

* **A 20-point independent set was found by iterated local search** and
  independently re-verified from scratch (`outputs/q2_ils.json`,
  `scripts/verify_q2_20.py`, `outputs/verify_q2_20.txt`): all 20 points are
  distinct and every pair has a block difference outside `S_H∪{0}`. It is
  **non-product** (projection sizes 17 and 10).
* Lifting to `C7^6`: each quotient vertex is a coset of `H^2` of size 49;
  the 20-set gives a **980-word code in C7^6**, independently checked
  pairwise conflict-free (`outputs/verify_q2_20.txt`). Rate
  `980^(1/6) = 3.151647804529`, improving the Phase-1 784-word lift
  (`3.036589`).
* `alpha(Q_H^2) >= 20`. Upper bound from weighted theta:
  `alpha(Q_H^2) <= floor(theta(Q_H)^2) = floor(27.2145301502) = 27`.
  **Exact `alpha(Q_H^2)` remains open; `[20, 27]`.**

### Corrected MILP / LP screens (invalid earlier drafts discarded)

Early drafts had two bugs, now fixed and never cited: (i) MILP edge rows
lacked the symmetric `x_i+x_j<=1` entry; (ii) Delsarte Fourier inequality sign
was wrong. Corrected versions:

* **Delsarte LP (`scripts/q2_delsarte_lp.py`)** — variables `B_k` on allowed
  differences, `B_0=1`, `B_k=0` for forbidden differences, `B_{-k}=B_k>=0`,
  all character constraints `1+sum_r 2 cos(2pi<x_r,y>/7) b_r >= 0`
  (equivalently `A b <= 1` with `A=-2cos`). Completed `n=1`: bound
  **5.216754752740532 = theta(Q_H)** (matches theta exactly). `n=2` was
  started but not completed within ~5 min wall under load (killed); no
  `n=2` LP value is claimed. Sanity: the feasible `B` from an actual
  independent 4-set satisfies all constraints (`min lhs=0.009807>0`).
* **Corrected symmetry-reduced MILP (`scripts/q2_milp.py`)** — fix vertex 0 in
  the independent set (translation), restrict to the 1672 vertices not
  adjacent to 0, 444588 induced edges, 889176 nonzeros with both `x_i,x_j`
  entries per edge. Result: **did not complete** at wall timeout; no valid optimum or dual
  bound obtained (honestly recorded in `outputs/q2_milp.txt/.json`). The
  old invalid result was overwritten; `[20,27]` stands.
* `outputs/q2_delsarte_lp.txt` contains the completed `n=1` result only.

## 3. `alpha(Q_H^3)` and all-n rate family

* **Lower bound `alpha(Q_H^3) >= 80`**: product of the verified 20-set in
  `Q_H^2` and an exact independent 4-set in `Q_H` (found by enumeration).
  The 80-point set was independently verified (`outputs/verify_q2_20.txt`).
  `alpha(Q_H^3) >= 80`, rate `80^(1/3)=4.308869380064`.
  Also trivial `4^3=64`; not better.
* **Upper bound** `alpha(Q_H^3) <= floor(theta(Q_H)^3) = floor(141.9715) =
  141` (theta bound), so `80 <= alpha(Q_H^3) <= 141`.
* **All-n product family**: for even `n=2k`, `W_2^k` is an independent set in
  `Q_H^{2k}` of size `20^k`; for odd `n=2k+1`, `W_2^k x W_1` (any 4-set)
  has size `4*20^k`. Hence
  ```
  Theta(Q_H) >= sqrt(20) = 4.47213595499958.
  ```
  This is an all-n family with constant rate `sqrt(20)`, strictly below
  `theta(Q_H)=5.216754752740535` (gap `0.744618797741`). No better all-n
  algebraic/coset family was found.
* **Linear-subspace algebraic search** (`outputs/verify_q2_20.txt`): no
  nonzero line in `F7^2` avoids `S_H` (`alpha(Q_H)=4<7`); in `F7^4` exactly
  **112/400** lines avoid `S_H^2` (give linear 7-codes in `Q_H^2`, rate
  `sqrt(7)=2.645751`); in `F7^6` exactly **10808/19608** lines avoid
  `S_H^3` (rate `7^(1/3)=1.912931`). These are far below `sqrt(20)` and do
  not form a growing-dimension linear family; a linear family approaching
  `theta(Q_H)` would need dimension fraction `d/n -> log_7(theta(Q_H)) =
  0.8489`, which is not obtained at `n=2,3` (and no construction found).
* **Consequence for C7**: the coset block system has
  `R_3(A) = (7*Theta(Q_H))^(1/3) in [3.151647804529, theta(C7)]`.
  Equality `R_3(A)=theta(C7)` holds iff `Theta(Q_H)=theta(Q_H)`; the new
  lower bound `sqrt(20)` falls short of this by the gap above. In particular
  the 980-word lift is below the certified global lower record
  (`3.2588407547`), so this quotient route has not improved the corridor.

## 4. Files

* `scripts/qh_common.py`, `qh_isomorphism.py`, `qh_basic.py`
  -> `outputs/qh_isomorphism.txt/.json`, `outputs/qh_basic.txt/.json`.
* `scripts/explore_Q2.py`, `q2_local_search.py`, `q2_kick_search.py`
  -> `outputs/explore_Q2.txt`, `outputs/q2_local_search.txt`,
  `outputs/q2_ils.json`, `outputs/q2_kick_search.txt`.
* `scripts/verify_q2_20.py` -> `outputs/verify_q2_20.txt/.json`
  (independent 20-set check, 980-word lift, 80-set in Q^3, linear lines).
* `scripts/q2_milp.py` -> `outputs/q2_milp.txt/.json` (corrected; honest
  status); `scripts/q2_delsarte_lp.py 1` -> `outputs/q2_delsarte_lp.txt`,
  `outputs/q2_delsarte_lp_n1.json`.
* All runs: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
* Status: `alpha(Q_H)=4` exact, `alpha(Q_H^2) in [20,27]` (exact open),
  `alpha(Q_H^3) in [80,141]`; `Theta(Q_H) in [sqrt(20), theta(Q_H)]`;
  no all-n algebraic family reaching `theta(Q_H)`.
