# c7-l-w4 — Phase 2: exact certification engine for the eight Q_H quotient graphs

**Worker:** `c7-l-w4` (Pod L, task `task-58`). **Direction:** independently
reconstruct and certify the eight 49-vertex quotient graphs
`Q_H = Cay(Z7^2, S_H)`, `H=<(1,b,c)>`, `bc=±1 mod 7`.

All exact fields use integer/rational arithmetic; theta SDP values are
CLARABEL numerics with residuals, plus one exact rational dual certificate.

## Files

- `scripts/qh_engine.py` — quotient construction, exact bitset independent-set
  counting, MILP, theta SDP, exact rational dual certificate, GL(2,7)
  isomorphism search, `Q_H^2` independence/lift helpers.
- `scripts/01_qh_exact.py` — all 8 graphs: S, adjacency matrices, spectra,
  exact alpha counts + witness, MILP, theta SDP, isomorphism classes, rational
  dual certificate for H=(1,2,3).
- `scripts/02_qh2_bounds.py` — alpha(Q_H²) lower-bound search/audit, GL
  transfer to all 8, exact lifted C7⁶ code verification, theta² upper bound.
- `scripts/03_cross_worker_phase2.py` — read-only audit of w1/w2/w3/w5/lead
  Phase-2 outputs.
- `outputs/*.json`, `outputs/*.txt`, `outputs/*_run.log`.

## 1. Independent reconstruction of Q_H

For `B=(1,b,c)` define the quotient label
`(x0,x1,x2) -> (x1-x0 b, x2-x0 c) in Z7²` (unique representative with first
coordinate 0). `S_H` is the image of `{-1,0,1}³ \ {0}`; verified for all 8:

- `|S_H|=26`, `(0,0)∉S_H`, `S_H=-S_H`, simple Cayley graph on Z7²;
- 49 vertices, 637 edges, regular degree **26**, **3038 triangles**;
- vertices indexed lexicographically `(x,y)` with `index=7x+y`.

All eight adjacency matrices are in `outputs/qh_exact.json` under
`results.graphs[*].adjacency_matrix`.

**Isomorphism:** there are **4 distinct connection sets**
`S_H`: paired classes `[[0,7],[1,6],[2,5],[3,4]]` (in the LINES order).
All 8 are linearly equivalent under `GL(2,7)` (order 2016); explicit matrices
from each `S_i` to `S_0` are in the JSON. The linear stabilizer of `S_0` has
order **6**, so the affine automorphism subgroup has order `49*6=294`
(translation × linear stabilizer; full non-affine Aut not separately computed).
Thus all eight graphs are mutually isomorphic.

**Spectrum (same for all 8, numerical numpy; trace 0, row sum 26):**
`26^(1)`, `10.344814283^(2)`, `2.740938811^(6)`, `1.801937736^(6)`,
`0.445041868^(6)`, `-0.829084811^(2)`, `-1.246979604^(6)`,
`-1.515729472^(2)`, `-2.0^(6)`, `-2.335125604^(6)`, `-6.405813207^(6)`.
Exact trace/triangle checks: 49 vertices, 637 edges, 3038 triangles.

## 2. Exact alpha(Q_H)=4 and theta(Q_H)

**Exact alpha.** For each of the 8 graphs, exact integer bitset counting gives
counts of independent k-sets
`k=0..6: 1, 49, 539, 1372, 735, 0, 0`.
Hence **alpha(Q_H)=4 exactly** (no independent 5-set; 735 independent 4-sets).
An explicit 4-witness is recorded per graph. A highspy MILP independently
returns `kOptimal` objective 4 (gap 0) for all 8. This agrees with w1's
reported `num_indep4=735`.

**theta(Q_H) SDP (CLARABEL).** For every H:
`theta_SDP ≈ 5.2167547947` (all 8 agree to ~2e-10), with
`theta_exact = theta(C7)^3/7 = 5.216754752740535...`.
Primal residual `|Z00-1| ≤ 1.3e-14`, `max|Zii-Z0i| ≤ 5.5e-12`,
`max|Zij| on edges ≤ 2.7e-12`, min eigenvalue `≈ -1.3e-9`;
dual `y0 ≈ 5.2167547939`, dual slack min eigenvalue `≈ -1.3e-9`.
The SDP value is within `4.2e-8` of the exact algebraic value

**Exact rational dual certificate (representative H=(1,2,3)):**
dual SDP with strict PSD margin `eps=1e-5`, rationalised at denominator limit
`10^8`, gives exact rational upper bound
`437986921 / 83956736 = 5.216816921038951...`.
Rebuilt rational slack `S` is exactly PSD by Fraction LDL^T:
`exact_PSD_of_rational_S=True` (runtime 193 s). All 8 graphs are isomorphic
to H=(1,2,3), so this is also a valid theta upper bound for all eight.
The gap to the exact algebraic value is `6.2e-5` (deliberate margin choice).

## 3. alpha(Q_H²) bounds

- **Lower bound 20 for every H.** Independent size-20 sets were found by w1
  (`q2_ils.json`, 20 points) and w5 (`q2_witness.txt`, 20 indices); both were
  decoded and exactly verified in Q_H² with **190 pairs, 0 conflicts**. Explicit
  GL(2,7) maps transfer the set to all 8 H; independence verified for all 8.
- Our own short greedy search independently found size 17 (smaller; recorded);
  lead's `qh2_uniform_best.json` has size **18** (verified) and
  `qh2_fast_best.json` has size **16** (verified).
- **Exact lift:** each quotient vertex lifts to a coset of H (7 points) in each
  of the two 3-letter blocks, giving `20*49 = 980` words in C7^6. Direct exact
  pair check for every H gives **0 conflicts**; rate `980^(1/6) =
  3.151647804529 < theta`. (w5's reported `sqrt(20)=4.472` is
  `sqrt(alpha(Q_H²))` for Q_H, not a C7^6 code rate.)
- **Upper bound 27:** alpha(Q_H²) ≤ floor(theta(Q_H)²) and exact rational
  θ bracket gives `27 < theta^6/49 < 28`; numerically
  `theta(Q_H)² = 27.2145301502409...`.
- Therefore **20 ≤ alpha(Q_H²) ≤ 27** for all eight isomorphic Q_H.

## 4. Cross-worker Phase-2 audit (`scripts/03`)

- **w1:** isomorphism claims reproduced (4 distinct S, one GL class,
  stabilizer 6, 735 indep4); greedy17 and ILS20 verified.
  **Important discrepancy:** w1 `q2_milp.json` reports incumbent total size 10
  and objective −9, but its decoded 10-vertex set is **not independent in
  Q_H²** (3 conflicting pairs out of 45, e.g. `(0,0,0,2)` vs `(0,0,0,3)`);
  do **not** use `q2_milp.json` as a bound. Likely malformed constraint matrix
  in `q2_milp.py` (row/column arrays doubled relative to `np.ones(E)`).
  `q2_delsarte_lp.json` is reported infeasible (no bound).
- **w2:** all-8 `theta` and Schrijver `theta'` values both equal
  `5.2167547527405...` (max diff `4.4e-15` and `~1.7e-17` from θ³/7):
  **no Schrijver tightening** over θ(Q_H). Q_H² theta reported
  `27.2145301502405`, equal θ(Q_H)² (diff `4.2e-13`). Complement theta
  `9.39281264358 = 49/theta(Q_H)` (consistent with vertex-transitive product;
  not an alpha bound). Haemers diagonal-ansatz ranks (F3:40, F5:45, F7:46)
  are far above 5.216; no Haemers tightening.
- **w3:** orbit-averaged Delsarte LP on Q_H² gives
  `theta_Q_sq = 27.21453015024096 = theta(Q_H)²` (diff 0); no smaller finite
  upper bound; all-8 spectra equal confirmed. Dual LP t equals theta(Q).
- **w5:** alpha(Q_H) witness size 4 verified; Q_H² witness size 20 verified
  (190 pairs/0 conflicts); lifted C7^6 code size 980 verified exactly; Q³
  product lower 80 (20×4) reported (not re-run). No capacity claim.
- **Lead:** `qh_basic.json` S sets, degrees, edges, triangles all match our
  independent reconstruction; lead Q² candidates size 18 and 16 verified.

## 5. Blockers / limits

- SDP values are numerical (CLARABEL ~1e-8); the exact rational dual gives a
  rigorous upper `5.216816921...` for all 8 by isomorphism, slightly above
  the numeric optimum. No exact algebraic equality certificate of θ³/7 is
  claimed here beyond numerical agreement.
- α(Q_H²) exact value remains open in `[20,27]`; only lower20 and theta upper
  27 are certified. Schrijver/Haemers/LP probes in sibling outputs do not
  tighten the upper bound.
- w1 `q2_milp.json` is invalid (above); all other sibling exact witnesses
  audited here agree.
