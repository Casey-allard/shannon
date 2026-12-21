# Pod S / worker c7-s-w2 — graph-limit / asymptotic-spectrum / convex-corner track

**Write scope:** this directory only (`runs/phase0/pod_s_spectral/w2_graphlimit_corner/`).
**Status:** complete phase-0 submission (2026-12-21). No git used; nothing outside the
write scope touched.

## Files

- `submission.md` — full technical write-up (framework derivation, exact W32.3 window,
  candidates + kills, calibration).
- `scripts/01_framework_window.py` — exact rational verification of the window
  constants and algebraic root-isolation certificates.
- `scripts/02_candidate_corners.py` — CVXPY/CLARABEL+SCS calibration of the
  angle-threshold theta corner `C_t` and the level-2 Lasserre bound `rho_2`.
- `scripts/03_calibration_exact.py` — exact/MILP/SDP calibration: alpha(C7)=3,
  alpha(C7^2)=10, alpha(C5^2)=5, alpha(G27)=6, theta SDP values (two solvers),
  VP-entropy values, C5^2 and nonlinear C5^4 codes, Haemers rank 7 on G27.
- `scripts/04_monotonicity_submult_test.py` — empirical law test of `rho_2` on all
  unlabeled graphs with <=4 vertices and small strong products.
- `scripts/05_lasserre2_big.py` — optional larger `rho_2(C5^2)` / `rho_2(G27)` SDPs;
  the `C5^2` solve (326x326 PSD, 1401 variables) was launched but not completed in this
  session, so no value is claimed and no output JSON is present.
- `scripts/06_pullback_lp.py` — C4 pullback LP diagnostic from `C5 -> C7bar`.
- `outputs/*.json` — machine-readable results for each script.

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_framework_window.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_candidate_corners.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_calibration_exact.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_monotonicity_submult_test.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_pullback_lp.py
```

## Main results

### Framework (Task 1) — [Proved], exact

- Spectral point `f` <-> convex-corner functor `C_f` with entropy `F(G,P)=H_{C_f(G)}(P)`
  (Vrana Thm 5.10); `f(G)=max_P exp F(G,P)`; for vertex-transitive `G`,
  `f(G)=1/max_{a in C_f(G)} (prod_v a_v)^{1/|V(G)|}`.
- Known corners: `C_{chibar_f}(G)=VP(Gbar)` gives fractional clique cover
  (`f(C7)=7/2`); `C_theta(G)=TH(Gbar)` gives Lovasz theta
  (`f(C7)=theta(C7)=3.3176672073940954...`, `f(C5)=sqrt5`); fractional Haemers is the
  block-matrix-rank spectral point (`H_f^F(C7)=7/2`).  Traps `FRAC`, `QSTAB` give 2,
  and naive `VP(G)` gives `7/3<alpha(C7)=3`.
- Exact universal constraints for `x=f(C7), y=f(C7bar), c=f(C5)`:
  `xy>=7`, `y<=min(c,7/3)`, `c in [sqrt5,5/2]`, `x in [Theta_lo,7/2]`.
  If `x<theta(C7)` and `c=sqrt5` then `y in (7/x, sqrt5] subset (theta(C7bar), sqrt5]`,
  `theta(C7bar)=7/theta(C7)=2.109916264174742...`.
  Exact rational non-emptiness certificate: `5*Theta_lo^2 > 49` (`Theta_lo=3.2588407547461085`).
  `theta(C7)` is the isolated root in its certified interval of `t^3+7t^2-49t+49`;
  `theta(C7bar)` of `s^3-7s^2+7s+7`; rational Taylor/Machin intervals in
  `outputs/01_framework_window.json`.

### Candidate A (live, asymptotic-spectrum construction, direction b) — [Proved closure theorem], [Open lemma]

`F_2(G)=lim_n rho_2(G^{boxtimes n})^{1/n}`, `rho_2` = level-2 Lasserre SDP bound on
`alpha`.  The closure theorem proves: if `rho` is cohom-monotone, normalized, `>=alpha`
and satisfies `rho(G boxtimes H) <= C rho(G)rho(H)`, then `F_rho` exists, is
cohom-monotone and submultiplicative, `F_rho >= Theta`, and
`F_rho(G) <= C^{1/n} rho(G^{boxtimes n})^{1/n}` for every n.

**Exact missing lemma:** prove (H2) cohom-monotonicity and (H3) strong-product
submultiplicativity up to `C` for `rho_2` with enough asymptotic control of
`rho_2(C7^n)^{1/n}`.  The C5 gate forces `C >= rho_2(C5^2)/rho_2(C5)^2 >= 5/4 = 1.25`
(using exact `alpha(C5^2)=5` and numerical `rho_2(C5)=2`), so recorded finite-level
values cannot work: n=1 gives `<=3.75`, recorded n=4 gives
`1.25^{1/4}*3.272087=3.45981 > theta(C7)`.  The n=4 root would need to be `< 3.137656`,
n=8 `< 3.226406`, n=10 `< 3.244455`.  Only `liminf_n rho_2(C7^n)^{1/n} < theta` can
certify the window.

### Candidate B (concrete new corner functor attempt) — [Killed]

Angle-threshold theta corner
`C_t(G)={x>=0: exists unit u_v,c, <u_v,u_w><=t on NON-edges of G, x_v<=<u_v,c>^2}`.
`(C1)` and `(C4)` proved for all t; `(C2)`-left proved for `t in [0,1]`; `(C2)`-right
open; **`(C3)` fails for every t>0** exactly (`max(x1+x2) on C_t(Kbar_2)=1+t>1`); and
numerically `f(C5)=2.236068` at t=0, `2.2333075 < sqrt5` at t=0.001,
`2.2087661` at t=0.01, `2.1059153` at t=0.05 (SCS agrees), so every t>0 violates
`f(C5)>=Theta(C5)=sqrt5`; t<0 gives `f(C7)>theta(C7)`.  t=0 is exactly the known
theta corner.  G27 check: t=0 gives 9, t=0.05 gives 6.4285715<=7 but C5 fails.

### Other kills

- Power-projection corner `proj_1 VP(G^k)`: contains all-ones for C5 (the 5-code
  `{(t,2t)}` in C5^2 projects to `(1,...,1)`), so `f(C5)<=1<2=alpha(C5)` -> invalid.
- Renyi-entropy deformation: fails the (P3)/(C3) mixing identity `h(p)` for `alpha !=1`.
- C4 pullback LP from `C5->C7bar`: optimum geo mean is `1/sqrt5=0.4472` > `1/theta`,
  so C5 pullbacks alone do not obstruct a window point.

### Calibration summary (exact / dual-solver)

- `alpha(C7)=3` (exact B&B), `alpha(C7^2)=10` (exact MILP), `alpha(C7^3)=33` (recorded;
  30s HiGHS run reached only 31, no independent cert claimed), `alpha(C5^2)=5` (exact
  MILP), `alpha(C5^4)=25` (explicit nonlinear keyed-flat code, 0 conflicts),
  `alpha(G27)=6` (exact MILP).
- `theta(C5)=sqrt5=2.2360679...`, `theta(C7)=3.3176672073940954...`,
  `theta(C7bar)=2.109916264174742...`, `theta(C7^2)=11.006916...=theta(C7)^2`,
  `theta(G27)=9.0000000...`; CLARABEL and SCS agree to ~1e-7.
- `chibar_f(C7)=3.5000000`, `chibar_f(C5)=2.5000000` from `VP(Gbar)` entropy;
  naive `VP(C7)` gives `2.3333333=7/3<3` (trap).
- Haemers rank-7 witness on G27: `rank(I-A_G27)=7`.
- `rho_2` on small graphs equals alpha to solver accuracy and (H2) holds on all 201
  ordered pairs from the 18 unlabeled graphs with <=4 vertices; product ratios on
  small products are 1 to ~1e-7 (evidence only).
