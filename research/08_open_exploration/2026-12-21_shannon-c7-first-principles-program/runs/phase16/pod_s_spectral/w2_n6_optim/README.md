# Phase 16 / Pod S / c7-s-w2 — R_phi / R2 optimization at n=6 starting at H x H

**Write scope:** this directory only (`runs/phase16/pod_s_spectral/w2_n6_optim/`).
No git/installs/pycache/other-pod writes.

## Outcome

No point with `R_phi<=0` and no value lower than **H x H** was found.  Best known point
remains `H⊗H` (H = uniform on the n=3 hyperplane `x0+2x1+3x2=0`, u1):

```
R_phi(HxH n=6) = 0.30498132590759086 = 2 * 0.15249066295379543
R2(HxH n=6)    = 0.16250242217730482 = 2 * 0.08125121108865241
target = 0.90007409401143581, Ephi = 1.2050554199190266, EH = 1.4881433647523385
c = Rphi/n = .050830220984598475, c2 = R2/n = .027083737029550803 (same per coordinate as H)
```
Per-level HxH rows (levels 0..5): levels 0 and 3 carry all entropy:
`Ephi=.60252770996, E[−lnC]=.53128825809, E_adj=.25474932104, E C=.58784718278`
(C range single .58784718); levels 1,2,4,5 are deterministic adjacent
`C=1, Ephi=0, E[−lnC]=0, E_adj=.25474932104`.  So the entropy target is paid
exclusively by one branching level per 3-coordinate block.

## Search performed

- **P3 face (`P3=ker R3∩Δ` at u1), 80 random LP vertices:** min `Rphi=.79844864`,
  min `R2=.62288073` — all far above H (.15249/.08125).
- **134 convex mixtures on P3** (H vs random vertices at t=.1,.25,.5,.75,.9; random
  pairs): min `Rphi=.43221875`, min `R2=.26762022` — above H.
- **All 8 allowed hyperplane-code directions in P3** (`(1,2,3),(1,2,4),(1,3,2),
  (1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`): every uniform hyperplane distribution gives
  exactly `Rphi=.15249066295`, `R2=.08125121109`, same per-level sequence as H.
- **Mixtures of the 8 hyperplane minimizers:** uniform mixture `Rphi=1.67956718`,
  best of 40 random Dirichlet mixtures `Rphi=1.17778813` (`R2=.99266870`) — much above H.
- **P2 face, 120 random LP vertices:** best `Rphi=.47951126` (`c=.23975563`),
  best `R2=.36796313`; per-coordinate above H's `.05083`, so partitions involving P2 are
  not lower (H is the lowest found n=2/3 building block).
- **Product submanifold `p⊗q`, p,q in P3:** `Rphi(p⊗q)=Rphi(p)+Rphi(q)` and R2
  additive; best found = p=q=H → `.30498133` / `.16250242`. No lower product found.
- **n=6 sparse exact sequential evaluator:** implemented in `scripts/sparse6_lib.py`;
  for any p it enumerates each x's `<=3^6=729` strong-product neighbors (W_xy>0) and
  computes all conditional groups `q_i`, C_i, phi(C_i), E_adj exactly.  Validated on
  HxH (support2401): `Rphi=.3049813259076658`, `R2=.1625024221773247`, target
  `.9000740940114079`; runtime ~10 s per HxH-scale support.  **Non-product n=6
  mixture evaluations were not completed before the wrap**; no lower/negative candidate
  from them.

## Files

- `scripts/seq_lib.py` — n=3 sequential rows, phi7, summaries.
- `scripts/01_hxh.py` → `outputs/01_hxh_n6.json` (HxH per-level table).
- `scripts/02_p3_search.py` → `outputs/02_p3_search.json`.
- `scripts/03_p2_search.py` → `outputs/03_p2_search.json`.
- `scripts/sparse6_lib.py` — exact n=6 sparse sequential evaluator.
- `outputs/03_all_hyperplane_dirs.json`, `04_mix8_hyperplanes.json`,
  `05_summary.json`, `06_sparse6_validation.json`.

All values are floating-point numerical; no finite-only Theta(C7) claim and no proof of
an all-n positive bound.  Best candidate remains HxH; the exact missing target is a
non-product n=6 point with Rphi≤0 or lower per-coordinate, and an all-n bound on
Rphi/R2 from global minimality.
