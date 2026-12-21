# Phase 2 / Pod S / c7-s-w2 — closure hypotheses beyond Fekete

**Write scope:** this directory only
(`runs/phase2/pod_s_spectral/w2_closure_hypotheses/`).  No git, no installs, no
`__pycache__`, no writes outside.

## Verdicts (one line each)

- **(c) reflexive hom-density monomials (lead's corrected family).**
  `t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}` is exactly strong-product multiplicative
  (`M_{G boxtimes H}=M_G tensor M_H`), `t(F,K_n)=1`, and on `Kbar_m`,
  `t(F,Kbar_m)=m^{-d_F}` with `d_F=|V(F)|-c(F)`.  Monomials are exactly multiplicative.
  **Exact identity** for all 31 connected loopless `F` with `<=5` vertices:
  `hom(F,C7^refl)=(7/6) hom(F,C6^refl)`, i.e. `t_F(C7)=t_F(C6)(6/7)^{d_F}`.  Hence any
  such monomial with `f(C6)>=3` and edgeless growth exponent `>=1` satisfies
  `f(C7)>=(7/6)f(C6)>=7/2=3.5` — an exact dual certificate explaining the LP optimum
  `f(C7)=3.5`.  Adding K4, diamond, paw and **all** connected `<=5`-vertex F keeps the
  LP optimum at **3.5**.  The identity fails at `F=C6` (`hom=858` vs `987`, expected
  `1001`); allowing larger F drops the finite-testbed LP to `sqrt(10)=3.16227766`
  (forced by exact `alpha(C7^2)=10`), and with the known all-n lower bound
  `f(C7)>=Theta_lo` it reaches `Theta_lo`; but those extremal monomials **fail validity
  on random graphs** (`f<alpha`, 7 violations) and **fail cohom monotonicity**, so they
  are not valid upper bounds.  Single densities already fail monotonicity:
  `t_K2(C5)=3/5 > 3/7=t_K2(C7)` although `C5<=_c C7`.
- **(a) catalytic closure.**  Proved general identities: multiplicative F -> both
  inf/sup transforms equal F; submultiplicative F -> sup transform = F; supermultiplicative
  F -> inf transform = F.  Consequently `theta`, `chi_bar_f`, fractional Haemers are
  unchanged; `alpha` and `rho2` have trivial inf-catalysis (and their sup-catalysis at C5
  is `>=5/2>theta(C5)`); the p-th power variant `F^p` fails normalization/alpha for
  `p!=1` (`theta^{1/2}(C5)=5^{1/4}=1.495<2`).  No new valid monotone submultiplicative
  parameter was obtained.  (An earlier guess that inf-catalysis of `chi(Gbar)` equals
  `chi_f(Gbar)` was wrong; the question is left open, not claimed.)
- **(b) target/cover closure.**  `f_beta(G)=inf{beta(T): G<=_c T}` is always
  cohom-monotone; if `beta` is cohom-monotone then `f_beta=beta` (so `theta`, `H_f`,
  `chi_bar_f`, `alpha`, `rho2` are fixed); if `beta` is submultiplicative, `>=alpha` and
  `inf beta=1`, then `f_beta` is a monotone submultiplicative normalized upper bound on
  Theta (a new closure operation, scalar only, additivity not guaranteed).  **Exact
  counterexample:** for `beta=Phi_box=1+r_+` (recorded `beta(C7)=3`, `beta>=alpha`),
  `f_beta(C7)=3`; if `f_beta` were submultiplicative then
  `f_beta(C7^2)<=9`, contradicting `f_beta(C7^2)>=alpha(C7^2)=10`.  So the target
  closure of `Phi_box` is not submultiplicative.
- **(c-old) ordinary (loopless) hom-density monomials.**  `t_F(K1)=0` for every F with an
  edge, and `t_F(Kbar_m)=0` (edge F) or `1` (edgeless F); proved no finite monomial of
  them is a normalized cohom-monotone upper bound on alpha.  Exact small values in
  `outputs/03_closure_other.json`.
- **(d) operator norm.**  `F(G)=||I+A_G||_op=1+rho(A_G)` is exactly multiplicative
  (tensor product), but `F(Kbar_m)=1<m=alpha(Kbar_m)`; `|V|/(1+rho(A_G))` fails at C5
  (`5/3<2`).  No candidate.

## Files

- `submission.md` — full write-up with proofs, tables, exact certificates, blockers.
- `scripts/reflexive_lib.py` — graph builders (verified G27 SRG(27,10,1,5)), exact
  reflexive hom counts (variable elimination; K5 via clique counts), exact alpha.
- `scripts/01_reflexive_monomials.py` — density/LP computations (F sets, 161-graph
  testbed, dual marginals, exact identities via the LP).
- `scripts/02_validate_reflexive_candidates.py` — exact identity checks, C6 failure,
  calibration C5/G27/C7, random-graph falsifications, monotonicity counterexamples.
- `scripts/03_closure_other.py` — target closure, catalysis, ordinary hom-density no-go,
  operator norm.
- `outputs/01_reflexive_monomials.json`, `02_validate_reflexive_candidates.json`,
  `03_closure_other.json`.

## Reproduce

```bash
cd runs/phase2/pod_s_spectral/w2_closure_hypotheses
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_reflexive_monomials.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_validate_reflexive_candidates.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_closure_other.py
```

## Calibration / no-claim statement

Key calibration at LP/extremal candidates (see submission.md):
`C5>=sqrt5` (extended candidates give exactly `sqrt5`), `G27<=7` (extended candidates
give `6`), `C7` ladder values `3.5` (lead F set, no window), `sqrt10` and `Theta_lo`
(extended F, below theta but invalid on random graphs and non-monotone).  No finite-level
number is claimed as a Theta(C7) bound; the only valid all-n statements are the exact
identities/inequalities in `submission.md`.
