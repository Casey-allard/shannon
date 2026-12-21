# Phase 5 / Pod S / c7-s-w2 — H3 attack: unbounded ratio of rho_2

**Write scope:** this directory only (`runs/phase5/pod_s_spectral/w2_unbounded_search/`).
No git/installs/pycache/other-pod writes.

## Verdict

H3 (`rho2(G boxtimes H) <= C rho2(G) rho2(H)`) remains **open**; no unbounded-ratio
sequence was found.  The best numerical lower bound on C is improved:

- **Paley(13):** exact `alpha(P13^2)=13` (HiGHS MILP, optimal 54.4 s) and
  `rho2(P13)=3.00000000006` (invariant SDP SCS, 3 variables / 53x53 moment matrix).
  `R(P13,P13)=rho2(P13^2)/rho2(P13)^2 = 13/9` numerically (conservative
  `rho2(P13)<=3.01` gives `1.4345`); `rho2(P13^2)=13` exactly by
  `13=alpha<=rho2<=theta=13`.  So **C >= 1.44444... (numerical)**.
- **Q_H:** verified the Phase-3 21-point independent set in `Q^2` (210 pairs, 0 conflicts)
  using our own Q builder; with Phase-4 `rho2(Q)<=4.00657`,
  `R(Q,Q)>=21/4.00657^2 = 1.308199 > 5/4` (rigorous given recorded upper bound);
  numeric `rho2(Q)=4` gives `21/16=1.3125`; if `alpha(Q^2)=22` then `>=1.3709`.
- **C5:** `R(C5,C5)=5/4=1.25` exact.  **C7:** `10/9=1.111` numeric.
  **C9:** `alpha(C9^2)=18` exact (our MILP), `R>=18/16=1.125` numeric.
  **C11:** `alpha(C11^2)=27` exact, `R>=27/25=1.08` numeric.
- **Kneser KG(n,2):** `theta=alpha=n-1` implies `Theta=alpha` and `alpha(G^2)=alpha^2`
  exactly; hence `R=1` exactly (for n where rho2=theta=alpha; numeric n=5,6,7).
- **Mycielski complements M_k = complement(H_k):** `alpha=2`, `rho2=2` (Phase 1 w2 for
  k=0..3); `M_k` contains induced C5 so `alpha(M_k^2)>=5`; since `H_k` is triangle-free,
  a clique in `H_k OR H_k` gives a 2-colouring of a complete graph by triangle-free
  graphs, so by Ramsey `R(3,3)=6`, `alpha(M_k^2)<=5`.  Thus `alpha(M_k^2)=5` exactly
  for all k and `R>=5/4` for all k (bounded, no growth despite theta(M_k) increasing).
- **Observed sup ratio in all Phase 1-5 data: 1.44444 (Paley13).**  No family with
  growing ratio found.

## Why fixed-alpha families cannot give unbounded ratios

For loopless `H=Gbar`, `alpha(G^2)=omega(H OR H)`.  A clique of size m in `H OR H`
is a set of pairs `(h_i,k_i)` with for every i≠j either `h_i~h_j` or `k_i~k_j`; choosing
a witnessing coordinate 2-colours `K_m` with each colour class a subgraph of a blow-up
of `H`, hence `K_{alpha(G)+1}`-free.  Therefore
`alpha(G^2) <= R(alpha(G)+1, alpha(G)+1)-1`.  In particular for `alpha=2`: <=5 (sharp
at C5 / Mycielski complements); for `alpha=3`: <=R(4,4)-1=17, so
`alpha(G^2)/rho2(G)^2 <=17/9=1.889` (with rho2>=alpha); larger alpha allows larger
finite caps but no unbounded sequence was exhibited.

## Files

- `scripts/01_unbounded_ratio_report.py` — verifies 21-set, computes Paley13 `rho2`/`theta`,
  C9^2/C11^2 alphas, assembles family/ratio table.
- `outputs/01_unbounded_ratio_report.json` — all numbers.

Reproduce:

```bash
cd runs/phase5/pod_s_spectral/w2_unbounded_search
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_unbounded_ratio_report.py
```
