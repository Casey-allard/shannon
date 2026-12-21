# Phase 1 / Pod S / worker `c7-s-w1` — H2 cohomomorphism monotonicity of `rho_2`

**Write scope:** only this directory (`runs/phase1/pod_s_spectral/w1_h2_monotonicity/`).
Same compute rules: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git, no installs, no
`__pycache__`, no protected-path or other-pod writes.

## Bottom line

1. **`rho_2` implemented independently** with CLARABEL and SCS; exact calibration
   `rho_2(C5)=2`, `rho_2(C7)=3`, `rho_2(Kbar_n)=n`, `rho_2(K_n)=1` (n=1..6);
   CLARABEL max error `2.6e-8`, SCS max error `6.0e-5`; calibration passes at `1e-4`.
2. **H2 is PROVED for all finite graphs.** If
   `G <=_c H` (i.e. `hom(complement(G) -> complement(H))`), then
   `rho_2(G) <= rho_2(H)`. Proof: push a degree-4 pseudo-distribution along the
   cohomomorphism. Fibers are cliques in `G`, so the linear forms
   `F_h = sum_{g in phi^{-1}(h)} x_g` obey `F_h^2=F_h` and `F_h F_{h'}=0` for
   edges `h~h'` in the quotient ideal; define `nu(U)=mu(prod_{h in U}F_h)`.
   The new moment matrix is `B M_mu B^T >= 0` and the objective is exactly
   preserved. Detailed proof in [`submission.md`](submission.md) §3.
   Numerically corroborated on two non-injective pushforward pairs
   (`scripts/04_pushforward_product.py`).
3. **Exhaustive H2 test:** all 208 unlabeled graphs with `n <= 6` vertices
   (counts 1,2,4,11,34,156); **28,594 ordered cohom-comparable pairs**, **0
   violations** (CLARABEL tolerance `1e-4`; min margin `rho_2(H)-rho_2(G)` =
   `-1.61e-7`, solver noise). `rho_2=alpha` on all 208 graphs to `<=1.33e-7`,
   so the test is consistent (and non-trivial H2 could only start at a graph with
   `rho_2>alpha`).
4. **Structured tests:** 58 cohom pairs among graphs up to 10 vertices (C5, C5bar,
   C7, C7bar, C8, C9, C10, P6, P7, P8, Petersen), **0 violations**; extended
   named table (Grötzsch, Paley13, C9bar, C10bar, C11bar, KG(6,2)) all
   `rho_2=alpha`; deterministic random search n=7..10 found no graph with
   `rho_2>alpha`.
5. **Direction correction (important).** The Phase-1 assignment parenthetical
   "`G <=_c H` (exists hom `Hbar -> Gbar`), check `rho_2(G)<=rho_2(H)`" is
   reversed. The mathematically consistent cohomomorphism order (Vrana (S3) and
   `alpha`-monotonicity) is `G <=_c H iff hom(Gbar -> Hbar)`. Under the literal
   reversed direction, `G=C7`, `H=C5` is an immediate "counterexample"
   (`hom(C5bar -> C7bar)` exists but `rho_2(C7)=3 > 2=rho_2(C5)`). We test the
   correct direction; because all ordered pairs are enumerated, both orientations
   are covered.
6. **Supermultiplicativity PROVED:** `rho_2(G boxtimes H) >= rho_2(G) rho_2(H)`
   via the product pseudo-distribution `rho(U)=mu(pi_G U) nu(pi_H U)`; its moment
   matrix is a principal submatrix of `M_mu_ext (x) M_nu_ext`. Numerically
   checked on `C5 x C5` (basis 226, min eigenvalue `-4.7e-10`, objective `4`)
   and `C5 x E2` (objective `4`). Since `alpha(C5^2)=theta(C5^2)=5`, this is the
   correct lower-bound side for `rho_2(C5^2)=5` and `C>=5/4`.
7. **H3 remains OPEN / not implied by H2 or supermultiplicativity.** H3 is the
   upper-bound law `rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)`. Supermultiplicativity
   is a lower bound. Consequently `F_2(G)=lim_n rho_2(G^{boxtimes n})^{1/n}
   = sup_n ...` exists by Fekete (bounded by `theta(G)`), satisfies
   `F_2 >= Theta` and `F_2 >= rho_2`, but `F_2` is not shown to be a spectral point
   and no all-n upper bound follows from the finite values; `C >= 5/4` (from
   `rho_2(C5^2)=5 > 2^2`) is the forced constant in H3.
8. **Other monotonicity:** induced-subgraph monotonicity PROVED by zero extension
   of moments; non-surjective plain homomorphism monotonicity is false even for
   `alpha` (`K1 -> Kbar_2`, `rho_2 1<2`); 7 surjective-hom structured pairs tested
   with 0 violations (not a theorem here).

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| H2 | `rho_2` cohomomorphism monotonicity | **PROVED (all finite graphs)** | `submission.md` §3; numerical checks `04_pushforward_product.json` |
| CAL | independent implementation + C5/C7/Kn/Kbarn calibration | **verified** | `outputs/01_verify_rho2.json` |
| EX6 | all unlabeled n<=6, all ordered cohom pairs | **verified, 0 violations** (28,594 pairs) | `outputs/02_exhaustive_n6.json` |
| STR | structured graphs up to 15 vertices, 58 cohom pairs up to 10 | **verified, 0 violations** | `outputs/03_structured_h2.json` |
| SUP | `rho_2(G boxtimes H) >= rho_2(G)rho_2(H)` | **PROVED**; product moments checked | `submission.md` §4; `outputs/04_pushforward_product.json` |
| H3 | upper submultiplicativity up to `C` | **OPEN**; `C>=5/4` forced | `submission.md` §4.3 |
| GAP | graphs with `rho_2>alpha` | **none found** (all n<=6; named to n=15; random n=7..10) | `outputs/05_gap_search.json`, `03_structured_h2.json` |
| IND | induced-subgraph monotonicity | **PROVED** (zero extension) | `submission.md` §5 |
| HOM | plain hom monotonicity | **false non-surjectively** (`K1->Kbar2`); true on 7 surjective tests only | `submission.md` §5 |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/rho2lib.py` | independent `rho_2` SDP (CLARABEL/SCS), exact homomorphism backtracking, unlabeled graph generator |
| `scripts/01_verify_rho2.py` | calibration on Kn, Kbarn, C5,C5bar,C7,C7bar,P6,Petersen (two solvers) |
| `scripts/02_exhaustive_n6.py` | all 208 unlabeled graphs n<=6, rho_2 (CLARABEL+SCS), alpha, all ordered cohom pairs |
| `scripts/03_structured_h2.py` | structured graphs up to 15 vertices, H2 pairs up to 10 vertices, surjective hom tests |
| `scripts/04_pushforward_product.py` | numerical pushforward (H2) and product supermultiplicativity feasibility checks |
| `scripts/05_gap_search.py` | deterministic random/named search for `rho_2>alpha` |
| `scripts/06_make_summary.py` | aggregate `outputs/summary.json` |
| `outputs/01..05_*.json`, `outputs/summary.json` | machine-readable results |

## Reproduce

```bash
cd scripts
for s in 01_verify_rho2.py 02_exhaustive_n6.py 03_structured_h2.py \
         04_pushforward_product.py 05_gap_search.py 06_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

(`02_exhaustive_n6.py` takes ~3 min because it solves CLARABEL+SCS on all 208
graphs; `03` ~80 s including KG(6,2); `05` ~40 s.)
