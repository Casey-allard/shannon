# c7-e-w5 — Phase 30: independent n15 D-trie direct sums; H−L=10ln7−15lnθ=1.47017317685; R2/R_phi positive

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-158`. **Harness PASS 3/3** (`outputs/ptc_phase30_report.json/.txt`).

## Independent n15 D-trie direct sums
D-trie: `D=K⊥∩{0,±1}^15`; direct sums build D as Cartesian products; leaf weights `W_d=u1^wt/Z`; node masses; `C_i=Σ child mass²/node mass²`; `R2=ΣE[−ln C_i]−Ea ln1/u`, `R_phi=ΣEφ(C_i)−Ea ln1/u`. All basis rank5, hitting all nonzero `k` (full span check), `m=Z/|K⊥|=θ^-15` error `<1e−11`.

| K (n=15) | D | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| lead K6⊕n9shear | 507 | **.196544231793** | **.845251625348** | .084826196800 | −.062171215949 |
| K*⊕n9shear | 429 | **.037037866742** | **.844626153262** | −.041220690059 | .051346895947 |
| K6⊕K6⊕H line | 507 | **.461758157141** | **.810130764072** | .292548744887 | −.049442790548 |
| K*⊕K*⊕H line | 363 | **.142745427039** | **.808879819899** | .040454971169 | .177593433246 |
| H line^5 | 243 | **.406256055443** | **.762453314768** | .406256055443 | .406256055443 |

Tensor additivity verified: e.g. `K6⊕n9shear` R2 `.190253473025+.006290758767=.196544231793`, Rphi `.328820050559+.516431574789=.845251625348`; K* n9 `.030747107975+.006290758767=.037037866742`; `K6⊕K6⊕line` 2×.190253473025+.081251211089; K* line^5 etc. n9shear baseline verified `.006290758767/.516431574789`; all R2/R_phi positive.

## H−L n15
`H(p)−L15=ln7^10−15lnθ=10ln7−15lnθ=1.470173176852` positive; n12 `1.176138541482`; n9 `.882103906111`; n6 `.588069270741`; n3 `.294034635370`; all direct-sum R_phi ≤ H−L.

## Phase-30 member audit
- **w1 `trie15.json`:** MITM 7+8 D enumeration, 0.37s; checks match ours for K6⊕n9shear (`R2 .1965442318,Rphi .8452516253,RJ .0848261968,Rfull −.0621712159`), K*⊕n9shear (`R2 .0370378667,Rphi .8446261533,RJ −.0412206901,Rfull .0513468959`), and K6⊕K6⊕L3/K*⊕K*⊕L3; H−L `.1.47017317685`; formula `(n−dimK)ln7−nlnθ` matches.
- **w2 `01_n15_hitting_search.json`:** 268 planes; **min R2 `.037037866742` at direct K*⊕n9shear**; **min R_phi `.808879819899` at direct K*⊕K*⊕line**; min R_J `−.041220690059`; min R_full `−.693963327863` at `shear_lead_lead_20`; `any_R2_le_0=False`, `any_Rphi_le_0=False`; Hcube range363–795. No R2/Rphi≤0; negative R_J/R_full hits only.
- **w3 `01_n15_theory.json`:** PG(4,7)=2801 points/16806 nonzero vectors; H−L matches; direct sums match ours (`K6+n9shear .196544232/.845251625`, `K*+n9shear .037037867/.844626153`, `K6+K6+line .461758157/.810130764`, `K*+K*+line .142745427/.808879820`, `line^5 .406256055/.762453315`); quotes `n12best+line .125162076/.80733476`, `n12bestRphi+line .429851083/.726389804`, not independently re-evaluated here; theory qualitative, no positivity proof.
- **w4 `hitting5d_n15.json`:** 311 shears/335 hits/320 rows; min R2 `.037037866742` at `K*+n9best` (matches ours); min R_phi `.777532645768` at `n12(K*+2lines)+line_sh26`; `negative_R2=[]`, `negative_Rphi=[]`; direct sums and shears all positive; explicit MITM numeric/not exhaustive.
- **No R2/R_phi≤0** found in any audited output or our direct sums; no general 5D exhaustive negative/counterexample; no all-n proof of R2/R_phi positivity; R_J/R_full already refuted at n6/n9; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase30_harness.py`.
