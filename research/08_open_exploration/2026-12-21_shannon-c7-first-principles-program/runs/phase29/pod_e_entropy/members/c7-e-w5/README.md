# c7-e-w5 — Phase 29: independent n12 D-trie direct-sum values; H−L=8ln7−12lnθ; direct sums R2/R_phi positive

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-155`. **Harness PASS 3/3** (`outputs/ptc_phase29_report.json/.txt`).

## Independent n12 D-trie values

D-trie: `D=K⊥∩{0,±1}^n`, leaf weights `W_d=u1^wt(d)/Z`, node masses; `C_i=Σ child mass²/node mass²`; `R2=ΣE[−ln C_i]−Ea ln1/u`, `R_phi=ΣEφ(C_i)−Ea ln1/u`. Direct-sum D sets built as Cartesian products `D=D6a×D6b` or `D9×D3`; all basis rank4, hitting, `m=Z/|K⊥|=θ^-12` error `<1e−12`.

| K (n=12 unless noted) | D size | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| lead K6⊕K6 | 169 | **.380506946052** | **.657640101119** | .211297533799 | −.130694001636 |
| K*⊕K* | 121 | **.061494215950** | **.656389156946** | −.040796239919 | .096342222157 |
| K6⊕K* | 143 | **.221000581001** | **.657014629032** | .085250646940 | −.017175889740 |
| n9shear⊕H line | 117 | **.087541969856** | **.668922237743** | .060428640989 | .084426995957 |
| n9 shear alone (n=9) | 39 | **.006290758767** | **.516431574789** | −.020822570100 | .003175784869 |

Tensor additivity verified: `K6⊕K6=2×K6`, `K*⊕K*=2×K*`, `K6⊕K*=K6+K*`; n9 shear values match brief exactly (`Ea=2.80124396`, target1.649547815, `C_full=.191527553`, `R_J=−.020822570`, `R_phi=.516431575`, `R_full=.003175785`), and `R2` adds the H-line `.081251211089`, `R_phi` adds `.152490662954`. **All R2 and R_phi values positive**; n12 direct sums no counterexample.

## H−L n12
`H(p)−L12=(12−4)ln7−12lnθ=8ln7−12lnθ=1.176138541482` positive (4×n3 `.294034635370`; n9 `.882103906111`); all direct-sum R_phi below H−L. `H=ln7^8`, `L12=12lnθ`.

## Phase-29 member audit
- **w1 `trie12.json`:** checks match ours: `K6⊕K6 R2=.380506946052,Rphi=.657640101119,RJ=.211297533799,Rfull=−.130694001636`; `K*⊕K* R2=.061494215950,Rphi=.656389156946,RJ=−.040796239919`; H−L `.1.17613854148`; formula `(n−dimK)ln7−nlnθ` matches `8ln7−12lnθ`. w1 `trie_dp.json` n3/n6/direct-sum checks match earlier.
- **w2 `01_n12_hitting_scan.json`:** 132 n12 planes / 124 greedy attempts (Hcube range117–171); **min R2 `.061494215950` and min R_phi `.656389156946`, both at direct K*⊕K***; min `R_J=−.040796239919`; min `R_full=−.274558079785` (greedy_66); **`any_R2_le_0=False`, `any_Rphi_le_0=False`**; `any_RJ_le_0=True`, `any_Rfull_le_0=True`. R_J/R_full negative hits remain but R2/Rphi positive; numeric greedy search not exhaustive.
- **w3/w4 outputs absent at harness run** (inventory logged). No uncorroborated counterexample/minimum accepted.
- No R2/R_phi≤0 found; no all-n proof of R2/R_phi positivity; R_J/R_full positivity already refuted n6/n9; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase29_harness.py`.
