# p102-w3 submission

- **Verdict:** no counterexample; no completed new rigorous P1≤p* for n24new/n30new from me; exact F2 reductions + 65/65 verification + 33/33 validator; **Phase101 w1 n21 BnB soundness bug found and reproduced exactly**.
- Best p±1: n21 `.4968534945908336`, n24new `.4984566348240828` (G negative), n30new `.5101904411334427` (G21 +.0003037, G12 +.0018121); all < p*=.5260475418008435 and gains < δ_A p* (.00031318 / .00186847).
- Rigorous: D/Z/W/ranks (rows 7721/22755/355543; dimW 13/14/19; rankK 7/8/10), F2 block structure (n24: 7721+2·7517, coset size 7517; n30: 11·7721+2·18·7517=355543, D9 47 rows), exact 120-digit Decimal distributions/gains, F2 decomposition formulas, Cw=Z21 mod m(u), Z factor identities.
- n24new reduction: `Z24 p_+ = good_D21(t)+2u³ good_C(λ_C·t+σ)`, (t,σ)∈F7¹³×F7. n30new reduction via D9 rows with y5 classes.
- Audit: w1 `bnb_bad.cpp` calls `dfs(1,...)` → t[0]=0 fixed; reproduced w1 n21 JSON exactly (nodes 11,951,440, pruned 10,244,089, 42 s). So Phase101 n21 "complete" proof covers only hyperplane t0=0; corrected solver `bnb_w3.cpp` (dfs(0)) run did NOT complete in 300 s: 69,206,016 nodes, pruned 59,319,435, leaves 0, complete=false, minSlack 8.07e-9 (`outputs/04_bnb_n21_corrected.json`). Phase101 n21 bound therefore NOT established.
- Partial: n24 F2-reduced BnB 1,000,001 nodes (not proof); coset-only max `good_C/Cw=.8324587>p*` ⇒ decoupled bound impossible (not a total counterexample). n30 BnB not attempted.
- Recurrence-only; no Θ claim.
