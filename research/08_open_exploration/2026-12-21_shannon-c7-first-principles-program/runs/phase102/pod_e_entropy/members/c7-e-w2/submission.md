# p102-w2 submission (B=n30new F2 factor search/partial proof)

- **Verdict:** PARTIAL/OPEN. No counterexample to P1≤p*; no completed rigorous all-ℓ bound for n30new by this worker. No rate/gain improvement claim.
- **Exact F2 reduction:** W30* ≅ F7^13(φ)×F7^6(τ), ℓ(y,x)=τ(y)+φ(x̃), x̃=x−y5·v, v=−e13 (physical column22), x̃∈W21.
  P1=(Z21/Z30)[Σ_{D9_0}wy q0(φ,τ(y))+2Σ_{D9_1}wy q1(φ,τ(y))]. Class sizes 11/18/18, D30=11·7721+2·18·7517=355543.
- **Validation:** factorized evaluator vs direct 355543-row sums ≤3.1e−13 over random (φ,τ) and all 30 physical coordinates (`outputs/09_validate.json`).
- **Best found:** physical coordinate e22: p±1=.51019044113344272118…<p*=.52604754180084351532…, margin .0158571006674…; p2=p3=0; G21=+.00030373486906307363, G12=+.00181214300723123652 (exact Decimal in `outputs/08_exact_decimal.json`), both < δ_A p*.
- **Search:** exact inner τ max over all 117649 τ; SA best .5006823; single-coordinate steepest ascent from physical seeds best e22 .5101904 (strict local max); 24 random restarts best .4932208; no value above p*.
- **BnB:** not completed. Prefix analysis with low-weight basis: random prefixes prune only at depth 10/11; exhaustive factor BnB would need ~1.4e8 depth-10 prefixes × 117649 τ. Conditional uniform-shift-cap LP prunes 104065/117649 τ but caps are heuristic lower bounds, not proven.
- **Correction incorporated:** Phase101 n21 BnB used dfs(1) fixing t0=0; its n21 bound is not cited or used here.
- **Rigorous only:** structure/parametrization/weight identities, exact candidate distributions/gains, numeric validation. All-ℓ P1≤p* and universal gain bound remain open. Recurrence-only, not Theta.
