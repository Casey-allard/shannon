# c7-v-w4 — Phase-102 FINAL: **RIGOROUS rank1 actual-gain no-improvement for B=n24new AND B=n30new, both outer A=n21,n12**, via fixed complete bad-symbol BnB. **AUDIT ALERT:** Phase101 w1 n21 BnB has off-by-one `dfs(1)` fixing t0=0 → its claimed complete n21 P1 bound is **invalid as stated**, must be retracted/re-run fixed. Global P1max≤p* for all functionals remains OPEN/no counterexample. No candidate/new record; recurrence-only, **not Θ/capacity/−lnα**; Rφ sole live unproved; R₂ dead finite; α(C7⁴)=108 never upper; n2 OPEN.

**6 entries** S102-01..05,ALL102-01. `submission.json` sha256 `3570c1c8c76ec1a997d179582e04767767c3bb408a66a9425d9ba12317268cbf`.

## S102-01 — Authoritative D/W/Z, searches, n21 proof audit
- n24new D22755 rankK8 **dimW14** Z10.509473441956603; n30new D355543 rankK10 **dimW19** Z18.922399020411333; u=1/(2cosπ/7), p*=.5260475418008436.
- Best-found P1 below p*: n24new `.49845663482408276` (sparse weight2; p2=.0632865 → gain negative); n30new `.5101904411334428` (e22; P2=P3=0). No P1>p* counterexample found; finite searches only. **Global P1max≤p* not proved.**
- **Phase101 w1 n21 BnB bug:** `bnb_bad.cpp` calls `dfs(1,0,t)` while branches assign `t[k]` and `rowsAt[k]` uses `t[0..k-1]`; `t[0]` is never branched (fixed 0). Therefore `06_bnb_n21.json` `complete=true` covers only t0=0, not all F7^13; claimed n21 rigorous P1≤.526047484 is invalid as stated. Fix `dfs(0)`; our fixed code cross-validates n24 leaves21 ↔ independent forced enumeration 41 inc ±. **Retract n21 claim pending fixed rerun.**

## S102-02 — Rigorous actual-gain no-go n24new/n30new × outer n21/n12
Fixed C++ bad-symbol BnB in low-weight flag basis, t→−t symmetry, start `dfs(0)`, prune only when bad-symbol mass (residues ±2,±3; zero/±1 good) reaches loose theta `.003573815102277495` (above exact δ(1−1/Z−p*)/(δ+loss2)). Complete results:

| B | nodes | pruned | leaves | complete |
|---|---:|---:|---:|---|
| n24new | 1226 | 1024 | 21 | True |
| n30new | 6384 | 5435 | 29 | True |

All leaves have bad=0 and P2=P3=0; max P1 leaves: n24 `.496853494590847`, n30 `.510190441133887`. Best full costs:

| B / outer A | min full cost | Effstar | margin |
|---|---:|---:|---:|
| n24new / n21 | 0.946602015266923 | 0.946584634992045 | +1.738027488e-05 |
| n24new / n12 | 0.557323508719186 | 0.557219814521574 | +1.036941976e-04 |
| n30new / n21 | 0.946594075299049 | 0.946584634992045 | +9.440307004e-06 |
| n30new / n12 | 0.557276137282111 | 0.557219814521574 | +5.632276054e-05 |

All other leaves worse. Any functional with bad≥theta is excluded from beating by penalty bound `G≤δ(1−1/Z−bad)−loss2·bad`; theta is looser than exact threshold, so all possible gain-beating functionals are covered. Therefore **G_A(ℓ)<δ_A p* for ALL linear rank1 functionals on W for all four combinations**; no rank1 gain improvement/counterexample/new record. **P1≤p* globally not claimed.**

## S102-03 — Cross-validation/factor
- n24 fixed BnB leaves21 = zero+20 sign classes →41 functionals incl zero, matching PodS independent forced enumeration `qualified=41`.
- n30 factor shift verified: `K21 v=t*`, `v=[0,0,3,0,0,0,0,6,0,…]` wt2; `Xt=X−y5 v∈W21 span`; `wt30=wt(y)+wt(X)`; class mass fractions .613869/.193066/.193066. PodS w2 nested formula failed direct verification (diff .03017) without shift and was discarded.
- No actual outer F2 candidate beat; no new K/RREF/rank/D/hit/Decimal record.

## S102-04 — Audit alert summary
Phase101 w1 n21 proof invalid as stated due `dfs(1)` off-by-one; must fix and rerun. Our Phase102 proof does not rely on it. Report to lead/parent urgently.

## S102-05 — Ledger
No verified counterexample/candidate; γ21=.04507545880914533 remains best validated recursive rate; γ12=.04643498454347987; p*=.5260475418008436 recurrence-only. Closure baseline unchanged; Rφ sole live unproved; R₂ dead finite; α108 never upper authority108–114 Lean114; n2 OPEN; corridor unchanged; finite/recurrence-only, no Θ/capacity/−lnα.

## Verdicts
| id | verdict |
|---|---|
| S102-01 | VALID D/W/Z; no counterexample; global P1max open; n21 proof bug flagged |
| S102-02 | VALID rigorous all-functionals actual-gain no-go n24/n30 × n21/n12; four positive margins |
| S102-03 | VALID cross-validation n24 21↔41; n30 factor shift valid; no candidate |
| S102-04 | VALID audit alert Phase101 n21 BnB off-by-one invalid as stated; retract pending rerun |
| S102-05 | VALID no new record; recurrence-only not Θ/capacity |
| ALL102-01 | PHASE102 FINAL: rigorous rank1 gain no-go n24/n30 × n21/n12; global P1 open; n21 prior proof bug retracted; no candidate; recurrence-only not Θ |

## Receipts
- `outputs/audit_phase102_final_summary.json` hash `f9ff3f3b…`
- `outputs/bnb_badsymbol_n24_fixed.out` `fa91e3ae…`; `outputs/bnb_badsymbol_n30_fixed.out` `4eb2aabb…`
- `scripts/bnb_badsymbol.cpp` `f1e5894a…` (fixed dfs0 + leaf bad-symbol evaluation)
- `outputs/n30_factor_shift.out`, `outputs/n30_flag_profile.out`, `outputs/n30_surv9.npy`
- `submission.json` — **6 entries** S102-01..05,ALL102-01; sha256 `3570c1c8c76ec1a997d179582e04767767c3bb408a66a9425d9ba12317268cbf`
