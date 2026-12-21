# Pod V — Phase 6: independent audit and synthesis (goal round 5)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 6 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-83 (`solve-p6-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase6/pod_v_verify/` only.

## Answer

**No complete proof exists in the audited Phase-6 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-6 ledger: **45 entries, 0 solution claims**.

Major audited outcomes:
- **TRMI(1/8) and RENYI(3/2) REFUTED on the closed window `[u1,3/5]`** at `n=3, s=u1` by an exact rational certified-global minimizer: `p=1/49` on `H={x∈F7³: x0+2x1+3x2=0 mod7}`, `|H|=49`; exact `W_{u1}^{⊗3}p=theta^{-3}1` all 343 states; TRMI ratio `.09341109195 < 1/8`, RENYI ratio `.718453084 < 1`; Δ=.0980115<lnθ/8=.1499077; q_x=.74525>θ^{-3/8}=.63780. **Same p is exact rational boundary KKT (strict SOSC) counterexample for `s=.556–.60`**, ratios `.093924–.116945<1/8`, RENI `.72245–.90317<1`, so the **all-KKT/SOSC class is also refuted** at n=3 interior. p is NOT global minimizer for s>u1; global-minimizer TRMI/RENI only on strictly `(u1,3/5]` remains **OPEN** (no certified-global interior counterexample, no proof). No Theta(C7) upper bound follows; conditional TRMI route unavailable on closed window.
- **H3 route dead rigorously:** two independent exact rational/interval `rho2(Q)` dual certificates accepted (`U1=4.062881587604917`, `U2=4.012217591308461`; exact Fraction LDL 25 blocks + trig intervals). With exact `alpha(Q²)>=21`: `C>=21/U²`; U1 kills C≤5/4; U2 gives `C>=1.3045187909715739>theta(Q)/4=1.3041886881851337` and `C rho2(Q)>=21/rho2(Q)>=21/U2=5.234013>theta(Q)=5.216754753`, so **no H3 constant can give F2(Q)<theta(Q)**. H3 constant itself **OPEN**/no upper C; strongest rigorous lower Paley13 `C>=1.444393408759857`; Paley17/29/37 numeric only.
- **Pod T:** four new exact symmetric Krawczyk40 seals `E77_0, E77_10, E77_11, E77_24` (Q(T)>=4, H>=4>theta all admissible H). Cumulative E77 seals 11/15; remaining certificate-less hard5 `E77_6, E77_13, E77_16, E77_28, F567_O34_allones` numeric only. No Q=3/Q~<θ/H<θ. F2-slice F2-only structural.
- **Pod L:** exact `alpha(Q²)` remains OPEN `{21,22}`; no 22-set; w3 `completed:true` was timeout-misclassification bug, corrected/retracted; no valid alpha≤21 proof. theta-tightness OPEN; no strict multiplicative upper bound below theta(Q_H); one-way implication only. Root docs absent at final snapshot.
- **Pod A:** top-k singular-product and weaker e^{-d} conjectures unproved, no counterexample; no new p*; proved range `G_p(C7)>=theta` for `p>=p*=.12381820485186351` carried; `0<p<p*` and `G_p>=H_f` open; no subθ witness.

Deliverables: `PHASE6_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.
