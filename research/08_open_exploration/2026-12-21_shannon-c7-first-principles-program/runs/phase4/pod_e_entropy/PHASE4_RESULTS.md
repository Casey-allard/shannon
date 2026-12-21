# PHASE 4 RESULTS — Pod E: TRMI(1/8) / RENYI(3/2) proof and global certification (goal round 3)

**Program:** Shannon C7 first-principles program · **Phase:** 4 (goal round 3)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-70`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
**EOH out of scope** (locally refuted); not revived. No finite-only Theta claim;
exact/certified values marked, otherwise lab/numeric.

---

## 0. Bottom line

1. **No all-`n` proof of TRMI(1/8) or RENYI(3/2) was obtained. No certified-GLOBAL
   counterexample inside `[u1,3/5]` at n=3 or n=4 was found.** The only certified-global
   TRMI/RENYI failures remain outside the window: n=2 Stage-30 crystals at
   `s=.70,...,.95` (TRMI ratios `.0607-.0616`, RENYI(3/2) ratios `.486-.492`) and
   s=1 crystals.
2. **New proved all-`n` reduction of RENYI(3/2) to an explicit observable /
   entropy lower bound** (w1, w3, w4 independently): with `q_x=||p||^2/m_n(s)`,
   `eta=1-q_x`, `mu=E_q[a]=n Lambda_n`, for `n>=2`
   `theta = (mu/eta - 1)/(n-1) in [0,1]` and
   ```
   F_n := q_x + eta * [ (1-theta) s^{1/2} + theta s^{n/2} ]     (n=1: F_1=q_x+eta s^{1/2})
   E_t := p^T W_{s^{3/2}}^{otimes n} p / m_n(s) = E_q[s^{a/2}]  <=  F_n .
   ```
   (convexity of `a -> s^{a/2}` on `a in {1,...,n}` with conditional mean
   `mu/eta`). Hence
   `D_{3/2} = 2 log(E_t/m^{1/2}) <= B_LP := L_n + 2 log F_n` (`L_n=-log m_n`), and
   **RENYI-LP** `8 n Delta_n >= B_LP` is a sufficient all-`n` inequality implying
   RENYI(3/2) and TRMI(1/8). Equivalently **RENYI(3/2) follows if**
   `F_n <= T := e^{4H(p)} m_n(s)^{9/2}` (w1: `M_b<=T` with `M_b=m F_n`), a sharp
   entropy lower bound `H(p) >= (1/4)log F_n + ...`. It holds at every computed
   exact non-crystal window point with margins: n=1 s=.6 `+1.569563`; n=2 s=.6
   `+0.666327`; p* `+0.515857`; S65 `+0.270233`; S62 `+0.011765` (tightest);
   crystals negative. Exact at n<=2 (matches LP to 5.6e-17), within 0.13-0.16% at
   n=3. It is unproved all-n; existing universal bounds at S62 are short
   (`nDelta>=log(1/q_x)=.3553`, `>=-log(1-Lambda)=.1841`, Schur-Horn `.2684`
   vs required `B_LP/8=.417566`, actual `.419036`).
3. **PSD of `W_{s^{3/2}}` verified but insufficient.** For `s in [u1,3/5]`,
   `t=s^{3/2} in [.4134,.4648] < u1`, so `W_t=I+tA(C7)` and all tensor powers are
   positive definite; `min eig(W_t)=.162535` (n=1), `.026418` (n=2), `.004294`
   (n=3) at s=.6; PSD holds up to `s<=u1^{2/3}=.6753156482` (beyond the window
   endpoint .6, so PSD alone cannot encode the window cutoff). It only gives
   lower bounds `E_{3/2}>=((1+2t)/7)^n` (S62 `.02093` vs actual `.025847`) and a
   useless operator-norm upper bound; the entrywise fact `W_t<=W_s` gives
   `E_t<=m` i.e. `D_{3/2}<=L_n`, which yields only `H>=(9/8)L_n`, failing S62 by
   `.024663`. Hölder/log-convex moment interpolation gives only
   `D_{3/2}<=D_2=log(1+chi^2)` (S8, fails S62 by `.002535`). No PSD-derived bound
   below the LP was found.
4. **Variance-LP reformulation at n=3:** fixing mean `mu` and variance `V` of
   `a in {0,1,2,3}`, the LP maximum of `E[e^{-ca}]` (`c=.5 log(1/s)`) is at S62
   `.900066 <= T=.906057` (actual `V=.801378`); with the universal mean-only
   variance bound `Vmax=n^2 Lambda(1-Lambda)=1.259397` it becomes `.909953 > T`
   (fails). The sufficient variance threshold at S62 is `V*=1.078910`. Any all-n
   variance upper bound `<=1.0789` at S62 would close RENYI(3/2) there; unproved.
5. **RENYI(3/2) calibration and sharp boundaries.** RENYI(3/2) passes all computed
   window points: n=1 exact window ratios `2.445-2.460`; n=2 s=.60 `1.297702`;
   n=3 refined s=.56,.57,.58,.59 `.1.849799,1.517992,1.299531,1.228310`; p*
   `1.153203`; n=4 p2⊗p2 `1.297702`; S62 `1.004390` (closest anywhere); S65
   `1.081989`. It fails outside the window: n=2 strict-local branch s=.66
   `.993267`, s=.67 `.752484`; certified-global crystals `.490878,.492454,
   .492481,.491213,.488867,.485627`; s=1 crystals. S62 alpha threshold
   `alpha*=1.693414985` (`alpha=3/2` passes, `7/4` fails `.998808`, `alpha=2`/S8
   fails `.993988`; S65 has no threshold in [1,2]).
   Exact rational local-branch thresholds (interior strict-local KKT; global status
   OPEN): n=2 S16 TRMI root `s=0.659498565797` bracket `[2060933/3125000,
   65949857/100000000]` (width 1e-8); n=2 S16 RENYI(3/2) root `s=0.658651284049`
   bracket `[8233141/12500000,65865129/100000000]` (width 1e-8); n=3 continuation
   TRMI root `s=0.615472458824` rigorous bracket w5 `[1538681/2500000,
   246189/400000]` (width 1e-7; w4 finer numeric endpoints
   `[12309449/20000000,30773623/50000000]`); n=3 continuation RENYI(3/2) root
   `s=0.615003498155` bracket `[61500349/100000000,1230007/2000000]` (width 5e-8).
   (w5 re-verified phase-2 TRMI brackets exactly and refined RENYI roots.)
6. **Local KKT/SOSC scans:** no RENYI(3/2) or TRMI violation found. w3 scan:
   n=2 248 distinct local KKT min RENYI ratio `1.199269`, min TRMI ratio `.152143`;
   n=3 70 points min RENYI `1.172293`, min TRMI `.148446`; w1 random scans n=1
   15 KKT min RENYI `2.445005` (s=.6 `2.310645`), n=2 100/97/99 min RENYI
   `1.560264/1.417803/1.297702`, n=3 50/50/50 min `1.758128/1.379788/1.193128`;
   exact S62 remains closest `1.004390`, S65 `1.081989`. No local counterexample.
7. **Global certification (no new completed global cert):**
   - **n=2 rational K1 certificate replayed PASS (exact):** `H0` 49×49 reconstructed
     from 181 rational `h_orbit_rationals`; exact symmetry and point-group
     invariance; exact rational LDL^T positive definite (49 pivots, min pivot
     `4.644668e-9`); expanded K1 polynomial inequality over all 20,825 unordered
     degree-3 monomials in exact rational arithmetic; exact minimum bound
     `m_K1 >= 92765173/1000000000 = .092765173` (argmin monomial `(0,0,10)`).
     Gap to n=2 candidate `m=143104/1534511` is
     `754821614597/1534511000000000 = .000491897` (0.52746%). w5 independently
     reconstructed and verified the full rational certificate. CLARABEL on the
     deduplicated 73-row K1 SDP gives `.0910803567/.0919546224/.0927651605` at
     s=.56/.58/.60 (matches).
   - **K1 n=3:** deterministic construction `N=343`, point-group order 48,
     `Kh=1536` H-orbit variables, `Kd=19`, `Ktr=2867` raw → 564 deduplicated
     constraints; CLARABEL/SCS attempts incomplete, **no K1 n=3 bound claimed**.
     Translation-invariant `H0` ansatz collapses exactly to the DNN value
     `vartheta^{-n}` (n=2 `.090851972`, n=3 `.027384293`).
   - **KKT-MILP n=2 s=.60:** 30s time limits all cases; run04 A incumbent
     `.094109064` / dual `.061758446` (34.4% gap), B1b `.098775510` / `.060769040`
     (38.5% gap), B2/B1a no incumbent; tighter-bound run04b no incumbent/dual;
     **no case solved**. fcase A correction (w4): phase-2's "case A infeasible"
     was an over-restricted singleton; true Stage-30 case A reduces to
     `H40=C7^2 \ N[(0,0)]` via `1/m2 = 1 + 1/m_H40`. DNN LB `m_H>=.101101859`,
     FISTA UB `.103866731` (support18), implied `m2~.094093542 >` candidate
     `.093257070`; threshold `m_H*=m_candidate/(1-m_candidate)=.102848412`; DNN
     LB below threshold, so **case A not rigorously ruled out** (gap `.00175`)
     though numerically noncompetitive.
   - **K2 prior record (not recomputed/uncertified):** w2 README notes a prior
     Phase-4 Parrilo K2 n=2 dual bound `<=.093122280` (gap `.000134790`, 0.1445%
     of candidate); K2 primal ~`.093126284`; K3 not attempted. This is a numeric
     prior record only, not an independently verified certificate.
   - No new n=2 s<1, n=3 p*, or n=4 global certificate; no certified-global
     counterexample inside the window. DNN floor `vartheta^{-n}`; n=3 gaps DNN
     3.705%, recorded Lasserre-2 3.239%; spectral PSD impossible for `W_s` at
     s=.6 (`lambda_min(W_s)=-.0811626<0`).
8. **w5 audit:** Phase-4 PTC harness `status: PASS`, 14/14 checks, independently
   verified rational K1 n=2 certificate reconstruction (full 20,825-monomial
   exact rational expansion), rigorous rational-interval RENYI(3/2) certificates
   at S62/S65/p*/n1/n2/crystals, S62 alpha threshold
   `alpha*=1.693414985...` with certified interval sign, exact rational
   TRMI/RENYI brackets, certified-global crystals, and w1/w3/w4 consistency
   (w5 also gives a rigorous interval bracket for the S62 alpha threshold
   `[169341/100000, 84671/50000]` width 1e-5, and exact interval signs for
   RENYI(3/2) at S62/S65/p*/n1/n2 and crystals).
   Corrections confirmed: w3's n2_crystal rows s=.70/.80/.90 use uniform max-code
   `m=.1`, not true Stage-30 crystals (verdict via true crystals unchanged);
   w2 K1 scalar-only values are not certificates except the reconstructed exact
   rational H0 bound.

---

## 1. New proved/all-n content in Phase 4

- **Endpoint-MGF / RENYI-LP inequality** (w1/w3/w4): proved for all `n>=1`,
  all probability vectors `p`, all `s in [0,1]`:
  `F_n = q_x + eta[(1-theta)sqrt(s)+theta s^{n/2}]`, `theta=(n Lambda_n/eta -1)/(n-1)`
  (n>=2; `theta in [0,1]`, n=1 `F_1=q_x+eta sqrt(s)`);
  `E_{3/2}/m <= F_n`; hence `D_{3/2} <= B_LP = L_n + 2 log F_n`. Corollary
  `F_n >= s^{n Lambda_n/2}` (from `D_{3/2}>=D_1=I_q`). This is the sharpest
  all-n convexity/endpoint bound found; it reduces RENYI(3/2) to
  `8 n Delta_n >= B_LP`, still unproved.
- **PSD `W_{s^{3/2}}` characterization:** `W_t` PSD iff `t<=u1`; on window
  `t=s^{3/2}<=.464758<u1` (positive definite up to `s<=u1^{2/3}=.6753156482`).
- **Entrywise/Rényi comparisons:** `W_t<=W_s` entrywise for `t=s^{3/2}<s`
  ⇒ `E_t<=m`, `D_{3/2}<=L_n` (only `H>=(9/8)L_n`, fails S62); Hölder gives
  `D_{3/2}<=D_2=ln(1+chi^2)` (S8).
- **Universal identities** from phase 2 reconfirmed: `Tr K=1/m`,
  `Tr M^2=1+chi^2`, `q_x=m sum d_x^2`, Schur-Horn bounds, `eta>=Lambda_n`,
  `Delta>=log(1/q_x)/n>=-log(1-Lambda)/n>=Lambda/n`,
  `I_q/n>=c_I(s)>=log(vartheta u1)=.6103992818`.
- **Global structural facts:** K reducible on computed non-crystal candidates
  (eig 1 mult 2/3/2/3/6/10; spectral gap 0; within-class gaps shrink); no MTP2
  ordering (0/5040) so FKG/HGR/Griffiths lattice inequality unavailable;
  global min ⇔ KKT + copositivity; within-support global ⇔ `K_T>=0` (SOSC).

## 2. Negative/obstruction summary (Phase 4)

- No all-n proof of TRMI(1/8) or RENYI(3/2); no certified-global counterexample
  inside `[u1,3/5]` at n=3/4.
- PSD/operator-norm/Schur-power/Löwner-transfer bounds on `W_{s^{3/2}}` do not
  close RENYI; entrywise `E_t<=m` gives only `H>=(9/8)L_n` (fails S62);
  `D_{3/2}<=D_2` (S8) fails S62 by `.002535`; S62 alpha cutoff `1.693415`.
- Existing universal entropy bounds at S62 short of `B_LP/8=.417566`: cap+KL
  `log(1/q_x)=.3553`, `-log(1-Lambda)=.1841`, Schur-Horn `.2684`, Rényi-2
  `.3553`; waterfill/conditional-Rényi fail S62; variance bound only if
  `V<=1.0789` at S62 (actual .8014; universal `Vmax=1.2594` fails).
- Global certification gaps: K1 n=2 exact rational bound `.092765173` leaves
  `.000491897` (0.527%); K1 n=3 incomplete (SCS/CLARABEL); KKT-MILP n=2
  30s time-limited; case A not ruled out (H40 DNN gap .00175); K2 prior numeric
  record .093122280 unverified; no n=3/n=4 cert.
- w3 correction on crystal rows (uses max-code distribution not true crystal);
  true Stage-30 crystals verified to fail TRMI/RENYI rigorously outside window.

## 3. Missing lemma / next steps

**M-TRMI*** unchanged: all `n>=1`, `s in [u1,3/5]`, all global minimizers:
`Delta_n(s;p)>=(1/8) I_q/n` plus non-crystallinity on `(u1,3/5]`.
**Sharpest sufficient unproved all-n form:** RENYI(3/2)
`8 n Delta_n >= D_{3/2}`, or the weaker explicit convexity bound
**RENYI-LP** `8 n Delta_n >= B_LP=L_n+2log F_n` (with `F_n` above). All tested
exact/window points pass; S62 is tightest (LP margin `+.011765`; RENYI ratio
`1.004390`; alpha threshold `1.693415`). A proof would give conditional
`Theta(C7)<=3.3093664483` via `I_q/n>=log(vartheta u1)` (NOT proved).
Least falsifiers: certified-global window minimizer with
`8 n Delta < D_{3/2}` (or `<B_LP`), or exact crystal global minimizer at
`s in (u1,3/5]`. Certified-global failures only at n=2 crystals s>=.70 (and s=1).
The needed new input is a genuinely global-minimizer entropy lower bound
(`H+ln m`) beyond spectral/PSD/majorization/universal one-point bounds, or a
certified-global classification/counterexample.

## 4. Artifacts

Root: `PHASE4_BRIEF.md`, `PHASE4_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
`ROSTER.json`. Members: `members/c7-pod-e/` (lead summary/README/submission),
`members/c7-e-w1/` (RENYI(3/2), endpoint-MGF, PSD, boundaries), `members/c7-e-w2/`
(K1 replay/certificates, K1 n=3, KKT-MILP), `members/c7-e-w3/` (RENYI-LP lemma,
spectral/PSD/LSI screens, local scans), `members/c7-e-w4/` (RENYI calibration,
exact brackets, case-A correction, MILP), `members/c7-e-w5/` (PTC harness 11/11,
independent audits). Each has README.md, submission.json, scripts/, outputs/.
