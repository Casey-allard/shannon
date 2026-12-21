# POD E REPORT — Phase 4 (goal round 3): TRMI(1/8) / RENYI(3/2) proof and global certification

**Program:** Shannon C7 first-principles program · **Phase:** 4 (goal round 3)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-70`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope (locally refuted); not revived.
All finite values are exact/certified where marked, else lab/numeric.

## Outcome

1. **No all-`n` proof of TRMI(1/8) or RENYI(3/2); no certified-GLOBAL
   counterexample inside `[u1,3/5]` at n=3/4 found.** Only certified-global
   failures are outside the window: n=2 Stage-30 crystals `s=.70-.95` (TRMI
   ratios `.0607-.0616`, RENYI `.486-.492`) and s=1 crystals.
2. **New all-n proved reduction (endpoint-MGF / RENYI-LP; w1/w3/w4 independently):**
   `q_x=||p||^2/m`, `eta=1-q_x`, `mu=E_q[a]=n Lambda_n`, `theta=(mu/eta-1)/(n-1) in [0,1]`
   (n>=2; n=1 `F_1=q_x+eta sqrt(s)`):
   `F_n=q_x+eta[(1-theta)s^{1/2}+theta s^{n/2}]`;
   `E_t/m=E_q[s^{a/2}] <= F_n`; `D_{3/2}<=B_LP:=L_n+2log F_n`, so
   **`8nDelta_n>=B_LP` (RENYI-LP) implies RENYI(3/2) implies TRMI(1/8)**.
   Equivalently `M_b=m F_n <= T=e^{4H(p)}m_n(s)^{9/2}` (sharp entropy lower bound).
   Holds all computed exact non-crystal window points (margins `8nDelta-B_LP`:
   n1 s=.6 `+1.569563`, n2 s=.6 `+.666327`, p* `+.515857`, S65 `+.270233`,
   S62 `+.011765` tightest; crystals negative); exact n<=2; within .13-.16% n=3.
   Unproved all-n. Existing universal bounds at S62 short (`log(1/q_x)=.3553`,
   `-log(1-Lambda)=.1841`, Schur-Horn `.2684` vs `B_LP/8=.417566`, actual `.419036`).
3. **PSD `W_{s^{3/2}}` verified but insufficient:** `t=s^{3/2}`; PSD iff `t<=u1`;
   on window `t<=.464758<u1` (PD up to `s<=u1^{2/3}=.6753156482`, beyond .6).
   PSD gives only lower bounds `E>=((1+2t)/7)^n`; entrywise `W_t<=W_s` gives
   `D_{3/2}<=L_n` only (⇒ `H>=(9/8)L_n`, fails S62 by `.024663`); Hölder gives
   `D_{3/2}<=D_2=ln(1+chi^2)` (S8, fails S62 by `.002535`). No PSD bound below LP.
4. **Variance-LP at n=3:** S62 actual `V=.801378` gives LP max `.900066<=T=.906057`;
   universal `Vmax=n^2 Lambda(1-Lambda)=1.259397` gives `.909953>T` (fail);
   sufficient threshold `V*=1.078910`; unproved.
5. **RENYI(3/2) calibration/boundaries:** passes all window candidates (n1
   2.445-2.460; n2 .6 1.297702; n3 refined .56-.59 1.849799/1.517992/1.299531/
   1.228310; p* 1.153203; n4 product 1.297702; S62 1.004390 closest; S65 1.081989);
   fails n2 strict-local s=.66 .993267, crystals `.485627-.492481`, s=1.
   S62 alpha threshold `alpha*=1.693414965` (w5 rational bracket
   `[169341/100000,84671/50000]`); alpha=7/4 fails `.998808`; S8/alpha=2 fails
   `.993988`; S65 no threshold in [1,2]. Local KKT/SOSC scans 0 violations
   (w3 n2 248 min RENYI 1.199269 / TRMI .152143; n3 70 min 1.172293/.148446;
   w1 random scans all pass). Exact local-branch brackets: n2 TRMI root
   `.659498565797` [2060933/3125000,65949857/1e8]; n2 RENYI root `.658651284049`
   [8233141/12500000,65865129/1e8]; n3 TRMI root `.615472458824` rigorous w5
   [1538681/2500000,246189/400000] (w4 finer numeric endpoints
   [12309449/20000000,30773623/50000000]); n3 RENYI root `.615003498155`
   [61500349/1e8,1230007/2e6]. Interior branch global status OPEN.
6. **Global certification:** exact rational K1 n=2 certificate replayed and
   independently verified (w2 + w5): `H0` 49×49 from 181 rational h-orbit values,
   exact symmetry/point-group invariance, exact rational LDLT 49 positive pivots
   (min pivot 4.644668e-9), K1 polynomial expanded over all 20,825 unordered
   degree-3 monomials exact ⇒ `m_K1 >= 92765173/1000000000 = .092765173`, argmin
   monomial [0,0,10]; gap to candidate `143104/1534511` is
   `754821614597/1534511000000000 = .000491897` (0.52746%). CLARABEL dedup K1
   values `.0910803567/.0919546224/.0927651605` at s=.56/.58/.60 match.
   K1 n=3 constructed (`N=343`, `|G|=48`, `Kh=1536`, `Kd=19`, `Ktr=2867`→564
   dedup) but CLARABEL/SCS incomplete, no bound; translation-invariant H0 ansatz
   = DNN `vartheta^{-n}`. KKT-MILP n=2 all cases time-limited 30s (A fun
   `.094109064` dual `.061758446` gap 34.4%; B1b `.098775510/.060769040` gap
   38.5%; B2/B1a none; run04b none). **Case A correction:** phase-2 "case A
   infeasible" was over-restricted singleton; true Stage-30 case A reduces to
   H40 via `1/m2=1+1/m_H40`; DNN LB `.101101859`, FISTA UB `.103866731` (18),
   threshold `m_H*=.102848412`, so not ruled out (gap .00175) though numerically
   noncompetitive. K2 prior numeric record `.093122280` (gap .000134790, 0.1445%)
   is unverified/not recomputed; no n=3/n=4 global cert; global p*, n2 s<1, n4 OPEN.
7. **w5 audit:** Phase-4 PTC harness **14/14 PASS**, independently re-verified
   rational K1 n=2 certificate (all 20,825 monomials exact rational), rigorous
   rational-interval RENYI(3/2) signs at S62/S65/p*/n1/n2/crystals, alpha threshold
   bracket, TRMI/RENYI brackets, certified-global crystals, w1/w3/w4 consistency.
   Corrections: w3 n2_crystal rows s=.70/.80/.90 use uniform max-code m=.1 not
   true crystals (verdict via true crystals unchanged); w2 scalar-only K1 not
   certified except reconstructible rational H0 bound; w2 K2 record unverified.

## Member summaries

| Member | Role | Status | Key result |
| :--- | :--- | :--- | :--- |
| `c7-pod-e` | lead synthesis/reports | synthesis | root deliverables; no proof/counterexample; K1 replay verified |
| `c7-e-w1` | RENYI(3/2), endpoint-MGF, PSD, boundaries | candidate | endpoint-MGF reduction `M_b<=T`; PSD insufficient; variance threshold; local scans 0 violations |
| `c7-e-w2` | K1 replay/copositive/KKT-MILP | partial-negative | exact rational K1 n=2 replay PASS (`m>=92765173/1e9`, gap .527%); K1 n=3/KKT-MILP incomplete; no global cert |
| `c7-e-w3` | RENYI-LP/spectral theory | partial | proved `F_n/B_LP` reduction; PSD iff `t<=u1`; entrywise/Hölder bounds fail at S62; local scans 0 violations |
| `c7-e-w4` | calibration/brackets/case-A | partial | exact RENYI/TRMI brackets; convexity upper bound; case-A correction; no global cert |
| `c7-e-w5` | PTC harness/audit | partial | 14/14 PASS; independent rational K1 reconstruction and RENYI interval certificates; audit corrections |

## Missing lemma / handoff

**M-TRMI*** (BLOCKER.md): all `n>=1`, `s in [u1,3/5]`, all global minimizers:
`Delta_n(s;p)>=(1/8) I_q(X;Y)/n` plus non-crystallinity on `(u1,3/5]`.
Sharpest sufficient unproved form **RENYI(3/2)** `8nDelta>=D_{3/2}`, or weaker
explicit **RENYI-LP** `8nDelta>=B_LP=L_n+2log F_n`. All tested exact/window points
pass; S62 tightest (`1.004390`; alpha threshold `1.693415`). Least falsifiers:
certified-global window minimizer with `8nDelta<D_{3/2}` or `<B_LP`, or exact
crystal global minimizer in `(u1,3/5]`. Conditional `Theta<=3.3093664483` remains
conditional only; corridor unchanged. EOH out of scope.
