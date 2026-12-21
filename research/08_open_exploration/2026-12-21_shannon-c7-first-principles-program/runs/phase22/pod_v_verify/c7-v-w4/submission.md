# c7-v-w4 — Phase-22 audit: new valid B2≤R_J mean-Taylor bound, K2/TK are R2-only (ordering refuted), wider searches negative, Handelman Phase21 numerical caveat

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-136`
**Window:** 2026-12-21 18:23–18:28 EST. Write scope: `runs/phase22/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 8 candidates (`E22-01..04`, `S22-01..03`, `ALL22-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-22 material; no Q_H² updates.** New valid mean-Taylor bound **`B2:=Σ_i[z_i+z_i²/2]−target` with `z_i=1−E C_i`** satisfies **`B2≤R_J`** (since `−lnx≥(1−x)+(1−x)²/2`), positive all 16 tested candidates, **min `H +.0470507426`**. **Important correction:** `K2=B2+½ΣVar(C_i)=Σ_iE[(1−C_i)+(1−C_i)²/2]−target` and raw-moment truncations `TK` are valid lower bounds on **R2 only, NOT R_J**; `K2>R_J` in **9/15** w3 rows (13/19 w5), so `B2+½ΣVar≤R_J` is false. Pod E final root/w3 README correct this. **Phase-21 Handelman Farkas is numerical only, not exact certificate**; my Phase-21 audit overstated “valid/strict” without the error-bound caveat—corrected here. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; roots E/S present.

### E22-01 — new valid B2≤R_J (independently checked)
- `−lnx≥(1−x)+(1−x)²/2` at `x=E C_i`; `z_i=1−E C_i`; `B2:=Σ(z_i+z_i²/2)−target≤R_J`. Positive all 16 tested candidates: **min H `.0470507426`** (`z=.412152817`, `z+z²/2=.49710756`, target `.45003705`); H×H `.094101485`; Hdef s=.6 `.113497399`; S20 `.189770421`; p1 `.194528442`; S62 `.204982353`; S65 `.225526`; p2 `.226114669`; p* `.249404615`; p1³ `.583585`; uniform n1 `.530125`, n3 `1.590374`; p1⁶ `1.167171`.
- Linear `B1=Σ(1−EC)−target` fails at H `−.03788423` (and H×H `−.075768`); H **quadratic mean-curvature** `½(.412153)²=.084935` flips to positive; higher z-terms `B3 .070388`, `B4 .077602` → `R_J .081251`. My `audit_moment_ordering.out` confirms `B2≤R_J` all 15 w3 rows and min B2 `.0470507426` H. **Valid relaxation, positive tested only; uniform proof open; no negative counterexample.** Proving uniform B2≥cn suffices for R_J≥cn ⇒ conditional Θ.

### E22-02 — K2/TK ordering REFUTED/corrected (valid negative)
- `K2=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target` is a lower bound on **R2** because `−lnC≥(1−C)+(1−C)²/2` pointwise; it is **not ≤R_J in general**. My independent arithmetic on Pod E w3 rows: **K2>R_J in 9/15 rows**: p1 `.220216874>.204999903` (diff `.015217`), p2 `.265648492>.234696531` (diff `.030952`), p1² `.440433749>.409999807`, p1³ `.660650623>.614999710`, p1⊗p2 `.485865366>.439696435`, S62 `.250643832>.210744610`, S65 `.273428018>.232441664`, p* `.301608929>.252733911` (diff `.048875`); w5 says 13/19 rows. At H `Var(C_i)=0`, so `K2=B2=.04705074`; **variance cannot rescue worst R_J**. Raw `TK=Σ_{j≤K}E[(1−C)^j]/j−target` likewise valid ≤R2, not necessarily ≤R_J (p2 TK2 `.265648>RJ .234697`). w1 `collision_moments.json` old note “R_J>=TK” is stale/wrong; w1/w3 README final and Pod E root corrected: `T_K^mom` only R2, B2 valid R_J mean-series. **No final root overclaim.**
- **Valid negative correction** of a variance/moment proof route; does not refute B2/RJ/R2 positivity.

### E22-03 / E22-04 — wider search and analytic obstruction
- **Wider R_J search negative:** w2 449 points `any_R_J_le_0=False`, `below_H=False`; min H `.0812512111` (`/n .02708374`); n2 min s=.6 grid `.192170313`; n3 H; n1 p1 `.2049999034`; n2 p2 `.2346965315`; n3 120 random LP vertices+120 mixtures+80 deformed-H directions; n2 80 LP+30 mixtures; Hdef R_J s=.56/.57/.58/.59/.60 `.090034/.108056/.126851/.146385/.166621`; n3 grid s=.56/.58/.60 `.431768/.280415/.252734`; nonproduct n6 λ=.8 `R_J .51496632` (`/n .08582772`), λ=.5 `.74813596`. w1: n1 p1 min `.2049999034`; n2 p2 min `.2346965315`; n3 H; products n4–6 positive H×H `.16250242`. Nonexhaustive; no proof; no negative/below-H.
- **Analytic obstruction:** pointwise B2 fails deterministic-adjacent rows; with `p=Pr(adjacent|prefix)`, `z≥2p(1−p)`, `h(p)=2p(1−p)+½[2p(1−p)]²−p ln(1/s)<0` for `p>.75187` at u1; `h(1)=−.58886`. H levels i=2,3 deterministic `z=0` target share `.150012` each; i=1 term `.497063` vs total target `.450037`. KKT/coverage/support≤3 give no relation of `EC_i/z_i` to `E[a]`; H boundary; ordinary Hessian unusable; H prefix sums `.347,.197,.047` empirical only. Missing lemma: global KKT/potential compensation `B2≥E[a]ln1/s+c n` (or `B2≥0`/`RJ≥cn`). Valid obstruction; no uniform proof/no negative counterexample.

### Pod S Q/R_full and Handelman carried correction
- **S22-01 VALID FINITE NEGATIVE:** broader Q_C0*/R_full search: **no Q<0, no R_full≤0, no value below H baseline**. Best Q H n3 `.002224737470` at C0*=.404881748688 (p_outer `.002224811229`, H×H `.150591726`); w3 C0*=.404881769889 H/p_outer tie `.002224761133`. All 8 allowed P6 hyperplane-minimizer orbits positive min p_outer `.002224811229`, next `.0174585`, product line `.45537`; coset weight sums Z=12.6035613368 counts81–105. P3 134 LP vertices min H/support49; 100 mixtures min H; 60 H→vertex rays min `.002429727>H`; valid SLSQP starts all≥H (invalid negative-mass runs filtered); 40 random LP vertices support125 min `.40565`; 200 low-coset mixtures min `.05630>H`; all 780 P3×P3 products positive lowest `.03989162` uniform×uniform; H×H→p_outer ray positive. w5 re-audit pass true/audit_complete; discrepancies only invalid negative-mass SLSQP artifacts and resolved w4 support note. Numeric only; no proof/no counterexample.
- **S22-02 VALID CORRECTION of my Phase21 audit:** Phase-21 full586 Handelman LP **numerical infeasibility is not an exact certificate**. Phase21 synthesis: float error `ε_q≈1.13e−5`, `ε_A≈1.09e−11`, `||y||₁≈108` comparable to strict margins; signs not rigorously preserved. w2 04: `ε_q^tol=1.13053378e−5`, `ε_A^tol=1.0939678e−11`; rounded margins `|q·y|=.001224≈||y||₁·ε_q`, `min Aᵀy=1.1844e−9≈||y||₁·ε_A`—essentially equal, so no rigorous sign guarantee. Farkas algebra is valid for the float64 matrices, but **does not certify exact sampled infeasibility**; no exact rational/algebraic certificate. My Phase-21 audit called it “valid/strict” without this caveat—**corrected**: degree≤3 Handelman ansatz strongly numerically obstructed; no exact proof, no global Q≥0 proof, no Q<0 counterexample.
- **S22-03 roots/docs:** Pod E `PHASE22_RESULTS` present honest: B2 valid positive min H, K2/TK R2-only correction explicit, variance not RJ, wider search no negative, analytic obstruction, no uniform proof/certified counterexample; w5 PTC PASS5/5. Pod S `PHASE22_RESULTS` present honest: no Q<0/Rfull≤0/belowH; w5 pass true. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ.

### Verdict table
| id | object | verdict |
|---|---|---|
| E22-01 | new mean-Taylor B2≤R_J | **VALID NEW BOUND**: positive all tested min H `.0470507426`; B1 fails H `−.037884`, quadratic `.084935` flips; uniform proof open; no negative |
| E22-02 | K2/TK as R_J lower bounds | **REFUTED/corrected**: K2/TK valid ≤R2 only; K2>RJ 9/15 w3 (13/19 w5), p2 `.265648>.234697`; variance not RJ; final root/w3 corrected; old w1 note stale |
| E22-03 | wider R_J search | **VALID FINITE NEGATIVE**: 449 pts+w1 no RJ≤0/no below-H; min H `.0812512111`; n6 λ.8 `.514966`; unproved |
| E22-04 | analytic obstruction | **VALID OBSTRUCTION/OPEN**: pointwise B2 fails deterministic rows `p>.75187`; H target shares; no KKT/potential compensation; no uniform proof/no negative |
| S22-01 | Q/Rfull broader search | **VALID FINITE NEGATIVE**: no Q<0/Rfull≤0/belowH; best H `.002224737470`; 8 hyperplane orbits+780 products positive; numeric only |
| S22-02 | Phase21 Handelman exactness caveat | **VALID CORRECTION**: float error bounds comparable to margins; Farkas numerical only, no exact certificate; my Phase21 “valid/strict” overstated; no Q≥0 proof/no Q<0 counterexample |
| S22-03 | roots/docs/Q_H² carried | **VALID DOC/AUDIT**: roots E/S honest finite/no proof; no A/L/T; no Q_H² updates; no108/Θ overclaim |
| ALL22-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); new valid B2 positive min H .04705 unproved; K2/TK R2-only refuted; wider RJ/Q searches negative; Phase21 Handelman numerical only; no Θ bound** |

## 1. Independent receipt (`outputs/audit_moment_ordering.out`)
B2≤R_J all15 rows; min B2 `.0470507426` H; `B2_gt_RJ_rows=[]`; `K2_gt_RJ_count=9`; examples p1,p2,p1²,p1³,p1⊗p2,S62,S65,p* with p2 detail `B2 .226114669`, `K2 .265648492`, `R_J .234696531`, `R2 .311468746`. Matches w3 README/root correction. No negative R_J/B2/Q found.

## 2. Audit conclusions
1. **New valid B2 mean-Taylor bound is genuine (B2≤R_J), positive all tested min H `.04705`; uniform proof open, no negative.**
2. **K2/TK are R2-only lower bounds, not R_J; variance cannot rescue RJ (H Var0); 9/15 rows violate K2≤RJ; final root/w3 corrected; old w1 note stale.**
3. **Wider RJ search 449 pts+w1 no negative/below-H; analytic pointwise B2 obstruction; no KKT/potential proof. Pod S Q/Rfull broader search no negative; best H.**
4. **Phase21 Handelman Farkas numerical only (error bounds comparable to margins); my Phase21 audit overstated—corrected. No exact certificate/Q≥0 proof/Q<0 counterexample. No Pod A/L/T; roots present; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ; corridor/H3 unchanged.**

## 3. Coverage
Polled phase22 dirs 18:23–18:28 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5/root; only E/S/V. Anything later not audited.
