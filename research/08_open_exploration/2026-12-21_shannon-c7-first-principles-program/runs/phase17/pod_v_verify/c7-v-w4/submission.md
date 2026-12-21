# c7-v-w4 — Phase-17 audit: new Jensen R_J, R_full empirical-only, n6 non-product structure/R_phi barrier, induction status, Q_H² carried

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-122`
**Window:** 2026-12-21 17:47–17:52 EST. Write scope: `runs/phase17/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 8 candidates (`E17-01..E17-05`, `S17-01..S17-02`, `ALL17-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited phase-17 material; no new Q_H² claims.** New valid Jensen intermediate `R_J` is positive at all tested points but **unproved uniformly**; `R_full` is empirical only and **not a valid lower bound**; Pod S’s n6 non-product generic **R_phi barrier is +∞**, while R2/global n6 remain open. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods present E/S/V only; Pod S root absent at cutoff.

### Pod E — R_J valid; R_full only empirical
- **E17-01 VALID new intermediate Jensen bound:** per-level Jensen `E[−ln C_i]≥−ln(E C_i)` ⇒ **`R_J:=Σ_i−ln(E C_i)−target≤R2`**, valid lower bound using mean conditional collisions. `R_J` not ordered vs `R_rep` (p2 `R_J=.23469653<R_rep=.25355816`; p* `R_J=.25273391>R_rep=.22822529`; H/uniform/p1 equal); both `≤R2`. Positive all tested (`w1`32 rows, `w2`53, `w4`22, `w5`19); **min `R_J=.0812512111` at H n3 u1** (`E C=[.587847,1,1]`, `c_J=.02708374`); next H×H `.16250242=2H`, Hdef `.16662106`, S20 `.19338871`, p1 `.20499990`, S62 `.21074461`, S65 `.23244166`, p2 `.23469653`, p* `.25273391`; uniform n1/2/3 `.70359941/1.40719882/2.11079823`; p1² `.40999981`, p1³ `.61499971`, p1⊗p2 `.43969643`, p1⁴ `.81999961`, p2² `.46939306`, p1²⊗p2 `.64469634`. Tensor additive (≤1e-12); H^m `m·.08125121`, p1^k `k·.20499990`. No `R_J≤0`; uniform proof open; no counterexample.
- **E17-02 R_full empirical only, NOT proved valid:** `R_full:=−ln C_full−target`, `C_full=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²` (full-row collision, **not E[Z]**). Values positive: p1 `.20499990`, p2 `.26091468`, p1⊗p2 `.46591458`, p2² `.52182935`, H `.08125121`, uniform `.70359941/1.40719882/2.11079823`, S62 `.24157123`, S65 `.25948500`, p* `.23834819`, S20 `.21028498`, H² `.16250242`, p2³ `.78274403`. Aggregate `R_full≤R2` holds all32 rows within rounding, **but per-x inequality `Σ_iE[−ln C_i|X=x]≥−ln R_x` fails at p2 for 11/21 x** (e.g. x=4 `.9101<.9889`; x=17 `.9986<1.0234`; x=44 `.7876<.8483`; x=48 `1.4846<1.5259`). w3 arbitrary-joint counterexample to `R_full≤R2`: `q1=(.9,.05,.05)`, `c2=(.9,.5,.5)`, `C1=.815` gives `E lnZ−ln C_full=−.056048` (fails). Structured q from p on V2 held all candidates +3000 random p (worst margin≥5.4e-12) but no theorem. Not ordered vs R_J/R_rep (p2 R_full `.260915>R_rep .253558>R_J .234697`). Root honestly labels empirical/unproved and does not use it; **not a valid lower bound**.
- **E17-03 induction status OPEN:** no uniform proof `R_phi≥cn`, `R2≥cn`, or `R_J≥cn`; no certified counterexample; invalid support-`E L(a)` not used. Per-coordinate margins `delta_i=−ln(E C_i)−target_i` fail: H u1 `[+.381276,−.150012,−.150012]` sum `.081251`; Hdef s=.6 `[+.47483,−.15410,−.15410]` sum `.166621`; S62 `[+.17993,+.03920,−.00838]`; S65 `[+.18942,+.05580,−.01279]`; p2 `[+.18722,+.04748]`; p* all positive. All prefix sums of delta positive in w4 known rows (empirical suggestion only); grouped H levels2+3 `−.300024` negative; no potential/grouped/termwise proof. KKT/global-minimality residuals ~1e-16 but no lower bound on `E C_i`; tensor additivity only product points; nonlinear vertices S62/S65/p2 exist; ordinary convexity fails. Missing lemma: global cross-coordinate/potential/KKT/induction proof.
- **E17-04/E17-05 docs/Q_H²:** Pod E root present17:49 honest, PTC PASS5/5, finite labels, R_full caveat explicit, conditional Theta only. No Q_H² phase17 updates; carried product225 best, `α(G²)∈[225,299]` open, θ′ no improvement, no theta-tightness; `α(C7⁴)=108` never upper; no Θ. Pod S root absent cutoff; workers honest finite.

### Pod S — n=6 non-product optimization/R_phi induction
- **S17-01 VALID structure + generic R_phi barrier:** H×H baseline `Rphi=.3049813259`, `R2=.1625024222`, target `.9000740940`. Non-product `p_outer` uniform on `H6=ker(1,2,3,1,2,3)`, support **16807** vs H×H 2401; `|H6|=16807`, `|D6|=729`, D6/H6 coset counts `[105,104,...]`, `W p_outer=m=θ^{−6}=.0007498995262` on all cosets ⇒ `p_outer∈P6` global at u1; `z=p_outer−p0` feasible (outside H×H p_outer>0). **R_phi generic nonproduct right derivative +∞:** at H×H levels i=1,2,4,5 deterministic `C_i=1`; a direction making `C_i=1−ε`, `ε=a_i t+O(t²)`, has `φ(1−ε)~(ε/2)ln(2/ε)` (two-atom minimizer), so `R_phi(t)−R_phi(0)~+(a_i t/2)ln(1/t)>0` leading term; positive barrier, never negative first order. **R2 first variation along p_outer−p0 NOT computed** (needs sparse 7^6 eval); negative drift at non-deterministic levels i=0,3 not ruled out; no counterexample found. Tested nonproduct mixtures all above H×H: H×H→Q×H at t=.1/.5 `Rphi .57084/.95565`, `R2 .35386/.78131`; Q×Q t=.5 `Rphi1.08657,R2.91679`; w3 H×H+H_gH_h `.1` mixes `Rphi1.20125,R2.1.02919`; dir124 mix `Rphi1.08657,R2.91679`; w1 product direction slopes `Rphi8.598,R2.1.915>0`. `P6` face N=117649, rank15625, affine dim102024, support2401, outside115248; H×H vertex; product tangent dim436/nonproduct complement101588. No global/local proof for R2/nonproduct or H×H global min; no Rphi≤0/lower point.
- **S17-02 scope/docs:** n6 tested mixtures above H×H; w4 explicitly R2 derivative uncomputed/no global proof; Pod S root absent at cutoff; no Q_H²/Θ overclaim. w5 sparse audit may be pending; worker docs finite labeled.

### Verdict table
| id | object | verdict |
|---|---|---|
| E17-01 | R_J valid Jensen intermediate | **VALID** `R_J≤R2`, positive all tested min `.08125121` H (`c .02708374`); uniform proof OPEN; no counterexample |
| E17-02 | R_full full-row candidate | **EMPIRICAL ONLY/NOT VALID BOUND**: aggregate≤R2 finite but per-x fails11/21 p2; arbitrary-joint counterexample; root honest |
| E17-03 | induction/coordinate proof attempt | **OPEN / HONEST NEGATIVE**: no uniform proof; pointwise margins negative; prefix positivity empirical; no potential |
| S17-01 | n6 nonproduct p_outer/R_phi barrier/mixtures | **VALID STRUCTURE + generic R_phi +∞ barrier**; tested mixtures above H×H; R2 first variation/global UNPROVED; no counterexample |
| S17-02 | Pod S n6 evidence scope | **VALID HONEST FINITE/ROOT ABSENT**: no global proof; R2 open; no Q_H²/Θ overclaim |
| E17-04 | Pod E/S root/docs | **VALID DOC AUDIT**: Pod E root honest R_J valid/R_full empirical; Pod S root absent; worker docs honest; no material overclaim |
| E17-05 | Q_H² carried | **PRIOR/NO UPDATE**: product225/α(G²)∈[225,299] open; θ′ no improvement; no108 upper; no Θ |
| ALL17-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); R_J valid positive tests unproved; R_full empirical; n6 Rphi barrier/R2 open; no Θ bound** |

## 1. Independent receipts
My earlier `audit_sequential_phi.out` independently reproduces H/p1 E C/Rphi/R2 values used for R_J: H `E C=[.587847,1,1]`, `Σ−lnE C=.531288258`, target `.450037047` ⇒ `R_J=.0812512111`; p1 `R_J=.2049999034`; uniform n1/2/3 `.70359941/1.40719882/2.11079823`; R_J≤R2. I also verified `audit_rrep.out` Phase16 actual E Z/Rrep values; R_J vs Rrep ordering consistent. Pod E w1 `rj_bound/rfull_bound` files read; per-x fail11/21, arbitrary counterexample diff−.056048; no proof claims. Pod S w1–w4 outputs read; n6 numbers above; w4 README honest.

## 2. Audit conclusions
1. **R_J is a genuinely valid weaker (smaller) bound than R2/MLE; positive all tests min H `.08125121` c `.02708374`, unproved uniformly. No induction/potential proof.**
2. **R_full cannot be used as a lower bound:** per-x fails and arbitrary counterexample; root labels empirical only. Aggregate tests are not a theorem.
3. **Pod S n6:** p_outer genuine global nonproduct candidate; R_phi generic +∞ directional barrier valid; tested mixtures/product directions all above H×H; **R2 answer open**, global H×H optimality unproved; no Rphi≤0.
4. **No Q_H² update; no Θ proof; `α(C7⁴)=108` never upper; corridor/H3 unchanged; no overclaim.**

## 3. Coverage
Polled phase17 dirs 17:47–17:52 EST. Pod E root/brief/w1–w5; Pod S lead/workers w1–w5; no Pod A/L. Anything later not audited.
