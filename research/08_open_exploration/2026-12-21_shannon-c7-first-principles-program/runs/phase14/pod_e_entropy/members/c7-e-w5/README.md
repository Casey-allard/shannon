# c7-e-w5 — Phase 14: sequential full-row entropy / scalar collision bound audit

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-112` (phase 14).
**Harness status:** `PASS`, **6/6 checks** (`outputs/ptc_phase14_report.json/.txt`).
**Status:** `partial` — definitions, sequential conditionals, chain-rule
identity and exact `φ(C)` enumeration verified; all lead-pilot values and
extra window candidates reproduced with **`R_phi>0`** (minimum requested
pilot `+.15249066` at H u1); H×H n6 scales to `+.30498132`; no negative
`R_phi`/counterexample found. **No uniform proof of `R_phi≥c n>0` yet; no
unconditional Θ claim; EOH out of scope.**

---

## 0. Deliverables and command

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase14_harness}.py`,
`outputs/ptc_phase14_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase14_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only inside this member dir.

Definitions: `K_x(y)=p_y W_xy/m_n`, `q(x,y)=p_x K_x(y)`,
`q_i(·|x,y_<i)=Pr_q(Y_i=·|X=x,Y_<i=y_<i)` (7 symbols);
`C_i=Σ q_i²`; `φ(C)=min H(r)` over `r∈Δ_7, Σr_j²=C`;
`EH=Σ_i E H(q_i)`, `Eφ=Σ_i Eφ(C_i)`, `target=nΛ_n ln(1/s)=E_q[a]ln(1/s)`;
`R_phi=Eφ−target`; `loss=EH−Eφ`; `gap=H(p)−L_n`.
If `R_phi≥c n>0` uniformly: `H−L≥EH−target=gap≥R_phi≥c n`, `Δ≥c`,
`I_q/n≤lnθ` ⇒ `TRMI(β=c/lnθ)>0` ⇒ conditional Θ<θ via Phase-7.

---

## 1. Sequential conditionals and chain rule (verified)

Implementation: for each `x∈supp(p)` build the full row `K_x(y)=p_y s^{a(x,y)}/m`
for `y∈supp(p)` with W>0; for level `i`, group row mass by prefix
`y_<i` and symbol `y_i`: prefix weight `w=Σ_{tail}K_x`, `q_i(sym)=w_sym/w`;
expectations weighted by `p_x w` (=P_q(X=x,prefix)). `C_i` range over all
positive prefix states; `E C_i`, `E H(q_i)`, `Eφ(C_i)` per level reported.

Observed chain residuals `|Σ_i E H(q_i)−Σ_x p_x H(K_x)|` are ≤5.4e−14
(p1 5.6e−17, p2 4.4e−16, H u1 1.1e−16, uniform n3 5.4e−14); identity
residuals `|gap−(EH−target)|` ≤~1e−15. Row sums on support =1 within
1e−15. This confirms `H(Y|X)=Σ_i E H(q_i)` and
`H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)`.

Per-level `E C_i` examples:
- p1 n1: `[.70973728]` (`C` range `[.364666,1]`); Eφ level `.46581743`.
- p2 n2: `[.739722,.850667]`; Eφ levels `[.433916,.226288]`; C ranges `[.371973,.950817]`/`[.5,1]`.
- p1² n2: `[.709737,.709737]`; p1³ n3 `[.709737×3]`; p1⊗p2 n3 `[.709737,.739722,.850667]`.
- H u1 n3: `[.587847,1,1]`; Eφ levels `[.602528,0,0]`; EH levels `[.744072,0,0]`.
- H s=.6 n3: `[.533161,1,1]`; Eφ `[.659610,0,0]`; C ranges `[.533161,1]`/`[1,1]`.
- uniform n1/n2/n3: `[.362994]`, `[.362994×2]`, `[.362994×3]`; Eφ level `1.04970262`.
- S62 s=.6: `[.770136,.874110,.929762]`; p* s=.6: `[.831871,.859100,.890986]`.
Full per-level arrays (EH_i,Eφ_i,EC_i,Cmin,Cmax,prefix counts) in report JSON.

---

## 2. Exact `φ(C)` enumeration and bounds

Lagrange minimizers on `Δ_7` are two-valued: `m=1..7` support atoms,
`k` atoms at `b>a` (`m−k` at `a`), `b=(1+(m−k)δ)/m`, `a=(1−kδ)/m`,
`δ=sqrt((mC−1)/(k(m−k)))`; feasibility `a≥0`, `b>a`; plus all-equal
`C=1/m` (`k=0`). Enumerated all `(m,k)` and took minimum entropy.
- `φ(1/7)=ln7=1.94591015` (m=7 uniform); `φ(1)=0`; `φ(.25)=ln4=1.38629436`;
  `φ(.5)=ln2=.69314718`.
- Verified on 241-point grid `C∈[1/7,1]`: `φ(C)≥−ln C` (Rényi-2, `H≥H₂`)
  and `φ(C)≥1−C` (since `−ln t≥1−t`) everywhere; `φ≥0`.
- Example observed collisions: `C=.682333` → `φ=.49770439` (two-valued m2,k1
  a=.198062,b=.801938; ≥−lnC=.382238 and ≥1−C=.317667);
  `C=.364666` → `φ=1.04676380` (m3,k2; ≥−lnC=1.008775, ≥1−C=.635334);
  `C=1` → 0. This confirms the pilot `Eφ` values (p1 `Eφ=.46581743`).

---

## 3. Pilot/extra candidate values (independently computed; EH=ΣEH_i, Eφ=ΣEφ_i)

| point | Eφ | target | **R_phi** | EH | gap H−L | loss EH−Eφ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| p1 n1 u1 | .46581743 | .13786050 | **+.32795693** | .46623639 | .32837590 | .00041897 |
| p2 n2 u1 | .66020421 | .22851886 | **+.43168535** | .67652935 | .44801049 | .01632514 |
| p1² n2 u1 | .93163486 | .27572100 | **+.65591386** | .93247279 | .65675179 | .00083793 |
| p1³ n3 u1 | 1.39745229 | .41358149 | **+.98387080** | 1.39870918 | .98512769 | .00125690 |
| p1⊗p2 n3 u1 | 1.12602164 | .36637936 | **+.75964228** | 1.14276574 | .77638639 | .01674410 |
| H n3 u1 | .60252771 | .45003705 | **+.15249066** | .74407168 | .29403464 | .14154397 |
| H n3 s=.6 | .65960992 | .46231146 | **+.19729846** | .82138353 | .35907207 | .16177361 |
| uniform n1 u1 | 1.04970262 | .30976973 | **+.73993289** | 1.05641799 | .74664826 | .00671537 |
| uniform n2 u1 | 2.09940523 | .61953945 | **+1.47986578** | 2.11283598 | 1.49329652 | .01343074 |
| uniform n3 u1 | 3.14910785 | .92930918 | **+2.21979867** | 3.16925396 | 2.23994478 | .02014611 |
| S62 n3 s=.6 | .66529914 | .25781851 | **+.40748063** | .67685482 | .41903631 | .01155568 |
| S65 n3 s=.6 | .70813756 | .26848756 | **+.43965000** | .71848292 | .44999536 | .01034536 |
| p* n3 s=.6 | .68173771 | .19864022 | **+.48309750** | .68701083 | .48837061 | .00527311 |
| n2 S20 s=.6 | .51237272 | .15314999 | **+.35922273** | .51622035 | .36307036 | .00384763 |
| n1 BranchA s=.6 | .44659588 | .11746868 | **+.32912720** | .44799949 | .33053080 | .00140361 |

- All 10 lead-pilot rows match within **<6e−6** on Eφ,target,R_phi,EH,gap,loss
  (most to 1e−9; our values in table are full double precision).
- **All R_phi>0**; minimum pilot **+.15249066 at H u1**; minimum overall
  among tested candidates same H u1. Extra S62/S65/p*/n2 S20/n1 BranchA all
  positive with larger margins; no negative candidate found.
- `R_phi/n` at H u1 = `.05083022`; at p1 `.32795693`; p2 `.21584268`; H s=.6
  `.06576615`; uniform n3 `.73993289`. If any uniform `c>0` were proved,
  conditional Θ<θ via Phase-7; c for β=1/16 is `.074953867` (only p1/p2/
  p1²/p1³/p1⊗p2/uniform etc exceed per-n; H u1/p*/S62 do not), but any
  positive c suffices for strict conditional Θ<θ. No unconditional claim.

---

## 4. H×H n6 scaling and tensor products

For `p⊗r`, `q=q_p⊗q_r`; the sequential conditional `C_i` sequence
concatenates the two factors, so `Eφ`, `EH`, target and `R_phi` are additive
(although `φ(C)` itself is nonlinear/non-additive atomwise). Verified:
- **H×H n6 u1:** Eφ `1.20505542`, target `.90007410`, **R_phi `+.30498132`**,
  EH `1.48814336`, gap `.58806927`, loss `.28308794` = 2× H u1 all fields.
- p1⁴ n4: R_phi=4×p1=`+1.31182773`; p2² n4: 2×p2=`+.86337070`;
  p1²⊗p2 n4: R_phi(p1²)+R_phi(p2)=`1.08759921`; all positive.
  No scalar `φ` additivity claimed; only along product conditional sequences
  contributions repeat, giving additive R_phi.

---

## 5. Phase-14 member claim audit

- **w1 `sequential_chain.json`:** rows agree with our Eφ/EH/R_phi for p1,p2,H
  etc (within 2e−6); all R_phi>0; rowsum/identity residuals tiny.
- **w2 `01_rphi_search.json`:** 76 tested candidates; `any_R_le_0=False`;
  min overall R_phi=`+.152490663` at hyperplane H u1; numeric search only,
  no uniform proof.
- **w3 `01_sequential_phi.json`:** `φ` sample bounds satisfy `φ≥−lnC` and
  `φ≥1−C`; cases all R_phi>0; H×H expected R_phi `.3049813259` additive;
  no proof/counterexample beyond positive pilot/extra cases. (Label
  `phi_le_H2` is misnamed; content is `φ(C)≥H₂=−ln C`.)
- **w4 `sequential_phi.json`:** all rows R_phi>0; `any_Rphi_le_zero=[]`;
  min R_phi=`+.15249066295` at H n3 u1. **S65 discrepancy resolved:**
  w4's S65 row has `m=.0287704456`, `Eφ=.69711558`, `Rphi=.42944103`,
  whereas our exact KKT `C.kkt_exact(3,S65,3/5)` gives
  `m=.02876547253323668`, `Eφ=.70813756`, `Rphi=.439650003155385`.
  w1 `sequential_chain` (S65 m=.02876547253323668, Rphi .439650003155385)
  and w2 `01_rphi_search` (S65 m=.02876547253323669, Rphi
  .439650003155385) agree with our exact value. w4's S65 row is therefore
  an outlier (different m/support/weights, not the exact W6 S65 KKT point);
  its min Rphi and all-positive conclusion are unaffected; do not use w4's
  S65 row as evidence. S62 agrees across w1/w2/w4/ours at `.407480630827`
  with m `.02873621562959`.
- No negative R_phi, no counterexample to wildcard at tested points, and no
  proof of uniform `R_phi≥c n>0` in w1–w4 outputs at run time. The scalar
  collision bound loses up to `.16177` at H s=.6 vs EH, and simple
  `φ≥1−C`/`−lnC` bounds alone do not give the target.
- No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 6. Provenance

Read-only: phase-14 brief, PHASE13 synthesis; phase-5 w1 n2_minimizers;
phase-0 pstar, W6 supports; phase-14 w1 `sequential_chain`, w2
`01_rphi_search`, w3 `01_sequential_phi`, w4 `sequential_phi`. All outside
files read-only; writes only in this member dir.
