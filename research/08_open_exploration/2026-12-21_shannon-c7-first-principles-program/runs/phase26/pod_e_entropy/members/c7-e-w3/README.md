# c7-e-w3 — Phase 26: universal X-slice superadditivity is FALSE; iteration obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-146`) |
| Phase-26 target | test/prove universal `R_J(p)≥Σ_a w_aR_J(p_a)` for arbitrary p; characterize equality; iteration to 1D leaves and linear gap |
| Status | **Universal superadditivity is FALSE for arbitrary p.** Random n2 Dirichlet: 54/400 violations, min `Δ=−.0512159`; sparse n2: 45/300 violations, min `Δ=−.08024065`. Explicit n2 example (`p` support6) has parent `R_J=.23055152`, weighted slice `R_J=.31079218`, `Δ=−.08024065`. Moreover arbitrary n2 p can have **negative `R_J`** (random min `−.00258948`; saved example `R_J=−.00153230, R2=−.0013410`); n1 random min is numerical `0` (`−2e−16`). Thus iteration to n1 leaves (`R_J≥0` at n1) cannot prove n2/all-n positivity: both the superadditivity step and n2 nonnegativity fail for arbitrary p. On tested global face points (Phase25) the inequality held with positive mixing surplus; any proof must use face/KKT/global conditions. No valid universal theorem; no claim of linear `c n` (even if true it would only give nonnegativity, not a quantitative gap). No invalid support-`E L`; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Definitions and exact evaluator

For arbitrary probability `p` on `V_n`: `m=p^T W_n p` (`W_n=W_{u1}^{⊗n}`), `K_x(y)=p_yW_xy/m`, sequential `q_i`, `C_i=Σq_i²`, `E C_i` weighted by `q`, `E[a]=p^T(A*W)p/m`, `target=E[a]ln(1/u1)`, `R_J(p)=Σ_i−ln(E C_i)−target`. `R2=ΣE[−ln C_i]−target`. First-coordinate slices: mass `w_a=Σ_zp(a,z)`; normalized `p_a(z)=p(a,z)/w_a`; `R_J(p_a)` uses the **slice's own** energy `m_a=p_a^TW_{n−1}p_a` and target. `Δ:=R_J(p)−Σ_a w_aR_J(p_a)`.

Evaluator checked against phase25 face values: p2 `R_J=.234696531`, p1² `.40999981`, H `.08125121`, uniform n3 `2.11079823`. On these face points, inequality held: p2 weighted `.120482` (Δ `+.114215`; w2's `.110084` differs from exact weighted slices and is not used), H weighted0 (Δ `+.081251`), p1² `.205` (Δ `+.205`), S62 `.134870` (Δ `+.075874`), S65 `.146831` (Δ `.085611`), p* `.167577` (Δ `+.085157`), uniform n3 `1.407199` (Δ `+.703599`).

---

## 2. Counterexamples for arbitrary p (`scripts/01_superadditivity_test.py` → `outputs/01_superadditivity_test.json`)

**Random n2 Dirichlet** (400 samples; α∈{.01,.05,.2,1,5}):
- `Δ<−1e−9` in **54/400** samples; `min Δ=−.05121590`; median `+.23225`; max `+.69061`.
- min arbitrary `R_J` in these samples `−.00258948`; 18/400 negative; `R2` likewise can be negative.

**Sparse n2** (300 samples, support1–11 random states, random Dirichlet weights):
- `Δ<−1e−9` in **45/300**; `min Δ=−.08024065`.
- Explicit worst sparse p support6 at indices `[15,30,35,36,40,41]` with weights
  `[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]`;
  parent `R_J=.23055152`, weighted slice `R_J=.31079218`, **`Δ=−.08024065`**.
  First-coordinate slice masses `w=[0,0,.00300552,0,.38620639,.61078808,0]`;
  slice `R_J=[0,0,0,0,0,.50883799,0]` (a=5 only); weighted mean `.31079218`.
- Explicit negative-`R_J` n2 example (saved p): support approx indices `(1:.08099,5:.03174,11:.88722,...)`, `R_J=−.00153230`, `R2=−.0013410`. Random min `−.00258948`.

**n1 arbitrary:** 1000 random Dirichlet samples min `R_J≈−2.2e−16` (numerical zero, no negative); root's 25k sample also found `R_J≥0`. n1 positivity appears true (not proved here), but n2 arbitrary is negative because the nonface distribution has `H−L<0`.

**Equality / structure:** Trivial equality occurs when all first-coordinate mass lies in one slice, `p=δ_a⊗q` (then `w_a=1`, `R_J(p)=R_J(q)=1·R_J(p_a)` by tensor additivity; point masses give both sides0). No other equality family characterized; on face points Δ>0 except possibly products? p1^k has Δ=.205>0, H .081>0, uniform .7036>0. Since universal inequality fails at many arbitrary p, no KKT-free proof exists.

---

## 3. Iteration to 1D leaves and obstruction

Assume (contrary to the counterexamples) `R_J(p)≥Σ_a w_aR_J(p_a)` at every level and `R_J≥0` on n1. Recursing first-coordinate slices gives
`R_J(p)≥Σ_{leaf z} mass(z) R_J(p_z)≥0`,
where leaves are point masses (n1) with `R_J=0`; only **nonnegativity** follows, not `c n`. A quantitative `c n` would require a positive lower bound on the **sum of mixing surpluses over levels**, e.g. `Δ≥c'` per level or a positive drift potential. The empirical face surpluses are not uniform per level and can be zero: line-crystal/point-mass leaves have `R_J=0`, and `H^m` concentrates one surplus `.081251` per H block. No such amortized surplus theorem exists; moreover arbitrary n2 has `R_J<0`, so the leaf iteration cannot even yield nonnegativity without restricting to global/face p and proving superadditivity there (the Phase25 face tests held but only empirically).

**Exact obstruction:** `R_J` is not a universal entropy lower bound that is positive for arbitrary p; `H(Y|X)−target` can be negative off the global face (e.g. saved n2 example). The proposed KKT-free superadditivity is false; no entropy chain/Jensen rescues it because X-slices are not the conditional suffix laws (row-weighted Y-slices in the true chain, Phase25). On the face, no proof of superadditivity or of a positive per-level mixing surplus was obtained.

No invalid support-`E L` used; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase26/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_superadditivity_test.py` → `outputs/01_superadditivity_test.json`, `outputs/01_run.log` | arbitrary-p R_J/R2 evaluator; n1/n2 random Dirichlet; sparse support; slice recursion and Δ; explicit counterexample p vectors; saved worst cases |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase25 slice/synthesis; phase-0 n2; prior outputs. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger (corrected)

| Claim | Status | Evidence |
|---|---|---|
| Universal `R_J(p)≥Σw_aR_J(p_a)` is FALSE for arbitrary p: random n2 54/400 negative (min Δ −.05121590); sparse n2 45/300 (min Δ −.08024065; explicit support6 example parent .23055152 vs weighted .31079218) | counterexample | §2; `01_superadditivity_test.json` |
| Arbitrary n2 p can have negative `R_J` (random min −.00258948; saved example −.00153230, R2 −.0013410); n1 random min ~0 (no negative) | counterexample | §2 |
| Face points tested Phase25 satisfy inequality with positive surplus (p2 .114215, H .081251, S62 .075874, S65 .085611, p* .085157, uniform .703599); only empirical, no proof | numeric | §1 |
| Equality at least for `p=δ_a⊗q` (tensor additivity); no other equality family characterized | observation | §2 |
| Iteration gives only nonnegativity even if universal were true; no linear `c n` without amortized surplus; superadditivity fails and n2 negative off face; true conditional laws are Y-row-weighted | obstruction | §3 |
| All-n proof R_J/R2/Rphi≥c n via slicing; counterexample to true global bounds | **OPEN**; no global-face counterexample | §3 |
| Any Θ(C7) corridor movement | none | — |
