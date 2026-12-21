# c7-e-w1 — Phase 14: sequential conditional-row chain and φ(C) scalar collision bound

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 14 (`task-112`) |
| Target | Implement exact sequential conditional rows `q_i(·|x,y_{<i})` and `φ(C)=min entropy on 7 symbols at collision C`; verify chain rule, pilot values, per-level `E C_i`/ranges; compute products/H×H etc |
| Status | **No `R_phi≤0` among all computed candidates; all positive.** Cleanest values independently reproduce lead pilot: H u1 `R_phi=.15249066` (minimum absolute and per n `.05083022`); p1 `.32795693`, p2 `.43168535`, p1² `.65591386`, p1³ `.98387080`, p1⊗p2 `.75964228`, uniform n1–3 `.73993289/1.47986578/2.21979867`. Product/H×H/p1⁵ etc positive; no proof of uniform positivity yet |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase12.md](README_phase12.md),
[README_phase11.md](README_phase11.md), [README_phase10.md](README_phase10.md).
Natural logs. `W_xy=s^{a(x,y)}`, `m=p^TWp`, `K_x(y)=p_yW_xy/m`, `q(x,y)=p_xK_x(y)`,
`q_i(y_i|x,y_{<i})=K_x(y_{<i},y_i,·)/K_x(y_{<i},·,·)` summed over suffix,
`C_i=Σ_{z=0}^6 q_i(z)^2`, `φ(C)=min{H(r):r∈Δ_7,Σr_j²=C}`,
`E H=Σ_i E H(q_i)`, `Eφ=Σ_i E φ(C_i)`, target `nΛ_n ln(1/s)=E_q[a]ln(1/s)`,
`R_phi=Eφ-target`, loss `=EH-Eφ`.

---

## 0. Outcome in one screen

1. **Exact chain rule implemented and verified.** For every candidate, using
   the full row `K_x(y)` and grouping by prefix `y_{<i}`:
   `q_i(z)=Σ_{y_{>i}}K_x(y_{<i},z,y_{>i}) / Σ_{y_{≥i}}K_x(...)`,
   weight of prefix `=p_x·den`, `C_i=Σq_i(z)²`, `H(q_i)=-Σq_i ln q_i`.
   Then `Σ_i E H(q_i)=H(p)-L_n+nΛ_n ln(1/s)` and
   `H(p)-L_n=E H-target` to `≤7e-14` on every test point.
2. **`φ(C)` exact enumeration.** For each support size `m=1..7` and
   `k=1..m-1`, two-valued extremizers with `k` atoms at `b>a`, `m-k` at `a`:
   ```
   d=sqrt((mC-1)/(k(m-k))), a=(1-k d)/m, b=a+d
   H=-k b ln b-(m-k)a ln a   (a>=0).
   ```
   Also all-equal support m (`C=1/m,H=ln m`) and boundaries. Minimum
   `φ(1/7)=ln7`, `φ(1)=0`; checks `φ(C)≥H2=-ln C≥1-C`. Exact enumeration,
   not an approximation.
3. **All lead pilot values independently reproduced:**

   | point | n | `Eφ` | target | **`R_phi`** | `EH` | gap `H-L` | loss |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | p1 | 1 | .46581743 | .13786050 | **+.32795693** | .46623639 | .32837590 | .00041897 |
   | p2 | 2 | .66020421 | .22851886 | **+.43168535** | .67652935 | .44801049 | .01632514 |
   | p1² | 2 | .93163486 | .27572100 | **+.65591386** | .93247279 | .65675179 | .00083793 |
   | p1³ | 3 | 1.39745229 | .41358149 | **+.98387080** | 1.39870918 | .98512769 | .00125690 |
   | p1⊗p2 | 3 | 1.12602164 | .36637936 | **+.75964228** | 1.14276574 | .77638639 | .01674410 |
   | H u1 | 3 | .60252771 | .45003705 | **+.15249066** | .74407168 | .29403464 | .14154397 |
   | H s=.6 | 3 | .65960992 | .46231146 | **+.19729846** | .82138353 | .35907207 | .16177361 |
   | uniform n1 | 1 | 1.04970262 | .30976973 | **+.73993289** | 1.05641799 | .74664826 | .00671537 |
   | uniform n2 | 2 | 2.09940523 | .61953945 | **+1.47986578** | 2.11283598 | 1.49329652 | .01343074 |
   | uniform n3 | 3 | 3.14910785 | .92930918 | **+2.21979867** | 3.16925396 | 2.23994478 | .02014611 |

   (Agreement with lead to displayed digits; minor last-digit differences are
   rounding.)
4. **Additional window/face candidates all positive:** S62
   `Rphi=.407481` (Eφ .665299, target .257819, EH .676855, gap .419036);
   S65 `.439650`; p* `.483097`; n2 S20 s=.6 `.359223`; p1⁴ `1.311828`;
   p2² `.863371`; p1²⊗p2 `1.087599`; p1×p2×p1 `1.087599`. **No negative
   `R_phi` found.**
5. **Product/tensor scaling verified and extended:** for products,
   `R_phi`, `Eφ`, `EH`, target, gap are additive and per-level stats
   concatenate (verified to `≤8e-15` on p1²,p1³,p1⁴,p1⊗p2,p2²,p1²⊗p2
   etc). Therefore:
   - **H×H n=6:** `Eφ=1.20505542`, target `.90007409`, **`R_phi=.30498132`**,
     `EH=1.48814336`, gap `.58806927`, loss `.28308794`; per-level stats are
     H's `[.587847,1,1]` repeated twice.
   - **H³ n=9:** `R_phi=.45747199`; H^m `R_phi=m*.15249066`, per n `.05083022`.
   - **p1⁵ n=5:** `Eφ=2.32908694`, target `.68930246` (rounding; stored JSON),
     **`R_phi=1.63978465`**, EH=2.33118194, gap=1.64187949, loss=.002095;
     p1^m `R_phi=m*.32795693`.
   - p2³ n6 `R_phi=1.295055`; p1²⊗p2² n6 `1.519285`; H⊗p1 n4 `.480448`;
     H⊗p2 n5 etc all positive.
   Minimum absolute `R_phi=.15249066` at H u1; minimum per n `.05083022`
   at H u1 and all H^m. All computed/scaled points: **no `R_phi≤0`**.
6. **No analytic uniform proof obtained.** `φ(C)` is exact and tight on
   two-valued rows; loss `EH-Eφ` is tiny for p1-products and moderate for
   H/uniform, but always leaves `R_phi>0` at known points. A proof of
   `R_phi≥c n>0` for all global minimizers remains the missing lemma; no
   counterexample found.

---

## 1. Sequential conditional computation

For each `x` in support, enumerate compatible `y` in support
(`y_i∈{x_i,x_i±1}`), `K_x(y)=p_y s^{a(x,y)}/m`. For each level `i=0..n-1`
group compatible `y` by prefix `(x,y_0,...,y_{i-1})`; sum `K_x` by next symbol
`z=y_i`. Denominator `den>0`; `q_i(z)=num_z/den`; expectation weight
`p_x den` (since `p_x K_x` is the joint `q`). Accumulate:
`E C_i=Σ weight C_i`, `E H(q_i)=Σ weight H(q_i)`,
`E φ(C_i)=Σ weight φ(C_i)`, and `Cmin_i,Cmax_i` over positive-weight
prefixes. `E_q[a]` is accumulated as `Σ_{x,y}p_x K_x(y)a(x,y)`; target is
`E_q[a]ln(1/s)=nΛ ln(1/s)`. Row-sum error and identity error are recorded in
JSON; all `≤7e-14`. Verification is independent of the stored feature `Λ`.

---

## 2. Per-level statistics (`E C_i`, ranges, `E H(q_i)`, `E φ(C_i)`)

Values from `outputs/sequential_chain.json`; full precision there.

| point | `[E C_i]` | `[Cmin_i,Cmax_i]` | `[E H(q_i)]` | `[E φ(C_i)]` |
|---|---|---|---|---|
| p1 n1 | `[.709737]` | `[.364666,1.0]` | `[.466236]` | `[.465817]` |
| p2 n2 | `[.739722,.850667]` | `([.371973,.950817],[.5,1.0])` | `[.448628,.227901]` | `[.433916,.226288]` |
| p1² n2 | `[.709737,.709737]` | `[.364666,1.0]` each | `[.466236,.466236]` | `[.465817,.465817]` |
| p1³ n3 | `[.709737]×3` | `[.364666,1.0]` each | `[.466236]×3` | `[.465817]×3` |
| p1⊗p2 n3 | `[.709737,.739722,.850667]` | `([.364666,1.0],[.371973,.950817],[.5,1.0])` | `[.466236,.448628,.227901]` | `[.465817,.433916,.226288]` |
| H u1 n3 | `[.587847,1.0,1.0]` | `([.587847,.587847],[1,1],[1,1])` | `[.744072,0,0]` | `[.602528,0,0]` |
| H s=.6 n3 | `[.533161,1.0,1.0]` | `([.533161,.533161],[1,1],[1,1])` | `[.821384,0,0]` | `[.659610,0,0]` |
| uniform n1 | `[.362994]` | `[.362994,.362994]` | `[1.056418]` | `[1.049703]` |
| uniform n2 | `[.362994]×2` | `[.362994]` constant | `[1.056418]×2` | `[1.049703]×2` |
| uniform n3 | `[.362994]×3` | `[.362994]` constant | `[1.056418]×3` | `[1.049703]×3` |
| S62 s=.6 | `[.770136,.874110,.929762]` | `([.359681,1.0],[.395096,1.0],[.5,1.0])` | `[.376455,.194903,.105496]` | `[.368142,.191660,.105496]` |
| S65 s=.6 | `[.759284,.856054,.932274]` | `([.359833,1.0],[.345286,1.0],[.500365,1.0])` | `[.396370,.219806,.102307]` | `[.387534,.218297,.102307]` |
| p* s=.6 | `[.831871,.859100,.890986]` | `([.375323,1.0],[.355372,1.0],[.363019,1.0])` | `[.287203,.227591,.172216]` | `[.283235,.226717,.171786]` |
| n2 S20 s=.6 | `[.803039,.880569]` | `([.375323,1.0],[.523697,1.0])` | `[.332894,.183326]` | `[.329222,.183151]` |

Interpretation: for H, after the first coordinate the values of the other two
coordinates are forced on the 3-point row support, so `C_2=C_3=1` and later
conditional entropies are 0; all row entropy is in the first conditional.
For p1/p2, rows have a few support-compatible outcomes with mixed collisions
`C` ranging up to 1; `φ(C)` is close to `H(q_i)` (loss small). For uniform,
all conditionals are identical with `C=.362994`, `E H=1.056418` per level.

---

## 3. φ(C) enumeration details

`φ(C)` is the minimum Shannon entropy over 7-symbol distributions with
collision `C`. Lagrange stationarity gives at most two distinct positive
values. For support `m=1..7`, `k` atoms at `b>a`, `l=m-k` at `a`:
```
w=k/m, mean=1/m, variance=C/m-1/m^2 = (mC-1)/m^2,
(b-a)^2 = (mC-1)/(k l),
b = 1/m + (l/m) sqrt((mC-1)/(kl)),
a = 1/m - (k/m) sqrt((mC-1)/(kl)),  require a>=0.
```
Take minimum entropy over all valid `(m,k)` plus all-equal boundaries
`C=1/m,H=ln m`. Checked values: `φ(1/7)=ln7=1.945910`, `φ(.2)=ln5=1.609438`,
`φ(.5)=ln2=.693147`, `φ(1)=0`; φ is exact and satisfies
`φ(C)≥H2=-ln C≥1-C`. (`scripts/phi_collision.py`.)

---

## 4. Product scaling / larger n

Artifacts: `outputs/sequential_chain.json`,
`outputs/product_scaling.json`; scripts `sequential_chain.py`,
`product_scaling.py`, `phi_collision.py`.

For a tensor product `p⊗r`, `K_x(y)` factorizes over blocks; conditioning on
past coordinates preserves factorization, so per-level `(E C_i,Cmin,Cmax,
EH_i,Eφ_i)` concatenate, and `Eφ,EH,R_phi,gap` add. Verified numerically:

| product identity | `|ΔR_phi|` | `|ΔEφ|` | `|ΔEH|` |
|---|---:|---:|---:|
| p1² = p1+p1 | 4.4e-16 | 2.2e-16 | 0 |
| p1³ = p1+p1+p1 | 4.4e-16 | 4.4e-16 | 6.7e-16 |
| p1⁴ = 4·p1 | 4.2e-15 | 7.3e-15 | 5.3e-15 |
| p1⊗p2 = p1+p2 | 1.1e-16 | 0 | 0 |
| p2⊗p1 = p2+p1 | 1.4e-15 | 8.9e-16 | 2.2e-16 |
| p2² = 2·p2 | 5.6e-15 | 6.7e-16 | 8.9e-16 |
| p1²⊗p2 = 2p1+p2 | 8.0e-15 | 2.7e-15 | 0 |
| p1⊗p2⊗p1 = 2p1+p2 | 3.1e-15 | 3.3e-15 | 0 |

Scaled results:
`H² n6: Eφ=1.205055, target=.900074, Rphi=.304981, EH=1.488143, loss=.283088`;
`H³ n9: Rphi=.457472`; `H⁴ n12: Rphi=.609963`;
`p1⁵ n5: Eφ=2.329087, target=.689302, Rphi=1.639785, EH=2.331182`;
`p1⁶ n6: Rphi=1.967742`; `p2³ n6: Rphi=1.295056`;
`p1²⊗p2² n6: Rphi=1.519285`; `H⊗p1 n4: .480448`.
All positive. Minimum absolute `Rphi=.15249066` (H u1); minimum per n
`.05083022` (H u1 and all H^m). No `Rphi≤0` in any computed/scaled row.

---

## 5. Status / missing lemma

- **No counterexample to `R_phi>0` found:** all known u1-face points,
   products/H×H/powers, and window candidates S62,S65,p*,n2 S20 satisfy
  `R_phi>0`. All tests reproduce the lead pilot.
- **No proof of uniform `R_phi≥c n>0`:** scalar `φ(C)` loses `loss=EH-Eφ`
  (e.g. H `.1415`, S62 `.0116`, p* `.0053`, p1 `.00042`); the loss is bounded
  but a uniform lower bound on `R_phi` for all global minimizers is open.
  `φ(C)≥-ln C` (Rényi-2) and `≥1-C` are available fragments, but neither
  yields a uniform proof from current collision/mean bounds.
- **No unconditional Theta claim:** if `R_phi≥c n>0` were proved uniformly,
  then `H-L≥R_phi≥c n`, giving TRMI(`c/ln theta`) and conditional
  `Theta<theta` via Phase-7 integration. EOH out of scope.

---

## 6. Reproduction

From `runs/phase14/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-14 scripts:
- `phi_collision.py` (φ(C) enumeration)
- `sequential_chain.py` -> `outputs/sequential_chain.json`
- `product_scaling.py` -> `outputs/product_scaling.json`
Copied Phase-0..12 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 7. Handoff to lead

- Verified pilot values exactly to displayed digits for p1,p2,p1²,p1³,p1⊗p2,
  H u1/s.6, uniform n1–3; chain identity errors `≤7e-14`; all Rphi positive.
- Per-level `E C_i`, Cmin/Cmax, `E H(q_i)`, `E φ(C_i)` in
  `outputs/sequential_chain.json`: H rows have C=[.587847,1,1] (u1) /
  [.533161,1,1] (s.6); p1 constant C distribution range [.364666,1] mean
  .709737; p2 [.739722,.850667]; uniform constant .362994; S62/S65/p*/S20
  all positive.
- H×H n6 Rphi `.30498132` =2×H u1; H^m linear positive per n `.05083022`;
  p1⁵ Rphi `1.63978465`, p2³ `1.295056`, p1²⊗p2² `1.519285`, all positive.
- Missing lemma: prove uniform `R_phi=ΣEφ(C_i)−nΛln(1/s)≥c n>0` for all global
  minimizers. No counterexample; no proof yet.
