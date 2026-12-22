# c7-e-w3 — Phase 47: `R_phi` formula/properties vs R2; negative-R2 witnesses' mechanism; positivity/lower-bound theory

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-209`) |
| Phase-47 target | theory Rphi formula/order dependence vs R2; negative-R2 witness mechanism; lower bound/positivity of Rphi; relation to n9 target `.429682791149`; structural obstruction or mechanism; no overclaim |
| Status | `partial` — theory/identity checks completed. `φ(C)=min H(q)` over distributions with collision `C`; `φ≥−lnC` (Rényi `H2≤H`), `0≤φ≤ln7`, `φ(1)=0`, `φ(1/7)=ln7`. **Correction:** numeric second differences have both signs (`min −.01451,max +.00556`), so `φ` is **not concave** (earlier loose "φ concave" wording retracted); it is neither globally concave nor convex. `Rphi=ΣEφ(C_i)−target`, `R2=ΣE[−lnC_i]−target`, so `Rphi−R2=ΣE[φ(C_i)+lnC_i]≥0`; `Rphi≥R2≥RJ`. Verified Witness A rank4/0bad/`D=171`; its `EC=[.6101,.7362,.5565,.8771,.8582,.8218,.8150,.8145,1,1,1,1]`, target `2.430890490582`, `C_full=.107508399069`; `ΣE[−lnC]=2.339236<target` gives `R2=−.091654`, while `ΣEφ=3.062075` gives `Rphi=+.631184`; penalty `Rphi−R2=.722838`. Witness B `D149`: target `2.315123286149`, `C_full=.108724494008`; `R2=−.012315`, `Rphi=+.658238`, penalty `.670553`. Negative R2 is a deterministic-tail/target effect; Rphi retains a positive penalty on intermediate collisions. **No general positivity/lower-bound proof for Rphi:** target order-invariant, edits change D/target/Cfull; to get `Rphi≤0` need `ΣEφ(C_i)≤target`; deterministic levels (`φ(1)=0`) lower sum, but no obstruction proof. Rphi `.631/.658` remain above n9 `.429682791149` and prior n12 `.573899`; no new best/negative in this theory member (w1/w2/w4); no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. `φ` formula and properties (`scripts/01_rphi_theory.py` → `outputs/01_rphi_theory.json`)

For `C∈[1/7,1]`, `φ(C)=min{H(q): Σq_i²=C}` over distributions on ≤7 symbols. Equivalent parameterization: for `m=1..7`, `k=1..m−1`, `C≥1/m`,
`Δ=sqrt((C−1/m)m/(k(m−k)))`, `a=1/m−kΔ/m`, `b=a+Δ`; take `q` with `k` entries `b` and `m−k` entries `a`, and minimize `−k b ln b−(m−k)a ln a` over feasible `(m,k)`. Endpoints `φ(1)=0`, `φ(1/7)=ln7`; numeric grid confirms `φ(C)≥−lnC` (difference min `≈−2.2e−16`), `0≤φ≤ln7`.

**Concavity correction:** on a 201-point grid, second differences range `−.014510` to `+.005559`, so `φ` is **not concave** (nor convex) globally. Earlier statements "φ concave" were loose/wrong; the valid inequality is `φ≥−lnC`, not concavity. Sample values: `C=.2: φ=1.609438=−ln.2`; `.3:1.253511` vs `−ln=.1.203973`; `.5:.693147` equal; `.8:.352127` vs `.223144`; `1:0`.

Consequences:
`Rphi=Σ_i Eφ(C_i)−target`, `R2=Σ_iE[−lnC_i]−target`, hence
`Rphi−R2=Σ_iE[φ(C_i)+lnC_i]≥0`; also `Rphi≥R2≥R_J` and `Rphi≤H−L`; trivial `Rphi≥−target` (since `φ≥0`). No order-independent sharper lower bound.

---

## 2. Witness A/B verified and negative-R2 mechanism

**Witness A** (swap cols6↔11 of D171; rows in brief): rank4, hitting bad0/2400, `D=171` verified here; values from Phase46 outputs: `target=2.430890490582`, `C_full=.1075083990686`, `E[a]=4.128111492897`, `Rfull=−.200704186987`, `R_J=−.154220326134`, `R2=−.091654324888`, `Rphi=+.631184166760`.
`EC=[.6101086594,.7361833503,.5564825088,.8770687792,.8582328310,.8217535129,.8149842846,.8144800151,1,1,1,1]`.
Sum `E[−lnC]=R2+target=2.339236165694<target` ⇒ negative R2; sum `Eφ=Rphi+target=3.062074657342` ⇒ positive Rphi; difference `Rphi−R2=.722838491648` is the extra Jensen/φ penalty over `−lnC`.

**Witness B** (D171 edit row4 col7 0→5): rank4, hitting bad0/2400, `D=149` (Phase46); `target=2.315123286149`, `C_full=.108724494008`, `E[a]=3.931516899692`, `Rfull=−.096185111771`, `R_J=−.053207557049`, `R2=−.012314902275`, `Rphi=+.658238108061`;
`EC=[.6190995911,.7553591421,.5685254426,.8966021625,.8077908702,.7459630713,.7250743093,1,1,1,1,1]`.
`ΣE[−lnC]=2.302808383873<target` ⇒ R2 negative; `ΣEφ=2.973361394209` ⇒ Rphi positive; penalty `.670553010336`.

Mechanism: these n12 crystals/orders have a long deterministic tail (`C_i=1` for last4 or5 levels), plus early intermediate collisions; `ΣE[−lnC]` falls below target, so R2 (Jensen-before-log) becomes negative. Rphi replaces `−lnC` by `φ(C)≥−lnC`, which charges more at intermediate collisions, so its sum stays above target and Rphi stays positive. This is not a proof Rphi is always positive: target may be larger/smaller, edits change D/Cfull, and an order/edit with smaller `ΣEφ` or larger target could in principle cross zero.

---

## 3. Order dependence, positivity/lower bound and relation to n9

- Coordinate permutations preserve `D/Z/weight hist/E[a]/target/C_full/R_full/H−L` and hitting/rank, but change the prefix sequence `C_i`; **both R2 and Rphi are order-dependent**, Rphi less sensitive? It weights intermediate `C` more via `φ≥−lnC`; no monotonicity/no exchange theorem. Witness A/B demonstrate R2 negative while Rphi positive; Rphi is the sole live positive relaxation (R2 positivity refuted n12).
- Edits change `D,target,C_full,E[a]` (Witness A target2.43089/Cfull.107508 vs B target2.31512/Cfull.108724 vs D171 base target2.43089/Cfull.107508; D149 base target2.26305/Cfull.111023), so order-only invariants do not constrain edited crystals.
- **Positivity/lower bound:** since `φ≥−lnC`, `Rphi≤0` requires `R2≤0` (possible) and in fact `ΣEφ≤target`; `φ≥0` gives only `Rphi≥−target` (≈−2.3 here), `Rphi≤H−L`. Deterministic levels contribute zero, so maximizing a deterministic tail lowers `ΣEφ`; for D171 min separating prefix6 suggests at most6 trailing deterministic levels (first6 still contribute), but no lower bound on first6 `Eφ` or upper bound on target; no proof Rphi>0 uniformly. No structural obstruction to Rphi≤0 found; no counterexample found either.
- **n9 target:** n9 R2 `.006290758767`, Rphi `.429682791149` remains lowest tested Rphi. Witness A `.631184`, B `.658238`, prior n12 `.573899` all above n9. Random/edit/search could conceivably lower Rphi below n9 or zero; no evidence in this theory member; w1/w2/w4 optimize Rphi. No new best/minima claimed here; no overclaim; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged.

---

## 4. Artifacts

Under `runs/phase47/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_rphi_theory.py` → `outputs/01_rphi_theory.json`, `outputs/01_run.log` | φ grid properties (not concave; φ≥−lnC), Witness A rank/hitting/D171 verify, targets/Cfull/EC lists for A/B, penalty and positivity/order/lowering theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase46 synthesis, phase46 Pod S `w1_D171_local/outputs/summary.json` targets/Cfull, phase47 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| φ(C)=min entropy given collision C; 0≤φ≤ln7,φ(1)=0,φ(1/7)=ln7,φ≥−lnC; φ NOT concave (second diffs both signs) | exact formulation+grid check | §1; `01_rphi_theory.json` |
| Rphi−R2=ΣE[φ(C_i)+lnC_i]≥0; Rphi≥R2≥RJ; Rphi≥−target; Rphi≤H−L | proof | §1 |
| Witness A rank4,bad0/2400,D171,target2.430890490582,Cfull.107508399069,EC tail4; R2−.091654, ΣE−lnC2.339236<target; ΣEφ3.062075; Rphi+.631184; penalty.722838 | exact values from Phase46 + verify | §2; JSON |
| Witness B D149,target2.315123286149,Cfull.108724494008,EC tail5; R2−.012315, ΣE−lnC2.302808<target; ΣEφ2.973361; Rphi+.658238; penalty.670553 | exact values from Phase46 | §2 |
| No positivity theorem/lower bound near n9; Rphi≤0 requires R2≤0 and ΣEφ≤target; deterministic tail lowers ΣEφ; no obstruction/proof; witnesses above n9 .429683/prior n12 .573899 | theory/open | §3; blocker |
| Rphi search minima below n9/≤0 | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
